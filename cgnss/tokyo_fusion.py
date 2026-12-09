"""Offline civilian recorded-data fusion replay. Aggregate output only.

Requires the same UrbanNav Tokyo archive used by tokyo_planar. This is a
development/campaign comparison, not a cross-date or alpine benchmark.
"""
import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
from itertools import groupby
import json
from math import atan2, cos, sin
from pathlib import Path

import numpy as np

from .coverage import NS, GPS_UNIX_OFFSET, gps_fields_to_utc_ns, ns_decimal
from .fusion import (block, clock_center_phase, clone_antenna, fit_phase,
                     propagate_joint, range_geometry, update_local)
from .se23 import State, ZERO, position_jacobian
from .tokyo_planar import C, GPS_UTC, eligible_record, records, recv_position
from .tokyo_planar import read_reference, solve_consensus

WAVELENGTH=C/1575420000
G=np.array([0.,0.,-9.80665])
MODELS=("nominal","huber","marginal","circula")
NOISE=np.repeat([.025,.22,.0007,.008],3)
START_VARIANCE=np.r_[np.radians([8,8,15])**2,[4,4,9],[9,9,25],
                     [1e-4]*3,[.20]*3]
CODE_STD=3.0
PHASE_STD=.08


@dataclass
class Epoch:
    t: int
    labels: tuple
    sv: np.ndarray
    base_range: np.ndarray
    z_code: np.ndarray
    z_phase: np.ndarray
    cn0: np.ndarray


def readobs(path):
    with path.open(encoding="ascii") as f:
        count=None
        gps=[]
        active=False
        scale=None
        for line in f:
            label=line[60:].strip()
            if label=="SYS / # / OBS TYPES":
                if line[0]!=" ":
                    active=line[0]=="G"
                    if active:
                        count=int(line[3:6])
                        gps=line[6:60].split()
                elif active:gps+=line[:60].split()
            elif label=="TIME OF FIRST OBS":scale=line[:60].split()[-1]
            elif label=="END OF HEADER":break
        if scale!="GPS" or count!=len(gps) or not {"C1C","L1C"}<=set(gps):
            raise ValueError("unsupported observation header")
        i,j=[3+16*gps.index(name) for name in ("C1C","L1C")]
        k=3+16*gps.index("S1C") if "S1C" in gps else None
        results={}
        for line in f:
            if not line.strip():continue
            if not line.startswith(">"):
                raise ValueError("invalid satellite-count boundary")
            fields=line[1:].split()
            flag,count=map(int, fields if len(fields)==2 and fields[0]=="4" else fields[6:8])
            if flag==4:
                labels=[next(f)[60:].strip() for _ in range(count)]
                if any(label!="GLONASS SLOT / FRQ #" for label in labels):
                    raise ValueError("header event could change GPS interpretation")
                continue
            if flag!=0:
                raise ValueError("special epoch flag not supported in this replay")
            t=gps_fields_to_utc_ns(fields,GPS_UTC)
            obs={}
            for _ in range(count):
                rec=next(f).rstrip("\r\n")
                if not rec.startswith("G") or not rec[i:i+14].strip():continue
                code=float(rec[i:i+14])
                if not 1e7<code<4e7:continue
                phase_text=rec[j:j+14].strip()
                lli=int(rec[j+14:j+15].strip() or "0")
                phase=float(phase_text) if phase_text and not lli&3 else np.nan
                snr=float(rec[k:k+14].strip() or "0") if k is not None else np.nan
                lab="G"+rec[1:3].replace(" ","0")
                if lab in obs:raise ValueError("duplicate satellite record")
                obs[lab]=(code,phase,snr)
            if t in results:raise ValueError("duplicate observation time")
            results[t]=obs
    return results


def tape(site, *, rover_path=None, base_path=None, nav_path=None):
    bp=site/"base_trimble.obs" if base_path is None else base_path
    with bp.open(encoding="ascii") as f:
        anchor=np.array(next([float(v) for v in line[:60].split()] for line in f
                             if line[60:].strip()=="APPROX POSITION XYZ"))
    lon=atan2(anchor[1],anchor[0])
    lat=atan2(anchor[2],np.hypot(anchor[0],anchor[1]))
    u=sin(lat);v=cos(lat);a=sin(lon);b=cos(lon)
    basis=np.array([[-a,b,0],[-u*b,-u*a,v],[v*b,v*a,u]])
    base,rover=readobs(bp),readobs(site/"rover_trimble.obs" if rover_path is None else rover_path)
    nav=records(site/"base.nav" if nav_path is None else nav_path)
    def sig(rec):
        _,toe,_,x=rec
        return toe,tuple(x[0]+x[1]+x[2]+x[3])
    owners=defaultdict(dict)
    for sat,lst in nav.items():
        for rec in lst:
            labels=owners[sig(rec)]
            labels[sat]=min(labels.get(sat,rec[0]),rec[0])
    output={}
    for t in sorted(base.keys()&rover.keys()):
        sats=[];rr=[];rb=[];zz=[];pp=[];cn=[]
        for sat in sorted(base[t].keys()&rover[t].keys()):
            past=[a for a in nav[sat] if a[0]+NS<=t
                  and sum(u+NS<=t for u in owners[sig(a)].values())==1]
            if not past:continue
            a=max(past,key=lambda x:x[0])
            if not eligible_record(a,t) or any(x[0]==a[0] and x[2]!=0 for x in past):
                continue
            _,toe,_,fields=a
            age=(t-toe)/NS
            c1,p1,s1=rover[t][sat]
            c2,p2,s2=base[t][sat]
            r=recv_position(fields,age,c1/C)
            b=recv_position(fields,age,c2/C)
            sats.append(sat)
            rr.append(basis@(r-anchor))
            rb.append(np.linalg.norm(b-anchor))
            zz.append(c1-c2)
            pp.append(WAVELENGTH*(p1-p2))
            cn.append(s1)
        output[t]=Epoch(t,tuple(sats),np.asarray(rr),np.asarray(rb),
                        np.asarray(zz),np.asarray(pp),np.asarray(cn))
    return output,anchor,basis


def imu_read(path):
    ts=[];g=[];f=[];wheel=[]
    with path.open(encoding="ascii") as handle:
        for row in csv.DictReader(handle,skipinitialspace=True):
            week=int(row["GPS Week"])
            ts.append((GPS_UNIX_OFFSET+week*604800-GPS_UTC)*NS+ns_decimal(row["GPS TOW (s)"]))
            g.append([float(row[f"Angular rate {a} (rad/s)"]) for a in "XYZ"])
            f.append([float(row[f"Acceleration {a} (m/s^2)"]) for a in "XYZ"])
            wheel.append(float(row["Wheel velocity (m/s)"]))
    ts=np.asarray(ts,dtype=np.int64)
    g,f,wheel=map(np.asarray,(g,f,wheel))
    if not np.all(np.diff(ts)>0) or not all(np.all(np.isfinite(z)) for z in (g,f,wheel)):
        raise ValueError("invalid IMU tape")
    return ts,g,f,wheel


def pair(prev,now):
    a,b=[],[]
    for i,s in enumerate(prev.labels):
        if s not in now.labels:continue
        j=now.labels.index(s)
        if np.isfinite(prev.z_phase[i]) and np.isfinite(now.z_phase[j]):
            a.append(i); b.append(j)
    return np.array(a,dtype=int),np.array(b,dtype=int)


def phase_model(prev,now,i,j,q,p):
    d1,l1=range_geometry(q,prev.sv[i])
    d2,l2=range_geometry(p,now.sv[j])
    forecast=(d2-now.base_range[j])-(d1-prev.base_range[i])
    residual=now.z_phase[j]-prev.z_phase[i]-forecast
    los=-l2
    elev=np.degrees(np.arcsin(np.clip(los[:,2],-1,1)))
    a=clock_center_phase(residual,WAVELENGTH)
    return residual,l1,l2,(a,los,elev,now.cn0[j])


def epochs_calib(epochs,ref,cut):
    rows=[]
    for t,b in epochs.items():
        a=epochs.get(t-NS)
        if t>=cut or a is None or t not in ref or t-NS not in ref:continue
        i,j=pair(a,b)
        if len(i)>=4:
            rows.append(phase_model(a,b,i,j,ref[t-NS],ref[t])[3])
    return rows


def anchor_fixes(ep,cut):
    out={}
    for t,e in ep.items():
        if t<cut or len(e.labels)<6:continue
        # Fitter uses base satellite vectors only through their norms.
        base=np.c_[e.base_range,np.zeros((len(e.labels),2))]
        p=solve_consensus(e.sv,base,e.z_code,np.zeros(3))
        if p is not None:out[t]=p
    return out


def start_state(fixes,t,bg,ba):
    d=fixes[t]-fixes[t-4*NS]
    d[2]=0
    a=atan2(d[1],d[0])
    s,c=sin(a),cos(a)
    return State(np.array([[c,s,0],[s,-c,0],[0,0,-1.]]),d/4,fixes[t].copy(),bg.copy(),ba.copy())


def huber(raw,scale,level):
    v=np.abs(raw-np.median(raw))
    return np.clip(level*scale/np.maximum(v,level*scale),.015,1.)


def measurement(x,P,clone,previous,e,mode,fit,lever=ZERO):
    p=x.p+x.R@lever
    J=position_jacobian(x,lever)
    mats=[]; vec=[]; noise=[]
    phase=None
    if clone is not None and previous is not None and e.t-previous.t==NS:
        old,now=pair(previous,e)
        if len(now)>=4:
            rr,a,b,features=phase_model(previous,e,old,now,clone,p)
            H=np.c_[b@J,-a]
            phase=(rr,H,features,now)
    if len(e.labels)>=4:
        d,n=range_geometry(p,e.sv)
        raw=e.z_code-(d-e.base_range)
        H=n@J
        if clone is not None:H=np.c_[H,np.zeros((len(raw),3))]
        w=np.ones(len(raw)) if mode=="nominal" else huber(raw,CODE_STD,2.5)
        W=block(H,raw,CODE_STD,w)
        mats.append(W[0]);vec.append(W[1]);noise.append(W[2])
    if phase is not None:
        rr,H,f,_=phase
        w=np.ones(len(rr)) if mode=="nominal" else huber(rr,PHASE_STD,2.5)
        if mode in ("marginal","circula"):w=w*fit.weight(*f,mode)
        W=block(H,rr,PHASE_STD,w)
        mats.append(W[0]);vec.append(W[1]);noise.append(W[2])
    if not mats:return x,P,False,False
    V=np.zeros((sum(len(v) for v in vec),)*2)
    lo=0
    for item in noise:
        n=len(item)
        V[lo:lo+n,lo:lo+n]=item
        lo+=n
    new,Q,_,ok=update_local(x,P,clone,np.vstack(mats),np.concatenate(vec),V)
    return new,Q,ok,phase is not None and ok


def replay_window(ep,imu,initial,start,end,mode,fit,*,lever=ZERO,mask=None,telemetry=None):
    times,gyro,accel,_=imu
    i=int(np.searchsorted(times,start,side="right"))-1
    x,P=initial,np.diag(START_VARIANCE)
    clone=previous=None
    t=start
    estimates={}; counters=np.zeros(2,dtype=int)
    if i<0:return estimates,counters
    for k,epoch in enumerate(e for t,e in ep.items() if start<=t<=end):
        T=epoch.t
        while t<T:
            stop=min(T,int(times[i+1])) if i+1<len(times) else T
            if stop-int(times[i])>100_000_000:return estimates,counters
            x,P=propagate_joint(x,P,gyro[i],accel[i],(stop-t)/NS,NOISE,G)
            t=stop
            if i+1<len(times) and t==int(times[i+1]):i+=1
        available=mask is None or not mask(T)
        if k>0:
            ok=phase=False
            if available:
                x,P,ok,phase=measurement(x,P,clone,previous,epoch,mode,fit,lever)
            counters+=int(ok),int(phase)
            if not np.all(np.isfinite(x.p)) or np.linalg.norm(x.p-initial.p)>20000:
                return estimates,counters
            estimates[t]=x.p.copy()
            if telemetry is not None: telemetry(t,x,P,ok,phase)
        P=P[:15,:15].copy()
        clone=previous=None
        # Only nonoverlapping one-second pairs use phase; successive increments
        # would otherwise reuse measurement noise and need a larger state.
        if available and (T//NS)%2==0:
            clone,P=clone_antenna(x,P,lever)
            previous=epoch
    return estimates,counters


def run(root,do_campaign):
    dev=root/"odaiba"
    ep,anchor,basis=tape(dev)
    imu=imu_read(dev/"imu.csv")
    base_t=min(ep)
    cutoff=base_t+300*NS
    ref={t:basis@(x-anchor) for t,x in read_reference(dev/"reference.csv").items()}
    cal=epochs_calib(ep,ref,cutoff)
    fit=fit_phase(cal)
    ts,w,f,v=imu
    still=(ts<cutoff)&(v<.05)
    if still.sum()<100:raise ValueError("not enough stationary IMU data")
    bg=np.median(w[still],axis=0)
    # Assumes a locally level car during stationary calibration.
    ba=np.median(f[still],axis=0)-np.array([0.,0.,-9.80665])
    results={"modes":MODELS,"calibration":{"epochs":len(cal),"phase_count":len(fit.pooled),
             "near_model":fit.near,"far_model":fit.far,"marginal_limit_rad":fit.marginal_limit,
             "stationary_rows":int(still.sum())},"drives":{}}
    for site in ([dev,root/"shinjuku"] if do_campaign else [dev]):
        if site!=dev:
            ep,anchor,basis=tape(site)
            imu=imu_read(site/"imu.csv")
        eligible=min(ep)+300*NS
        fixes=anchor_fixes(ep,eligible)
        last=eligible
        estimates=[{} for _ in MODELS]
        counts=np.zeros((len(MODELS),2),dtype=int)
        starts=[]
        for t in sorted(fixes):
            if t<last or t-4*NS not in fixes or t+20*NS>max(ep):continue
            if not 8<=np.linalg.norm((fixes[t]-fixes[t-4*NS])[:2])<=72:continue
            x=start_state(fixes,t,bg,ba)
            last=t+20*NS
            starts.append(t)
            for k,m in enumerate(MODELS):
                p,c=replay_window(ep,imu,x,t,last,m,fit)
                estimates[k].update(p)
                counts[k]+=c
        # Ground truth is consulted only after the campaign replay.
        if site!=dev:ref={t:basis@(x-anchor) for t,x in read_reference(site/"reference.csv").items()}
        common=set(ref).intersection(*estimates)
        keys=sorted(common)
        err=np.array([[np.linalg.norm((e[t]-ref[t])[:2]) for t in keys] for e in estimates])
        ends=sorted(common & {t+20*NS for t in starts})
        terminal=np.array([[np.linalg.norm((e[t]-ref[t])[:2]) for t in ends] for e in estimates])
        def metrics(x):
            return dict(median_m=np.median(x,axis=1).tolist(),
                        p95_m=np.quantile(x,.95,axis=1).tolist(),
                        rmse_m=np.sqrt(np.mean(x*x,axis=1)).tolist()) if x.shape[1] else {}
        results["drives"][site.name]=dict(windows=len(starts),expected_seconds=20*len(starts),
            returned=[len(s) for s in estimates],paired_seconds=len(keys),paired_endpoints=len(ends),
            update_counts=counts.tolist(),path=metrics(err),endpoint=metrics(terminal))
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--include-campaign",action="store_true")
    a=parser.parse_args()
    print(json.dumps(run(a.root,a.include_campaign),sort_keys=True,allow_nan=False))


if __name__=="__main__":main()
