"""Reproducible, offline planar benchmark for the two UrbanNav Tokyo drives.

Usage: python -m cgnss.tokyo_planar PATH_TO_TOKYO_ROOT
Only aggregate diagnostics are emitted. The GPS fix model is exploratory.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
from itertools import combinations
from math import atan2, cos, sin, sqrt
from pathlib import Path

import numpy as np

from .coverage import GPS_UNIX_OFFSET, NS, gps_fields_to_utc_ns, ns_decimal
from .odometry import WheelYawTape

GPS_UTC = 18
C = 299792458.0
PERIODS = (10, 30, 60)
CALIBRATION_SECONDS = 300
MAX_AGE_NS = 100_000_000

def records(path):
    arr=path.read_text(encoding='ascii').splitlines()
    start=next(i for i,l in enumerate(arr) if l[60:].strip()=='END OF HEADER')+1
    result=defaultdict(list)
    for i in range(start,len(arr)):
        l=arr[i]
        if not l.startswith('G'):continue
        a=arr[i:i+8]
        assert len(a)==8 and all(v.startswith('    ') for v in a[1:])
        fields=lambda row:[float(x.replace('D','E').replace('d','e')) for j in range(4) if (x:=row[4+19*j:23+19*j].strip())]
        x=[fields(row) for row in a[1:]]
        toe,week,h,tx=x[2][0],x[4][2],x[5][1],x[6][0]
        if tx==0:continue
        origin=(GPS_UNIX_OFFSET+int(week)*604800-18)*NS
        result[l[:3]].append((origin+round(tx*NS),origin+round(toe*NS),h,x))
    return result

def position(x,dt):
    _,crs,dn,m0=x[0];cuc,e,cus,a_rt=x[1];toe,cic,omega0,cis=x[2]
    i0,crc,w,od=x[3];idot=x[4][0]
    rate=7.2921151467e-5
    a=a_rt*a_rt
    m=m0+(sqrt(3.986005e14/a**3)+dn)*dt
    E=m
    for _ in range(8):E-=(E-e*sin(E)-m)/(1-e*cos(E))
    assert abs(E-e*sin(E)-m)<1e-11
    ph=atan2(sqrt(1-e*e)*sin(E),cos(E)-e)+w
    u=ph+cus*sin(2*ph)+cuc*cos(2*ph)
    r=a*(1-e*cos(E))+crs*sin(2*ph)+crc*cos(2*ph)
    inc=i0+idot*dt+cis*sin(2*ph)+cic*cos(2*ph)
    om=omega0+(od-rate)*dt-rate*toe
    out=np.array([r*cos(u)*cos(om)-r*sin(u)*cos(inc)*sin(om),r*cos(u)*sin(om)+r*sin(u)*cos(inc)*cos(om),r*sin(u)*sin(inc)])
    assert 24e6<np.linalg.norm(out)<30e6
    return out

def code_rows(path):
    with path.open(encoding='ascii') as f:
        cols=[]; active=False; scale=None
        for line in f:
            label=line[60:].strip()
            if label=='TIME OF FIRST OBS': scale=line[:60].split()[-1]
            if label=='SYS / # / OBS TYPES':
                if line[0]!=' ':
                    active=line[0]=='G'
                    if active: count=int(line[3:6]); cols=line[6:60].split()
                elif active: cols+=line[:60].split()
            if label=='END OF HEADER': break
        assert scale=='GPS' and len(cols)==count
        i=3+16*cols.index('C1C')
        out={}
        for line in f:
            if not line.strip(): continue
            assert line.startswith('>')
            fields=line[1:].split()
            flag,n=map(int,fields[6:8])
            assert flag==0
            t=gps_fields_to_utc_ns(fields,18)
            assert t not in out
            row={}
            for _ in range(n):
                rec=next(f)
                if rec[0]!='G' or not rec[i:i+14].strip(): continue
                v=float(rec[i:i+14])
                if 1e7 < v < 4e7:
                    row['G'+rec[1:3].replace(' ','0')]=v
            out[t]=row
        return out

def recv_position(fields, dt, travel_s):
    x,y,z=position(fields,dt-travel_s)
    q=7.2921151467e-5*travel_s
    return np.array([cos(q)*x+sin(q)*y, -sin(q)*x+cos(q)*y,z])

def solve(rover_sv, base_sv, code_diff, anchor, huber=None):
    """Estimate receiver position and clock difference; no prior rover fix."""
    x=np.r_[anchor,0.0]
    base_range=np.linalg.norm(base_sv-anchor,axis=1)
    def evaluate(y):
        d=y[:3]-rover_sv
        distance=np.linalg.norm(d,axis=1)
        residual=code_diff-(distance-base_range+y[3])
        jac=np.c_[d/distance[:,None],np.ones(len(d))]
        absr=np.abs(residual)
        if huber is None:
            return residual,jac,np.ones_like(absr),.5*(residual@residual)
        w=huber/np.maximum(huber,absr)
        objective=np.where(absr<=huber,.5*residual**2,huber*(absr-.5*huber)).sum()
        return residual,jac,w,objective
    for _ in range(100):
        res,j,w,cost=evaluate(x)
        dw=np.sqrt(w)
        delta,_,rank,sv=np.linalg.lstsq(j*dw[:,None],res*dw,rcond=None)
        if rank!=4 or sv[-1]<1e-5: return None
        if np.linalg.norm(delta)<1e-3: return x[:3]
        for k in range(12):
            trial=x+delta*(.5**k)
            if evaluate(trial)[3]<=cost+1e-10:break
        else: return None
        x=trial
    return None

# An independent synthetic measurement model checks both zero-noise solutions,
# including a receiver clock offset, without using the Tokyo reference.

def aligned_imu(path):
    with path.open(encoding='ascii') as f:
        imu=[]
        for row in csv.DictReader(f,skipinitialspace=True):
            week=int(row['GPS Week'])
            t=(GPS_UNIX_OFFSET+week*604800-18)*NS+ns_decimal(row['GPS TOW (s)'])
            w=float(row['Angular rate Z (rad/s)'])
            v=float(row['Wheel velocity (m/s)'])
            if not (np.isfinite(w) and np.isfinite(v) and v>=0):
                raise ValueError("unexpected gyro or wheel value")
            imu.append((t,w,v))
    assert all(b[0]>a[0] for a,b in zip(imu,imu[1:]))
    return imu

def solve_consensus(R,B,z,anchor):
    threshold=8.
    if len(z)<6:return None
    rb=np.linalg.norm(B-anchor,axis=1)
    pool=[]
    for sub in combinations(range(len(z)),4):
        ii=list(sub)
        v=solve(R[ii],B[ii],z[ii],anchor)
        if v is None:continue
        J=R[ii]-v
        J=np.c_[J/np.linalg.norm(J,axis=1)[:,None],np.ones(4)]
        if np.linalg.cond(J)>40: continue
        r=z-(np.linalg.norm(R-v,axis=1)-rb)
        center=np.mean(r[ii])
        er=np.abs(r-center)
        ok=er<=threshold
        if ok.sum()<max(5,len(z)-1):continue
        pool.append((int(ok.sum()),-float(np.sum(np.minimum(er,threshold)**2)),ok))
    if not pool:return None
    _,_,ok=max(pool,key=lambda q:q[:2])
    return solve(R[ok],B[ok],z[ok],anchor)


def read_reference(path):
    with path.open(encoding="ascii") as f:
        out = {}
        for row in csv.DictReader(f, skipinitialspace=True):
            week = int(row["GPS Week"])
            t = (GPS_UNIX_OFFSET + week*604800 - GPS_UTC)*NS + ns_decimal(row["GPS TOW (s)"])
            if t in out:
                raise ValueError("duplicate reference time")
            v = np.array([float(row[f"ECEF {k} (m)"]) for k in "XYZ"])
            if not np.all(np.isfinite(v)):
                raise ValueError("nonfinite reference")
            out[t] = v
        return out


def eligible_record(item, t):
    return item[0] + NS <= t and item[2] == 0 and abs(t-item[1]) <= 7200*NS


def gps_input(site):
    base_path = site/"base_trimble.obs"
    with base_path.open(encoding="ascii") as f:
        anchor = np.array(next([float(v) for v in line[:60].split()] for line in f
                               if line[60:].strip()=="APPROX POSITION XYZ"))
    b = code_rows(base_path)
    r = code_rows(site/"rover_trimble.obs")
    n = records(site/"base.nav")
    def key(rec):
        _, toe, _, x = rec
        return toe, tuple(x[0]+x[1]+x[2]+x[3])
    registry = defaultdict(dict)
    for g, rr in n.items():
        for rec in rr:
            labels = registry[key(rec)]
            labels[g] = min(labels.get(g, rec[0]), rec[0])
    times = sorted(b.keys() & r.keys())
    for t in times:
        rr, bb, z = [], [], []
        for g in sorted(b[t].keys() & r[t].keys()):
            past = [a for a in n[g] if a[0]+NS<=t
                    and sum(tx+NS<=t for tx in registry[key(a)].values())==1]
            if not past:
                continue
            a = max(past, key=lambda v: v[0])
            if not eligible_record(a,t) or any(x[0]==a[0] and x[2]!=0 for x in past):
                continue
            _, toe, _, fields = a
            dt = (t-toe)/NS
            rr.append(recv_position(fields, dt, r[t][g]/C))
            bb.append(recv_position(fields, dt, b[t][g]/C))
            z.append(r[t][g]-b[t][g])
        yield t, anchor, np.asarray(rr), np.asarray(bb), np.asarray(z)


def load_site(site):
    fixes, times = {}, []
    for t, anchor, rr, bb, z in gps_input(site):
        times.append(t)
        if len(z) >= 6:
            solution = solve_consensus(rr,bb,z,anchor)
            if solution is not None:
                fixes[t] = solution
    lon = atan2(anchor[1],anchor[0])
    lat = atan2(anchor[2],np.hypot(anchor[0],anchor[1]))
    basis = np.array([[-sin(lon),cos(lon),0],
                      [-sin(lat)*cos(lon),-sin(lat)*sin(lon),cos(lat)]])
    return times, {t:basis@(xyz-anchor) for t,xyz in fixes.items()}, basis, anchor


def project_reference(path,basis,anchor):
    return {t:basis@(x-anchor) for t,x in read_reference(path).items()}


def calibrate(times, ref, samples):
    cutoff = times[0] + CALIBRATION_SECONDS*NS
    still = [w for t,w,v in samples if t<cutoff and v<.05]
    if not still:
        raise ValueError("no stationary calibration samples")
    bias = float(np.median(still))
    tape = WheelYawTape(samples)
    errors = {-1:[], 1:[]}
    for t in times:
        if t+5*NS>=cutoff or not all(u in ref for u in (t-3*NS,t,t+5*NS)):
            continue
        d = ref[t]-ref[t-3*NS]
        if np.linalg.norm(d)<8:
            continue
        course = atan2(d[1],d[0])
        for sign in (-1,1):
            s = tape.propagate(t,t+5*NS,(*ref[t],course),sign=sign,bias=bias,
                               max_age_ns=MAX_AGE_NS)
            if s is not None:
                errors[sign].append(float(np.linalg.norm(np.array(s[:2])-ref[t+5*NS])))
    if not errors[1] or len(errors[1])!=len(errors[-1]):
        raise ValueError("missing paired sign calibration")
    losses = {k:float(np.median(v)) for k,v in errors.items()}
    return {"sign": min(losses,key=losses.get), "bias_rad_s":bias,
            "n":len(errors[1]), "sign_median_m":losses}


def select_windows(times, fixes, tape, model, duration):
    cutoff = times[0]+CALIBRATION_SECONDS*NS
    windows = []
    last_end = cutoff
    for t in sorted(fixes):
        end, prev = t+duration*NS, t-4*NS
        if t<last_end or prev<cutoff or prev not in fixes or end>times[-1]:
            continue
        d = fixes[t]-fixes[prev]
        if not 8<=np.linalg.norm(d)<=72:
            continue
        s = tape.propagate(t,end,(*fixes[t],atan2(d[1],d[0])),sign=model["sign"],
                           bias=model["bias_rad_s"],max_age_ns=MAX_AGE_NS)
        if s is None:
            continue
        last_end = end
        windows.append((end,(fixes[t],fixes[t]+d*(duration/4),np.array(s[:2]))))
    return windows


def score(windows,ref):
    errors = np.array([[np.linalg.norm(v-ref[end]) for v in vals]
                       for end,vals in windows if end in ref])
    result = {"windows":len(windows),"scored":len(errors)}
    if len(errors):
        result.update(median_m=np.median(errors,axis=0).tolist(),
                      p95_m=np.quantile(errors,.95,axis=0).tolist(),
                      rmse_m=np.sqrt(np.mean(errors**2,axis=0)).tolist())
    return result


def run(root, include_holdout=False):
    dev = root/"odaiba"
    times, fixes, axes, anchor = load_site(dev)
    imu = aligned_imu(dev/"imu.csv")
    ref = project_reference(dev/"reference.csv",axes,anchor)
    model = calibrate(times,ref,imu)
    output = {"arm_order":["last_fix","constant_velocity","wheel_gyro"],
              "calibration_only_odaiba":model,"drives":{}}
    for site in ([dev,root/"shinjuku"] if include_holdout else [dev]):
        if site!=dev:
            times, fixes, axes, anchor = load_site(site)
            imu = aligned_imu(site/"imu.csv")
        tape = WheelYawTape(imu)
        windows = {str(d):select_windows(times,fixes,tape,model,d) for d in PERIODS}
        if site!=dev:
            ref = project_reference(site/"reference.csv",axes,anchor)
        output["drives"][site.name] = {d:score(v,ref) for d,v in windows.items()}
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tokyo_root",type=Path)
    parser.add_argument("--include-holdout",action="store_true")
    args = parser.parse_args()
    print(json.dumps(run(args.tokyo_root,args.include_holdout),sort_keys=True,allow_nan=False))


if __name__ == "__main__":
    main()
