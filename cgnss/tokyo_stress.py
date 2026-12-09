"""Predeclared benign observation-gap replay and observability breakdown."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from .coverage import GPS_UNIX_OFFSET, NS, ns_decimal
from .se23 import contrast
from .tokyo_fusion import (GPS_UTC, MODELS, anchor_fixes, epochs_calib, fit_phase,
                          imu_read, read_reference, replay_window, start_state, tape)


def hdg_ref(path):
    result={}
    with path.open(encoding="ascii") as f:
        for r in csv.DictReader(f,skipinitialspace=True):
            t=(GPS_UNIX_OFFSET+int(r["GPS Week"])*604800-GPS_UTC)*NS+ns_decimal(r["GPS TOW (s)"])
            result[t]=float(r["Heading (deg)"])
    return result


def pdop(e,p):
    if len(e.labels)<4:
        return np.inf
    u=e.sv-p
    u=u/np.linalg.norm(u,axis=1)[:,None]
    s=np.linalg.svd(contrast(len(e.labels))@u,compute_uv=False)
    return float(np.linalg.norm(1/s)) if s[-1]>1e-10 else np.inf


def assess(root):
    result={"modes":MODELS,"drives":{}}
    for name in ("odaiba","shinjuku"):
        site=root/name
        ep,anchor,basis=tape(site)
        imu=imu_read(site/"imu.csv")
        ts,w,f,v=imu
        cut=min(ep)+300*NS
        if name=="odaiba":
            ref={t:basis@(x-anchor) for t,x in read_reference(site/"reference.csv").items()}
            fit=fit_phase(epochs_calib(ep,ref,cut))
            still=(ts<cut)&(v<.05)
            bg=np.median(w[still],axis=0)
            ba=np.median(f[still],axis=0)-np.array([0.,0.,-9.80665])
        fixes=anchor_fixes(ep,cut)
        cases={}
        for gap in (0,30,60):
            dur=20 if gap==0 else gap+10
            starts=[]; data=[{} for _ in MODELS]; counters=np.zeros((4,2),dtype=int)
            last=cut
            for t in sorted(fixes):
                if t<last or t-4*NS not in fixes or t+dur*NS>max(ep):continue
                if not 8<=np.linalg.norm((fixes[t]-fixes[t-4*NS])[:2])<=72:continue
                last=t+dur*NS
                stop=t+(5+gap)*NS
                mask=None if not gap else lambda k,lag=t+5*NS,limit=stop:lag<k<=limit
                x=start_state(fixes,t,bg,ba)
                starts.append((t,t+20*NS if not gap else stop))
                for k,m in enumerate(MODELS):
                    def collect(q,x,P,_,__):
                        heading=np.degrees(np.arctan2(x.R[0,0],x.R[1,0]))
                        data[k][q]=(x.p.copy(),heading)
                    _,c=replay_window(ep,imu,x,t,last,m,fit,mask=mask,telemetry=collect)
                    counters[k]+=c
            cases[str(gap)]=(starts,data,counters)
        ref={t:basis@(x-anchor) for t,x in read_reference(site/"reference.csv").items()}
        heading=hdg_ref(site/"reference.csv")
        def errs(keys,data):
            if not keys:return {}
            hs=[];vs=[];ds=[];ys=[]
            for m in data:
                d=np.array([m[t][0]-ref[t] for t in keys])
                hs.append(np.linalg.norm(d[:,:2],axis=1))
                vs.append(np.abs(d[:,2]))
                ds.append(np.linalg.norm(d,axis=1))
                ys.append([(m[t][1]-heading[t]+180)%360-180 for t in keys])
            return {"horizontal_p95_m":np.quantile(hs,.95,axis=1).tolist(),
                    "horizontal_p99_m":np.quantile(hs,.99,axis=1).tolist(),
                    "vertical_p95_m":np.quantile(vs,.95,axis=1).tolist(),
                    "vertical_p99_m":np.quantile(vs,.99,axis=1).tolist(),
                    "rmse_3d_m":np.sqrt(np.mean(np.square(ds),axis=1)).tolist(),
                    "heading_rmse_deg":np.sqrt(np.mean(np.square(ys),axis=1)).tolist()}
        report={}
        for gap,(starts,data,counters) in cases.items():
            want=set(t for _,t in starts)
            valid=set(ref).intersection(*data)
            keys=sorted(valid&want) if gap!="0" else sorted(valid)
            row={"selected_windows":len(starts),"paired_scored":len(keys),
                 "returned_per_arm":[len(x) for x in data],"updates_and_phase":counters.tolist(),
                 "scores":errs(keys,data)}
            if gap=="0":
                poor=[t for t in keys if pdop(ep[t],ref[t])>8]
                ok=[t for t in keys if t not in set(poor)]
                row["pdop_breakdown"]={"poor_or_rank_deficient":len(poor),"other":len(ok),
                    "poor_metrics":errs(poor,data),"other_metrics":errs(ok,data)}
            report[gap]=row
        result["drives"][name]=report
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    print(json.dumps(assess(p.parse_args().root),sort_keys=True,allow_nan=False))


if __name__=="__main__":main()
