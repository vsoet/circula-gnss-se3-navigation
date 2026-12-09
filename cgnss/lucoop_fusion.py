"""Independent-day LUCOOP transfer test of the frozen Tokyo four-arm recipe.

Public-source measurements stay local. Only aggregates are written. SAP1 is
a virtual reference station, not an independent physical receiver. Position
reference is LiDAR ICP platform position. No holdout reference is used for
initial state, calibration, filter decisions or window selection.
"""
import argparse
import csv
import json
from math import atan2, sin, cos
from pathlib import Path

import numpy as np

from .coverage import NS, ns_decimal
from .se23 import State
from .tokyo_fusion import MODELS, anchor_fixes, epochs_calib, fit_phase, read_reference
from .tokyo_fusion import replay_window, tape


def imu(path):
    t=[];g=[];f=[]
    with path.open(encoding="ascii") as handle:
        for r in csv.DictReader(handle,skipinitialspace=True):
            t.append(ns_decimal(r["time [s]"]))
            g.append([float(r[f"Angular Rate {a} [rad/s]"]) for a in "xyz"])
            f.append([float(r[f"Acceleration {a} [m/s^2]"]) for a in "xyz"])
    t=np.asarray(t,dtype=np.int64);g,f=map(np.asarray,(g,f))
    if not np.all(np.diff(t)>0) or not (np.all(np.isfinite(g)) and np.all(np.isfinite(f))):
        raise ValueError("invalid LUCOOP IMU rows")
    return t,g,f,np.full(len(t),np.nan)


def xyutm32(xyz):
    # Transverse Mercator expansion at UTM32 central meridian. This is used
    # only for checking the provider's row alignment, not in the estimator.
    x,y,z=xyz.T
    a=6378137.; f=1/298.257222101; e=f*(2-f); e2=e*e; e3=e2*e
    long=np.arctan2(y,x); q=np.hypot(x,y)
    lat=np.arctan2(z,q*(1-e))
    for _ in range(7):
        N=a/np.sqrt(1-e*np.sin(lat)**2)
        lat=np.arctan2(z+N*e*np.sin(lat),q)
    s=np.sin(lat);c=np.cos(lat);tt=np.tan(lat)**2
    ecc=e/(1-e)*c*c
    A=(long-np.radians(9))*c
    M=a*((1-e/4-3*e2/64-5*e3/256)*lat
         -(3*e/8+3*e2/32+45*e3/1024)*np.sin(2*lat)
         +(15*e2/256+45*e3/1024)*np.sin(4*lat)
         -(35*e3/3072)*np.sin(6*lat))
    east=500000+.9996*N*(A+(1-tt+ecc)*A**3/6
                         +(5-18*tt+tt*tt+72*ecc-58*e/(1-e))*A**5/120)
    north=.9996*(M+N*np.tan(lat)*(A*A/2+(5-tt+9*ecc+4*ecc*ecc)*A**4/24
                          +(61-58*tt+tt*tt+600*ecc-330*e/(1-e))*A**6/720))
    return np.c_[east,north]


def read_truth(data,anchor,basis):
    timed=np.loadtxt(data/"icp_utm.txt",delimiter=",")
    xyz=np.loadtxt(data/"icp_ecef_xyz.txt",delimiter=",")
    if timed.shape!=(len(xyz),8) or xyz.shape[1]!=3:
        raise ValueError("different ICP row counts")
    align=np.linalg.norm(xyutm32(xyz)-timed[:,2:4],axis=1)
    if np.quantile(align,.95)>5 or np.median(align)>2:
        raise ValueError("provider UTM/XYZ rows do not align")
    t=np.rint(timed[:,1]*NS).astype(np.int64)
    if not np.all(np.diff(t)>0):raise ValueError("ICP reference time is not monotonic")
    return t,(basis@(xyz-anchor).T).T,{"rows":len(t),"median_xy_agreement_m":float(np.median(align)),
        "p95_xy_agreement_m":float(np.quantile(align,.95))}


def lookup(ts,values,t):
    i=int(np.searchsorted(ts,t))
    if i<len(ts) and ts[i]==t:return values[i]
    if i==0 or i==len(ts) or ts[i]-ts[i-1]>200_000_000:return None
    w=(t-ts[i-1])/(ts[i]-ts[i-1])
    return values[i-1]+w*(values[i]-values[i-1])


def warm(t,fixes,Rpb,lever,bg):
    d=(fixes[t]-fixes[t-4*NS]).copy()
    d[2]=0
    a=atan2(d[1],d[0])
    s,c=sin(a),cos(a)
    R=np.array([[c,-s,0],[s,c,0],[0,0,1.]])@Rpb
    return State(R,d/4,fixes[t]-R@lever,bg,np.zeros(3))


def run(lu,tokyo):
    # Frozen training on the original Tokyo calibration interval only.
    ep,ao,bo=tape(tokyo/"odaiba")
    ref={t:bo@(x-ao) for t,x in read_reference(tokyo/"odaiba"/"reference.csv").items()}
    fit=fit_phase(epochs_calib(ep,ref,min(ep)+300*NS))
    data=imu(lu/"imu.csv")
    ts,g,f,_=data
    T=np.loadtxt(lu/"imu_to_platform.csv",delimiter=",")
    antenna=np.loadtxt(lu/"gnss_to_platform.csv",delimiter=",")
    if T.shape!=(4,4) or antenna.shape!=(3,):raise ValueError("bad lever-arm file")
    U,_,V=np.linalg.svd(T[:3,:3])
    Rpb=U@V
    if np.linalg.det(Rpb)<.99 or np.linalg.norm(Rpb-T[:3,:3])>1e-4:
        raise ValueError("not a valid sensor rotation")
    translation=T[:3,3]
    lever=Rpb.T@(antenna-translation)
    platform=Rpb.T@(-translation)
    # Sensor-only initial bias seed. Masked motion checks do not assert that
    # observations are stationary and do not replace factory calibration.
    early=(ts<ts[0]+30*NS)&(np.linalg.norm(g,axis=1)<.015)&(abs(np.linalg.norm(f,axis=1)-9.80665)<.15)
    bg=np.median(g[early],axis=0) if early.sum()>=100 else np.zeros(3)
    ep,anchor,basis=tape(lu,rover_path=lu/"rover.obs",base_path=lu/"base.obs",nav_path=lu/"scripps-gps.nav")
    ep={t:e for t,e in ep.items() if ts[0]<=t<=ts[-1]}
    if not ep:raise ValueError("no observation/IMU time overlap")
    eligible=min(ep)+30*NS
    fixes=anchor_fixes(ep,eligible)
    last=eligible
    estimates=[{} for _ in MODELS]; counts=np.zeros((len(MODELS),2),dtype=int); starts=[]
    for t in sorted(fixes):
        if t<last or t-4*NS not in fixes or t+20*NS>max(ep):continue
        if not 8<=np.linalg.norm((fixes[t]-fixes[t-4*NS])[:2])<=72:continue
        initial=warm(t,fixes,Rpb,lever,bg)
        last=t+20*NS
        starts.append(t)
        for k,m in enumerate(MODELS):
            def collect(q,x,P,ok,phase):
                estimates[k][q]=x.p+x.R@platform
            _,c=replay_window(ep,data,initial,t,last,m,fit,lever=lever,telemetry=collect)
            counts[k]+=c
    tt,xx,alignment=read_truth(lu,anchor,basis)
    common=[]
    for t in sorted(set.intersection(*(set(m) for m in estimates))):
        x=lookup(tt,xx,t)
        if x is not None:
            common.append((t,x))
    def metrics(rows):
        err=np.array([[m[t]-x for t,x in rows] for m in estimates])
        if not rows:return {}
        return dict(horizontal_median_m=np.median(np.linalg.norm(err[:,:,:2],axis=2),axis=1).tolist(),
                    horizontal_p95_m=np.quantile(np.linalg.norm(err[:,:,:2],axis=2),.95,axis=1).tolist(),
                    vertical_p95_m=np.quantile(np.abs(err[:,:,2]),.95,axis=1).tolist(),
                    rmse_3d_m=np.sqrt(np.mean(np.sum(err*err,axis=2),axis=1)).tolist())
    endpoints={t+20*NS for t in starts}
    return {"arms":MODELS,"exact_imu_covered_epochs":len(ep),"start_fixes":len(fixes),
       "reference_alignment":alignment,"initial_gyro_low_motion_rows":int(early.sum()),
       "windows":len(starts),"expected_seconds":20*len(starts),"paired_seconds":len(common),
       "paired_endpoints":sum(t in endpoints for t,_ in common),
       "returned":[len(m) for m in estimates],"updates_and_phase":counts.tolist(),
       "path":metrics(common),"endpoints":metrics([(t,x) for t,x in common if t in endpoints])}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("lucoop",type=Path)
    p.add_argument("tokyo",type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.lucoop,a.tokyo),sort_keys=True,allow_nan=False))


if __name__=="__main__":main()
