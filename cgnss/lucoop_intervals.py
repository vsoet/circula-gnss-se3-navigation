"""Exploratory block intervals for the frozen LUCOOP result; aggregates only."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from . import lucoop_fusion as lu


def run(lu_path,tokyo_path,count=5000):
    T=np.loadtxt(lu_path/"imu_to_platform.csv",delimiter=",")
    U,_,V=np.linalg.svd(T[:3,:3])
    platform=(U@V).T@(-T[:3,3])
    retained=defaultdict(dict)
    reference=None
    replay0=lu.replay_window
    truth0=lu.read_truth

    def read_truth(*args):
        nonlocal reference
        ts,xyz,info=truth0(*args)
        reference=(ts,xyz)
        return ts,xyz,info

    def replay(ep,imu,state,start,end,mode,fit,**opts):
        observe=opts.pop("telemetry")
        def tx(t,x,P,ok,phase):
            retained[start].setdefault(mode,{})[t]=x.p+x.R@platform
            observe(t,x,P,ok,phase)
        return replay0(ep,imu,state,start,end,mode,fit,telemetry=tx,**opts)

    lu.replay_window=replay
    lu.read_truth=read_truth
    try:
        original=lu.run(lu_path,tokyo_path)
    finally:
        lu.replay_window=replay0
        lu.read_truth=truth0

    blocks=[]
    for modes in retained.values():
        H,C=modes["huber"],modes["circula"]
        rows=[]
        for t in sorted(H.keys()&C.keys()):
            x=lu.lookup(*reference,t)
            if x is not None:
                rows.append([np.linalg.norm((a-x)[:2]) for a in (H[t],C[t])])
        if rows:
            blocks.append(np.asarray(rows))

    def difference(x):
        q=np.quantile(x,.95,axis=0)
        rms=np.sqrt(np.mean(x*x,axis=0))
        return q[1]-q[0],rms[1]-rms[0]

    all_rows=np.concatenate(blocks)
    assert len(all_rows)==original["paired_seconds"]
    rng=np.random.default_rng(19042026)
    samples=np.array([difference(np.concatenate([blocks[k] for k in rng.integers(len(blocks),size=len(blocks))]))
                     for _ in range(count)])
    return dict(n_windows=len(blocks),n_rows=len(all_rows),draws=count,
                delta_metric=["horizontal_p95_m","horizontal_rmse_m"],comparison="circula_minus_huber",
                delta=list(difference(all_rows)),ci95=np.quantile(samples,[.025,.975],axis=0).T.tolist(),
                scope="one drive, resampling paired windows; not cross-drive inference")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("lucoop",type=Path)
    p.add_argument("tokyo",type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.lucoop,a.tokyo),sort_keys=True,allow_nan=False))


if __name__=="__main__":main()
