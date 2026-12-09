"""Compare native pre-reset covariance and correction on real offline epochs.

The DLL/shared object must be a trusted build of cpp/ in this repository.
The audit never exports matrices. NumPy is the reference; native executes
in shadow mode and cannot change the replay. Wall-clock timing here would
include Python/ctypes, so the native timing audit is separate.
"""
import argparse
import ctypes as ct
import hashlib
import json
from pathlib import Path

import numpy as np

from . import tokyo_fusion as replay


def run(root, binary, include_campaign):
    lib=ct.CDLL(str(binary.resolve()))
    funcs={15:lib.cgnss_update,18:lib.cgnss_update18}
    ptr=np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    for f in funcs.values():
        f.argtypes=[ct.c_int]+[ptr]*6
        f.restype=ct.c_int
    stats={n:dict(calls=0,max_measurement_dim=0,native_failed=0,incompatible_size=0,
                  correction_abs=0.,covariance_abs=0.,correction_relative=0.,
                  covariance_relative=0.,abs_gate_failures=0) for n in funcs}
    original=replay.update_local

    def compare(x,P,prev,H,y,R):
        n,m=P.shape[0],len(y)
        s=stats[n]
        s["calls"]+=1
        s["max_measurement_dim"]=max(s["max_measurement_dim"],m)
        if not 1<=m<=24:
            s["incompatible_size"]+=1
            return original(x,P,prev,H,y,R)
        P,H,R,y=map(np.ascontiguousarray,(P,H,R,y))
        U=P@H.T
        S=H@U+R
        L=np.linalg.cholesky((S+S.T)*.5)
        K=np.linalg.solve(L.T,np.linalg.solve(L,U.T)).T
        d=K@y
        B=np.eye(n)-K@H
        Q=B@P@B.T+K@R@K.T
        Q=(Q+Q.T)*.5
        nd=np.empty(n)
        nQ=np.empty((n,n))
        ok=funcs[n](m,P,H,R,y,nd,nQ)
        if ok!=1:
            s["native_failed"]+=1
        else:
            da=float(np.max(np.abs(d-nd)))
            qa=float(np.max(np.abs(Q-nQ)))
            s["correction_abs"]=max(s["correction_abs"],da)
            s["covariance_abs"]=max(s["covariance_abs"],qa)
            s["correction_relative"]=max(s["correction_relative"],
                da/max(1.,float(np.max(np.abs(d)))))
            s["covariance_relative"]=max(s["covariance_relative"],
                qa/max(1.,float(np.max(np.abs(Q)))))
            s["abs_gate_failures"]+=int(max(da,qa)>1e-12)
        return original(x,P,prev,H,y,R)

    replay.update_local=compare
    try:
        output=replay.run(root,include_campaign)
    finally:
        replay.update_local=original
    return {"platform":"local offline replay, native pre-reset update in shadow",
            "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
            "absolute_gate":1e-12,"updates":stats,
            "drives":{k:v["returned"] for k,v in output["drives"].items()}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tokyo",type=Path)
    p.add_argument("trusted_native_library",type=Path)
    p.add_argument("--include-campaign",action="store_true")
    a=p.parse_args()
    print(json.dumps(run(a.tokyo,a.trusted_native_library,a.include_campaign),
                     sort_keys=True,allow_nan=False))


if __name__=="__main__":main()
