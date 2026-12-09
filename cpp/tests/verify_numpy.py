"""Independent synthetic data parity for the native linear update and scorer."""
import argparse
import ctypes as ct
import json
import importlib
import sys
import math
from pathlib import Path

import numpy as np

PTR = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("library", type=Path)
    p.add_argument("--pybind", action="store_true")
    p.add_argument("--state-size", type=int, choices=(15,18), default=15)
    args = p.parse_args()
    n = args.state_size
    if args.pybind:
        sys.path.insert(0,str(args.library.resolve().parent))
        mod = importlib.import_module("_cgnss_native")
        assert Path(mod.__file__).resolve() == args.library.resolve()
        lib = mod
        update = lib.update_into
        density, mi = lib.log_circula, lib.circular_mi
        ones = np.ones(n)
        ident = np.eye(n)
        obs = np.ones((1,n))
        noise = np.ones((1,1))
        v = np.ones(1)
        for inputs in [(ident.astype(np.float32),obs,noise,v,ones,ident.copy()),
                       (ident,obs,noise,v,ones,ident),
                       (ident,obs[:,1:],noise,v,ones,ident.copy())]:
            try:
                update(*inputs)
            except (TypeError, ValueError):
                pass
            else:
                raise AssertionError("pybind accepted invalid view or output alias")
    else:
        lib = ct.CDLL(str(args.library.resolve()))
        update = lib.cgnss_update if n==15 else lib.cgnss_update18
        update.argtypes = [ct.c_int] + [PTR] * 6
        update.restype = ct.c_int
        lib.cgnss_log_circula.argtypes = [ct.c_double] * 4
        lib.cgnss_log_circula.restype = ct.c_double
        lib.cgnss_circular_mi.argtypes = [ct.c_double]
        lib.cgnss_circular_mi.restype = ct.c_double
        density, mi = lib.cgnss_log_circula, lib.cgnss_circular_mi

    rng = np.random.default_rng(300419)
    worst_mean, worst_cov, worst_score, worst_mi = 0., 0., 0., 0.
    calls = 0
    for m in range(1, 25):
        for i in range(16):
            a = rng.normal(size=(n, n)) / math.sqrt(n)
            prior = a @ a.T + (1. if i % 2 == 0 else .01)*np.eye(n)
            b = rng.normal(size=(m, m)) / math.sqrt(m)
            noise = b @ b.T + (1. if i % 2 == 0 else .02)*np.eye(m)
            h = rng.normal(size=(m, n)) / math.sqrt(n)
            v = rng.normal(size=m)
            dx, post = np.zeros(n), np.zeros((n, n))
            args_update = (prior, h, noise, v, dx, post)
            if not (update(*args_update) if args.pybind else update(m, *args_update)):
                raise AssertionError("valid fixture rejected")
            hp = h @ prior
            k = np.linalg.solve(hp @ h.T + noise, hp).T
            ident = np.eye(n) - k @ h
            expected = ident @ prior @ ident.T + k @ noise @ k.T
            worst_mean = max(worst_mean, np.max(np.abs(dx-k@v)))
            worst_cov = max(worst_cov, np.max(np.abs(post-expected)))
            if not np.linalg.eigvalsh(post)[0] > 0:
                raise AssertionError("not positive definite")
            calls += 1
    for i in range(10000):
        u,v,loc = rng.uniform(-math.pi,math.pi,3)
        r = rng.uniform(0,.99)
        # Formula evaluated through an independent complex-norm identity.
        expected = (math.log1p(-r*r)
                    - 2*math.log(abs(1-r*np.exp(1j*(u-v-loc)))))
        worst_score = max(worst_score, abs(density(u,v,r,loc)-expected))
        worst_mi = max(worst_mi, abs(mi(r)+math.log1p(-r*r)))
    if not all(x <= 1e-12 for x in (worst_mean,worst_cov,worst_score,worst_mi)):
        raise AssertionError("1e-12 absolute parity gate")
    print(json.dumps(dict(update_fixtures=calls, circular_fixtures=10000,
        max_delta_error=worst_mean, max_covariance_error=worst_cov,
        max_log_density_error=worst_score, max_mi_error=worst_mi), sort_keys=True))


if __name__ == "__main__":
    main()
