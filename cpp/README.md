# Native numerical-kernel audit

This is the linearized numerical slice of an offline civilian navigation
benchmark. It propagates a 15- or 18-dimensional covariance using a caller-supplied
discrete transition, performs a dense observation update using Cholesky
solves and the Joseph covariance form, and evaluates the wrapped-Cauchy
pair log density and population circular mutual information. It does **not**
perform trajectory prediction, event ingest, a nonlinear state injection or
covariance reset. Its timings and parity do not characterize the full filter.

## Build and reproduce

Requires a C++17 compiler, Eigen 3.4, and CMake 3.16+ (or build directly
as below). For Python checks, NumPy is required; for the optional checked
binding, install pybind11 in an isolated Python environment.

```sh
cmake -S cpp -B build/native -DCMAKE_BUILD_TYPE=Release
cmake --build build/native --config Release
ctest --test-dir build/native -C Release --output-on-failure
./build/native/cgnss_native_audit
python cpp/tests/verify_numpy.py build/native/libcgnss_native.so
```

The benchmark and shared library may be built directly on Linux:

```sh
# Set EIGEN_DIR to a directory containing Eigen/Core.
g++ -std=c++17 -O3 -march=native -DNDEBUG -UNDEBUG -DEIGEN_RUNTIME_NO_MALLOC \
  -I"$EIGEN_DIR" -Icpp/include cpp/tests/native_audit.cpp -o native-audit
g++ -std=c++17 -O3 -march=native -DNDEBUG -fPIC -shared \
  -I"$EIGEN_DIR" -Icpp/include cpp/src/c_api.cpp -o libcgnss_native.so
./native-audit
OPENBLAS_NUM_THREADS=1 python -B cpp/tests/verify_numpy.py ./libcgnss_native.so
```

To build the optional module set `-DCGNSS_BUILD_PYTHON=ON` and point
`pybind11_DIR` to the pybind11 CMake configuration if it is not discoverable.
Run `python cpp/tests/verify_numpy.py PATH_TO_EXTENSION --pybind`. Python
passes caller-owned, correctly shaped, C-contiguous float64 arrays and
writable, non-overlapping outputs. The extension does not copy to convert
array arguments at its boundary, but the arithmetic uses internal bounded
work arrays. No system-level or Python-callable no-allocation claim is made.

## Measured evidence

Cloud Linux x86-64, Intel Xeon Platinum 8573C, GCC 14.2.0, Eigen 3.4.0
(`3147391d946bb4b6c68edd901f2add6ac1f31f8c`), NumPy 2.3.5. Timed one
covariance prediction, one dense Joseph update and every pair log-density
score for each observation count; population MI at fixed concentration
was computed once outside the hot loop. One thousand warmups followed by
50,000 calls per row; nearest-rank percentiles; clock call overhead not
subtracted. Shared-machine outliers are included, not trimmed.

| Observations | p50 (µs) | p95 (µs) | p99 (µs) | Max (µs) | Ordinary C++ new calls |
|---:|---:|---:|---:|---:|---:|
| 1 | 2.776 | 2.979 | 7.429 | 2271.79 | 0 |
| 6 | 4.691 | 5.021 | 29.731 | 863.813 | 0 |
| 12 | 8.124 | 9.102 | 51.812 | 1373.53 | 0 |
| 24 | 21.556 | 41.970 | 102.908 | 3850.46 | 0 |

Eigen's runtime malloc guard stayed enabled across the timed direct-C++
calls. The harness also counted ordinary scalar/array `new` separately;
this is not an interposer for every OS allocation path. The fixed-capacity
kernel rates below 35 µs at the median even for 24 observations on this
machine, not at p95, and no real-time guarantee follows.

An independent NumPy solve and Joseph expression verified 384 synthetic
double-precision updates (16 per observation count 1–24), including dense
observation noise. Maximum absolute errors: correction 5.67e-15, posterior
8.89e-16. The NumPy posterior check verifies strictly positive eigenvalues
for these fixtures only. A separate complex-norm formula checked 10,000
circular cases with maximum log-density error 5.33e-15 and MI error 0.
These were the first 15-state measurements. A second run after enabling
both covariance widths produced the following results:

| State width | Observations | p50 (µs) | p95 (µs) | p99 (µs) | Max (µs) | Ordinary C++ new calls |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 1 | 2.755 | 5.336 | 27.486 | 481.94 | 0 |
| 15 | 6 | 4.587 | 4.972 | 21.992 | 454.837 | 0 |
| 15 | 12 | 8.442 | 9.466 | 32.912 | 1858.48 | 0 |
| 15 | 24 | 21.707 | 33.564 | 83.929 | 1206.23 | 0 |
| 18 | 1 | 3.082 | 5.831 | 29.187 | 429.066 | 0 |
| 18 | 6 | 5.01 | 5.425 | 22.698 | 496.401 | 0 |
| 18 | 12 | 7.835 | 11.102 | 45.216 | 3343.34 | 0 |
| 18 | 24 | 22.421 | 43.698 | 99.466 | 2147.32 | 0 |

Independent 18-state C ABI and pybind checks each passed 384 NumPy fixtures
and 10,000 circular cases. Maximum absolute error was 5.45e-15 (correction),
1.34e-15 (posterior), 8.44e-15 (log density) and 0 (MI). The Python replay
can call `cgnss_update18` instead of `cgnss_update` for the augmented model;
all array sizes follow the chosen width and observations are capped at 24.
The C ABI takes the active observation count then raw row-major pointer
arguments in the same order as the checked Python interface.

No measured native integration, full state-reset or full-trajectory
parity follows from these microbenchmarks. Run the numerical oracle for
both widths with `--state-size 15` and `--state-size 18`.


## Pose numerical prototype (direct C++ only)

`include/cgnss/pose_kernel.hpp` adds constant-input nominal extended-pose flow,
midpoint error linearization and second-order covariance discretization, optional
previous-antenna clone covariance, group injection and the reset Jacobian. It
takes a caller-supplied linearized measurement and does not implement satellite
geometry, event preparation, Circula decision logic, or a complete replay. The
existing C ABI and Python bindings expose only the earlier linear slice.

Run the fixed-fixture pose benchmark on Linux (replace the Eigen include path):

    g++ -std=c++17 -O3 -march=native -UNDEBUG -DEIGEN_RUNTIME_NO_MALLOC -I/path/to/eigen -Icpp/include cpp/tests/pose_audit.cpp -o /tmp/cgnss-pose-audit
    /tmp/cgnss-pose-audit

One shared-cloud run (GCC 14.2/Eigen 3.4.0/x86-64) across 50,000 samples per
state width after 1,000 warmups, six linear measurement rows, with Eigen heap
allocation disabled, gave p50/p95/p99 10.932/11.710/49.002 us (15 states)
and 11.657/12.532/50.097 us (18 states); maxima 2.53/3.00 ms. This is a
repeated fixed synthetic fixture, not independent Python parity or evidence of
an actual hard latency bound. See the separate linear-slice parity tool above.
