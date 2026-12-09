# Tokyo planar odometry evaluation

**Scope.** Civilian ground-vehicle replay of prescribed GPS outages. This
compares a wheel-speed and single-axis gyro fallback to GPS-only extrapolation;
it does not evaluate a tightly coupled GNSS/IMU filter, carrier-phase
ambiguities, altitude, an alpine route, or the circular copula itself.

**Split.** The first 300 seconds of Odaiba supply yaw-sign and stationary-bias
calibration. All other Odaiba results are development diagnostics. Shinjuku is
a spatial holdout from the same Tokyo collection day, not an independent date
or hardware test. Do not fit or choose thresholds using Shinjuku outcomes.

**Inputs.** Use the provider's Trimble rover/base observations, mixed broadcast
navigation file, IMU and wheel-speed export, and reference CSV. The public
catalog lists these files under [UrbanNav Tokyo](https://github.com/IPNL-POLYU/UrbanNavDataset#dataset-1-urbannav-tk-20181219).
Base/rover timestamps must match exactly. GPS-only starting fixes use C1C
pseudorange differences and the original 6-satellite consensus rule: four
satellites per hypothesis, condition number at most 40, at least five and
all but at most one of the full epoch's signals in the 8 m band. Ambiguous
cross-labelled orbit records are excluded after their logged broadcast times,
plus one second. These timestamps proxy availability. The raw logs do not
prove arrival time or antenna/IMU co-location.

**Trial.** At a valid start with a preceding valid fix exactly 4 s earlier,
require a horizontal displacement of 8 to 72 m. All arms initialize from the
same two GPS-only fixes, without using the reference. Compare last-position
hold, constant horizontal velocity, and planar wheel/gyro integration.
The latter only uses the left-endpoint available sample with a 100 ms age
limit. A trial is selected once per nonoverlapping 10, 30, or 60 s window
length, after excluding each drive's first 300 s. GPS is masked until that
window ends for all arms. Construct Shinjuku windows before reading the
position reference. Score at exact endpoint timestamps only, and report
unscored windows rather than imputing. Error is the horizontal endpoint
distance in a local tangent-plane approximation; no lever-arm adjustment.

**Reporting.** Report paired sample sizes, median, p95 and RMSE for all three
models, including failures. Endpoint windows are selected for motion with a
usable initial heading, not a representative sample of all epochs. Do not
treat the windows as independent drives. In particular, p95 with fewer than
20 windows provides limited information about extremes.

```sh
python -m cgnss.tokyo_planar /local/Tokyo --include-holdout
python -m unittest discover -s tests
```

Requires NumPy for replay. No raw traces, positions or per-sample data are
written by the runner. The output lists aggregate results only.
