# Tokyo GPS-gap fallback: results

This is a **planar wheel-speed/gyro fallback study**, not validation of the
Circula-GNSS/IMU filter. The protocol and implementation were frozen at
`9afe3313e7e4bb578faaf1d20ac2ede6369f0105` before the Shinjuku run. The
[protocol](TOKYO_PLANAR_PROTOCOL.md) defines initialization, selection, timing
and reproducibility. [Aggregate JSON](tokyo-planar-results.json) also gives RMSE.

| Drive | Gap (s) | Paired endpoints | Hold median (m) | Constant velocity median (m) | Wheel + gyro median (m) | Hold p95 (m) | Constant velocity p95 (m) | Wheel + gyro p95 (m) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| odaiba | 10 | 32 | 82.88 | 20.83 | 3.52 | 127.23 | 83.97 | 27.45 |
| odaiba | 30 | 15 | 168.57 | 183.24 | 8.54 | 358.37 | 303.14 | 52.34 |
| odaiba | 60 | 8 | 380.32 | 344.56 | 17.90 | 566.97 | 650.80 | 82.72 |
| shinjuku | 10 | 20 | 48.45 | 28.93 | 6.99 | 105.27 | 128.09 | 55.69 |
| shinjuku | 30 | 13 | 94.46 | 126.73 | 27.65 | 224.76 | 317.89 | 93.47 |
| shinjuku | 60 | 11 | 173.73 | 246.56 | 37.19 | 323.34 | 461.82 | 152.09 |

At 30 seconds on Shinjuku, which was not used for calibration, wheel/gyro
reduced median endpoint error from 126.73 m to 27.65 m versus constant
velocity and from 94.46 m versus holding the last position. The residual
p95 was 93.47 m (13 windows); at 60 seconds p95 was 152.09 m (11 windows).
A median gain is not a tail guarantee.

Initial positions and headings came from GPS fixes, not the reference. All
arms were scored at the same endpoints. The result applies only to motion
windows with available starting fixes and wheel data and is from a spatial
holdout on the same collection day. It does not validate real-time receipt
latency, urban performance on other dates, an alpine corpus, attitude,
four-way Circula gating, or sub-35-microsecond native performance.

No tracks or raw observations accompany these results.
