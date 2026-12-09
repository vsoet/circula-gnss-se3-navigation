# Circula-Gated GNSS/IMU Navigation

[Live research results](https://vsoet.github.io/circula-gnss-se3-navigation/fusion.html) ·
[Six-page technical note](docs/technical-note.pdf) ·
[Planar wheel/gyro study and circular explorer](https://vsoet.github.io/circula-gnss-se3-navigation/)

**Decision: retain Huber as the reference.** On the independent LUCOOP drive,
horizontal p95 was 20.55 m with Huber and 20.51 m with Circula over 678 paired
epochs. The −0.04 m difference was not persuasive, and Circula's 3D RMSE was
worse. The recorded Tokyo comparison, outage failures and native audit are
documented in [fusion results](docs/FUSION_RESULTS.md).

### What's included

- Four shared right-error SE2(3) estimators with raw code and time-differenced
  carrier measurements, marginal and pairwise circular gates, and explicit
  clock and previous-antenna covariance handling.
- Frozen [Tokyo](docs/TOKYO_FUSION_PROTOCOL.md) and independent-day
  [LUCOOP](docs/LUCOOP_TRANSFER_PROTOCOL.md) comparisons plus transparent
  geometry, outage and sample coverage diagnostics.
- C++17/Eigen reference [numerical kernels and timings](cpp/README.md),
  optional pybind11, and a recorded-data shadow parity check.
- Aggregate JSON, a six-page technical note and the public visual summary.

The 10⁻¹² recorded absolute parity target failed. The measured C++ medians
are kernel timings, not an end-to-end real-time guarantee. Alpine transfer
has not been verified. Scope is civilian offline research, not deployment
or navigation integrity. Raw recordings and per-epoch derivatives stay local.

### Reproduce

```sh
python -B -m unittest discover -s tests -v
python -B -m cgnss.tokyo_planar /local/Tokyo --include-holdout
python -B -m cgnss.tokyo_fusion /local/Tokyo --include-campaign
python -B -m cgnss.tokyo_stress /local/Tokyo
python -B -m cgnss.lucoop_fusion /local/LUCOOP/replay /local/Tokyo
python -B -m cgnss.lucoop_intervals /local/LUCOOP/replay /local/Tokyo
```

Python replays require NumPy. Get source data from the providers using the
[Tokyo data inventory](docs/DATA_PROVENANCE.md) and
[LUCOOP file map](docs/LUCOOP_FILES.md). For native builds and the real parity
runner, see the [native instructions](cpp/README.md) and
[aggregate results](docs/FUSION_RESULTS.md).
