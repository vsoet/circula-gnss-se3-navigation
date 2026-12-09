# Circula-Gated GNSS/IMU Navigation

Civilian, offline research on improving GNSS/IMU measurements in urban canyons. The current milestone checks candidate data and implements reference circular-density, covariance and causal-alignment primitives. It is not a complete navigation filter and has no real-data accuracy or latency result yet.

Read [data provenance and the download gate](docs/DATA_PROVENANCE.md). Run the standard-library test suite from the root:

```text
python -B -m unittest discover -s tests -v
```

Raw recordings and derived traces are local-only. Only synthetic fixtures, code, and verified aggregate research outputs are intended for GitHub.