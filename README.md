# Circula-Gated GNSS/IMU Navigation

Civilian, offline research on navigation through urban GPS gaps.

**Released:** a frozen planar wheel-speed and gyro fallback benchmark on
UrbanNav Tokyo. In 13 paired 30-second Shinjuku windows, median horizontal
endpoint error was 27.65 m versus 126.73 m for the GPS-only constant-velocity
baseline. The wheel/gyro p95 remained 93.47 m. This is a spatial holdout
from the same campaign, not a cross-day generalization result.

- [Results and limitations](docs/TOKYO_PLANAR_RESULTS.md)
- [Frozen protocol and reproduction command](docs/TOKYO_PLANAR_PROTOCOL.md)
- [Technical note (PDF)](docs/technical-note.pdf)
- [Data provenance](docs/DATA_PROVENANCE.md)

```sh
python -B -m unittest discover -s tests -v
python -B -m cgnss.tokyo_planar /local/Tokyo --include-holdout
```

The Tokyo root must contain `odaiba` and `shinjuku` with the provider's
Trimble rover/base observations, broadcast nav, IMU and reference CSVs. The
replay requires NumPy. The test suite requires only the standard library.

**Not validated yet:** a tightly coupled invariant GNSS/IMU estimator,
the four-way carrier-phase circula comparison, native C++17 parity/latency,
and an alpine transfer study. The browser heatmap is an illustration of the
circular density, not empirical GNSS data. Raw recordings and derived
per-epoch traces stay local.
