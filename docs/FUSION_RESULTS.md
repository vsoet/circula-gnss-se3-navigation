# Four-arm Circula fusion research release

**Result: retain Huber as the reference.** Pairwise circular dependence did
not show a reproducible improvement over Huber in the matched replays.
The full prototype and data checks are available as research software, not
as a navigation integrity or deployment claim.

| Recorded route | Scored epochs | Nominal p95 | Huber p95 | Marginal p95 | Circula p95 |
|---|---:|---:|---:|---:|---:|
| Tokyo Odaiba, development | 379 | 7.45 m | 5.04 m | 5.27 m | 5.17 m |
| Tokyo Shinjuku, same-campaign transfer | 297 | 52.32 m | 53.88 m | 54.48 m | 54.47 m |
| LUCOOP Vehicle 1, independent day and sensors | 678 | 22.64 m | 20.55 m | 20.71 m | 20.51 m |

The metric is horizontal position error on identical scored epochs.
On LUCOOP the Circula-minus-Huber p95 difference was **−0.04 m**;
the exploratory paired 34-window resampling interval was **[−0.67, +1.18] m**.
This interval is conditional on one drive and is not population evidence.
Circula also increased LUCOOP 3D RMSE (24.31 → 24.80 m) and 20 s endpoint
horizontal p95 (16.69 → 17.60 m). Huber was not superior on every metric:
the Tokyo Shinjuku nominal arm had lower horizontal p95, but much worse
3D RMSE (67.51 vs 53.67 m) and vertical tail (133.84 vs 99.54 m).

## What was tested

- [Tokyo protocol](TOKYO_FUSION_PROTOCOL.md): the same right-error 15-state
  extended-pose estimator, code measurement model, overlapping state uncertainty
  for the previous antenna position, and non-overlapping one-second carrier
  pairs in four arms. All filtering is offline; recorded time is a proxy for
  delivery. Body biases are additive, so this is an imperfect IEKF, not a
  bias-augmented group-affine model. The Tokyo arm assumes zero antenna lever arm.
- [Independent LUCOOP protocol](LUCOOP_TRANSFER_PROTOCOL.md): transferred the
  Tokyo circular model without fitting on LUCOOP reference positions, used its
  calibrated antenna transform and SAP1 virtual reference, and compared against
  the provider's ICP platform reference. 680 predictions per arm, 678 scored.
  LUCOOP is a distinct urban dataset, not an alpine substitute.
- Natural geometry breakdown and benign loss-of-measurement stress: 72 of
  297 Shinjuku scored epochs had PDOP above 8 or rank-deficient geometry.
  Huber horizontal p95 was 151.95 m in that group versus 52.79 m otherwise.
  When raw GNSS was masked for 30/60 s, Huber outage-end horizontal p95 was
  438/1,067 m across 13/10 eligible windows. Do not infer continuous coverage
  or rely on pure inertial fallback from this research. The separately
  published planar wheel/gyro comparison used extra wheel observations and
  a different metric; it is not an arm of this benchmark.
- Native shadow verification: **no failed solves on 2,496 recorded Tokyo
  correction calls**, but the **10⁻¹² absolute gate failed**. Across 15-state
  updates the max differences were 3.85×10⁻⁸ in correction and 1.30×10⁻⁵ in
  covariance; across 18-state clone updates they were 2.25×10⁻⁵ and 3.17×10⁻⁴.
  The max element errors mix units; see the aggregate JSON for scale-normalized
  errors. Synthetic 384-case checks passed for both dimensions.
- [C++17 audit](../cpp/README.md): direct numerical kernel, 50,000 measured
  calls per size. With 24 observation rows, 15/18-state p50 was 21.71/22.42 µs
  and p99 was 83.93/99.47 µs on the shared test host. Eigen heap and ordinary
  C++ new checks passed in that linear audit. A separate six-row nonlinear
  prototype measured median 10.93/11.66 µs and p99 49.00/50.10 µs.
  Neither is end-to-end replay latency or an allocation guarantee for Python.
- Alpine validation remains **unverified**. The Swiss
  [CLUG field campaign](https://clugproject.eu/en/news/first-test-train-started-clug-data-collection-campaign-november-2020-switzerland)
  documents rail testing, but no matching no-cost, downloadable, aligned
  alpine dataset was verified. No live RF or spoofing tests were conducted.

## Reproduce

Use Python 3 with NumPy; raw data is downloaded separately from the providers:
[UrbanNav](https://github.com/IPNL-POLYU/UrbanNavDataset#dataset-1-urbannav-tk-20181219)
and [LUCOOP](https://data.uni-hannover.de/dataset/lucoop-leibniz-university-cooperative-perception-and-urban-navigation-dataset).
Respect provider terms. No raw traces or per-epoch derived records are bundled.

```sh
python -B -m unittest discover -s tests -v
python -B -m cgnss.tokyo_fusion /local/Tokyo --include-campaign
python -B -m cgnss.tokyo_stress /local/Tokyo
python -B -m cgnss.lucoop_fusion /local/LUCOOP/replay /local/Tokyo
python -B -m cgnss.lucoop_intervals /local/LUCOOP/replay /local/Tokyo
python -B -m cgnss.native_validate /local/Tokyo /local/trusted/cgnss_native.dll --include-campaign
```

The independent transfer requires the curated filenames and transmission-time
archive in its protocol and [data inventory](LUCOOP_FILES.md). The JSON
[research results](fusion-results.json) preserve all reported aggregate
metrics. The six-page [technical note](technical-note.pdf) separates the
wheel fallback, circular mathematics, tightly coupled replay, and native audit.
