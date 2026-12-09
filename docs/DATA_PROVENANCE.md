# Data and evaluation readiness

The [PolyU UrbanNav catalog](https://github.com/IPNL-POLYU/UrbanNavDataset#datasets) lists separate GNSS RINEX 3.02, Xsens MTi 10 IMU (400 Hz), and 1 Hz NovAtel SPAN-CPT/Inertial Explorer reference files; these are preferable to full LiDAR/camera archives. Candidate roles, not yet a locked split:

| Role | Recording | Catalog duration | Gate |
|---|---|---:|---|
| Train | UrbanNav-HK-Medium-Urban-1 | 785 s | Choose one healthy receiver from instrument evidence before fitting; log known receiver malfunction. |
| Validation | UrbanNav-HK-Deep-Urban-1 | 1536 s | Align clocks and check GNSS/IMU/reference overlap independently. |
| Holdout | UrbanNav-HK-Harsh-Urban-1 | 3367 s | Only part of its reference is reported verified. Prespecify and checksum the verified segment before scoring. |

The [UrbanNav license statement](https://github.com/IPNL-POLYU/UrbanNavDataset#license) expressly includes the hosted dataset under MIT. Third-party SatRef resources are distinct. The [SatRef web-download notice](https://www.geodetic.gov.hk/en/rinex/downv.aspx/contact_us.htm) describes personal, non-commercial internal use and requires consent for distribution. Keep all recordings local; do not infer public-use rights for SatRef or publish outputs derived from it until that use is cleared. The [SatRef catalog](https://www.geodetic.gov.hk/en/rinex/ftp_RINEX.htm) lists 1-second observations and daily navigation files; availability and overlapping signals at these specific epochs are unverified. An alpine dataset is not yet established.

## Go/no-go before a recorded benchmark

1. Inventory exact files, SHA-256, RINEX signal codes, receiver IDs and time scales. Verify IMU units, gaps, alignment, lever arms and reference flags. Lock the distinct trajectory roles and verified coverage independently of model results.
2. For a carrier double difference, require causal ephemeris and synchronized base and rover measurements of the same signal at both satellites. Record cycle slips and reset ambiguities. A daily merged file alone does not prove the ephemeris was available by each decision time. A rover-only benchmark, if needed, must be separately preregistered and not called double-differenced.
3. Azimuth is circular; elevation is a bounded covariate, not a second angle with the endpoints identified. For conditionally uniform circular margins, conditional dependence is the expectation of log copula density given the covariates; a per-pair log density is a score, not mutual information or necessarily NLOS evidence. The starter wrapped-Cauchy density is a periodic dependence baseline, not a claim of classical lower-tail dependence.
4. A common double-difference reference yields off-diagonal covariance. Apply any robust scaling by congruence, preserving correlations, and compare with a full-covariance Mahalanobis/Huber baseline. If geometry is weak, report loss of observability rather than a recovery result.

## Medium training candidate: acquisition check (2026-12-09, local only)

The three official download links returned a 22,526,745-byte GNSS ZIP, a 140,442-byte reference text file (789 physical lines, not necessarily 789 samples), and a 109,736,693-byte IMU CSV (41 columns, 314,194 data rows). The GNSS ZIP has multiple rover observation files with RINEX 3.03 headers, despite the catalog label 3.02. Its other entries are NMEA, not a base-station or broadcast-navigation file. No ZIP entries were extracted in this check. File digest checks record identity, not synchronization or usable quality. The file names and labels do not establish matching receiver clocks or carrier-signal overlap.

| Local file | SHA-256 |
|---|---|
| gnss.zip | b265d9983533b2c038ba2ec46c90a4c078bef5119fef128e6b843af3a1bc5fe2 |
| truth.txt | 9d48bb497878aafbd17290789560394c72ecafec20c9e0eaff448418695d92bf |
| imu.csv | 6a3e0ab0209e032296dc750a491e27a4919473c875c8f2dcd1bd3d796537d |

### Clock and coverage audit

From the repository root, run **python -B -m cgnss.coverage data/urban-medium --gps-utc 18**. The [provider synchronization note](https://github.com/IPNL-POLYU/UrbanNavDataset/blob/master/docs/GETTING_STARTED.md#time-synchronization-between-gps-time-and-ros-time) documents the May 2021 GPS-minus-UTC offset. The audit checks all reference rows against both columns and converts RINEX GPS time exactly to nanoseconds; it uses preceding IMU arrival times only. It does not prove physical cross-sensor synchronization or use the reference in a filter.

The IMU had 314,194 increasing stamps over 785.47 s, with 2.498 ms median spacing and 10.22 ms maximum spacing. All 787 reference rows agree across the GPS/UTC columns. The primary F9P file has 657 nominal observation epochs (655 inside the reference and IMU time ranges); the separate F9P splitter file has 786 (785 inside both). This corroborates the need to choose the receiver by predeclared training coverage and signal checks, not by residual performance. The audit inventories declared signal codes, not per-epoch common phase observations. Clock-range overlap is not a calibrated residual or real-data benchmark.
