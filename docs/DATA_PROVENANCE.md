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

## Tokyo feasibility branch (separate from the Hong Kong candidate split)

The [provider's Tokyo manifest](https://github.com/IPNL-POLYU/UrbanNavDataset#dataset-1-urbannav-tk-20181219) lists two drives with a base receiver and a navigation file under the same UrbanNav data license. Both drives share the 2018-12-19 campaign; neither is an untouched new day. Do not label them as three independent train/validation/test trajectories, mix them into the Hong Kong split, or use a Tokyo file as a base for Hong Kong. Odaiba can be used for feasibility; reserve Shinjuku until policy and admissible inputs are frozen. Published comparisons require independent confirmation beyond this one collection day.

All twelve non-LiDAR members (base observations and navigation, two rover files, IMU and reference per drive) were read locally from the official archive with ZIP checks and SHA-256. The compressed transfer was 61,713,640 bytes versus a 4,452,177,524-byte full archive. The base observations are RINEX 3.02 and the mixed navigation file is 3.03. The IMU median spacing is 20.003 ms in both runs; reference spacing is 100 ms. A symmetric retrospective timestamp-only proximity check (20 ms) found 1,238 of 12,397 nominal Odaiba Trimble rover epochs inside both IMU and reference ranges had a close base epoch. Shinjuku had 2,079 of 20,789. The base is only 1 Hz, so most rover epochs are not simultaneous. These are **upper bounds**, not usable double differences: per-epoch shared phase, continuity, ambiguity resets, causal availability, ephemeris health/fit and antenna-to-IMU transforms still need validation. No accuracy or fusion result is reported.

### GPS L1 carrier-phase feasibility screen (Tokyo)

The Trimble rover and base have **exactly matching logged timestamps** for this
subset. Whole observation-file counts below do not apply the separate
IMU/reference boundary mask. The signal screen requires common GPS C1C and L1C
values, finite and nonzero at both receivers. The next column excludes epochs
with fewer than four satellites after removing L1C fields with loss-of-lock or
half-cycle flags. The last column additionally requires the latest GPS broadcast
record to be healthy, transmitted at least one second before the pair, and have
an ephemeris reference time within two hours. That one-second margin and two-hour
radius are audit conventions, not a measurement of actual reception or validation
of broadcast orbit accuracy. See the [IGS RINEX 3.03 specification](https://files.igs.org/pub/data/format/rinex303.pdf).

| Site / rover | Matching | Pairs | 4+ common | 4+ after lock screen | 4+ after orbit screen |
|---|---|---:|---:|---:|---:|
| Odaiba / Trimble | Exact | 1,240 | 917 | 913 | 913 |
| Shinjuku / Trimble | Exact | 2,081 | 1,273 | 1,262 | 1,262 |
| Odaiba / u-blox | Exact | 28 | 28 | 28 | 28 |
| Shinjuku / u-blox | Exact | 542 | 241 | 174 | 174 |
| Odaiba / u-blox | Symmetric 20 ms | 1,242 | 854 | 728 | 728 |
| Shinjuku / u-blox | Symmetric 20 ms | 2,096 | 1,127 | 865 | 865 |

Four common satellites only screen measurement count: they do not guarantee
adequate geometry, ambiguity observability, or continuity through gaps. The
symmetric u-blox check may use a future base timestamp and is not causal
evidence. The archive does not expose original packet delivery times. Begin
with exact-time Trimble at Odaiba; keep Shinjuku reference positions untouched
during estimator development and evaluate gaps as well as available fixes.
No position was estimated in this screen.

### Odaiba geometry and continuity (development only)

The GPS L1 screen retains 913 of 1,240 exact logged receiver pairs. The longest
spacing between retained pairs is 45 s (44 missing 1 Hz ticks within that gap).
Only 865 of 1,237 one-second links retain at least four of the **same** screened
satellites at both ends. Common measurements at adjacent endpoints do not
certify an uninterrupted carrier lock. Treat gaps and indicated slips as
arc boundaries, not as evidence of continued ambiguity validity.

As a geometry diagnostic only, I evaluated [IS-GPS-200N, Table 20-IV](https://archive.gps.gov/technical/icwg/IS-GPS-200N.pdf#page=125)
at observation time and formed equal-weight line-of-sight rows with a clock
column using the base RINEX header position. I did not use rover truth,
estimate a rover position, or correct this rough geometry calculation for
signal transit time. Across 913 epochs the position dilution of precision
(PDOP) was 2.50 median, 6.54 at p95, and 154.62 at maximum; 33 were above 10.
Do not use those figures as an elevation-weighted or carrier-phase error model.
Keep the coverage denominator fixed and report errors jointly with availability;
selecting only the good epochs would conceal important failure cases.

Next: a code-only differential baseline with explicit clock elimination and
truth-independent initialization. Compare it with a robust code baseline on
the same epochs before estimating carrier ambiguities or fitting a circular gate.
