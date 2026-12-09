# LUCOOP Vehicle 1 inputs

[University of Hannover dataset and manual](https://data.uni-hannover.de/dataset/lucoop-leibniz-university-cooperative-perception-and-urban-navigation-dataset).
The archive terms listed by the publisher are CC BY-NC 3.0; do not assume
commercial reuse rights. Only aggregate research statistics are released.
All original archives were obtained anonymously at no cost and checked by ZIP CRC.

In an untracked replay directory, materialize these source members without
rewriting their bytes, except the explicitly normalized navigation file:

| Local input | Provider source |
|---|---|
| `rover.obs` | GNSS raw data, Vehicle 1, GPS-compatible RINEX observation file |
| `base.obs` | Updates archive → corrected Reference Stations bundle → SAP1 RINEX |
| `imu.csv` | Vehicle 1, `VEHICLE1_IMU_MICROSTRAIN.csv` |
| `icp_utm.txt` | Vehicle 1 trajectories, timestamped ICP UTM platform reference |
| `icp_ecef_xyz.txt` | Updates archive → ICP-based ECEF → `VEHICLE1_ICP_based_ECEF_ITRF2014_XYZ.txt` |
| `imu_to_platform.csv` | Vehicle 1 `VEHICLE1_IMU_MICROSTRAIN2Platform.csv` |
| `gnss_to_platform.csv` | Vehicle 1 `VEHICLE1_GNSS2Platform.csv` |
| `scripps-gps.nav` | [Scripps archive](https://garner.ucsd.edu/rinex/2021/343/auto3430.21n.Z), decompressed then normalized with `cgnss.rinex2_nav` |

The corrected SAP1 file contains three blank-timestamp flag-4 header events,
each changing only GLONASS slot/frequency assignments; the GPS-only reader
consumes those records and rejects unrecognized changes. GPS observations were
logged at 10 Hz on the rover and 1 Hz at SAP1, with 771 exact matches overlapping
the recorded IMU. ICP ECEF/UTM rows were independently checked after geographic
conversion (15,752 rows; 0.52 mm p95 horizontal agreement). This validates row
correspondence, not absolute ground truth. Total-station traces are optional
future checks, not inputs to these results.
