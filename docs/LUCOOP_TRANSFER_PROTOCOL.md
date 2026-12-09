# Independent LUCOOP transfer protocol

Use the frozen Tokyo phase calibration and the same four measurement policies.
LUCOOP Vehicle 1 is a separate day, city, and sensor stack, not an alpine
substitute. Use corrected SAP1 VRS observations, the official BKG GPS broadcast
records, and the measured antenna/IMU/platform transforms. The receiver does not
export the requested GPS S1C field, so use the already specified pooled circular
marginal rather than imputing signal quality. A sensor-only low-motion gyro
initialization may seed the bias; it is not proof of standstill. Do not use LUCOOP
reference position or attitude for initialization, calibration, gating, or
window selection.

Use the same 20 s nonoverlapping starts and shared code-consensus rule. Score
at matched GPS epochs only after fitting, against updated ICP platform
coordinates. Join the XYZ file to its timestamped UTM variant by row only if
the same lengths and a horizontal conversion check agree. Interpolate reference
only across gaps of 0.2 s or less; that interpolation never enters the estimator.
Report accuracy and counts together; no paid inputs and no raw publication.

The archive is a research-use candidate: [University record and terms](https://data.uni-hannover.de/dataset/lucoop-leibniz-university-cooperative-perception-and-urban-navigation-dataset).
SAP1 is virtual, with undocumented network synthesis details. ICP is an
independent measurement modality, not an unlimited accuracy guarantee.
The four partial total-station surveys are not part of this score.

**Orbit input preflight correction (before any scored transfer).** The original
BKG file tested positive for format and date, but provides a missing-value
sentinel for all GPS transmission times. The strict run therefore produced
zero eligible estimates and scored no positions. Replace only this input
with the [official Scripps GPS archive for 2021 day 343](https://garner.ucsd.edu/rinex/2021/343/auto3430.21n.Z)
(SHA-256 8d674053c7dee0cdd90bb74f54c368ba79798eccdabdbd1f553b5651de8b658f).
After local decompression, use `python -m cgnss.rinex2_nav INPUT scripps-gps.nav`.
The converter preserves the GPS transmission times rather than substituting
TOE or a guessed availability time. Estimator settings are unchanged.
