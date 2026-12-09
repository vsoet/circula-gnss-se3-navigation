# Tokyo four-arm fusion verification protocol

This is a same-campaign comparison, not a new-date test. The separate planar
study already reported Shinjuku performance; do not present the campaign as
unseen in every sense. Here the candidate fits use the first 300 seconds of
Odaiba only, not Shinjuku. The frozen recipe makes no requirement for a
positive result.

- Common model: 15-state right-invariant extended-pose error with additive
  body-frame IMU biases, clock-free raw GPS L1 code, and nonoverlapping adjacent
  one-second carrier-phase differences. A stochastic 3D antenna clone preserves
  cross-covariance for a phase pair. The update assumes code and carrier
  residuals are conditionally independent given the state; this is an
  approximation. Unverified Tokyo lever arm is set to zero and does not warrant
  calibration claims.
- Four variants: nominal, Huber, Huber plus marginal circular reweighting,
  and the same with pairwise wrapped-Cauchy compatibility. Near/far pairs
  split at 45 degrees. PIT uses four elevation/CN0 bins with pooled fallback.
  A compatibility weight is not pointwise conditional mutual information.
  Neither wrapping nor copulas identify physical causes of a residual.
- Odaiba calibration uses reference-based phase residuals for the distribution,
  and stationary IMU for bias. Evaluation starts independently from nonoverlapping
  20-second windows with code-only initial position and heading. Epochs are
  aggregated within this same acquisition day; they are not independent drives.
- The first metric is horizontal p95 over common scored epochs; median, RMSE,
  20-second endpoint error, availability, and accepted update counts are
  mandatory. Report negative or inconclusive results without retuning.
- Replay is offline. Recorded observation times are a proxy for availability;
  code-base times must match exactly. Missing IMU more than 100 ms old forces
  abstention from the rest of a window. The phase block never spans a gap or an
  indicated cycle slip. Reset and motion assumptions are explicit.
- Unmeasured deployment targets: independent-day and alpine transfer, accurate
  antenna lever-arm calibration for Tokyo, all-stage native and Python parity,
  end-to-end timing on real data, and probabilistically calibrated integrity.

```sh
python -B -m unittest discover -s tests -v
python -B -m cgnss.tokyo_fusion /local/Tokyo --include-campaign
```
