# Scientific contract

## What the fit means

The fitted dependent variable is the native omitted-fit predicted geometric distance to the wire. It is not the signed residual. With the recorded definitions,

`signed residual = calibrated DOCA − predicted geometric distance`.

The proposed native T2D form is

`D(t) = p1(t) × (1 − u(t)) + u(t) × p2(t) × (1 − v(t)) + v(t) × p3(t)`,

where each `pi(t)` is linear, `u` and `v` are native logistic transitions, and `v` has width 10 ns. In particular, the last term is **v × p3**, with no additional `u` multiplier. Parameter names are mapped by name in `NativeT2DFit.java`; expression-parser order is not assumed to equal CCDB column order.

There is one fresh native `F1D` per layer. The fixed width appears as the numeric literal 10, leaving nine native fit parameters. Native validity, native error values, native NDF, and the objective evaluated at the returned coefficients are saved. Native `getChiSquare()` is also saved but is not silently assumed to equal the returned-parameter objective. No uncertainty model is inferred from 16–84% hit spread. The saved `chi2ndf` metadata column is explicitly an equal-weight squared-distance objective divided by NDF, not a calibrated probability test; reconstruction uses the first ten coefficients.

## Populations

1. The historical skim selection used the stated ADC and track-selection rules. These are not newly re-applied to every fresh parent. Native pedestal/time/ToT/gain rules remain in the pinned source and calibration.
2. Calibration uses every finite successful omitted-hit prediction from fresh native LOO output in 0–340 ns, including 340 in the final bin. It is not restricted to one hit in every layer or all eight omissions succeeding.
3. Strict diagnostic parents have exactly eight associated retained hits, one per physical SL/L. Common-success matrices additionally require all eight omissions to succeed and observed completed ordinary AHDC predictions. Every matrix cell uses finite paired values and reports its pair count.
4. Ordinary bank rows remain in availability counts even if native processing caught an exception. Only observed final-pass `DRIFT_COMPLETE` with finite stored state and positive momentum makes ordinary residual/state comparisons eligible. A later ATOF exception does not erase AHDC predictions already completed. This is an observation of execution, not a fabricated native validity flag.

## Identity and matching

All identities are rebuilt from the current skim: source ordinal, run/event, raw source-event hash, parent track ID, native omission fit ID, and raw hit ID. Source run/event alone is not treated as a unique identifier. Event order and output payloads are verified after reopening the newly written HIPO.

Old/new normal hits are paired by authenticated source event plus raw hit ID, with layer/wire/drift-time consistency checks. Ambiguous multiple associations are counted and excluded from paired statistics. Their presence is kept separate from genuinely added/lost associated raw-hit identities.

Old/new normal tracks are paired only when their source event and exact retained raw-hit membership agree uniquely. A track ID alone is never treated as an identity across two reconstructions. Changed membership and unavailable fits remain part of the counts rather than being forced into a pair.

## Native behavior and observations

The established project LOO branch rebuilds its seed, normalizes fallback seed angles for its own caller, uses strict propagation, and has forty iterations without the ordinary residual-based cleaning step. Normal tracking retains its existing 25-iteration pass, cleaning and 15-iteration pass. These differences are retained and explained; they are not new bug repairs in this pack.

Normal and LOO stored fitted states are saved after their final beamline update. Their fitted positions can differ. The report shows pT, pz and position information without inventing an extra common-surface transport.

Read-only source insertions export actual states and selected seed points. Copied-input native pair probes call the same conventional pair finders before and after each omission, without a helix fit or Kalman fit; parent/hit state is checked unchanged. These additional diagnostics are explicitly distinguished from native outputs. The live ordinary-bank and plain/observed invariance controls must pass before the full study.

## What constitutes a result

- **PASS** for a control means the stated data comparison succeeded. It is not a statement that a track is physically correct.
- **Native VALID** refers to the actual GROOT function flag. It does not prove usable shape or improved reconstruction.
- Mean measures signed center. Sample SD measures spread about that center. RMS measures size relative to zero. None is the standard error of the mean.
- The cumulative fraction is the fraction of momentum comparisons at or below a percentage-change threshold. It is not a momentum ratio.
- Ordinary and omitted fits reuse measurements and parents. This pack makes descriptive comparisons and does not claim independent-observation p-values.
- The old/new study reuses its calibration sample. It is a direct same-sample test, not independent performance validation on unseen data.
- A failed candidate produces a diagnostic report and no candidate recook. A worse accepted candidate is reported as worse; more tracks alone does not certify accuracy.

## Action-to-output mapping

| Study objective | Implementation/output |
|---|---|
| A01 fit the relation | `Median_Points.csv`, `Native_Fit_Status.json`, all-eight-layer curves |
| A02 continuity/order | `Curve_Validation.json`, native validity and slope page |
| A03 apply relation | private CCDB import, native effective-table readback, candidate request/receipt |
| A04 normal old/new | authenticated event/hit/track matching; matched residual distributions and final comparison |
| A05 momentum concerns | p/pT/pz distributions, seed/final states, selected points, stable/largest-drop examples, cycles39/40 |
| A06 CDF meaning | correctly labelled cumulative fraction and percentage formula |
| A07 retained/omitted effects | mean, median, SD and RMS matrices; all eight omissions and pair counts |
| A08 definitions/quality | explicit statistical definitions and native objective qualification |
| A09 earliest times | first30ns zoom, individual paired points, counts and unresolved hypotheses |
| A10 fitted distance | separate calibrated distance, predicted distance and signed residual exports |
| A11 presentation | generated PDF from fresh farm outputs; clear summary and supporting material |
| A12 provenance/failures | source/runtime/calibration pins, fresh identities, omission/ordinary completion and pair-probe statuses |
