# Disclosed corrections to the original LOO source

This pack starts from the archived `01c99680f9a938a1d67b2a70a7ddc27b690c4b30` source. That source already contains the earlier LOO diagnostic extension. **The corrected source is a locally patched version of coatjava, not an unmodified official release.** Each patch below changes a demonstrated implementation defect in an existing method. No replacement seed fitter or optimizer is included.

The exact source contract is in `manifest.json`. The farm regression suite checks the bundled original and corrected source hashes. Only private builds are used.

| Patch | Existing defect | Exact correction | Practical effect and limit |
|---|---|---|---|
| 01 | Ordinary DOCA-selection fallback returned radians in an object whose momentum getters interpret degrees. | Call the already-existing `HelixFitWeighted` degree-conversion wrapper on all three fallback exits. Retain both public overloads; the boolean no longer selects inconsistent units. | Changes ordinary fallback momentum when fallback is entered. The earlier LOO caller already passed `true`. This does not prove that a particular recorded event entered fallback. |
| 02 | `rwfthc` computed two chi-square components in primitive arguments; Java passed those values by value, leaving the caller's components at zero. | Return the two computed values in an array and read them at the two callers. | Repairs the reported helper objective. The existing expression `ch2ph + ch2z/(npt-5)`, small-sample sentinel, weights, fit equations, and DOCA selection's later `bestChi2` overwrite remain unchanged. The main DOCA selection was **not** selecting candidates using the lost helper values. |
| 03 | The manual `atan(y/x)` quadrant conversion assigned azimuth zero to `x<0,y=0`. | Use `atan2(y,x)` and the existing nonnegative-angle convention in both point converters. | Corrects the axis case and avoids dividing by zero to determine azimuth. It does not replace the helix fit. |
| 04 | `K` was expressed in GeV while `tmax` was already in MeV; multiplying by `1000*1000` converted one factor twice. | Remove only one factor `1000` from the existing energy-straggling variance. | Changes the corresponding process-noise term and therefore can change fitted state and momentum. The material approximation, diagonal-noise structure, derivatives, covariance update, step sizes and propagator remain unchanged. This check validates the unit conversion, not the complete physical noise model. |
| 05 | One mutable `TrackProjection` was reused for all parents; the conventional path also wrote `nt+1` as every parent ID. | Allocate one object inside each conventional/MC loop. Read the conventional ID from the existing integer `AHDC::track.trackid`. | Repairs stored projection ownership and links. MC identity/charge semantics are unchanged. This bank-writing defect is not evidence of a change in the LOO fit's trajectory calculation. |
| 06 | An exception inside an ordinary fit aborted the whole parent loop and could leave a seed or partial values looking like final fit outputs. Non-finite final states could also be published without explicit failure reporting. | Catch failure per parent, check six-component numerical states for finiteness, set unavailable fit/covariance/quality/residual values to NaN, and expose execution status/reason to observation code. Handle optional ATOF projection failure separately. | Later parents continue. There is no replacement fit, recovery seed, new quality threshold or altered iteration schedule. A failed first-pass state is unavailable to the next pass. Completed earlier ATOF surfaces and the R2 association are retained if a later surface fails. |

## Error-reporting contract

`Track.getDriftFitStatus()` and `Track.getDriftFitFailureReason()` report the last ordinary pass. Status `0` means it has not completed; `1` means execution completed with a finite six-component fit state; `-1` means failure. A failure makes the existing numerical fit fields, covariance and ordinary hit residuals unavailable (`NaN`) while preserving parent and hit identity.

`Track.getAtofProjectionStatus()` and `Track.getAtofProjectionFailureReason()` report the optional surface projection separately. Status `1` means the projection code completed, while the existing `atof_region` still indicates the surfaces reached. A later failure does not erase the completed drift fit or earlier completed finite surfaces. Missing surface float fields are written as `NaN` after failure. A fresh pass clears stale surface records before beginning.

These statuses are **new execution/error reporting**, not an official coatjava physics-quality flag. The HIPO dictionary is unchanged. The observation trace and exported tables carry the status and reason with their parent link. Completion does not establish that all statistical assumptions, covariance properties, residual definitions or physical momenta are correct.

## Existing study choices retained

The original LOO code, retained-hit copying, stereo grouping, cluster thresholds, native seed methods, beam/ATOF inputs and 40-cycle sequence are unchanged. The ordinary engine's existing 25-cycle pass, hit cleaning and 15-cycle pass are unchanged. There is no `WireSeedFit`, wire-distance minimizer, alternate grouping, covariance redesign, finite-wire model replacement, propagation-bracket rewrite, new recovery fit or tuned numerical threshold in these patches.

This is a controlled bug-fix comparison. It is not a fresh reconstruction design and does not certify every remaining line of coatjava as error-free. In particular, differences between the ordinary and LOO study schedules and the earlier conditional selection remain scientific interpretation limits.

## Unit evidence for patch 04

The [PDG 2024 review, Passage of Particles Through Matter](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-passage-particles-matter.pdf), Table 34.1, gives `K=0.307075 MeV mol^-1 cm^2`. The existing source uses `0.000307075` for `K`, MeV masses and `tmax`, material density in g/cm³, and converts the stored mm path to cm with `/10`. One factor `1000` converts `K` to MeV. The previous second factor was extra.

The test calls actual `KFitter.predict` with zero initial covariance, so its resulting momentum covariance trace isolates the existing process-noise term. Its ratio to the same expression written with the MeV coefficient is approximately `1000` for the original source and `1` for the corrected source. No new fitting method is used to obtain that result.

## Verification

Run `tests/native/run.py` using the launcher-provided original/corrected sources and explicit jar classpath. It compiles the real sources, checks their runtime class origins, runs 15 targeted defect checks on both variants, and reruns the archived omission/isolation/serialization tests. The original code must reproduce the 15 expected failures; the corrected code must pass those same assertions.

The original archived suite has 16 tests. One deliberately asserted preservation of the ordinary radians-as-degrees bug. In the corrected suite only that obsolete assertion is replaced, explicitly, by two degree/momentum consistency checks; the other 15 archived tests are unchanged. The existing 40-cycle synthetic fixture still tests all eight omissions. Neither that fixture nor successful HIPO round trips establish physical detector performance.

Local verification uses official coatjava 14.2.3 dependency jars with all 66 reviewed reconstruction sources compiled ahead of those jars. The farm launcher must repeat the checks against its pinned 14.2.4-SNAPSHOT installation. Local verification is not a 200,000-event production run. The validation receipt identifies the Java runtime, dependency hashes, source origins, counts and logs.

## 07 Energy-loss domain
RungeKutta4 checks that the incoming momentum magnitude is finite and positive and the updated energy is finite and at least the rest mass before taking a square root. Invalid propagation raises an arithmetic exception. It stays a failure through the existing LOO stage catches or corrected ordinary per-track handling. No clamping, substitute momentum, particle hypothesis change or rescue fit. tests/EnergyCheck.java separately exercises valid, threshold and forbidden inputs. This is a guard, not a model for a stopped particle.
