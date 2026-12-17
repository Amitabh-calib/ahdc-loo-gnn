# ALERT AHDC tracking and leave-one-layer-out validation

Amitabh Biswas • New Mexico State University • CLAS12 ALERT calibration service work • Run 022522

Can a track fitted without one detector layer predict the distance to a wire in that layer? This study checks how much the answer depends on the initial momentum, track finding and Kalman filter (KF) reconstruction. It uses a 4,830-record skim. The eight omissions of one parent track are correlated.

## Where to start

| Study | Software | Question |
|---|---|---|
| Native tracking | [Step B](AHDC_GNN_StepB_v1_1/study.py) · [KF plots](AHDC_GNN_StepB_v1_1/plots.py) | Does native graph neural network (GNN) tracking recover the same seven hits? |
| Locally corrected tracking | [Step C](AHDC_GNN_StepC_v1_1/driver.py) · [paired comparison](AHDC_GNN_StepC_v1_1/impact.py) · [patch descriptions](AHDC_GNN_StepC_v1_1/fixes/README.md) | What changes after applying local corrections and rebuilding the selection? |
| Calibration follow-up | [Initial LOO analysis](AHDC_LOO_T2D_v2_1/analysis) · [fit study](AHDC_LOO_FitStudy_v1/study.py) · [corrected study](AHDC_LOO_Corrections_v1) | Can held-out predictions support a time-to-distance fit? |

The [coatjava layer-omission extension](https://github.com/Amitabh-calib/coatjava-ahdc-layer-omission/tree/de270692b42f74db6ee0a3bad5de5229840916f2/reconstruction/alert) contains the same reconstruction code as the archived checkout pinned in the study configurations. Native refers to that archived checkout. The corrections are experimental local changes.

## Reading a comparison

B refits the retained hits. C adds the transverse reset. F also groups retained hits by superlayer. G uses bank precision for the seed as well. Only N removes the layer before rerunning AI_GNN. The letter C in this list names a refit option within the study.

Track IDs can change. Count missing tracks and changed hit membership separately. Compare KF paths at shared wires only for matched candidates. A fitted path is distinct from its starting seed. A smaller residual alone cannot establish the true trajectory. Neither tracking study releases calibration constants.

## Checks without detector files

With Python 3.9+, NumPy and Matplotlib installed, run `sh check.sh` at the repository root. These fixtures exercise matching, path continuity, pilot expansion and comparison counts. No event file is read.

## Reproduction on the farm

See [source scope](SCOPE.md). Step B runs before Step C. Step C checks the original Step B event, hit and attempt tables. Both rely on the same skim, calibration snapshot, Java 21 and pinned coatjava runtime. Use the complete run packs under Coatjava_Code_Change_Tests in the run directory. Run each pack's `sh run.sh --check` from its directory before `sh run.sh --run`. Checkpoints belong to their original build.
