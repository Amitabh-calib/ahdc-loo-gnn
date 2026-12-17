# Source and reproducibility

This repository documents analysis software for the NMSU contribution to ALERT calibration. The source is organized by run pack. Use the top-level check script for local validation. A full reconstruction requires the original controlled farm inputs and runtime.

The study drivers, observers, tests and local patches are included for review. Run paths are examples. The code relies on [Jefferson Lab coatjava](https://github.com/JeffersonLab/coatjava), [CCDB](https://github.com/JeffersonLab/ccdb) and the GROOT fitting tools distributed with the study runtime. Existing code and patch context remain attributable to their respective authors. Local patches describe experimental changes. No upstream acceptance is implied.

HIPO records, numerical calibration tables, database snapshots, third-party source trees, JARs, verification receipts and generated results are excluded. Pack-specific configuration hashes and run checks must be preserved in the original execution environment. Do not replace a running job's source with this review copy or bypass its checks.

The manifest below gives the original archive digests for collaborators with access. Verify the complete archive using `shasum -a 256 filename.zip` before extraction. Restore the original package in its documented run location and use its own setup instructions. The examples in this repository cannot substitute for the complete package.

## Original ZIPs and SHA-256

- `AHDC_GNN_StepB_v1_1.zip`  
  `686d497b362b65d1e4372b53e3aab340a59618d73160ad540fed003e90f0c711`
- `AHDC_GNN_StepC_v1_1.zip`  
  `e3ab58acb16f03772360c0cc0aea10153c7adeb23eced3c972ae8bb2c002fbf5`
- `AHDC_LOO_Corrections_v1.zip`  
  `2b6f5ae9300f8bf3a7e62ae0ee586217d268aa44142788ed1a9acd28d8975c1f`
- `AHDC_LOO_FitStudy_v1.zip`  
  `8d601e0d3bc5d28ff299b5d08096ed491bd082d3e86762a296159aff5e8350d1`
- `AHDC_LOO_T2D_v2_1.zip`  
  `4e94318e0cc722fd981d7ad89bc1d8874f4209bdf17abe5d240da0e2941e6356`
The review copy updates the combined patch digest and file count in both correction manifests. The individual patches and original farm source files are unchanged.
