# Stage 8.2–8.3: overlap, nuclear/cytoplasmic, LC3 and microglia

## Evidence and scope

37 add-ons; 311 embedded known-answer checks; 112 integration assertions; upstream metadata and result validation for all 37. Stage 7 independent synthetic 180 comparisons retained. Stage 8.1 real-image arithmetic tests remain historical (40 checks on two images, not assay-specific ground truth).

New independent synthetic regression (executed):
- Overlap: eight actual 16-bit **synthetic** TIFF CLI runs, 212 comparisons; random signals, threshold equality, empty IBA1 or Aβ/CD68 masks, anisotropic pixel sizes. NumPy intersection and SciPy EDT/8-connected components.
- LC3: 12 randomized arrays, 96 comparisons; SciPy 8-connectivity independently checks accepted dual/red/ambiguous/rejected categories and three binary masks. Split disabled for this reference; optional split covered by prior known-answer tests.
- N/C: 12 isolated two-cell arrays, 180 comparisons; independently labeled disjoint cell foreground, raw signal means, valid counts and unassigned pixels. This is not validation of touching-cell boundary accuracy.
- Microglia: 3 analytical graph cases, 21 comparisons; horizontal and diagonal lines, disconnected edge-touching foreground; calibrated graph length, endpoints and masks. This does not validate complex branching or Sholl agreement with Fiji.

Run: `python tests/stage83_regression.py` (NumPy, SciPy, Pillow and Node). Added to GitHub Actions. Total 509 new reference comparisons. No original IBA1/CD68 or IBA1/Aβ microscopy channels available in this run. No empirical segmentation or manual-annotation agreement is claimed.

## Plugin outputs and limits

- IBA1/CD68 v0.2.0, IBA1/Aβ v0.3.0: calibrated areas and 3 independent binary masks. White pixels represent threshold-positive regions or intersections; images are union across ROIs, table rows per ROI. Equal-to-threshold pixels remain negative. No proof of intracellular uptake. Aβ distance measures positive pixel centers within ROI; no plaque means no finite distance.
- N/C v0.3.1: candidate preview plus included-cell nuclear and cytoplasmic binary masks (union across ROIs), count of unassigned foreground and unassigned nuclear pixels. Excluded ratio-invalid cells do not appear in binary masks; ratio requires positive corrected cytoplasmic mean and nonnegative nuclear mean. The foreground seed is still threshold-based, not CellProfiler Propagation. Cell membrane-only staining may not delineate a filled cell. Review all candidate cells, not only valid cells; report exclusion counts.
- LC3 v0.3.1: class-specific binary masks, finite raw pixel and threshold checks. Green-only objects are not counted. Ambiguous and rejected candidates must be reported; static puncta alone cannot establish flux. Class masks are union across ROIs; for non-overlap between classes use a single or nonoverlapping ROI set.
- Microglia v0.3.1: foreground and skeleton binary masks, number of foreground components and ROI-boundary warning. Interpret only isolated reviewed single-cell ROIs; verified soma masks optional. Boundary contact or multiple foreground components should be reviewed, not silently interpreted as a single whole cell. Sholl is a graph-edge approximation; no independent Fiji Sholl validation yet.

## Real data gate

Use registered, original grayscale planes from the microscope (not a display RGB merge). Calibrate thresholds and pixel sizes independently on controls. Record acquisition settings, ROI conventions, any manual labels and biological replicate IDs. Run:
```bash
python tests/overlap_real_validation.py cd68 IBA1.tif CD68.tif --ta 100 --tb 100 --bg 0 --um 0.5 0.5
python tests/overlap_real_validation.py abeta IBA1.tif Abeta.tif --ta 100 --tb 100 --bg 0 --um 0.5 0.5 --radius 10
```
Numbers above are illustrative only. Optional `--annotation IBA1_mask.png target_mask.png intersection_mask.png` for independently drawn, same-size masks. No automatic Dice acceptance threshold. Alignment must be confirmed separately. Compare N/C and LC3 to cell-/object-level manual annotations; compare microglia skeletons with Fiji Analyze Skeleton/Sholl on matched ROI and conventions. Record unresolved disagreements. Actual Windows ZN Viewer import/export and batch UI still pending.
