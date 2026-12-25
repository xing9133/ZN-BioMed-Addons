# Stage 2 scientific validation matrix / 科研算法验收矩阵

**Status: In progress, NOT scientifically validated / 进行中，尚未完成真实图像验收.**

## Completed automated checks
- `node tests/check_addons.js`: metadata, duplicate IDs, native JS syntax and embedded numerical self-checks.
- `node tests/integration_validation.js`: independent hand-calculated cross-addon fixtures, 7 add-ons and 14 assertions; verifies each output table's column width and each RGB image's buffer length.
- Added GitHub Actions CI for both suites. A green CI run is **not** a real-microscopy accuracy claim.
- BODIPY and LC3: optional marker-controlled Euclidean-distance watershed. Synthetic two-overlapping-disc case: 1 connected region without split, 2 candidate regions with split. BODIPY total positive burden unchanged.
- Three-channel N/C: optional distance-seeded nuclei split; candidate cytoplasm still needs visually continuous cell-body stain.
- IBA1/Aβ: calibrated 2D plaque distance bands; not 3D phagocytosis.
- Microglia morphology: preliminary skeleton-based Sholl graph-edge crossings around *foreground centroid proxy* rather than true soma center. **Do not treat as Fiji-equivalent Sholl counts.**

## Required real microscopy studies before production release
| Module | Representative real image inputs | Independent reference | Acceptance evidence |
|---|---|---|---|
| BODIPY | isolated droplets, touching droplets, aggregates, diffuse signal, 8/12/16-bit | Fiji threshold and particle analyzer; blinded manual masks | mask Dice/IoU, object matching F1, count bias, MFI equality |
| Filipin | weak/strong fluorescence, empty fields, saturated acquisitions | Fiji Measure with identical ROI/background | raw and corrected MFI/IntDen, saturation metadata correctness |
| N/C | DAPI + continuous cell-body marker + target; sparse phalloidin controls | CellProfiler Primary/Secondary/Tertiary objects plus manual cell masks | nuclei matching, cell masks Dice, N/C Bland–Altman |
| IBA1/CD68 | tissue areas, cytoplasmic puncta, dense cells | Fiji masks and overlapping areas | overlap coefficient, mask Dice; no engulfment claims |
| IBA1/Aβ | multiple plaque sizes, dense plaques, ROI boundaries | Fiji plaque particles + Euclidean distance transform | plaque count matching, distance band deviation in µm |
| Tandem LC3 | red-only, yellow, close pairs, bleed-through | manual puncta + Fiji object colocalization | red/dual F1, channel registration and bleed-through controls |
| Microglia | single isolated ramified cells, reactive amoeboid cells, clumps | Fiji AnalyzeSkeleton + Sholl and manual soma markers | graph topology, length error, actual soma center sensitivity |

## SOP for independent comparison
1. Preserve the raw file, channels, metadata and microscope acquisition settings. Do not quantify annotated RGB screenshots.
2. Fix ROIs and segmentation thresholds before reviewing group labels; preserve pixel size and bit depth.
3. Annotate a disjoint subset of images by at least two reviewers, recording inter-rater agreement.
4. Run the plugin and Fiji/CellProfiler **with identical ROI/masks** first to isolate arithmetic errors. Then compare independently generated segmentation masks.
5. Record TP, FP, FN, IoU/Dice, signed object count error, absolute/relative MFI error, and per-image exception count.
6. Stratify failures by staining pattern, saturation, clumping and scale; inspect masks and log algorithm version + parameters.
7. For batch trials, verify output columns, empty regions, no ROI, touching image edges, invalid channels, float raw planes, large images, repeated ROIs, and failures without corrupting source data.
8. Test importing each standalone addon into real ZN Viewer desktop via Ctrl+K and running single file + folder batch. This has **not** been performed in this environment.

## Current blockers
- No approved real-image test set and manual reference masks are present in this repository.
- Fiji/CellProfiler were not run alongside the plugins on common real microscope raw images.
- No real ZN Viewer desktop import/batch test has been completed.
- Approximate center Sholl and seed split require robust instance-specific validation; parameters should not be tuned to make experimental hypotheses appear true.

References:
- [scikit-image watershed](https://scikit-image.org/docs/stable/auto_examples/segmentation/plot_watershed.html)
- [Fiji AnalyzeSkeleton](https://imagej.net/plugins/analyze-skeleton/)
- [ImageJ Sholl](https://imagej.github.io/imagej-wiki-static/Sholl_Analysis.html)
- [CellProfiler](https://cellprofiler.org/)
