# Scientific method and validation policy / 科学算法依据与验收规范

Status: design and synthetic checks only; real-image validation pending.

## References and implementation boundaries

- BODIPY: [Lipid droplet quantification based on iterative image processing (2019)](https://www.jlr.org/article/S0022-2275%2820%2931064-6/fulltext); [Automated Lipid Droplet Quantification System using CellProfiler (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7533149/); [BODIPY protocol](https://doi.org/10.17504/protocols.io.q26g74xqqgwz/v1). Existing v0.1.0 implements raw ROI intensity, thresholding and connected components, NOT the published iterative detector or local maxima detector. Connected components are candidates, not validated droplet counts. Future detector must be benchmarked separately. Do not apply droplet size/edge exclusions to total lipid burden by default.
- Filipin: existing v0.1.0 implements generic raw intensity measurement and thresholding, not a validated cholesterol-specific assay. Dedicated biological-method literature review pending. No absolute cholesterol mass inferred.
- Nuclear/cytoplasmic ratio: [CellProfiler 2006](https://doi.org/10.1186/gb-2006-7-10-r100), [IdentifySecondaryObjects manual](https://cellprofiler-manual.s3.amazonaws.com/CPmanual/IdentifySecondaryObjects.html). Planned nucleus-seeded foreground-constrained segmentation using a separate cell-body stain. Any simplified JS implementation must be labeled as such, not claimed equivalent to CellProfiler Propagation without numerical comparison.
- LC3: [Klionsky et al. 2021, fourth edition](https://doi.org/10.1080/15548627.2020.1797280). Detect red and green objects in separate raw channels, match with calibrated spatial tolerance, report dual-positive and red-only candidates. No claim of complete flux from static puncta counts.
- IBA1/CD68 and IBA1/Aβ: specific biological protocols and reference implementations still to be reviewed. Two-dimensional overlap is not proof of intracellular uptake.

## Required validation gates

1. Record reference, exact algorithm variant, formulas, units, parameters, exclusions and limitations. Distinguish reference inspiration from ported implementation.
2. Hand-computed fixtures: empty images, constant images, known masks, background subtraction, 8/16-bit intensities, ROI boundaries, touching objects, missing calibration. Fail on non-finite results except explicitly undefined measurements.
3. Independent implementation comparison (ImageJ/Fiji or CellProfiler or scikit-image), same masks and raw pixels; record software version and settings.
4. Real images: legally usable raw images across sparse, dense, low signal and high background cases; blinded manual annotations; separate tuning and held-out validation sets. Report Dice/IoU, object precision/recall, count errors and intensity agreement as applicable. No universal accuracy claim.
5. Test actual ZN Viewer import, output and folder batch processing. Record host version. Synthetic checks alone do not establish host compatibility.
6. Freeze parameters before group comparison; retain raw data and QC masks; use biological replicates for inference.

## Known issues requiring review in v0.1.0

- Saturation detection based on array byte width is unreliable for Float32 raw pixels and effective detector bit depths (e.g. 12-bit stored as 16-bit). Report saturation only with known detector ceiling or user-supplied ceiling.
- Darkest 2% background is a heuristic, not a universal background estimate; prefer cell-free background ROIs or a calibrated fixed value.
- Default threshold 100 is not portable across bit depths or acquisitions.
- Connected-region filters can change positive area; separate total positive burden from object-specific exclusions.
- No true per-cell segmentation in the first two plugins.
- No real-image or actual desktop import validation yet.
