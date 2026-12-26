# Stage 4 · 细胞功能实验 / Cell functional assays

## 4.1–4.2 Transwell migration and invasion
[Published Transwell protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC10335869/) uses representative microscope fields and enumerates stained migrated cells. The same image endpoint applies to invasion through Matrigel; the biological assay conditions differ.

- Choose a native contrast channel; dark for suitable crystal-violet brightfield, bright for fluorescent nuclei. A single selected channel is not color deconvolution. Fixed raw threshold is the preferred comparison setting; Otsu is an exploratory preview only.
- Counts are 8-connected candidate objects, not guaranteed single cells: pores, stain aggregates, debris and touching cells can cause errors. Raw area coverage = thresholded pixels / valid ROI pixels. Filtered area and object count are separate. Green = accepted, orange = rejected. Report count only after manual annotation agreement; for dense images consider validated area endpoint.
- Density = accepted candidates / calibrated ROI area (mm²); missing calibration leaves physical values undefined. Sample representative fields, aggregate by insert and biological replicate; fields are not independent specimens.

## 4.3 Wound healing, single image and registered movie
Inspired by [Suarez-Arnedo et al., PLoS One 2020](https://doi.org/10.1371/journal.pone.0232565). This is a separate implementation and does not reproduce their algorithm or angle correction.
1. Use aligned views with the scratch horizontal or vertical, crop comparable rectangular regions containing both cell banks, and select bright/dark intensity or low local standard deviation. Low-texture segmentation is an initial candidate for phase contrast; uneven illumination, dust, cell-free regions outside the wound or sparse cells can cause errors.
2. Select the largest threshold component overlapping the central search band; flag multiple central candidates, low axial coverage, nearly full ROI and absent central gap. Green = selected component; orange = other foreground. Inspect every mask. Fragmented wound may fail or be underestimated; the candidate area is not known ground truth.
3. Gap area (px²), calibrated area (µm²), and projected mean width = gap pixel area / number of axial scanlines in ROI. Zero-width lines included; width SD uses population denominator. No inclination correction. Prefer consistent orientation.
4. Relative closure (%) = 100 × (A0 − At) / A0. Negative results are preserved. A zero/invalid baseline or QC failure yields an undefined closure. No foreground can be treated as zero only after explicit user confirmation; with movie mode this setting applies to all frames, so inspect the entire time series. Do not interpret disappearance of a candidate alone as closure.
5. Separate 0h/24h images: run single-frame plugin with baseline=0 first; enter that known same-field A0 in px² on the follow-up. One baseline per one ROI. Match calibration, fields, orientation and parameters. The addon cannot verify registration or baseline provenance.
6. Time-lapse movie: use the registered sequence and fixed ROI, frame 1 is A0, time in seconds if valid metadata, otherwise frame number. No external file or across-file automatic pairing. Flagged frames do not enter a complete plot. Multi-ROI time courses are measured separately. Use fixed threshold for comparisons; Otsu may differ across frames.
7. Scratch closure may reflect both migration and proliferation; do not call it migration speed without appropriate controls.

## 4.4 Clonogenic assay
[Franken et al., Nat Protoc 2006](https://doi.org/10.1038/nprot.2006.339) defines a colony by at least 50 cells. The addon counts size-filtered connected components, not constituent cells. Calibrate object area against actual manually assessed colonies, exclude well rim and artifacts, inspect touching colonies. Raw area coverage remains separate from accepted-object coverage. Plating efficiency = colonies counted / viable cells seeded; surviving fraction = treated plating efficiency / control plating efficiency. Denominators depend on actual experimental records and are not guessed by the addon.

## 4.5 Cell morphology (do not duplicate upstream)
1. Import masks or draw one ROI per cell (e.g. Cellpose, StarDist, Fiji).
2. Run cell-roi-qc.js: green accepted for review, orange flagged, magenta overlap. It does not edit regions or auto-exclude. Verify disconnected masks / overlap / clipped objects.
3. Use upstream [object-shapes.js](https://github.com/shenxicao/zn-viewer/blob/main/addons/object-shapes.js), choose drawn/imported regions. It includes area, perimeter, ellipse axes, circularity, solidity and Feret. Refer to the upstream measurement conventions.

## 4.6 Batch and quality assurance
Use ZN Viewer's native folder runner with a fixed calibrated threshold and the same assay settings after mask inspection. For single-frame scratch baseline values varying by field, use separate matched runs or export and join by an explicitly verified field/time identifier; never use one arbitrary baseline for all images. Compare against blinded manual counts/annotation and Fiji using genuine microscopy images. Neither local known-answer tests nor GitHub CI establish empirical accuracy.
