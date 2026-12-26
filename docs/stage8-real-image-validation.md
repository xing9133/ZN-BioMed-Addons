# Stage 8.1 — empirical image arithmetic and host compatibility
# 真实图像数值验算与上游兼容性

## Evidence tiers / 验证层级

| Evidence | Result | What is NOT established |
|---|---|---|
| Known-answer synthetic checks | 291 assertions across 37 add-ons | biological segmentation accuracy |
| Independent fixture integration | 112 numerical assertions across all 37 | desktop installation or microscopy |
| Actual upstream `addon_core.js` | 37 metadata parsers and result sanitizers; no changed defaults, choice options, labels or names; fixtures accepted | full Electron UI/worker import or file readers |
| Independent synthetic NumPy/SciPy | 180 comparisons over 36 cases | real specimen validity |
| Public real histology, 512×512 | 13 numerical fields + exact binary mask comparison | calibrated pathology evaluation |
| Private rendered fluorescence, 512×512 | BODIPY 26 checks: intensity, area, connected regions and mask across two modes | original-detector intensities, true droplet counts or manual annotation agreement |

Private specimen files, identifiers, hashes and measurements are **not** included in the repository.

## Reproducible checks

Actual upstream source (MIT, not copied into this repository):
[ZN Viewer addon_core.js at 30fa147](https://github.com/shenxicao/zn-viewer/blob/30fa147b1335b56862718922aaaa075a9a80c0cd/src/addon_core.js); Git blob `53dff854a4bf1a77c8dc1f0615c19b3b9e328f97`.
See [upstream API format](https://github.com/shenxicao/zn-viewer/blob/30fa147b1335b56862718922aaaa075a9a80c0cd/addons/FORMAT.md).

Run the optional upstream checks:
```bash
# Supply the pinned upstream source locally (not the full application):
ZN_ADDON_CORE=/path/to/addon_core.js node tests/integration_validation.js
node tests/check_addons.js
python tests/independent_numeric_reference.py
```

Real-image benchmark (developer tools only, not needed to use JavaScript plug-ins):
```bash
python -m pip install numpy scipy pillow
python tests/real_image_validation.py ihc /path/to/ihc.png --mask-out /path/to/new-mask.png
python tests/real_image_validation.py bodipy /path/to/raw-channel.tif --threshold 40 --background 5
```
For BODIPY, the example values 40 and 5 are **illustrations**, not recommended biological settings. Select thresholds and background on controls and predefine them for the experiment, separately from this benchmark. RGB preview is refused by default; opt in with `--allow-rgb-preview --channel 1` only to inspect displayed green pixels, never for publication intensity.

Optional `--annotation /path/to/independent-binary-mask.png` reports Dice, IoU, precision and recall against a same-size binary annotation. Empty denominators are null, not 100%; no automatic passing threshold is assumed. This is pixelwise agreement, not object-level accuracy. Annotation must be drawn independently and blinded when possible.

## Public real IHC case

- Source: scikit-image's [immunohistochemistry example](https://scikit-image.org/docs/stable/api/skimage.data.html#skimage.data.immunohistochemistry), CMMI; colonic glands, FHL2 revealed with DAB and hematoxylin counterstain. Documentation reports no known copyright restrictions. Only link to source; no image is redistributed here.
- Exact file: [v0.23.2 skimage/data/ihc.png](https://github.com/scikit-image/scikit-image/blob/v0.23.2/skimage/data/ihc.png), SHA-256 `f8dd1aa387ddd1f49d8ad13b50921b237df8e9b262606d258770687b0ef93cef`.
- Defaults: 255 white reference for each channel; default normalized H and DAB vectors; mean tissue OD ≥0.06, DAB OD ≥0.2; residual warning >0.2.
- Independent general-purpose SciPy NNLS against the plug-in's two-component analytical nonnegative fit on all unique RGB values; agreement tested across every pixel. No stains tuned against reference data.

| Quantity | Output (illustrative only) |
|---|---:|
| ROI pixels | 262144 |
| Tissue pixels | 260625 |
| DAB-positive pixels | 175548 |
| DAB-positive percentage of tissue | 67.35655% |
| Whole-tissue integrated DAB OD (OD·px) | 205063.71735 |
| Mean fit residual (OD) | 0.08340 |
| High residual tissue (%) | 2.30408 |
| Mask disagreement with independent implementation | 0 / 262144 |

The reference implements the **same defined threshold and stain model**, not the true FHL2-positive compartment. Default white/stain vectors have not been calibrated on this specimen. Neither image scale nor clinical thresholds are inferred.

## Binary masks / 二值掩膜

BODIPY v0.4.1 and IHC DAB v0.1.1 now return a second, unambiguous RGB black/white image in addition to the QC overlay. White is threshold-positive; black is nonpositive/excluded. For multiple overlapping ROIs, the result image is the union, while each table row retains its own ROI denominator. BODIPY mask is independent of object filters/splitting. IHC mask retains threshold-positive pixels even where the colored QC overlay warns about residual fit. Review both images. Export the mask in a lossless format if supported by the host, or use this local benchmark to save PNG. Do not calculate MFI from the mask.

## Next empirical gates / 待完成验收

| Module | Required specimen / comparison |
|---|---|
| BODIPY | original native linear channel, cell/IBA1 contours, controls, independently marked droplets and diffuse area |
| IBA1/CD68 | registered single channels, reviewed IBA1 cell masks, CD68 compartment annotation; separate 2D overlap from 3D localization |
| IBA1/Aβ | plaque and microglia masks, distance calibration, independent ROI review |
| Nuclear/cytoplasmic | DAPI + cell boundary + target, independent cell and nuclear masks, N/C intensity ratio comparison |
| LC3 | LC3 puncta annotated across representative density, tandem red/green/projection controls; no flux from single static endpoint |
| Microglia | isolated cells, manual process skeleton and soma reference, pixel scale |
| Remaining assays | representative source images, blinded annotations or independently measured assay-specific outputs |
| Desktop | actual ZN Viewer installation, import each JS, select channels and ROI, inspect QC, export/batch repeat and compare CSV |

Recommended: compare several representative fields per biological condition, including difficult negatives and high-density cases; keep independent biological-unit IDs. Fix acquisition, background and segmentation settings without tuning to a desired group difference. Report errors/intervals and rejected cases; define assay-specific acceptance criteria before reading comparative outcomes. Stage 8.1 does not claim full empirical acceptance.
