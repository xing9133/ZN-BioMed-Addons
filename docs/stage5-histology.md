# Stage 5 · 组织学专项 / Histology add-ons

## Image input, denominator and calibration / 输入、分母与校准

- Use the actual transmitted-light RGB acquisition (or polarized RGB for the dedicated PSR mode). These add-ons expect three distinct native channels ordered according to your selection. Do not interpret fluorescence merge colors as chromogenic stain. If ZN Viewer cannot expose three native planes, split the original RGB in Fiji and import a matching multichannel file; verify channel order and bit depth. Actual host import has not yet been verified.
- White references R/G/B are raw per-channel values from a blank illuminated area or calibrated acquisition; defaults 255 are illustrative for 8-bit. Use actual bit depth/white values, no automatic per-image contrast normalization. Camera gamma, scanner processing and saturation affect optical density; do not label the result absolute chemical concentration.
- For transmitted light, OD = -ln(max(raw, 1)/white), clipped at zero. A raw signal at/below 1 or above white reference is flagged as a fraction of ROI pixels. Correct scanner acquisition and calibrate before reporting.
- Auto tissue mode uses thresholded mean RGB OD to approximate tissue and removes white background, but pale tissue, edema, lumens, bubbles and artifacts can be misclassified. Prefer a manually verified tissue mask around actual tissue, not the whole rectangular field. In Drawn tissue ROI mode all ROI pixels enter the denominator; exclude tears, empty spaces and artifacts by mask geometry. Separate ROIs are separate summaries, not independent biological replicates.
- All thresholds and hue ranges are initial examples only. Inspect overlays using negative/positive controls, then lock acquisition, stain references, and thresholds across comparison groups. Areas in µm² require verified pixel calibration; fractions do not.

## 5.1 H-DAB IHC
Method inspired by [Ruifrok & Johnston, 2001](https://pubmed.ncbi.nlm.nih.gov/11531144/) and [QuPath stain vector calibration](https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html). We independently implemented nonnegative least squares with two unit vectors (hematoxylin and DAB), not the three-stain inverse or a clone of Fiji/QuPath. Evaluate feasible two-variable solution and both axes for the smallest residual. Default vectors from the QuPath H-DAB tutorial are editable; use representative single stain and background controls. Residual magnitude indicates unmodeled colors, not proof of correct separation.
- Positive area fraction = count(DAB OD >= threshold within tissue) / tissue pixels × 100.
- Positive mean OD = sum fitted DAB OD of positive pixels / positive pixels.
- Tissue mean DAB OD = fitted DAB OD total / tissue pixels.
- Positive IOD = sum fitted DAB OD of positive pixels (OD·px); whole-tissue IOD = sum fitted OD across tissue. Both are relative optical quantities, not raw grayscale integrated density. If zero positive pixels, positive mean is undefined and positive sum is zero.
- QC green positive, gray tissue, black excluded, magenta high-residual pixels. Residual warnings do not silently remove pixels.

## 5.2 H-score
[QuPath intensity classifications](https://qupath.readthedocs.io/en/stable/docs/concepts/classifications.html).
One verified ROI per actual target cell or selected compartment (nucleus, cytoplasm, membrane, whole cell). Select correct compartment and confirm manual or externally segmented masks; do not mix cell types. Threshold mean fitted DAB OD into 0,1+,2+,3+, then H-score = 100 × (n1 + 2n2 + 3n3)/accepted cells (0–300). Overlap, disconnected and optionally image-border masks excluded, with explicit reason; high residual/intensity floor flagged for review. Accepted-cell denominator and rejected counts visible. No automatic cell boundaries or clinical scoring. For automatic nuclear segmentation use separate validated masks. Never use positive tissue area as cell count.

## 5.3 Oil Red O
[Digital Image Analysis for Oil Red O droplet size](https://pubmed.ncbi.nlm.nih.gov/24120410/). Adjustable HSV red hue interval with wrap at 360°, saturation and value constraints. Measure raw positive area fraction; suitable starting point for sheets/aggregates without pretending a connected region is one droplet. Use tissue/cellular mask as denominator. RGB mean OD columns are generic optical proxies, not ORO-isolated OD. Red artifacts may be included.

## 5.4 Masson trichrome
[Color thresholding morphometric analysis](https://doi.org/10.1111/srt.12776). Calibrate blue or green hue range for actual reagent variant; default targets blue. Green protocols require adjustment, and hematoxylin or blue artifacts can confound. Report candidate collagen area / verified tissue area, not a histopathology fibrosis grade. Compare with color-deconvolution-based Fiji or pathologist annotation.

## 5.5 Picrosirius Red (PSR)
[Picrosirius red staining and collagen orientation](https://pubmed.ncbi.nlm.nih.gov/25023614/). Two distinct workflows: brightfield colored red candidates (HSV); polarized brightness/saturation mask within a matched registered brightfield tissue mask. Black in polarized images may be non-birefringent tissue; do not use automatic brightfield OD denominator for polarization. Polarized OD columns undefined. Color does NOT identify collagen I vs III; orientation, birefringence, packing and exposure matter. Same polarization conditions and orientation required.

## 5.6 H&E
Two-vector H/E OD nonnegative fit using editable hematoxylin/eosin vectors. Threshold H and E independently; overlap explicitly counted. Filter 8-connected H-positive objects by area. Dense touching nuclei can merge, fragments can split; no automatic histopathology grading, inflammatory cell identification or diagnosis. Green accepted nuclei, orange rejected, pink eosin, gray tissue. Compare with verified nuclear annotation.

## 5.7 PAS
[Renal PAS mesangial area example](https://pmc.ncbi.nlm.nih.gov/articles/PMC10964613/). HSV magenta candidates, not chemical-specific concentration or automatic mesangial compartment. For glomerular analysis select verified tuft ROI, and validate separation of nuclear and non-mesangial PAS-positive structures; generic PAS area is not a mesangial expansion grade.

## Validation / 验证
Local synthetic known-answer checks and integration fixtures (including orthogonal synthetic vectors, white background, HSV colors, H-score categories) verify formulas and output shapes, not biological segmentation accuracy. Verify actual desktop import, then compare blinded real fields with Fiji/QuPath and manually annotated masks. Report error, failure modes and biological replicate aggregation.
