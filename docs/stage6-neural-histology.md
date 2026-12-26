# Stage 6 · 神经组织专项 / Neural histology

## 6.1 Nissl / 尼氏染色
[Example of morphology-based neuron identification](https://pmc.ncbi.nlm.nih.gov/articles/PMC5906714/). Native RGB, adjustable HSV stain threshold, explicit anatomical ROI, 8-connected size/edge-filtered profile candidates, candidate density per calibrated mm². Nissl also stains glia and other cellular structures; counts are 2D profiles not verified neuron numbers. Use blinded morphology/NeuN validation or appropriate design-based stereology for total neuron count. Green accepted, orange rejected; density based on actual ROI area. Do not interpret as a survival rate without verified denominators.

## 6.2 TTC / 脑梗死及水肿校正
[Indirect correction example](https://pmc.ncbi.nlm.nih.gov/articles/PMC6126140/) and [Swanson et al. 1990](https://pubmed.ncbi.nlm.nih.gov/1689322/).
1. One image per matched coronal slice, verify pixel size and representative slice interval in mm.
2. Draw ROIs named exactly `ipsi` and `contra` for ipsilateral and contralateral tissue. They cannot overlap. Draw one or more lesion ROIs named `infarct`, `infarct/1` etc., entirely within ipsi. Union lesion mask removes duplicates. Explicitly confirm zero only when no lesion verified.
3. Pale RGB preview uses low saturation and high brightness in ipsi. It is a candidate only: normal white matter, tears and glare may be pale. Review and trace verified lesion ROIs for reporting. Other ROI labels ignored. Gray ipsi, blue contra, yellow lesion.
4. Direct fraction = lesion / ipsi × 100. Indirect corrected area = contra − (ipsi − lesion). Corrected fraction = corrected area / contra × 100. Edema fraction = (ipsi − contra) / contra × 100. Negative correction is retained and must be reviewed; no forced zero.
5. Physical areas in mm² only if calibrated. Each contribution = area × actual represented slice interval; sum all appropriate slices per animal. Corrected volume fraction = sum corrected volume / sum contra volume, not mean of slice percentages. Single slice is not a whole-brain volume. Match sampling plane/interval and protocol.

## 6.3 Golgi / 树突骨架
[Golgi protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608494/); [Zhang–Suen thinning](https://doi.org/10.1145/357994.358023).
Select isolated neuron ROI and original dark (or bright binary-mask) threshold; green skeleton, red junction candidates. 2D padded thinning, diagonal shortcut suppression, anisotropic length calibration; graph paths link non-degree-2 vertices, closed loops represented separately, direct junction-to-junction links reported. Junction clusters approximate and internal links not biological branch orders. Inspect soma, spines, overlap, clipped processes, and threshold; no 3D reconstruction, soma segmentation or validated dendrite-vs-axon classification. Use original ZN Viewer Sholl add-on after verifying the soma center and segmentation rather than duplicating its radial analysis.

## 6.4 Dendritic spine density / 树突棘
[Golgi-Cox and Lucifer yellow spine density analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC9420811/). Draw calibrated line segments along each in-focus dendrite using Measure tool. Name `D1/seg1`, `D1/seg2`, etc. Draw one verified small ROI per spine, named `D1/spine1`, `D1/spine2`, etc. Same prefix associates spine with traced dendrite. Confirm complete marking (including truly zero-spine dendrites). Trace segments must not overlap: exact duplicate lines and overlapping spine masks rejected; partial overlapping line segments or incorrectly assigned/omitted marks require manual inspection. Density = spine count / calibrated traced length × 10, reported per 10 µm. 2D projected length only. No automatic spine detection/classification, no claim to reconstruct hidden spines. Match magnification, anatomical sampling, focus and segment selection.

## 6.5 Fluoro-Jade C / 神经变性
[Schmued et al., Brain Res 2005](https://pubmed.ncbi.nlm.nih.gov/15713273/). Single fluorescent channel threshold, anatomical ROI, raw and background-corrected MFI, signed corrected IntDen, positive area and size-filtered profile candidates. FJC can label cell bodies and processes, so fluorescence profiles require manual identification, not a proof of a death mechanism or definitive cell number. Green accepted, orange filtered; raw positive area independent of filtering.

## 6.6 LFB / 髓鞘染色
[Myelin quantification in white matter pathology](https://pmc.ncbi.nlm.nih.gov/articles/PMC8657470/). Native RGB and adjustable blue HSV threshold. Verified white-matter ROI includes pale or demyelinated tissue (otherwise denominator bias); exclude non-tissue, vessels and tears. Relative blue burden/coverage and generic RGB OD proxy, not absolute myelin concentration, axonal g-ratio or proof of remyelination.

## 6.7 Multi-region / 脑区汇总
Draw/import named anatomical ROIs: CA1/1, CA1/2, CA3/1, DG/1, cortex/1 etc. User supplies labels; no automatic brain atlas mapping. Union masks within each prefix to avoid repeated pixels; different-label overlap fails explicitly. Output per ROI and area-weighted grouped MFI, background corrected IntDen, positive coverage. Single frame only; combine fields/slices within individual animals based on actual sample IDs. Do not treat fields or ROI labels as independent biological replicates.

## Validation
Node synthetic checks and integration fixtures verify arithmetic, topology examples, and output shape only. Actual microscope image accuracy and ZN Viewer desktop integration (including line naming and RGB import) remain to be validated. Compare against independently annotated sections and Fiji/QuPath/validated tracing tools, not desired group trends. All thresholds are initial examples to be fixed by controls.
