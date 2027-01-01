# Stage 8.4a — actual ImageJ reference comparison

## Evidence / 验证层级
This is a direct invocation of the published ImageJ 1.54p Java library, not a simulated ImageJ pipeline or a translation of its source. ImageJ is the core of Fiji; Fiji extensions (Analyze Skeleton, Sholl, Coloc 2), CellProfiler and QuPath were **not** executed. No assay-specific biological segmentation or desktop import is certified.

Downloaded and executed locally:
- ImageJ 1.54p: https://repo.maven.apache.org/maven2/net/imagej/ij/1.54p/ij-1.54p.jar
- SHA-256: `2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20`
- Official sample: https://imagej.net/ij/images/FluorescentCells.zip (listed in ImageJ's Open Samples; see https://github.com/imagej/ImageJ/blob/master/IJ_Props.txt and https://imagej.net/imaging/colocalization-analysis).
- Archive SHA-256 `38507fab9787016fad6204239fb0e56437e7513f57d362cec644cd363faadda7`; extracted TIFF SHA-256 `f5ddbfc9556b169355c55807db4804c780d547c91ba40ba6ddb4969842e330ea`.
- 512×512, three 8-bit indexed channel planes, ImageJ composite TIFF header. Plane indices 0 and 1 read without applying palette or display scaling; independent reference opens the same unmodified grayscale arrays. Neither the sample nor ImageJ binary is redistributed in this repo. The source sample is a generic fluorescence proxy, NOT IBA1, CD68, Aβ, lipid droplets or LC3 biological reference.

## Methods
Actual ImageJ APIs: `ThresholdToSelection.convert`, `ImageProcessor.fill(Roi)`, `ImageCalculator` AND, `ImageStatistics.getStatistics` with ROI for mean intensity, `ParticleAnalyzer` with minimum one pixel/no maximum, `BinaryProcessor.skeletonize`. References: https://imagej.net/ij/developer/api/ij/ij/plugin/filter/ThresholdToSelection.html ; https://wsr.imagej.net/ij/docs/guide/146-30.html .

Integer threshold is strictly greater than t (ImageJ inclusive lower bound t+1). No watershed, no edge exclusion, no size filtering beyond >=1 pixel. Background correction uses the same explicit constant (signed values preserved); integral is pixel count × (mean-background); calibrated area is count × specified sx × sy. Pixel sizes are chosen test parameters, not verified specimen calibration. Masks compared exactly, not only by aggregate count. Empty denominator results are undefined.

## Executed results

| Case | Checks | Status |
|---|---:|---|
| Public fluorescence, raw planes 0/1, threshold 100/100, background 5 | 62 | PASS |
| Synthetic uint16: diagonal contact, hole, threshold equality | 62 | PASS |
| Synthetic empty A | 62 | PASS |
| Synthetic empty B | 62 | PASS |
| Synthetic isolated N/C compartments | 7 | PASS |
| Synthetic interior straight-line skeleton | 1 | PASS |
| **Total** | **256** | **PASS locally** |

Illustrative public sample, at the preselected threshold and test calibration (0.5×0.8 µm per pixel):

| Output | ZN candidate | ImageJ |
|---|---:|---:|
| Plane A positive pixels | 28080 | 28080 |
| Plane B positive pixels | 34409 | 34409 |
| Intersection pixels | 6070 | 6070 |
| A connected-region candidates | 597 | 597 |
| B connected-region candidates | 200 | 200 |
| Intersection area (test units µm²) | 2428 | 2428 |
| A raw field mean | 46.4030303955 | 46.4030303955 |
| A positive mean | 141.3697649573 | 141.3697649573 |
| B corrected mean within A | 63.0282051282 | 63.0282051282 |

Mask equality is exact for tested fixed thresholds; it does not establish optimal thresholds, biological segmentation, specificity, or percent accuracy. No numerical tolerance inflation or parameter tuning to force agreement. LC3 reference validates **total** red connected candidates and class-mask union, not individual dual/ambiguous classifications; those have separate synthetic SciPy tests. N/C reference uses independently defined synthetic compartments and validates arithmetic; it does not validate cell-boundary detection. Skeleton reference is one simple line, not branch count, Sholl, or algorithm equivalence on thick structures. Aβ distance has prior SciPy test, not an ImageJ distance-transform test here.

## Reproduction
Download the exact two sources above; unzip the TIFF. Java 17+ JDK, Node, numpy, scipy, pillow required for benchmark only (not for ZN plugins).
```bash
python tests/imagej_crosscheck.py --jar /path/ij-1.54p.jar --sample /path/FluorescentCells.tif
```
Hashes are verified before executing. GitHub Actions separate `imagej-reference` job downloads the pinned assets and executes the same test. Results are generated during test; no external datasets, personal data or binaries committed.

## Remaining
Stage 8.4b: matched Fiji extensions, CellProfiler object segmentation and QuPath stain-separated tissue ROIs; distinguish differing algorithm definitions from errors. Use assay-specific native data and independent annotations for valid segmentation accuracy. Stage 8.5: batch/CSV and real ZN Viewer desktop verification. No release acceptance claim.
