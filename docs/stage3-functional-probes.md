# Stage 3 功能探针：方法依据和使用边界

All four additions are original independent JS implementations, not ports of third-party source code. Threshold values are illustrative raw detector units, not universal biological cutoffs. Use representative controls and lock acquisition and segmentation settings before batch measurements.

| 插件 | 方法依据 | 输出及分母 | 质控与风险 |
|---|---|---|---|
| Live-dead | [Thermo Fisher NucBlue Live + PI application note](https://documents.thermofisher.com/TFS-Assets/LSG/Application-Notes/Countess-II-FL-Viability-AppNote.pdf) | PI/SYTOX-positive and negative nuclei / accepted total nuclei | Red positive; green negative; gray excluded. Does not support Calcein-AM/PI cell pairing; use an appropriate total nuclear stain in live cells. PI-negative does not prove viability; touching nuclei can merge. |
| γH2AX | [Sci Rep 2024](https://doi.org/10.1038/s41598-024-71443-x); [Fiji protocol](https://www.bio-protocol.org/en/bpdetail?id=5421&type=0) | Count size-filtered 8-connected foci only within a nuclear mask; focus-per-nucleus and positive rate use scorable nuclei; high coverage separately | Blue nuclear mask, green accepted foci, purple rejected objects, orange high-coverage nuclei. High coverage flag is not validated pan-nuclear staining. Foci do not directly count DNA breaks. |
| MitoTracker | [MiNA, Valente et al. 2017](https://doi.org/10.1016/j.acthis.2017.03.001); [Zhang-Suen thinning](https://doi.org/10.1145/357994.358023) | Footprint, 2D skeletal edge lengths (anisotropic pixel scaling if available), endpoint and junction candidates, isolated and connected components, cycle rank | Dark green footprint; green skeleton; red junctions; brown rejected objects. Small erased components are restored as a single pixel and counted. Junction clusters approximate, not MiNA branches. Projection overlap and potential-sensitive dyes can bias morphology. |
| LysoTracker | [Thermo Fisher Molecular Probes Handbook section 12.3](https://scmsadmin.thermofisher.com/us/en/home/references/molecular-probes-the-handbook/probes-for-organelles/probes-for-lysosomes-peroxisomes-and-yeast-vacuoles.html) | Whole ROI raw MFI, corrected MFI, signed corrected IntDen, positive area and object candidates | Green accepted objects; orange rejected objects; burden independent of size filters. Stain depends on acidity, loading and acquisition, not absolute lysosome count/mass/pH. |

## Validation sequence / 验证顺序

1. Verify ZN Viewer import and original 8/16-bit channel selection; inspect QC masks.
2. Use independent manually annotated controls and Fiji/CellProfiler comparisons; report error, disagreement and failure cases.
3. For MitoTracker, compare matched binary masks and calibrated lengths with Fiji Analyze Skeleton/MiNA; do not assume matching branch definitions.
4. For touching nuclei, crowded foci or dense tissue, prefer validated external masks or manual audit. Current automatic nuclear segmentation does not separate touching nuclei.
5. Use independent biological replicates; avoid treating individual nuclei or foci as independent animals.
