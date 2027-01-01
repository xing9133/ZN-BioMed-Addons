# ZN BioMed Addons · 生物医学科研图像分析插件库

独立的 [ZN Viewer](https://github.com/shenxicao/zn-viewer) 科研专项 JavaScript 插件库。**ZN Viewer 是独立上游项目，本仓库不是其官方插件包。**

Independent experimental add-ons for ZN Viewer. **This repository is not affiliated with or endorsed by the ZN Viewer maintainers.**

## 安装 / Installation

1. 安装或打开 ZN Viewer 2.8.6 或兼容版本。
2. 在本仓库 `addons/` 内选择对应的 `.js` 文件，点击 GitHub 的 **Raw → Save as**（或下载仓库 ZIP）。
3. 在 ZN Viewer 使用 **Find a function** (`Ctrl+K`) → **Paste an add-on** 粘贴插件源代码；或使用软件的 **Write an add-on / Open folder** 等导入个人插件功能。
4. 选择原始荧光图像的通道，先在少量代表视野中检查分割叠加图、背景、阈值和饱和比例，再对同一实验条件的图像批量处理。

Only import code you trust. ZN Viewer runs custom add-ons in an isolated worker; it does not provide external Python, network, or arbitrary file access.

## 插件 / Add-ons

| 文件 / File | 显示名称 / Display name | 功能 / Outputs | 状态 / Status |
|---|---|---|---|
| [bodipy-lipid-analysis.js](addons/bodipy-lipid-analysis.js) | BODIPY脂质负荷与脂滴分析 / BODIPY Lipid Analysis | Whole-ROI MFI, corrected MFI/IntDen, area, optional seeded droplet split | v0.4.1 candidate |
| [filipin-cholesterol.js](addons/filipin-cholesterol.js) | Filipin游离胆固醇荧光定量 / Filipin Cholesterol Fluorescence | Whole-ROI MFI, corrected IntDen, positive area | v0.2.0 candidate |
| [nuclear-cytoplasmic-precision.js](addons/nuclear-cytoplasmic-precision.js) | 核质比 / N/C ratio | Three-channel nuclear/cytoplasmic MFI ratio | v0.3.1 candidate |
| [iba1-cd68.js](addons/iba1-cd68.js) | IBA1/CD68 | 2D overlap and CD68 signal within IBA1 mask | v0.2.0 candidate |
| [iba1-abeta.js](addons/iba1-abeta.js) | IBA1/Aβ | Overlap, plaque candidates, distance bands | v0.3.0 candidate |
| [tandem-lc3.js](addons/tandem-lc3.js) | 双荧光LC3 / Tandem LC3 | Red-only and red/green object candidates | v0.3.1 candidate |
| [microglia-morphology.js](addons/microglia-morphology.js) | 小胶质细胞形态 / Microglia morphology | Preliminary skeleton and radial crossing analysis | v0.3.1 candidate |
| [jc1-ratio.js](addons/jc1-ratio.js) | JC-1膜电位 / JC-1 ratio | Corrected red/green ratio | v0.1.0 candidate |
| [c11-bodipy-oxidation.js](addons/c11-bodipy-oxidation.js) | C11-BODIPY氧化 / C11-BODIPY oxidation | Corrected green/red ratio | v0.1.0 candidate |
| [oxidative-probe.js](addons/oxidative-probe.js) | ROS/MitoSOX | Relative fluorescence and burden | v0.1.1 candidate |
| [multimarker-nuclei.js](addons/multimarker-nuclei.js) | 多标记核阳性 / Multi-marker nuclei | EdU/Ki67/TUNEL, double-positive nuclei | v0.2.0 candidate |
| [live-dead.js](addons/live-dead.js) | 活死细胞核计数 / Live-dead nuclear counting | Total + PI/SYTOX-positive nuclei | v0.1.0 candidate |
| [gamma-h2ax.js](addons/gamma-h2ax.js) | γH2AX核内斑点 / γH2AX nuclear foci | Foci per scorable nucleus, high coverage flag | v0.1.0 candidate |
| [mitotracker-network.js](addons/mitotracker-network.js) | 线粒体网络 / MitoTracker network | Footprint, skeleton length, components, junctions | v0.1.0 candidate |
| [lysotracker.js](addons/lysotracker.js) | 酸性细胞器 / LysoTracker acidic organelles | Raw/corrected fluorescence, area, object candidates | v0.1.0 candidate |
| [transwell-migration-invasion.js](addons/transwell-migration-invasion.js) | Transwell迁移与侵袭 / Transwell migration and invasion | Cell candidates, stain coverage, density | v0.1.0 candidate |
| [colony-formation.js](addons/colony-formation.js) | 克隆形成 / Colony formation assay | Colony candidates, coverage and size | v0.1.0 candidate |
| [scratch-wound.js](addons/scratch-wound.js) | 划痕单图 / Scratch wound single frame | Gap area, projected width, matched baseline closure | v0.1.0 candidate |
| [scratch-wound-timecourse.js](addons/scratch-wound-timecourse.js) | 划痕时间序列 / Scratch wound time course | Registered time-lapse, automatic first-frame baseline | v0.1.0 candidate |
| [cell-roi-qc.js](addons/cell-roi-qc.js) | 细胞ROI质控 / Cell ROI quality control | Overlap, disconnected masks, border and area flags | v0.1.0 candidate |
| [ihc-dab-area.js](addons/ihc-dab-area.js) | IHC DAB面积及光密度 / IHC DAB area and OD | Two-stain OD fit, tissue fraction, IOD | v0.1.1 candidate |
| [ihc-hscore.js](addons/ihc-hscore.js) | IHC阳性细胞及H-score / IHC cell positivity and H-score | Verified per-cell ROI classification, H-score 0–300 | v0.1.0 candidate |
| [oil-red-o.js](addons/oil-red-o.js) | 油红O脂质负荷 / Oil Red O lipid burden | Red candidate area, coverage | v0.1.0 candidate |
| [masson-trichrome.js](addons/masson-trichrome.js) | Masson胶原染色 / Masson trichrome | Blue/green candidate area, coverage | v0.1.0 candidate |
| [picrosirius-red.js](addons/picrosirius-red.js) | 天狼猩红胶原 / Picrosirius red | Brightfield red and separate polarized candidate area | v0.1.0 candidate |
| [he-tissue-nuclei.js](addons/he-tissue-nuclei.js) | HE组织及核候选 / H&E tissue and nuclei | Two-stain OD, nuclear candidates | v0.1.0 candidate |
| [pas-positive-area.js](addons/pas-positive-area.js) | PAS阳性面积 / PAS positive area | Magenta candidate area, tissue coverage | v0.1.0 candidate |
| [nissl-neuron-candidates.js](addons/nissl-neuron-candidates.js) | 尼氏染色神经元候选 / Nissl profile candidates | Color profile burden, density | v0.1.0 candidate |
| [ttc-infarct.js](addons/ttc-infarct.js) | TTC脑梗死面积与水肿校正 / TTC infarct area | Manual lesion, pale preview, edema correction | v0.1.0 candidate |
| [golgi-dendrite.js](addons/golgi-dendrite.js) | Golgi树突骨架 / Golgi dendrite skeleton | 2D skeleton length, paths, junction candidates | v0.1.0 candidate |
| [dendritic-spine-density.js](addons/dendritic-spine-density.js) | 树突棘标注密度 / Dendritic spine annotation density | Verified markings per calibrated 10 µm dendrite | v0.1.0 candidate |
| [fluoro-jade-c.js](addons/fluoro-jade-c.js) | Fluoro-Jade C神经变性 / FJC degeneration | Fluorescence burden and candidate density | v0.1.0 candidate |
| [luxol-fast-blue.js](addons/luxol-fast-blue.js) | LFB髓鞘染色 / LFB myelin area | Blue stain burden within verified white matter | v0.1.0 candidate |
| [brain-region-summary.js](addons/brain-region-summary.js) | 脑区ROI汇总 / Brain region ROI summary | Anatomical label union, area-weighted summary | v0.1.0 candidate |
| [zstack-volume.js](addons/zstack-volume.js) | Z-Stack三维荧光体积 / Z-stack fluorescence volume | Positive voxel volume, 6-connected candidates | v0.1.0 candidate |
| [zstack-colocalization.js](addons/zstack-colocalization.js) | Z-Stack三维共定位 / Z-stack colocalization | Intersection volume, Pearson, thresholded Manders | v0.1.0 candidate |
| [fluorescence-batch-qc.js](addons/fluorescence-batch-qc.js) | 荧光批处理质控 / Fluorescence batch QC | Clipping, background, intensity and contrast | v0.1.0 candidate |

**中英文命名约定 / Bilingual naming:** 文件名和插件 ID 采用稳定的英文 kebab-case；界面 `name`、`purpose`、参数 `label` 使用“中文 / English”。当前 ZN Viewer API v1 没有独立的插件本地化字段，因此两个语言界面均显示同一双语字符串，并非自动切换。

## BODIPY 模式 / Analysis modes

- **Lipid load / 脂质负荷（推荐默认）**：适合大片、弥散或粘连BODIPY阳性信号。输出荧光强度、校正积分强度、阳性面积，不声称每个连通区域是一颗脂滴。
- **Droplets / 独立脂滴**：适合可分辨的分散脂滴。输出符合大小限制的连通对象数、面积、平均强度；紧贴的真实脂滴可能被计为同一个对象。
- **Clusters / 聚集区域**：统计连通的阳性区域，计数仅代表图像连通域，不代表脂滴数量。

主要输出解释：
- `field_MFI_raw`：整个ROI的平均原始荧光（包括非阳性区域）。
- `field_MFI_bg_corrected`：整个ROI的原始均值减背景。
- `field_integrated_bg_corrected`：整个ROI原始像素总和减去背景 × ROI像素数。
- `positive_MFI_bg_corrected`：符合阈值的阳性像素平均荧光减背景。
- `positive_area_percent`：阳性像素 / ROI所有像素 × 100。
- `connected_region_candidates`：连通对象候选数量；不可直接解释为真实脂滴数。

**注意：** 默认自动背景是当前ROI最暗的2%像素估计。定量投稿时，优先在同一拍摄设置下按一致规则使用明确的无细胞背景ROI或预先设定的背景方案。阈值跨组比较建议使用经过对照实验校准的固定原始阈值，而不是为每张图像单独调整至期望的组间趋势。

## 统计和使用边界 / Important limitations

- 原始8/16-bit像素用于测量，分割叠加图只用于检查，**不能使用调整过色彩或压缩后的Merge截图替代原始定量图**。
- 仅包含**二维当前截面或投影**的定量；投影与原始 Z 堆栈的三维信息不等价。
- 脂滴颗粒计数在大片聚集信号中不可信，因此默认不强制进行对象分裂。
- Filipin染色用于表征可检测游离/未酯化胆固醇的**相对荧光指标**，不能直接换算成胆固醇绝对浓度。
- 如果只有DAPI核数，没有细胞边界ROI，不应把视野MFI或按核数归一化的结果称作真实逐细胞MFI。
- 源码合成数据测试**不是**实际显微镜图像准确性验证。插件在独立人工标注、对照软件和真实组织/细胞数据验证前，均为研究试用版本。
- 按生物学独立重复进行组间推断，不能直接把每个视野、脂滴或细胞当作独立动物/实验重复。

## 自测 / Run tests

```bash
node tests/check_addons.js
```

检查插件头部 JSON、JS 语法、唯一 ID、内置 `check()` 已知答案测试。

## 规划 / Roadmap

1. Stage 1.1 BODIPY（当前：首个候选插件）
2. Stage 1.2 Filipin（当前：首个候选插件）
3. Stage 1.3 Three-channel nuclear/cytoplasmic ratio：DAPI＋细胞边界染色＋目标蛋白；需明确候选胞质Mask与真实完整细胞边界的区别。
4. Stage 1.4–1.6 IBA1/CD68、IBA1/Aβ、mCherry-GFP-LC3。
5. 实际图像验证、中文版说明、必要的精修/扩展接口评估。

## 许可证 / License

本仓库新编写的插件代码以 MIT 授权。原版 ZN Viewer 及其他第三方项目保留各自版权和授权；原软件源码未直接复制到此仓库。

## 反馈 / Feedback

欢迎提交包含原图的获取方式（请确保允许共享）、原始位深、实验目标、期望指标、人工标注或独立对照的 Issues。不要只依据想得到的组间变化调整分割算法。

## v0.2.0 update

BODIPY positive burden is independent of object filters. Both plugins require an explicit detector ceiling for saturation estimates; unknown ceiling returns an undefined saturation value. Otsu is the initial preview default, not a validated universal threshold. BODIPY: 8 synthetic checks; Filipin: 6 synthetic checks. Real microscopy and desktop import validation remain pending.

## Three-channel N/C ratio v0.1.0

[三通道核质比 / Three-channel N/C ratio](addons/nuclear-cytoplasmic-precision.js): nucleus-seeded foreground-constrained breadth-first segmentation, fixed raw thresholds, per-cell corrected MFI and N/C ratio. Five synthetic checks passed. Not equivalent to CellProfiler Propagation; touching nuclei are not split, sparse actin staining may underestimate cytoplasm, and actual ZN Viewer import and real-image validation remain pending.

## Stage 1.4–1.7 experimental candidates

| Plugin | Version | Synthetic checks | Limitations |
|---|---|---|---|
| [IBA1/CD68](addons/iba1-cd68.js) | 0.1.0 | 3 | 2D overlap only |
| [IBA1/Aβ](addons/iba1-abeta.js) | 0.1.0 | 3 | No plaque instance or distance analysis |
| [Tandem LC3](addons/tandem-lc3.js) | 0.1.0 | 3 | Connected red objects; no touching-object separation or flux inference |
| [Microglia morphology](addons/microglia-morphology.js) | 0.1.0 | 3 | Zhang-Suen thinning, approximate graph length; no soma segmentation, branch graph or Sholl |

All seven candidate plugins have 31 synthetic known-answer checks in total. Real-image validation, independent numerical comparison and desktop import remain pending. These are not production-validated scientific tools.

## Stage 1.8 / Stage 2 development status

| Module | Version | Added capability | Scientific status |
|---|---|---|---|
| [BODIPY](addons/bodipy-lipid-analysis.js) | 0.3.0 | Optional distance-seeded splitting, original burden retained | synthetic fixtures only |
| [LC3](addons/tandem-lc3.js) | 0.2.0 | Optional split and per-split red/green classification | synthetic fixtures only |
| [Three-channel N/C](addons/nuclear-cytoplasmic-precision.js) | 0.2.0 | Optional touching-nuclear split | synthetic fixtures only |
| [Microglia morphology](addons/microglia-morphology.js) | 0.2.0 | Preliminary 2D radial skeleton crossings with centroid proxy | synthetic fixtures only |
| [IBA1/Aβ](addons/iba1-abeta.js) | 0.2.0 | Connected plaque candidates and anisotropic calibrated distance bands | synthetic fixtures only |
| [IBA1/CD68](addons/iba1-cd68.js) | 0.1.0 | 2D binary overlap | synthetic fixtures only |
| [Filipin](addons/filipin-cholesterol.js) | 0.2.0 | Relative fluorescence and positive area | synthetic fixtures only |

Automated regression commands:

```bash
node tests/check_addons.js
node tests/integration_validation.js
```

The independent integration fixtures cover 7 modules and 13 numerical assertions (historical Stage 2 baseline) plus table/image dimensions. **Neither synthetic self-tests nor integration fixtures substitute for real-microscope validation, Fiji/CellProfiler comparison or actual ZN Viewer desktop import.** See [Stage 2 scientific validation matrix](docs/stage2-validation-matrix.md).

## Stage 3 — dual-channel functional probes

- [JC-1 ratio / 线粒体膜电位](addons/jc1-ratio.js), v0.1.0: background-corrected red/green ROI ratio.
- [C11-BODIPY oxidation / 脂质过氧化](addons/c11-bodipy-oxidation.js), v0.1.0: corrected green/red ratio and green signal fraction.
- Five synthetic assertions per plugin passed; real microscopy and desktop validation pending. Ratios are relative fluorescence proxies, not absolute physical or biochemical quantities.

## Stage 3 — oxidative probes and nuclear markers

- [ROS/MitoSOX](addons/oxidative-probe.js) v0.1.0: raw and corrected fluorescence, positive area, explicit detector ceiling; 6 synthetic checks.
- [Multi-marker nuclei](addons/multimarker-nuclei.js) v0.1.0: EdU, Ki67, TUNEL and dual nuclear marker classification; 6 synthetic checks. Fixed nuclear and marker thresholds, no touching-nucleus separation yet.
- Both are experimental candidates; real images and desktop validation pending. Nuclear positivity is not definitive apoptosis; probe intensity is not specific ROS concentration.

## Stage 3 — completion of functional-probe candidate set

新增四个独立插件：Live-dead (总核+PI/SYTOX)，γH2AX (核内斑点)，MitoTracker (二维骨架网络)，LysoTracker (酸性细胞器负荷)。ROS v0.1.1 拒绝无效显式背景，不再自动回退至百分位数背景。Methods, QC colors, denominators and limitations: [Stage 3 methods](docs/stage3-functional-probes.md).

**Stage 3 historical status:** 15 candidate add-ons, 97 embedded known-answer checks, 25 integration numerical assertions across 11 modules. All are synthetic CPU tests, not empirical validation. ZN Viewer desktop import, real microscopy comparison and touching-nucleus refinement remain pending. The next candidate development stage is Transwell, wound healing and clonogenic assays.

## Stage 4 — cell functional assays

- Transwell migration and invasion share endpoint segmentation. Crystal violet dark-mode or fluorescence bright-mode; candidate counts, raw stain burden, size/edge filters and density. No automatic biological differentiation of invasion vs migration.
- Colony formation: size-filtered connected candidate colonies, not proof of the ≥50-cell criterion. Report plating efficiency/surviving fraction only with experimental denominator information.
- Scratch wound: single-frame projected width and area; optional matched baseline, plus separate registered movie plugin for first-frame normalization. QC flags block closure; no automatic registration. A supplied baseline is in pixels² with the same ROI and pixel size.
- Cell morphology: use the upstream **Count and measure objects** (`object-shapes`) for perimeter, circularity, aspect ratio, Feret and solidity. New ROI-QC plugin audits masks for overlapping/disconnected/truncated regions instead of duplicating shape calculations.
- For batch use, fix calibrated thresholds across comparison groups, inspect QC masks and aggregate within biological replicates. See [Stage 4 methods and workflow](docs/stage4-cell-functional-assays.md).

**Stage 4 historical status:** 20 experimental candidate add-ons; 141 embedded numerical checks and 44 integration assertions across 16 modules passed locally. Physical microscopy validation and ZN Viewer desktop import still pending. Stage 5 planned: IHC and histochemical stains.

## Stage 5 — histological staining

Seven independent candidates: H-DAB optical-density area/IOD, per-cell ROI H-score, Oil Red O, Masson, Picrosirius Red, H&E and PAS. All explicitly require three native R/G/B channels (split/import source RGB if ZN does not expose distinct planes; never use false-color fluorescence composites). White references per channel, fixed thresholds, tissue denominator choice, mask QC. IHC/H&E use two-vector nonnegative OD least-squares fitting; other stains use adjustable HSV color candidates rather than claiming stain-specific deconvolution. Polarized PSR requires a registered tissue ROI and does not identify collagen subtypes. H-score requires reviewed one-cell/compartment ROIs, no automatic cell segmentation. See [Stage 5 methods and workflow](docs/stage5-histology.md).

**Stage 5 historical status:** 27 experimental candidate add-ons; 203 embedded known-answer checks and 67 integration assertions across 23 modules passed locally. Actual ZN Viewer desktop import and real microscopy / Fiji / QuPath comparisons remain pending. Next: Stage 6 neural histology.

## Stage 6 — neural histology

Seven candidates: Nissl color-positive profiles, TTC indirect edema correction, Golgi 2D skeleton and graph paths, manually verified dendritic spine density, Fluoro-Jade C positive burden, LFB white-matter area and anatomical ROI union summaries. TTC requires named ipsi, contra, infarct masks (or explicit pale RGB preview); no full-brain volume inferred from one section. Spine density requires calibrated manually traced lines and individual verified spine ROIs. Nissl/FJC candidate profiles are not definitive neuron counts. No automatic brain atlas identification or pathology grading. See [Stage 6 methods](docs/stage6-neural-histology.md).

**Stage 6 historical status:** 34 research candidates, 250 embedded known-answer checks and 89 integration assertions across 30 modules passed locally. Desktop import and real scientific validation pending. Next development: advanced quantitative imaging and scientific validation.

## Stage 7 — precision, stacks and scientific QC

- Updated BODIPY, three-channel N/C, tandem LC3 and multi-marker nuclei: component-local distance transform and plateau marker suppression, deterministic flooding with exact area conservation. BODIPY v0.4.0 adds largest-positive-region fraction, raw region count and differentiated QC object labels; bulk intensity and area remain default, not a biological automatic droplet classifier.
- Microglia v0.3.0 uses separate ROI skeleton graphs, diagonal shortcut suppression and optional verified soma mask (`cell1` and `cell1/soma`), soma area, process-edge length and radial crossings. No automatic soma segmentation.
- New genuine Z-stack volume and Z-stack colocalization add-ons; 6-connected objects, raw Pearson and thresholded Manders, physical volume requires calibrated X/Y/Z. XY extrusion requires explicit user confirmation; no true 3D cell mask or 3D watershed yet. CPU candidate cap 16 million voxels.
- New fluorescence batch QC: background, clipping, intensity and contrast; ZN native batch export, no automatic cross-file animal/group inference. Expanded metadata audit and integration coverage to all 37 add-ons.
- Developer-only independent numerical reference script: `python tests/independent_numeric_reference.py` (requires NumPy/SciPy and Node only for validation; not needed to use plugins). [Stage 7 methods and verification](docs/stage7-precision-and-stacks.md).

**Stage 7 historical development status:** 37 candidate add-ons; 289 embedded checks, 112 integration assertions across all 37 modules, and 180 separate NumPy/SciPy synthetic comparisons across 36 cases passed locally. Real microscopy, independent annotations/Fiji/QuPath, and actual desktop host import remain pending. Next stage: empirical validation and usability, not uncontrolled plugin proliferation.

## Stage 8.1 — real-image arithmetic and upstream compatibility / 真实图像验算

- BODIPY v0.4.1 and IHC DAB v0.1.1: a separate lossless black/white threshold-positive mask alongside the colored QC view. BODIPY field burden does not depend on object count.
- 37 add-ons passed the actual pinned upstream metadata parser and result sanitizer on existing integration fixtures; this is not a desktop UI/import test.
- Public real H-DAB tissue image: 13 numerical comparisons and exact pixelwise mask agreement with independent SciPy NNLS. Private rendered fluorescence preview: 26 checks in BODIPY burden and object modes; no private data distributed. This is arithmetic agreement, not ground-truth segmentation accuracy or validated raw fluorescence intensity.
- Optional local benchmark with independent manual binary annotation scores (Dice, IoU, precision, recall), and pinned-source CI job. See [Stage 8.1 validation, limitations and commands](docs/stage8-real-image-validation.md).

**Stage 8.1 historical status:** 37 candidates, 291 known-answer checks, 112 integration assertions, 180 independent synthetic comparisons, 40 real-image arithmetic checks across two images. Actual desktop imports and assay-specific blinded annotations/reference-program validation still pending. No claim of full release acceptance.

## Stage 8.2–8.3 — dual-channel and cell-level QC

- IBA1/CD68 v0.2.0 and IBA1/Aβ v0.3.0: calibrated areas and binary masks. Independent CLI executed on synthetic native TIFFs, including empty masks and threshold ties.
- Three-channel N/C, tandem LC3 and microglia morphology v0.3.1: separate binary QC masks and explicit unassigned/invalid/boundary flags; existing measurement columns retained.
- New independent regression: 509 comparisons over 35 synthetic cases (8 overlap, 12 LC3, 12 N/C, 3 morphology); all passed locally. Added to CI. **Stage 8.2–8.3 historical status:** 37 candidates, 311 embedded checks, 112 integration assertions, 180 Stage 7 independent synthetic comparisons, plus 509 Stage 8.2–8.3 synthetic comparisons. Prior 40 real-image arithmetic checks remain historical; true assay-specific annotated microscopy and Windows desktop acceptance remain pending.
- [Stage 8.2–8.3 verification and limitations](docs/stage83-validation.md).

## Stage 8.4a — actual ImageJ reference comparison

- Ran published ImageJ 1.54p Java APIs locally against BODIPY, IBA1/CD68, IBA1/Aβ, LC3, N/C and simple skeleton metrics. 256 comparisons over one real public fluorescence proxy and five synthetic cases passed. Fixed-threshold masks, intensity arithmetic, candidate counts and simple geometry only; no assay-specific segmentation accuracy claim.
- Added pinned ImageJ reference harness and CI job. [Stage 8.4a report and reproducible commands](docs/stage84-imagej-crosscheck.md).
- Current development: 37 candidate plugins, 311 embedded tests, 112 integration assertions, 689 independent synthetic comparisons from prior stages, 40 historical real-image arithmetic checks plus 256 direct ImageJ comparisons. CellProfiler, QuPath, Fiji extensions and actual ZN desktop acceptance pending.
