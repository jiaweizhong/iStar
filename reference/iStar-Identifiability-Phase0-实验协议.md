# iStar Identifiability：Phase 0 CPU-Only 实验协议

> 版本：2026-08-15  
> 对应研究计划：[iStar-Identifiability.md](./iStar-Identifiability.md)  
> 实验记录：[iStar-Identifiability-Phase0-实验记录.md](./iStar-Identifiability-Phase0-实验记录.md)  
> 目标：在复现 iStar 或训练新模型前，以最低计算成本判断真实 Xenium 数据上的亚 spot 不可辨识性是否足够严重。

> **修订说明（2026-11-01）**：Phase 0 已按本协议完成，判定为 Go，§14.2 复现通过。本协议是预注册文件，原文保留不改。执行中的偏离与修正如下，详见[实验记录](./iStar-Identifiability-Phase0-实验记录.md)第 3 节"由冒烟测试确定的修正"和各预注册规则表。
>
> | 本协议原文 | 实际执行 |
> |---|---|
> | §4 数据放在 `data/raw/` | 放在 `/data/datasets/10Xgenomics/<切片>/`，所有下载文件都核对了 md5 |
> | §6.1 QV 阈值待定 | qv ≥ 20（与 10x 的 metrics 一致）；control 前缀包括 `antisense_` |
> | §7.3 $`y=Ax_{\mathrm{GT}}`$；§8.2 $`\|Ax-y\|_2\le\varepsilon`$ | $`y`$ 为 spot 圆盘内的直接计数，各分辨率相同；逐 spot 容差 $`\lvert(Ax-y)_i\rvert\le\kappa_g\sqrt{y_i+1}`$，$`\kappa_g`$ 按 gene 从 calibration ROI 估计 |
> | §8.3 指标在全部 superpixel 上计算 | 主指标只比较 spot 内质量 $`c_jx_j`$（按覆盖比例加权）；gap 单独分析（Audit 3） |
> | §8.2 约束级别 | 实现了非负、上界、TV、Moran's I、morphology；sparsity 没有实现 |
> | §9 $`\mathcal A_{g,r}`$ 的 D 未指定 | D 取 spot 内质量的 rel_L1；扣除噪声底线后的版本作为必报的次要指标 |
> | §5.3 64 μm 作为 sanity check | 只放附录：superpixel 大于 spot，面积加权模型失配 |
> | §14.1 "实质差异"相对完美分数判定 | 相对劈半噪声底线判定 |
> | §13 / §14.2 "Sample 2" | 实际用的是 Sample 1 Rep2（同一组织块的相邻切片），只算技术重复 |
> | §5.1 每张切片 3–5 个 ROI | 每张切片 5 个 test ROI（五类各一）加 3 个 calibration ROI，按预注册规则自动选取 |
> | §12 H&E prior audit | 做了两层：简单 H&E 特征（ridge 回归）和 iStar 官方代码（HIPT / DINOv3 / 打乱特征） |
> | §16 最低结果清单里的图 | **尚未制作** |

## 1. Phase 0 要回答的核心问题

给定高分辨率表达 $`x_{\mathrm{GT}}`$ 和模拟 Visium 聚合算子 $`A`$，构造低分辨率观测：

```math
y = A x_{\mathrm{GT}}.
```

Phase 0 不再重复证明 $`\ker(A)\neq\{0\}`$，而是检验：

1. 在 spot 内、非负、表达范围和空间平滑等现实约束下，是否仍存在与 $`x_{\mathrm{GT}}`$ 明显不同但满足 $`Ax=y`$ 的解；
2. 有效歧义是否随输出分辨率提高而增加；
3. 该现象能否在乳腺癌和小鼠脑两个组织中复现；
4. 歧义是否来自 measured spot 内部，而不是只由 spot gaps 的零约束造成；
5. 在配对 H&E 可用时，不同解能否同时保持合理的 morphology consistency。

---

## 2. 数据集与使用顺序

### 2.1 首轮 Go/No-Go 数据

#### Dataset A：Human Breast Cancer Xenium

- 官方页面：<https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast>
- 首轮只用 Sample 1；
- 通过首轮后加入 Sample 2；
- 优点：有 Xenium 高分辨率 transcript coordinates、cell-level outputs、post-Xenium H&E 和 alignment file；
- 作用：主高分辨率真值、H&E morphology constraint、跨样本验证。

#### Dataset B：Fresh Frozen Mouse Brain Xenium

- 官方页面：<https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-replicates-1-standard>
- 首轮只用 Replicate 1；
- 通过首轮后加入 Replicate 2 和 Replicate 3；
- 三张 10 μm 相邻切片来自同一只小鼠，应视为技术/切片重复，不作为三个独立生物样本；
- 作用：跨组织复现、相邻切片稳定性；
- H&E-specific 分析在确认存在可配准 H&E 前不纳入主结果，结构不可辨识分析不受此限制。

### 2.2 后续低分辨率外部应用

以下 Visium 数据没有亚 spot 真值，不进入首轮 high-resolution correctness 结论：

- Breast cancer Visium：<https://www.10xgenomics.com/datasets/human-breast-cancer-visium-fresh-frozen-whole-transcriptome-1-standard>
- Colorectal cancer Visium：<https://www.10xgenomics.com/datasets/human-colorectal-cancer-whole-transcriptome-analysis-1-standard-1-2-0>

它们仅用于验证真实 Visium 几何下的 feasible-set bounds、prior sensitivity 和跨癌种可扩展性。

---

## 3. 最低下载文件

不同 Xenium Onboard Analysis 版本的文件名可能略有差异，以 output bundle 内实际 manifest 为准。

### 3.1 必需文件

- transcript-level coordinates，例如 `transcripts.parquet`；
- cell metadata，例如 `cells.csv.gz`；
- cell-by-gene matrix，例如 `cell_feature_matrix.h5`；
- cell/nucleus boundaries，例如 `cell_boundaries.parquet`、`nucleus_boundaries.parquet`；
- `experiment.xenium` 或等价 manifest，用于核对坐标系和输出版本。

### 3.2 Human breast 额外文件

- post-Xenium H&E OME-TIFF；
- H&E image alignment CSV；
- gene panel TSV/JSON。

### 3.3 首轮不要求

- Xenium Explorer；
- 完整 iStar checkpoint；
- 全部五张 Xenium sections；
- 两个 Visium 外部数据；
- GPU。

Xenium Explorer 只用于视觉 QC、选择 ROI 和检查配准，不是计算依赖。

---

## 4. 目录与产物约定

建议使用以下结构，原始数据保持只读：

```text
data/
  raw/
    xenium_breast_sample1/
    xenium_mouse_brain_rep1/
  processed/
    xenium_breast_sample1/
    xenium_mouse_brain_rep1/
  manifests/
results/
  phase0/
    audit1_feasible_set/
    audit2_resolution/
    audit3_constraints/
    audit4_uncertainty/
    figures/
    tables/
```

每个原始文件记录 URL、下载日期、文件大小、MD5/SHA256 和 Xenium analysis version。

---

## 5. 预注册实验单元

### 5.1 ROI

每张 section 先选 3–5 个 ROI：

1. 高细胞密度/高表达区域；
2. 低细胞密度区域；
3. 组织边界；
4. 形态相对均一的区域；
5. 形态异质区域。

ROI 选择只参考组织形态、transcript density 和 tissue mask，不参考后续 alternative-solution 指标。

### 5.2 Genes

首轮每个数据集使用 20–50 genes，分层抽取：

- 5–10 个高表达 genes；
- 5–10 个中等表达 genes；
- 5–10 个稀疏表达 genes；
- 5–10 个空间变异 genes；
- 若 panel 允许，加入已知组织 marker genes。

gene selection 在 calibration ROI 完成，并固定后应用于 test ROI。

### 5.3 分辨率

主分析使用：

- 32 μm；
- 16 μm；
- 8 μm。

64 μm 可作为低分辨率 sanity check。所有分辨率使用相同物理 ROI 和相同 genes。

---

## 6. 数据预处理

### Step 6.1：读取 transcripts

保留至少以下字段：

- gene/feature name；
- x、y spatial coordinates；
- transcript quality value；
- cell assignment；
- nucleus/cell identifier（若存在）。

低质量 transcript 的阈值按对应 Xenium 版本官方建议预先固定；主分析与 sensitivity analysis 分别报告。

### Step 6.2：统一坐标与单位

1. 从 manifest 核对坐标单位；
2. 将 transcript、cell boundary、morphology/H&E 转换到统一物理坐标；
3. human breast 使用官方 alignment file 变换 H&E；
4. 随机检查至少 20 个 landmarks 或组织边界位置；
5. 保存正向和逆向变换矩阵。

### Step 6.3：生成 tissue mask

分别生成：

- full tissue support；
- simulated spot-covered support；
- between-spot gap support；
- background support。

主不可辨识结论只基于 simulated spot-covered support；gaps 单独报告为 unmeasured extrapolation。

### Step 6.4：构建高分辨率真值

将 transcript coordinates 按指定 superpixel 网格聚合，得到每个 gene 的 $`x_{\mathrm{GT}}`$。同时保存：

- raw counts；
- library-size normalized counts；
- log-normalized values，仅用于部分相似度指标。

聚合守恒检验必须使用 raw counts。

---

## 7. 构建 pseudo-Visium

### Step 7.1：模拟 spot layout

主协议模拟标准 Visium 几何：

- spot 直径约 55 μm；
- center-to-center distance 约 100 μm；
- 六边形/交错网格；
- 仅保留满足预设 tissue-coverage threshold 的 spots。

另做 layout offset sensitivity：将整个 spot grid 平移半个 grid spacing，检查结论是否依赖特定对齐。

### Step 7.2：构建稀疏聚合算子

对每个 resolution 构建 sparse $`A`$：

```math
A_{ij} = \text{area or assignment weight from superpixel }j\text{ to spot }i.
```

主分析采用面积加权；center-assignment 作为 sensitivity analysis。

不得构建 dense $`A`$，不得在全切片上计算完整 dense null-space basis。

### Step 7.3：生成观测

```math
y = A x_{\mathrm{GT}}.
```

验证聚合守恒：重新聚合后的总 transcript counts 与输入 ROI 的总量一致，误差只允许来自预先声明的 boundary handling。

---

## 8. Audit 1：Structural and Feasible Ambiguity

### 8.1 解析式 spot 内质量重分配

对同一 spot 中两个 superpixels $`j_1,j_2`$：

```math
x'_{j_1}=x_{j_1}+\epsilon,\qquad x'_{j_2}=x_{j_2}-\epsilon.
```

只要 $`0\le\epsilon\le x_{j_2}`$，就有：

```math
Ax'=Ax,\qquad x'\ge0.
```

这是首个 sanity check，不作为最终 biologically plausible alternative。

### 8.2 约束优化

对每个 gene/ROI 求：

```math
\max_x D(x,x_{\mathrm{GT}})
```

subject to：

```math
\|Ax-y\|_2\le\varepsilon_{\mathrm{spot}},\qquad x\ge0,
```

并逐级加入现实约束：

1. gene-specific upper bound；
2. total variation bound；
3. Moran's $`I`$ range；
4. sparsity/support bound；
5. human breast 的 morphology-consistency bound。

约束阈值从 calibration ROI 或独立 section 估计，不使用 test ROI 的最优结果反向调参。

### 8.3 输出指标

- spot RMSE；
- high-resolution normalized RMSE；
- PCC；
- SSIM；
- top-k expression support overlap；
- TV difference；
- Moran's $`I`$ difference；
- spatial-frequency difference。

主图：spot error 保持近零时，high-resolution disagreement 随约束强度的变化。

---

## 9. Audit 2：Resolution–Ambiguity Curve

对 32、16、8 μm 分别计算：

```math
\operatorname{rank}(A),\qquad \dim\ker(A),\qquad \frac{\dim\ker(A)}{n},
```

以及归一化 effective ambiguity：

```math
\mathcal{A}_{g,r}=\frac{\max_{x\in\mathcal{F}_{g,r}}D(x,x_{\mathrm{GT}})}{\operatorname{scale}(x_{\mathrm{GT}})+\epsilon}.
```

其中 $`\mathcal{F}_{g,r}`$ 是 gene $`g`$、resolution $`r`$ 下的现实约束可行集。

使用 mixed-effects 或分层 bootstrap 比较 resolution effect：

- fixed effect：resolution；
- random/cluster effect：dataset、section、ROI、gene；
- 报告 effect size、95% CI，不只报告 P value。

---

## 10. Audit 3：Measured Support vs Gaps

分别报告：

1. spot-covered superpixels；
2. partial-boundary superpixels；
3. between-spot gaps；
4. tissue outside all simulated spots。

若某列 $`A_{:j}=0`$，则该位置仅靠 $`Ax=y`$ 不受约束：

```math
A_{:j}=0\quad\Rightarrow\quad x_j\text{ is measurement-unidentified}.
```

这类位置不参与“spot 内有效歧义”的主效应统计，而作为 extrapolation uncertainty 单独可视化。

---

## 11. Audit 4：Identifiability Bounds

在有界现实约束下，对抽样 genes/locations 求：

```math
x_{jg}^{\min}=\min_{x\in\mathcal{F}}x_{jg},\qquad x_{jg}^{\max}=\max_{x\in\mathcal{F}}x_{jg}.
```

定义：

```math
U_{jg}=x_{jg}^{\max}-x_{jg}^{\min}.
```

归一化版本：

```math
\widetilde U_{jg}=\frac{U_{jg}}{\operatorname{scale}(x_{\cdot g})+\epsilon}.
```

输出：

- per-gene uncertainty；
- per-region uncertainty；
- resolution–uncertainty curve；
- measured support 与 gap uncertainty 分解。

若 feasible set 无界，明确标记 `unbounded`，不得人为截断后报告为有限 measurement-supported uncertainty。

---

## 12. Human Breast H&E Prior Audit

该部分在基础 CPU audit 为 Go 后执行，可先使用简单 morphology features，不必立即复现 iStar HViT。

### 12.1 低成本 morphology features

- RGB/H&E stain statistics；
- nuclei density；
- local texture；
- edge/structure descriptors；
- cell/nucleus size与形状统计。

### 12.2 Prior sensitivity

比较以下条件下的可行解或 predictor：

1. 正确 H&E；
2. ROI 内 spatially shuffled H&E features；
3. 邻近但错误的 H&E region；
4. 不同 stain normalization；
5. 后续阶段的不同 pretrained encoders。

要验证的不是“加入 H&E 后误差下降”，而是：当 $`Ax\approx y`$ 同样成立时，高分辨率解对 prior 选择是否敏感。

---

## 13. 数据划分与防泄漏

每个 section 的 ROI 分为：

- calibration ROIs：估计 TV、Moran's $`I`$、表达上界与 morphology threshold；
- test ROIs：只运行预注册约束和指标；
- visualization ROIs：只用于制作示例图，不用于主统计。

扩展到多个 sections 后：

- Breast Sample 1 用于开发，Sample 2 作为外部测试；
- Mouse Replicate 1 用于开发，Replicate 2/3 只做固定协议重复；
- 不把三个 mouse replicates 当成三个独立动物进行 P value 计算。

---

## 14. Go / No-Go 标准

### 14.1 进入数据扩展阶段

Breast Sample 1 和 Mouse Replicate 1 均满足：

1. spot RMSE 小于预注册数值容差；
2. spot 内存在非平凡 feasible alternatives；
3. 加入非负、上界和空间约束后，至少一项 high-resolution 指标显示实质差异；
4. 结果不由 gaps 单独驱动；
5. resolution–ambiguity 曲线方向一致。

建议将“实质差异”预注册为至少满足一项：

- SSIM 下降 ≥0.20；
- normalized RMSE 增加 ≥20%；
- top-k support overlap 下降 ≥20 percentage points。

阈值属于研究设计建议，正式使用前应以 calibration ROIs 检查其可实现范围并冻结。

### 14.2 进入 iStar reproduction / 新模型阶段

加入 Breast Sample 2 和 Mouse Replicate 2/3 后：

1. 两个 breast samples 均复现；
2. 至少 2/3 mouse sections 复现；
3. 至少两个组织中 resolution effect 一致；
4. realistic constraints 后 ambiguity 仍存在；
5. human breast H&E prior audit 显示 prior sensitivity；
6. uncertainty bounds 在独立 section 上能覆盖 Xenium 真值，并具有合理 sharpness。

### 14.3 No-Go 或转向纯理论/benchmark

- 现实约束后 spot 内 feasible alternatives 几乎与真值相同；
- 歧义主要来自 spot gaps；
- resolution effect 不稳定或仅由稀疏 genes 驱动；
- 不同组织无法复现；
- uncertainty bounds 极宽且没有区分力。

---

## 15. 计算资源与规模控制

### CPU-only pilot

- 1 个 breast section + 1 个 mouse section；
- 每张 3–5 ROIs；
- 每张 20–50 genes；
- 3 个 resolutions；
- sparse matrix/operator；
- ROI-level LP/QP/first-order optimization。

普通 16–32 GB RAM 工作站可完成首轮。禁止一开始：

- 全切片 dense $`A`$；
- 完整 null-space SVD；
- 全基因逐 superpixel LP bounds；
- 同时解压全部 Xenium bundles；
- 训练 HViT 或 uncertainty network。

### GPU 触发条件

仅在以下阶段推荐 GPU：

- 全 WSI HViT feature extraction；
- 多 encoder prior sensitivity；
- 复现 iStar；
- deep ensemble/posterior/uncertainty model。

---

## 16. 最低结果清单

### Figures

1. pseudo-Visium construction schematic；
2. spot-consistent alternative maps；
3. constraints–disagreement curve；
4. resolution–ambiguity curve；
5. measured support vs gaps uncertainty map；
6. breast vs mouse replication；
7. H&E prior perturbation sensitivity。

### Tables

1. datasets/sections/genes/ROIs；
2. aggregation rank/nullity；
3. high-resolution disagreement under each constraint；
4. per-dataset Go/No-Go；
5. runtime、memory 与 solver convergence。

### Reproducibility files

- data manifest 与 checksums；
- frozen ROI/gene lists；
- config files；
- environment lock；
- random seeds；
- solver status 与 tolerances；
- machine-readable summary table。

---

## 17. 建议执行顺序

```text
Breast Sample 1：1 ROI / 5 genes 冒烟测试
                    ↓
Breast Sample 1：3–5 ROIs / 20–50 genes
                    ↓
Mouse Brain Replicate 1 固定协议复现
                    ↓
Phase 0 Go / No-Go
                    ↓
Breast Sample 2 + Mouse Replicate 2/3
                    ↓
H&E prior sensitivity + uncertainty calibration
                    ↓
iStar reproduction / uncertainty-aware model
                    ↓
Visium breast + colorectal external application
```

## 18. Phase 0 完成定义

Phase 0 在以下条件下完成：

1. 两个首轮 Xenium 数据均有冻结配置和可复现结果；
2. spot 内与 gaps 分开分析；
3. 至少三个分辨率完成；
4. realistic constraints 与 unconstrained results 均报告；
5. 所有主结论有 ROI/gene 分层置信区间；
6. 已依据预注册阈值作出 Go、No-Go 或转向 benchmark 的决定。

> **核心原则：先在小规模、真实高分辨率真值上证明有效歧义，再投入完整模型复现和 GPU。**
