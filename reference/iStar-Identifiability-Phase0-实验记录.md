# iStar Identifiability：Phase 0 实验记录

> 对应协议：[iStar-Identifiability-Phase0-实验协议.md](./iStar-Identifiability-Phase0-实验协议.md)  
> 对应研究计划：[iStar-Identifiability.md](./iStar-Identifiability.md)  
> 最后更新：2026-10-29  
> 当前状态：Breast Sample 1 冒烟测试完成；Mouse Brain Replicate 1 下载中；正式 3–5 ROI run 未开始。

## 0. 当前结论摘要

1. **spot 内的有效歧义真实存在，且超出 Poisson 噪声。** 约束为非负 + 表达上界 + TV 预算时，所有替代解都在 spot 容差内，gap 已固定为真值。在这些条件下，高表达和中等表达 gene 在 32/16/8 μm 的 SSIM、top-k 重合都比劈半噪声底线低 ≥ 0.20，满足 §14.1 的"实质差异"。
2. **稀疏 gene 无法和噪声区分。** 校准 ROI 中约 100 transcripts/mm² 的 gene 在 8 μm 未达实质差异。按 ROI 计数，panel 的中位 gene 只有约 1000 transcripts/mm²，所以大多数 gene 在 8 μm 都处于稀疏状态。
3. **H2（分辨率放大歧义）只对高表达 gene 初步成立。**
   - 主指标是原始 rel_L1，即 §9 的 $`\mathcal A_{g,r}`$；
   - 3 个高表达 gene 从 32 到 8 μm 都单调上升，其中 GATA3 在 32 → 16 μm 这一段持平；
   - 中等表达的 CD163 和稀疏的 CLCA2 不单调；
   - SSIM 在稀疏 gene 上被大量零值主导，方向反了；
   - 扣除噪声底线后的次要指标不单调；
   - 尚未做统计检验。
4. **64 μm 只放附录。** superpixel 比 spot 还大，面积加权模型严重失配，校准出的容差尺度 $`\kappa`$ 达到 10–14，歧义主要来自这个容差。
5. **Go/No-Go。** Breast Sample 1 冒烟测试满足 §14.1 的第 1–4 条，第 5 条只部分满足。正式判定要等 Mouse Replicate 1，以及按冻结配置跑的 3–5 个正式 ROI。

---

## 1. 数据与环境

| 项目 | 内容 |
|---|---|
| 数据集 | 10x Xenium Human Breast Cancer preview, Sample 1 Replicate 1（FFPE，Janesick et al.） |
| 路径 | `/data/datasets/10Xgenomics/xenium_breast_sample1/` |
| 版本 | `analysis_sw_version: Xenium-1.0.1`；仪器为 "Xenium prototype instrument" |
| Panel | Breast Cancer Tumor Microenvironment，280 predesigned + 33 custom = 313 genes |
| 校验 | 10 个下载文件的 md5 均与官方页面一致（2026-10-29） |
| 保留文件 | `outs.zip`（原包）、H&E OME-TIFF、H&E alignment CSV、panel TSV/JSON |
| 删除文件 | H&E 普通 TIFF（与 OME-TIFF 重复）、IF 图像 ×2、IF alignment、gene groups CSV |
| 解压文件 | `outs/` 下：`transcripts.parquet`、`cells.parquet`、`cell_feature_matrix.h5`、cell/nucleus boundaries、`experiment.xenium`、`gene_panel.json`、`metrics_summary.csv`；未解压 morphology 图像 |

Transcript 过滤：

| 步骤 | 数量 |
|---|---|
| 全部 transcripts | 42,638,083 |
| qv ≥ 20 | 34,493,510 |
| 再去除 control features | 34,442,716 |

计算环境：CPU-only，Python 3.14.4，numpy 2.5.4，scipy 1.18.1（HiGHS LP），pandas 3.1.0，pyarrow 26.0.0，版本锁定见 [requirements.txt](../requirements.txt)。单次冒烟测试耗时约 25 s，最大单个 LP 约 5.5 s。

## 2. 数据格式核查（协议 §6.1 / §6.2）

**Transcripts**
- `feature_name` 以 bytes 存储，读入后需要解码；
- control features 有 228 个，前缀共四类：`BLANK_`（107,260 条）、`NegControlCodeword_`（29,842）、`NegControlProbe_`（27,215）、`antisense_`（40,231），过滤时四类都要去掉；
- gene transcript 中 qv ≥ 20 的比例为 0.8117，与 `metrics_summary.csv` 的 `fraction_transcripts_decoded_q20` 完全一致，因此确定官方阈值为 qv ≥ 20；
- `cell_id` 为 int32，−1 表示未分配到细胞（6.6%），不影响 superpixel 聚合；
- 坐标单位为 μm，范围 x ∈ [−1.9, 7522.7]，y ∈ [4.4, 5473.5]。

**H&E 配准**
- 图像大小 24241 × 30786 × 3，像素 0.363788 μm，7 层 pyramid；
- alignment CSV 把 **H&E 像素映射到 Xenium morphology 像素**：缩放系数 1.7125 ≈ 0.3638 / 0.2125；
- 行列式为负，说明含 **y 轴翻转**；
- 换算到 μm 需再乘 `pixel_size` = 0.2125；
- 四角映射后的范围包含整个 Xenium 区域，方向正确；
- §6.2 要求的 20 个 landmark 目视检查**尚未完成**。

---

## 3. 冒烟测试设置（当前冻结配置）

代码：[scripts/phase0_smoke.py](../scripts/phase0_smoke.py)

### 3.1 ROI 与 gene

- ROI 大小 1024 × 1024 μm，能被各分辨率整除，四级网格严格嵌套。
- 候选窗口须满足：所有 64 μm bin 都是组织，即计数 ≥ 非空 bin 中位数的 25%。
- **Test ROI** 取最密的窗口，原点 (384, 1664) μm，含 1,581,644 条 transcript。
- **Calibration ROI** 取与之不重叠的次密窗口，原点 (5184, 2816) μm，含 1,536,927 条 transcript。
- Gene 在 calibration ROI 中选定后固定（§5.2）：

| 分层 | Gene | Calibration ROI 计数 | Moran's I (32 μm) |
|---|---|---|---|
| marker | ERBB2 | 87,981 | 0.71 |
| high | GATA3 | 71,358 | 0.75 |
| medium | CD163 | 1,338 | 0.27 |
| sparse | CLCA2 | 108 | 0.03 |
| spatially variable | SCD | 53,739 | 0.77 |

### 3.2 Pseudo-Visium 与聚合算子

- spot 直径 55 μm，中心间距 100 μm，六边形排布，只保留完全落在 ROI 内的 spot，共 $`m=105`$ 个，覆盖 ROI 面积的 23.8%；
- $`A_{ij}`$ 为 superpixel $`j`$ 的面积中落在 spot $`i`$ 内的比例，用 0.25 μm 细网格计算，spot 面积误差为 0.011%；
- 记 $`c_j=\sum_i A_{ij}`$ 为 superpixel $`j`$ 的覆盖比例：$`c_j\ge0.999`$ 为 full，$`0<c_j<0.999`$ 为 partial，$`c_j=0`$ 为 gap。

| 分辨率 | $`n`$ | $`n/m`$ | rank($`A`$) | nullity / $`n`$ | full | partial | gap |
|---|---|---|---|---|---|---|---|
| 64 μm | 256 | 2.4 | 105 | 0.590 | 0 | 232 | 24 |
| 32 μm | 1,024 | 9.8 | 105 | 0.897 | 16 | 699 | 309 |
| 16 μm | 4,096 | 39.0 | 105 | 0.974 | 396 | 1,378 | 2,322 |
| 8 μm | 16,384 | 156.0 | 105 | 0.994 | 2,642 | 2,756 | 10,986 |

### 3.3 观测与约束

| 项目 | 定义 | 来源 |
|---|---|---|
| 观测 $`y`$ | 落在每个 spot 圆盘内的 transcript 直接计数，各分辨率相同 | test ROI 观测 |
| spot 容差 | $`\lvert(Ax-y)_i\rvert\le\varepsilon_i=\kappa_{g,r}\sqrt{y_i+1}`$ | $`\kappa_{g,r}`$ = calibration ROI 上 $`\lvert Ax_{\mathrm{GT}}-y\rvert/\sqrt{y+1}`$ 的 95% 分位数，每个 gene 单独估 |
| 表达上界 | $`x_j\le u_{g,r}`$ | calibration ROI 上该 gene 的 superpixel 最大值 |
| TV 预算 | $`\mathrm{TV}(x)\le\rho_{g,r}\cdot\hat M`$，各向异性 TV | $`\rho_{g,r}`$ = calibration ROI 上 TV / 总质量；$`\hat M=\sum_i y_i/0.238`$，由观测推算 |
| gap | 固定为 $`x_{\mathrm{GT}}`$ | 主分析，保守设定；所有差异来自 spot 内 |

约束分三级逐级加：`nonneg` → `+upper` → `+upper+TV`。另外跑了 §8.1 的解析式重分配 `analytic_concentrate` 作为 sanity check：把每个 spot 内只属于该 spot 的 superpixel 质量全部集中到一个 superpixel 上。

**LP 目标**：令 $`s_j=+1`$（若 $`x_{\mathrm{GT},j}`$ 不高于其所属 spot 的均值）或 $`-1`$，求 $`\max_x\sum_j s_j c_j x_j`$。这是把质量推向真值低的位置。所得替代解给出的是"最大差异"的**下界**。

### 3.4 指标与判定

- **主指标只比较 spot 内的质量** $`c_j x_j`$ 与 $`c_j x_{\mathrm{GT},j}`$。这个比较只在被覆盖的 superpixel 上做，指标包括：rel_L1（每个 spot 内只是重新分配时，上限为 2）、NRMSE、SSIM（7×7 窗口）、top-10% 重合。
- **噪声底线**：用固定 seed 0 把 test ROI 的 transcript 随机劈成两半，在同样的 spot 内加权口径下计算两半之间的指标。半深度比全深度噪声更大，所以这个底线偏保守。
- **"实质差异"判定**：§14.1 的三条阈值改为相对噪声底线来量，满足任一条即可：
  - SSIM 比底线低 ≥ 0.20；
  - top-k 重合比底线低 ≥ 0.20；
  - NRMSE ≥ 1.2 × 底线。

---

## 4. 协议修正（2026-10-29 冻结）

以下修正都在冒烟测试中确定，已在 [scripts/phase0_smoke.py](../scripts/phase0_smoke.py) 中实现：

| # | 修正 | 理由 |
|---|---|---|
| 1 | 主指标只比较 spot 内质量 $`c_jx_j`$；LP 目标同样按 $`c_j`$ 加权 | 不加权时，LP 会把质量转移到覆盖比例很小的 partial superpixel 上（$`x_j=y_i/c_j`$），这些质量其实在 spot 外，rel_L1 被放大到 100–350。另外 32 μm 下被覆盖的 superpixel 几乎全是 partial |
| 2 | 所有指标同时报告劈半噪声底线，"实质差异"相对底线判定 | 高分辨率下真值本身含大量 Poisson 噪声，稀疏 gene 尤其明显 |
| 3 | $`y`$ 用 spot 内直接计数，并配合容差 $`\varepsilon`$ | $`Ax_{\mathrm{GT}}`$ 与直接计数相差 2%–20%，且随分辨率变化，会导致不同分辨率比较的是不同的观测 |
| 4 | 上界、TV 预算、容差与 gene 选择都来自独立的 calibration ROI | 避免用 test 真值调阈值（§13） |
| 5 | 容差尺度 $`\kappa`$ 按 gene 单独估计 | 混在一起估时被大量稀疏 gene 主导，对高表达 gene 太紧，对稀疏 gene 太松 |
| 6 | H2 的主指标为原始 rel_L1，即 §9 的 $`\mathcal A_{g,r}`$（D 取 L1）；扣除噪声底线后的指标为必报的次要指标 | 与 §9 的定义及 LP 的优化目标一致 |
| 7 | 64 μm 不进入主分析，只放附录 | superpixel 比 spot 还大，模型失配 |

冒烟测试在同一个 test ROI（原点 (384, 1664) μm）上反复用于开发，**该 ROI 不得作为正式 run 的 test ROI**。

---

## 5. 结果

结果目录：`results/phase0/smoke_breast_s1/`

### 5.1 校准诊断：真值是否落在可行集内

| Gene | $`\kappa`$：8 / 16 / 32 / 64 μm | 真值满足容差的 spot 比例 | 真值 TV / 预算 |
|---|---|---|---|
| ERBB2 | 0.75 / 1.67 / 3.62 / 12.6 | 0.98 / 1.00 / 0.97 / 0.99 | 1.06 / 1.08 / 0.95 / 0.80 |
| GATA3 | 0.79 / 1.60 / 4.37 / 14.4 | 0.98 / 0.99 / 1.00 / 1.00 | 1.21 / 1.18 / 1.03 / 0.87 |
| SCD | 0.73 / 1.43 / 2.87 / 10.1 | 0.97 / 0.98 / 0.93 / 1.00 | 0.97 / 1.00 / 0.98 / 0.84 |
| CD163 | 0.59 / 1.13 / 1.95 / 2.02 | 0.94 / 0.93 / 0.99 / 0.86 | 1.16 / 1.18 / 1.21 / 1.20 |
| CLCA2 | 0.24 / 0.46 / 0.60 / 0.66 | 0.95 / 0.98 / 0.98 / 0.96 | 1.30 / 1.28 / 1.35 / 1.43 |

- 真值 ≤ 上界的比例：除 CLCA2 和 SCD 在 64 μm 为 0.996 外，其余都是 1.0；
- 真值 TV / 预算 > 1 表示 TV 预算比真值本身还紧。CD163、CLCA2 在所有分辨率，GATA3 在 8/16 μm 都是这种情况，这时替代解被迫比真值更平滑，一部分差异是被约束逼出来的；
- 高表达 gene 中的 ERBB2、SCD 基本在 1 附近；
- CLCA2 在 64 μm 的 `+upper` 与 `+upper+TV` 无可行解，HiGHS 报 infeasible；其余 78 个 LP 全部求解成功；
- 64 μm 的 $`\kappa`$ 达到 10–14，说明 64 μm superpixel 的面积加权模型无法复现 spot 观测。

### 5.2 主结果：`+upper+TV`，spot 内质量

替代解与噪声底线的对比。高表达 gene 一行是 ERBB2、GATA3、SCD 三者的范围：

| 指标 | Gene | 8 μm | 16 μm | 32 μm | 64 μm |
|---|---|---|---|---|---|
| rel_L1 | 高表达 | 1.12–1.56 / 0.61–0.75 | 0.74–0.93 / 0.31–0.39 | 0.68–0.79 / 0.16–0.21 | 0.74–0.92 / 0.08–0.11 |
| | CD163 | 2.31 / 1.39 | 2.49 / 1.17 | 1.99 / 0.90 | 1.07 / 0.59 |
| | CLCA2 | 2.93 / 2.11 | 2.87 / 1.61 | 3.11 / 1.47 | 不可行 |
| SSIM | 高表达 | 0.03–0.23 / 0.55–0.64 | 0.47–0.57 / 0.87–0.91 | 0.51–0.60 / 0.95–0.97 | 0.32–0.46 / 0.98–0.99 |
| | CD163 | 0.41 / 0.56 | 0.22 / 0.46 | 0.10 / 0.56 | 0.31 / 0.64 |
| | CLCA2 | 0.89 / 0.92 | 0.69 / 0.83 | 0.22 / 0.50 | 不可行 |
| top-10% 重合 | 高表达 | 0.02–0.04 / 0.32–0.43 | 0.15–0.23 / 0.56–0.69 | 0.26–0.38 / 0.78–0.85 | 0.29–0.50 / 0.79–0.92 |
| | CD163 | 0.00 / 0.34 | 0.05 / 0.44 | 0.13 / 0.60 | 0.29 / 0.58 |
| | CLCA2 | 0.04 / 0.08 | 0.04 / 0.27 | 0.08 / 0.26 | 不可行 |

所有替代解都 100% 满足 spot 容差。

### 5.3 扣除噪声底线后（高表达 gene，`+upper+TV`）

| 指标 | 8 μm | 16 μm | 32 μm | 64 μm |
|---|---|---|---|---|
| rel_L1 / 底线 | 1.5–2.3 | 2.0–2.6 | 3.8–4.3 | 8.3–8.8 |
| SSIM 比底线低 | 0.32–0.56 | 0.30–0.40 | 0.37–0.44 | 0.53–0.66 |
| top-k 比底线低 | 0.27–0.39 | 0.40–0.46 | 0.46–0.51 | 0.42–0.50 |

在 32 → 16 → 8 μm 上，rel_L1 比值和 top-k 下降都随分辨率提高而**变小**，SSIM 下降则没有一致方向。

### 5.4 空间合理性：Moran's I

`+upper+TV` 替代解与真值对比，8 / 16 / 32 / 64 μm：

| Gene | 真值 | 替代解 |
|---|---|---|
| ERBB2 | 0.54 / 0.60 / 0.53 / 0.37 | 0.57 / 0.54 / 0.32 / 0.41 |
| GATA3 | 0.53 / 0.59 / 0.54 / 0.37 | 0.59 / 0.57 / 0.29 / 0.50 |
| SCD | 0.61 / 0.69 / 0.63 / 0.44 | 0.57 / 0.57 / 0.41 / 0.24 |

在 8/16 μm，替代解的空间自相关与真值接近，分布却完全不同。在 32 μm，替代解的自相关明显偏低，如果加入 Moran's I 约束（§8.2 第 3 项），这一档的结果可能会收紧。

### 5.5 §14.1 判定（Breast Sample 1，冒烟测试）

| 标准 | 结果 | 说明 |
|---|---|---|
| 1. spot 误差在容差内 | ✅ | 所有替代解 100% 的 spot 在 $`\varepsilon`$ 内 |
| 2. 存在非平凡替代解 | ✅ | 解析式重分配与三级 LP 均给出非平凡替代解 |
| 3. 现实约束后仍有实质差异 | ✅（稀疏 gene 除外） | 高表达与中等表达 gene 在所有分辨率都满足；CLCA2 在 8 μm 不满足，16/32 μm 满足 |
| 4. 结果不由 gaps 驱动 | ✅ | gap 固定为真值，主指标只计 spot 内质量 |
| 5. 分辨率曲线方向一致 | ⚠️ 仅高表达 gene | 主指标 rel_L1 在 3 个高表达 gene 上均单调（GATA3 32 → 16 μm 持平），CD163、CLCA2 不单调；top-k 在 4/5 个 gene 上单调；扣除噪声底线后不单调；尚未做统计检验 |

32 → 16 → 8 μm 的逐 gene 单调性（✅ 表示随分辨率提高单调变差）：

| 指标 | ERBB2 | GATA3 | SCD | CD163 | CLCA2 |
|---|---|---|---|---|---|
| rel_L1（主指标） | ✅ 0.68 → 0.74 → 1.21 | ✅ 0.79 → 0.79 → 1.12（32 → 16 持平） | ✅ 0.76 → 0.93 → 1.56 | ❌ 1.99 → 2.49 → 2.31 | ❌ 3.11 → 2.87 → 2.93 |
| SSIM | ✅ 0.60 → 0.57 → 0.13 | ❌ 0.51 → 0.57 → 0.23 | ✅ 0.57 → 0.47 → 0.03 | ❌ 0.10 → 0.22 → 0.41 | ❌ 0.22 → 0.69 → 0.89 |
| top-k | ✅ 0.36 → 0.17 → 0.02 | ✅ 0.26 → 0.15 → 0.04 | ✅ 0.38 → 0.22 → 0.03 | ✅ 0.13 → 0.04 → 0.00 | ❌ 0.08 → 0.04 → 0.04 |

---

## 6. 解读

- **P1 的经验版本得到支持。** 在 spot 观测几乎相同、表达范围和平滑度都受约束、gap 已知的条件下，spot 内仍可以把 expression 重新分配到几乎不重叠的位置：8 μm 下 top-10% 重合只有 0.02–0.04。这种分布差异远大于两次独立测序之间的差异，而且在 8/16 μm 还保持了与真值相近的空间自相关。
- **H2 只能写成弱版本。**
  - 原始指标下，高表达 gene 的观测差异随分辨率上升；但真值本身的 Poisson 噪声上升得同样快，单个 ROI 上看不到"超出噪声的歧义随分辨率增强"。
  - 论文里可以写"分辨率越高，与 spot 观测一致的高分辨率解之间差异越大"，不能写"分辨率越高，歧义越超出测量噪声"。
  - 研究计划 §0.2 已预见归一化后的有效歧义可能不单调，这个结果与之一致。
  - 中等和稀疏 gene 上没有分辨率效应。这不触发 §14.3 的 No-Go，因为那一条担心的是"效应仅由稀疏 gene 驱动"，这里恰好相反。
- **gene 的覆盖范围是实际限制。** 1 mm² 的 ROI 里，中等表达 gene 在 8 μm 每个 superpixel 平均只有约 0.08 个 count。对这一类 gene，高分辨率的"真值"本身就不稳定，不能用它们的歧义来支撑主结论。

## 7. 与研究假设的对照

证据级别：探索性。只有 1 张切片、1 个 test ROI，这个 ROI 已反复用于开发，没有置信区间。不满足协议 §18 的完成定义。

**研究计划的假设**

| 假设 | 状态 | 依据 |
|---|---|---|
| P1 现实约束后仍有有效歧义 | ✅ 初步支持 | 加上非负、上界、TV 三类约束且 gap 已知时，高表达和中等表达 gene 在 spot 内仍有远超噪声底线的替代解 |
| H2 分辨率放大歧义 | ⚠️ 仅高表达 gene 初步成立 | 见 §5.5；尚未做统计检验 |
| H3 prior 依赖 | ⬜ 未测 | 需要 §12 的 H&E prior audit |
| H4 不确定性可校准 | ⬜ 未测 | 需要 Audit 4 的上下界和独立切片 |

**协议 §1 的五个核心问题**

| 问题 | 状态 |
|---|---|
| 1. 现实约束下存在明显不同的可行解 | ✅ 初步支持；Moran's I、sparsity、morphology 约束尚未加入 |
| 2. 有效歧义随分辨率增加 | ⚠️ 同 H2 |
| 3. 乳腺与小鼠脑均能复现 | ⬜ 未测 |
| 4. 歧义来自 spot 内部，而非只由 gaps 造成 | ✅ 支持；Audit 3 对 gap 本身的分析尚未运行 |
| 5. 配对 H&E 时不同解保持 morphology consistency | ⬜ 未测 |

## 8. 已知局限

1. 只用了 1 个 test ROI 和 1 个 calibration ROI，没有置信区间，也没有跨 ROI 重复；
2. test ROI 已经被反复用于开发，不能再当正式 test ROI；
3. 只有一个 calibration ROI，TV 预算跨区域的偏差（0.80–1.43）无法消除；
4. Moran's I、sparsity 和 morphology 约束尚未加入；
5. LP 给出的是"最大差异"的下界，符号由启发式规则决定，不是全局最大值；
6. 64 μm 下模型失配，结果仅作记录，不进入结论；
7. 只做了主分析（gap 固定为真值）：
   - Audit 3 中 gap 本身的歧义、Audit 4 逐 superpixel 的上下界尚未运行；
   - layout 半间距平移和 center-assignment 两项 sensitivity 也未运行；
8. H&E 配准的 landmark 目视检查未完成，H&E prior audit（§12）未开始。

## 9. 下一步

1. **Mouse Brain Replicate 1**：下载后用当前配置复现。需要先把硬编码的 marker（`ERBB2`）改成命令行参数，并确认 tissue mask 阈值在脑组织上是否合适；
2. **Breast 正式 run**：
   - 按 §5.1 选 3–5 个 test ROI（不含 smoke ROI）和至少 2 个 calibration ROI，用 20–50 个 gene；
   - TV 预算取各 calibration ROI 的上分位数，让真值尽量落在可行集内；
3. **H2 统计检验**：在正式 run 的多个 ROI 上按 §9 用 mixed-effects 或分层 bootstrap 估计分辨率效应及 95% CI，主指标为 rel_L1；
4. 加入 Moran's I 约束（非线性，可以做事后筛选或迭代求解）；
5. 运行 Audit 3（gap 歧义）、Audit 4（上下界），以及 layout 平移与 center-assignment 两项 sensitivity。

## 10. 复现

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -I scripts/phase0_smoke.py \
  --data /data/datasets/10Xgenomics/xenium_breast_sample1 \
  --out results/phase0/smoke_breast_s1
```

输出文件：

| 文件 | 内容 |
|---|---|
| `genes.csv` | 选定的 gene 与分层 |
| `structure.csv` | rank、nullity 与 full / partial / gap 计数 |
| `calibration.csv` | 校准参数与真值可行性诊断 |
| `metrics.csv` | 每个 gene × 分辨率 × 约束级别 × support 的全部指标 |
| `noise_floor.csv` | 劈半噪声底线 |
| `verdict.csv` | 相对噪声底线的判定 |
| `solver.csv` | LP 状态与耗时 |
| `maps.npz` | 真值与替代解的 2D 图 |
| `run_meta.json` | 参数与软件版本 |
| `run.log` | 运行日志 |
