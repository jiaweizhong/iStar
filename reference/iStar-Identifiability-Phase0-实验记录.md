# iStar Identifiability：Phase 0 实验记录

> 对应协议：[iStar-Identifiability-Phase0-实验协议.md](./iStar-Identifiability-Phase0-实验协议.md)  
> 对应研究计划：[iStar-Identifiability.md](./iStar-Identifiability.md)  
> 最后更新：2026-10-29  
> 当前状态：Breast Sample 1 与 Mouse Brain Replicate 1 的冒烟测试已完成；正式 3–5 ROI run 未开始。

## 0. 当前结论摘要

1. **spot 内的有效歧义在两个组织中都存在，且超出 Poisson 噪声。** 约束为非负 + 表达上界 + TV 预算时，所有替代解都在 spot 容差内，gap 已固定为真值。在这些条件下，两个组织的高表达 gene 在 32/16/8 μm 都满足 §14.1 的"实质差异"（相对噪声底线判定）。8 μm 时 top-10% 重合只有 0.01–0.04，噪声底线为 0.32–0.51。
2. **稀疏和中等表达 gene 在 8 μm 无法和噪声区分。** 两个组织都如此：乳腺的 CLCA2，小鼠的 Chodl、Chrm2。
3. **H2（分辨率放大歧义）在两个组织的高表达 gene 上一致初步成立。**
   - 主指标为原始 rel_L1，6/6 个高表达 gene 从 32 到 8 μm 单调上升，其中乳腺的 GATA3 在 32 → 16 μm 持平；
   - 稀疏 gene 不单调；
   - 扣除噪声底线后，两个组织的 rel_L1 比值都随分辨率提高而**下降**；
   - 尚未做统计检验。
4. **64 μm 只放附录。** superpixel 比 spot 还大，面积加权模型失配：乳腺的容差尺度 $`\kappa`$ 达到 10–14，小鼠达到 3–5。
5. **Go/No-Go：冒烟级别两个组织都偏向 Go。** §14.1 的第 1–4 条两个组织都满足，第 5 条在高表达 gene 上满足。小鼠是冻结配置后的第一次独立应用，test ROI 没有用于开发。正式判定要等按冻结配置跑的 3–5 个正式 ROI，并给出置信区间。

---

## 1. 数据与环境

| 项目 | Breast | Mouse Brain |
|---|---|---|
| 数据集 | 10x Xenium Human Breast Cancer preview，Sample 1 Replicate 1（FFPE） | 10x Fresh Frozen Mouse Brain Replicates，Replicate 1（`Xenium_V1_FF_Mouse_Brain_MultiSection_1`） |
| 路径 | `/data/datasets/10Xgenomics/xenium_breast_sample1/` | `/data/datasets/10Xgenomics/xenium_mouse_brain_rep1/` |
| 版本 | `Xenium-1.0.1`，原型仪器 | `xenium-1.0.2` |
| Panel | Breast Cancer TME，280 + 33 custom = 313 genes | Mouse Brain GEX，248 genes |
| 校验 | 10 个下载文件的 md5 均与官方一致 | zip 大小与官方 Content-Length 一致（15,452,359,132 B），解压时 CRC 通过；md5 未核对 |
| 原始文件 | `outs.zip`、H&E OME-TIFF、H&E alignment CSV、panel TSV/JSON | `outs.zip`；无 H&E |
| 解压文件 | `outs/` 下：transcripts、cells、cell_feature_matrix.h5、cell/nucleus boundaries、experiment.xenium、gene_panel.json、metrics_summary.csv | 同左 |

Transcript 过滤：

| 步骤 | Breast | Mouse Brain |
|---|---|---|
| 全部 transcripts | 42,638,083 | 62,744,602 |
| qv ≥ 20 | 34,493,510 | 49,666,550 |
| 再去除 control features | 34,442,716 | 49,587,802 |

计算环境：CPU-only，Python 3.14.4，numpy 2.5.4，scipy 1.18.1（HiGHS LP），pandas 3.1.0，pyarrow 26.0.0，版本锁定见 [requirements.txt](../requirements.txt)。每次冒烟测试耗时 15–25 s，最大单个 LP 约 5.5 s。

## 2. 数据格式核查（协议 §6.1 / §6.2）

**两个数据集共有的格式**
- `feature_name` 以 bytes 存储，读入后需要解码；
- `cell_id` 为 int32，−1 表示未分配到细胞；
- 坐标单位为 μm；`pixel_size` = 0.2125。

**Control features**
- Breast：228 个，前缀四类：`BLANK_`、`NegControlCodeword_`、`NegControlProbe_`、`antisense_`；
- Mouse：293 个，前缀三类，没有 `antisense_`；
- 过滤后 gene 数与各自的 panel 完全一致（313 / 248）。

**质量阈值**
- Breast gene transcript 中 qv ≥ 20 的比例为 0.8117，与 `metrics_summary.csv` 的 `fraction_transcripts_decoded_q20` 完全一致，因此确定官方阈值为 qv ≥ 20。

**Breast H&E 配准**
- 图像大小 24241 × 30786 × 3，像素 0.363788 μm；
- alignment CSV 把 **H&E 像素映射到 Xenium morphology 像素**：缩放系数 1.7125 ≈ 0.3638 / 0.2125；
- 行列式为负，说明含 **y 轴翻转**；
- 换算到 μm 需再乘 0.2125；
- 20 个 landmark 的目视检查**尚未完成**。

---

## 3. 冒烟测试设置（冻结配置）

代码：[scripts/phase0_smoke.py](../scripts/phase0_smoke.py)。两个组织使用同一配置，只有 marker gene 不同。marker 都在看到结果前指定：乳腺为 ERBB2，小鼠为 Slc17a7。

### 3.1 ROI 与 gene

- ROI 大小 1024 × 1024 μm，四级网格严格嵌套；
- 候选窗口须满足：所有 64 μm bin 都是组织，即计数 ≥ 非空 bin 中位数的 25%；
- **Test ROI** 取最密的窗口，**Calibration ROI** 取与之不重叠的次密窗口；
- gene 在 calibration ROI 中按 §5.2 分层选定后固定，五层为：marker、high（计数最高）、medium（计数中位）、sparse（计数 ≥ 100 中最低）、spatially variable（计数 ≥ 500 中 Moran's I 最高）。

### 3.2 Pseudo-Visium 与聚合算子

- spot 直径 55 μm，中心间距 100 μm，六边形排布，只保留完全落在 ROI 内的 spot，共 $`m=105`$ 个，覆盖 ROI 面积的 23.8%；
- $`A_{ij}`$ 为 superpixel $`j`$ 的面积中落在 spot $`i`$ 内的比例，用 0.25 μm 细网格计算，spot 面积误差为 0.011%；
- 记 $`c_j=\sum_i A_{ij}`$ 为覆盖比例：$`c_j\ge0.999`$ 为 full，$`0<c_j<0.999`$ 为 partial，$`c_j=0`$ 为 gap。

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

约束分三级逐级加：`nonneg` → `+upper` → `+upper+TV`。另外跑了 §8.1 的解析式重分配 `analytic_concentrate` 作为 sanity check。

**LP 目标**：令 $`s_j=+1`$（若 $`x_{\mathrm{GT},j}`$ 不高于其所属 spot 的均值）或 $`-1`$，求 $`\max_x\sum_j s_j c_j x_j`$。所得替代解给出的是"最大差异"的**下界**。

### 3.4 指标与判定

- **主指标只比较 spot 内的质量** $`c_j x_j`$ 与 $`c_j x_{\mathrm{GT},j}`$，只在被覆盖的 superpixel 上计算。指标包括：rel_L1（每个 spot 内只是重新分配时，上限为 2）、NRMSE、SSIM（7×7 窗口）、top-10% 重合。
- **噪声底线**：用 seed 0 把 test ROI 的 transcript 随机劈成两半，用同样的口径计算两半之间的指标。半深度比全深度噪声更大，所以这个底线偏保守。
- **"实质差异"判定**：§14.1 的三条阈值改为相对噪声底线来量，满足任一条即可：
  - SSIM 比底线低 ≥ 0.20；
  - top-k 重合比底线低 ≥ 0.20；
  - NRMSE ≥ 1.2 × 底线。

---

## 4. 协议修正（2026-10-29 冻结）

以下修正都在 Breast 冒烟测试中确定，已在脚本中实现：

| # | 修正 | 理由 |
|---|---|---|
| 1 | 主指标只比较 spot 内质量 $`c_jx_j`$；LP 目标同样按 $`c_j`$ 加权 | 不加权时，LP 会把质量转移到覆盖比例很小的 partial superpixel 上（$`x_j=y_i/c_j`$），这些质量其实在 spot 外，rel_L1 被放大到 100–350。另外 32 μm 下被覆盖的 superpixel 几乎全是 partial |
| 2 | 所有指标同时报告劈半噪声底线，"实质差异"相对底线判定 | 高分辨率下真值本身含大量 Poisson 噪声，稀疏 gene 尤其明显 |
| 3 | $`y`$ 用 spot 内直接计数，并配合容差 $`\varepsilon`$ | $`Ax_{\mathrm{GT}}`$ 与直接计数相差 2%–20%，且随分辨率变化，会导致不同分辨率比较的是不同的观测 |
| 4 | 上界、TV 预算、容差与 gene 选择都来自独立的 calibration ROI | 避免用 test 真值调阈值（§13） |
| 5 | 容差尺度 $`\kappa`$ 按 gene 单独估计 | 混在一起估时被大量稀疏 gene 主导，对高表达 gene 太紧，对稀疏 gene 太松 |
| 6 | H2 的主指标为原始 rel_L1，即 §9 的 $`\mathcal A_{g,r}`$（D 取 L1）；扣除噪声底线后的指标为必报的次要指标 | 与 §9 的定义及 LP 的优化目标一致 |
| 7 | 64 μm 不进入主分析，只放附录 | superpixel 比 spot 还大，模型失配 |

Breast 的 test ROI（原点 (384, 1664) μm）在冒烟测试中反复用于开发，**不得作为正式 run 的 test ROI**。Mouse 的 test ROI 只在冻结配置下跑过一次。

---

## 5. Breast Sample 1 结果

结果目录：`results/phase0/smoke_breast_s1/`

### 5.1 ROI 与 gene

**ROI**
- Test ROI 原点 (384, 1664) μm，含 1,581,644 条 transcript；
- Calibration ROI 原点 (5184, 2816) μm，含 1,536,927 条 transcript。

**Gene**

| 分层 | Gene | Calibration ROI 计数 | Moran's I (32 μm) |
|---|---|---|---|
| marker | ERBB2 | 87,981 | 0.71 |
| high | GATA3 | 71,358 | 0.75 |
| medium | CD163 | 1,338 | 0.27 |
| sparse | CLCA2 | 108 | 0.03 |
| spatially variable | SCD | 53,739 | 0.77 |

### 5.2 校准诊断：真值是否落在可行集内

| Gene | $`\kappa`$：8 / 16 / 32 / 64 μm | 真值满足容差的 spot 比例 | 真值 TV / 预算 |
|---|---|---|---|
| ERBB2 | 0.75 / 1.67 / 3.62 / 12.6 | 0.98 / 1.00 / 0.97 / 0.99 | 1.06 / 1.08 / 0.95 / 0.80 |
| GATA3 | 0.79 / 1.60 / 4.37 / 14.4 | 0.98 / 0.99 / 1.00 / 1.00 | 1.21 / 1.18 / 1.03 / 0.87 |
| SCD | 0.73 / 1.43 / 2.87 / 10.1 | 0.97 / 0.98 / 0.93 / 1.00 | 0.97 / 1.00 / 0.98 / 0.84 |
| CD163 | 0.59 / 1.13 / 1.95 / 2.02 | 0.94 / 0.93 / 0.99 / 0.86 | 1.16 / 1.18 / 1.21 / 1.20 |
| CLCA2 | 0.24 / 0.46 / 0.60 / 0.66 | 0.95 / 0.98 / 0.98 / 0.96 | 1.30 / 1.28 / 1.35 / 1.43 |

- 真值 ≤ 上界的比例 ≥ 0.996；
- 真值 TV / 预算 > 1 时，替代解被迫比真值更平滑，一部分差异是被约束逼出来的。CD163、CLCA2 在所有分辨率，GATA3 在 8/16 μm 属于这种情况；
- LP 共 80 个，78 个求解成功；CLCA2 在 64 μm 的 `+upper` 与 `+upper+TV` 无可行解。

### 5.3 主结果：`+upper+TV`，spot 内质量

格式为"替代解 / 噪声底线"。"高表达"一行是 ERBB2、GATA3、SCD 三者的范围：

| 指标 | Gene | 8 μm | 16 μm | 32 μm | 64 μm（附录） |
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

扣除噪声底线后（高表达 gene，8 / 16 / 32 μm）：
- rel_L1 / 底线：1.5–2.3 / 2.0–2.6 / 3.8–4.3；
- SSIM 比底线低：0.32–0.56 / 0.30–0.40 / 0.37–0.44；
- top-k 比底线低：0.27–0.39 / 0.40–0.46 / 0.46–0.51。

32 → 16 → 8 μm 的逐 gene 单调性（✅ 表示随分辨率提高单调变差）：

| 指标 | ERBB2 | GATA3 | SCD | CD163 | CLCA2 |
|---|---|---|---|---|---|
| rel_L1（主指标） | ✅ 0.68 → 0.74 → 1.21 | ✅ 0.79 → 0.79 → 1.12（32 → 16 持平） | ✅ 0.76 → 0.93 → 1.56 | ❌ 1.99 → 2.49 → 2.31 | ❌ 3.11 → 2.87 → 2.93 |
| SSIM | ✅ 0.60 → 0.57 → 0.13 | ❌ 0.51 → 0.57 → 0.23 | ✅ 0.57 → 0.47 → 0.03 | ❌ 0.10 → 0.22 → 0.41 | ❌ 0.22 → 0.69 → 0.89 |
| top-k | ✅ 0.36 → 0.17 → 0.02 | ✅ 0.26 → 0.15 → 0.04 | ✅ 0.38 → 0.22 → 0.03 | ✅ 0.13 → 0.04 → 0.00 | ❌ 0.08 → 0.04 → 0.04 |

Moran's I（真值 → 替代解，8 / 16 / 32 μm）：

| Gene | 8 μm | 16 μm | 32 μm |
|---|---|---|---|
| ERBB2 | 0.54 → 0.57 | 0.60 → 0.54 | 0.53 → 0.32 |
| GATA3 | 0.53 → 0.59 | 0.59 → 0.57 | 0.54 → 0.29 |
| SCD | 0.61 → 0.57 | 0.69 → 0.57 | 0.63 → 0.41 |

---

## 6. Mouse Brain Replicate 1 结果

结果目录：`results/phase0/smoke_mouse_rep1/`

### 6.1 ROI 与 gene

**ROI**
- Test ROI 原点 (7552, 5056) μm，含 1,462,024 条 transcript；
- Calibration ROI 原点 (8256, 4032) μm，含 1,394,906 条 transcript。

**Gene**

| 分层 | Gene | Calibration ROI 计数 | Moran's I (32 μm) |
|---|---|---|---|
| marker | Slc17a7 | 78,315 | 0.26 |
| high | Nrn1 | 55,522 | 0.42 |
| medium | Chrm2 | 2,939 | 0.29 |
| sparse | Chodl | 117 | 0.14 |
| spatially variable | Rorb | 16,882 | 0.80 |

### 6.2 校准诊断

| Gene | $`\kappa`$：8 / 16 / 32 / 64 μm | 真值满足容差的 spot 比例 | 真值 TV / 预算 |
|---|---|---|---|
| Slc17a7 | 0.87 / 1.45 / 2.57 / 4.00 | 0.96 / 0.94 / 0.96 / 0.91 | 1.04 / 0.97 / 0.93 / 0.87 |
| Nrn1 | 0.76 / 1.53 / 3.09 / 5.07 | 0.94 / 0.93 / 0.92 / 0.92 | 0.96 / 0.90 / 0.84 / 0.77 |
| Rorb | 0.80 / 1.17 / 2.31 / 3.16 | 0.99 / 0.92 / 0.95 / 0.88 | 0.79 / 0.79 / 0.77 / 0.75 |
| Chrm2 | 0.60 / 0.83 / 1.48 / 2.35 | 0.94 / 0.93 / 0.95 / 0.93 | 0.94 / 0.90 / 0.86 / 0.89 |
| Chodl | 0.03 / 0.22 / 0.50 / 0.56 | 0.93 / 0.96 / 0.98 / 0.97 | 1.13 / 0.96 / 0.93 / 0.83 |

- 与乳腺相反，小鼠的 TV 预算大多**宽于**真值（比值 0.75–1.04），所以替代解的差异不是被约束逼出来的；
- Rorb 的真值超出上界的比例随分辨率变粗而增加，真值 ≤ 上界的比例在 8/16/32/64 μm 分别为 0.999 / 0.977 / 0.941 / 0.767，说明 calibration ROI 的表达峰值低于 test ROI；
- LP 共 80 个，76 个求解成功；Nrn1 和 Rorb 在 64 μm 的 `+upper` 与 `+upper+TV` 无可行解。

### 6.3 主结果：`+upper+TV`，spot 内质量

格式同 §5.3。"高表达"一行是 Slc17a7、Nrn1、Rorb 三者的范围；64 μm 只剩 Slc17a7 一个 gene 有解：

| 指标 | Gene | 8 μm | 16 μm | 32 μm | 64 μm（附录） |
|---|---|---|---|---|---|
| rel_L1 | 高表达 | 1.55–1.76 / 0.70–0.77 | 1.09–1.37 / 0.37–0.42 | 0.62–0.83 / 0.19–0.23 | 0.31 / 0.10 |
| | Chrm2 | 2.24 / 1.71 | 2.10 / 1.29 | 1.47 / 0.74 | 0.74 / 0.41 |
| | Chodl | 2.54 / 1.76 | 5.71 / 2.04 | 6.79 / 1.58 | 8.50 / 1.30 |
| SSIM | 高表达 | −0.01–0.09 / 0.58–0.65 | 0.25–0.38 / 0.82–0.88 | 0.47–0.62 / 0.92–0.96 | 0.81 / 0.97 |
| | Chrm2 | 0.09 / 0.18 | 0.08 / 0.30 | 0.21 / 0.59 | 0.52 / 0.77 |
| | Chodl | 0.92 / 0.95 | 0.58 / 0.88 | 0.05 / 0.56 | 0.02 / 0.24 |
| top-10% 重合 | 高表达 | 0.01–0.02 / 0.44–0.51 | 0.05–0.23 / 0.53–0.70 | 0.26–0.47 / 0.81–0.86 | 0.67 / 0.75 |
| | Chrm2 | 0.00 / 0.17 | 0.00 / 0.34 | 0.15 / 0.51 | 0.50 / 0.58 |
| | Chodl | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.08 | 0.13 / 0.18 |

Chodl 在粗分辨率下 rel_L1 > 2。原因是它的真值质量极小，而容差允许 LP 往 $`y=0`$ 的 spot 加入少量 count。这是稀疏 gene 特有的现象，Chodl 不进入主结论。

扣除噪声底线后（高表达 gene，8 / 16 / 32 μm）：
- rel_L1 / 底线：2.2–2.5 / 2.9–3.7 / 3.1–4.5；
- SSIM 比底线低：0.49–0.66 / 0.45–0.63 / 0.34–0.49；
- top-k 比底线低：0.43–0.50 / 0.47–0.60 / 0.39–0.56。

32 → 16 → 8 μm 的逐 gene 单调性：

| 指标 | Slc17a7 | Nrn1 | Rorb | Chrm2 | Chodl |
|---|---|---|---|---|---|
| rel_L1（主指标） | ✅ 0.62 → 1.09 → 1.55 | ✅ 0.83 → 1.37 → 1.76 | ✅ 0.71 → 1.23 → 1.69 | ✅ 1.47 → 2.10 → 2.24 | ❌ 6.79 → 5.71 → 2.54 |
| SSIM | ✅ 0.62 → 0.38 → 0.02 | ✅ 0.47 → 0.25 → −0.01 | ✅ 0.55 → 0.37 → 0.09 | ❌ 0.21 → 0.08 → 0.09 | ❌ 0.05 → 0.58 → 0.92 |
| top-k | ✅ 0.32 → 0.06 → 0.01 | ✅ 0.26 → 0.05 → 0.01 | ✅ 0.47 → 0.23 → 0.02 | ❌ 0.15 → 0.00 → 0.00 | ❌ 全为 0 |

Moran's I（真值 → 替代解）：

| Gene | 8 μm | 16 μm | 32 μm |
|---|---|---|---|
| Slc17a7 | 0.28 → 0.40 | 0.24 → 0.30 | 0.32 → 0.23 |
| Nrn1 | 0.35 → 0.40 | 0.32 → 0.30 | 0.43 → 0.32 |
| Rorb | 0.50 → 0.52 | 0.65 → 0.49 | 0.83 → 0.63 |

---

## 7. 跨组织对比与 §14.1 判定

| §14.1 标准 | Breast Sample 1 | Mouse Rep1 |
|---|---|---|
| 1. spot 误差在容差内 | ✅ 所有替代解 100% 的 spot 在容差内 | ✅ 同左 |
| 2. 存在非平凡替代解 | ✅ | ✅ |
| 3. 现实约束后仍有实质差异 | ✅ 高表达 gene 和 CD163 在所有分辨率满足；CLCA2 在 8 μm 不满足 | ✅ 高表达 gene 在所有分辨率满足；Chrm2、Chodl 在 8 μm 不满足 |
| 4. 结果不由 gaps 驱动 | ✅ gap 固定为真值 | ✅ 同左 |
| 5. 分辨率曲线方向一致 | ✅ 高表达 gene 的 rel_L1 3/3 单调；中等和稀疏 gene 不单调 | ✅ 高表达 gene 的 rel_L1 3/3 单调，中等表达的 Chrm2 也单调；Chodl 不单调 |

**两个组织一致的发现**
- 高表达 gene 在 8 μm 的分布几乎完全可以重排：top-10% 重合只有 0.01–0.04，噪声底线为 0.32–0.51；
- 8/16 μm 的替代解保持了与真值相近的 Moran's I，32 μm 的替代解自相关偏低；
- 原始 rel_L1 随分辨率单调上升，但 rel_L1 / 噪声底线随分辨率提高而下降；
- 稀疏 gene 在 8 μm 和噪声区分不开。

**两个组织的差异**
- 小鼠的 TV 预算宽于真值，乳腺的部分 gene 预算紧于真值。所以小鼠的结果不受"被约束逼出差异"的质疑，证据更干净；
- 扣除噪声后的 SSIM 下降在小鼠中随分辨率提高而增大，乳腺没有一致方向。

## 8. 解读

- **P1 的经验版本在两个组织中都得到支持。** 在 spot 观测几乎相同、表达范围和平滑度都受约束、gap 已知的条件下，spot 内仍可以把 expression 重新分配到几乎不重叠的位置，而且空间自相关仍与真值相近。
- **H2 只能写成弱版本。**
  - 论文里可以写"分辨率越高，与 spot 观测一致的高分辨率解之间差异越大"，两个组织一致；
  - 不能写"分辨率越高，歧义越超出测量噪声"，因为两个组织的 rel_L1 / 底线都随分辨率提高而下降；
  - 研究计划 §0.2 已预见归一化后的有效歧义可能不单调；
  - 稀疏 gene 上没有分辨率效应，这不触发 §14.3 的 No-Go，因为那一条担心的是"效应仅由稀疏 gene 驱动"。
- **gene 的覆盖范围是实际限制。** 中等表达 gene 在 1 mm² 的 ROI 里只有 1,000–3,000 个 transcript，8 μm 下每个 superpixel 平均不到 0.2 个 count，高分辨率的真值本身不稳定。

## 9. 与研究假设的对照

证据级别：探索性。每个组织只有 1 张切片、1 个 test ROI，没有置信区间，不满足协议 §18 的完成定义。

**研究计划的假设**

| 假设 | 状态 | 依据 |
|---|---|---|
| P1 现实约束后仍有有效歧义 | ✅ 初步支持（两个组织） | 高表达 gene 在 spot 内有远超噪声底线的替代解 |
| H2 分辨率放大歧义 | ⚠️ 弱版本初步成立（两个组织的高表达 gene） | 见 §7、§8；尚未做统计检验 |
| H3 prior 依赖 | ⬜ 未测 | 需要 §12 的 H&E prior audit |
| H4 不确定性可校准 | ⬜ 未测 | 需要 Audit 4 的上下界和独立切片 |

**协议 §1 的五个核心问题**

| 问题 | 状态 |
|---|---|
| 1. 现实约束下存在明显不同的可行解 | ✅ 初步支持；Moran's I、sparsity、morphology 约束尚未加入 |
| 2. 有效歧义随分辨率增加 | ⚠️ 同 H2 |
| 3. 乳腺与小鼠脑均能复现 | ✅ 冒烟级别复现 |
| 4. 歧义来自 spot 内部，而非只由 gaps 造成 | ✅ 支持；Audit 3 对 gap 本身的分析尚未运行 |
| 5. 配对 H&E 时不同解保持 morphology consistency | ⬜ 未测 |

## 10. 已知局限

1. 每个组织只有 1 个 test ROI 和 1 个 calibration ROI，没有置信区间，也没有跨 ROI 重复；
2. Breast 的 test ROI 已被反复用于开发；
3. 只有一个 calibration ROI，TV 预算与上界跨区域有偏差：乳腺 TV 比值为 0.80–1.43，小鼠 Rorb 的上界偏低；
4. Moran's I、sparsity 和 morphology 约束尚未加入；
5. LP 给出的是"最大差异"的下界，符号由启发式规则决定，不是全局最大值；
6. 64 μm 下模型失配，结果只放附录；
7. 只做了主分析（gap 固定为真值）：
   - Audit 3（gap 歧义）、Audit 4（逐 superpixel 上下界）尚未运行；
   - layout 平移与 center-assignment 两项 sensitivity 也未运行；
8. Mouse zip 只核对了大小和 CRC，未核对 md5；
9. Breast H&E 的 landmark 检查未完成，H&E prior audit（§12）未开始。

## 11. 下一步

1. **两个组织的正式 run**：
   - 各选 3–5 个 test ROI（不含 Breast smoke ROI）和至少 2 个 calibration ROI，用 20–50 个 gene；
   - TV 预算和上界取各 calibration ROI 的上分位数，让真值尽量落在可行集内；
2. **H2 统计检验**：按 §9 用 mixed-effects 或分层 bootstrap 估计分辨率效应及 95% CI，主指标为 rel_L1；
3. 加入 Moran's I 约束；
4. 运行 Audit 3、Audit 4，以及 layout 平移与 center-assignment 两项 sensitivity；
5. 正式判定 Go 后：Breast Sample 1 Rep2、Mouse Rep2/3，以及 H&E prior audit。

## 12. 复现

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -I scripts/phase0_smoke.py \
  --data /data/datasets/10Xgenomics/xenium_breast_sample1 \
  --out results/phase0/smoke_breast_s1 --marker ERBB2
.venv/bin/python -I scripts/phase0_smoke.py \
  --data /data/datasets/10Xgenomics/xenium_mouse_brain_rep1 \
  --out results/phase0/smoke_mouse_rep1 --marker Slc17a7
```

每个结果目录包含以下文件：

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
