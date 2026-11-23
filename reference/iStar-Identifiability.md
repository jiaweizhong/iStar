# Research Proposal 1  
# Identifiability-Aware Super-Resolution Spatial Transcriptomics

> Phase 0 的可执行数据与实验流程见：[iStar-Identifiability-Phase0-实验协议.md](./iStar-Identifiability-Phase0-实验协议.md)。

> **Phase 0 与方法原型的结果（2026-11-01）**：详见[实验记录](./iStar-Identifiability-Phase0-实验记录.md)第 0 节。本文原文保留，只在相关位置加"结果"标注。
> - P1：✅ 支持。5 张切片、2 种组织都成立。
> - H2：⚠️ 只有弱版本成立。分辨率越高，可行解之间差异越大；但"超出测量噪声"的版本不成立。
> - H3：❌ 在合理的 prior 之间不成立。HIPT、DINOv3、不同种子给出几乎相同的预测，但都离真值较远。
> - 第二种组织：Mouse Brain 没有 H&E；用 DAPI 图跑 iStar（原文最可能的做法）时，整张切片上只比插值好 4%–5%（Breast 为 8%–9%），在预注册的 test ROI 上不优于插值；conformal 区间仍达到 90% 覆盖率（2026-11-02）。Colon（带 H&E）整张切片上 iStar 比插值好约 8%，与 Breast 一致；conformal 覆盖率 0.93；用其他组织校准时三种组织覆盖率 0.895–0.920（2026-11-03）。
> - H4：❌ 只靠约束的区间太宽；✅ 以 iStar 为中心的 conformal 区间可以校准，切片内和跨切片都达到 90% 覆盖率。
> - §7 Go 标准：第 1–5 条和第 7 条满足；**第 6 条不满足**（换 prior / encoder / 种子不会产生明显不同的高分辨率预测）。
> - §8 的方向据此调整为：iStar 预测 + 分层 conformal 校准，而不是 uncertainty head 或集成。
> - 补充：8 μm 下单 gene、单格子的不确定性主要来自测量深度，iStar 已接近理想预测器；但多 gene 聚合读出（组织分割、细胞类型）也只达到两次独立测量间一致性的一半左右。
> - **定位调整（2026-11-03）**：UTOPIA（[UTOPIA.pdf](./UTOPIA.pdf)，iStar 同组，bioRxiv 2026-03）已覆盖"与模型无关的 conformal 置信度 + 按分辨率控制 FDR"。本工作不再开发新方法，改为三个层次的可靠性审计：测量限制、预测偏差、校准的脆弱性。见 §9 和实验记录第 5 节。

> **复核结论（2026-08-14）：总体合理，建议继续 Phase 0。** 该 proposal 准确抓住了 iStar 的核心逆问题，但需区分三层概念：线性聚合算子的结构不可辨识性是数学事实；加入非负、空间和形态约束后的“有效歧义”是待验证的经验问题；模型 posterior 的校准能力则属于预测不确定性问题。

## 0. 假设复核与必要修正

### 0.1 可以保留的核心判断

1. 对每个 gene 独立考虑时，只要有效高分辨率未知量多于独立 spot 测量，且聚合矩阵没有额外独立约束，线性系统通常不唯一；
2. spot reconstruction 一致不能推出亚 spot expression 正确；
3. iStar 在 spot 外区域没有 transcriptomic measurement 约束，这些位置的预测完全由 histology representation 与训练分布外推；
4. Xenium pseudo-Visium 可以直接测量“同一 spot observation 下的高分辨率歧义”，因此本 proposal 具有低成本可验证性。

### 0.2 必须收紧的表述

- **H1 不是经验假设，而是结构命题。** 实验应验证现实约束后是否仍存在足够大的、具有生物可接受性的 feasible set。
- **H2 只在条件成立时成立。** 分辨率提高而独立观测数和 rank 不增加时，null-space dimension 不减；但非负性、重叠测量、表达上界和形态先验可能使“归一化有效歧义”不单调。
- **H3 需要可操作定义。** “依赖 prior”应通过更换或扰动 histology encoder、打乱 H&E—spot 对应、改变预训练域和随机种子来测量，不能只由 null-space dimension 间接推断。
- **必须区分 measured 与 unmeasured support。** spot 外对应 $`A`$ 的 zero columns，若不单独报告，这种平凡不可辨识性会淹没 spot 内更有价值的问题。
- **必须区分 identifiability 与 uncertainty。** feasible range 是约束集合下的 set identification；模型给出的 $`\sigma_x`$ 是否可信，还需用 Xenium 真值验证 coverage、calibration 与 sharpness。

## 1. 研究对象与核心问题

本项目以 **iStar** 为主要研究对象。

iStar 将 H&E 图像映射到高分辨率 superpixel-level gene expression，并利用 spot-level spatial transcriptomics 作为 weak supervision。其基本约束可以写成：

```math
y = Ax,
```

其中：

- $`x \in \mathbb{R}_+^n`$：high-resolution / superpixel-level gene expression；
- $`y \in \mathbb{R}_+^m`$：observed spot-level gene expression；
- $`A \in \mathbb{R}^{m\times n}`$：superpixel 到 spot 的 aggregation operator。

在 super-resolution 设置中通常：

```math
n > m.
```

因此高分辨率表达恢复本质上是一个 **underdetermined inverse problem**。

本项目核心问题是：

> **在只有 spot-level measurement 和 histology prior 的情况下，super-resolution gene expression 是否真正 identifiable？**

进一步地：

> **模型输出的高分辨率表达中，有多少是 observed transcriptomics 真正支持的，有多少主要由 morphology prior 决定？**

---

## 2. 现有方法中的潜在 flaw

iStar 的重要创新是：

- 使用 pretrained hierarchical histology representation；
- 在 superpixel 级别预测 expression；
- 将 superpixel prediction 聚合回 spot；
- 用 spot-level expression 定义 weakly supervised loss；
- 使用 Xenium 构造 pseudo-Visium，并保留高分辨率 expression 作为 evaluation truth。

这一设计比简单 dense interpolation 更合理，但它无法自动解决高分辨率恢复的不可辨识性。

如果存在两个不同的 high-resolution maps：

```math
x_1 \neq x_2,
```

但：

```math
Ax_1 = Ax_2 = y,
```

那么二者在 spot-level reconstruction 上完全等价。

因此：

```math
\boxed{ \text{spot consistency} \neq \text{high-resolution correctness} }
```

这是一个结构性问题，而不是某个 backbone 或 optimizer 的问题。

---

## 3. 数学依据

因为：

```math
A \in \mathbb{R}^{m\times n}, \qquad n>m,
```

所以：

```math
\operatorname{rank}(A)\le m<n.
```

根据 rank-nullity theorem：

```math
\dim \ker(A) = n-\operatorname{rank}(A) >0.
```

因此一定存在非零：

```math
z \in \ker(A),
```

使得：

```math
Az=0.
```

于是对任意 feasible solution $`x`$：

```math
A(x+z)=Ax.
```

进一步，如果 $`x\ge0`$，对足够小的 $`\epsilon`$：

```math
x' = x+\epsilon z \ge 0,
```

仍然满足：

```math
Ax'=Ax.
```

所以即使加入 non-negativity，也通常不能保证 uniqueness。

---

## 4. 核心命题与 Hypotheses

### P1 — Structural Non-identifiability

在只有 spot-level 线性聚合约束且 $`\operatorname{rank}(A)<n`$ 时，high-resolution expression 不具点识别性。该项是数学命题；Phase 0 的任务是测量非负、平滑和形态约束后剩余的 **effective ambiguity**。

### H2 — Resolution-Amplified Ambiguity

当输出 resolution 提升：

```math
n\uparrow,
```

而 spot 数 $`m`$ 不变时：

```math
\dim\ker(A)
```

在独立测量数与 rank 不增加时通常增加。需要检验的是：按表达动态范围、superpixel 数和空间尺度归一化后，实际 feasible disagreement 是否也增加。

因此：

```math
\boxed{ \text{higher super-resolution} \Rightarrow \text{larger feasible solution space} }
```

> **结果**：原始 rel_L1 在 5 张切片上都随分辨率提高而显著增大（+0.51 到 +0.77）。但真值本身的 Poisson 噪声增长更快，扣除噪声底线后反而下降。所以只能写"可行解之间的差异更大"，不能写"超出噪声的歧义更大"。

### H3 — Prior Dependence

当 weak measurement constraint 无法唯一确定 $`x`$ 时，高分辨率预测对 histology prior 的选择和扰动更敏感。该假设至少应通过 encoder/domain/seed sensitivity 与 H&E—expression correspondence perturbation 检验。

> **结果**：不支持。在 spot 拟合程度相近的 prior 之间（HIPT、DINOv3、5 个种子），iStar 的预测几乎相同（彼此 rel_L1 0.21–0.30），而它们离真值是 0.43–0.94。只有打乱 H&E 与位置的对应关系才会改变结果，但这同时也会让 spot 拟合变差。所以问题不在"对 prior 敏感"，而在"稳定地偏离真值，且无法自察"。

### H4 — Calibratable Set or Posterior Uncertainty

由 feasible-set bounds 或 probabilistic predictor 给出的 uncertainty，应在 Xenium 高分辨率真值上具有可校准性：标称覆盖率与经验覆盖率接近，同时区间不能依靠无限变宽获得虚假覆盖。

> **结果**：
> - feasible-set bounds 能覆盖真值（≥ 0.999），宽窄也和误差相关（Spearman 0.41–0.47），但太宽：spot 内宽度中位数为允许范围的 54%–100%；
> - 以 iStar 为中心的分层 conformal 区间可以校准：切片内覆盖率 0.90，跨切片 0.91，宽度只有允许范围的 4%–15%；
> - 但 8 μm 下区间几乎处处宽于预测值本身，需要理想预测器对照来解释。

---

# 5. Phase 0：低成本验证

目标是：

> **在训练任何新模型之前，先判断这个 flaw 在实际数据中是否足够严重。**

---

## Audit 1 — Null-Space Stress Test

### 数据

优先使用 iStar 对应的公开 Xenium breast-cancer data，或其他公开 high-resolution SST 数据。

### Step 1

取真实 high-resolution expression：

```math
x_{\mathrm{GT}}.
```

### Step 2

构建 pseudo-Visium：

```math
y=Ax_{\mathrm{GT}}.
```

### Step 3

不能只抽取任意 null-space vector 后选择 $`\epsilon`$。Xenium 表达通常稀疏，$`x_{\mathrm{GT}}`$ 含大量零值，任意 $`z`$ 可能不存在非零双向步长满足非负性。更稳健的主分析应直接求解约束优化：在固定 $`Ax=y`$ 下最大化与真值的差异，或分别求每个位置的最小值与最大值。

null-space perturbation 可保留为诊断性构造。寻找：

```math
z\in\ker(A).
```

构造：

```math
x_\epsilon = x_{\mathrm{GT}}+\epsilon z.
```

并约束：

```math
x_\epsilon\ge0.
```

### Step 4

因为：

```math
Az=0,
```

所以：

```math
Ax_\epsilon=Ax_{\mathrm{GT}}.
```

即：

```math
RMSE_{\mathrm{spot}}=0.
```

### Step 5

计算 high-resolution：

```math
PCC(x_\epsilon,x_{\mathrm{GT}})
```

```math
SSIM(x_\epsilon,x_{\mathrm{GT}})
```

```math
RMSE(x_\epsilon,x_{\mathrm{GT}}).
```

同时按 gene expression sparsity、动态范围和空间变异程度分层，并报告 normalized RMSE、top-k support overlap 与空间频谱差异，避免 PCC/SSIM 被大量零值或平滑背景主导。

### 关键 Figure

横轴：

```math
\epsilon
```

纵轴：

- spot-level RMSE；
- high-resolution PCC；
- high-resolution SSIM。

希望观察：

```text
Spot RMSE       : 0 → 0 → 0 → 0
High-res PCC    : 1.0 → 0.8 → 0.5 → 0.2
High-res SSIM   : 1.0 → 0.7 → 0.4 → 0.1
```

如果出现类似结果，就直接说明：

> **完全相同的 spot-level observation 可以对应完全不同的 high-resolution solution。**

---

## Audit 2 — Resolution vs. Ambiguity

主分析分别构建：

- 32 μm；
- 16 μm；
- 8 μm；

或其他对应 iStar super-resolution ratios 的 aggregation operator。64 μm 仅作为低分辨率 sanity check，不进入主分析统计。

每个 resolution 计算：

```math
n/m,
```

```math
\operatorname{rank}(A),
```

```math
\dim\ker(A),
```

以及在固定：

```math
Ax=y
```

下可达到的 maximum high-resolution disagreement。

分析必须分别在以下 support 上完成：

1. spot 覆盖内部；
2. spot 间隙；
3. 整张组织区域。

其中 spot 间隙若对应 $`A`$ 的 zero columns，应明确标记为 **unmeasured extrapolation**，不与 spot 内 structural ambiguity 合并。

研究：

```math
\text{Resolution} \rightarrow \text{Null-space Dimension} \rightarrow \text{Ambiguity}.
```

### 关键结论目标

如果：

```math
\text{Resolution}\uparrow \Rightarrow \dim\ker(A)\uparrow \Rightarrow \text{High-res uncertainty}\uparrow,
```

则可以提出：

> **super-resolution factor 本身应该和 identifiability 一起报告。**

---

## Audit 3 — Biologically Plausible Alternative Solutions

单纯 random null-space perturbation 容易被质疑不符合 biology。

因此进一步解决：

```math
\max_x D(x,x_{\mathrm{GT}})
```

subject to：

```math
Ax=y,
```

```math
x\ge0,
```

并加入：

### Spatial smoothness

```math
TV(x)\le\tau.
```

### Spatial autocorrelation

约束 Moran's $`I`$ 在真实 gene expression 的合理范围内。

### Morphology consistency

要求 expression 与 H&E morphology feature 保持合理的局部相关结构。

这些阈值必须从独立训练数据或 training fold 估计，不能利用 test Xenium 真值调到恰好允许目标 alternative。还应加入每个 gene 的总量或动态范围上界，使 feasible set 有界。

真正想回答的是：

> **即使 alternative solutions 都是 spatially smooth / biologically plausible，是否仍然存在显著 ambiguity？**

如果答案仍然是 yes，问题就很强。

---

# 6. Potential Metric：Identifiability Uncertainty

对于每个 high-resolution unit $`j`$，求：

```math
x_j^{\min} = \min x_j,
```

```math
x_j^{\max} = \max x_j,
```

subject to：

```math
Ax=y,\quad x\ge0,
```

以及必要的 biological constraints。

若某个 superpixel 从未被任何 spot 覆盖，对应列在 $`A`$ 中全为零，则仅靠 $`Ax=y,\ x\ge0`$ 会使 $`x_j^{\max}`$ 无界。此时应将该位置标为“measurement-unidentified”，或用预先声明的表达上界/概率先验单独分析，不能报告有限的 measurement-supported uncertainty。

定义：

```math
U_j = x_j^{\max}-x_j^{\min}.
```

得到：

> **Identifiability Uncertainty Map**

解释：

- $`U_j`$ 小：该位置由 measurement 强约束；
- $`U_j`$ 大：该位置主要依赖 prior。

进一步可以定义 gene-level：

```math
U_g = \frac{1}{N}\sum_j U_{jg}.
```

这样就可以比较：

- 哪些 genes 更 identifiable；
- 哪些 tissue regions 更 identifiable；
- resolution 提升后 uncertainty 如何变化。

---

# 7. Go / No-Go Criteria

## Go

继续做完整模型论文的条件：

1. spot reconstruction 误差（spot RMSE）小于预注册数值容差；
2. high-resolution PCC / SSIM 可以显著变化；
3. 归一化 effective ambiguity 随 resolution 增加，且结果不是由 spot 外 zero columns 单独驱动；
4. 加入 smoothness / morphology constraints 后 ambiguity 仍明显；
5. 某些 genes / regions 的 uncertainty 特别高；
6. prior/encoder/seed perturbation 能产生 spot-consistent 但高分辨率不同的预测；**（结果：不满足）**
7. proposed interval 或 posterior uncertainty 在 Xenium 真值上可校准。**（结果：conformal 区间满足）**

## No-Go

停止该方向的条件：

1. realistic constraints 几乎唯一确定 solution；
2. high-resolution alternatives 差异极小；
3. ambiguity 只存在于人为构造的极端 perturbation；
4. morphology prior 已经足够稳定地压缩 feasible set；
5. ambiguity 主要来自完全未测量的 spot 间隙，而 spot 内解在现实约束下基本稳定；
6. uncertainty head 无法在独立 Xenium section/patient 上获得合理的 coverage–sharpness trade-off。

---

# 8. Model Modification：Identifiability-Aware iStar

如果 audit 成立，不再只预测：

```math
\hat x=f(H,y),
```

而是预测：

```math
p(x|H,y),
```

或者：

```math
(\hat x,\sigma_x)=f(H,y).
```

### Possible architecture

```text
H&E
 ↓
Pretrained Histology Encoder
 ↓
High-resolution Expression Predictor
 ↓
Spot Aggregation Constraint
 ↓
Uncertainty / Posterior Head
 ↓
Expression + Confidence
```

### Possible Loss

```math
L = L_{\mathrm{spot}} + \lambda_1 L_{\mathrm{morph}} + \lambda_2 L_{\mathrm{uncertainty}} + \lambda_3 L_{\mathrm{consistency}}.
```

模型最终回答：

> “预测是什么？”

同时回答：

> “这个预测有多少是真的被 measured data 支持？”

仅增加 uncertainty head 并不能自动得到可信 posterior。训练与评测至少需要：

- 明确的 count/noise likelihood 或 conformal/set-valued objective；
- 区分 epistemic、measurement 与 extrapolation uncertainty；
- 在患者或切片级独立 Xenium 数据上检查 coverage、calibration error 与 interval width；
- 与 bootstrap ensemble、deep ensemble、conformal interval 和简单 feasible LP bounds 比较。

> **结果**：
> - 集成（不同种子、不同 encoder）的分歧远小于真实误差，不能当作不确定性；
> - feasible LP bounds 太宽；
> - 把预测投影回可行集不能提高准确度；
> - 用高分辨率监督训练的先验只带来约 3% 的提升，在这套特征下 H&E 的信息量本身有限。
>
> 因此模型改造的主线改为：以 iStar 预测为中心，按 spot 内 / gap、表达量、分辨率分层做 conformal 校准，并按可信度自适应选择输出分辨率。
>
> **补充（2026-11-03）**：这条主线的思路已被 UTOPIA 覆盖，只保留"不依赖 gene 的跨组织校准"作为新增部分。后续的模型改造尝试也都按预注册判定失败：
> - 按 spot 观测缩放；
> - 用 Poisson 损失重新训练：修好了底色，但表达区域变差；
> - 学习型自适应区间（CQR）。

---

# 9. Expected Contribution

这篇工作的 contribution 可以定位为：

1. 形式化证明 weakly supervised ST super-resolution 的 non-identifiability；
2. 提出低成本 empirical null-space audit；
3. 建立 resolution–ambiguity relationship；
4. 提出 identifiability uncertainty metric；
5. 提出 uncertainty-aware super-resolution model。

> **修订（2026-11-03）**：第 5 条已被 UTOPIA 覆盖（与模型无关的 conformal 置信度、按分辨率控制 FDR），我们改进模型和校准的尝试也都没有在全部预注册场景下成功，所以**不再开发新方法**。论文改为一篇三个层次的可靠性审计：
> 1. **测量**：观测信息足以约束高分辨率表达吗？可行解集审计、理论命题（歧义与深度无关，噪声随深度下降）、理想预测器对照（原第 1–4 条）；
> 2. **预测**：模型有没有系统性错误？常用指标能否反映？原文评估方式的审计、底色偏差的机制、Poisson 重训练的此消彼长；
> 3. **推断（重点）**：校准数据有限或不具代表性时，FDR 校准的发现可靠吗？与受 UTOPIA 启发的局部校准对照、边际覆盖率与 FDP 的分离、校准代表性实验。
>
> 三个层次是不同的可靠性风险，不声称它们之间存在已证明的因果链。详见实验记录第 5 节。

---

# 10. Potential Paper Titles

> **当前首选（2026-11-03）**：*How Reliable Is Histology-Guided Spatial Transcriptomics Super-Resolution? A Systematic Audit of Measurement, Prediction, and Calibration*。如果校准部分最终成为最强的结果，可以改为 *When Calibration Is Not Enough: Evaluating Molecular Discovery Reliability in Super-Resolution Spatial Transcriptomics*。下面的旧标题会让审稿人期待一个新的预测方法，不再使用。

- **Are Super-Resolved Spatial Transcriptomes Identifiable from Spot-Level Measurements?**
- **Identifiability-Aware Spatial Transcriptomics Super-Resolution**
- **When Higher Resolution Means Higher Ambiguity: Auditing Histology-Guided Spatial Transcriptomics**
- **Uncertainty-Aware Super-Resolution Spatial Transcriptomics under Weak Spot-Level Supervision**

---

# 11. 最小可行研究路径

### Step 1

下载 Xenium high-resolution expression。

### Step 2

模拟 pseudo-Visium aggregation。

### Step 3

构建 aggregation matrix $`A`$。

### Step 4

做 rank / null-space analysis。

### Step 5

做 feasible perturbation。

### Step 6

画：

```math
\text{spot consistency vs high-resolution disagreement}.
```

### Step 7

再决定是否值得 reproduce iStar 并开发新模型。

核心原则：

> **先证明 inverse problem 的实际严重程度，再投入 GPU 和模型开发。**
