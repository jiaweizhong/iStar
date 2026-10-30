# iStar Identifiability：Phase 0 审计报告

> 协议：[iStar-Identifiability-Phase0-实验协议.md](./iStar-Identifiability-Phase0-实验协议.md) · 研究计划：[iStar-Identifiability.md](./iStar-Identifiability.md) · 更新：2026-10-29

## 1. 结论

**判定：Go。** 按预注册规则，Breast 与 Mouse 的主分析及两项 sensitivity，共 6 个 run，全部满足 §14.1 的各条标准。

| 结论 | 是否支持 | 证据 |
|---|---|---|
| **P1** 现实约束（非负 + 上界 + TV）下，spot 内仍有明显不同的可行解 | ✅ 支持 | 高表达和空间变异 gene 中，相对噪声底线达到"实质差异"的比例：Breast 0.95–1.00，Mouse 0.78–0.94（32/16/8 μm） |
| 歧义来自 spot 内部，而非只由 gaps 造成 | ✅ 支持 | gap 固定为真值，主指标只计 spot 内质量 |
| 两个组织均能复现 | ✅ 支持 | Breast 和 Mouse 都通过 |
| 结论不依赖 spot 几何 | ✅ 支持 | spot 网格平移、center-assignment 两项 sensitivity 都通过 |
| **H2** 分辨率越高，与 spot 观测一致的解之间差异越大 | ✅ 支持（弱版本） | 高表达 gene 的 rel_L1 从 32 μm 到 8 μm 的增量：Breast +0.51 [0.36, 0.61]，Mouse +0.77 [0.47, 1.00] |
| H2 强版本：分辨率越高，歧义越超出测量噪声 | ❌ 不支持 | rel_L1 / 噪声底线在 6 个 run 中都随分辨率提高而下降 |
| 稀疏 gene 也有歧义 | ❌ 不支持 | 8 μm 下实质差异比例 Breast 0.22、Mouse 0.62；分辨率效应为负 |
| H3 prior 依赖、H4 不确定性可校准、H&E morphology consistency | ⬜ 未测 | 安排在 Go 之后 |

**论文里可以写**："在 spot 观测相同的前提下，即使加上表达上界和平滑约束，高表达 gene 的亚 spot 分布仍可以显著不同；分辨率越高，这种差异越大。"

**不能写**："分辨率越高，歧义越超出测量噪声"，也不能把这一结论推到稀疏 gene 上。

## 2. 主要证据

"实质差异"比例，统计对象是高表达和空间变异 gene，约束为 `+upper+TV`，括号内为 95% CI：

| Run | 32 μm | 16 μm | 8 μm |
|---|---|---|---|
| Breast | 1.00 [1.00, 1.00] | 0.96 [0.87, 1.00] | 0.95 [0.81, 1.00] |
| Breast 网格平移 | 1.00 [1.00, 1.00] | 1.00 [1.00, 1.00] | 0.97 [0.90, 1.00] |
| Breast center-assignment | 1.00 [1.00, 1.00] | 0.96 [0.86, 1.00] | 0.94 [0.82, 1.00] |
| Mouse | 0.94 [0.82, 1.00] | 0.87 [0.70, 0.97] | 0.78 [0.54, 0.95] |
| Mouse 网格平移 | 0.88 [0.73, 0.99] | 0.88 [0.76, 0.98] | 0.89 [0.75, 0.99] |
| Mouse center-assignment | 0.92 [0.69, 1.00] | 0.80 [0.59, 0.96] | 0.80 [0.57, 0.95] |

H2 效应，统计对象是高表达 gene：

| Run | rel_L1：8 μm − 32 μm | rel_L1 / 噪声底线：8 μm − 32 μm |
|---|---|---|
| Breast（平移 / center） | 0.51 [0.36, 0.61]（0.50 / 0.52） | −2.57 [−3.19, −1.96] |
| Mouse（平移 / center） | 0.77 [0.47, 1.00]（0.90 / 1.02） | −1.07 [−1.63, −0.55] |

## 3. 方法要点

- **数据**：
  - Breast：Xenium Human Breast Cancer Sample 1 Rep1，313 genes；
  - Mouse：Xenium Fresh Frozen Mouse Brain Rep1，248 genes；
  - 两份数据的 md5 都已核对；过滤条件为 qv ≥ 20，并去掉 control features。
- **Pseudo-Visium**：spot 直径 55 μm、中心间距 100 μm，ROI 为 1024 μm、含 105 个 spot。$`A`$ 按面积加权，观测 $`y`$ 为 spot 内的直接计数。
- **替代解**：用 LP 在 $`|Ax-y|\le\varepsilon`$ 的约束下，把 spot 内质量推离真值，给出的是"最大差异"的下界。gap 固定为真值。
- **校准**：容差、上界和 TV 预算都来自 3 个独立的 calibration ROI，不使用 test ROI 的真值。
- **判定**：主指标只比较 spot 内质量；"实质差异"相对劈半噪声底线判定（SSIM 或 top-k 比底线低 ≥ 0.20，或 NRMSE ≥ 1.2 × 底线）。
- **预注册**（在正式 run 之前冻结）：
  - 每个组织 5 个 test ROI，按规则选出高密度、低密度、组织边界、形态均一、形态异质各一个；
  - 37 个 gene：marker 5 个，high、medium、sparse、空间变异各 8 个；
  - 对 ROI 和 gene 做双向 bootstrap，重抽 2000 次；
  - Go 规则：
    - 所有替代解都满足 spot 容差；
    - 高表达和空间变异 gene 的实质差异比例 CI 下限在三个分辨率都 ≥ 0.5；
    - 高表达 gene 的 Δ 的 CI 下限 > 0。
- **由冒烟测试确定的修正**：
  - 主指标按覆盖比例加权，否则 LP 会把质量藏到 spot 外，rel_L1 虚高到 100+；
  - 观测 $`y`$ 用直接计数；
  - 容差按 gene 单独估计；
  - 64 μm 只放附录，因为模型在这个尺度上失配；
  - 冒烟测试用过的 ROI 不进正式 run。

### 剩余 audit 的预注册规则（2026-10-29，运行前冻结）

**适用范围**
- 沿用正式 run 的 ROI、gene、校准和 `+upper+TV` 约束；
- 分辨率为 32/16/8 μm；
- 统计用双向 bootstrap；
- "dense" 指 marker + high + spatially variable 三层；
- 无可行解在正式结论中排除，同时报告最坏情况。

| Audit | 做法 | 判定 |
|---|---|---|
| Audit 3（gap，§10） | gap 不固定，可在 [0, 上界] 内变动，在 TV 约束下同时把 gap 推离真值 | 描述性：分别报告 gap 和 spot 内的歧义 |
| Moran's I（§8.2） | 把替代解向真值混合，$`x_\lambda=(1-\lambda)x_{\mathrm{alt}}+\lambda x_{\mathrm{GT}}`$，取最小的 λ（步长 0.05）使 Moran's I 落入 3 个 calibration ROI 的 [min, max]，并校验其余约束仍满足 | dense 层"实质差异"比例的 CI 下限在三个分辨率都 ≥ 0.5 |
| Audit 4 / H4（§11） | 每个 (ROI, dense gene, 分辨率) 随机抽 8 个 spot 内和 4 个 gap superpixel（seed 0），在 gap 不固定的可行集上求 $`x_j`$ 的 min 和 max；宽度按上界归一化为 $`\tilde U=(\max-\min)/u`$ | 以下三条同时满足即支持 H4：①真值落在区间内的比例 ≥ 0.90；②spot 内的 $`\tilde U`$ 中位数 ≤ 0.5；③$`U`$ 与均匀分配预测器误差的 Spearman 相关，其 CI 下限 > 0 |
| H3（§12，仅 Breast） | 用 H&E 特征（H/E 染色 OD、核染色比例、纹理、RGB）训练 ridge 回归，训练数据为 calibration ROI，得到 prior $`p`$；再把 $`p`$ 投影到可行集，即 $`\min\sum c_j\lvert x_j-p_j\rvert`$。prior 共五种：正确 H&E、ROI 内打乱、相邻错误区域（平移 1024 μm）、换一种染色标准化、无 H&E（均匀分配） | 正确 H&E 与打乱 H&E 两个解之间"实质差异"（相对噪声底线）的比例，dense 层在 8 μm 的 CI 下限 ≥ 0.5 |
| morphology consistency（§1 Q5） | 加约束：替代解与正确 H&E prior 的加权 L1 距离不超过 calibration ROI 上的值（3 个 ROI 留一法，取最大）；然后再求最大差异 | dense 层"实质差异"比例的 CI 下限在三个分辨率都 ≥ 0.5 |
| §6.2 配准检查 | 32 μm 下 H&E 核染色比例与 Xenium 细胞密度的 Pearson 相关 | 每个 ROI 都 > 0.3 |

### Audit 5：强 H&E prior（iStar 官方代码）的预注册规则（2026-10-29，运行前冻结，仅 Breast）

**训练**
- 使用 iStar 官方代码，默认设置：HIPT 特征、5 个随机种子、400 epoch；
- 训练数据为整张切片的 pseudo-Visium spot（spot 圆盘内的直接计数，313 个 gene）；
- 训练过程不接触 Xenium 高分辨率真值；
- H&E 重采样到与 Xenium 坐标对齐的 0.5 μm/px，所以 iStar 的 16 像素 superpixel 与 8 μm 网格重合。

**评估**
- 在 5 个 test ROI 和 21 个 dense gene 上评估；分辨率 8/16/32 μm，由 8 μm 预测按块求和得到；
- 在全部 superpixel 上计算，并按整张切片的 spot 网格分别报告 spot 内和 gap 两部分。

**问题一：H&E 把空间填上了多少**
- 定义填充比例 $`F=(D_{\text{interp}}-D_{\text{iStar}})/(D_{\text{interp}}-D_{\text{floor}})$；
- 其中 $`D`$ 是与真值的 rel_L1：
  - $`D_{\text{interp}}`$ 是无 H&E 基线，用 σ = 50 μm 的高斯核在 spot 密度之间插值；
  - $`D_{\text{floor}}`$ 是劈半噪声底线；
- 用双向 bootstrap 估计 F 的 95% CI，按下表判定：

| F 的 95% CI | 判定 |
|---|---|
| 上限 < 0.25 | 基本没填上 |
| 下限 > 0.75 | 基本填上 |
| 其他 | 部分填上 |

**问题二：H3（prior 依赖）**
- 用同样的 spot 数据，另外训练两个版本：
  - HIPT 特征在组织内随机打乱后训练；
  - 换用 DINOv3 ViT-B/16 特征训练。若本地权重无法加载，则注明未运行；
- 另外比较 5 个随机种子的单个模型之间的差异；
- 判定：正确特征版与打乱特征版的预测之间，相对噪声底线达到"实质差异"的比例在 8 μm、dense 层的 CI 下限 ≥ 0.5，即支持 H3；
- 同时报告各版本在训练 spot 上的拟合误差，用来确认它们与 spot 观测的一致程度相近。

## 4. 局限

1. **无可行解的处理未预注册。** 主分辨率上无可行解的比例为 Breast 2.7%、Mouse 6.8%。如果把它们计为"无实质差异"，Mouse 在 8 μm 的 CI 下限降到 0.40，不满足 Go 门槛。所以 Mouse 在 8 μm 的结论偏脆弱。
2. calibration 阈值搬到部分 test ROI 时，会把真值排除在可行集外，这正是无可行解的来源。
3. Moran's I、sparsity 和 morphology 约束尚未加入。
4. 每个组织只有 1 张切片。
5. Audit 3（gap 本身的歧义）和 Audit 4（上下界）尚未运行，协议 §18 还差这两项。

## 5. 下一步

1. 运行 Audit 3 和 Audit 4，加入 Moran's I 约束，完成 Phase 0；
2. 进入 §14.2：用同一冻结配置跑 Breast Rep2、Mouse Rep2/3，并做 H&E prior audit。

## 6. 复现

```bash
.venv/bin/python -I scripts/phase0_formal.py --data /data/datasets/10Xgenomics/xenium_breast_sample1 \
  --out results/phase0/formal_breast_s1 --markers ERBB2,ESR1,EPCAM,PTPRC,PECAM1 --exclude-roi 384,1664
.venv/bin/python -I scripts/phase0_formal.py --data /data/datasets/10Xgenomics/xenium_mouse_brain_rep1 \
  --out results/phase0/formal_mouse_rep1 --markers Slc17a7,Gad1,Gfap,Opalin,Siglech
# sensitivity：加 --layout offset 或 --assign center，输出目录加后缀 _offset / _center
.venv/bin/python -I scripts/phase0_stats.py --run breast=results/phase0/formal_breast_s1 \
  --run mouse=results/phase0/formal_mouse_rep1 --out results/phase0/stats_main
```

依赖见 [requirements.txt](../requirements.txt)。各 run 的明细（ROI、gene、校准、全部指标、LP 状态）在 `results/phase0/formal_*/`，统计结果在 `results/phase0/stats_*/`。
