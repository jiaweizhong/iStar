# iStar Identifiability：Phase 0 审计与方法原型报告

> 协议：[iStar-Identifiability-Phase0-实验协议.md](./iStar-Identifiability-Phase0-实验协议.md) · 研究计划：[iStar-Identifiability.md](./iStar-Identifiability.md) · 原论文：[iStar.pdf](./iStar.pdf)（Zhang et al., *Nat Biotechnol* 2024） · 更新：2026-11-01

## 0. 总结

### 原论文的 flaw

iStar 的训练只约束一件事：每个 spot 内 superpixel 预测值之和要接近 spot 计数，见原文损失函数 $`\mathcal L=\sum_k\sum_s(y_{ks}-\sum_{(m,n)\in\mathcal M_s}g_k(h_{mn}))^2`$。spot 之间的空隙不参与训练。论文的评估只和另一个 H&E 模型 XFuse 比较 RMSE / SSIM，并把"预测仍保持 spot 层面的表达"作为准确性证据。

| # | flaw | 我们的证据 |
|---|---|---|
| 1 | **把 spot 一致当作高分辨率正确的证据。** spot 层面的约束几乎不决定亚 spot 分布 | 加上上界和平滑约束、且 gap 已知时，与 spot 观测一致的解仍可以与真值相差远超测量噪声（5 张切片，dense gene 0.78–1.00 达到实质差异）。反过来，把 iStar 强制修正到满足 spot 观测（它原本有 19%–28% 的 spot 误差），8 μm 准确度也几乎不变 |
| 2 | **"近单细胞分辨率"的说法缺少参照系。** 没有无 H&E 基线，也没有噪声底线 | iStar 比无 H&E 的 spot 插值好 12%–25%，只填上了插值与噪声底线之间约 40%–60% 的差距。8 μm 下 rel_L1 为 0.94，近似全深度噪声底线约 0.76；32 μm 下为 0.43，与半深度底线持平，但仍高于近似全深度底线（约 0.30）。理想预测器对照显示，8 μm 下 iStar 的误差在各个表达量层级都只比 Poisson 噪声大 8%–28%；而且即使知道真实表达强度，也只有约 1% 的 superpixel（每格 ≥ 10 count）能给出窄于预测值的 90% 区间。"近单细胞分辨率"的单 gene、单格子表达值，本身就受测量深度限制。原文的 Mouse Brain 评估同样只比 XFuse；我们用 DAPI 图复现时，整张切片上 iStar 只比插值好 4%–5%（Breast 为 8%–9%），在神经元 marker 不表达的区域还会成倍高估 |
| 3 | **所有位置的输出都是同样确定的样子，没有不确定性。** 对 spot 之间的空隙（约占组织面积 76%，训练时完全排除）同样直接输出数值 | 空隙处的可行解差异比 spot 内大一个数量级（8 μm 下 rel_L1 13–23）；可行集推出的区间在 spot 内也有允许范围的 54%–100% 宽 |
| 4 | **模型自身无法察觉错误** | 病理专用的 HIPT 与自然图像的 DINOv3、不同随机种子，给出几乎相同的预测（彼此差 0.21–0.30），但离真值差 0.43–0.94。集成或换 encoder 都不会暴露这些误差 |
| 5 | **在这套特征下，H&E 对 8 μm 表达的信息量本身有限** | 即使在同一切片内用全分辨率真值监督，纯 H&E 模型也只比插值略好，不如 iStar（iStar 还用了当地 spot 计数）。稀疏 gene 在 8 μm 下真值本身就以噪声为主，原文"几乎所有 gene 都更好"的评估对它们没有意义 |

| 6 | **多 gene 聚合读出（组织分割、细胞类型）同样被高估** | 整张切片的组织分割与真值分割的 ARI 为 0.39–0.55，两次独立测量之间为 0.80–0.91，插值为 0.34–0.36。iStar 给 64% 的 8 μm 格子标了细胞类型，测量本身只支撑 11%；在测量能分类的格子上，iStar 的一致率约为测量间一致率的 72%–77% |

需要说明的是，iStar 的 H&E 先验在 Breast 上**确实有用**：打乱 H&E 后结果比插值还差。在 Mouse 上用 DAPI 图代替 H&E 时，这个增益缩小到约一半。iStar 在 32 μm 尺度上明显更可靠，误差约为 8 μm 时的一半。flaw 在于没有说明"有多少是测出来的、有多少是先验猜的"，并且用 spot 一致性和单一同类基线高估了 8 μm 的可信度。

### 我们的方法原型：哪些有效

> 注（2026-11-03）：下表中"分层 conformal 区间""按可信度选择分辨率""conformal selection"三项的思路已被 UTOPIA（iStar 同组，bioRxiv 2026-03）覆盖，不再作为本工作的创新点；本工作的定位见第 5 节。

| 方法 | 结果 |
|---|---|
| identifiability 审计框架（可行集 + 噪声底线 + 预注册判定） | ✅ 有效：在 5 张切片、2 种组织、2 种 spot 几何下稳定复现 |
| **分层 conformal 区间**（spot 内 / gap × 表达量 × 分辨率），中心预测器可换 | ✅ **有效，作为主线**。跨组织也成立：以插值为中心时，Mouse 3 张切片（切片内与跨切片共 5 组）覆盖率 0.90–0.91。以 iStar 为中心时：Breast 目标覆盖率 90%，切片内实际 0.90，跨切片（Rep1 → Rep2）实际 0.91；Mouse（DAPI 图像）切片内 0.91，跨切片 0.91；Colon（H&E）切片内 0.93；用其他组织校准（分层不按 gene）时三种组织为 0.895–0.920；区间宽度只有上界的 4%–15%，只靠约束的上下界是 54%–100%，约窄 4–20 倍 |
| **与 iStar 直接对比**（点估计相同，比不确定性和据此做的判定；3 种组织 5 组） | ✅ iStar 自带的不确定性（种子间差异）只覆盖 4%–41% 的真值，我们 0.90–0.94。判定"高表达位置"时，32 μm 下 iStar 有 28%–45% 是错判，我们为 3%–11%，代价是召回率从 31%–63% 降到 4%–23%。8 μm 下两者都不可靠。排序本身没有变好，优势在于给出可信的判定范围 |
| 只靠约束的上下界 | ❌ 能覆盖真值，宽窄也和误差相关，但太宽 |
| 用集成 / encoder 分歧当不确定性 | ❌ 分歧远小于真实误差 |
| 把 iStar 投影到可行集 | ❌ 8 μm 准确度不变 |
| 用 Poisson 损失重新训练 iStar（方向 A2） | ⚠️ 按预注册判定失败，但证实了底色的成因：换成 Poisson 损失和 exp 输出后，Colon 不表达区域的误差从插值的 3 倍降到与插值相当；代价是表达区域略差，整体 rel_L1 不优于 iStar |
| 按 spot 观测缩放 iStar（方向 A） | ❌ 按预注册判定失败：16/32 μm 误差降低 3%–10%，但 8 μm 有两张切片略差，底色也没有修好（伪计数被选得太大）。底色来自 iStar 的训练目标和输出层（[0, 1] 尺度上的 MSE，输出层为 ELU(α=0.01)+0.01），事后缩放难以在去噪和去底色之间两全 |
| 高分辨率监督训练的先验（迁移 + 微调） | ⚠️ 约 3% 的小幅提升，排除离群 ROI 后不显著；只迁移不微调则比 iStar 差 |
| 理想预测器对照 | ✅ 已完成：8 μm 下 iStar 的区间在各表达量层级都只比理想预测器宽 8%–28%，主要来自测量噪声；32 μm 下约为 1.6–2.1 倍，模型的份额更大 |
| 学习型自适应区间（CQR，用推断时可得的 7 个特征） | ❌ 跨组织时覆盖率偏高（0.95–0.96），16/32 μm 区间没有显著变窄，8 μm 反而更宽。只是让可报告位置在 Breast、Mouse 上更多 |
| 局部自适应（Poisson 归一化）conformal | ❌ 覆盖率保持，但没有提高可报告比例。在 8 μm，iStar 已与理想预测器相当（约 0.6% 对 0.7%），没有可以找回的空间 |
| 按可信度自适应选择分辨率 | ✅ 描述性结果：dense gene 在 8 μm 几乎不能逐点报告，16 μm 约 2%，32 μm 约 7%–10%，其余约 88%–91% 的位置在任何分辨率下区间都宽于预测值 |

## 1. Phase 0 结论

**判定：Go，§14.2 复现通过。**
- §14.1：Breast 与 Mouse 的主分析及两项 sensitivity，共 6 个 run，全部满足预注册标准；
- §14.2：5 张切片（Breast Rep1/Rep2，Mouse Rep1/2/3）全部满足同一标准；
- Audit 5（iStar 官方代码，HIPT / DINOv3 / 打乱特征，2026-10-31）已完成，Phase 0 全部 audit 完成。

| 结论 | 是否支持 | 证据 |
|---|---|---|
| **P1** 现实约束（非负 + 上界 + TV）下，spot 内仍有明显不同的可行解 | ✅ 支持 | 高表达和空间变异 gene 相对噪声底线达到"实质差异"的比例，5 张切片在 32/16/8 μm 都在 0.78–1.00 |
| 加上 Moran's I 约束后仍成立 | ✅ 支持（弱） | 可行情况下 0.85–1.00；但从 calibration ROI 估出的 Moran 范围会排除 45%–80% 的真值，约束本身不可靠 |
| 加上 morphology consistency 约束后仍成立 | ✅ 支持（弱） | 0.93–0.99；但约束所依据的 H&E prior 很弱，约束偏松 |
| 歧义来自 spot 内部，而非只由 gaps 造成 | ✅ 支持 | gap 固定为真值时，spot 内仍有大歧义 |
| gap 本身的歧义（Audit 3） | 描述性 | 远大于 spot 内：8 μm 下 gap 的 rel_L1 为 13–23，100% 达到实质差异 |
| 跨组织、跨切片复现 | ✅ 支持 | 5/5 切片通过；但 Breast Rep2 与 Mouse Rep2/3 都是相邻切片，只算技术重复 |
| 结论不依赖 spot 几何 | ✅ 支持 | 网格平移、center-assignment 两项 sensitivity 都通过 |
| **H2** 分辨率越高，与 spot 观测一致的解之间差异越大 | ✅ 支持（弱版本） | 高表达 gene 的 rel_L1 从 32 μm 到 8 μm 的增量在 5 张切片上为 +0.51 到 +0.77，CI 都不含 0 |
| H2 强版本：分辨率越高，歧义越超出测量噪声 | ❌ 不支持 | rel_L1 / 噪声底线在 8 个 run 中都随分辨率提高而下降 |
| 稀疏 gene 也有歧义 | ❌ 不支持 | 8 μm 下实质差异比例为 0.22–0.62；分辨率效应为负 |
| **H4** 仅靠约束得到的上下界可以当不确定性用 | ❌ 不支持 | 真值覆盖率 ≥ 0.999，区间宽度与误差的 Spearman 相关为 0.41–0.47（都满足），但 spot 内区间宽度的中位数为允许范围的 0.54–1.00，超过 0.5 的门槛 |
| **H3**（简单 H&E 特征） | ❌ 不支持 | 8 μm 下正确与打乱 H&E 的解只有 4% 达到实质差异；但这个 prior 连均匀分配都比不过，不能代表强 encoder |
| iStar 的 H&E 先验填补了 spot 留下的空间 | ⚠️ 部分填上 | iStar 在 90%–100% 的 (ROI, gene) 上胜过无 H&E 插值，rel_L1 降低 12%–25%；按近似的全深度噪声底线计算，填上约 40%–60%；离噪声底线仍有明显距离（8 μm：0.94 对约 0.76） |
| H&E 本身携带信息 | ✅ 支持 | 打乱 H&E 特征后，rel_L1 从 0.94 升到 1.51，比无 H&E 插值还差 |
| **H3** 在合理的 prior 之间，高分辨率结果对 prior 敏感 | ❌ 不支持 | HIPT 与 DINOv3（自然图像预训练）的预测几乎相同：0% 达到实质差异，rel_L1 0.21–0.27，和随机种子之间的差异（0.24–0.30）同级；只有破坏 H&E 与位置的对应关系才会改变结果 |
| iStar 的集成分歧能反映真实误差 | ❌ 不支持 | encoder 和种子之间的分歧（0.21–0.30）远小于与真值的误差（0.43–0.94）：模型会稳定地给出同样的错误 |
| §6.2 H&E 配准 | ✅ 通过 | 8 个 ROI 中核染色与细胞密度的相关为 0.66–0.83 |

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
| Breast Rep2（§14.2） | 0.93 [0.78, 1.00] | 0.89 [0.72, 1.00] | 0.89 [0.67, 1.00] |
| Mouse Rep2（§14.2） | 0.95 [0.81, 1.00] | 0.89 [0.73, 1.00] | 0.86 [0.70, 0.97] |
| Mouse Rep3（§14.2） | 0.95 [0.85, 1.00] | 0.90 [0.76, 1.00] | 0.90 [0.76, 1.00] |

H2 效应，统计对象是高表达 gene：

| Run | rel_L1：8 μm − 32 μm | rel_L1 / 噪声底线：8 μm − 32 μm |
|---|---|---|
| Breast Rep1（平移 / center） | 0.51 [0.36, 0.61]（0.50 / 0.52） | −2.57 [−3.19, −1.96] |
| Breast Rep2 | 0.69 [0.65, 0.73] | −2.28 [−2.95, −1.68] |
| Mouse Rep1（平移 / center） | 0.77 [0.47, 1.00]（0.90 / 1.02） | −1.07 [−1.63, −0.55] |
| Mouse Rep2 | 0.76 [0.61, 0.93] | −1.44 [−2.03, −0.82] |
| Mouse Rep3 | 0.74 [0.51, 0.95] | −1.46 [−2.08, −0.80] |

上下界（Audit 4 / H4）与 gap（Audit 3），统计对象是 dense gene：

| 切片 | 真值覆盖率 | spot 内区间宽度中位数（/ 上界） | 宽度与误差的 Spearman | 8 μm gap 的 rel_L1 |
|---|---|---|---|---|
| Breast Rep1 | 0.999 | 1.00 | 0.45 [0.39, 0.53] | 12.9 |
| Breast Rep2 | 1.000 | 0.54 | 0.47 [0.38, 0.55] | 22.8 |
| Mouse Rep1 | 1.000 | 0.58 | 0.41 [0.32, 0.51] | 22.0 |
| Mouse Rep2 | 0.999 | 0.73 | 0.45 [0.37, 0.55] | 22.2 |
| Mouse Rep3 | 1.000 | 0.66 | 0.46 [0.35, 0.58] | 19.5 |

Audit 5（Breast Rep1，5 个 test ROI × 21 个 dense gene，全部 superpixel）：与真值的 rel_L1，以及各版本在训练 spot 上的拟合误差：

| 预测 | 8 μm | 16 μm | 32 μm | spot 拟合 rel_L1 |
|---|---|---|---|---|
| iStar（HIPT） | 0.94 [0.79, 1.10] | 0.65 [0.52, 0.81] | 0.43 [0.34, 0.55] | 0.19 |
| iStar（DINOv3） | 0.95 [0.78, 1.11] | 0.65 [0.52, 0.80] | 0.43 [0.33, 0.55] | 0.21 |
| iStar（打乱特征） | 1.51 [1.32, 1.74] | 1.29 [1.10, 1.50] | 1.02 [0.87, 1.20] | 0.49 |
| 无 H&E 插值，σ = 50 μm（预注册） | 1.12 [0.93, 1.30] | 0.82 [0.67, 0.97] | 0.58 [0.47, 0.69] | — |
| 无 H&E 插值，σ = 25 μm（事后最优） | 1.07 | — | 0.53 | — |
| 劈半噪声底线（半深度） | 1.07 [0.95, 1.20] | 0.71 [0.59, 0.84] | 0.43 [0.33, 0.55] | — |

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
- 执行方式的改动（2026-10-31，不改变计算）：
  - 官方 `impute.py` 会把 5 个种子的数据和模型都留在内存里，用 1539 维 DINOv3 特征训练到第 5 个种子时内存不足，被系统杀掉；
  - 改用 `scripts/istar_impute_resume.py`：直接调用 iStar 官方的训练和预测函数，每个种子在单独的进程里训练，已保存的种子直接复用。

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

### 方法原型的预注册规则（2026-11-01，运行前冻结，Breast）

**共同设置**
- 统计对象：formal run 的 test ROI × dense gene（marker + high + spatially variable）；
- 分辨率：8/16/32 μm，由 8 μm 结果按块求和得到；
- 统计：双向 bootstrap（2000 次，seed 0）；
- "iStar" 指官方代码、HIPT 特征、5 个种子取中位数，只用该切片的 spot 训练。

| 原型 | 做法 | 判定 |
|---|---|---|
| 方向 3：投影 | 在 Rep1 的 formal ROI 设置下（ROI 内 spot 网格、calibration 得到的 κ / 上界 / TV，gap 不固定），求 $`x^*=\arg\min\sum_j\lvert x_j-p_j\rvert`$，其中 $`p`$ 为 iStar 预测，约束为可行集 | 8 μm 下 rel_L1($`x^*`$, 真值) − rel_L1($`p`$, 真值) 的 CI 上限 < 0，即为有效；spot 内与 gap 分开报告 |
| 方向 1：conformal 区间（含方向 4） | 对 iStar 预测做分层 split-conformal，残差为 $`\lvert p-g\rvert`$，目标覆盖率 90%。分层依据：gene × 分辨率 × {spot 内, gap} × 预测值五分位。校准分两种：①切片内，在 Rep1 的 3 个 calibration ROI 上校准、在 5 个 test ROI 上检验；②跨切片，在 Rep1 全部 8 个 ROI 上校准、在 Rep2 的 5 个 test ROI 上检验 | 两种校准都要满足：①总体覆盖率在 [0.85, 0.95]；②区间宽度 / 上界的中位数 ≤ 0.5，与 H4 同一口径直接比较。方向 4 是描述性的：报告各分辨率下"区间宽度 ≤ 预测值"的 superpixel 比例 |
| 方向 5：用高分辨率监督训练的先验 | 用 Rep1 全部组织 superpixel 的 Xenium 真值训练 MLP（结构同 iStar，Poisson 损失，313 个 gene，5 个种子），HIPT 特征为输入。在 Rep2 上比较四种预测：(a) 直接迁移；(b) 迁移后用 Rep2 的 spot 按 iStar 的目标函数微调 100 epoch；(c) 只用 Rep2 spot 训练的 iStar；(d) σ = 50 μm 插值 | (a) 或 (b) 在 8 μm 的 rel_L1 低于 (c)，且差值的 CI 上限 < 0，即为有效 |

### 理想预测器对照的预注册规则（2026-11-01，运行前冻结）

**目的**：把 iStar conformal 区间的宽度，拆成"测量噪声带来的部分"和"模型带来的部分"。

**设置**：沿用方向 1 的两种设置（切片内 Rep1 → Rep1、跨切片 Rep1 → Rep2）、同一组 test ROI 与 dense gene、同样的分层方式。

| 对照 | 做法 | 统计量 |
|---|---|---|
| A. Poisson 下限 | 对每个 superpixel，令真实强度 λ 等于 iStar 的预测值 p，算 Poisson(λ) 的 90% 中心区间宽度 $`W_{\text{noise}}`$，与 conformal 区间宽度 $`W_{\text{conf}}`$ 比较 | 每个 (ROI, gene, 分辨率) 的 $`R_A=\sum W_{\text{conf}}/\sum W_{\text{noise}}`$ |
| B. 劈半复制 | 用 seed 0 把 transcript 劈成两半，校准集和检验集都一样处理，以后一半 $`h_2`$ 为目标。比较两个预测器在同样分层下的 conformal 宽度：①复制测量 $`h_1`$，宽度 ÷ √2 作为理想预测器的近似；②iStar 预测 × 0.5 | 每个 (ROI, gene, 分辨率) 的 $`R_B=\sum W_{\text{iStar}}/(\sum W_{\text{rep}}/\sqrt2)`$ |

**判定**：每个分辨率分别判定，对 A、B 各自做双向 bootstrap 的 95% CI：

| R 的 95% CI | 判定 |
|---|---|
| 下限 ≥ 2 | 以模型为主 |
| 上限 ≤ 1.25 | 以噪声为主 |
| 其他 | 混合 |

A 和 B 结论不一致时，两者都报告，并以 B 为准（B 不依赖 Poisson 假设）。

**另外报告理想预测器的"可报告比例"上限**：
- A：Poisson 区间宽度 ≤ λ 的比例；
- B：复制测量的区间宽度 ÷ √2 ≤ $`h_1`$ 的比例。

### 局部自适应 conformal 与自适应分辨率的预注册规则（2026-11-01，运行前冻结）

**设置**：与方向 1 相同（两种校准设置、同一组 test ROI 与 dense gene、同样的分层方式），只改打分函数。

**打分与区间**
- 打分改为 $`s=\lvert g-p\rvert/\sqrt{p+1}`$；
- 区间为 $`[\max(0,\,p-q\sqrt{p+1}),\ p+q\sqrt{p+1}]`$，$`q`$ 为该分层内打分的 conformal 分位数；
- 以原来的固定宽度区间作为对照。

**判定（两种校准设置都要满足）**
1. 总体覆盖率在 [0.85, 0.95]，并逐个报告五分位分层的覆盖率；
2. 8 μm 下"可报告比例"（区间宽度 ≤ 预测值）高于固定宽度区间，差值的 CI 下限 > 0；
3. 描述性：与理想预测器上限（8 μm 为 18%–35%）的比值，以及总宽度相对固定宽度区间的变化。

**自适应分辨率（描述性）**
- 对每个 8 μm 位置，依次检查 8、16、32 μm 的区间是否可报告，取最细的可报告分辨率；三个都不可报告时记为"不报告"；
- 报告各档的面积比例，以及所选区间在其分辨率上的覆盖率。

### 多 gene 聚合读出的预注册规则（2026-11-01，运行前冻结）

**问题**：iStar 原文的下游用法（组织分割、细胞类型标注）跨很多 gene 聚合并平滑。检验这类读出在 8 μm 下是否可靠，以界定前述批评的适用范围。

**数据与预测**
- Breast Rep1 与 Rep2 整张切片的组织 superpixel，在 8 μm 和 32 μm 下分别评估，32 μm 由 8 μm 按 4 × 4 求和得到；
- 用全部 313 个 gene；
- 比较四种表达图：Xenium 真值；iStar（只用本切片的 spot 训练）；无 H&E 插值（σ = 50 μm）；劈半的一半 $`h_1`$（与另一半 $`h_2`$ 比较，作为噪声底线）。

**读出一：组织分割（仿 iStar）**
- 预处理：log1p → 逐 gene 标准化 → PCA 取 20 维 → 每个成分图做 σ = 16 μm 的高斯平滑 → k-means（k = 10，seed 0）；
- 每种表达图各自独立做一遍；
- 一致性指标：与真值分割之间的 ARI。底线组比较的是 $`h_1`$ 与 $`h_2`$ 各自分割之间的 ARI。

**读出二：细胞类型标注（仿 iStar 的 marker 打分）**
- marker 来自 10x panel 自带的注释，取至少 5 个 gene、排除 Custom 的 13 种细胞类型；
- 打分：每个 gene 在全切片 min-max 标准化后，取同类 marker 的平均值；取最高分的类型，最高分 < 0.1 记为未分类（同原文）；
- 一致性指标：与真值标注的逐 superpixel 一致率，以及 macro-F1。

**统计**：以 512 μm 空间块做 block bootstrap（200 次，seed 0），给出 95% CI。

**判定（每个切片、每个分辨率分别判）**

| 判定 | 条件 |
|---|---|
| 可靠 | iStar 与真值的一致性 ≥ 噪声底线（$`h_1`$ 对 $`h_2`$），且优于插值（差值 CI 下限 > 0） |
| 有用但不可靠 | 优于插值，但低于噪声底线 |
| 不优于插值 | 差值 CI 包含 0 或为负 |

### 跨组织检验 conformal 方法的预注册规则（2026-11-01，运行前冻结）

**目的**：Mouse Brain 没有 H&E，iStar 无法按 Breast 的方式运行，因此改用无 H&E 的插值作为中心预测器，检验**我们的方法**能否跨组织使用。这不检验 iStar 本身。

**中心预测器**：整张切片 pseudo-Visium spot 密度的高斯插值（σ = 50 μm），spot 网格与 Breast 的 iStar 输入相同。

**运行**

| 组织 | 切片内（calibration ROI → test ROI） | 跨切片（全部 ROI → 另一张切片的 test ROI） |
|---|---|---|
| Mouse | Rep1、Rep2、Rep3 各一次 | Rep1 → Rep2、Rep1 → Rep3 |
| Breast（对照） | Rep1 一次 | Rep1 → Rep2 |

每次运行都与方向 1 一样，做固定宽度 conformal、理想预测器对照（A、B）和自适应分辨率。

**判定**：与方向 1 相同，即覆盖率在 [0.85, 0.95]，区间宽度 / 上界的中位数 ≤ 0.5。理想预测器对照和自适应分辨率是描述性的。Breast 对照用来比较以插值为中心与以 iStar 为中心时的区间宽度。

### Mouse 上的 iStar（DAPI 图像）的预注册规则（2026-11-02，运行前冻结）

**目的**：原文在 Xenium Mouse Brain Rep1 上评估过 iStar（Extended Data Fig. 7–8），但没有说明用了什么图像，而数据包里只有 DAPI 荧光图。这里按原文最可能的做法复现，检验 Audit 5 和方向 1 的结论在第二种组织上是否成立。

**图像**：
- 使用 `morphology_mip.ome.tif`，它已经在 Xenium 坐标系里，不需要配准；
- 用金字塔第 1 层（0.425 μm/px）双线性重采样到 0.5 μm/px；
- 强度按整图第 1 层与第 99.5 层百分位线性缩放到 [0, 1]，再反相（背景白、细胞核深色），复制成 3 个通道；
- 这是我们的选择，原文的预处理未知。

**训练**：与 Audit 5 相同，即官方代码、HIPT 特征、5 个种子、400 epoch、整张切片的 spot、248 个 gene。依次在 Rep1 和 Rep2 上各训练一次。不做打乱特征的对照（Breast 上这个对照已证明无效）。

**评估与判定**
- 问题一（Rep1，与 Audit 5 相同的 test ROI 规则、dense gene、8/16/32 μm）：
  - 主指标用 $`F`$ 的满深度底线版本（底线 ÷ √2），因为预注册的 $`F`$ 在 Breast 上已证明是退化的；判定区间与 Audit 5 相同；
  - CI 下限 > 0 时，记为"DAPI 优于插值"；
  - 与 Breast 一致的标准：判定类别相同。
- conformal（以 iStar 为中心）：切片内（Rep1）与跨切片（Rep1 → Rep2），判定与方向 1 相同；理想预测器对照和自适应分辨率是描述性的，并与以插值为中心的 Mouse 结果对比。

### 第二种带 H&E 的组织：Colon 的预注册规则（2026-11-03，运行前冻结）

**数据**：10x Xenium Human Colon，Non-diseased，FFPE，325 个 gene（Xenium Human Colon Gene Expression Panel），附 post-Xenium H&E 与对齐矩阵。只有一张切片，因此只做切片内检验。

**marker**：panel 里没有 EPCAM、PTPRC、PECAM1，也没有内皮和平滑肌 marker。按"每个主要谱系一个"选：CEACAM5（上皮）、CLCA1（杯状细胞）、CD3E（T 细胞）、MS4A1（B 细胞）、C1QA（巨噬细胞）。

**流程**：与 Breast 完全相同，不改任何参数。
- Phase 0：正式运行、统计和 Go 判定、其余 audit（gap、Moran、上下界、简单 H&E prior）；
- Audit 5：iStar（HIPT、5 个种子），只回答问题一，不做打乱特征和 DINOv3；
- 方法：以 iStar 和以插值为中心的切片内 conformal、理想预测器对照、自适应分辨率；用原文指标复评。
- 不做聚合读出：panel 文件没有细胞类型注释。

**判定**：每一项都沿用 Breast 的预注册规则。"与 Breast 一致"的标准是判定类别相同。

### 我们的方法 vs iStar 的预注册规则（2026-11-03，运行前冻结）

**前提**：我们的区间以 iStar 预测为中心，点估计与 iStar 相同；提高点精度的尝试（投影、Xenium 先验）都没有成功。因此只比较 iStar 不提供的部分：不确定性是否可信，以及据此做出的判断是否更少出错。

**设置**：沿用已完成的以 iStar 为中心的 conformal 运行，测试位置、dense gene、8/16/32 μm 都与之相同：Breast 切片内与跨切片、Mouse（DAPI）切片内与跨切片、Colon 切片内。iStar 的单种子预测取自测试切片自己的 5 个种子模型，在 8 μm 计算，再按块求和得到 16/32 μm。

**比较一：区间覆盖率（目标 90%）**
- 我们：conformal 区间；
- iStar 自带的不确定性：5 个种子的 [最小值, 最大值]，以及种子均值 ± 1.645 × 种子标准差；
- 参照：把 iStar 预测当作 Poisson 均值的 90% 区间（只算测量噪声，不算模型误差）。
- 用双向 bootstrap 估计覆盖率的 CI。我们的覆盖率在 [0.85, 0.95]、而某个对照的 CI 完全落在这个范围之外，即记为"我们在校准上优于该对照"。

**比较二：判定高表达位置**
- 对每个 gene × 分辨率，阈值 τ 取测试位置真值的第 90 百分位，真值 > τ 记为阳性；
- iStar 的两种判法：预测值 > τ；5 个种子的最小值 > τ。我们的判法：区间下界 > τ；
- 报告 FDR（判为阳性中真值 ≤ τ 的比例）和召回率，用双向 bootstrap 估计 CI；
- 再报告 iStar 在判定数量相同时的 FDR：每个 gene × 分辨率取预测值最高的 k 个位置，k 等于我们的判定数；
- 判定：我们的 FDR 的 CI 上限低于 iStar"预测值 > τ"的 CI 下限，即记为"我们的判定更可靠"。召回率的损失如实报告；判定数量相同时的比较是描述性的。

### 跨组织校准的预注册规则（2026-11-03，运行前冻结）

**问题**：真实用户没有亚 spot 真值。用其他组织的 Xenium 校准，区间在新组织上是否仍然有效？

**改动**：分层不再按 gene（不同组织的 panel 不同），只按分辨率 × spot 内/gap × 预测值五分位分层；五分位的分界由校准数据的预测值合并计算。打分仍为 $`|g-p|`$，中心预测器为 iStar（Breast、Colon 用 H&E，Mouse 用 DAPI）。

**运行**（三张切片：Breast Rep1、Mouse Rep1、Colon）
- 主检验，留一组织：用另外两张切片的全部 ROI 校准，在第三张切片的 test ROI 上检验，共 3 次；
- 描述性：两两之间的迁移，共 6 次；
- 对照：同一切片内，用 calibration ROI 校准、test ROI 检验，但分层不按 gene，共 3 次。

**判定**（主检验的每个目标组织分别判）：与方向 1 相同，覆盖率在 [0.85, 0.95]、宽度 / 上界的中位数 ≤ 0.5。另外报告各分辨率的覆盖率，以及覆盖率 < 0.8 的"ROI × gene"所占比例（描述性，衡量按 gene 的条件覆盖）。

### 有保证的 FDR 控制（conformal selection）的预注册规则（2026-11-03，运行前冻结）

**问题**："区间下界 > τ"的判法没有 FDR 保证。改用 conformal selection（Jin & Candès 2023）：在可交换性下保证期望 FDR ≤ q。

**方法**
- 阈值 τ：每个 gene × 分辨率，取校准位置真值的第 90 百分位（只用校准数据）；
- conformal p 值：对测试位置 j，$`p_j=(1+\#\{i\in\text{校准}: g_i\le\tau,\ \hat p_i\ge\hat p_j\})/(n+1)`$，校准位置限于同一 gene、同一分辨率，n 为这些位置的个数；
- 每个分辨率内，对全部"位置 × gene"做 BH，q = 0.1（主）和 0.2。

**设置**：与"我们的方法 vs iStar"相同的 5 组（Breast、Mouse 各切片内与跨切片，Colon 切片内），校准位置与对应 conformal 运行相同；只用两边都有的 gene。对照：同一 τ 下的"区间下界 > τ"和"iStar 预测值 > τ"。

**判定**（每组、每个分辨率）
- FDR 控制：实际 FDR（判为阳性中真值 ≤ τ 的比例，合并计算）≤ q 即通过；
- 与"区间下界 > τ"比较：FDR 都 ≤ q 时，召回率更高者更好（描述性，报告 CI）。

### 方向 A：按 spot 缩放修正底色的预注册规则（2026-11-03，运行前冻结）

**问题**：iStar 训练时 spot 内预测之和的误差用 MSE 计算，低计数 spot 的误差几乎不受惩罚，所以在 gene 不表达的区域留下一层底色（Mouse、Colon 上为真值的 22–46 倍）。

**方法**（只用推断时可得的 spot 计数）
- 对每个 spot s 和 gene，缩放系数 $`f_s=(y_s+a)/(\sum_{m\in s}\hat p_m+a)`$；spot 内的 superpixel 取 iStar 训练时的圆盘（与 spot 拟合评估相同）；
- spot 内的 superpixel 乘以所在 spot 的 $`f_s`$；空隙处乘以周围 spot 的 $`f_s`$ 的高斯加权平均（σ = 50 μm，截断 3σ）；
- 伪计数 a 从 {0, 0.5, 1, 2, 5, 10, 20} 中选：在全部切片的 calibration ROI 上（dense gene、8 μm），使各切片平均 rel_L1 的平均值最小。只选一个全局的 a。

**评估**：5 张有 iStar 的切片（Breast Rep1/Rep2、Mouse Rep1/Rep2、Colon）。
- test ROI、dense gene、8/16/32 μm：修正后 ÷ iStar 的 rel_L1 比值减 1，用双向 bootstrap 估计 CI；
- 整张切片、全部 gene：rel_L1、min-max RMSE、SSIM，iStar 与插值作为对照。

**判定**
- 某张切片"优于 iStar"：test ROI 的比值减 1 在 8 μm 的 CI 上限 < 0，且整张切片 rel_L1 的差值 CI 上限 < 0；
- 方向 A 成功：Mouse 和 Colon 的切片都优于 iStar，且 Breast 的两张切片在任一分辨率上都没有显著变差（CI 下限 ≤ 0）。

### 实验设计：多测一次能缩小多少解集的预注册规则（2026-11-03，运行前冻结）

**问题**：不可识别性只能靠加信息来减轻。多一套错开的 spot 网格能让可行解集缩小多少？

**设置**：沿用 Phase 0 的 test ROI、dense gene、8/16/32 μm、可行集定义（spot 约束、表达上界、TV 预算，空隙不固定）和校准值。
- 单网格：原有网格；
- 双网格：再叠加一套偏移 (50, 50/√3) μm 的网格，即原网格三角形空隙的中心；两套网格计数同一批转录本，误差容限 κ√(y+1) 用同一个 κ，上界和 TV 预算不变；
- 这是同一切片测两次的理论上限，现实中只能用相邻切片，效果会更弱。
- 切片：Breast Rep1、Mouse Rep1、Colon。

**指标**
- 上下界宽度：沿用 Audit 4，每个 ROI × gene × 分辨率随机抽 8 个 spot 内和 4 个空隙 superpixel（按单网格划分），在两种设计下各求最小值和最大值；
- 最远可行解：沿用 Audit 3 的推离方向，求可行解与真值的 rel_L1（全部 superpixel）。

**判定**（每张切片、每个分辨率）：对"双网格 ÷ 单网格的宽度减 1"（在每个 ROI × gene 内取平均）做双向 bootstrap。CI 上限 < −0.2 记为"多测一次显著缩小解集"（至少窄 20%）。最远可行解的 rel_L1 比值是描述性的。

### 方向 A2：用 Poisson 损失重新训练 iStar 的预注册规则（2026-11-03，运行前冻结）

**问题**：事后缩放修不好底色（方向 A）。底色来自训练目标：[0, 1] 尺度上的 MSE，加上输出层 ELU(α=0.01) + 0.01。直接换训练目标。

**改动**（其余与 iStar 完全相同：HIPT 特征、4 × 256 的网络、学习率 1e-4、400 epoch、batch 大小规则、5 个种子取中位数）
- 输出层改为 exp(线性层)，预测值是每个 8 μm superpixel 的计数率；输出层偏置初始化为 log(该 gene 的平均 spot 计数 ÷ 圆盘 superpixel 数)；
- 损失：spot 内预测率之和 Λ 与原始 spot 计数 y 的 Poisson 负对数似然 Λ − y log Λ，每个 gene 除以该 gene 的平均 spot 计数后再对 gene 和 spot 取平均。

**切片**：Breast Rep1/Rep2、Mouse Rep1/Rep2（DAPI）、Colon，依次训练。

**评估与判定**：与方向 A 完全相同（test ROI 比值减 1 的双向 bootstrap、整张切片 rel_L1 / RMSE / SSIM），只是把"修正后"换成 Poisson 版本：
- 某张切片在某分辨率"优于 iStar"：test ROI 比值减 1 的 CI 上限 < 0，且整张切片 rel_L1 差值的 CI 上限 < 0；
- A2 成功：Mouse 和 Colon 的切片在三个分辨率上都优于 iStar，且 Breast 的两张切片在任一分辨率上都没有显著变差。
- 另外报告 Colon 肌层两个 ROI 和 Mouse 低表达 ROI 的误差（描述性）。

### 方向 B：学习型自适应区间（CQR）的预注册规则（2026-11-03，运行前冻结）

**问题**：现有区间只按分辨率 × spot 内/gap × 预测值五分位分层，32 μm 下宽度是理想预测器的 1.6–1.9 倍。用推断时可得的信息估计每个位置的误差大小，能否在保持覆盖率的同时缩短区间？

**特征**（不依赖具体 gene，按分辨率在块上计算）
- iStar 预测值、5 个种子的标准差、插值预测值（σ = 50 μm）；
- 最近 spot 的计数（换算到块面积）、块中心到最近 spot 中心的距离、3σ 内 spot 密度的高斯加权标准差（换算到块面积）、块的 spot 覆盖比例。
- 计数类特征取 log1p。

**方法**：CQR（Romano 等 2019）。每个分辨率分别训练 5% 和 95% 两个分位数模型（sklearn HistGradientBoostingRegressor，max_iter 300，学习率 0.05，min_samples_leaf 200，random_state 0，每个分辨率最多随机抽 50 万行训练）。校准打分 $`E=\max(\hat q_{lo}-g,\ g-\hat q_{hi})`$，按分辨率 × spot 内/gap 分层取 90% 分位数 Q，区间为 $`[\max(\hat q_{lo}-Q,0),\ \hat q_{hi}+Q]`$。

**设置**：三张切片（Breast Rep1、Mouse Rep1、Colon），留一组织：
- 分位数模型用另外两张切片 test ROI 的数据训练；
- conformal 校准用这两张切片的 calibration ROI；
- 在目标切片的 test ROI 上评估。
- 对照：现有不依赖 gene 的 conformal，用同一批 calibration ROI 校准。

**判定**（每个目标切片分别判）
- 有效：CQR 覆盖率在 [0.85, 0.95]；
- 更好：有效，并且 16 μm 和 32 μm 上"CQR ÷ 对照的平均宽度减 1"的双向 bootstrap CI 上限 < 0（宽度比在每个 ROI × gene 内计算）；
- 描述性：8 μm 的宽度比、各分辨率覆盖率、可报告比例（宽度 ≤ 预测值，限于预测值 ≥ 1 的位置）、高表达判定（下界 > τ，τ 为测试位置真值第 90 百分位）的 FDR 和召回率。

### 用原文指标复评的预注册规则（2026-11-02，运行前冻结）

**目的**：原文只用 min-max 归一化后的 RMSE / SSIM 评估。检验这个指标是否看不到 Mouse 上 iStar 在低表达区域多出的"底色"。

**设置**：Breast Rep1 与 Mouse Rep1，整张切片的组织区域，全部 gene，8/16/32 μm（由 8 μm 按块求和）。每个 gene 在组织区域内把真值和预测各自 min-max 缩放到 [0, 1]，组织外置 0：
- RMSE 在组织区域内计算；
- SSIM 用 skimage 默认设置（7 × 7 均匀窗口，data_range = 1），与原文代码中的实现相同；
- 同一范围内另算 rel_L1，作为我们的指标；
- 比较对象：iStar、插值（σ = 50 μm）、劈半噪声底线（两半互比）。

**判定**（每个切片、每个分辨率分别判）：对"iStar − 插值"的逐 gene 差值做 gene bootstrap（2000 次，seed 0）。若在某个分辨率上，原文指标（RMSE 或 SSIM）的 CI 显示 iStar 显著更好，而 rel_L1 的 CI 显示 iStar 不更好（CI 上限 ≥ 0），则记为"原文指标掩盖了该错误"。

### 方法原型的结果（2026-11-01）

| 原型 | 预注册判定 | 结果 |
|---|---|---|
| 方向 3：把 iStar 投影到可行集 | ❌ 无效 | 8 μm 下 rel_L1 只变化 −0.002 [−0.006, 0.002]；16/32 μm 约改善 1%。iStar 的 spot 误差中位数为 28%，但修正到满足 spot 观测后，高分辨率准确度几乎不变：误差主要在 spot 内部的分布 |
| 方向 1：conformal 区间，切片内（Rep1 calibration ROI → Rep1 test ROI） | ✅ 通过 | 覆盖率 0.899（各分辨率与 spot 内 / gap 都在 0.896–0.902）；区间宽度 / 上界的中位数为 0.10–0.15（只靠约束的 H4 区间为 0.54–1.00） |
| 方向 1：conformal 区间，跨切片（Rep1 全部 ROI → Rep2 test ROI） | ✅ 通过 | 覆盖率 0.913（8/16/32 μm 分别为 0.91 / 0.92 / 0.93）；区间宽度 / 上界的中位数为 0.04–0.06 |
| 方向 4：区间宽度 ≤ 预测值的 superpixel 比例（描述性） | — | 切片内：8 μm 为 0.7%，16 μm 为 4%，32 μm 为 15%；跨切片：0.2% / 3% / 10%。8 μm 下几乎所有位置的相对不确定性都超过 100%。其中一部分来自真值本身的 Poisson 噪声，还缺一个理想预测器作为对照 |
| 理想预测器对照（R = iStar 区间宽度 ÷ 理想预测器区间宽度） | 8 μm：混合；跨切片的 B 为"以噪声为主" | 切片内 R：8 μm 为 1.18（A）/ 1.21（B），16 μm 为 1.54 / 1.42，32 μm 为 2.09 / 1.71；跨切片 B：0.92 / 1.21 / 1.64（跨切片 A 在 8 μm 不稳定，CI [1.0, 14.5]，按规则以 B 为准）。**8 μm 的区间宽度大部分来自测量噪声，模型的份额随分辨率变粗而增大。** 按表达量分层（切片内，8 μm），iStar 区间 ÷ Poisson 理想区间在各层都是 1.08–1.28。预注册的"理想预测器可报告比例"（8 μm 为 18%–35%）**是伪影，作废**：λ < 0.05 时 Poisson 90% 区间是 [0, 0]，宽度为 0，被算成"可报告"。只看预测值 ≥ 1 的位置，理想预测器约 0.7%，iStar 约 0.6%，两者相当；只有预测值 ≥ 10 count 的位置（约 1%）理想预测器才能报告（72%，iStar 为 22%） |
| 局部自适应 conformal（Poisson 归一化打分） | ❌ 判定 2 不满足 | 覆盖率保持（切片内 0.898，跨切片 0.913；五分位分层 0.85–0.95），总宽度降 2%–5%；但 8 μm 可报告比例没有提高（差值 −0.006 [−0.022, 0.000]，跨切片 −0.002）。原因见上一行：在 8 μm，去掉伪影后没有可以找回的空间 |
| 自适应分辨率（Poisson 区间，描述性） | — | 8 μm 位置中能在 8 / 16 / 32 μm 报告的面积：切片内 0.0% / 1.8% / 10.4%，87.9% 不可报告；跨切片 0.0% / 1.6% / 7.1%，91.3% 不可报告。所选区间的覆盖率为 0.84（切片内）和 0.91（跨切片） |
| 多 gene 聚合读出（整张切片，Rep1 / Rep2） | 全部判为"有用但不可靠" | **组织分割 ARI**（与真值分割比较）：iStar 在 8 μm 为 0.55 / 0.43，32 μm 为 0.51 / 0.39；插值为 0.34–0.36；两次独立测量之间为 0.80–0.91。**细胞类型标注**：8 μm 下真值有 89% 的格子为"未分类"，按预注册口径算出的一致率被"都未分类"抬高（底线组 0.92–0.94），不能直接使用。只看真值中有分类的格子，iStar 一致率为 0.24（8 μm）/ 0.50（32 μm），两次独立测量为 0.33 / 0.65。iStar 给 64% 的 8 μm 格子标了细胞类型，测量本身只支撑 11% |
| 跨组织检验（以插值为中心，Mouse 3 张切片 + Breast 对照） | ✅ 7 组全部通过 | 覆盖率：Mouse 切片内 0.903–0.909，Mouse 跨切片（Rep1 → Rep2 / Rep3）0.904 / 0.907，Breast 0.891 / 0.912；宽度 / 上界 0.04–0.12。R_B 在 Mouse 上 8 / 16 / 32 μm 为 0.80–1.00 / 1.21–1.33 / 1.64–1.78，与 Breast 的规律相同。以插值为中心时，两种组织在任何分辨率都几乎没有可报告的位置（≤ 1%）；Breast 以 iStar 为中心时，16/32 μm 可报告约 9%–12%。在 Breast 上，以 iStar 为中心与以插值为中心的总宽度相近（宽度 / 上界 0.11 对 0.12，跨切片 0.044 对 0.036）：H&E 的增益集中在少数高表达位置 |
| Mouse 上的 iStar（DAPI 图像，Rep1） | ⚠️ 预注册的 test ROI 评估：不优于插值，8/16 μm"基本没填上"；但整张切片上小幅优于插值（见下一行），所以只能说"增益小、局部失败" | spot 拟合正常（rel_L1 0.29，Pearson 0.96；Breast 为 0.21 / 0.97）。iStar ÷ 插值的误差比减 1：8/16/32 μm 为 +8% [−5%, +31%] / +11% [−2%, +33%] / +19% [+1%, +46%]（Breast 为 −16% / −21% / −26%，CI 都在 0 以下）。满深度底线版 F：8 μm −0.26 [−0.95, 0.15]，16 μm −1.16 [−4.5, 0.10]，32 μm 分母接近 0、CI 为 [−105, 0.81]，无法解读。按 gene × ROI 看，8 μm 有 80% 比插值略好（误差比中位数 0.96），32 μm 只有 46%（中位数 1.02）；均值被少数高表达神经元 marker 拉高：Slc17a7、Neurod6 在几乎不表达的 ROI 里，iStar 仍给每个格子一层低表达，总量是真值的 3–8 倍，误差是插值的 2–5 倍 |
| 我们的方法 vs iStar（Breast、Mouse 各切片内与跨切片，Colon 切片内，共 5 组） | ✅ 校准：15/15 优于 iStar 自带的不确定性；FDR：32 μm 5/5、16 μm 3/5 优于 iStar，8 μm 0/5 | 覆盖率（目标 0.90）：我们 0.90–0.94；iStar 种子范围 0.04–0.30，种子均值 ± 1.645 sd 为 0.11–0.41，即 iStar 自带的不确定性只覆盖 4%–41% 的真值。Poisson 参照在 8 μm 为 0.93–0.95（测量噪声主导，与理想预测器对照一致），16 μm 0.83–0.90，32 μm 0.71–0.85。高表达判定的 FDR（我们 vs iStar 预测值 > τ）：8 μm 0.38–0.76 vs 0.60–0.74；16 μm 0.13–0.29 vs 0.43–0.60；32 μm 0.03–0.11 vs 0.28–0.45。代价是召回率：32 μm 我们 4%–23%，iStar 31%–63%。判定数量相同时，iStar 按预测值排序取前 k 个的 FDR 与我们相近（32 μm 0.04–0.11）：**排序没有变好，增益来自知道"判到哪里为止"**，iStar 本身给不出这个数 |
| Colon：Phase 0 | ⚠️ Go 判定未全部通过（准则 1 ✅、3 ❌、5 ❌） | dense 层"实质差异"比例在 8/16/32 μm 为 0.83 / 0.80 / 0.89，但 16 μm 的 CI 下限 0.465 < 0.5；high 层 8 → 32 μm 的 rel_L1 下降 0.49，CI 为 [−0.34, 0.80]。原因是这个 panel 的高表达 gene 全是上皮 gene，5 个 test ROI 中有 2 个（边界区、均质区）落在肌层或黏膜下层，那里这些 gene 几乎不表达，LP 多为不可行，指标不稳定。在含上皮的 3 个 ROI 里，"实质差异"比例为 0.69–1.00，8 → 32 μm 的 rel_L1 下降 0.39–0.91，与 Breast 一致 |
| Colon：iStar（H&E） | ✅ 整张切片与 Breast 一致；⚠️ ROI 级被局部失败主导 | spot 拟合 rel_L1 0.19、Pearson 0.98。整张切片全部 gene：rel_L1 比插值低 8% / 9% / 8%（8/16/32 μm，91%–97% 的 gene 更好），min-max RMSE 低约 30%，SSIM 高 0.07–0.08，与 Breast 几乎相同。test ROI 上，含上皮的 3 个 ROI 误差比中位数为 0.81–0.90；肌层的 2 个 ROI 为 2.95–3.05：上皮和 B 细胞 gene 在那里几乎不表达，iStar 仍给每个格子一层约 0.04 count 的底色，总量是真值的 22–46 倍。均值因此为 5.3（插值 1.4），满深度底线版 F 的 CI 为 [−16, 1.0]，无法解读。这与 Mouse 上的失败是同一种 |
| Colon：conformal | ✅ 通过 | 以 iStar 为中心：覆盖率 0.934，宽度 / 上界 0.033；以插值为中心：0.933、0.031。R_B 在 8/16/32 μm 为 0.77 / 1.26 / 1.66，与 Breast、Mouse 的规律相同。可报告的位置：iStar 在 32 μm 为 6.7%（插值 0.7%），被选中区间的覆盖率 0.92 |
| 方向 A：按 spot 缩放修正底色（5 张切片） | ❌ 按预注册判定失败；16/32 μm 有小幅稳定改进 | 选出的伪计数 a = 20，落在候选范围的边界上。Breast、Mouse 的 calibration ROI 偏好大 a，Colon 偏好 a = 0：低计数 spot 的修正要么带来 Poisson 噪声，要么修不动底色。test ROI 上修正后 ÷ iStar 减 1：16 μm −3% 到 −8%，32 μm −5% 到 −10%，CI 都在 0 以下；8 μm 为 −1% 到 −7%，Breast Rep1 的 CI 跨 0。整张切片 rel_L1：16/32 μm 降低 0.2%–2.8%；8 μm 在 Breast Rep1 和 Colon 上显著变差，但幅度只有 0.08% 和 0.03%。min-max RMSE 在所有切片、分辨率上降低 6%–16%；SSIM 有升有降。**底色没有修好**：a = 20 时，计数接近 0 的 spot 的缩放系数约为 0.94，几乎不起作用；Colon 肌层的两个 ROI 误差中位数只从 6.2 降到 4.6、从 4.6 降到 4.1，仍是插值的 2–3 倍 |
| 方向 A2：Poisson 损失重新训练 iStar（5 张切片） | ❌ 按预注册判定失败（只有 Colon 32 μm 优于 iStar，Breast Rep1 三个分辨率都显著变差）；✅ 底色修好了 | **底色**：Colon 肌层两个 ROI 的 8 μm 误差中位数从 6.17 / 4.59 降到 2.06 / 2.03，接近插值（1.76 / 1.89）；Colon test ROI 均值从 5.31 降到 1.45（比值减 1 为 −20% 到 −23%，CI 都在 0 以下）；Breast Rep2 边界 ROI 从 3.89 降到 2.62。**代价**：在表达区域，Poisson 版略差于 iStar，误差比中位数为 0.96–1.06，更接近插值；整张切片 rel_L1 在 8 μm 上有 4/5 张切片变差 1%–3%；Breast Rep1 的 test ROI 变差 5%–7%。min-max RMSE（原文指标）在 14/15 个组合降低 3%–23%。换训练目标去掉了底色，但也削弱了对 H&E 细节的利用：两者此消彼长 |
| 方向 B：学习型自适应区间（CQR，留一组织） | ❌ 按预注册判定失败 | 覆盖率偏高且超出范围：Breast 0.956、Mouse 0.951、Colon 0.960（对照 0.909 / 0.929 / 0.918）。CQR ÷ 对照的宽度减 1：8 μm +44% 到 +139%；16 μm Breast +31%，Mouse −4%、Colon +3%（CI 跨 0）；32 μm Breast +14%，Mouse −9%、Colon −5%（CI 跨 0）。CQR 的条件覆盖更均匀（32 μm 各预测值五分位为 0.91–0.97），32 μm 可报告比例在 Breast、Mouse 上更高（13% 对 8%、7.5% 对 1.9%），Colon 持平。高表达判定的 FDR 更低（32 μm 0.01–0.03 对 0.05），但召回率也更低（0.03–0.12 对 0.05–0.27）。这些特征对误差的预测力没有超过"按预测值分层"，跨组织训练又使区间更保守 |
| 跨组织校准（分层不按 gene） | ✅ 留一组织 3/3 通过 | 用另外两种组织校准：Breast 0.895、Mouse 0.920、Colon 0.919，宽度 / 上界 0.015–0.084。两两迁移 6 组覆盖率 0.885–0.918，各分辨率 0.869–0.938。同一切片内（分层不按 gene）对照为 0.893–0.923，所以跨组织几乎不损失覆盖率。代价是按 gene 的条件覆盖变差：覆盖率 < 0.8 的"ROI × gene"占 2.5%–10%（切片内 2.2%–5.1%）。三张切片都来自 Xenium，跨平台（真实 Visium）未检验 |
| conformal selection（BH，q = 0.1 / 0.2；Breast、Mouse 各切片内与跨切片，Colon 切片内） | ⚠️ 只在 32 μm 稳定控制住 FDR | q = 0.1 时实际 FDR：32 μm 0.03–0.09（有判定的 4 组都 ≤ 0.1），16 μm 0.06–0.15（只有 Colon 达标，1/4），8 μm 0.18–0.26（0/4）。q = 0.2：32 μm 5/5 通过，16 μm 3/4，8 μm 1/4。8/16 μm 的超标说明校准 ROI 与 test ROI 之间不满足可交换性（ROI 类型不同、空间相关）。召回率与"区间下界 > τ"相比：32 μm 下 Breast、Colon 更高（0.33–0.40 对 0.22–0.25），Mouse 更低（0–0.08 对 0.03–0.13）；Mouse 跨切片在 q = 0.1 时一个都没选出来，因为按 gene 分层后校准位置太少，p 值下限太高 |
| 用原文指标复评（整张切片、全部 gene） | ❌ 原文指标没有掩盖错误：两种组织、三个分辨率都判为否 | iStar − 插值在三种指标上的 CI 都显示 iStar 更好。Mouse（DAPI）：rel_L1 比插值低 5% / 5% / 4%（8/16/32 μm），min-max RMSE 低 23%–26%，SSIM 高 0.05–0.09；Breast：rel_L1 低 8%–9%，RMSE 低 28%–29%，SSIM 高 0.12–0.13。两种指标结论一致，差别只在幅度：rel_L1 下的增益只有原文 RMSE 下的五分之一到三分之一。test ROI 上的局部失败（上一行）在整张切片平均中被稀释，与 test ROI 结果的差异来自评估范围，而不是指标 |
| 以 iStar（DAPI）为中心的 conformal（Mouse） | ✅ 2 组通过 | 切片内 Rep1：覆盖率 0.909，宽度 / 上界 0.041；跨切片 Rep1 → Rep2：0.906、0.047（以插值为中心时为 0.906 / 0.050、0.904 / 0.050）。R_B 在 8/16/32 μm 为 0.85 / 1.27 / 1.58 与 0.89 / 1.30 / 1.67，与以插值为中心时相近。可报告位置只出现在 32 μm，为 2.4%–2.7%（插值 0.4%–0.6%，Breast 的 iStar 在 16/32 μm 为 9%–12%）；被选中区间的覆盖率为 0.88 / 0.91（插值 0.80 / 0.78） |
| 方向 5：Rep1 高分辨率监督先验 → Rep2 | ✅ 通过（finetune），但效应小 | 8 μm 下"迁移 + 微调 − iStar"= −0.245 [−0.775, −0.008]；只迁移不微调则比 iStar 差（+0.421）。见下方审计 |

**方向 5 的审计**
- **评估代码曾有 bug，已修复**：模型输出按 Rep1 的 gene 顺序排列，评估时却按 Rep2 的顺序取列。两张切片 313 个 gene 中有 283 个位置不同。最先得到的结果因此作废；修复后重跑，训练部分不受影响。
- **Rep2 的组织边界 ROI 是离群值**：所有基于 H&E 的方法在这里都远差于插值（iStar 3.89，迁移 + 微调 3.25，插值 2.03）；iStar 预测的总量约为真值的 2 倍，可能是 H&E 上有组织而 Xenium 没有测到。预注册的显著结果主要由这个 ROI 驱动。
- **排除该 ROI 的诊断（事后分析）**：迁移 + 微调比 iStar 好约 3%，8 μm 差值为 −0.038 [−0.093, 0.008]；在 81% 的 (ROI, gene) 上更好。
- **探索性检查（未预注册）**：在 Rep1 内部用高分辨率真值训练纯 H&E 模型（排除 test ROI），在 test ROI 上仍比 iStar 差（8 μm：0.999 对 0.942，差值 +0.057 [0.003, 0.131]），只比插值好。结合 HIPT ≈ DINOv3，**瓶颈主要在 H&E（在这套特征下）对 8 μm 表达的信息量**，而不是监督方式。iStar 的优势来自"spot 数据 + H&E"的组合。

## 4. 局限与结果审计（2026-10-30，11-01 更新）

**已检验、不影响结论的**
- "实质差异"不是靠最宽松的 NRMSE 一条撑起来的：只因 NRMSE 达标的情况占 0–4%，其余都是 SSIM 或 top-k 下降 ≥ 0.20。
- 差异不是被约束逼出来的：只看真值本身可行的情况，dense 层实质差异比例为 0.95–1.00，比全部情况还高。
- 逐个 ROI 看：
  - 高表达 gene 的 Δ（8 μm − 32 μm）在 25 个"切片 × ROI"组合中全部 > 0，范围 0.43–0.89；
  - 8 μm 下实质差异比例 ≥ 0.5 的有 24/25 个，唯一例外是 Breast Rep2 的组织边界 ROI（0.40）。

**削弱结论、需要在论文中披露的**
1. **替代解是"知道真值的对手"构造出来的**：LP 把质量推向真值低的位置。所以它证明的是"数据允许这样的错误解存在"，不能说明真实模型会落到这些解上。Audit 5 回答了后者：iStar 稳定地落在一个比插值好、但离真值仍有明显距离的解上。
2. **pseudo-Visium 是理想化的**：没有扩散、捕获损失和配准误差。真实 Visium 的歧义只会更大，所以这里的结果是最好情况。
3. **校准质量一般**：
   - 真值同时满足全部校准约束的情况只占 10%–59%；
   - 无可行解的处理也没有预注册，若把无解计为"无实质差异"，Mouse Rep1 在 8 μm 的 CI 下限会降到 0.40；
   - Moran's I 与 morphology 约束的范围会排除大量真值，只能算弱证据。
4. **32 μm 的差异有相当部分来自 spot 容差**：spot 总量的变化幅度相当于 rel_L1 的 32%–48%，8 μm 时只有 6%–8%。这会让 32 μm 的值偏高，因此 H2 的 Δ 是被低估的（结论偏保守）；但 32 μm 的 P1 证据要打折扣。
5. **每张切片只有 5 个 test ROI**：双向 bootstrap 的 CI 很可能偏窄，以逐 ROI 的结果为准。
6. **ROI 有复用**：
   - Mouse Rep1 的"高密度" test ROI 就是冒烟测试的 ROI，当时只用冻结配置跑过一次；
   - Breast Rep1 的"高密度" test ROI 是冒烟测试的 calibration ROI。
7. **跨切片校准只在 conformal 上做过**：conformal 区间已做 Rep1 → Rep2（覆盖率 0.91）；只靠约束的上下界仍是各切片内部自己校准的，没有做跨切片检验。
8. **复现切片都是相邻切片**，没有独立病人或独立动物。
9. **简单 H&E 特征的 prior 没有信息量**，但 iStar 的强 encoder 有信息量（见 Audit 5）。
10. **Audit 5 预注册的 F 值有缺陷**：
    - iStar 与真值的距离在 8/16 μm 低于半深度的劈半噪声底线，使 F 的分母接近 0。按预注册公式，8 μm 的 F = 3.8，CI 为 [−0.5, 16.6]，没有意义；
    - 改用"底线 ÷ √2"近似全深度噪声后，F 在 8/16/32 μm 为 0.60 / 0.58 / 0.62（CI 约 0.3–0.9）；
    - 若基线换成事后最优的 σ = 25 μm 插值，F 约 0.4；
    - 无论哪种算法，判定都是"部分填上"。
11. **Audit 5 的 H3 判定按预注册规则"通过"，但这个检验本身无效**：打乱特征版的 spot 拟合误差（0.49）远高于 HIPT 版（0.19），两者与 spot 观测的一致程度并不相近，所以它们的差异不能归因于"prior 选择"。spot 拟合相近的版本之间（HIPT、DINOv3、不同种子）几乎没有差异，因此 H3 记为不支持。
12. Audit 5 的 F 值和 H3 只在 Breast Rep1 上做过；Rep2 的 iStar 已经训练，用在了方法原型里。评估包含 gap，gap 约占 ROI 面积的 76%。spot 内与 gap 分开计算的 F 噪声太大，CI 跨过 0，不能下结论。
13. **方法原型的局限**：
    - conformal 的目标是带 Poisson 噪声的真值 count，不是真实表达强度，所以 8 μm 下区间必然宽，缺一个理想预测器对照；
    - 方向 5 的效应依赖一个离群 ROI，"H&E 信息量是瓶颈"来自未预注册的探索性检查，且只用了 HIPT 特征和一个简单 MLP；
    - 协议 §16 要求的图还没有画。
14. **理想预测器对照的"可报告比例"指标有缺陷（2026-11-01 发现）**：λ < 0.05 时 Poisson 90% 区间是 [0, 0]，宽度为 0 也满足"宽度 ≤ 预测值"，所以预注册的 18%–35% 上限是伪影，已作废。正确的比较应限制在预测值 ≥ 1 的位置。区间宽度的比值 R 不受影响（按表达量分层后仍为 1.08–1.28）。
15. **聚合读出中"细胞类型一致率"指标有缺陷（2026-11-01 发现）**：8 μm 下真值有 89% 为"未分类"（原文的 0.1 阈值），两半测量各有 94%，一致率因此被抬高，改以"真值中有分类的格子"为准。组织分割的 ARI 不受这个问题影响。
16. **第二种组织**：Colon（带 H&E）的整张切片结果与 Breast 一致：iStar 比插值好约 8%，conformal 达标。Colon 和 Mouse 上都出现同一种局部失败：gene 不表达的区域被 iStar 预测出一层低底色。Colon 的 Phase 0 Go 判定因 test ROI 落在不表达 panel gene 的肌层而没有全部通过（见结果表）。Mouse 的情况如下：Mouse Brain 数据集没有 H&E。原文的 Mouse Brain 评估用的是同一份数据，但没有说明用了什么图像；数据包里只有 DAPI 荧光形态图。我们按最可能的做法，把反相的 DAPI 图输入在 H&E 上预训练的 HIPT（预处理是我们定的），结果是：整张切片上 iStar 只比插值好 4%–5%（Breast 为 8%–9%）；在预注册的 test ROI 上不优于插值，因为神经元 marker 在不表达的区域被成倍高估。增益变小，分不清是组织不同、图像类型不同，还是我们的 DAPI 预处理与原文不同。原文作者的 benchmark 结果目录里有 Mouse Brain 的分卷压缩包，可能包含他们用的图像，尚未下载核对。要把 iStar 的结论推广到第二种组织，仍需要带 H&E 的第二种组织数据。
17. **自适应分辨率选中的区间覆盖率偏低**：只挑区间窄的位置报告会带来选择偏差。Mouse 上被选中区间的覆盖率为 0.74–0.86，Breast 为 0.84–0.91；Mouse 上被选中的位置不到 1%，估计也不稳定。正式方法需要对"选择后再报告"做校正。

## 5. 定位与下一步（2026-11-03 更新）

**与已有工作的关系**：UTOPIA（Jin 等，bioRxiv 2026-03，与 iStar 同一个 Penn 组）已经给出与模型无关的 conformal 置信度：
- 按分辨率和生物粒度（gene、metagene、细胞类别），用 conformal p 值加 BH 控制"是否表达"的 FDR；
- 局部可交换性按组织学特征聚类处理；
- 结论同样是粗分辨率、聚合目标更可靠，8 μm 单 gene 不可靠。

因此"校准的置信度 + 按分辨率指导"不再是本工作的创新点，论文中作为对 UTOPIA 的沿用和对比。UTOPIA 用 ROI 内的高分辨率真值训练，不涉及从 spot 聚合观测恢复超分辨率的逆问题；它的第一条局限是需要同切片或匹配样本的有代表性的校准数据。

**本工作的创新点据此调整为**：
1. spot 级超分辨率的不可识别性：可行解集、空隙、随分辨率的变化（Phase 0），并整理为理论命题；
2. 对 iStar 评估方式的审计：以 spot 一致性作为准确性证据、只和一个同类方法比较、min-max 指标放大改进幅度；
3. 偏差机制：底色来自训练目标与输出层；Poisson 重训练证实了这一点，也揭示了它与表达区域精度的此消彼长；
4. 理想预测器对照：把区间宽度拆成测量噪声和模型误差两部分；
5. 不依赖 gene 的跨组织校准：不需要同组织真值，正好针对 UTOPIA 的局限。

点精度和区间效率的改进尝试（投影、方向 A、A2、CQR）都按预注册判定失败，不作为贡献。

**下一步**：
1. **UTOPIA 式对照**：在我们的 spot 级设定下运行按组织学聚类的 conformal + BH，比较同组织和跨组织两种场景。如果按组织学聚类能修好 8/16 μm 的 FDR，也在此采用，并注明来自 UTOPIA；
2. **不可识别性的理论命题**：解集大小随分辨率、测量深度、spot 覆盖率的变化，用"多测一次"实验作为实证支撑；
3. **至少再审计一个超分辨率方法**（如 TESLA 或 XFuse），检验结论是否适用于整类方法；
4. **自适应分辨率的选择校正**（局限 17）；
5. **补齐协议 §16 要求的图**。

## 6. 复现

```bash
.venv/bin/python -I scripts/phase0_formal.py --data /data/datasets/10Xgenomics/xenium_breast_sample1 \
  --out results/phase0/formal_breast_s1 --markers ERBB2,ESR1,EPCAM,PTPRC,PECAM1 --exclude-roi 384,1664
.venv/bin/python -I scripts/phase0_formal.py --data /data/datasets/10Xgenomics/xenium_mouse_brain_rep1 \
  --out results/phase0/formal_mouse_rep1 --markers Slc17a7,Gad1,Gfap,Opalin,Siglech
# sensitivity：加 --layout offset 或 --assign center，输出目录加后缀 _offset / _center
# 复现切片（不加 --exclude-roi）：xenium_breast_sample1_rep2、xenium_mouse_brain_rep2、xenium_mouse_brain_rep3
.venv/bin/python -I scripts/phase0_stats.py --run breast=results/phase0/formal_breast_s1 \
  --run mouse=results/phase0/formal_mouse_rep1 --out results/phase0/stats_main
# 其余 audit：--audit core（gap、Moran、上下界）；--audit he（简单 H&E prior，仅 Breast）
.venv/bin/python -I scripts/phase0_audits.py --audit core --data <数据目录> --formal results/phase0/formal_<切片> \
  --out results/phase0/audit_core_<切片>
# Audit 5（GPU）
scripts/run_istar_audit.sh
# Mouse 上的 iStar（DAPI 图像，GPU），之后运行以 iStar 为中心的 conformal、理想预测器对照和自适应分辨率
scripts/run_istar_mouse.sh && scripts/run_istar_mouse_conformal.sh
# Colon（第二种带 H&E 的组织）：Phase 0、Audit 5 问题一、方法原型、原文指标复评，一个脚本跑完
scripts/run_colon.sh
# 跨组织校准（三张切片）；conformal selection（用跨组织校准缓存的残差表作为校准数据）
.venv/bin/python -I scripts/phase1_transfer.py --section breast=<数据目录>=<formal 目录> --section mouse=... --section colon=... \
  --out results/phase1/transfer
.venv/bin/python -I scripts/phase1_selection.py --cal-residuals results/phase1/transfer/residuals_<切片>.parquet \
  --cal-rois calibration|all --conformal <conformal 输出目录> --out results/phase1/selection/<组名>
# 方向 A2：Poisson 损失重新训练 iStar（GPU，5 张切片依次训练后评估）；方向 B：CQR（留一组织）
scripts/run_istar_poisson.sh
OMP_NUM_THREADS=4 TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 .venv-gpu/bin/python scripts/phase1_cqr.py \
  --section <名称>=<数据目录>=<formal 目录> ... --out results/phase1/cqr
# 方向 A：按 spot 缩放（5 张切片一起跑，先选伪计数再评估）
OMP_NUM_THREADS=4 .venv-gpu/bin/python scripts/phase1_rescale.py --section <名称>=<数据目录>=<formal 目录> ... --out results/phase1/rescale
# 我们的方法 vs iStar：每组以 iStar 为中心的 conformal 运行各跑一次（需要测试切片的 iStar 种子模型）
OMP_NUM_THREADS=4 TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 .venv-gpu/bin/python scripts/phase1_vs_istar.py \
  --conformal <conformal 输出目录> --test-data <测试切片> --test-formal results/phase0/formal_<测试切片> --out results/phase1/vs_istar/<组名>
# 用原文指标复评（整张切片），对 Breast Rep1 和 Mouse Rep1 各跑一次
OMP_NUM_THREADS=4 .venv-gpu/bin/python scripts/phase1_paper_metric.py --data <数据目录> --out results/phase1/paper_metric_<切片>
# 方法原型：先在每张带 H&E 的切片上训练 iStar（GPU），再运行原型
scripts/run_istar_section.sh /data/datasets/10Xgenomics/xenium_breast_sample1_rep2
.venv/bin/python -I scripts/phase1_prototypes.py project --data <Rep1 数据目录> --formal results/phase0/formal_breast_s1 \
  --out results/phase1/project_breast_s1
.venv/bin/python -I scripts/phase1_prototypes.py conformal --cal-data <Rep1> --cal-formal results/phase0/formal_breast_s1 \
  --cal-rois all --test-data <Rep2> --test-formal results/phase0/formal_breast_s1_rep2 --out results/phase1/conformal_rep1_to_rep2
#   切片内版本：--cal-rois calibration，test 也用 Rep1
OMP_NUM_THREADS=4 .venv-gpu/bin/python scripts/phase1_xenium_prior.py --src-data <Rep1> --tgt-data <Rep2> \
  --tgt-formal results/phase0/formal_breast_s1_rep2 --out results/phase1/xenium_prior_rep1_to_rep2
```

GPU 部分使用 `.venv-gpu`，并且必须设置 `OMP_NUM_THREADS=4`，否则 batch 拼接会因线程抢占慢约 100 倍。

依赖见 [requirements.txt](../requirements.txt)。各 run 的明细（ROI、gene、校准、全部指标、LP 状态）在 `results/phase0/formal_*/`，统计结果在 `results/phase0/stats_*/`，audit 结果在 `results/phase0/audit_*/`，方法原型在 `results/phase1/`。
