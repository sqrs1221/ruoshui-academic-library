# 第 133 轮核校：基于输运的生成模型

底本：[固定教学版原卷](https://raw.githubusercontent.com/gpeyre/ot4ml/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/CourseOT-compact.pdf#page=115)及[章节源码](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/transportation-models.tex#L3-L796)。原卷 SHA-256：09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6。章节源码 SHA-256：8ba9ed1c7a7d96cfb7bab24f7e12602681d3f6e5d7a45a62e042487e4eaa1f89。固定版根目录 MIT 许可明列随附文档，许可与仓库副本字节一致；译册保留许可全文。未扩张至其他版次或巴黎高师正式归档讲义。

| 篇目 | 原页 | 源码行 | 核校重点 |
| :--- | :---: | :---: | :--- |
| 16.1 流匹配 | 115–117 | 3–183 | 条件期望正交投影、弱连续性方程、初值分裂反例、非交换高斯成本比较；OU 边缘律不等于路径律。 |
| 16.2 单步生成 | 117–118 | 184–338 | 参数速度弱形式、切片距离的半平方因子、Stein 核求导、同点退化与小批量梯度偏差。 |
| 16.3 矩测度 | 118–119 | 339–447 | 本质连续的边界条件、最大相关、熵下界与位移凸性；一阶矩情形避免无穷量相减。 |
| 16.4 自注意力 | 119–120 | 448–523 | 权重归一化、深度极限的一步误差、候选能量的完整分布变分；区分词元数与深度。 |
| 16.5 高斯族 | 120–123 | 524–796 | 仿射闭合、非交换 Fisher 场、Sinkhorn 因子、奇异协方差投影界、JKO 唯一性与标量矩闭合。 |

紧凑版无表体，译册由原文保留的定义及证明展开高斯流公式，未冒作原表。矩测度分别对照 [Cordero-Erausquin–Klartag](https://arxiv.org/abs/1304.0630)、[Santambrogio](https://arxiv.org/abs/1507.04187) 和 [Vesseron–Béthune–Cuturi](https://arxiv.org/abs/2503.10576)，区分原矩测度和共轭版本。每节补一道详解，另有边界反例与读前准备。

[验算脚本](ens-r133-ot4ml-generative-check.py) 的 34 项精确计算通过；程序样本不替代定理的证明。ElegantBook 4.7 / XeLaTeX 连续编译两遍；末遍无溢出盒、未定义引用、缺字或编译告警。13 页 PDF 逐页渲染核看，检查 6 个册内跳转、书签与 11 个外链注释；完整许可另起一页。PDF SHA-256：b7f78ca5c29c970b63e5443012330ffe3fc4b71dadfccff2f358d14e913aa207。

[全书阅读索引](ot4ml-compact-reading-index.md) 汇集前 22 册及本册的 PDF、LaTeX 与核校记录，对应固定底本 16 章（第 2–123 页正文）。纸质付印、独立外部同行评审，以及其他未经核实授权的公开讲义均不在本轮验收范围。
