# 第 110 轮 · 熵正则化、Sinkhorn 与 Wasserstein 梯度流

## 底本、范围与许可

以数学讲义仓库 main（8bf8e732454986819f7bd3b7a05a82d9150fd7d0）为基线，续译 Gabriel Peyré [OT4ML 教学项目](https://www.gpeyre.com/ot4ml/) 的两套配套习题：

- [熵正则化与 Sinkhorn](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/exercises/exo-sinkhorn/exo-sinkhorn.tex)：原 PDF 14 页，本轮新增 S1–S11 计 11 题。
- [Wasserstein 梯度流](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/exercises/exo-gradient-flows/exo-gradient-flows.tex)：原 PDF 7 页，本轮新增 G1–G6 计 6 题。

原作者的[习题目录](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/exercises/README.md)未给这两份配套文档另列第三方来源；沿用仓库固定版本的 [MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)，PDF 附许可全文。本次不延及 Julie Delon 或 Kimia Nadjahi 原题及其改编题单、课本和幻灯片；那些文件应另行核实原始来源与许可范围。两轮合计 41 道配套译题，不作为巴黎高师数学系正式归档讲义计数。

## 逐题核校要点

| 题目 | 校核与补证 |
| --- | --- |
| S1–S3 | 候选根须落在可行区间；固定参数与临界参数 \(p=1/2\) 的渐近阶不同。用向正可行点移动时的斜率排除零项，说明有限乘子和强对偶。三边缘正可行张量的归一化随共同总质量而变；不把分块误差上界误说成完整迭代的非收敛。 |
| S4–S6 | 检查高斯更新二次项的可积阈值及边界发散，核验最优协方差。熵项在零点不光滑时用包络夹逼而非直接微分最优计划。说明相对于边缘乘积的 KL 约定不能沿用负熵目标的联合凸性；给二点反例。 |
| S7–S9 | 区分势的规范变换与成本尺度变化；控制大惩罚极限中的紧性和边缘残差，不能以逐点极限直接推得最优值或最优势收敛。 |
| S10–S11 | 变分表示限定有界可测测试函数，补明近似与奇异部分；一般可测空间先得对偶下界，另证有限且正参考权重时的强对偶。重心投影一般不精确推送原边缘，并区分输出位置与负梯度给出的位移。 |
| G1–G3 | 写出质量通量、能量分部积分各自所需条件；环面上用空间平均作零均值投影，不许诺投影本身保持正性。明确离散方案一致性不等于收敛性。 |
| G4–G6 | 非对称核变分必须作用于两份测度；保留原始二阶矩和协方差之别。给出中心高斯闭合、标量有限时爆破、均场迹估计。半平方成本与平方距离的系数相差二，按 \(s'=2(1-s)\) 推导位移插值时间变换。 |

按固定底本比对全部 17 道题的题干、提示与详解；题首页和源标签列在 [索引](ot4ml-entropy-flow-source-map.tsv)。[检验脚本](ens-r110-ot4ml-check.py) 实际运行：64 条精确符号等式，986 项有限数值检查。数值检查不替代一般数学证明；尤其不把形式梯度推导等同于任意初值的整体适定性。

## 原稿字节指纹

    3a16e6a530bb1431c7ae3c0f7d6f9e7061f362658dcbafab1677c4747c3f9a32  sinkhorn.tex
    a01b47ef3e1798b3b59fc7bd461f53ce40c62a6d9c2c430bd42fbc874aa91799  sinkhorn.pdf
    5d62b65aaf735ea9d2210bc4bea90f876cd911930655d00277b9881b32a6aa59  gradient-flows.tex
    0b101a30392d76d966f3cc74950f40fe384954cb326e9922eda19ffd00378156  gradient-flows.pdf

编译：仓库 ElegantBook 4.7，XeLaTeX 两遍，最终 17 页。逐页渲染，核对 17 个原题页链接、4 个内部跳转和 4 个书签。PDF SHA-256：732df128a932460b74b435713e41f1e5081d55b461fc61389ef71807c0d3db4b。
