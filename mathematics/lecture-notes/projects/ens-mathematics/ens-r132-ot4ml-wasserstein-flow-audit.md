# 第 132 轮核校：Wasserstein 梯度流

- **底本与许可。** Gabriel Peyré《Optimal Transport for Machine Learners》紧凑教学版，[固定提交 65faa673](https://github.com/gpeyre/ot4ml/tree/65faa673d3b2b2b276502f18bd7233d7e64e3454)。核对[紧凑版说明](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/README.md)、[MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)和[源码第 3–673 行](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/wasserstein-gradient-flows.tex#L3-L673)。原章节 SHA-256：d77d531adcca2b7467e288a0e26ce8ee95807b8558715977f82519d904aad9bb；原 PDF SHA-256：09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6。许可证与仓内文件逐字节相同；PDF 附版权及许可全文，不归作 ENS-DMA 正式归档。
- **覆盖。** 原稿第 107–114 页，完成 §15.1–15.5 及第十五章。附读前说明与六道编者详解，不计作原稿译量。
- **JKO 与位移凸性。** 检查一阶变分的加常数自由度、推前梯度的负号、粒子欧氏梯度的粒子数因子、熵的适用域和相互作用对称因子。将形式展开与极小移动的存在和收敛分开，参见 [Jordan、Kinderlehrer 与 Otto](https://doi.org/10.1137/S0036141096303359)。复核多体强凸常数、一维分位耦合与能量距离分解、[McCann 判据](https://doi.org/10.1006/aima.1997.1634)的行列式步骤及负尾控制。幂散度的奇异质量按衰退斜率计，扣除仿射项须同步处理奇异部分。
- **能量、斜率与熵。** 区分短时距离控制、长期尾长、极限达到下确界；一般度量情形不从普通测地凸性直接推演化变分不等式。补全方差斜率对非光滑测度的证明，核对半平方距离不凸的显式对称点例。核验对数 Sobolev 的相对 Fisher 系数、Holley–Stroock 扰动中的归一化抵消，以及高斯平移的两类指数。扰动高斯的 PL 与负测地曲率并存，不等价于强凸。
- **网络例子。** 检查平方风险核的半因子、经验参数的时间尺度、正密度驻点和二齐次方向覆盖的不同作用，并补原点停滞而非全局最优的反例。对 [Chizat–Bach](https://arxiv.org/abs/1805.09545) 区分抽象静态判据与带额外假设的动态收敛；不宣称任意初始化或有限宽度全局最优。条件 ResNet 中保持深度边缘固定，补出伴随式与初终条件，区分逐层最优匹配和固定标签的距离。
- **独立验算。** [计算脚本](ens-r132-ot4ml-wasserstein-flow-check.py)包括 544 组二次近端方程与下降检验、平面反例的 3 个能量值、100 组下降商、729 组方差及坡度归一化检查、3 个网络导数及高斯负曲率估计。离散与符号检查不替代正文的一般性证明。

- **编译验收。** 仓内 ElegantBook 4.7，XeLaTeX 两遍实编 12 页；末轮无警告、越界盒或缺字。逐页检查渲染，核验 7 个目录跳转与书签、9 个外部链接注记。PDF SHA-256：ea2a21b0144641d4809761be8f34b1f3b3315d606fcb21516fee4c090175d6ac。下一处为原稿第 115 页第十六章；未核实权利的公开资料仍不发布全文。
