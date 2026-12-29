# 第 129 轮核校：量子最优输运与动态时间规整

- **底本及许可。** Gabriel Peyré《Optimal Transport for Machine Learners》紧凑教学版，[固定提交 65faa673](https://github.com/gpeyre/ot4ml/tree/65faa673d3b2b2b276502f18bd7233d7e64e3454)。对照[教学版说明](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/README.md)、[MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)和[章节第 996–1424 行](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/beyond-comparing-measures.tex#L996-L1424)。原章节 SHA-256：10ab5ceab49396debf1de0c836c18a0353366868ebaee040abe7ae1d769c24ae；原 PDF SHA-256：09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6。版权与许可全文附后，不归作 ENS-DMA 正式归档讲义。
- **译量。** 第 91 页 §13.4 起至第 95 页末，含定义与命题 13.39–13.53；第十三章至此译齐。另加前置说明、五道编者详解及证明补充，不计作原稿译量。
- **偏迹与对偶。** 固定乘积基和偏迹下标，补证正性、边缘约束和可行域紧性。奇异边缘用原对偶严格可行保零间隙，或压缩至支撑后获得对偶取到；全空间不保证取到，给出秩一反例和逼近对偶势。
- **反对称与经典限制。** 核对复系数纯态的共轭、成本的二倍归一化及相干项符号。由二阶主子式推出下界再构造可达的半正定块，而不是对量子态直接去相干。补明比较值非自动度量、紧性及拓扑等价的子列步骤，并独立推导二分之一乘 Wasserstein 一阶距离平方的下界。
- **正则化与缩放。** 补齐移位熵常数和矩阵指数微分、正定边缘条件及精确投影。原稿在精确非对易块方程之后有未完句，译文标明并用非交换矩阵算例区分 Gibbs 指数与对称夹乘，未把后者当成精确 Bregman 投影。逐项核对偏迹算子与迹伴随的转置约定，区分正性和完全正性。
- **时间规整。** 补证单调弧长参数化与连续代价下的取到性、极小路径并列时的访问矩阵平均，区分软值为负与去自项后非负的条件；参见 [Soft-DTW 原论文](https://proceedings.mlr.press/v70/cuturi17a.html)和[去偏散度原论文](https://proceedings.mlr.press/v130/blondel21a.html)，不把对特定底层代价的结论推广到任意代价。
- **独立验算。** [核校脚本](ens-r129-ot4ml-quantum-dtw-check.py)使用精确运算核验 49 组复系数纯态各 3 条恒等式、25 组逼近对偶证书、81 组相干块各 3 条恒等式、算子伴随与非对易算例，以及 192 个小网格的路径枚举与硬值、软配分函数递推。离散检验不代替一般性证明。

- **编译验收。** ElegantBook 4.7，以 XeLaTeX 实际编译两遍，成稿 9 页。末轮无警告、溢出盒或缺字；检查 9 页渲染、6 个目录跳转与书签、8 个外链注记及 11 个动态时间规整公式编号。PDF SHA-256：7f1cf3215d04e43e41a8369c4efcacfd731876b1f559b298d44ac1152554d654。下轮接原稿第 96 页第十四章；未核实翻译发布许可的资料仍不发布全文。
