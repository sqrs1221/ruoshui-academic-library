# 第 130 轮核校：动态最优输运

- **底本与许可。** Gabriel Peyré《Optimal Transport for Machine Learners》紧凑教学版，[固定提交 65faa673](https://github.com/gpeyre/ot4ml/tree/65faa673d3b2b2b276502f18bd7233d7e64e3454)。对照[教学版说明](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/README.md)、[MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)和[源码第 3–844 行](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/dynamic-ot.tex#L3-L844)。原章节 SHA-256：960cdf8002ed31498ab7f4ce3228cf68a56f2f3f34cc299b4998a62031427c01；原 PDF SHA-256：09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6。与项目所留许可文件逐字节对照，在 PDF 内保留版权及许可全文，不归作 ENS-DMA 正式归档。
- **覆盖。** 原稿第 96–103 页，从连续性方程至核化 Benamou–Brenier 距离，完成 §14.1–14.4，原稿 §14.5 未收。本册有六道编者详解，不计为原稿译量。
- **守恒、动能与对偶。** 区分粒子解、光滑密度和测度弱解，端点项、无通量条件及固定边缘分别处理。核查以条件平均构造欧拉速度，逆向使用叠加原理而不是预设唯一粒子流；补足透视函数零密度规则。核对哈密顿–雅可比系数 1/4 与静态端点势的符号、近端问题真空阈值和唯一正根，以及离散近端分裂的收敛前提。参见 [Benamou–Brenier 原论文](https://doi.org/10.1007/s002110050002)。
- **薛定谔桥。** 区分概率路径律和端点耦合，使用相对熵链式分解，说明不存在有限熵耦合时不能声称有限代价的桥存在。布朗噪声方差、扩散系数、静态代价的二分之一和 Fisher 信息的八分之一逐一核对；可积性、端点熵与无边界项列为公式的使用条件。参见 [Léonard 综述](https://www.aimsciences.org/article/doi/10.3934/dcds.2014.34.1533)。
- **广义动作与距离。** 区分密度一次齐次和动量的高阶齐次；用线性增长反例说明下半连续松弛的零密度分支不能一律判为无穷。补足时间压缩、零作用的端点分离条件以及等代价拼接。线性迁移率等同缩放 Wasserstein 须允许通常的最优路径；校注原稿第 756 行的缩放迹的局部公式不可用于任意谱规范。谱比较分两向使用半正定序、正齐次与凸性，不假设二阶矩阵交换。核化输运中，恒一核只能平移，展示有限作用分支不必是整个概率空间。凹迁移率背景参见 [Dolbeault、Nazaret、Savaré 的原论文](https://cvgmt.sns.it/paper/418/)。
- **独立验算。** [计算脚本](ens-r130-ot4ml-dynamic-check.py)运行 225 个时间压缩例、10 个平滑高斯速度与 Fisher 恒等式、252 个非真空近端驻点、220 个真空比较、567 个条件方差恒等式。计算检核系数和边界，不等同于一般定理证明。

- **编译验收。** 仓内 ElegantBook 4.7，XeLaTeX 两遍，实编 13 页；末轮无警告、越界盒或缺字。逐页渲染检查，核验 9 个目录跳转与书签、11 个外部链接注记。PDF SHA-256：ec8456ab836ab80f8ed1eba0c6393367bea0ba4c0f899c81e631f596d45f219d。下轮接原稿第 103 页 §14.5「非局部 Wasserstein 距离」，未核实权利的公开资料不作全文发布。
