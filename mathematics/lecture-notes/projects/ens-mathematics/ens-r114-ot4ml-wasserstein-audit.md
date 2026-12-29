# 第 114 轮 ·《Wasserstein 空间》完整译校

底本：Gabriel Peyré 的 OT4ML 紧凑教学版第四章，对照[固定章节源码](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/wasserstein-space.tex)实际 630 行及同提交的[原 PDF 第 15–21 页](https://raw.githubusercontent.com/gpeyre/ot4ml/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/CourseOT-compact.pdf#page=15)。基线数学讲义仓库 main：36ce9f80c31d6d5aeec58a44fa0c847d9b8a1682。按作者配套教学源码的[固定 MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)逐章核定，许可原文附末。本轮不延伸到第三方原题、整部书或正式归档。

| 节 | 原源码范围 | 核校与补证 |
| --- | --- | --- |
| 4.1 Wasserstein 距离 | 3–219 | 离散粘合的零边缘处理；连续粘合用条件核；中心化平移分解、计划插值等速性。区分固定边缘耦合集上的弱下半连续包络与移动边缘的乘积度量拓扑；源无原子与无原子测度稠密性分别声明。 |
| 4.2 拓扑与应用 | 220–323 | 说明 \(W_p\) 收敛不等于单独弱收敛；补全矩收敛、一致可积及 Skorokhod 表示的中间步，区分全变差范数和零一代价中的二分之一。 |
| 4.3 分布鲁棒性与无穷阶距离 | 324–400 | 以凹预算值的支撑线补足经验问题强对偶；写明零半径可能出现间隙，补全原稿参数凸性残句；用紧的耦合集而非底空间的紧性来处理有界距离的无穷阶极限。 |
| 4.4 测度到向量 | 401–497 | 逐项核验粒子多项式对称化、阶数提升与 Hölder 误差界，补两点二项式解析例；原稿悬空引文不虚补。 |
| 4.5 测度到测度 | 498–630 | 区分位置 Lipschitz 控制与输入分布控制；从有界支撑论证提取显式注意力稳定性常数；马尔可夫核耦合选取依赖可测选择，未冒充独立证明该定理。 |

本轮新增完整原稿 7 页、1 章、5 节。另补三道解析例题（逃逸质量、增长条件、两点核的锐常数），连同节内粒子近似例，均不计入原文页数。脚本执行 1,416 项精确有限检查、300 项有限数值检查，覆盖零边缘粘合、中心化与插值、Markov 收缩、粒子多项式及注意力稳定性；有限检查不替代已写出的数学论证。

源文件 SHA-256：

    2dbe491942523aeedd0d6929d6f47c97b0d27e3044223dec8d60ad4504ad8be4  compact/sections/wasserstein-space.tex
    09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6  compact/CourseOT-compact.pdf

ElegantBook 4.7，XeLaTeX 两遍，实编 14 页；逐页渲染，检查 7 个书签、7 个内部跳转及 6 个原稿页链接。PDF SHA-256：c9ac85789891e26d0a920675e2cd648eddaa009afbbb35c4e7d0761f8c2d58f8。
