# 第 113 轮 ·《Kantorovich 松弛》完整译校

基础仓库 main：9c5224e5962212fbcffaa2e290929767a9492117。原作者 Gabriel Peyré，来源为 OT4ML 紧凑教学版第三章。对照 [固定章节源码](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/kantorovich.tex) 第 1–378 行和同提交 [123 页 PDF](https://raw.githubusercontent.com/gpeyre/ot4ml/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/CourseOT-compact.pdf#page=9) 第 9–14 页。沿用同仓配套文档的 [MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)，版末附全文；本次范围不延及第三方题单、整部课本或巴黎高师数学系正式归档。

| 译文 | 原稿覆盖 | 核查或补证 |
| --- | --- | --- |
| 3.1 离散松弛 | 第 3–223 行；原 PDF 第 9–12 页 | 区分可行稀疏与最优稀疏；约束秩给出正元素数上界；西北角可行性补明零余量同步处理；明确一维消交叉的终止依据。 |
| 3.1 置换分解和有理复制 | 同上 | 矩阵极点证明使用偶圈扰动；原稿第 204–210 行存在未先定义残量和归一化式之后的悬句，另标编者补证：Hall 匹配、最小权扣除、真子面降维与步数上界。全幺模给出存在整数最优点，而非每个最优点都整数。操作次数不是输入位复杂度。 |
| 3.2 线性规划算法 | 第 224–237 行；原 PDF 第 12 页 | 正边缘的相对内部与环境空间内部不同；补明零边缘先删去，以及中心路径逼近的是最优集合。 |
| 3.3 一般测度的松弛 | 第 238–378 行；原 PDF 第 12–14 页 | 四块小邻域交换须保持非负和两个边缘；非负扩展实值成本的端点单列；弱紧性与下半连续共同保证取到，不保证有限最值；Brenier 假设下的唯一性及有原子的分位数计划补明证明。 |

新增原稿完整译校 1 章、3 节、6 页，另编入 3 道详解例题，不计入原稿翻译量；不声称证明了作为工具引用的 Prokhorov、Portmanteau 或其他外部定理。独立脚本完成 4,881 项精确有限比较，覆盖小规模稀疏计划、按序最优、分解项数及精确费用；它不替代一般证明。前两章加本章累计覆盖紧凑版原稿第 2–14 页。

底本文件 SHA-256：

    4cffa1cf659e5b4dccec3e52b842bad50a043c975beaade5a07ad8cf2aa12772  compact/sections/kantorovich.tex
    09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6  compact/CourseOT-compact.pdf

ElegantBook 4.7，XeLaTeX 两遍，实编 11 页；逐页渲染核查版面、公式、5 个书签和 5 个内部跳转。PDF SHA-256：28d66bbc959bbe11f02d3383f20498cfe1b5d562216a0f0cad6d9e1b1908ba52。
