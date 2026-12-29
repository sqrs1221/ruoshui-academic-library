# 第 119 轮 · Sinkhorn 算法的收敛

- 发布底本：数学讲义仓库 main 040f5970190cfbbcf33ba77d44ce07b5e68383bb。
- Gabriel Peyré 紧凑配套讲义[固定章源码](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/sinkhorn-advanced.tex) 471 行，SHA-256 ebdfa249631aa06223572ec7823d82891d65f3b6d51ca6e94a9679c280995c03。
- [固定原 PDF](https://raw.githubusercontent.com/gpeyre/ot4ml/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/CourseOT-compact.pdf#page=42) 原稿第 42–46 页，SHA-256 09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6。第 47 页是第十章；累计覆盖第 2–46 页。
- 检查 [紧凑版来源说明](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/README.md) 与同一提交的 [MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)，许可原件与项目存档一致。本册是获许可的配套讲义译校，不算 ENS 数学系正式归档。

| 章源码范围 | 核校重点 |
| --- | --- |
| 1–130 | 正域半步紧性；仿射集与一般闭凸集的区别；支持相容不等于联合可行；二次 Bregman 与带参考权的二次散度不等。 |
| 131–186 | 振幅不是测度全变差；单边反序及常数变换；单调证明只适用于上下解初始化。 |
| 187–266 | 轮末才有正确列边缘；初值、零成本与零误差边界；标量对偶误差不是势或可行计划的误差。稠密复杂度保留至少一轮。 |
| 267–471 | Birkhoff 常数的推导、模常数完备性、方阵才讨论 Perron 向量、先验和后验界的不同用途；潜势到计划的温度因子不可漏掉。 |

编者练习三道：稀疏核联合约束不可行、刚校正的列边缘不能用于停止，以及对数域防下溢。
伴随脚本实际验证 1,296 组高精度射影收缩、320 个高精度对偶误差及下降状态；
另有精确分数后验残差、浮点下溢及列随机性检查。有限检查不能代替数学证明。

## 实编与版面验收
- ElegantBook 4.7 / XeLaTeX 最终版连续两遍实编，成稿 7 页。最终日志无警告、溢框、缺字和未解析引用。
- 渲染检查全部 7 页，核对 6 个目录跳转、6 个书签及固定版原稿页链接。
- 最终 PDF SHA-256：f4a0b551a628d67ae3c1c3346af4f8d2cbefdaee1789d4edf46d12a300eb3e6a。
