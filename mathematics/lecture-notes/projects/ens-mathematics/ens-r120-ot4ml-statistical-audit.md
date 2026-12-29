# 第 120 轮 · 统计最优传输

- 基线 main：1654752f1213816ac9261923f11b061919b06fad。
- Gabriel Peyré 紧凑配套讲义 [固定章源码](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/statistical-ot.tex)，712 行，SHA-256 9e56b4bfefac83584f2178102e60fb8fc964ae8d03d1807738d2da6b1262bab7。
- [同期原 PDF](https://raw.githubusercontent.com/gpeyre/ot4ml/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/CourseOT-compact.pdf#page=47) 第 47–55 页；第 56 页是第十一章。PDF SHA-256 09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6。
- [版本来源](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/README.md)与 [MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)同提交核对，许可文件与项目前期存档一致。本册不是 ENS 正式归档出版物；没有据此扩大到其他资料。

| 原稿行 | 译校内容与范围 |
| --- | --- |
| 1–105 | 大数律、Stein 界、格点与连续 Edgeworth 主项。原稿两处引用为空，已注明依赖带所需余项的外部展开；本轮只独立核对后续平均、系数和端点。 |
| 106–292 | 一般 p 的二进分割；两样本常数须含支撑尺度；极小极大下界针对分布估计而非任何标量估计；平滑用符号测度的 KR 范数。 |
| 293–479 | [Mena–Niles-Weed](https://arxiv.org/abs/1905.11882) 的单位温度界及半平方代价缩放；不等样本、去偏自项分边际处理；聚合重合靶源点与切片误差；[Pooladian–Niles-Weed](https://arxiv.org/abs/2109.12004) 的总体平方风险。 |
| 480–560 | 偏差与方差的拆分、有限支撑 CLT 与一致可积性；覆盖率的并合界只证明充分性；二点例补点距与绝对值。 |
| 561–712 | 特征界的有界性、正半定和逐项正不同；核近似误差到值及计划的不同常数；[Nyström–Sinkhorn](https://arxiv.org/abs/1812.05189) 依赖自适应秩、认证及舍入；完全正核与无穷二阶矩的区别。 |

附编者详解三道。伴随脚本实际核查 242 组精确二项 CDF、500 组二点成本、39 组目标误差转移、121 组重复坐标聚合、441 组高斯矩指数恒等式，以及 168 组高精度温度换算。有限验算不代替证明或原研究定理。

## 实编与验收
- ElegantBook 4.7 / XeLaTeX 最终版连续两遍实编，重排后成稿 8 页；最终日志无警告、溢框、缺字或未解析引用。
- 渲染检查全部 8 页，核对 7 个目录跳转、7 个书签、固定底本和所引论文的链接目标。
- 最终 PDF SHA-256：59e46ec9b2d4215f733a62bad1f887e7f651ce2b84eded03dc7fb0951a8a9a31。
