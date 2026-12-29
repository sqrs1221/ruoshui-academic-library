# 第 121 轮 · 非平衡最优传输

- 发布底本：数学讲义仓库 main 79c2ef8d72736429c329c04f69f36b216de8febe。
- 底本：Gabriel Peyré 紧凑配套讲义，[固定版本章源码](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/generalized-wasserstein.tex#L1-L593) 第 1–593 行。全章源码 SHA-256 13c03a29bd22bba7604048c37ca811adc32bf375e23732f167499ed16213254b。
- [同期 PDF](https://raw.githubusercontent.com/gpeyre/ot4ml/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/CourseOT-compact.pdf#page=56) 第 56 页至第 61 页中第 11.2 节之前；SHA-256 09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6。11.2–11.6 未收入。
- 核对 [紧凑版来源说明](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/README.md) 和同提交 [MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE)，许可与项目存档逐字节一致。非巴黎高师数学系正式归档，未扩张许可范围。

| 原稿行 | 译校重点 |
| --- | --- |
| 1–227 | 等质量的是计划两边缘；KL 质量形状分离；小罚项通过缩放排除对角线外计划；反向公式保留奇异质量。强对偶和齐次闭包明确引用 LMS 的熵输运定理。 |
| 228–310 | 径向矩有限与零质量锥顶；锥计划逐对归一，不能用全局常数替换；普通中间边缘相同后才能拼接。 |
| 311–415 | 区分计划 KL 与边缘 KL；正参考及零权；一轮两分量分别有 ω 与 ω² 的上界；Thompson 度量需温度换算。 |
| 416–521 | 不把平方成本的高斯型 GHK 与标准截断余弦模型混同；验证正定协方差解、均值消元与对数行列式值。 |
| 522–593 | 用完整全变差、非负代价剪裁，以及含端点的 2λ 次梯度判据；注明等质量且固定全量时才还原平衡费用。 |

附三道编者详解。运行脚本核算 100 个非对易协方差配置、108 个单点驻点和阻尼缩放、64 个精确部分质量阈值情形，以及 16 个局部 Hellinger 例。有限验算不替代一般解析定理。

## 实编与验收
- ElegantBook 4.7 / XeLaTeX 连续两遍实编，成稿 7 页。最终日志无警告、溢框、缺字和未解析引用。
- 全部页面渲染检查；7 个目录跳转和书签逐一匹配，并核对固定章源码、原稿页和所引研究链接。
- 最终 PDF SHA-256：783b285d81cddc4b39edf4729397533db1c84213138b9598739c1ff1851422a0。
