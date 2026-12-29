# 第 111 轮 ·《点云的最优匹配》第一章译校

## 本轮新增

对照 Gabriel Peyré [紧凑教学版](https://www.gpeyre.com/ot4ml/compact/CourseOT-compact.pdf) 的第 2 页并完整译校第一章（原版 1 面）。固定底本为 [作者库 65faa673d3b2b2b276502f18bd7233d7e64e3454 的对应教学源码](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/compact/sections/matching.tex)。抓取同一提交中的 123 页编译版核对章页；正文保留定义 1.1 与命题 1.2、1.3。紧凑版是由同一仓库的生成工具制作并与源码一同分发的教学配套文档；核对这一章是作者自著内容、未另设权利声明或署名例外，按同提交的 [MIT 许可](https://github.com/gpeyre/ot4ml/blob/65faa673d3b2b2b276502f18bd7233d7e64e3454/LICENSE) 处理，中文稿附完整原许可。此核定只覆盖本章，不据此自动纳入整部课本、插图、幻灯片或外部改编题。

新加的校注处理源点重合、灰度并列、非严格凸与平面共线的区别；补证严格凸割线差及 Catalan 递推。另加两个编辑补证，分别处理稀疏允许边上的熵最优有效支撑、正则化极限与成本退化的次序，并附一个明确标注的解析例题。它们不来自未获核实的 11 道题，也不计入原稿新增译页。有限程序独立核验 1,847 项精确比较和 13 项高精度/双精度检查；一般证明见正文。

## 尚未纳入

- OT4ML 三套改编题共 11 道：[Julie Delon 距离与对偶](https://github.com/gpeyre/ot4ml/tree/65faa673d3b2b2b276502f18bd7233d7e64e3454/exercises/exo-distance-duality) 3 道、[Julie Delon 流匹配](https://github.com/gpeyre/ot4ml/tree/65faa673d3b2b2b276502f18bd7233d7e64e3454/exercises/exo-flow-matching) 5 道、[Kimia Nadjahi 切片最优传输](https://github.com/gpeyre/ot4ml/tree/65faa673d3b2b2b276502f18bd7233d7e64e3454/exercises/exo-sliced) 3 道。分册说明明确区分原题署名与 OT4ML 改编；仅能证实公开改编稿和根目录许可，未能独立证实原题译发授权。保持 41/52 题，不把本章计入配套题完成数。
- [Tokieda 八讲之一](https://evrp.ens.fr/expose.php?id=4318)是巴黎高师课程录像，不是已获授权的书面原稿。[平台说明](https://savoirs.ens.fr/conditions_utilisation.php)列有 CC BY-SA 4.0，但[录制目录的使用说明](https://savoirs.ens.fr/enregistrements.php)另列禁止修改、改编及商业使用。未取得可适用于单集或书面原稿的明确说明，不据此发布转写译文。
- [Numerical Tours](https://www.numerical-tours.com/about/)在数学系公开课程手册中列为实践资源；核对主仓分支 8e16397a819d0c73b220831ed739b701380f8e14，未确认候选笔记正文的逐份许可。工具子目录许可不自动覆盖整套文字、代码或插图。

基础仓库：bc4112200aaf0748d3b796f05cff07c82e11e232。以下为固定底本指纹：
    09e2d4f1d8e161407305f2277ae6a043234a9b8031cdd86384f2e7868ac50be6  source/compact.pdf
    b182ea53788210c3b677acb1c843e1143df216fff86d5c261499d7d84c22294e  source/compact-matching.tex

ElegantBook 4.7，XeLaTeX 实编 5 页。逐页渲染检查；核对四个书签和内部跳转、原稿页及固定源码链接。最终 PDF SHA-256：a5e38b08774452badec036014f8861a86a7e75f1647e9b1cf7856d96cddd4c06。
