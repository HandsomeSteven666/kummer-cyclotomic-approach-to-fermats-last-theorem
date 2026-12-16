# 2026 年固定指数形式化项目的使用边界

2026-12-04 核对了 Brasca 的另一份 GitHub 手稿。其主定理把奇素数的正则性与 \(B_2,\ldots,B_{p-3}\) 的分子均不被 \(p\) 整除等价起来。接上 flt-regular 就给出从全表无零项到费马定理的形式化接口。对有零项的第四、第五颗表外素数，本稿用的是另外的 Lehmer–Lehmer–Vandiver 判据。本次核查的是公开定理源码，未在本地重建该 Lean 工程。[Bernoulli 正则判据的 Lean 源码](https://github.com/riccardobrasca/KummerCriterion/blob/master/KummerCriterion/BernoulliFast/PrimesUpTo100.lean) · [正则素指数费马定理](https://github.com/leanprover-community/flt-regular)

2026-12-02 补核了两个 GitHub 工程的定理范围。Lean 社区的工程在主文件中以正则性为假设。另一个全指数工程的 README 明列 Frey、Serre、Ribet、Wiles 和 Taylor–Wiles 路线，归属文件将其正则素数分支追溯至前一个工程。本次核对依据仓库公开的定理说明及来源记录，未在本机编译这两个工程。当前手稿中一般非正则素数的范数原像仍需由圆分路线本身推出。[正则素数工程](https://github.com/leanprover-community/flt-regular) · [全指数工程的证明路线](https://github.com/anthropics/fermats-last-theorem/blob/main/README.md) · [各部分归属](https://github.com/anthropics/fermats-last-theorem/blob/main/ATTRIBUTION.md)

核对日期：2026-11-05。项目为 [isomorphic-ai/fermat](https://github.com/isomorphic-ai/fermat/tree/07b35d10984632caa14b1af26ec5dec2363ee920)，固定提交 07b35d10984632caa14b1af26ec5dec2363ee920，提交作者时间为 2026-07-25。通过 GitHub 连接器读取选定文件，保存完整返回正文；并非本机成功编译该外部项目的报告。

## 核对的事实

仓库 README 自述已完成 37、59、67、157、491、587、607、691、1051、1381 等固定指数，且强调没有覆盖全部素数。其对 587 的新证明与最终公理集合的陈述，目前在本项目中均只作为作者陈述记录，不当作本机复验结论。

[指数 37 的说明](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/docs/irregular-n37.md) 开头记录 2026-07-23 完成，末尾列出后来闭合的全局桥梁。中间保留了开发时曾待证明的接口。因此不能仅抓取旧注释，就认定最终组装仍保留该假设；也不能仅凭“完成”字样，就代替实际核对最终定理和依赖。

选定源文件包括一般判据、历史组装、单位引理、37 的高伯努利数及圆分单位证书。文件路径、Git blob SHA 和固定版本 URL 见 [来源清单](formal_source_manifest.json)。本地文件 SHA-256 见 [字节校验清单](formal_source_hashes.json)。没有调用其完整 FLT 结论。

## 对本项目最有用的结构区别

VandiverCriterion.lean 分别定义：

1. SemiprimaryUnitPowerConclusion：单位模 pO_K 同余于整数，即可开全局 p 次根。
2. KummerUnitPowerConclusion：单位模 λ^{2p} 同余于整数的 p 次幂，即可开全局 p 次根。

第 2 项假设更深、更严格，处理的单位更少。文件明确不从第 2 项推导第 1 项。伯努利立方条件配合历史单位理论服务于第 2 项，不能直接替代正则素数下降中的第 1 项。这是防止错误拼接不同下降法的关键。

历史组装改用实主生成元、深单位引理和理想支撑的严格下降。初始审读时本项目仅有 GLOBAL37_INPUTS.md 的两个输入；同日后续已独立展开反射及历史条件下降，并用局部对数矩阵补上 37 的深单位条件，汇总于 FERMAT37_RECONSTRUCTION.md。该证明链未导入外部费马主定理，也没有在本机重建外部项目。

## 下一阶段的可审查目标

反射、主化、特定单位深同余和下降量现已逐步记录。下一阶段研究任意不规则素数的统一输入及例外情形。固定指数的成功不能代替全称论证；也不把既有历史方法的重建称作本项目首创。

原始文献入口为 [Vandiver 1929，On Fermat's Last Theorem](https://doi.org/10.1090/S0002-9947-1929-1501503-0) 及 [1931 年 PNAS 摘要](https://doi.org/10.1073/pnas.17.12.661)。本轮没有声称已完整逐页核对两篇原文。

## 本机形式核验与外部项目的区别

research/lean/Global37Arithmetic.lean 是本项目新建的独立文件，仅 import Std，内容是有限矩阵、有限域条目及整数幂和。它已在本机 Lean 4.34.0 核验。外部项目的 Mathlib、历史下降和最终费马定理均未由这次运行核验。

同日后续新增九份历史源码，选定相关段落核对，完整返回正文保存；historical_source_manifest.json 与 historical_source_hashes.json 记录固定版本和 Git blob 匹配。新增本地 Unit37LogMatrix.lean 也只是有限矩阵恒等式核验，不是完整下降的 Lean 证明。

## 2026-11-08 复查与可移植内容

GitHub 连接器本次读取的 master 头仍是 [07b35d1](https://github.com/isomorphic-ai/fermat/commit/07b35d10984632caa14b1af26ec5dec2363ee920)。重新核对 [公开定理入口](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat.lean#L98-L142)（blob a267bd5bd1ab57da9fcc5b4fd607bd809825d9c4）。157 入口确实是定指数定理，调用仓库内部的两探针历史下降。与本地 FERMAT157_RECONSTRUCTION.md 的两探针比较应从剩余映射及秩证书做起，本次核对到入口声明，尚未逐项比对其内部探针。

本次另读 [CyclicDifferenceMatrix.lean](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat/Irregular/CyclicDifferenceMatrix.lean) 的定义与末尾逆矩阵论证（blob ebbe346b64bb4e68b9b430748af4946b48e25b57）。给定长度 n+1 的循环群及相关和 Σ_u f(u)g(u+d)=δ(d,0)，对非零索引取 D_f(i,j)=f(i+j)−f(i)，就有 D_f D_g=I。证明以零索引处差分消失把矩阵积扩展为全循环和，再化成两个相关和的差。这给圆分单位剩余矩阵一种可复查的逆证书表示，仍需逐项核定实际剩余向量及逆相关条件。它不提供各素数都有足够辅助探针的结论，也不提供本项目的全局杯积非零值。此次仍为读源码，无外部 Lean 重建。

另核对三个项目的路线。可用于本地 Lean 引理接口的直接参考是 [leanprover-community/flt-regular 的作者论文](https://afm.episciences.org/16046)，涵盖库默尔引理和正则素数的两种情形。[ImperialCollegeLondon/FLT 蓝图](https://imperialcollegelondon.github.io/FLT/blueprint/sect0001.html) 走现代模性路线。[Anthropic 的公开仓库](https://github.com/anthropics/fermats-last-theorem) 自述完成现代证明的 Lean 核验，其 [FinalCheck.lean](https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/FinalCheck.lean#L1-L8) 确实声明了最终定理的公理检查及 Mathlib 陈述适配。本轮只核对公开说明和该源码，没有运行其完整构建，也没有导入最终结论。

## 指数 1381 的历史下降及其通用入口

本轮逐项读取通用入口 \(\texttt{realPrincipalGeneratorElimination_of_plusClass}\) 的声明及证明开头。它以 \(p\ge5\)、本原根及 \(p\nmid h(K^+)\) 为输入。这项正类数条件实际传给了两个预备共轭等式的提取步骤；定理结论是实主生成元的消去命题。在指数 1381 的最终文件中，作者另行传入该指数的 Vandiver 引理 II 才得到第二情形，而合并第一情形时明确使用辅助素 \(38669\) 的两条幂剩余证书。因此通用入口不能省去指数特定的这些输入。本次核对源码接口，未在本机重编外部工程；两文件的 Git blob 分别为 d58d72db38d65ed4d1951958248d9b6b786dc9fc 和 7f878971716e98e28caddff85dc9086e665eb5ea。[逐素通用下降入口](https://github.com/isomorphic-ai/fermat/blob/master/Fermat/Irregular/VandiverHistoricalAssemblyPrime.lean) · [指数 1381 的两种情形与合并定理](https://github.com/isomorphic-ai/fermat/blob/master/Fermat/OneThousandThreeHundredEightyOne/VandiverHistoricalAssembly1381.lean)

<a id="global-source-review-dec8"></a>

## 12 月 8 日逐项核对的外部输入

| 来源和版本 | 能用于本项目的陈述 |
| --- | --- |
| Lean 社区，\(\texttt{flt-regular}\)，提交 \(\texttt{e66a0cf}\) | \(\texttt{flt_regular}\) 的输入为素数、正则性及 \(p\ne2\)，输出 \(\texttt{FermatLastTheoremFor p}\)。可用于正则奇素数两种情形。[定理源码第 21–26 行](https://github.com/leanprover-community/flt-regular/blob/e66a0cf8a2a9712c414788a98d1020fd8fa52d32/FltRegular/FltRegular.lean#L21-L26) · [作者论文](https://arxiv.org/abs/2410.01466) |
| \(\texttt{isomorphic-ai/fermat}\)，提交 \(\texttt{07b35d1}\) | 157 的入口给定指数 157；1381 所用的一般实生成元消去定理需要 \(\texttt{PlusClassNondivisibility K p}\)。1381 的第二情形另传入该指数的 Vandiver 引理 II，第一情形调用 38669 上两项剩余证书。可复用的是带前提的引理及证书结构。[固定指数入口](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat.lean#L98-L102) · [一般定理第 56–60 行](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat/Irregular/VandiverHistoricalAssemblyPrime.lean#L56-L60) · [1381 的组装](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat/OneThousandThreeHundredEightyOne/VandiverHistoricalAssembly1381.lean#L74-L103) |
| Anthropic，提交 \(\texttt{6e837e7}\) | \(\texttt{FinalCheck.lean}\) 的第 4 行检查最终定理的公理，第 6–8 行给出所有自然数指数 \(n\ge3\) 的声明和 Mathlib 版本。固定文件共 8 行，已更正本稿的旧行号。项目说明列明 Frey 曲线、降层及模性的依赖。[最终声明与公理检查](https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/FinalCheck.lean#L1-L8) · [证明链](https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/PROOF-PATH.md) |

前三项的定理、版本与原始 Git blob 均已逐项比对，本轮取证为源码核对。Alpöge 公开的 \(\texttt{statements_only.tar.gz}\) 的 SHA-256 为 \(\texttt{8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796}\)。包中 41 份 Lean 文件均含 \(\texttt{sorry}\)；有理 \(abc\) 文件第 40 行给出常数，第 49 行以该占位符结束。即便取其陈述，具体常数也未接上项目的有限区间。[作者原包](https://alpo.ge/statements_only.tar.gz) · [常数的代入](INDEPENDENT_PROOF_GAP_AUDIT.md#all-exponent-height-window)

OpenAI 公布的十项结果涉及组合、复杂性、群论等问题。Google DeepMind 参与的 Feng 预印本计算 shtuka 模空间算术 Hirzebruch 比例公式中的特征权。核读到的定理各有自己的对象，未给出圆分数域中实际费马点的首分母消失或一般后继开根。与目标直接相符的 Bartolomé–Mihăilescu v4 声称从圆分商方程推出 FLT，其引理 5 在同一素理想上仍需证明乘积整除所要求的赋值。专题已给出精确分母公式。[OpenAI 发布的结果](https://openai.com/index/ten-advances-in-mathematics/) · [Feng 预印本](https://arxiv.org/abs/2601.23245) · [候选预印本 v4](https://arxiv.org/html/2108.08572v4) · [引理 5 的逐素复核](CANDIDATE_AUDIT.md)

<a id="cross-layer-sources"></a>

**2026-12-09，原圆分值的跨层界。** Corvaja–Zannier 命题 2 对固定 \(S\) 的乘法独立 \(S\)-单位对给出对数公因子上界，实际坐标比在 \(R_i\) 上的赋值验证了独立性，得到 (H66)。Gras–Quême 定理 5.1 的辅助素要求 \(q\not\equiv1\bmod p\) 及射线理想条件，而这里新增素有 \(\ell\equiv1\bmod p^b\)。Sahoo 定理 1.1 针对固定全实圆分层的渐近费马指数；这里固定费马指数、改变层数并指定素因子来自哪一个整数。上文已核过的 Anthropic 固定提交以模性与降层处理一般素指数。这些定理各自的量词和假设均已对照。[公因子上界原文](https://arxiv.org/pdf/math/0311030#page=7) · [Gras–Quême 定理 5.1](https://www.numdam.org/item/10.5802/pmb.a-146.pdf#page=29) · [Sahoo 定理 1.1](https://arxiv.org/html/2605.20860v1#S1.Thmtheorem1) · [Anthropic 固定提交的证明路径](https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/PROOF-PATH.md)
