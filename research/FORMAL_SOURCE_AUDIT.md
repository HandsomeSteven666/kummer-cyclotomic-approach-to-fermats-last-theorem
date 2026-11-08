# 2026 年固定指数形式化项目的使用边界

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

另核对三个项目的路线。可用于本地 Lean 引理接口的直接参考是 [leanprover-community/flt-regular 的作者论文](https://afm.episciences.org/16046)，涵盖库默尔引理和正则素数的两种情形。[ImperialCollegeLondon/FLT 蓝图](https://imperialcollegelondon.github.io/FLT/blueprint/sect0001.html) 走现代模性路线。[Anthropic 的公开仓库](https://github.com/anthropics/fermats-last-theorem) 自述完成现代证明的 Lean 核验，其 [FinalCheck.lean](https://github.com/anthropics/fermats-last-theorem/blob/main/FinalCheck.lean#L182-L193) 确实声明了最终定理的公理检查及 Mathlib 陈述适配。本轮只核对公开说明和该源码，没有运行其完整构建，也没有导入最终结论。
