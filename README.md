# Fermat’s Last Theorem via Kummer’s Cyclotomic Approach

## 19 December 2026: English preprint

**Three conjugate cyclotomic factors and Fermat's Last Theorem** · Xiuzhi Yang

[PDF](preprints/2026-12-19/Yang-Cyclotomic-Factors.pdf) · [LaTeX source](preprints/2026-12-19/Yang-Cyclotomic-Factors.tex) · [Supporting materials](preprints/2026-12-19/Yang-Cyclotomic-Factors-support.zip)

This manuscript presents an all-exponent candidate proof for integer solutions by combining cyclotomic ideal factorization with an external spectral inequality. The package includes computational checks and an internal review, not an external referee report. GPT-6.3 Astra was used to assist with the derivations. This manuscript has not been formally verified or peer reviewed.

## Earlier working manuscript

**Xiuzhi Yang · Working manuscript, 13 December 2026 · AI-assisted, not peer-reviewed**

This project investigates how far Kummer’s cyclotomic route can be carried without invoking the known proof of Fermat’s Last Theorem. The [Chinese manuscript](KUMMER_PROOF_WORKING.md) is the source text. This edition is partial, not a complete proof by that route.

| Manuscript result | Scope and dependencies |
| --- | --- |
| [Independent rank-two argument](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) | Both cases for primitive nonzero integer solutions at primes \(p\ge37\) with ordinary class-group \(p\)-rank at most two. Neither Vandiver nor GRH is assumed. Uses Eichler’s bound and results of Wake–Wang-Erickson and Fukaya–Kato. |
| [Total rank at most thirteen](KUMMER_PROOF_WORKING.md#side-rank-at-least-seven) | Both cases for integer solutions. The large-prime second-case argument uses the [Dedekind zeta critical-line result](research/LITERATURE_REVIEW.md#dedekind-erh-source-20261213), not Vandiver. A hypothetical second-case solution forces both class-group \(p\)-ranks to be at least seven. Small exponents use separate finite coverage. |
| [Finite exponent range](research/FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) | Integer exponents up to \(2^{31}\), using Hart–Harvey–Ong data and finite certificates. |
| [Finite cyclotomic-field windows](research/FERMAT_INKERI_SEPARATE_PRIME_WITNESSES_AND_CYCLOTOMIC_FIELDS.md) | Separate results over \(\mathbf Q(\zeta_p)\) for \(5\le p<10000\) and \(2^{31}<p<2147483867\). The rank-thirteen result does not assert this field-wide conclusion. |

[Proof files and checkers](MANUSCRIPT_INDEX.md) · [Remaining gaps](OPEN_PROBLEMS.md). The external zero theorem is distinct from the descent proved in the manuscript. No end-to-end formal verification of the manuscript is claimed.

## 中文

本项目研究能否不调用费马大定理的既有全称证明，沿库默尔圆分域路线覆盖所有指数。**这是一份阶段性证明稿，一般非正则指数的两个情形仍各有缺口。**

- [中文主稿（2026 年 12 月 13 日版）](KUMMER_PROOF_WORKING.md) · [证明和复核入口](MANUSCRIPT_INDEX.md) · [尚未解决的问题](OPEN_PROBLEMS.md)
- 总 \(p\)-秩至多二有独立论证，不使用 Vandiver 或 GRH；总秩至多十三的较新结论不假设 Vandiver，但大素数第二情形使用 Dedekind ζ 函数的零点结论。两条低秩结论都针对整数解。
- 圆分域上的两个有限窗口是单独结论，不能与整数低秩定理互换。

本稿使用了 AI 辅助，尚未经过同行评议。
