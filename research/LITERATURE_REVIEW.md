# 相关成果与使用边界

<a id="dedekind-erh-source-20261213"></a>

## 2026 年 12 月 13 日 · 任意数域的零点定理和小素数

[OpenAI 第 384 组的范围](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/384.md)包括全体数域的 Dedekind 函数。[待比对的声明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/ExtendedRiemannHypothesis.lean#L90-L111)量化到每个数域以及每个在一以外全纯、在实部大于一处等于 Dedekind 级数的函数。该声明文件中的占位符是比对用的。[主定理源码](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ExtendedRiemannHypothesis/Main.lean#L14-L22)构造去极点后的整函数并给开临界带零点的实部，[与声明的衔接](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ExtendedRiemannHypothesis/FormalConjectures.lean)由解析延拓的唯一性得到全称版本。文件对象分别为 `0b5f25aea7dcdb6d6c84d5cec89698d67df3bf2e`、`647e16bc70d89ee5466093b564b7050b7d869db9`、`f6bed7af5853dd363e17084382ad94a6ee6f7b09`。

[MIT 的独立检查](https://math.mit.edu/~drew/erh/)记录该提交全部项目通过，列出了独立内核重放及声明比较。本文没有在本地重编译外部代码。[Alpöge 与 Claude 工作的另一次复核](https://mrubinst.github.io/grh-lean-verification/)涉及有理数域和 Dirichlet 特征，单独不足以供给任意数域的输入。本文只引用上述数域零点结论，按 [对数权估计 (D1)–(D5)](SECOND_CASE_POSITIVE_AND_NEGATIVE_RESIDUE_PRIMES_IN_THE_TWO_CLASS_GROUPS.md#logarithmic-detector-at-both-signs) 另证所需常数。旧的同时检测 \(2\) 的定理还用 [Grenié–Molteni 定理 1.1](https://arxiv.org/pdf/1312.4465#page=2)。对于第一、第二情形需要的其他条件，例如 Vandiver、实塔稳定和非交换扩张中的指定 Frobenius，不能从数域零点定理直接推出。

<a id="effective-abc-source-20261213"></a>

## 2026 年 12 月 13 日 · 有效 \(abc\) 的声明、复核和使用范围

[OpenAI 数学仓库的发布记录](https://github.com/openai/math/blob/main/history.md)列出 12 月 12 日的工作。对照了 [\(abc\) 英文稿定理 A](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L124-L155)、[配套 Vojta 手稿附录 A](https://github.com/openai/math/blob/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L7887-L8227)与[有效定理的形式声明](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/EffectiveABC.lean#L15-L57)。英文稿给六层塔界。形式声明以 \(\log c\) 为高度，在 \(0<\eta<1/2\) 下给三次迭代的显式门槛。两种常数不混用。

[Andrew Sutherland 在 MIT 公布的复核表](https://math.mit.edu/~drew/abc/)对应提交 `0a7d702ba75db81ba09de7600adeefcd637588c1`。其中经典、有效及高维三项通过了表中全部检查，四项例外集声明有两项比较检查失败。本文只用有效三元组定理。检查对象是仓库所列声明和对应证明。本文比对了声明、[证明入口](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Main.lean)和[有理归约](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/Rational/Deduction.lean)，未在本地重编译外部依赖。单点构造给的进一步改进属于[本稿的参数代入 (H168)–(H172)](INDEPENDENT_PROOF_GAP_AUDIT.md#a-finite-height-range-from-effective-abc)。这些算术输入把两种情形都限制到显式有限范围，仍须处理该范围内的整数点。

**高次幂的进一步应用。** [两层显式计算 (H173)–(H189)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#two-slot-pade-and-simple-zeros) 直接使用[已公开的单目标定理](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/ABC/Effective/OneTarget.lean)及其接口，长度参数取允许的最小值。本节新多项式和上界为本稿的数学推导，外部检查只覆盖所引 Lean 成果。

<a id="scope-of-cyclotomic-sources-20261212"></a>

## 2026 年 12 月 12 日 · 全指数路线的来源核对

本次检索兼查 arXiv、机构手稿、GitHub、HAL 与 Zenodo。下表只记录读到的版本及可用范围。没有将下列全称主张当作 (H157)–(H167) 的前提，也没有声称重编译了外部 Lean 项目。

| 核对对象 | 对本问题有影响的检查 |
| --- | --- |
| [Bartolomé–Mihăilescu，v4](https://arxiv.org/html/2108.08572v4) | 该稿直接声称圆分证明。对引理 5 的 \(\beta(t)-z^k=D\chi\)，在某个 \(n_g>k\) 的支撑上有 \(v_{\mathfrak P}(\chi)=k v_{\mathfrak P}(z)<v_{\mathfrak P}(\beta(t))\)。[分母的逐素计算](CANDIDATE_AUDIT.md)排除了所用整除步。由此不能引用主结论。 |
| [Mihăilescu–Rassias](https://arxiv.org/abs/2108.08580) | 假想第二情形点的高度下界可作比较，要推出矛盾仍需独立上界。 |
| [GitHub 的 Vandiver 路线](https://github.com/batchatco/flt-vandiver/blob/master/FltVandiver/Statement.lean) | 文件对象 `2053ba09d825b452eb1d239f520b5ce2dca19f1d`。按 `fermatLastTheorem_of_vandiver_caseI` 的实际签名，对每个素数 \(p>3\) 须有 `SmallWitnessCert p`，即同一辅助对 \((\ell,t)\) 通过所有偶指标的证书且 \(\ell<p^2-p\)。这蕴含 Vandiver，文件没有给出逆推。另需对所有奇素数成立的 `CaseIHolds`。个别素数的证书不足以供给这两个全称输入。 |
| [Anthropic 的说明](https://www.anthropic.com/research/formalizing-fermats-last-theorem)及[证明路径](https://github.com/anthropics/fermats-last-theorem/blob/main/PROOF-PATH.md) | 路径文件 `5a5d69b8f946ddc7587e300632cf924d6bf3373c` 明列 Frey、Serre、Ribet、Wiles 与 Taylor–Wiles。按本项目路线不引用。另查 [Alpöge 文件的逐项记录](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/)，12 月 7 日的 41 个声明所附文本无证明。[已算出的常数窗口](INDEPENDENT_PROOF_GAP_AUDIT.md#all-exponent-height-window)仍为条件推论。 |
| [OpenAI 的手稿目录](https://github.com/openai/math/blob/main/overview.tex)及[版本说明](https://github.com/openai/math/blob/main/README.md) | 目录对象 `e3f2115a64fdd3c497ebf53717772b4d739239fd` 的第 020 项给出多项式值的无幂密度。即便按摘要接受该结论，正密度仍容许特殊参数上的单个完全幂。第 019 项的 \(p\) 进截面与局部有理点的对应也不排除本题的局部点。 |
| Google DeepMind 的[形式证明搜索](https://arxiv.org/html/2605.22763v1)、[AlphaEvolve 手稿摘要](https://arxiv.org/abs/2511.02864)和[Deep Think 研究说明](https://deepmind.google/blog/accelerating-mathematical-and-scientific-discovery-with-gemini-deep-think/) | 可用于比较搜索、检验与证明的分工。本次所核材料没有给出可直接用于费马整数点的全支撑关系。 |

## 此前核对

第二情形三条原两两和的素因子计数使用 Mihăilescu–Rassias 定理 1：对 \(p\ge257\)，假想点高满足 \(H\ge p^{(5/2)^{p-1}}\)。该下界通过圆分域、Stickelberger 理想与局部近似得到，论文把有效 \(abc\) 作为其结果的应用背景。此处只用高度定理。处理 \(p<10000\) 可直接引用 Buhler 等在四百万以下的经典有限验证。GitHub 的历史路线列有正则指数和若干非正则指数的具体 Lean 入口，另一份全定理形式证明的依赖说明则明确使用 Frey 曲线、模性和降层。本轮核对了这两种源码说明；新计数由手稿中的不等式及其明确的外部输入推出。[高度定理原文](https://arxiv.org/pdf/2108.08580#page=2) · [有限验证](https://doi.org/10.2307/2152942) · [历史路线的指数目录](https://github.com/isomorphic-ai/fermat#exponent-specific-proofs) · [模性路线的证明依赖](https://github.com/anthropics/fermats-last-theorem/blob/main/PROOF-PATH.md)

2026-12-03。已核对 Wake–Wang-Erickson 推论 5.1.2 的两条独立假设 \(X_\vartheta=0\) 与 \(X_\chi(1)\) 为循环模，其中 \(\vartheta=\omega\chi\)。两者保证从模符号到圆分 Iwasawa 模的整系数映射满射。Fukaya–Kato §0.12 把它在第一层的像明确写成 \(1-\zeta_p^u\) 与 \(1-\zeta_p^v\) 的杯积。合并底层控制与反射，已将此结果用于全部普通类秩二素数。这是本项目在库默尔推导外引用的模曲线与 Hecke 代数输入。[Wake–Wang-Erickson，§2.1、推论 5.1.2](https://arxiv.org/pdf/1510.01661#page=11) · [Fukaya–Kato，§0.12](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=4) · [本项目的特征核对与反证](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

同轮参照了 GitHub 上正则素数的 Lean 手稿，以及采用 Vandiver 下降的固定指数实现。前者可核对经典正则情形的范围，后者列出已完成的指数和具体入口。本文的第七层可除性与秩二杯积推导另列于数学手稿，未作 Lean 机核。[正则素数的形式证明](https://github.com/leanprover-community/flt-regular) · [若干非正则固定指数的形式证明](https://github.com/isomorphic-ai/fermat) · [本轮几何证明](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md)

检索日期：2026-11-04。只以原始论文或作者项目说明为证据。下表是本轮重点阅读材料，不声称穷尽文献。

2026-11-05 补充：核对 [Sharifi 圆分域讲义第 4.5 节](https://math.ucla.edu/~sharifi/notes/iwasawa-ch04.html) 中的 Stickelberger 消去定理，作为局部奇次系数判据的基础。另检索到 [Thaine 1985](https://doi.org/10.1016/0022-314X(85)90033-2) 的 Kummer–Mirimanoff 多项式同余研究，用于确认方法属于经典路线；未引用其费马判据作黑箱。自主推导见 FIRST_CASE_LOCAL_LOG.md。

同日继续研究：POLYLOG_BRIDGE.md 把部分正则性的类群消失结论转成相应低权重有限多对数的共同零点条件。它保留了指标范围和密度一的限制，没有从“条件更多”跳到“系统无解”。另核对了 [Eichler 1965 的原始出版记录](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/11/1/95824/eine-bemerkung-zur-fermatschen-vermutung)，全文尚未审读，因此未把搜索摘要中的判据阈值作为已证输入。

进一步核对 [Mattarei–Tauraso, 1012.1308v6](https://arxiv.org/html/1012.1308v6) 第 2–3 节的有限多对数函数方程；POLYLOG_FUNCTIONAL_REDUCTION.md 对所用平方恒等式给出完整直接证明。该工作于 2013 年发表于 Journal of Number Theory，不因 HTML 内部显示 2026 年日期而算作新成果。

## 2025 年 Chabauty–Kim 成果的适用范围

[Martin Lüdtke，Refined Chabauty–Kim computations，2025-01-11](https://link.springer.com/article/10.1007/s40993-024-00597-4) 对固定 S={2,3}，在深度 4 验证辅助素数 5≤ℓ<10000 的相应 Kim 猜想实例，并给出二阶、四阶 Coleman 函数约束。

将假想费马解映到三穿孔直线，可取 r=−(x/y)^p，此时 1−r=(z/y)^p，两者都是 S-单位，S 为 xyz 的素因子集合。这个 S 随假想解而变，没有事先固定为 {2,3}。因此该论文对固定 S 的结果尚不能直接覆盖一般费马解；其中的辅助素数 ℓ 也不是费马指数 p。

该方法提供值得研究的额外全局约束，但不能把 Coleman 的 p 进多对数与本项目的有限多对数，仅凭相同下标就认作同一函数。如何在可变 S 下获得足够的统一约束，仍须另证。此处没有用该论文或 Kim 猜想替代完整 FLT 的缺口。

| 材料 | 已核对的范围 | 本项目的用途与限制 |
|---|---|---|
| [Bartolomé–Mihăilescu, 2108.08572v4](https://arxiv.org/abs/2108.08572) | 登记为 2025 年修订、在审；声称圆分方法覆盖全部费马指数 | 研究具体算子和局部方法；不把完整结论当黑箱。关键步骤审查见 CANDIDATE_AUDIT.md |
| [Chen 等, 2602.05090v1](https://arxiv.org/abs/2602.05090) | 2026 年；密度一素数集合的部分正则性，范围约 sqrt(p)/(log p)^α，α>1/2 | 可指导低指标特征分量研究；不覆盖全部素数、全部分量，不能直接填补全称证明缺口 |
| [Best 等, 2410.01466v3](https://arxiv.org/abs/2410.01466) | 2024 年提交，2025 年修订；正则素数情形及库默尔单位引理的 Lean 形式化 | 可核对单位下降的依赖。作者采用 Hilbert 90–94；本项目尚未在本机重建其形式证明，不能声称已独立机检 |

## 依赖纪律

2026-11-05 进一步审读 [isomorphic-ai/fermat 的固定提交](https://github.com/isomorphic-ai/fermat/tree/07b35d10984632caa14b1af26ec5dec2363ee920)（作者时间 2026-07-25）。仓库自述完成一组固定不规则指数，未声称覆盖所有素数；本项目未本机重建其完整形式证明。所读源码区分历史深单位条件与现代宽单位条件，指向可独立重建的历史第二情形下降。范围和固定源码记录见 FORMAL_SOURCE_AUDIT.md。

2026-11-08 重核该仓库的默认分支、固定指数入口及循环差分逆矩阵源码，版本和可借用条件见 FORMAL_SOURCE_AUDIT.md。同步核对正则素数项目与 Imperial、Anthropic 两项现代路线形式化的范围。新有限域杯积行证明独立推导，未从这些仓库引入定理。

2026-11-08 复查 [McCallum–Sharifi 作者稿](https://math.ucla.edu/~sharifi/pairing.pdf) 引言对 Theorem 5.1 的限制。线性关系给出的标量自由度不能作为实际全局非零证明。另定位 [Buhler 的不规则指标数据入口](https://people.reed.edu/~jpb/bernoulli/)，本轮 p≤3000 的浅谱数据直接由精确 Bernoulli 分子计算，没有使用该数据集作输入。逐测试行消元及循环系数论证未引入新的外部数论定理。

2026-11-08 对纯三角形的奇二项式系数问题检索未取得匹配的主文。PURE_TRIANGLE_CUP_INCIDENCE.md 从此前明确的全局杯积关系独立推导，仅用交替形式、缩放与有限域系数比较。

2026-11-08 复检圆分杯积非零研究，定位到 Sharifi 的 2026 JEMS 卷论文与 Qi 的 2025 报告摘要。本轮结构定理未引入新外部结果，也未据检索材料断言实际深方向的非零边。

2026-11-08 从作者页面读取 [Through the lens of the Eisenstein ideal](https://www.math.ucla.edu/~sharifi/publ/program.pdf) 的摘要、引言和定理 1。该文回顾模符号映射的 Eisenstein 性及相关构造，并保留互逆猜想。本项目未用它证明任何指定深层杯积边非零，也未把它当作独立圆分下降的完成证据。

2026-11-08 核对 [Eberl–Lammich，ITP 2025](https://doi.org/10.4230/LIPIcs.ITP.2025.35) 的定理 4–6 与 Isabelle 实现范围。该论文形式化的 Bernoulli 计算与同余不包含本项目的模 p² 深度扫描和有限费马组装。另对照 [Kellner 的高阶不规则对论文](https://arxiv.org/abs/math/0409223) 记载的 Yamaguchi p<5500 有限检查。本轮报告只主张独立复算和自身的有限证明链。

本项目从显式剩余特征重新构造 37 的实圆分单位矩阵，并独立检查高次幂和，没有调用该仓库的完整费马定理。类数推导明确引用 [Gyujin Oh 讲义，定理 20.16](https://www.math.columbia.edu/~gyujinoh/Spring2024/ANT.pdf) 的素导体圆分单位指数公式；这个基础公式的解析证明尚未在项目内重建。局部 Lean 算术证书的成功不能计作外部项目或整条证明链已复验。

本轮另核对 [Georges Gras，Analysis of the classical cyclotomic approach to Fermat's last Theorem，2010](https://numdam.org/item/10.5802/pmb.a-128.pdf) 的摘要、引言和出版记录（arXiv:1103.4458 于 2011 年登记）。该文讨论圆分单位、局部 p 次幂及整体根式，强调局部约束并不自动闭合全局问题；本项目没有借用其任何完整 FLT 结论。UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md 给出一个重新计算的具体单位和局部引理证明，属于对经典障碍的显式重建，不声称原创。不能依据网页抓取时间把这篇 2010 年论文列为 2026 年新结果。

同日继续保存并核对固定 2026 项目的九份历史下降源码，记录为 historical_source_manifest.json。借其模块定位明确反射和准备环节后，REAL_REFLECTION_PRINCIPALIZATION.md 与 HISTORICAL_DESCENT_CONDITIONAL.md 给出独立可读的数学推导。37 的深单位条件另用本项目双算法局部对数矩阵证明，不调用仓库的完整费马主定理或历史伯努利判据；具体范围及基础仍列于 FERMAT37_RECONSTRUCTION.md。

## 2026 年调节子及反圆分主化成果的进一步定位

[Huang–Kazi–Marannino，New perspectives on p-adic regulator formulae，2601.05406v2](https://arxiv.org/html/2601.05406v2) 于 2026-01-08 提交、2026-06-16 修订。已读摘要与引言主结果定位：对象是模曲线上的对角类和三重积 p 进 L 函数，通过拉回解释相关调节子公式。这里的对象并非本项目实圆分单位的积分对数格。因而从已读陈述不能推出所有圆分素数的最大 Smith 深度≤1；这种应用还需要另证具体桥梁。HTML 内部的 2026-08-24 日期不替代 arXiv 修订记录。

[Gras，Initial layer of the anti-cyclotomic Z_3-extension …，2412.08214v5](https://arxiv.org/abs/2412.08214) 于 2025-09-08 修订，出版记录为 Journal of Number Theory 280 (2026), 634–701。已核对摘要及书目：研究虚二次域反圆分扩张的首层与部分主化，并给出 p=3 的具体刻画及计算程序。它可作为主化现象的研究线索，但不能直接替代任意 Q(ζ_p)⁺ 的类数非整除条件；没有依据标题中的“主化”就把固定对象的结果提升成全称结论。本轮未完整核对其全部定理证明。

本项目进一步给出的 UNIT_LOG_SATURATION_CRITERION.md 是积分线性代数与局部单位的直接推导：它区分调节子的非零性、总行列式赋值与最大初等因子，不因文献中出现同名“调节子”便认定统一缺口已经解决。

同日实际读到 [Gras 2010 原论文第 2.1–2.2 节](https://www.numdam.org/article/PMB_2010____85_0.pdf)：引理 2.1、定理 2.2 和注 2.3 区分一般局部数与伪单位的局部开根，并记录第二情形 p² 整除变量的必要条件。LOCAL_POWER_FILTRATION.md 对全局实单位的多层版本及下降保持给出直接推导，p²∣z 另用整数因子分解证明，没有借用任何完整 FLT 结论。此次只读取分页片段，不声称全文已审计，也不把 2010 年结果列作新成果。

同日进一步实际阅读该文第 3.2 节附近的分页片段（正文字符 56000–70000，含印刷页 108 的 Eichler 型论证及定理 3.14）。另核实 [Eichler 1965 出版页](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/11/1/95824/eine-bemerkung-zur-fermatschen-vermutung)，DOI 10.4064/aa-11-1-129-131；其下载端点返回 403，未冒称已读原文。FIRST_CASE_ORBIT_RANK.md 保留单位根相位，独立逐步证明明确整数阈值下的类独立性，不依赖 OCR 中根号或取整的排版解释，也不主张这个经典型结果的新颖性。

再次核对 [2602.05090 的版本页](https://arxiv.org/abs/2602.05090)：所见仍为 2026-02-04 的 v1，结论为密度一的低指标部分正则性。本文将其提供的消失分量数与新重建的轨道秩下界作明确比较，未获得矛盾；FINITE_POLYLOG_FOURIER.md 也说明低权前缀与完整权重系统之间尚缺论证。没有将这两项经典推导包装为 2026 年新成果。

继续实际核对 [NIST DLMF 24.10.7](https://dlmf.nist.gov/24.10.E7) 的 Voronoi 同余及适用条件，网页所见版本 1.2.8、发布日 2026-09-15。这个日期是手册版本日期，不是该经典公式的发现日期。SPECTRAL_POSITION_OBSTRUCTION.md 针对所需的小 Bernoulli 指标给出模 p² 剩余置换的直接证明，并由此算出整族 Stickelberger 消去元的特征值，没有把网页公式或任何完整 FLT 当黑箱。

本轮的射影稳定子、一般特征矩阵条件及连续允许谱模型均给出独立推导，尚未开展足以确立原创性的文献排查，故不声称新定理或完整证明。对再次核对的 2026 部分正则性前缀，本文证明其连续剩余允许谱在数量足够时自动通过上述秩条件；这个结论限于本文明确使用的信息集合，并非否定该论文的其他潜在应用。

本轮实际读取 [Gras 2010](https://www.numdam.org/article/PMB_2010____85_0.pdf) 字符 40000–53500 的片段，涵盖印刷页 100–106 附近，含引理 3.1、定理 3.5、3.7、3.9、推论 3.10 及注 3.11 的部分。它区分局部根式、类群特征与 Mirimanoff 反射型乘积，不能以片段阅读冒充全文审计。FIRST_CASE_LOCAL_GLOBAL_PAIRING.md 给出同参数的直接归一化与互反配对推导，不引用任何完整 FLT 结论。

另实际核对 [Milne《Class Field Theory》v4.03，2020-08-06](https://www.jmilne.org/math/CourseNotes/CFT.pdf) 的 III.4.4（印刷页 113–114）、VIII.5.8–5.10（印刷页 246–247）及相邻定义。局部 Hilbert 配对非退化性、与局部 Artin 映射的关系及全局符号乘积公式作为明确基础输入，本项目没有声称已从零重证整个类域论。网页抓取日期不改变讲义版本日期。

近期线索 [Ray–Sujatha，Massey products and the Iwasawa theory of fine Selmer groups，2508.17156v2](https://arxiv.org/abs/2508.17156) 于 2025-08-23 提交、2026-09-08 修订；arXiv 注释称已获 Canadian Journal of Mathematics 接收。已读摘要和版本记录：研究 fine Selmer 群 μ 不变量、剩余表示的高阶上同调运算及变形环性质。本轮未完整核对其定理证明，也未从这些陈述推导出本项目有限圆分单位格的深度界或全部费马参数的无解定理，因此不将它填入缺失的全称输入。

再次核对 [Mattarei–Tauraso，1012.1308v6](https://arxiv.org/abs/1012.1308) 的版本及期刊记录：2011-09-22 v6，J. Number Theory 133 (2013), 131–157。本轮 HTML 端点访问失败，随后实际读取 [固定 v6 PDF](https://arxiv.org/pdf/1012.1308v6) 字符 10000–26000 的片段（印刷页 4–9 附近），含式 (6)、(14)、(15)、第 3 节相关证明及第 4 节部分特殊值。没有以抓取时间误标为 2026 年新成果，亦没有声称审计其全部 24 页。

TRILOG_DEPENDENCY_AUDIT.md 没有将文献三阶恒等式直接当黑箱：从已证平方式求导，再用模 p² 倒数置换和三重卷积精确重建特征 p 常数修正项。其用途是揭示已有必要条件的依赖、削减重复方程并改写三阶特殊点证明，不包装为新的完整费马证明或已确认的原创结果。

本轮实际分页阅读 [Avitabile–Mattarei，Generalized finite polylogarithms](https://doi.org/10.1017/S0017089520000026) 的 PDF 字符 0–27000 中所显示的片段，包含第 3.1 节式 (8) 及相关说明；上线日期 2020-02-19，卷期 Glasgow Math. J. 63 (2021), 66–80。所读范围未覆盖其全部证明。本文区分短截断同余和二、三阶精确函数恒等式；不能将文中的研究现状说明当作所有四阶关系都不存在的定理。本项目另给显式非零模糊项证明自己所研究的对称补齐确实不唯一。

核对 [Besser，Finite and p-adic polylogarithms](https://arxiv.org/abs/math/0006051) 的摘要：所述微分及模 p 特化从权重 n 到 n−1，不能直接将解析 Li₄ 结果当成有限 L₄ 结果。本轮未完整审计其证明或实施新的解析—有限桥梁。

近期 [Charlton–Gangl–Radchenko，Explicit formulas for Grassmannian polylogarithms in weights 4 and 5](https://doi.org/10.1016/j.jnt.2025.08.011) 的主出版记录为 J. Number Theory 280 (2026), 537–582；作者机构记录列上线 2025-10-03、卷期 2026-03-01。出版商公开索引片段描述权重 4、5 的深度 2 约化及权重 4 的 Borel 类公式，权重 5 的进一步表达列为 Conjecture 16。直接打开出版页及机构页返回 403，故已读取范围仅为公开索引的主结果片段，并另核对 [1909.13869v2 的摘要和版本记录](https://arxiv.org/abs/1909.13869)（2022-08-02 修订）。未将旧预印本与 2026 最终版视为逐页相同，也未把猜想、解析权重或深度约化直接填入本项目有限四阶余项的消失条件。

后续辅助素理想研究核对 [Keith Conrad，Gauss and Jacobi sums on finite fields and Z/mZ](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf) 的开头定义 2.1、定理 2.2、2.4（第 1–3 页附近，2026-11-05 访问）。这是作者的标准理论讲义，未把搜索显示的日期当成发表日期或近期新发现；后续一般环部分未审计。FINITE_AUXILIARY_SPAN_CRITERION.md 自行给出特征和计数、严格辅助范数上界及与本项目局部单位矩阵的连接，不从讲义推断任何完整 FLT 结论。

本轮全球深度定位见 INTRINSIC_UNIT_DEPTH_AND_SOURCE_AUDIT.md：核对 [Gras 1701.06857v2](https://arxiv.org/html/1701.06857v2) 定义 2.1、定理 2.1 及相邻证明片段（2017-04-03 修订，IJNT 2018），对应 Kummer–Leopoldt 常数，而非对所有变化圆分域的统一深度界。另核对 [Sarkar–Shaikh 1904.09850v6](https://arxiv.org/html/1904.09850v6) 的开头勘误与局部定理 1.4 陈述（2026-07-31 修订，原刊 2024）。作者指出旧证明的费马同余使用错误，并说明另一证明保留局部像结论；本项目未审计整篇，未将局部满像用作全局单位格的饱和证明。两项来源均不填补当前全称缺口，版本、阅读范围另存有限证书。

高指标桥梁研究实际读取 [Rodrigues Jacinto–Williams，2309.15692v2](https://arxiv.org/html/2309.15692v2) 的 §3.4 Mahler 工具、§4.1–4.3 整测度构造、§5.3 插值及定理6.1附近片段（修订2024-12-19，Ess. Number Th. 4 (2025), 101–216）。BERNOULLI_DEPTH_BRIDGE.md 明确以 Mahler 展开为分析基础，重新推导所需限制算子、矩、对数原函数和任意精度同余；不引用其 Iwasawa 主猜想部分或完整费马结论。另检索到作者综述 A tale in two trilogies 的 Leopoldt 公式定位，但 PDF 后续读取超时，故未把该候选来源的证明当成已审计或纳入依赖。

进一步实际读取 [Kellner，The structure of Bernoulli numbers，math/0411498v1](https://arxiv.org/pdf/math/0411498) 的第2节定义及第5节、Remark5.3附近片段，版本2004-11-22；固定v1 PDF端点先失败，无版本后缀端点后成功。该来源明确区分普通提升与指定数字，提供本项目深层不整除问题的Morishima历史定位。另读作者网站的[单页说明](https://www.bernoulli.org/~bk/pdivbn.pdf)，其未给新的写作日期，故未把“无已知例子”或所列历史计算范围当成2026最新结论。作者主页书目列2007论文，本项目未把2004预印本与2007最终版逐页等同。SECOND_ORDER_LIFT_DIGIT.md 的仿射同余由本项目测度直接推导，未调用这些来源的完整费马判据。

有理素数分裂谱核对 [Milne ANT](https://www.jmilne.org/math/CourseNotes/ANT.pdf) v3.08（2020-07-19）的定理8.31、推论8.32陈述及相邻说明，PDF第149页附近；完整Chebotarev证明未在项目重建。RATIONAL_PRIME_SPLITTING_PROFILE.md 的半直积Frobenius幂与密度分子计数由本项目直接推导，密度解释明确以上述定理为基础。没有从某集合稀疏推断费马余因子不可能存在，也未把相对分裂等同于相对Q的完全分裂。

Furtwängler型余因子研究实际读取 [Quême 1304.6179v1](https://arxiv.org/pdf/1304.6179) Lemma2.1及证明（2013-04-23）；原文以三项和为0、p整除y记号，FURTWANGLER_COFACTOR_CONGRUENCES.md 已重排为本项目p|z并给纯整数推导。没有调用该文其余单位符号公式或全局主化结论，未声称整篇已审计，亦未将2013内容当成2026新发现。

1. 不使用费马大定理、现代完整模性证明或其他候选完整证明的主定理作为前提。
2. 文献中的局部定理可作为研究线索；纳入最终独立证明之前，须明确陈述、验证假设并给出证明或基础定理依赖。
3. “密度一”仍允许无限多个例外；有限范围验证仍不能代替对所有素数的证明。
4. 形式化正则情形不自动消除非正则素数下的理想类障碍。

直接 HTTP 抓取失败，记录在 source_snapshots.json；随后通过检索工具保存了五份网页正文提取文本，记录在 reader_snapshots.json。三份较长文本有截断标志，已逐项登记；Sharifi 页的阅读提取器还遗漏部分 MathJax 公式，须回到原网页及浏览工具读取。sources/ 内的 .reader.md 不是原始 HTML，也不能冒称完整原文字节快照。校验值另见 reader_snapshot_hashes.json。证明中的关键公式由独立推导或原网页读取核对，没有把提取器遗漏的公式默认为不存在。

2026-11-05的全阶差分研究重新核对[Chen等2602.05090v1](https://arxiv.org/abs/2602.05090v1)版本页与摘要，页面仅列2026-02-04的v1；其密度一及低指标范围不能扩大为所有字符或所有p。另核对[Luecke–Peterson 2506.07420v1](https://arxiv.org/abs/2506.07420v1)版本页与摘要，页面列2025-06-09的v1，研究Weierstrass椭圆函数迭代导数的p进Kummer同余；本轮未读全文，未将该结果纳入圆分单位深度论证。搜索页显示的近期抓取日期未用作论文版本日期。ALL_ORDER_LOW_INDEX_DEPTH.md的全部阶差分与低指标公式由既有测度直接推导，不依赖这两项摘要之外的结论，也不主张原创。

子域范围审计新读[Sahoo，2605.20860v2](https://arxiv.org/html/2605.20860v2)定义1.3、定理1.1/1.4/2.1及第3节开头，修订2026-05-31；正文另外列August 24日期，未将两者混同。其固定域渐近阈值及单位方程假设不能直接用于本项目变化圆分域，具体次数与gcd障碍见SUBFIELD_CONSTRAINT_SCOPE_AUDIT.md。未将其主定理纳入独立库默尔证明。另检索到Evans 2607.27774，原始abs/HTML端点均读取失败，只保留候选定位，不引用未读定理。

替代主化检索实际读取[Stolin，2001.09702v4](https://arxiv.org/html/2001.09702v4)版本页及定理2.6证明片段，版本修订2020-06-15。该处声称指定深单位群的H¹消失；WILD_CYCLOTOMIC_COHOMOLOGY_AUDIT.md以第一层野分歧圆分扩张的整基给出明确非零类，并核验较浅Hilbert90解。因此未从该证明导入一般(P+)；没有声称Vandiver猜想为假，也没有审计整篇的全部命题。摘要提及的第一情形也不作为项目内已证蕴含，仍须独立重建。

后续GLOBAL_UNIT_DEEP_COCYCLE.md把同一深群障碍实现为导体p²的真实全局实圆分单位u=(ση/η)^p，给出完整非零上同调坐标；所读片段中全局群K_m^×与深局部群交集的H¹消失也由该特定类排除。该结论由本项目独立整基和对数计算提供，不依赖其他对预印本的评价。u在全局模p单位类中仍为零，未作为费马W₂反例或Vandiver反例。

高层指数补足对照[Sharifi第1章](https://math.ucla.edu/~sharifi/notes/iwasawa-ch01.html)推论1.3.12、引理1.3.13的作者站点提取，并核对[Cramer–Ducas–Peikert–Regev稿](https://web.eecs.umich.edu/~cpeikert/pubs/logunit.pdf)§2.4引理2.7、定理2.8的素数幂指数公式陈述；后者首页日期2016-02-25。部分定位读取超时，未声称整篇或附录证明已审计。ONE_PRIME_CLASS_PROPAGATION.md重新写出所需p次全分歧情形的类域证明，指数公式仍是明确外部基础，不导入该密码学论文的算法结论或未知类数假设。

范数核重建核对[Milne《Class Field Theory》原作者PDF](https://www.jmilne.org/math/CourseNotes/CFT.pdf)，首页4.03版、2020-08-06；实际读取II命题1.22、推论1.23及邻近证明（PDF第75页，印刷页67），含自同构独立性与循环范数核描述。NORM_KERNEL_AND_SHALLOW_EXACT_SEQUENCE.md独立给出所需求和证明，再结合本项目深度计算与真实圆分单位取得范数核像，未导入全文的局部或全局类域论主定理。检索定位的III§1单位上同调消失以不分歧为前提，不套用至本项目野分歧深群；抓取时间不作为新研究日期。

加深映射研究新读[Sarkar 2601.18187v1](https://arxiv.org/html/2601.18187v1)，版本页仅列2026-01-26的v1。实际阅读定理2.1证明及3.1附近的HTML与原始PDF文本；附录和全部应用未审计，PDF第2页截图请求超时。其底层局部环带像可由μ_p×U₂分解直接重证，不构成随p变化的全局单位深度界。所读展开的第p项负号与奇p的对数级数及后续消去不一致，项目不采用该显示式；未因此否定其环带像结论。另读[MIT 18.758补充讲义](https://math.mit.edu/~dav/exp.pdf)引理2、4核对严格收敛阈值，首页日期2005-02-22，非近期发表。具体映射与范围见DEEPENING_MAPS_AND_FINITE_PRECISION_COHOMOLOGY.md。

2026-11-06杯积路线核对[McCallum–Sharifi原作者稿](https://math.ucla.edu/~sharifi/pairing.pdf)（页脚2003-12-05）定理2.4、所列证明及§5公式(21)附近内容。采用的外部基础仅为明确的杯积理想公式；135个整圆分恒等式和实际状态的范数修正另独立推导。其形式配对唯一至标量不等于实际配对非零，157两套关系矩阵本地重算未消除这个标量。

另读[Sharifi，Massey Products and Ideal Class Groups](https://math.ucla.edu/~sharifi/massey.pdf)首页2006-07-26、第39页备注及参考文献，定位其157特定杯积非零陈述；沿[Sh2]读取[Iwasawa theory and the Eisenstein ideal，math/0501236v4](https://arxiv.org/html/math/0501236v4)摘要、引言定理1.2及证明路线，版本页修订2007-03-17。未重建其Hida/Hecke证明和有限计算，未把摘要的p<1000结论当成一般非退化；这些结果也未用于FERMAT157_RECONSTRUCTION.md的新闭合。作者当前[出版目录](https://www.math.ucla.edu/~sharifi/publications.html)列2026年的Fukaya–Kato方法扩展，只核对目录，未读该文定理，暂不导入。近期检索中的二手自动生成页面不作为证明来源。

157的新全局输入来自本地真实有限域符号，而非新增外部费马结论：1571、4397给底层指数，1571给合格辅助检测。其背景基础与旧103证书相同，明确保留单位指数和不分歧类域论；不宣称这些固定指数方法或本轮判据的原创性。具体区分见FERMAT157_RECONSTRUCTION.md与GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md：前者给固定指数的已核定输入，后者的普遍杯积检测仍是条件。

字符矩阵研究进一步实际读取[Sharifi Fukaya–Kato方法扩展作者稿](https://www.math.ucla.edu/~sharifi/publ/fkmethod.pdf)摘要、引言§1.1及§1.2开头，所读内容仍区分局部构造与中间zeta映射的全局障碍。定理5.21、5.25定位请求超时，未将其证明记为已审计，也未从引言的算子关系导出本项目实际α的全称非零性。[EMS原始出版页](https://ems.press/journals/jems/articles/14298089)确认2026年卷28第7期、在线发表2024-09-02、接受2024-01-18；不能将卷期误作2026新突破日期。CUP_CHARACTER_MATRIX_AND_TWO_DIRECTION_CRITERION.md的权重选择和精确比值计数由既有三线性配对直接推导，不依赖该论文未读主定理。

联合配置研究JOINT_CUP_CONFIGURATION_AND_FOURIER_BLOCKS.md从已核对的杯积必要关系出发，独立推导有限H配置的作用、Fourier小块与固定比值证书，本轮未导入新的外部算术定理。合成矩阵只验证分块和条件判据，不能补足上述文献仍需独立核定的真实全局杯积输入；不主张该线性代数组织方式的原创性。

标量图与注入边界研究CUP_GRAPH_ELIMINATION_AND_INJECTIVE_BOUNDARY.md使用既有精确比值计数和整数多项式恒等式，不新增外部定理或近期突破断言。模型表明抽象连通杯积支撑不足以排除注入配置；实际数域实现和历史状态约束仍须另证。它不否定先前文献的算术定理，也不将合成字符标签误作37实际不规则谱。

SYMMETRIC_CUP_RELATIONS_REMOVE_PATH_MODE.md恢复此前已由McCallum–Sharifi理想公式核定的原始杯积必要等式的相加部分。本轮未引入新的外部定理，三点分类和增广行列式独立推导。它排除了上段合成模型作为完整历史状态候选的可能，而不否定它作为相减线性系统模型的性质；三个实际杯积方向的零/非零条件仍明确作为前提，不主张独立推导的原创性或已取得全称非退化。

LOW_WEIGHT_PATH_CUP_SCALING_CRITERION.md沿同一已明确基础，对最小状态的单射性、同一状态内缩放字符和整数多项式次数给独立推导，未引入新的外部定理或近期突破陈述。其r+s≤p−1约束与真实路径零/非零前提都保留；有限H非零见证不能替代实际杯积计算或所有素数的主化输入。

CYCLIC_CUP_ELIMINATION_AND_ISOTROPIC_DEEP_SPACE.md仍从已明确的原始杯积必要关系独立求和，不导入新数论定理。与齐次列多项式相关的行列式检索未获得匹配的可核对主文；搜索中不相关或自动生成内容未作为证明来源。候选绝对值n!2^{floor(n/3)}只在20个整数实例中核定，保持未证明状态，未用在循环下降判据。一般真实杯积支撑及主化前提均保留。

2026-11-08 核对 [Agoh，On the Kummer–Mirimanoff congruences，Acta Arithmetica 55 (1990)](https://matwbn.icm.edu.pl/ksiazki/aa/aa55/aa5525.pdf) 第 1 节的经典等价及系数公式。FIRST_CASE_CARRY_EQUIVALENCE.md 用进位和独立重建等价，并在不预加 L₁ 时分离 v=−1。经典等价不作为原创结论。

2026-11-08 核对 [Gras 圆分法分析第 3.7 节](https://www.numdam.org/item/10.5802/pmb.a-128.pdf) 的经典辅助素数 Wendt 判据。FIRST_CASE_TEICH_SUBGROUP_RESULTANT.md 使用原指数处模 p² 的单位根交点，限制参数子群阶，未导入辅助素数判据或完整费马证明。

2026-11-08 核对 [Granville–Monagan 第一情形有界结果的作者题录](https://research.ibm.com/publications/the-first-case-of-fermats-last-theorem-is-true-for-all-prime-exponents-up-to-714-591-416-091-389)。本项目 p≤100000 的独立筛与第三位推导未使用该历史结果或其数据。

2026-11-08 核对 [Gras–Quême，Vandiver papers on cyclotomy revisited，推论 2.15–2.16](https://pmb.centre-mersenne.org/item/10.5802/pmb.a-146.pdf) 的 Furtwängler 型剩余相位。FIRST_CASE_FOURTH_TEICH_LIFT.md 从既有 χ₁ 消去独立重建所需版本，并转用于三组整数根的第四位提升。

<a id="checking-the-short-vector-nonvanishing"></a>

## 2026-12-13 · 第二情形的双指数下界与短解的非消失

[arXiv 登记页](https://arxiv.org/abs/2108.08580)仅列 v1。Mihăilescu 与 Rassias 的[定理 1](https://arxiv.org/pdf/2108.08580#page=2)陈述了第二情形 \(p\ge257\) 下 \(\log z\ge(5/2)^{p-1}\log p\) 的结论，这里的 \(z\) 取最大绝对坐标。另有 [JNT 期刊记录](https://doi.org/10.1016/j.jnt.2021.10.014)。以下核查限于能读到的预印本，尚未把期刊全文与它逐行比对。

在[预印本第 10–11 页，式 (25)–(26)](https://arxiv.org/pdf/2108.08580#page=10)，作者把一行加上选定的基向量 \(\Phi'\)，再对齐次方程 \(Aw=0\) 取 Siegel 箱原理给出的短非零解。式 (26) 还要求指定读数 \(\langle\Phi',w\rangle\ne0\)。即使该泛函在核上非零，齐次箱原理本身也不保证长度上界内有这样的向量。例如对 \(N\ge5,\ M>1\)，令
\[
 v=(0,M,0,\ldots,0),\quad\Phi'=e_1,\qquad
 A=v+\Phi'=(1,M,0,\ldots,0).
\]
此时 \(\Phi'\) 与 \(v\) 独立，\(A\) 的核上 \(\Phi'\) 非零，且有长度一的非零整解。但凡 \(w_1\ne0\) 的整解，必有 \(\|w\|_\infty\ge M\)。此外，若展开使用有理行关系，其系数在 \(p\) 处可能有分母，仍须验证式 (26) 中括号确为单位。这个例子只检验所用推理的一般形式，未否定该特殊矩阵可能有更强性质或定理的结论。

**对证明的影响。** 清单与专题中所有依赖这一双指数下界的加强结论，包括 (H172)、某些逐方向素数计数与大高度下的非消失，均须连同该输入引用。在本项目的独立证明中暂将它们列为采用定理 1 的条件推论。若要解除这项依赖，需证该特定系数矩阵在给定长度内有指定读数非零的整解，并控制后续进位，或核实另一个完整证明。[新的行列式证明 (H190)–(H202)](INDEPENDENT_PROOF_GAP_AUDIT.md#a-dyadic-determinant-in-both-cases)直接确定保留项及余项估计，给出的高度下界较弱。[普通总秩至多十三的覆盖](../OPEN_PROBLEMS.md#total-rank-thirteen-closed)、(H185) 的上界和 (H190)–(H202) 均不需要该双指数输入。
