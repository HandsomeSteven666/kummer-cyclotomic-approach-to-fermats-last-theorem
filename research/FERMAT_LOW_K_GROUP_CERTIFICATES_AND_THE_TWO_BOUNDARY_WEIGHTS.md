# 第十二、十六阶整系数 \(K\) 群与两个终端边界权

2026 年 12 月 4 日核查。令 \(p>2^{31}\) 为表外费马指数，\(A=\mathrm{Cl}(\mathbf Q(\zeta_p))/p\)，\(r_t=\dim_{\mathbf F_p}A^{(\omega^t)}\)。本项目只需 \(r_{-6}=r_{-8}=0\)。Mok–Zheng 的 2026 年 11 月预印本定理 1 宣布 \(K_{4m}(\mathbf Z)=0\) 对 \(1\le m\le30\) 成立，包含这两个权所对应的 \(m=3,4\)。其证明使用自守表示的严格 Selmer 比较。两项低权的整数证书均已从邻格和模形式重新算出。以下给出可单独引用的条件推论，并指明已发表的几何计算可接续到何处。[Mok–Zheng，定理 1、第 2–5 节及表 1](https://hexagonmath.org/pdf/2611.00998v1)

## 1. 从圆分类群到严格 Selmer 群

对 \(a=6,8\)，设 \(D_a=(\mathbf Q_p/\mathbf Z_p)(-a)\)。令 \(S_a\subseteq H^1(\mathbf Q,D_a)\) 为在所有有限素的惯性上取零、且在 \(2,p\) 的整个当地分解群上取零的类。则
\[
                  r_{-a}>0\quad\Longrightarrow\quad S_a\ne0 .             \tag{1}
\]
确实，非零的权 \(-a\) 商给 \(A\to D_a[p]\) 的非零等变同态，在圆分域上取对应的普通不分歧字符。唯一野素主，其 Frobenius 为零，故该字符在野素完全局部平凡。圆分域次数 \(p-1\) 与系数阶互素，故它下降给 \(\mathbf Q\) 上 \(D_a[p]\) 的非零类，在 \(p\) 的局部限制仍为零。由于 \(0<a<p-1\)，有 \(D_a^{G_{\mathbf Q}}=0\)，故该类嵌入 \(H^1(\mathbf Q,D_a)\)。在 \(2\) 的非分歧上同调是 \(D_a/(2^{-a}-1)D_a=0\)，因该非零标量在可除群上满射。于是得到 (1)。若改由 \(K\) 群入手，Kurihara–Soulé 的满射 \(K_{2a}(\mathbf Z)\twoheadrightarrow \mathrm{Cl}(\mathbf Q(\zeta_p))\{p\}^{(\omega^{-a})}\) 给相同的两项消失推论。[Dutour Sikirić、Elbaz-Vincent、Kupers、Martinet，第 7 节](https://arxiv.org/pdf/1910.11598#page=20) · [Pintar，第 2 节](https://hexagonmath.org/pdf/2611.00829v3#page=2)

## 2. 所需的自守比较

取 \(E=\mathbf Q(\sqrt{-3})\)、平凡 Dirichlet 特征、参数 \(N=2\)、系数环 \(\mathbf Z_p\)。记 \(Q_6=\{7\}\)、\(Q_8=\{7,13,19\}\)，其中每个素都在 \(E\) 分裂。

**外部输入的精确形式。** 对每个 \(q\in Q_a\)，若 \(S_a\ne0\)，则
\[
                          p\mid U_{a,q} C_{a,q}.                            \tag{2}
\]
这里 \(C_{a,q}\) 是 \(1+q^{2a}-T_q\) 在 \(S_{2a+1}(\Gamma_0(3),\chi_{-3})\) 上的行列式。\(U_{a,q}\) 取 \(1+q^a+q^{2a}-q^{a-1}T_q\) 在 Eisenstein 整格的紧酉群 \(U(3)\)、最高权 \((a-1,0,1-a)\) 的整格稳定子不变空间上的行列式；按这里的特征方向，它在两个低权均为有理整数。整体符号不影响整除。这并未要求不同 \(q\) 上使用同一个见证表示。

Mok–Zheng 由两项工作推出 (2)。第一项是 Alpöge 工程的 \(\mathrm{OneCharU\_s}\)。核对固定源码，其量词是逐个 \(\sigma\in G_E\) 考察两种允许的表示，比较各迹与目标 \(t=1+\chi_p^a(\sigma)+\chi_p^{-a}(\sigma)\)。若所有迹差均为 \(p\) 进单位，估计的右端是零，左端的严格 Selmer 长度亦为零。源码的 \(\mathrm{corGK\_of}\) 在其内部实际传入这项估计的证明，最外层 \(\mathrm{corGK}\) 提供所需前提。\(2a<p-1\)、\(E\) 类数一、判别式 \(-3\) 素于 \(2p\) 且 \(E\not\subset\mathbf Q(\zeta_p)\) 均满足。两权都用这个奇判别式域。[逐点估计的原始定义，第 49–59 行](https://github.com/CocoSgt/riemann-hypothesis-lean/blob/7cbf7a0c32fca1badf05931879a37c3f8a2b03b4/src/Development/AutomorphicArithmetic/AutomorphicVarieties/ModularityArgument/ThresholdArguments/DenseThresholdCases/NumberU3US.lean#L49-L59) · [证明项和前提的提供方式，第 10–27 行](https://github.com/CocoSgt/riemann-hypothesis-lean/blob/7cbf7a0c32fca1badf05931879a37c3f8a2b03b4/src/Development/AutomorphicArithmetic/AutomorphicVarieties/SmallClassNumbers/CorGKOf.lean#L10-L27) · [严格长度定义与零判据](https://github.com/CocoSgt/riemann-hypothesis-lean/blob/7cbf7a0c32fca1badf05931879a37c3f8a2b03b4/src/Development/AutomorphicArithmetic/AutomorphicVarieties/SmallClassNumbers/LenEqZeroIff.lean#L17-L34)

第二项是从允许的表示到这两个具体谱空间。经典分支要求把表示扭到权 \(2a+1\)、级 3、旁特征 \(\chi_{-3}\) 的新形式。酉分支要求将共轭自对偶三维表示转入定号酉群，在分歧素 3 取得所需整格稳定子不变向量，应用整体重数公式，再统一算术与几何 Frobenius 及 Satake 的 \(q^{a-1}\) 系数。两支上的非单位迹差分别蕴含 \(p\mid C_{a,q}\) 或 \(p\mid U_{a,q}\)。Mok–Zheng 第 3、4 节提供这一步的数学论证。Pintar 的次数 104 稿另使用共同表示，其次数 200 稿也采用逐点比较；这些工作共享上游严格 Selmer 输入。[Mok–Zheng，第 3–4 节](https://hexagonmath.org/pdf/2611.00998v1#page=3) · [Pintar，逐点与共同表示的区别，第 2 节](https://hexagonmath.org/pdf/2611.01064v1#page=2)

Sutherland 的独立重建记录涵盖已发布的 Alpöge 原始 Lean 工程、独立内核以及五个终端定理的陈述比对。Mok–Zheng 第 7–8 页将低权有限算术的 Lean 检验、上游中间估计的源码定位、尚待匹配编译档的独立包装重放分别列出。本次逐行核对了上述中间接口，重算了下节的 Hecke 整数；本项目没有独立形式化第二项的谱比较。将 (2) 引入主证明时，准确的外部定理归属是 Mok–Zheng 的自守比较。原始工程的独立重建不能单独承担这一引用。[Sutherland，原始工程与五项定理的重建报告](https://math.mit.edu/~drew/grh/) · [Mok–Zheng，对验证范围的说明](https://hexagonmath.org/pdf/2611.00998v1#page=7)

## 3. 两个低权的精确整数复算

本次使用 Pintar 的 GitHub v5 固定包。其外层 \(\mathtt{K\mbox{-}theory\mbox{-}through\mbox{-}100\mbox{-}certificates.zip}\) 的 SHA-256 是 \(\mathtt{c1a718a1d6d5b0e268c91a28fcfebfc2cc462cb7cd058cde6db470a24243ccc2}\)。在其中的次数 72 包再取次数 40 包。用 \(\mathtt{split\mbox{-}neighbors.py}\) 在 \(q\) 生成 \(q^2+q+1\) 个不同邻格，用 \(\mathtt{compact\mbox{-}split.py}\) 在双次数 \((a-1,a-1)\) 的不变空间求精确行列式。经典分支用 \(\mathtt{gl2\_certificate.py}\) 生成基与 Hecke 矩阵，在整数环直接计算特征多项式在 \(1+q^{2a}\) 处的值。这里的经典模形式空间维数分别为 3、4，酉空间维数分别为 1、3。[Pintar，v5 复算包](https://github.com/leopintar05/hecke-k-theory-104/releases/tag/v5) · [作者表 1 及规范](https://hexagonmath.org/pdf/2611.00998v1#page=6)

| \(a\) | \(q\) | \(\lvert U_{a,q}\rvert\) | \(\lvert C_{a,q}\rvert\) |
|---|---|---|---|
| 6 | 7 | 13841246952 | 2651744832098840875904898134016 |
| 8 | 7 | 36703379303402408550597726043137142382592 | 1219760602941144481371202747799716501769517191717781504 |
| 8 | 13 | 294632677098210290004866842399049215386877255079165952 | 196053476896495910195559134214112308874259570829200454294344322288451584 |
| 8 | 19 | 23997878258886708233633351191746413696495681347193480866406400 | 6921981927483779303131952974410275546984762010815578071091163599917921368344166400 |

令 \(g_a=\gcd_{q\in Q_a}|U_{a,q}C_{a,q}|\)。表中整数给出
\[
\begin{aligned}
g_6&=2^{15}3^{19}\cdot7\cdot13^5\cdot37\cdot43^3\cdot47^3\cdot61\cdot271^3,\\
g_8&=2^{29}3^{31}\cdot23^3\cdot401^3\cdot809\cdot13687^3 .
\end{aligned}
\]
两个最大素因子都小于 \(2^{31}\)。式 (1)、(2) 遂给 \(r_{-6}=r_{-8}=0\)。这段推理只使用逐点整除 (2) 的四个实例，完全避开更高权所用的高斯域扩充。

## 4. 对本项目的推论与纯圆分路线

**推论【本稿推导，采用外部自守比较 (2)】。** 对秩六第二情形，\(r_{-6}=0\) 消去同权全部输入，故相对次数六的严格三重障碍 \(c\) 恒零，第三圆分单位域野素类属于 \(x^3\mathrm{Cl}(L)/p\)。\(r_{-8}=0\) 再消去第四层的边界例外。第三单位域的分裂类群六个 Jordan 块遂全都至少四层。B、C 谱中带 \(a_7>0\) 或 \(a_9>0\) 的子型同时排除。其余头权以及更高普通类秩仍需各自的终端检验。[野素类与三重障碍，第 1–3 节](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md) · [第四层的两个边界，第 3 节](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md)

对纯圆分或拓扑计算，两项成熟输入仍是 \(K_4(\mathbf Z)=K_8(\mathbf Z)=0\)。Dutour Sikirić 等关于 \(K_8\) 的论文在备注 6.6 具体指出，沿其路线取得 \(K_{12}\) 还需计算 \(N=9,10,11\) 时的 \(H_{12}(\mathrm{Vor}_{\mathrm{GL}_N(\mathbf Z)})\)。本次检索未找到这三项计算补齐并已发表的证明，也未找到对 \(K_{16}\) 的独立非自守消失证明。仅用已核的圆分与拓扑输入时，固定负权仍保留 Soulé 的有限例外；两张 Hecke 证书履行的是引入 (2) 后的有限排除。[Voronoi 原论文，备注 6.6](https://arxiv.org/pdf/1910.11598#page=19) · [Soulé，定理 4](https://arxiv.org/pdf/math/9812171#page=11)
