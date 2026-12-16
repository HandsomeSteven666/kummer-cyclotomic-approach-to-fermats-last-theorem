# 沿库默尔路线的费马大定理证明构建稿

> **2026 年 12 月 13 日工作稿。** AI 辅助，未同行评议。这是阶段性结果，不声称覆盖所有指数。参见[范围与依赖](README.md)和[复核入口](MANUSCRIPT_INDEX.md)。

本稿的结论止于一般非正则指数的两处缺口。正文从[指数约化](#proof-start)开始。第 3–5 节给出两种情形的理想分解及正则性如何进入证明。第 6 节列出仍需从原整数点得到的全局信息。[整体路线](README.md#证明走到哪里) · [订正及其适用范围](OPEN_PROBLEMS.md#proof-limits)

在 \(K=\mathbf Q(\zeta_p)\) 的普通类群总 \(p\)-秩至多十三时，两种情形均已排除。总秩二另有独立证明。第一情形中，将 Eichler 界与已有的费马商界合用，还能统一排除很大的相对类秩区间。对仍未覆盖的指数，第二情形的全部实分母按逆平方加权后，所得乘积在 \(K^+\) 有根，全部分母的除点障碍归于一个类群字符。式 (65) 给出排除该字符的充分条件。指数 \(157,617\) 另有原实圆分域内逐层开根的严格下降。[动态问题清单](OPEN_PROBLEMS.md#live-checklist) · [六方向定理](research/FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [全轨道判据](#full-orbit-second-case) · [指数 157](#second-case-157-matrix) · [指数 617](#second-case-617-ordinary-descent) · [首次除点与范数一后继](#rank-six-first-division-and-successor) · [原余因子与实态返回](#cofactor-prime-classes-and-real-return) · [第一情形剩余的相对秩](#first-case-rank-threshold) · [同一整数点的三边](#common-line-and-order-three-edge)

<a id="side-rank-at-least-six"></a><a id="side-rank-at-least-seven"></a>

**第二情形的实类群与总秩界。** 令 \(A_K=\mathrm{Cl}(K)/p,\ r^\pm=\dim_{\mathbf F_p}A_K^\pm\)。二次延拓与范数识别 \(A_K^+\simeq\mathrm{Cl}(K^+)/p\)。设 \(p\ge2\,147\,483\,867\)，本原整数点 \(A^p+B^p=C^p\) 满足 \(p\mid C\)。记
\[
 u=\left[\frac{A-\zeta C}{A-\zeta^{-1}C}\right],\quad
 v=\left[\frac{B-\zeta C}{B-\zeta^{-1}C}\right],\quad
 w=[\beta/\bar\beta],\qquad \beta=\frac{A+\zeta B}{1-\zeta}.
\]
以 \(U\) 表示三者所有共轭的张成空间。则
\[
 r^-\ge r^+\ge\dim U\ge7,\qquad
 p^{\dim U}\ge \frac{D^{3k}}{(3k)!(k!)^3}
\]
其中第二式对满足 [(D24) 条件](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md#local-principal-parts-and-seven-odd-classes) 的每一对正整数 \(k,D\) 成立。特别地
\(r^+\ge(3.1829-o(1))p^{1/4}/(\log p)^{3/2}\)。

**证明。** 三者均为普通不分歧奇根式。对任一非零奇根式，由[数域临界线定理](research/LITERATURE_REVIEW.md#dedekind-erh-source-20261213)和[对数权的素理想估计 (D1)–(D5)](research/SECOND_CASE_POSITIVE_AND_NEGATIVE_RESIDUE_PRIMES_IN_THE_TWO_CLASS_GROUPS.md#logarithmic-detector-at-both-signs)，存在检出它的 \(q=ep\pm1,\ p\nmid e,\ q\le1.05p^2(\log p-3)^2\)。若 \(u\) 或 \(v\) 为零，指定正负号的两组稍大标记先被迫整除 \(C\)，再在每一规范实态保留，给出[严格下降及各侧四维下界](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md#four-actual-odd-weights-on-each-side)。

由同时检测 \(2\) 及五为平方非剩余的两个辅助结果，先排除 \(u=v\)，再排除 \(u-v=\sigma_2 w\)。用上述 \(q\) 检出 \(u-v-\sigma_2 w\)。取 \(x=A/C,\ y=B/C,\ z=-x/y\) 于剩余域。将 \(g_a(T)=(a-T)/(aT-1)\) 的零极点关系搬到复单位根群，短零和及范数估计给出 \(g_a(T^j)\) 的乘法独立性，\(a=x,y,z,\ 1\le j\le12\)。若 \(\dim U\le6\)，则三十六个幂类生成的关系格指数至多 \(p^6\)，Minkowski 定理给一条短关系。对其所有共轭作同处约化，两个辅助多项式的零点上界与 \(p\) 个单位根上的取值冲突。在每个零极点先使第二个辅助多项式低阶消失，再消去剩余主部，条件数从每点至多 \(2R(4R-1)\) 降至至多 \(4R^2\)。任取一条或两条边时，同一标记分别给出四维及六维下界。[独立性 (D13)–(D16)](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md#joint-rank-six-at-one-prime) · [局部计数与常数 (D19)–(D25)](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md#local-principal-parts-and-seven-odd-classes)。Kummer–Artin 对偶与反射给出前两项不等式。这项证明消去以总秩六、七为前提的旧分支，原有主化及杯积分析仍作独立论证和较高秩的参考。

<a id="two-sign-class-number-bounds"></a>

**同一反例的类数。** 将 \(u,v,w\) 的三个分式分别改为两侧 \((D-\zeta C)(D-\zeta^{-1}C)/(D-C)^2\)（\(D=A,B\)）及中央 \(\beta\bar\beta\)。其幂类的全部共轭张成 \(E_{\rm all}\)。在同样的假设下，
\[
  \dim E_{\rm all}\ge5,\qquad
  v_p(h^-(K))\ge\dim U+\dim E_{\rm all}\ge12,\qquad
  v_p(h(K))\ge19 .
\]
任取一、两组偶类的联合轨道至少为三、四维。证明取 \(q=ep+1\le4.04p^2(\log p-2.4)^2\) 检出同一个 \(u-v-\sigma_2 w\)。在同一剩余域，三个范数函数的除子独立。把重复的分母根合并，利用同一剩余类中多点间的平均距离得到短关系，再用 (D20) 即得偶部的下界。[定理与格点估计 (D26)–(D31)](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md#three-even-orbits-and-the-relative-class-number)

奇部的根理想类映射 \(\partial\) 单射，[三组根理想的整体 Artin 正交](research/SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md)使 \(E_{\rm all}\) 的全部字符通过 \(\mathrm{Cl}(K)\{p\}^-/\partial U\) 分解。由此可将两个维数相加来估计相对类数的赋值。阶至少为 \(p^2\) 的负部循环因子至少有 \(12-r^-\) 个；若负部被 \(p\) 消去，普通总秩至少为十九。一般还有
\(v_p(h^-(K))\ge(5.2269-o(1))p^{1/4}/(\log p)^{3/2}\)，见[两部增长 (D33)](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md#joint-growth-in-both-signs)。

<a id="explicit-height-and-signed-inversion"></a>

**两种情形的有限归约。** 在小指数的连续覆盖以外，写 \(B=2\,147\,483\,867,\ p\ge B,\ x^p+y^p=z^p,\ 0<x\le y<z\)，三数互素。设
\[
 s=10^{10},\quad k=2^{\lceil s^{300}/\log2\rceil},\quad
 H_\dagger=\exp(1000k^{10000}).
\]
设 \(H=p\log z\)。[两层 Padé 恒等式 (H173)–(H176)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#two-slot-pade-and-simple-zeros) 只需一次微分保证非消失。把每个高次幂写为 \(x_i^p=x_i^{p\bmod100}(x_i^{\lfloor p/100\rfloor})^{100}\)。在原点及一族有限辅助点，[两组整数矩阵 (H177)–(H184)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#two-block-certificates-for-every-integer-center) 有相同的 Witt 截断展开，各处取较小者至少节省 \(0.37TH\) 的对数高度。将[外部单目标判据 (H185)–(H189)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#a-smaller-threshold-for-three-high-powers)与下文的圆分下界合用，得到
\[
          \frac{(\log2)^2p^3}{2\log p-1.7} < H < H_\dagger,\qquad
                   \log\log H_\dagger < 2\cdot10^{3004}.
\]
如只引用已公开复核的外部主声明，上界可改为 \(2^{(2^{(2^{128001})^{50}})^3}\)。两者均使用算术输入，见[声明与版本核对](research/LITERATURE_REVIEW.md#effective-abc-source-20261213)。第二情形若另采纳[双指数下界](research/LITERATURE_REVIEW.md#checking-the-short-vector-nonvanishing)，还得 \(p<1+1000k^{10000}/\log(5/2)\)。这些上界允许终止的枚举。尚未排除界内全部点，因而全指数问题仍开放于本路线。

**第一情形的偶坐标与第二情形的野素。** 置 \(A^p+B_1^p=C^p\)，允许有符号坐标，令 \(\psi=(2-\sigma_2)p^{-1}\sum_{k=1}^{p-1} k\sigma_k^{-1}\)。Stickelberger 定理主化 \((A+\zeta B_1)/(1-\zeta)^{[p\mid C]}\) 的根理想经 \(\psi\) 所得的理想。由此得到 \(p-1\) 个绝对值为 \(\sqrt s\) 的共轭值，允许调整单位根。第一情形取 \(C\) 偶。由 \(q_p(2)=0\)，(H236) 的每个陪集和均为零。全群上一次归一化就在二上方的所有地方选定同一支。第二情形取 \(p\mid C\)，在唯一野素处选支。

从实际取值行开始，依次加入前 \(m\) 个 Taylor 系数行。它们在 \(1-\zeta\) 处为 Vandermonde 型，至多一次不增秩。每次增秩都可从外积高度中扣掉 \(W\)，因而
\[
  \log s\ge2(m-1)W-(2\log p-1.78)m(m-1)-(m+1)\log p .
\]
第一情形 \(W\ge p\log2\)，取 \(m=1+\lfloor p\log2/(2\log p-1.78)\rfloor\)。第二情形有 \(p^3\mid C\)，故 \(W\ge(3p-2-1/(p-1))\log p\)，取 \(m=p-1\) 即得 \(\log z>p^2(4\log p+1.6)\)。[完整证明 (H234)–(H241)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#weighted-determinants-at-two-and-at-p) · [逐嵌入改进 (H296)–(H297)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#both-square-classes-at-each-active-weight)。早先的[余子式估计 (H190)–(H198)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#a-dyadic-determinant-in-both-cases) 仍可在缺少 (H236) 时使用。

在任一排列，两种情形还可用同一单位根修正同时处理包含指定 \(r\ne\pm1\) 的全部分解群。因此三个坐标和中每一个的非 \(\pm1\bmod p\) 部分，保留全部实际重数后的对数均为 \(O((\log z)(\log p)/\sqrt p)\)。至少两条边的 \(\pm1\bmod p\) 部分的对数都为 \((1-o(1))\log z\)。[野素和分解群证明 (H199)–(H202)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#the-wild-place-and-all-decomposition-groups)。

**所有实际开根关系的相位。** 取 \(h=\log z,\ t=\log p,\ f_i(X)=1-X/(1-\zeta^i)\)，令 \(\mathcal B_T\) 为 \([f_i(T)]\) 在 \(K^\times/K^{\times p}\) 中的关系空间，\(T=(A+B_1)/B_1\)。相乘相容的实际根与在零处取值一的幂级数之商定义局部线性泛函 \(\rho_v\)。按 (H243) 计每个地方的权重，包括复处及野素的截断项。两种情形的任一排列，[每个非零开根关系的单一相位](research/INDEPENDENT_PROOF_GAP_AUDIT.md#all-phase-fibres-from-a-wronskian) 的总权小于 \((\log z)/48\)，第二情形小于 \((\log z)/1000\)。[第二情形中央边 (H256)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#full-support-on-every-heavy-set) 上，权二读数非零的完全分裂素数在 \(A+B_1\) 中贡献超过 \(0.998\log z\) 的对数。

证明取 \(d\) 维子空间中 \(m\) 个向量的整代表 \(b\)，各项在 \(0,\ldots,p-1\) 中。令 \(F_b(X)=\prod_i f_i(X)^{b_i/p}\)，用 \(X^jF_b(X),\ 0\le j\le n\) 共 \(N=m(n+1)\) 列。对 \(\sum Q_bF_b\) 的各项取 Wronskian，清分母后计次数，得前 \(L=N+(p-2)m(m-1)/2\) 个系数行满列秩。从按指定相位调整的实际取值行出发，每个增秩行都可扣除该相位的全部权重。于是
\[
 \frac{W_E(\eta)}h\le\frac1m+\frac p{mn}+\frac{(2L+3p)t}h .
\]
用 (H234) 取 \(m=83,\ n=9p\)，第二情形取 \(m=1600,\ n=40p\)。推论是任一达到上述阈值的地方集上的相位仿射张成整个对偶空间。若 \(h\ge20p^{4d+1}t\)，则每个 \(d\) 维子空间的全部 \(p^d\) 个联合相位都出现。仿射张成尚不能决定 (H232) 中复矩阵的秩。

**中央和处的剩余符号。** 第二情形取 \(p\mid C,\ g=(p-1)/2\)，令 \(j\) 为不规则偶指标数。若 \(j^2\le0.97(g-1-j)\)，则 \(A+B_1\) 中超过 \(0.96\log z\) 的对数重数来自在 \(K(\sqrt[p]{C_F})/\mathbf Q\) 完全分裂的素数，其中 \(C_F\) 是实圆分单位群。[逐素数判据和重数 (R24)–(R29)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#linear-primes-and-the-signed-first-moments)。

这里不预设在 \(F\) 中开出一条实范数比的根。在 \(K\) 添入全部 \(u_i\) 的根，令 \(s_i\) 为同一素位的根相位，\(r_i\) 为 \(L_i\) 的剩余符号，如 (R25)。一次矩的符号等于 \((s_i-s_j)(r_{i-j}-r_i-r_j)\)。若偶权 \(N\) 避开 (R23) 的至多 \(j^2\) 个权，对消去 (R27) 的每个边组合，(R16) 和野素分裂使一次矩来自底域不分歧根式。其权 \(N-1\) 不出现，所以符号为零。用 (S6) 反演，得到每个正则偶权 \(k\) 的读数与圆分单位权 \(b\) 的符号之积为零，只需 \(k+b=N\)。故若有一个圆分单位的符号非零，至多 \(j^2\) 个正则偶权有非零读数。对 (H250) 求和即得所述重数。

**第二情形中央和的完全分裂部分。** 若 \(A^p+B_1^p=C^p,\ p\mid C\)，取 \(S^p=p(A+B_1),\ R^p=B_1-C,\ D^p=C-A\)。在 \(\ell\mid S,\ \ell\ne p\) 处，\(SB_1/(RC)\) 与 \(D/R\) 的剩余均为 \(p\) 次单位根。令 \(M_*\) 为其中至少一个剩余非平凡的全部 \(\ell\) 在 \(S\) 中的完整素数幂之积。则
\[
      \ell\mid M_*\ \Longrightarrow\ \ell\equiv1\bmod p,\qquad
      p\log M_*\ge(1-10/\lfloor p^{1/3}\rfloor)(\log z-\log2).
\]
在两剩余皆为一的素上，两个根的展开有同一有理系数。令 \(m=\lfloor p^{1/3}\rfloor\)，取 \((S/(pR))^{2i}(D/R)^{j-i}\) 的前 \((2m-1)m\) 个系数。模 \(p\) 约化并补列后得到互异点的导数插值矩阵，故任一非零短解必有一个受控的首项。把首项在零相位素和实处的估计合用即得[上述不等式 (H203)–(H207)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#degree-one-mass-on-the-central-edge)。它独立于双指数下界，只控制全部非零方向之和。

<a id="joint-linear-prime-spans"></a>

**整组局部相位必须表示同一组全局根。** 令 \(p\ge B,\ F=K^+\)。两种情形都能取 \(p\nmid C,\ A\not\equiv B_1\bmod p,\ |A+B_1|\ge z/(2p)\)。用此和上全部 \(\ell\equiv\pm1\bmod p\) 的素数。第二情形在中央边另用 (H204) 选出的素数。每个 \(F\) 上方地方的权为 \(w_v=v_\ell(A+B_1)\log\ell/[F:\mathbf Q]\)，总权记为 \(M\)。对 (H212) 的全部奇指标 \(b\)，选定实际根 \(P_b\)，记其在 \(v\) 处的局部开根相位为 \(\zeta^{\rho_v(b)}\)。令 \(c_b=-\sum_i b_i/(1-\zeta^i)\)。若 \(\mathcal W\) 的总权在非中央边大于 \(0.80M\)，在中央边大于 \(0.925M\)，则存在不依赖 \(b\) 的 \(e_v,f_v\in F\) 使
\[
               sP_b=\sum_{v\in\mathcal W}(e_v+f_v c_b)
                           \zeta^{\rho_v(b)}\qquad(\text{所有 }b).
\]
证明先取两个实分量。若取值在这些行的张成空间外，非零外积在每个保留地方都能减去前两项，所得整除超过高度。反向以取值起步，按权从大到小逐行增长，只有增秩的行计入收益。这就给全部无关子集的总权上界。[两行的证明 (H208)–(H220)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#weighted-spans-at-the-linear-primes)。在第二情形中央边，[正的 Jacobi 算子 (H221)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#one-row-for-positive-jacobi-values) 只用常数行，总权超过 \(0.78M\) 即足够。尚缺排除上述表示的论证。

<a id="triangular-rank-and-signs"></a>

**实际相位的秩下界。** 第一情形取上述非中央边，第二情形取中央边。从正算子 \(\theta_j\) 取 \(m\) 个实际 Jacobi 值 \(J_{\theta_j}\)。按 \(j\) 递增，在 \(j^{-1}\) 指定的共轭理想处，本项与该理想互素，后项全部被它整除。第一情形用 \(q_p(2)=0\) 及 (H223) 得 \(m=\lfloor\sqrt{p/2}\rfloor\)。第二情形用 (H224) 中的首次进位得 \(m=p^{2/3-o(1)}\)。若相位行及相应一次行按前缀选取、合计权重大于 \(0.51M\)，则在这 \(m\) 列上必满秩。否则余子式给出一个小系数关系。首个非零系数的理想范数说明关系在真实 \(J\) 上不能消失，而线性和上全部选定地方又给出超出大小的整除量。[证明 (H222)–(H230)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#triangular-jacobi-columns-in-both-cases)。

在 (H216) 中取所有 \(\theta-\theta'\)，左边成为秩一矩阵 \(JJ^*\)。右边用到的相位向量和一次向量若有 \(N\) 个，秩为 \(r\)，则
\[
                          m\le r\le (N+1)/2 .
\]
下界来自前一论证的非消失部分，上界来自[实嵌入下的正负指标 (H231)–(H233)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#rank-one-representations-after-deletions)。两界仍可能同时成立。

**逐颗素数的秩与联合限制。** 第一情形取 (H208) 的长边，第二情形取中央边。可保留总权超过 \(0.949\log z\) 的素数，使 (H231) 仍有表示，且每个表示至少涉及两颗有理素数。[相位秩比较与多素数的必要条件 (H259)–(H270)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#first-order-reduction-of-the-jacobi-rows)。

在 \(\theta_i=\sigma_i\psi\) 的坐标上，对一对相反标号取差及去常数后的和，在 \(\lambda=1-\zeta\) 处分别除以 \(\lambda,\lambda^2\)。用 (H260) 的首项分别检测 \(a_v\) 和 \(D_1a_v\)。若 \(\mathcal P\) 取常数行，\(\mathcal D\subseteq\mathcal P\) 另取导数行，则秩至少为两批 (H258) 行的有限域秩之和。在相应的两个矩阵族上也成立，只须换成这些行的张量平方。按奇字符的类数公式及 (H267)，可以保留 (H266) 中的有理素数，每颗读出多于 \(g(1/2+0.40/\log p)\) 个非零字符，\(g=(p-1)/2\)。同一颗的每组 \(N\) 个上述向量的秩都严格大于 \((1/2+0.40/\log p)N\)，与 \(m\le r\le(N+1)/2\) 合用排除单素数。两两字符积已覆盖全部字符，故同一颗上的 \(2g\) 个矩阵线性无关。跨素数时 (H215) 迫使 (H269) 中各权矩阵的最大行基权重的平均值小于 \(0.80M\) 或 \(0.925M\)。目前尚需从整数点排除这样的跨素数相关性。

**非线性余因子。** 两种情形在 \(p\ge2\,147\,483\,867\) 时，每个有向对 \(R_a\leftarrow R_c\) 的每个正则偶权都在 \(R_a\) 中超过 \(0.999\log z\) 的对数重数上给非零读数。[六方向和唯一标记 (H271)–(H278)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#all-six-families-at-the-cofactor-primes)。

在 \(a^p+b^p+c^p=0\) 中，\(S_a^p=p^{[p\mid a]}(b+c),\ R_a=|a/S_a|\)。用全部 \(i\in\mathbf F_p\) 的 \(1+\zeta^i X\) 在 \(X=a/b\) 的实际根关系重复 (H246)。相位纤维上界仍可取 (H267)。映入 (H273) 的奇指数关系包括每个正则偶 \(k\) 对应的源权 \(1-k\)，用 (H271) 即得非零重数。在[驯互反式 (3)](research/FERMAT_PRIMARY_ORIENTED_PRIMES_AND_TAME_RECIPROCITY.md) 中，这给每个权的非零末位。若 \(\log z\ge2.4p^3\log p\)，则对每颗 \(\ell\mid R_a\) 任取上方一处，单族实际相位仍仿射张成全部对偶空间。若 \(\log z\ge13p^{2d+3}\log p\)，在 \(d\) 个独立方向上可指定联合读数，且上方素位由 \(-c/b\equiv\zeta\bmod\mathfrak q\) 唯一指定。后两条使用额外高度条件。 [联合取值 (H300)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#joint-phases-and-the-weighted-product-blocks)。

**单位根和实圆分单位的同时分裂。** 第二情形 \(p\ge2\,147\,483\,867\) 时，若 \(j^2+1\le0.97(g-1-j)\)，则三个非线性余因子各有超过 \(0.967\log z\) 的对数重数在 \(K(\mu_{p^2},\sqrt[p]{C_F})\) 完全分裂。满足 (R42) 时中央线性和也有超过 \(0.97\log z\) 的重数在该域完全分裂。[三角形 (R30)–(R35)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#triangles-at-all-three-cofactor-families) · [短支撑行列式 (R36)–(R43)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#the-root-of-unity-at-central-linear-primes)。

取 \(p\mid ab\)，对 \(w_i=(b+a\zeta^i)/(a+b)\) 的比值作一次矩，沿 \(i,j,0\) 三角形相乘以消去 \(a\) 处的非单位。将 (R32) 投到没有外积例外的同时偶权，(R33) 的反演含第一指标零，因此在 \(R_a\) 处可同时用 (H274) 和 (H273)。在 \(p\mid a\) 的中央线性素数上，若圆分单位都开根且 \(\zeta\) 不开根，(R37) 的 Bernoulli 多项式使奇相位只支撑在 (R36)。把二元向量按这些奇次矩分组，组内差给出模长一的实际根。它们的公共分母范数由 (R40) 控制，前 \(m\) 个系数行用 (R41) 的逆矩阵估计证明满秩，因而 (R39) 足以控制从 \(a\) 到 \(b+c\) 增加的 \(p\) 倍重数。

**任意代表素位。** 两种情形 \(p\ge2\,147\,483\,867\) 时，在 (H279) 中取对数重数至少 \(0.92\log z\) 的素数，每颗任取一个上方地方，奇相位的仿射维数至少为 \(\lfloor\lfloor0.45\sqrt p\rfloor\log_p 5\rfloor-j-1\)。对 (H265) 的行可把 \(0.45\) 换成 \(0.25\)。[任意代表和实际余维 (H280)–(H288)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#one-arbitrary-place-per-prime)。

在一段连续原根幂上取五种数字，把奇指数按实际根式和读数差分组。先用 \(2-\sigma_2\) 可免扣除 (H263) 中 \(2^k=2\) 的全部权。展开 (H288) 选取系数，\(s\) 组不同的幂给 Vandermonde 矩阵，(R41) 的逆矩阵论证控制前 \(m\) 行。再用选中地方及其共轭的实际权，即得 (H286)。当不规则指标数 \(j\) 很大时，两个简化下界可以为空，须另查 (H283) 的实际秩。

**全部相位的分布。** 两种情形，\(p\ge2\,147\,483\,867\) 时，任意实际关系子空间的[相位重数平方偏差 (H289)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#the-second-moment-of-all-local-phases) 至多 \(5p\log p/\log z\)。第二情形每条适用奇权在 \(R_a\) 上两个平方类各有超过 \(0.12\log z\) 的对数重数，在 (H209) 的线性素数上各超过 \(0.05\log z/\log p\)。[两个符号 (H298)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#both-square-classes-at-each-active-weight) · [高处的联合取值与分块秩 (H299)–(H302)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#joint-phases-and-the-weighted-product-blocks)。

取 \(E\) 的每个 \(e\) 所给开根函数 \(B_e\)，列用 \(Z^jB_e\)，按 \(j+\sum_i e_i/p\le D\) 截断。每个 \(\eta\in E^\vee\) 指定前 \(k_\eta\) 行。若有关系，将其系数写成主部，再取 Fourier 反演和函数域范数。所有零点上方分支的极阶合计至多 \(\sum k_\eta\)，而无穷远的零阶超过 \(p^{\dim E}(D+1)\)，得到 (H290)。在实际取值行之后加入这些行，子式的每列次数抵消各行中的共同部分。取 \(k_\eta=\lfloor W_\eta/\gamma\rfloor\)，先减去实际均值再用 (H294) 配方即证。对乘积块，\(h=\log z\ge16p^{2r}\log p\) 时在超过 \(0.90h\) 权重的保留素数组上任意至多 \(r\) 个不同无序列独立。仍需将 (H302) 的逐块下界与 (H270) 的加权平均上界相比较。

**负号素数的两层读数。** 两种情形，\(p\ge7\) 时，对 \(q\equiv-1\bmod p,\ p^2\nmid q+1\) 上分母可用的各条边，[第二层读数 (R46)–(R47)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#second-coordinates-at-minus-one-primes) 共用一个交替型。第一情形每颗这样的 \(q\) 都须通过 (R53)–(R54)。第二情形 \(p\ge2\,147\,483\,867\) 时须有 \(q\le25p^2(\log p)^2\) 在中央边通过 (R52) 且第一层非零。[有限域检验 (R51)–(R55)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#finite-field-columns-for-the-second-coordinate)。

固定 \(q\) 及 \(K\) 上一处，写 \(s_i=\chi_v(u_i)\)。对 \(y^p=u_i/u_j\) 的 \(p\) 个平移因子开根，以 (R48) 消去一次矩的对称部分。偶权 \(N\) 上，消去 \([1-u_i/u_j]\wedge [u_i/u_j]\) 的组合给出权 \(N-1\) 的伪单位，故在 (R44) 所列权为零。全局根与有限域根的选择差在偶权中只贡献 \(s_i a_j-a_i s_j\)。中央边每个允许权的交替空间维数为 \(g-1\)，(D26) 和 (H264) 使实际列留下超过 \(g/4\) 个独立条件。尚须把这些条件用于同一剩余参数形成的矩阵。

**共用的圆分参照表。** 两种情形在 \(p\ge2\,147\,483\,867\) 时，令 \(g=(p-1)/2\)。[圆分参照表的精确秩 (R59)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#even-lines-and-circular-reference-matrices) 给出第一情形各边共用的部分。第二情形在野处先作差可保留权二。固定第一层后，单边第二层的全部候选在交替矩阵空间内的比例，第一情形至多 \(p^{-g^2/8}\)，第二情形至多 \(p^{-g^2/4}\)。[三边的方程、计数对象与选素 (R60)–(R64)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#all-three-negative-matrices-and-the-weight-two-term)。

当非零偶权的圆分单位类非零时，在辅助素数上用范数为一的单位和 Hilbert 90，直接证明相应普通类群分量消失。因此单边每对不同偶权只需一列。形式参数 \(r=0\) 给出同一交替型在圆分单位上的三角形和，沿 \(y\mapsto y+x\) 传播证明各无重复的三角形行独立。第二情形的非中央边与该参照表之差在野处平凡。式 (R63) 只计向量空间，不能据此计算实际参数的成功概率。

**侧余因子上的例外权。** 第二情形，\(p\ge2\,147\,483\,867,\ j=|J|,\ g=(p-1)/2\)。若 \(2j+1+j(j-1)/2\le0.97(g-1-j)\)，则两个侧余因子各有超过 \(0.967\log z\) 的对数重数在 \(K(\mu_{p^2},\sqrt[p]{C_F},\sqrt[p]{p})\) 完全分裂。[两个 Vandermonde 矩阵 (R65)–(R68)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#two-vandermonde-blocks-for-triangles) · [有端点条件时的加强及中央线性和 (R69)–(R75)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#fewer-exceptional-weights-on-the-two-side-cofactors)。

在三角形的一次矩上把以 \(N\) 和 \(N+p-1\) 为普通整数和的两组交替列分开。取 \(i=X,\ j'=X+1\)，先读最高次数消去第二组，再消去第一组。每步按互异平方节点插值。对第一步若只需一列，正好用零权。保留 (R72) 后，(R73) 可把例外权数降到 \(2j^{3/2}+2j+1\)。中央非线性余因子仍用 (R35) 的假设。

**互补的不规则指标。** 第一情形的首个非零有限对数次数 \(m\) 满足 \(m+1\le\sqrt{4p/\#G+1}\)。和为 \(p-1\) 的相异偶不规则指标无序对，六点且 \(p>1026\) 时至少 \(770\) 对，三点且 \(p>10061\) 时至少 \(2500\) 对。两指标的反射差均为一。[重极点配对 (M12)–(M16)](research/FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md#paired-irregular-indices-from-hilbert-matrices)。

写 \(W=m-1\)。在 \(\mathbf F_p[X]/X^p\) 上取乘积的 \(X^{p-1}\) 系数配对。对每个原负比取几何分式的 Euler 导数并乘以不同的 \(X\) 幂。分式极点不同或幂次错开到 (M13) 的消失侧时，相关导数都在已知零段内。重合时的最高极项留下可逆的 Cauchy 块，给出 \(m\) 的上界。对逆对作差，再以 \(n+1/2\) 的奇偶次幂分块，可在全部代表之间按无序对计秩。只保留[二项式矩阵 (M18)](research/FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md#the-pascal-system-and-the-missing-constraint) 及最高项时有放宽系统的反例，仍须使用真实坐标比。

**同一组标号的整体约束。** 两种情形都可在 \(K=\mathbf Q(\zeta_p)\) 中保留正负标号。对 \(u_i=(A+\zeta_p^i B)/((1-\zeta_p^i)p(A+B))\) 的幂类减去平均值后，令 \(E_i,O_i\) 分别为实部和奇部，\(E,O\) 为各自张成空间，\(\mathcal C\) 为非平凡偶权的圆分单位空间。[双变量反演 (S1)–(S11)](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#inversion-with-signed-cyclotomic-labels) 由全部 \(E_i\smile E_j+O_i\smile O_j\) 唯一恢复 \(E\) 与 \(\mathcal C\) 在生成元上的杯积。第一情形的另一组同余在[双分母相交时](research/FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md#common-roots-of-two-denominators)增加费马商末项，常规指标 \(0\le j<p-2\) 没有此项。

在第二情形 \(p\mid C\) 的整数边以及每个规范实态上，\(E\) 正是实际实范数比空间。若 \(\dim E\le4,\ \dim O\le1\)，则 \(E\) 落入所有圆分杯积的普通 Artin 共同核。若 Vandiver 成立且至多一组互异不规则偶指标 \(k_1<k_2<k_3\) 满足 \(k_1+k_2+k_3\equiv2\bmod p-1\)，[最高次数定理](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#three-alternating-tests-and-the-top-degree)对每态给出共同核结论，而且该核为零。故所有实比值在 \(K^+\) 开根，严格下降排除该素数的第二情形。两条推论都不限制普通类群总秩。

在原第二情形整数点，若 \(\dim E\ge2\)，把全部 \(u_i/u_j\) 的根添入 \(K\) 后，[不同边的一次矩乘积](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#first-moments-over-a-compositum)中必有一个处处不分歧的幂类不从 \(K\) 延拓。用实比值代替复比值时，对 \(\dim E=2\) 或满足 (R19) 的谱仍成立。这个结论用交换子证明扩张非交换，尚不能据此在原实域取得下降所需的一对根。

<a id="first-denominator-extra-rows"></a>

**六点轨道的首个非零导数分母。** 第一情形，普通类秩任意。设三条循环负比 \(t,u,v\) 及各自的倒数互异，令 \(D\) 为它们的乘法阶和 \(2\) 的最小公倍数。[存在性定理](research/FIRST_CASE_NONRESONANT_PRIME_BASES_AND_UNCONDITIONAL_FIRST_FAILURE.md)给出六处中实际第一个非零的导数分母 \(n\)。若非负整数 \(w\) 满足
\[
        2n+w<p,\qquad 2w(w+1)<2n+w,\qquad 4w^2<\varphi(D),
\]
则直到 \(2n+w\) 为止，每个不满足 \(D\mid r-1\) 的素底数 \(r\) 均有 \(q_p(r)=0\)。特别地第三项可由 \(2w^2\log3<\log p\) 保证。更强地，(L2) 的全部加权 Bernoulli 和消失，给出首分母的 (L11) 附加行。

证明对最早非零的加权和同时使用两个坐标比。由因子反演，两个比在 (L7) 内可以交换，乘子与分母不互素时也成立。(L8) 中连续幂次的系数比较将三个比的短幂配对；乘积 \(tuv=-1\) 迫使小阶或最后一个偶分母。前者违反 \(\varphi(D)>4w^2\)，后者用半分母的消失排除。[完整证明及整数复核 (L1)–(L11)](research/FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md#commuting-lerch-sums-beyond-twice-the-first-denominator)。三点轨道及六点矩阵在有限特征下的总体秩问题仍待处理。

<a id="first-finite-log-and-second-root"></a>

**第一情形的首个非零有限对数。** 任取普通类群总 \(p\)-秩，在原负坐标比轨道 \(G\) 上写 \(D_m(T)=\sum_{a=1}^{p-1}T^a/a^m,\ \Phi_m(T)=D_{p-m}(T)\)（\(2\le m\le p-2\)）。互补权在同一局部像中正交。对 \(t,u\in G\)，\(F_t(X)=(1-te^X)^{-1}\) 与 \(F_u(Y)\) 的积的 \(p-2\) 次齐次部分为零。将后者沿 \(Y=b(X+Z)\) 分解成 \(y^b=u\) 的部分分式，得到 (M2)。若 \(D_m\) 首次在 \(G\) 某处非零，下一项全零时，\(\Phi_m\) 必须在 \((G\cup(-G))\setminus\{1\}\) 全零。下一项也有非零值时，Eulerian 多项式 \(E_{m-1}\) 在 \(G\) 上有重根，且 \(p\mid\operatorname{num} B_{2\lceil m/2\rceil}\)。[商恒等式与两种后果 (M1)–(M6)](research/FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md#first-nonzero-log-and-all-quotient-markings)

| 原轨道 | 必须在全部点上为零 | 必须被 \(p\) 整除的 Bernoulli 分子 |
| --- | --- | --- |
| [六点，\(p>1026\)](research/FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md#symmetric-six-1024) | \(D_1,\ldots,D_{1024}\) | \(B_{p-m}\)，\(m=3,5,\ldots,1023\)，共 \(511\) 项 |
| [三点，\(p>10061\)](research/FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md#signed-diagonal-10000) | \(D_1,\ldots,D_{10000}\) | \(B_{p-m}\)，\(m=3,5,\ldots,9999\)，共 \(4999\) 项 |

两行各有整数复算。三点行用到了首个非零项在负二处的约束。这里的 \(m\) 与首个非零导数的分母不是同一指标。仍须对任意 \(p\) 排除首个非零项或从整点得到其他矛盾。

**第二情形换底后的限制。** 任取 \(p\ge11\) 与[实态](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)，\(n_i=(A+B)^2/d_i-AB,\ d_i=(1-\zeta^i)(1-\zeta^{-i})\)。若不同标号 \(a,b\) 的 \(\alpha=n_a/n_b\) 在 \(F\) 开不了根，添 \(Y^p=\alpha\) 得 \(L=K(Y)\)。它在 \(\pi=1-\zeta\) 完全分裂。下一组 \(N_i=Y+(1-Y)^2/d_i\) 的每一比值 \(\nu_{ij}=N_i/N_j,\ i\ne j\) 的理想是 \(p\) 次方。然而它的根扩张在至少 \(p-3\) 处全分歧。对原整数点，\(p\) 处中恰一处分裂、其余全分歧。证明在 \(\zeta=e^T\) 下读四个偶次对数系数。发生标号碰撞时，第四、六次等式固定了两个参数，第八次等式迫使其非零乘积为零。[全部局部分支 (R1)–(R7)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#adjoining-a-root-at-the-wild-prime)

在原整数点，对每个 \(i\ne j\)，\([\nu_{ij}]\) 的全部 \(\operatorname{Gal}(L/K)\) 共轭张成 \(p-2\) 维幂类空间，其中非零类无一处处不分歧。合并同一 \(L\) 的所有 \(i,j\)，所得不分歧部分恰由 \([n_b]\) 与满足 \(\sum e_i=\sum i^2 e_i=0\) 的不分歧类 \(\sum e_i[d_i]\) 从 \(K\) 延拓而来。对任意实态，每态至多一个首对可能不满足 (R8) 的假设。沿 \(F\) 中已有的严格下降，\([1-\alpha]\) 模不分歧部分按 (R12) 逐次递推。尚缺每个可达最小态上真正能在 \(F\) 开根的一对。[共轭、不分歧部分与真后继 (R8)–(R12)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#all-conjugates-over-a-single-root-field)

在可达态的每个野素处，一条下一步比值的共轭所生成的局部像维数恰为 \((p-1)/2-2-\iota(p)\)，其中 \(\iota(p)\) 为不规则指标数。每个非零类的跳数为 \(p-r\)，这里 \(r\) 是最小非零偶权。[准确局部像 (R13)–(R14)](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#local-image-of-one-conjugacy-orbit)

<a id="all-exponent-height-comparison"></a>

**两种情形共用的高度条件。** 设 \(B=2\,147\,483\,867\)，将剩余假想反例写成 \(x^p+y^p=z^p\) 的本原正整数解，\(p\ge B\)。因子分解给出 \(z>2^{p-1}\)，而 \(\operatorname{rad}(xyz)\le xyz<z^3\)。若能由同一整数点的圆分因子证明 \(z^p\le C_p\operatorname{rad}(xyz)^{\lambda_p}\)，其中 \(0<3\lambda_p<p\) 且 \(\log_2 C_p\le(p-1)(p-3\lambda_p)\)，便会同时排除所有剩余指数的两种情形。取 \(\lambda_p=2\) 时，一个满足 \(\log_2 C\le(B-1)(B-6)\) 的常数足够。上述因子分解只给出了下界，所需上界仍待证明。[推导与已公布常数的核对](research/INDEPENDENT_PROOF_GAP_AUDIT.md#all-exponent-height-window)

<a id="common-three-edge-height-test"></a>

**两种情形共用的整数筛与三边同余。** 在 \(\mathbb Z\) 中将本原点排成 \(0<x\le y<H\)，设 \(p\ge5\) 为素数。第一情形 \(p\nmid xyH\)，第二情形允许 \(p\) 整除任一位置。由三条圆分分解分别取 \(H-y,\ H-x,\ x+y\) 的正整数根 \(u,v,d\)，若对应坐标被 \(p\) 整除，先把线性因子乘 \(p\) 再开 \(p\) 次根。因 \(d\mid H,\ d\mid x+y\)，第三根整除已由前两根决定的 \(2H-x-y\)。固定 \(P\ge5\)，在所有 \(p\ge P\) 上一起筛，\(H\le X\) 至多留下 \(O_{P,\epsilon}(X^{2/P+\epsilon})\) 个不同高度。取 \(P=2\,147\,483\,867\) 涵盖现有有限区间以外的全部素指数。奇合数指数 \(m\) 的三个系数也可由 \(m\) 的素幂分配得到。再对指数 \(2m\) 使用平方坐标，则原高度 \(H\le X\) 中至多 \(O_{P,\epsilon}(X^{4/P+\epsilon})\) 个仍须检验。每个筛外的原高度对全部整数指数 \(n>2\) 同时成立。这些筛选在检验费马等式以前即可完成。[候选的构造与计数 (H1)–(H2a)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#three-linear-roots-and-candidate-heights)

对 \(p\ge37\)，再施加下引专题 §7 的必要实数界。写 \(E=x^p+y^p-H^p,\ (R_1,R_2,R_3)=(x/u,y/v,H/d)\)，置 \(r=\lfloor p/3\rfloor,\ (k_1,k_2,k_3)=(r,r,p-1-2r)\)。则 \(E=0\) 当且仅当三个 \(R_i^{k_i}\) 均整除 \(E\)。三根自动贡献的重数与这三个模数一起，给出一个大于 \(|E|\) 的整数因子。若第 \(i\) 边通过首层，另外两边的首层表达式之差必与 \(R_i\) 互素；三边均通过时，跨边公共素幂的乘积整除只依赖 \(p\) 的非零结式 (H6)。将三个二层条件合并，(H7) 只检验同一个正整数 \(T\) 的一次同余。(H8) 给出结式 \(B_p\)，在其素因子之外，\(T\) 在 \(R_1R_2R_3\) 各素因子上的重数必须恰好等于该乘积中的重数。一般反证还须证明至少一边在**自己的** \(R_i^{k_i}\) 上失败。上述结论不限制圆分域普通类群的秩。[三边判据、共同余数与重数 (H3)–(H8)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#three-cofactors-at-one-third-depth)

<a id="whole-cofactor-source"></a>

**三个完整余因子的同一个实圆分范数。** 在有理整数上写本原正解 \(x^p+y^p=H^p\)，其中 \(p\ge5\) 为素数。在 (H1) 中取三个线性根的乘积 \(U=uvd\)，令 \(w=(x+y-H)/U,\ V=R_1R_2R_3=xyH/U\)。第一情形取 \(\delta=1\)，第二情形取 \(\delta=p\)。记 \(K^+=\mathbb Q(\zeta_p+\zeta_p^{-1})\)，则整数
\[
 F_0=N_{K^+/\mathbb Q}\!\left(w^3-(2-\zeta_p-\zeta_p^{-1})U^{p-3}/\delta\right)
\]
由 \(p,\delta,U,w\) 决定。对具有 (H1) 完整线性根的整数候选，三边首层同时通过等价于 \(V\mid F_0\)。若三边第二层也都通过，则每个 \(q\mid V\) 在 \(F_0\) 中的重数恰好等于它在原坐标中的重数，并且在 \(K^+\) 中只由 \(q\) 上方的一个素理想贡献。这一计算对类群的秩没有要求。[范数与单位结式 (H9)–(H13)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#complete-cofactors-in-one-real-cyclotomic-norm)

同一组数据给出 \(Q(Y)\in\mathbb Z[Y]\)，满足 \(Q(0)=F_0\)，且 \(Q(V)\) 与费马误差的精确比例由 (H10) 给出。在 (H15) 的严格实数范围内固定 \(p,\delta,U,w\)，对应坐标符号的区间上恰有一个 \(Q\) 的实根。要得到整数点，此根必须恰等于整数 \(V\)，且 §8.3 的三次式必须按原三条线性幂完全分裂。对 \(p\ge37\)，反例还会给出 \(N=F_0/((p/\delta)V)>1\)，其与 \(p\,xyH\,w\) 互素。每个 \(q\mid N\) 都满足 \(q\equiv\pm1\bmod p\)，(H17) 用仅依赖 \(p\) 的多项式检验整个 \(N\)，保留每个素数的重数。这些整数条件能否同时满足仍待判定。[实根与外素 (H14)–(H16)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#unique-real-cofactor-and-external-prime) · [整个余商的检验 (H17)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#whole-complementary-norm-test)

还可将 \(V\) 从这个检验的右端消去。(H18) 给出只依赖 \(p\) 的整系数多项式 \(\mathcal D_p\)。模整个 \(N\)，原三个归一化坐标的首一三次式必须整除 \(\mathcal D_p\)。因此，清分母后在 \(x,y,-H\) 上所得三个整数的最大公因数必须被 \(N\) 整除，前两项严格为正。[坐标三次式的整除 (H18)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#whole-coordinate-cubic-modulo-quotient)

把所有外素按其重数计入二次特征后，第一情形的整商符号为 \((-1)^{(p-1)/2}\)，第二情形为一。用原整数线性根的同余和二次互反律独立计算，同样得到这两个符号。因此还须检验 (H18) 在整个余商上是否整除。[全体外素的二次互反 (H19)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#full-quotient-quadratic-reciprocity)

<a id="oriented-divisor-and-fixed-prime"></a>

**同一个定向除子容纳全部原余因子与整个外商。** 设 \(p\ge37\)，在两种情形的任一假想本原整数点，写 \(R_1R_2R_3=V\)，令 \(N\) 为 (H16) 的实际外商。在一个显式 CM 二次扩张 \(D/K^+\) 中，有范数一元 \(\Psi\)，其除子恰为 \(\prod_{q^a\Vert VN}(\mathfrak q^+/\mathfrak q^-)^a\)。对全部剩余指数，在固定素 \(2\) 上 \(\Psi\) 的剩余值为本原 \(p\) 次单位根，不能开 \(p^{v_p(2^{\operatorname{ord}_p(2)}-1)}\) 次根。另有 \(N^2V^5\equiv1\bmod p^4\)，且 \(N\) 的每颗素上至少一个规范根商在 (H48) 的同层不能开根。要完成反证，须从同一个整数点再取得一条迫使该根存在的条件。(H53) 给出可以比较的理想类阶，(H55) 说明仅用二次域范数一元会恢复底域符号。[证明 (H48)–(H55)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#oriented-divisor-and-fixed-prime) · [待办与转向条件](OPEN_PROBLEMS.md#open-branches)

<a id="independent-trace-layers-and-original-prime-characters"></a>

**三个完整余因子的原层迹与对边公因数。** 设 \(p\ge37,\ K=\mathbf Q(\zeta_p)\)。在第一或第二情形固定一个假想本原整数点，对 \(K\) 的普通类群总 \(p\)-秩不加限制。写 \(S=\sum a_i,\ x_i=-a_i/(S-a_i)=R_i/B_i,\ V=R_1R_2R_3,\ J_i=[p\mid a_i]\)。对 \(p\) 的任一正奇倍数 \(N\)，令 \(M_{i,N}=\Phi_p(R_i^N,B_i^N)/p^{1-J_i}\)，\(I_N\) 为 (H118)、(H136) 的迹分子。

在原层 \(N=p^b\)，固定任意 \(k\) 个不同偏移、任意模数 \(m\ge2\) 及有限素集。对每个充分大的 \(b\)，每层的 \(I_N\) 与三个 \(M_{i,N}\) 共 \(4k\) 列重数，在排除该素集后仍模 \(m\) 独立。证明由迹在三维环面单位点的互异单分支及 Corvaja–Zannier 幂和定理给出。另由野素极限 (H142)，第一情形中 \(v_p(I_{p^b})=b+v_p(\prod_i x_i^{L_i^*}-1)\) 对充分大的 \(b\) 成立，第二情形中 \(I_{p^b}/p\) 趋于一个非整有理单位。两种情形的任意有限素集外，均有无穷多原层的迹素避开同层三条圆分值。这里 \(L_i^*=P_i((P_j+P_k)/2)^2,\ P_i=p^{J_i}R_i^p\)。[原层独立性 (H136)–(H137)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#independent-valuations-in-every-high-window-of-the-original-tower) · [野素极限与真迹素 (H142)–(H143)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#the-p-adic-limit-and-primes-outside-the-high-original-layer-values)

在每颗 \(q\mid V\)，(H139) 给一个由原点决定的 \(q\) 进单零点。用它们一次选定正奇倍率 \(\mu\)，令 \(D=\operatorname{lcm}_{q\mid V}(q-1),\ N_n=\mu p^{1+Dn}\)。对任意有限素集，该固定族的奇重数外素在每个 \(q\mid V\) 上的二次符号向量张满 \(\mathbf F_2^{\omega(V)}\)。(H144) 还在同一对迹分子的外素乘积上独立指定一个 \(p\) 进剩余值。由此有无穷多不同迹素 \(r\) 满足 \(v_p(r^{p-1}-1)\le\min_{q\mid V}v_p(q^{p-1}-1)\)，并且在原塔和固定倍率族的三条边上都从未出现。全塔避开的结论使用这个与有限排除集无关的界。单颗符号的归属仍需单独确定。[固定倍率与全部原素字符 (H139)–(H141)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#all-original-prime-characters-on-one-fixed-multiple-of-the-tower) · [同一外素乘积 (H144)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#simultaneous-quadratic-signs-and-cyclotomic-depth-on-the-fixed-multiple)

约去三条单项分母的公共部分，可直接比较原完整余因子与一个对边公因数。置 \(\ell_N=\operatorname{lcm}_i M_{i,N},\ G_N=\prod_iM_{i,N}/\ell_N,\ \rho_s=p^{J_s}R_s\)。对 \(\{s,j,k\}=\{1,2,3\}\) 有
\[
 \widehat I_N=I_N/G_N^{p-2}\in\mathbf Z,\qquad
 (\rho_s/G_N)=(\rho_s/\gcd(M_{j,N},M_{k,N})),\qquad
 \gcd(M_{j,N},M_{k,N})\mid\mathcal D_{p,N}.
\]
这里 \(\mathcal D_{p,N}>0\) 只依赖 \(p,N\)。(H147) 把两条边的圆分根依次代回同一费马方程组成整数行列式，其 \(p\) 进赋值恰为 \(2p(p-1)N\)，除去此幂便得 \(\mathcal D_{p,N}\)。除有限个权重素外，一颗 \((\rho_s/r)=-1\) 的素若仍在 \(\widehat I_N\) 与某个层值相交，则对边两份最高分母重数相等，且两个首项相消。两种情形各有一份带全部线性根的局部证书，使消去后的重数任意。这使下一个整体比较具体落在同一原点于有限表中选取的标记、其对边公因数及表外的约分迹素。[共同分母与对边符号 (H145)–(H146)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#removing-the-common-denominator-and-the-opposite-pair-of-edges) · [只依赖于层的整数 (H147)–(H148)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#a-point-independent-integer-for-every-opposite-pair) · [两种情形的局部界限 (H149)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#marked-inert-common-poles-in-both-cases)

原幂理想的标记字符也能直接读到这个整商。令 \(\Psi(U)=((q/U),\chi_q(U))_{q\mid V}\)，其中 \(\chi_q\) 为阶 \(p\) 的原字符。由 (H117) 比较相邻两层的首项，再用 (H111)、(H142)，(H151) 将三条原理想字符在 \(\widehat B_{pN}/\widehat B_N\) 上的值归结为已知对边修正。(H153) 证明全部原素读数在第一情形的充分高原层至多取两组，在第二情形从第一层起至多取 \(2p\) 组。对同一整点，(H152) 的固定倍率族在外素乘积上可取全部 \((2p)^{\omega(V)}\) 组。[同一整商 (H150)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#three-character-products-after-both-common-factors-are-removed) · [原幂理想与外素 (H151)–(H152)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#original-power-ideal-characters-on-the-reduced-trace) · [原层的同时界 (H153)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#one-cyclic-subgroup-for-all-original-prime-readings)

直接保留原标记还给出逐颗外素的限制。(H154) 在对边交素分别检验两个圆分标记，排除了 (H149) 的两份局部证书。令 \(f_r=\operatorname{ord}_p(r)\)，若 \(v_p(r^{f_r}-1)=1\)，则原幂理想等式在 \(\mathbf F_{r^{f_r}}\) 的剩余值恢复三份固定归一化数 \(d_s\)，它们只由原点的野处数据决定。第一情形必须有 \(d_{s+1}(2-d_s)=4\bmod p\)，第二情形从野边起必须为 \((1,0,2)\)。(H156) 穷尽 \((p,r)=(37,73),(59,353),(67,2411),(271,541)\) 的全部 \(3370\) 个归一化单位剩余点，四种标记均无幸存者。在这些已覆盖指数处，判据单独排除第一情形，并迫使假想第二情形点的野坐标被相应 \(r\) 整除。[两个标记的幂检验 (H154)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#marked-power-ideal-sieve-on-the-two-opposite-poles) · [同一野处相位与完整计算 (H155)–(H156)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#the-same-wild-normalization-at-every-shallow-trace-prime)

<a id="exterior-character-compatibility"></a>

**从一个标记恢复同一条边。** 两种情形，\(p\ge37,\ K=\mathbf Q(\zeta_p)\)，普通类群总 \(p\)-秩任意。记 \(k_r=(r^{f_r}-1)/p\)。对 \(r\nmid2p\prod_i a_i\)，把 (H110) 的 \(T_s^p=(B_s^{\rm lin})^\Theta\) 在 \(\zeta\mapsto z\) 处的剩余值记为 \(D_s(z)\)。由 Gauss 和商的 Frobenius 作用及整 Stickelberger 算子，
\[
 T_s(z)^{k_r}=\lambda_s(r)(z)^{f_r},\qquad
 (B_s^{\rm lin})^{(c-\sigma_c)\Theta/p}
       =T_s^c/\sigma_c T_s\in K^{\times p}\quad(p\nmid c).
\]
在 \(p\mid k_r\) 时左式直接读作 \(D_s(z)^{k_r/p}=\lambda_s(r)(z)^{f_r}\)。在 \(p\nmid k_r\) 时，右式的剩余幂检验确保各标记的开根选择一致。同一素上由此排除一批通过 (H155) 的候选。[证明 (H157)–(H158)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#reading-the-actual-prime-in-any-residue-degree) · [相容性及例子 (H167)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#integral-stickelberger-tests-at-all-markings)

**必须保留哪些全局条件。** 对同一假想整数点，若给原来的指标 \(p\mu g^n\) 乘上固定线性多项式 \(1+Cn\)，则 (H159)–(H162) 使两颗深度一的素能给出整个外素乘积的全部指定读数，其余素的带重乘积读数平凡。若坚持固定倍率，允许各素取不同的固定局部点，并且只匹配原 \(R_s\) 的平方类与标记字符，则即使加入上面全部检验，仍能在同两个层数实现所选素上的任意重数差。证明用费马曲线上三个尖点族的幂类关系、有限域覆盖的点数界以及提升后的非恒定解析零点。故尚需利用同一整数点、事先固定的倍率和完整支撑的联系，或回到原层给出与 (H150)–(H151) 冲突的第二个整商公式。[同一整数点的变倍率族](research/INDEPENDENT_PROOF_GAP_AUDIT.md#one-or-two-primes-for-the-whole-changing-product) · [固定倍率的有限局部模型 (H163)–(H166)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#fixed-multiplier-and-local-points-at-prescribed-depth)

<a id="three-independent-quadratic-characters"></a>

**三个完整余因子共用的二次字符。** 在两种情形的任一假想本原整数点，取素数 \(p\ge37\)，底域 \(K=\mathbf Q(\zeta_p)\)，普通类群总 \(p\)-秩任意。令 \(D_s=[2\mid a_s],\ J_s=[p\mid a_s],\ J=\sum J_s\)。对每个单位 \(u\in\mathcal O_K^\times\)，把其二次剩余符号沿 \(R_s\) 的原标记素按重数相乘，结果是 \((u\bmod(1-\zeta_p)\,/\,p)^{D_s+J_s}\)。在任一层 \(N=p^{b-1},\ b\ge2\)，对相应圆分值 \(M_s\) 的标记素也得到这个符号。因而 \(D_s\ne J_s\) 时，两侧各有奇重数素。若 \(V=\prod R_s\) 是平方，必处于第二情形且 \(2p\mid a_w\)，三个 \(R_s\) 均为平方。[单位互反式 (H122)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#quadratic-unit-characters-on-the-original-and-outer-ideals)

令 \(U_N=|I_N|/p^{v_p(I_N)},\ c_N=N(p-1)(p-2)/3,\ P_s=p^{J_s}R_s^p\)。对每个 \(R_s\) 尽量反复开整数平方根，直至得到非平方整数 \(C_s\)。三条边互素，各保留一颗奇重数素，所以 \(\mathbf Q(\sqrt{C_1},\sqrt{C_2},\sqrt{C_3})\) 为八次扩张。它们在同一个分子上的取值满足
\[
 \left(\frac{C_s}{U_N}\right)=\left(\frac{2c_N(P_j+P_k)}{C_s}\right)
 \quad (s=1,2,3),\qquad
 \left(\frac{V}{U_N}\right)=\left(\frac{c_N}{V}\right).
\]
第一式在 \(V\) 为平方时仍保留全部三个字符。以原重数在外素的全部标记上取范数时，所得总符号已由 (H123) 决定。还需从同一整数点对外素符号的带重乘积给出独立限制。[外素及线性根 (H123)–(H124)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#trace-symbols-on-linear-roots-and-cofactors) · [三个独立字符 (H131)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#three-independent-cofactor-characters-even-for-square-products)

在剩余平方情形，写 \(p-1=dm\)，\(d\) 是二幂，\(m\) 为奇数。取 \(K\) 的 \(d\) 次子域 \(L\)，令 \(\Pi=N_{K/L}(1-\zeta_p)\)。野边的适当带符号范数在 \(L\) 为平方，故另一坐标对的每个奇素因子 \(r\) 满足 \(r^m\equiv(-1)^{(r-1)/2}\bmod p\)。另两条完整余因子的每颗素都须在 \(K(\sqrt{\sigma\Pi}:\sigma\in\operatorname{Gal}(L/\mathbf Q))\) 完全分裂。该域在 \(K\) 上的次数恰为 \(2^{1+d/2}\)。野余因子的每颗素在原标记处另须通过 (H129)，对每个 \(p\) 至少有一个非平凡的单位字符。只要从同一整数点强制一次失败，就能排除该平方情形。[子域中的平方判据 (H125)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#square-cofactors-in-the-cyclic-two-power-subfield) · [两条奇边 (H126)–(H128)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#fixed-splitting-fields-for-square-cofactors) · [原野边 (H129)–(H130)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#marked-unit-test-on-the-wild-square-cofactor)

还能消去每层共有的原坐标和因子。置 \(S=\sum a_i,\ w=S/\prod_i|t_i|,\ w_0=|w|/p^{v_p(w)}\)。由 (H132)，\(w_0\mid U_N\)，且 \((C_s/w_0)\) 有只含原根的公式。在 \(B_N^\circ=U_N/w_0\) 上，三个外素符号的目标值因而都已确定。对层移位 \(\mathcal T E_N=E_{pN}\) 取组合 \(\prod_{\ell=0}^{j-1}(\mathcal T-p^{2\ell+1})E_N\)，在 \(w_0\) 上的重数至少提高到原重数的 \(2j+1\) 倍，在 \(V\) 上至少为 \(\min(p,2j+1)\) 倍。(H134) 的 \(p=67,\ r=2411\) 局部点满足 \(r\nmid S\)，三条余因子都是当地平方。该素可在余商中取任意正重数，同时三个指定二幂根的符号可局部独立选取。要得到全局矛盾，仍须使用各外素由同一组整数根联系起来的条件。若 \(p\equiv3\bmod4\) 且偶坐标与 \(p\) 互素，第一情形及偶、野坐标不同的第二情形在每对相邻层都必须产生一颗不整除 \(2pS a_1a_2a_3\) 的素，在偶边的二次域不分裂，且该素在两层迹分子中的重数奇偶不同 (H135)。 [除去共有因子和复合迹 (H132)–(H133)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#removing-the-forced-coordinate-sum-from-the-trace) · [余商的局部检验 (H134)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#local-symbol-vectors-after-the-coordinate-sum-is-removed)

<a id="three-second-layer-values-and-the-original-point"></a>

**三个二层圆分值与原整点。** 在第一、第二情形任一假想本原点，取 \(p\ge37,\ K=\mathbf Q(\zeta_p)\)，记 \(a_1^p+a_2^p+a_3^p=0\)，且 \(J_i=[p\mid a_i]\)。归一化三条边的 \(x_i=-a_i/(a_j+a_k)=A_i/B_i\)，取正的既约分子分母，\(R_i=A_i\) 是完整余因子。取 \(H_i=p^{-(1-J_i)}\Phi_{p^2}(A_i,B_i)\)。由 \(H_i\) 的每个素因子 \(\ell\)、重数 \(v_\ell(H_i)\) 和模 \(\ell\) 的 \(p\) 次单位根 \(x_i^p\) 可在 \(K\) 内组成 Jacobi 和乘积。任选 \(q_s\mid R_s\)，在这三颗素上评价三个乘积所得的对数矩阵，逐行除以 \(p^{v_p(q_s-1)-1}\) 后，行列式为 \(-(1+\sum_iJ_i)\bmod p\)。因此每个 \(H_i\) 可各取一颗不同素数，其重数的 \(p\) 赋值受 (H109) 约束。此结论适用于二层本身及所有更高层，对普通类群总秩无假设。[乘积及三素定理 (H107)–(H109)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#jacobi-sums-on-the-three-second-layer-values)

在 \(q^e\Vert R_s\)，另外两条边的乘积各取去掉已知单位根后的首项，就给出原标记 \(-a_j/a_k\bmod q\)。Hensel 提升至 \(q^{pe}\)，再用原高度界，合并后唯一恢复 \(-a_j/a_k\) 和本原点至共同符号。三个未标记的 \(R_i\) 又能独立算出两边乘积模 \(R_s^p\) 的值。由此可用原标记恢复已证反向乘积中的字符。第二情形的九个反向乘积全为一；(H108) 的非零行列式与这些等式相容。[原理想的反向公式 (H110)–(H111)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#original-cofactors-tested-on-the-second-layer-primes) · [坐标及标记 (H113)–(H115)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#recovering-a-coordinate-ratio-from-one-marked-external-value)

令 \(V=R_1R_2R_3\)。在 (H117) 中，用 \(P_i=p^{J_i}R_i^p\) 加权三个 Jacobi 乘积与其逆的差，再在 \(K/\mathbf Q\) 取迹，得到一个有理数 \(E_p\)。对全部 \(q^e\Vert V\) 同时有 \(v_q(E_p)=2e\)，其模 \(q^{3e}\) 的值也由完整余因子给定。若能从全局另证其中一颗素要求 \(v_q(E_p)>2e\)，即得到两种情形共用的矛盾。对当前输入，局部展开已经精确到该位；全局附加关系仍待证明。[外边预测与有理迹 (H116)–(H117)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#one-rational-trace-on-all-three-original-cofactors) · [动态待办](OPEN_PROBLEMS.md#both-cases-height)

**消去分母后的同一个整数。** 在三条边同取 \(N=p\)。记 \(H_i\) 为上述二层值、\(D=(H_1H_2H_3)^{p-2}\)。(H118) 证明逐边迹的既约分母恰为 \(H_i^{p-2}\)，且 \(I_p=DE_p/(8V^2)\) 是与 \(V\) 互素的奇整数。在第一情形 \(I_p\equiv p\bmod4\)，第二情形 \(I_p\equiv1\bmod4,\ v_p(I_p)=1\)。写 \(c_p=p(p-1)(p-2)/3\)。二次互反消去符号、分母和野素的贡献，给出
\[
 \prod_{\substack{r\nmid 2pV\\ v_r(I_p)\ {\rm odd}}}
 \left(\frac{V}{r}\right)=\prod_{s=1}^3
 \left(\frac{2c_p(P_j+P_k)}{R_s}\right),
 \qquad \{j,k\}=\{1,2,3\}\setminus\{s\}.
\]
右端完全由原余因子给定；左端比较的是同一个整数 \(I_p\) 的全部相关素因子。模 \(73^2\) 的 \(p=37\) 局部点有 \(v_{73}(I_p)=1,\ (V/73)=-1\)，四种线性根标记都能提升。余下的证明须在全局控制这些负号的总数奇偶。在上述 \(73\) 进点有 \(E_p'(6)\equiv-11\bmod73\)，因而 \(I_p\) 和相邻层比 \(I_{p^2}/I_p\) 在该线性根覆盖分支上均无法写成常数乘函数域范数。若 \(V\) 是平方，(H120) 两边恒为一。(H131) 以新的重数给出三个独立字符，(H127) 与 (H129) 进一步限制该情形的三条边。[相邻层及函数域检验 (H121)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#a-function-field-norm-test-at-73) · [分母与 \(2,p\) 的读数 (H118)–(H119)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#integer-numerator-and-the-primes-two-and-p) · [互反式与局部证书 (H120)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#quadratic-reciprocity-for-the-integral-trace)

<a id="bottom-layer-norm-and-its-discrepancy"></a>

**原费马幂与未取幂参数在第一圆分层相差什么。** 取两种情形的同一个假想本原整点，记 \(x_i=-a_i/(a_j+a_k)=A_i/B_i\)。置 \(Y_x(Z)=(Z-x)/(1-Zx)\)，在 \(K=\mathbf Q(\zeta_p)\) 令 \(G_0=\prod_iY_{x_i}(\zeta_p)\)、\(G_1=\prod_iY_{x_i^p}(\zeta_p)\)、\(h=G_0/G_1\)。在每颗 \(q^e\Vert R_s\) 上，\(h\) 在 \(\zeta_p\mapsto(-a_j/a_k)^{\pm1}\bmod q\) 的两个标记处等于 \(\zeta_p\bmod q^e\)，其余标记为一。两个特殊标记来自原整数等式所确定的恰为 \(e\) 阶的零点与极点。对 (H89) 涵盖的全部剩余指数，选 §17 的循环换底 \(M_1/K\)。若 \(\sigma_a\zeta_p=\zeta_p^a,\ n_a\equiv a^{-1}\bmod p\)，则 \(\zeta_p^{-1}\prod_a\sigma_a(G_0)^{n_a}\) 是元素范数。对 \(G_1\)，其原像类 \(Y_1\) 仍有精确阶 \(p\)，且在第二圆分层的相对类群商中仍非零；加权 \(h\) 的原像类恰等于 \(Y_1\)。[两个标记与实际范数 (H102)–(H103)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#the-two-exceptional-markings-at-the-bottom) · [两个换层映射 (H100)–(H101)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#bottom-cyclotomic-layer-and-transfer)

**原域中的整数检验。** 对两种情形每个 \(p\ge37\)，修正项 \(h\) 的除子完全由 \(pSa_1a_2a_3\) 之外的素数给出。前三个剩余整数是 \(\big((a_j+a_k)^p-a_j^p-a_k^p\big)/(p\,a_j a_k(a_j+a_k)w)\)，其中 \(w=(\sum a_i)/\prod|t_i|\)；另外三个为剥去野素的 \(\Phi_{p^2}(A_i,B_i)\)。前三个整数模整个 \(\prod|t_i|\) 两两相同。六者任意两项的公因子都有只依赖 \(p\) 的有效上界。(H104) 给出必有一颗外素违反的逐素整除条件，所需的重数与标记均可从这六个整数读出。对原费马线性因子的函数恒等式及其标记根覆盖，特征零纤维上的一个简单除子已经排除直接相乘得到 \(p\) 倍除子的办法。两种情形的全局反证仍需原整点给出额外的外素约束。[重数检验 (H104)–(H105)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#a-prime-in-the-divisor-of-the-bottom-correction) · [层间分离与有效公因子](research/NORMALIZED_ROOTS_ON_THE_OUTER_BRANCH.md#separating-two-cyclotomic-values-on-the-fermat-curve)

在同一个底层域中，令 \(P_n=\prod_iY_{x_i^n}(\zeta_p)\)。对 \(1\le n<p\)，其原像类在分圆特征上的分量恰为 \((1-n^{-1})Y_1\)，而 \(P_p\) 给 \(Y_1\)。所以从原等式证明平方输入 \(P_2\) 的同一分量消失，也足以反证。[小幂的准确读数 (H106)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#which-small-powers-give-the-bottom-norm)

<a id="two-prime-test-at-the-original-fermat-power"></a>

**把三份完整余因子与三条线性根配对。** 对 \(p\ge37\) 的任一假想本原解，在 \(F=\mathbf Q(\zeta_{p^m})\) 的同一充分高层取 (H80) 的三个主理想 \(\mathfrak b_i\)，令 \(\mathfrak B=\prod_i\mathfrak b_i\)。对 \(q\mid R_s,\ r\mid |t_k|,\ r\ne p\)，(H88) 构造只在 \(q,r\) 分歧且在 \(p\) 完全分裂的循环 Kummer 扩张。第 \(i\) 个理想的字符是 \(\zeta_p^{[i=s]+[i=k]}\)，故乘积的字符是 \(\zeta_p^2\)。两种情形均可在偶坐标固定 \(r=2\)。第一情形 \(p\ge37\)、第二情形 \(p\ge257\) 时，每边可取独占的 \(q_s,r_s\equiv1\bmod p\)，得到矩阵 \(2I_3\)。这覆盖全部剩余指数。此时三组分歧素互不相交，乘积不属于任一单素的惯性群。[两素构造 (H87)–(H89)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#two-tame-primes-for-the-original-product)

固定一对同边素数，按 (H90) 取导子为 \(qr\) 的实循环域 \(K_\theta\)，令 \(M=FK_\theta\)。在足够高的层上，设 \(k_*=\min(v_p(q-1),v_p(r-1))\)，\(p^A\) 为修正理想 \(\mathfrak C=(1-\zeta)^{1-J}\mathfrak B\) 成为整理想范数的最小正幂。成为主分式理想范数的最小正幂恰为 \(p^{\max(A,k_*)}\)。相应范数原像在普通类群商中的阶恰为 \(p^{\max(0,k_*-A)}\)。局部约束已决定这两个幂次。全局反证仍须从原整数点另外推出该类满足不相容的关系，或直接迫使 (H88) 中一个实际乘积的字符为一。[范数幂定理 (H94)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#exact-first-principal-norm-power) · [当前共同问题](OPEN_PROBLEMS.md#both-cases-height)

**在同一个普通类群中同时取得三份范数原像。** 固定上述三对独占素数。(H95) 可以另选一颗辅助素数 \(\lambda\)，使三理想的全部实际支撑及 \(p\) 都在一个实循环域 \(K'/\mathbf Q\) 完全分裂。取 \(M'=FK'\)，三理想同时有整理想原像 \(\mathfrak c_i\)。它们在 \(Q=\ker(N:\mathrm{Cl}(M')\to\mathrm{Cl}(F))/(\tau-1)\mathrm{Cl}(M')\) 中的类由原理想唯一决定，\(\tau\) 为 \(\operatorname{Gal}(M'/F)\) 的生成元。若 \(\prod_i[\mathfrak c_i]^{e_i}=1\)，则每个 \(e_s\) 均被 \(p^{\min(k_{q_s},k_{r_s})}\) 整除。三份 \([\mathfrak c_i/\bar{\mathfrak c_i}]\) 的全部关系由七颗分歧素上方的有限剩余群矩阵 (H97) 确定。下一步须利用 (H80) 三个生成元来自同一费马整数点，逼出一个违反该整除条件的关系。原像存在性已解决。[一颗辅助素的证明](research/INDEPENDENT_PROOF_GAP_AUDIT.md#one-auxiliary-prime-for-all-three-ideals) · [关系系数与精确阶](research/INDEPENDENT_PROOF_GAP_AUDIT.md#class-relations-at-the-seven-primes)

本轮同时确定了整数层面的重数约束。固定任意层宽，在同一假想点的所有充分高层上，三边各层剥去野素后的全部有理范数模有理 \(p\) 次幂独立。故可选与这些范数等数目的不同有理素数，使赋值矩阵模 \(p\) 可逆。阈值依赖于点和层宽。[定理 (H98)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#independence-of-the-rational-norms-modulo-powers)

**修正乘积的准确类阶。** 设 \(k_*=\min(\max_s v_p(q_s-1),\max_s v_p(r_s-1))\)。对每个充分高的同一层，用 (H98) 保证的一颗总重数非零模 \(p\) 的素数，可以另选辅助素，使修正乘积 \(\mathfrak C=(1-\zeta)^{1-J}\prod_i\mathfrak b_i\) 的原像类在 \(Q(M'/F)\) 中的阶恰为 \(p^{k_*}\)。这时 \(\mathfrak C^{p^{k_*}}\) 已是主分式理想范数；若从原整数点推出 \(\mathfrak C^{p^{k_*-1}}\) 也是，就排除两种情形。辅助域和圆分层随点选择。[(34)–(35) 的证明](research/ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#auxiliary-prime-with-the-minimal-principal-norm-power) 对与复共轭之商，(H99) 已在每个允许的层将三个类的全部关系精确化为六个同余；乘积的准确阶同为 \(p^{k_*}\)。所以在第一个允许的圆分层，只需能从原整数等式推出这个共轭商类被 \(p^{k_*-1}\) 消去，即足以反证。[六处同余 (H99)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#six-residue-conditions-for-the-conjugate-quotients)

<a id="whole-roots-and-moving-prime-exponents"></a>

**三份完整余因子在同一数域的共同检验。** 固定素数 \(p\ge37\) 及任一情形的假想本原整数点。对三个完整余因子 \(R_s\) 取 \(h_s=v_p(R_s-1),\ h=\max(2,h_1,h_2,h_3)\)，并在 \(F=\mathbf Q(\mu_{p^h})\) 中同时添入 \(R_s^{1/p^{h_s}}\)，得固定阿贝尔扩张 \(L/F\)。在同一个第 \(h+1\) 层，(H80) 用原来的 \(p\) 次幂写出三个去野主理想 \(\mathfrak b_i\) 的生成元。它们的 Artin 元在 \(\operatorname{Gal}(L/F)[p]\) 中线性无关。三者的乘积恰生成 \(p\) 处的分解群，阶为 \(p\)，在三个单独的根式扩张中都非平凡。证明中两种情形的字符矩阵仅在野坐标行相差一个已知向量，其行列式的非零因子分别为一和二。[共同定理、生成元及分解群 (H78)–(H82)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#three-cofactor-artin-elements-at-the-fermat-power)

归一化的三因子乘积在完整模数 \(V=R_1R_2R_3\) 的平方上满足一条共同同余。(H84) 保留各 \(q\mid V\) 的确切重数，(H85) 则在野处重现同一个非平凡字符。若能利用整数费马等式，证明同一乘积理想在任一单根扩张中落入 Artin 核，即可同时排除两种情形。这一步仍待证明。(H86) 已给出相邻层有理范数差的既约分子与 \(V^3\) 的公因子恰为 \(V^2\)。另有三颗不同素检验同一个由三份余因子构成的有理数，其选择和适用层数见 (H81)。[原余因子符号矩阵 (29)–(30)](research/ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#rational-cofactor-symbol-matrix) · [同余与剩余缺口](OPEN_PROBLEMS.md#both-cases-height)

**同一整数点的完整根与高层素数。** 固定素数 \(p\ge37\)，取任一情形的假想本原整数点 \(a_1=x,a_2=y,a_3=-H\) 及 \(L_i=\sum_{j\ne i}a_j\)。写 \(-a_i/L_i=A_i/B_i\) 为既约正分数，\(T_{i,b}=\Phi_{p^b}(A_i,B_i)\)。对任意固定 \(J\ge0\)，充分高的连续 \(J+1\) 层中，这 \(3(J+1)\) 个整数乘法独立。每个位置都能选出一颗不同的温和素，其在该位置的重数，严格大于它在另两条边直至窗口末层的总重数。即使把所有非零高层费马误差的重数加入右端，并把右端乘以任意预定正整数，仍有这样的素。证明将带重数的公因子上界用于一个严格对角占优的赋值矩阵。[不同素的证明 (H69)–(H73)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#distinct-primes-in-a-window)

三条线性因子全开根、根以完整重数整除对面坐标，在两种情形都有本原整数模型；这些模型的费马幂和非零。对取自同一点的任意固定有理输入，(H72) 算出其幂点上一项固定有理函数的累乘值与 \(T_{i,b}^m\) 的对数公因子主项，包括约分消去的重数。原费马等式尚需约束随 \(\ell\mid T_{i,b}\) 而变的 \((\ell-1)/p^b\) 次幂剩余符号。在每种相位均能选无穷多个层，使每颗温和素的这个指数至少为常数乘 \(\log b\)。[整数模型及误差](research/INDEPENDENT_PROOF_GAP_AUDIT.md#complete-roots-and-higher-errors) · [固定有理函数 (H71)–(H72)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#rational-input-power-tests) · [随素数变化的指数 (H74)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#distinct-primes-in-a-window)

**把高阶见证降到一个固定数域。** 对固定边 \(i\) 和相位 \(r\)，取 (H62) 的 \(d=d_{i,r}(G)\)，令 \(h=d+1,\ F=\mathbf Q(\mu_{p^h}),\ L=F(\sqrt[p^h]{G})\)。把 \(A_i^{p^{b-h}}-\zeta_{p^h}B_i^{p^{b-h}}\) 的主理想去掉唯一可能的野素因子，得 \(\mathfrak a_b=(u_b)\)。(H75) 证明在每个充分高的同相位层，其在 \(L/F\) 的 Artin 元恰有阶 \(p\)。把 (H73) 的全部比较整数之积记为 \(P_i\)，取 \(D_b=\gcd(N\mathfrak a_b,P_i^{p^h})\)。带标记理想 \(\mathfrak d_b=(D_b,u_b)\) 的范数恰为 \(D_b\)。若两理想的 Artin 元不同，就有同一颗素既具有 (H62) 的高阶符号，又在本边有 (H73) 的占优重数。若能从原始非线性余因子等式推出 \(\operatorname{Art}_{L/F}(\mathfrak a_b)=1\)，即可排除该点。小公因子的对数估计仍允许它承载一个阶 \(p\) 的 Artin 元。[固定域上的证明 (H75)–(H77)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#fixed-field-artin-test)

<a id="new-primes-on-each-original-edge"></a>

对第一、第二情形的同一个假想本原整数点及 \(p\ge37\)，令 \(x_i=-a_i/(S-a_i)=A_i/B_i\) 为既约分数。三条实际序列 \(T_{i,b}=\Phi_{p^b}(A_i,B_i)\) **各自**在每个充分高的层含一颗 \(\ell\nmid pUVwN\)，在那里 \(G=1-\kappa\prod_i(S-a_i)/S^3\) 的剩余符号至少有阶 \(p^{b-d_{i,r}}\)。\(r\) 是层数在有限周期内的位置，\(d_{i,r}\) 和起算层可由该点计算。对 \(g\) 亦然；同一边在不同层给出互异素数。证明先算尽野符号，再用外商上各个实际素的 Coleman 迹以及三份互素整数 \(R_i\) 的对数线性无关性确定新增支撑的阶。[逐层定理 (H60)–(H62)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#wild-and-new-prime-support)

能否用整数点的三个线性根排除这样高的阶？固定任一层，令 \(\eta\) 为该层的本原根，\(u=a_j/(S-a_i)\)。在 \(u^p+(1-u)^p=\eta^p\) 的每一特征零分支上，两条标记开根条件的野赋值都是 \(p\) 的倍数，而 \(G\) 的赋值为 \(3-p\)。切博塔廖夫定理因而给出无穷多有理素数，使这一层的费马方程和三个线性根同时成立，并且 \(G\) 的剩余符号达到最大阶。全局缺口是固定同一组有理坐标后的跨层约束。[单层模型 (H63)–(H65)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#new-prime-local-conditions)

在同一个假想整数点上还可比较两条不同的边。固定 \(C\ge0\)，一条边的第 \(b\) 个圆分值与另两条边直到第 \(b+C\) 层的全部整数差的公因子，对数为 \(o(p^b)\)。原圆分值本身的对数有正的 \(p^b\) 主项。若三份完整余因子强制上述公因子在无穷多层占原值对数的固定正比例，即得全局矛盾。这一步尚未证明。单层模型中甚至可以同时使另两边在所选素处具有偶数阶，从而避开它们的所有 \(p\) 幂层。 在 (H68) 中，另外两条边在整份去野圆分值上的 Jacobi 符号各为正一。 [固定同一整点的上界 (H66)–(H68)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#one-point-across-layers)

<a id="whole-original-source-at-a-moving-level"></a>

对任一这样的整点，(H56) 还确定了一个同时适用于三边的非平凡层。取 \(b_*=v_p(V-1)\)，在 \(K_{b_*}\) 将三条互反式相乘，原余因子按原重数贡献的乘积恰有阶 \(p\)。因此其余素必须合计补偿一个指定的非平凡值。(H57) 在 \(b=2\) 无条件消去野项，(H58) 给实际外素的三边合成分式。[完整推导 (H56)–(H58)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#whole-original-source-at-a-moving-level)

<a id="regular-weights-on-selected-outer-primes"></a>

**三个完整余因子的共同外素检验。** 对两种情形，(H42) 在 \(K^+=\mathbf Q(\zeta_p+\zeta_p^{-1})\) 将外部理想的类确定为三个原根理想类之和的负值，并保留 \(N\) 的原重数。对每个 \(q\mid N\)，在该理想选定的位置对原费马因子的一对共轭取比，所有正则偶指标 \(\ell\) 的加权乘积都必须是 \(p\) 次幂。每个尚未覆盖的 \(p\) 上，取 \(\ell=2,4,\ldots,26\) 并取两条边，26 个条件有一条权二互补关系，余下 25 个在任一有序分支上都独立于三根的旧标记。[外部理想](research/OUTER_QUOTIENT_IDEAL.md#outer-ideal) · [全部权的秩 (H43)–(H44a)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#regular-weights-at-the-whole-quotient)

对固定 \(p\) 的全部有理素，可能成为 \(N\) 素因子的集合有自然密度至多 \(6\nu p^{-D}\) 的上覆集，其中 \(\nu=(p-5)/2\)，\(D\) 由 (H44a) 给出。关键的整数问题是从原三元组迫使同一个 \(N\) 含有一颗不通过的素。第一情形另可在真实首分母上结合四项有限对数关系及混合行。[禁素与可行提升](research/INDEPENDENT_PROOF_GAP_AUDIT.md#new-forbidden-primes-after-marking) · [第一情形首分母 §7](research/FIRST_CASE_ACTUAL_DERIVATIVES_AND_GROWING_LERCH_CONDUCTORS.md#first-carrier-fibre-cycles)

同一计算在三个原余因子 \(R_i\) 的素因子处给出另一项限制。对 \(T_b=\sum_{d=1}^{p-1}d^b[1-\zeta_p^d]\)，每个剩余指数上，所有 \(q\mid R_1R_2R_3\) 均须在 \(\mathbf Q(\zeta_p)\) 添入 \(T_2,T_4,\ldots,T_{24}\) 的 \(p\) 次根所得的同一个固定域中完全分裂。权二在这些素处的固定剩余值本身是全局 \(p\) 次幂，权四首先读出 \(T_2\)。[原余因子上的三角关系 (H43a)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#fixed-cyclotomic-weights-at-original-cofactors)

对每条边，(H46) 已将整个指定外部理想上的一次幂剩余符号写为原余因子上的符号乘积，保留全部重数；正则权的乘积恒为一。改用规范 \(p\) 次根后，(H47) 在原余因子 \(R_i\) 的每一颗指定素上给出共轭商的剩余值 \(\zeta_p^{-1}\)。若 \(q\mid R_i\) 且 \(b_q=v_p(q-1)\)，此值在剩余域能开 \(p^{b_q-1}\) 次根，在 \(p^{b_q}\) 次处失败。要产生全局矛盾，须从同一整数点的其他支撑或外部理想迫使这个根存在。[实际互反与首个失败层数](research/INDEPENDENT_PROOF_GAP_AUDIT.md#oriented-reciprocity-on-the-actual-quotient)

<a id="three-slopes-one-marked-branch"></a>

**三条斜率同时通过意味着什么。** 设 \(p\ge37\)，在有理整数上取第一或第二情形的 (H1) 候选。特征零中，从全部标记提升分别取三个归一化坐标 \(t_i/\sum t_i\)，若三数之和为一，(H39) 证明这三个值来自同一个带标记提升。这补上了 (H36) 单独消元后可能出现的分支拼接问题。每张斜率在外素分支只消失一阶，故在假想反例上，固定有限例外素之外，每个 \(F_i(n_i,d_i)\) 恰好保留 \(N\) 在该素处的原重数。[逐素重数 (H38)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#exact-orders-at-all-three-slope-indices) · [三坐标匹配 (H39)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#three-root-slopes-match-one-branch)

记 \(G=\gcd_i |F_i(n_i,d_i)|,\ E=x^p+y^p-H^p\)。对通过 (H25) 前置条件的候选，有可计算的 \(1\le C\le p^{p^{14}}\) 使
\[
 \gcd(N,E)\mid\gcd(N,G)\mid C\gcd(N,E).
\]
在 \(N/\gcd(N,C)>H^p\) 时，三斜率同过 \(N\) 与 \(E=0\) 等价；第二情形的全部剩余指数均可先用必要高度下界达到这一范围。若有反例，整个 \(G/N\) 还必须整除一个只依赖标记和指数的整数。下一步须从同一组三个完整余因子的算术性质证明实际 \(N\nmid G\)，或由原点产生严格下降。[整数候选的反向检验 (H40)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#common-slope-test-on-integral-candidates) · [整个公因数 (H41)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#whole-gcd-of-the-three-root-values)

<a id="three-roots-and-reduced-denominator"></a>

**从三条完整根约束指定余商。** 在 (H1) 的有理整数点上，写 \(t=(-u,-v,d)\)。第一情形任选 \(i\)，第二情形取野坐标。约简斜率 \((t_j+t_k)/t_i=-h/(\delta B_*)\)，其中 \(B_*\) 保留 \(|t_i|\) 中使 \(-t_j/t_k\) 模素数恰为 \(p\) 阶的全部素幂。整数 \(h\) 满足 \(0<h<2\delta^{1-1/p}B_*\)，而
\[
 |t_jt_k|\mid\left|(\delta B_*)^p/\delta-h^p\right|\ne0 .
\]
给定 \(p,B_*\)，这个整数的因子对及其带符号之和恢复全部三根，列出所有高度的候选。第一情形还须 \(p^2\mid h-B_*\)；第二情形若 \(k=v_p(t_i)\ge2\)，须 \(v_p(h-2B_*)=2k-2\)。给定一条根允许的素集，也有只依赖该集合与 \(p\) 的显式高度界。[有限因子枚举 (H31)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#reduced-denominator-divisor-pairs) · [固定素集下的有效界 (H32)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#effective-bound-from-one-root-support)

每个 \(p\ge7\) 都有正密度的素使无标记分支全分裂，三条带标记的幂却在每个分支上通不过。这给自由根的筛增加了一个与原负号类不交的正号类。对指定候选，将各有序分支上两个根比之和消去，得到一个没有非零有理根的整系数多项式。将上述既约斜率代入齐次式后，所得非零整数必须被整个 \(N\) 整除，包括约化有重根的素数。三种下标的值还必须有这个共同因子。要排除所有指数，尚须证明当三个根的素支撑都可变时，这个公因子小于所需重数，或得到 (H25) 的不整除。[带标记禁素 (H33)–(H35)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#marked-kummer-obstruction-at-completely-split-primes) · [实际根的斜率 (H36)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#actual-root-slope-and-external-quotient)

(H37) 进一步证明，外素余商与枚举因子对所用整数的公共素数，均整除一个仅由指数和标记决定的非零结式。[共同素因子的限制](research/INDEPENDENT_PROOF_GAP_AUDIT.md#external-quotient-and-divisor-pair-integer)

<a id="forbidden-primes-and-integral-root-parameters"></a>

**两种情形的禁素筛。** 对每个固定素数 \(p\ge7\)，共同分支 \(\psi_p(z)=C_p(z,\lambda)=0\) 在费马曲线上给出 \(6m\nu\) 个互异的有序点，其中 \(m=(p-1)/2,\ \nu=(p-5)/2\)。这些点均非实。复共轭的 Frobenius 类据此给出正密度的 \(q\equiv-1\bmod p\)，在任何一颗这样的好素处，两种情形都无法满足共同分支。对三条带标记的线性根，在所有自由正整数三元组中按箱体计数，(H27) 证明密度一的参数含任意预先指定个数的不同禁素。(H28) 进一步将几乎所有三元组的素数搜索截到 \(\log B/(4\log\log B)\)，其中 \(B\) 为根参数箱体边长。预固定任一根及其完整原重数后，二维参数箱体中也成立。对 \(p=2\,147\,483\,929\)，单取 \(q=4\,294\,967\,857\) 就在每种标记下排除超过 \(24.999\%\) 的模 \(q\) 参数三元组。例外参数是否包含满足全部 (H1) 关系的费马点，仍须逐点排除。[禁素与可行素](research/INDEPENDENT_PROOF_GAP_AUDIT.md#forbidden-frobenius-on-the-whole-quotient) · [三根参数的密度 (H27)](research/INDEPENDENT_PROOF_GAP_AUDIT.md#density-of-forbidden-prime-divisors)

对 \(p\ge37\) 的假想整数点，写 \(\beta=3(p-1)(p-5)/(2p)\)。共同余商满足 \(H^\beta/(10p)<\delta^{\nu/p}N<p^2H^\beta\)，每个事先固定的有限素集在 \(N\) 中的贡献至多为 \(O_{p,T,\epsilon}(H^{2/p^3+\epsilon})\)。另一方面，在全部有序分支消失 \(e\) 阶的齐次辅助式均由 (H21) 的两个截面生成，其最低次数除以 \(e\) 的最小可能值恰为 \(\beta\)。仅靠对全分支提高消失阶和按次数估计高度，得不到比余商更小的高度指数。现在的共同问题是从同一组三个完整整数根证明实际 \(N\) 必含禁素，或使 \(N\nmid W\) 的 (H25) 检验成立。[精确次数与余商高度](research/INDEPENDENT_PROOF_GAP_AUDIT.md#common-external-divisor-and-auxiliary-forms) · [固定素集上的重数](research/INDEPENDENT_PROOF_GAP_AUDIT.md#finite-support-of-external-quotient)

<details>
<summary>按阶段保留的专题结论与有限范围（可展开查原始依赖）</summary>

**已证的有限层结果。** 在 \(p\nmid V\) 的剩余分支，式 (11) 由原坐标的素因子、重数和剩余阶确定 \(V\) 在两坐标比实根合成域的每层范数阶。特别地，第二情形 \(V\) 总是第一层的整体范数。另在高坐标中点（第一情形可任选中点），坐标和的整数根给出 \(l^p-(z/y)m^p=-(z^2-xy)/y\)，可直接比较同一域同一目标在后续各层的局部障碍。第二情形若两个低坐标同为整数 \(p^p\) 次幂，则下降后的第三坐标至少失去 \(p\) 个不同素因子。[各层范数与充分必要条件](research/FERMAT_EXACT_FINITE_NORM_KERNEL_OF_THE_SIX_QUADRATIC_FACTORS.md) · [原坐标和与两项方程](research/FERMAT_BINARY_NORMS_FROM_THE_LINEAR_ROOTS_AT_A_MIDPOINT.md) · [下降及带重理想的互反](research/SECOND_CASE_DESCENT_THROUGH_COMMON_ROOTS_OF_THE_TWO_UNIT_COORDINATES.md)

**圆分域上的有限覆盖。** 用 Kummer–Hilbert、Kolyvagin 和 Sweeney 的定理，配合可复算的有限域见证，全部 \(5\le p<10000\) 及全部 \(2^{31}<p<2147483867\) 的素数，在各自的 \(\mathbf Q(\zeta_p)\) 上也没有非零费马点。第二个区间的完整 Bernoulli 指标沿用项目已有全筛。一般非正则指数的两种情形仍有缺口。[原文条件、逐指标证书与八个大指数](research/FERMAT_INKERI_SEPARATE_PRIME_WITNESSES_AND_CYCLOTOMIC_FIELDS.md)

**从同一个有理数域检验反证。** 令 \(A=a^p,B=b^p,V=A^2+AB+B^2,\ m=ab/c^2\)。两种情形中，取 \(H=v_p(a+b+c)+\max_{x\ne y}v_p(x-y)\)，其中 \(x,y\) 遍历原三坐标。每个 \(n\ge H\) 上，\(V\) 和三条边的 \(\Phi_{3p}(x,y)\) **全部不能**写为 \(\mathbf Q(m^{1/p^n})/\mathbf Q\) 的元素范数。这个界来自两颗不同的 \(q\mid V\)，其原比阶三的位置不同，且 \(v_p(q-1)+v_p(v_qV)\le H\)。第二情形 \(H=v_p(c)\)。三个低次因子各自还给一颗指定标签的素，并在高层范数商得到三个独立增长的循环像。原恒等式 \(V/c^{2p}=1-m^p\) 所给圆分范数与这里的实纯域不同，局部专门构造也表明三条坐标和取根仍可与非范数并存。[证明、纯域范数与局部复核，§§5–8](research/FERMAT_FROBENIUS_AT_THE_ACTUAL_SYMMETRIC_NORM_PRIMES.md)

同一批有理素还给出两类进一步约束。七阶共轭比在一个不分歧循环扩张中于两颗素处都取阶 \(p\) 的 Frobenius；四个有向上素在加入两条坐标比后的 Artin 像生成 \(C_p^3\)。在另一个从极小第二情形点得到的底域上，Steinberg 关系给出三个独立的上三角幺幂群 \(\mathrm{UT}_3(\mathbf F_p)\) 的直积，在 \(3,p\) 上完全分裂。[有向四素，§6](research/FERMAT_FROBENIUS_AT_THE_ACTUAL_SYMMETRIC_NORM_PRIMES.md) · [第二情形的非阿贝尔扩张](research/SECOND_CASE_UNRAMIFIED_HEISENBERG_EXTENSIONS_FROM_THE_FOUR_NORMS.md)

**原坐标素与对称范数可同时指定分裂。** 对每个极小原点，可固定一个有理根式底数 \(R\) 及两个整数 \(s',K'\)（若局部对数全零允许 \(s'=+\infty\)）。在每一层 \(\mathbf Q(\mu_3,\mu_{p^n},\sqrt[p^n]R)\)，原坐标及对称范数 \(V=a^{2p}+a^pb^p+b^{2p}\) 的所有素、以及 \(3,p\) 的上素同时完全分裂的普通类群仍有阶至少 \(p^{n+\min(n,s')-K'}\) 的负号商。第二情形的 \(s'\ge p\,v_p(c)-1\)。当前产生的扩张属于相对亏格域；一般非正则指数的反证仍需另一条整体限制。[同一底数的选择、交叉乘积及证明，§5](research/FERMAT_FOUR_QUADRATIC_NORMS_AT_A_MINIMAL_POINT.md)

**四个范数在同一个极小费马点上的下降。** 写 \(A=a^p,B=b^p,C=c^p\)。将 \(A^2-AB+B^2\) 及其两个循环置换、\(A^2+AB+B^2\) 各除尽三因子。极小第一情形点上这四个整数全都不是 \(p\) 次幂；极小第二情形点上都不能连续开 \(p\) 次根达 \(p\) 步。核心是同时保留三个整数线性形式，在第二情形逐步扣除标记坐标的一阶 \(p\) 赋值。四数的非幂部分在第二情形还强制一个普通不分歧商，其至少五个独立方向的阶均为 \(p^m\)，其中 \(m\ge p(v_p(c)-1)\ge2p\)（重排使 \(p\mid c\)），并在 \(3,p\) 处完全分裂。是否能排除由这些指定原整数产生的商仍待证明。[下降、两数共有的素七、相对类群高阶商](research/FERMAT_FOUR_QUADRATIC_NORMS_AT_A_MINIMAL_POINT.md)

**两坐标为立方的精确分支。** 若 \(a=x^3,b=y^3,3\mid c\)，极小第一情形强迫 \((x^{2p}-x^py^p+y^{2p})/3=W^p\) 且 \(W\) 不可再开整根。此处四颗素直接整除原坐标，且均同余于 \(\pm1\bmod3p^2\)；野处还有 \(W^{p-1}\equiv1\bmod p^3\)。任意共同奇次幂的带系数方程有精确整数分解，多个导子的根式方向可在同一底域上同时计数。[立方坐标与整素幂，§§2–5](research/FERMAT_CUBE_COORDINATES_AND_DESCENT_IN_THE_EISENSTEIN_INTEGERS.md) · [奇次有理根](research/FIRST_CASE_ODD_RATIONAL_ROOTS_AND_THE_COEFFICIENT_SUCCESSOR.md) · [多导子的独立商](research/FIRST_CASE_AFFINE_RANK_OR_A_COMMON_HIGH_POWER_ON_EACH_COORDINATE_EDGE.md)

**第二情形同时开补量的局部可解性。** 在奇高坐标的三根曲线上，给两个标准化补量同时开 \(p\) 次根，所得覆盖在每个完备化都有非尖点，即使在野素指定任意 \(h\ge3\) 也如此。它的射影有理点可用 Darmon–Merel 的等差数列定理排除。这项外部输入用于辅助曲线的比较；原费马点能否提升到这条覆盖仍是独立的整体问题。[三根覆盖、局部点与原分母的限制](research/SECOND_CASE_THE_SIMULTANEOUS_POWER_COVER_AND_ITS_LOCAL_POINTS.md)

**已经闭合的整数下降分支。** 若一条异奇偶边的 \(-a/b\) 是有理平方，便有 \((X^p-Y^p)(X^p+Y^p)=|c|^p\)，两因子为互素奇数，分别是 \(p\) 次幂。所得两组较小反例中至少有一组仍属原情形。因此可在两种情形的极小点上排除该分支。在第一情形，无论整体开根深度如何，三条原边在同一次数至多 \(8p(p-1)\) 的底域上给出必需的 \(C_p^3\) 不分歧扩张，所有 \(2,p\) 上素在其中完全分裂。奇奇边在二处的非 \(p\) 倍赋值保证了第三个方向的独立性。[整数下降、底域和三边定理，§§7–9](research/FIRST_CASE_GLOBAL_DEPTH_ON_THE_TWO_QUADRATIC_COORDINATE_EDGES.md)

**一般第一情形在原整数上的二次域判据。** 设 \(e\) 为偶坐标，另两坐标为 \(b,c\)。在两条异奇偶边各取 \(\theta_y^2=-e/y,\ u_y=(1+\theta_y)/(1-\theta_y)\)。二次域中每多开一层整体 \(p\) 次根，两个对应原坐标各有一颗新的素因子，重数是正偶数；局部开根深度总比整体深度至少多一。整体不能开根时，原比给出一个处处不分歧且在 \(p\) 处全分裂的循环 \(p\) 次扩张。两条边的此类商线性独立，能否出现可先用仅依赖原坐标比的 Lucas 第三位逐边检验。一般非正则指数尚须排除实际出现的分支。[深度不等式、第三位及类群商](research/FIRST_CASE_GLOBAL_DEPTH_ON_THE_TWO_QUADRATIC_COORDINATE_EDGES.md) · [原整数中不同的平方素](research/FIRST_CASE_DISTINCT_SQUARE_PRIMES_ON_THE_TWO_QUADRATIC_EDGES.md)

**一般第二情形的局部反证。** 令 \(m^p=a+c,\ v^p=b+c,\ p\mid c\)。对五个固定乘子 \(k=10,14,20,26,28\)，每当 \(kp+1\) 为素数且 \(p\nmid k\)，两件原数 \(\kappa S/2,-v/m\) 在这颗素数下的 \(p\) 次幂类恰有一个非平凡。因此 \(P,\kappa S/2\) 同时成幂的分支已被排除。另可在指定的原坐标圆分因子上连续找到素数，其在模 \(kp+1\) 是非幂剩余。要从这里推出费马反证，仍须由原方程强迫不相容的幂关系。[证明与完整例外表](research/SECOND_CASE_FIXED_EVEN_MULTIPLIERS_AND_THE_ORIGINAL_COORDINATE_DIFFERENCES.md)

**第一情形的高重数坐标素。** 在 \(\gcd(15,abc)=1\) 的极小点上，若同一条边的三次根和五次根的所有线性因子之比都可整体开 \(p\) 次根，则该边的两端各有素因子 \(q\equiv\pm1\bmod p^2\)，且 \(15\mid v_q(|x|)\)。如某一导子 \(\ell\) 的商未全开根，则该边给出 \(\ell-1\) 个指定的不分歧方向。此为原整数素幂质量与类群表示的逐边二择一。[证明及素幂质量界 (9)](research/FIRST_CASE_DISTINCT_SQUARE_PRIMES_ON_THE_TWO_QUADRATIC_EDGES.md)

**一般第一情形的全部 Lerch 同余。** 对假想原点，所有 \(m\le R\) 的每个区间倒数和都为零，只需 \(2R^3\log(2R)<\log p\)。若原坐标比中有一个阶为 \(d\)，可改用 \(2\varphi(d)R^2<\log p\)。证明在最小非零 Bernoulli 分母提取同一个字符，排除其多项式在整个轨道同时为零，再用非零整范数返回原素。由此在一个明确的圆分域中得到在 \(p\) 上全分裂的不分歧初等阿贝尔扩张，其秩在一般情形至少为 \(\gg(\log p/\log\log p)^{2/3}\)，固定阶时至少为 \(\gg_d\log p\)。[有效窗口及全部区间](research/FIRST_CASE_ALL_LERCH_INTERVALS_IN_A_GROWING_WINDOW.md) · [圆分单位的饱和性、独立性与合并](research/FIRST_CASE_UNRAMIFIED_RANK_FROM_SMOOTH_AUXILIARY_CONDUCTORS.md)

**轨道共振与第二情形。** 对每个可能的第一情形指数，\(100(\log p)^2\) 以下超过三分之二的素数既有非零费马商，又在至少一个原坐标比上不共振。整个轨道必有一个正特征共同首败，六个坐标互异时迫使 \(p^2\mid I_N\)。第二情形由中央余因子与补范数得到原点的非幂二择一，尚需排除分支内的原点。[非共振底数定理](research/FIRST_CASE_NONRESONANT_PRIME_BASES_AND_UNCONDITIONAL_FIRST_FAILURE.md) · [两件原数的幂性判据](research/SECOND_CASE_CANCELLING_THE_HIGH_COORDINATE_IN_THREE_PHASES.md)

**实际首败向量的字符导子。** 合数比分配进一步限制首败分母 \(n\) 与存活字符导子 \(c\) 的商。令 \(d_t=\operatorname{ord}_p(t)\)，在 \(n/c\) 中素于 \(d_t\) 的素因子里，任何非空子积都不能模 \(d_t\) 等于 \(\pm1\)。一个 39 位素数的十二节点模型只在合数比 \(207499009\) 的原分配行上出现矛盾。普通行的频率若覆盖整个承载单位根群，字符值的整范数与 \(L(0)\) 非消失又会排除指定的剩余方向。[合分配定理与模型](research/FIRST_CASE_COMPOSITE_DISTRIBUTION_AT_SIX_DISTINCT_COORDINATES.md) · [字符和的消去](research/FIRST_CASE_CHARACTER_SUMS_AT_ALL_CARRIER_FREQUENCIES.md)

**第一情形的全分母定理。** 对 \(n\ge4\)，添加整个坐标轨道的 Granville–Monagan 混合行后，除 \(t=0,1\) 或 \(t^2-t+1=0\) 外，矩阵在复数域上满列秩。证明用整数多项式 \(P(J)\) 的范数，将各嵌入上的六个零点约束归结为五个可排除的非零不变量。设实际反例指数为 \(p\)、最小非零费马商底数为 \(\ell_p\)。普通尾子式的因子重数控制恢复满秩所需的混合行数，给出 \(\ell_p\gg(\log p/\log\log p)^{1/3}\)。同时，至 \(x\) 的候选素数个数为 \(O_\varepsilon((\log x)^{201/35+\varepsilon})\)。对每个可能反例都存在坏约化分母，仍须在该分母导出逐素矛盾。[全分母证明、显式窗口与计数](research/FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

**第二情形原侧坐标的三次项。** 对 \(s\mid ab,\ s\not\equiv1\bmod p,\ s\nmid2p\)，原中央幂差余因子的共有素全部整除固定整数 \(p^{p-1}-2^p\)。原点给出的局部展开从三次开始，故能逐素算出共有重数，并明确加权字符余项何时强迫一颗真正外部的素数。[共有素、重数与字符，§§1–3](research/SECOND_CASE_CUBIC_CONTACT_OF_THE_ORIGINAL_DIFFERENCE_AT_A_SIDE_AXIS.md)

**一般第一情形与第二情形顶层。** 任何第一情形反例都要求 \(p>1890497025391940893463742561400970\)，且所有素底数 \(r\le271\) 的费马商为零。证明已在原素上处理 \(n\le135\) 的全部首败分母及其例外因子。第二情形在取尽幂的边界 \(t=d-1\) 上有 \(\chi_Q(p(X-Y))=-u/6\ne0\)，故每个这样的原点都不能完成这次中央下降，即使野赋值 \(d+1\) 已被 \(p\) 整除。[三个乘法阶与一般底数 271，§6](research/FIRST_CASE_THREE_ORDERS_AND_GENERALIZED_WIEFERICH_BASES.md) · [顶层非幂整数，式 (11)](research/SECOND_CASE_PRIMITIVE_CYCLOTOMIC_LAYERS_SEPARATED_BY_THE_ORIGINAL_MARKS.md)

**同一纤维上的高阶重数。** 令 \(n=q^a\)，其中 \(\lambda\ge5,\ \lambda\nmid q(q-1)\)，固定奇素数 \(q\)。在所有充分高的层，若非挠 \(R\) 约化为 \(-1\)，则特征零核维数乘 \((\lambda-1)/2\) 不超过分母圆分域相对类数商的 \(\lambda\)-估值。对 \(j=-1,1,2\)，降秩所需估值依次至少为 \(15,11,9\)。这由三个近邻根沿底层纤维作差商插值取得。\(j=2,n=1369\) 及 \(j=-1,n=3721\) 的旧六权核均为一维，新条件排除了原核。[高层定理、有限例和混合分母](research/FIRST_CASE_HIGH_FIBER_INTERPOLATION_AND_ALL_ODD_CLASS_NUMBER_TWISTS.md)

**从同一个字符的高位接续。** 纤维插值实际给 \(v_\lambda(B_{k,\chi})\ge\lceil(\lambda-k)v_\lambda(1+R)\rceil\)。有理 \(j=-1,1,2\) 的相应估值为半整数深度 \(v_\lambda(1+R)=1/2\)；在充分高的驯素数幂层，出现的奇字符的 \(B_{1,\chi}\) 或偶字符的 \(B_{2,\chi}\) 必分别被 \(31^{15},23^{11},19^9\) 整除。在一个三次不变量分支，已用模 25 的一次 Bernoulli 数排除 \(127^2,157^2,197^2\) 三个分母，其模十分箱各有一维核。[高位必要条件与低层计算，§6](research/FIRST_CASE_HIGH_FIBER_INTERPOLATION_AND_ALL_ODD_CLASS_NUMBER_TWISTS.md)

**低次数候选的分母界。** 对全实不变量次数至十五的 23 个非 CM 候选、十阶轨道的非挠成员以及另一四次轨道，已逐一证明所有 \(4\le n\le1024\) 的尾块满列秩，共 26546 个模素行列式见证。若原素 \(p\) 不整除分支整数 \(E_C\)，这些轨道迫使每个 \(r\le2049\) 的素底数费马商为零，并给出 99 位的素指数下界。[有限分母证明、例外因子和原点下界](research/FIRST_CASE_SMALL_ORBITS_THROUGH_DENOMINATOR_1024.md)

**第一情形的两个类数判据。** 在奇分母 \(n\)，把同一核向量的四个首尾零点代入倍角恒等式，还得到中间两点的相反数。若 \(R\equiv-1\bmod\mathfrak l\)，则 \((Z^2-1)^3\mid\bar Q_b\) 对每个 \(b\) 成立。对于 \(n=q^a,\ \lambda\nmid q(q-1)\) 与 \(\lambda\ge5\)，只要 \(h^-(\mathbf Q(\zeta_{n\lambda}))/h^-(\mathbf Q(\zeta_\lambda))\) 在 \(\lambda\) 为单位，完整矩阵即满列秩。在 \(n=\lambda^a\) 则另由整除后的倍乘行证明，\(\lambda\) 正则即足够。在 \(j=2\) 的二进三次根上，六个剩余类的平移张满还可用一个相对类数的奇偶性精确判定。[倍角与类数，式 (7)](research/FIRST_CASE_SIX_KERNEL_ROOTS_AND_RELATIVE_CLASS_NUMBERS_OF_THE_DENOMINATOR.md) · [同特征的正则素](research/FIRST_CASE_DIVIDED_MULTIPLIER_ROWS_AND_ALL_REGULAR_WILD_PRIME_POWERS.md) · [二进六组权，§4](research/FIRST_CASE_DYADIC_SIX_BINS_AT_RATIONAL_INVARIANT_TWO.md)

**第二情形的二次字符公式。** 令 \(f(i)=\sum_{q\mid P}v_q(Q)\lambda_q(1-x^i)\)，\(\delta=(Q-1)/p\bmod p\)，\(u=(x-1)/p^d\bmod p\)。在原取尽幂的标记上有 \(f(i)=-\chi_Q(p)+i\delta/2+Di^2\)，其中 \(D=0\) 当 \(t<d-1\)，\(D=u/12\) 当 \(t=d-1\)。它给出所有辅助圆分层的原字符值；要取得原点矛盾，仍须排除内部标记满足整组等式的可能性。[逐素范数、野处互反与支撑判据，§§6–7](research/SECOND_CASE_PRIMITIVE_CYCLOTOMIC_LAYERS_SEPARATED_BY_THE_ORIGINAL_MARKS.md)

**共同提升的分支定理。** 设 \(j=(\theta^2-\theta+1)^3/(\theta^2(1-\theta)^2)\)。若 \(\theta\) 在 CM 域中，仅余含本原十次根的轨道。若 \(j\) 全实，每个共轭位于 \((-1.302,2.678)\)，故 \([\mathbf Q(j):\mathbf Q]\le1319\)，所有可能的极小多项式属于一个有效有限表。除十次根轨道外，提升域在 \(\mathbf Q(j)\) 上的群为 \(S_3\)，所有实际失败分母与 \(6\) 互素；除 \(j=-1,1\) 外，还与 \(30\) 互素。有理 \(j\) 只余 \(-1,1,2\)，各自的剩余分裂要求分别是素指数由 \(a^2+ab+8b^2,\ a^2+ab+6b^2,\ a^2+19b^2\) 表示。对于一般不变量，若次数达到 6000，至少两千分之一的共轭的虚部绝对值超过一个绝对正常数。[CM 分类与有理分支](research/FIRST_CASE_CM_EXCEPTIONAL_UNITS_AND_THE_THREE_RATIONAL_INVARIANTS.md) · [全分母区间与二次分支](research/FIRST_CASE_REAL_INVARIANT_IN_AN_INTERVAL_SHORTER_THAN_FOUR.md) · [次数、分母与模素分裂](research/FIRST_CASE_THE_DEGREE_OF_A_TOTALLY_REAL_ORBIT_INVARIANT.md) · [十五次以内的完备表与九次候选的模素分裂](research/FIRST_CASE_SMALL_TOTALLY_REAL_INVARIANTS_AND_THEIR_CUBIC_SPLITTING_FIELDS.md)

**第二情形首次整数下降。** 令 \(P=\Phi_p(X,Y)/p=Q^{p^t}\)，根 \(Q\) 已取尽，令 \(h=v_p(c)\)。若 \(P\) 为 \(p\) 次幂且 \(p(t+2)>2h-1\)，则 \(p(X-Y)\) 不能同时为 \(p\) 次幂。另从同一原点算得端点标记 \(\chi_Q(XY)=6\chi_Q(p)\)，并给出 \(W^{1/p^t}\) 的首位公式。首位非零时，真实 \(W\) 有一颗原坐标以外的素 \(q\)，满足 \(v_p(q-1)=1,\ v_p(v_q W)=t\)；这也直接阻止第一次下降。尚缺的是在允许的原点上一律导出矛盾。[原点字符、精确首位与第一次下降，§§1–4](research/SECOND_CASE_THE_DIVIDED_ENDPOINT_CHARACTERS_OF_THE_CENTRAL_COFACTOR.md)

**第一情形，四次候选的共同核。** 设 \(R\) 为两个剩余四次轨道中的非挠参数，矩阵参数为 \(T=1/R\)。假设完整矩阵降秩。将同一核向量归一后，\(\prod_{k=-2}^1(Z-\bar X^b\bar R^k)\mid\bar P_b(Z)\)，其中 \(X^n=R\)。四因子按重数计算。对于 \(f=X^4-3X^3+5X^2-3X+1\) 的轨道，四个变换值的奇字符定理与 \(f\) 本身在 \(35\mid n\) 时的尾行消元合并，加上纯素幂的证明，排除六个参数的全部 \(5^a7^b\ge4\)。十阶轨道四个非挠成员也与任意 \(385\mid n\) 矛盾，并在 \(11^a,31^a\) 上满秩。两轨道的所有非挠成员也在二幂分母上满秩。原坐标层次还得到非圆分候选的精确 Lucas 递推检验。[四点整除与满秩证书](research/FIRST_CASE_CONFLUENT_REDUCTION_OF_THE_FOUR_COMMON_ROOTS.md) · [纯素幂](research/FIRST_CASE_CUBIC_REDUCTION_OF_THE_FULL_POLLACZEK_MATRIX.md) · [混合分母与同特征导数](research/FIRST_CASE_SIGNED_CHARACTER_CRITERION_FOR_CONFLUENT_TOWERS.md) · [非圆分尾块](research/FIRST_CASE_NONCYCLOTOMIC_QUARTIC_AND_THE_TAIL_ROWS.md) · [十阶尾块](research/FIRST_CASE_TENTH_ROOT_ORBIT_AND_THE_LIMIT_OF_TAIL_ELIMINATION.md) · [原和与递推](research/FIRST_CASE_QUARTIC_UNITS_AT_THE_ORIGINAL_COORDINATE_PRECISION.md)

**第二情形，直接作用于原点的等式。** 令 \(x=X/Y\) 是既约中央比，\(d=v_p(x-1)\)，\(P=\Phi_p(X,Y)/p=Q^{p^t}>1\)，\(Q\) 已非 \(p\) 次幂。对每颗 \(q\mid Q\) 定义 \(p^{(q-1)/p}\equiv x^{\lambda_q}\bmod q\)。则 \(t\le d-1\)，且 \(\sum_{q\mid Q}v_q(Q)\lambda_q\) 在 \(\mathbf F_p\) 中，当 \(t<d-1\) 时等于零，当 \(t=d-1\) 时等于 \(-(x-1)/(12p^d)\ne0\)。该等式在第一次整数下降失败时仍成立。进一步，对每个 \(p\ge13\)，域 \(\mathbf Q(\zeta_p,\sqrt[p]{Q})\) 都有无限处处不分歧 pro-\(p\) 扩张，全部野素完全分裂。塔的存在与当前的原点条件相容，全局反证尚待补足。[标记互反、不同特征与惯性幂关系，§§1–4](research/SECOND_CASE_MARKED_RECIPROCITY_AT_THE_PRIME_EXPONENT_AFTER_EXTRACTING_ALL_POWERS.md)

**第一情形的逐素必要条件。** 若 \(a^p+b^p+c^p=0\) 为本原非零解且 \(p\nmid abc\)，则 \(q_p(r)=(r^{p-1}-1)/p\equiv0\bmod p\) 对所有素底数 \(r\le257\) 成立，并且 \(p>122204863959751338448016688817314\)。三个坐标比的提升取自同一原点。若某个上述费马商非零，经典系统要求一个首个失败分母 \(n\le128\)；同一轨道的阶限制和该分母的秩证书与此矛盾。指数界再由模 \(p^2\) 的 Teichmüller 子群至多容纳 \(p-1\) 个不同的带符号分数得到。[三阶消元与区间证明，§§1–5](research/FIRST_CASE_THREE_ORDERS_AND_GENERALIZED_WIEFERICH_BASES.md)

**任意分母的共同提升。** 令 \(G_n\) 为完整 Pollaczek 矩阵全部最大子式的首一公因式。存在非零整数 \(J_n\)，使 \(p\nmid J_n\) 时模 \(p\) 的降秩点恰为 \(\bar G_n\) 的根。联合六种坐标变换后，对每个 \(\varepsilon>0\)，除至多 \(O_\varepsilon((\log x)^{319/35+\varepsilon})\) 个 \(p\le x\) 外，第一情形的假想反例必须有同一个代数单位 \(\theta\) 的六元轨道提升，\(\mathbf Q(\theta)\) 无实嵌入，六个参数均在同一颗 \(p\) 上素处约化。至少两个不同的互逆对由非单位根组成，且分别在相应分母使全部最大子式同时消失。上述单位还满足 \([\mathbf Q(\theta):\mathbf Q]\ll\ell_p\log(2\ell_p)\)，其中 \(\ell_p\) 为最小非零费马商底数。排除这种特征零轨道和其余例外素数的步骤仍缺。[完整子式的特化及六元轨道](research/FIRST_CASE_SPECIALIZATION_OF_THE_FULL_POLLACZEK_MATRIX.md) 在共同提升中，含本原十二次单位根的轨道已整体排除。对全部次数为四的候选作整数枚举，仅余两类。[全部分母上的十二阶排除](research/FIRST_CASE_THE_COMPLEX_TAIL_MATRIX_AND_THE_TWELFTH_ROOT_ORBIT.md) · [四次轨道的精确枚举，§7](research/FIRST_CASE_SPECIALIZATION_OF_THE_FULL_POLLACZEK_MATRIX.md)

**第二情形的两步障碍。** 设 \(e=p-1,\ C=e(2p-1)/6\)，\(K\) 为 \(C\) 中底素不整除原 \(c\) 的全部素幂之积，\(\kappa=|Y|/D\)。同一整数构造连续成功两次要求 \(K^e\equiv\kappa^{2e}\bmod p^3\)。奇 \(c\) 在 \(p=1093,3511\) 分别给 \((K,\kappa)=(2,2),(1,2)\)，两者均违反该条件。因此在这两支，若首步成功，中间点上的指定下降必然失败。[固定单位同余与中间点的反证，§1](research/SECOND_CASE_TWO_CENTRAL_DESCENTS_AND_THE_HEIGHT_FREE_WILD_UNIT.md)

**第一情形的共同参数。** 对假想原点的任一负坐标比 \(t\)，最小非零费马商迫使 \(t\) 及 \(1-t\) 同为显式首一单位多项式的模 \(p\) 根。除一个有界整数的素因子外，它们来自特征零的共同因子。对该因子的代数单位用范数约束次数，再与非零 Bernoulli 权配对，给 \(O_\varepsilon(x^{2/3}(\log x)^{118/105+\varepsilon})\) 的残余素数上界。固定实代数轨道上，所有底数直到 \(c_\tau\sqrt{\log p}\) 还必须有零费马商。[共同因子、计数和逐素窗口](research/FIRST_CASE_POLLACZEK_MINORS_AND_THE_LEAST_NONWIEFERICH_BASE.md)

**第二情形的下降条件。** 设 \(C=(p-1)(2p-1)/6\)。从成功的一步中央下降，已推出 \(C\) 中全部不整除原坐标 \(c\) 的完整素幂之积为模 \(p^2\) 的 Teichmüller 单位。在指定指数上这能确定 \(C\) 的哪些素幂被强迫进入原点；(9) 的两项全局幂性仍待证明。[成功下降所迫的原坐标条件](research/SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

若第一情形的坐标比限定在一个固定代数数的六种重排内，则 \(p\le x\) 中对应分支未被排除的素指数至多为 \(O_\tau(x^{2/3})\)。该结论同时适用于碰撞与黄金两个固定分支。一般轨道的界见下段。[固定轨道的算术范数和子式证明，§8](research/FIRST_CASE_DENSITY_ONE_FROM_BERNOULLI_NUMBERS_AND_DEPTH_TWO_MOMENTS.md)

**当前证明边界。** 第一情形可由圆分反射与深度二调和矩阵排除至多 \(O(x^{3/4})\) 颗以外的全部 \(p\le x\) 素指数。对每个 \(p\ge5\)，在奇数 \(3\le k\le 2\lceil\sqrt p\rceil-1\) 中至少一个 \(B_{p-k}\) 模 \(p\) 非零；还须对同一 \(k\) 排除 \(p\mid R_k\)，才能就该素数得到反证。第二情形已有每颗原 \(A\) 素的一次下降精确重数，在偶 \(c\) 上尤其得到 \(p v_2(c_1)=2v_2(c)+v_2(p-1)-1\)（\(p\ge7\)）。一般原点产生下一点的两个幂条件仍待证明。[第一情形逐素界和计数，§§5–7](research/FIRST_CASE_DENSITY_ONE_FROM_BERNOULLI_NUMBERS_AND_DEPTH_TWO_MOMENTS.md) · [第二情形下降，式 (9)–(9b)](research/SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

**第一情形的排除密度。** 对 \(p>7\)，若 \(B_{p-3},B_{p-5},B_{p-7}\) 至少一项非零模 \(p\)，则原第一情形矛盾。满足这个三项判据的素指数在全体素数中下相对自然密度大于 \(13.209\%\)，按 \(1/p\) 加权的下相对对数密度大于 \(24.907\%\)。只用前两项仍分别大于 \(2.026\%,4.218\%\)。证明用两个由有限多重调和和组成的有理行列式，分别估计实绝对值和每颗素的分母；第七权的有限结式例外由底二费马商排除。另在坐标重合分支得到了检验普通类群商的新途径，正结式 \(p^3q^2\) 和一个导数的二次剩余符号即可作证。[密度定理及常数的证明，§5](research/FIRST_CASE_POSITIVE_LOWER_DENSITY_FROM_TWO_HIGH_BERNOULLI_INDICES.md) · [重合分支的整数证书与伴随曲线，§§5–6](research/FIRST_CASE_STRICT_SELMER_AS_AN_EXPLICIT_RING_CLASS_QUOTIENT.md)

**第二情形的原支撑。** 令 \(p\mid c,\ m^p=a+c,\ v^p=b+c,\ U=-4mv/(m-v)^2\)。若 \(4p+1\) 为素数，则原点强制 \(4p+1\mid c\)，且原补范数 \(\Delta\) 与 \(U\) 在该素处恰有一件不是 \(p\) 次幂。另一方面，所有奇素 \(\ell\ne p,\ \ell-1\mid p-1\) 在 \(c,\Delta\) 间恰择其一。引用底二 Wieferich 的已发表穷举并对例外指数单独给出圆分证书后，\(5\le p<6.7\cdot10^{15}\) 的剩余反例须满足 \(2p^3\mid c\)，且 \(\Delta\) 有非 \(p\) 倍重数素。一般指数上尚须由这样的素得到原点矛盾。[强制出现的辅助素及原方程的有限归约，§§6–8](research/SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md) · [小素的互补支撑及两项有限消元，§§8–11](research/SECOND_CASE_THE_LARGE_EXTERNAL_PART_OF_THE_TRUE_BINARY_FORM.md)

**第一情形的定量排除。** 令 \(\mathcal S=\{p\ge7:(B_{p-3},B_{p-5})\not\equiv(0,0)\bmod p\}\)。每颗 \(p\in\mathcal S\) 都排除第一情形。保留 Matsusaka 有理行列式在每颗例外素上的估值损失，并证明所有充分大素 \(\ell\) 的尺度 \(m=4\ell\) 均可用，得到 \(\liminf\pi_{\mathcal S}(x)/\pi(x)\ge(24\log4-133/4)/(99\cdot16)\)。黄金轨道在密度一的指数上还要求高端区间内至少 \((1/2-o(1))p/(\log p)^\alpha\) 个不规则指标，对固定 \(\alpha>1\) 成立。重合分支的严格二 Selmer 群现由环类群除去一个显式理想后的二次字符群精确给出。[行列式及下相对密度](research/FIRST_CASE_POSITIVE_LOWER_DENSITY_FROM_TWO_HIGH_BERNOULLI_INDICES.md) · [黄金六点与第三边的次数](research/FIRST_CASE_GOLDEN_EULERIAN_CONTENT_AND_THE_DEGREES_AT_TWO_CENTRES.md) · [严格局部条件的环类群商](research/FIRST_CASE_STRICT_SELMER_AS_AN_EXPLICIT_RING_CLASS_QUOTIENT.md)

**第二情形的补范数。** 原中央比的精确实区间为 \([1,(p^{p-1}(2^{1/p}-1)/2)^{1/p}]\)，本原非零整数点须处于开区间。对 \(Y=\kappa D,\ T=(p\kappa)^{p-1}D^p,\ S=T+(2/\kappa)X^p\)，故 \(\Delta=2T^p-S^p>0\)。若 \(\Delta=Z^p\)，原分母分为互素的 \(D_0,D_1\)，且 \(\Phi_p(S,-Z)/p=D_1^{p^2}\)，从而 \(D^p\equiv2^{p-1}\kappa^{(p-1)^2}\bmod p^3\)。底二非 Wieferich 指数直接与此必要条件矛盾。对所有指数，三种原支撑的局部检验还能同素进行；所需的固定整数非幂性来自 \(2^{p-1}-1\) 的原始素因子。另有只在 \(W\) 和分子余因子 \(J^\sharp\) 间的无条件互反式。[实极值及其唯一原像，§5](research/SECOND_CASE_THE_STRICT_REAL_RANGE_OF_THE_CENTRAL_RATIO.md) · [原分解、两标记与原始素因子，§§2–4](research/SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md) · [双向互反与三个局部标记，§§6–7](research/SECOND_CASE_THE_LARGE_EXTERNAL_PART_OF_THE_TRUE_BINARY_FORM.md)

**第二情形。** 假设有本原点，记 \(p\mid c,\ H=\max(|a|,|b|,|c|),\ x=X/Y=-p(m+v)/(2n)\)。在每个奇素指数 \(p\ge5\) 上，
\[
       \frac{c^2}{100H^2}<x-1<14p\,\frac{c^2}{H^2}.
\]
此前野局部允许的 \(x\le1\) 至此全部排除。\(r\mid X\) 时，固定 \(p(p-1)\) 次数域的整范数有精确重数 \(v_r(X)\)；其局部分裂域在驯子域上的次数为 \(p^{s_p}\)，其中 \(s_p\) 是 \(2\le j\le p-3\) 中满足 \((2^{j-1}-1)B_j\not\equiv0\bmod p\) 的偶指标数。由 \(X,m-v,W\) 分别得到三个二元型值，在三根曲线上零点两两不交。式 (11) 同时下界三个实际整数在原坐标和原中央幂差之外的素幂乘积。其证明仅需在三个型中扣除一次固定素集上的联合逼近损失。再剔除显式因子 \((2p)^p\) 后，分子范数为 \(XJ^\sharp\)，两因子互素、费马商互为相反数。当中央分母因子 \(D\not\equiv1\bmod p^2\)，二者各有一颗 \(2pabc\) 外的非 \(p\) 倍重数素，且各自的费马商非零。[实不等式与二阶系数](research/SECOND_CASE_THE_STRICT_REAL_RANGE_OF_THE_CENTRAL_RATIO.md) · [分子域、逐素重数与联合下界](research/SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md) · [分子纤维无分歧，§5](research/SECOND_CASE_THE_LARGE_EXTERNAL_PART_OF_THE_TRUE_BINARY_FORM.md)

**第一情形。** 黄金轨道迫使两条不同原边的完整 Artin 多项式恒为零；若第三条非零且次数为 \(d\)，一条固定的 Fibonacci 整除式给 \(p\le d!\,3^{d-1}\)。Granville–Monagan 的分母条件在黄金与坐标重合两支分别强制秩 \(628,627\) 的固定单位群局部可开 \(p\) 次根，普通类群推论适用于充分大的指数。另以 Hecke 定理重审坐标重合分支：底二 Wieferich 情形，\(\mathbf Q(\sqrt[p]2)\) 中两颗 \(p\) 上素的普通理想类无条件可被二除。检验环类群仍须保留两处单位剩余值。[黄金轨道的零边与次数](research/FIRST_CASE_TWO_FORCED_ZERO_GOLDEN_EDGES_AND_THE_FIBONACCI_DEGREE.md) · [单位秩及有限饱和例外](research/FIRST_CASE_FIXED_RADICAL_UNITS_OF_RANK_628_AND_627.md) · [不同理想与普通二次字符](research/FIRST_CASE_PURE_CLASS_NORM_DECOMPOSITION_AND_THREE_CHARACTERS.md)

**第二情形。** 对每个 \(p\ge5\)，从原三条根方程消去 \(n\)，所得整系数多项式 \(G\) 在 \(\mathbf Q_p\) 上恰有两个单不可约因子，次数为 \((p-1)^2,p-3\)。在原整数上得到 \(W\mid\mathcal R,\ (\mathcal R,B)=1,\ \gcd(W,\mathcal R/W)\mid\Delta_p\)，其中非零整数 \(\Delta_p\) 只依赖指数。每颗 \(q\mid W\) 都要求 \(G\bmod q\) 有根。其分解型在任一 \(q\equiv c_0\bmod p^j,\ c_0\equiv1\bmod p\) 内有相同的密度分布。在每个这样的类里，全部三边的正则偶权条件仍能在有非倍重数的同一个局部点上同时成立。§5 的 (6)、(7) 随后对实际分子、分母的每一颗素给出整体幂剩余读数。若中央素 \(r\mid D_j,\ j\ne0,-1,\ v_p(r-1)=1\)，两颗不同的原坐标素在 \(r\) 上非幂，且 \(r\) 又在某颗原 \(B^2W\) 非倍重数素上非幂。最后一颗素的位置仍由 (7) 的内部项决定。给定有理中央比 \(x\)，§6 进一步证明末段唯一的 \(p\) 进根 \(z_x=t^2\) 已决定原点，交换 \(a,b\) 除外。有理重建只需提升到显式的有限精度。进一步，预设任意有限个非空开同余条件后，按有理数高度计数，密度一的中央比各自有任意预定数目的不同素局部反证。比如 \(p=37,\ x\equiv33734899\bmod37^5\cdot149^2\) 时，野处有两根，而 \(149\) 处无根。对高度至多 \(H\) 的有理比值，缺少指定数目见证素的个数还有上界 \(H^2(\log H)^{-\kappa_p+o(1)}\)，\(\kappa_p>0\) 由固定分裂域的置换群给出。[原余因子的重数、局部点与端点互反式](research/SECOND_CASE_THE_TWO_TAME_FACTORS_AT_THE_TRUE_COFACTOR.md) · [原中央素与两颗原坐标素，§4](research/SECOND_CASE_EACH_CENTRAL_DIRECTION_AND_EXTERNAL_PRIMES_IN_A_SINGLE_NORM.md)

**第一情形。** 第三乘数把有限对数分成三段。若有两条原边的完整 Artin 多项式都为零，中段须同时容纳八个由原坐标确定的零点。在 \(7\le p<15000\) 的 1751 个素指数中，八标记检验只留下 \(p=17\) 的对角候选。第四乘数进一步只假定一条零边，按四分段得到一个五次反解和两条核方程。在同一区间的全部 1751 个素数及 \(16843,2124679\) 上，三条完整差商均被迫非零。[偶乘数结式与单边非零判据](research/FIRST_CASE_EVEN_MULTIPLIER_RESULTANTS_FOR_A_SINGLE_ZERO_EDGE.md)。黄金轨道还要求一个绝对次数六的整单位满足模 \(p^2\) 的同余，它与先前使用的四次单位乘法独立。另有两项不依赖该分段的约束：六排列不变量有恰三重根的判据；指定范数一环面上的字符和给普通类群中一族显式非平方的素理想类。[有限对数分段与黄金六次单位](research/FIRST_CASE_THE_THIRD_MULTIPLIER_AND_A_GOLDEN_SEXTIC_UNIT.md) · [六排列不变量与必要条件的算术例子](research/FIRST_CASE_TWO_FIXED_CENTRES_IN_THE_SIX_PERMUTATION_INVARIANT.md) · [范数一环面与二次素理想类](research/FIRST_CASE_NORM_ONE_TORUS_AND_DEGREE_TWO_PRIME_CLASSES.md)

**非正则指数 \(32244029\) 的双情形反证【经典定理，本稿独立复算】。** 在全部 \(16122013\) 个偶指标上，只有 \(5790684,31209102\) 两个 Bernoulli 数被 \(p\) 整除。取 \(q=24p+1=773856697\)，两行的圆分单位满足 \(Q_k^{24}\equiv673888490,514359784\bmod q\)，均异于一，故 Lehmer–Lehmer–Vandiver 判据同时排除第一、第二情形。同一同余类的素指数 \(22322789\) 经全指标检验为正则，两种情形由库默尔定理排除。这两个证明也适用于被其中任何一个素数整除的指数。它们均在已发表的计算范围内。[完整证明与复算，§11](research/PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

**原余因子的模平方判据与下降方向【本稿推导】。** 在第二情形写 \(|n|=p^hABD\)，\(B\) 包含 \(-v/m=1,\ R/m^{p-1}\ne1\) 的完整非野素幂，\(D\) 包含 \(-v/m\ne1\) 的素幂，相位均按相应素取剩余。由 \(B^2DW\equiv1\bmod p^2\)，当 \(B^2D\not\equiv1\bmod p^2\)，必有 \(q\mid W,\ q\nmid2pabc,\ v_p(q-1)=1,\ p\nmid v_q(W)\)。这时 \(B^2W\) 不能为整数 \(p\) 次幂，原中央代换的下降条件失效；还须独立的全局关系才能反驳原点。另有一个显式有理比值，其圆分范数恰为 \(B^2Z\)，\(Z\) 与 \(2pabc\) 互素。它在原圆分域内逐素保留同一个 \(B^2\) 的标记与重数，且导出真实 \(W\) 与 \(Z\) 模 \(B^2\) 的单位同余。第一情形另在 \(p=22322789\) 用强迫出现的坐标素及其费马商取得直接矛盾。[外部素，§8](research/SECOND_CASE_FIXED_NUMBER_FIELDS_FOR_ALL_MARKED_POWERS_OF_THE_TRUE_COFACTOR.md) · [严格下降的充要条件，式 (9)](research/SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md) · [标记及模 \(B^2\) 同余，§8](research/SECOND_CASE_FOUR_INDEPENDENT_CONJUGATE_LOGARITHMS_AND_MIXED_PRIME_SUPPORT.md) · [指定指数的反证，§7](research/FIRST_CASE_COLLISION_QUADRATIC_TWISTS_AND_FIXED_NORM_TESTS.md)

**第一情形的指数检验【本稿推导】。** 令 \(H(X)=\sum_{j=1}^{(p-1)/2}X^j/j\in\mathbf F_p[X]\)。假想本原点的三个 \(r_u=-vw/u^2\) 连同其倒数都使 \(H\) 消失，且 \(r_ar_br_c=-1,\ \sum_{u<v}r_ur_v=3\)。故在 \(\mathbf F_p^\times\setminus\{\pm1\}\) 中至少要有四个双向根，三个坐标互异的非黄金分支至少要有六个。对 \(7\le p<15000\) 的每个素数以及 \(p=16843,2124679\)，已直接用此判据导出矛盾。若两个坐标重合模 \(p\)，可另在只依赖指数的二次扩张上检验相对类群的二阶直因子。[半和、三次方程及计算范围](research/FIRST_CASE_THE_RECIPROCAL_HALF_SUM_AND_ITS_THREE_COORDINATE_ROOTS.md) · [重合分支与相对类群](research/FIRST_CASE_COLLISION_QUADRATIC_TWISTS_AND_FIXED_NORM_TESTS.md)

**第二情形的联合素支撑与真实余因子【本稿推导】。** 对 \(p\ge11\)，四个整数 \(\mathrm NJ_1,R,\mathrm NH_0,B^2W\) 的素因子合计至少四颗。前三个若各为一颗素的幂，则 \(B^2W\) 有一颗不在这三颗之中的素 \(q\)，且 \(v_p(v_q(B^2W))\le v_p(|\mathrm{Cl}(\mathbf Q(\zeta_p))|)+10v_p(c)-8\)。证明用至多五列可独立选共轭的圆分对数。另在双切线根曲线上校正标记，把全部 \(B^2\) 的贡献消去。对预定有限集 \(S\) 及整数 \(k\ge1\)，在只依赖 \(p,k,S\) 的数域中，原点开根群为 \((\mathbf Z/p^{k-t}\mathbf Z)^{p-2}\)，其中 \(t\) 是 \(S\) 外 \(W\) 的素因子重数的最小 \(p\) 阶，截断于 \(k\)，无素时取 \(k\)。按固定结式的候选素选择 \(S\) 即可只读 \(2pabc\) 外的素。从原点证明这个选择下的 \(t=0\) 仍是一般第二情形的缺口。[五列证明及新素重数](research/SECOND_CASE_FOUR_INDEPENDENT_CONJUGATE_LOGARITHMS_AND_MIXED_PRIME_SUPPORT.md) · [尖点校正及开根群](research/SECOND_CASE_FIXED_NUMBER_FIELDS_FOR_ALL_MARKED_POWERS_OF_THE_TRUE_COFACTOR.md)

**第一情形的整数 Lucas 同余【本稿推导】。** 给定原坐标 \(u,v,w\)，取 \(D=-vw\)；若对边 \((v,w)\) 的完整差商 Artin 多项式为零，还可取 \(D=vw\)。当 \(p\nmid u^2-D\) 时，定义 \(U_0=0,U_1=1,\ U_{n+2}=2uU_{n+1}-(u^2-D)U_n\)，则 \(p^2\mid U_{p-(D/p)}\)。证明对模 \(p\) 的乘法字符作 Fourier 反演，分别计算乘数一与二，再在至多二次的非分歧局部域中恢复整数同余。该检验不限制原差商的素因子数。当所有不规则奇权均至多 \(23\) 时，既有的循环轨道秩下界配合已知小指数范围已排除第一情形。[Lucas 同余及适用条件](research/FIRST_CASE_MELLIN_INVERSION_AND_QUADRATIC_LUCAS_CONGRUENCES_FOR_THREE_ZERO_QUOTIENTS.md) · [循环轨道的秩界](research/FIRST_CASE_ORBIT_RANK.md)

**三个原坐标的二次互反律【本稿推导】。** 对 \(p\ge11\) 及 \(a^p+b^p+c^p=0\) 的假想本原点，令 \(L=\mathbf Q(\alpha),\alpha^p=2\)。若 \(s\) 的另两坐标 \(u,v\) 在模 \(p\) 不同，\(B_s=s^2-\alpha^2uv\) 定义普通类群字符 \(\chi_s\)，写 \((B_s)=\mathfrak b_s^2\)。各不同可用坐标间 \(\chi_t(\mathfrak b_s)=+1\)。自身读数为 \(((d'_s)^*/p)\)，其中 \(d'_s\) 为 \(u-v\) 的带符号奇部，星号选模四为一的符号。若有 \(r\) 个负项，则 \(L\) 类群中有 \(r\) 个精确阶二的循环直因子；与次数 \(d\mid p-1\) 的圆分子域合成后有 \(dr\) 个，均可在相对范数核中选取。每个负项在原 \(\Phi_p(u,v)\) 中有一颗奇重数的完全分裂素作见证，且可用 \(r\) 颗原素的共轭检测所得正规闭包上的全部二次字符。三处不同的读数、每处的赋值及所用主理想列于专题。[有理互反分解与两端主范数](research/FERMAT_EXPLICIT_UNRAMIFIED_QUADRATIC_CHARACTERS_AND_THEIR_ARTIN_MATRIX.md) · [局部恒等式与坐标重合分支](research/FERMAT_DIAGONALITY_OF_THE_THREE_QUADRATIC_ARTIN_CHARACTERS.md) · [相对类群及正规扩张](research/FERMAT_EXACT_TWO_CLASS_FACTORS_IN_EVERY_CYCLOTOMIC_SUBFIELD_OF_THE_NORMAL_CLOSURE.md)

**原圆分理想的两种限制【本稿推导】。** 第一情形一个完整差商的 Artin 多项式若非零，其次数至少为 \(25\)，证明用同一理想反转前后的 Hasse 导数和整数结式。第二情形另得一般的单素支撑唯一性：固定 \(p\ge7,q\ne p\) 为素数，\(\gcd(X,Y)=1,\ p\mid X-Y,\ XY(X-Y)\ne0\) 时，\(\Phi_p(X,Y)=pq^n,\ n\ge1\) 至多有一组解（按交换及同时变号计）。从而真正的 \(B^2W\) 与中央范数 \(R\) 不可能都是同一颗有理素的正次幂。完整原三行在一颗差素上的导数另给普通 \(p\) 类群线性泛函，取两个不同坐标差可以检验同一权是否有秩二。[第一情形的单边导数](research/FIRST_CASE_ENDPOINT_JETS_AND_THE_LEADING_DEGREES_OF_THE_THREE_COORDINATE_QUOTIENTS.md) · [单素支撑唯一性及原余因子](research/SECOND_CASE_THE_INVERSE_TEICHMULLER_DIGIT_OF_THE_TRUE_COFACTOR.md) · [普通类与三行射线关系](research/FERMAT_THREE_ROW_RAY_RELATIONS_AND_THE_ORDER_OF_THE_THIRD_DIRECTION.md)

**原坐标差上同一正则权的两个底数【本稿推导】。** 写 \(x^p+y^p=H^p,\ 0<x<y<H,\ p\ge37\)，三条带符号坐标差的绝对值是 \(H+x,H+y,y-x\)。第一情形不加高度条件，每条差各有一颗不同的 \(\ell\nmid6pxyH\)，在同一个偶权 \(2\le k\le p-3,\ p\nmid\operatorname{num}(B_k)\) 上，\(\ell^k=1,\ 2^k\ne1,\ 3^k\ne1\bmod p\)。该权的原根理想在模 \(\ell\) 射线群确实非零。第一情形还可由另一算子对每条差指定一个内点正则权 \(k\ge4\)，排除三条差的信号都由特殊权二解释的可能（§9）。第二情形两条大差均适用，若 \(p\mid H\) 或 \(p\ge10000\)，三条均适用；后一范围的最小差用了此前的插值与第二情形高度定理。证明构造 \((3-\sigma_3)(2-\sigma_2)\vartheta\) 的整数反共轭半元，并精算范数一生成元的分母。三件单独理想在各自所选的一条边上，最短非零整数关系的系数绝对值之和恰为 \(p\)。普通理想主性到同模数射线主性的差额，在 §8 有满足局部费马方程的显式模型。[逐素定理、精确关系重量与局部模型](research/FERMAT_HEIGHT_FREE_NORM_BOUND_FOR_THE_FULL_PRODUCT_RAY_RELATION.md)

**高点处三件原理想的全部奇权【本稿推导，含前述高度输入】。** 第一情形 \(p\ge37,\ H>p^{12000p^5}\) 的每一条两两和，以及第二情形 \(p\ge10000\) 的每条侧边异相位组，均只需三颗实际有理素；中央任一指定非零方向需四颗。其全部奇权的总秩为 \((3p-7)/2\)。独立对第一情形的三个圆分差商，\(p\ge101\) 时每颗非野素须通过超过 \(p/2\) 个独立线性检验，后者无高度前提。[三颗与四颗的选择及最小性](research/FERMAT_THREE_OR_FOUR_ACTUAL_PRIMES_THAT_DETECT_ALL_ODD_RAY_CLASSES.md) · [实际差商的两个标记](research/FERMAT_NEARLY_FULL_LOCAL_LOGARITHM_AND_A_FIXED_SPLITTING_FIELD_FOR_ALL_DIFFERENCES.md)

**第二情形的外部素与原余因子【本稿推导】。** 在两条线性式 \(J_a(k),J_b(k)\) 上，\(p\nmid k\) 时每个值都有 \(q\nmid2pabc\) 以非 \(p\) 倍重数出现，且 \(q^{p-1}\ne1\bmod p^2\)。固定 \(k=\pm1\) 已给四个可查的整数。原下降余因子 \(W\) 的支撑由其自己的字符判定。对 \(p\ge10000\)，§3 给出充要判据，其中所有待检整数都小于 \(H^{1/2+1/p}\)。一般反例上该字符是否在外部有分歧仍待证明。[较小整数及原余因子的检验](research/SECOND_CASE_SMALLER_NORMS_AT_THE_LINEAR_SIDE_ROOTS.md)

**两个闭合的非正则指数【经典定理，本稿复算】。** 对 \(p=1831,12613\) 取 \(q=6p+1,\ w=8\)，分别穷尽 914、6305 个偶指标。对第一颗素的唯一不规则指标，圆分单位乘积的六次幂为 \(2735\bmod10987\)；对第二颗素的四个指标，这些值为 \(48065,41986,42784,56982\bmod75679\)。全都不等于一，Lehmer–Lehmer–Vandiver 判据给出两种情形的矛盾。这是历史已知指数的简短算术证书。[完整公式、全指标检验及复算，§10](research/PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

**三条和、三条差上的同一理想乘积【本稿推导】。** 取 \(T=(I_aI_bI_c)/\overline{I_aI_bI_c}\)。其平方的共轭在六组素的指定合并模数上生成 \((\mathbf Z/p)^{(p-1)/2}\)，每一个奇字符恰贡献一维。一个整群环算子 \(\sum n_i\sigma_i\) 消去它，当且仅当 \(n_i=n_{-i}\bmod p\)。证明先在此前遗漏的权二上给出两条尖点关系和共同类的精确阶，再在 \(\omega\) 权区分单素及多素，最后用同一个生成元在六组素上同余一。合模数取该生成元同余一的最大奇非野有理模数，精确重数由整数内容公式给出。若 \(p\equiv3\bmod4\)，未平方的 \(T\) 另有一个精确的二阶因子。[最大模数及全部关系，§§5–6](research/FERMAT_WEIGHT_TWO_RELATIONS_AT_CUSPS_DIAGONALS_AND_CUBIC_CENTRES.md) · [最后一个奇字符](research/FERMAT_THE_OMEGA_RAY_CLASS_AT_ONE_CUSP_AND_THE_ORDER_P_SQUARED_AT_THREE_CUSPS.md)

第二情形的上述精确秩使用 \(p\ge10000\) 时的既有高度定理。第一情形在 \(p\ge37,\ H>p^{12000p^5}\) 时已经成立：逐个线性因子约去完整 \(p\) 次幂后，两个权的所有基元素的权均至多 \((p-1)/2\)。低于该高度的第一情形还给出另外的逐素限制，每个原差商的素因子必须在同一有限域多项式的两个标记上同时通过 \(\gg p/\log p\) 对导数检验。[降低后的高度门槛](research/FIRST_CASE_REDUCED_KUMMER_MONOMIALS_AND_THE_CUSP_HEIGHT_THRESHOLD.md) · [不依赖高度的双标记检验](research/FERMAT_REGULAR_HASSE_DERIVATIVES_AT_THE_ACTUAL_COORDINATE_DIFFERENCES.md)

**两种情形之间的高度比较【本稿推导】。** 第一情形在 \(p\ge37,\ H>p^{1000p^7}\) 时也有三条两两和的逐权满秩三定理。证明用权二、四控制最小坐标，得到三条和各有 \(>0.29/p\) 的素幂对数质量。假若完全分裂素上有一条关系，整条边将被两个零标签覆盖，总质量却小于 \(4/p^2\)。第一情形若只有较小高度，则须另行处理。[显式高度界与逐边反证，§7](research/SECOND_CASE_THREE_INDEPENDENT_ORIGINAL_RAY_CLASSES_AT_EACH_RATIONAL_CUSP.md)

**第一情形的有限独立反证【本稿推导】。** 在 \(p\le30000,\ p\equiv1\bmod3\) 的指数中，三次范数与固定第三权合起来给出 892 颗素数的逐素反证。对可将范数支撑限于二、三、五的素，公因式检验先迫使一对坐标模 \(p\) 相等，再对余下的对角轨道检查 \(\sum_{j\le(p-1)/2} j^{-3}\bmod p\)。该数对应非对角边在野处的第三系数。有限范围之外，三次陪集公共根在每个乘法阶上的比例有统一上界。[完整判据、计数及独立短证，§§2、6](research/FERMAT_CUBIC_COSET_ROOTS_AT_EVERY_ORDER_AND_PRIME_WITNESSES.md)

**第二情形的三个独立原理想【本稿推导】。** 设 \(p\ge10000\)，令 \(I_a^p=(b+\xi c)_{(p')}\)，循环定义另两件理想。对每条两两和，单用其中在 \(\mathbf Q(\xi)\) 完全分裂的素作模数，每个 \(\omega^{1-k}\) 分量中的三个原类生成 \((\mathbf Z/p)^3\)，其中 \(k=4,6,\ldots,p-3\) 含全部不规则权。其共轭在这些分量的直和上恰有秩 \(3(p-5)/2\)。中央每个非零切线方向单独满足此定理。此处得到的反证排除了全部非零射线关系，尚须从原点再推出一条这样的关系，才能排除假想整数点。[完整推导及细分模数，§§1–5](research/SECOND_CASE_THREE_INDEPENDENT_ORIGINAL_RAY_CLASSES_AT_EACH_RATIONAL_CUSP.md)

**三个差上的另一件完整射线类。** \(I=I_aI_bI_c\) 的反共轭商在合并的坐标差模数上有精确阶 \(p\)，并有一份生成元在每颗保留素上恰好达到指定的同余深度。与这些素互素的 \(G_1\) 上，两差类的逐权秩二亦已推广到全部 \(4\le k\le p-3\) 的偶权。[三差精确阶，§6](research/SECOND_CASE_ALL_THREE_COORDINATE_DIFFERENCES_AND_THE_RAY_CLASS_OF_THE_PRODUCT.md) · [公共因子，§§6–7](research/SECOND_CASE_A_THIRD_RAY_CLASS_AT_THE_EULER_FACTOR_TWO.md)

**公共因子模数上的原理想定理【本稿推导】。** 对 \(p\ge10000\) 的第二情形，用两个普通边根 \(m^p=a+c,\ v^p=b+c\) 将 \(G=\gcd(a+b+c,ab+bc+ca)\) 分出 \(G_1=G/\gcd(G,m^2+mv+v^2)\)。对每个 \(4\le k\le p-3\) 的正则偶权，原理想商 \(I_a/I_c,I_b/I_c\) 在模 \(G_1\) 射线类群的 \(\omega^{1-k}\) 分量中恰生成 \((\mathbf Z/p)^2\)。所有这些权合起来的秩大于 \((p-9)/2\)。证明把两个独立的实际圆分根乘积同时特化到三次根处，证明每一组剩余值都有整除 \(G_1\) 的素数实现，再用进位式和奇字符分解从剩余值恢复原理想。三条分母之间有一条可显式计算的相容关系，独立参数恰可在该关系上自由取值。[式 (6)–(8) 及常数](research/SECOND_CASE_PAIRED_REGULAR_ROOTS_ON_THE_COMMON_EISENSTEIN_FACTOR.md)

**两种情形共用的范数限制【本稿推导】。** 对每条原边取 \(t=u/v,\ z=w/v\)。\(\langle t,z\rangle\) 中在每层 \(\mathbf Q(t^{1/p^n})/\mathbf Q\) 都为元素范数的子群恰为 \(\langle t\rangle\)，理想范数给出同一答案。局部证明利用实际非线性余因子的素 \(q\) 上 \(-t\) 有阶 \(p\)，故每个局部剩余次数为 \(p^{\max(0,n+1-v_p(q-1))}\)。从原方程构造另一条线上的逐层范数原像仍是单独命题。[原坐标塔与规范根](research/FERMAT_UNBOUNDED_IDEAL_NORM_OBSTRUCTIONS_IN_THE_THREE_COORDINATE_RATIO_TOWERS.md)

**同一颗素同时实现整组圆分相位【本稿推导】。** 以下 \(s=\lfloor((p-1)\log_p(5/2)-20)/5\rfloor,\ B=\lfloor(5s+6)/3\rfloor,\ p\ge10000\)。第二情形三条原两两和的乘积含超过 \(5p^{B-1}\) 颗不同的 \(1\bmod p\) 素。在任一固定的中央非平凡方向或侧边异相位组中，任取 \(s\) 个不同的正则偶权，其归一化相位取遍 \(\mathbf F_p^s\)。中央零方向和两侧同相位组上，全部允许的联合轨道也严格含有非野素，每个轨道各有定量下界。此前方向稿已给较少权数的非平凡方向定理。本轮的加强通过两种不同次数的插值以及常数域上首末系数的整除得到。[全部 \(s\) 个权、计数和原有结果的对照，§6](research/SECOND_CASE_SIMULTANEOUS_CUSPIDAL_AND_WEIGHT_TWO_PHASES_AT_SIDE_SUMS.md)

分组估计中的 \(H\) 为最大原坐标。任一基础尖点组含 \(d_i\) 个几何极点时，其纯有限素幂积 \(Q_i\) 满足 \(|\log_H Q_i-d_i/p^3|<1/(100p^3)\)。实绝对值和野素的贡献已在此式中扣除。另对任意 \(p\ge257\)，每条两两和还分别实现全部 \(s\) 维正则权线性轨道。[分组整素幂积，式 (4)–(5)](research/SECOND_CASE_UNIFORM_MASSES_ON_ALL_THREE_PAIR_SUMS.md) · [全部有限线性轨道及野处贡献](research/SECOND_CASE_ALL_FINITE_LINEAR_PHASES_AT_TWO_INTERPOLATION_SCALES.md)

**第一情形不同边的圆分单位读数互斥【本稿推导，调用半单 Gras 定理】。** 对任一非平凡偶权 \(k\)，若边根 \(u_i\) 的一颗素检测到 \(e_k[1-\zeta_p]\) 非零，则另两条边的所有素均读零。因此不同边上完全分裂素的两张剩余对数表卷积恒为零。固定素 \(2\) 给一项二次范数检验。在 \(p=3511\)，该检验要求两个不同坐标对的 Fekete 值都为零，而直接计算仅有同一对的两个倒数可取零。这给该固定指数第一情形的另一个反证。[一般互斥定理与固定指数的短证，§§1–2、6](research/FERMAT_DISJOINT_CIRCULAR_UNIT_SPECTRA_AT_THE_THREE_INTEGER_ROOTS.md)

第二情形原候选下降的幂差若成幂，则两条侧边各自的众多实际素还必须使 \(p^{p-1}-2^p\) 为 \(p\) 次剩余。另由三份有理数 \(-a/(b+c)\) 及其轮换，在 \(p\equiv2\bmod3,\ 3\nmid abc\) 时得到四个纯三次域的普通类数整除条件，适用于两种费马情形。这些均为必要条件。[原幂差检验与例外重数](research/SECOND_CASE_THE_ORIGINAL_COFACTOR_ON_BOTH_SIDE_ROOTS.md) · [三次域的类数与指定素](research/FERMAT_THREE_CUBIC_RADICALS_FROM_THE_ACTUAL_SIDE_SUMS_AND_SPLIT_CLASS_FIELDS.md)

**第一情形三条原边上的实际分裂素【本稿推导，调用 Furtwängler 第一定理】。** 取三条两两和的带符号整数 \(p\) 次根 \(u_1,u_2,u_3\)，令 \(S=\sum u_i,\ H_p=\min_{\ell\mid abc}v_p(\ell^{p-1}-1)\ge2\)。证明得到 \(p^{H_p}\mid S,\ 0<|S|<\min|u_i|\)。每个整数 \(E_i=|u_i|/\gcd(u_i,S)\) 大于 \(p^{H_p}\)，其每颗素因子均在 \(\mathbf Q(\mu_{p^{H_p}},\sqrt[p]p)\) 完全分裂；三件 \(E_i\) 的素支撑互不相交。此结论对所有第一情形候选成立，不需先指定辅助素或高度下界。[实不等式、三轴最大公因数与分裂，§6](research/SECOND_CASE_DISTRIBUTION_OF_THE_HIGH_PRIME_FACTORS_AMONG_CUSPIDAL_BRANCHES.md)

**第一情形指定野纤维的逐权延拓【本稿推导】。** 除有理两两和的当地幂类相等及已定的权一部分，延拓到野外不分歧全局扭曲恰须在六个坐标比上逐项检验 Mirimanoff 多项式；用哪一项取决于类群的反射秩差。在 \(p\le10000\) 的旧筛余下的六个局部纤维中，\(B_2\) 的圆分单位已经阻止全部延拓。在 \(p=59\) 用素 \(709\) 的 Jacobi 和可直接构造非零奇权伪单位，排除更早的全部十二个野候选。低阶坐标比另有实二次单位判据，适用范围按 \(p\bmod24\) 写明。[充要条件、Jacobi 和证书及二次域条件](research/FERMAT_THE_EXACT_MIRIMANOFF_TEST_FOR_CUSPIDAL_EXTENSION_AND_JACOBI_SUM_WITNESSES.md)

**第二情形高因子的分布及下降障碍【本稿推导】。** 原来的整数 \(D\) 按两相位 \(\rho=\varepsilon^j\) 分成 \(p\) 组，各组完整素幂有单独的有效下界。超过只依赖 \(p\) 的可计算高度后，中央 \(B,D_0,\ldots,D_{p-1}\) 各需一颗不同的 \(1\bmod p\) 素，另外两边各需另一颗，合计至少 \(p+3\) 颗。对候选下降中的 \(P=B^2W\)，已给出第一野位何时强迫 \(W\) 含与 \(2pabc\) 互素、重数非 \(p\) 倍的真素。真素只落在平移值上的结论需另行转回原整数。[极点轨道与高度，§§1–5](research/SECOND_CASE_DISTRIBUTION_OF_THE_HIGH_PRIME_FACTORS_AMONG_CUSPIDAL_BRANCHES.md) · [原余因子与平移值的区别](research/SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md)

三次剩余给出与指数大小无关的支撑排除。若三个坐标去掉立方因子后的素支撑分别仅为 \(31,67,73\)，或者仅为 \(7,31,67\)，三处字符方程没有共同的非零重数解。两组各自均允许任意带符号立方因子。更一般的相容矩阵可在同一个纯三次域中控制普通类群的三挠。[支撑乘积相容式与主属条件](research/FERMAT_CUBIC_RESIDUE_CYCLES_AND_THE_PRINCIPAL_GENUS_OF_THE_COORDINATE_FIELD.md)

第二情形的侧坐标素还有一条对所有 \(p\equiv3\bmod4,\ p\ge7\) 有效的限制。设 \(f=(p-1)/2,\ \operatorname{ord}_p(q)=f,\ q\mid ab\)。除 \(q^f\equiv1\bmod p^2\) 外，还必有 \(1-\zeta_p\) 在 \(\mathbf F_{q^f}\) 为 \(p\) 次幂。在每个满足前述阶和同余的固定模 \(p^2\) 剩余类内，恰有相对密度 \(1/p\) 的素通过后一项。证明利用二次分解域的类数界和类数与伯努利数的同余。[侧坐标素的必要条件及精确密度，§7](research/FERMAT_FULL_CUSPIDAL_DESCENT_AND_SECOND_CASE_CLASS_MAP.md)

**全部尖点切线的全局条件【本稿推导】。** 对第二情形点，所有尖点切线比在非野素的读数都由一个等变映射 \(\mathrm{Cl}(\mathbf Q(\zeta_p))/p\to\operatorname{Hom}(\mathscr C,\mu_p)\) 给出。在分解域次数至多二的素上，全部相对读数必为零。对 \(p=59\)，这迫使 \(53\cdot277\mid c\)，将旧表的 66 颗强制素增至 68 颗，各自满足 \(v_q(a+b)=59v_q(c)\)。余下 \(137\) 确有 \(c\) 为单位的局部点。第一情形相应的野处字符由两个模 \(p^2\) 剩余完全决定；该字符能否延拓到全局，等价于它消去非野赋值全为 \(p\) 倍的有限维乘法类空间。对二次分解域的素，式 (7) 给出延拓在该素的唯一可能读数。[全部尖点的两种情形、复算及延拓判据](research/FERMAT_FULL_CUSPIDAL_DESCENT_AND_SECOND_CASE_CLASS_MAP.md)

**第一情形原同源的两个实算【本稿推导，调用已知的七次 Jacobian 有理点定理】。** 交替 Prym 原同源的 Tate–Shafarevich 核在 \(p=7\) 为 \(\mathbf Z/7\)，在 \(p=5\) 为零。指数七的非对角反例将迫使该核为零，故已在该指数真正导出全局矛盾。对应主齐性空间在每个完备化有点，在有理数域无点，周期与指数都为七。一般指数还须分别确定原同源的野处像和有理点像。[七次整体计算与五次局部迹](research/FERMAT_THE_ORIGINAL_ALTERNATING_ISOGENY_AT_FIVE_AND_SEVEN.md)

**第二情形整数根的下降【本稿推导】。** 由原三条整数根构造互素的 \(X,Y\) 和 \(P=\Phi_p(X,Y)/p\)，严格满足 \(1<P<R\)，其中 \(R^p=(a^p+b^p)/(p(a+b))\)。若 \(P\) 与 \(p(X-Y)\) 同为整数 \(p\) 次幂，即产生同指数、更小野深的第二情形整数点。写 \(h=v_p(c)\)，新野深恰为 \((2h-1)/p\)；原手稿现给出两项幂条件中若干素的精确重数，以及由高因子指定部分单独控制的高度界。[两项幂条件与严格高度下降](research/SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

**原平方差与所有高层的共同三次域【本稿推导】。** 在 \(F=\mathbf Q(\sqrt[3]{abc})\) 中，三轴同层圆分值的每个比都有显式元素范数原像。当 \(p\equiv2\bmod3\) 且三个坐标均非立方，同一非零三挠理想类至少在一条轴上同时由原 \(V\) 与第二层的互素支撑表示。此三挠来自坐标，和先前的模 \(p\) 秩属于不同群。尚待建立能够排除该分支的上界。[显式范数、理想与实际定标素](research/FERMAT_SECOND_LAYER_NORMS_AND_IDEAL_CLASSES_IN_THE_CUBIC_FIELD_OF_THE_COORDINATE_PRODUCT.md)

**指数 \(607\) 的无条件反证【经典判据，本稿复算】。** 全部 302 个伯努利偶指标只有 \(592\) 不规则。在素数 \(20639=34\cdot607+1\) 上，用两种等价乘积分别得 \(Q_{592}=20355,\ Q_{592}^{34}=9716\ne1\)。经典 Lehmer–Lehmer–Vandiver 定理由此同时排除两种情形。以下满秩局部数据另用于研究一般指数的障碍。[完整有限证书与文献，§9](research/PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

**第二情形的固定素集与三轴满秩【本稿推导】。** 三个第二层圆分因子的模 \(p\) 秩，可以从实际幂差素的带重数读数传回 \(p(2^p-1)(2^p+1)\) 上的有限素集。三行组成的显式矩阵，其秩不超过三个全局幂类的秩。第二情形的两个侧边标记在野处的贡献完全消失。在非正则指数 \(607\)，可在 \(2^{607}-1\) 上独立指定三项读数，并同时保留原三侧权一方程和全部线性根；结合其余固定处的尖点邻域，可使矩阵为单位阵。这给出一族处处通过这些方程、却排除所有秩至多二的有限处条件。它是否涵盖假想整数点，仍需额外的全局论证。[固定处互反、满秩判据与八项覆盖，§§6–7](research/FERMAT_SECOND_LAYER_MOD_P_RANK_AND_TWO_FIXED_CHARACTERS_AT_THE_COORDINATE_DIFFERENCES.md)

在 \(5\le p\le10000\) 的 1227 颗素数中，第一情形的原始模 \(p^2\) 条件保留了 2380 个 \((p,T)\)。三侧权一扭曲在野处真正有点的只剩 \(p=13,181,2521\) 各两个；这六个在素数 \(2\) 全被排除。因此只查野处及 \(2\) 已能闭合这个区间的第一情形。这给出特定扭曲的完整局部分类，指数覆盖未超过已有范围。[完整参数表及复算，§3](research/FERMAT_FINITE_RANGE_AND_GLOBAL_TWISTS_OF_THE_THREE_SIDE_SIEVE.md)

**三侧权一方程的局部充要判据【本稿推导】。** 固定第一情形的 \(T=-a/c\bmod p\)，相应的三条圆分开根条件定义一张次数 \(p^3\) 的有理覆盖扭曲。在 \(p\) 处，每条边的剩余 \(s\) 唯一指定坐标比模 \(p^2\) 的提升 \(\widehat s\)。置 \(W=1-T,\ U=-T/W\)，野处有点恰当且仅当 \(\widehat U\widehat W+\widehat T=0\bmod p^2,\ \widehat T^p+\widehat W^p=1\bmod p^3\)。在所有好素数 \(q\ge p^{10}\)，任意三元读数都有非尖点实现。因此一张给定的第一情形扭曲是否处处有局部点，可用有限次计算判定。第二情形的扭曲在每个完备化都有非尖点，即使加入三组线性幂条件亦然。[有理下降、截止界及野处逆构造](research/FERMAT_FINITE_RANGE_AND_GLOBAL_TWISTS_OF_THE_THREE_SIDE_SIEVE.md)

**有理点的两个全局约束【本稿推导】。** 第一，三条字符在所有费马循环商的 Jacobian 拉回上同时为零。全部拉回的有理指数被 \(p^2\) 整除，若有非对角第一情形点则被 \(p^3\) 整除。三侧同源及其交替 Prym 同源的对偶 Selmer 群对每个 \(p\ge5\) 都消失。原同源的 Tate–Shafarevich 核仍可能为零或一维，若为一维即可排除非对角轨道。第二，三轴的有限二对数满足同一和式。在第一情形 \(p\nmid V\) 且三轴读数均非零时，模 \(p\) 秩一强制三个整数幂类全部相等，并迫使原坐标幂差的好素在两个独立指定扩张中同时分裂。[循环商与有理指数，§5](research/FERMAT_FINITE_RANGE_AND_GLOBAL_TWISTS_OF_THE_THREE_SIDE_SIEVE.md) · [同源的野处像与对偶，§§6–7](research/FERMAT_THE_ALTERNATING_WEIGHT_ONE_CHARACTER_AND_THE_RATIONAL_CUSPIDAL_RETRACTION.md) · [第二圆分层的模 \(p\) 秩](research/FERMAT_SECOND_LAYER_MOD_P_RANK_AND_TWO_FIXED_CHARACTERS_AT_THE_COORDINATE_DIFFERENCES.md)

**第一情形共用同一个野处坐标比。** 在 \(p\nmid abc\) 时，所有辅助素的三侧权一符号都约束同一个 \(T=-a/c\bmod p\)。原费马方程另要求 \(T^p+(1-T)^p\equiv1\bmod p^2\)，式中可取任意整提升。三侧符号本身已有 Gras–Quême 的定理；本稿把它们转成模各个 \(q\) 的有理点枚举，再在 \(\mathbf F_p\) 中取交集。例在 \(p=79\)，\(q=103\) 只留下 \(T=5,16,21,59,64,75\)，\(q=181\) 只留下 \(T=24,56\)。两张非空表互斥，故得这一指数第一情形的独立辅助素反证。一般指数仍须证明总能获得足够的筛减。[三侧权一公式的文献出处，推论 3.6](https://www.numdam.org/item/10.5802/pmb.a-146/) · [共同野剩余的计算，§7](research/FERMAT_PRIMITIVE_CYCLOTOMIC_MOMENTS_AT_PRIME_POWER_LEVELS.md)

对非正则素数 \(p=59\)，野处本来容许十二个 \(T\)。辅助素 \(503\) 与野处共同留下 \(\{4,15,21,39,45,56\}\)，辅助素 \(1823\) 与野处共同留下 \(\{5,12,16,44,48,55\}\)。两处都单独容许六个野剩余，却不能来自同一个整数 \(a/c\)。因此这两处和野处就给指数 \(59\) 第一情形的矛盾。[完整有限域证书，§7](research/FERMAT_PRIMITIVE_CYCLOTOMIC_MOMENTS_AT_PRIME_POWER_LEVELS.md)

在同一指数，两种情形还有一份可逐项复算的经典库默尔路线证书。二十八个伯努利偶权模 \(59\) 只有 \(44\) 为零。取辅助素 \(709=12\cdot59+1\)，正弦乘积 \(Q_{44}=319\bmod709\)，其十二次幂为 \(645\ne1\bmod709\)。Lehmer–Lehmer–Vandiver 判据即排除两种情形。这个证书不依赖先前的大范围数据表。[二十八个余数与经典判据，§8](research/PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

**第二情形直接约束原始坐标【本稿推导】。** 设 \(p\mid c\)。三个原坐标的圆分线性因子在权一上给出三条必须同时满足的有限域方程，可以逐颗辅助素检验 \(q\nmid c\) 是否已导致矛盾。这一步无需为二次因子另设整数根。在 \(5\nmid c,\ 5^{p-1}\not\equiv1\bmod p^2\) 的分支，\(\Phi_p(a,c)\) 和 \(\Phi_p(b,c)\) 各有一颗重数非 \(p\) 倍的原始素，两颗必不同。对任意非退化有理比和每个固定的 \(d\)，还证明有无穷多颗低重数原始素，其剩余阶的 \(p\) 部分恰为 \(p^d\)。[原坐标、固定阶与逐素证明](research/PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

在指数 \(59\) 上直接检验时，若 \(59\mid c\)，则每颗 \(q\le311\) 的素数除 \(53,59,137,277\) 外都必须整除同一个 \(c\)。将这六十颗素再乘 \(709,827,1063,1181,1889,2243\)，记所得六十六素之积为 \(P\)。每颗都有 \(v_q(a+b)=59v_q(c)\)，故 \(59^{59h-1}P^{59}\mid a+b\)，其中 \(h=v_{59}(c)\)。尤其在 \(1181\)，由 \(a+c=m^{59}, b+c=v^{59}\) 可知 \(-a/b\) 是 \(59\) 次剩余；与 \(59\) 次单位根群相交只余 \(1\)。在真正的 \(q\equiv1\bmod p^2\) 上，中央导数与整数幂条件合为实圆分单位读数多项式的二重零条件。[纠正后的六十六素证书，§7](research/PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md) · [实圆分单位、二重零及逐素大小界](research/SECOND_CASE_CENTRAL_DERIVATIVE_AND_THE_REAL_CIRCULAR_UNIT.md)

**两组互不重合的外部素理想基【本稿推导】。** 在原 \(V\) 的两个非零相位素给出二、三独立读数的分支，第一组可在同一条轴上选取。删去这整条轴，仍能从另两轴中选出第二组。两组的四颗有理素都不同，且各有低重数。在三坐标对称的同一个根域 \(K(\sqrt[p^n]{z(z^2-17z+99)/216})\) 上，两组都给同一普通类群商 \(C_p^2\) 的基，其中 \(z=V^3/(abc)^{2p}\)，所需 \(n\) 由两颗输入素的赋值明确决定。[三轴相位之和与共同根域，§6](research/FERMAT_SIX_WEIGHTED_PRODUCTS_AND_SPLITTING_BACK_AT_EVERY_PRIME_OF_V.md)

**三轴的第二圆分层【本稿推导】。** 两种情形通用。记 \(C_i\) 为 \(\Phi_{p^2}(a_i^2,a_ja_k)\) 去掉野素后的整数。其三对最大公因数同为 \(g\)，三个 \(C_i/g\) 两两互素且各自大于一。各选一颗素后得到三个不同的 \(q_i\equiv1\bmod p^2\)，在本轴的重数严格较高。所得赋值矩阵行列式为正，故 \(C_1,C_2,C_3\) 乘法独立。对公共素，三轴中至少两个重数严格小于 \(p\)。[有限层整数界、赋值矩阵及野素分裂的相容根系](research/FERMAT_COMMON_PRIMES_OF_THE_THREE_EXACT_PRIME_POWER_LAYERS.md)

**完整范数关系的范围【本稿推导】。** 在 \(1+x^p+y^p=0\) 的函数域，对固定一轴 \(T=(xy)^p,\ H=1-\Phi_2(T)\Phi_3(T)/6\)，已经算清三个轴的六个完整圆分值、六个加权乘积及常数二、三在 \(H^{1/p^n}\) 根域里的全部范数关系。十四个元素生成 \((\mathbf Z/p^n)^{13}\)，唯一的模 \(p^n\) 本原关系由 \(\Phi_2(T)\Phi_3(T)/6=N(1-H^{1/p^n})\) 给出。在实际整数点上另有六个加权乘积在原 \(K(\sqrt[p]V)\) 中为范数的充要条件，并能构造在全体 \(pVabc\) 上素同时分裂的普通类群商。[函数域定理及开根基变换](research/FERMAT_NORMS_OF_THE_FULL_CYCLOTOMIC_VALUES_ON_THE_FERMAT_CURVE.md) · [原点判据、两种情形的分裂与逐素抵消](research/FERMAT_SIX_WEIGHTED_PRODUCTS_AND_SPLITTING_BACK_AT_EVERY_PRIME_OF_V.md) · [精确层的互反转移](research/FERMAT_PRIMITIVE_CYCLOTOMIC_MOMENTS_AT_PRIME_POWER_LEVELS.md)

**第二情形四根分支的固定底域。** 设 \(p\ge59,\ p\mid c\)，四个指定二次因子有普通整数 \(p\) 次根。若两份横向原始余因子又都是 \(p\) 次幂，令 \(u/v\) 为它们的正根之比、约至互素。在 \(v_p(c)=3\) 时，固定域 \(\mathbf Q(\zeta_p,\sqrt[p]{u^{2p}-v^{2p}})\) 具有无限普通不分歧 \(p\) 塔，且可要求唯一野素在整座塔中完全分裂。所用输入是两颗不同的原始素、射线类群的秩下界及 Golod–Shafarevich 判据。一般 \(v_p(c)\) 的相应底域与层数见专题。塔的存在仍与普通类域论相容。[根比、显式根域与无限塔，§§2、5–6](research/SECOND_CASE_THE_COFACTOR_ROOT_RATIO_AT_FORCED_COORDINATE_PRIMES.md)

**从原 \(V\) 的两颗素定位两个外部原始素【本稿推导】。** 设 \(i,j,l\) 为原坐标，\(V=i^{2p}-(jl)^p\)。若两颗非零相位素 \(\ell_1,\ell_2\mid V\) 对二、三的 \(p\) 次剩余字符独立，可取同一个坐标 \(i\)，在 \(\Phi_{2p}(i^2,jl)\)、\(\Phi_{3p}(i^2,jl)\) 各找到一颗重数非 \(p\) 倍的素 \(r_2,r_3\)。比值 \(jl/i^2\) 在两处的阶分别恰为 \(2p,3p\)。两颗外部素在由原 \(\ell_1,\ell_2\) 确定的两个循环扩张中仍给独立 Frobenius，且有指定的剩余次数一素理想在同一普通类群商中独立。证明使用权负一的类群消失和两次全局 Hilbert 互反。另在第一情形，若 \(v_p(2^{p-1}-1)=2\)，每个坐标的 \(\Phi_p(i^2,jl),\Phi_{2p}(i^2,jl)\) 至少有一件具备重数非 \(p\) 倍的非野原始素；这项结论无需预先有两颗见证。[逐素转移，式 (4)、(6)–(9)](research/FERMAT_TRANSFER_OF_TWO_TO_PRIMITIVE_PRIMES_OF_THE_OPPOSITE_SIGN.md)

**两种平方变换的终点与两座归一化域【本稿推导】。** 固定原坐标 \(i\)，只要 \(V,W_i=2i^{2p}-V\) 中之一为整数 \(p\) 次幂，就用它构造以 \(\pm i^2\) 为指定坐标的新点。这样的混合路径若长 \(L\)，则 \(2^L<2|i|\)；终于一个 \(V,W_i\) 均非幂的点。另在 \(V\) 有非野、非 \(p\) 倍重数素的原点，可精确计算 \(j/i\) 和 \(V/i^{2p}\) 在两种归一化根域合成后的全部范数关系。两处深度 \(D\) 的独立见证足以在这个由原坐标给出的域中排除第 \(D+1\) 层的全部本原 \(2^u3^v\)，允许任意分母。[初等终止界与使用 Faltings 有限性的加强](research/FERMAT_TERMINATION_OF_MIXED_SQUARE_TRANSFORMS_AND_HIGHER_MIDPOINTS.md) · [同域的两个范数阶与常数障碍](research/FERMAT_TWO_NORMALIZATIONS_AND_TWO_NORM_ORDERS_IN_THE_SAME_FIELD.md)

**二、三在原 \(V\) 单根域中的范数【本稿推导】。** 取 \(A_i=a_i^p,\ V=A_1^2+A_1A_2+A_2^2,\ D_n=\mathbf Q(V^{1/p^n})\)。对 \(q\mid V,\ q\nmid6p\)，置 \(h_q=v_p(q-1),\ k_q=v_p(v_qV)\)，并将 \(V\) 写成 \(W^{p^g}\)，其中 \(g\) 最大。令 \(\widehat h_q=h_q-\max\{0\le j\le h_q:W\in\mathbf Q_q^{\times p^j}\}\)。则 \(2^u3^v\) 是 \(D_n\) 的有理元素范数，当且仅当它在每颗这样的 \(q\) 模 \(q\) 都是 \(p^{\min(\widehat h_q,(n-k_q)_+)}\) 次幂。若要求原像在这些素上全为单位，则把 \(\widehat h_q\) 换为 \(h_q\) 即得充要条件。两种判据都能用两行剩余对数确定首个排除全部本原指数对的层数。特别是两颗深度 \(D\) 的首位独立素如都满足 \(h_q>D\)，从第 \(D+1\) 层起连分式范数都排除全部本原方向。一般两见证分支已排除整数原像，并给出绝对范数为二、三的指定素理想之间主理想关系的必要整除条件。[同域范数、两素判据及原单根域的式 (7)–(11)](research/FERMAT_REVERSING_THE_NORM_TARGET_AND_TWO_PRIMES_CERTIFYING_ALL_CONSTANT_DIRECTIONS.md)

若 \(2^u3^v\) 在原单根域中是普通元素范数，却在部分 \(V\) 的素因子上强制出现分母，现已求出这些素上分母理想范数的最小值。每颗这样的 \(q\) 只须一次使用一颗最小剩余次数 \(f_q\) 的分母素，与另一颗相同剩余次数的分子素配对。所有逐素下界可由同一个整体原像同时达到。[分母范数的精确乘积，式 (12)](research/FERMAT_REVERSING_THE_NORM_TARGET_AND_TWO_PRIMES_CERTIFYING_ALL_CONSTANT_DIRECTIONS.md)

**第二情形的非幂区间【本稿推导】。** 假设 \(p\ge59,\ p\mid c\)，四个指定归一化二次因子有整数 \(p^D\) 次根。若 \(D+2\le v_p(c)\le2D\)，两份共享根幂差 \(-Sc/g\) 的顶层原始圆分余因子至少一份非 \(p\) 次幂；换作按另一差配对，两份均非幂。这里 \(S=a+b+c,\ g=\gcd(S,ab+bc+ca)\)。最先能应用的一组是 \(D=2,v_p(c)=4\)。另有独立于 \(v_p(c)\) 的剩余符号检验，若两份都为幂，全部通过该检验的辅助素必须整除原坐标 \(c\)。[端点的分裂、四个余因子与辅助素，§§4–7](research/SECOND_CASE_FOUR_CYCLOTOMIC_COFACTORS_AT_EACH_ROOT_LAYER.md)

**最小反例的两个独立差根【本稿推导】。** 固定素数 \(p\ge5\)，合并第一、第二情形取 \(V\) 最小。令 \(A_i=a_i^p,\ D_i=A_j-A_k\)。存在 \(t\) 使另两条 \(X_{i,t}=D_i^2/(3A_t^2)\) 在有理数模 \(p\) 次幂群中独立。三不整除坐标时，取 \(9\mid D_t\) 的唯一指标。如果另两条 \(D_i/3,D_j/3\) 都是整数 \(p\) 次幂，它们的差即为带符号的 \(A_t\)，所得新点满足 \(V'=V-2(D_t/3)^2<V\)。三整除一坐标时，对原来的同号两项作差得到另一严格下降。由此选出的两个实根式每层合成次数均为 \(p^{2n}\)，且 \(B_t=V/(3A_t^2)\) 在每一层都是整体元素范数。两条单根塔各有逐层相容的显式原像。在两颗 \(V\) 素的二、三字符独立且重数的 \(p\) 进赋值都等于 \(D\) 的分支，\(B_t\) 在每个非零常数方向的实 \(p^{D+1}\) 次根域均为非范数。加固定的 \(3^{1/p}\) 则有只涉及 \(V\) 的共同充要条件。[严格下降与合成域，§§4–5；固定三根，§6](research/FERMAT_COMPATIBLE_REAL_NORMS_AND_THE_HEIGHT_IN_THE_TWO_CONSTANT_TOWERS.md)

**第二情形两份余因子同时为幂的代价【本稿推导】。** 在规定的四个归一化二次因子都是整数 \(p\) 次幂时，\(p\ge59,\ p\mid c\)，两个具有公共幂差的指定余因子若同为幂，就给出一个正整数，其在 \(p\) 的准确赋值为 \((p+2)v_p(c)-2p-1\)。实上界给 \(\max(|a|,|b|)>\tfrac12p^{p(p+5)/2}(p/\log(4p))^{p^2/2}\)，并有另两条按坐标大小的排除范围。低于门槛至少一个末端类非零。第一情形另有六个原始导子给出的定向互反与普通类群商；最小反例的艾森斯坦除法在有效重数前提下给多个独立外部素。[第二情形的整数与高度](research/SECOND_CASE_TWO_POWER_COFACTORS_AND_THE_INTEGER_OF_ORDER_P_PLUS_TWO.md) · [原始导子的互反](research/FERMAT_TAME_CHARACTERS_OF_THE_POWER_DIFFERENCES_AT_THE_ORIGINAL_V.md) · [定向除法与实际公因子](research/FERMAT_INDEPENDENT_EXTERNAL_CLASSES_FROM_EISENSTEIN_DIVISION.md)

**原幂差的共同元素范数【本稿推导】。** 记 \(A_i=a_i^p\)。\((A_j-A_k)^2/3\) 的两个有理根式输入为 \(2,V/3\)：前者的循环范数原像为 \((a_i+a_j\sqrt[p]2)^2/(1+\sqrt[p]2)\)，后者的原像为 \(\sqrt[p]{V/3}-a_j a_k\)（相应循环层非平凡时）。在合成域上，每个局部符号为一，Tate 范数障碍所在的外平方按 \(\omega^2\) 变换，对有理数的障碍为零。再由次数互素将范数原像下降至 \(\mathbf Q(\sqrt[p]2,\sqrt[p]{V/3})\)。两种情形均成立。再加 \(\sqrt[p]3\) 后，惟一可能的局部障碍来自原幂差中重数非 \(p\) 倍、且三在当地不能开 \(p\) 次根的 \(q\nmid6p\)。[双向整体范数与扩域的充要条件](research/FERMAT_THE_THREE_POWER_DIFFERENCES_AND_THE_THREE_MIDPOINT_SUMS_AT_V.md)

**第二情形指定整数的非幂判据。** 若指定的两个归一化二次因子有整数 \(p^D\) 次根，则可在 \(\gcd(c,a+b)\) 的一颗实际素上使指定两根之比达到满阶。对这两个因子的首层根 \(A,B\)，当 \(K(\sqrt[p]{A^p-B^p})\ne K=\mathbf Q(\zeta_p)\) 时，指定的末端根类非零等价于 \(\Phi_p(A,B)/p\) 不是整数 \(p\) 次幂。非零时所得至少四维不分歧扩张在原 \(V\) 的任意归一化根式层基变换后维数保持。[满阶素、基变换及等价判据，§§1–4](research/SECOND_CASE_A_PRESCRIBED_PAIR_OF_ROOTS_AT_THE_WILD_COORDINATE.md)

**两处约化给出的矛盾【本稿推导】。** 以下 \(p\ge59\)，\(\mathcal E_D\) 表示至少有一颗非零相位素 \(\ell\mid V\) 满足 \(p^D\nmid v_\ell V\) 的方向集合。在 \(\mathbf Z[\operatorname{Gal}(\mathbf Q(\zeta_p)/\mathbf Q)]\) 中用子式准确消去指定方向的全部除子。对所得权一元素 \(\zeta^\alpha u^{p^D}\)，若两处的根单位指数不同，至少一处的剩余域含 \(p^{D+1}\) 阶元。在 \(3\nmid abc\) 的第一情形，底数二、三的指数向量之差恒为固定的六维向量，而相位的任意三列都不能张成它。故若 \(s_b=v_p(b^{p-1}-1)\)，则 \(\#\mathcal E_{\max(s_2,s_3)}\ge4\)。第二情形且 \(3\nmid abc\) 时，野处与三处本身便产生这个固定差，故 \(\#\mathcal E_{s_3}\ge4\)。若 \(H=v_p(c)\ge s_3,\ p\mid c\)，在 \(\mathbf Q(\zeta_{p^H},\sqrt[p^H]{V/a^{2p}})\) 的普通类群模去野素类后，有十个阶 \(p^{H-s_3+1}\) 的独立直积商因子。[权一构造与两处互反](research/FERMAT_THE_THIRD_DIGIT_WITH_TWO_EXCEPTIONAL_PHASE_DIRECTIONS.md) · [全部三列的排除与十个因子](research/SECOND_CASE_THREE_EFFECTIVE_DIRECTIONS_AT_THE_PRIME_THREE.md)

若 \(\#\mathcal E_D\le2\)，普通奇权及艾森斯坦扭曲偶权又迫使其它非零方向上的三成为局部 \(p\) 次幂。此时三处有非零指数差便给 \(s_3\ge D+2\)。在第一情形 \(s_3=2\) 时至少两颗有效素已经迫使原域 \(\mathbf Q(\zeta_p,\sqrt[p]V)\) 有无限普通非分歧 \(p\) 塔，所有 \(p\) 上素在各层完全分裂。要沿类域论路线排除此分支，还需同一域上的相反算术限制。[两方向外的分裂、属扩张与类域塔](research/FERMAT_THREE_AS_A_LOCAL_POWER_AWAY_FROM_EFFECTIVE_DIRECTIONS.md)

**重数分支的直接排除【本稿推导】。** 设 \(p\ge59\) 且为第一情形，所有非零相位重数均为 \(p^D\) 的倍数。三组 \(V=(a_i^2)^p-(a_ja_k)^p\) 的权负一关系，连同艾森斯坦因子的最高偶权关系，迫使所有这些素在 \(\mathbf Q_\ell\) 中同时允许对 \(V,3\) 开 \(p\) 次根。将权一投影写成 \(\zeta^h y^{p^D}\)，比较全部 \(3\) 上素的驯 Hilbert 符号，得到 \(3^{p-1}\equiv1\bmod p^{D+2}\)。任一坐标轨道都至少有两条轴给出非零差。相同互反在 \(g\) 的全部公共素上求和，给 \(g^{p-1}\equiv1\bmod p^{D+2}\)。在秩一满剩余次数端点还可以单取 \(q\)。这些给出条件性矛盾，完整结论还须处理高阶同余及其它重数分支。[局部分裂的两证](research/FERMAT_WEIGHT_MINUS_ONE_AND_SPLITTING_AT_ALL_NONZERO_PHASE_PRIMES.md) · [整体乘积公式与辅助素反证](research/FERMAT_THE_THIRD_DIGIT_FOR_THREE_AND_THE_COMMON_PRIME.md)

第二情形在相同重数条件下也已有三上与野处的比较。若 \(p\mid c\) 且 \(3\nmid c\)，仍需 \(3^{p-1}\equiv1\bmod p^{D+2}\)；一般有 \(2D+1\le v_p(c)\)，两个 \(p\)-单位坐标的 \(p-1\) 次幂均为 \(1\bmod p^{D+2}\)。第一情形的普通轨道还可消去坐标的高位，得到三次多项式的整除条件。[第二情形的逐轴证明](research/FERMAT_WEIGHT_MINUS_ONE_AND_SPLITTING_AT_ALL_NONZERO_PHASE_PRIMES.md) · [普通轨道的三次余式](research/FERMAT_THE_THIRD_DIGIT_OF_THE_TWO_ORIGINAL_POWER_SUMS.md)

**六根的另一个固定数域【本稿推导】。** 第一或第二情形令 \(N=(a^2+b^2+c^2)/g\)。三种互素等幂和在 \(\mathbf Q(\sqrt[p]N)\) 给两个可由分歧行检验的非属方向。两行独立时其正规闭包有无限不分歧 \(p\) 类域塔，在野素仍能要求完全分裂。行秩不足二时，无 \(p\) 次幂因子的部分 \(u\) 满足 \(2\le u\le 2N^{4/\sqrt p}\)，而且许多 \(\ell^p\) 整除实际整数 \(N\)。二在这个纯域分歧，原 \(V\) 域在二不分歧。[完整定理及纯域下降](research/FERMAT_TWO_UNRAMIFIED_BLOCKS_FROM_THREE_REPRESENTATIONS_OF_THE_SQUARE_SUM.md)

**第一情形的六根剩余指数【本稿推导】。** 假如六个归一化二次因子都是 \(n=p^D,\ D\ge1\) 次幂，记其六个正整数根为 \(r_i\)。在 \(S=a+b+c\) 内有素 \(\ell\nmid6pabc\)，使每个 \(r_i/r_j\ (i\ne j)\) 在 \(\mathbf F_\ell^\times\) 中的阶恰含 \(p^D\)。在剩余大指数上，同一批这样的素所给的五个相对指数向量，在任意删去至多 \(\lfloor n^{4/5}/400\rfloor\) 颗后仍张满 \((\mathbf Z/n)^5\)。证明将坏素的完整重数压入六个不同整数的差积，再以两种模数的短整数关系控制单一素与共同消去关系。该结论不要求秩一。[证明及两类素的高度界，§§7–8](research/FERMAT_ZERO_PHASE_POWER_SUMS_AND_THE_TANGENTS_OF_THE_THREE_REAL_ROOTS.md)

**同域的范数判定【本稿推导】。** 第一情形满剩余次数秩一时，三条线性边经圆分单位归一化后都是元素范数。对其指定共轭乘积，一层的 \(p\) 外整范数等价于定向比根域上的二重元素范数。第二情形中，三轴及总因子的四个共轭比在反圆分第 \(ph-1\) 层没有任何本原指数组合是范数；同时检测两项射线读数的一座固定循环塔，在两个同余条件成立时已可降到第 \(h\) 层。这些都是对假想整数点的必要条件。[第一情形的精确范数等价](research/FERMAT_NORMALIZED_LINEAR_FACTORS_AND_EXACT_INTEGRAL_NORMS.md) · [根式子域分类](research/FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md) · [第二情形四个实际共轭比](research/SECOND_CASE_FOUR_AXIS_RATIOS_IN_GLOBAL_NORM_GROUPS.md)

**第一情形，所有非零相位素的分裂【本稿推导】。** 若这些素的 \(v_\ell(V)\) 都是 \(p\) 的倍数，将三条边投影到类群为零的 \(\varepsilon\omega^{-2}\) 权，得到它们在 \(E(\sqrt[p]{V/3})/E\) 全部分裂。在满剩余次数秩一分支，由此排除了规范根式支撑在全部非零相位素及原坐标上的可能。三条边的整权二投影 \(\alpha_i\) 中，正幂乘积 \(\prod_i\alpha_i^{r_i}\) 是 \(M/E\) 的整范数，当且仅当 \(r_1(a-b)+r_2(b-c)+r_3(c-a)=0\bmod p\)。候选解在每个有限完成都能取整。要导出矛盾，可以构造违反这个同余的整范数表示。[坐标范数、分母和最高偶权，§4](research/FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md) · [原轴素分裂和消失因子的局部公式](research/FERMAT_THREE_DIFFERENCES_AND_LOCAL_SPLITTING_OF_THE_WEIGHT_TWO_RADICAL.md)

同一分支的有限循环升层可用一至两个共轭素轨道检测，惰性 \(p\) 时其确切高度是 \(1+\max_{z\text{ 当地非幂}}v_p(\#k_v-1)\)，空集取最大值零。第一情形的二次因子另给 \(D_6\le v_p(a+b+c)-2\)；第二情形 D 型对所有非零方向素的下界达到四次除以对数因子。[全部循环层与单位对数](research/FERMAT_HEIGHT_OF_CYCLIC_LIFTS_AT_A_SINGLE_AUXILIARY_PRIME.md) · [六方向深度](research/FERMAT_SIX_QUADRATIC_FACTORS_AND_EQUAL_SUMS_OF_POWERS.md) · [D 型的有限域估计](research/SECOND_CASE_COLORED_DIFFERENCES_AND_QUARTIC_PHASE_PRIMES.md)

在第一情形满剩余次数秩一分支，规范首层根式的**每一个代表**都必须在某颗 \(\ell\equiv\pm1\bmod 3p\) 上素取得被 \(p\) 整除而不被 \(p^2\) 整除的赋值。该素在 \(M/F\) 完全分裂，且避开 \(3qabc\) 及三对坐标的 \(2p\) 次幂差。它能否选在给定素集上，等价于同一素集是否允许循环二阶提升。两种同余各有明确的剩余判据。[根式支撑的证明与判据，第 9 节](research/FERMAT_PURE_FIELD_RELATIVE_UNITS_AND_THE_UNIQUE_RAMIFIED_LIFT_OBSTRUCTION.md)

**所有 \(p\bmod3\) 下的循环提升障碍【本稿推导】。** 在第一情形满剩余次数秩一时，从 \(M(\mu_{p^2})/M\) 的范数方程构造出一件 \(S\)-理想类，投影生成原秩一分量 \(X\)。规范 \(p\) 次射线域只有在加入一颗检测定向比 \(z\) 的非野素时才能继续循环提升；对 \(\ell\mid V,\ell\ne3,q,p\) 可用式 (9) 判断。惰性 \(p\) 的全部负单位在非线性完成上的饱和指数恰为 \(p\)。杀去底域局部单位惯性后，公共素的 Frobenius 生成整个 \(C_p\) 挠部，其余 \(h-1\) 个自由方向使它逐层分裂，\(h=(p-1)/2\)。[单位、射线群和非零理想类](research/FERMAT_PURE_FIELD_RELATIVE_UNITS_AND_THE_UNIQUE_RAMIFIED_LIFT_OBSTRUCTION.md)

权二还有一个独立的范数判据。对另外 25 个实际权同时开根后 \(z\) 仍为全局范数，加入权二以后，秩一强迫它只处处为局部范数。对角重数分支另由三条二次伪单位得到 4095 个高端 Bernoulli 必要指标。第二情形 D 型可在单素或多素上计算普通奇权的第二位，实权镜像的各有限层也已给出。[联合范数的唯一缺项](research/FERMAT_EISENSTEIN_UNIT_AT_THREE_AND_THE_HEIGHT_OF_THE_NORMALIZED_RAY_CHARACTER.md) · [倒数二次比值](research/FERMAT_THREE_RECIPROCAL_QUADRATIC_WINDOWS.md) · [D 型范数修正](research/SECOND_CASE_SATURATED_NORM_LIFT_AND_THE_FINITE_MIRROR_LINE.md)

**惰性 \(p\) 的单位格与共轭素【本稿推导】。** 满剩余次数秩一迫使 \(F(\sqrt[p]V)\) 中全局双范数一单位在非线性 \(p\) 进完成的 \(\varepsilon\omega^{-1}\) 投影闭像恰为 \(p\Lambda\)。来自射线类域的上界与来自一颗普通主化理想的单位给出相等的上下界。在整个满剩余次数且 \(D^+=0\) 的分支，若 \(3\mid V\)，共轭公共素在定向中央扩张中完全分裂等价于 \(D_2(x)=0\)。[精确指数及式 (9)](research/FERMAT_STEINBERG_DILOGARITHM_AND_THE_ENDPOINT_AT_THREE.md) · [导子、普通主化与互反符号](research/FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

**端点的显式公式与三个不分歧扩张【本稿推导】。** 设 \(p\) 处于第一情形满剩余次数、实相对类数素于 \(p\) 的分支。置 \(t=a/b\bmod p,\ w=(t-\rho)/(t-\rho^2),\ e=v_q(V)\bmod p\)，则 \(e(l(V,z)-l(3,z))=2D_2(w^3)/(9(1-w^{3p}))\)。野素一侧的 \(l(3,z)\) 可由 \(F(\sqrt[p]3)\) 中定向线性素的射线 Artin 值检验。对 \(p\equiv2\bmod3\)，对比原坐标与其 \(p\) 次幂构造的中央扩张，使野读数相消，得到每个 \(E(\sqrt[p]{V/(3b)})\) 上的初等阿贝尔 \(p^2\) 次不分歧扩张。若存在 \(\sum r_j=1\) 使 \(3\prod j^{r_j}\) 为有理 \(p\) 次幂，则同一构造在原下降域导出秩一矛盾。[定理及两项排除条件](research/FERMAT_STEINBERG_DILOGARITHM_AND_THE_ENDPOINT_AT_THREE.md) · [三次互反与导子](research/FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

在全部非零相位重数都是 \(p\) 倍时，两段有限 Fourier 反演另给三条边上的加号同余 \((a+\rho b)^p\equiv a^p+\rho^p b^p\bmod p^2\)。第二情形单低重数 A 型已把普通二阶读数压到一颗素的圆分单位剩余，两个退化条件同时出现的指数集在全体素数中密度为零。[第一情形的加号同余](research/FERMAT_SIXTH_ROOT_FILTER_AND_THE_OPPOSITE_EISENSTEIN_SUMS.md) · [第二情形的单素公式](research/SECOND_CASE_DOUBLE_DEGENERATION_AND_CYCLIC_LIFT_AT_ONE_PRIME.md)

**从较小的艾森斯坦费马点返回原整数【本稿推导】。** 设三条轴均可开 \(p\) 次根且 \(p\nmid h(\mathbf Q(\rho,\zeta_p)^+)/h(\mathbf Q(\zeta_p)^+)\)。三个后继费马因子经两次共轭投影后都是全局 \(p\) 次幂，原因是对偶的实相对类群分量为零。在原坐标和的素上用三边消去二次插值的系数，得到超过 \(p^{3/4}/16\) 颗实际素 \(\ell\equiv1\bmod3p^2\)，并有整行混合导子单位分裂；其余因子的乘积小于 \(H^{19/p^{1/3}}\)。每颗这样的素在艾森斯坦域中的定向比，均为同一座秩至少为 \((p-1)/2-(p-1)/\log_2(p+1)\) 的相对单位根式域的全局元素范数。[三边全局幂、完整重数与非循环范数](research/FERMAT_EISENSTEIN_SUCCESSOR_AND_SPLITTING_AT_THE_COORDINATE_SUM.md)

**权二循环升阶与可直接反证的端点读数【本稿推导】。** 在已有的满剩余次数秩一记号下，令 \(\nu=v_p(T_2)\ge2\)。则 \(Y_2\simeq\mathbf Z/p^{\nu+1}\)，旧的阶 \(p\) 子群在延拓后非零，且 \((\sigma-1)A=p^\nu Y_2\)。因此前稿构造的 Heisenberg 提升若能在下降域上处处不分歧且在野素分裂，即排除秩一。消去其非野除子后，所有野素留下一个规范的 \(\lambda_0\)，秩一迫使它与真实坐标权二根式的半局部 Hilbert 符号非平凡。另有适用于一般指数的小阶字符定理：阶三、四、六的一对共轭权均被实际三边检测到时，原 \(V\) 必有一颗非零相位素的重数素于 \(p\)。[模糊类、单位范数及坐标权二判据](research/FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [共轭字符对与重数](research/FERMAT_THIRD_CHARACTER_BUDGET_AND_PHASE_MULTIPLICITY_DEPTH.md)

**第二情形的公因子检验【本稿推导】。** 在深度三单素 A 型，公因子 \(g\) 是 \(p\) 次幂就强制指定 \(q\) 的二阶不分歧 Artin 读数为零，对退化欧拉因子同样适用。D 型当 \(\omega^{1+d}\) 的普通实类群分量阶为 \(p\) 时，可在精确 \(p\) 倍重数的素上计算一个明确圆分单位的 \(p^2\) 次剩余，代入二阶等式。[两型的逐素公式与惯性层数](research/SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md)

**第一情形，从原重数取根后的读数【本稿推导】。** 若六个互素二次因子全为 \(M=p^d\) 次幂，\(p\ge10^9\) 且 \(p\nmid g\)，则每个原坐标含超过 \(M^{2/3}/8\) 颗不同的 \(1\bmod 3p^{\max(2,d)}\) 素。两个有理比和一个艾森斯坦范数一的比在这些素上给出满秩三的相位。对第一情形剩余指数，若整份 \(V\) 的非零相位重数均被 \(p\) 整除，原坐标素上的 26 个指定圆分单位同时是 \(p\) 次幂剩余。若唯一有效公共素有满剩余次数且处于秩一端点，这些单位定义一个固定的 \(p^{26}\) 次扩张；该首层不分歧，且与三个坐标根式的完整扩张逐层线性无交。直接在下降域取三个元素 \(\sqrt[p]V-z_i^2\)，可算出其野处分歧的充要条件及重合平方支在每颗坐标素上检出的普通不分歧扩张的秩下界。重合平方时，一颗坐标素的首个非零偶矩还强迫原实圆分域类群中的指定偶字符非零（六根式稿第 10 节）。满剩余次数秩一还须有全部 26 个三等分和 \(T_2,T_4,\ldots,T_{52}\) 被 \(p^2\) 整除。[六根式及其同素读数](research/FERMAT_SIX_ROOTS_AND_FROBENIUS_AT_THE_ORIGINAL_COORDINATES.md) · [根理想与平方整除](research/FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

**检查原整数的有效重数【本稿推导】。** 在 \(p\nmid g\) 的第一情形，取最大的 \(N(N+1)\le p-3\) 的正整数 \(N\)。至少一颗非零相位素 \(\ell\mid V\) 满足 \(v_p(v_\ell(V))\le\lfloor(p-1)/N\rfloor\)。二次子域上的特征可逐个指数直接检验其中是否必有重数与 \(p\) 互素者。[重数定理及二次、三次检验](research/FERMAT_NONZERO_PHASE_MULTIPLICITIES_AND_QUADRATIC_CHARACTER_TEST.md)

**第二情形，深度三的单素分支【本稿推导】。** 在研究稿列出的 A、D 型，设唯一低重数轴素为 \(q\)，奇权为 \(-d\)。若三条原边在权 \(1+d\) 中有一条给出非零幂类，\(q\) 在该奇权唯一的普通循环 \(p^2\) 类域完全分裂。若其二阶 Artin 非零，在同一轴的具体因子 \(N_{F/\mathbf Q}D_1\) 中必有一颗不同的素，重数的 \(p\) 赋值恰为一，且它在该字符的第一层不分裂。[主理想的二阶 Artin 等式及原边判据](research/SECOND_CASE_SINGLE_PRIME_FROBENIUS_IN_THE_UNRAMIFIED_GENUS_FIELD.md)

**对原整数 \(V\) 的统一计数【本稿推导】。** 野素处的矩阵同时控制一整条相位线的完整重数。结合原坐标的高度，第一情形的非零方向数至少为 \(\lceil4p/9\rceil\)，第二情形至少为 \(\lceil2p/5\rceil\)，例外坐标深度至少三时为 \(\lceil6p/13\rceil\)。每条线给出一颗新的 \(\ell\mid V,\ \ell\equiv1\bmod3p\)。若在秩一终点，这批第一情形见证素都有 \(\ell^p\mid V\)。[原坐标因子的线性方向数，§3](research/FERMAT_LINEAR_MANY_PHASES_FROM_THE_WILD_VANDERMONDE_MATRIX.md)

**下降终点的坐标和与满剩余次数【本稿推导】。** 从三条 \(p^e\) 次幂轴开根后可构造一个九阶接触的艾森斯坦整系数三次式。在每个 \(p\) 上素其赋值恰为 \(9(v_p(a+b+c)-e)\)（取原三根）。此式控制唯一公共有效素在坐标和中的完整重数；根之间的整二项式进一步强迫 \(a+b+c\) 含有超过 \(\sqrt{p^e}/3\) 颗不同的素因子，它们均为 \(1\bmod 3p^e\) 且与 \(abc\) 互素（\(p\ge257,\ p\nmid g\)）。满剩余次数的秩一分支还须满足十一个指定圆分单位的范数指标全为 \(p\)；其中任一单位能作相应的 \(S\) 单位范数，就产生第二个相对类。[三次式与逐层计数](research/FERMAT_OSCULATING_CUBIC_AT_THE_COMMON_EISENSTEIN_PRIME.md) · [满剩余次数的相对类判据](research/FERMAT_FIRST_CASE_FULL_RESIDUE_DEGREE_AND_THE_SECOND_RELATIVE_CLASS.md)

把零相位点的切触方程在 \(p\) 处约化，得到 Vandermonde 矩阵。实际反例坐标的评价行由两次平移可证与前列矩独立，由此在 \(p\ge10^9\) 时无须预设高度即有 \(g<H^{7/100}\)。两上素均本原的真实坐标和素所给四个共轭相位张满 \((\mathbf Z/p^e)^4\)，任删 \(\lfloor\sqrt{p^e}/4\rfloor\) 颗仍张满。[野素矩阵与四个坐标比，§§8–9](research/FERMAT_OSCULATING_CUBIC_AT_THE_COMMON_EISENSTEIN_PRIME.md)

**第二情形单例外素【本稿推导】。** 在例外坐标深度为三、三轴仅一颗素 \(q_*\) 的重数素于 \(p\)、且 \(q_*\) 位于两幂轴的齐次圆分因子 \(D_1\) 时，写 \(A,C\) 为两根范数。全局互反迫使 \(A-C,\Phi_p(A,C),S/g,g\) 均为 \(q_*\) 的非零 \(p\) 次剩余；若 \(\operatorname{Cl}(\mathbf Q(\zeta_p))[p]\ne0\)，则 \(\mathbf Q(\zeta_{3p},\sqrt[p]{q_*})\) 有无限的不分歧 \(p\) 塔，且所有野素完全分裂。秩六 A、D 型满足所需谱条件。[唯一标记素的范数差与类域塔](research/SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

**下降终点的进一步限制。** 第一情形若在该点得到的整个相对分裂类群仅有 \(p\) 秩一，唯一有效的三外素 \(q\) 必须是三轴公共素，且 \(p^4q^{v_q(V)}\mid a+b+c\)、\(\operatorname{lcm}(2,\operatorname{ord}_p(q))>8192\)。第二情形按 \(p\equiv1,2\bmod3\) 已能精确计算每一层坐标根式的野素分解群；当 \(3\nmid abc,\ 3^{p-1}\not\equiv1\bmod p^2\) 时，三外重数至少有一个素于 \(p\)。[第一情形，§7](research/FERMAT_FIRST_CASE_EISENSTEIN_ANGLES_AND_RELATIVE_CLASS_QUOTIENTS.md) · [第二情形，§4](research/SECOND_CASE_COORDINATE_MULTIPLICITIES_AND_RADICAL_CLASS_TOWERS.md)

**第一情形的下降与第二情形的分裂类。** 写 \(V=3^uW\)，\(u=0,1\)。第一情形中，\(W=w^p\) 给出高度严格较小的同支费马点，新点的三外部分恰为 \(w\)。因此在每一非空分支可选择指定相对类群商非零的点。原坐标的三条三次扭曲在循环下只给同一组六个角值条件。第二情形中，若 \(p^{e}\) 是所有三外重数的最大共同 \(p\) 幂，\(h=v_p(c)\)，则每剥去 \(p\) 层共同幂可把 \(h\) 降一并回到普通费马方程。取 \(w=W^{1/p^e}\)，在 \(\mathbf Q(\zeta_{3p^n})^+(w^{1/p^n})\) 的相对分裂类群中构造出循环商 \(\mathbf Z/p^n\)，范围为 \(1\le n\le ph-e-1\)。[第一情形下降](research/FERMAT_EISENSTEIN_ROOT_DESCENT_PRESERVING_BOTH_FIRST_CASE_BRANCHES.md) · [角值与相对类群](research/FERMAT_FIRST_CASE_EISENSTEIN_ANGLES_AND_RELATIVE_CLASS_QUOTIENTS.md) · [第二情形的重数下降与高阶类](research/SECOND_CASE_COORDINATE_MULTIPLICITIES_AND_RADICAL_CLASS_TOWERS.md)

第二情形的反圆分层已写成显式相容的 Kummer 根式。原有向素的算术 Frobenius 可以从原边有限域进位或半局部对数分别计算，包括圆分剩余次数被 \(p\) 整除的情形。三条轴的两个商恰生成 \(p^{h-1}\mathbf Z_p^2\)。[全层互反与局部可实现性](research/FERMAT_ALL_ANTICYCLOTOMIC_LAYERS_AND_ORIGINAL_EDGE_CARRIES.md) · [轴的二维格与逐素深度](research/SECOND_CASE_EISENSTEIN_AXES_AND_PRIMITIVE_QUOTIENT_RAY_DEPTHS.md)

**由反例坐标推出的必要条件【本稿推导】。** 若有第一情形反例，每条原边 \((a,b)\) 对本原三次单位根 \(\rho\) 均满足 \((b-\rho a)^p\equiv b^p-\rho^pa^p\bmod p^2\mathbf Z[\rho]\)。在两种情形，\(p>2^{31}\) 时，共同坐标因子 \(D\) 的每颗素因子都有至少 11989 个不同权的圆分单位检验。在第二情形三循环秩六零杯积的 A、D 两型，甚至整份坐标因子 \(V\) 在 \(E=\mathbf Q(\zeta_{3p})\) 中的每颗上素，都必须在超过 \(3p/4+p/(200\log p)\) 个独立根式方向同时分裂。两型的整份有向因子 \(V\) 却在反圆分塔的第 \(p\,v_p(c)\) 层首次给出非零读数，\(c\) 是被 \(p\) 整除的坐标。[三个反射、相对类数界与分裂次数](research/FERMAT_SIX_REFLECTED_CENTRES_AND_THE_FULL_EISENSTEIN_UNIT_RANGE.md) · [带重数互反与原坐标的三次扭曲](research/FERMAT_ANTICYCLOTOMIC_ENDPOINT_AND_SMALL_COORDINATE_FACTORS.md)

在 A、D 两型，令 \(F=\mathbf Q(\rho)\)、\(p\mid c\)。还能从同一批分裂条件得到全局元素范数方程。每个标记素的商 \(\pi_q/\bar\pi_q\)（\(q\mid V,\ q\ne3\)）以及整个坐标商 \((a^p-\rho^p c^p)/(a^p-\rho^{-p}c^p)\) 都是同一个 \(p^{s+1}\) 次扩张 \(N/F\) 的范数。该扩张在 \(F\) 上的最大阿贝尔子域恰是反圆分首层。因此从这个范数方程直接取阿贝尔子域，精度只到首层。[范数方程、Hasse 障碍的共轭作用与下降，第 8 节](research/FERMAT_SIX_REFLECTED_CENTRES_AND_THE_FULL_EISENSTEIN_UNIT_RANGE.md)

对于 A、D 的第三权射线，任给 \(k\) 可以在一个选定的非圆分方向上构造阶至少 \(p^k\) 的相对理想类。此方向可随 \(k\) 变化。若首层缺权且最长链短于 \(m-1\)，其中 \(m=(p-1)/3\)，则该二维合成域内有无限类群逆极限的方向只剩圆分轴。[非圆分方向的相对类与稳定分支](research/FERMAT_HIGH_RELATIVE_CLASSES_ON_NONCYCLOTOMIC_LINES.md)

对两种费马情形，若 \(p>12298\) 有本原反例，从坐标可构造 \(D>1\)，使每颗 \(q\mid D\) 的前 12288 个矩同为零。对 \(p>2^{31}\)，同一颗素因子至少须通过 5877 个不同权的实圆分单位检验。三条边给出的方程允许跨过一个或两个相邻不规则指标。[三中心消去、独立根式数与结式判据](research/FERMAT_THREE_TRANSLATED_MOMENTS_AND_SPLITTING_OF_THE_LARGE_COORDINATE_FACTOR.md)

在 \(p\equiv1\bmod3\) 的三循环秩六 A、D 谱中，普通类群与野素分裂类群的第一个整相对商都为 \(TC_n/T^2C_n\simeq(A/p^nA)(\tau)\)。首层缺权时的稳定层恰为 \(\log_p\exp A\)，每颗非线性坐标素的完整普通类在一个可算高度后消失。[整相对商、坐标素和范数](research/FERMAT_INTEGRAL_DESCENT_OF_THE_FIRST_RELATIVE_LAYER_AND_COORDINATE_PRIMES.md)

**连续区间定理。** 对所有整数指数 \(2<n<2\,147\,483\,867\)，费马方程没有正整数解。对 \(p<2^{31}\) 应用本稿基于 HHO 已发表类群数据与不规则指标的区间定理。表外第一、二、六、七颗由库默尔正则素数定理处理。第七颗的全部 \(1073741905\) 个有效偶权经分开的 \(2,43\) 阶变换与直接的 86 阶变换核实，均非零。下表列出第三、四、五、八颗的全部不规则指标，每行在同一素数 \(\ell=ep+1<p^2-p\) 上逐个满足 \(Q_k^e\ne1\bmod\ell\)。[HHO 区间](research/FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [前两颗](research/FERMAT_SECOND_PRIME_PAST_HHO_RADER_AND_SHORT_POWER_TRANSFORM.md) · [第六颗](research/FERMAT_SIXTH_PRIME_ABOVE_THE_HHO_TABLE.md) · [第七颗](research/FERMAT_SEVENTH_PRIME_ABOVE_THE_HHO_TABLE.md) · [第八颗的全表、底数二复算及单位证书](research/FERMAT_EIGHTH_PRIME_ABOVE_THE_HHO_TABLE.md)

| \(p\) | 全部不规则指标 \(k\) | \(e\) | \(Q_k^e\bmod\ell\)，按左列顺序 | 证明 |
|---:|---|---:|---|---|
| \(2147483713\) | \(1244388280\) | 42 | \(46387941557\) | [第三颗](research/FERMAT_THIRD_PRIME_ABOVE_THE_HHO_TABLE.md) |
| \(2147483743\) | \(748429672,1318631794\) | 10 | \(692441634,15262324167\) | [第四颗](research/FERMAT_FOURTH_PRIME_ABOVE_THE_HHO_TABLE.md) |
| \(2147483777\) | \(1464178260\) | 24 | \(28615468083\) | [第五颗与下一素数](research/FERMAT_FIFTH_PRIME_ABOVE_THE_HHO_TABLE.md) |
| \(2147483857\) | \(1378660866\) | 10 | \(5199366826\) | [第八颗的全表、底数二复算及单位证书](research/FERMAT_EIGHTH_PRIME_ABOVE_THE_HHO_TABLE.md) |

因此四行分别满足经典 Lehmer–Lehmer–Vandiver 判据。另就 HHO 表内的同一经典路线而言，\(p<163\,577\,856\) 有发表的单位检测作依据。其后至 \(2^{31}\) 已证最小辅助素的 \(e\le418\) 及 \(2^e\ne1\bmod\ell\)；还须确认论文的每个 \(V_{p,k}\) 使用 Hart 公开实现中的共同模数和归一，方能直接以这些读数代入该经典判据。上面调用的 HHO 区间定理只采用已发表的类群和指标结论。[表内前段](research/FERMAT_VANDIVER_BERNOULLI_DIGITS_IN_THE_BUHLER_TABLE.md) · [表内后段的计算归属条件](research/FERMAT_HHO_LEAST_AUXILIARY_PRIME_AND_HART_IMPLEMENTATION.md)

在表外不规则素数 \(p=2\,147\,483\,713\) 上，除经典小辅助素矛盾外，完整圆分塔的每个有限层还可以确定。对唯一指标 \(k=1\,244\,388\,280\)，两次独立半和计算均给 \(B_{kp}/(kp^2)\equiv1\,768\,404\,965\bmod p\)。该数非零，且其余 Iwasawa 半和不等式全部成立。结合该素数的实类数判据，有 \(\mathrm{Cl}(\mathbf Q(\zeta_{p^j}))\{p\}\simeq\mathbf Z/p^j\) 对每个 \(j\ge1\) 成立。[高位数与各层证明](research/FERMAT_THIRD_HHO_PRIME_BERNOULLI_DIGIT_AND_CLASS_TOWERS.md)

对一般素指数，第一情形的三条边在全部辅助素处必须共用一组非零特征，四次和六次 CM 子域中至多有一个方向。第二情形的秩六零杯积谱中，若 \(p\equiv1\bmod3\)，两种剩余谱都迫使第三权射线扩张的第一层有一座无限、野素完全分裂的普通非分歧 \(p\) 塔。D 型在最大实子域上还强迫存在中心特征为 \(\omega^2\) 的 Heisenberg 扩张。[三边共用的方向与算子](research/FERMAT_FIRST_CASE_CM_PERIOD_POWERS_AND_A_COMMON_RESIDUE_DIRECTION.md) · [无限分裂塔](research/FERMAT_STABILIZATION_OF_THE_THIRD_RAY_TOWER_FROM_ONE_MISSING_WEIGHT.md) · [实子域上的范数与交换子](research/FERMAT_REAL_CHARACTER_CLASS_TOWERS_AND_THE_HEISENBERG_TEST.md)

**表外每个特征阶的类数界【本稿推导】。** 对 \(p>2^{31}\)，每一精确阶 \(m>1\) 的实特征的 \(p\) 类群长度之和严格小于 \(5\varphi(m)/8\)，且在 \(p\) 趋大时有一致的 \((1/2+o(1))\varphi(m)\) 上界。二、三、四、六次实域的 \(p\) 类群为零。五、八、十、十二阶的实分量分别按阶合计，长度各至多一。第一情形若有三点轨道，每个奇权的类群长度还限制有序 Bell 数的高位整除。[任意阶的定理与证明](research/FERMAT_REAL_CLASS_NUMBER_BOUND_FOR_EVERY_EXACT_CHARACTER_ORDER.md) · [低阶子域](research/FERMAT_REAL_SUBFIELD_REGULATOR_BOUNDS_AND_LOW_ORDER_SPECTRA.md) · [十二次域的四维格](research/FERMAT_TWELFTH_ORDER_REAL_CLASSES_AND_THE_CYCLOTOMIC_UNIT_LATTICE.md) · [三点第一情形](research/FERMAT_FIRST_CASE_BELL_DIGITS_BY_CHARACTER_ORDER.md)

**多个费马商共用的类群【本稿推导】。** 设 \(p\ge37\) 有第二情形反例，\(e=p-1\)。在含有各普通商 \(p\) 挠点的实圆分单位根式合成域 \(L_e/K\) 中，野素分裂类秩至少为 \(b\sum_{j=0}^{D-1}(p-12-15j)_+\)，其中 \(D\) 为普通参数的六元轨道数，\(b=2\)，底域秩六或 \(p\nmid\operatorname{num}(B_{p-3})\) 时 \(b=3\)。故下界主项为 \(bp^2/30\)，底域实类秩有界时由插值提高到 \(bp^2/12\)。此外，\(p\equiv1\bmod3\) 的秩六 A、D 型还要求候选权 \(d=6k+1\) 所定的次数 \(p^k\) 子域在第 \(k\) 层出现新的范数核理想类。[多商分离与驯固定域](research/FERMAT_SEPARATING_ORDINARY_QUOTIENTS_IN_THE_COMMON_TORSION_FIELD.md) · [三循环挠点塔的相对范数核](research/FERMAT_TRUE_CYCLIC_TORSION_TOWER_AND_THE_RELATIVE_CLASS_AT_THE_WRAP.md)

**第一情形与辅助素。** \(p>9\cdot10^{117}\) 时，两个可能的轨道都要求 \(3,5,\ldots,93\) 的 46 个奇权类数分量各被 \(p^2\) 整除。三点轨道在第 85 权若例外，则同一素数有 499,998 个指定的其他二次整除。第二情形三个侧根能在局部强迫的所有辅助素现有有限上界，并对 \(p=5,7,11\) 完成整表。[第 85 权的合数证书](research/FERMAT_FIRST_CASE_WEIGHT_85_COFACTOR_AND_THE_TWO_LOCAL_COLUMNS.md) · [三个侧根的局部点数](research/FERMAT_ALL_AUXILIARY_PRIMES_FORCED_BY_THE_THREE_SIDE_ROOTS.md)

**三条深有理点在同一数域中的必要条件【本稿推导】。** 若 \(p\ge37\) 有第二情形反例，对每个普通非超椭圆商 \(J\)，令 \(F_n=\mathbf Q(J[p^n])\)。则 \(F_1\) 的野素分裂类秩至少 \(2(p-12)\)；若 \(p\nmid\operatorname{num}(B_{p-3})\)，或底层普通类秩为六，则至少 \(3(p-12)\)。在任意底层秩，\(F_5\) 的同一个分裂类群都至少有 \(3(p-11)\) 个阶达 \(p^4\) 的循环因子和另外三十个阶达 \(p^3\) 的因子。其证明对三个点联合使用圆分迹、同源的局部单射和复乘表示。[第一、五层挠域的证明](research/FERMAT_THREE_SIMULTANEOUS_CLASS_GROUP_QUOTIENTS_AT_LEVEL_FIVE.md) · [三循环小商的精确整格与相对类群](research/FERMAT_CYCLIC_TRACE_SATURATION_AND_HIGH_EXPONENT_SPLIT_CLASS_QUOTIENTS.md)

**低阶特殊值与第一情形。** 对 \(p\equiv3\bmod4\)，奇权 \((p-1)/2-2\) 的类秩至多二。另对 212 个 \(p>2^{31}\) 的不规则指数，已定出其一个一维圆分杯积分量，第二情形反例将要求普通类秩至少七。第一情形在 \(p>500000\) 时必须有 \(B_{p-3},B_{p-5},\ldots,B_{p-83}\) 共 41 个连续高端指标均不规则，且 \(\operatorname{ord}_p(2)\ge1229,\ |\langle 2,3\rangle\bmod p|>100000\)。[奇二次特殊值](research/FERMAT_ODD_QUADRATIC_THIRD_BERNOULLI_AND_THE_MIDDLE_MINUS_TWO_WEIGHT.md) · [两个特殊值的差与相反权](research/FERMAT_BERNOULLI_DIFFERENCES_AND_REFLECTED_SPECIAL_VALUES.md) · [第一情形乘法阶与 41 项整除](research/FERMAT_FIRST_CASE_PRIMITIVE_ORDERS_AND_INDIVIDUAL_DIAGONAL_WEIGHTS.md)

## 目前的定理与一般指数的缺口

**秩六第二情形【本稿推导】。** 在有 \(p\) 颗野素的 A 型，全族域中的每颗野素理想类也属于普通类群的增广平方；它们在模增广立方后重合。用惯性归零的导出模，已有全部四型的逐商末层充要判据。另由实阿贝尔子域的 \(K_2\) 特殊值，若 \(p\equiv1\bmod4\)，所有奇杯积为零的谱必须避开 \(g-1,g+1\)，其中 \(g=(p-1)/2\)。逐谱合并权三、五的块长与九个混合项，将表外双循环域分裂类群的一般下界提高到 56。 [多野素判据与普通类群增广平方](research/FERMAT_SEVERAL_WILD_PRIMES_AND_THE_INERTIA_NORMALIZED_MODULE.md) · [实子域的扭权秩界](research/FERMAT_SHIFTED_CHARACTER_ORDERS_FROM_THE_TAME_KERNEL.md) · [双循环域 56 维界与复算](research/FERMAT_RANK_SIX_MIXED_RECTANGLES_AND_SHORT_CYCLIC_DISTANCES.md)

**第一情形与几何方向。** 原先对角轨道连续至第 73 权的因子证书，是上面 41 项结论的前段。导子七的三次单位给出了直接的 Smith 因子排除。第二情形在 \(p\equiv1\bmod3,\ p\ge19\) 时迫使三循环小商的有理点野素对数秩至少三；对 \(p\ge127\)，至少 \(p-109\) 个普通商有七个独立野素对数。七个对数并未给七个严格下降类。 [第一情形的三次单位与完整因子证书](research/FERMAT_FIRST_CASE_CUBIC_UNIT_AND_THE_DIAGONAL_EXCEPTION.md) · [三循环商和普通商的野素对数](research/FERMAT_CYCLIC_GROSS_TRACE_AND_THREE_INDEPENDENT_LOCAL_LOGARITHMS.md)

低权 \(K_{12},K_{16}\) 的整数 Hecke 证书已从矩阵复算。采用外部点式严格 Selmer 到 Hecke 谱的自守比较时，可排除 \(-6,-8\) 两个边界权；上述 56 维界与移动权排除均不使用这项比较。另一条用有限域多项式恒等式的路径在 \(p\equiv2\bmod3\) 时也给出小单位域的循环模商。 [低权 Hecke 证书与自守比较的核查](research/FERMAT_LOW_K_GROUP_CERTIFICATES_AND_THE_TWO_BOUNDARY_WEIGHTS.md) · [形式三次单位根与小根式域](research/FERMAT_FORMAL_CUBIC_SPECIALIZATION_IN_THE_SMALL_UNIT_FIELDS.md)

**各层野素判据【本稿推导】。** 在只于唯一野素全分歧的初等阿贝尔扩张 \(N/K\) 中，设 \(I\) 为相对群环的增广理想。对每个 \(m\ge1\)，\([p]\) 可从 \((\mathbf F_p[\mathrm{Gal}(N/K)]/I^m)(1)\) 全局提升，当且仅当野素类属于 \(I^m(\mathrm{Cl}(N)/p)\)。这也等价于普通类群和使野素分裂的类群有相同的第 \(m\) 个截断商。取第三权循环域与 \(m=3\)，得到首权 \(-6\) 的三重障碍的等价提升检验。在 B、C、D 型全族域，单个普通费马商的六条方向在野素均可除 \(p\)，当且仅当 \(\ell_s\otimes [\mathfrak P]=0\) 于 \(J_s[p]^*\otimes_R(\mathrm{Cl}(N)/p)\)，其中 \(\ell_s\) 是在有理尖点线取值一的平凡驯权泛函。[逐商张量判据，第 9 节](research/FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md#9-全族域的等变同态加权层数与类秩下界) [野素深度与全局提升](research/FERMAT_AUGMENTATION_DEPTH_OF_THE_WILD_PRIME_AND_STRICT_LIFTS_OF_P.md)

**共同范数与一个精确的末层判据【本稿推导】。** 若第二情形反例的底域 \(p\)-类秩为六，除至多八个下标外，所有 \(3\le i<p-1\) 的奇权圆分单位字符都湮灭完整伪单位杯积。对这些字符的共同根式域 \(N\)，设 \(g=(p-1)/2\)，则
\[
       \dim_{\mathbf F_p}\mathrm{Cl}(\mathcal O_N[1/p])/p
          \ \ge\ \frac{16\cdot3^{g-14}}{\lceil 2\sqrt g\rceil^{16}} .
\]
对次数较低的 \(L=K(\eta_3^{1/p})\)，取 \(A=\mathrm{Cl}(L)/p,\ x=\log\sigma\)，其中 \(\sigma\) 生成 \(\mathrm{Gal}(L/K)\)。其野素类 \(w\) 满足 \(w\in x^2A\)，且首权为 \(-6\) 的三重终端障碍消失当且仅当 \(w\in x^3A\)。一般表外指数的 \(L\) 分裂类群至少 26 维。六点饱和的几何输入现有第二个推导。[范数与关系空间](research/FERMAT_RANK_SIX_SIMULTANEOUS_CYCLOTOMIC_NORMS_AND_RELATIONS.md) · [完全交下界，第 4 节](research/FERMAT_COMPLETE_INTERSECTION_LOWER_BOUND_FOR_THE_MANY_UNIT_CLASS_FIELD.md) · [野素类与第三层](research/FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md) · [六点复核](research/FERMAT_SIX_POINT_SATURATION_WITHOUT_GLOBAL_ISOGENY_SURJECTIVITY.md)

**普通非分歧塔的两个判据【本稿推导】。** 第一情形反例在 \(p>500000\) 时，迫使所有 \([K:F]=s,\ 1<s\le13\) 的奇指数子域，在 \(p\) 上全分裂的最大普通非分歧 pro-\(p\) 塔均无限；三点轨道可取到 \(s\le187\)。另对任一 \(p\ge37\)，只要同一奇特征 \(\theta\) 的普通 \(p\) 类秩至少三，\(K^{\ker\theta}\) 中相同的塔必无限。这使第二情形的 A、C 型也有独立的塔有限性排除条件。[子域与加权证明](research/FERMAT_FIRST_CASE_UNRAMIFIED_TOWERS_OF_PROPER_CYCLOTOMIC_SUBFIELDS.md) · [单个三维奇权的证明](research/FERMAT_THREE_GENERATORS_IN_ONE_ODD_CHARACTER_AND_THE_SPLIT_CLASS_TOWER.md)

**秩六的两个同时范数【本稿推导】。** 假设指数 \(p>2^{31}\) 有第二情形反例，且底层圆分类群的 \(p\)-秩等于六。取 \(M=\mathbf Q(\zeta_p,\eta_3^{1/p},\eta_5^{1/p})\)，其中 \(\eta_i\) 是圆分 \(p\)-单位在 \(1-i\) 权的幂类。则 \(\dim_{\mathbf F_p}\mathrm{Cl}(\mathcal O_M[1/p])/p\ge56\)。若 \(p\equiv1\bmod3\)，底层谱 A、D 各要求至少 72、59 维。在两种指定权同余均避开时，下界分别为 76、62。这里 \(M\) 仅依赖于 \(p\)。在第三权根式域的一个较低次数子域，也得到了整类群上三个逐层不动核的范数像等式。任一必要条件失败，即可排除对应的秩六分支。[双循环域与混合余链](research/FERMAT_RANK_SIX_BICYCLIC_CLASS_GROUP_AND_MIXED_NORMS.md) · [子域及其整范数](research/FERMAT_RANK_SIX_RAY_TOWER_AND_INTEGRAL_NORMS.md)

**终端行与第一情形轨道。** 在同一秩六假设下，一个普通商的六条有理方向均在野素可除 \(p\)，当且仅当 \([p]\) 可沿该商 \(J_s[p]\to\mu_p\) 提升为在 \(p\) 外不分歧的全局类。这个等价性给终端行一个独立的类群检验。第一情形的两点轨道由 Granville–Monagan 排除。三点轨道在 \(p>10061\) 时要求 \(D_1,\ldots,D_{10000}\) 逐点全零，且 \(4999\) 个指定的连续高端 Bernoulli 指标不规则。六点轨道在 \(p>1026\) 时要求 \(511\) 个连续高端指标不规则。[终端 Frobenius 与对偶，第 4–5 节](research/FERMAT_TERMINAL_FROBENIUS_POLYNOMIAL_AT_CLASS_RANK_SIX.md) · [第一情形逐轨道证明及有限复算](research/FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md)

有限区间的最短数表证明用六方向定理处理秩至多七，余下秩八、九共五个素数。每行只需一次整数加减与比较，已在正文逐行列出。该证明保留 HHO 关于全区间的类群输入。[五行证明，第 5 节](research/FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md)

**有限区间定理【本稿推导】。** 设 \(2<n\le2^{31}\)，则 \(x^n+y^n=z^n\) 无正整数解。任意更大指数若被四或该范围内某奇素数整除，也有相同结论。证明在接受 HHO 的已发表类群计算后，第一情形调用 Eichler；第二情形用每个普通非超椭圆商的四个局部化核类，迫使非零杯积子式的根数超过其次数。全部 1,475 个高秩素数已有直接整数证书。[全区间推导及类群输入](research/FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [证书](research/hho_four_geometric_classes.csv)

**低秩定理【本稿推导】。** 设 \(h=\dim_{\mathbf F_p}\mathrm{Cl}(\mathbf Q(\zeta_p))/p\)。两种情形在 \(h\le5\) 均无解；实圆分塔的 \(X^+\) 有限或 Vandiver 成立时可放宽为 \(h\le7\)。六个原排列的饱和格在野素第一形式邻域有独立有理代表。它们的倒数第二层同源在野素可解，最后一层的有理障碍则处处不分歧，必为零。各非零分次由此嵌入普通类群对偶的不同权，迫使 \(h\ge6\)。再用内部杯积的一个或两个非零投影处理秩六、七。[完整低秩证明与高秩判据](research/FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)

在通常的当地整 \(p\) 可除核中，旧证明仍给出五个独立类。决定第五类的二阶项为
\[
       -\frac{j^2(u-v)(u-w)(v-w)}{2uvw},\qquad j\ne0,
\]
其中 \(u,v,w\) 是三个两两不同的分支权，\(j\) 是原坐标在标记素上的非中央尖点相位。模 \(p\) 系数全等的方向在一次读数中消失，正由此式检测。令 \(H=v_p(c)\ge3\)。三条对称类有当地可除 \(p^{H+2}\) 的代表；若 \(D_p(s)\ne0\) 或 \(p\nmid\operatorname{num}B_{p-3}\)，五条均可取当地可除 \(p^2\) 的代表。[二阶同源、相位与五类](research/FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [野素整格的加强](research/FERMAT_FIVE_CLASSES_DIVISIBLE_BY_P_SQUARED.md) · [实塔与杯积输入](research/FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

任意高秩的第二情形仍差一个适用所有实际权谱的非零子式或另一项矛盾。第一情形仍须排除 Eichler 阈值以外的一般谱。全区间结论所用的类群表、模符号定理和局部化核构造各自承担的步骤见有限证明。[全称问题](OPEN_PROBLEMS.md)

**首个未决秩的进一步限制【本稿推导】。** 若第二情形在 \(h=6\) 成立，六个方向占满普通类群对偶，全部权至 \(p-2\) 的余链残差作为商参数的多项式恒零。第三权圆分单位的 \(p\) 次根扩张上，全体野素分裂的模 \(p\) 类群维数至少为 21。若 \(p>2^{31},\ p\equiv1\bmod3\)，两种候选分布给 36、31 两个下界，前一种另要求三轴所有浅素相位相容。尚缺与这些必要条件冲突的算术结论。[范数及高阶类群下界](research/FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md) · [秩六分类及相位条件](research/FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

**指数四的无穷递降。** 若 \(x^4+y^4=z^2\) 有正整数解，选 \(z\) 最小者，必有 \(\gcd(x,y)=1\)。两个底数均为奇数时左侧模 \(16\) 为 \(2\)，故可令 \(y\) 偶、\(x\) 奇。原始勾股参数给 \(x^2=m^2-n^2,\ y^2=2mn,\ z=m^2+n^2\)，其中 \(m>n>0\) 互素且奇偶相异。\(m\) 若为偶数则 \(x^2\equiv-1\bmod4\)，故 \(m\) 奇。逐素比较 \(y^2=2mn\) 得 \(m=a^2,\ n=2b^2\)。于是 \(x^2+(2b^2)^2=a^4\)，且 \(\gcd(x,2b^2)=1\)。再次对这个原始勾股数组参数化，得 \(2b^2=2uv,\ a^2=u^2+v^2\)，其中 \(u,v\) 为互素正整数。由 \(b^2=uv\) 有 \(u=s^2,\ v=t^2\)，故 \(s^4+t^4=a^2\)。但 \(0<a<z=m^2+n^2\)，违反最小性。因此指数四的费马方程亦无非零正整数解。

## 较早阶段的定理与推导

下列各段的“尚余”及范围是相应旧判据的结果。

**秩三的实子域判据【本稿推导】。** 写 \(G_n=\mathrm{Cl}(\mathbf Q(\zeta_{p^{n+1}})^+)\{p\}\)。若底层普通类秩为三，且任意两相邻层中有一对满足 \(|G_{n+1}|=|G_n|\)，则指数 \(p\) 的费马方程无本原非零解。此结论也覆盖实类群非零但随后稳定的指数。在尚未排除的秩三谱中，实部的阶从第一层起每层至少要增长 \(p\) 倍。此步将两个单权以及一个二重权的算术情形分别归到下述二阶子式。[推论与分类](research/FERMAT_INTERIOR_CUP_ROWS_AND_RANK_THREE_CONTRADICTION.md) · [反向模符号映射与实塔的精确条件](research/FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

**连续指数推论【本稿推导】。** 对每个整数 \(2<n<163\,756\,669\)，费马方程没有本原非零解。在下述奇素指数并集中，最小的缺项是 \(163\,756\,669\)，其普通类秩为四。因此严格小于它的每个奇素指数都已覆盖。一般 \(n\) 若有奇素因子 \(p\)，对底数取 \(n/p\) 次幂即归到 \(p\)；其余 \(n>2\) 均被四整除，归到指数四的经典下降。[全表去重及首个缺项](research/FERMAT_HIGH_RANK_INTERIOR_CUP_MINORS_AND_HHO_COVERAGE.md)

**有限范围。** 在 Hart–Harvey–Ong 验证的 \(p<2^{31}\) 范围内，以下秩三定理、较高秩的内部杯积子式、子域判据与旧有连续证明取并集，对 **105,094,097／105,097,564** 个奇素指数排除了两种情形。第一情形覆盖全表。仍有 **3,467** 个指数的第二情形未由这组判据解决。新加入的算术判据包括至多四列的线性独立性与五列的必要同余；各个判断均以同一指数的完整类群权为输入。[高秩证明、数表与重数条件](research/FERMAT_HIGH_RANK_INTERIOR_CUP_MINORS_AND_HHO_COVERAGE.md) · [周期多项式及五列必要同余](research/FERMAT_MOMENTS_OF_CUP_ROWS_AND_HIGHER_MINORS.md) · [HHO 原文](https://arxiv.org/abs/1605.02398)

**普通类秩三时的反证【本稿推导】。** 设 \(A=\mathrm{Cl}(\mathbf Q(\zeta_p))/p\)，\(\dim A=3\)。若第一层圆分 \(p\) 单位的杯积在两个不同奇权各有非零投影，或在同一奇权的像至少二维，则两种情形均矛盾。这覆盖每一个满足 Vandiver 的秩三指数。对第二情形，设 \(r=p-d\)。真正非零的杯积列必有一对互异、互补的内下标 \(3\le i,r-i\le r-3\)。改用行标 \(w=d+i\)，该列的内部支撑关于 \((p+d)/2\) 对称。两权首行不同时取两首行；相同时取共同首行与较大权的末行。所得二阶子式三角且对角非零，而普通费马商提供的两个局部核类迫使同一次数范围内的二阶子式为零。第一情形由 Eichler 排除。内部非消失引理调用 Fukaya–Kato 以及低权一级模形式的惯性定理。本证明没有使用费马大定理的既有全称结论。[完整矛盾、同权情形与剩余类群谱](research/FERMAT_INTERIOR_CUP_ROWS_AND_RANK_THREE_CONTRADICTION.md) · [非零内下标与外部依赖](research/FERMAT_HOMOGENEOUS_MANIN_SYMBOLS_AND_THE_RANK_THREE_SHIFT.md)

**普通类群秩至多二时的费马大定理【本稿推导，调用已发表的杯积生成定理】。** 对 \(p\ge37\)，令 \(K=\mathbf Q(\zeta_p)\)，\(A=\mathrm{Cl}(K)/p\)。若 \(\dim A\le2\)，则 \(a^p+b^p+c^p=0\) 无本原非零整数解。第一情形由 Eichler 的相对类群秩界排除。第二情形此前已从两个坐标素得到 \(\dim A\ge2\)。以下对恰等于二的剩余情形导出矛盾。[Eichler 的秩界及两条核类](research/FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

1. 令 \(p\mid c,\ H=v_p(c)\ge3\)，考察 \(J_s=\mathrm{Jac}(y^p=t(1-t)^s)\)。每侧非线性余因子中标记一颗实际素 \(\mathfrak q\)。在非特殊参数上，若两条原有理点中的一个本原组合在整体可除 \(p^{H-1}\)，则其非零尖点约化给 \(v_\pi(\rho_s(\mathfrak q)-1)\ge (H-1)(p-1)+k+1\)。同一素的主理想公式却给上界 \((H-1)(p-1)+k\)。这里 \(k\) 取 \(3,5,7\) 中一个使 \(B_{p-k}\) 的分子不被 \(p\) 整除的指标；总秩二保证存在这样的指标。达到七层只需在 \(K\) 内减去有理尖点、除到第四层，再在标记素的分解群上同时消去三个真正的加法特征。故两个本原类均可用当地可除 \(p^2\) 的有理点代表。[标记素与精确上界](research/FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md) · [第七层与有理饱和](research/FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md)
2. 全局到当地的核按算术权嵌入 \(A^\vee\)，秩二时上述两类占满。把普通参数的 Jacobi 和 Tate 系数对 \(s\) 作多项式插值，在 \(s=0\) 取一阶项，得第一层圆分 \(p\) 单位 \(1-\zeta_p^u\) 之间的杯积全部为零。两个可能缺失的三循环参数仍使整圈以前的根数多于次数。[归一余循环与插值，式 (2)–(6)](research/FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)
3. 令 \(r_d=\dim A^{(\omega^d)}\)。至少有一个奇权满足 \(r_d=1,\ r_{d+1}=0\)。反射定理及二次子域类数小于 \(p\) 处理实部非零的可能性。令 \(\chi=\omega^d,\vartheta=\omega^{d+1}\)。圆分塔唯一野素全分歧给 \(X_\Gamma=\mathrm{Cl}(K)\{p\}\)，故 \(X_\chi\) 循环、\(X_\vartheta=0\)。Wake–Wang-Erickson 的推论 5.1.2 在这两个条件下给整系数模符号映射满射。Fukaya–Kato 的第一层相容公式遂用上述单位的杯积生成非零分量 \(A^{(\omega^d)}(1)\)。这与第二步矛盾。[完整的底层控制、特征核对及矛盾](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) · [Wake–Wang-Erickson](https://arxiv.org/pdf/1510.01661#page=11) · [Fukaya–Kato，§0.12](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=4)

**指数三子域【本稿推导】。** 对 \(p\equiv1\bmod3\)，令 \(F\) 为 \([K:F]=3\) 的子域。若 \(\dim\mathrm{Cl}(F)/p\le1\)，亦排除两种情形。第二情形在三循环商上只保留权为三的倍数的障碍。若 \(B_{p-3},B_{p-9}\) 中至少一个分子是 \(p\) 单位，则两侧的标记素使 \((\mathrm{Cl}(F)/p)/C_{3,F}\) 至少二维；若均被 \(p\) 整除，则 Herbrand–Ribet 直接给子域两个不同的非零普通权。第一情形由经典的这两项不规则性得到相同的普通秩界。[两侧的标记与第九层证明](research/FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md)

两条类秩定理合计覆盖 HHO 区间的 **104,132,972** 个互异奇素指数。再计入此前的连续证明并逐素去重，两种情形共覆盖 **104,216,676** 个指数，第一情形单独覆盖区间内全部 **105,097,564** 个。另对 \(p<25000\) 的 35 个秩三和 2 个秩四素数，113 个类群分量均有实际非零的三次杯积；该小表包含在前述连续区间内。一般高秩指数仍缺统一矛盾。[去重与数据](research/FERMAT_HHO_CLASS_GROUP_WEIGHTS_MODULO_THREE.md) · [高秩的数学判据及核验](research/FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md) · [剩余问题](OPEN_PROBLEMS.md)

**整个商族给出的底域反证【本稿推导】。** 设 \(A=\mathrm{Cl}(\mathbf Q(\zeta_p))/p\)。若 \(\dim A=2\)，第二情形的反例必使
\[
                     [p]\cup[1-\zeta_p]=0
           \quad\text{于 }H^2_S(\mathbf Q(\zeta_p),\mu_p^{\otimes2}),
\]
其中 \(S\) 的有限部分恰为唯一的 \(p\) 上素。这个元素在任何一个权非零，便与第二情形冲突；Eichler 定理已排除该秩的第一情形。推导用两个分别整除单位坐标的素数，在 \(y^p=t(1-t)^s\) 的几乎所有商上构造两个独立核类，再把 Jacobi 和的 Tate 系数作为 \(s\) 的多项式插值。取边界参数 \(s=0\) 的形式导数，全部高阶交叉项消失，最后一个可用次数恰读出与整数 \(p\) 的杯积。一般类秩 \(h\) 也有同一族给出的 \(h-1\) 阶及 \(h\) 阶子式判据。较大秩二实例 \(8089,43867,58741\) 已通过实际非零检验。[商族插值证明](research/FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md) · [一般类秩的子式](research/FERMAT_CUP_MINORS_FOR_ARBITRARY_BASE_CLASS_RANK.md) · [一般商的两个核类](research/FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md) · [Hecke 有限证书](research/FERMAT_WEIGHT_THREE_CUP_SATURATION_THROUGH_2003.md)

另有直接关联原整数的三维判据。若 \(V=c^{2p}-(ab)^p\) 有形为 \(q=mp-1,\ m\le(p-1)/2\) 的素因子，则主商的有理点局部化核至少三维。第一情形普通六点轨道在 \(p>1026\) 时，已迫使连续 1024 个有限对数在全部六点消失，以及 511 个指定高端 Bernoulli 指标不规则。[原整数的第三个核类](research/FERMAT_THIRD_LOCALIZATION_CLASS_AT_CUBIC_COORDINATE_PRIMES.md) · [第一情形连续指标及结式](research/FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md)

**底域类秩给出的反证【本稿推导】。** 设 \(p\ge37,\ K=\mathbf Q(\zeta_p),\ A=\mathrm{Cl}(K)/p\)，\(W\) 为费马商 \(t(1-t)=w^p\) 的 Jacobian 上从有理点模 \(p\) 到 \(\mathbf Q_p\) 点模 \(p\) 的局部化核。第一情形迫使 \(A^{(3)},A^{(5)}\) 均非零。第二情形迫使
\[
        2\le \dim_{\mathbf F_p} W\le \dim_{\mathbf F_p}(A/C_3),
        \qquad C_3=\chi_3\cup H^1_S(K,\mu_p),
\]
其中 \(S\) 的有限部分恰为唯一的 \(p\) 上素。故 \(A\) 的维数至多一时，两种情形均与普通类群矛盾。第二情形的下界来自整除不同坐标的两颗素，在两个有理除子上的读数行列式为 \(-27a\ne0\bmod p\)。上界来自一个整 \(p\) 幂内的 \(p-1\) 步圆分除法及同一 Kummer 类的紧支撑提升。底域类秩恰为二时，第二情形反例要求权三、五、七的杯积映射全为零；Eichler 定理已排除这个秩的第一情形。对 \(37\le p\le2003\) 的全部 293 颗素数以及 \(3617\)，核为零，并有每个 \(n\ge1\) 的整 \(p^n\) 饱和。更小的奇素数均在既有正则素数定理范围内。一般 \(A\) 具有多个方向时，需继续控制其可承担两个反例类的商。[证明及外部输入](research/FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md) · [完整区间的整幂饱和与逐项数据](research/FERMAT_WEIGHT_THREE_CUP_SATURATION_THROUGH_2003.md) · [侧素和初等因子](research/FERMAT_TWO_INDEPENDENT_SIDE_ROWS_AND_LOCALIZATION_KERNEL.md) · [底域杯积与范数](research/FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

第一情形普通分支的局部矩阵中，前两行已可逐项与进位、Wieferich 条件及经典 \(B_2\)-Mirimanoff 条件对照。通过前五行的每个无序轨道给一个固定多项式的三个恰六重根。第八层行列式在整个轨道空间是非零多项式，在剩余参数上的取值仍待确定。[轨道多项式及八层复核](research/FERMAT_FIRST_CASE_ORBIT_POLYNOMIAL_AND_MULTIPLE_LOGARITHMS_OF_THE_WILD_ROWS.md)

**同一有理除子的两处不相容要求【本稿推导】。** 在第二情形 \(p\ge37,\ H=v_p(c)\ge3\)，商 Jacobian 上的 \(Y=a(X_a-X_b)+6cX_a\) 具有精确野素整幂深度 \(2H\)。两颗实际侧素各自排除其整体深度达到 \(H-1\)。对已验证有理群饱和的 \(16843\)，得该指数第二情形的反证。对任意反例，取 \(F_5=\mathbf Q(\zeta_p,J[p^5])\)，其在全部 \(p\) 上素分裂的普通类群商必须再满射到 \((\mathbf Z/p^4)^{p-5}\)。第一情形对角分支的三个自由方向具有初等因子 \(1,p^{h-1},p^h\)；同一侧素方法迫使 \(D_c\) 的整体深度至多为 \(h-2\)。普通第一情形第六至八层行列式非零将强迫 \(\operatorname{Cl}(K)[p]\) 的权 \(-6\) 分量非零。[两颗见证素及有限指数的矛盾](research/FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md) · [第二情形精确局部格](research/FERMAT_EXACT_WILD_DEPTHS_AT_THE_THREE_CUSPS.md) · [固定域类群判据](research/FERMAT_SPLIT_CLASS_GROUP_OF_THE_FIFTH_TORSION_FIELD.md) · [第一情形对角分支](research/FERMAT_FIRST_CASE_DIAGONAL_LOCAL_LATTICE_AND_SIDE_PRIMES.md) · [普通分支的矩阵](research/FERMAT_FIRST_CASE_WILD_MOMENT_MATRIX_AND_WEIGHTED_SELMER_BOUNDS.md)

**两个可与整体下降比较的局部界【本稿推导】。** 在第一情形三个坐标模 \(p\) 两两不同的分支，取 \(E=\mathbf Q_p(\sqrt{\zeta_p-1})\)、\(g=(p-1)/2\)。在 \(J(E)/\lambda^gJ(E)\) 中三个商点和一个有理尖点的类线性无关。若 \(a\equiv b\bmod p\)，令 \(h=v_p(a-b)\)，则第三个商点的类 \(D_c\) 在 \(\mathbf Q_p\) 上可除 \(p^h\)，到良约化域 \(E\) 仍不可除 \(p^{h+1}\)。第二情形取 \(p\mid c\)、\(H=v_p(c)\ge3\)，两个有限尖点校正之差 \(X_a-X_b\in p^{2H-1}J(\mathbf Q_p)\)。若对该 Jacobian 成立整幂的野素到整体饱和，这个深度可全部转到 \(\mathbf Q\)。在 \(16843\) 已核实此输入，得到 1891 颗原坐标素及 (10) 的乘积下界。两条一般分支均尚待导出全局矛盾。[第一情形的半阶上界](research/FERMAT_FIRST_CASE_CUSP_TRANSLATES_AT_NEGATIVE_PRIMES.md) · [第二情形的双倍深度与应用](research/FERMAT_INDIVIDUAL_QUOTIENT_DIVISION_AND_FORCED_NEGATIVE_RESIDUE_PRIMES.md)

**第二情形的整体范数命题。** 假定 \(p\ge37,\ H=v_p(c)\ge3,\ V=c^{2p}-(ab)^p\notin\mathbf Q^{\times p}\)。三边、三顶点的加权圆分乘积给出 \(F\subset F'\)。两者在 \(\mathbf Q\) 上均满足 Hasse 范数原理。每个 \((a/b)^r(b/c)^s\) 均为 \(F\) 的整体范数，在 \(F'\) 中则还须在每个检测出权负二圆分单位的温和坐标素有 \(p\) 倍赋值。证明依次用三个低奇权的 Herbrand 消去、完整当地幂类等式、Tate 范数障碍的外平方以及素于 \(p\) 的下降。弱逼近使这些坐标比的原像可同时在 V 的上方为单位；相应的新域与原高纯根域仅有共同的第一层。原三因子第三障碍本身也是这两座域在圆分底域基变换后的整体范数；其幂类能否由原方程强迫为零仍是另一条待证命题。[完整证明，式 (1)–(9) 及第 10 节](research/FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

**第三层障碍的显式值【本稿推导】。** 取 \(A=a/c,B=b/c\)，\(C_p=\prod_{j=1}^{p-1}(1-\zeta^j)^{j^2}\)，\(H_p(s)=\prod_{j=1}^{p-1}(s^2+s\zeta^j+\zeta^{2j})^{j^2}\)。在 \(K^\times/K^{\times p}\) 中，三因子第三层障碍的纯负二权提升为
\[
 G=\tfrac53[C_p]-[H_p(A)H_p(B)H_p(A/B)] .
\]
同一公式适用于费马曲线的函数域。\(37\le p<10^{11}\) 的全部素数在第二情形 \(H\ge3,\ V\) 非幂时都满足 \(G\ne0\)。证明对两个例外指数直接用了坐标素处的读值；指数检索范围引自 Booker 等定理 1.1。第一情形的普通坐标处另有有限三对数公式。一般反证尚未得到。[圆分乘积与两种情形的应用](research/FERMAT_EXPLICIT_CYCLOTOMIC_PRODUCT_FOR_THE_THIRD_OBSTRUCTION.md)

**第二情形的三因子定理【本稿推导】。** 写 \(M=\mathbf Q(\zeta_p,\Theta),\ \Theta^p=V=c^{2p}-(ab)^p\)，取 \(D(x)=\sigma(x)/x,\ \sigma\Theta=\zeta_p\Theta\)。若 \(p\ge37,\ H=v_p(c)\ge3,\ V\) 非 \(p\) 次幂，令 \(f=\prod_{i=a,b,c}(1-\Theta/i^2)\)。则 \(f=D^2y\) 在 \(M^\times\) 有解；\(H=3\) 时 \(f=D^3z\) 在 \(M^\times\) 无解。前者用 Hilbert 90、\(\omega^{-1}\) 的类群消失；后者用实际轴素对 \([Ny]\) 的负二权赋值。若 \(H>3\)，\(p\nmid\operatorname{num}B_{p-3}\) 或存在一颗满足第 7 节非零二次式的素，同样排除第三原像。一般非正则素数的两种情形仍缺全局反证。[定理及证明](research/FERMAT_SECOND_DIFFERENCE_OF_THE_THREE_ORIGINAL_FACTORS.md)

**原纯域中已证明的分母定理。** 对 \(p\ge37,\ H=v_p(c)\ge3\)，任一非平凡模 \(p\) 的齐次坐标比若是原单根域 \(K_{i,H}\) 的范数，则每个原像至少在三颗不同的 \(V\) 素上都有极点，且同时有零点。非幂分支上已证明任意层、任一可解范数方程的最小 \(V\) 分母公式。给 \(K_{i,n}\) 添入 \(t_i^{1/p^{n-1}}\) 后，\(t_i\) 的普通元素范数商阶也在同一塔上完全确定；其首次失去范数的层数不超过 \(H\)。这两种范数各有自己的整解条件。原方程直接给出的仍是 \(t_i^p\) 的范数关系。[最小分母定理 (5)](research/FERMAT_UNIT_NORMS_AND_DENOMINATORS_IN_THE_THREE_FIELDS.md) · [实根合成域定理 (2)](research/FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

**第一情形的逐阶检验。** 若某一精确特征阶 \(f<p-1\) 对应 \(\varphi(f)\) 个奇权，则三条边上活动权的并集大小严格小于 \(\varphi(f)\)，计入整幂深度可进一步加强。\(1093\) 的两个四次权都无法在一个完整变换轨道上消失，\(3511\) 的二次权也无法做到。这分别排除这两个指数的第一情形。一般 \(p\) 的活动权下界与该分块上界仍可能相容。[证明、根表和实际类数块](research/FERMAT_FIRST_CASE_CHARACTER_ORDER_BOUNDS_AND_QUADRATIC_NORMS.md)

严格下降也可保持第一情形。对 \(p\nmid xyz\) 取 \(t=-x/y\bmod p\)，若 \(p\mid V\) 则 \(t^2-t+1=0\)，与 Granville–Monagan 的已知轨道排除冲突（小指数由其有限定理覆盖）。两种情形因此都可在各自分支中选取 \(V\) 非 \(p\) 次幂的反例。对第二情形 \(H=3\)，原解本身已有非幂性，且在一个明确可界定的有限层，已有三个指定有理数的严格非范数结论。[分支保持及有限下降](research/FERMAT_SQUARE_TRANSFORM_AND_NONPOWER_REDUCTION.md) · [三个非范数](research/FERMAT_COORDINATE_NORMS_IN_THE_THREE_PURE_FIELDS.md)

**第二情形先作严格整数下降。** 用正数记 \(x^p+y^p=z^p\)。由素因子分解，\(N^p=\kappa(x+y)\)，其中 \(\kappa=p\) 若 \(p\mid z\)，否则为 1；\(N\) 是 \(z\) 的酉因子。置 \(m=\gcd_{q\mid z}v_q(z)\)，则 \(N^{1/m}\) 为正整数。若共同整数 \(V=D^p\)，取新解 \((xy,D,z^2)\)。由 \(D<x^2+xy+y^2\)，新解的下降量严格减小。故在第二情形两支均可取 \(V\notin\mathbf Q^{\times p}\) 的最小反例，其三座纯域有完整次数。要完成反证，仍须给出与这些域中确切范数核冲突的原方程约束。[原整数的良序下降](research/FERMAT_SQUARE_TRANSFORM_AND_NONPOWER_REDUCTION.md) · [三个坐标比的范数](research/FERMAT_COORDINATE_NORMS_IN_THE_THREE_PURE_FIELDS.md)

**同一原整数的六颗素。** 回到带符号坐标 \(p\mid c,\ H=v_p(c)\)。六个互素二次式分三对，跨对差的赋值为 \(H\)，对内为 \(2H\)。于是至少四个指定方向各有素满足 \(v_p(v_\ell V)+v_p(\ell-1)\le H\)，至少五个指定方向满足右端为 \(2H\) 的界。结合负三权局部向量的首两个非零项，更有六个不同方向各有一颗素满足 \(v_p(v_\ell V)\le2H-1\)。第一情形 \(p>500000\) 的二步交换子中，设 \(t\) 为阶 \(p^2\) 的循环因子数，\(s\) 为实圆分域的普通 \(p\) 类秩，则有 \(s+t\ge133\)，三点轨道提高至 2460。[六方向证明，第 4–5 节](research/FERMAT_SIXTH_DIRECTION_FROM_CONJUGATE_ODD_CHARACTERS.md) · [第一情形的杯积与短差估计](research/FERMAT_FIRST_CASE_COMMUTATORS_OF_ORDER_P_SQUARED.md)

**第二情形的六个原主理想。** 将三条边的二次型比值与三个 \(i^2-\zeta jl\) 的共轭比同时取权一。每颗见证素都带原来的重数，第一个野素首位若由三个方向给出，唯一可能是中央中点和 \(t^2+t-3=0\) 的两个不同根。第二个非零位排除了这三个方向继续独占的可能。在负三权，同样六行的剩余构成三次齐次式的四维空间，而原整数的野读数落在空间外，故至少五个方向各有一颗素满足 \(v_p(v_\ell V)+s'_\ell\le H-1\)，其中 \(s'_\ell\) 是负三权塔的分裂深度。至多三个不规则指标时五方向的原重数界均降至 \(H-2\)。同一原根式域的普通类群在野素全分裂后有式 (16) 的显式商。[六行互反、五方向及类域](research/FERMAT_SIX_WEIGHT_ONE_ROWS_AND_THE_FORCED_MIDPOINT.md)

**第二情形的原坐标高度界。** 当 \(Z=|c|\le X/2,\ X=\max(|a|,|b|)\) 时，将侧根差的实二次误差与野处精确首位合并得到 \(Z^3>p^{3H-2}X^{3-1/p}\)。无论素因子怎样分配，违反这个界的坐标都已排除。中央根为纯 \(p\) 幂的排除及其野处阶数已有前稿证明。[新的随坐标变化的实界](research/FERMAT_CENTRAL_ROOT_AND_THE_TWO_SIDE_ROOTS.md)

**第一情形的实根与杯积。** 对指数所定的度 \(p\) 实根域，普通类群的秩与底域单位范数商的秩之和须达到 150；对相应的度 \(p^2\) 实根域，普通类群本身须有至少 148 个指定方向。三点轨道的下界分别为 2520、2517。此处次数相对于最大实圆分子域，所选嵌入为实，普通类群结果允许指定所有 \(p\) 上素分裂。[实根域的两个判据及实际指数](research/FERMAT_FIRST_CASE_HEISENBERG_CLASSES_IN_REAL_RADICAL_SUBFIELDS.md)

固定原 \(\Phi_{3p}\) 的纯根式域也已有属域和元素范数两套逐素公式。中央整数根 \(N=(p(a+b))^{1/p}\) 的原素因子与 \(V\) 互素，实界与野素二次项同时约束其中侧根比阶等于 \(p\) 的部分。[纯域范数判据](research/FERMAT_PURE_GENUS_FIELDS_AND_EXPLICIT_NORM_IDEALS.md) · [中央整数根的分母](research/FERMAT_CENTRAL_ROOT_AND_THE_TWO_SIDE_ROOTS.md)

**第一情形的基域判据。** 第一圆分域 \(K=\mathbf Q(\zeta_p)\) 的普通不分歧 pro-\(p\) 群，在假想第一情形下必有无限商，且可要求唯一野素完全分裂。证明用同一 \(K\) 的普通类群在一段奇权上的生成元下界，以 Artin–Verdier 对偶逐字符限制关系，再用 Golod–Shafarevich 不等式。已公布的有限指数排除与文中的 \(p>500000\) 范围衔接。在三点轨道还可指定 277 个满足条件的完整素理想轨道分裂，一般轨道可指定 8 个。一般指数仍缺与这一必要塔性质相冲突的独立结果。第 4 节在该塔中证明了反向的密度限制。对 \(q\equiv-1\bmod p\)，在有限 Galois 层 \(H\) 上方分裂的相对密度是 \(1/|C_H(j)|\)，其中 \(j\) 为复共轭。整塔上方完全分裂的相对密度为零。在要求野素分裂的固定二步幂零层，二重交换子中已有至少 558 个线性独立的不动方向（在所构造的商中），三点时至少 176118 个。式 (9) 把所得分裂密度界写在只依赖 \(p\) 的有限域上。[等变陈示、关系界及分裂条件](research/FERMAT_FIRST_CASE_EQUIVARIANT_UNRAMIFIED_TOWER.md)

**第二情形在三条原边上的同一个字符。** 记 \(H=v_p(c)\)，取 \(M=\gcd_{\mathrm{cyc}}\Phi_{3p}(x,y)\)。从 \(M\) 除去三个非零相位构成三次根轨道的素及其全部重数，得到式 (1) 的显式整数 \(T\)。三个圆分元素的权一主理想坐标满足精确等式 (9)，野素处首位分别为 \(0,2u,2u\)，其中 \(u=c/(ap^H)\bmod p\)。三行相加强迫 \(T\) 有一颗素满足 \(v_p(v_\ell T)+s_\ell<H\)，其中 \(s_\ell\) 是该素的权一塔完全分裂层数。若不规则指标至多三个，可把重数界收紧为 \(v_p(v_\ell T)\le H-2\)。用另外两条独立方向得到普通类群商 (8)。当重数为一时，仍须用原整数证明同一字符具有足够深的分裂。[式 (1)–(10) 与实际局部点](research/FERMAT_SIMULTANEOUS_PRIMITIVE_MULTIPLICITIES.md)

**第一情形的三点轨道。** 两条非对角边有相同的 Teichmüller 斜率。将两行按原素重数求和，可证明每条边的实圆分单位符号和都消失。对整数坐标差及 \(p\) 应用同一有理字符，得到 \(v_p(3^{p-1}-1)\ge d+3\)，其中 \(d\) 是两条非对角边中较小的重数深度。这排除了不满足该同余的指数的三点分支。[加权符号、整数差和类群界](research/FERMAT_FIRST_CASE_THREE_POINT_AGGREGATE_RECIPROCITY.md)

第二情形另有两种范数构造。固定原坐标比时，原根式塔中圆分素元的全局范数阶最终恰为 \(p^{t-\kappa}\)，其中 \(\kappa\le H-1\)。改变费马曲线的截线可得到驯素支撑两两互素的交比，并在随支撑改变的 \(p\) 次域上得到无限普通类域塔。[固定根式的精确范数阶](research/FERMAT_PURE_RADICAL_NORMS_AND_PRIMES_OVER_P.md) · [截线与互素支撑](research/FERMAT_AUXILIARY_UNIT_POINTS_AND_DISJOINT_RECIPROCITY_SUPPORT.md)

**第二情形的一个固定圆分整数。** 从三角形主元作两次共轭差分，得到交比 \(\Gamma_{ik}=A_iB_{k+1}/(A_{i+1}B_k)\)。在 \(p\) 上取其 \(p^H\) 次根，首次得到不分歧次数 \(p\) 的扩张，Frobenius 为 \(\zeta^{-c/(ap^H)}\)，指数取模 \(p\)。把第二点专化为 \((1:-\zeta_6:\zeta_6-1)\)，再取二次范数，获得第一圆分域中的具体数 \(G\)，其相应乘子是原值的平方。式 (7)–(9) 把非零读数限制到 \(\Phi_{3p}(a,b)\) 中坐标比阶为 \(3p\) 的素；至少一颗的重数不被 \(p^H\) 整除。同一颗素在另一条边的同阶因子中有相同重数。对原来的高层 \(C_j\)，在 \(L(\sqrt[p^H]{C_j})\) 上另有普通类群商 \((C_{p^H})^{2p-4}\oplus(C_{p^{H-1}})^2\)。[首项、类域和两条互反公式](research/FERMAT_TRIANGLE_WILD_DIFFERENCES_AND_UNRAMIFIED_CLASS_FIELD.md)

**第二情形的原根式与第一情形的浅层。** 稳定层中三角形主元在原三边根式的每个中间域 \(M/L\) 的全局范数商里恰有 \(\exp\operatorname{Gal}(M/L)\) 阶。固定取值点而轮换三边，在同一混合循环域中给出三个分立的驯障碍。第一情形六点分支的共轭类秩跨过 Golod–Shafarevich 阈值，迫使第一圆分域有无限普通 \(p\) 类域塔，即使三条边的幂深度均为零。[原导子的准确范数阶](research/FERMAT_TRIANGULAR_ROOT_AT_THE_ORIGINAL_CONDUCTORS.md) · [三边换位](research/FERMAT_CYCLIC_TRIANGLES_AND_DISJOINT_MARKED_PRIMES.md) · [浅层类域塔](research/FERMAT_FIRST_CASE_ORDINARY_CLASS_TOWERS_AT_SHALLOW_DEPTH.md)

**第二情形的显式主元与分歧。** 对假想本原点，式 (10) 在费马曲线函数域给出三族线性因子的带权乘积除以两项修正后的 \(p\) 次根。由此得到 \(R_j\) 及带原重数的三角形主理想。式 (8) 表明它在侧单位域的全局范数商里对全部三族线性因子的像另给指数 \(p\)，只须 \(e>0\)。式 (11)–(12) 算出它的全范数和对整个底层当地乘法群的野符号。原边权一根式在野素容许原像，两侧原根式从 \(t=H-1\) 起却在实际标记素有障碍。式 (13)–(14) 给出这些元素一起开根后的最大不分歧子域及其与原三根域的交。[主元公式与各域的证明](research/FERMAT_TRIANGULAR_DIVISOR_OF_THE_THREE_LINEAR_FORMS.md) · [两侧之比与全局范数条件](research/FERMAT_SIDE_RATIO_AND_THE_THREE_ORIGINAL_RADICALS.md) · [三条原线性因子的共同域](research/FERMAT_THREE_LINEAR_FACTORS_IN_THE_COMMON_FIELD.md)

**第一情形的共轭理想与一颗指定非正则素数。** 若 \(A\not\equiv B\bmod p\)，则原余因子的最深根理想有 \(n=\max\{k:k(k+1)\le p-4\}\) 个独立共轭负类，每个的阶恰为 \(p^{d_i+1}\)。所有非对角边有 \(d_i=O(\sqrt p/\log p)\)，六点轨道至少一条边有 \(d_i=O(p^{1/3}/\log p)\)。对 \(p=26315271553053477373=|\mathrm{num}(B_{36})|\)，取 \(q=64p+1\)，本原第一情形迫使 \(p\bmod q\) 为 \(p\) 次幂，而 \(p^{64}\not\equiv1\bmod q\)。素性及所需的 64 项剩余都有确定性证书。[共轭直和、深度及独立反证](research/FERMAT_FIRST_CASE_GALOIS_ORBITS_OF_DEEPEST_IDEAL_CLASSES.md)

**第二情形已能判定两条侧边线性元素在一族高层域里的全部范数关系。** 令 \(P_k=B_s(\sqrt[p^k]{h_{s,t}})\)，并以 \(E_s\) 记已知低层域。对 \(H-2\le k\le t,\ t\ge H-1\) 及充分高的圆分层，容许 \(x_s\) 为全局范数的最大中间域恰是 \(P_kE_s(\sqrt[p^{k+1}]{V_s})\)。一般 \(k\) 的确切域见式 (8)。新标记素上的分裂与原余因子素上的非零障碍已在同一根式逐处核对。[最大子域定理及证明](research/FERMAT_LINEAR_NORMS_AFTER_ADJOINING_THE_ORIGINAL_ROOT.md#5-所有混合根式中允许全局范数的最大子域)

**第一情形已算出权三、权五中三个最大理想根的确切阶。** 每条非对角边在权三给出阶 \(p^{d_i+1}\) 的 \(p\) 倍类。非退化时三条边的负类生成阶 \(p^{3+\sum d_i}\) 的直积，并要求 \(v_p(h^-)\ge i(p)+3+\sum d_i\)。对一般非正则指数，仍需推出与实际根理想的这些值冲突的条件。[普通类、支撑素与类数下界](research/FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md)

**第一情形的反证现覆盖全部 \(5\le p\le10^8\)。** 偶坐标要求 \(2^{p-1}=1\bmod p^2\)，而唯一通过的两个指数 \(1093,3511\) 均满足 \(\gcd(X^p-X,Q_p,M_p)=X(X+1)\)，与三个非零坐标比的循环变换冲突。对无上界的素数，已证每条非对角边自身的原余因子幂深度 \(d_i\) 满足 \(d_i+2\le c_y<\infty\) 及 \(p^{d_i+2}\le3^{\varphi(p-1)}\)。第一情形普通不分歧下降的全部次数也已按坐标素的实际剩余确定。[反证和一般上界的证明](research/FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md) · [全部下降次数](research/FERMAT_FIRST_CASE_FINITE_LOGARITHM_AND_THREE_DESCENTS.md#5-坐标素上的常数及所有分支的确切次数)

**第二情形的三个指定理想在每一最高层的 Artin 像已经确定。** 两条侧边分别给 \((\alpha_a,0,0),(0,\alpha_b,0)\)，中央边给两者之和的负值。三条原线性元素配对再转移，得到 \(p\alpha_a,p\alpha_b,0\)，两侧从 \(t=H-1\) 起遇到高层范数障碍。中央原余因子自身在 \(t=pH-2\) 的一致化元配对首次非零，其首项为 \(p^{pH-3}T/6\)。式 (14) 已把这个中央首项单独移到一族由原坐标显式构造的外素。当前仍缺使同一根式配对同时为零的独立推论。[同层互反、精确阶与范数转移](research/FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md)

对第二情形的每个 \(j\ge2H-1\)，\(C_j=\Phi_{p^j}(a,-b)/p\) 的指定素在同一个循环域给出非零和 \(-4p^{2H-2}T^2\bmod p^{2H-1}\)，中央边在同一批素的和为零。原方程还给出三条保留完整重数的单位同余。三边的根式域及各层次数已经算出，这些约束可以同时成立。用有理主元 \(p\) 的互反律能直接排除任一侧余因子根为 \(p^{H-2}\) 次幂的分支。[非范数、三边共同核及整幂矛盾的证明](research/FERMAT_RECIPROCITY_ON_THE_MARKED_PRIMES_OF_EACH_LAYER.md)

对第一情形的任意有序边 \((A,B)\)，有限对数判据使其下降类在 \(p\) 处可开根，并给 \(Yz_{AB}=-2(A[A]+B[B])/(A+B)\)。三边矩阵的行列式为 \(16\bmod p\)。当三坐标各自非有理 \(p\) 次幂时，在 \(\mathbf Q(\zeta_{p^2},\sqrt[p]{-a/b},\sqrt[p]{-b/c})\) 上得到由原边指定的普通不分歧 \(C_p^4\) 扩张。[当地充要条件与三边全局下降](research/FERMAT_FIRST_CASE_FINITE_LOGARITHM_AND_THREE_DESCENTS.md)

在第二情形，两侧原非线性余因子各自给出一族有限和 \(A_t,B_t\)。已证完整的跨层等式 \(A_{2H-1}+B_{2H-1}=-p^2 A_{H-1}B_{H-1}\not\equiv0\bmod p^{2H-1}\)，其中 \(H=v_p(c)\)。两边使用相同的两组实际素及其完整重数。全塔比值由原坐标的收敛级数给出，且为超越数。[互反和、全部高位与证明](research/FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md#6-两侧素支撑之间的跨层等式)

**第一情形的一类直接反证。** 对模 \(p\) 不同的 \(a,b\)，若 \(-a/b\) 是有理 \(p^d\) 次幂，原整数方程给出 \(\Phi_{p^{d+1}}(A,-B)=W^p\)。圆分权一投影的对数导数在 \(d\ge m(p)\) 时禁止这个整幂；\(m(p)\) 由整数不等式 (1) 给出。对 \(5\le p\le20000\) 逐素的多项式最大公因式已把矛盾推进到所有 \(d\ge1\)。[同层证明和完整有限检验](research/FERMAT_CYCLOTOMIC_DERIVATIVE_AND_COORDINATE_POWER_DEPTH.md)

**第二情形的三边比较。** 设 \(p\mid c,\ H=v_p(c)\)，\(T=(c/p^H)/a\bmod p\)。三条原边的指定下降元满足 \(z_a+z_b-2z_0=[R]\)，有理数 \(R\) 的每个原素指数由式 (7a) 计算。在共同圆分塔上，原侧根的两个首项为 \(-2T,2T\)，第 \(2H-1\) 层乘积的逆有首项 \(-4T^2\)。整体互反把这个非零值精确落到两侧原余因子的素上，见式 (13)。一般情形尚缺从原整数独立强迫同一和消失的等式。[三边下降、同塔读数和全局互反](research/FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md)

**把高层根式算回原费马边。** 设 \(r=-a/b=\rho^{p^d}\)，\(d\) 取最大值。在 \(L=\mathbf Q(\mu_{p^{d+2}},\sqrt[p]{\rho})\) 中，原方程给出 \(1-(\sqrt[p]{\rho})^{p^{d+2}}=(-c/b)^p\)。这个恒等式保证全部共轭商的有限赋值是 \(p\) 倍。式 (3) 的两个伽罗瓦差分把它们准确送回第一层的 \(E_w[1-r\zeta_p]\)。第一情形由有限和的间隔得到 \(p^d((p^2-1)/4+p-1)\) 维的惯性下界；第二情形的下界由不规则伯努利指标的连续段长给出。第二情形的一条根式扩张在 \(p\) 处的导子指数恰为 \(2p^{d+1}+p-1\)。减去显式圆分单位后得到普通不分歧类。其从实圆分子域下降的全部可能赋值向量见式 (9)，由原坐标指定的向量见式 (11)。还需证明它与另外两边不能相容，或另给同一根式族的严格上界。[证明、精确导子与指定素上的赋值](research/FERMAT_COORDINATE_ROOTS_AND_RAMIFICATION_AT_P.md)

**权一投影排除了两种情形的高层整幂。** 对 \(M_j=\Phi_{p^j}(a,-b)/p^{[p\mid a+b]}\)，在 \(a,b,(a+b)(a-b)\) 的素上分别读到 \(0,2,1\)。任取标记不同的两颗非 \(p\) 素 \(q_1,q_2\)，置 \(T=\max_i v_p(q_i^{p-1}-1)\)。若 \(M_j\) 是 \(p^{\,1+\max(0,T-j)}\) 次幂，其共轭商在权一上必由同一个全局根单位产生，两个剩余值则要求这根单位有不同指数，矛盾。因此每个 \(j\ge T\) 都有一颗新素以非 \(p\) 倍重数出现。用 \(p\) 上的首项直接确定全局根单位的相位后，一颗不同标记的素已经足够。第二情形对全部深度统一取 \(h-1\)，第一情形的两条含偶坐标边统一取 \(v_p(2^{p-1}-1)\)。[主定理 (2) 与原方程推论](research/FERMAT_MULTIPLICITIES_ALONG_THE_CYCLOTOMIC_TOWER.md)

**原理想上的两侧矛盾。** 第二情形在足够高的圆分层，\(C_j\) 已是含实际中央导子的 \(C_{p^2}\times C_p^{p-2-2i_p}\) 相对扩张的有理元素范数。另一方面，三个原像在共同中间域都产生同一个理想。若两侧各有一颗有效导子素，从相应高度起，在两侧系数均非零的循环扩张中，该理想的任何生成元都不可能是元素范数。即使再乘一个共轭稳定的分式理想的生成元，两侧对同一相位的要求仍为 \(d=-1\) 和 \(d=1\bmod p\)。在 \(v_p(c)=3\) 时从固定的第三层起已经矛盾。第一情形也可对原余因子各选一颗素，用其单素字符排除未归一化原理想的同类转移。要排除原整数解，仍须从费马等式强迫这项转移，或控制共轭素之间的重数重新分配。[中央导子上的范数与两侧证明，式 (6f)–(6h)](research/FERMAT_ORIGINAL_PRIME_POWER_LAYERS_AND_RAY_CLASSES.md#35-同一原理想的所有生成元为何不能同时通过两侧)

**在一段完整区间上得到反证。** 对 \(2^{31}-1024\le p<2^{31}\) 的 47 个素数，底数二的费马商均非零，故第一情形不成立。28 个正则指数用正则素数定理；对另 19 个指数，每个不规则权的实单位都在一颗保留于每步下降的辅助素上被检测到。于是每个可达实态都能开根，支撑严格减小，与最小性矛盾。同一批 24 个权的伯努利深度位也已独立算出且均非零，可从深层单位另行完成下降。所用不规则指标的完整性依照 Hart–Harvey–Ong 作者数据。[区间定理、两项检验与算例](research/FERMAT_LAST_1024_BELOW_TWO_TO_31.md)

**一般指数的原圆分因子。** 设 \(p\ge11,\ j\ge2,\ L_j=\mathbf Q(\xi_j,\sqrt[p]{\xi_j^p-1})\)，其中 \(\xi_j\) 的阶为 \(p^j\)，\(i_p\) 为不规则偶指标数。两种情形都能从 \(\ell\mid\Phi_{p^j}(a,-b),\ \ell\ne p\) 选出 \(L_j\) 中的上素，在 \(p^{2p-5-4i_p}\) 次扩张完全分裂。对三个明确的线性因子，整座相对 \(p^{p-1-2i_p}\) 次域的元素范数原像均存在。在第二情形归一化后，三者的绝对范数都是 \(C_j=\Phi_{p^j}(a,-b)/p\)。当 \(v_p(c)=3\) 时，射线字符强迫每个 \(C_j\) 含全新的非 \(p\) 倍重数素，且同一个 \(C_j\) 在每个非对角侧字符域中都没有范数原像。这些数域有不同的分歧，现有结果还不能互相否定。[逐层射线类、分裂域与范数，式 (2)–(6e)](research/FERMAT_ORIGINAL_PRIME_POWER_LAYERS_AND_RAY_CLASSES.md)

在第二情形，可取 \(\Phi_{p^2}(W_a,W_b)\) 的显式圆分范数原像，将全局障碍落实到 \(V_c=\Phi_{p^2}(W_a,W_b)/(pR)\)。对 \(h=3\) 的非对角侧组合，至少两颗 \(V_c\) 的实际素在温和字符域不分裂，或 \(RV_c\) 中至少一颗素在双循环子域完全分裂而有非零中心 Frobenius。两种分支均保留实际素的原重数。[原整数的精确局部与全局范数条件 (8)](research/FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md)

**原和 \(a+b\) 与素数 \(p\) 的全局范数。** 第二情形 \(p\ge11,\ v_p(c)=3\) 时，已有的权一互反式把两侧的范数障碍确定为相反的非零值。三字符塔全部有限层的公共有理范数恰为 \(\{\pm p^{pj}:j\in\mathbf Z\}\)。在两侧字符生成的 \(p^3\) 次首层，\(a+b\) 处处为当地范数，却没有全局元素原像。这个域的全部 \(p^2\) 次子域中，\(p^2+1\) 个同时实现三个原和，余下 \(p\) 个在 \(a+b\) 失败。两侧的等系数射线字符可继续提升；在提高温和惯性后，它及其共轭给出了秩 \(p-1\) 的普通不分歧商，阶 \(p^2\) 的字符随圆分共轭改变。[范数与子域计数](research/FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md) · [类群商的构造与初等因子](research/FERMAT_UNRAMIFIED_ORBIT_OVER_TAME_LIFTS.md)

**两种情形的整数余因子。** 按遗漏坐标记 \(C_i=-i/M_i,\ M_i^p=\kappa_i(j+k),\ \kappa_i=p^{[p\mid i]}\)。在真实整数 \(P_i=\Phi_p(\kappa_k C_k^p,\kappa_j C_j^p)\) 中，\(C_i\) 的各素原样保留完整重数；与另外两坐标的最大公因子由固定的 \(\Phi_p(p)\) 精确决定。与三个差的共同素亦受固定实圆分范数约束。在指数 37，第一情形三行及第二情形中央行各必含一颗避开 \(abc(a-b)(b-c)(c-a)\) 的素。第一情形另得 \(g_{\min}+g_{\max}\le v_p(\sum\omega(i))-4\)；第二情形结合中央重数给 (5)。从这些新素构造可迭代的下降仍是缺口。[原重数、与坐标差的有限交集及指数 37 的证明](research/FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

**原整数的共同范数域。** 令 \(F_k\) 为三个权一余因子字符域与 \(p^k\) 次有理圆分层 \(Q_k\) 的合成。对所有有理数 \(y\ne0\)，\(y^p\) 是 \(F_k\) 的全局元素范数当且仅当 \(y\) 是 \(Q_{k-1}\) 的范数。对任意有理数另有范数群交公式 \(N_{F_k}=N_{F_1}\cap N_{Q_k}\)。第一情形的三项 \(a+b,b+c,c+a\) 因而全在 \(N_{F_2}\)。第二情形的两项 \(a+c,b+c\) 亦全在其中，\(v_p(c)=3\) 时这两项各自恰停在第二层。在此深度 \([F_2:\mathbf Q]=p^5\)，全局范数障碍群为 \(\mathbf F_p^4\)，若 \(N\) 为三组有效素的总数，则每个 \(F_k\) 的普通类群余不变商恰为 \((\mathbf Z/p)^{N+1}\)，相邻层的范数在该商上为同构，理想延拓为零。两个坐标差各自成为原分裂域范数的充要条件已由一次逐素检验和一个中心 Frobenius 和给出。一般下降仍须在同一组原整数上排除剩余范数类，或从它们构造可迭代后继。[塔中的证明与实际重数 (2)、(5)、(7a)](research/FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md) · [局部与全局判据 (3)、(6)、(8)](research/FERMAT_NORM_OBSTRUCTION_AT_THE_ORIGINAL_DIFFERENCES.md)

**辅助素的第三位与两个整数的全部素因子。** 凡 \(\ell\not\equiv1\bmod p,\ p^2\mid\ell^{p-1}-1,\ p^3\nmid\ell^{p-1}-1\)，原整数三条边的有理权一字符在六种边界上有精确取值条件。若已证 \(\ell\mid abc\)，第一情形至少两组非线性余因子根的素重数不全是 \(p\) 倍，第二情形则能用字符值唯一恢复被整除的坐标。此外，每颗整除 \(a^2-c^2\) 或 \(b^2-c^2\) 的素均在各自的有理阿贝尔域完全分裂，这包括完全分裂于原圆分域的素和 2。在 \(v_p(c)=3\) 时两域各为 \(p^3\) 次、交为 \(p^2\) 次。两侧各有一个给出线性和及线性差的全局元素范数的循环 \(p^2\) 次子域。[整数互反、逐素分裂与全局范数](research/FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md)

**两种情形在偶剩余次数处的整数结论。** 设 \(p\ge5\)，\(f=\operatorname{ord}_p(\ell)\) 为偶数，\(e=(\ell^{f/2}+1)/p\)。三条边的符号除规定的一次项外，只可能有 \(k=p-j\) 且 \(f\mid j\) 的不规则奇权。当这些项全消失且 \(e<p-1\)，或它们满足专题式 (3) 的短关系时，第一情形矛盾，第二情形必有 \(v_\ell(a+b)=p v_\ell(c)>0\)。实类数条件 \(p\nmid h(K^+)\) 足以使第二情形的这些项全消失。另有八对 \(\ell=-1\bmod p^2\) 的无类数假设整除证书，及 \(-1\bmod p\) 进展下对角点的精确通过比例。一般第二情形仍需从真实整数重数导出全局下降。[判据及证明](research/FERMAT_NEGATIVE_AUXILIARY_PRIMES_AND_COORDINATE_DIVISIBILITY.md) · [对角点的独立条件](research/FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md)

**循环无分歧提升的精确上限。** 在原费马曲线及其三循环商上，定义在 \(\mathbb Q\) 的几何连通循环平展 \(p\) 幂次覆盖，最大次数恰为 \(p^2\)。对每个非零的圆分复乘商，局部互反像有一个标量与 1 之差的分歧赋值严格介于 0 和 \(v_\pi(p)\) 之间。因此该商中的稳定循环 \(p\) 群皆被 \(p\) 杀掉。整群的各直线范数之和为乘 \(p\)，给出 \(p^2\) 的统一上界。在 \(\mathbb Q(\zeta_p)\) 上同样成立。这个结论与在单个整数点上把 Bloch 类提升到模 \(p^3\) 的定理有不同的量词。[正反两方面的证明](research/FERMAT_UNRAMIFIED_CYCLIC_P2_COVER.md)

**原曲线上的二阶提升。** 令 \(X_p\) 为费马曲线。对 \(p\ge5\)，三个整数边的模 \(p^2\) 调节子由同一乘积 \(S^p\) 给出，\(S\) 的圆分幂类由 \(abc\) 的素因子重数确定。在函数域扣除三个边的乘积后，所有尖点的赋值同时成为 \(p^2\) 的倍数，由此得到几何循环、次数 \(p^2\) 的平展覆盖 \(Y_p\to X_p\)。它定义在 \(\mathbb Q\) 上且 \(Y_p(\mathbb Q)\to X_p(\mathbb Q)\) 为双射。相应的对偶同源在整个有理 Jacobian 群上也是同构。在 \(\ell=-1\bmod p^2\) 时可通过一条有限域等式直接检验原三坐标，已对七个指数和辅助素的组合强迫 \(\ell\mid abc(a-b)(b-c)(c-a)\)。要完成一般证明，仍须排除覆盖上的非尖点有理点，或把这些整除条件与同一组整数的其他必然性质导向矛盾。[几何证明及整数检验](research/FERMAT_UNRAMIFIED_CYCLIC_P2_COVER.md) · [驯符号、最大提升层与根的重数](research/FERMAT_STEINBERG_SYMBOL_AND_SECOND_DILOGARITHM.md)

**与射线类域第二层的比较。** 对 \(\ell\mid V,\ \ell=1\bmod p^2\)，三个标记相位强迫在一个 \(p^2\) 次循环根式域分裂。它在 \(E=\mathbb Q(\zeta_{3p})\) 上的最大阿贝尔子域恰是 \(\mathbb Q(\zeta_{3p^2})\) 与旧第一层的合成。旧阿贝尔塔本身的第二位由式 (6) 给出，仍可非零。其余六个单边整数在所列模数及底域条件下有类似的分裂定理。[分裂域、准确交域与第二位公式](research/FERMAT_SECOND_CYCLOTOMIC_LAYER_AT_SYMMETRIC_PRIMES.md)

**原坐标强迫八颗有界层数的素。** 对两种情形的本原解，令 \(X=A^p,Y=B^p\)，其中 \((A,B)\) 依次为三条有向边。共同整数 \(V=X^2+XY+Y^2\) 给两颗不同方向的素。每个 \(X^2-XY+Y^2\) 与 \(X^2+Y^2\) 各再给一颗，六者有理素支撑中的所选素互异，且都不整除 \(V\)。这些素在相应艾森斯坦或高斯圆分域的指定 \(p\) 次扩张完全分裂。对后六颗，各在第 \(\nu_F+v_p(AB(A^2-B^2))+1\) 层未完全分裂，其中 \(\nu_F\) 是普通类群相应分量阶数的 \(p\) 赋值。对前两颗，第一情形的上界为 \(\nu_3+1\)，第二情形为 \(\nu_3+2v_p(c)+1\)。这些界还控制素因子的重数。用三个主理想的对数投影及 Brumer 定理，\(p\ge37\) 时得到三家族共九个读数在代数数系数下线性无关。要完成证明，仍须推出同层上不相容的分裂要求，或由费马方程推出与该独立性抵触的恒等式。[艾森斯坦塔的证明](research/FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md) · [两塔的证明及局部检验](research/FERMAT_GAUSSIAN_AND_COMPLEMENTARY_CYCLOTOMIC_PRIMES.md)

**第一情形的普通类群障碍。** 设 \(E=\mathbb Q(\zeta_{3p})\)。第一情形反例要求 \(V=a^{2p}+a^pb^p+b^{2p}\) 的每颗素因子在 \(E\) 的所有上素，都在一个显式的普通不分歧 \(p\) 次域分裂。它是字符 \(\varepsilon\omega^2\) 的唯一此类扩张，其中 \(\varepsilon\) 为模三字符。对任意指定的 \(d\)，当 \(p\) 充分大时可在同一个 \(V\) 上同时得到 \(d\) 个独立分裂条件，合成域次数恰为 \(p^d\)。普通类群各相关分量的阶另由三等分 Teichmüller 和精确给出。例 \(p=205129\) 的二阶和为零，但在有理素 \(3692323\) 上选定标记后，计算证明该素理想的类生成相应的 \(p\) 阶分量，给出反证。这些推论明确使用了圆分单位及阿贝尔类群的逐字符定理。[分裂域、类群阶、实例与任意多个权](research/FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

**第二情形的全部实际重数。** 设 \(p\mid c,\ p\ge7\)。\(V/(c^2-ab)\) 的每颗素按照两个同余获得唯一标记，其在方向理想 \(\mathfrak b_r\) 中的重数就是 \(v_\ell(V)\)。每个方向上，一个以两条侧边的不分歧类为系数的伯努利多项式，同时给出整数 \(p\) 和每个正则圆分单位的符号。若正则偶权有 \(R\) 个，则这些素在 \(K=\mathbb Q(\zeta_p)\) 上的一个 \(p^{R+2}\) 次域中分裂，在 \(E\) 上加入上一段的循环单位可得 \(p^{R+3}\) 次。使用全部六个主理想按真实重数求和，得到普通理想类的互反式 (7)。若以此式完成反证，还须在它所约束的普通不分歧字符上证明不相容的值。[标记、域次数与带重数的互反公式](research/FERMAT_MARKED_MULTIPLICITIES_AND_UNRAMIFIED_SIDE_CLASSES.md)

**三条原整数边的全局单位系数。** 对本原有符号解 \(a^p+b^p+c^p=0\)，在任一边 \((A,B)\) 令 \(G=(A+\zeta B)(A+\zeta^{-1}B)\)，\(U_k=e_k[2-\zeta-\zeta^{-1}]\)。当 \(k\) 为正则偶权，Herbrand 消去与局部单射给出全局幂类等式 \(e_k[G]=c_k U_k\)。若 \(p\nmid A+B\)，则 \(c_k=k\kappa_k(B/(A+B))/B_k\bmod p\)，其中 \(\kappa_1(t)=t,\ \kappa_{j+1}=t(1-t)\kappa'_j\)。若 \(p\mid A+B\)，则 \(c_k=1\)。第一情形下，\(abc\) 的全部素因子均在权 \(2,4,6,8,10,12\) 的六个独立圆分单位开根域中分裂（\(p\ge17\)），且可证明一个随 \(p\) 增长的共同权区间。第二情形按 \(p\mid c\) 排列，三边系数对每个正则权都是 \(1,0,0\)。于是 \(ab\) 的全部素因子在所有正则单位开根域分裂。两种整除约束均容许 \(p\mid h(K^+)\)。[证明、六种整数因子与结式证书](research/FERMAT_REGULAR_UNIT_COEFFICIENTS_ON_INTEGER_EDGES.md)

**由原坐标强迫一组素数进入每一层下降。** 在 \(\ell\equiv1\bmod p\) 处用三条边的剩余符号检验上述等式。若一组辅助素各自被强迫整除第二情形的 \(c\)，每颗检测到一个圆分单位，合起来又检测到全部不规则单位方向，则单位指数公式给 \(p\nmid h(K^+)\)。这些素的所有标记在每个可达实态都留在高理想，而且共同检测不分歧偶根式空间。因此每对实范数之比均能在原实域开根，后继的右端支撑严格减少，排除第二情形。该判据已在 \(p=59,157,491\) 给出完整双情形证明，其中 \(157\) 用两颗素分别检测两个方向。这三个指数均处于本项目既有覆盖内。[逐步下降和完整固定指数证书](research/FERMAT_AUXILIARY_PRIMES_FROM_REGULAR_UNIT_VALUES.md)

**第二情形对任意实类数的素因子同余。** 令 \(V=a^{2p}+a^pb^p+b^{2p}\)。对每颗 \(\ell\mid V\)，两条侧边的符号行是同一多项式在两个中心的展开。其导数之差只含两边偶次系数乘上 \(B_k\) 的项。正则权上两边系数都为零，不规则权上 \(B_k\) 为零。于是 \(\ell^{p-1}\equiv1\bmod p^2\)，并能用正则单位符号求出整数 \(p\) 在该处的符号。对四个乘数 \(e=6,12,18,24\) 及 \(3^{e^2}\le p\) 范围内的偶乘数，每颗素 \(\ell=ep+1\) 因此满足 \(\ell^p\mid a+b\)。特别地，四族中的每颗素都可从下降起点取得，即使其实类数条件未知。[两中心恒等式与逐素证明](research/FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md) · [结式表](research/FERMAT_AUXILIARY_PRIMES_FROM_REGULAR_UNIT_VALUES.md#5-不逐点枚举即可强迫整除的一族辅助素)

**第二情形中必有的素因子与增长范围。** 对 \(p\ge13\) 和 \(H=\max(|a|,|b|,|c|)\)，从 \(V\) 取出实际约数 \(N\ge H^{2p-22}/1728>1\)。其每个素因子均为 \(1\bmod3p^2\)，并在所选标记对应的一个次数为 \(p^5\) 的 Kummer 扩张中完全分裂。另对任意正偶数 \(e\)，若 \(p\nmid e\) 且 \(\ell=ep+1>2^{e/2}+1\) 为素数，就有 \(\ell^p\mid a+b\)。这包括 \(e\le2\log_2p\) 的全部这类素。在 \(p=1637\) 的例子上，该区间没有辅助素，但 \(38p+1\) 与 \(48p+1\) 各能检测唯一的不规则方向并完成下降。[五个独立幂类与原支撑](research/FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md#22-一个必有素因子的整数及五个独立的分裂条件) · [对数范围与固定指数证书](research/FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md#31-乘数可以增长到对数尺度)

**第一情形的三次根。** 已发表的小阶引理排除了原坐标模 \(p\) 的等边轨道。若辅助素处的三条边在取 \(p\) 次幂后成为三次根轨道，则真正的三条内部参数仍两两不同。两点的导数差和函数值差同时给出正则圆分单位必须满足的方程 (6)、(7)。在 \(\ell=6p+1\) 处可直接从 Granville 的外部坐标代表恢复这三个内部参数。已在 \(p\le20000\) 的 559 对素数上检验，61 对留下外部代表，均未通过三项内部轮换。[内部轨道与外部检验](research/FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md#4-第一情形的实际坐标比) · [Granville 的外部坐标形式](https://dms.umontreal.ca/~andrew/PDF/p6p.pdf#page=3) · [小阶引理原文，印刷页 341](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=13)

**这组同余对一般指数的作用范围。** 对 \(m\) 个偶权和一个奇权，三条边的覆盖次数为 \(p^{3m+1-\mathbf1_{p-3\in S}}\)。三个奇权读值相等，末偶权有一个带确定常数的和式。任一相容的指定值在充分大的分裂素处都有三个坐标同时非零的费马点。例如 \(p\ge11\) 时，要用权 \(2,4\) 及该奇权迫使一颗素整除 \(c\)，这颗素必须小于 \(p^{18}\)。一般证明尚需在有效范围内强迫足够的原素，或从整数的全局关系推出矛盾。[精确次数、和式及点数界](research/FERMAT_GEOMETRIC_RANK_OF_REGULAR_UNIT_TESTS.md)

**第一情形的一条整数边保留十二个连续偶权。** 取 \(p\ge29\) 及假想本原解 \(a^p+b^p+c^p=0,\ p\nmid abc\)。在三条边中可选出同一条，使得对每个 \(1\le m\le12\)，任意两个不同的 \(m\) 标签多重集对应的实范数乘积之比，开 \(p\) 次根后在分歧素处全分歧，导子指数至少 \(p-2m+1\)。对充分大的 \(p\)，十二可换为随 \(p\) 增长的 \(c\sqrt{\log p/\log\log p}\) 的整数部分。对每条单边另有精确的当地秩公式及类群反射条件。对 \(p\ge19\) 的所有单边，四范数的统一导子下界 \(p-11\) 在普通互素整数 \(p=113,\ (a,b)=(1,32)\) 处恰好取到。[三条边的证明、十二权证书及全局类群推论](research/FIRST_CASE_THREE_SIDES_AND_LOCAL_NORM_PRODUCTS.md) · [任一边的四范数定理与 \(p=17\) 的例外](research/FIRST_CASE_FOUR_REAL_NORMS_AND_RAMIFICATION.md)

**第二情形的一颗共同素与可持续的严格下降。** 写 \(|a+b|=p^{p v_p(c)-1}u^p,\ p\mid c\)。在实圆分域中任选至多 \(p\) 个已开根的范数比，则 \(u\) 有一颗有理素，使这些根在它的同一个实素理想处全不等于 1。计入原重数还能给出这批素的乘积下界。在首根已存在、首个后继达到所需射线深度时，可按各素的相位和射线类选择标签对；若满足有限不等式 (3) 或 (5)，每一步都能再取根，故该起点被严格下降排除。此选根证明容许实类数被 \(p\) 整除。在 \(p\nmid h(F)\) 的分支，多个标签联合分裂的次数与各奇数剩余次数的密度还有显式界。[共同素与原素幂积](research/SECOND_CASE_SIMULTANEOUS_ROOTS_AT_INTEGER_PRIMES.md) · [逐步选根和射线类格点界](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md) · [多标签联合分裂](research/SECOND_CASE_JOINT_LABEL_FIELDS_AND_RATIONAL_PRIMES.md)

若同一组有 \(t\) 个可两两开根的标签，固定一个后继标签并遍历全部开根对，其非高理想的素支撑的并集至少有 \(\lceil\log_2 t\rceil\) 颗不同的原高素理想。对这些标记的原重数求和还得到不等式 (12)。一般非正则指数尚待证明的两步是限制第一情形在上述偶权上允许的全局单位校正，以及从第二情形的整数等式推出首次开根和后继射线类的再次相等。[逐标签的原素与幂积下界](research/SECOND_CASE_SIMULTANEOUS_ROOTS_AT_INTEGER_PRIMES.md#6-每一个后继标签都必须得到原素) · [当前缺口](OPEN_PROBLEMS.md)

**首根对原非高因子的反射条件。** 一旦固定实域中实际取得一对实根，其他原非高因子上的剩余表 \(h\) 必须在某个相位 \(a\) 满足 \(h(a+t)+h(a-t)=2h(a)\)，只要该素在实圆分单位和偶不分歧根式的共同开根域中分裂。此结论允许实类数被 \(p\) 整除，也无须已取得第二对根。在任一包含上述域的有限阿贝尔扩张中预先要求分裂后，通过这个反射检验的相对密度仍可精确计算。对 \(p=59\) 还具体查出，模 \(59\) 为 \(29\) 阶的有理素 \(137\) 虽通过全部圆分单位检验，仍不能整除任何实态的非高因子。[反射条件及精确计数，第 5.1 节](research/SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md#51-一次实开根已经强迫的反射关系) · [素数 137 的有限域证明，第 4 节](research/SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md#4-实类数完全分裂与较高剩余次数的有限核验)

**第二情形中每一层下降的非高素。** 令 \(K=\mathbf Q(\zeta_p),\ F=K^+,\ g=(p-1)/2\)。若 \(p\ge11,\ p\nmid h(F)\)，每个实态中整除非高因子 \(J_m\) 的圆分素理想必须在显式域 \(N_m/K\) 完全分裂。在已有的实圆分单位及 \(\mu_{p^2}\) 的开根条件之外，恰有 \((g-1)(p-2)\) 个独立的 \(p\) 次幂条件；预先加入任何有限阿贝尔扩张都不会减少这个数。对任意 \(p\ge7\)，另取只依赖指数的两层扩张 \(B/K\)。凡已在 \(B\) 分裂的实际非高素仍须在 \(N_m\) 分裂，此时至少有 \((g-1-d)(p-3)+1\) 个独立条件，\(d\) 是不规则指标数。由此可在后继射线判据与原整数素因子下界中删除不合格的标记。指数 \(421,659\) 的第一、第二情形另各由一颗辅助素直接排除，适用于其中第二情形的每个实态。[分裂域、精确次数及两个指数的证明](research/SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md) · [任意实类数下的非高素排除](research/SECOND_CASE_UNCONDITIONAL_NONHIGH_PRIME_EXCLUSION.md)

**第二情形中，首次开根对原整数的限制。** 设 \(p\ge11,\ p\mid c,\ |a+b|=p^{p v_p(c)-1}u^p\)，令 \(d\) 为不规则 Bernoulli 指标数，\(M=\lfloor(p-5)/6\rfloor\)。若实圆分域中一对不同标签的范数比有 \(p\) 次根，且其标签商的阶大于二，则 \(u\) 至少含 \(2M-d\) 颗模 \(p\) 为奇数阶的不同有理素；二阶标签商给 \(M-d\)。不依赖费马方程也得到一个排除定理。只要 \(a,b\) 为互素非零整数且 \(a+b=\pm p^e,\ e\ge1\)，所有不同实标签的范数比、以及每个单标签的原共轭比都无法开根。更一般地，单标签共轭比一旦有根，\(a+b\) 与 \(a-b\) 各至少含三颗不同的外素，且各素及其在原整数中的重数满足同一个赋值上界。在确有首次实根的分支，后继根理想的射线类给出每一步继续开根的充要条件，深度充分大时可仅由原素及其重数排除部分整数。[任意正深度的素因子限制](research/SECOND_CASE_ODD_PHASE_AND_RATIONAL_PRIME_FACTORS.md#7-任意正深度的首项与原素的重数) · [实根、乘法秩与整数推论](research/SECOND_CASE_FIRST_ROOT_AND_PRIME_DIVISOR_RANK.md) · [后继射线类与重数](research/SECOND_CASE_SUCCESSOR_RAY_CLASSES_AND_MULTIPLICITIES.md)

**原线性因子的共轭比。** 在 \(p\ge257\) 的第二情形，若三个非零标签之和为零、倒数和非零，且它们的幂和消去所有可能的奇权，则其共轭比的乘积是全局 \(p\) 次方，且三标签乘积对最大实子域的相对迹正好是 \(-ab(a-b)\)。在 \(p=347,421\) 的实际谱上均能完成这种选择。全部 \(p-2\) 阶有理迹的满秩证书分别迫使 \(ab(a-b)\) 有至少 **345、419** 颗不同的有理素因子。四标签的支撑是 \(ab(a-b)(a+b)\)，在三个双指标实例 \(379,1291,2371\) 分别给出下界 \(186,642,1182\)。对来自三个不同原坐标边的另一乘积，还能从 \((a-b)(b-c)(a-c)\) 的原重数分出至少 \(p-2\) 颗实素理想，具体的开根条件见专题。[共轭比与有理素因子](research/SECOND_CASE_ODD_PHASE_AND_RATIONAL_PRIME_FACTORS.md) · [负号全范围的证明](research/SECOND_CASE_ODD_PHASE_MINUS_FULL_WINDOW.md) · [三、四标签可开根的条件](research/SECOND_CASE_THREE_PHASE_ROOTS_WITH_RESTRICTED_SUPPORT.md) · [三个坐标差的实理想](research/SECOND_CASE_THREE_FACTOR_TRACE_AND_ORIGINAL_ROOT.md)

**第一情形的类数必要条件。** 假想反例必须满足 \(v_p(h^-)\ge d+152\)，其中 \(h^-\) 为相对类数。原参数在坐标置换下若只有三个值，则进一步有 \(v_p(h^-)\ge d+2523\)。证明在两条固定原边上把分裂与同一个奇字符的局部系数配对，得到该字符的类群分量阶被 \(p^2\) 整除。[证明、轨道分类与有限算术证书](research/FIRST_CASE_FILTERED_SIDE_SQUARES.md)

**第二情形的有限指标数定理。** 对任意大小的素指数，若不规则指标数 \(d\le18\)，则三条原边的每颗余因子素均在下述相应数域完全分裂；若 \(d\le100\)，两条侧边仍有完全分裂结论。在 \(19\le d\le100\) 的中央边，可能不满足该条件的指数已缩至至多 186 个，每个还须满足 \(p\mid\operatorname{num}(B_{p-3})\) 和一整段高权不规则条件。低权证书比较了全部偶数 \(w\le5050\) 的 Bernoulli 分子，另对 \(151\,628\,697\,551\) 独立算出最高相关 Bernoulli 数的非零剩余。[定理、已发表数表的使用范围及独立复算](research/SECOND_CASE_UNIFORM_SMALL_IRREGULARITY_SPLITTING.md)

**一般第二情形的完全分裂范围。** 对任意固定 \(0<c_0<\sqrt[3]{6}\)，当 \(p\) 充分大且 \(d\le c_0(\log p/\log\log p)^{2/3}\) 时，中央余因子的每颗素在 \(L=K(\zeta_{p^2},\sqrt[p]{C_F})\) 完全分裂，两侧余因子的每颗素在 \(L(\sqrt[p]{p})\) 完全分裂。证明在原稀疏恒等式的各段中选取二项式子式，消去模 \(p\) 可逆的 Vandermonde 因子，再按支撑位置汇总整数商的界。另有模 \(p\) 的二次最高权界，在 \(X\le p\le2X\) 中，只需除去至多 \(O_\alpha(X^{4\alpha})\) 个素数，其余所有 \(d\le p^\alpha\) 的指数都给三边完全分裂，适用于任意固定 \(0<\alpha<1/4\)。[不含例外的定理及有限阈值](research/SECOND_CASE_BINOMIAL_MINORS_AND_SPLITTING.md) · [二次界与例外数](research/FERMAT_FACTORIAL_MINORS_AND_SPARSE_REFLECTION_TAILS.md)

对第二情形的共同范数域，已进一步算出其确切次数和其中最大的有理正规子域。直接使用整数原边的高权消元还能给出另一个有理正规域 \(N\)。例如有两个不规则指标时，令 \(g=(p-1)/2\)，有 \(\log_p[N:K]\ge\max(1,g-62)\)。三条原余因子的每颗有理素因子在 \(N\) 完全分裂，且三条余因子都在 \(N\) 取得保留原相位的元素范数。[正规域的构造、次数与整数支撑](research/SECOND_CASE_GLOBAL_NORMS_FROM_MARKED_FIELDS.md)

**定理（一个超过 \(2^{31}\) 的不规则素指数）。** 对 \(p=2\,154\,412\,019\)，\(x^p+y^p=z^p\) 无正整数解。逐项求出 \(2\le k\le p-3\) 中全部 \(1\,077\,206\,008\) 个偶权的 Bernoulli 数剩余，唯一的不规则指标是 \(360\)。在 \(\ell=38p+1\) 处，\(U_{360}^{38}\equiv60\,914\,602\,039\not\equiv1\pmod\ell\)。这个符号检测全部可能阻碍实根下降的单位类。点数不等式使同一颗 \(\ell\) 在每个后继态上继续检测比值，从而得到严格下降。第一情形还由非零费马商 \(q_p(2)=1\,849\,155\,427\) 单独排除。本条给一个离散指数。[证明与完整计算入口](research/SECOND_CASE_RETAINED_AUXILIARY_DESCENT.md)

**定理（一般第二情形）。** 设 \(K=\mathbf Q(\zeta_p)\)，\(F=K^+\)，\(g=(p-1)/2\)，\(d\) 是不规则指标数。对假想本原解的三条原余因子 \(R_i\)，存在显式指定的共同域 \(M/K\)，\([M:K]\ge p^{g-2d}\)，以及 \(Y_i\in M^\times\)，满足 \(N_{M/\mathbf Q}Y_i=R_i\)。每个相对范数 \(N_{M/K}Y_i\) 与原圆分因子 \(A_i\) 的商属于 \(F^\times\)。证明在原标记上保留素因子重数，对实类数没有先决条件。若改在含全体实圆分单位根的较大域求范数，在已有全分裂条件下可由原主元的模 \(p^2\) 幂类计算余下的中心障碍。[共同域与范数证明](research/SECOND_CASE_GLOBAL_NORMS_FROM_MARKED_FIELDS.md) · [较大域的计算公式与首层资料的限制](research/FERMAT_MARKED_IDEAL_CENTRAL_NORM_VALUES.md)

**定理（一般第一情形）。** 同一假想本原解的三边标记多项式空间 \(H_a,H_b,H_c\) 构成直和，合计维数至多 \(d\)。对每个偶数 \(2\le n\le\min(600,p-3)\)，实偶分量和反射奇分量的类群秩相等，三条边在奇权 \(p-n\) 的局部对数都消失。这里用 340 个合模消元分支覆盖所有可能的素指数。若 \(p\nmid h(F)\)，任何非零标记多项式还满足 \(238\le\deg D\le p-601\)。[三边直和与固定权区间的证明](research/FIRST_CASE_CROSS_SIDE_KERNEL_REFINEMENT.md)

**三条余因子的全局范数。** 在第二情形定理 2.6 的全分裂范围，三条原整数余因子的元素范数障碍可以在同一组至多 \(d\) 个坐标中精确读出。每坐标来自一对 \(k+l=p+1\) 的不同存活圆分单位权，其中至少一个在 \(p\) 处可开根。其值为全体素因子的 Frobenius 按原重数之和，可在一个绝对次数 \(p\) 的数域中用普通理想类计算。若恰有一个坐标，至少有两组模 \(p\) 线性无关的指数向量，使相应的余因子乘积成为全域的元素范数。非零坐标还会强迫每个小域范数原像出现一颗指定分裂类型的分母素。若障碍为零，式 (9) 保留任意选定的原标记及完整重数，元素原像的分母只需至多两颗完全分裂素。[范数判据、降域及分母等式](research/FERMAT_REFLECTED_PAIRS_AND_GLOBAL_NORMS.md)

**第一情形的逐边范数。** 另外两条边在同一标记的消失给出三个关于最高偶权的同余。对任意素指数，零支撑多项式迫使该素在含全体实圆分单位、\(\zeta_p\) 与 \(p\) 的 \(p\) 次根域完全分裂。非零多项式的次数只能在 \([208,p-207]\)。另有一个三边逐个都取元素范数的共同子域，其相对 \(K=\mathbf Q(\zeta_p)\) 的次数在所有充分大的 \(p\) 上至少按 \(p^{c\sqrt{\log p/\log\log p}}\) 增长，任意固定 \(0<c<1/2\) 均可。两种情形的一般矛盾仍待证明。[三边方程、全分裂与 206 权证书](research/FIRST_CASE_THREE_SIDE_LEADING_WEIGHT.md)

**第二情形的三条原整数边。** 令 \(p\mid c,\ g=(p-1)/2\)，\(d\) 为不规则指标数。对每颗非高余因子素，主子式公式消去了实范数比的全部未知读数。三条边均须满足仅依赖 \(p\) 的分裂条件，允许素在 \(\ell\equiv1\bmod p\) 中所占的相对密度至多为 \(g(1+1/p)p^{-(g-d)}\)。在所有单指标指数，以及定理 2.4、2.5 指定的多指标范围，定理 2.6 给出同一个正规数域 \(L=\mathbf Q(\mu_{p^2},\sqrt[p]{C_F})\)，其中 \(C_F\) 为全体实圆分单位。中央非高余因子的每颗素在 \(L\) 完全分裂，两侧还必须在 \(L(\sqrt[p]{p})\) 完全分裂。多个指标允许相邻或反射配对，只要 \(\min J\ge8(4^d-1)+2\) 即可。式 (3m) 将条件化为有理有限域中的多项式整除。仍须证明三条整数边不能同时用这些素承担其原重数。[逐素定理与证明，第 2.1–2.6 节](research/FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md)

**第一情形与后继实态。** 第一情形三条原边的 \(3(p-1)\) 个对数投影中，至少 \(3(p-1)-(\log(8/3)+o(1))p/\log p\) 个线性无关。所有可能降秩的原标记偶字符形成可由原理想重建的子群或空集。在第二情形的一般后继实态，式 (3) 保留了实际范数比。对每步必留在高因子的整数部分 \(U\)，成功开根 \(L\) 次要求 \(u>U^{p^L}C_*^{(p^L-1)/(p(p-1))}\)。[三边对数及明确的误差界，第 8 节](research/FERMAT_THREE_PRIMES_ON_THE_ORIGINAL_SIDES.md) · [逐素公式与连续下降的代价](research/FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md)

**两个大指数的固定域证明。** 对 \(p=355011619,358350581\)，两种费马情形都已排除。两个指数分别有一个和三个不规则指标，均已在本机穷尽全部候选偶指标。每个指数用一颗大于 \(p^2\) 的辅助素数检出全部实根式，同一颗素数还给出第一情形矛盾。两项都是原连续界以外的离散指数。[完整论证、准确系数与复算，第 5 节](research/FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#5-同一颗辅助素数检验两种情形)

**一般指数的三条原边。** 对任意 \(p\ge11\) 的假想本原解，每条边选一颗原坐标的素因子，就能同时区分全部 \(3(p-1)/2\) 个奇字符对数。证明的要点是每条边均有 \(NH_i<(NJ_i)^{p+1}\)，允许不同边共享余因子素。第二情形把结式界同已发表的高度定理合用，可区分三条边的全部 \(3(p-1)\) 个奇偶字符。在 \(h=v_p(c)=3\) 时，两条边的所有共轭还给出次数 \(p^{2(p-1)}\) 的根式扩张，它与实际实范数比的不分歧根式扩张交于底域。[范数比较、三颗素和有限开根层](research/FERMAT_THREE_PRIMES_ON_THE_ORIGINAL_SIDES.md)

**第二情形的下降长度。** 设 \(|a+b|=p^{ph-1}u^p\)。从这个整数起点成功开根 \(L\) 次时，(4t) 只用 \(p,h,u\) 给出 \(L\) 的严格上界。证明在每个实嵌入比较 \(r-1\) 与 \(r^p-1\)，再跟踪同一个理想 \((u)\) 在所有后继中的原重数。完成下降仍须迫使可达状态有一对不同标签的范数比能在固定实域开根。[下降长度与逐步理想分配，第 1.10 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#110-任意连续下降链的实范数与整数长度界)

对这个全局开根条件，(4x) 给一个只检测实际标签的等价判据。设 \(g=(p-1)/2\)。若没有可开根对，两颗一次素理想的剩余符号同时使同一对标签相等的比例至多 \(\binom g2/p^2<1/8\)。若有可开根对，该比例等于一。整数起点还有一颗有理素，其全部共轭标记已能区分所有不同的实际幂类。[两素判据、取素条件与证明，第 1.11 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#111-只检测实际标签的两素判据)

**五个大素指数的证明现已闭合。** 对 \(p=381348997,717636389,778090129,1496216791,1767218027\)，分别在同一颗完全分裂辅助素上消去第一情形的奇权，并检测第二情形的全部偶权。第二情形每一步都在同一实圆分域中严格减少理想支撑。对第一、第三个指数，已完整枚举不规则谱。其余三个采用已发表的指标数上界。五组的 \(41\) 个 Bernoulli 零值与 \(41\) 个单位符号都另有直接计算，所需的实类数结论从这些单位与正则权的当地首项推出。[五个指数的证明及有限输入，第 5.2 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#52-五个含八个或九个不规则指标的指数)

对任意 \(p\ge11\) 的假想第二情形反例，指定分支上的 \(\widetilde J,\widetilde H\) 各给 \(p(p-1)/2\) 个在代数数域上线性无关的圆分符号值，两组合在一起仍独立。式 (10) 还给出原两个底层理想的全部奇次首项。第一情形若 \(-j/k\bmod p\) 为本原六次根，写 \(H=v_p(a+b+c)=2d\)，则三条边最小的偏差赋值为 \(H+\min(c_p,d+d_\theta,2d)\)。常数 \(c_p\) 由底数 \(2,3\) 的费马商决定，\(d_\theta\) 由一个有限多项式的导数决定。[固定域迹公式、整数理想及精确首位，式 (2)、(10)、(17)](research/FERMAT_SEPARATE_MARKED_IDEALS_AND_CYCLOTOMIC_TRACE.md)

沿同一对整数进入任意圆分层，式 (10a) 给奇次坐标在范数下降 \(t\) 层后的赋值 \(l(k+t)-v_p(l)\)。旧式 (22) 的结式仍给跨边重叠素的整重数上界，三边奇字符的独立性现已覆盖所有坐标高度。[任意层的首项与旧结式界，第 4、8 节](research/FERMAT_SEPARATE_MARKED_IDEALS_AND_CYCLOTOMIC_TRACE.md)

**第一情形每条边的非零偏差。** 取 \(H=v_p(a+b+c)\)，把下述圆分单位字符对理想的输入投影到权 \(-1\)，记为 \(D_-\)。则三条边各自满足
\[
             H+1\le v_p\bigl(D_-(H_i)+(p+1)D_-(I_i)\bigr)<\infty .
\]
模 \(p^{2H}\) 的值由 \(-j/k\) 的有限多项式和 \(j-k\) 显式给出。下界来自费马等式的有限对数同余，有限性来自原理想一个标记及其共轭处的赋值 \(w,-pw\) 和 Brumer 对数定理。[第一情形的证明，式 (32)–(33)](research/FERMAT_LOCAL_POWERS_IN_FIXED_CYCLOTOMIC_NORM_FIBRES.md)

**第二情形中间两理想在同一字符上的首项。** 对 \(p\ge11,\ h=v_p(c)\ge3\)，令 \(T_h=(c/p^h)/a\bmod p\)，\(j\) 素于 \(p\)。用各层实圆分单位 \(W_{j,t}=(1+\zeta_{p^t}^j)^2/\zeta_{p^t}^j\) 在标记上方全部素的剩余符号之和定义 \(D(I;j)\)。原中心根理想和余因子满足
\[
       D(J_0;j)\equiv-\tfrac12p^{ph-3}j^2T_h\pmod {p^{ph-2}},
       \qquad D(H_0;j)\equiv p^{h-1}j^2T_h\pmod {p^h}.
\]
若每颗素只取整数根 \(m_a,m_b\) 确定的 \(\zeta_{p^2}=-m_a/m_b\) 标记，再读 \(W_{j,t}\) 的共轭商，则 \(J_0H_0\) 的总和为 \(p^{h-2}j^2T_h\bmod p^{h-1}\)。另外，在 \(h=3\)，同一个两侧乘积范数有只用原素且在 \(p\) 能开 \(p^4\) 次方根的原像，任意支撑上都不能达到 \(p^5\)。第一情形的三个截线因子则有以坐标剩余比确定的全行符号 (22)。这些必要条件尚未排除一般非正则指数。[三条首项的证明 (25)、(30)，以及范数判据 (5)、(13)](research/FERMAT_LOCAL_POWERS_IN_FIXED_CYCLOTOMIC_NORM_FIBRES.md)

**固定圆分域中的范数方程。** 在第二情形 \(v_p(c)=3\)，原侧因子确定 \(P\in K=\mathbb Q(\zeta_p)\)。在 \(F=\mathbb Q(\zeta_{p^2})\) 中，方程 \(N_{F/K}X=P\) 有仅由原标记素及其共轭支撑的解。对每个这样的解，令 \(\pi=1-\zeta_{p^2}\)，其模 \(p\) 幂类的权一分量在第 \(3p-2\) 位的系数恰为 \((c/p^3)/d\ne0\bmod p\)，之前各位消失。同一方程也有在 \(p\) 局部能开 \(p\) 次根的解；每个这样的解都在某颗 \(\ell\equiv1\bmod p^2\)、\(p^{(\ell-1)/p}\ne1\bmod\ell\) 的素上同时有零点与极点。式 (22) 将两种情况精确联系起来。[指定范数、额外分母和首个非零系数，式 (18)–(24)](research/FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

**第二情形原侧的循环扩张。** 写 \(J_d^p=(d+\xi c)\)，\(H_d=(d+f+\xi(f+c))/J_d\)（分子取主理想）。在 \(h=v_p(c)=3\)，域 \(E=K((-\xi c/d)^{1/p})\) 上有一个阶 \(p^2\) 的字符，在 \(p\) 完全分裂，逐颗、逐分支重现 \(J_d\) 原素的权一第二层 Frobenius。再加一个在整批原重数上取零的字符后，所有温分歧只来自 \(H_d\)，原重数总值仍为 \(p(c/p^3)/d\ne0\bmod p^2\)。若 \(d+\xi c\) 在 \(K\) 可开 \(p\) 次根，还可把这个非零值除以 \(p\)，在 \(E\) 的普通类群范数核上读取。一般非正则素数的两种情形仍待闭合。[逐素等式 (9)、分歧判据 (14) 与范数核 (17)](research/FERMAT_UNRAMIFIED_GRID_AND_CYCLIC_TRANSFER_ON_ORIGINAL_SIDES.md)

**两条原边的阶 \(p^2\) 提升。** 在第二情形 \(v_p(c)=3\)，新构造的 \(\Theta_a,\Theta_b\) 是导子 \(p^2\) 的次数 \(p\) 实子域 \(L\) 上的阶 \(p\) 字符。若只允许两原边和两个侧余因子的素分歧，\(x\Theta_a+y\Theta_b\) 可提升到模 \(p^2\) 当且仅当 \(x=y\)。要提升不等系数组合，额外的非 \(p\) 素必须在第二圆分层完全分裂而使有理 \(p\) 不能开 \(p\) 次根，或把 \(L\) 的 \(p\) 处导子指数升至至少 \(p\)。该界来自单位 \(\varepsilon\equiv1+b_0^{p-1}\bmod b_0^p\) 的首项。任何非零组合均不能升到模 \(p^3\)。[提升定理及精确分歧界，式 (18)–(20)](research/FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

**原理想与余因子的联合互反。** 在第二情形的三个截线因子写 \((A_i)=J_i^p,\ (B_i)=J_iH_i\)。由主元 \(B_i^p/A_i\) 给 \(H_i\) 本身构造有理字符，得到六个范数分别都不是 \(p^{h-2}\) 次幂，\(h=v_p(c)\)。第一情形的三边可分别选 \(I_i\) 或 \(H_i\) 再提升坐标。在剩余轨道的界 \(b_*\ge1\) 时，同一条边的两个范数都必须含重数非 \(p^{b_*}\) 倍的素。[两种情形的整数重数定理，第 1–4 节](research/FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

当 \(h=3\)，两条原侧边各有一颗重数素于 \(p\) 的 \(q\)，使 \(L\) 的全单位群模 \(p\) 的剩余矩阵在 \(q\) 处恰有秩 \(p-2\)。若 \(v=v_p(q-1)\)，每一层 \(1\le m\le v\) 的公共核都仅有 \(p\) 个元素。两颗素各自的射线群 \(p\) 秩为二，同时取二素则为 \(p+2\)。在任意 \(h\ge3\)，完全分解 6014 个结式给出 \(11\le p\le251\) 的每一素指数均须在三个坐标以外有至少两颗满足重数界的素。[坐标交叠、圆分单位和射线群，第 5–6 节](research/FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

**原线性边上的两层互反。** 在第二情形记 \(p\mid c,\ h=v_p(c),\ J_d^p=(d+\xi c)\)，\(d=a,b\)，\(f\) 为另一个 \(p\) 单位坐标。首层在这两条边的每颗素分裂。\(h=3\) 时，第二层在每条边上按原重数求和恰为 \((c/p^3)/d\bmod p\)，同时用同一组重数读 \((q-1)/p^2\) 得其相反数。对一般 \(h\)，写 \((a+b+\xi(f+c))=J_dH_d\)。将规范化权一坐标与 \(p^{-1}\log_p N\) 相加，所得字符在 \(J_a/J_b,H_a/H_b\) 的赋值分别恰为 \(3h-2,h-1\)。式 (6f) 将两个新范数的最大公因子约束在只依赖 \(p\) 的显式整数内。第一情形的原边重数另受有限界 (13) 约束，证明使用 Brumer 的 \(p\) 进对数定理。现有全局恒等式尚容许一般非正则指数的反例假设。[原理想的第二层、三次首项和有限重数界](research/FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md)

**原线性因子在三个余理想上的互反。** 设 \(\xi=\zeta_p\)。从 \((jl-\xi i^2)\) 去掉三个已知的轴因子和分歧素后，\(ND_i=M_jM_lW\)。三个余理想互素，\(W\) 的素在三行中各取不同取向。将两个原线性因子直接相乘，在每颗标记素上精确保留其原重数。Hilbert 互反据此给出六个有向因子的整行符号和普通方向的四个独立矩条件。第二情形且不规则指标至多 17 时，\(ND_c\) 的每颗素在两族原侧根式中均完全分裂；至多 3 时所有非零方向都分裂，式 (15) 给整个 \(V\) 的逐素同余。任意固定指标数还可用 \(N_r\) 检验。一般指数的第一、第二情形仍未得出矛盾。[余理想上的整行与逐素定理](research/FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md) · [原公共理想与字符关系](research/FERMAT_VERTEX_PROJECTIONS_AND_TAME_RAMIFICATION.md)

**三个原整数余因子的等价方程。** 写 \(u=(U_a,U_b,U_c)\)，\(B=\sum u_i,\ V=\sum_{i<j}u_i u_j\)。以 \(m\) 为变量，将 \(3m^2-3Bm+B^2-V\) 与 \(\sum_i(m-u_i)^p\) 取结式，除去 \(B^2-3V\)，所得 \(\mathcal H_p\) 是次数 \(2p-2\) 的几何不可约齐次式。在 \(u_i>0\)、不全相等且 \(4V>B^2\) 的区域，其有理点的存在与原非平凡有理解的存在等价。出现时有唯一公共根 \(m\in\mathbb Q\)，恢复的费马坐标为 \(m-u_i\)。原反例可将 \(u_i\) 取为两两互素且素因子全部为 \(1\bmod 3p\) 的正整数。对一般非正则素数，排除该区域内有理点仍是开放步骤。[方程、逆映射与模 \(p\) 退化，式 (20)–(25)](research/FERMAT_VERTEX_PROJECTIONS_AND_TAME_RAMIFICATION.md)

**返回底域的次数限制。** 第一个后继在 \(F=\mathbb Q(\omega,\zeta_p)\) 上的次数若为 \(p^2\)，即使两步连续任选 \(F\) 线性式及开根相位也不能返回 \(F\)。单步从该点用 \(F\cap\mathbb R\) 系数的非常值多项式投影得到实值，最低次数恰为 \(2p\)，秩一时恰为二。最低次纤维的整系数式与系数高度界由三个原 \(U_i\) 确定。[温和分歧与非共线定理、式 (15)–(19)](research/FERMAT_VERTEX_PROJECTIONS_AND_TAME_RAMIFICATION.md)

**现有三项下降无法自行消去开根扩张。** 对从原整数点出发的任意后继链，令 \(F=\mathbb Q(\omega,\zeta_p)\)，\(r_i\) 为第 \(i\) 步两个坐标比的幂类秩。则 \(F(P_i)\subseteq F(P_{i+1})\)，且 \([F(P_{i+1}):F(P_i)]=p^{r_i}\)。这是因为逆向的一条直线过已知费马点，留给前驱的次数至多为 \(p-1\)。改用曲线外中心时，一步降域要求新开根秩为零，且直线与曲线的交在后继域上不可约。若首步秩二，任何能立即降域的有理于 \(F\) 的中心都必须是坐标顶点。[域包含定理与改换中心，式 (21)–(24)](research/FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

**保持同一素位的后继链。** 在只有一条非幂行的分支，选择该行一颗重数素于 \(p\) 的素，通过单位根选择可让它沿任意多步后继保持原来的 Frobenius。\(p\equiv1\bmod3\) 时，该路径在同一完备化内到等边点的逼近阶逐步翻倍，乘积公式迫使点自身的有理定义域次数至少指数增长。与高度递推合用仍需解决有理返回。[局部延拓与全局次数，式 (18)–(20)](research/FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

**两条二次余因子为幂时的障碍素。** 设 \(U_b,U_c\) 均为 \(p^t\) 次幂，\(s=a+b+c,\ g=\gcd(s,ab+bc+ca)\)。则 \(p^{t+1}\mid s/g\)，第三行每颗素 \(q\mid U_a\) 均有 \(q\ge162p+1\)。式 (10) 给出第三行各圆分因子的完整素幂互反和。第二情形若例外坐标的赋值 \(h=t+1\)，第一个圆分因子中必有 \(p\nmid v_q(U_a)\) 且底数 \(p\) 为非幂剩余的素。若 \(h=3,t=1\)，式 (15)–(16) 在固定权一塔的第二层给非零值，且保留原余理想的取向。在式 (17) 的类群指标条件下，有一颗重数素于 \(p\) 的原标记素恰在第一层分裂、第二层不分裂。[赋值、射线类阶与互反公式](research/FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

**三个二次余因子给出严格较小的费马点。** 对假想本原解及素指数 \(p\ge11\)，在 \(\mathbb Z[\omega]\) 取 \(b-\omega c,\ \omega c-\omega^2a,\ \omega^2a-b\)，其和为零。约去共同因子后的范数是两两互素的 \(U_a,U_b,U_c\)。逐项开根得到高度 \((\max U_i)^{1/(2p)}<H\) 的完整费马点。最小有理定义域次数为 \(2p^{\min(2,k)}\)，其中 \(k\) 为非幂行数。[构造、次数和同域迭代，第 1–3 节](research/FERMAT_EISENSTEIN_SUCCESSOR_AND_INERT_PRIMES.md)

**第二情形的最低深度。** 令 \(s=a+b+c,\ S=ab+bc+ca,\ g=\gcd(s,S)\)。两种情形中若三行都是 \(p^t\) 次幂，则 \(p^{2t+2}\mid s/g\)。证明先对同一个二次域后继的循环比作权一投影，得每颗 \(q\mid U_aU_bU_c\) 满足 \(q\equiv1\bmod3p^2\)。三个侧和的范数再给两个独立的迹同余。第二情形 \(v_p(c)=3\) 因此至少有一条非幂行。换域后的点尚缺返回整数的步骤。[第 7–9 节，式 (12)、(15)](research/FERMAT_EISENSTEIN_SUCCESSOR_AND_INERT_PRIMES.md)

非三次行的二项式同时保持原根理想每颗素的重数，其普通类群检验已覆盖两个情形，包括第一情形的三次斜率。[原根在二项式上的提升及补偿素，式 (14)–(16)](research/FERMAT_NONCUBIC_RATIOS_AT_ORIGINAL_ROOTS.md)

**消去三次分支后检测真实的非三次素。** 在 \(K=\mathbb Q(\zeta_p)\) 的奇 \(p\) 进射线群中，三个原根和三个三次分支在 \(p\ge67\) 时线性无关。消去这六个理想的饱和格，\(p\ge89\) 时每颗实际非三次标记素均有非零像；\(p\ge149\) 时可在每行选一颗，使三者带原重数的像独立。完整余理想的首层 Artin 值却都为零。逐行的抵消与单素在相对初等层的最小底域次数已分别证明。秩估计引用 Waldschmidt–Masser 的 \(p\) 进对数矩阵定理。[取向、秩估计与首层，式 (1)–(5)](research/FERMAT_NONCUBIC_PRIMES_AFTER_KILLING_CUBIC_BRANCHES.md)

**在原圆分域分离三个原根与三个外部理想。** 设 \(s=a+b+c\)。第一情形取 \(p\ge17,\ t=b/a\bmod p,\ t^2+t+1\ne0\)，令 \(v=v_p(s)\)，两坐标模 \(p\) 同余时 \(r\) 为其差的赋值，否则 \(r=0\)。第二情形取 \(p\ge13,\ p\mid c,\ h=v_p(c)\)。在全部奇权上，商掉三个原根的饱和格后，三个外部理想取反共轭 \(p\) 次幂所得列的初等因子指数依次为 \((v,3v,5v+r)\) 与 \((3h,6h,(p+1)h)\)。在两种情形中，都有同一有限阿贝尔扩张消去三个原根理想的 Artin 值，同时检测三个不同的带重数外部素理想。这些素各自来自一个完整余因子 \(U_i^\nu W_i\)。[证明及精度界，式 (16)–(17)](research/FERMAT_ORIGINAL_ROOTS_AND_EXTERIOR_IDEALS_AT_FINITE_LEVEL.md)

**三个实际余因子的共同理想与射线秩。** 对所有 \(p\ge29\)，[三次范数与同时范数等式](research/FERMAT_COMMON_BRANCH_IDEAL_AND_CM_RAY_RANK.md)在两种情形从 \(W_a,W_b,W_c\) 的完整重数给出两个独立的反共轭射线类。第二情形的两个初等因子在指定整序中是 \(p^h,p^{4h}\)，第一情形由式 (9) 以坐标差给出。式 (11) 保留到原圆分域的素理想取向。尚未推出下降所需的首层不分裂。

**坐标和的非三次分支。** [开根秩与有向理想，式 (6)–(12)](research/FERMAT_NONCUBIC_BRANCH_FIELDS_AND_KUMMER_RANK.md)。对 \(p\ge11\)，三次单位根之外的每个坐标比都在一个全实域上的六次 \(S_3\) 扩张中。两个侧和在零相位及每个非零相位均给两个独立根式。非零相位还与原圆分域的根式分离。整数余因子 \(W_c\) 的全部重数进入 (12)，其支撑受 (10) 的密度上界限制。尚须从这些实际理想的乘积导出矛盾。

**两种情形共用的固定素集上界。** 由三个整数线性根得到到底部费马曲线的 \(p^2\) 次不分歧覆盖。令 \(H=\max(|a|,|b|,|c|)\)，则任意预先固定的有理素集 \(S\) 在 \(abc\) 中的完整素幂之积至多为 \(O_{p,S,\epsilon}(H^{2/p^3+\epsilon})\)。在第二情形，将此式和原整数高度合用给 \([u]_S\ll u^{3/p^2+\epsilon}\)。若已有范数一或实范数首步，在指数 12613、78233 的假想解中，全零读数的完全分裂素分别必须进入至少 12328、77440 个不同方向。[不分歧性、重数及方向计数](research/FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md)。另由两侧和的剩余条件给出 \(q=6p+1\) 时的十五对精确检验，已从同一枚辅助素重证 101、3407、4003、84067 的两种情形。[证明和算例](research/FERMAT_PAIRED_SIDE_POWERS_AND_SEXTIC_AUXILIARIES.md)

**局部反射中心与第二情形的整数下界。** 假想本原解满足 \(|a+b|=p^{ph-1}u^p,\ p\mid c\)。令 \(Z_0\) 为 \(u\) 中在实圆分单位的 \(p\) 次开根域上完全分裂的有理素的完整素幂之积。用反射中心的个数限制多字符后继的相位，已对范数一首步和实范数首步两种情况证明式 (4)。若初态权数 \(j\le p^\alpha\)、后继可见权数 \(r\le p^{1/6-\epsilon}\)，则 \(\log(u/Z_0)/\log u\ll_{\alpha,\epsilon}((j+1)(\log p)^2+r^6+1)/p\)，其中 \(\alpha<1,\epsilon>0\)。五十万以内 16194 个非正则素指数的必要条件均为 \(Z_0>u^{57/67}\)，至少需要两颗不同素数。一般反例能否满足这个下界仍待证明。[完整推导、有限数据依赖及两组指数证书](research/FERMAT_HASSE_REFLECTION_CENTRES_AND_UNIT_SUPPORT.md)

**完全分裂素在整数坐标中承担的重数。** 写 \(|a+b|=p^{ph-1}u^p\)，令 \(u_1\) 为 \(u\) 中 \(\ell\equiv1\bmod p\) 的完整素幂之积。若初态实范数的实际权数 \(j\le p^\alpha,\ \alpha<1\)，则 \(\log(u/u_1)/\log u\ll_\alpha (j+1)(\log p)^2/p\)，这一步不需要任何个别根存在。再令 \(Z_0\mid u_1\) 只取所有实圆分单位的符号均为零的素。通过比较范数一根的多个共轭，已对实类数素于 \(p\)、至多三个不规则指标的情形，给出 \(Z_0\) 的乘积下界。一万以内的全部 497 个不规则指数逐个验证了单位条件，均要求 \(Z_0>u^{57/67}\)，且含至少两颗不同素数。一般指数仍需限制这些实际素幂的总重数。[证明、假设及数值证书](research/FERMAT_PRIME_ORDER_FILTERS_AND_SPLIT_CIRCULAR_MASS.md)

**首步的轨道范数进一步消去了次数二。** 设第二情形素指数 \(p\) 只有一个不规则偶指标 \(k\)，且 \(\gcd(k,p-1)>2\)。在实字符核中选两个不同标签作首步。令 \(B_0\) 为 \(u\) 中模 \(p\) 为奇数阶、且所有非平凡偶权圆分单位的 \(p\) 次剩余符号同时为零的素因子的完整素幂之积。下段乘积不等式对 \(B_0,G_0=u/B_0\) 成立。前稿由实范数展开得到的不同素因子个数下界也全部适用于 \(B_0\)。例如 \(p=8191\) 会要求至少 2725 颗这样的不同素数。无非平凡核而初态类为零时，第 6 节另给陪集上的秩及大小估计。[首步选择、乘积界与个数界](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md)

**单指标的例外素幂必须承担坐标和的大小。** 写 \(|a+b|=p^{p h_p-1}u^p\)。沿完整有向圆分因子同时读取奇、偶符号，证明凡某个 \(U_s\ (s\ge4)\) 有非零读数，已进入右端的整组素便始终留在高因子。这不要求 Vandiver 猜想。若起点能开一次根，以 \(B\) 记 \(u\) 中奇数剩余次数且全部这些读数同时为零的素幂之积，\(G=u/B\)，则 \(B>2^{-(p-1)/p}p^{h_p(p-1)-1}G^{p-1}\)，且 \(B\) 至少有两颗不同素因子。单指标 \(k\) 满足 \(\gcd(k,p-1)>2\) 时首步自动成立。一般谱的例外集由第 3 节的线性方程给出。[共同核、范数不等式及复算](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md)

**单不规则指标的无条件限制。** 新稿第 6 节已经覆盖顶端权 \(p-3,p-5\)，包括对应圆分单位在全局为 \(p\) 次幂的分支。任意单指标素指数的假想第二情形反例，其 \(a+b\) 的全部分裂素因子必须落在至多三个固定非平凡扩张的分裂集合之并，顶端两权至多需要两个。这一必要条件不预设 Vandiver 猜想。[证明与两个局部退化实例](research/FERMAT_SPLIT_REAL_NORM_MOMENTS.md)

**完全分裂素的四系数判据。** 在含全部指定素位的实态，真实范数读数的最高四个系数限制了这些素离开高因子的可能性。满足第 2 节删权条件时，假想反例的 \(a+b\) 的每颗完全分裂素因子都在三个固定扩张之一中分裂，其中同一条不分歧根式适用于全部素因子。\(8191,524287\) 两个指数各用一颗素读到 2 遗漏的权。另以各自最小的完全分裂素重证一万内 497 个非正则指数的第二情形。[实态定理、固定指数证书与密度界](research/FERMAT_SPLIT_REAL_NORM_MOMENTS.md)

**三次辅助素与二进起点。** 在共轭子群上若容许权限制为同一字符，保留实态的非高支会强迫所有非零圆分单位权在该子群上同余。剩余次数为 3 时，用非单位标签的实际补项及最高四个系数排除变相位。这在 \(1297,13411\) 均用一颗三次素同时检测两条不规则线。对每个梅森素数 \(p\ge7\)，虚二次域的显式主理想又给出正则权在 2 上的非零符号，强迫任何第二情形整数反例满足 \(2^p\mid a+b\)，不需先知道不规则谱。对一般非正则素数，完整检测和严格下降还有待证明。[定理与假设](research/FERMAT_CUBIC_BRANCH_AND_DYADIC_START.md)

**实范数下降中的辅助素可以逐步保留。** 若奇剩余次数 \(f>2r+1\)，其中 \(r\) 为该素可检测的偶权数，一颗检测到额外正则圆分单位的素，一旦其全部上方素进入右端支撑，在此后的每次实范数下降中便全部进入高因子。证明利用不同权的读数在共轭下必须满足相同的线性关系，对剩余域大小无上界。此判据和整数起点筛合用，给出了 13 个固定不规则素指数的两种情形证明，包括三指标指数 \(27361\)。一般指数仍须证明能取得覆盖所需权的支撑素或能排除全部有理起点参数的辅助素。[实范数保持定理与固定指数证明](research/FERMAT_RETAINED_REAL_NORMS_AND_RESIDUE_DEGREE.md)

**坐标和与坐标差可以共同检测。** 在千以内全部十一个双指标指数，若整数起点既无实范数直接下降，也无经共轭根的一次或二次返回，则 \(c(a-b)\) 每一素因子上方的理想类合计至多张成一条模 \(p\) 类群直线。证明合用了整除 \(a+b\) 和整除 \(a-b\) 的两个读数。对靠近 \(p-1\) 的权，固定下标和的配对存在性还可对所有相位统一证明。以发表的完整不规则指标表为输入，实类数条件由单位证书推出。指数 \(362903,305065927\) 已分别完成第一情形和保持辅助素支撑的第二情形严格下降。真实三指标 \(491,617,647\) 的形式相位则有两行分别重复、联合单射的实例，限制了这一方法的推广。[证明与三权检验](research/FERMAT_MIXED_CENTER_RETURN_AND_SPLIT_SUPPORT.md)

**双权重的返回。** 第二情形整数起点在每颗奇 \(\ell\mid a-b\) 上都有 \(2=(-c/a)^p\)。对 \(7\le p<1000\) 的全部 11 个双指标素数，若每条不规则单位线各被某颗这样的素检测，就能在固定圆分域中返回实态并严格缩小支撑。无返回迫使同一条单位线在全部这些素上分裂。一般双权重共同相位定理及对所有后继的充分条件见新稿；指数 \(547\) 已按该条件完成两种情形。[证明与精确有限检验](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md)

**第二情形的坐标差。** 设 \(a^p+b^p+c^p=0,\ p\mid c\)。若起点共轭比可在圆分域开根（特别是 \(p\nmid h(K^+)\) 时），则在 \(7\le p<1000\) 的每个素指数，\(|a-b|\) 至少有 \(p-2\) 颗不同素因子，分别匹配相反符号的不同相位。与此前对 \(a+b\) 的下界合并，\(|c(a-b)|\) 至少有 \(2p-3\) 颗。一般指数有按双曲正切整数导数计数的下界。在一维偶特征线分支，任何返回失败还要求所得奇素全部在同一个偶根式扩张中分裂。另两张普通根范数表的非零相位在模 \(p^{v_p(c)}\) 时已全部可区分。[证明及适用条件](research/FERMAT_OPPOSITE_NORM_RANK_AND_RETURN.md)

**实际原理想的有限判定与主化范围。** 取 \(T=N(I_c)\)，用 \(-a/b\bmod T^2\) 即可构造秩 \(p\) 的幺模格。负部类消失等价于该格有单位向量；对 \(p\ge11\)，平方长度 2 也足够。只用一颗惰性素或分歧素 \(p\) 即可在有限精度重建所需候选。结合项目较早的实子域反射，在 \(p\nmid h(K^+)\) 时，第一情形的 \(I_c\) 为主当且仅当 \(p\mid a-b\)，第二情形的三个原根理想全部为主。这纠正了上一阶段对已核实实类数范围内剩余缺口的定位。对第二情形两个普通坐标对，(15)–(17) 给出例外坐标的两组正整数因子和一组乘积因子及其共同相位约束。一般指数和后继状态上的严格下降仍未闭合。[平方和判据、反射及坐标分解](research/FERMAT_ORIENTED_NEIGHBOR_LATTICE_AND_SIGNED_NORMS.md)

**原根理想负部的等价式。** 设 \(c\) 为偶坐标，\(z=\zeta_p\)，\(U=(a+bz)/(b+az)\)。对 \(37,59,67\)，\(I_c\) 的负部类消失当且仅当 \(U\) 在圆分域内是 \(p\) 次幂，也等价于一个由 \(a,b\) 唯一确定的 2 进多项式的系数全部有理。其次数分别恰为 \(18,29,33\)，初始系数和任意阶递推已给出。另对所有 \(p\ge7\) 排除了任意两相位的生成元；对所有 \(p\ge23\) 排除了三个原理想在相应取向的二次生成元。因而上一阶段的首个局部次数在全局不可能。一般整点上的有理性、其余理想类及最终下降仍待证明。[共轭等式、最优局部次数与全局判据](research/FERMAT_BINARY_GENERATOR_RIGIDITY_AND_2_ADIC_DEGREE.md)

**过假想点的割线和二次曲线。** 任意整系数直线过高度为 \(H\) 的假想点，系数最大绝对值 \(M\) 满足 \(M^{p-1}\ge H/(2p)\)；若反向严格不等式成立，幂差会在同一关系格内严格下降。选 \(P\) 在模 2 落到的尖点为 \(O\)，负点类与负换位迹的单位代表次数至少为 \(2p-2\)。这一界在 2 处均能达到，显式二次曲线在其他坐标素处的分母重数已逐一算出。对负点类，首个可达次数的全局问题等价于一个整系数二次曲线的四个范数条件；其中之一要求实际根理想存在大小受控的二项生成元。一般非正则素数的全局主化仍缺。[证明、精确次数和范数判据](research/FERMAT_SECANT_DENOMINATORS_AND_RELATION_DESCENT.md)

**三个根理想何时同时为主。** 尖点专化的核恰由非 \(p\) 处坐标比为单位的代数费马点迹生成。故三个根理想同时为主，等价于存在次数 \(p^2+2\) 的单个此类闭点 \(Q\)，满足 \([Q]-(p^2+2)O=[P-O]\)。若允许额外素数，所需的最少颗数是三类在同一字符分量张成维数的最大值。另一方面，假想有理点的任何单位点有效代表至少需要 \(p^2-3p+2\) 次。换位迹不能被 \(p\) 消去，故在一般非正则指数上仍需判定一个无限阶迹是否落入上述核。[证明、两个迹的次数及有限核验](research/FERMAT_EXACT_SPECIALIZATION_KERNEL_AND_UNIT_TRACES.md)

**原根理想类的算术来源。** 在三个尖点切线比上对有理次数零除子取值，再将非 \(p\) 理想赋值除以 \(p\)，得到从费马 Jacobian 到普通类群三元组的同态。它在假想点减有理尖点上的值恰是三个原根理想类。式 (3a) 给出相位平移差在各一般非正则奇权上的全部几何主关系。换位商与三循环商分别检验奇权的两两差、三项和；两项所需的有理可除性仍待证明。若 \(-1,2\) 生成 \(\mathbb F_p^\times\)，则三个指定外部理想的主化已经等价于三个原类同时消失。[专化、商上的函数和三方向判据](research/FERMAT_CUSP_SPECIALIZATION_AND_THREE_IDEALS.md)

**全部相位分离。** 对每个素数 \(p\ge5\)，费马曲线与 \(h_{p-2}=0\) 的非坐标交点由三个坐标的 \(p\) 次幂唯一确定。其证明在 \(1-\zeta_p\) 处比较三个圆分单位的前两项，同时涵盖不同不可约分量之间的重合。令 \(d=p(p-2)-3\)，则每条线的完整外部理想范数均为 \(\asymp_p H^{(p-1)d/p}\)，两条不同直线的范数公因数整除固定可计算整数。第 4 节求出两种费马情形在 \(p\) 处的精确重数。一般非正则权重上的理想类消失仍待证明。[单射、完整范数及分歧素计算](research/FERMAT_PHASE_INJECTIVITY_AND_FULL_NORMS.md)

**三个原根理想类的恢复。** 将 \(h_{p-2}(a,b,c)\) 的三个坐标分别乘 \(p\) 次单位根，所得 \(p+1\) 个方向的完整外部理想给出式 (1)。在所有实际类群权重上，这些类唯一确定三个原根理想类。每条直线又含来自同一有理斜率的大素幂，去掉固定坏素后各组两两互素。对 \(37,59\)，由普通尖点分量提取的每组素数的密度上界为 \(1/p^2\)。新稿 (13)、(14) 在同一模数上恢复全部方向的好素部分及其取向。尚未证明这些完整理想类同时消失。[类等式与高度证明](research/FERMAT_PHASE_LINES_AND_ORIGINAL_ROOT_CLASSES.md) · [局部独立性与整范数](research/FERMAT_ROTATED_SHAPES_AND_PRIMITIVE_NORMS.md)

**三个差商同时施加的条件。** 任一假想本原解给出 \(A\equiv B\equiv C\bmod E\)，其中 \(E\asymp_p H^{p-2-3/p}\) 与三个坐标及差商均互素。\(ABCE\) 同时整除同一本原输入的一个无重根二元型值，对固定有限素集可共用一次 \(H^{2+\epsilon}\) 的上界。另在第二情形，三个差商的完整 Artin 表在一族独立的正号根式中满足余维 \(2p+2\) 的关系。一般非正则指数的矛盾仍缺。[整数消元及高度](research/FERMAT_THREE_DIFFERENCE_QUOTIENTS_AND_COMMON_DIVISOR.md) · [交叉互反证明](research/FERMAT_CROSS_RECIPROCITY_OF_THREE_DIFFERENCE_QUOTIENTS.md)

**同一差商的全部标记素。** 两种费马情形的每个坐标对都确定一个次数至少 \(p^{(p-1)/2}\) 的扩张，其每颗非 \(p\) 差商素都在指定取向处完全分裂。整个支撑共用该域，同一 \(p\) 仅有有限多种域可选；由此得到固定指数下每个差商的最大素因子高度界。第二情形的实类群另给 (6) 的逐素秩约束及 \(10^{10}\) 的统一有限排除。[逐素定理、统一秩与高度](research/FERMAT_DIFFERENCE_PRIME_REAL_CLASSES_AND_SPLITTING.md)

**完整差商互反。** 对每个 \(s\)，差商理想的 Artin 读数等于 \((1+\zeta^s c/a,b-\zeta a)_\lambda^{-1}\)。第二情形的三个完整理想在全部共轭单位的根式扩张中都有平凡 Artin 元。第一情形中两个参数可由模 \(p\) 斜率替换成固定的当地单位，式 (16) 将配对写成有限对数的迹。比较交换坐标的两个取向，以 \(s=1,2\) 在 \(5\le p<10000\) 无条件排除了第一情形。[公式的证明和有限范围，第 8–9 节](research/FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md)

**差商的逐素互反律。** 对每颗非分歧素 \(q\mid\Phi_p(b,a)\)，把 \(a+\zeta c\) 与有理数 \(q\) 配对。费马理想分解消去其余驯素，留下两个指定位置的导数 \(k_a(q-1)/p,\ k_b(q-1)/p\bmod p\)。系数只取决于同一坐标对在 \(p\) 处的状态。按实际重数相加后，完整理想的读数多项式被 \(X^2(X+1)^2\) 整除；幂类秩至少四时，这是四个独立条件。一般非正则指数的无界支撑情形仍待排除。[分解、两处导数与证明](research/FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md)

**从相等的两个剩余坐标检验有理斜率。** 对普通坐标 \(a_i,a_j\)，其带符号线性根 \(u,v\) 满足 \(\gcd(a_i-a_j,R_i-R_j)=|v-u|\)。差中余下的因子恰为 \(\Phi_p(v,u)\)，大小至少为常数乘 \(H^{1-1/p}\)。除 \(p\) 外，每颗素同时给 2 的 \(p\) 次根 \(\theta\) 与 \((1-\theta)/(2\gamma_k)\) 的 \(p\) 次根。对一般坐标对，相应判据适用于整条差上的每颗 \(1\bmod p\) 的素。Wieferich 情形即使加入 Hilbert 类域仍有至少 \((p+1)/2\) 项独立条件；五个核查指数的精确秩为 \(p-2\)。[恒等式与证明](research/FERMAT_EQUAL_COORDINATES_AND_RADICALS_OF_TWO.md)

**两个带标记余因子的等价归约。** 给定三个大小可比、两两互素的完整余因子根，仅给前两组指定上方素。用其奇理想得到范数一的 \(U_a,U_b\)，在其他两组的完整模数上施加 (4)。第一组满足加权共轭判据 (6) 时，其斜率 \(y_a\) 有理。第二组在任意一颗 \(q^e\parallel R_b\) 的所有实分量满足 \(y_b^p\equiv-1\bmod q^{pe}\)，就有 \(y_b^p+y_a^p+1=0\)，从全实性亦得 \(y_b\) 有理。反例必给出上述数据，故现须排除其存在性。指数 37 的有限检验已容许有自由重数的局部系统，得到逐坐标界 \(P^+(R)>851519\)。[完整证明，第 3–6 节](research/FERMAT_MARKED_SUPPORT_PRECISION_AND_REAL_DESCENT.md)

**从一个余因子本身约束全部重数。** 在 \(q\mid R_i\) 的标记上，把非奇异的圆分比与其边界值比较，得到 \(g-1=(p-3)/2\) 条非齐次 Jacobi 对数等式。局部可以依次消去至 \(kp v_q(R_i)\) 阶；要在全部支撑上用一组整数指数把接触阶数加倍，则系数绝对值之和至少为 \(R_i^{2p/(p-1)}/p\)。以此排除辅助乘积恒为一，配合 Yu 定理得到变动支撑下阈值之外的总对数大小，以及逐坐标最大素界。[式 (3)、(5)、(6)、(10)–(13)](research/FERMAT_SINGLE_COFACTOR_JACOBI_LOGARITHMS.md)

**从有向素数恢复整数点。** 在固定层 \(\mathbf Q(\mu_{p^d})\) 中，新旧素两个方向分别由奇权与偶权根式读取。它们在旧素处的独立赋值证明所有有向符号可同时实现，故即使六组均有共同的非零重数核，也可能有任意指定的非零末位。对一组完整余因子，整数方程则给出余因子间的精确公因数 (8)，并迫使所选标记提升到模 \(S^p\) 后来自同一有界有理数；条件 \(S^p>2B_i^2\) 保证其唯一性。[两种费马情形共用的证明与排除证书](research/FERMAT_DIRECTED_SYMBOL_REALIZATION_AND_COFACTOR_LATTICE.md)

**单颗有向素的正则投影。** 在任一圆分层，正则非平凡偶权的 \(p\)-幂模数射线类群消失。由此可为一颗上方素取得在 \(p\) 处为局部幂的生成元，使该权的局部相位完全等于另一坐标余因子上带原重数的驯符号。式 (6) 用 Jacobi 和逐对计算，式 (8) 要求两个观测坐标的行同时消去同一个重数向量的低位，式 (9) 给出确切的分裂域次数。对小于一万的 497 个不规则指数，六个方向分别至少有两个非零正则权。[证明与有限判据](research/FERMAT_PRIMARY_ORIENTED_PRIMES_AND_TAME_RECIPROCITY.md)

**不同素数上的全局根读数。** 对两个奇圆分比族，给所有可开根关系作等变的根选择；在多个素处同步相位只消耗所选线性泛函的总秩。所得范数界迫使每个余因子有仿射独立的不同有理素读数，且全部上方素的线性秩至少为 \((p-1)/12-O(p/\log p)\)。这些行在足够高的共同圆分层上逐行等于实际 Frobenius 乘一个非零标量。[开根关系、仿射包、权重与 Artin 值](research/FERMAT_LOCAL_ROOT_PHASE_RANK_ACROSS_PRIMES.md)

**两个圆分比族的联合范数界。** 设 \(H\) 为最大坐标绝对值，\(L=(\log_p H)/p\)。固定一个坐标，用它与另外两个坐标分别构造圆分比。两族的非高根理想互素，合并幂类的秩受相对类数控制。在每个所选素位消去总次数小于 \(t\) 的二元项，可得三个非线性余因子分别满足 \(\omega(R_i)\gg\min(\sqrt p,(pL)^{1/3})/(p^{1/4}\log p)\)。这一步涵盖第一及第二情形。第一情形的线性根分母另有依赖实际奇秩的估计。[有限范数判据 (9)、逐坐标下界 (10)–(11)](research/FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md)

**整数起点的完全分裂素因子数。** 两个等度圆分乘积若幂类相同，则其正实 \(p\) 次根之差的 \(p\) 次方是底域整元。对多个同类根用带符号的导数子式消去局部展开，通过非高根理想上的严格重数差证明在真实整数解处非零。所得单素数幂界结合 Frobenius 对非完全分裂素数的限制，给出 \(\omega(u_1)\gg_\alpha\sqrt{p/(J+1)}\)，其中 \(J\le p^\alpha,\ \alpha<1\) 是实际权重数条件，适用于充分大的素指数。小于一万的每个不规则指数至少要有两颗完全分裂素数。[论证、有限判据 (13) 与一般估计 (18)](research/FERMAT_ROOT_DIFFERENCES_AND_SPLIT_SUPPORT.md)

**忠实偶权上的子群范数。** 即使所有个别实范数比都没有根，仍可对一个不含平凡权重的真子群取范数。沿各余类所得的整根生成同一子域，范数为整数 \(R\)。这些整根的共轭差在 \(p\) 处以及剩余域缺少 \(\mu_p\) 的高素处均高度整除，实处则受 \(|a+b|^{2d/p}\) 控制。这给出对子域剩余次数、有理素因子乘积和原始 \(R\) 的联合约束，包括 \(p=67,149,157\)。[判别式式 (7)–(9)](research/FERMAT_REAL_RATIO_JETS_AND_ODD_ORDER_PRIMES.md#6-无须任何比值根的子域判别式)

**从偶权确定首步。** 设 \(g=(p-1)/2\)，\(b_p=\gcd(g,\{w/2:p\mid\operatorname{num}B_w,\ 2\le w\le p-3,\ w\ {\rm even}\})\)。第二情形整数起点的 \([n_1]\) 被阶 \(b_p\) 子群固定。每个非恒等固定元 \(j\) 给一对能开根的实范数。对 \(7\le p\le257\)，当 \(j\) 的阶大于二或等于二时，首步分别强制 \(g-1\) 或 \(g/2-1\) 个奇数阶有理素因子。一般指数亦可在最低整数深度以成对伯努利指标取得下界。这里仍须解决稳定子平凡及首步以后能否继续下降。[证明与不规则指数实例](research/FERMAT_REAL_RATIO_JETS_AND_ODD_ORDER_PRIMES.md)

**整数起点的不同素因子数。** 若第二情形的原始整数起点有一个全局共轭比根，则整除 \(a+b\) 的非 \(p\) 素数至少有 \(g-j(p)\) 个，\(g=(p-1)/2\)。其证据是非高标签范数的前 \(p-2\) 个对数展开系数全部落在理想分配矩阵的有理行空间内。对 \(7\le p<1000\)，该空间已证满列秩，至少 \(p-2\) 个非高标签各有不同的有理素因子。一般非有理实态还须控制参数的共轭大小和各素位重数。[证明、最低深度及后继边界](research/FERMAT_INTEGER_NORM_JETS_AND_DISTINCT_PRIME_DIVISORS.md)

**所有深度的四素、五素下界。** 设 \(g=(p-1)/2\)。全部共轭比可开时，\(p\ge13\) 的高根理想至少涉及四颗有理素，\(p\ge71\) 至少涉及五颗。若 \(p\ge353\) 而只有五颗，五颗都同余于 \(\pm1\bmod p\)。在一般实态可用任意 \(k\) 条开根行，在整数起点一条便给全部行。证明由标记列的一阶局部整除控制两项和，再对实际素位计二步路径。[全深度定理及整数起点推论](research/FERMAT_FOUR_MARKED_EDGES_AND_FIVE_SUPPORT_PRIMES.md)

**五阶展开排除有界支撑。** 对任意预先固定的素数个数 \(u\)，在全部行可开时，五阶及更高阶展开给出随 \(u\) 变化的深度与指数门槛。[五阶定理、部分开根与一般阶数](research/FERMAT_FIVE_DERIVATIVES_AND_THREE_MOVING_PRIMES.md)

在任意一个支撑素位重新选择各行的根，可把同一范数论证移到该处。全部行可开时，任何三素高理想均须逐处满足 \(Q^n<p^8\)。将此界代回三个有理素的对数，\(67\le p<1000\) 的全部允许深度都迫使高根理想涉及至少四颗有理素。一般非正则素数的两个情形仍有未证步骤。[支撑素处展开与浅深度排除，见第 8–9 节](research/FERMAT_FIVE_DERIVATIVES_AND_THREE_MOVING_PRIMES.md)

**两条开根行排除双素支撑。** 对 \(p\ge5\)，若两个模正负不同的共轭因子比在 \(K\) 开根，设 \(g=(p-1)/2\)，高根理想至少涉及 \(3g-\lfloor4g/5\rfloor\) 个不同的实域素位，因而至少涉及三颗有理素。这个结论没有重数和深度上界。证明在所有实嵌入和分母素位同时消去两行的极点，再从一次项及特征二圆分关系得到矛盾。[两行标签图与定理 1](research/FERMAT_TWO_OPEN_ROWS_AND_MOVING_PRIMES.md)

**双素支撑的第三种范数精度。** 所有共轭比可开根时，交换奇范数矩阵的两个下标可消去一次项。结合奇、偶范数读数，对双素高理想得到 \(4M_1M_2\ge p^{\max(2,1+\lfloor(N-4)p/(p-1)\rfloor)}\)，其中 \(M_j\) 是各素上方的归一重数和。已证明适用于所有 \(7\le p<1000\) 的全部偶深度、任意 \(p\ge7\) 的 \(N\ge3\varphi(p-1)+4\)，以及通过显式字符条件的其余情形。等重数时 \(M_j\le(p-1)/2\)，因此至少需要三颗有理素。[三次差、四次三角和及深度界](research/FERMAT_TWO_PRIME_LOGARITHMS_AND_CUBIC_SKEW.md)

**一般实态高根理想的有理素支撑。** 若实态有至少 \(2j(p)+2\) 对共轭因子比可全局开根，则其高根理想含至少两颗不同有理素上方的素理想。实类数素于 \(p\) 时满足这一门槛。即使只能开一对，单素支撑也必须为 \((\ell)\)，且 \(4\le N\le p+1\)、\(\ell<p^{N-1}\)、\(\ell\equiv\pm1\bmod p^{N-2}\)。证明将一般实参数的两组圆分迹与复嵌入中的范数界联立。[定理、最低深度与有限重建](research/FERMAT_COMMON_GENERATOR_AND_HIGH_IDEAL_MULTIPLICITIES.md)

**整数起点后继的精确范数差。** 若整数第二情形中第一个共轭因子比在圆分域可开根，令 \(h=v_p(c),\,L=ph-2\)。其非高后继根理想的绝对范数 \(d_b\) 两两不同。不同下标的差 \(d_b-d_c\) 在 \(p\) 处的赋值为 \(L-1\)，互为逆元时为 \(3L-1\)。这一结论结合支撑上界，给出固定实单位开根域中相对分裂有理素个数随 \(p\) 增长的下界。[式 (4b)、(4e)、(5a)](research/FERMAT_INTEGER_HEIGHT_AND_SPLIT_HIGH_FACTORS.md)

**范数一态的根理想支撑。** 设 \(p\nmid h_F\)。若该态的偶比值张成 \(1\le r\le5\) 维空间，则至多 \(r(r+1)/2\) 个非高根理想含有在相应 Kummer 扩张中不完全分裂的素。该界也覆盖尚未选出任何返回因子对的状态。证明使用不同指标中心的反射、圆分单位剩余对数的离散求和及可复算的整数行列式。[定理 (8)](research/FERMAT_SINGLE_PLACE_COLLISIONS_AND_DESCENT.md)

**第二情形的一对因子下降。** 若偶不分歧根式为一维，在检测到它的一颗素理想处，两项非零实范数有相同的 \(p\) 次剩余符号，就能在全局开根并严格缩小支撑。有限域曲线点数界给出保证此事的显式范围。当 \(2p+1\) 是素数并检测该线时，两个共轭约化足以完成全部指数的这一分支。六个非正则实例的两种情形已复核。[定理及指数证书](research/FERMAT_SINGLE_PLACE_COLLISIONS_AND_DESCENT.md)

**第二情形的实范数判据。** 任一实理想状态的全局范数比在分裂素数上方满足偶权递推。若局部范数行与递推相容时只能为零，且这些素处共同检测偶不分歧根式，则得到严格支撑下降。这个充分条件适用于非主根理想，也不需要辅助素数已整除原整数。七个非正则指数通过该判据，其中 \(491\) 的三个字符由一个四项递推同时处理。[定理与两种情形的实例证明](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

**指数 67 的两个情形。** 取素数 186221543，在原费马方程有 42,390 个非尖点候选参数时，圆分虚单位条件仍把它们全部排除。Furtwängler 定理排除第一情形，并将第二情形反例的该素因子定位到被 67 整除的坐标。在实圆分域的每个后继状态中，这个素数上方的所有素理想都保留在同一个因子里，且检测唯一的偶不分歧根式，于是支撑严格下降。[证明、类数证书和双重穷举](research/FERMAT_67_AUXILIARY_PRIME_AND_DESCENT.md)

**指数 37 的两个情形。** 在商 \(w^{37}=t(1-t)^4\) 上，假定反例所得的六个排列点差与一个已知的二次点迹有七个独立的二进对数。该商的圆分 Selmer 维数至多九，McCallum 配对再扣除两维，加上尖点挠元，推出有理秩至多六。这给出非正则指数 37 的一条完整证明，圆分类群数据附短证书。[证明及其外部定理](research/FERMAT_37_GROSS_TRACE_AND_CASSELS_TATE.md)

对一般素数，同一圆分下降与三个尖点的多点积分给出按坐标置换计的轨道数量上界。在 \(10^5\le p<2^{31}\) 内，总轨道数小于 \(\lceil p/19\rceil\)，第二情形的轨道数小于 \(\lceil p/20\rceil\)。从这个估计到一般非正则素数无解，仍须排除单个轨道。[多轨道定理及区间估计](research/FERMAT_MULTIPLE_ORBITS_AND_CYCLOTOMIC_RANK.md)

对 \(p\ge13,\ p\equiv1\bmod3\)，三循环商 \(B\) 的亏格为 \((p-1)/6\)。完整分解其 Jacobian 在有理域上的乘 \(p\) 同源，并应用驯约化的二层局部 Kummer 像，给出有理秩上界 \(\lfloor(p-1)/12\rfloor+2\sum a_j\)，和仅取 \(j\equiv2\bmod3,\ (p-1)/2<j\le p-2\) 的圆分类群 \(p\)-秩。两个费马情形均迫使该秩至少二。此法排除 \(13,19\)；在 \(37,67,103\) 分别得到上界 \(3,5,8\)。对 \(13\le p<2^{31}\) 的适用素数已证明有理秩严格小于亏格，可对显式商施行 Chabauty 分析。[商的模型、同源链与式 (8)–(9)](research/FERMAT_CYCLIC_PERMUTATION_QUOTIENT_AND_RANK_GROWTH.md)

设 \(L=\mathbf Q(\sqrt[p]{2}),\ M=L(\zeta_p)\)。对 \(p\ge11\) 的任一个本原反例，超椭圆费马商上的三个置换点在二次下降中要求 \(r_2\mathrm{Cl}(L)\ge d-\epsilon\)，并在 \(M\) 的非分歧二次特征中产生 \(d-\epsilon\) 份维数 \(p-1\) 的仿射群增广表示。这里 \(\epsilon=[p^2\mid 2^{p-1}-1]\)；若 \(p\equiv2\bmod3\) 或 \(\lfloor(\log_2p)/2\rfloor\) 为奇数则 \(d=2\)，其余 \(d=1\)。\(d-\epsilon=2\) 又蕴含 \(M\) 的非分歧二类域塔无限。两个费马情形均适用。一般指数还需独立控制纯域的类群或相应有理 Kummer 核。[同时二次下降证明及严格 Selmer 群的描述](research/FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

同一个本原反例还会在每个非超椭圆费马商上产生六个独立有理除子类（\(p\ge13\)），在超椭圆商上产生三个。证明只在 \(2\) 处对六个坐标排列作尖点盘积分，两个费马情形共用。因而一般非正则指数若能对一座非超椭圆商证明有理秩至多五，或在任一层取得式 (6) 所需的圆分 Selmer 上界，即得反证。对 \(11,13,17\) 已用 Faddeev 的已发表上界作独立应用。[独立性、积分与圆分下降](research/FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)

对标记理想已有三个权上的首层插值式。第二情形每个短方向的整理想余项在权 \(-1,-3,-5\) 的首层 Artin 值同时为零。沿同一个已知斜线取指数移位 \(+p,-p\)，得到支撑在 \(Vabc\) 外的两个实际余项理想。它们的字符、与原侧根理想之商的比较、以及二者之商分别在精确赋值 \(2h,3h,(p+1)h\) 处出现首项。[式 (8f)、(8g)](research/FERMAT_AXIS_ARTIN_SUMS_AND_CUBIC_PENCIL.md)

设非零本原反例的指数为 \(p\ge11\)，令 \(V=a^{2p}+a^pc^p+c^{2p}\)。在轴分量反演的每个短方向，以 \(n_f=|N G_f|_{p'}\) 及 \(g_f=\gcd(n_f,V)\) 表示两种标记理想的范数 \(g_f,n_f/g_f\)。每个非常数余项 \(n_f/g_f\) 均大于一且与 \(Vabc\) 互素。通过整数结式控制跨行重数，可以在第二情形 \(p\ge41\)、第一情形 \(p\ge1024\) 的每行各选一颗不同的素。对 \(p=37,59\)，各行的全部有理素支撑已两两互素。该推论把整点条件带到了不同余项之间；其加权 Artin 和仍待控制。[式 (8a)–(8e)](research/FERMAT_AXIS_ARTIN_SUMS_AND_CUBIC_PENCIL.md)

第一情形的六族直线条件已有完整比较。令 \(t=a/(a+b)\bmod p,\ D_j(x)=\sum_{k=1}^{p-1}x^k/k^j\)。在剩余分支，权负一的相容条件等价于 \(D_1(t)=D_2(t)=0\)。给定 \(D_1(t)=0\) 后，权负三的两个条件等价于
\[
  \frac{D_4(t)}{1-t}=-\frac{D_4(1-t)}{t}=(t-1)D_4\!\left(\frac{t}{t-1}\right).
\]
经典 \(B_4D_4=0\) 在三种坐标重排上已使这三个值都为零。给定第 3 节的原根条件后，两型的六线加法读数可在保留每格合计的情况下同时提升到任意深度。完整证明仍缺同一整点处原根理想和不同余项素因子的整体约束。[有理函数恒等式、整表提升与适用范围](research/FERMAT_SIX_LINES_AND_MIRIMANOFF_DEPENDENCE.md) · [低次分支的单素检验](research/FERMAT_QUARTIC_BRANCH_AND_BARLOW_RADICALS.md)

第一情形与历史排除合用后，现有的权 \(-1\) 轴合计首次在第 \(k=v_p(a+b+c)\) 层非零。二次型的三条斜线给出的首层平方同余已证与原费马同余相容；另外三条直线则给出循环有限二重对数条件。它排除了 \(p=59\) 时通过平方检验的所有十二个有序剩余比值。第二情形中，二次型与剩余型的斜线总和分别有精确赋值 \(2h\)，其中 \(h=v_p(c)\)。两个情形的二次型轴和都可由式 (8) 单独计算，所需额外因子的有理次数至多 \(2(\lceil2\sqrt{p/3}\rceil-1)\)。这些因子在实际整点上的加权和仍待控制。[两种情形的证明及式 (8)、(14)](research/FERMAT_AXIS_ARTIN_SUMS_AND_CUBIC_PENCIL.md)

三个整数根给出公因子 \(d=(a+b+c)/(n_an_bn_c)\asymp_p H^{1-3/p}\)。从三个次数 \(p-3\) 的二元型中除去 \(d\)，得到的正整数 \(E_i\) 只含分裂素，且带重数确定三个理想 \(J_i\)。三个 \(J_i\) 的乘积消去了原根理想的反共轭部分。在同一权 \(-1\) 塔中，其 Artin 和的 \(p\) 赋值第一情形为 \(k+s-1\)，第二情形为 \(2h-1\)。这里 \(k=v_p(a+b+c)\ge2,\ s=v_p(ab+bc+ca)\in\{0,k/2\}\)，第二情形取 \(h=v_p(c)\)。各行还能拆出已知的二次型方向与一个互素的剩余因子。一般非正则指数仍待反证。[整数分解、式 (11)–(14) 与局部例子](research/FERMAT_COORDINATE_SUM_AND_EXTERIOR_FACTORS.md)

第一情形须在权三普通类群阶 \(p^s\) 满足 \(s\ge2\) 的范围寻求反证。新的式 (4) 以有理底素分组，在**第 \(s+1\) 层**算出三组整除商的 Jacobi 和；式 (5) 使其中至少两组直接与原根理想相连。第二情形同一整除商的 Galois 共轭在每段 \(k\) 层上生成完整的奇射线核 \((\mathbf Z/p^k)^{(p-1)/2}\)。第 5 节构造了精确满足三个 Barlow 整数幂的本原三元组，能保留上述主理想读值并令原根理想的重数条件在另一颗素失败。[两种情形的公式及整数模型](research/FERMAT_DIVIDED_NORM_JACOBI_CHARACTER_AND_BRANCHES.md)

第一情形对所有 \(p\ge7\) 有低层必要条件。对同一假设整点作三个坐标轮换，至少两对整除商的共轭之商在模 \(\pi^4\) 的射线类群中阶恰为 \(p\)。证明算出三次系数的有理函数，以整数结式把可能的双重消失限于 \(241,601\)，再用原方程模 \(p^2\) 排除。式 (15) 的分歧圆分单位适用于已由 Bernoulli 必要条件排除的指数。[第一情形式 (11)–(15)](research/FERMAT_DIVIDED_NORMS_AND_RECIPROCITY.md)

两个次数 \(p-1\) 的自然范数现在可同时除以原线性根，得到次数 \(p-2\) 的整系数型 \(U_Y,U_Z\)。它们在每颗中央标记素的单位部分及相消后的重数由式 (3) 确定。在第二情形，\((U_Y/U_Z)\) 在固定权一塔的 Artin 值恰有 \(p\) 赋值 \((p-1)h-2\)；在完整射线类群还能分出阶已知的偶、奇两个循环因子。对非正则指数 \(37\) 的两个实际局部分支，已证明任一固定层的单素读值均可实现。[整除恒等式、整体互反与式 (8)–(10)](research/FERMAT_DIVIDED_NORMS_AND_RECIPROCITY.md)

第二情形最新的权一读值也可直接在完整射线类群中复核。取下文六范数构造的理想 \(\mathfrak A\)，置 \(N=(p-1)((p+1)h-1)+1\)。则 \(\mathfrak A/\bar{\mathfrak A}\) 在模 \(\pi^m\) 的射线类群中阶恰为 \(p^{\max(0,\lceil(m-N)/(p-1)\rceil)}\)。证明给出了实际的范数一生成元，并检查了改变全局单位的影响。[六范数稿式 (3a)](research/FERMAT_SIX_NORM_VALUES_AND_COMMON_DIVISORS.md)

对 \(X=a+b,Y=b+c,Z=c+a\) 的六个有向自然范数，分子相同的一对的最大公因子在去掉 \(p\) 部后等于 \(NJ_X\) 乘一个只依赖 \(p\) 的整数的因子。剥离各自的 \(NJ_X\) 后，六个余因子的两两最大公因子都有显式统一上界，包括坏素重数。第二情形 \(p\ge11\) 的中央两余因子与 \(I_c\) 另给一个理想乘积，四个非权一字符在第 \((p+1)h-1\) 层皆为零，权一字符在该层首次非零。相应自然余因子单个剩余分支容许任意有限 \(p\) 扩张的 Frobenius；全部六取向的正规闭包与权一塔也仅交于第一层。[六范数式 (2)–(6)](research/FERMAT_SIX_NORM_VALUES_AND_COMMON_DIVISORS.md) · [剩余分支及域交](research/FERMAT_RESIDUAL_NORM_BRANCHES_AND_NORMAL_CLOSURE.md)

对两种情形，由三个线性整数根得到一个范数多项式 \(\mathcal H\)，其原整数值 \(\mathcal H(n)\) 与正号线性主理想的最大公因子恰是外部理想 \(J\)。第二情形将自然余因子记作 \(D_0=(\mathcal H(n))_{(p')}/J\)，则 \(p\ge11\) 时 \(\Phi(JD_0)\equiv p\Phi(I_c)\bmod p^{ph-1}\)，四理想稿中权 \(-3\) 的非零位由 \(I_c^{L-Q}D_0^Q\) 保留。在仅依赖 \(p\) 的显式有限素集外，\(D_0\) 与原两理想的有理支撑互素；其每颗素的标记可从同一有理整数值读出。自然余因子的范数随坐标高度按 (13) 增长。第一情形的相应辅助余因子仍表示原根理想的普通类。[范数表示、分裂与高度，式 (2)、(8)–(13)](research/FERMAT_EXTERNAL_IDEAL_NORM_AND_LOCAL_FIBRES.md)

对所有 \(p\ge5\)，权一投影保留一个可从原坐标读出的单位根。与权 \(-1\) 比较，得到固定实圆分单位 \(W\)，每颗非线性标记素在 \(F(W^{1/p})\) 分裂。在第二情形，这正是固定 \(\mathbf Z_p\) 塔 \(\psi_W\) 的首层，且 \(v_p\psi_W(I_c)=ph-3\)。故中央支撑有一颗素在第 \(ph-2-g_c\) 层已经不能分裂，其中 \(g_c=\min_{r\mid N_c}v_p(v_r(N_c))\)。对侧余因子 \(N=R^{p^g},\ 0\le g\le h-3\)，第二层中底层单位与校正因子的带重数符号各自为一；当 \(g\ge1\) 还得到 \(R\equiv1\bmod p^3\)。[端点及同塔整数关系，式 (1)–(6)](research/FERMAT_WEIGHT_ONE_ENDPOINT_AND_COMMON_SPLITTING_TOWER.md)

对 \(p\ge11\)，三条原根理想连同 \(\mathfrak P=((a+c+\xi(b+c))/(1-\xi))\) 在四座固定塔中的像生成满秩子格。四个 Smith 不变量的指数为 \(h-1,h-1,2h-1,(p+2)h-3\)。这给出任意整数幂乘积在第几层首次出现非零值的判据。[四条理想的关系格，式 (1)–(3)](research/FERMAT_FOUR_IDEALS_IN_FIXED_CYCLOTOMIC_TOWERS.md)

第二情形设 \(p\mid c,\ h=v_p(c)\)。取由 \(1+\zeta_{p^j}\) 的实圆分单位范数列的权二分量给出的固定 \(\mathbf Z_p\) 扩张。两条侧根理想的 Artin 值都在第 \(h\) 层首次非零，它们的商在第 \(2h\) 层首次非零，中央根理想在第 \(ph-2\) 层首次非零。要形成矛盾，须另行控制支撑上各颗素在同一塔中的分裂深度。式 (11) 已算出中央第二层的带重数关系。[固定塔的构造及式 (7)–(11)](research/FERMAT_SELF_FACTOR_AND_FIXED_CIRCULAR_UNITS.md)

设 \(i(p)\) 为不正则指标个数。对每个坐标的非线性余因子，其每个素因子的指定标记都使至少 \((p-5)/2-2i(p)\) 个线性无关的固定圆分单位幂类在当地成为 \(p\) 次幂。两种情形均成立；当原重数均为 \(p^{D-1}\) 的倍数时，单位之比的条件提升到 \(p^D\) 次幂。一般非正则指数仍缺一个迫使实际余因子违反这些条件的全局关系。[单位公式、独立性和分裂界](research/FERMAT_SELF_FACTOR_AND_FIXED_CIRCULAR_UNITS.md) · [普通类群范数及有限层反射判据](research/FERMAT_NORMS_AND_UNRAMIFIED_CYCLOTOMIC_RADICALS.md)

三个坐标的线性与非线性素在同一个普通类群中有式 (8) 的区分；第二情形还可用式 (4) 的较小底域。对 \(F=\mathbf Q(\zeta_p)\) 的任一固定 \(\mathbf Z_p\) 扩张，至多 \((p^2-1)/4\) 颗完全分裂的有理素能有上方素在整座塔中完全分裂。此上界与上一稿的方向计数给出 (11)，仍缺从整数点强迫同一无限层分裂的关系。[构造、对数矩阵证明及适用范围](research/FERMAT_COORDINATE_SPLITTING_IN_ORDINARY_CLASS_GROUPS.md)

线性因子 \(S^p=p(a+b)\) 上，两个有理剩余 \(-T/R,-c/(SR^{p-1})\) 生成秩二群，满足所列高度前提时全部 \(p+1\) 个射影方向都实际出现。加入正则偶权后，每个方向至少有 \(p^{s_*}\) 颗不同的素；第二情形 \(p\ge257\) 可直接使用已发表的高度定理。另有无高度前提的分裂判据 (12)，用另外两个坐标的根理想在每个固定深度分辨 \(S\) 与 \(c/S\) 的素。[方向计数与分裂判据](research/FERMAT_LINEAR_CUSP_DIRECTIONS_AND_COFACTOR.md)

第二情形设 \(p\mid c,\ h=v_p(c)\ge2,\ S^p=p(a+b),\ R^p=a+c,\ T^p=b+c\)。整数 \(p(R+T)+2S\) 的 \(p\) 赋值恰为 \(3h-2\)。在 \(S\) 的其余素上，两个指定剩余都为一时贡献至少三倍重数。由此得到两个完全分裂素集合的全重数下界 (7a)。第一情形在 \(Z-y\) 中也强迫了在 \(\mathbf Q(\zeta_p,\sqrt[p]{p})\) 完全分裂的实际素，见 (9)、(10)。[三根恒等式与证明](research/FERMAT_LINEAR_ROOT_SUM_AND_COORDINATE_GAP.md)

对标记素 \(q\mid N_a\)，令 \(D=v_p(q-1)\)。权 \(-1\) 的射线字符在另外两根理想之商 \(I_b/I_c\) 上等于 \(-p^{D-1}/(2(p-1))\bmod p^D\)。高权的两取向联合覆盖给对应根理想列的精确秩。满重数的局部同余使多个互不相交的模数必须重构同一对整数；尚未证明必有一组重构失败。[射线公式 (4)、分布 (6) 与重构 (9)–(12)](research/FERMAT_MARKED_RAY_CLASSES_AND_TWO_ORIENTATION_PHASES.md)

对多个正则偶指标 \(k\) 同时使用权 \(1-k\)。函数域开根次数由 \(1,i^{k-1}\) 的独立性精确给出；原整数点上各类均可规范开根。将同一插值函数在坐标素与复嵌入处的消失阶合用，得到相位向量全取值及 \(Z-y\) 的高度下界。第二情形的大高度输入来自 Mihăilescu–Rassias 定理 1。[多权分布及适用条件，式 (10)–(12)](research/FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)

取规范根 \(\rho(-u/v)^p=\prod_{i=1}^{p-1}(1+\xi^iu/v)^i\)。对同一坐标 \(u\) 的两个取向，根乘积已在 (5a) 化为原坐标的显式多项式除以一个二次高斯和。在 \(\ell\mid u,\ell\ne p\) 处得到精确的相位关系 (5)。六个取向分别必有非零相位素。次数 \(p^2\) 的函数域上的消失阶估计还给出各相位类的全重数界 (6)–(8)。该分布与目前证明的所有局部取向关系相容，一般非正则指数的下降仍待完成。[证明与范围](research/FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)

对同一整数点，式 (1) 给出共轭比值与第三条圆分差之间的精确 \(p\) 次幂。其逆根 \(Y\) 是具有指定素重数的代数整数，反向根满足 \(YY'=(-1)^{(p-1)/2}\Phi_p(u,v)\)。将 \(Y\) 按 \(\sqrt[p]{2}\) 的幂基展开，首系数满足 \(b_0\bar b_0=(u^p+v^p)/(p(u+v))\)。其 \(p\) 乘坐标取向的精确分歧距离见 (17)，与原圆分因子的关系见 (19)。两个一般非正则情形仍待闭合。[证明与适用范围](research/FERMAT_WEIGHTED_CONJUGATE_RATIOS_AND_DIFFERENCES.md)

在 \(p=1093,3511\)，新稿式 (12) 分类了整个有理系数平面：\(w+b\xi u\) 在指定 \(p\) 进处是范数当且仅当两个有理系数的赋值不同。两个高权的多项式互素即可排除所有普通单位斜率，余下特殊斜率由权三排除。对一般第一情形，若 \(d_{p-4}\ne0\)，权 \(p-4\) 使单位斜率必须满足 \(a^2-8a+4=0\) 才能成为该单权的范数。前后取向无法同时满足。[当地范数分类与一般第一情形的条件性二次方程](research/FERMAT_REAL_NORMS_OF_SIX_LINEAR_FORMS.md)

取 \(\beta=\sqrt[p]{2}\)。同一带符号三元组产生六个 \(w+\beta u\)，其绝对域范数为 \(u^p-v^p\)。在 \(q_p(2)\ne0\) 且 \(p\nmid{\rm num}(B_{p-3})\) 时，六式均是同一座次数 \(p^{(p-1)/2-2-|\mathcal I|}\) 的相对扩张的范数，该扩张在 \(\mathbf Q(\beta)\) 的实位完全分裂。\(q_p(2)=0\) 时的准确判据见式 (8)。范数值间有一个四项正数加法等式；处处取正的原像不能满足它，最少两次变号已足以在实完备化满足全部方程。保持算术条件的精确加法提升仍待证。[六个线性式的共同范数，第 1–7 节](research/FERMAT_REAL_NORMS_OF_SIX_LINEAR_FORMS.md)

现有一组对两种情形同时成立的全局范数方程。对三个带符号坐标的每个有序对，\(u-\xi v\) 都是同一固定域 \(E_p^0/F\) 中某个元素的范数。逐素分裂来自三组 Jacobi 恒等式。该域在 \(p\) 上的分解群为全群，由 Tate 的范数障碍判据可以把处处当地范数提升为全局范数。原像同时有固定分母和逐嵌入高度控制。将六个低高度原像组合成可迭代的后继，仍缺证明。[新稿式 (12)、(13)](research/FERMAT_THREE_REFLECTIONS_AT_DIFFERENCE_PRIMES.md)

将三组坐标对的 Jacobi 和相乘，式 (1) 把局部整除重数精确化为三个坐标差的总重数。对 Z+x 和 Z+y 分别应用式 (3)、(4)，每个差都须有一颗外部素，在同一个嵌入上，单个取向与循环乘积的相位均有非零读数。式 (7) 另从原方程确定第二情形两个差的 p 进对数之差；在最低深度，每一侧还分别满足式 (9)。这些是反例须同时满足的必要条件。[三个取向与第二情形的深度约束](research/FERMAT_CYCLIC_PRODUCT_AND_DIFFERENCE_PRIMES.md)

对一般非正则指数，式 (1) 的四个排除条件和 Bernoulli 条件已经落在同一颗原坐标素的同一个实际奇权上。任取两个原坐标，其积都包含一个见证。式 (11) 将最大坐标线性因子上的实际合格权数与整数格点球的大小联系起来；式 (12) 对固定的同一根理想合并 x、y、x+y 三处。上述必要条件仍需全局上界或下降。[坐标素上的共同正则奇权](research/FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md)

第一情形及 p 整除最大坐标的第二情形还满足式 (15)。它对倒数权以外的实际相位给出另一个范数指数趋于 2/3 的下界。第一情形有一颗线性素携带 5≤t<p−2 的正则奇权，且 2^(t+1)≠1、3^t≠1+2^t 模 p。[偏离倒数相位的下界](research/FERMAT_SPLIT_JACOBI_PHASES_AND_THREE_COORDINATES.md)

两种情形的本原解都必须在最大坐标的线性因子上产生非零的混合 Jacobi 相位。式 (10) 将它分解为正则奇权，式 (14) 从同一个非零实圆分数的范数给出所有实际非零嵌入的加权重数下界；其范数指数趋于 2/3。三个取向在同一素上的主单位深度和相对类数指数见式 (7)、(8)。[线性因子素上全部 Jacobi 和的相位与三个坐标的局部指数](research/FERMAT_SPLIT_JACOBI_PHASES_AND_THREE_COORDINATES.md)

对两种情形，最大坐标的线性因子 x+y 均含一颗 ℓ≥5、ℓ≠p，使 ±2、±3 同时不属于 ℓ 模 p 生成的子群。证明合用二元及三元 Jacobi 和，式 (6) 测定 p 整除最大坐标时的精确局部深度。对任意偶坐标的奇数部分，式 (11) 将下界提高为 2^(4p·v₂−4)。[最大坐标的线性因子、分解群及 Jacobi 和高度界](research/FERMAT_LINEAR_FACTOR_DECOMPOSITION_GROUPS.md)

在第二情形，Thaine 湮灭定理消去整组根理想上的圆分单位，剩下的有理底数 q 与乘法阶恰为 pq 的外部素重数满足式 (2)。h=3 时两坐标的线性、非线性因子各提供一个可证非零的底数。第一情形若底数 2 的 Wieferich 同余恰深二位，两个奇坐标都必须含有一颗重数素于 p 且 2 在其上不是 p 次剩余的素。式 (9)、(10) 从 Jacobi 和的二进迹给出偶坐标奇数部分的下界。[坐标根理想的圆分单位消去、四个原坐标底数与外部乘法阶](research/FERMAT_CIRCULAR_UNIT_CANCELLATION_AND_EXTERNAL_ORDERS.md)

第二情形的新恒等式 (7) 把坐标理想上固定圆分数的剩余符号与外部素上 2 的指定根联系起来。式 (8) 给出外部理想与坐标根理想的权一差，最先出现的非零位分别为 (p+1)h−2、(p+2)h−2。第一情形在 Suzuki 判据下由独立整数计数覆盖至约 1.0202×10²¹。[外部素的指定二次开根与第一情形圆盘计数](research/FERMAT_JACOBI_COMPARISON_AND_SMOOTH_DISK.md)

在第二情形，较小的三个整数根使 Φₚ(c,a)、Φₚ(c,b) 的每一颗指定素在一个次数 p² 的 Kummer 扩张中分裂。这个扩张与圆分底域上的任意阿贝尔上层在第一层根式域以上无交。两组素的真实重数给同一权一射线字符的两个值，其差的赋值为 h−1，和的赋值为 2h−1。第一情形的广义 Bernoulli 第二位可由指标 p−1 和 2p−2 的值直接给出。 [外部素的二次开根、权一射线塔与 Bernoulli 升位](research/FERMAT_SECOND_RADICAL_AND_BERNOULLI_DIGITS.md)

第一情形现已证明分母 48、60、84 的全部区间倒数和消失。六个有序坐标比互异时，用真子域的局部范数消去旧字符，再以三个取向的整结式检验剩余字符。两个坐标模 p 相等时，用同一轨道上全部较小分母的导数关系归纳至 42。同一固定合成域的类群商下界由九维提高到 28 维，(5) 给出常规消去条件与区间和的精确联系。 [导子 48、60、84 的调和同余与普通类群字符](research/FIRST_CASE_LERCH_EXTENSIONS_AND_CLASS_CHARACTERS.md)

从 (E²/DF)^p=2+(D/F)^p+(F/D)^p 出发，第一情形的整体互反给出实圆分单位的局部幂条件，并由单位的整数迹迫使一个指定合成域的普通类群有秩至少九的初等 p 商；三种比值的迹互异时下界为十二。第二情形在相同原坐标上得到八颗带重数界的外部素（p=5 时六颗）。两条结论的假设和局部字符精度见新稿。 [实圆分单位、普通类群商与原坐标因子](research/FERMAT_REAL_CYCLOTOMIC_UNITS_AND_ORIGINAL_FACTORS.md)

第二情形取 A=a+c=x^p、B=b+c=y^p、C=a+b=z^p/p。至少两组固定取向上的齐次圆分因子在小根与坐标和上的对数赋值恰差一层。在 h=v_p(c)=3 时正好可取 (C,A)、(C,B)。式 (10)–(12) 对 5≤p≤71 将四种阶的素定位在同一整数，并把两个小根因子的互补部分与整个 V 分开。原方程转到小根仍有余项 2c。 [坐标和、小根与互补素的重数](research/FERMAT_SIDE_ROOT_LAYERS_AND_EXTERNAL_PRIMES.md)

第一情形在式 (1) 的平方根范围内必须遇到不规则 Bernoulli 指标或模 p 三重公共根；至 256 阶六点轨道的公共根已排除。相反一端的连续非零矩在式 (8) 读出原主理想的真实素重数。第二情形整行分裂时，式 (5) 给每颗非零相位素的显式大小下界。 [带标量的三等分矩、六点轨道及相位素下界](research/FERMAT_MASKED_MOMENTS_AND_SPLIT_PRIME_BOUNDS.md)

第一情形。式 (1) 现已证明全部正偶阶的轮换结式非零。式 (9) 给其整范数的精确二进赋值；式 (12) 对首个非零三等分偶矩给出上下界。上界通过移位区间多项式在多个整数处的重零点得到；两界在一般大素数处尚有间隔。 [全部偶阶的二进证明与首个非零矩](research/FERMAT_DYADIC_CUMULANTS_AND_CONSECUTIVE_MOMENTS.md)

第一情形须满足 2 至 min(52,p−3) 的全部偶阶三等分倒数和为零；式 (4) 对任意辅助素 l≡2 mod 3 单独证明更高阶结式非零。第二情形在较小二次式的互补点上，式 (5) 判定所有侧根式的合成与圆分塔交平凡。[三次轮换的整结式与互补二次型素](research/FERMAT_ROTATED_RESULTANTS_AND_COMPLEMENTARY_BRANCH.md)

第一情形已有圆分互反律直接给出的三等分倒数和判据。对 p≥13，只要二、四、六、八、十阶中有一个和非零，就排除该指数的第一情形。第二情形式 (8) 控制旧零相位的全部素；第 5 节将非零方向的全分裂给出到明确的 Bernoulli 指标条件。[三个相位中心与三等分倒数幂和](research/FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md)

用三条两两之和的整数根提升相位。式 (4) 估计提升后每个有理素幂因子的高度，式 (5) 从整数 gcd 读出第二情形的两个因子。式 (10) 用有限矩判定一组标记的根式何时处处不分歧；在 p=37 恰须 12 次标记才能给非平凡交域。第 10 节由同一整数点的三族主理想导出带实际素重数的三个独立 Artin 关系。[整数线性根上的相位分解与不分歧检验](research/FERMAT_BARLOW_LIFTED_PHASES_AND_RAMIFICATION.md)

把三个轮换共同的 V 在艾森斯坦整数中分解并按相位分组。第二情形 p≥257 时，p+1 个非零方向各有互异的完全分裂素，零相位部分恰为原坐标二次式的公因数 G。约去 G 对应的艾森斯坦公因子给出严格较小的互素三元组；其保留的费马等式为式 (13)，直接约分会回到原点。[共同整数的相位方向、逐方向高度及三个轮换的重数](research/FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md)

假设第一情形有整数点，固定理想矩阵在每一方向的平行线和均已算出。其最高次矩配对在扣除坐标素后仍强迫至少 ((p+1)/2)²−1−⌊B_p⌋ 颗外部素的重数素于 p。对充分大的 p，第二情形的低重数贡献至少来自 599 颗不同的有理素。[固定范数的线和、重数与有理素支撑](research/FERMAT_GRID_LINE_SUMS_AND_PRIME_TO_P_MULTIPLICITIES.md)

将固定模型中的整组乘积先沿对合取范数，再收回原圆分域。第二情形对每个 p 均有固定正权字符的精确赋值 2ph−1。第一情形原乘积删去 p 后的理想不能为 p² 次幂；每个取向的归一化范数也必有非零奇权读值。权一幂级数的各低阶系数由镜像 Bernoulli 数给出。[完整乘积的圆分范数与 Bernoulli 系数](research/FERMAT_FOLDED_NORM_AND_BERNOULLI_COEFFICIENTS.md)

把全局指定字符保持到高层时，第二情形的原坐标素在整组单位根式中逐颗分裂。仅在 p 分歧时，两个负字符在模型相对类群秩至多一的条件下至少有一条可无限提升的组合；(11) 给原数域中逐字符的检验。p=5 模型类数一已经全认证。允许一颗辅助素时，坐标外素重数约分后的一个模 p 符号给整组提升的充要条件，行列同时提升由 (7) 决定。[高阶字符与约分后的素重数](research/FERMAT_HIGHER_CHARACTERS_AND_PRIMITIVE_MULTIPLICITIES.md)

同一费马范数有两种各含 p 项的主理想分解。式 (1)–(2) 将每对因子的最大公约理想精确收回原圆分域。第二情形的权一字符矩阵有非零行列式 (8)，全部初等因子已定；无须高度假设即得超过 p²/2 颗坐标外模型素的重数界 (9)。第一情形由权三、权五普通类群在同一行得到两个独立方向 (11a)，p≥37 时还有外部素界 (11)。原模型两指定字符在每个完整共同理想上的模 p 值均为零，提升问题由 (14)–(15) 给出。[共同理想、固定字符及两种情形的外部素](research/FERMAT_NORM_GRID_AND_FIXED_RAY_CHARACTERS.md)

把两组坐标分别乘以 p 次单位根，全部相位给两个整系数二元型。第二情形 p≥257 时，它们的素支撑及每个奇特征上的秩满足式 (1)–(4)；式 (11)–(12) 给同一原整数点两整组范数的同余和最大公因数。式 (14)–(17) 在固定数域中确定当地幂深度并给出检出首个非幂位的具体全局字符提升条件。[全部相位、二元范数及指定字符](research/FERMAT_PHASE_ORBITS_AND_BINARY_NORMS.md)

第二情形中，原圆分域的普通 Artin 映射把三个补因子理想送到同一类。在由原费马因子给定的 Kummer 扩张中，式 (2) 进一步确定每颗补因子素的 Frobenius。把两个侧因子的全局幂投影限制到三条有向直线，得到只依赖指数的候选素集。式 (5) 界定集合外的全部补因子重数；对 p≥257，每行都能从相应集合中选出一颗本行重数超过其余两行之和的真实素。[逐素 Frobenius、分裂条件与整重数定理](research/FERMAT_ORIENTED_FROBENIUS_AND_MARKED_PRIMES.md)

第二情形的低秩分支已排除。对小指数，三组共同素的整数结式检验与任意三个取向的当地对数独立性给出满秩。对 p≥257，以 Mihăilescu–Rassias 定理 1 为外部圆分输入，假想解的高度超过式 (5)，三个补因子的重数矩阵有严格对角占优的三列。原余因子再提供一个独立方向。[三个取向、低秩坐标界及高度来源](research/FERMAT_THREE_SHIFTED_LOGS_AND_RANK_FOUR.md)

第二情形的固定比例分支已排除。在原圆分域中保留反共轭对数及其第二个共轭，式 (1) 给全部取向的非零行列式及精确赋值。原余因子与两个补因子的三个奇权读值因而在代数数域上（系数取全部代数数）线性无关。加入第三个补因子后，四个读值的秩至少为三；对固定指数，秩三分支可化为有效有限搜索。两种情形的补因子若共用有理素，式 (5) 给只依赖指数与情形的最大公因子界，并能逐素局部达到。对指数 37 的反相位切片，第二情形恰容许一颗 342 位素数，第一情形为空。[行列式、共同素界与复算](research/FERMAT_ORIENTED_DETERMINANT_AND_COMMON_PRIMES.md)

2026-11-25。初层三条有向差给出同一原余因子理想与三个两两互素的补因子。第一情形的两组交换取向在二层圆分域及圆分单位根扩张中总 Artin 值为一，式 (4a) 还确定模 p⁴ 的配对范数。第二情形在原圆分域中给出两个补因子及其乘积与原理想相等的最后射线层，下一层均检出阶 p；两组与原理想的奇权读值比都必须超越。仍缺从实际素因子取得的矛盾。[有向分解、射线层数与逐素读值](research/FERMAT_ORIENTED_TRACES_AND_RAY_FACTORS.md) · [复算](research/verify_oriented_trace_ray.py)

原两三次域的高层重合分支已排除，任意固定窗口均得到 (1) 的独立三次域与 (3) 的联合不分歧商。两个迹差在费马曲线上同时消失时只给指定尖点；代回整数解，其最大公因理想精确保留原余因子重数，额外因子整除一个只依赖层数与指数的显式常数。连续两层的额外商满足 (16) 的圆分分裂条件。[跨层独立、尖点分类及理想式 (15)–(17)](research/FERMAT_CUBIC_LAYER_INDEPENDENCE_AND_COFACTOR.md)

在第二情形的两个原解指定三次域不同、根式满秩的分支，混合范数 (10) 给出六个支撑明确的互补元。它们新增的五个方向在 \(p\) 上的惯性由一个固定的原圆分射线读值确定。当 \(p\nmid h+r-1\) 时，九个全局方向中最大的处处不分歧子扩张恰有原来的四个方向。[式 (10)–(17)](research/FERMAT_CANONICAL_CUBIC_FROM_LINEAR_ROOTS.md#9-两域之间的范数与第二情形的五个分歧方向)

对同一情形中原坐标素支撑最小的假想解，原线性整数根 \(l_1,l_2,l_3\) 为每个 \(r\ge1\) 指定两个不可约三次式：若可约，约分母就得到同一情形而支撑严格缩小的有理解。不可约时，三个指定范数 (2) 全部支撑在 \(D\Sigma\Pi\) 上。其两组初层三次域的共同分歧素满足仅与 \(p\) 有关的 (7)、(9)。第二情形充分高层还有秩二、指数 \(p^r\) 的不分歧商，秩的有限例外使用 Siegel 定理。底域随层数变化，此处尚无矛盾。[两种情形的共同下降及不可约分支](research/FERMAT_CANONICAL_CUBIC_FROM_LINEAR_ROOTS.md)

第一情形的补因子指定理想 \(\mathfrak C_i\) 在底域扩张 \(K((1-\zeta_p)^{1/p})\) 中的 Artin 值为一。原余因子逐素分裂，补因子目前只有加权乘积结论；局部费马点可实现非分裂单支。两组补因子的公因子另由仅依赖 \(p\) 的整数范数控制，三组没有公共素。[补因子与底域字符](research/FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md) · [分支与结式复核](research/verify_first_case_complement_branches.py)

第一情形的 Hilbert 乘积将完整圆分范数的读值转到侧根支撑及唯一的 \(p\) 处。第二层野符号恰检测另外两组指定余因子的首位差，整塔由式 (6) 的一条对数差控制。每组指定余因子都有非平凡、与该坐标互素的补因子，故单侧读值仍需额外约束。[全局互反与圆分塔](research/FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md) · [整数模幂与对数级数核验](research/verify_first_case_cofactor_digits.py)

第一情形中，三组实际余因子理想上的二层剩余符号满足式 (4)，加权和给出原 Teichmüller 三角形除以 \(p^4\) 后的两位。三点轨道特化为底数二的显式整数同余。在 \(\mathbb Q_p\) 上可任意指定两个余因子单位，第三个由费马等式唯一提升；后续须使用真实整数支撑以超出该局部相容性。[符号读值及局部逆定理](research/FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md) · [局部复核](research/verify_first_case_cofactor_digits.py)

第一情形的三个线性根之和非零、被 \(p^2\) 整除，且绝对值小于最小根绝对值的三倍。故每个坐标都含两颗不同的 \(1\bmod p^2\) 素数，分别位于线性根与非线性余因子；同一侧根比在两支上的阶恰为 \(p,p^2\)。[三根之和、分母与真实剩余符号](research/FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md)

第二情形中两个底域范数的最大公因子除去已定的 \(2,p,I,J\) 部分后，整除仅依赖 \(p\) 的显式行列式；\(p=5\) 的三个候选素均被线性整数根排除。共同多项式的整个分裂域与底域所有有限 Galois \(p\) 扩张交域平凡。[第 1.9 节及证明](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md) · [精确结式与剩余计算](research/verify_second_case_norm_gcd.py)

双侧多项式值的较小赋值恰等于实际重数，故 \(I O_K,\mathfrak J\) 都是共同根域中显式双生成元理想的全重数范数，包括判别式坏素。中间域 \(EK\) 上得到导子恰为 \(pO_{EK}\) 的非零字符，在提升后的实际支撑上逐素为零。根域与底域 \(K\) 的所有阿贝尔 \(p\) 扩张交域平凡，故从此字符得到底域关系仍须新输入。[严格下降第 1.8 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

整数第二情形强制 \(c\) 外两组非空互素因子 \(I,J\)，分别对应 \(-m/v\) 的平凡相位和本原 \(p\) 次相位。两组在同一个 \(p(p-1)\) 次不可约多项式上给出全重数同余。\(J\) 的指定分支与 \(u\) 中分母 \(D\) 的指定分支在模 \(\lambda^{(h-1)(p-1)-1}\) 的反共轭射线类中互逆。[严格下降手稿第 1.7 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

对任意整数第二情形起点，令 \(D\) 为 \(u\) 中满足 \(\operatorname{ord}_\ell(-m/v)=p\) 的全部素数幂之积。三个线性整数根给出 \(D>p^{2h-2}/(3p+2)\)，与首步是否开根无关。\(D\) 是有理数 \(p(m+v)/n\) 的既约分母。仍需利用这些完全分裂素处的实际相位控制全局比值类。[严格下降手稿第 1.6 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md) · [局部恒等式复核](research/verify_second_case_side_sum_denominator.py)

整数第二情形的首步开根现已推出：对 \(p\ge7\)，\(u\) 至少含三颗模 \(p\) 为奇数阶的不同素数；对 \(p\ge11\)，其个数 \(s\) 还满足 \((p-1)/2\le3\cdot4^s\)。依据是全部后继范数的下一位由同一个三次方程控制，重复标签至多三个。一般谱的首步存在性仍待证明。[严格下降第 1.5 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md) · [整数卷积复核](research/verify_first_successor_trace_fibers.py)

对 \(p\ge7\)，整数首步开根强制 \(u\) 至少含两颗模 \(p\) 为奇数阶的不同有理素数。实圆分迹给出后继范数不同取值数的可计算下界；整数态的比值类谱若有非平凡作用核，轨道范数即强制首步，故上述素因子条件直接适用。[严格下降手稿第 1.4 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

整数首步开根还强制全部后继非高因子同时满足 (4d)–(4e)。各范数平方根 \(d_k\) 由同一批奇数阶素理想分配而来，\(R<d_k^p<pR\)，且 \(d_k^p\equiv R\pmod{p^E}\)，其中 \(E=\lceil(2((2gh-1)p-g)-1)/g\rceil\)、\(g=(p-1)/2\)。当可用素理想数恰为 \(g\) 时，可直接用 \(u\) 的各个有理素数幂检验这组约束。[严格下降手稿第 1.3 节](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

始于 2026-11-04，整理于 2026-11-24。本文保存基础证明和当前依赖入口，两种情形仍各有一般非正则分支待闭合。

第二情形从整数起点成功下降一次，就同时受到实范数不等式 (4b) 和高因子中有理素数分解型上界 (4c) 的限制。两式均允许非主理想出现在后继状态。[推导及精确界](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

目标是用圆分域、理想类和下降覆盖所有指数。下文列明所用标准定理及外部有限计算，证明链不用任何已有的完整费马大定理证明。接手请从交接稿（历史工作笔记）及[动态问题清单](OPEN_PROBLEMS.md#live-checklist)开始。

</details>

<a id="proof-start"></a>

## 1. 指数约化与指数 4 的封闭证明

若奇素数 p 整除 n，则 n 次方的反例给出 p 次方的反例；若 n>2 没有奇素因子，则 4 整除 n。故只需排除指数 4 与所有奇素数。

更强地，x^4+y^4=z^2 没有正整数解。反设有解，取 z 最小的解，约去公因子后 x,y 互素。两者不能同为奇数（模 16），故交换后可设 x 奇、y 偶。由本原勾股数组参数式，

    x²=m²−n²，y²=2mn，z=m²+n²，gcd(m,n)=1。

m,n 异奇偶；若 m 偶、n 奇，则 x²≡−1 (mod 4)，矛盾。因此 m 奇、n 偶。由 (y/2)²=m(n/2) 及两因子互素，存在正整数 a,b 使

    m=a²，n=2b²。

于是 x²+(2b²)²=a^4，且 gcd(x,2b²)=1。再次用本原勾股数组参数式，得到互素正整数 r,s：

    x=r²−s²，2b²=2rs，a²=r²+s²。

rs=b² 和互素性推出 r=c²、s=d²。因此 c^4+d^4=a² 是另一个正整数解，而 a<z=a^4+4b^4，与最小性矛盾。证毕。

指数 \(3\) 已分两种情形闭合。第一情形见第 4 节的模 \(9\) 推导。第二情形在 Eisenstein 整数环中用范数 Euclidean 性和六个单位核实圆分下降所需的 (I)、(U)，继而严格降低下降指数。该分支不需 (H)。[指数 3 的下降及其前提](research/SECOND_CASE_DESCENT.md#5-指数-3-可以不用-h)

## 2. 圆分域基础与记号

p 为奇素数，ζ 为本原 p 次单位根，K=Q(ζ)，O=Z[ζ]，λ=1−ζ，l=(λ)。素理想赋值规范为 \(v_{\mathfrak l}(\lambda)=1\)。

基本事实：O 是 K 的整数环；(p)=l^(p−1)；O/l=F_p；对 j=1,…,p−1，1−ζ^j 与 λ 相伴。后一点可由几何级数及 j 在模 p 意义下的乘法逆元证明；再由 p=∏(1−ζ^j) 得到分歧公式。

设 x^p+y^p=z^p 为本原非零整数解。由于 p 为奇数，可交换变量并改变符号。各变量两两互素。

## 3. 第一情形：理想分解【已证明】

设 p 不整除 xyz。因式分解给出

    ∏_{j=0}^{p−1}(x+ζ^j y)=z^p。

这些因子生成的理想两两互素：共同素理想 q 必须整除 y(ζ^i−ζ^j)。若 q 整除 y，则也整除 x，与互素性矛盾；否则 q=l。但 x+ζ^j y 模 l 等于 x+y，而 x+y≡z (mod p) 非零，仍矛盾。

由理想唯一分解，存在整数理想 a_j 使

    (x+ζ^j y)=a_j^p。

特别地，[a_j] 属于 Cl(K)[p]。

## 4. 第一情形的元素提升排除定理【已证明】

若 \(p\ge5\) 且存在第一情形的本原解，则对三个有序对 \((x,y),(x,-z),(y,-z)\)，任意两组的 \(j=1\) 根理想都不能同时主化。故至少两组的 \(j=1\) 根理想非主。

先研究一个有序对：若 a_1=(t)，则

    x+ζy=u t^p，u∈O×，t∈O。

单位 u/共轭(u) 的每个复嵌入都有绝对值 1，所以由 Kronecker 判据它是单位根。K 的单位根为 ±ζ^k。再模 l，u 与共轭(u) 同余且不为零，故负号不可能，得到

    u/共轭(u)=ζ^k。

写 t=∑_{i=0}^{p−2} b_i ζ^i。模 pO 的 p 次幂运算给出

    t^p≡∑b_i≡共轭(t)^p (mod pO)。

因此

    x+yζ≡ζ^k(x+yζ^(−1)) (mod pO)。                 (A)

把所有指数约为 0,…,p−1，并在 F_p[T] 中定义

    P(T)=x+yT−xT^k−yT^{k−1}，

其中指数模 p 约化。由 (A)，Φ_p(T) 整除 P(T)，且 deg P≤p−1。因此 P 是 Φ_p 的常数倍。但 P 至多有四个非零系数，而 Φ_p=1+T+…+T^(p−1) 有 p≥5 个非零系数，故这个常数只能为零。

由于 x,y 模 p 均非零，等式 x+yT=xT^k+yT^(k−1) 的两边支集必须相等：

    {0,1}={k,k−1}。

对奇 p 唯一可能为 k=1，从而 x≡y (mod p)。

因此一组主化迫使该有序对的两个输入模 \(p\) 相等。任取两组，只要都主化，这两条同余就将 \(x,y,-z\) 三项连成同一个非零余数。由原方程 \(x+y-z\equiv0\bmod p\) 得 \(3x\equiv0\bmod p\)，与 \(p\ge5\) 矛盾。

推论：若 Cl(K)[p]=0，则不存在第一情形反例。p=3 的第一情形由模 9 立刻排除，因为非 3 倍数的立方仅为 ±1，而三个这样的带符号立方和不能为 0 (mod 9)。

### 4.1 单个主化所强迫的额外条件【已证明】

若 p≥5，且一个第一情形反例满足 a(x,y) 为主理想，则不仅 x≡y (mod p)，还必须有

    2^(p−1)≡1 (mod p²)。                            (W)

证明：由 x≡y (mod p)，二项式展开得 y^p≡x^p (mod p²)。原方程模 p 给出 z≡2x (mod p)，故同样 z^p≡(2x)^p (mod p²)。于是

    2x^p≡2^p x^p (mod p²)。

因 p 不整除 2x，可约去 2x^p，得到 (W)。证毕。

所以，对于不满足 (W) 的 p，假想第一情形反例的三个对应理想全部非主，而不只是至少一个非主。这是一项可用的必要条件，不是完整反证。这个推导也不主张文献上的新颖性。

例如直接整数模运算给出 2^36≡38 (mod 37²)，所以 p=37 不满足 (W)。这迫使假想反例产生非零 37 阶理想类，但 Q(ζ_37) 的类群恰好允许这种障碍存在，因此不能在这里宣称矛盾。

<a id="first-case-rank-threshold"></a>

**第一情形剩余的相对类秩。** 记 \(r^-=\dim_{\mathbf F_p}A^-\)。Eichler 定理给出，第一情形反例必有 \(r^->\lfloor\sqrt{p+1}-3/2\rfloor\)。因此每个已证的指数下界 \(p\ge B\) 都给出
\[
 r^-\ge 1+\left\lfloor\sqrt{B+1}-\tfrac32\right\rfloor .
\]
采用 Dorais–Klyve 的已发表筛界 \(B=6.7\cdot10^{15}\)，由底数三的费马商排除两颗例外，得 \(r^-\ge81\,853\,527\)。采用本稿整数证书 (7) 的 \(B=1890497025391940893463742561400970\)，得 \(r^-\ge43\,479\,846\,197\,887\,370\)。设 \(m\) 为相应秩下界减一，两次取整均由 \((2m+3)^2\le4(B+1)<(2m+5)^2\) 核对。因 \(r^-\le r\)，较小的总秩也一并排除。[Eichler 定理 3.14](https://arxiv.org/pdf/1103.4458#page=24) · [Dorais–Klyve 的筛](https://cs.uwaterloo.ca/journals/JIS/VOL14/Klyve/klyve3.pdf) · [两颗例外](research/FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md) · [项目整数证书 §6](research/FIRST_CASE_THREE_ORDERS_AND_GENERALIZED_WIEFERICH_BASES.md)

**不同的不规则指标。** 写 \(i(p)=\#\{2\le k\le p-3:\ k\ {\rm 偶},\ p\mid\operatorname{num} B_k\}\)。Gras 在定理 3.14 脚注 12 指明同一判据对 \(i(p)\) 成立。证明中用到的循环 Galois 模由一个共轭轨道生成，每个字符至多占一维，故所得下界计数不同的负权。于是上述 \(81\,853\,527\) 和 \(43\,479\,846\,197\,887\,370\) 分别也是两组输入下第一情形反例所需的不同不规则指标数下界，无需 Vandiver。对一般六点轨道，项目还有依赖轨道类型的更强界。一般第一情形仍需在同一实际轨道的首个坏分母排除承载非零导数的向量。[Gras，定理 3.14 与脚注 12](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24) · [非二次六点轨道](research/FIRST_CASE_FULL_THREE_ORBIT_RANK.md) · [实际首败定理](research/FIRST_CASE_NONRESONANT_PRIME_BASES_AND_UNCONDITIONAL_FIRST_FAILURE.md)

两项具体数值也可独立从手稿已有的单轨道定理读出。对这两个 \(B\) 分别取上述数为 \(n\)，则 \(n(n+1)\le B-1\)。手稿在一个共轭轨道中给出 \(n\) 个独立负类，循环轨道的每个字符只出现一次，Herbrand 的必要方向把它们计入 \(i(p)\)。[单轨道定理及相位处理](research/FIRST_CASE_ORBIT_RANK.md)

## 5. 第二情形：精确剥离分歧因子【已证明】

经带符号重排，可设 p|z、p 不整除 xy。记 r=v_p(z)≥1，α_j=x+ζ^j y。

有 p|x+y。对 j=1,…,p−1，

    α_j=(x+y)−y(1−ζ^j)，

右侧两项的 l 赋值分别至少 p−1 和恰好 1，故 v_l(α_j)=1。

对总乘积取 l 赋值：

    (p−1)v_p(x+y)+(p−1)=p(p−1)r，

所以

    v_p(x+y)=pr−1。                                (B)

在 l 以外，不同 α_j 的理想没有共同素因子（用第 3 节同样的作差论证），所以每个其他素理想的指数都为 p 的倍数。因此存在整数理想 b_j，满足

    (α_j)=l b_j^p                    (0≤j≤p−1)，
    v_l(b_j)=0                       (j≥1)，
    v_l(b_0)=(p−1)r−1。

其中最后一个赋值非负，且 1+p((p−1)r−1)=p(p−1)r−(p−1)，与 (B) 完全一致。

由于 l 主，所有 [b_j] 都属于 Cl(K)[p]。对 j≥1，σ_j(ζ)=ζ^j 给出 b_j=σ_j(b_1)，所以这些类来自同一 Galois 轨道。

正则素数的第二情形在专题中由 (I)、(U) 接通下降，\(p=3\) 则用上文所指的直接核验。对于 \(p\ge5\) 的一般整数起点，\(r\ge1\) 是这里理想分解的输入。三组原商式和素因子同余进一步给 \(r\ge3\)，该加强用于原整数起点。[正则下降](research/SECOND_CASE_DESCENT.md) · [整数起点的深度 \(r\ge3\)](research/SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#1-整数输入与第一层投影)

### 5.1 高坐标的赋值至少为四时，中央余因子的根深上界

设 \(p\ge5\)、\(h=v_p(c)\ge4\)，并记 \(R^p=(a^p+b^p)/(p(a+b))\)。已证明 \(R\) 不能是整数 \(p^{h-3}\) 次幂。比较多个中央开根在原指定素的商，可保留除去 \(p^{h-3}\) 后的重数。伯努利递推把这些商的零值组合为同一中央理想上已有的非零值，得到矛盾。所用类群输入只有 Herbrand 的必要方向与权重零分量的初等消失。特别地，深度四的候选解必须有一颗中央非高素的重数不被 \(p\) 整除。[分支证明与计算复核](research/SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md)

### 5.2 深度四的共同驯坐标

当 \(h=4\) 时，为 \(U=m/v\) 选取在 \(p\) 处分裂的二阶字符。在保留原赋值及完整低层字符时，升到模 \(p^3\) 会受到原有理素的驯惯性约束。若原素都容许提升，则在 \(p\) 处对 \(\zeta_p\) 的值恰为 \(2(p-1)p^2(c/p^4)/a\bmod p^3\)。该量也由中央二阶字符和两侧根理想的乘积给出。此处仅用类群的两个已知消失权重，仍缺由原整数等式推出矛盾的整体关系。[共同驯射线坐标及第三层分歧](research/SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md)

原中央权重一根式 \(T_c\) 形成的循环扩张 \(K(T_c^{1/p})/K\) 消去这些原素的局部阻断。指定惯性的全局升阶只需检验新域权重一类群中长度大于一的循环因子。若升阶存在，非零下降差仍须用原整数关系处理。[原中央换域与类群泛函](research/SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md)

把升阶泛函写成固定类上的 \(\Psi\) 后，所需因子长度下界进一步成为 \(p-1\)。原中央分歧素给出逐素矩阵，能确定长度一因子的数量。若下降差可由有理根式读出，则原侧理想的贡献只来自惰性素。一般情形仍须在实际素因子重数上取得独立矛盾。[中央属矩阵与范数位](research/SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md)

用原中央导子的二阶循环扩张可以选出范数单位类，完整属矩阵与 \(\Psi\) 在固定类上的值均可在原支撑上计算。若只有一个中央重数非 \(p\) 倍，唯一因子是否达到长度 \(p-1\) 由圆分周期模 \(p^2\) 决定，该因子上的消失由浅部的原重数剩余和决定。指定提升是否存在因而可直接检验，尚需证明这些算术情形与费马关系不相容。[二阶循环提升与显式判据](research/SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md)

实子域的反射公式把长因子与实虚拟单位的对数核联系起来。完整属矩阵只留一个方向时，同样可由实际导子的圆分周期判断该方向及第三层提升，无须知道有效中央素的个数或求完整类群。若留下多个方向，可用更深的周期必要条件筛除长因子。满足中央导子与 \(p\) 分裂条件的辅助域确有长因子，故需要原费马整数关系进一步约束。[中央反射与长因子判据](research/SECOND_CASE_CENTRAL_REFLECTION_AND_LONG_FACTOR.md)

若存在保留原惯性及完整二阶字符的第三层提升，中央原根理想的保范数提升具有一个完整的对数读数。单有效素的短因子还可利用实圆分周期把原两侧的部分下降差写成指定单位的剩余。由这些群环及范数公式还未得到约束原分支剩余和的独立矛盾。[原理想的第三位与实范数下降](research/SECOND_CASE_THIRD_VALUES_AND_REAL_NORM_DESCENT.md)

单有效中央素的短因子也可用模 \(\lambda^2\) 的射线扩张直接读取。保范数的原侧理想乘 \(p\) 得主元后，次高共轭差只取决于其在相邻两个 \(p\) 分支的角分量差。长度二时允许惰性重数不能被 \(p\) 整除，所得公式多一个由原惰性部分计算的修正。由原整数幂构造的共同侧开根域只给出角分量总和，辅助数域的精确局部检验证实角差仍可变化。[两侧角分量与保分支转移](research/SECOND_CASE_SIDE_ANGULAR_RAY_AND_BRANCH_TRANSFER.md)

允许更深的 \(p\) 处分歧时，单有效素短因子的角差字符可能停在模 \(p^2\)，也可能从模数 \(\lambda^{2p}\) 起逐层升阶。两种情况由实际中央支撑的加权和区分。Gauss 和的局部值非零时，\(R\) 还必须含重数精确被 \(p\) 整除、且 \(p\) 的剩余符号非零的素因子。多个有效素时，可无限提升的部分仍由一个循环商控制。[野射线升阶及原重数约束](research/SECOND_CASE_CENTRAL_WILD_RAY_GROWTH.md)

只有一个有效素时，分出各权重的规范因子后，原重数必须同时满足由该素的 Gauss 阶乘符号给出的同余。该条件排除了此前的长因子辅助导子 \(989251\)。互补权重还把原两侧乘积在中央非有效支撑上的符号和转到有效素。深度四仍缺该素上的二阶侧字符限制。[单有效中央素的 Gauss 相容性](research/SECOND_CASE_SINGLE_EFFECTIVE_GAUSS_COMPATIBILITY.md)

在单有效中央素处，原整数分解把二阶侧字符转到两个非高侧余因子，并将其 \(p\) 倍重数部分化成有理对数。若有效侧素均在第三圆分层分裂，中央有效素上 \(v\) 的二阶符号只读三组有效支撑。单有效侧素须另过二阶剩余和 Gauss 首位检验。一般情形仍需要原全局商等式给这些量施加独立约束。[二阶侧字符向有效素的转移](research/SECOND_CASE_EFFECTIVE_SIDE_GAUSS_TRANSFER.md)

在正则互补权重中，三组原根理想的深有效侧支撑受二阶跨素互反约束。Jacobi 和可直接在底域逐素复算奇权重规范因子的第二位。反向关系只读侧余因子中重数恰被一层 \(p\) 整除的部分，并可与固定圆分塔的有效侧值相接。仍需排除加权抵消及浅素相位所允许的原整数配置。[二阶跨素关系与计算](research/SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md)

三组余因子比值另给有效数据的 \(p^2\) 次剩余。任两组有效素全深时，两条加权式确定原 \(Z_X\) 的首个有理对数位及 \(g=(c/p^4)/a\)，并将有效中央二阶侧值化为有效数据。若仅一组含浅素，可以恢复一个实际根比相位和。在中央全深时，还可以读取一个浅侧的中央主元相位和。与剩余的原整数配置联立排除是留待闭合的步骤。[三个有效对数及浅素相位](research/SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md)

互补权重的逐素互反还将偶符号化为奇 Gauss 矩阵的转置。对角及异组的合并条件适用于任意浅有效支撑。某侧恰有两个浅有效素时，可由正反两行确定底域标签的比，并结合权重一行限制重数。上层选支及最终排除仍需原整数全局关系。[浅有效素的逐素互反与秩条件](research/SECOND_CASE_GAUSS_TRANSPOSE_AT_SHALLOW_PRIMES.md)

原费马曲线的显式线性尖点根给出任意浅配置上的三组奇主元相位关系，且在自组归一到 \(m,v,n\) 的实际整数剩余。两侧固定圆分塔的联合 \(V_2\) 值首深度为 \(2h-1\)。读到这些精度后，仍须用整数商式约束指定非有效符号和实际根比。[线性尖点根与三组相位](research/SECOND_CASE_LINEAR_CUSP_PHASE_COUPLING.md)

合并线性与二次尖点的精确首项后，三组二阶式可消去实际整数根。类群只需指定权重 \(p-3\) 就能分出共用的二次主元，单位选择误差在三行共用一个参数。非有效部分缩为原重数恰含一层 \(p\) 的素上的固定单位根符号。一般深度四仍需从真实整数商式排除这些符号与已知非零位的相容性。[二次尖点首项与固定单位修正](research/SECOND_CASE_QUADRATIC_CUSP_FIXED_CORRECTION.md)

两侧真实根 \(n/M_D\) 和中央 \(n^2/(mv)\) 给出两个实圆分底数。若中央有效素全深且二次主元的单位规范已确定，第四圆分位由式 (4) 求出，只另读中央第一非有效层上的一个固定符号。两侧底数的第三位检测 \(Q_P\)，中央底数的同层修正失去这一分量。Chebotarev 分离定理限制了可用的逐素检验。两侧非零值可由式 (10)–(11) 保重数地转移到由 \(a+b\) 决定的实际余因子，仍待证明其全局矛盾。升阶使用的圆分字符须注明所选范数列，式 (7) 算出同底值改变规范的误差。[三组实根与权重一缺口](research/SECOND_CASE_REAL_NORM_DIGIT_AND_WEIGHT_ONE_OBSTRUCTION.md)

两侧线性余因子的非尖点在同一个次数与 \(p\) 互素的分裂域内标记。普通 Kummer 值有全局矩阵零和，权重一无挠值则在每个非尖点分支的 \(p^{h-2}\) 位非零。扣除有理范数后，两侧同标签的差首见于 \(p^{3h-2}\)。有限分支开根对该权重一循环塔的交域只有首层，在同一个 \(a+b\) 的三条整数幂下也能同时实现两侧指定局部值。一般第二情形仍须用原商式确定实际支撑的整体限制。[两侧线性余因子的分支互反](research/SECOND_CASE_SIDE_LINEAR_BRANCH_RECIPROCITY.md)

令 \(R=-c/n,\ n^p=p(a+b)\)。对每个固定非尖点 \(\alpha\)，由 \(Q_D^\alpha=(D+c)^{p-1}-(H_0/C_\alpha^p)R^p\) 生成的两条主理想在固定坏素外互素，各自精确保留指定线性分支的重数。对 \(h=v_p(c)\ge4\)，完整两侧范数的权重一 Artin 差首见于 \(p^{h+1}\)。当 \(h=4\)，模 \(p^5\) 的指定分支差必须由余下支撑逐位抵消。单个非尖点的两条自然开根与权重一循环塔相离，逐素选根容许首位非零。还需独立约束余下支撑及固定坏素的带权值。[中央余因子在两侧指定分支上的范数](research/SECOND_CASE_CENTRAL_COFACTOR_BRANCH_NORMS.md)

中央范数是 \(p\) 条整数相位乘积式中的零相位。对固定非尖点，每个相位的余除子差在模 \(p^h\) 下与零相位相同，在 \(p^{h-2}\) 恰有首位，且下一位的相位差由 (5a) 给出。合并 \(p\) 个相位损失一位。全部两侧、相位及非尖点组合的主理想在固定坏素外两两互素。完整固定纤维在 \(p\) 处的野惯性为 \((\mathbb Z/p)^{p-2}\)，上断点为 1。全域取理想范数至少丢 \(p-2\) 位，实际一次素上按根转移保留原重数。还缺一次素余项的独立整体关系。[中央余因子的全相位分解与剩余纤维](research/SECOND_CASE_CENTRAL_COFACTOR_PHASES_AND_FIBRE.md)

各相位由原 \(X_{D,i}=D+\zeta^iF\) 给出同一个次数 \(p\) 的范数域，截线和中央余因子分别是域内两个线性元的范数。余除子保留坏素的完整权重，普通类下降只读一个提升的 \(J_D\) 坐标。双方配对的圆分分裂代价逐素精确可判，全部相位合用时只有指定的中央偶权重类与单位坐标决定首层。普通范数条件即使全部成立也至多控制 \(F_P\) 的首位。深度四的第三位仍需独立的射线或整体整数约束。[相位范数及实际坐标](research/SECOND_CASE_PHASE_NORM_AND_CENTRAL_COORDINATES.md)

## 6. 当前真正未解决的部分

<a id="common-denominator-global-obstruction"></a>

### 共同分母怎样约束一般指数的首根

设 \(g=(p-1)/2,\ X=a^2\in(\mathbf F_p^\times)^2,\ x_X=(2-\zeta_p^a-\zeta_p^{-a})^{-1}\)，\(t=AB/(A+B)^2\)。把 \([x_X-t]\) 减去所有标签的平均值，得到 \(U_X=\sum_{\ell=1}^{g-1}X^\ell u_\ell\)。要在第二情形严格下降，只须在同一个实际态中找到 \(X\ne Y\) 使 \(U_X=U_Y\)。令 \(d=A^p+B^p,\ \theta_{2h}=e_{2h}[1-\zeta_p]\)。沿每个分母把逐边杯积相加，由 \(\prod_X(x_X-t)=d/(p(A+B)^p)\) 和字符正交性得到
\[
 [d]\smile u_m=-\sum_{\ell=m+1}^{g-1}
 \binom{2(g+m-\ell)}{2(g-\ell)}u_\ell\smile\theta_{2(g+m-\ell)}
 \qquad(1\le m<g).
\]
这些行给出只靠交错性和去平均即可消去二次项的全部标量线性组合。原整数点有 \([d]=0\)；同一公式在每个规范实后继仍成立，并保留其实际的 \([d]\)。[逐行推导及完备性](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#common-denominator-linear-part)

在平衡整数边 \(p\mid A+B\)，诸 \(u_\ell\) 是同一个不分歧根式 \(w=U_1\) 的特征分量。上述线性条件等价于 \(w\) 属于一个显式交替型的根基。若根基是一条直线且其生成元的共轭标签全异，把其倍数代回原方程，所有分母必须给出同一个非零比例。若 \(g\) 是素数且不分歧实根式空间为奇维，交替型一定留下标签全异的候选，此时必须使用余下的方程。[交替型、稳定子及共同比例判据](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#alternating-form-at-the-integer-start)

**两个实际特征的结论。** 若平衡整数边恰有两个非零分量 \(u_r,u_s\)，其中 \(3\le r<s,\ r+s\le g+1\)，则
\[
 u_r\smile\theta_{2s}=u_s\smile\theta_{2r}=u_r\smile u_s=0 .
\]
在权 \(2(r+s)\) 的边方程中，比较标签的一次、二次系数；所得两列的系数比之差为 \((2s-2r)(2r+2s-5)/12\ne0\bmod p\)。这迫使前两杯积同时消失，再由 \(X^r\ne X^s\) 作为字符得到第三项。结论允许整个不分歧根式空间有任意维数。[证明及三项所属的类群分量](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#two-weight-cup-vanishing)

<a id="fixed-edge-strict-cup-descent"></a>

**一个固定类域中的全局障碍【本稿推导】。** 对 \(p\ge7\)，令 \(R\) 是处处不分歧的实根式空间，\(E=[x_2-x_1]-2[p]\)。假想第二情形整数解必给出
\[
 0\ne u\in R,\quad \rho\in R,\qquad
 \widetilde{\chi_u}\smile\chi_{E+\rho}=0\quad\text{于 } H_c^2(G_{K,S},\mathbf F_p).
\]
波浪号保留野处分裂条件。证明只沿标签对 \((2,1)\) 下降。该对若始终有根，根理想的素支撑便无限严格缩小。故考察它第一次无根的实态。沿途 \([d]=\nu E+\eta,\ \nu\in\mathbf F_p,\ \eta\in R\)，而该对补数的类为 \((1+2\nu)E+2\eta-U_1\)。当 \(1+2\nu\ne0\)，逐边补数公式给出上式；当 \(1+2\nu=0\)，有 \(\nu\ne0\)，改用三角式中最高非零系数的那一行。这里能保留紧支撑，是因为每个可达态的商曲线点差 \([P-O]\) 均在野处可被 \(p\) 整除。因而只须判定一个固定线性映射：把 \(u\mapsto\widetilde{\chi_u}\smile\chi_E\) 的值模去由 \(\widetilde{\chi_v}\smile\chi_w,\ v,w\in R\) 张成的空间。若所得映射单射，即导出矛盾。[野处整除性](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#strict-local-divisibility-and-horizontal-differences) · [固定边证明与两项系数](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#fixed-edge-class-field-obstruction)

上述杯积条件也等价于较大固定类域 \(K(\sqrt[p]E,\sqrt[p]R)\) 上的一个秩二交换子条件。[等价证明](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#rank-two-wild-commutator)

<a id="one-field-second-case"></a>

**把整个下降放在同一个次数 \(p\) 的域检验【本稿推导】。** 取 \(K=\mathbf Q(\zeta_p),\ F=K^+,\ g=(p-1)/2\)，令 \(\epsilon=(x_2-x_1)\kappa^p/p^2,\ Q=K(\sqrt[p]\epsilon)\)。对 \(p\ge7\)，第二情形反例必使 \(Q\) 具有一项特定的算术性质：或者存在处处不分歧、在 \(p\) 上全分裂的 \(\mathrm{UT}_3(\mathbf F_p)\) 扩张，或者 \(\mathrm{Gal}(Q/K)\) 的生成元 \(\tau\) 在 \(\mathrm{Cl}(\mathcal O_Q[1/p])/p\) 上满足 \((\tau-1)^2\ne0\)。证明把首次无根态的实际点投到三分支费马商上，利用野处的整除深度保留三层 Kummer 信息。若第一项不成立，还必有 \(d\equiv\epsilon^g\bmod F^{\times p}\)，且实际范数比 \(q=n_2/n_1\) 与 \(q-1\) 全局幂类共线。[定理及证明](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#one-cyclic-field-at-the-resonant-step)

在后一分支，固定曲线 \(S^2=\epsilon^{2g}-4t^p\) 上同一个点的第 \(j\) 个特征积分赋值为 \((p-2j)M_0\)，其中 \(M_0\ge g^2\)。若能在式 (35) 的精度下，从式 (36) 指定的全局分量排除末坐标轴，即可排除该分支。[共振点与式 (33)–(36)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#real-multiplication-log-test)

<a id="consecutive-real-roots-and-class-groups"></a>

**连续开根迫使同一雅可比上出现独立点【本稿推导】。** 固定分母对 \((2,1)\)，令 \(x_i=(2-\zeta_p^i-\zeta_p^{-i})^{-1}\)、\(N_i(H)=1-H+x_iH^2\)，取曲线 \(y^p=N_2(H)/N_1(H)\) 的雅可比 \(J\)。令 \(b(n)=\#\{2^m\bmod g:0\le m<n\}\)。前 \(n\) 步开根若都成功，在这些步骤给出的点中有 \(b(n)\) 个点与基点 \((0,1)\) 之差在 \(J(F)\otimes\mathbf Q\) 中对实乘域 \(F\) 线性独立。证明用到了整段链来自同一对初始坐标。第 \(m\) 步的深度决定了对数向量模野素的首项，它在平方子群上的特征恰为 \(x\mapsto x^{2^m-1}\)。特别地，令 \(d_2=\operatorname{ord}_p(2)\)。到达首次可能的共振至少要先成功 \(d_2-1\) 步，故 \(\dim_F(J(F)\otimes\mathbf Q)\ge b(d_2-1)\ge\lfloor\log_2g\rfloor+1\)。记第 \(m\) 步的深度为 \(s_m\)。再利用同一实乘特征的第二个微分，首项赋值由 \(s_m\) 增至 \(3s_m\)，因而可区分一部分重复的剩余类。式 (41a) 给出显式的 \(\beta(n)\ge b(n)\)，并证明最早的 \(\beta(n)\) 个点差全部独立。[固定曲线、独立性及赋值证明 (37)–(41a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#successive-roots-on-one-curve)

对这条连续根路线，若 \(\dim_{\mathbf F_p}\mathrm{Sel}_{\pi}(J/K)<2+\beta(d_2-1)\)，即可排除首次共振。若首次失败更早，式 (44) 给出两个实际根式类或标记普通类群所须满足的条件。[较早的失败 (43)–(44)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#complement-at-persistent-primes) · [野素处的维数公式 (45)–(47)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#wild-character-projection)

<a id="integral-point-wild-division"></a>

**整数起点给出的全局必要条件【本稿推导】。** 设 \(p\ge23\)，且 \(a^p+b^p=c^p\) 为第二情形的本原整数解，取 \(p\mid c\)。记 \(K=\mathbf Q(\zeta_p)\)、\(q=n_2/n_1\)、\(d=v_p(a+b)=p v_p(c)-1\)。在以实际 \(q\) 扭曲的曲线上，原坐标给出一个 \(K^+\) 上的除子类 \(D\)。它在 \(K\) 的唯一野完成处可除以 \(p^{d-1}\)。局部除点的两个函数值 \(f_1,f_2\) 有一个组合 \(f_1/f_2^2\)，给出非零的不分歧局部幂类。野素为主理想，所以处处不分歧的全局阿贝尔扩张必在此分裂。除点的挠点歧义也来自全局，故 \(D\notin p^{d-1}J_q(K)\)。取最后一个全局除点就得到一对不全为零的普通类群字符 \(u=(u_1,u_2)\)。全部论证在第一次尝试开根之前成立。[除子、局部赋值和挠点 (48)–(53)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#integral-tangent-and-the-strict-cup-map)

保留野素信息给出每对分母的必要条件 (54)。不同范数比的字符都来自 (58) 的同一个参数，但各对标签的核向量可以不同。式 (60) 把检验写成同一对分母要同时生成两个普通类群分量的问题。普通类群的 \(p\)-秩为一时，忘掉野素信息后的式 (49) 恒成立。[野素直线 (54)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#wild-boundary-of-the-division-point) · [两分量的理想类条件 (60)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#ordinary-class-generation-at-the-integral-point)

<a id="full-orbit-second-case"></a>

总秩 \(r=\dim_{\mathbf F_p}(\operatorname{Cl}(K)/p\operatorname{Cl}(K))\) 至多五时，两种情形均由六方向定理及第一情形的类秩界覆盖。秩二另有独立杯积证明。式 (55) 给出另一条充分判据。一般剩余分支须有 \(r\ge6\)。[六方向定理](research/FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [秩二证明](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

**全部分母的一个实根和一个类群字符【本稿推导】。** 取 \(p\ge23,\ I=\{1,\ldots,(p-1)/2\}\)。在第二情形整数起点，取 \(E_i\equiv i^{-2}\bmod p\)、\(\sum_iE_i=0\)。乘积 \(\prod_i n_i^{E_i}\) 在 \(K^+\) 中有 \(p\) 次根。它的幂类为权二，在野素处可开根，在其余素处的赋值均被 \(p\) 整除；Herbrand 定理和 \(B_2=1/6\) 排除了相应的全局不分歧类。这个乘积根给出固定曲线 (61) 的实点。其反变雅可比上的局部除点深度超过全局深度，且所有分母的 Kummer 字符均为 \(u_i=i^{-h}\sigma_i u\)，其中 \(u\) 是同一个非零普通类群字符，\(h\) 是全局整除深度加一模 \(p-1\) 的剩余类。[乘积根、挠点和字符公式 (61)–(64)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#one-character-from-the-full-denominator-orbit)

**当前缺口。** 式 (65) 只需生成普通类群的一个符号部分。对每个 \(h\)，若 \(\Phi_h(W_h)\) 投到符号 \((-1)^{h-1}\) 的类群上满射，就排除了该指数的整个第二情形。式 (66) 给出每个圆分单位配对的精确二项系数。困难在于不同类群权可能被同一个线性组合消去；已有逐权生成定理使用的配对有更大的选择范围。第一情形 \(p\nmid abc\)，没有这里用于整除的深度。[单个符号部分的生成判据](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#one-character-from-the-full-denominator-orbit) · [逐权生成的假设](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) · [第一情形局部计算](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

<a id="rank-six-full-orbit"></a>

**秩六时如何选择式 (65) 的输入【已有两项定理的条件推论】。** 设有第二情形反例，且 \(r=\dim_{\mathbf F_p}A=6\)。记 \(\mathcal C\subset V\) 为 \([1-\zeta_p^a]\) 张成的空间。六方向定理 §4 表明，只要有一个负权的圆分 \(p\)-单位杯积非零，便与该反例矛盾。因此在剩余分支中，任意 \(c,c'\in\mathcal C\) 的杯积投向普通类群 \(A^-\) 都为零。符号取在已去掉 Tate 扭的普通类群上。式 (62) 的各 \(m_{1i}\) 都是 \([t_l]\) 的线性组合，而 \([t_l]=[1-\zeta_p^l]+[1-\zeta_p^{-l}]\in\mathcal C\)。又因 \(\sigma_i^{-1}\) 保持普通类群的正负分解，对每个偶数类 \(h\bmod(p-1)\)，式 (65) 逐项给出
\[
          \operatorname{pr}_{-}\Phi_h(W_h\cap\mathcal C)=0.
\]
秩六候选谱均有 \(A^-\ne0\)。由此，若这一深度仍可能出现，要以 (65) 检测该负号部分，就需要 \(\mathcal C\) 以外的输入。另一条路是用原整数点排除该深度或该谱。这里包括 \(h=0\)，其定义域仍取式 (65) 的超平面。[六方向定理 §4](research/FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [秩六候选谱 §1](research/FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [式 (62)、(65)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#one-character-from-the-full-denominator-orbit)

<a id="rank-six-first-division-and-successor"></a>

**以原根理想决定下一步【本稿推导】。** 在 \(p\ge23\) 的第二情形中央整数边，令 \((\beta_1)=I_1^p,\ Q=\beta_1/\bar\beta_1\)。式 (64) 中 \(j=0\) 当且仅当 \([I_1/\bar I_1]\ne0\) 于 \(\mathrm{Cl}(K)[p]^-\)。此时 \(h=1\)，实际字符 \(u\) 与 \(\chi_Q\) 的 \(\Delta\)-线性包相同，故每个目标权上的字符直线可从原坐标读取。若该理想类为零，取 \(\gamma^p=Q\) 即得固定圆分域 \(K\) 中的范数一后继 \((\gamma,-1)\)。根理想的支撑从 \(\operatorname{Supp}(I_0\prod_{i\ne0} I_i)\) 严格缩到 \(\operatorname{Supp}(I_0)\)。这一步已对整数起点实现，返回实态以及后继的迭代另有条件。[原点字符与判别 (67)–(69)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#first-division-from-the-original-ideal) · [严格步骤 (73)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#norm-one-successor-and-conductor-p-squared)

在总秩六反例的假设下，式 (65) 投向普通权 \(\nu\) 时，完整定义域中只有已占据、异奇偶且 \(s<\nu\) 的源权可能贡献。最小占据权在对应符号的全部 \(h\) 上都收不到像。若原理想类非零，则 \(h=1\) 更要求 \(\nu\ge s+3\)。若某个 \(s\) 只留下一个实际目标，只须检测原点字符在这一项的一个非零 Artin 值。谱表 A、C 型且其奇权 \(\rho<(p-1)/2\) 时，(72) 把这一条件写作原点字符在固定域 \(K(\sqrt[p]{\theta_{p+1-2\rho}})\) 的不动理想类范数上的消失。[完整定义域及范数证明 (70)–(72)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#rank-six-ordered-cup-inputs)

若原理想类为零，在 \((\gamma,-1)\) 上令 \(S_i=(\gamma-\zeta_p^i)/(1-\gamma\zeta_p^i)\in K^+\)。取 \(\eta^p=\zeta_p,\ M=\mathbf Q(\eta)\)，则固定实圆分单位 \(U_i=-(\eta+\zeta_p^i)/(1+\eta\zeta_p^i)\) 的 \((p-1)/2\) 个幂类在 \(M^\times/M^{\times p}\) 线性独立。在每颗 \(\mathfrak q\mid ab\) 上，同一颗延拓素对所有 \(i\) 给出 \(S_i\equiv U_i\) 或同时给出 \(S_i\equiv U_i^{-1}\)，符号由 \(q\mid a\) 或 \(q\mid b\) 决定。在一个实际有理素的全部共轭处，这些 Frobenius 读数的特征只能取自 \(A^-\) 中满足 \(\operatorname{ord}_p(q)\mid\nu\) 的权 \(\nu\)。秩六候选谱至多有两个这样的权。将这些同一延拓素按 \(a,b\) 的原重数组成两份理想，它们的商由实数 \(Z=(\gamma+\eta)/(1+\eta\gamma)\) 生成，范数恰为 \(-a/b\)。式 (77) 还给出两份理想所必须相等的野素射线类群。生成元满足更强的形式限制。令 \(C(x)=(1-x)/(1+x)\)，\(\alpha=C(\eta)C(\zeta_p)\)。原域有根等价于存在 \(t\in F=K^+\)，使 \(Z_t=(1-\alpha t)/(1+\alpha t)\) 满足 \(N_{M^+/F}(Z_t)=-a/b\)。归一化的根给出唯一有正野素赋值的 \(t\)。要从这里得到矛盾，仍须利用原费马方程限制这些参数与实际素支撑，或迫使某个 \(S_i\) 在 \(F\) 开根。这些结论使用第二情形的中央边。[固定单位和逐素条件 (74)–(76)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#norm-one-successor-and-conductor-p-squared) · [射线类与单参数范数方程 (77)–(78)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#original-primes-and-ray-generator)

<a id="cofactor-prime-classes-and-real-return"></a>

**由原余因子判定能否返回实态【本稿推导】。** 仍设 \(p\ge23\) 且 \([I_1/\bar I_1]=0\)。对每个中央非线性余因子 \(R\) 的素因子 \(\ell\)，只取使 \(\zeta_p\equiv-a/b\) 的上素，令这些素的普通类的反变投影张成 \(H_R\subset A^-\)。范数一后继的**全部**归一化因子比 \(B_i/B_j\) 的字符都消去 \(H_R\)。若 \(H_R=A^-\)，全部比值在 \(F\) 有根。若仅差一维，而中央线性因子 \(a+b\) 的非野素类补足这一维，也必能返回实态。由任一判据返回后，支撑都严格小于原整数起点。后一判据无须预先选出开根的标签。[实际素类与两步下降 (79)–(79a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#high-cofactor-and-all-return-ratios)

在秩六的零类分支还可消去延拓素的选择。以 \(s_a^p=b+c,\ s_b^p=a+c\) 定义两侧余因子 \(R_a=|a/s_a|,\ R_b=|b/s_b|\)。只由 \(p\) 决定的非阿贝尔域 \(L\) 必使 \(R_aR_b\) 的每个素因子完全分裂。取权二已给出 \(K\) 上次数 \(p^3\) 的检验。把每个实际素因子恰取一次，所得整数 \(\operatorname{rad}(R_aR_b)\) 是 \(L/\mathbf Q\) 的全局范数，当且仅当这些素全分裂。野处的单位范数条件恰为模 \(p^2\) 等于一。余下要用原方程决定中央素类能否迫使返回，或两侧余因子是否必有一颗素在非阿贝尔层不分裂。上述结论均使用第二情形的整数起点。[分裂及有理范数判据 (80)–(83)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#fixed-nonabelian-field-for-the-side-cofactors)

<a id="common-line-and-order-three-edge"></a>

**整数点上三条边的共同限制【本稿推导】。** 在上述零类分支，令 \(H(D)\) 为整数 \(D\) 的所有素因子在 \(K\) 中的全部上素投到 \(A^-\) 后的张成。三条原实边的归一化范数类都消去 \(H(c)\)。若 \(\dim(A^-/H_R)=1\)，置 \(D_0=|c(a-b)|R_aR_b\)。直接实步与范数一后继的线性、等和二次返回均失败时，\(H(D_0)=H_R\)，且 \(H(D_0a),H(D_0b)\) 至少有一个也等于 \(H_R\)。坐标差处有两标签之比约化为当地幂 \(2\) 或 \(-1\)，而两侧坐标上若各有一颗素检测同一条线，就会给同一对全局系数赋予不同的值。对秩六、\(p\equiv1\bmod3\) 的剩余 A、D 两型，只要 \(H(c)\) 在单重负权 \(-\rho\) 有非零投影，每个阶为三的标签 \(t\) 都给 \(n_t/n_1\in F^{\times p}\)。这允许 \(H_R\) 取任意余维。D 型可检验 \(H(abc)\)，也适用于原反变理想类非零的分支。该步在原实域内严格缩小支撑。后继所需的整点条件仍须验证。[证明 (84)–(85)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#original-support-and-the-common-line) · [指定的实边 (86)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#rank-six-order-three-real-edge)

<a id="rank-six-linear-roots-and-cofactor-splitting"></a>

**秩六原整数点的三个线性根【本稿推导】。** 设第二情形 \(p\ge37\)，普通类群总秩为六。取 \(p(a+b)=(p^H u)^p,\ b+c=s_a^p,\ a+c=s_b^p,\ H=v_p(c)\)，并取 \(R=|c/(p^Hu)|\) 及上文的 \(R_a,R_b\)。三族原复因子在 \(cR_aR_b\) 的每颗上素都是当地 \(p\) 次幂，其变号部分在 \(abc\) 的每颗上素都是当地 \(p\) 次幂。证明在同一颗素上比较全部标签。中央余因子给反射 \(i\mapsto s-i\)，侧余因子给 \(i\mapsto2s-i\)。三个轨道的权至少为四，且至多出现四个不同权，一处重零经反射移到非零点，Vandermonde 行列式随即消去所有当地系数。这涵盖原反变理想类为零和非零的两支。[定义与反射证明 (87)–(88)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#reflection-at-the-original-cofactor-primes)

当 \(p\equiv1\bmod3\) 时，A、D 两型均可在两类分支上使用 (86)。在 A 型，单重负权 \(-\rho\) 对偶于圆分单位的固定根式线 \(\mathbf F_p e_{1+\rho}[1-\zeta]\)。三个非线性余因子的所有上素都在它的扩张 \(T/K\) 中分裂。来自同一坐标的三个权系数在不同线性根上会被迫取不同的三元组，所以 \(|u|,|s_a|,|s_b|\) 至多一项能含有不分裂素。若 \(|u|\) 含有这样的素，三阶标签直接给 \(F\) 中支撑严格较小的实态。另令 \(F_0\) 为 \(K\) 中由复共轭及阶三自同构固定的实子域。其普通 \(p\)-秩为二。若坐标素生成 \(\mathrm{Cl}(F_0)/p\)，则 \(Q=\beta_1/\bar\beta_1\) 在 \(K\) 有根并可严格转到范数一态。两条首步判据的前提仍须由整数点保证，后继仍须有下降边。[三个线性根与范数 (89)–(90)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#three-linear-roots-in-type-a) · [实子域类群判据 (91)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#localized-real-class-group-at-the-original-point)

<a id="rank-six-differences-and-first-division"></a>

**以三个幂差检验秩六的首次除点【本稿推导】。** 在同一第二情形整数点置 \(D_{xy}=(x^p-y^p)/(x-y)\)，\(D_*=D_{ab}D_{ac}D_{bc}\)。总秩六时，三组差商的素因子两两不交，均在 \(abc\) 之外，全部为 \(1\bmod p^2\)。在每颗这样的素上，两个侧边的所有复因子都是当地 \(p\) 次幂。中央差商使两侧的标签多项式相差一次非零平移，侧差商则先给带一次项的反射，再用同一对坐标比较倍号标签。各多项式至多四项，权至少为六，其导数在非零点的重零迫使相关读数全为零。对 \(p\equiv1\bmod3\) 的 A 型，若中央字符在中央差商的某颗素上非零，反射多项式中最高次与低两次的系数已强制 \(v=0\)，故阶三标签直接给 \(n_t/n_1\in F^{\times p}\)。否则中央字符消去三组差商的全部上素。[平移与反射 (92)–(94)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#opposite-sign-cofactor-primes) · [中央字符或严格实步 (95)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#central-difference-character-or-order-three-root)

在 A 型取 \(B=\mathrm{Cl}(\mathcal O_{F_0}[1/(abcD_*)])/p\)，令 \(U,V,W\subset B\) 分别由 \(a-b,b-c,c-a\) 的上素类张成。若阶三实边没有根，中央字符 \(\chi_Q\) 经过 \(B/(U+(V\cap W))\)。此商为零即能首次除点，得到支撑严格较小的范数一态。特别在一维 \(B\) 中，\(V,W\) 各自非零便足够。若只有其中一组非零且 \(U=0\)，则可开出相应侧边的共轭比及三因子乘积的共轭比。余下坐标差按这最后一个根分成 \(p\) 份，各份保留原重数，理想范数在 \(B\) 中分别为零。在 \(\rho<(p-1)/2\) 时，(72) 的固定范数像还可消去 (96) 的余商。三差提供的线性关系已穷尽，全局证明仍需原整数点供给额外的类群信息或使某一份带重理想违反约束。[实子域商 (96)–(97)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#difference-prime-spans-and-first-division) · [一维分支的实际根与理想 (98)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#one-residual-difference-and-its-weighted-ideals)

<a id="rank-six-fixed-norms-at-one-coordinate-difference"></a>

**同一个固定扩张中的范数与首次除点【本稿推导】。** 继续取秩六 A 型、\(p\equiv1\bmod3,\ \rho<(p-1)/2\)，假设阶三实边无根。在 (72) 的次数 \(p\) 扩张 \(L=K(\sqrt[p]{\theta_{p+1-2\rho}})\) 中，\(abR\,D_*(b-c)(c-a)\) 的每颗 \(K\) 上素分裂。理由是这些素上的函数 \(h\mapsto\psi(1-\zeta^h)\) 可从同一整数点的三个标签多项式及常数组合得到，它们缺少根式所需的偶权。因而对三对坐标及每个 \(j\ne0\bmod p\)，\(x-y\zeta^j\) 都是从同一 \(L\) 到 \(K\) 的全局范数。其理想只支撑在分裂素上，唯一野素由互反律处理，再用循环扩张的 Hasse 范数定理。[分裂与全局范数 (99)–(100)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#fixed-extension-and-the-remaining-line)

若 (96) 的余商是一维，取 \(H_0\) 为二维实类群分量到这条线的核。写 \(M_L=\mathrm{Cl}(\mathcal O_L[1/p])/p,\ I=(\tau-1)\)，其中 \(\tau\) 生成 \(\mathrm{Gal}(L/K)\)。由 (101)，施加 (72) 与 (96) 后中央字符所通过的商同构于 \((IM_L/I^2M_L)_\rho/\partial_\nu(H_0)\)。若 \(B\) 本身一维、\(U=0\)，且 \(V,W\) 恰有一个非零，便属于 (98) 的单侧差分支。此时可完全使用同一坐标差 \(d=b-c\) 或 \(c-a\) 的素来作比较。选一颗在余商中非零的素，比较其提升的类差 \([\tau\mathfrak Q]-[\mathfrak Q]\) 与 (98) 各份带原重数的类差，均投到权 \(\rho\)。前者落在后者的张成中，就能在 \(K\) 开出 \(Q\) 的根，并转到支撑严格较小的范数一态。若首次除点失败且某一份带重类差非零，则二级商的该权已经是二维，整个上层类群的该权至少五维。一般整数点是否强制这项线性相关以及后继是否再次下降，仍待证明。[二级商与素理想公式 (101)–(102)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#first-two-class-group-layers-at-the-difference-primes) · [单个坐标差判据 (103)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#comparing-lifts-at-one-coordinate-difference)

<a id="rank-six-label-moment-and-four-prime-families"></a>

**同一坐标差的标签与二次坐标式的素理想【本稿推导】。** 继续取第二情形的秩六 A 型、\(p\equiv1\bmod3\)。先在 (98) 的单侧差分支设指定阶三实边无根，并交换 \(a,b\) 使所用侧差为 \(d=b-c\)。取 \(v^p=O_b,\ w^p=Q/O_a\)。根 \(vw\) 将 \(d\) 分到 \(p\) 个标签，记各份按原重数取范数后在二维实类群分量 \(A_\nu\) 中的像为 \(h_j\)，其中 \(\nu=p-\rho\)。在 \(K(\zeta_{p^2})/K\) 中，\(v-\zeta_{p^2}\) 与 \(1+\zeta_{p^2}w\) 的范数在 \(pabR\) 外均生成 \((d)\)。一颗素在两处分到的延拓素相差的自同构恰由其标签给出。(104) 由此求出 \(\sum_j jh_j\) 在逆转 \(pabR\) 后的值。它等于三倍的圆分杯积 \(\mathcal C(z_\nu)\) 在同一商中的像，其中 \(z_\nu=e_\nu([\alpha_1(b)]-[\alpha_1(a)]-[\beta_1])\)。[逐素取向与一阶矩 (104)–(106)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#cyclotomic-cup-and-the-first-moment-of-the-labels)

同一原方程还给出整数 \(M=a^{2p}-(bc)^p=b^{2p}-(ca)^p=c^{2p}-(ab)^p\)。若 \(q\mid M\) 且三项 \(x^2/(yz)\) 至少一项模 \(q\) 不为一，则三个共轭比的字符 \(X,Y,Z\) 在 \(q\) 的每颗上素都消失。余下的素逐颗满足 \(X=Z=-Y\)。整数恒等式本身以及 \(\gcd(M,abcD_*)=1\) 对费马的两种情形都成立。上述字符关系用到第二情形的权条件。与三组原差的 (97) 合用，得精确的线性约束 (110)。例如，将 \(B\) 商去前一组素类后，若所得是平面，且 \(b-c,\ c-a\) 与后一组素分别张成三条两两不同的直线，便已得到严格实步或首次除点。[二次坐标式 (107)–(109)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#quadratic-coordinate-factors-and-the-fourth-character-relation) · [四组素的实类群商 (110)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#four-subspaces-and-first-division)

在 (98) 的任一单侧差分支，\(abcD_*\) 的上素类在 \(A_\nu\) 的投影恰张成一条直线。**若杯积或一颗 \(M\) 上素的类投影落在这条线外，指定实边就在 \(F\) 开根，或 \(Q\) 在 \(K\) 开根并给出支撑严格较小的范数一态。** 两种权次序都适用。若 \(\rho<(p-1)/2\)，全部 \(M\) 上素还在 (72) 的固定域分裂，因而可用一颗提升直接比较它与原侧差的二级类差。若 \(abcD_*\) 的分裂上素中找不到核生成元，中央线性因子 \(u\) 必含一颗 \(q\equiv1\bmod p\) 的素，其上素在该固定域不分裂且生成核。尚须证明整数点必使这两项检验之一成立，或用别的关系排除剩余配置。上述开根判据针对第二情形的整数起点。一般后继的迭代与第一情形的分母问题仍然开放。[同一直线判据 (111)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#one-line-test-from-the-cup-and-quadratic-primes)

<a id="rank-six-auxiliary-prime-and-cup-reciprocity"></a>

**秩六第二情形中直接排除整数点。** 在 \(p\equiv1\bmod3\) 的 A 型，令 \(B\) 为逆转三个坐标及三组幂差商后的实类群商，\(V,W\) 分别由 \(b-c,c-a\) 的上素生成。若任一侧差张成非零的 \(B\)，对应侧边共轭比已在 \(K\) 开根。于是每颗满足 \(q=ep\pm1,\ p\nmid e,\ 216e<p^2,\ 24e<q\) 的奇素都整除高坐标 \(c\) 的线性因子 \(u\)。这些素的全部上素在 \(B\) 均为零，其中任何一颗检测 \(B\) 就排除原整数点。证明在同一个剩余域约化有根侧边的全部共轭，对所得有理函数应用四个零极点的界。这个矛盾适用于两种权次序，也容许中央实边已经有根。上述整除结论一旦有侧边根就适用于任意普通类秩及两种 \(p\bmod3\) 的第二情形。若逆转 \(c\) 后普通类群模 \(p\) 为零，则两组完整侧因子 \(a+c\zeta^h,b+c\zeta^h\) 都在原域开根。[任意秩的推论](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#auxiliary-prime-obstruction-for-arbitrary-case-ii-rank) · [逐素证明 (112)–(113)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#auxiliary-prime-contradiction-in-the-localized-real-quotient)

对 (98) 的一维单侧差分支，\(B\) 唯一确定一个不分歧循环 \(p\) 次域 \(E/K\)。在 \(p\ge2^{31}\) 时，单独假设 \(\zeta_E\) 的广义黎曼假设就能保证上述检测素存在，并排除整个分支。无条件结论是一颗指定窗口内的非零类即足够。即使三个差都映为零，一维 \(B\) 也使两个侧字符成比例；在充分大指数处，可用短整数关系作相应的条件性排除。两字符相同且非零时还要同时检测有理数二。[单域的素数界 (114)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#auxiliary-prime-contradiction-in-the-localized-real-quotient) · [任意一维商](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#short-relations-in-a-one-dimensional-localized-quotient)

**无条件的底域判据。** 对普通不分歧根式 \(x,z\)，写 \(b(z)\) 为其根理想类模 \(p\) 的像。(115) 将 \(\chi_x(\chi_\zeta\cup z)\) 化为 \(\chi_x(b(z))-\chi_z(b(x))\)。将原点三组因子代入，(116) 说明三个奇字符都消去原偶权根式的整组圆分杯积。在 (98) 的单侧差分支，若实边与中央比都无根，则两组互素余因子 \(R,R_b\) 的带重根理想在完整奇权类群中必须给出同一个非零 \(p\) 挠类；对称分支交换 \(a,b\)。这项相等关系在类模 \(p\) 后消失时仍有效。若三个实际偶权投影独立，双无根还迫使两个指定权均含阶 \(p^2\) 的元。一般整数点能否无条件给出检测素，或由实际因式分解排除这个共同类，仍待证明。底域互反公式也适用于第一情形里满足普通不分歧条件的根式。整点上的这组消失和下降结论用到了第二情形的野处条件。[底域互反与实际根理想 (115)–(118)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#reciprocity-for-the-cyclotomic-cup-at-the-integral-point) · [实际秩与高阶类 (119)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#two-primary-length-conditions-from-the-original-radicals)

<a id="rank-six-capitulation-and-first-layer-growth"></a>

**共同类的主化与一个侧根的代价。** 在秩六 A 型的单侧差分支，若 (118) 的共同奇权类非零，那么实类群平面的各条字符线对应的普通不分歧次数 \(p\) 扩张中，恰有一座使它成为主理想类，正是余商 \(B\) 指定的类域。这个结论保留完整类群中的 \(p\) 挠，包括可被 \(p\) 整除的类。两组余因子的原重数还给出它在完整类群中可被 \(p\) 除多少次的下界 (121)。[主化核与带重数的 Artin 等式](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#capitulation-test-for-the-common-reflected-class)

任意第二情形的侧根都给出一项无条件二择一。设 \(O_D\) 在原域开根，\((D+c\zeta)=I^p,\ D+c=s^p\)。若 \(I\) 在非平凡偶权上的类延拓到第一层实圆分域后仍非零，则 \(s\) 的上素按原重数生成的相对类及其共轭包含阶 \(p^p\)、秩 \(p-1\) 的子群。该层的偶权和反射奇权的普通类秩都至少为 \(p-1\)。任何一个上层秩低于此界，就强制该侧理想在所检验的权上主化或原类为零。在秩六 A 型，由侧差张成 \(B\) 即取得所需侧根。式 (125) 给出只依赖指数和权的主化充分判据。[范数分解及相对类群 (122)–(124)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#a-side-root-forces-growth-in-the-first-real-cyclotomic-layer) · [Stickelberger 判据 (125)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#stickelberger-test-for-the-side-ideal-in-the-first-layer)

在 (98) 的两条实际首根 \(v^p=O_b,\ w^p=Q/O_a\) 上，(126) 确定了 \(p\) 次范数剩余符号的全部驯分歧素。若 \(v_p(c)=3\)，两组侧余因子各有一颗这样的素；\(w\) 在 \(K\) 和 \(\mathbf Q(\mu_{p^2})\) 都不是相应的循环范数，到 \(\mathbf Q(\mu_{p^3})\) 才成为范数。若 \(v_p(c)=4\)，则第一圆分层有不平凡的 \(p^2\) 次符号。这些结果仍容许原假想点。要在原域闭合，须证明主化分支与原点不相容，或从同一原点推出相反的范数条件。[两条根的局部与全局范数](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-two-actual-roots-at-the-original-side-primes)

<a id="rank-six-weighted-test-on-the-capitulation-line"></a>

### 秩六第二情形中，另外两条边如何检验唯一主化线（2026 年 12 月 8 日）

设 \(p\ge37,\ p\equiv1\bmod3,\ p\mid c\)。取普通类群总秩六的 A 型及 (98) 的单侧差配置 \(U=W=0,\ V=B,\ \dim B=1\)。写 \(K=\mathbf Q(\zeta_p), F=K^+, F_1=\mathbf Q(\mu_{p^2})^+\)，令 \(D=\mathrm{Cl}(F)\{p\}_\nu,\ j:D\to\mathrm{Cl}(F_1)\{p\}_\nu\) 为延拓。三个根理想由 \((\beta_1)=I_c^p,\ (a+c\zeta)=I_a^p,\ (b+c\zeta)=I_b^p\) 给定，写 \(D_i=e_\nu[I_i]\)。本轮处理 \(D_b\ne0,\ jD_b=0\)。由 §9.22，\(L=\ker j=\mathbf F_pD_b\)。若指定实边无根，则 \(K\) 中有 \(v^p=O_b,\ w^p=Q/O_a\)。

用 (124) 的线性因子及其全部理想重数，可证明有根侧边的 \(\mathcal C(z_b)=0\) 在整个普通类群分量 \(D/pD\) 成立，\(z_b=e_\nu[\alpha_1(b)]\)。用同一根在 \(b-c\) 和 \(b\) 的素上分别取标签，(127a) 给出两个保留原重数的零和，其中 \(|b|=|s_b|R_b\) 直接用到另一条侧边。另以 \(v-\eta\) 和 \(1+\eta w\) 的两个范数比较 \(d=b-c\) 的全部素，并补回 \(a\) 的素。式 (128) 在首层完整类群中给出 \(j(D_a+D_c-D_b)\)；式 (129) 在底层给出 \(\mathcal C(z_b-z_a-z_c)\)。原来 (104) 中被局部化删去的项，现在由每个 \(q\mid a\) 的上素标签及 \(v_q(a)\) 确定。若 \(2\mid a,d\)，同一颗素分别贡献 \(v_2(a)\) 与 \(v_2(d)\)。在 (128) 右端为零而 \(D_a+D_c\notin L\) 时，指定实边必须在 \(F\) 开根。[完整等式与证明 (127)–(129)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#weighted-three-edge-capitulation)

另外两条边还给出一个底层判据。设 \(g_i=\min_{q\mid i} v_p(v_q(i))\)，其中 \(i=R_a,R_b,R\) 分别取自 \(I_b,I_a,I_c\)。若指定实边和 \(Q\) 均无根，则有同一普通字符 \(\ell\ne0\) 满足
\[
 L\subseteq p^{g_{R_a}}\ker(\ell:D\to\mathbf F_p),\qquad
 0\ne [I_c/\bar I_c]=[I_a/\bar I_a]\in
 \mathbf F_p\,\delta(x_\ell)\ \cap\
 p^{\max(g_R,g_{R_b})+\mathbf 1_{\dim W_\nu=3}}\,\mathrm{Cl}(K)\{p\}_\rho .
\]
这里 \(\chi_{x_\ell}=\ell\)，\(\dim W_\nu\) 是三条原边实际偶权根式的维数。若 \(L\) 模 \(pD\) 可见，则 \(\ell\) 必张成 \((L\bmod pD)^\perp\)。因此另外两条边必须给出哪个奇权类的直线，以及这条线的 \(p\) 可除深度，均由 \(p,\nu\) 预先固定。任一原带重类偏离此线，或重数要求超过其深度，(96) 就给出严格首步。若 \(L\subset pD\)，(131)–(132) 给出除去侧重数公共 \(p\) 因子后的字符线检验。同一颗 \(b-c\) 的素还有 \(vw\) 和 \(v\) 两种标签。按两标签汇总原重数乘 \(\ell\) 的读数，(133) 要求每行之和及全部行的 \(v\) 标签一阶矩都为零。若只有一行留下两个非零小计，便有严格首步。 [底层判据及各分支的证明](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#capitulation-line-and-both-odd-root-ideals)

在第一实层中，还可问同一生成元能否既生成指定理想、又有指定范数。式 (130) 证明，若有根侧边的这项单位范数缺陷非零，则首层实权 \(\nu\) 与全圆分层奇权 \(\rho\) 的普通类秩均至少为 \(p\)。若缺陷为零，则在 \(p\) 完备的 \(\nu\) 分量中可以同时指定理想与范数。此时 \(t=e_\nu[\mathfrak T]\) 满足 \((\tau-1)^{p-2}t\in j(D[p])\)：它在范数核中，而 \(Nj=p\)。若该元素非零，它张成这条首层直线，任一独立于 \(D_b\) 的原偶权根理想都须延拓到同一直线。现有证明容许此元素为零，也容许 (131) 的两个带重类恰好相合。这两类可能性仍阻碍一般的无条件下降。[单位范数缺陷与秩界](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#unit-norm-defect-of-the-capitulating-side)

这里的侧根确实区分两种情形。在第一情形 \(p\nmid abc\) 时 \(p\nmid b+c\)。写 \(\lambda=1-\zeta\)，则 \(O_b\equiv1-2c\lambda/(b+c)\bmod\lambda^2\)。若 \(v^p=O_b\)，其剩余类必为一，故 \(v^p\equiv1\bmod\lambda^2\)，与非零一次项矛盾。

<a id="rank-six-conjugate-phases-and-mixed-readings"></a>

### 两条原根理想上必有相位变化，及其在坐标差上的混合读数

继续 (131)–(133) 的秩六第二情形 A 型，记 \(d=b-c,\ v^p=O_b,\ w^p=Q/O_a,\ v_i=\sigma_i v\)。先只用侧根 \(v\)。当 \(i+j=k+l\bmod p\) 时，\(v_i v_j/(v_k v_l)\) 在 \(d\) 的素处约化为一个 \(p\) 次单位根。式 (134) 把其 \(p\) 次幂减一的分子完全分解；除 \(d\) 外的素均在野素或坐标支撑上。因此，对固定的剩余字符 \(\ell\)，每个单位根标签上的带重和分别为零。对三项关系 \(v_iv_j/v_{i+j}\) 也成立。由此得到全部侧根共轭的二次矩等式 (136)。[逐标签等式及证明](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#additive-relations-among-the-side-root-conjugates)

**另外两条原边上确实发生变化。** 对任何 \(p\ge11\) 的本原第二情形整数点，只要 \(O_b\) 在 \(K\) 有根，则中央余因子 \(R\) 和另一侧余因子 \(R_b\) **各有一颗有理素**，使 \(v^2/\sigma_2v\) 在其不同上素给出不同的单位根标签。这一步不需要秩或主化假设。若某颗素的所有上素取同一标签，迭代 \(\sigma_2\) 会将该标签唯一确定。在每组内，所有这类素的满重数乘积至多为 \(2R_a^{3/(p-1)}\)，而原费马方程的整数幂间距使 \(R,R_b\) 分别严格超过此界。若 \(bc<0\)，则 \(d\) 上也有相位变化。秩六时，两组坐标素本身都被剩余字符 \(\ell\) 消去。式 (136b) 进一步给出两组原支撑上的相位秩下界。具体地，在 \(p\ge37,\ D_b\ne0\) 时，\(p^{r_R+1},p^{r_{R_b}+2}\) 均至少为 \(2^{(p-1)/2}\)，这里 \(r_T\) 是函数 \(\log_\zeta(v_i/v^i)\) 在 \(T\) 的上素所成矩阵的秩。 [范数估计 (136a) 及中央余因子](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#additive-relations-among-the-side-root-conjugates)

在 \(d\) 的每颗实素上，由 \(vw\equiv-\zeta^{-h}\) 和 \(v_2/v^2\equiv\zeta^e\) 定义两个底层标签。式 (138) 逐一给出了 \(h-e\) 的每组带重和。相应混合矩满足
\[
 2\sum_{\mathfrak p\mid d}h_{\mathfrak p}e_{\mathfrak p}\,
        v_{\mathfrak p}(d)\ell(\mathfrak p)
 =\sum_{\mathfrak p\mid J}r_{\mathfrak p}^2\,v_{\mathfrak p}(J)\ell(\mathfrak p),
 \qquad J=(a-b)(a-c)(b+c)+abc(2-\zeta^2-\zeta^{-2}).
\]
这里 \(r\) 由 \(wv_2/v\equiv-\zeta^{-r}\) 给定，\(\ell(\mathfrak p)\) 表示偶权类读数。若左边非零，右边必须有至少三颗**不同有理素**提供非零带重读数，标签两两不同，且每颗均为 \(\pm1\bmod p\)。每颗有理素只对应一颗标记实素。原方程还把其剩余坐标限制在次数 \((3p-1)/2\) 的固定多项式上。这个多项式本身容许非零的 Artin 读数；(139b) 将加入实际根以后的问题化为有限个固定数域中的 Kummer 类包含。[混合矩、标记素与固定数域](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#mixed-labels-and-the-extra-real-factor)

原 (133) 的首层位移 \(k\) 也可与 \(h\) 同时读取。在 (140) 的充要提升条件下，(141) 将 \(hk\) 的带重矩表示为首层的两组普通理想类读数。若主化线模 \(p\) 可见，则首层实权分量的指数至少为底层的 \(p\) 倍，或首层实权和反射奇权的秩均至少为 \(p+1\)；后一分支在模 \(p\) 延拓非零时自动具备 (140)。目前仍须把 \(R,R_b\) 上已被迫出现的相位变化传到 \(\ell\) 能检测的素，或用 (139b) 排除相容的混合读数。一般严格首步及后继迭代仍开放。[首层提升与增长二择一](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#mixed-label-moment-in-the-first-real-layer)

<a id="rank-six-wild-test-on-the-coordinate-branches"></a>

**同一整数点的两条根理想能否排除主化线。** 取第二情形，令 \(K=\mathbf Q(\zeta_p)\) 的普通类群总 \(p\)-秩为六，固定 A 型单侧差分支。侧边偶权类在底层非零且到第一实层主化。两次严格首步均失败时，取 (118)、(131) 容许的任一剩余字符 \(\ell\ne0\)，其普通不分歧扩张为 \(E_\ell=K(\sqrt[p]{x_\ell})\)。在 (139a) 的有序坐标分支 \(M=K(x,y)\) 上，两条原边给出的几何根式 \(O_i(x,y),Q_i/O_i(1,y),Q_i\) 都是普通整单位。另一方面，\(x_\ell\) 的根理想在 \(K\) 中代表非零类。只要该类在 \(M\) 中仍非零，特别是当 \(p\nmid[M:K]\) 时，(139b) 的包含对每个 \(n\ne0\) 都等价于同一个单位条件 \(q_M=0\)。全交的范数只给出根单位；(143) 给出了各分支自身的范数。[整单位、根理想与单支范数 (142)–(144)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#ordinary-units-and-norms-on-the-coordinate-branches)

令 \(m=(p-1)/2,\ S=x+y,\ P=xy,\ L=K(S)\)。取野处约化为 \(S=0\) 的根。以 \(v(\zeta_p-1)=1\) 归一化，\(v(S)=2,\ v(1/P)=2+2/m\)。若 \(S^2-4P\) 在 \(K^+(S)\) 中非平方，则交换 \(x,y\)（必要时同时反转 \(\zeta_p\)，在幂类上再取负号）把问题化为 \(L\) 中的单位。除去根单位后，奇权 \(j=1,3,\ldots,p-4\) 的单位分别有深度 \(j+2+2/m\)，在当地模 \(p\) 次方线性无关。最后的 \(j=p-2\) 行由费马曲线上的显式高斯二项式恒等式在全域开根。由此 (139b) 的包含等价于 \(E_\ell\subseteq L\)。但 \([L:K]<2p\)，这样的包含会给出 \(L=E_\ell\)；\(L/K\) 在所选野素分歧，而 \(E_\ell/K\) 不分歧。因此在每个满足这两个条件的分支上，包含对所有 \(n\ne0\) 都失败。[交换与实嵌入](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-coordinate-exchange-and-the-central-radical) · [野素、最后一个根与 (150)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#wild-branch-and-the-last-gaussian-row)

当 \(p\equiv1\bmod4\) 或 \(2^{p-1}\not\equiv1\bmod p^2\) 时，至少存在一个上述分支。在前一情形，判别式的局部整赋值为奇数。在后一条件下且 \(p\equiv3\bmod4\) 时，两个野处因子的次数均为奇数；比较 \(K^+\) 的两个实嵌入可证 \(H_\kappa\) 不可约，且 \(K^+(S)\) 有判别式为负的实嵌入。由 §9.28 的切博塔廖夫判据，无穷多好素同时满足 (139b) 的全部局部根式且 \(\ell\) 非零。对于固定的一个假想整数点，需要限制这些素对它的 \(J\) 的整除以及带重等式 (139)、(141)。至此仍未推出该点的严格下降。上述秩、主化和下降推论专属第二情形。

**加入三个线性因子的原条件。** 原整数分解还给出 \(a+c,\ b+c,\ p(a+b)\) 均为整数 \(p\) 次幂。在同一组剩余坐标 \((1,x,y)\) 上，存在同一个尺度使三式同时开根，等价于 \(S/(1+y)\) 和 \(p(1+x)/(1+y)\) 都能开根。在上述野处分支上，加入这两类从不改变 (139b) 的答案。普通交换下，新增两类的赋值相消后留下深度 \(2+2/m\) 的单位；带负号的交换留下深度 \(1+1/m\) 的单位。两者各自都与已用的奇权方向独立。若判别式已在 \(K^+(S)\) 成平方，纯圆分共轭在投影时直接消去两个线性比值。因此在已有 (150) 的范围内，无穷多好素还能同时实现这三条线性幂条件。只对 \(p\equiv3\bmod4,\ 2^{p-1}\equiv1\bmod p^2\) 中尚无坐标交换的根簇，原包含的取值仍待判定；在这类素数的每个有序分支，(142) 仍然适用。[三个线性因子与 (151)–(152)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-three-original-linear-powers-at-the-first-cluster)

**两条原边的重数。** 在 \(R,R_b\) 上按相位是否变化分开各自的完整根理想，设两组常值部分的绝对范数为 \(T_R,T_{R_b}\)。若 (121) 中读出共同奇权类 \(D\) 的同一个 \(\psi\) 在两组变化部分的带重和上均为零，两个常值理想必须各自贡献 \(2^{-1}\psi(D)\ne0\)，支撑互素。各范数至多为 \(B=2R_a^{3/(p-1)}\)；在底数二的 Wieferich 情形，常值标签相同，还得到乘积界 \(T_RT_{R_b}\le B\)。这把原重数和相位变化放入同一个判据。目前 \(B\) 仍随整数点变化，奇权读数 \(\psi\) 与 (139) 的偶权读数 \(\ell\) 之间也缺少能迫使矛盾的关系。[两边完整带重和与乘积界 (153)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-weighted-varying-part-of-the-two-root-ideals)

由 (154)，这一局部相容性还可保留重数。对任何非零混合矩值 \(t\)，可在三个不同好素上构造精确局部费马点，使其标签为 \(0,1,2\)，带重读数为 \(t/2,-t,t/2\)。三个指定贡献恰有零次和一次矩为零、二次矩为 \(t\)。固定同一对全域根和全部整数支撑的限制仍须使用。[局部提升与原重数 (154)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-weighted-varying-part-of-the-two-root-ideals)

<a id="rank-six-original-multiplicities-and-the-maximal-root"></a>

**秩六第二情形的两条原边，精确到原重数。** 设 \(K=\mathbf Q(\zeta_p), F=K^+\)，取普通类群总 \(p\)-秩六的 A 型，\(V=B,\ U=W=0,\ \dim B=1\) 为 (96) 的单侧差分支。侧边偶权类 \(D_b\in D_\nu^+=\mathrm{Cl}(F)\{p\}_\nu\) 在底层非零、在第一实层主化。若两条严格首步均失败，(118) 给出非零奇权类 \(D=[I_c/\bar I_c]=[I_a/\bar I_a]\)，以及 \(K\) 中的 \(v^p=O_b,\ w^p=Q/O_a\)。记 \(g_v=\min_{q\mid R_a}v_p(v_q(R_a))\)，\(g=\min_{i=R,R_b;\,q\mid i}v_p(v_q(i))\)。

若 \(D_b\bmod pD_\nu^+\ne0\)，则在原域 \(K\) 有 \(y^{p^{g+1}}=Q/O_a\)，而 \(Q/O_a\) 不能开 \(p^{g+2}\) 次根。更一般地，(132) 的原重数除后类 \(Y_b\) 模 \(p\) 非零时，同一结论成立。将两条边各自的有向根理想除子按原重数同时除去 \(p^g\)，所得两理想在完整普通类群中相等，给出共同的 \(p^{g+1}\) 阶类 \(D^{(g)}\)，满足 \(p^gD^{(g)}=D\)。两理想之商就是 \((y)\)。因此若除尽重数后两类不等，原整数点已有严格首步。当 \(g=0\) 时，这一开根回到已知的 \(w\)。[判据、原域中的根及完整类等式 (164)–(165)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#maximal-root-at-the-original-multiplicities)

证明使用原坐标的两个不同素支撑。在 \(q\mid a\) 或 \(q\mid b-c\) 处，\(w^p\equiv-\zeta^{-1}\)。利用所有共轭以及野处对数，(164) 证明：若归一化的 \(w\) 在除尽重数前停止开根，则产生一个非零普通字符，同时消去这两组素。原剩余字符 \(\ell\) 消去 \(a\) 的素，却在 \(b-c\) 上非零，因为这组差素张成 \(V=B\)。两字符将独立，从而 \(a\) 的全部偶权素类都在 \(pD_\nu^+\)，特别是 \(Y_b\in pD_\nu^+\)。在可见的主化线上这与 \(Y_b=D_b\) 矛盾。即使主化线不可见，(162) 也在底域给出由 \(v,w\) 全部共轭生成的无穷开根塔在奇权 \(\rho\) 上的完整主化核。[塔的主化核 (162)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-odd-ideal-class-in-the-two-radical-towers)

三阶自同构给另一个直接读取 \(D_b\) 的等式。取模 \(p\) 阶三的 \(t\)，置 \(n=v\,\sigma_t(v)\sigma_{t^2}(v)\)。在 \(bc(b-c)\) 的非野素上按 \(n\equiv\zeta^r\) 分组，每个 \(r\in\mathbf F_p\) 的完整带重偶权类都等于 \(3D_b\)。在可见情形，每个标签因而必须有一颗相位变化且原重数不被 \(p\) 整除的素，总计至少三颗不同有理素。式 (161a) 给出将这些见证定位在 \(R,R_b\) 上的充分条件，并用一个奇权字符与一个全域元素在选定的有向标记同时读出非范数。未加此条件时，见证也可能落在线性坐标因子或 \(b-c\) 上。[三阶范数、逐标签类与支撑判据 (158)–(161a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-cubic-norm-and-the-capitulating-line)

式 (156) 还确定两条原边上每颗二倍相位变化标记首次成为非范数的层，恰为 \(v_p(q-1)+v_p(v_q(i))\)，\(i=R,R_b\)。该深度在侧边偶类与共同奇类同时主化的合成域仍然保留。辅助代数中的非范数与原域中共轭比的高次根可以同时发生。一般整数点尚需把这些带重等式转化为 (96) 的实范数根或支撑严格变小的后继。本节的主化与下降结论使用第二情形。[原重数与局部范数 (155)–(157)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#norms-at-all-multiplicities-on-the-original-edges)

**不可见主化线。** 原重数的限制还给出双根塔的无条件结论。(166) 证明每颗 \(b-c\) 上素都在决定主化核的有界根域中完全分裂，(98) 却要求其中至少一颗在 \(E_\ell\) 中不分裂。因此无论侧边主化线是否可见，共同奇权类 \(D\) 在双根全塔始终非零。该权上整个主化核至多循环；可见时为零。不可见时若两根的原重数都有共同的正深度 \(m=\min(g_v,g_w)\)，(168) 在原域给出一个带单位系数的乘积关系，即其中一个规范根除以另一个的某次幂后是 \(p^m\) 次幂。若差素的普通偶权类已张成整个平面，两根分别达到全部原重数深度。[差素分裂、完整主化核及原域关系 (166)–(168)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#difference-primes-and-the-entire-odd-kernel)

<a id="rank-six-reflected-divisibility-and-coordinate-support"></a>

**秩六第二情形的底层判据。** 保持上述 A 型单侧差假设。以 \(D_b\) 记侧边的偶权类，\(D=[I_c/\bar I_c]=[I_a/\bar I_a]\) 为两个严格首步均失败时另外两条原边给出的非零奇权类。这里的三维群是 \(G_\rho[p]\)，其中 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho,\ \rho=1-\nu\)。设 \(D_b\notin p\,\mathrm{Cl}(F)\{p\}_\nu\)。令 \(M_\rho\) 由 \(abc(b-c)D_*\) 上各素的普通 \(p\) 类的 \(\rho\) 权投影生成，其中 \(D_*\) 是 (92) 的三个幂差商的积。则两步同时失败迫使
\[
 M_\rho\subseteq H_\rho,\qquad G_\rho\simeq\mathbf Z/p\mathbf Z\oplus H_\rho,
 \qquad \dim_{\mathbf F_p}H_\rho[p]=2 .
\]
这里 \(H_\rho=\ker\chi_z\) 由同一整数点的侧根式 \(z=e_\nu[\alpha_1(b)]\) 决定。对实类群平面的每个字符 \(\lambda\)，(115)、(127) 给 \(\chi_z(\delta(x_\lambda))=\lambda(D_b)\)。选右端为一的 \(\lambda\)，其反射根理想类 \(\delta(x_\lambda)\) 的阶为 \(p\)，故确实分出上述直因子。全部原标记都被 \(\chi_z\) 消去。在线性因子 \(s_a\) 和差 \(b-c\) 处，这一步用到非平凡偶权 \(\nu\) 上的圆分单位指数公式。因而两条边的原重数和 (159) 全部标签的素，都受到同一个底层限制。[完整支撑与证明 (173)–(175)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#reflected-divisibility-and-the-original-support) · [Greither，推论 4.15](https://www.numdam.org/item/10.5802/aif.1299.pdf#page=49)

令 \(t_\rho\) 为 \(G_\rho\) 中阶至少为 \(p^2\) 的循环直因子数。若 \(t_\rho=3\)，上述可见分支排除。若 \(t_\rho=2\)，则 \(M_\rho[p]\subset pG_\rho\)，尤其由 \(R\) 与 \(R_b\) 各自按原重数代表的共同类必须满足 \(D\in pG_\rho\)。检出其中一边给出的 \(D\notin pG_\rho\)，或检出 \(M_\rho\) 中任一阶 \(p\) 且不可被 \(p\) 除的类，即可排除双失败。首层主化本身另有一个不依赖费马坐标的检验。若某普通字符的反射根理想类可被 \(p\) 除，则该字符消去第一实圆分层的主化核，证明由野素分裂的 \(p^2\) 次 Kummer 提升及类域转移给出。[原域判据与首层转移](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#reflected-divisibility-and-the-original-support)

当 \(g=\min(g_R,g_{R_b})=0\) 时，(169)–(171) 还算出另一种比较的精确结果。在 \(C_s=\mathbf Q(\mu_{p^s})\) 加入 \(w\) 的各共轭的 \(p^s\) 次根后，两边除以 \(p^s\) 的有向理想类模去来自 \(C_s\) 的类，生成 \((\mathbf Z/p^{\max(0,s-\max(g_R,g_{R_b}))}\mathbf Z)^{(p-1)/2}\)。这个群来自驯分歧的开根域。原域射线检验 (172) 中出现的额外阶 \(p^2\) 则来自权一。两者都容许原来的奇权共同类存续。要排除余下的整数点，仍须在上述底层直因子中证明两边的类或其原重数不相容，或构造 \(F\) 中的指定范数比根。[分歧根域中的两条边](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#common-oriented-classes-in-the-ramified-root-field) · [底域射线检验](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-two-marked-ideals-in-a-base-field-ray-class-group)

对模 \(p\) 可见或不可见的非零侧类，均可定位偶权根式的首次分歧。置 \(h=g_{R_a}\)，在 \(C_{h+2}\) 上取 \(e_\nu[b+c\zeta]\) 的 \(p^{h+2}\) 次根。所得循环扩张的前 \(h+1\) 级处处不分歧，全部 \(bc(b-c)\) 上的非野素在整个扩张中完全分裂。最后一级恰在 \(R_a\) 中原重数满足 \(p^h\parallel v_q(R_a)\) 的素处分歧，分歧指数为 \(p\)。它与 \(K\) 的普通希尔伯特类域之交只有原来的 \(p\) 次域 \(E_z\)；检测共同奇权类 \(D\) 的普通循环类域不能包含于其中。[原重数与首个分歧层 (176)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#first-ramification-of-the-even-side-radical)

这个扩张也给另外两条边的比一个全局范数等式。取 \(\eta^p=\zeta\)、\(Z_2=e_\nu[b+c\zeta]\bmod K^{\times p^2}\) 及 \(P=\mathbf Q(\mu_{p^2})(\sqrt[p^2]{Z_2})\)。对可见、不可见两种主化线都有 \(-\zeta Q/O_a\in N_{P/K}(P^\times)\)。关键是另外两边承担 \(w\) 的全部零极点且完全分裂，而在第三边的分歧标记处，\(-\eta w\) 的剩余阶整除 \(p\)，是单位范数。取范数回 \(K\) 即得结论。整个共轭轨道在范数商中至多留下一条权一的直线，因此此处的范数条件本身检测不到共同类所在的奇权 \(\rho\)。式 (177) 还判定了去掉 \(\eta\) 时 \(w\) 的范数性。将这个全局范数变成 \(F\) 中一对不同标签的开根，仍是未决步骤。[全局范数及其原域推论 (177)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-norm-of-the-other-two-edges)

当 \(h=g_{R_a}\ge1\) 时，侧类模 \(p\) 不可见。即使在 \(K\) 和第一圆分层 \(C_2\) 同时使 \(bc(b-c)s_a\) 的全部上素可逆，普通类群在反射权 \(\rho\) 上的下行范数核仍须有阶 \(p\) 的商。因此，若该核为零，这一支的双失败只可能发生在 \(h=0\)。[首层的局部化范数核 (178)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#relative-class-quotient-after-inverting-the-label-primes)

<a id="rank-six-cyclic-lift-split-on-the-original-edges"></a>

**同一整数点的底域循环提升。** 保持秩六第二情形 A 型单侧差，设首层主化的偶权侧类 \(D_b=e_\nu[I_b]\ne0\)，两种严格首步都失败。取 \(z=e_\nu[\alpha_1(b)]\)，令 \(h=\min_{q\mid R_a}v_p(v_q(R_a))\)。其普通字符 \(\chi_z\) 在 \(K=\mathbf Q(\zeta_p)\) 上有一个 \(p^2\) 阶循环提升 \(\Psi_0\)。野素与另外两条原边 \(R,R_b\) 的每颗标记素，以及 \(b-c\) 的全部上素，在这个底域循环扩张中完全分裂。驯分歧恰在 \(R_a\) 上原重数素于 \(p\) 的素，分歧指数为 \(p\)。这是可见和不可见两种主化线共有的结论。[提升及原素处分裂 (179)–(181)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#ordinary-cyclic-lift-of-the-rooted-side)

取 \(\eta^p=\zeta_p\)。构造从 \((v+\eta)/(1+\eta)\) 的相对范数开始，将 Kummer 作用修正为一个底域交换扩张，再取野惯性群的固定域。对 \(R\) 和 \(R_b\) 作剩余计算，后者多出 \(1+\eta\) 的一个圆分单位导数。非零侧类的主化给出第一实层单位格的直和分解，A 型实类群的严格增长再用相对圆分单位指数公式消去这个导数。这一步使**同一个**提升在两条边逐素分裂。[单位格与导数 (182)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#first-layer-circular-derivative-vanishes) · [Greither–Kučera，定理 8.1](https://www.numdam.org/article/AIF_2014__64_5_2165_0.pdf#page=3)

特别地，\(h\ge1\) 时提升处处不分歧。令 \(M_i\subset G_\rho=\mathrm{Cl}(K)\{p\}_\rho\) 由 \(i\) 的全部上素的普通奇权类生成，则 \(G_\rho/(M_R+M_{R_b})\) 必须有一个 \(p^2\) 阶循环商并提升指定的 \(\chi_z\)。商中还能同时消去 \(b-c\) 的全部上素。初等阿贝尔的 \(G_\rho\) 因此排除。若 \(G_\rho\simeq C_{p^2}\oplus C_p^2\)，两边按原重数表示的共同类 \(D\) 必须在 \(pG_\rho\) 之外，且两边各须至少有一份原重数素于 \(p\)。当 \(h=0\) 时上面的提升已有驯分歧；要取得在同样标记处分裂的普通提升，专题稿给出第三边根理想在指定射线类群中可被 \(p\) 除的充要条件。一般原点是否违反这些条件，以及满足条件时怎样在 \(F\) 取得指定实根，仍待证明。[原重数的底域排除 (183)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#original-multiplicities-in-the-ordinary-cyclic-quotient)

六方向定理在总秩六把有理点的各个分次映满普通字符空间。要用其中的三个奇权方向排除 (174) 的秩二直因子，还须证明它们在原标记上的限制独立。两条侧余因子处的挠点分裂使六个原点在相应约化商内读数均为零。坐标幂差另给一个可检验的位置：其标记由 \(K(\sqrt[p]{2})\) 中的主理想 \( (x+\sqrt[p]{2}\,z)\) 选出，范数恰为 \(z^p-y^p\)。三组固定对角点全局独立，实际整点能否使其约化给出所需独立读数仍是几何缺口。[六方向与原差素](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-six-points-at-the-original-differences)

当 \(h=0\) 时，同一循环提升还给出直接的底域检验。以 \(S\) 记 \(RR_b(b-c)\) 的素支撑。对每个纯 \(\rho\) 权 \(S\)-单位 \(u\)，在第三边原有向标记处的 \(p\) 次剩余符号按 \(v_q(R_a)\) 次幂相乘必须为一。若只有一颗原重数素于 \(p\) 的标记，它必须在这些 \(S\)-单位的联合 Kummer 域中完全分裂。已有的 \(w\) 在该权逐素给零；若能从另外两条原边构造带重积非一的单位，就可严格首步。侧类模 \(p\) 可见时，这些 \(S\)-单位的普通不分歧部分恰为 \(\mathbf F_p[Q]\)，在 \(R_a\) 上逐素消失。 [底域剩余符号 (186)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#the-weighted-side-symbol-on-units-of-the-other-supports)

<a id="rank-six-third-edge-phase-and-unit-lattice"></a>

**三条原根理想不能同时模 \(p\) 可见。** 在秩六第二情形 A 型单侧差分支，令 \(A_\nu^+=\mathrm{Cl}(\mathbf Q(\zeta_p)^+)\{p\}_\nu\)，\(B_i=e_\nu[I_i]\ (i=a,b,c)\)。若两种严格首步均失败，则 \(B_a,B_b,B_c\) 在 \(A_\nu^+/pA_\nu^+\) 中至少一个为零。特别地，若首层主化的 \(B_b=D_b\) 在此商非零，则另外两类不能同时非零。这里的可见性指底域类在模 \(p\) 商中的像；一个非零的 \(p\) 阶类仍可能落在 \(pA_\nu^+\) 中。[三边排除，式 (193)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#three-even-root-ideals-cannot-all-be-visible)

若三类同时可见，选同一个普通字符 \(\lambda\) 在三类上都非零。六方向定理的分次满射给出代表该字符的有理点，将它乘以其在原六点格中的最小分母。在每条边上，把 Jacobi 和的 Frobenius 标量按该根理想的**原重数**相乘。主理想公式迫使这个组合的一次几何提升在所标尖点消失。三边合起来，五条独立线性条件只留下全对称组合。它在第三边的二次提升给出非零尖点挠点；Weil 配对所给的偶深度限制遂迫使 \(\lambda\) 在该边每个标记上为零，与 \(\lambda(D_b)\ne0\) 矛盾。[带重首提升，式 (192)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#weighted-first-lift-at-the-marked-cusp)

若 \(B_b,B_a\) 可见，中央的 \(B_c\) 必须模 \(p\) 为零。在两条侧边，所有偶权标记类模 \(p\) 非零的素还须给出同一个二阶相位比 \(\theta_{\mathfrak q}=\overline{V_2}/\overline{Z_2}\)。由 (194)，两组有向标记的规范 Heisenberg 根甚至在原素幂模数下同余于同一个单位根。两边各有一颗原重数素于 \(p\) 的素参与。因此，只要这两边的检测标记各给出一个不同的比值，就有严格首步。仅知 \(B_b\) 可见时，检测该类的第三边标记仍须使相应有理二次提升的约化为零。[两条侧边的共同二阶相位](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#common-second-phase-on-the-visible-sides)

<a id="rank-six-central-odd-splitting"></a>

**中央每颗原素的奇权类都可被 \(p\) 除。** 保持上述两条侧类可见的假设，置 \(G_\rho=\mathrm{Cl}(K)\{p\}_\rho\)，\(g_R=\min_{q\mid R}v_p(v_q(R))\)。中央与一条侧边的有向根理想代表同一个非零 \(p\) 阶类 \(D=[I_c/\bar I_c]=[I_a/\bar I_a]\)。两种严格首步若都失败，则每颗中央原素在奇权 \(\rho,-\rho\) 的初等普通类域均完全分裂，从而
\[
 D\in p^{g_R+1}G_\rho,\qquad p^{g_R+2}\mid\exp G_\rho .
\]
特别地，\(D\) 模 \(p\) 可见，或 \(G_\rho\) 的指数小于此下界，便排除双失败。在 (173) 的野处分裂根式中，还恰有一条模 \(p\) 直线可提升到模 \(p^2\)，它对应于消去主化侧类 \(B_b\) 的字符。[逐素定理及原重数推论 (195)–(196)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#central-odd-splitting-from-two-visible-sides)

证明取同一偶权字符在每侧各检测一颗原素。记 \(t\) 为其代表的最低清分母深度，\(e=p-1\)。由 (194)，两颗侧素的 Frobenius 深度都至多 \(et+\nu-3\)，每颗中央素的深度却至少 \(et+\nu-1\)。若某奇权字符检测一颗中央素，极化公式迫使其原组合的一次提升在中央尖点消失。两颗侧素的深度上界又迫使它的二次提升在两侧消失。五条一次读数只留下全对称组合，而该组合在两侧的二次读数均非零，得到矛盾。这里允许中央带重和中的抵消，也允许每边有多颗有效素。[深度比较与尖点矛盾](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#central-odd-splitting-from-two-visible-sides)

在两条侧边，\(\kappa_q\ne\kappa_*\) 还迫使 \(q\) 在 \(K\) 的**整个初等普通 \(p\) 类域**中分裂。检测 \(B_b\) 的字符在六点饱和格中恰好占据最大 Smith 指数的一条方向，更晚的权少用至少一层分母；结合原侧尖点的取值，得到所有普通权的消失。只要从同一整数点找到相位不同的两颗侧素，且各自在任一普通权的模 \(p\) 类非零，就有严格首步。[各权的相位限制 (197)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#ordinary-splitting-away-from-the-common-phase)

仅 \(B_b\) 可见时也有一个直接用原重数的判据。在 Heisenberg 覆盖 \(X/K\) 上，取该侧 \(\nu+1\) 个不同非零标签的尖点纤维。每纤维内的零次除子模 \(p\) 在 \(J_X(K)/p\) 中给出 \(p-1\) 个独立类，各所选纤维的像直和。两条侧类均可见时，可在另一侧再取 \(\nu\) 个纤维。若能证明所选除子中一个模 \(p\) 非零组合在 \(J_X(K)\) 可被 \(p\) 除，即可排除相应的可见分支。两条侧类均不可见时，这个判据的检测前提仍待取得。[尖点纤维的直接和 (198)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#heisenberg-cusp-fibres-and-visible-root-ideals)

具体地，在第一轴记 \(Q_d=(0,\zeta_p^d)\)，令 \(\Xi_{a,\nu}\) 为底层尖点 \([Q_{1+h}]\) 对 \(h=0,\ldots,\nu\) 的第 \(\nu\) 次有限差分在覆盖上的拉回。该点被 \(p\) 消去，在原标记上的类群取值为 \(\nu!B_b\)。因此，在 \(J_X(K)[p^2]\) 中解出 \([p]Z=\Xi_{a,\nu}\) 就足以排除 \(B_b\) 可见。这个点无条件有精确阶 \(p\)。在本分支，(198b) 进一步排除全部中心不动的除点：任何解都须给出一个位于覆盖推前核中的非零有理 \(p\) 挠点，且其经指定次数的甲板差分仍非零。固定挠点检验 (198a) 也适用于第一情形中满足同一可见性条件的整数点。[明确的除点方程及两情形适用范围 (198a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#fixed-cusp-torsion-division-test)

<a id="rank-six-marked-capitulation-test"></a>

**原重数给出的严格首步。** 考虑第二情形，\(\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p\mathrm{Cl}(K))=6\)，A 型单侧差，\(K=\mathbf Q(\zeta_p)\)。设实际侧类 \(0\ne B_b=e_\nu[I_b]_{\{p\}}\) 在第一实圆分层主化。置 \(F=K^+,\,F_1=\mathbf Q(\mu_{p^2})^+,\,P=\mathrm{Cl}(F_1)\{p\}_\nu\)，\(I=\gamma-1\)，其中 \(\gamma\) 生成 \(\mathrm{Gal}(F_1/F)\)。\(IP\) 是 \(\mathbf Z_p[\zeta_p]\) 上至多含两个循环直因子的有限模，其长度以均匀元 \(\zeta_p-1\) 计。把式 (129) 右端按同一整数点的原重数、位移和标记素求和，记所得底层模 \(p\) 类为 \(C\)。**若 \(IP\) 有两个长度均至少二的因子，且 \(C\ne0\)，则 (96) 的两种严格首步至少有一种成立。** 这里的两项假设分别由圆分域和原整数点决定。[原重数与校正项 (128)–(129)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#actual-marked-augmentation-test) · [严格首步 (96)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#difference-prime-spans-and-first-division)

证明用到完整的理想类等式。对底层类 \(b\) 任取范数原像 \(y\in P\)，定义 \(\Theta_k(\bar b)=I^ky\bmod I^{k+1}P\)。范数在 \(P/IP\) 上给出同构，故此值良定。若两种首步都失败，则 \(\Theta_1(C)\) 由一个从底域延拓的类代表；该代表被 \(I\) 消去，故 \(\Theta_2(C)=0\)。映射 \(\Theta_2\) 从二维底层空间满射到 \(I^2P/I^3P\)，其秩正是上述长度至少二的因子个数。两因子均长时它单射，遂得矛盾。若 \(C\ne0\) 且 \(B_b\bmod p\ne0\)，双失败反而要求 \(C\) 张成可见的唯一主化线。这时存在 \(Ny=B_b,\ I^2y=py=0\) 的类。若 \(B_b\) 模 \(p\) 不可见，则写 \(B_b=pb'\)，延拓类 \(jb'\) 已满足 \(N(jb')=B_b,\ I(jb')=p(jb')=0\)。这一分支仍可使用前述 \(\Theta_2(C)\) 的严格首步判据。式 (203) 从 \(I_b\) 中 \(q\mid R_a\) 的实际标记素按原重数逐一选取首层上素，并给出相应范数类的充要判据。[标记理想与核的证明 (203)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#actual-marked-augmentation-test)

进一步记 \(A^0=\mathrm{Cl}(F)\{p\}_\nu,\ P_i=e_\nu[I_i]_{\{p\}}\)。若 \(B_b\bmod p\ne0\)、\(C\ne0\)，且式 (130) 的单位范数缺陷非零，则双失败迫使 \(IP\) 的两个因子分别长至少 \(p-1\) 和恰好一。三条原根理想类还给出一个 \(\lambda\in\mathbf Z\) 使 \(U=P_a+P_c-\lambda B_b\in A^0[p]\cap pA^0\) 且 \(jU\notin I^2P\)。于是 \(A^0\simeq\mathbf Z/p\oplus\mathbf Z/p^d\)（\(d\ge2\)），并有 \(\exp(P/I^2P)=p\exp(A^0)\)。**若底层偶权群是初等阿贝尔群，或首层该权类群的指数没有增长，这两项非零读数就迫使严格首步。** 对 \(P_a,P_c\) 的可见性没有额外要求。严格首步具体有两种可能：指定的范数比在 \(F\) 开根，或中央比在 \(K\) 开根并给出素支撑严格较小的范数一态。[从原理想到指数增长](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#actual-marked-augmentation-test) · [两种首步](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#difference-prime-spans-and-first-division)

式 (140) 中原来另设的字符提升条件也可精确判定。若 \(B_b\) 可见且 \(C\ne0\)，令 \(M=P/pP\)。因为三条原边的模 \(p\) 标记共线，\(j(P_a+P_c-P_b)\in pP\)。结合 (129)，可在 \(M\) 中选到一个被 \(I\) 消去、范数为 \(\bar B_b\) 的向量。因此 \(M\) 的两个 Jordan 块中，一个长度为一且块首的范数张成唯一主化线。另一块的长度为 \(\dim_{\mathbf F_p}M-1\)。(131) 的实际字符 \(\ell\) 消去前一块的范数，在后一块的范数上非零。因此 (140) 成立当且仅当 \(\dim_{\mathbf F_p}M\ge4\)。特别是 (130) 的缺陷也非零时，原标记的混合标签等式 (141) 自动适用。[指定字符的提升 (204)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#forced-mixed-label-lift) · [原标记的混合等式 (141)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#mixed-label-moment-in-the-first-real-layer)

固定覆盖还给出另一个检验。由 (199)–(201)，固定尖点类 \(\Xi_{a,\nu}\) 的每个 \(K\)-有理 \(p\) 次除点都有平凡的 Heisenberg 甲板稳定子；若圆分 \(p\)-塔中有除点，它已在 \(L=\mathbf Q(\mu_{p^2})\)，且其迹为 \(\Xi_{a,\nu}\)。首层理想类条件可以直接用原标记检验，但满足它还须解出雅可比上的除点；在 \(K\) 解出才与可见 \(B_b\) 矛盾。固定覆盖上的两个限制独立于费马点，式 (129) 的严格首步推论使用第二情形。[除点的稳定子 (199)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#no-deck-fixed-division-point) · [圆分塔与类群范数 (200)–(201)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#first-cyclotomic-layer-of-the-division-fibre)

若两侧偶类均可见且双失败，对每个普通不分歧循环 \(p^2\) 次类域 \(H_\psi/K\)（字符 \(\psi:G_\rho\twoheadrightarrow\mathbf Z/p^2\)），中央比 \(Q\) 都是元素范数。若 \(\psi(D)\ne0\)，中央原重数却迫使每个范数原像在某颗有效中央素上方至少有一个赋值不在 \(p\mathbf Z\)。当 \(D\notin p^2G_\rho\) 时存在这样的字符。同一点的 \(w^p=Q/O_a\) 又给出 \((\psi,w)\) 的精确阶及检测它的侧边相位。式 (205)–(208) 在不同的原根域中实际构造了这样的原像，并证明在检测域中更换任何幂类代表都仍有 Artin 障碍。[中央范数及精确阶 (202)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#ordinary-second-layer-norms-on-the-central-ideal)

<a id="rank-six-zero-cup-and-compatible-norms"></a>

**两条原边给出同一幂类的精确范数。** 保持秩六第二情形 A 型单侧差、两侧偶权类可见、两种严格首步均失败的假设。中央比 \(Q\) 和侧比 \(O_a\) 定义同一个普通不分歧 \(p\) 次域 \(E=K(\sqrt[p]{Q})\)，且 \(Q/O_a=w^p\)。由 (195)–(196)，共同有向根理想类 \(D\) 有一个 \(p\) 次加法原像 \(A\)。在 \(E\) 中能取到两个元素，其范数分别**等于** \(Q,O_a\)，二者之比是 \(p\) 次幂，且全部有限赋值均被 \(p\) 整除。它们的公共根理想类为 \(j_{E/K}A\)，其阶恰为 \(p\)。在 \(E\) 的普通类群中，记 \(r_i(E)=\dim_{\mathbf F_p}\mathrm{Cl}(E)[p]_i\)，按驯补群取权。式 (205a) 证明 \(r_\rho(E)\ge r_\nu(E)+2\)：这份公共根理想类和一个从 \(K\) 延拓的类在野处给出两个独立的分歧方向。\(E\) 由可见主化线的消去字符确定，故若该域的两秩之差至多一，(96) 已给严格首步。[精确元素范数和反射秩 (205)–(205a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#compatible-virtual-norms-of-the-two-edges)

另取 \(D\notin p^2G_\rho\)，用普通循环 \(p^2\) 次类域 \(H_\psi/K\) 的字符检测 \(D\)。在此域中，即使将 \(Q\) 乘以任意 \(K\) 中的 \(p\) 次幂，也不能成为上层虚单位的范数；这样的范数之根理想必在 \(\ker\psi\)，而 \(\psi(D)\ne0\)。在唯一的 \(p\) 次中间域 \(H_0\) 中情形有所不同。记 \(P_0=\mathrm{Cl}(H_0)\{p\},\,I_0=\sigma-1\) 及 \(j_0=j_{H_0/K}\)，则 \(Q\) 是 \(H_0\) 中虚单位的精确范数当且仅当 \(j_0D\in I_0^pP_0\)。若此类非零且条件成立，所取上层根理想类的 \(p\) 个共轭在 \(P_0[p]\) 线性无关。即使在 \(EH_\psi/K\) 中取得普通元素范数，也还要满足上述理想条件才能用于下降。[合成域中三个原比的范数 (207)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#simultaneous-norms-in-the-unramified-compositum) · [检测域中间层的充要判据 (208)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#virtual-norm-in-the-detecting-first-layer)

**零杯积迫使哪一个元素开根。** 仍记 \(A^0=\mathrm{Cl}(K^+)\{p\}_\nu,\ P=\mathrm{Cl}(\mathbf Q(\mu_{p^2})^+)\{p\}_\nu\)。设原重数杯积 \(C=0\)。两侧均可见时，可取唯一 \(\lambda\bmod p\) 使 \(\bar P_a+\bar P_c=\lambda\bar B_b\)。若第一实层恰有 \(|P|=p|A^0|\)，则同一点的三个原偶权根式满足 \(z_a+z_c=\lambda z_b\)；\(z_i\) 为对应原线性因子幂类的 \(\nu\) 权投影。证明先由 (128)–(129) 确定完整根理想类，再用首层单位范数确定底层单位线的杯积。因此，只要有一颗 \(b-c\) 的上素检测 \(z_a\)，这个零杯积分支就已有严格首步。[完整理想、单位线及原差素检验 (206)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#zero-cup-and-the-actual-even-radical)

取模 \(p\) 阶为三的 \(t\) 和实子域 \(F_0=K^{\langle-1,t\rangle}\)。上述根式关系使 \(N_{K/F_0}(\beta_1\alpha_1(a)/\alpha_1(b)^\lambda)\) 在 \(F_0\) 开 \(p\) 次根。还可在原域保留完整的乘积。置 \(k=1+\rho\bmod(p-1)\)，取实圆分单位 \(c_k\) 代表 \(\theta=e_k[1-\zeta_p]\)，并按 (89) 定义 \(v,x_a,x_b\)。由于 \(\overline{\beta_1}\alpha_1(a)/\alpha_1(b)^\lambda\) 的共轭比是已知的 \(p\) 次幂，其奇部消失，\(\nu\) 权又由 (206) 消失，故
\[
 \frac{\overline{\beta_1}\alpha_1(a)}
      {\alpha_1(b)^\lambda\,c_k^{\,h}}\in K^{\times p},
 \qquad h\equiv v+x_a-\lambda x_b\bmod p .
\]
若 \(s_b\) 上有素检测 \(\theta\)，则 \(h=0\)，原乘积本身开根。要在中央边得到 \(n_t/n_1\in(K^+)^{\times p}\)，还需推出中央系数 \(v=0\)。目前的乘积等式同时含有两条侧边。[固定单位与实际乘积根 (209)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#fixed-unit-for-the-three-edge-product)

这个关系还能确定 (98) 中每一份三差理想的完整普通类。只要 \(U=P_a+P_c-\lambda B_b=0\)，对全部 \(j\in\mathbf F_p\) 均有 \([\mathfrak d_j]=(1+\lambda)B_b\) 于 \(\mathrm{Cl}(F)\)。因此 \(\lambda\ne-1\) 时，每个标签都有一颗原重数不被 \(p\) 整除、被同一个模 \(p\) 字符检测的实素。若 \(s=0,\ \lambda=-1\)，则可写三因子迹的原分子 \(\Gamma=c_k^h z^p\)，\(z\in\mathcal O_K\)。适当选择原根后，\(\zeta^{-j/2}(\bar z+\zeta^j z)\) 就是 \(\mathfrak d_j\) 的实生成元。这里取了三个坐标差的全部重数；单独 \(b-c\) 的部分仍受 (98) 约束。[完整类与实际生成元 (209a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#fixed-unit-for-the-three-edge-product)

<a id="rank-six-marked-difference-and-multiplicities"></a>

**原差 \(b-c\) 上的一颗检测素能确定什么。** 设第二情形的原整数点满足 \(p\mid c\)，\(K=\mathbf Q(\zeta_p)\) 的普通 \(p\)-类群总秩为六，取 A 型单侧差 \(U=W=0,\ V=B,\ \dim B=1\)（此处为 (98) 的差素空间）。若中央的两种严格首步均失败，则有一颗 \(\mathfrak q\mid b-c\) 检测奇根式 \(Q\)。在每一颗这样的素上，\(-a/b\) 是 \(2\) 的一个 \(p\) 次根。式 (210a) 从固定域 \(K(\sqrt[p]2)\) 的单位共轭读数唯一确定这个根。将它提升为 \(R_q\in\mathbf Z_q\) 后，\(v_q(a+bR_q)=v_q(b-c)\)，包括重数被 \(p\) 整除的情形。这个唯一性来自三项标签多项式在非零点不能有三重零。[标记恢复和完整赋值 (210a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#marked-unit-above-the-coordinate-difference)

固定单位 \(\sqrt[p]2-1\) 的共轭在模 \(p\) 次幂群中生成长恰为 \(p-2\) 的循环模。其最后的非零分次由 \(\tfrac7{16}\sum i^2[1-\zeta_p^i]\) 给出，利用 Landen 三对数恒等式和权 \(-2\) 的圆分单位指数算得。在单颗素的完备化中，非零的奇读数、三个零偶读数、给定的正重数乃至一个标签承载整份重数都可同时出现。因此，这些逐素条件相容。[固定模的精确长度及当地实现 (212)–(212a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#exact-length-of-the-fixed-unit-module)

**一个使用其余两条差的严格首步判据。** 设非零偶权侧类 \(B_b\) 在第一实圆分层主化，且在底层模 \(p\) 可见。在 \(A^0=\mathrm{Cl}(F)\{p\}_\nu\) 除去 \(\langle B_b\rangle\)，得到循环群 \(T\)。再用 \(a-b,a-c\) 的每颗实素类及其原重数取商，得 \(T'\)。对每个实际标签 \(j\)，先将同一有理素 \(q\mid b-c\) 的所有实素按标签和原重数合计为 \(Y_{qj}\)。则 \(\sum_{q\mid b-c}Y_{qj}=\pi'(P_a+P_c-\lambda B_b)\)，各标签有同一右端。两侧可见、零杯积且第一实层偶权类数恰增 \(p\) 倍时，该右端为零；\(|T'|<|T|\) 也足够。此时若一个标签恰有一颗有理素的非零贡献具有最低 \(p\) 进阶，即与等式矛盾，迫使 (96) 的一个严格首步。对于实际整数点，尚缺的是迫使某个标签无法抵消。式 (212b) 把每个标签的整份贡献写成 \(F(\sqrt[p]2)/F\) 中同一对元素 \(a+b\sqrt[p]2,a+c\sqrt[p]2\) 的公因子理想的范数。这些条件依赖第二情形的原整数边。[循环商判据 (211)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#weighted-quotient-of-the-three-differences) · [带标签的公因子 (212b)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#marked-ideals-with-original-multiplicities)

还可一次比较多个标签。将标签与有理素作为两组顶点，用 \(Y_{qj}\ne0\) 连边。每颗有理素的全部实素合起来给主理想，因而该素的列和为零。两端分别对标签和有理素求和，得到 (211a) 的割等式。若删去一条边便使其连通分量断开，则该边的贡献是 \(\pm h\pi'(U)\)，其中 \(h\) 是删边后一侧的标签数，\(U=P_a+P_c-\lambda B_b\)。因此阶大于 \(p\) 的贡献不能是这种边；右端为零时，任何非零贡献都必须位于一个圈上。这也能检验每个标签都有多颗素贡献的情形。

<a id="rank-six-minimal-growth-and-exact-ideal-depth"></a>

**第一实层最小增长时的严格首步。** 在 \(K=\mathbf Q(\mu_p)\) 的普通类群总秩六、第二情形 A 型单侧差整数起点，设两条侧类模 \(p\) 均可见，且非零 \(B_b\) 在第一实层主化。令 \(A^0=\mathrm{Cl}(K^+)\{p\}_\nu\)，\(P=\mathrm{Cl}(\mathbf Q(\mu_{p^2})^+)\{p\}_\nu\)。若 \(|P|=p|A^0|\) 且 \(|A^0|>p^2\)，则指定中央范数比在 \(K^+\) 有根，或中央共轭比 \(Q\) 在 \(K\) 有根。前者给严格实步，后者给支撑严格减小的范数一态。这个结论对原重数杯积 \(C\) 的所有取值成立。

为见矛盾来自何处，设两个首步都失败。(196) 用两条原边的共同奇权根理想给出一个阶 \(p^2\) 的普通字符 \(\phi\)；生成元 \(\tau\) 在其值上乘 \(1+p\)。最小增长使 \(IP\) 恰有阶 \(p\)，其中 \(I=\tau-1\)。在 \(A^0\) 中取 \(\langle B_b\rangle\) 的循环补因子，令 \(g\) 生成它，\(|g|=p^d\)。\(IP\) 由 \(j(p^{d-1}g)\) 生成。按增广算子计算，\(\phi(IP)\) 有阶 \(p\)；按这个延拓生成元计算，其像由 \(p^d\) 的单位倍数生成。两者相等只容许 \(d=1\)。因此最小增长的剩余底层只可能是 \(A^0\simeq(\mathbf Z/p)^2\)。此时 \(P_c=0,\ P_a=\lambda B_b\) 在完整偶权类群成立。每个标签由 \(v_b\) 与 \(-w^{-1}\) 指定的两份提升在首层的完整 \(\nu\) 权类也相等。[底层与第一实层的比较 (213)–(214)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#matching-first-layer-length-and-cyclotomic-eigenvalue) · [逐标签相等 (216a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#conjugate-label-intersections-on-the-original-differences)

**由原重数检验剩余配置。** 在这个最小增长分支中，记 \(V\) 为底层普通奇权类群 \(G_\rho\) 中间循环因子的阶的 \(p\) 进赋值，\(\rho=1-\nu\)。双失败要求 \(V\ge2\)，且中央与另一侧的共同原类
\[
 D=[I_c/\bar I_c]=[I_a/\bar I_a]\in p^{V-1}G_\rho\setminus p^V G_\rho .
\]
证明将所有层的野处可开根虚单位与实类群商 \(P_s/(\tau-(1+p))P_s\) 对偶。最小增长确定了这些商，反射权的两个有理 Jordan 块使其稳定根理想群成为 \(G_\rho\) 的直和项。中央原余因子 \(R\) 上的素在奇权均额外可除一重，另一侧的原余因子 \(R_b\) 给同一个 \(D\)。所以若 \(R\) 为整数的 \(p^{V-1}\) 次幂，即有严格首步。(215) 还给出底层奇权全部三个循环因子的阶。检测 \(D\) 所需普通循环域的最小次数恰为 \(p^V\)。[精确深度、原重数及检测域 (215)–(215a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#exact-depth-of-the-common-root-ideal)

同一全局根还限制不同标签的公因子。将两份完整标签理想分别取为 \(\mathfrak d_j,\sigma_t\mathfrak d_k\)，其中 \(t^\nu\ne1\bmod p\)。每颗实素只出现在一对标签，其三差原重数在取公因子时完整保留。按标签子集求和所得割等式 (216) 表明，若完整标签类 \(P_a+P_b+P_c\ne0\)，这些公因子上的非零贡献必须连通全部 \(p\) 个标签；不连通即给严格首步。对 \(b-c\) 单独取公因子，(212b) 中两份指定上素的公因子范数恰等于底层相应公因子。目前仍须处理原根理想深度相容、且不同标签的贡献均能抵消的情形。[共轭标签与原理想 (216)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#conjugate-label-intersections-on-the-original-differences)

<a id="rank-six-side-multiplicities-and-the-longest-character"></a>

**两侧可见时的原重数。** 在上面的秩六第二情形整数点，\(I_b,I_a\) 分别由 \(R_a,R_b\) 的原标记组成，其偶权类模 \(p\) 都非零。因此两侧都有原重数素于 \(p\) 的标记，\(g_{R_a}=g_{R_b}=0\)。上一稿将 \(g_{R_b}=V-1\) 列作待研究边界；在 \(V\ge2\) 的本分支它已被可见性排除。按 (197) 留下共同相位且重数素于 \(p\) 的标记，两侧各自的奇权带重和都为零，偶权带重和却分别为 \(\bar B_b,\bar B_a\ne0\)。任一侧若只有一个非零奇权贡献，便有 (96) 的严格首步。这一重数结论也适用于两侧可见而首层增长较大的分支。[原标记上的等式 (217)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#original-side-multiplicities-and-the-common-phase)

**最小增长时，哪条线能检测共同根理想。** 设 \(W=\langle z_a,z_b,z_c\rangle\) 是原三边的 \(\nu\) 权根式空间。在底域 \(K=\mathbf Q(\mu_p)\)，归一化实单位 \(\epsilon\) 使其圆分杯积等于侧主化类 \(B_b\)。式 (218) 证明 \(z_b+\epsilon\) 给出唯一能提升到 \(p^{V+1}\) 阶的普通模 \(p\) 字符线。对任一可提升到 \(p^V\) 阶的非零模 \(p\) 字符，提升检测 \(D\) 当且仅当其根理想类在 \(\mathbf F_pB_b\) 之外。证明在第 \(V+1\) 层比较根理想的延拓与圆分作用，所得主化核恰为 \(\mathbf F_p B_b\)。[升阶字符与根理想 (218)–(218a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#longest-liftable-character-and-the-real-unit)

由同一整数点得到两项首步判据。若 \(\dim W=1\) 且 \(\gcd(1+\rho,p-1)>2\)，中央根式的 \(\nu\) 权为零，选取另一个固定其 \(1+\rho\) 权的实标签，即在 \(F=K^+\) 得到 \(p\) 次根及严格实步。若 \(\dim W=2\)，令 \(K_*=K(\sqrt[p]{z_b+\epsilon})\)。在 \(a^p-b^p,b^p-c^p,a^p-c^p\) 中至少有一整条差的所有上素都在 \(K_*/K\) 分裂，原点杯积可任意。因此三条各有一颗检测 \(K_*\) 的素，就迫使 (96) 的一个严格首步。证明先消去三个非线性余因子的全部读数，再用三条线性差给出的独立行向量。另由 (214a) 与岩泽主定理，两个奇权的四个 Bernoulli 值必须满足同一非零首位条件 (219)；任一不合也给出严格首步。对这些条件相容的整数点，一般下降仍待证明。[整条幂差与一维实步 (218b)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#splitting-on-whole-coordinate-power-differences) · [两个奇权的联立条件 (219)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#paired-bernoulli-values-at-minimal-growth)

<a id="rank-six-fourth-cusp-and-the-oriented-first-layer-ideal"></a>

**共同相位上的第四次提升。** 保留秩六第二情形 A 型单侧差、两侧偶权类可见的假设。若 (96) 的两个首步都失败，在 \(R_a\) 或 \(R_b\) 上，每颗普通类模 \(p\) 非零的原标记不仅有 (194) 的共同相位，还必须在第四级覆盖上选中同一个尖点（每侧各自固定）。检验可在底域 \(K\) 进行。令
\[
 f_3(X)=\prod_{h=1}^{p-1}(1-\zeta^h X)^{h^3},\qquad A_i^p=f_3(-i/j)
 \quad(\{i,j\}=\{a,b\}).
\]
这样的根存在；换根只将本侧标签统一平移。对固定一侧 \(i\)，所有上述原标记必须满足 \(A_i\equiv\zeta^{h_i}\pmod{\mathfrak q^{v_q(R_i)}}\)，其中 \(h_i\) 与标记无关。两颗非零标记取值不同即给严格首步。这来自三阶尖点值的消失及第四级局部 Frobenius 的奇偶限制，两侧的检验根由 \(f_3(X)f_3(1/X)\) 的显式 \(p\) 次根相联。[四次提升与显式同余 (220)–(220a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#fourth-lift-at-a-common-marked-cusp)

**中央原重数给出的严格首步。** 再设非零侧类首层主化、首层增长最小。记 \(k_+\) 为 \(1+\rho\bmod(p-1)\) 的偶代表，\(g_R=\min_{q\mid R}v_p(v_q(R))\)。若
\[
 g_R\ \ge\ v_p(B_{k_+}/k_+),
\]
则指定中央实范数比在 \(F=K^+\) 开根，或中央共轭比 \(Q\) 在 \(K\) 开根，后者给出支撑严格减小的范数一态。证明将野处局部可开根的实虚单位与反射奇权的岩泽模对偶。双失败时，\(1+\rho\) 权单位的局部可除深度恰为右侧；这个不等式使原中央因子的该权模 \(p\) 必为零，三阶实标签固定余下的权。此判据同时适用于 \(\dim W=1,2\)。另一个权 \(1-\rho\) 的深度恰为 \(\lambda_\rho-2\)。[精确单位深度及在原因子上的应用 (221)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#even-unit-depth-and-the-original-central-multiplicities)

**原重数较小时如何比较奇偶读数。** 整系数反射给出 (222) 的普通类群与一座检测 \(D=[I_a/\bar I_a]=[I_c/\bar I_c]\) 的循环类域塔。归一化的 Jacobi 和标量对数在模 \(p\) 都只给 (218) 的最长字符线，该线在 \(\dim W=2\) 的全部原坐标素上消失。因此改变 Fermat 商的标量对数，无法单独推出 (217) 所需的逐项等式。保留实际除点后则有一对具体的首层理想。在 \(C=\mathbf Q(\mu_{p^2})\) 写 \(\eta^p=\zeta\)，用 \(v_b^p=O_b\) 及 \(A_b^p=f_3(-b/a)\)，从 \(jI_a\) 上分别选 \(v_b\equiv\eta^2\) 与 \(v_bA_b\equiv\eta^2\) 的上素，保留全部原重数。两份理想范数均为 \(I_a\)。各取与自身共轭的比，其在同一个首层普通检测商的 Artin 值必须**相等且恰有阶 \(p^2\)**；失配即给严格首步。一般整数点上该等式能否成立仍未解决。[Jacobi 和读数 (222a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#which-character-the-jacobi-sum-reads) · [两份有向理想 (222b)–(222c)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#oriented-first-layer-ideal-from-the-opposite-coordinate)

对非零侧类首层主化的可见及不可见分支，(187)–(188) 已求尽另外两条原重数向量所张平面内的主除子。相应奇权单位在第三边逐素给零，式 (186) 的其余单位方向恰有 \(N-2\) 维。同一整数点又给出 \(T_a\le2(RR_b)^{3/(p-1)}<R_a\)，故全局根 \(x=-w\) 的 \(x^2/\sigma_2x\) 至少在第三边一颗素的不同共轭标记取值有别。这是另一种相位。将它与上述二阶比值或其他方向的带重符号联系起来仍属未决。式 (191) 另证侧类可见时，每个普通非超椭圆商的原六点格之饱和指数都被 \(p\) 整除。[原单位格](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#original-two-edge-unit-plane) · [带重互反与大小界](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#weighted-frobenius-and-the-third-edge-phase) · [饱和指数](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#saturation-and-the-visible-third-edge-mark)

<a id="rank-six-central-norm-and-shifted-cofactor"></a>

**用另外两条整数边检验中央实步。** 保留上段的秩六 A 型第二情形、两侧可见、非零侧类首层主化和最小增长假设。设 \(K=\mathbf Q(\zeta),\ F=K^+,\ C=\mathbf Q(\eta),\ \eta^p=\zeta\)。由同一整数点取 \(s_a^p=b+c,\ s_b^p=a+c\)。元素 \(Y_0=(s_b+s_a\eta)/(1-\eta)\) 在 \(C\) 中逐颗选中中央根理想 \(I_c\) 的提升并保留原重数。其余零点的绝对范数为明确的正整数
\[
 E=\frac{|\Phi_{p^2}(-s_b,s_a)|}{pR},\qquad R=N_{K/\mathbf Q}I_c .
\]
这里用齐次圆分多项式；\(\gcd(E,pc)=1\)。每个 \(q\mid E\) 只取满足 \(\eta\equiv-s_b/s_a\) 的素，保留 \(v_q(E)\)。若两个严格首步都失败，其余零点的有向类在首层普通类群的 \(\rho\) 分量恰有阶 \(p^2\)，范数恰为 \(-D\)。因此 \(E>1\)，这些带重标记在 (222) 的底层检测商中给出非零和。[中央提升与余因子 (224b)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#central-lift-from-the-two-integer-roots)

在同一批标记上还有一个可以直接判定中央实步的偶权读数。令 \(k=1+\rho\bmod(p-1),\ H=v_p(c)\)，\(h\) 为 (225) 中权 \(k\) 的实单位野处深度，双失败时 \(h=\lambda_{-\rho}\)。在阶 \(p^h\) 的底域射线商中，以 \(y_a,y_b,y_c\) 表示三条原根理想的 Artin 值，以 \(y_E\) 表示 \(E\) 的指定底素连同原重数的 Artin 和，均取权 \(k\)。在 (225) 的野处深度条件下，\(y_c=0\) **当且仅当**对三阶标签 \(t\) 有 \(n_t/n_1\in F^{\times p}\)，从而在同一实域严格减少素支撑。若 \(h\le2H\)，这一条件等价于 \(y_E=0\)；若 \(h\le4H-1\)，它等价于
\[
 y_E=-\frac{B_{2,\omega^k}}{\omega(2)^k}\,p(y_a+y_b)\quad\bmod p^h .
\]
任意 \(h\) 的精确值由 (225b) 的局部对数给出。上述精度来自两侧线性项的相消，留下的二次项赋值恰为 \(2H\)。双失败要求同一整数 \(E\) 的偶权和与目标只差一个恰有阶 \(p\) 的元素，且奇权和非零。从原坐标排除这两项同时成立仍是缺口。[射线判据 (225)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#even-ray-reading-and-the-two-side-denominators) · [同一余因子的读数 (225b)–(225c)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#shifted-cofactor-in-the-same-ray-group)

**首层范数的支撑。** 在双失败假设下，中央奇比 \(Q=\beta_1/\bar\beta_1\) 是 \(C/K\) 的元素范数，但每个原像都在中央 \(R\) 外至少一颗分裂素上同时有零点和极点；一个额外有理素已经足够。若能由原点构造只支于 \(R\) 的原像，(96) 必给严格首步。当 \(\lambda_\rho=3,\dim W=2\) 时，除 \(R\) 外允许一颗 \(q\mid R_aR_b\)，有该支撑的原像当且仅当此侧标记的 \(\rho\) 类模 \(p\) 非零。原理是首层完整奇权群上 \(jN=p\)，且范数障碍模 \(T\) 是底层杯积 \(\mathcal C(Q)\)，正生成原侧标记所在的直线。仅变换首层选素不会消掉公共的 \(p\) 倍。[完整理想类与指定支撑判据 (223)–(224a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#augmentation-and-the-central-norm-with-prescribed-support)

<a id="rank-six-one-residual-mark-and-the-central-cover"></a>

**由余因子的一颗素判定严格实步。** 保留上段的秩六第二情形 A 型和 (225) 的中央野处深度条件，令 \(\theta=e_k[1-\zeta]\)。两条侧边根理想的射线值之和现在给出任意所需精度的目标 \(y_E+y_c=\mathcal D_k(p(y_a+y_b))\)，其中 \(\mathcal D_k\) 是 (226) 明写的 \(p\)-进等距映射。令 \(m=p-1-k,\ x=(b+c)/c\)，并置
\[
 H_m(Z)=\prod_{i=1}^{(p-1)/2}
 \left(\frac1{(1-\zeta^i)(1-\zeta^{-i})}-Z\right)^{i^m},
 \qquad T_\zeta(x)=-\frac{(1+\zeta x)(x-1)}{((1-\zeta)x-2)^2}.
\]
在 \(E\) 的一颗原标记 \(\mathfrak q\) 上，若 \(\theta\) 的剩余类非零，则同一标记上的 \(H_m(T_\zeta(x))\) 是剩余 \(p\) 次幂 **当且仅当** 每个三阶标签均有 \(n_t/n_1\in F^{\times p}\)。此时可在 \(F=\mathbf Q(\zeta_p)^+\) 严格减少右端根理想的不同素因子数。证明来自底域恒等式 \([H_m(ab/(a+b)^2)]=-v\theta\)，其中 \(e_k[\beta_1]=v\theta\)。这给出 (229) 中目标与实际射线和相差的最后一位。[全部射线精度 (226)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#symmetric-ray-value-at-full-precision) · [单素判据 (229)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#central-test-at-one-actual-cofactor-prime)

对 \(P_\zeta(X)=(1+\zeta X)^p-(X-1)^p-1\) 的全部根取范数后，权 \(k\) 分量为零。若 \(P_\zeta\) 在 \(K\) 上不可约，例如 \(\operatorname{ord}_p(2)=p-1\)，则有一族仅依赖 \(p,k\) 的正密度有理素，其中任一素整除实际 \(E\) 即给上述严格首步。此族每颗素都允许三条线性幂及费马等式在当地成立。可约时 (229c) 给出按不可约因子的充要检验。对实际整数点，\(E\) 的原标记在 \(T_\theta/K\) 中按原重数的 Artin 和为零；即使另一个检测域中相应和非零，也容许每颗选定素在 \(T_\theta\) 分裂。尚须利用完整余因子迫使一个标记给根，或从曲线上直接得到中央覆盖的有理提升。[范数、素集与全体原重数 (229a)–(229d)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#central-test-at-one-actual-cofactor-prime) · [同一组整数的有限局部实现 (228)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#simultaneous-integral-realization-at-selected-primes)

后一途径中，中央覆盖在原点的类正是 \(-v\theta\)。当 \(\rho>\nu=p-\rho\) 时，各普通费马商上六个原点组合实际可除到第 \(\nu-1\) 级的方向，共同给三条坐标轴至少两个独立的开根组合。已校准的每商单一直线与三轴空间的交为零。所缺的是把中央轴本身放入全部可除组合的张成空间；现在的维数界允许避开中央轴。以上严格首步适用于假想的原整数点，一般实态的后继仍见下文。[中央覆盖与六点格 (227)–(227b)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#central-endpoint-cover-and-the-six-point-lattices)

**完整余因子给出的整除。** 取整个带符号中央根 \(u_c^p=p(a+b)\)，则 \(c=-u_cR\)。置 \(M=a+b+c,\ M_0=M/u_c\)。原费马等式给
\[
 u_cM\mid E-R^{p-1},\qquad v_p(E-R^{p-1})=2v_p(c),\qquad
 E/(pu_c)\in\big((\mathbf Z/|RM_0|\mathbf Z)^\times\big)^p .
\]
特别地，\(R\) 的每个原素幂都约束同一整数 \(E\)。在 \(M_0\) 上可直接取剩余根 \(u_c^{p-2}/p\)。在 \(R\) 上用中央因子的导数和 (87) 提升至原重数。所有中央素已在 \(T_\theta\) 中分裂。把有理数 \(E/(pu_c)\) 与 \(e_k[Y_0]\) 配对，首层每个驯性素轨道的 Hilbert 符号乘积都为一。要使互反律约束 \(E\) 的有向标记，还须把这些剩余根与互补权 \(1-k=-\rho\) 的根类联系起来。[完整中央支撑 (230)–(230b)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#integral-cofactor-at-its-full-central-support)

<a id="rank-six-complementary-radical-and-linear-side-phase"></a>

**侧边线性素可以给出指定的严格首步。** 考虑秩六第二情形 A 型单侧差、两侧根理想类可见、非零侧类在第一实层主化的原整数点。设 \(q\mid s_a\) 或 \(q\mid s_b\)，其中 \(s_a^p=b+c,\ s_b^p=a+c\)。在相应的费马曲线坐标 \(x=-a/c\) 或 \(-b/a\)，规范 Heisenberg 根 \(r_i(x)\) 在 \(\mathfrak q\mid q\) 处约化为 \(\zeta^{b_{\mathfrak q}}\)。若 \(b_{\mathfrak q}\ne0\) 且 \([\mathfrak q]\ne0\) 于 \(\mathrm{Cl}(K)/p\)，则 (96) 的两条严格首步至少有一条成立。特别地，若该素检测 \(\theta=e_k[1-\zeta]\)，(89) 使中央系数 \(v=-1\)，从而严格首步可指定为 \(Q\in K^{\times p}\)：支撑严格缩小，落到范数一态。此结论不需最小增长，对 \(\rho,\nu\) 两种次序均成立。证明在同一颗素上比较普通费马商的 Frobenius 深度和二阶除点值。若双失败且普通投影非零，则其共轭上素均满足 \(r_i(x)\equiv1\bmod\mathfrak q^{v_q(i)}\)。[定理、深度比较及全重数 (233)–(233a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#linear-side-primes-and-the-second-phase)

**双失败强制出现的外素。** 对两侧分别取 \((x,y)=(-a/c,-b/c),\,(-b/a,-c/a)\)，对应可见理想 \(I_*=I_b,I_a\)，原标记为 \(y=\zeta^{d_*}\)，其中 \(d_*=1,-1\)。非零普通类的素在非线性支撑满足相位 \(b=\kappa_* d^2\)，在侧边线性支撑则为 \(d=b=0\)。因此可以在这两类支撑上同时按 \(b-td\) 分组。对 \(D=p+t,\ 0\le t<p\)，把 \(r_i(x)/y^D-\zeta^s\) 在 \(pabc\) 外的有效除子记为 \(J_s\)。有
\[
 e_\nu[J_s]=-\sum_{\substack{d\ne0\\\kappa_*d^2-td=s}}
                      (d/d_*)^\nu e_\nu[I_*].
\]
若 \(\kappa_*\ne0\) 取 \(t=0\)；若 \(\kappa_*=0\) 取 \(t=1\)。两种选择都使每条边至少有一颗 \(pabc\) 外的**实际**素检测 (194) 的同一偶权特征，且重数不被 \(p\) 整除。相位 \(s\) 还指定了素在规范根上的取值。两边用同一个多项式 \(P_D\)，各自的原重数就是 \(v_{\mathfrak l}(P_D(x))\)。逐素另选局部点时这些读数可同时相容；还需使用两条边来自同一全局点。[有效除子及多项式 (234)–(234a)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#external-prime-forced-by-both-side-phases)

在 \(P_D(u)=0,\ v^p=1-u^p\) 的根域上，(235) 把实际点的三条线性幂写成两个单位比。底域普通根类若在每个相关分量均属于这两个单位比的张成空间，它就必须消去所对应的可见侧类。这给出两个仅由 \(p,D\) 及权确定的空间 \(Z_{D,a},Z_{D,b}\)。双失败迫使它们的和至多一维；若能证为二维即得严格首步。该必要条件包括外素整除多项式判别式的情形。下文 (236) 已证明这里的单分母二维条件不能实现。[两侧三个线性幂的共同限制 (235)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#external-witness-and-all-three-linear-powers)

**中央余因子的互补权。** 在最小增长分支，令 \(j=-\rho=1-k\)，\(\mathfrak E\) 为 (224b) 在底域的有向余因子理想。由 (118) 可取唯一 \(g\) 使 \(\operatorname{div}g=e_j I_c,\ pg=e_j\beta_1\)。所有在 \(p\) 外除子模 \(p\) 等于 \(e_j\mathfrak E\) 的根类构成 \([e_j N_{C/K}Y_0-g]+\mathbf F_p r_1\)。其中 \(r_1\) 是权 \(k\) 射线商的底层根类。(231a) 用同一个系数检验它们在 \(R,M_0\) 上是否都开根，中央素的一项只须计算固定圆分数 \(\Xi_j\) 的二阶剩余符号。射线域在 \(\mathbf Q(\mu_{p^s})\) 上的规范根理想线已由 (232) 显式给出。实际 \(E\) 中检测 \(\theta\) 的一颗素 \(q\)，其上素共轭所能生成的该线部分恰有阶 \(p^{\min(s,v_p(q-1))}\)；带上原重数后的条件见 (232b)–(232c)。根类的可构造性仍未迫使原定向和 \(y_c\) 为零。[指定除子与局部开根 (231)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#complementary-radical-with-the-prescribed-cofactor-divisor) · [规范根理想与原重数 (232)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#canonical-complementary-radical-through-the-cyclotomic-tower)

<a id="global-handoff-two-denominators"></a>

**第二情形的单分母上界与跨分母检验。** 设 \(K=\mathbf Q(\zeta_p)\)，\(Z_\rho\) 为 (235) 的二维普通根类空间，\(W_D=Z_{D,a}+Z_{D,b}\)。对 \(D=p,p+1,(3p-1)/2\)，根域本身就给出 \(\dim W_D\le1\)。证明在 \(P_D(u)=0,\ v^p=1-u^p\) 的一个野分量上保留了底域的三个独立类，却由两个不同的分歧跳跃证明 \(\tau(u+v)/(u+v)\) 无根，其中 \(\tau v=\zeta_p v\)。单分母二维会迫使这个商开根。故 (235) 的这一反证方案已排除。[野分量、深度及维数证明 (236)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#single-denominator-obstruction-and-two-side-resultant)

在普通总秩六第二情形 A 型单侧差、两侧可见、非零侧类首层主化且两条首步均失败时，可对每个 \(1\le t<p\) 取 \(D=p+t\)。共同相位非零时选二次式的重根标签，相位为零时选任一非零标签。两侧在这些分母都给出同一可见侧类直线的消去条件。因此 \(W_{p+1}\) 与 \(W_{(3p-1)/2}\) 若各非零而不同，即有严格首步。后一分母模 \(1-\zeta_p\) 的多项式为 \(-X^{p^2-1}\)，两坐标图 \((x,y),(-y/x,1/x)\) 不能同时落在原点。由此得到非零且素于 \(p\) 的整数结式，控制两份实际除子在同一有理外素上的公共重数。不同分母的方向、一般后继的可迭代性和全局反证均待解决。[同一侧类与重数界 (237)–(238)](research/NORM_PENCIL_COVERS_AND_LOCAL_TWISTS.md#single-denominator-obstruction-and-two-side-resultant)

<a id="second-case-class-test"></a>

### 第二情形的范数比与普通类群（2026 年 12 月 5 日）

本轮集中处理第二情形。第一情形仍须把同一整数点在多个分母处的关系传到首个非零向量。设 \(K=\mathbf Q(\zeta_p), F=K^+\)。第二情形的实态以 \(A,B\in F\) 为坐标，其第 \(i\) 个实范数是 \(n_i=(A+B)^2/(2-\zeta_p^i-\zeta_p^{-i})-AB\)。只要一个比 \(u=n_a/n_b\) 在 \(F\) 有 \(p\) 次根，后继的右端根理想就由 \(X=J_0\prod_i J_i\) 变为 \(J_0^2\)，其不同素因子的数目严格减少。[下降及互素理想分解](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

**定理【本稿推导】。** 对 \(p\ge7\) 的每个规范实态，可在 \(b=1,\ a=2,3\) 两对中选一对，使 \(u-1\) 在 \(K_\lambda=\mathbf Q_p(\zeta_p)\) 中不是 \(p\) 次幂。若这一对在 \(F\) 开根失败，置
\[
 T_j=F\big(\sqrt[p]{(u-1)u^j}\big)\subset\mathbf R\quad(0\le j<p),
 \qquad S=\{\mathfrak p_F\mid p\}\cup\operatorname{Supp}J_0 .
\]
则这 \(p\) 个不同的相对次数 \(p\) 的域**每一个**都有一个新的不分歧循环 \(p\) 次扩张。其在 \(S\) 的全部上素完全分裂，且与从 \(F\) 提升的不分歧类域独立。写 \(C_S(E)\) 为普通类群除去 \(S\) 上方的素理想类，便有
\[
       \min_{0\le j<p} d_p C_S(T_j)\ \ge\ d_p C_S(F)+1,
       \qquad d_p C=\dim_{\mathbf F_p}(C/pC).
\]

证明中的取对与降域都适用于任意后继。固定 \(b\) 改变 \(a\) 时，两个补数之比是固定圆分单位，四阶分量之差为 \(b^2(a^2-a'^2)/240\ne0\)。若 \(u\) 不能开根，在 \(L=K(\sqrt[p]u)\) 的各野分支上对下一范数比作 \(p-5\) 次有限差分，再除以一个全局圆分单位，剩余局部类全落在 \([u-1]_\lambda\) 张成的直线上。全局保留一个三维循环模，给出 \(N/K\)。在每个 \(KT_j\) 上，\(N\) 是群为 \(\mathrm{UT}_3(\mathbf F_p)\) 的不分歧扩张。在 \(N/K\) 的伽罗瓦群中，复共轭固定交换子群模三重交换子所得的一维商，这给出 \(T_j\) 上的新字符。对 \(J_0\) 的每颗素同样做局部化，得到对后继支撑的完全分裂条件。[逐步证明及同一状态的全部 \(T_j\)](research/SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)

**只需比较两个理想范数。** 置 \(E_0=F(\sqrt[p]u,\sqrt[p]{u-1})\subset\mathbf R\)，\(V(E)=C_S(E)/pC_S(E)\)。令 \(S_{\rm lin}\) 由野素及 \(J_0\) 中 \(u-1\) 在 \(F_{\mathfrak q}\) 有根的素组成。开根失败还给出**精确等式**
\[
 \dim\frac{V(E_0)}
 {\ker\overline{\mathrm N}_{E_0/T_0}+\ker\overline{\mathrm N}_{E_0/T_1}}
       = d_p C_{S_{\rm lin}}(F)+1.
\]
两个核的零化子之交里，额外的一维来自同一个不分歧字符。上界是因为该字符在双根域上的交换子给出二维空间上的交替形式，空间只有一维；交换子为零的字符全来自 \(F\)。因此即使两个 \(T_j\) 的类群都很大，只须从同一最小态的标记理想出发，证明左侧至多等于底域项，便与开根失败矛盾。一般指数仍缺这条算术上界。[两个核及共同字符的全部证明，第 7 节](research/SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)

另一个可用条件是直接强制一个后继范数幂积（指数向量模 \(p\) 非零且坐标和为零）在全部野素不分歧；对 \(p\ge11\)，在补数野局部非幂的标签对上，这同样强制原域下降。[联合分歧判据，第 7 节](research/SECOND_CASE_JOINT_WILD_INERTIA_TEST_FOR_AN_ACTUAL_NORM_COLLISION.md)

还可把 \(S\) 扩大到野素和 \(J_0J_aJ_b\) 的全部素支撑，同时把检验域换成 \(T_1,T_2\)。此时底域项只除去野素以及标记素中 \(u,u-1\) 同时为当地 \(p\) 次幂的素。相同的维数等式仍然成立。其理由是，在 \(J_a\) 或 \(J_b\) 的每颗素上，所有共轭的下一范数比在约化后都取相同的值，第一阶差分已将该值消去。这个版本可直接使用原等式中分子、分母和差的三个根理想。[三组根理想的同时分裂，第 8 节](research/SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)

### 6.1 可用的证明接口

<a id="second-case-complement-norm"></a>

**第二情形的整体范数下降定理。** 令 \(R\) 是 \(K=\mathbf Q(\zeta_p)\) 的实幂类中给出处处不分歧 Kummer 扩张的空间，\(U=K(\sqrt[p]{R})\)。若实际范数比 \(u=n_a/n_b\) 在原实域开根失败，则对任意与 \([u]\) 独立的 \(v\in R\)，补数 \(w=u-1\) 都是 \(K(\sqrt[p]u,\sqrt[p]v)/K\) 的全局元素范数。证明取 \(r^p=u\)，用 \(\mathrm N_{K(r)/K}(r-1)=w\) 检验双循环范数的一次矩。在非野分裂素处，\(r\) 有极点时全部分支赋值相等。其余情形至多有一个正赋值，它是 \(p\) 的倍数。在野素处扩张已分裂。因此每颗素的一次矩都为零。[补数引理及全局充分性](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

当 \(\dim R=2\) 时，每个失败的比值给出的是同一个域 \(U\)。固定分母标签 \(b\)，若两对都没有根，便有
\[
 \frac{n_a/n_b-1}{n_{a'}/n_b-1}
       =\frac{x_a-x_b}{x_{a'}-x_b}\in \mathrm N_{U/K}U^\times .
\]
右端的待验圆分单位与状态无关。写 \(k_1,k_2\) 为 \(R\) 的两个特征指数，取 \(0\le s\le p-3\) 使 \(s\equiv2-k_1-k_2\bmod p-1\)。当 \(s\ge4\) 时，只要一个原根 \(h\bmod p\) 对应的实圆分单位 \(\eta_h\) 不是 \(U/K\) 的元素范数，就有两个固定标签使上式不能成立。每个实态因而至少有一对能开根，给出严格下降。若 \(s\) 还是正则指标，只要某个循环 \(p\) 次首层 \(L\subset U\) 的类数 \(p\) 部分满足 \(h_p(L)=h_p(K)/p\)，即可得到所需非范数。这里 \(\dim R=2\) 与整个圆分类群的 \(p\) 秩为二是不同条件。[单位检验与首层类数，第 3、4、6 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [此前按整个类群秩的定理](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

**一维根式空间的严格下降。** 若 \(p\ge7\) 且 \(\dim R=1\)，则每一个规范实态中都存在 \(a\ne b\) 使 \(n_a/n_b\in F^{\times p}\)。这里 \(F=K^+\)。取其实根作后继，右端根理想由 \(X=J_0\prod_iJ_i\) 变为 \(J_0^2\)。各 \(J_i\) 与 \(J_0\) 互素且 \(J_i\ne\mathcal O_F\)，故不同素理想数严格减少。整数反例会给出这样的起始状态，取所有可达状态中支撑最小者即得矛盾。[根理想及后继](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md) · [一维证明，第 7–8 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

证明固定分母 \(b\)。若所有比值均无根，它们生成同一循环扩张 \(L/K\)。对任一实圆分 \(p\)-单位 \(z\) 形成的另一条独立根式线，野素处分支的 Hilbert 符号逐个平凡，前述补数引理仍适用于 \(L K(\sqrt[p]z)/K\)。因此每个 \((x_a-x_b)/(x_{a'}-x_b)\) 都是同一域的范数。McCallum–Sharifi 的理想公式于是迫使这些单位与 \(z\) 的杯积在 \(L\) 上的 Artin 像全为零。固定 \(b\) 的单位比已张成圆分 \(p\)-单位空间的全部非零偶权 \(4,6,\ldots,p-3\) 分量。余下权间的配对由 Steinberg 关系、交错性及类群权一消失处理。但一维根式空间的反射不等式保证相应奇类群权为一维、相邻偶权为零。在这两个假设下，Wake–Wang-Erickson 的推论 5.1.2 和 Fukaya–Kato 的有限层相容性保证至少一个圆分杯积在 \(L\) 上非零，矛盾。这一步引入已发表的 Hecke 代数和模符号定理。[杯积理想公式](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf) · [Wake–Wang-Erickson](https://sites.pitt.edu/~caw203/pdfs/opmf.pdf#page=11) · [Fukaya–Kato，第 0.12 节](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=4)

同一证明也适用于高维 \(R\) 中所有实际比值落在同一条被圆分杯积检出的直线时。特别地，对每个满足 \(p\nmid h(F)\) 的指数，一个不能下降的规范实态必须至少给出两条独立的实际范数比。对 \(p=37\)，还可明确固定 \(b=1\)，每个态只用 \(a=2,3\) 即有一对开根。这里增加的是对每个后继态的下降定理。此前已覆盖的整数指数范围没有因此扩大。高维时仍需排除多个独立比值同时落在各自的核中。[共线判据，第 8 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [37 的指定单位非范数](research/SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md)

<a id="second-case-157-matrix"></a>

**指数 \(157\) 的严格下降。** 在 \(F=\mathbf Q(\zeta_{157})^+\) 的每个规范第二情形实态，固定分母 \(n_1\)，其余七十七个标签的 \(n_a/n_1\) 都能在 \(F\) 开 \(157\) 次根。以下行列式已独立保证其中至少八个，足以构造严格后继；全体标签的结论见[共同分母的两行消元](#second-case-157-all-labels)。为证行列式断言，写 \(u_a=n_a/n_1,\ w_a=u_a-1\)。偶不分歧根式空间 \(R\) 恰有权 \(62,110\) 两个一维分量。这用到已核实的实类数条件、两个不规则指标及反射定理。令 \(e_\ell\) 为模 \(157\) 的特征幂等元，取 \(e_0[1-\zeta_{157}],e_2[1-\zeta_{157}]\) 两个实圆分 \(157\)-单位幂类 \(z_0,z_2\)。以两条类群权为行、\(z_0,z_2\) 为列，写出杯积 \((z_j,w_a)_S\) 的 \(2\times2\) 矩阵。补数范数引理及理想 Artin 公式表明 \([u_a]\) 同时消去两列；因此矩阵可逆就能在原实域开根。[矩阵零化的证明，第 9 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

在 \(X=a^2\) 处该矩阵为 \(T+D(X)\)，其中 \(T\) 与 \(a\) 无关。因为 \(w_a/w_{a'}=(x_a-x_1)/(x_{a'}-x_1)\)，每个权 \(s\) 的变动部分是 \((1+a)^s+(1-a)^s-2a^s\) 乘实际杯积系数。四个 \(s\) 依次为 \(96,94,48,46\)。按两行各自的首个杯积值定标，实际系数为 \(1,31,1,142\)；非零定标使用 Sharifi 的推论 5.9。于是四个多项式的次数为 \(47,46,23,22\)，首项系数为 \(14,20,58,36\bmod157\)。行列式的两项都达 \(69\) 次，且最高系数
\[
 14\cdot36-20\cdot58\equiv129\pmod {157}.
\]
每个涉及 \(T\) 的项至多 \(47\) 次，故行列式在任何状态都恰为 \(69\) 次。可用的非零平方 \(X\ne1\) 有 \(77\) 个，至少 \(77-69=8\) 个取值使矩阵可逆。[数值归一化和证明，第 4 节](research/SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md) · [Sharifi，推论 5.9](https://arxiv.org/pdf/math/0501236#page=27)

这里的下降量取右端理想含有的不同素理想个数。它取非负整数值，后继的野参数和各素的重数允许增长。取其中一个标签 \(a\)，在 \(F\) 中写 \(r^{157}=n_a/n_1\)。设 \(\mathfrak X=J_0\prod_iJ_i\) 是本态的右端根理想，因子两两互素。圆分范数差给出 \((r)=J_a/J_1\) 与
\[
 (r^{157}-1)=(\kappa)^{(2M-1)157}(J_0^2/J_1)^{157},
 \qquad \kappa=(1-\zeta_{157})(1-\zeta_{157}^{-1}).
\]
以 \(r,-1\) 为新坐标、\(J_1^{-1}\) 为公共分式理想，两个相对坐标理想恰为互素的 \(J_a,J_1\)，新态参数为 \(2M-1\ge2\)，右端根理想为 \(J_0^2\)。每个非零标签的 \(J_i\) 都非单位理想，故 \(\#\operatorname{Supp}(J_0^2)<\#\operatorname{Supp}(\mathfrak X)\)。假想整数解给出初态，行列式论证适用于每个后继，与此非负整数的严格递减矛盾。这已证明指数 \(157\) 的第二情形。另一路使用实圆分单位的有限证书，本轮复算得到单位秩 \(77\)、子式 \(30\bmod157\)，两个不规则指标为 \(62,110\)，辅助素上的分量矩阵 \(\left(\begin{smallmatrix}4&99\\14&56\end{smallmatrix}\right)\) 行列式是 \(94\bmod157\)。这些数值及其接入严格下降的条件见[独立证书与证明](research/FERMAT157_RECONSTRUCTION.md)。第一情形由相对 \(157\)-类秩为二和 Eichler 判据排除，其上界为 \(\lfloor\sqrt{158}-3/2\rfloor=11\)。[规范态与非平凡根理想，第 1–2 节](research/SECOND_CASE_INVOLUTION_DESCENT.md) · [Eichler 判据，Gras 定理 3.14](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24)

<a id="second-case-157-retained-two-primes"></a>

**\(157\) 的两处检测与原域下降。** 也可以直接把上面的有限证书代入本稿的高素保留定理。单位子式为 \(30\bmod157\)，由实圆分单位指数公式得 \(157\nmid h(F)\)。因此普通奇根式空间为零，普通偶根式只有不规则权 \(62,110\) 的两条实单位线。在同一有理素 \(q=1571\) 上选两个素理想，分别让 \(\zeta_{157}\) 约化为 \(1024,1024^2\)。两处在这两条线的读数矩阵即上述行列式为 \(94\) 的矩阵（改变离散对数底仅缩放行）。又 \(q-1=10\cdot157,\ 2^{10}\equiv1024\ne1\bmod q\)。在两个标记处，归一化共轭比的射影检验都迫使 \(A/B\equiv\pm1\)。整数方程排除正号，故两个标记都进入高因子；在仍含标记的每一后继，局部坐标比 \(r\) 满足 \(r^{157}=-1\)，仍只能取负号。所有 \(n_i/n_j\) 在这两处约化为 \(1\)，矩阵可逆遂给每一对的全局 \(157\) 次根。任选一对就在 \(F\) 中得到 \(X'=J_0^2\)，保留两个标记且严格缩小支撑。这样由同一组余数便可一直降到矛盾，整个论证只用普通类群、圆分单位和有限域计算。[两处的原始单位矩阵](research/FERMAT157_RECONSTRUCTION.md) · [分式理想下的逐层保留证明](#second-case-retained-ordinary-marks)

由后文的二维实际空间定理，指数 \(157\) 还有一条较短的证明。上面的类群输入给整个实根式环境恰为二维，Sharifi 推论 5.9 给该指数第一层圆分配对满射，故普通 Artin 对偶的共同核 \(R_0=0\)。任一规范后继都有 \(E\subseteq R\)，同一坐标对的全部分母随即给 \(E=0\)。因此在每层任选一对不同标签都能开根，并沿上述严格支撑下降。此证只用满射与二维性，避开了逐个读取杯积表；上面的 \(69\) 次行列式保留为独立的固定分母证法。[任意二维规范态定理](#second-case-visible-actual-plane) · [Sharifi 推论 5.9](https://arxiv.org/pdf/math/0501236#page=27)

<a id="second-case-high-norm-contraction"></a>

**同一步也严格降低高理想范数。** 这对所有 \(p\ge5\) 的规范第二情形实态成立。记 \(H=\mathrm N J_0,\ b_i=\mathrm N J_i,\ C(M)=p^{2M-1}4^{-g/p}\)。每个实嵌入下均有 \(n_i\ge(A+B)^2(x_i-1/4)\)。由 \(\mathrm N(x_i-1/4)=1/(4^g p)\) 和 \((A+B)=(\kappa)^{Mp-g}D J_0^p\)，取范数后约去公共理想 \(D\)，得到每个 \(b_i\ge C(M)H^2\)。因此完整右端理想的绝对范数也严格下降。若 \(e=\{i,j\}\) 确有根，令 \(H'=\mathrm N J'_0\)。在全部实嵌入对 \(1,r,\ldots,r^{p-1}\) 用严格算术几何平均，再代入 \((r^p-1)\) 与 \((r-1)\) 的理想分解，得到 \((b_i b_j)^g(H')^p<H^{2p}\)。两式合并即
\[
                         H>C(M)^g(H')^{p/2}.
\]
这样，对给定起点，强迫有限次真实开根已有明确的反证阈值。连续 \(L\) 步要求 \(H_0>p^{(M_0-1)(p^L-1)}\)，专题式 (4a.3) 还保留了其余正因子。指数 \(157\) 的行列式在每层都强迫开根，故亦与此界矛盾。对一般指数仍需证明有足够多次可用的根。[任意规范态的范数下降与迭代，式 (4a.1)–(4a.3)](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#uniform-high-norm-descent)

<a id="second-case-common-denominators"></a>

**用不同分母约束同一状态。** 对一般 \(p\ge7\)，以 \(X=a^2,\ Y=b^2\) 表示两个标签，令 \(V_X=[n_a/n_1]\in R\)。共同坐标给出精确等式
\[
 [n_a/n_b-1]=[(A+B)^2/n_1]+[x_a-x_b]-V_Y .
\]
最后一项记录了改变分母的代价。对一个纯权圆分 \(p\)-单位 \(z\)，若交替形式 \((U,V)\mapsto\chi_V((z,U)_S)\) 在实际比值张成空间上为零，各边便共用同一个线性泛函。对三角形的三条有向边相加，这个泛函消去。若该行在有效偶权 \(s\ge4\) 中只检出一个，记其在 \(R\) 上的线性泛函为 \(\lambda\)。则 \(s\ge8\) 时所有 \(\lambda(V_X)\) 恒为零，\(s=4,6\) 时 \(\lambda(V_X)=c+d/X\)。理由是 \(\sum_{1\le j<s/2}2\binom{s}{2j}X^jY^{s/2-j}(\lambda(V_X)-\lambda(V_Y))\) 必是两个单变量函数之差。在非零平方群上比较字符，任何非常数项都要求频率为 \(-1\)，且内部偶二项式系数全相等。对 \(s\ge8\)，仅比较 \(\binom{s}{2}\) 与 \(\binom{s}{4}\) 就迫使 \((s-6)(s+1)=0\bmod p\)，矛盾。参考标签 \(V_1=0\) 给出常数值。[完整的标签函数证明](research/SECOND_CASE_TRIANGLE_RELATIONS_FOR_COMMON_COORDINATE_CUP_VALUES.md) · [共同项与分母修正，第 10 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

**两独立方向的推论。** 设 \(R\) 恰有两个不同的一维权 \(k,k'\)。取辅助权 \(\ell=2-k'\) 或 \(-k'\)（均按模 \(p-1\)）。在 \(k'\) 方向，标签差所给权为 \(0\) 或 \(2\)，其变动部分为零。唯一可能的交替修正要求 \(\ell+k+k'=2\)，与 \(k\ne0,2\) 矛盾。如果另一方向的有效权 \(s=2-\ell-k\) 的标准代表至少为八，且该行在 \(k\) 上的实际杯积非零，则全体范数比的 \(k\) 坐标为零。单独这一个非零值就排除了非共线态；若剩下的直线被圆分杯积检出，上一节的共线定理随即给出严格下降。在一般高维空间，也可逐次消去已检出的投影。在多条权同时出现时，按平方群字符分解得到只依赖 \(p\) 的线性方程；要导出全局矛盾，仍须使允许的标签在至少两个位置取同一值。[两权推论](research/SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md) · [多权线性方程与逐层消元，第 4–5 节](research/SECOND_CASE_TRIANGLE_RELATIONS_FOR_COMMON_COORDINATE_CUP_VALUES.md)

**任意大小的素指数的双权定理。** 仍设 \(R\) 恰有两个不同的一维权 \(k_1,k_2\)。若 \(k_1+k_2\ne p+1\)，且一个指定杯积 \(([p],[1-\zeta_p])_S\) 在这两个对应类群分量上的投影均非零，则第二情形每个规范实态的**全部范数比**都能在 \(F\) 开根。这一次无需为每条权预先找单独的检测单位。取同一输入 \(p\) 后，三角形方程的混合字符列按半权 \(h,H=(p+1-k_i)/2\) 分开；一般反射论证加一份有界整数子式检验只留下五个成比例的位置。四个由同一状态的单变量项排除，最后一个由 \(1+\zeta_p^a\) 的 Steinberg 关系迫出另一条非零杯积排除。由此得到原域严格下降。对 \(p<1000\)，所需杯积非零性由 Sharifi 推论 5.9 保证。对任意 \(p\) 的证明保留该算术假设。此双权范围的相对类秩为二，Eichler 定理另行排除第一情形。[双权定理、有限计算及最后一个例外的证明](research/SECOND_CASE_TWO_DISTINCT_WEIGHTS_TESTED_BY_THE_PRIME_P.md) · [Sharifi，推论 5.9](https://arxiv.org/pdf/math/0501236#page=27) · [Gras，定理 3.14](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24)

<a id="second-case-parallel-planes"></a>

**非共线态也可在原域严格下降。** 在同一规范实态写 \(\Gamma=(\mathbf F_p^\times)^2,\ V_X=[n_a/n_1]\ (X=a^2)\)。取一个二维方向 \(W\)，若圆分类 \(\theta_s=e_s[1-\zeta_p]\) 给出的交替形式在 \(W\) 上非零，即 \(\omega_{\theta_s}|_W\ne0\)，记 \(s_*\) 为具有此性质的最大偶数 \(s\ge4\)。若 \(W\) 的任一平移含有超过 \(\lceil s_*/4\rceil+1\) 个标签，则其中两个不同标签的范数比在 \(F\) 有 \(p\) 次根。这也适用于所有标签的仿射张成维数超过二的情形。

事实上，若平面内没有两个 \(V_X\) 相同，对同平面的每对不同标签 \(X,Y\)，共同坐标的补数等式给 \(C+\sum_s c_s f_s(X,Y)=0\)，其中 \(c_s\) 是 \(\omega_{\theta_s}|_W\) 相对一个面积形式的系数，\(C\) 在该平面上固定，\(f_s(X,Y)=2\sum_{0<i<s/2}\binom{s}{2i}X^iY^{s/2-i}\)。令 \(d=s_*/2\)。左边乘 \(X-Y\) 后在这些标签的整个笛卡儿积上消失。但其最高次部分含非零单项式，两变量指数都不超过 \(\lceil d/2\rceil+1\)。在每个变量分别除以标签集合的首一消失多项式，只要标签多于此界，该项保留，从而矛盾。于是确有 \(V_X=V_Y\)；由 \(F\) 内的根构造后继，其右端根理想的不同素因子数严格减少。[两变量的系数及原域下降，第 11–12 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

**分布在两个平行平面上的一般后继。** 设所有标签分布在方向 \(W\) 的两个平移中，且恰有一个 \(s\ge4\) 的交替形式在 \(W\) 上非零。这一单权条件在 \(W\) 对伽罗瓦群稳定且可检出时自动成立，因为 \(\bigwedge^2 W\) 只带一个特征。对 \(p\ge37\)，这种态必有严格后继；两片中的标签怎样分布都可以。

证明令 \(g=(p-1)/2,\ d=s/2\)。假设所有标签类互异。较大的一片至少有 \(\lceil g/2\rceil\) 个标签，上一段迫使 \(d=g-j,\ 1\le j\le3\)。在一片中固定实际分母 \(Y\)，对其余标签写 \(X=Yz,\ z=b^2\in\Gamma,\ z\ne1\)。共同坐标等式要求
\[
       (1+b)^{-2j}+(1-b)^{-2j}-2-2z^{-j}
\]
在这些 \(z\) 上取同一常数。因为 \(2d=p-1-2j\)，这就是原二项式行在非对角比值上的值。减去该常数，再乘 \(z^j(1-z)^{2j}\)，得到次数至多 \(3j\) 的多项式；在 \(z=0\) 它取值 \(-2\)，所以每片至多含 \(3j+1\) 个标签。两片至多 \(6j+2\le20\) 个，与 \(g\ge21\) 矛盾。当 \(p=37,41\) 时，按实际比值 \(z\) 对同片边计数，迫使最大一片的标签组成指数二子群的陪集；对子群上的二项式系数消元也得到矛盾。更小的素数均为正则素数。于是这给出了真实相等的两个幂类，在原实圆分域开根后支撑严格变小。此证用到第二情形的补数等式，对任一满足假设的后继同样有效。[逐片分母证明及多权推广，第 14 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

**有理整数初态允许多个权。** 对 \(p>121\)，只须 \(\omega_{\theta_s}|_W\) 中至少一项非零，即可从任意这样的双平面整数初态严格下降，\(W\) 也可不稳定。事实上，整数坐标使 \(\Gamma\) 的生成元 \(\gamma\) 按 \(V_{\gamma X}=\sigma_\gamma V_X+V_\gamma\) 作用。两平面的仿射包至多三维，记录标签在哪一片的二值序列满足至多三阶的仿射递推，周期至多六。因此分别保持两片的子群阶至少十一；在该子群上提取全部分母的系数便与无碰撞矛盾。对一般后继，这个保片子群条件若能另证，亦足以处理多个权。[整数起点的周期界与一般态的子群判据，第 12–13 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

<a id="second-case-three-actual-integer-weights"></a>

**整数起点的实际三维空间。** 取 \(E=\langle[n_a/n_1]\rangle\)，容许整个实不分歧根式空间有任意维数。因为坐标是有理整数，\([n_a]=\sigma_a[n_1]\) 且这些类的平均为零，\(E\) 也由各 \([n_a]\) 张成。若 \(\dim E=3\)，三个实际偶权各贡献一条线，且由杯积与 Artin 字符组成的三线性形式 \(H\) 必满足 \(H|_{E^3}=0\)。

反设 \(H|_{E^3}\ne0\)。它是体积形式，将任何测试类在 \(E\) 上的交替二形式唯一表示成 \(H(-,v,-)\)。按三个实际权 \(k_i\) 取坐标，以标签 \(1\) 为分母，全部实际边的等式要求对所有 \(a\in\mathbf F_p^\times\)，向量
\[
       \big(t_iP_{k_i}(a)-1\big)_{i=1}^3,\qquad
       \big(a^{k_i}-1\big)_{i=1}^3,\qquad
       P_k(a)=(1+a)^k+(1-a)^k-2-2a^k
\]
线性相关，其中 \(t_i\) 只由三个方向决定。取最小两权 \(k<l\)，将两行子式按 \(a^{p-1}=1\) 归约。在连续的两个偶次 \(u,u+2\)，其中 \(u=\max(2,k+l-(p-1))\)，只有未平移的二项式系数有贡献。若两个系数标量均非零，则相除迫使 \(k+l-2u-1\equiv0\bmod p\)，但该整数严格介于零和 \(p\) 之间。若有一个标量为零，则二者皆为零，原子式会要求不同特征 \(a^k,a^l\) 恒等。故三维起点与 \(H|_{E^3}\ne0\) 矛盾。对一般实坐标，若 \(H\) 确实非零，所有不同实际点之间的连线仍须经过一个由共同坐标确定的仿射子空间。[一般态的割线与整数三权反证，第 15–16 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

进一步，对任何实际维数至多三的第二情形整数起点，都有
\[
       \omega_{\theta_s}|_{E\times E}=0 \qquad (s=4,6,\ldots,p-3).
\]
因此，只要某个有效圆分权在候选实际空间中检出一对向量，就能直接排除这个整数起点。三维时，上一步消去常数项，剩下一个三阶斜对称矩阵。若其中一个有效系数非零，另外两个也必须非零，各行便要求三组不同的移位二项式系数彼此成比例。将指标按模 \(p-1\) 排列：次序倒转时有一个次数只收到一列的非零贡献；次序相同时，连续偶次的系数比或最低权 \(4,6\) 的支撑大小给出矛盾。二维时只需用一个非空真区间不能被非零平移保持。这里的 \(s\) 是随分母变化可读出的权；权零和权二另作处理。[实际维数至多三的消失定理与全部边界，第 17 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

<a id="second-case-five-actual-weights"></a>

**整数起点的四维和五维空间。** 设 \(E=\langle[n_a/n_1]\rangle\) 为同一对整数坐标实际给出的幂类空间。对任一素指数，只要 \(\dim E\le5\)，便有
\[
 H|_{E^3}=0,\qquad \omega_{\theta_s}|_{E\times E}=0
                          \quad(s=4,6,\ldots,p-3).
\]
因而在候选 \(E\) 上算出一个非零的上述配对，即可排除这个起点，环境类群的秩可以任意大。证明利用整数共轭轨道每个权只出现一条线。三个不同半权的和必须模 \(g=(p-1)/2\) 等于一，才可能给出非零三元配对；任意两个半权至多有一个伙伴。五维时至多有两个非零三元组。若恰有两个，对逐边等式的二项式系数作有限差分，每一组都必须含两个小半权 \(u,v\) 和一个大半权 \(g+1-d\)，其中 \(d=u+v\)。选 \(d\) 最大的一组，在 \(u\) 行读取位置 \(v\)，非零读数又要求存在 \(d'>d\)。其余组数、四维行和差分界以下的有限指数见专题完整证明。全部配对消失的候选仍须检验能否产生真实整数坐标。[四维与五维定理及有限部分](research/SECOND_CASE_THE_FOUR_DIMENSIONAL_ACTUAL_INTEGER_RADICAL.md)

<a id="second-case-sparse-actual-fourier"></a>

**从同一对坐标的全部分母取得原域根。** 记 \(R_0\subset R\) 为在每一对圆分 \(p\)-单位杯积上 Artin 读数均为零的不分歧根式类。取任意规范第二情形实态，令 \(V_X=[n_a/n_1]\)，其中 \(X=a^2\) 遍历模 \(p\) 的非零平方。把 \(V_X\) 唯一写为 \(\sum_{\nu\bmod g}u_\nu X^\nu\)，以 \(r\) 计其非零的非常数频率。若 \(r=0\)，则由 \(V_1=0\) 已得全部原域根。对 \(r\ge1\)，有
\[
       g\ge2B_r,\qquad B_r=(3r+1)(8r^2-2r-1)+r+2
       \quad\Longrightarrow\quad V_X\in R_0\ \text{对每个 }X.
\]
若此态的实际幂类空间与 \(R_0\) 交于零，便可任选两个不同标签在原实域开根并严格下降。证明保留分母变化产生的 \(H(z,V_Y,V_X)\)，同时对两个标签展开。在总频率 \(t\) 的一行，二项式列的反射差只有至多 \(r\) 个位置受到右边影响，至多 \(r\) 条有效列参与。差分行列式使每条有非零系数的列的半权至多为 \(B_r\)。若某个 \(u_\nu\) 有可被圆分杯积检出的分量，则同一个方向有一对非零输入，其中较大半权严格超过 \(g/2\)，与前界矛盾。[逐边等式、端点及全部后继的证明，第 1、3–4 节](research/SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md)

整数初态满足 \(r=\dim E=m\)。因此只要实际出现一个可检出方向，就必须有 \(p<96m^3+8m^2-16m+5\)。当 \(g\ge2B_m,\ m>0\) 时，反射另迫使实类秩至少为 \(\lceil m/2\rceil\)。如果各个实际半权都大于 \(B_m\)，还可对任意实伪单位测试消去所有有效行，得到同一个多循环域上的元素范数。后者仍需用额外的算术条件才能推出原域根。对一般后继，实际幂类包虽可能仍小，展开的频率数却可能增加。[实际维数与类群反射，第 5 节](research/SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md) · [任意多个辅助根式的共同范数](research/SECOND_CASE_SIMULTANEOUS_NORMS_FROM_THE_ACTUAL_INTEGER_RADICAL_FIELD.md)

若 \(p\equiv1\bmod4\)，还可保留实域的对合 \(\sigma\)。在参数 \(t=AB/(A+B)^2\) 受其固定的状态，\(V_{-X}=\sigma V_X+V_{-1}\) 且 \(\sigma V_{-1}=-V_{-1}\)。若上述频率条件成立且 \(R_0\) 没有变号分量，就有 \(V_{-X}=V_X\)，即使 \(R_0\ne0\) 也能选每一条对合边下降。取根后的新参数仍受 \(\sigma\) 固定。特别地，若环境恰有四个不同单权且所有未被检出的权均受对合固定，四权定理对每一规范态都消去可见方向，因此可一直下降，不需在后继重新估计频率数。[共同周期、对合边及可重复条件，第 6 节](research/SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md)

**第一情形的检查。** 原整数边仍有同一坐标恒等式 \(n_i=(A+B)^2x_i-AB\)。但对 \(p\ge7\)，第一情形满足 \(p\nmid A+B\)，每一对不同标签的 \(n_i/n_j\) 在唯一的野完成中已经没有 \(p\) 次根。写 \(t=AB/(A+B)^2\)，去掉剩余常数后，若 \(t\not\equiv1/12\bmod p\)，野素展开在二次项即给障碍；例外值依次检查四次及六次项也得到障碍，\(p=7\) 在四次为止已经足够。因此上述实际幂类落在不分歧空间及据此严格下降的论证专用于第二情形。指数 \(157\) 与下文的秩八小跨度族在第一情形都另用 Eichler 判据。[两种情形的逐边等式与野素展开，第 1–2 节](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

有一条关于整数标签的必要条件可同时使用。在整个 \(F^\times/F^{\times p}\) 内，令 \(S\) 为 \([n_1]\) 的非恒定实际半权集合。因为 \([n_a]=\sigma_a[n_1]\)，任一整数起点的两个标签 \(X,Y\) 给出同一幂类，当且仅当 \((X/Y)^j=1\) 对所有 \(j\in S\) 成立。故第一情形的上述野素不相等迫使 \(\gcd(g,\{j:j\in S\})=1\)；第二情形若原整数态没有下降边，也必须满足同一条件。在第一情形，这里在全体幂类中读 \(S\)，其权不受第二情形的不分歧根式空间约束。[整数轨道的共同周期，第 6 节](research/SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md)

<a id="second-case-157-all-labels"></a>

**\(157\) 可以把八个标签加强到全部七十七个。** 依次取辅助权 \(46,96\)，使用上文同一组真实杯积。权 \(46\) 的行只随 \(R_{62}\) 的输入变动，有效权 \(50\)、杯积系数 \(56\)。权 \(96\) 的行只随 \(R_{110}\) 的输入变动，有效权 \(108\)、杯积系数 \(103\)。两个系数模 \(157\) 均非零。三角形关系逐一消去这两条坐标，故每个规范实态中 \(V_X=0\) 对所有 \(X\) 成立，任意不同标签的 \(n_a/n_b\) 都在 \(\mathbf Q(\zeta_{157})^+\) 中有 \(157\) 次根。每一对均给出支撑严格更小的后继。[两行的输入、定标和复算，第 5 节](research/SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md) 对照公开数据中 \(p=157,\ r=62,110\) 的原始两行，各有 78 项；按 \(i=1,155,111,61\) 读取，分别为 \((1,31,56,156)\) 与 \((1,142,15,103)\)。这同时核定了前面行列式使用的末项与此处逐权消元的两项。[Sharifi 原始配对表](https://www.math.ucla.edu/~sharifi/pairs) · [非零归一化，推论 5.9](https://arxiv.org/pdf/math/0501236#page=27)

也可用正整数理想范数直接核查这一步的严格性。记 \(p=157,\ g=78,\ H_0=\mathrm N J_0\)。在规范态中 \((n_i)=D^2J_i^p,\ (A+B)=(\kappa)^{Mp-g}D J_0^p\)。每个实嵌入都有 \(AB/(A+B)^2\le1/4\)，而 \(\mathrm N(x_i-1/4)=1/(4^g p)\)。取范数得 \(\mathrm N J_i\ge p^{2M-1}4^{-g/p}H_0^2>H_0^2\)。于是从任何一条有根的边取后继，都有 \(\mathrm N\mathfrak X'=\mathrm N(J_0^2)<\mathrm N(J_0\prod_iJ_i)=\mathrm N\mathfrak X\)。这里允许公共理想 \(D\) 非主；后继仍满足同一个两权开根定理，故假想整数解将给出正整数的无限严格递减序列。[实嵌入的范数估计](research/SECOND_CASE_SIMULTANEOUS_ROOTS_AT_INTEGER_PRIMES.md) · [开根后的规范态](research/SECOND_CASE_INVOLUTION_DESCENT.md)

所以指数 \(157\) 的两个情形都已在本稿闭合。第二情形的下降量 \(\#\mathrm{Supp}(\mathfrak X)\) 及 \(\mathrm N\mathfrak X\) 均在固定域 \(F\) 内定义，每个新态都能再用同样的两行杯积。这条固定指数证明中，只用“至少八条边”的 \(69\) 次行列式也足以在每层选出严格后继；“全部七十七条边”另用共同分母的两行非零读数 \(56,103\bmod157\)。第一情形只用前述相对类秩判据。[两情形的算术输入与严格后继](#second-case-157-matrix)

若只追踪从整数点出发的一条链，还可以把选择固定在两对对合标签上。取 \(v^2=-1\bmod157\)，每一层的 \(\{1,v\},\{2,2v\}\) 中至少一对具有单射的杯积矩阵，开根后的均值仍保证可以在这两对中继续选。这给出仅用相同两对标签的严格下降。[固定两对标签的矩阵及全部系数，第 4 节](research/SECOND_CASE_PROPAGATION_MODULO_THE_SPAN_OF_SINGULAR_INVOLUTION_MATRICES.md)

也可直接使用下文的双权定理。这里 \(62+110=172\ne158\)，两分量各一维即足以推出全部比值开根。[一般双权定理](#second-case-two-weight-descent)

对从整数起点可达的状态，还能追踪共同常数随下降的变化。取 \(D_{ab}=[x_a-x_b]-2[p]\)，在使分母修正消失的测试行上写 \(N_{ab}=M(D_{ab})\)。初始矩阵参数 \(C=0\)，若 \(N_{ab}-C\) 满列秩则该对能开根，后继参数恰为 \(2(C-N_{ab})\)。因此只须从零沿满秩边走到一个可重复的有向回路，就能无限严格下降。对 \(157\) 用两对固定标签 \((2,1),(3,1)\) 即可，两个矩阵的行列式铅笔是 \(82x^2+101xy+108y^2\)，其判别式 \(54\bmod157\) 是非平方。此法直接用共同坐标来控制整个下降过程。[全局均值、递推及两固定标签的证明，第 4 节](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

**两种情形能共用的式子。** 置 \(t=AB/(A+B)^2,\ P_i=[x_i-t],\ C_{ij}=[x_i-x_j]\)。对第一情形的假想整数解和第二情形的所有规范实态，都有
\[
             (P_i-P_j)\smile C_{ij}=P_i\smile P_j .
\]
这是 \(p\) 外伪单位的整体杯积等式，可联立同一 \(t\) 的所有边。在第一情形的整数起点，\(p\nmid AB(A+B)\)。野素处的展开却给出 \(n_i/n_j\) 对 \(i\ne\pm j\) 均非局部 \(p\) 次幂。因此第一情形不能沿用上文要求 \([n_i/n_j]\in R\) 的严格下降。可改用整数性 \(P_i=\sigma_iP_1\)，把逐边等式限制到由 \(A/B\bmod p\) 指定的局部化纤维；当 \(\dim R\le2\) 时，\(R\smile R=0\) 使它成为同一个未知根式的仿射线性方程组。某剩余类若无解，即可排除；还缺对全部剩余类的不相容证明。[两种情形的逐边等式、野素展开与第一情形判据](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

<a id="second-case-two-weight-descent"></a>

**两条不同单重根式权的下降定理。** 设 \(R\) 恰有权 \(k_1,k_2\)，两分量各一维。若 \(k_1+k_2\ne p+1\)，则对该素指数，第二情形的每个规范实态中，全部 \(n_a/n_b\) 都在 \(F=\mathbf Q(\zeta_p)^+\) 中有 \(p\) 次根。若 \(k_1+k_2=p+1\)，同一结论只需每个对应负类群分量都被某一对圆分 \(p\)-单位的杯积检出；特别地，\(p\nmid h(F)\) 已足够。这里两个分量可以用不同的单位检出，因而已消去上面关于指定输入 \([p]\) 的非零假设。开根把右端根理想的支撑从 \(J_0\prod_i J_i\) 严格缩至 \(J_0^2\)，排除了任何可达的最小态。第一情形在同一单重双权范围，仅凭相对类秩等于二就由 Eichler 定理排除。[双权定理与原域后继](research/SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md) · [Gras，定理 3.14](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24)

消去分母项的理由是它在 \(R\) 上给出交替形式。在两个单重分量之间，只有一个辅助权可能使该形式非零。对一个被检出的目标，从真实杯积中选取两个不同的纯权单位，把其中一个放在辅助位置，另一个读取实际范数比的投影。三角形的两列分类和圆分 Steinberg 关系保证可以避开那个辅助权，同时保留一个至少为八的有效权。其读数在所有标签上恒定，参考标签的读数为零。因此全部比值落入剩下的一条纯权直线。在这条线上交替形式恒零，另一分量的检出遂使全部比值开根。专题给出两种选取辅助单位的证明；其中一份仅使用内侧半权分类，另一份直接给出最高两个半权的分类。[内侧选择，第 1–2 节](research/SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md) · [完整两列分类及另一证明](research/SECOND_CASE_EDGE_WEIGHTS_IN_THE_TWO_COLUMN_TRIANGLE_SYSTEM.md)

非共振时还能去掉剩下的算术假设。记 \(r_j=\dim(\mathrm{Cl}(K)/p)^{(j)}\)。两奇权 \(d_i=1-k_i\) 均满足 \(r_{d_i}=1\)。若相邻偶权 \(r_{2-k_i}\ne0\)，反射定理迫使 \(k_i-1=1-k_j\bmod p-1\)。\(j=i\) 时只能来自 \(\mathbf Q(\sqrt{-p})\) 的奇二次权，而该域类数小于 \(p\)。\(j\ne i\) 时恰给 \(k_1+k_2=p+1\)。所以非共振时两相邻偶权自动为零。Wake–Wang-Erickson 的推论 5.1.2 和 Fukaya–Kato 的有限层相容性随即使两负类群分量都被圆分杯积检出。共振时，上述反射论证留有相邻偶权；若有关底层奇类群分量的阶恰为 \(p\)，也可用特征级数的单重因子得到该分量的检出。[逐权与单重因子论证，第 3–4 节](research/SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md) · [Wake–Wang-Erickson](https://sites.pitt.edu/~caw203/pdfs/opmf.pdf#page=11) · [Fukaya–Kato](https://math.ucla.edu/~sharifi/sharificonj.pdf#page=88)

若 \(R\) 恰有两条不同的权而允许任意重数，两个目标权上的圆分杯积共同检出 \(R\) 的每一个非零向量也足以推出全部开根。证明对每个非零根式方向分别选检测行；只要求读数在该方向非零。每个非零投影至少有两组互不相交的内部非零权对，四个不同的输入可避开至多三个产生交替修正的辅助权。对高重数，这里的全体方向检出仍是算术条件。[任意重数的精确假设和证明，第 5 节](research/SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md)

**一个变号方向可与多个不变方向并存。** 当 \(p\equiv1\bmod4\) 时，设 \(R\) 在实域唯一对合下的变号空间由 \(E\) 张成，允许不变空间任意维。对合固定参数 \(t\) 的状态中，将标签 \(X=b^2\) 与 \(-X=(vb)^2\) 配对，\(v^2=-1\bmod p\)。给定实圆分 \(p\)-单位 \(z\)，用 \(\psi(q)\) 记 \((z,q)_S\) 在 \(E\) 上的 Artin 值。若任何一条边的 \(d_X=\psi([x_b-t]-[x_{vb}-x_b])\ne0\)，这一对能开根。其后继仍保持对合，且后继各边读数的平均值恰为 \(2d_X\)。故可一直选择非零边，直到与严格递减的支撑矛盾。相应的纯权判据仅检验一个杯积以及一个模 \(p\) 标量；当被读取的权在不变根式空间中缺失时，就无需对该空间的其余权加任何秩界。[平均公式及纯权下降条件](research/SECOND_CASE_PROPAGATION_OF_AN_INVOLUTION_CUP_VALUE.md)

<a id="second-case-involution-active-weights"></a>

**一条可检出的变号线足以让对合下降的情形【本稿推导】。** 设 \(p\equiv1\bmod4,\ g=(p-1)/2\)。取 \(F\) 的唯一对合 \(\sigma\)，设实不分歧根式空间 \(R\) 中恰有一维在 \(\sigma\) 下变号，且这条线可由第一层圆分 \(p\)-单位杯积检出。以 \(w\) 计 \(R\) 的不同特征权数，置
\[
 T(w)=2(2w+1)(16w^2-6w-1)+1 .
\]
若 \(g\ge2T(w)\)，则第二情形无解，允许不变权有重数。事实上，对任何 \(\sigma\) 固定的参数，每一奇频向量都落在同一条变号线上。在共同坐标的双变量边方程中，若检出该线的高半权 \(h>g/2\) 为奇数，交替性使全部奇数位置的右端为零，步长二的差分行列式迫使 \(h\le T(w)\)。若 \(h\) 为偶数，假设每条对合边均无根，补数零化就把不变方向的相应读数限制在一个非恒定频率上。边方程的右端至多余两个例外位置，仍得 \(h<T(w)\)。两种情况均产生一条对合边的原域根。整数参数受 \(\sigma\) 固定，取这条边的唯一实根 \(r\) 后 \(\sigma r=r^{-1}\)，后继参数 \(-r/(r-1)^2\) 仍然对称。指数 \(157\) 处证明的同一支撑下降遂可在每一步采用。这里计数的是域的权，后继本身的频率数无需控制。[奇数行、两个例外位置及统一界的证明](research/SECOND_CASE_ODD_FOURIER_ROWS_AND_THE_SINGLE_ANTI_INVARIANT_DIRECTION.md)

还可在一个实际起点判别是否能启动整条下降。若上述变号线由 \(U\) 张成，取纯权圆分测试 \(z\) 及不变权 \(s\in4\mathbf Z,\ 4\le s\le p-3\)，使 \(\psi(\theta_s)=H(z,\theta_s,U)\ne0,\ \gamma_s=2(-4)^{s/4}-4\ne0\bmod p\)。若 \(\psi\) 消去该态所有实际范数比，非恒定函数 \(\gamma_s X^{s/2}\psi(\theta_s)\) 迫使某个 \(d_X\ne0\)。此后均值公式逐层给根。更一般地，对任意正维变号部分都可把边读数写成矩阵 \(B_X\)，令 \(Q\) 为其均值，则 \(B_X[n_{vb}/n_b]=0\)，沿实际开根边有 \(Q'=2B_X\)。在包含全部可达矩阵的固定空间中，模去有非零核的矩阵的线性张成；若一个整数起点的 \(B_X\) 在商中非零，则它单射，开根后均值在商中仍非零，因而也得到全链严格下降。所需非零性及单变号线的权约束均可在原整数起点表述。两种判据使用第二情形独有的规范实态。[一层实际权足以启动下降](research/SECOND_CASE_PROPAGATION_OF_AN_INVOLUTION_CUP_VALUE.md) · [矩阵商、整数点的逐权条件及 \(157\) 的两个固定标签对](research/SECOND_CASE_PROPAGATION_MODULO_THE_SPAN_OF_SINGULAR_INVOLUTION_MATRICES.md)

在共振双单权且 \(p\equiv1\bmod4\) 时，还有一个只检验变号方向的充分条件。若 \(([p],[1-\zeta_p])_S\) 在该方向有非零投影，则对合不变参数的每个规范实态都有一对标签 \(X,-X\) 给出原域根，所得后继仍对合不变。证明把边方程取在 \(Y=-X\) 上。若所有变号坐标均非零且分母交替项非零，该方程把不变坐标限制为单一频率，再比较混合系数即得矛盾。交替项为零时可直接分离两列。因此只须沿整数初态可达的对合边下降。[变号方向的单投影证明](research/SECOND_CASE_RESONANT_WEIGHTS_AND_THE_INVOLUTION_SUCCESSOR.md)

<a id="second-case-nearby-weights"></a>

**多个邻近权的严格下降。** 以 \(a_i=(p+1-k_i)/2\) 表示 \(R\) 的全部非零权对应的整数，排成 \(a_1<\cdots<a_w\)，置 \(g=(p-1)/2,\ D=a_w-a_1\)。若 \(w\ge2,\ 3a_w\le g,\ a_1\ge8D+5w-2\)，且各分量均为一维，则每个规范第二情形实态的所有 \(n_i/n_j\) 都在 \(F\) 开根。容许任意重数时，只须加上圆分杯积能检出各分量中每个非零方向的条件。此判据未给 \(w\) 设固定上限。

证明每步选尚存的最大目标半权 \(a\)。在该分量上取一个被检出的非零方向，取一对杯积非零的内部输入 \(m+n=g+a,\ m>n>a\)。于是 \(m>2a\)，所有可能的分母修正权 \(a_i+a_j-1\) 都小于 \(m\)。来自共同坐标的混合频率方程中，只剩半权为 \(h_i=n+a_i-a\) 的二项式列。若这些非零列相关，把关系除以最高半权的二项式系数并补回各短列端点，可得次数至多 \(2D\) 的多项式。频率反射迫使补值后的等式处处成立，但在每个短列端点只有该列的补值改变，矛盾。因此最高目标分量的读数均为常数，由参考标签为零而全零。依次去掉最高权便得全部开根。一维时 \(2a_w<g\) 排除任何互补权，反射定理及上述圆分杯积生成定理给出所用检测。第一情形须另以实际相对类秩核验 Eichler 的界。[半权界、端点及逐权消去的证明](research/SECOND_CASE_SEPARATING_SEVERAL_NEARBY_CHARACTER_WEIGHTS.md)

更一般地，可将 \(3a_w\le g\) 换为 \(g>12D+8w-2\)，保留 \(a_1\ge8D+5w-2\)，并要求各权的每个非零方向均可检出。这里允许半权区间处在任意位置。靠近上端的列可直接写成低次多项式，最高两次系数唯一确定反射中心。若所有非零高次杯积输入都共振，Steinberg 关系给出的 Vandermonde 下界迫使其支撑跨出容纳全部共振的区间；由此仍能选到一行无分母修正的方程。各权均为一维且没有两个不同半权之和等于 \(g+1\) 时，检测由反射和生成定理保证。宽谱以及有无法检出方向的分支仍是一般第二情形的缺口。[任意位置的证明，第 5 节](research/SECOND_CASE_SEPARATING_SEVERAL_NEARBY_CHARACTER_WEIGHTS.md)

**三个分散的单重权也有可下降的范围。** 若 \(a,b\) 为最大的两个目标半权，满足 \(g\ge a+2b,\ 3a\ge g+4b+10\)，则最大权只要是一维，在所有实际范数比上的投影就必为零。即使其余权尚未获得杯积检测，这一步仍然成立。取在最大权上非零的一对内部输入 \(m>n,\ m+n=g+a\)。因为 \(m\ge a+b\) 且最大权自身的交替项为零，此行没有分母修正。最高二项式列的半权为 \(H=n\)，其余列的半权至多 \(h=n+b-a\)，满足 \(H\ge2h+5\)。若非零最高列是低列的线性组合，反射对称性便在至少五个连续标签上给出最高次二项式系数与其平移相等。比较相邻项的比值就迫使平移为零，与该列非零矛盾。故最大的根式方向消失。恰有三个一维权时，其余两个由反射自动被检出，再用双权定理即得所有比值开根。第一情形在相对类秩三时另由 Eichler 判据排除。对任意三个单重权，只要目标方向被检出，就已有非共振检测行。下文处理其余分散的谱。[最高列分离、算术条件及三个单权，第 6 节](research/SECOND_CASE_SEPARATING_SEVERAL_NEARBY_CHARACTER_WEIGHTS.md#separated-maximum)

<a id="second-case-three-weights"></a>

**三个单重权的原域下降定理。** 设 \(R\) 恰有三个不同的一维权。若三个方向分别由第一层圆分 \(p\)-单位杯积检出，则对任意素指数 \(p\)，任意规范第二情形实态的全部 \(n_i/n_j\) 都在 \(F=\mathbf Q(\zeta_p)^+\) 中开根。这一结论允许互补权，不限制三权的位置。若没有两个不同的根式权之和为 \(p+1\)，或若 \(p\nmid h(F)\)，三个检测条件均由反射和逐权生成定理推出。取任一对不同标签，就有与指数 \(157\) 同样的严格后继。[逐权生成的算术输入](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) · [实态与严格后继](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

证明用到不同分母的坐标相同，因而对同一总频率出现的至多三列，可以在同一个方程中比较。有非零系数的列若半权 \(n>457\)，则其余两列不能抵消它，唯一要排除的是 \(t=n\) 的零列，即坐标的常数频率。这个界来自平移多项式的行列式。每条二项式列在其非零区间内的相邻项比是二次多项式之商；把它和反射列按支撑切开后，连续零值的个数受差分行列式的次数控制。令 \(a\) 为最大目标半权。若 \(a\ge457\)，已知的两组内部杯积对有四个不同成员，至少一个成员可作无分母修正的辅助输入，伙伴 \(n>a\) 正好可用。[列界及其端点，第 1–2 节](research/SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md) · [四个不同输入，第 5 节](research/SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md)

若 \(a<457\)，把高总次的非零杯积对写作 \(a+d,g-d\)，取第一项较小的次序。设最大的 \(d\) 为 \(D_*\)。用 Laurent 多项式写出圆分 Steinberg 关系，在 \(x=-1\) 的最高剩余极点恰为 \(2D_*-1\) 阶，清掉分母后得到一个有 \(p\) 个根的非零多项式，故 \(3D_*\ge g-a+1\)。当 \(g\ge4\cdot457\) 时，这一对的两个半权均大于 \(457\) 和所有可能的共振半权 \(2a-1\)。余下的有限边界只有六个实际指数，对每个谱直接在 \(\mathbf F_p\) 验证最高列在 \(t\ne n\) 时不属于另两列的张成空间。于是最大权的读数对所有标签恒定，由基准标签处为零而全零，再用双权定理消去余下两权。第一情形另外由相对类秩三的 Eichler 判据排除。[极点、次数及两支的拼接，第 7 节](research/SECOND_CASE_SEPARATING_SEVERAL_NEARBY_CHARACTER_WEIGHTS.md#laurent-support) · [有限边界的完整证明与复算](research/SECOND_CASE_THREE_SMALL_SINGLE_WEIGHTS_ALL_NORM_RATIOS.md)

即使三个方向未全部获得检测，也能对一般规范实态作出判断。每个被检出的单权在所有 \(V_X\) 上的投影都为零。理由是大半权列只要本身超过 \(457\) 就不能参与关系，不要求它是该行中半权最大的列；小目标在大指数时可用高次支撑下界选择这样的伙伴。没有互补者的一维权自动被检出，所以一个未能开根的非共线实态只能张成两个**均未被检出**的互补权。若 \(p\equiv1\bmod4\) 且所有变号方向已检出，可取对合标签使比值同时属于不变与变号空间，故它有原域根。后继仍保持对合，于是可沿同一类边严格下降。[部分检测与对合后继，第 6 节](research/SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md#partially-detected)

**对缺少检测的整数起点，另接六方向定理。** 仍设三个不同权各为一维。记 \(A=\mathrm{Cl}(K)/p\)、\(r_j=\dim_{\mathbf F_p} A^{(j)}\)、\(h=\dim A\)。反射给出 \(\dim A^+\le\dim A^-=3\)，故 \(h\le6\)。三个非零奇权中必有 \(d\) 使 \(-d\) 缺失。否则奇数个权对取负封闭，须含自反奇二次权；该权的类群来自虚二次域 \(\mathbf Q(\sqrt{-p})\)，其类数小于 \(p\)。于是 \(r_{1+d}\le r_{-d}=0,\ r_d=1\)。仅这一处分量的圆分杯积就有非零内部项。主稿原有六方向定理在 \(h\le5\) 直接排除第二情形整数反例，在 \(h=6\) 由这一非零内部项排除。因此，引用该定理及其六点饱和与野素局部证明，恰三个不同单重权的**整数费马方程两种情形均被排除**。这个推论没有给未检出分量上的一般规范实态构造根。[六方向定理，第 3–4 节](research/FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [六点饱和的独立推导](research/FERMAT_SIX_POINT_SATURATION_WITHOUT_GLOBAL_ISOGENY_SURJECTIVITY.md)

<a id="second-case-arbitrary-weights"></a>

**任意位置的多权下降判据。** 令 \(w\ge2\) 为不同根式权个数，\(d\) 为维数至少二的权数，\(J=w(w-1)+2d\)。取 \(c(q)=8q^2-2q-1,\ C(q)=(2q+1)c(q)+2,\ K(q)=(q+1)c(q)\)。若
\[
 \frac{p-1}{2}>\max\{2C(w),\,2K(J)+2\},
\]
且每个权内的每个非零方向都能由圆分杯积检出，则所有规范第二情形实态的全部范数比均在原实域开根。证明仍只使用同一对坐标的边方程。至多 \(w\) 列的关系中，非零系数只能出现在半权不超过 \(C(w)\) 的列。另一方面，把 Steinberg 等式中的奇数次系数联立，若目标 \(a\) 的高次支撑含 \(s\) 个成员，则 \(g-a\le K(s)\)。当 \(g-a>K(J)\)，有足够多个不同的内部杯积对，能选到一个无分母修正的输入，其伙伴的半权超过列界。当所有剩余目标都靠近上端时，模 \(g\) 约化后的共振半权均小于最大目标，而它的内部输入均比它大。两支都能去掉一个目标权，逐次消去即得结论。对一族素数，\(w^6=o(p)\) 足以使显示的不等式最终成立。若各权一维，第一情形的相对类秩为 \(w\)，在该界下也满足 Eichler 不等式；有重数时须另验实际相对类秩。[任意权数的两个界与逐权消去](research/SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md)

此外，若完整测试矩阵的频率与所有真子式的频率分离，可以同时将两个标签乘以同一个 \(c\)。沿这些边的真实行列式有一个与状态无关的非零系数，故在某条边必能原域开根。这一判据适用于任意秩，指数 \(491\) 给出三维实例。[一般行列式判据，第 10 节](research/SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [同步缩放与三维实例](research/SECOND_CASE_SIMULTANEOUS_SCALING_OF_BOTH_NORM_LABELS.md)

<a id="second-case-four-weights"></a>

**四个不同单重权上的逐方向消元【本稿推导】。** 设 \(R\) 恰有四个不同的一维特征分量。称一个方向被检出，若第一圆分层的圆分 \(p\)-单位杯积在该方向的 Artin 投影非零。对每个素指数、每个规范第二情形实态和每个标签 \(X\)，\([n_a/n_1]=V_X\) 在**每个已检出方向**的投影都为零。因而四个方向均被检出时，任意两个不同标签的范数比均在 \(F=\mathbf Q(\zeta_p)^+\) 开根，按指数 \(157\) 的后继公式严格下降。没有互补权或 \(p\nmid h(F)\) 都足以保证四个检测。若恰有一条未被检出的线，任意两个分母给出的全部实际比值都落入这同一条线。[四权定理和逐方向证明](research/SECOND_CASE_FOUR_SIMPLE_WEIGHTS_AND_THE_TWO_REFLECTION_CENTERS.md) · [反射与逐权生成的条件](research/SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md)

证明使用所有分母来自同一对坐标的边方程。写 \(g=(p-1)/2,\ a=(p+1-k)/2\)。每个已检出目标 \(a\) 至少有四个非零辅助下标组成集合 \(S_a\subset(a,g)\)，关于 \(m\mapsto g+a-m\) 对称。四条线的分母修正至多占据六个剩余类。列分离界与支撑界先处理远离两端的目标。若恰有两个高目标、两个低目标，能妨碍高目标的只有四个高低配对所成的共振。若两个高目标 \(a,a'\) 都无法分离，其辅助集合须等于同一个四元集 \(D\)，于是 \(\min D+\max D=g+a=g+a'\)，与 \(a\ne a'\) 矛盾。去掉一个方向后在余下三条线上重用边方程。若某方向缺失检测，反射给出互补对，此时任一靠近上端的可见目标至多遇到三个高共振，其余目标由支撑界处理。全检测证明中的小范围 \(p\le8585\) 由精确 Bernoulli 递推验明没有四个不同不规则指标。[全部区间、互补情形和有限证书](research/SECOND_CASE_FOUR_SIMPLE_WEIGHTS_AND_THE_TWO_REFLECTION_CENTERS.md)

<a id="second-case-undetected-tests"></a>

**整数起点的剩余类秩。** 写 \(h=\dim_{\mathbf F_p}\mathrm{Cl}(K)/p\)。四单权时，相对秩为四，实部秩至多四。每个未检出的奇权 \(j\) 都有 \(r_{1+j}>0\)，都有另一条奇权 \(-j\)，且其底层奇类群分量的阶至少为 \(p^2\)。结合本稿六方向定理，第二情形剩下两类整数起点。其一为 \(h=7\)，恰有三个方向未检出，四权组成两对互补。其二为 \(h=8\)，至少一个方向未检出。两类均须 \(p>2^{31}\)，这里使用 Hart–Harvey–Ong 对实类数的有限核验。四单权的第一情形由相对类秩四和 Eichler 判据独立排除。[六方向定理及几何依赖](research/FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [底层奇类群阶与检测](research/SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md) · [实类数核验](https://doi.org/10.1090/mcom/3211) · [Eichler 判据](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24)

在 \(h=8\) 时，设三个已检出的不规则偶指标为 \(r_1<r_2<r_3\)。若 \(r_1+r_2\le p+6\)，已可排除整数起点。六方向定理给每个非零三阶内部杯积子式的行费用下界 \(p+2\)。取最大的两指标的首个非零行；若首行重合，消去两列的首项，再用周期多项式的次数下界选第二个枢轴。延拓为三阶子式即与上述下界矛盾。若三列中只有一列取得最早绝对行，也能排除。因此两对互补且三权可见的整数分支已闭合。恰有一条未检出而尚存的整数分支只能有一对互补，未检出者属于该对，且 \(r_1+r_2>p+6\)。这一步依赖整数点的六个置换在曲线商上的饱和与野素提升。它不要求一般实态满足这些几何条件。[三阶子式、首行及几何前提](research/SECOND_CASE_THREE_VISIBLE_DIRECTIONS_AT_CLASS_RANK_EIGHT.md)

在上述单线情形，以 \(u\) 记唯一未检出的**奇类群权**，四条奇权写成 \(u,-u,v,w\)，相应根式权为 \(1-j\)。由四权定理每个 \(V_X=q_XU_u\)。在权 \(1-j\) 的二维实伪单位空间选基 \(U_j,Z_j\)。纯辅助 \(z\) 只在权 \(s=u+j\bmod(p-1)\) 有可变系数 \(B_z(\theta_s,U_u)\)，其中 \(\theta_s=e_s[1-\zeta_p]\)，仅取 \(4\le s\le p-3\)。当 \(j=-u\) 时只有固定项；当 \(j=u\) 时 \(z=U_u\) 的读数由交替性消失。故只余 \(Z_u,U_v,Z_v,U_w,Z_w\) 五项。**任意一项非零，则全部范数比都在原域开根。** 实际空间是一条线，边上的交替修正为零，固定项也是这条线上的泛函。对低权 \(s=4,6\)，三角形关系只许 \(q_X=c+d/X\)；若 \(d\ne0\)，固定 \(Y\) 后原边方程迫使一个次数恰为 \(s/2-1\) 的多项式在 \(g-1\) 个不同 \(X\) 上取同一值，矛盾。对 \(s\ge8\)，单权关系直接给 \(q_X\) 恒定。两种情况均由 \(q_1=0\) 得结论。又若 \(p\equiv1\bmod4\) 且未检出根式权都被四整除，整数起点可沿保持对合的后继严格下降，只需取得对合标签间的根。一般剩余谱上五个域内读数是否至少一个非零，仍须证明。[五项的完整性及局部前提](research/SECOND_CASE_FIVE_VIRTUAL_UNIT_READINGS_ON_ONE_UNDETECTED_LINE.md) · [保持对合的后继](research/SECOND_CASE_INVOLUTION_DESCENT.md)

五项皆零时，固定项也可以从整数起点一直算到后继。记 \(P_i=[x_i-t]\)，\(\bar P\) 为标签平均，\(E=\mathbf F_p U_u\)，\(\mathcal D\) 为所有 \([x_a-x_b]-2[p]\) 的张成空间。在整数起点 \(\bar P=2[p]\)，真实后继公式保持 \(\bar P-2[p]\in\mathcal D+E\)。于是所有可达态、所有分母的补数类也在 \(\mathcal D+E\)。五项全零和交替性使此空间被全部 \(B_z(\,\cdot\,,U_u)\) 消去。因此重复这些二元测试，即使保留各条边的固定项，也不能排除这一分支。[固定项的递推证明，第 4 节](research/SECOND_CASE_FIVE_VIRTUAL_UNIT_READINGS_ON_ONE_UNDETECTED_LINE.md)

在这个分支固定未检出线所定的不分歧循环域 \(L=K(\sqrt[p]{U_u})\)。令 \(b\) 为 \(t=v,w\) 中权 \(u+t\bmod (p-1)\) 是区间 \([4,p-3]\) 内正则偶指标的个数。假想整数反例还须满足
\[
            |\mathrm{Cl}(L)\{p\}|\ \ge\ p^{4+b}|\mathrm{Cl}(K)\{p\}|.
\]
谱与未检出条件本身给出 \(p^4\) 的基准。每个计入 \(b\) 的方向，才使用单线上相应杯积为零得到一个额外因子 \(p\)。其证法是把普通单位在双循环合成域中的元素范数条件转化成同一个 \(L/K\) 的不动理想类的范数限制，然后用歧义类数公式计数。若有一个相反的类数上界即可排除反例；目前没有对一般 \(p\) 的这种上界。[镜像权、单位范数及类数不等式](research/SECOND_CASE_AMBIGUOUS_CLASS_NORMS_ON_ONE_UNDETECTED_LINE.md)

**直接保留原整数坐标的等价方程。** 仍限于秩八只缺一权。令 \(x=(2-\zeta_p-\zeta_p^{-1})^{-1}\)，取该线的实代表 \(\epsilon\) 使 \(N_{F/\mathbf Q}\epsilon=1\)。存在本原第二情形整数解，等价于存在
\[
    0\le c<p,\quad z\in\mathbf Q,\quad v_p(z)<0,\quad y\in F^\times,
    \qquad z^2+4x-1=4p^2\epsilon^c y^p .
\]
事实上 \(\sigma(U)/U\) 为范数一的线生成元，因为该特征非平凡。取 \(z=(A-B)/(A+B)\)，则 \(1-4t=z^2\)，整数起点满足 \([x-t]=2[p]+c[\epsilon]\)。反向将 \((1+z)/(1-z)\) 约分为 \(A/B\)；对 \(x-t=p^2\epsilon^c y^p\) 取范数，直接给 \(A^p+B^p=(p(A+B)N_{F/\mathbf Q}y)^p\)。右端括号内是整数且被 \(p\) 整除。这保留了所有嵌入中须用同一有理 \(z\) 的约束。野处开根等价于 \(z/(2p)\in\mathbf Q_p^{\times p}\)。在 \(c=0\) 时，任意预选的有限组素数都允许同一有理 \(z\) 在全部所选完成中开根，故还须排除一个共同的全局 \(y\)。[双向证明、赋值与当地构造，第 5 节](research/SECOND_CASE_FIVE_VIRTUAL_UNIT_READINGS_ON_ONE_UNDETECTED_LINE.md)

当 \(h=8,\ p\equiv1\bmod3\) 时，两侧原整数坐标还给出一条不依赖类数上界的限制。令 \(N_2\) 为四个不规则偶指标中模三余二的个数，则 \(N_2\le2\)。若 \(N_2=2\)，任何模三余一指标的第三 Tate 指标杯积坐标均须为零。这里阶三子群固定域的普通类秩恰为 \(4-N_2\)，实部与虚部都需计入。此结论依赖原整数点在三循环商上给出的两条独立严格类。[三循环商、两侧标记及完整不等式，第 4 节](research/SECOND_CASE_THREE_VISIBLE_DIRECTIONS_AT_CLASS_RANK_EIGHT.md)

<a id="second-case-original-coordinate-support"></a>

**同一整数点的全部坐标素。** 记 \(J\) 为 \([n_1]\) 的实际非零特征权集合。若每个 \(j\in J\) 的圆分类 \(e_j[1-\zeta_p]\) 都为零，则三边的全部复因子
\[
 \frac{A+\zeta_p^iB}{1-\zeta_p^i},\qquad
 \frac{D-\zeta_p^iC}{D-C}\quad(D=A,B),\qquad i=1,\ldots,p-1
\]
生成的普通不分歧 Kummer 扩张，在 \(pABC\) 上每一颗素理想处都完全分裂。当普通类群的正负部秩相等，反射的逐权等号和圆分单位指数公式保证这一条件，不限制不规则指标数。整数初态 \(c=0\) 时也自动适用。原有稀疏指标定理已覆盖四单权的三个非线性余因子；这里还使 \(A\) 和 \(B\) 的线性支撑处三个因子分别分裂。[三个完整轨道的逐素证明](research/SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md) · [原有稀疏判据与支撑范围](research/SECOND_CASE_COFACTOR_SPECTRA.md)

关键一步发生在 \(q\mid C,\ q\nmid p(A+B)\)。在 \(q\) 上一固定素取 \(-A/B=\zeta_p^s\) 的剩余标记，令 \(P(i),f(i)\) 分别为 \(n_i,\kappa_i\) 的加法 \(p\) 次剩余符号。全部共轭使用同一对 \(A,B\)，故有多项式恒等式
\[
 2P(X)=f(X+s)+f(X-s)-2f(X).
\]
\(P\) 只在 \(J\) 的次数上有系数，\(f\) 在这些次数恰好无系数。若 \(f\) 次数为 \(n>0\)，则 \(n-2\in J\)。沿 \(n-2\) 向下取 \(J\) 中最长连续偶数段，末项记为 \(j\)。在右边的 \(X^{j-2}\) 系数中只有 \(f\) 的最高项有贡献，而左边该系数为零，矛盾。于是 \(f\) 恒定，全部普通实圆分单位在 \(q\) 当地开根，且 \(P=0\)。在另一侧 \(\ell\mid A\) 时，\(P(i)=2\lambda(B)-f(i)\) 更直接给所需消失，剩下的一个非单位标签由轨道乘积开根。[差分的补点及两侧线性素](research/SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

<a id="second-case-side-linear-prime"></a>

**同一整数点的两条侧边。** 在上述中央实际谱条件下，对 \(D=A,B\) 分别取 \(m_i(D)=1+DC\kappa_i/(D-C)^2\)，记其实际共轭轨道维数为 \(r_D\)。若 \(r_D>0,\ g\ge2B_{r_D}\)，则这条侧边的每个实际幂类均落在 \(R_0\)。一维侧轨道从 \(p=23\) 起即可得到同样结论。证明中的困难是 \(q\mid\gcd(C,A+B),\ q\ne p\) 时，普通圆分单位可能在 \(q\) 没有局部根。对此给每个 \(m_i(D)\) 选定剩余为一的唯一局部根，以它们的商为不同分母共用的局部截面。在紧支撑杯积的局部公式中，唯一可能有非零赋值的分支恰有系数零。有理因子 \(DC/(D-C)^2\) 只增加一个已在差分证明中删去的频率，故无需对这些 \(q\) 加分裂假设。[相干选根、投影公式及一维证明，第 3 节](research/SECOND_CASE_SIDE_ORBITS_AND_THE_LINEAR_PRIMES_OF_THE_HIGH_COORDINATE.md)

特别地，令 \(w\ge1\) 为实不分歧根式空间的非零偶权数。若 \(p\nmid h(F)\) 且 \(g\ge2B_w\)，则假想第二情形整数点的三条边上，全部 \((A+\zeta_p^iB)/(1-\zeta_p^i)\)、\((A-\zeta_p^iC)/(A-C)\)、\((B-\zeta_p^iC)/(B-C)\) 都在 \(K\) 开 \(p\) 次根。中央整数轨道先由 \(R_0=0\) 取得全部实根，因而满足侧边定理的中央谱假设。两侧实范数也全开根；三组复因子的剩余幂类遂全属普通不分歧根式的奇部，按 Kummer 对偶配到已经为零的普通类群实部。\(w=0\) 时同理直接成立。这一步利用同一整数三元组的三边；要在一般后继复用，还须找到随根理想下降保留的条件。[三边联用的完整推导，第 4 节](research/SECOND_CASE_SIDE_ORBITS_AND_THE_LINEAR_PRIMES_OF_THE_HIGH_COORDINATE.md)

<a id="second-case-rooted-sides-split-primes"></a>

**两条侧边开根后，小分裂素进入同一整数坐标【本稿推导】。** 写 \(A^p+B^p=C^p,\ p\mid C\)，设两条侧边的复因子均在 \(K\) 开根。每颗素数 \(q\equiv1\bmod p,\ q\not\equiv1\bmod p^2,\ q\le M_1=p^2(p-1)+1\) 都满足 \(q\mid C,\ v_q(A+B)=p\,v_q(C)\)。对全部 \(q\equiv1\bmod p,\ q\le M_1\)，也总有 \(q\mid C\)；若中央复因子均开根，还必整除 \(A+B\) 且有同一赋值等式。理由是当 \(q\nmid AC\)，取 \(T=C/A\)，则 \(1-TZ\) 在 \(Z\in\mu_p(\mathbf F_q)\) 上的所有非零值都在同一 \(p\) 次幂陪集中。写 \(q=mp+1\)，便有 \((1-TZ)^{m+1}=c(1-TZ)\)；若 \(q\nmid B\)，还有 \((1-TZ)^m=c\)。分别从次数 2 和 1 开始比较系数，所得 \(s=\lceil m/p\rceil\) 阶移位二项式矩阵可逆，无零值时已排到 \(M_1\)。有一个零值时，非零的 \(1-\xi^j\) 全须处于同一陪集；先取相反标签的商，再取实圆分单位 \(\eta_j\)，会迫使全部 \(\eta_j\) 都是幂。对两组 Cayley 变换点的插值重数界排除了这一情形，三个小指数可直接核验。每颗完全分裂且整除 \(A-B\) 的素数则必须大于 \(M_1\)。[有限域矩阵与整除定理，第 4 节](research/SECOND_CASE_THE_DIAGONAL_FERMAT_CURVE_FORCED_BY_THE_TWO_ROOTED_SIDES.md)

**从这些素数接上严格下降。** 假设 \(p\ge7,\ p\nmid h(F)\)。任一规范态的非高标记若位于 \(q\equiv1\bmod p,\ q\le M_1\) 之上，既有非高素分裂定理会给出一个 \(x\in\mathbf F_q^\times,\ x^p\ne1\)，使所有 \(1-\xi^i x\) 都在同一个 \(p\) 次幂陪集中。上段的无零界排除了这件事。因此，所有已进入整数起点的此类标记都留在高理想 \(J_0\)，又由 \(X'=J_0^2\) 传向下一层。在每个高标记处同时约去坐标公因子，所有实范数约化相同，故其比值都落在这些标记的局部符号共同核中。若这个核至多四维，既有四权消元可限制到核上，在每一步给出全部范数比的原域根。具体地，若 \(w=i(p)\ge1,\ g\ge2B_w\)，取所有 \(q\equiv1\bmod p,\ q\le M_1\)，三条复轨道的定理保证这些素都进入起点。若它们合起来至多漏掉四个不规则权，便严格下降排除第二情形。第一情形此时由相对类秩 \(w\) 和 Eichler 界独立排除。设联合核的维数为 \(u\)，只依赖 \(u\) 的任意权数消元界也可取代四维条件。例如 \(p>1\,759\,365\,041\) 时，漏掉至多二十个权仍可在每一步开根。这使用一般列分离不等式，无需逐素枚举。需要核验的剩余条件只依赖指数。[局部符号核、相对四权消元与双情形推论，第 5 节](research/SECOND_CASE_THE_DIAGONAL_FERMAT_CURVE_FORCED_BY_THE_TWO_ROOTED_SIDES.md)

实类数条件还可逐颗素数减弱。对 \(p\ge7\)，每一颗 \(q\equiv1\bmod p,\ q<p^3\) 本身就检出至少一个实圆分单位。若某个 \(F\) 上素 \(\mathfrak q\) 的理想类在 \(\mathrm{Cl}(F)/p\) 为零，则其上方的标记在复共轭变号的不分歧根式开根域全裂。一旦它是非高标记，代入同一对坐标的共轭比 \(\beta_i/\bar\beta_i\) 就会迫使所有实圆分单位在此处均有根，与上一句矛盾。于是只要 \(\mathfrak q\) 已出现在 \(X\)，每层必留在 \(J_0\)。若这些可保留的标记检测整个实不分歧根式空间，或当 \(p\equiv1\bmod4\) 时只漏掉实域对合固定的方向，仍可在原域严格下降。这里的复共轭与作用在实域上的阶二自同构分别用于两个不同的步骤。[单位检测、端点与逐素理想类条件](research/SECOND_CASE_REAL_CIRCULAR_UNIT_RESIDUES_THROUGH_THE_CUBIC_SPLIT_PRIME_BOUND.md)

<a id="second-case-support-of-internal-triples"></a>

**非共线态中可以逐层消去的权【本稿推导】。** 令 \(p=2g+1,\ F=\mathbf Q(\zeta_p)^+\)，并记 \(V_X=[n_X/n_1]\)。设每个可达态的 \(V_X\) 均在固定的伽罗瓦稳定空间 \(E\) 中，\(E\) 有 \(u\ge2\) 个不同权，其中 \(d\) 个权的维数至少为二，每个非零纯权方向都由第一层圆分 \(p\)-单位杯积检出。取
\[
 C(u)=(2u+1)(8u^2-2u-1)+2,\quad
 K_2(s)=\left\lfloor\frac{3\binom{3s-1}{2}-2}{2}\right\rfloor,\quad J=u(u-1)+2d .
\]
若 \(g>\max\{2C(u),\,2K_2(J)+2\}\)，则每个态的所有 \(V_X\) 都为零，因而可任选不同分母在 \(F\) 开根并严格下降。证明从真实杯积的高总次块构造三点支撑的多项式恒等式。其次数小于 \(p\)，微分行列式给目标半权 \(a\) 及实际支撑数 \(s\) 的界 \(g-a\le K_2(s)\)。若 \(a\) 离上端较远，就有足够多的不同输入可避开分母修正；若所有权都靠近上端，就由最大目标避开修正。这个界对任意权位置按 \(u\) 四次增长。[多项式恒等式、微分行列式与消元，第 1–4 节](research/SECOND_CASE_QUADRATIC_SUPPORT_BOUND_FROM_THE_HIGH_MANIN_POLYNOMIAL.md)

在 \(p\nmid h(F)\) 时，各实根式权线都由圆分单位代表。令 \(t\) 为 \(E\) 中实际参与非零内部三元杯积的权线数。若 \(g\ge\max\{2C(u),3C(u-1)\}\)，一个 \(V_X\ne0\) 必须满足
\[
                              t^4>(2p-2)/243 .
\]
确实，若辅助输入遇到分母修正，交换两槽后可用一条根式权线本身作输入。只要这条线不参与任何非零内部三元组，新行的修正就消失，自配对也消去一列。按低权和高权分别选择输入，这足以在 \(t=0\) 或 \(g>C(u-1)+6K_2(t(t-1))+3\) 时消去整层的所有 \(V_X\)。可取 \(E\) 为整个实根式空间，也可用上文所有高标记在每层给出的共同核；一次算出的空间因而适用于严格后继。若在三侧根的整数判据 \(g\ge2B_w,\ w=i(p)\) 下使用，共同核满足此条件即排除第二情形，而第一情形在同一大小范围由 Eichler 定理独立排除。实类数条件本身尚未给出 \(t\) 的一般上界。[换位、低高权的选择与反向界，第 5–7 节](research/SECOND_CASE_QUADRATIC_SUPPORT_BOUND_FROM_THE_HIGH_MANIN_POLYNOMIAL.md)

<a id="second-case-actual-triangle-forms"></a>

**三个分母的方程消去三元修正【本稿推导】。** 取规范实态的实际空间 \(E=\langle V_X\rangle,\ V_X=[n_X/n_1]\)，容许 \(E\) 不受伽罗瓦群保持。写 \(\omega_h(z,u)=H(z,\theta_{2h},u)\) 及 \(f_h(X,Y)=\sum_{i=1}^{h-1}2\binom{2h}{2i}X^iY^{h-i}\)，其中 \(2\le h<g\)。对三个标签 \(A,B,C\)，令 \(b_h=\omega_h(V_B-V_A,V_C-V_A)\)。则
\[
           \sum_h f_h(A,B)b_h=\sum_h f_h(A,C)b_h=\sum_h f_h(B,C)b_h .
\]
沿三条边求和先消去坐标的公共项，再分别取两条边差作首槽，交替性消去三元修正。这一步对所有可达态成立，标签已经发生碰撞时也成立。[三角形的两个方程](research/SECOND_CASE_TRIANGLE_AREAS_AND_ALTERNATING_FORMS_ON_THE_ACTUAL_SPAN.md)

由此，**有效圆分交替形式限制到实际 \(E\) 后，不能恰有一个线性无关的形式**，不限制 \(p\) 的大小、类数或 \(\dim E\)。若这些形式都是某个 \(\omega\ne0\) 的倍数，面积非零的三角形三条边必取同一多项式值。商去 \(\omega\) 的根基后，连接不同投影的每条边遂有一个共同值 \(c\)。从边值矩阵减去 \(c\)，矩阵按投影分块，其列空间却是连续单项式在全部不同标签上的取值空间。这样一个真子空间不能按任何非平凡坐标分块直和分解，矛盾。若有两个独立形式，分别取最大的非零下标 \(b\) 和最后一个与它独立的下标 \(a\)；当 \(\{a,b\}\ne\{2,3\}\) 时，须有 \(g\le3(a+b-3)-3\)。否则可为任一三角形选择同一第四个标签，在三个相邻三角形上使两形式的面积都为零，再相加即得原三角形面积为零。[一维排除、第四标签和原域根，第 2–4 节](research/SECOND_CASE_TRIANGLE_AREAS_AND_ALTERNATING_FORMS_ON_THE_ACTUAL_SPAN.md)

若一个固定的稳定空间 \(L\) 约束每一后继，且其有效交替形式张成至多一维，或满足上述两维排除条件，则每个实际 \(E\) 上这些形式均为零。设 \(L\) 有 \(w\) 个权，\(g\ge2C(w)\)，且其中每个非零纯权方向均可由圆分 \(p\)-单位杯积检出。此时所有分母修正消失，高总次输入和 \(w\) 列分离便给 \(V_X=0\)，每一步均能在原实域开根并严格减少支撑。另有不需要 \(p\nmid h(F)\) 的结构结论：任一伽罗瓦稳定的三维实际空间上，内部三元杯积必全零。若非零，割线方程迫使其中两条纯权线本身由圆分单位生成；将这两个单位作输入便检出第三条线，三单权逐方向消元与实际张满三维矛盾。若整个实根式空间恰为四个不同单重权，则每个规范态的实际内部三元杯积也全零。这里三元消失本身仍容许未被检出的方向。[三维证明及最低两权的形式模型](research/SECOND_CASE_COPLANAR_SECANTS_FOR_THREE_ACTIVE_RADICAL_WEIGHTS.md) · [四个单重权，第 5 节](research/SECOND_CASE_TRIANGLE_AREAS_AND_ALTERNATING_FORMS_ON_THE_ACTUAL_SPAN.md)

**非零修正必须集中在哪个目标上。** 在前段 \(p\nmid h(F),\,g\ge2B_w\) 的范围，即使许多内部三元组非零，若任一目标都找不到如下配对，仍能排除第二情形。所需配对是在同一目标 \(a\) 上取真正非零的高输入 \(m+n=g+a\)；两端还要各由两条异于目标的内部权给出非零的分母修正。沿无限增大的指数，若某一态仍有非零范数幂类，则**同一个目标**上此种不同无序对的数目至少为 \((1/\sqrt{243}-o(1))\sqrt g\)。这是将高总次多项式的支撑合并成两个短端部区间和各个内部单点，再应用微分行列式所得。对一般指标，仍缺少与该下界冲突的算术上界。[成对修正的有限界、渐近推论和大小条件](research/SECOND_CASE_TRUE_PAIRED_CORRECTIONS_AND_CLUSTERED_MANIN_SUPPORT.md)

<a id="second-case-several-small-anti-weights"></a>

**多个变号权同时存在时的对合下降【本稿推导】。** 设 \(p\equiv1\bmod4\)，\(g=(p-1)/2\)，\(\sigma\) 为 \(F\) 的对合。设稳定空间 \(L\) 约束每个对合后继的全部 \(V_X\)，可直接取整个实根式空间。记 \(w\) 为 \(L\) 的不同权数，\(T_\sharp(w)=(112w^3+66w^2-58w-9)/3\)。假定 \(L\) 上每个变号权 \(k\equiv2\bmod4\) 都满足 \(k\le514\)，且该权每个非零方向都能由圆分杯积检出。若 \(g>514\) 且 \(g\ge T_\sharp(w)+256\)，则每一个对合态的**全部对合范数比**都在 \(F\) 开根，从整数点出发可无限严格下降。权的重数可以任意，不变权只计入 \(w\)。当 \(w\ge4\)，原来的三侧根大小条件 \(g\ge2B_w\) 已蕴含这里的两个不等式。

证明要用两条输入半权同为奇数的高总次杯积。写 \(k=2\alpha,\ a=g+1-\alpha\)，其高总次多项式的次数是 \(r=k-2\)。只取普通 Manin 关系时可以出现全偶输入。对实际杯积再用 \(T_2\) 关系，若输入全偶，则某个由二项式组成的整数矩阵模 \(p\) 有非零核。对 \(4\mid r,\ 4\le r\le512\)，方形子式的最大公因数除尽与 \(r!\) 的公共素因子后均为一，故对**每个** \(p>r\) 都排除该核。由真实高总次块非零，取得 \(a<m<n<g,\ m+n=g+a\) 且 \(m,n\) 均奇。[真实 \(T_2\) 关系与证书，第 5–6 节](research/SECOND_CASE_TRUE_PAIRED_CORRECTIONS_AND_CLUSTERED_MANIN_SUPPORT.md) · [整数子式复算](research/verify_odd_inputs_in_the_small_high_manin_degrees.py)

按递增顺序取尚有非零奇频投影的最小半权 \(\alpha\)。对这个实际投影取上段的输入，写 \(m=g-d\)，则 \(d+1<\alpha\)。在偶总频率行的奇数位置，分母修正的两槽都来自变号方向。若有非零修正，尚存的两个半权须满足 \(\alpha_j+\alpha_l\equiv d+1\bmod g\)；但 \(2\alpha\le\alpha_j+\alpha_l\le514<g\)，矛盾。于是奇数位置全部无修正。按每个区间实际活动的正反向列计数，奇数位置的列分离界是 \(T_\sharp(w)\)。读数列 \(n>g-256\ge T_\sharp(w)\)，故非零投影不可能。所有奇频因此消失，\(V_{-X}=V_X\)。令 \(s^p=n_a/n_{\sigma a}\)，实根的唯一性给 \(\sigma s=s^{-1}\)；后继参数 \(-s/(s-1)^2\) 仍由 \(\sigma\) 固定，且 \(\mathfrak X'=J_0^2\) 的素支撑严格减小。在能验证 \(p\nmid h(F)\) 的指数，如取全空间 \(L=R\)，其权单重且逐方向可检测，负类秩等于不同权数 \(w=i(p)\)。当 \(w\ge4,\ g\ge2B_w\) 时，\(p=2g+1\ge4B_w+1\) 保证 \(w\le\lfloor\sqrt{p+1}-3/2\rfloor\)；故同一组指数条件再加上全部变号权 \(k\le514\)，两种情形分别由对合下降和 Eichler 定理闭合。若容许任意重数且未另给相对类秩，只能据本对合论证排除第二情形。[逐层证明与改进的奇位置列数界，第 7–8 节](research/SECOND_CASE_TRUE_PAIRED_CORRECTIONS_AND_CLUSTERED_MANIN_SUPPORT.md) · [固定域的严格后继](research/SECOND_CASE_INVOLUTION_DESCENT.md)

<a id="second-case-one-odd-vector-two-products"></a>

**不设权重上限的对合下降【本稿推导】。** 设 \(p\equiv1\bmod4,\ g=(p-1)/2\)。取包含所有对合后继范数比的固定伽罗瓦稳定空间 \(L\)，例如整个实不分歧根式空间。令 \(w\ge1\) 为它的不同权数，\(D(w)=2w(5w-1)(7w+8)/3\)。假定每个变号权中的每个非零向量均由第一层圆分杯积检出，且 \(g\ge2D(w)\)。若一个对称态有任何一条对合范数比不能在 \(F\) 开根，则**同一个实际变号向量** \(\beta\) 必须同时满足
\[
                       H(\beta,O,O)\ne0,\qquad H(\beta,P,P)\ne0.
\]
其中 \(O,P\) 分别由奇频、非零偶频系数的纯权投影张成，取自同一组标签 \(V_X=[n_i/n_1]\)。当 \(L\) 中没有这种共同的 \(\beta\)，每一态的全部对合边都在原域开根。特别地，变号空间至多二维，或不变空间至多一维，均足够。另一充分条件是奇半权没有三项和等于 \(g+1\) 或 \(2g+1\)；此时不变权可分布在整个区间。对单重谱，更精确的必要条件是有三个不同奇半权 \(b,c,d\) 和两个不同偶半权 \(u,v\)，同时满足 \(b+c+d\equiv1,\ c+d\equiv u+v\bmod g\)。即使这两式均成立，实际两个杯积的非零性仍须分别检验。[定理一、重数与奇偶位置的列分离](research/SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md)

证明用到了改变分母时的双线性项。若可检测的奇频投影仍非零，用一对真正的高圆分输入 \(m,n\) 检测它。读数列过高时，分母修正中必须有非零的 \(H(\theta_{2m},\beta,u_j)\)，其中 \(\beta\) 是某个奇频向量的纯权分量。把 \(\beta\) 换到测试槽，第 \(m\) 列仍非零，新的总频率却必为偶数。分别在奇位置和偶位置读同一条方程，便得到上面两个非零条件。若较小的 \(m\) 未超过奇偶位置的分离界，取实际最小奇半权，或交换首行的两个圆分输入，即可使用较低的全位置分离界。此证明容许高输入同奇或同偶。奇频全消失给 \(V_{-X}=V_X\)，开根后 \(\sigma s=s^{-1}\) 保持后继对称，并与指数 \(157\) 相同地把右端根理想从 \(J_0\prod_iJ_i\) 缩到 \(J_0^2\)。[两行的定向、端点与严格后继](research/SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md) · [指数 157 的下降量](#second-case-157-matrix)

若 \(g\ge3D(w)\)，且每条实际变号线均由同权圆分单位生成（例如 \(p\nmid h(F)\)），还可将必要条件加强到**同一非零奇三元组中的两个不同变号权**。在其半权 \(b,c,d\) 中选 \(d\) 最大，则 \(d\ge(g+1)/3>D(w)\)。以 \(b,c\) 两条实际根式线分别作测试，均可用 \(\theta_{2d}\) 读到高列，所以 \(c+d\) 和 \(b+d\) 分别必须由一对不变半权给出。于是奇奇与偶偶两类可能权和若只相交于一个剩余类，也足以在原实域严格下降；两维不变空间是一个特例。[同一奇三元组的两个变号权，§1.1](research/SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md)

也能只从谱的大小推出上述矛盾。若 \(o,e\) 为奇、偶半权数，设 \(S_{OP},S_{OO},S_{PP}\) 分别为混合、奇奇、偶偶两槽可能出现的半权和；同类两槽的同权只有在该分量至少二维时才计入。令 \(M=|S_{OP}|+|S_{OO}\cap S_{PP}|\)，\(K_2(s)=\lfloor(3\binom{3s-1}{2}-2)/2\rfloor\)。每个非零实际奇半权 \(\alpha\) 必有至少一个非零内部对，但这样的无序对数至多 \(M\)。当 \(M\ge1\)，三点 Wronskian 给 \(\alpha-1\le K_2(2M)\)。因而 \(M=0\) 或 \(g>3(K_2(2M)+1)\) 时，第二情形无解。后一条件使全部实际奇半权小于 \(g/3\)，从而令 \(H(\beta,O,O)=0\)。作为只含权数的实例，若 \(w\ge30,\ \min(o,e)^2\le w/2\)，原大小条件 \(g\ge2B_w,\ B_w=24w^3+2w^2-4w+1\) 已经足够。当 \(p\nmid h(F)\) 且取 \(L=R\) 时，单重性、检测性与相对类秩 \(w\) 由原有算术输入得到，第一情形再由 Eichler 的秩界独立排除。只控制较小的 \(L\) 时须另验完整类群秩。[权和计数、大小条件及两种情形](research/SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md) · [第一情形的野素障碍](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

还有一个剩余态必须满足的数量下界。在 \(g\ge32D(w)\) 时，若有对合边未开根，至少 \((2\sqrt{g+1}/9-5/3)/w\) 个不同奇半权须各自含有同一向量同时满足上述两种杯积非零条件。证明选取某一非零奇三元组中半权至少为 \((g+1)/3\) 的实际投影，在它的每个内部对两端交换测试。把靠端部的下标合并后，三点高度界要求在**同一个投影**上至少有 \(\sqrt{g+1}/9-5/6\) 对非零输入的两端都受到这类修正。一般指数还缺与它冲突的上界。[两端都要出现的实际修正，第 2.1 节](research/SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md)

若所有实际奇、偶方向都可由圆分杯积检出，还能把这一判据加强到对称态的**全部标签比**。记 \(b\) 为含有同时使两项非零的实际向量的奇半权数。若 \(g\ge3D(w),\ b^2\le w\)，则 \(V_X=0\) 对每个标签成立。理由是辅助权的奇偶选择对两种目标都成立。一个目标 \(a\) 若不低于 \(D(w)\)，它的全部高杯积成员至多有 \(bw\) 个，故 \(g-a\le K_2(bw)\)（\(b=0\) 时这样的目标不可能）。所有实际目标遂只占低、高两个区间。在低区取最大目标，或在全高时取最大目标，总能选到不受任何两权修正的实际读数行，消去该目标，造成矛盾。因而可从所有标签中选对合边保持下一步的严格下降。单重圆分谱在原来的 \(g\ge2D(w)\) 界下还有一项排除：即使恰有两个奇权通过双重测试，这两条线也只能出现在同一个奇三元组，再考察唯一三元组中较大奇权的中段输入，就同两条线所允许的修正半权矛盾。[三条变号线的必要性与全部标签的开根条件，第 2.2–2.3 节](research/SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md)

在无界次数的另一条路线，若高总次多项式没有奇奇输入，设其最低非零次数为 \(\beta_0\)、名义齐次度为 \(r\)。真实 \(T_2\) 等式和普通 Manin 关系同时迫使 \((1+\iota)/2\)（\(\iota^2=-1\)）及其倒数的两个四元轨道至少有 \(\beta_0\) 重零点，得 \(r\ge22\beta_0-36\)。这是对仍可能出现的全偶输入形状的约束。上面的两次杯积测试不依赖其最终排除。[端点修正与重数证明，第 9 节](research/SECOND_CASE_TRUE_PAIRED_CORRECTIONS_AND_CLUSTERED_MANIN_SUPPORT.md)

<a id="second-case-ancestor-ideal-classes"></a>

**原整数两侧对每一层根理想的约束【本稿推导】。** 一般奇素指数均可用这项条件。对第二情形 \(A^p+B^p=C^p,\ p\mid C\)，两条整数侧边的普通不分歧奇、偶根式在所有 \(q\ne p,\ q\mid C\) 的上素分裂。每一态的实范数比及中央奇比 \(Q_i=\beta_i/\bar\beta_i\) 的根理想分别为 \(J_i/J_j\) 与 \(I_i/\bar I_i\)。它们的支撑沿严格后继只会缩小，故其模 \(p\) 理想类分别被原两侧的奇、偶字符消去。每走出一步，还可把刚离开的态的全部实际奇比、实范数比加到相应测试空间，永久约束路径后面的根理想。原因是在该态 \(J_0\) 的每个上素，它们的局部约化均为 \(1\)，所有未来支撑都在这同一个 \(J_0\) 上。这项保持也可为对合定理提供较小的共同空间。用其计算权数时须有伽罗瓦稳定性；原整数两侧的完整共轭轨道满足这一点。[根理想映射、逐素分裂与历代正交，第 6 节](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md)

从第一步之后，根理想类模 \(p\) 只可能收到 \(q\mid A+B,\ q\ne p,\ \operatorname{ord}_p(q)\) 为奇数且 \(p\nmid v_q(C)\) 的贡献。在某权上若实类群的完整 \(p\)-主分量是 \(C_p\)，并有原侧或已保留的对偶字符非零，今后该权上每个实范数比都有真正的实单位代表。若它原是一条具有非主根理想的线，这条线便从所有后来实际比中消失。一般情形仍要控制实单位及 \(\mathrm{Cl}[p]\cap p\mathrm{Cl}\)，后者解释了为何模 \(p\) 正交本身不足以得到原域根。对于 \(C_{p^h}\) 分量，若确有满阶 \(p^h\) 的普通类群字符提升，原素的重数还可以补回底层损失的信息。每个可能贡献的 \(\mathfrak P\mid q\) 若满足 \(v_p(v_q(C))+v_p(\widetilde\chi([\mathfrak P]))\ge h\)，这个字符便逐层消去完整根理想类。在恰为 \(C_{p^h}\) 的分量上，满阶字符可以检出其阶 \(p\) 子群。当 \(p\nmid h(F)\) 时，所有这些实根理想的 \(p\)-类本已为零，且与正类群对偶的普通奇根式空间也为零。因此这一祖先正交对实单位的开根问题不给额外约束；上述共同分母杯积正是直接作用于剩余单位幂类的另一项检验。第一情形缺少这里的普通不分歧条件和支撑递推。[逐权消失、原素的重数与适用边界](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md)

<a id="second-case-visible-actual-plane"></a>

**同一对坐标迫使二维实际空间的全部圆分读数消失【本稿推导】。** 设 \(p\ge7,\ g=(p-1)/2,\ F=\mathbf Q(\zeta_p)^+\)，在任一规范第二情形实态中以 \(X=a^2\in\Gamma=(\mathbf F_p^\times)^2\) 标记范数，置 \(V_X=[n_a/n_1]\)、\(E=\langle V_X\rangle\)。令 \(R_0\) 为实不分歧幂类中消去全部圆分 \(p\)-单位杯积的共同核。则
\[
                        \dim E\le2\quad\Longrightarrow\quad E\subset R_0 .
\]
这适用于平面内任意标签排列、任意环境维数，以及已有标签重合的态。如果每一可达态的 \(E\) 都包含于一个至多二维且与 \(R_0\) 交于零的空间，则每层的**全部** \(n_a/n_b\) 均在原域 \(F\) 开 \(p\) 次根。于是可任选不同标签，将高根理想从 \(J_0\prod_iJ_i\) 降到 \(J_0^2\)；其支撑严格缩小。特别地，在已核实 \(p\nmid h(F)\) 的指数上，逐权检测给 \(R_0=0\)，一个无根态的实际维数至少为三。只知道起点实际二维时，还须控制后继的实际维数。[原域下降](#second-case-157-matrix) · [逐权检测的算术条件](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

证明把所有分母写在一条同时成立的等式中。令 \(\delta_{XY}=V_X-V_Y\)。存在共同常项 \(P\) 和对称多项式
\[
 f_h(X,Y)=2\sum_{i=1}^{h-1}\binom{2h}{2i}X^iY^{h-i},\qquad
 C_{XY}=P+\sum_{h=2}^{g-1} f_h(X,Y)\theta_{2h}.
\]
若 \(H(z,c,U)\) 是实伪单位杯积的普通 Artin 读数，则对每条边有 \(H(z,C_{XY}-V_Y,\delta_{XY})=0\)。关键的标量引理是：对标签作任一非平凡分块，若 \(c_0+\sum c_h f_h\) 在所有跨块对上为零，则全部系数为零。取非零最高次数，系数矩阵的反对角可逆，其列空间是连续次数多项式的取值空间。按两块分开支撑时，两个子空间维数之和严格小于原维数，矛盾。

在二维 \(E\) 中，以 \(z\in E\) 测试时，右侧 \(H(z,V_Y,\delta_{XY})\) 为零，每个剩余项又都是同一面积形式的倍数。按 \(V_X\) 的值分块，标量引理先消去 \(H(W,E,E)\)，其中 \(W=\langle P,\theta_4,\ldots,\theta_{p-3}\rangle\)。两条不平行边的差张成 \(E\)，互取对方的 \(C\) 作测试，得到 \(H(C_e,C_f,E)=0\)。固定第一条边，再按平行于它的直线分块，用引理将第二个输入扩张到整个 \(W\)。最后按点值分块，将首槽也扩张到 \(W\)。故 \(H(W,W,E)=0\)，而每个可检测的纯权投影均由一对内部圆分输入检出。一维时直接按点值分块即可。更一般地，置 \(D=W+E\)，有效读数 \(H(D,D,\cdot)\) 在实际空间的秩只能为零或至少三；若 \(E\subset R_0\)，先固定基分母再改变分母给出 \(H(D,D,E)=0\)，包括全部内部三元值。这些结论均使用第二情形的普通不分歧性。第一情形不同实标签的比在野完成已经不能开根，其指数 \(157\) 部分另由 Eichler 界闭合。[完整证明，§§1–6](research/SECOND_CASE_ARBITRARY_VISIBLE_ACTUAL_PLANES.md) · [两情形的野处差别](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

<a id="second-case-fiber-rank"></a>

**三维实际空间不能恰有一个圆分可见商方向【本稿推导】。** 设 \(m=\dim E\)。对任意 \(0\ne\ell\in E^\vee\)，使用那些满足 \(H(z,\theta_{2h},v)=a_h(z)\ell(v)\) 对每个有效 \(h\) 和每个 \(v\in E\) 成立的实伪单位测试 \(z\)。系数行 \((a_h(z))_{2\le h<g}\) 的秩 \(r_\ell\) 总满足
\[
                              r_\ell\le m .
\]
把标签按 \(\ell(V_X)\) 的值分组。取最小的一组 \(B\)，记其大小为 \(n\)、组内实际点的仿射维数为 \(d\)。共同分母等式在固定一个 \(Y\in B\) 时给 \(r_\ell\le m-d+\max(0,n-2)\)。再让 \(Y\) 遍历整个 \(B\)。跨组矩阵 \(\sum_h a_h f_h(X,Y)\) 的列落在一个至多 \(m-d\) 维的空间中，并且仿射线性依赖于 \(V_Y\)，故其秩至多 \(\min(m-d,d+1)\)。反之，若一个测试行的最高指标为 \(h\)，次幂取值矩阵给其跨组秩至少为 \(\min(n,g-n,h-1,g-h+1)\)。如有 \(m+1\) 个独立行，按最高指标消元，总能选到超过上界的一行。这一矛盾同样排除了已有标签重合的情况中 \(r_\ell>m\) 的可能性。[两个秩界与端点，§1](research/SECOND_CASE_FIBER_RANK_AND_ONE_VISIBLE_QUOTIENT.md)

若 \(\dim E/(E\cap R_0)=1\)，全部有效圆分输入都可作上述测试。可见方向 \(U\) 的圆分交替矩阵至少有四个独立行，故 \(p\ge37\) 时
\[
        \dim E/(E\cap R_0)=1
        \quad\Longrightarrow\quad
        \dim E\ \ge\ \operatorname{rank}\big(H(\theta_{2i},\theta_{2h},U)\big)_{i,h}\ \ge 4 .
\]
因此，任意三维实际空间的圆分可见商只可能为零、二维或三维。若每层实际空间都落在一个三维空间 \(L\) 中，而 \(L\) 的圆分可见商恰为一维，则每层的全部比值事实上落在 \(L\cap R_0\)：三维实际张满会违反本段，二维以下由前一定理处理。要再得到全部比值开根，可以在这个共同核内逐层利用实伪单位测试。一般地，若有完整旗 \(0=L_0\subset\cdots\subset L_k=L\)，对每个 \(i\ge2\) 能以多于 \(i\) 个独立行隔离 \(L_i/L_{i-1}\)，且最后一条线有一个非零有效测试，则任一可达态的 \(E=0\)，故下降可以反复进行。[单可见商及可迭代的条件，§§2–3](research/SECOND_CASE_FIBER_RANK_AND_ONE_VISIBLE_QUOTIENT.md)

对整数起点还能把二维界提高。如果其实际空间至多五维，整数共轭轨道的定理给 \(H(\Theta,E,E)=0\)。对任意实态，只要这个交替修正为零，而且全部实际类的伽罗瓦投影至多在五个权上可由圆分杯积检出，就有 \(E\subset R_0\)。证明只对能给出真实读数的权计数；配对的高指标严格大于 \(g/2\)，与至多五列的有限差分界冲突，小指数由已验证的三单权定理覆盖。因此有任一可检测方向的第二情形**整数起点**实际维数至少为六。一般后继的实际点不必是整数共轭轨道，仍需证明其交替修正消失或使用前述逐态的秩界。[可检测权数与五维整数起点，§5](research/SECOND_CASE_FIBER_RANK_AND_ONE_VISIBLE_QUOTIENT.md)

在三维实际空间中，若不可见子空间 \(B=E\cap R_0\) 为一条线，还可约束所有沿 \(B\) 的非零边。在商平面 \(E/B\) 内，含有两个不同实际点的纤维的投影必共线。否则对每个有效圆分输入 \(z\) 和 \(0\ne u\in B\)，仿射函数 \(H(z,v-P,u)\) 会在仿射张满商平面的点上为零。先取基分母再换分母，可将 \(u\) 从 \(H(D,D,E)\) 的所有槽商去。剩下二维有效商，违反前述秩不能为一或二的结论。在传递的实际点轨道上，这意味着一条圆分不可见的实际差已经是零。[平行边、完整右核及传递轨道，§7](research/SECOND_CASE_ARBITRARY_VISIBLE_ACTUAL_PLANES.md)

**射线支撑给出的实际应用。** 设已达到射线映射的饱和深度。若可能进入非高因子的非零射线标记全出自一颗完全分裂有理素的同一带重数共轭轨道 \(y\)，则一个没有开根边的态必须满足：\(y\) 的阶恰为 \(p\)，其稳定子平凡，而本态实际空间的射线像恰为 \(\mathbf F_p[\operatorname{Gal}(F/\mathbf Q)]y\)。这是因为 \(g\) 个不同的子集和至少要用 \(g-2\) 个不同单点；缺失的两个 Fourier 权足以从这些单点恢复整个轨道。无根态恢复的整个轨道由一个元素生成，各权均为单重。故该轨道至多三维且有任何一个圆分可见方向时，就必有严格后继：二维以下用实际平面定理，三维用同一坐标对在三条单权上的逐方向消元。该结论也适用于可见商的稳定子平凡的轨道。幸存的标记在每层统一乘 \(2\)，同一论证可重复。对一般忠实 \(p\) 阶大轨道，专题给出所有分母相容的局部根分配；剩下须约束唯一定义的全局实根在各素处的取值。[单轨道恢复、严格下降与局部模型，§7](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

<a id="second-case-ordered-ray-descent"></a>

**共同坐标、全部分母与可持续的择边下降【本稿推导】。** 设 \(p\ge37,\ g=(p-1)/2,\ F=\mathbf Q(\zeta_p)^+\)。考虑已达到完整实单位对数格饱和深度的第二情形规范态。此时不同标签 \(i,j\) 在投影射线群中的值相等，当且仅当 \(n_i/n_j\in F^{\times p}\)。设所有可进入非高因子的非零标记均来自同一完全分裂有理素 \(q\) 的共轭轨道，保留原重数，每个位置至多用一次。在无根态该轨道恢复为实际幂类空间的像。固定 \(\mathfrak Q\mid q\)，取该轨道生成元的根式原像 \(v\)。写 \(U(i)=\psi_{\mathfrak Q}(1-\zeta_p^i)-i\psi_{\mathfrak Q}(\zeta_p)/2=\sum_{h=0}^{g-1}c_h i^{2h}\)，其中 \(\psi_{\mathfrak Q}\) 是模 \(\mathfrak Q\) 的 \(p\) 次剩余符号，以 \(\bar\zeta_p\) 取离散对数。设 \(d=\max\{h:c_h\ne0\}\ge2\)。若 \(v\) 的各特征分量中至多一个在 \(\mathfrak Q\) 处符号非零，**一条已知的原域根就足以启动无限严格下降**。其余分量仍可使范数比张成二维或更高维。初态已缺一颗原标记，或全轨道都在高理想时，首根自动存在。另有一支不需首根：当 \(d=2\)，恰有两个权在该处能读出非零符号，任何无根态都与有序行的秩矛盾。[射线判据和深度，§1](research/SECOND_CASE_SUCCESSOR_RAY_CLASSES_AND_MULTIPLICITIES.md) · [两权的有序比较，§6](research/SECOND_CASE_EXTERNAL_VIRTUAL_UNIT_ROWS_ON_AN_ACTUAL_PLANE.md)

为证单一可读权的结论，记其权为 \(2\alpha\)，其剩余符号为 \(b\)，\(\Gamma=(\mathbf F_p^\times)^2\)。无根时至少 \(g-2\) 个非高标签各得一颗原标记。对这样一行 \(G=\gamma^2\)，记它所在的平方标签为 \(M_G\)。对**每一列** \(X\)，令 \(w_X\) 为进入该标签的各原位置 \(H\) 的 \(H^\alpha\) 之和。真实坐标在 \(\mathfrak Q_\gamma\) 上约化后，全部非奇异列满足同一等式
\[
 G^\alpha P_{M_G/G}(X/G)=2^a b\,w_X+r_G\quad(X\ne M_G),\qquad
 P_{s^2}(i^2)=U(i+s)+U(i-s)-2U(i),
\]
其中 \(a\) 为已走的层数，\(r_G\) 为行常数，每行只缺自己的对角元。若 \(d\le g-2\)，两行在 \(g-2\) 个公共列上一致到常数，超过次数 \(d-1\)。最高两项迫使 \(d\ge3\) 时 \(M_G=AG,\ \alpha=d-1\)，其中 \(A=-12c_{d-1}/((2d)(2d-1)c_d)\) 为唯一候选。\(d=2\) 时 \(M_G=AG^\alpha,\ 2^a b=12c_2 A^2\)。在端点 \(d=g-1\)，用点指标多项式补回各自遗漏的一列，最高两项只许 \(\alpha=g-2\) 或 \(g-1\)，且仍有 \(M_G=AG\)，每支唯一确定 \(A\)。其中一次近乎置换的情形 \(G=uM_G+t/M_G\) 由二至十次幂和组成的五阶矩阵迫使 \(t=0\)。代回**所有列**均给 \(w_X\ne0\)。因此全部 \(g\) 个原标记必须仍在，恰好每个非高标签一颗。若没有可读权，非奇异列的读值恒定，直接与 \(P_{s^2}\) 的正次数矛盾。[系数、端点及全占据证明，§§4–6](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md)

从有根的父态出发，若一颗原标记不在高理想 \(J_0\)，任取原域根，后继右端 \(J_0^2\) 都缺这颗标记，故仍有根。若全在 \(J_0\)，所有非高标签的投影均为零，所以全部比值在 \(F\) 有根。在固定的一颗原素上，将 \(n_i/n_1\) 的唯一实根约化为 \(\bar\zeta_p^{h_i}\)。后继 \(i,j\) 的该处平方标签为 \((h_i-h_j)^2\)，相位相同时该处仍高。假设每一选择的后继都无根，则相位两两不同，而在同一代、同一原位置，上段至多允许两个非零平方。固定一个相位，其他相位至多四个，矛盾。故能从每个有根态选到仍有根的后继。每次 \(J_0\prod_iJ_i\longmapsto J_0^2\) 都严格缩小支撑，不能无限继续。对于原整数态，三个两两有根的标签也可在首后继才达到饱和时启动，条件与证明见专题。仍须从一般反例推出首根及对其真实素支撑的控制。[可迭代的分支选择及整数首步，§7](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md)

对二维非共线且两个权 \(2\alpha,2\beta\) 在同一处都有非零符号的态，这个择边结论至少覆盖 \(2\le d\le g-3\)。当 \(d=2\)，每行关于列 \(X\) 都是一次式。两条独立行反解出两个权的标记和，迫使 \(1,G^\alpha,G^\beta\) 在至少 \(g-2\) 个位置上线性相关；非零三字符组合的平移维数至多三、支撑至多二，矛盾。当 \(d\ge3\)，同时比较三行的正次系数。最高两项迫使单点标记的 \(M_G=m(G)\) 满足
\[
 m(G)=A_1G^{d-\alpha}+A_2G^{d-\beta},\qquad
 m(G)^2+cGm(G)\in\langle G^{d-\alpha},G^{d-\beta}\rangle .
\]
这里 \(c\) 从 \(U\) 的最高两项读出。利用 \(M_G\) 必为互异平方，将两个平方陪集交的大小界和字符指数的同余分块合用，得 \(m(G)=AG^u\)。当 \(d\ge4\)，再比较 \(d-3,d-4\) 的系数排除二次特征扭转（\(d=4\) 用权四正则），故 \(u=1\)。此时 \(P_A(AZ)\) 恰有两个非零正次项，固定层数有至多两个 \(A\)。当 \(d=3\)，有 \(\{\alpha,\beta\}=\{u,2u\}\)，\(3u=3\bmod g\)，且 \(30c_3 A^3=2^a b_u=2^a b_{2u}\)，其中 \(b_\nu\) 为相应分量的剩余符号，故至多三个 \(A\)。两种次数都迫使全部标记各占一列。固定父态的一颗原素，若所有边都走入无根态，固定一个相位后其余 \(g-1\) 个相位至多有六种，矛盾。这给出了已知首根后逐层可重复的严格下降。在 \(d=g-2\) 的端点，两行公共列的次数界须改用每行两个缺失的最高系数。它们给 \(V_{g-2}(G)=M_G V_{g-1}(G)\)，其中两个 \(V\) 都是 \(G^{-\alpha},G^{-\beta}\) 的线性组合。两式独立时，\(M_G\) 是 \(G^{\alpha-\beta}\) 的非退化分式线性函数，并将几乎所有平方映为互异平方；它只可能是单项或其倒数。再比较两项即得 \(M_G=AG\)。线性相关时两个最高读数都消失，可返回正次系数的比较。两支都使全部标签各得一颗，且在同一层至多允许两个 \(A\)。故两个非零读数现在覆盖 \(2\le d\le g-2\)，最高端点 \(d=g-1\) 的后续完整分类见下文。这里也可用有限域上的初等递推证明关于分式线性函数的断言。[双读分支的证明，§§6.2–6.4](research/SECOND_CASE_EXTERNAL_VIRTUAL_UNIT_ROWS_ON_AN_ACTUAL_PLANE.md) · [端点的独立证明与初等引理，§8](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md)

在双读最高端点 \(d=g-1\)，若实际标记已按 \(M_G=AG\) 分配，或本态两个标记和函数的 \(g-1\) 次 Fourier 系数均为零，则无根必全占据，且 \(12c_{g-1}/A=2^a(b_{g-2}-b_{g-1})\ne0\)。这迫使至少一个可读半权等于 \(g-2\) 或 \(g-1\)。对整数初态的任意非高素，因 \(n_i=\sigma_i n_1\)，对应的最高权必要条件不需射线深度、首根或单轨道假设。因此只要 \(p\) 同时不整除 \(B_{p-5},B_{p-3}\) 的分子，整数初态的每颗非高素都有 \(c_{g-1}=0\)。随后的端点分类证明，在这里的饱和单轨道双读设定中，未按此方式排列的无根态可以排除。[最高端点与整数原素，§9](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md)

**二维非共线态的另一项严格下降。** 在同一饱和单轨道设定中，若轨道的全局根式原像张成二维平面 \(L\)，即使内部圆分杯积在整平面上为零，也可用外部实伪单位 \(z\) 测试。若协向量 \(H(z,\theta_{2h},\cdot)|_L\) 的张成空间为一维，最高非零半权至少为四，则无须预给首根即可逐层下降。证明保留 \(H(z,L,L)\) 的面积项，迫使除一个以外的全部标签落在同一条仿射直线上。无根态须同时含至少 \(g-2\) 个原轨道单点。于是一个非零的轨道仿射函数至少在 \(g-3\) 个位置为零，其平移空间维数至多三，而平移的支撑须覆盖全群，故 \(g\le9\)，矛盾。多来源时，若一颗非高素 \(q\) 的 \(\operatorname{ord}_p(q)=f>1\) 为奇数且 \(U\ne0\)，至少 \(g-d\) 个其他标签要收到有效标记；每颗供给素的剩余次数须与 \(f\) 互素。这可以用来排除实际支撑中的候选来源。[外部测试与二维下降，§§1–5](research/SECOND_CASE_EXTERNAL_VIRTUAL_UNIT_ROWS_ON_AN_ACTUAL_PLANE.md) · [供给素的剩余次数，§§1–3](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md) · [多个素轨道的带重数消元，§8](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

<a id="second-case-single-orbit-first-root"></a>

**一般非正则指数的至多二维单轨道可直接严格下降【本稿推导】。** 设 \(p\ge37,\ g=(p-1)/2\)，规范第二情形实态已达到实单位对数格的射线饱和深度。取全部不规则偶权的投影 \(P\)。假设能够进入非高理想的非零射线标记都来自同一个完全分裂有理素 \(q\)，每个共轭位置至多使用一次。写 \(y=nP\pi[\mathfrak q]\)，其中 \(n\) 为原重数，\(\mathfrak q\mid q\) 为实素，\(\pi\) 取射线 \(p\) 主部，所有位置的原值是 \(y\) 的共轭。若 \(p\nmid n\)，\(y\) 至多有两个非零特征分量，且该素的圆分剩余函数 \(U\) 有某个 \(c_d\ne0,\ d\ge2\)，则**每个可达态都有一对不同标签在原实圆分域开根**。故右端理想的支撑必无限严格缩小，排除这样的起始态。该定理允许一般实坐标、非共线的实际范数比以及未知的实类数；开根从第一层即由这些假设推出。[原重数、奇偶 Artin 读数及完整证明，§6](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md)

证明先反设某一层无根。其实际比值空间在射线群中的像必须等于 \(y\) 的整个共轭空间，且 \(y\) 恰为 \(p\) 阶。下面三步把同一颗素在射线群和普通类群的两次出现联系起来。

1. **确定标签。** 设 \(d\) 是 \(U\) 的最高半权。局部两个权皆可读时，最后的端点 \(d=g-1\) 现已覆盖：无根必有 \(M_G=AG\)，且各标记各占一个标签。最高 Fourier 修正的两行经消元，迫使两字符有有界整数关系。在相应子群陪集上，关系变为 Laurent 多项式恒等式；多项式商几乎处处取平方，字符和界迫其为单项。低阶字符与顶行退化的分支由后续三个系数分别消去，\(p<211\) 的剩余输入用 Bernoulli 递推处理。这项分类只要求**两个权在该素可读**，允许其他全局分量读零，也无需 \(p\nmid n\)。与中间次数合并，双读单轨道在一条已知首根后，对全部 \(2\le d\le g-1\) 均可持续择边下降。[最高端点的一般权对，§10](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md) · [含最高权的退化情形，§7](research/SECOND_CASE_EXTERNAL_VIRTUAL_UNIT_ROWS_ON_AN_ACTUAL_PLANE.md)
2. **从原重数去掉一个奇权。** 在标准分配 \(M_G=AG\) 中，各比值幂类满足 \([n_i/n_j]=\sum_w(i^w-j^w)t_w\)，\(w\) 为轨道中实际的偶权。这使圆分单位在该素的读数与 \(t_w\) 的读数满足同一套可逆主子式，无须坐标本身有理。于是在有非零读数的权中，至少一个同权圆分单位也有非零读数。逐特征单位指数公式排除了这个权的普通实类群 \(p\) 部分。另一方面 \(p\nmid n\)，故原素普通理想类的任何非零偶权投影，必在 \(y\) 的两个候选权之中。经 Artin 对偶，在 \(\mathfrak Q\) 已只剩至多一个可读奇权。下文的奇、偶差分不允许这样的素占据 \(g-2\) 个标签，与无根态至少需要 \(g-1\) 个标签矛盾。[局部换基与主子式，§2](research/FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md) · [逐特征圆分单位指数](https://doi.org/10.5802/aif.1299)
3. **排除低次数的另一种排列。** 在 \(d=3\) 的双读例外中，有序方程给两半权 \(\{u,2u\}\)、\(3u=3\bmod g\)。奇矩读取 \(b^6a_b\) 及其乘 \(b^{-2u}\) 的值。两项都只能使用 \(1-2u,1-4u\) 两个镜像奇权，故首项必须是单个字符，平方后给 \(u=-5\bmod g\)。这将迫使 \(g\mid18\)，余下的 \(p=37\) 只有一个不规则指标。\(d=2\) 单读例外用 \(b^4a_b\) 的平方与下一奇矩也会要求落在候选以外的奇权。零读数情形直接违反非奇异列的非常数差分。于是每一层都得到根；下行只删去原位置并对幸存重数乘二，所需假设逐层保持。[低次数奇矩与原域根，§6](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md)

<a id="second-case-odd-character-occupation"></a>

**最高半权的一项无须首根的严格下降【本稿推导】。** 令 \(p=2g+1\ge37\)，在任一规范第二情形实态中固定完全分裂素 \(q\) 及其上方的 \(\mathfrak Q\)。在 \(\mathfrak Q\) 取 \(p\) 次剩余符号 \(\psi\)，把 \(\psi(1-\zeta_p^i)-i\psi(\zeta_p)/2\) 写成 \(U(i)=\sum c_h i^{2h}\)，令 \(d=\max\{h:c_h\ne0\}\)。假设 \(\psi\) 在普通奇不分歧根式上至多检出一个特征权。若 \(d=g-1\)，则 \(q\) 的上素至多占据 \(g-3\) 个不同非高标签。这个断言不需要限制实根式的维数、原支撑中的其他素数或射线深度。它对满足 \(2\le d\le g-2,\ 4p^{g-d+3}<6^g\) 的次数也成立。若实际实范数比及其共轭又至多有两个可读偶权，则范围扩大到全部 \(d\ge2\)。[局部禁制的完整证明，§§5.1–5.2](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md)

反设 \(q\) 占据至少 \(g-2\) 个标签。在一颗固定上素读出同一坐标对的全部共轭，记有向非高标签为 \(a_b\)，其中 \(b\in\mathbf F_p^\times\) 标记共轭。因子 \((A+\zeta_p^hB)/(1-\zeta_p^h)\) 在每行仅有一个奇异列。它的实际单位部分给一个同时进入奇、偶读数的修正。前三个奇矩都必须是同一字符 \(b^o\) 的常数倍。它们迫使 \(a_b^2=A_* b^{-2}\)，且修正在所有选定行上相同。将这个修正加入 \(U(0)\)，所得偶多项式 \(\widetilde U\) 的奇差分 \(\widetilde U(x+\lambda)-\widetilde U(x-\lambda)\) 只能是一个单项 \(C x^{2m-1}\)，其中 \(\lambda^2=A_*\)，\(m=d\) 或 \(g\)。偶差分则等于 \(\tanh(\lambda\partial/2)\, Cx^{2m-1}\)。故对于每个 \(1\le s<m\)，只要 \(p\nmid (4^s-1)\operatorname{num} B_{2s}\)，就必须有 \(p\mid\operatorname{num} B_{2(m-s)}\)。特别地，写 \(r=\operatorname{ord}_p4\)，即有
\[
 m-1\le 2i(p)+\lfloor(m-1)/r\rfloor .
\]
另一方面 \(p^{i(p)}\le h_p^-\le2p(p/24)^{g/2}\)，且 \(4^r>p\)。两界在 \(d=g-1\) 将迫使 \(6^g<4p^4\)，与 \(p\ge37\) 矛盾。若至多两个偶权可读，\(m\ge4\) 时 \(s=1,2,3\) 已强制三个不同可读偶权；\(m=2,3\) 时首项要求权二或四不规则，也不可能。[经典相对类数上界，式 (14)](https://publi.math.unideb.hu/paper/1570/download/10_5486_PMD_2011_4882.pdf#page=10)

在饱和射线层，如果有效标记来自上述 \(q\) 并至多再有一颗例外实素，则不同标签射线和全异至少需要 \(g-2\) 个标签由 \(q\) 供给，已经矛盾。每一可达态因此至少有一对范数比在原实域开根，经 \(J_0\prod_iJ_i\mapsto J_0^2\) 得到严格下降。对最高次数，这一步对偶权数无任何要求。整数初态中任一非高素的全部共轭占满 \(g\) 个标签，故上述禁制已可直接用于整数点。另在真实父子两层之间，奇异列的修正精确等于父边补数 \(u-1\) 的单位部分符号 \(\psi(\sigma_b(u-1))\)。这给出按所有父边共同的圆分差谱预先选择保持整个素轨道为高的判据，也可用于有多个奇权时。[父边补回缺列与谱判据，§5.3](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md)

**多个来源的同步选择。** 若每个来源处其余来源合成的射线原像都被当地符号消去，局部 \(d=2\) 时，一个进入非高因子的来源必须占满全部标签，且只能检出单个半权 \(1+g/2\)。同一层、同一素处，进入非高的根相位差落在一个四次单位根陪集中。这样的相位差不能构成三角形，因此至多三个可活动来源时，可在所有边中同时避开三种来源。整数初态的原非高素不能有 \(d=2\)；据此前后使用不同的标记池，可在专题所列的饱和条件下取得首根并反复下降。[逐源维数、三色选择及启动条件，§9](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

<a id="second-case-multiple-orbit-moments"></a>

**同一对坐标迫使多个完整素轨道同时留在高因子【本稿推导】。** 令 \(p=2g+1\ge37,\ F=\mathbf Q(\zeta_p)^+\)。在已经达到射线饱和深度的第二情形实态中，设能给非高因子提供非零射线标记的全部来源都是完全分裂有理素 \(q_j\)，每个来源的完整共轭轨道都在起始支撑中，各共轭位置具有相同原重数 \(n_j\)。对第 \(j\) 个来源，记 \(I_j\) 为在那里有非零剩余符号的普通实根式半权集，\(d_j\) 为该素的偶圆分剩余函数的最高半权。假设有一个公共的 \(t>1,\ t\mid g\)，使每个非空 \(I_j\) 都落在一类 \(a_j\bmod t\)，并满足
\[
             3\le d_j\le g-2,\qquad
               a_j\not\equiv0\bmod t,\qquad a_j\not\equiv d_j-1\bmod t .
\]
读数全零的来源只需 \(d_j\ge2\)。则**每个可达态的所有范数比都在 \(F\) 开根**。来源的数目、原重数以及各源的可读权数均可任意，不要求一颗来源在另一颗素处的剩余符号为零。若某个来源恰有 \(a_j=d_j-1\bmod t\)，专题还给出只由该素的圆分剩余函数系数决定的逐素排除法。例如 \(p\equiv1\bmod4\) 时，各素处的可读半权全为奇数、各 \(d_j\) 也都是上述范围内的奇数，就可取 \(t=2\)。[完整多源下降证明，§7.1](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#orbit-congruence)

证明取平方标签 \(X=i^2\)，写 \(V_X=[n_i/n_{i_*}]\)。在一颗固定上素读取 \(\sigma_bV_X\)，记 \(G=b^{-2}\)，\(M(G)\) 为该原位置进入的平方标签，高位取零。因为所有分母来自同一对坐标，每一行除自己的一个奇异标签外都是 \(X\) 的 \(d-1\) 次以下多项式，最高项系数为 \(2c_d\binom{2d}{2}G^{-d}M(G)\)。取阶 \(t\) 的子群 \(H\)。行 \(G\) 与 \(hG\) 在至少 \(g-2>d-1\) 个公共非奇异列上按 \(h^{-a}\) 成比例，所有系数因此按同一比例变化。最高项给 \(M(hG)=h^{d-a}M(G)\)。在某个非高位置再比较次高项，便要求 \(d-a\equiv0\) 或 \(1\bmod t\)。题设只余第一种，每个标签收到的原位置都是完整的 \(H\)-陪集。于是全部来源对每一列的射线理想类之和均被 \(H\) 固定。射线单射给每个真实 \(V_X\) 本身被 \(H\) 固定，故各来源的非平凡 \(H\)-字符均读零，这与任何一行有非高位置时的非零最高项矛盾。所有来源都留在高因子，因此每个范数比在原域开根。后继保留整轨道、幸存重数乘二，有限素理想支撑却从 \(J_0\prod_i J_i\) 严格缩到 \(J_0^2\)，迭代得矛盾。

**各来源的次数与读权可以不同。** 置 \(Z_e=g^{-1}\sum_X X^{-e}V_X\)，这是各素共用的实际范数乘积。在 \(2\le d\le5\) 且 \(q\) 的完整轨道均在支撑中时，若标签 \(X\) 收到了 \(q\) 的位置，则
\[
     \sum_{G:\,M(G)=X}G^d\,\psi_{\mathfrak Q}(\sigma_b Z_{d-1})
       =2c_d\binom{2d}{2} X\,\#\{G:M(G)=X\}\ne0 .
\]
即使来源数、可读权数和原重数都不受限制，这一局部等式也成立，而且无须射线深度。左端通过缺失的正则权精确消除了奇异列的实际修正。对已经饱和的态，可分别算出哪些来源的带重数射线类能够向 \(Z_e\) 的哪些权供给非零投影。任何进入非高因子的来源都必须有一个同样进入非高的来源支持它，其中可以包括自身。若可能的供给关系不含有向环，则逐层全高并严格下降。一般次数还可用两个不同的 \(Z_e\) 取得这一判据。[共同范数乘积与逐纤维恒等式，§7](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#common-moment) · [异次来源的有向图判据，§7.2](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#source-moment-graph)

**原整数点与原重数。** 在三条整数边上，可对同一类非高素的圆分单位读数作线性组合。设中央边的非零组合具有最高偶次数 \(k\)，则全局实范数 \(n_1\) 的第 \(k\) 个权分量消失。若剔除这些权后，其余不规则权在平方标签群上有非平凡的公共核，则整数初态取得首根。这里还未证明每个假想整数点都会提供足够多的此类读数。另对饱和单轨道的标准排列，写 \(t=v_p(n)\)，无根要求至少一个可读圆分单位的纯权分量在野处有 \(p^{t+1}\) 次根。独立地，单读时奇差分的 Bernoulli 系数给必要界 \(d\le2i(p)<g-1\)，所以最高端点对任意原重数都能严格下降，其中 \(i(p)\) 为不规则指标数。[原整数的三组读数与首根，§11](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md) · [被 \(p\) 整除的原重数与次数界，§7](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md)

**从原整数接上多源下降。** 设 \(h=v_p(c)\)，\(|a+b|=p^{ph-1}u^p\)，中央非高素的读数所能给出的最高主元集合为 \(\Pi_c\)，全部不规则偶指标为 \(J\)。若 \(\gcd(g,\{k/2:k\in J\setminus\Pi_c\})>1\)，则上述公共核给出首根。首后继有 \(\mathfrak X_1=(u)^2,\ M_1=2gh-1\)，故此时完整轨道及每处重数 \(2v_q(u)\) 已由整数性保证。如果 \(p(4gh-3)\ge(s_0+1)g+1\)，且 \(u\) 中须保留的各来源满足上述多源判据，便从该整数点一直下降到矛盾。此处 \(s_0\) 是实单位对数格的饱和指数。这个整数启动判据本身有明确限制。每个能从 \(J\) 删去的中央主元 \(m\) 都要有 \(m-2\in J\)；若只保留那些前一项正则的不规则指标，这些半权与 \(g\) 的最大公因数已为一，则增加中央原素读数也不可能用此判据取得首根。指数 \(157\) 正属此例，主稿的行列式证明避开了这一障碍。[整数首根、素支撑及深度的衔接，§7.3](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#integer-to-multiple-orbits)

也有一条完全不要求射线深度的推论。若起始支撑中有若干完整原素轨道，已由上述共同坐标的系数检验逐颗排除它们的非高位置，便可用其全部剩余符号测试普通实根式 \(R\)。若这些符号的共同核为零，真实范数比就都在 \(F\) 开根。若共同核至多二维，且它的每个非零方向能由圆分 \(p\)-单位杯积检出，二维实际空间定理也给同一结论。这批素在每个严格后继完整保留，其余支撑完全不限。尚未证明任意原整数都必有足够多的这种实际素。[高素检测与无深度下降，§7.4](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#unit-and-prime-tests)

<a id="second-case-two-residue-descent"></a>

**同一对坐标给出的二剩余类分类【本稿推导】。** 记 \(g=(p-1)/2,\ p\ge37\)，以平方 \(X=i^2\in\Gamma\) 标记 \(g\) 个实范数。固定一颗实际坐标素 \(q\)，将它的一处剩余符号拉回各共轭位置。记 \(I_q\) 为该符号在普通实不分歧根式上能读出的半权，\(d\) 为当地偶圆分单位剩余多项式的最高半权。取阶为素数 \(\ell\ge5\) 的子群 \(H\le\Gamma\)。若 \(I_q\bmod\ell\) 至多含两个剩余类，且 \(4\le d\le g-2\)，则在本态所含的每条完整 \(H\) 轨道上，非高标签 \(M(hG)\)（高处记为零）只有三种可能
\[
                   0,\qquad m,\qquad A hG \quad (m,A\in\Gamma).
\]
奇剩余次数 \(f=\operatorname{ord}_p(q)>1\) 时只余前两种。故一个轨道在取后继时只能整轨保留或消失。此处没有限制不同来源的个数，也没有假设不同分母的范数比彼此共线。

当 \(d\le g-3\)，两条基准行和任一目标行共用至少 \(g-3\ge d\) 个非奇异标签，可恢复次数至多 \(d-1\) 的每个系数。设 \(t=hG,\ v=M(t)\)。最高三个正次系数给 \(v,\ a v^2+btv,\ c v^3+etv^2+wt^2v\) 同在两个字符张成的空间，其中 \(ac\ne0\)。若 \(v\) 有两个非零字符，二次式把其指数限到 \(\{0,1\}\)；写 \(v=m+nt\)，则二次、三次式分别给 \(n=-b/a=-e/(2c)\)。由实际二项式系数，这要求 \(12c_{d-1}=15c_{d-1}\) 且 \(c_{d-1}\ne0\)，矛盾。单字符的二次、三次项又将指数限到 \(0,1\)。在 \(d=g-2\) 必须保留奇异列的实际读数；五个最高系数给同一分类。最高两修正矩独立时额外要求两剩余类为 \(\{-1,-2\}\)，且 \(A=-56c_{d-1}/(110c_d)\)。[三系数证明与奇剩余次数](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#two-residues) · [次高端点的完整证明，§13](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md#two-residue-endpoint)

**从整数起点取得可重复的原域根。** 有两种用法。

1. 对任意 \(p\ge37\)，若射线映射达到完整饱和深度，可按轨道计算可能收到非零射线类的标签数。恒高轨道占零个，只能恒定分配的轨道占至多一个，可能比例分配的轨道占至多 \(\ell\) 个。若总数至多 \(g-2\)，两列同为零，其范数比就在 \(F\) 开根。每个后继保留以上轨道的一个子集，所以同一不等式给出严格下降。例如各有效有理素都只有恒定或高分配，且有完整上素时，只须 \(\sum_q g/\operatorname{lcm}(f_q,\ell_q)\le g-2\)。各素的 \(\ell_q\) 可以不同。[轨道数、原重数与归纳，§8.4](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#count-orbits-for-a-root)
2. 当 \(p\equiv1\bmod4\)，可只要求射线映射在对合 \(\tau\) 的反变部分单射，并令模 \(\mathfrak p^b\) 满足 \(b\le(2M-1)p-g\)。原整数的 \(t_P=AB/(A+B)^2\) 被 \(\tau\) 固定，故 \(M(-G)=-M(G)\)。对有非固定射线标记的来源取完整阶 \(2\ell\) 轨道。若逐素检验已排除比例分配，一条活动轨道只能在两半分别取 \(m,-m\)。它要求 \(d\) 与 \(d-\ell\) 同时在 \(I_q\bmod 2\ell\) 中，因为真实行只有 \(\pm m\) 两个潜在奇异标签，而最高两个系数各有对应字符的非零分量。缺其一即可排除活动。若每个此类来源均被排除，其余标记的射线值逐个被对合固定，则 \(\Phi_b([n_X/n_{-X}])\) 固定。由 \(n_X=(A+B)^2(x_i-t_P)\)，又有 \(\tau(n_X/n_{-X})=n_{-X}/n_X\)，故其像为零、其类反变，得到 \(z^p=n_X/n_{-X}\) 于 \(F\)。较浅射线的反变核也可用已证逐层为高的一组素共同检测。实根唯一给 \(\tau z=z^{-1}\)；于是新坐标 \((z,-1)\) 的参数仍被固定，新右端为 \(J_0^2\)。整轨保留和支撑严格减少使证明逐层成立，从原整数启动时无须预先有根。还可同时比较所有反标签比的实际射线权。例如各来源取同一个阶 \(\ell\) 子群、每个原轨道等重时，真正活动的常数分配要求每个非零 \(c_{q,k}\ (k\ge2)\) 都有 \(\ell\mid k\)。[对合下降的精确假设，§8.1](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#two-residues-involution) · [不同来源须同时满足的权条件，式 (31)–(32)](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#anti-source-weights)

**从一个已知首根检验原整数的素因子。** 若首根标签稳定子 \(B_0\) 含阶 \(\ell\ge5\) 的子群（\(\ell\) 素数），固定这一子群中一条非平凡首边。写 \(|a+b|=p^{ph-1}u^p,\ h=v_p(c)\)，则其后继的支撑来自 \((u)^2\)。设 \(q\mid u\) 有奇剩余次数，在此子群上有 \(m\) 个可读剩余类。若 \(2\le m\le4,\ m+2\le d\le g-m-1\) 且 \(d\bmod\ell\) 不可读（不足两类时也可用二类的次数界），则可把它计入以下乘积。来自同一组实根的相位差给 \(M(G)=G(L(X/G)-L(Y/G))^2\)。比较所有父边后，若相位有非零频率 \(s\) 且仅有这一个，则 \(d+j(2s-1)\) 必须可读，\(1\le j\le m+1\)，矛盾；双频时四次项给五个必需频率。因此这些 \(q\) 全部留在首后继的高因子。它们连同其他已证全高的素按原重数的乘积 \(D\) 满足
\[
        D<\left(\frac{u}{2^{-(p-1)/p}p^{\,2gh-1}}\right)^{1/p}.
\]
此界无需射线饱和，即使指数 \(p\equiv3\bmod4\) 也可用。射线法和此范数界分别还需从一般整数点推出实际标记的权条件、或足以违反此界的整除关系。二次来源之间的真实自环和互补两权，在同权读数秩至多一及专题所列支撑条件下，也可从已有两两开根的父标签中选出可迭代的同一条边。[原整数相位及严格范数界，§8.3](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md#integer-phase-four-residues) · [互补两权的严格择边，§11](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md#complementary-pair-descent)

<a id="second-case-two-integer-edges"></a>

**两条整数首边的根理想不能按同一个置换对应【本稿推导】。** 这一点不需要射线深度，而且即使每颗素都能读到自己的最高半权 \(d\bmod\ell\)，仍能给出矛盾。设整数的开根标签子群含素数阶 \(\ell\ge5\) 的生成元 \(\theta\)，取真实首边 \(e=(\theta,1),\ e'=(\theta^2,1)\)。取 \(2s=1\bmod\ell,\ \gamma=(1+\theta^s)^2\)。若一颗 \(q\mid u\) 在此子群上满足上段至多四个可读类及相应次数范围，则前述相位证明将每个陪集上的相位限制成常数或 \(b+aT^s\)。因而在该素的**每个**实上素，两条后继的非高标签满足 \(M_{e'}=\gamma M_e\)。其中乘数 \(\gamma\) 与素、上素和相位系数无关。偶剩余次数的素两边都高。若奇剩余次数 \(f_q=\operatorname{ord}_p q\) 被 \(\ell\) 整除，分解群中的 Frobenius 同样强迫上述相位形式，无须另查可读类。

写 \(d_X(e)=\mathrm N\sqrt{J'_X(e)}\)，取的是原重数所给的整理想平方根。两条边的 \(d_X\) 使用同一归一化常数 \(R=\mathrm N J_1\)。若 \(d_X(e)=d_{\gamma X}(e')\)，整数范数在野素处的展开给
\[
 \operatorname{Tr}(x_k\Delta_e^2)\equiv
 \operatorname{Tr}(x_{k'}\Delta_{e'}^2)\pmod p,\qquad
           k^2=X,\quad (k')^2=\gamma X,\quad \Delta_{(i^2,j^2)}=x_i-x_j .
\]
以 \(X\) 乘两迹之差，得到次数至多三的多项式。一次项是 \(-g/1440\) 乘以 \(\theta+\theta^{-1}-\theta^2-\theta^{-2}\ne0\)。故至多三个标签可有相同的对应范数。若 \(u\) 的所有素都遵守同一置换，则所有 \(g\) 对根理想逐素相同，与 \(g>3\) 矛盾。这里比较的是同一整数点的两个不同后继，未要求它们继续开根。

更精确地，把真正违反 \(M_{e'}=\gamma M_e\) 的有理素按 \(u\) 中原重数相乘为 \(B\)。在至少 \(g-3\) 个标签上，相应两个范数之比约分后的分子和分母都由 \(B\) 的素构成，且都大于 \(p^{4ph-7}/(p^{1/p}-1)\)。于是至少要有两颗不同的素整除 \(B\)，它们的阶均为奇数且与 \(\ell\) 互素，还须满足
\[
       \sum_{q\mid B}\frac{g}{f_q}\ge g-3,\qquad
       B>\left(\frac{p^{1/(2p)}p^{4ph-7}}{p^{1/p}-1}\right)^{1-3/g}.
\]
在原有两条首边的高阶迹矩阵中，凡是遵守同一置换的素都只给零行。因此原有的秩下界也可只数真正违反置换的素，具体见专题式 (26)。若没有这样的素，或它们在原整数中所占的重量不足，这个整数点已被直接排除。尚缺在一般整数反例中强制存在合用的首边子群，以及从另一条整数关系限制这些素的总量。[两首边的完整证明与精确野深度，§9](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md#two-integer-edges) · [原整数的迹展开，§§1.3–1.5](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

**对第一情形的复核。** \(n_i=(A+B)^2x_i-AB\) 及圆分差分仍成立。对 \(p\ge7\) 的第一情形整数点，不同标签的比在野完成已经没有 \(p\) 次根，故不能用第二情形的普通不分歧空间来限定 \(I_q\)，也无法从这个比值构造上述 \(J_0^2\) 后继。指数 \(157\) 的第一情形已另由 Eichler 判据排除。[野局部幂类的证明](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md) · [指数 157 的两种情形](#second-case-157-matrix)

<a id="second-case-actual-ideal-rigidity"></a>

**理想之比唯一确定有序标签与原坐标参数【本稿推导】。** 取 \(p\ge5,\ F=\mathbf Q(\zeta_p)^+,\ g=(p-1)/2\)。对任一规范第二情形实态 \(P=(A,B)\)，令 \(y_P=AB/(A+B)^2,\ x_i=(2-\zeta_p^i-\zeta_p^{-i})^{-1}\)，并令 \(J_i^P\) 为非高标签 \(i\in\mathbf F_p^\times/\{\pm1\}\) 的根理想。对任意两态及两对不同标签有
\[
 \frac{J_i^P}{J_j^P}=\frac{J_k^Q}{J_l^Q}
 \quad\Longleftrightarrow\quad (i,j)=(k,l)\ \text{且}\ y_P=y_Q .
\]
这里相等指分式理想相等。证明中不预设任何范数比在 \(F\) 开根。令 \(u_P=(x_i-y_P)/(x_j-y_P)\)，则 \((u_P)=(J_i^P/J_j^P)^p\)，且 \(v_{\mathfrak p}(u_P-1)=(2M_P-1)p\)，其中 \(v_{\mathfrak p}(p)=g,\ M_P\ge2\)。由 \(\sigma y_P\le1/4\) 及 \(x_i=1/(4\sin^2(\pi i/p))\)，各实嵌入均有 \(p^{-4}<\sigma u_P<p^4\)。若两理想比相等，\(\epsilon=u_P/u_Q\) 是全正单位。若 \(\epsilon\ne1\)，其野精度和实处估计同时给出
\[
 p^{3p}\ \le\ |\mathrm N(\epsilon-1)|
   =\prod_\sigma |\sqrt{\sigma\epsilon}-1/\sqrt{\sigma\epsilon}|
   <p^{4g}.
\]
因 \(3p>4g\)，必有 \(\epsilon=1\)。而 \(\operatorname{sgn}(\sigma u_P-1)=\operatorname{sgn}(x_{\sigma i}-x_{\sigma j})\) 的整组符号唯一恢复有序标签；代回分式即恢复 \(y_P\)。反向由分式理想群无挠得到。专题给出用四项半区间符号恢复标签的证明，以及允许分母理想存在时同一个范数估计。[理想比的完整证明，式 (8)–(11)](research/SECOND_CASE_ARCHIMEDEAN_SIGNATURES_OF_EVERY_REAL_DESCENT_SUCCESSOR.md#ideal-ratio-rigidity)

由此，对于任一非恒等 \(\sigma\in\mathrm{Gal}(F/\mathbf Q)\)，至多一个 \(J_i\) 被 \(\sigma\) 固定。否则固定了两个标签的比，而共轭使有序标签变成 \((\sigma i,\sigma j)\)。设 \(\mathcal B\) 由在至少一个标签上改变理想分配的有理素组成，\(f_q=\operatorname{ord}_p q\)。每颗实际非高素都有奇数 \(f_q\)；若 \(\operatorname{ord}(\sigma)\mid f_q\)，它的每颗实上素均被固定。不同标签的素支撑互不相交，故
\[
                      \sum_{q\in\mathcal B}g/f_q\ \ge\ g-1 .
\]
这条必要条件适用于整数起点和任意规范实后继。它也区分同一个父态中两条已开根的无序边：若两后继有两个相同的非高理想（允许重排标签），将它们相除即得相同的后继参数；由 \(y'=-r/(r-1)^2\)，父根只能相等或互逆，对应同一无序边。故两条不同边的非高理想表至多重合一项。[真实素支撑与相位，式 (12)–(13)](research/SECOND_CASE_ARCHIMEDEAN_SIGNATURES_OF_EVERY_REAL_DESCENT_SUCCESSOR.md#actual-moving-support)

<a id="second-case-original-multiplicities-and-one-edge"></a>

**由同一整数点的三条边取得首根的充分条件。** 设 \(p\ge11\)，\(a^p+b^p=c^p,\ p\mid c,\ h=v_p(c)\)。在中央、两侧三块 \(s\) 中，取实际分子根理想 \(I_s=\prod_{q\in Q_s}\mathfrak q_{s,q}^{m_{s,q}}\)，每个完全分裂的 \(q\) 使用与该边匹配的上素。各自令 \(\alpha_s=\min_q v_p(m_{s,q})\)，\(D_s^{p^{\alpha_s}}=I_s\)。已证原重数界为 \(\alpha_s\le h-3\)。由这三组实际分子的野深度，可在无挠的互补奇权格中先消掉 \(p^{1+\alpha_s}\)，再得到
\[
       \sum_{q\in Q_s}(m_{s,q}/p^{\alpha_s})\, f_{s,q}=0\pmod p ,
\]
其中 \(f_{s,q}\) 是该上素在 \((1-\zeta^j)/(1-\zeta)\) 上的整行幂剩余符号。三条实际根式在这些标记的 Artin 读数都是同一行 \(f_{s,q}\) 的平移、差分或零。因此各 \(D_s\) 均消去三个实际根式轨道，即使 \(I_s\) 在模 \(p\) 类群中本来为零也可使用。对非平凡偶权 \(k\)，若三个 \(D_s\) 在 \((\mathrm{Cl}(K)/p)_{1-k}\) 上的投影张成该空间，完美配对给 \(v_k=e_k[n_1]=0\)；也可用专题式 (6)–(7) 的逐标记读数检验。令 \(S\) 为尚未消去的非平凡偶权。若
\[
                       \gcd\bigl(g,\{k/2:k\in S\}\bigr)>1 ,
\]
则存在阶大于一的标签 \(t\)，对所有 \(j\) 均有 \([n_{tj}/n_j]=0\)。这些范数比在 \(F\) 中有 \(p\) 次根，取一条即得新右端 \(J_0^2\) 并严格缩小支撑。此处使用整数点的三组标记；在一般后继上重复该步还需要新的消权依据。[原重数的选取、普通对偶及首根，式 (3)–(8)](research/SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md#primitive-weighted-first-root)

**一条首边已能排除某些原整数点。** 在 \(p\ge37\) 的整数态令 \(|a+b|=p^{ph-1}u^p\)。若开根标签子群含素数阶子群 \(H=\langle\theta\rangle\)，从一条边 \((j,\theta j)\) 开根。令 \(B\) 为在其后继改变至少一个标签的 \(H\) 分配的 \(q\mid u\)，各按在 \(u\) 中的原素幂相乘。后继有 \(M'=2gh-1\) 及右端 \((u)^2\)。由下段证明的每一非高理想的平凡稳定子，以及带分母的实处估计，得到
\[
 \sum_{q\mid B}g/f_q\ \ge\ g,\qquad B>p^{\,gh-3/4-g/p}.
\]
阶二时，\(\theta J'_X=J'_{\theta X}\)，两个理想互素且均非单位，故每个标签都须移动。阶三时，设某个奇剩余次数原素在 \(H\) 上能读到 \(m=1,2\) 个普通半权剩余类，且其圆分符号的最高半次数满足 \(m+2\le d\le g-m-1\)。共同坐标的相位在每个三元陪集都是 \(b+aT^2\)，故该素在每个标签上的分配均被 \(H\) 固定，可以从 \(B\) 剔除。阶二也有基于奇偶读数的全高检验。经此剔除若剩余原素达不到任一界，与这条首边矛盾；配合上一段实际消权取得该边时，这就给出对原整数点的条件性排除。一般非正则指数仍须控制剩余偶权或上述原素的来源、大小。[小阶首边的逐素证明，式 (27)–(30)](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md#one-edge-small-stabilizer)

<a id="second-case-disjoint-children"></a>

**同一对坐标的不同开根边给出完全不同的后继根理想【本稿推导】。** 设 \(p\ge37\)，同一规范实态有两条不同的无序开根边 \(e=\{i,j\},\,f=\{k,l\}\)。允许两边没有共同标签。对任意子标签 \(X,Y\)，都有 \(J'_{e,X}\ne J'_{f,Y}\)。这是整理想本身的不等式；同一个有理素仍可能参与多个理想，绝对范数也可能相同。

为证此式，把 \(e\) 定向，取 \(r_e^p=n_i/n_j\)。用普通实标签书写 \(x_X\)，置
\[
 L_{e,X}=1+\frac{(r_e-1)^2}{r_e}x_X,\qquad
 T_{e,X}=n_in_j L_{e,X}^{\,p}.
\]
若父态公共理想归一化为 \((n_i)=\mathfrak D^2J_i^p\)，则
\((T_{e,X})=\mathfrak D^4(J'_{e,X})^{p^2}\)。这是两个后继可直接比较的原因，选哪一端作分母都给同一个 \(T_{e,X}\)。写 \(E=T_{e,X}/T_{f,Y},\ N=(2M-1)p\)。野处 \(n_i=-AB(1+z x_i)\)，其中 \(v_{\mathfrak p}(z)=N+1\)。首阶项含 \(\delta=x_i+x_j-x_k-x_l\)。因四个标签来自不同无序对，\(\delta\ne0\)：\(x_i\) 的各偶特征和为非零常数乘 \(L(2,\chi)\)，故这些共轭元线性无关。又 \(\kappa\delta\) 为整元，每个共轭的绝对值小于 \(p^2\)，得到 \(v_{\mathfrak p}(\delta)<2g\)。另一方面 \(v_{\mathfrak p}(r_e-1)=N-g\)，故 \(L_{e,X}^{p}-1\) 深度至少 \(2N-g-1\)，严格高于 \(N+1+v_{\mathfrak p}(\delta)\)。二阶乘积项也有更高赋值。因此 \(E\ne1\) 且 \(v_{\mathfrak p}(E-1)\ge N\)。

在实处，令 \(\eta=4\log(p)/p\)，则 \(|\log(\sigma r_e)|<\eta\)。所有实标签跑一个完整周期给
\[
  1\le \mathrm N L_{e,X}
    \le \frac{\sinh(p\eta/2)}{p\sinh(\eta/2)}<p^2 .
\]
父范数的部分由同一个 \(y=AB/(A+B)^2\le1/4\) 控制。逐嵌入把每个 \(x_i-y\) 除以 \(1/2-y\)，得到的值位于 \(1\) 与 \(\cot^2(\pi i/p)\) 之间（下标随嵌入置换）。全部嵌入的三角乘积于是给
\[
 \frac{|\mathrm N(E-1)|}{\sqrt{\mathrm N E}}
   <256^g p^{2p-2}<p^{3p}\le p^N .
\]
若子理想相等，则 \(E\) 是全正单位，左端至少 \(p^N\)，矛盾。[两种野处证明与整周期乘积，式 (31)–(34)](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md#disjoint-nonhigh-children)

**原整数的一个后果。** 整数起点的共轭将 \((e,X)\) 送至 \((\sigma e,\sigma X)\)。不同边的子理想逐件不同，同一边中不同标签的理想互素且非单位。所以每个 \(J'_{e,X}\) 的伽罗瓦稳定子都平凡。这给出了上一段对每个素数阶子群的计数下界 \(\sum_{q\mid B}g/f_q\ge g\)。此外每个标签所用各底素的 \(f_q\) 最大公因数为一。如果开根子群有 \(b>1\) 个标签，共有 \(t=g(b-1)/2\) 条不同无序首边。令 \(s\) 为原 \(u\) 中能供给非高标签的实素数目。在这 \(t\) 个后继的 \(gt\) 个非空素支撑中，没有两个相等，因为同一实素带入的全部原重数与所选边无关。最多 \(s\) 个是单点，每条边共能分配至多 \(s\) 次，故
\[
                      s\ge\left\lceil\frac{2gt}{t+1}\right\rceil .
\]
例如若 \(u\) 只有一颗能进入非高标签的有理素，即使它完全分裂也只有 \(g\) 颗上素，任何一条首边都会与该界矛盾。若三块原重数的普通类群判据同时迫使首根存在，便排除了这一支整数点。对一般原整数，\(u\) 可以含更多素，仍需用三组素的共同来源限制它们。[原重数与首根](#second-case-original-multiplicities-and-one-edge) · [首后继单标签的支撑](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md#disjoint-nonhigh-children)

在一般实父态上，上一估计还给任意两件非高子理想的绝对范数之比在 \(p^{-6/p}\) 与 \(p^{6/p}<2\) 之间。它们从同一 \(J_0^2\) 各取所占实素的全部重数，故不同子理想的支撑互不包含。对这族集合使用极大链计数，可按父高理想的实际素数目限制每层能有多少条开根边。整数起点若对某个 \(d>1,\ d\mid g\)，能提供 \(d\nmid f_q\) 实素的有理素恰有一颗，则它必须完全分裂，并恰好向每个标签分配一颗实上素。它在所有标签的绝对范数中贡献相同，可以从范数取值计数中完全删去。[反链及其计数](research/FERMAT_ROOT_DIFFERENCES_AND_SPLIT_SUPPORT.md#antichain-of-child-supports) · [去除被强制分配的原素](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#primitive-degree-occupation)

**在还没有首根时直接检验素支撑。** 固定素数阶 \(\ell\ge5\) 的 \(H\) 对标签的作用。在满足二剩余类分类的完整等重上素轨道中，恒高与恒标签的贡献逐标签被 \(H\) 固定。余下可按位置成比例分配的每条轨道，最多向一个允许的目标 \(H\) 陪集供给非固定贡献。对一组目标陪集 \(T\)，记 \(N(T)\) 为可能供给它的这类轨道，\(b_T\) 为来自尚未分类来源、可能移动其中标签的实素数目。至少 \(\ell(|T|-|N(T)|)\) 个标签不会由比例轨道供给，其中至多一个可整体固定，其余各须由尚未分类的实素移动，故必要条件为
\[
                    \ell(|T|-|N(T)|)\le b_T+1 .
\]
任一 \(T\) 违反此式即可排除该态，适用于整数起点和实后继；无需先把理想类升到射线类。使用此条件时，原中央非高素的匹配标记即使圆分单位读数全零，依然可以把实上素分到全部 \(g\) 个标签，必须计入。[同一子群上的覆盖与原重数下界，式 (34)](research/FERMAT_ORIENTED_NORM_ROWS_AND_COMMON_KERNEL.md#orbit-hall-ideal-obstruction)

**两种情形的界限。** 有序实嵌入符号与由 \(u=(x_i-y)/(x_j-y)\) 反解 \(y\) 的公式在两种情形都成立。对第一情形的原整数点，\(p\ge7\) 时 \(n_i/n_j\) 在野完成已有非零幂类。上面的 \(3p\) 精度、三块普通不分歧配对及新右端 \(J_0^2\) 均用到第二情形。指数 \(157\) 的第一情形用前述 Eichler 判据。[两情形的野局部比较](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md) · [指数 157 的完整下降](#second-case-157-matrix)

<a id="second-case-common-artin-centers"></a>

**同一实态的两个非高因子可以共同迫使原域开根【本稿推导】。** 在 \(K=\mathbf Q(\zeta_p)\) 令 \(\beta_i=(A+B\zeta^i)/(1-\zeta^i)\)，\(n_i=\beta_i\bar\beta_i\)。固定 \(b\ne0\)，取普通不分歧幂类 \(U_i=[\beta_i/\beta_b]\ (i\ne0)\)，再补 \(U_0=-\sum_{i\ne0}U_i,\ V_i=U_i-U_0\)。于是 \(V_0=0,\ \sum_i V_i=0,\ \bar V_i=V_{-i}\)。在根理想 \(I_s\) 的一颗实际标记素上，\(A\equiv-B\zeta^s\)（已约去公共理想）。故每个 \(i\ne0,s\) 的 \(\beta_i\beta_{s-i}\) 同余于同一个非零元素。对 \(I_s\) 的素因子类张成空间中的任意普通 Artin 类 \(a\)，写 \(L(i)=\langle a,V_i\rangle\)，则
\[
                     L(i)+L(s-i)=L(s)\qquad(i\in\mathbf F_p).
\]
右端由全行求和确定，故此式也包含两个不能直接作剩余符号除法的标签。若同一行来自两个不同中心 \(s,t\)，复合反射即得 \(L(i+t-s)-L(i)=L(t)-L(s)\)。所以 \(L(i)=ci\)，从而该类消去全部 \(V_i+V_{-i}\)，也消去全部 \([n_i/n_j]\)。若在单个非零中心还有 \(L(-i)=L(i)\)，两次平移给周期 \(2s\)，则整行已为零。

这一证明可在普通类群中反复取交。先取高因子各素的张成空间，其行全零。每步把已知只给一次函数的空间加到各中心再取两两交；复共轭给出的奇行与偶行亦可参与。若所得类在候选实幂类上共同检测，就有 \(n_i/n_j\in F^{\times p}\)，其中 \(F=K^+\)。它不要求每个中心单独生成普通类群，也不要求饱和射线的输入。[逐步取交的证明，式 (7)–(9)](research/SECOND_CASE_PRODUCT_SYMBOL_RECOVERY.md#two-reflection-centers)

还有一条从同一批原素即可检验的逐层结论。设 \(E,O\) 分别包含所有可达态的实际偶、奇幂类，可直接取全部普通不分歧偶、奇空间。在起点右端的素支撑中，只计其剩余域含 \(\mu_p\) 的实素；对每个非零 \(v\in E\)，令 \(N_0(v)\) 为在 \(v\) 上读零的实素数。对读 \(v\) 非零且在 \(O\) 上也非零的实素，把它们作用于 \(E\oplus O\) 的完整泛函按非零标量及复共轭归类，令 \(N_1(v)\) 为所得类数。若 \(v\) 出现在某一可达态，必有
\[
                            N_0(v)+N_1(v)\ge g.
\]
同一类若供应两个不同实标签，便给同一读数两个不同反射中心，反而必消去 \(v\)。读 \(v\) 非零而消去 \(O\) 的标记只会给偶行，也无法供应任何标签。所有 \(g\) 个非高标签都须有实素，故得上式。若对每个非零 \(v\) 均有严格反向不等式，起点及各后继都有原域实根，支撑严格下降。只沿对合边时可仅排除反变实际类，但归类时仍须看完整的奇、偶输入。[式 (10) 与对合保持](research/SECOND_CASE_PRODUCT_SYMBOL_RECOVERY.md#projective-mark-first-root)

<a id="second-case-weight-test-and-complex-step"></a>

**整数起点的首根障碍可以精确表述。** 令 \(v_k=e_k[n_1]\)，取全部实际非零的非平凡偶权。整数共轭给 \([n_{hi}/n_i]=\sum_k i^k(h^k-1)v_k\)。不同权属于直和，故存在一对不同标签有原实域根，当且仅当
\[
                       \gcd\bigl(g,\{k/2:v_k\ne0\}\bigr)>1
\]
（空集时取 \(g\)）。若用尚未排除的候选权代入，最大公因数为一时不能判定首根；若用**实际**非零权代入得到一，则这个整数态确实没有任何单对实范数根。要继续，须用原方程排除此谱，或采用别的下降。

中央与两侧的同一份剩余数据可以消去某些非最高权。对中央匹配素的实际符号多项式线性组合 \(f\)，若某偶权 \(k\) 有 \([X^k]f\ne0\)，而 \([X^k]\,(f(X-1)-f(X))=0\)，则中央 \(v_k=0\)，且两侧相同权的原根式投影也为零。第一条件保证该权的伪单位空间由非零圆分单位线生成，第二条件给中央实际读数为零；同一标记在两侧的读数由原坐标等式也为零。另一侧的非零平移系数可预先排除中央的高项。若已知各分子根理想的原重数，可以只检查普通类群中长度达到对应重数层的循环因子，再用野素与原坐标素检验剩下的全局实单位线。[三组偶权对角表，式 (9)–(13)](research/SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md#even-diagonal-first-root) · [原重数与全局单位线，式 (44)–(46)](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md#mixed-central-ideal-and-unit-first-root)

若实首根尚未取得，也有一种真正降低野深度的复域步骤。在规范 \(K\) 态中取 \(s\ne0\)，若两组不同、非零下标的同和二项乘积 \(\beta_i\beta_{s-i}\)、\(\beta_j\beta_{s-j}\) 的比值是 \(K\) 中的 \(p\) 次幂，则后继的野参数由 \(N\) 变为 \(N-1\)，右端由 \(I_0\prod_{k\ne0}I_k\) 变为 \(I_0 I_s\)。这是因为两乘积之差等于 \((A+B)(A+\zeta^sB)\) 乘一个在野素赋值为 \(-2\)、在其余素为单位的因子。在实态若一个中心的全部合法乘积属于同一幂类，可专比较 \(\{i,s-i\}\) 与 \(\{-i,s+i\}\)，其中 \(i\ne0,\pm s\)。取实范数，约去相等的 \(n_i=n_{-i}\)，立即得到两个不同实标签的 \(n_{s-i}/n_{s+i}\in F^{\times p}\)，故可留在原实域严格下降。一般两组乘积的碰撞则允许坐标离开实域。举例来说，若整数 \([\beta_1]\) 的非平凡实际权在一个奇数阶 \(m\) 子群上都作用如 \(h\mapsto h\)，该子群上便有 \([\beta_h]=c+h v\)；只要其中有两组同和的无序二元组，就可下降。\(m(m+1)/2>p-1\) 已足以保证这一点。一般复后继仍须重新保证碰撞；若各层都能取非零中心，已排除的 \(N=2\) 给出矛盾。[复态的严格步骤与适用范围](research/FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md#complex-descent-away-from-zero-center)

<a id="second-case-coset-ordinary-descent"></a>

**多个辅助素可共同给出完整的条件下降。** 假设 \(p\ge37\)，奇不分歧根式空间 \(\mathcal R^-=0\)。选取有限个辅助素，其剩余域内 \(2\) 的 \(p\) 次剩余符号非零，并逐个满足专题的射影检验：若 \((r+\xi^i)/(1+r\xi^i)\) 对全部合法标签皆为 \(p\) 次幂，则 \(r=1\) 或 \(-1\)。对各素的共轭按乘法群中奇数阶 \(l\ge5\) 的子群分成陪集。保留在该子群上各可读偶权模 \(l\) 只占至多两个非零剩余类且不占零类的陪集。若对任意两个非零 \(v,w\in\mathcal R^+\)，总有**同一个**保留陪集分别检出二者，则该指数的第二情形成立。一个陪集内可在不同上素检测 \(v,w\)。

证明在每个实态重新作判定。射影检验迫使各处坐标比为 \(\pm1\)。在一个保留陪集上，若对某个范数比读数非零，正号的示性函数乘一个非零字符后至多有两个频率。奇数阶群上非平凡字符的像至少有三个元素，而真取两值的示性函数有非零常数项，故此处的示性函数只能恒为一；其余陪集可直接用来消去当前实范数比。在全正号的陪集，先把共轭因子比开根，进入范数一态。此时该陪集的相反分支利用同一分母行的五个最高系数，强迫全部相位为零，因而对同一对标签 \(i,-i\) 给出零读数。若第一组陪集不足以检测整个偶空间，取一非零向量被第一组全部漏检，则依假设第二组须共同检测整个偶空间，遂能开根返回实态。发出时支撑严格减小，返回时支撑不增；这些检验在每个实后继仍成立。专题另给适用于任意多个下半区权的单素判据。一般指数尚未证明符合全部条件的辅助素存在。[两个剩余类的逐陪集证明、双色检测及返回](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#coset-colors-repeatable-descent) · [下半区判据](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#lower-half-opposite-phase-descent)

<a id="second-case-retained-ordinary-marks"></a>

**从整数起点直接在原实圆分域逐层开根。** 在 \(K=\mathbf Q(\zeta_p)\) 的普通不分歧根式空间中，以 \(\mathcal R^+,\mathcal R^-\) 分别记复共轭的偶部与奇部。固定一些不在 \(2p\) 上的素理想 \(\mathfrak Q\)，其剩余符号为 \(\psi_{\mathfrak Q}\)，\(\xi\) 为 \(\zeta_p\) 的剩余。假设每个符号消去 \(\mathcal R^-\) 并在 \(2\) 上非零，全体符号联合检测 \(\mathcal R^+\)。再要求各处满足下述有限域条件：若射影比 \(r\) 对每个分子分母都非零的 \(i\ne0\) 均有 \((r+\xi^i)/(1+r\xi^i)\) 为 \(p\) 次幂，则 \(r=\pm1\)。当剩余域是 \(\mathbf F_q\)，\(q=ep+1,\ e\le p-3\) 时，此条件自动成立。因为 \(r\ne\pm1\) 给射影直线的双射，在 \(\mu_p\) 上至少有 \(p-2\) 个不同的非零有限像，而幂子群只有 \(e\) 个元素。这里 \(i=0\) 的像已知为 \(1\)，两个射影端点也在检验内。

在任一规范实态的每个标记处，先局部约去两坐标的共同分式理想。由同一对坐标得到的所有商 \(\beta_i/\bar\beta_i\) 都属 \(\mathcal R^-\)，其余式为 \(-(r+\xi^i)/(1+r\xi^i)\)。因而每个标记都只容许 \(r=\pm1\)。在整数起点，正号会给 \((-c/a)^p=2\) 于剩余域，故只能取负号，标记进入高因子 \(J_0\)。在任何仍含此标记的右端 \(X\) 上，规范方程给 \(r^p=-1\)，于是再取负号。各 \(\beta_i\) 在该处约化为同一非零数，实范数比均约化为 \(1\)。联合检测逐层给
\[
                  n_i/n_j\in F^{\times p},\qquad
                  X=J_0\prod_iJ_i\longmapsto X'=J_0^2 .
\]
每颗标记留在 \(X'\)，每个非高 \(J_i\) 非平凡且与 \(J_0\) 互素。有限素支撑因此严格递减，排除第二情形。普通类群中的充分条件是所选标记的正投影逐个为零，负投影共同张满负部，实类群本身可有 \(p\) 挠。若原坐标已另行强迫标记属于 \(X\)，后继只需在 \(r^p=-1\) 内检验，亦无需 \(2\) 的非零符号。[整数入标、后继及普通类群判据，§8](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#integer-high-marks-with-local-odd-splitting)

对于已经由整数算术强迫进入 \(X\) 的标记，这个受限检验等价于它对至少一个实圆分单位读数非零。证明把 \(-\xi^s\) 代入同一分母行，所得各差连接一条遍历 \(\mathbf F_p^\times\) 的路径。若 \(p\equiv1\bmod4\)，又只须取得一对实标签，可只检测对合的反变部分。取 \(j=\tau i\)，每层根的唯一性给 \(\tau(r)=r^{-1}\)，故后继保持同一对称和高素，照样严格下降。[受限检验的等价式及一条实边](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#high-marks-circular-and-involution)

对没有给定整数祖先的实态，也有可检验的强迫条件。若同一素的全部共轭位置已限制到 \(\pm1\)，对所有标签的范数读数作权 \(k\) 投影，再沿共轭取同一投影。若该素消去 \(\mathcal R^+\) 的权 \(k\)，而它对圆分输入的权系数满足 \(m_k(2^k-2)\ne0\)，就得到正号位置个数模 \(p\) 为零。位置总数是 \(p-1\)，故只能全为负号。这给出每个规范实态上直接检测原域根的一种办法。[两次投影的证明](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#missing-even-weight-excludes-all-positive-reductions)

<a id="second-case-617-ordinary-descent"></a>

**指数 \(617\) 的三维例子。** 在 \(q=4937,23447\) 两素，分别有 \(q-1=8p,38p\)。用 \(\xi=2^{(q-1)/p}\) 定标，两处均有 \(\psi(2)=1\)。对全部 \(307\) 个非平凡偶权求实圆分单位的剩余符号，前者仅在权 \(110\) 漏检，后者仅在权 \(424\) 漏检。两个零集不交，故圆分单位张满实单位模 \(617\) 的空间，单位指数公式给 \(617\nmid h(F)\)。普通奇根式空间为零，普通偶根式均有实单位代表，两素的共轭联合检测全体。上段遂在原实域给出整条严格下降。进一步，普通偶空间恰有 \(20,174,338\) 三个权，而 \(4937\) 对三权的未归一化符号和依次为 \(123,141,69\bmod617\)。还可将整份证书化到单颗辅助素。因 \(B_{110}\equiv231,\ 3^{110}\equiv381\bmod617\)，野素单位对数检出权 \(110\)，也排除该权中的非零普通根式。它既补足 \(4937\) 的实单位指数证明，又说明该素的共轭逐层检测全部偶根式；权二的平均投影还给任意规范实态的全部标签开根。第一情形独立由 \(2^{616}\equiv1+417\cdot617\pmod{617^2}\) 和 Wieferich 必要条件排除。这个固定指数原已处于项目的有界覆盖，本证说明高、低两段中存在三个候选权时，仍能从共同坐标取得原域严格下降。[有限和、单位指数及逐层证明](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#three-weights-617-coset-certificate) · [Gras，定理 3.20(ii)](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=30)

**第一情形。** 双中心的普通不分歧配对、上述实态发出与严格返回均用到第二情形的野深度。两种情形都可利用坐标素对实际单位作局部检测。第一情形若取未经 \(1-\zeta^i\) 归一化的实范数 \(N_i=(a+b)^2-ab(2-\zeta^i-\zeta^{-i})\)，则不同实标签给 \(v_\lambda(N_i/N_j-1)=2\)，所以局部开不了 \(p\) 次根。该二阶项强制真正的权二单位线在每颗坐标素处可开根；对 \(p\ge17\)，共同坐标在两条边的四次展开对权四也有同一结论。要由此排除假想整数点，仍须在真实坐标素中取得相应的非零单位读数。[两种情形的单位检测与野处比较](research/SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md#mixed-central-ideal-and-unit-first-root)

<a id="two-cases-different-odd-local-tests"></a>

**同一对坐标的有限域检验也给第一情形的一条反证。** 设 \(q=ep+1\) 是素数，\(1\le e\le p-1\)。若 \(q\) 上一个标记消去全部非权一的奇伪单位，则两条共享坐标的原边已足以排除第一情形。对边 \((u,v)\)，共轭商在权一的分量为 \(\zeta^{2iv/(u+v)}\)。记 \(U,V\) 为 \(u,v\) 模 \(q\) 的剩余，\(m=e(v-u)/(u+v)\) 在模 \(p\) 下计算。保留此相位就得到 \((U+VT)^e=T^m(V+UT)^e\)。两条边的射影端点首先排除 \(q\mid abc\)，因而该式在全部 \(T\in\mu_p\) 上成立。若 \(e<p-1\)，两多项式幂的系数支撑均为 \(\{0,\ldots,e\}\)，其在 \(\mathbf F_p\) 上的平移稳定子只有零，故 \(m=0\)。端点 \(e=p-1\) 用相邻系数的三次比较得同一结论。对 \((a,b),(a,c)\) 就得到 \(a\equiv b\equiv c\bmod p\)，与 \(a+b+c\equiv0,\ p\nmid3a\) 矛盾，适用于 \(p\ge5\)。同一检验在 \(p\ge29,\ p\nmid e,\ 432e<p^2\) 时还可用两标签之商消去相位。此处标记须消去的奇伪单位可在野素分歧；第二情形的高素保留只要求消去普通奇根式。对于 \(617\) 的第一情形，正文的 Wieferich 计算已足够。[两边与单位根相位，§9](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#first-case-two-side-phase-support) · [两标签之商，§9.1](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#first-case-phase-shift-bound)

<a id="second-case-consecutive-norm-readers"></a>

**由同一对坐标的实范数识别高素【本稿推导】。** 设 \(q=ep+1\) 为素数，在一处 \(\mathfrak Q\mid q\) 取 \(p\) 次剩余符号 \(\psi\)。在一个规范第二情形实态，把已经证明属于高因子 \(J_0\) 的标记的读数张成空间记为 \(W\subset (R^+)^\vee\)，起初可取零。这里 \(R^+\) 是普通不分歧根式的偶部，包含本态每个 \([n_i/n_j]\)。取互异下标 \(b\in I\subset\{1,\ldots,p-1\}\) 及均非零的系数 \(c_b\in\mathbf F_p\)，设 \(\sum_{b\in I}c_b\,\psi\circ\sigma_b\in W\)。写 \(s=|I|,\ S=\sum_{b\in I}b,\ U=\#\bigcup_{b\in I}\mu_b\)。若
\[
             p(p-1-2s)>q+1+(p-1)(2S+U-2)\sqrt q ,
\]
则每个实际参与的 \(\sigma_b^{-1}\mathfrak Q\) 都属于 \(J_0\)。旧标记可以只是某个轨道的一部分，新关系的系数只需要模 \(p\) 的值。

**证明。** 在固定的 \(\mathfrak Q\) 处，将各共轭坐标约去局部公共因子，得 \(r_b=\operatorname{red}(\sigma_b(A/B))\in\mathbf P^1(\mathbf F_q)\)。同一对坐标在不同分母处给出同一个函数
\[
              G_r(Z)=\frac{(r+Z)(1+rZ)}{(1-Z)^2},\qquad
              G_0(Z)=G_\infty(Z)=\frac{Z}{(1-Z)^2}.
\]
高标记处所有 \(n_i\) 的归一化剩余相等且非零，故 \(W\) 消去本态全部 \([n_i/n_j]\)。取积 \(P(T)=\prod_bG_{r_b}(T^b)^{c_b}\) 并除以它在任一合法基准点的值，得到至少 \(p-1-2s\) 个非零 \(p\) 次幂值。几何零极点数至多 \(2S+U\)。若此积有某个赋值非零模 \(p\)，曲线 \(Y^p=P(T)/P(T_0)\) 几何整，驯分歧的亏格公式及 Hasse–Weil 界与上式矛盾。

这里还须从**一个乘积**判定每个 \(r_b\)，因为后继的不同共轭坐标比可以各不相同。所有非零有限零极点都在剩余域代数闭包的某个有限循环群内。把该群同构地送入 \(\overline{\mathbf Q}_p\) 的单位根群，所有 \(z^b=1,-r_b,(-r_b)^{-1}\) 的交点及重数均保留（端点单独用上式）。若这些重数都被 \(p\) 整除，抬升乘积剥去常数与单项式后所得 \(H\) 满足 \(TH'/H\in p\mathcal O[[T]]\)。若某个 \(r_b\ne-1\)，取其最小下标 \(d\)。对于有限非零 \(r_d\)，把 \(-r_d\) 的提升记作 \(\eta\)。\(T^d\) 的系数为 \(dc_d(2-\eta-\eta^{-1})\)，其 \(p\) 进赋值至多 \(2/(p-1)<1\)，因为非平凡单位根满足 \(v_p(1-\eta)\le1/(p-1)\)。端点对应的系数为 \(2dc_d\)，赋值为零。两者均矛盾，于是每个 \(r_b=-1\)，即所指各素均高。先前的全共轭乘积证明已给实态的点数判据；这一逐项证明还适用于只知道若干单独标记的情形。[除子独立性与点数界](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#cross-characteristic-divisors-of-the-norm-functions) · [此前的全共轭证明](research/FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#3-共轭除子消除系数和条件)

**怎样取得首根并重复下降。** 若点数不等式对整组下标成立，把 \(L_b=\psi\circ\sigma_b\) 看作 \((R^+)^\vee/W\) 中的列。删去哪一列后秩不变，便有一条关系在该处系数非零，从而证明该标记为高。把这些标记加入 \(W\)，再处理下一组。若旧标记构成完整轨道，可将关系整体平移；新素的全部列模 \(W\) 的秩为 \(\rho\) 时，只须检验连续下标 \(1,\ldots,\rho+1<p\) 的点数界，即可取得新素的整个轨道。从空集开始，这套判据对每一实态有效；若从实际整数解特有的种子开始，须另证种子在每个所选后继重新为高。最终读数若在包含某条边 \([n_i/n_j]\) 的已知子空间上共同单射，就有 \(n_i/n_j\in F^{\times p}\)。在 \(R^+\) 上共同单射则得到全部边。每层取一条根，\(X'=J_0^2\) 的不同素因子数严格减少。一般非正则素数仍须证明这些标记能检测一条实际边。[任意部分轨道的相对关系与删列判据](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#individual-high-primes-from-relative-relations)

**两个中心也可用不同尺度比较。** 若两颗非高素对实际奇、偶类的读数分别相差 \(u,v\) 倍，设中心为 \(s,t\)，在加法下标上把普通行分解为奇多项式 \(O\) 和偶多项式 \(P\)。平移到 \(s/2\) 后整行只有奇次项和常数。若 \(d=\deg O\ge5\)，比较两行的 \(d-1,d-3\) 次项得 \(ut=vs\) 和 \(ut^3=vs^3\)，因此只能 \(t=\pm s,\ v=\pm u\)。一颗素若检测到次数至少六的圆分单位系数，在非高位置便一定有 \(d\ge5\)。所以当两标记已在 \(X\)、两处圆分单位读数均非常数、其中一个次数至少六且 \(v/u\ne\pm1\) 时，两者逐层都只能为高。这里两种普通读数本身均可非零。跨素的奇部线性关系、以及仅看一个四阶奇特征空间时的对合下降，另给两种取得首根或保留标记的方法。[两个中心与两种缩放](research/SECOND_CASE_PRODUCT_SYMBOL_RECOVERY.md#separate-even-odd-scalings) · [跨素关系](research/SECOND_CASE_PRODUCT_SYMBOL_RECOVERY.md#cross-prime-odd-relations-and-permanent-high-marks) · [对合边的局部判据](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#quarter-turn-odd-readers-and-real-descent)

**两种情形的界限。** 对原整数的真正非高素，上述两中心比较还给两种情形共有的分裂限制：若存在 \(h\ne\pm1\) 使该素的实际奇、偶行在 \(i\mapsto hi\) 下分别按一个标量变化，则全部归一化因子比及全部实圆分单位均在该处可开根。在第一情形要使用伪单位的局部读数；权二项用另一条含 \(c\) 的原边消去，权一项用 \(a+c,b+c\) 都是整数 \(p\) 次幂消去。一般第一情形的实范数比在野处仍有障碍。对奇伪单位的若干实际可读权，可以用同一标记的短整数关系和两条共享坐标的边另作反证。[共同的原素限制](research/SECOND_CASE_PRODUCT_SYMBOL_RECOVERY.md#separate-even-odd-scalings) · [第一情形的相位与两条边](research/FERMAT_OPPOSITE_TWO_WEIGHTS_AND_COMMON_SPLITTING.md#coprime-labels-both-cases)

<a id="second-case-one-power-class-several-labels"></a>

**只要求同一条边在原域开根【本稿推导】。** 为在真正非共线的态中使用一颗检测素，令 \(V_i=[n_i/n_1]\)。假设这些点可被 \(h\) 条仿射直线覆盖，允许方向各异，且一颗完全分裂的素 \(q=ep+1\) 上的同一符号 \(\psi\) 在每个方向都非零。置 \(m=h+1\le\min((p-1)/2,e/2),\ D_0=(2e)^m\)。若
\[
                q+1>[2+(2m-1)D_0]\sqrt q+(m+2)D_0 ,
\]
则有 \(i\ne\pm j\) 使 \(n_i/n_j\in F^{\times p}\)。不需要这颗素在右端支撑中，也不要求圆分杯积检测各直线。

证明在同一剩余域里同时找 \(m\) 个分母。置 \(x(T)=-T/(1-T)^2\)，非高时 \(y=AB/(A+B)^2\)。取 \(m\) 个不同的平方元 \(\lambda_j\in(k^{\times p})^2\)，在一条曲线上同时写 \(x(U_j^e)=y+\lambda_jv\)。公共极点 \(U_j=1\) 的二次首项比有平方根，逐次提升给一个定义在 \(k=\mathbf F_q\) 上的几何整分支。投影到 \(v\) 的次数至多 \(D_0\)，分歧值至多 \(2m+1\) 个。上式保证有理点避开零范数、无穷远和坐标端点。对应 \(m\) 个实标签的归一化范数为互异的 \(\lambda_jv\)，符号却全部相同；高处原已同号。至少两个标签在同一条覆盖直线上，\(\psi\) 在该直线单射，故这**同一对**标签的全局幂类相等。每个可达态有这样一条边，就能用 \(X'=J_0^2\) 严格下降。若仅知一条线包含 \(g-t\) 个标签，双坐标曲线扣去最多 \(8e^2t\) 个点也足够；对已属于本态支撑的 \(q=2p+1\)，可用更小的扣除界。[多标签曲线及稠密直线](research/FERMAT_SINGLE_PLACE_COLLISIONS_AND_DESCENT.md#many-labels-in-one-local-power-class) · [支撑中的 \(2p+1\) 素](research/FERMAT_SINGLE_PLACE_COLLISIONS_AND_DESCENT.md#safe-prime-collisions-on-actual-support)

整数起点还有直接矛盾。由 \(V_{ij}=V_i+\sigma_iV_j\) 得 \(V_i=C-\sigma_iC\)，其中 \(C\) 是所有 \(V_j\) 的平均值。若 \(C\) 在一条可测稳定直线的商中轨道长至多 \(h\)，上面的覆盖便成立。一对不同标签同点迫使 \(C\) 有非平凡稳定子；当 \(C\) 的非零偶权 \(k\) 满足 \(\gcd((p-1)/2,\{k/2\})=1\) 时，这已排除该实际谱的整数反例。一般指数尚须从原整数的类群权和实际素支撑保证覆盖与检测同处成立，或找到另一条逐层开根的理由。第一情形也有同样的局部范数公式，但其野处阻碍使此处的普通偶根式及严格后继论证不适用。[整数轨道的既有判据](#second-case-weight-test-and-complex-step)

对同一个整数谱，还能放宽对辅助素读数的要求。设商轨道长为 \(h<m\)，且 \(g-1>eh,\ g=(p-1)/2\)。若可疑谱稳定子平凡，局部符号检测所选直线时，多标签碰撞立即矛盾；若局部符号消去这条线，则至多出现 \(h\) 种读数。然而在非高处，\(g\) 个归一化范数的剩余两两不同，至多一个为零，每个非零幂剩余类只有 \(e\) 个元素。故该素必高，并在全部实际方向上读零。只须在其中任一方向证明它读数非零，就能排除这个整数谱。[第二情形整数态的证明](research/FERMAT_SINGLE_PLACE_COLLISIONS_AND_DESCENT.md#forcing-an-integer-prime-without-selecting-its-character)

<a id="second-case-descent-with-few-moving-characters"></a>

**能在每个非共线实态重复的判据【本稿推导】。** 取 \(H=\mathbf F_p^\times/\{\pm1\}\)，令 \(E\subset R^+\) 为包含所考察各态全部 \([n_i/n_j]\) 的伽罗瓦稳定空间。对 \(q=ep+1\) 上一个标记，取子群 \(D\le H\)，指数为 \(h\)。在该标记能读到的偶字符中，设仅有至多 \(w\) 个在 \(D\) 上非平凡。置 \(s=\lfloor w\log_2p\rfloor+1,\ N=h+s,\ B=2sN,\ M=p-1-4s\)。若 \(N\le(p-1)/2,\ M>0\)，且
\[
                  324(q-1)B^2<M^3,\qquad 24(q-1)B<qM ,
\]
则 \(q\) 的全部标记都属于每个所考察实态的高因子 \(J_0\)。若这些素的符号在 \(E\) 上共同单射，任取一个实标签对即能在原实圆分域开根，并沿 \(X'=J_0^2\) 一直严格下降。该判据容许不同标记检测不同方向。

为证高性，将 \(1,\ldots,N\) 按 \(H/D\) 中的像分组，每组连成一棵树，至少得到 \(s\) 条边。每条边给出两个共轭算子之差 \(\sigma_a-\sigma_b\)，对 \(D\) 上平凡的全部字符消失。只须在剩余 \(w\) 个读数上比较边的子集和，便得到消去全部读数的一条关系；森林的一个叶顶点保证该关系的系数并非全零。其支撑和带系数的下标和均至多 \(B\)。把这条关系用于每个实际 \([n_i/n_j]\)，共同坐标所给的范数函数与 \(T^p\) 在至少 \(M\) 个点同时取值一。若某个参与标记非高，比较最小下标的首项后可应用 Corvaja–Zannier 的共同零点界，与所列不等式矛盾。该论证逐项使用后继各自的共轭坐标，因此整数起点的轨道对称在此可以去掉。[关系的构造、点数估计及逐层证明](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#coset-differences-for-every-real-successor) · [共同零点定理](https://ems.press/content/serial-article-files/31918#page=3)

联合检测可用普通类群奇部的生成证书无条件验证。另有一项明确带假设的推论：若在一族充分大的 \(p\) 上，全部普通偶根式权除至多 \(w\) 个外都在同一个指数 \(h\) 的子群上平凡，且 \(s(h+s)=o(\sqrt p/\log p)\)，则上述窗口覆盖 \(q\le13p^2(\log p)^2\)。在底域与相关不分歧循环扩张的 Dedekind ζ 函数满足 GRH 时，这些素联合检测所有非零实幂类，故这族指数的第二情形闭合。一般指数上的无条件检测仍待证明。[小检测素引理](research/SECOND_CASE_SMALL_PRIME_DETECTION.md)

<a id="second-case-one-detection-on-the-actual-space"></a>

**排除一个具体非共线态只须检测一个实际方向【本稿推导】。** 令 \(E\) 为本态所有 \([n_i/n_j]\) 的实际张成空间，\(\dim E=d\)，不假设它在伽罗瓦作用下稳定。假设一颗 \(q=ep+1\) 上的标记检测到 \(v\in E\)，且 \(v\) 至多涉及 \(t\) 个偶字符。置 \(s=\lfloor d\log_2p\rfloor+1,\ N=t(s-1)+1,\ B=sN,\ M=p-1-2s\)。若 \(N\le g,\ M>0,\ 324(q-1)B^2<M^3,\ 24(q-1)B<qM\)，则**这样的实态不能存在**。这颗素可以专为本态选择，其余实际方向的谱没有限制。

事实上，\(b\mapsto\psi(\sigma_bv)\) 是 \(H\) 上一个非零函数，至多含 \(t\) 个字符。它的全体平移至多张成 \(t\) 维，任取一组平移基，它们的非零位置合起来必须覆盖整个 \(H\)。故至少 \(g/t\) 个标记读 \(v\) 非零，而这些标记全都非高。某一乘法平移使前 \(N\) 个下标中至少 \(s\) 个处于这些位置。在本态的 \(E^\vee\) 中对这 \(s\) 个泛函做子集和，两组同值给一条系数为 \(0,\pm1\) 的非零关系。就在这一处使用共同分母的函数估计，关系内的标记必须全部为高，直接矛盾。无须把这条关系平移到 \(E\) 的共轭。若每个可达无根态都能这样排除，剩下的每层均有一条原域根，支撑严格下降。还可联合多个方向计数：若全体读数在 \(E\) 上秩为 \(r\)，合计读到 \(t_E\) 个权，就有至少 \(gr/t_E\) 个非高标记。哪怕不能指定一个纯权向量，也能据此检验。[单态排除定理、支撑下界及检测范围](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#one-detected-vector-excludes-a-real-state)

一个可直接从类群空间验证的输入是余维。若 \(E\) 在其伽罗瓦张成 \(C=\bigoplus_k\pi_kE\) 中余维为 \(c\)，则 \(E\) 至少含一个支撑在 \(c+1\) 个权以内的非零向量；若某个 \(\dim\pi_kE>c\)，则 \(E\) 本身含一个纯权向量。一般指数的剩余问题由此可具体表述为：对没有原域根的实际态，如何保证上述大小界内有一颗素检测这样的向量，或从共同坐标直接限制实际维数、权支撑与类群读数。

**只检验要开的那一族边。** 在完全一般的实态，取 \(E_{2,1}=\langle[n_{2i}/n_i]:i\in H\rangle\)，上段的整个 \(E\) 可换成 \(E_{2,1}\)。此时 \(d\) 只计这族边的实际维数，点数预算改为 \(B=3sN,\ M=p-1-4s\)。用在同一关系上的有理函数为
\[
 T^p,\qquad
 \prod_j\left(\frac{G_{r_j}(T^{2j})}{G_{r_j}(T^j)}\right)^{e c_j}.
\]
每个共轭处两项仍来自同一对坐标。关系若由非高位置组成，最小有效下标只在该处分母贡献首个修正项，故两函数乘法独立，给出相同的点数矛盾。若 \(E_{2,1}=0\)，任一 \(n_{2i}/n_i\) 可开根；若它非零，只须针对这个空间寻找检测素。没有假定 \(n_{2i}\) 等于 \(n_i\) 在实域中的某个共轭。

这里已有一个从坐标直接取得的候选。对 \(v_k=g^{-1}\sum_i i^{-k}V_i\) 作标签傅里叶反演，\(E_{2,1}\) 恰由 \(2^k\ne1\bmod p\) 的这些 \(v_k\) 张成。若 \(y=AB/(A+B)^2\) 生成的有理子域次数为 \(t_0\)，每个非零 \(v_k\) 至多有 \(t_0\) 个真正伽罗瓦权。因为固定 \(y\) 的子群在 \(v_k\) 上确实按一个字符作用，该字符至多有 \(t_0\) 个延拓。整数起点于是自动有可测试的纯权向量，后继则须使用本层的 \(t_0\) 或实际的更小支撑。[指定边族的严格证明与坐标次数界](research/FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#one-edge-family-on-arbitrary-real-successors)

**第一情形及第二情形另两条原边的订正。** 对 \(p\ge11,\ p\nmid A+B\)，商去任一稳定直线后，野完成里的实际轨道仍有全长 \((p-1)/2\)。对假想第一情形原点，三条原边各自的实际点更满足：任一直线至多含两个实标签，两标签的野幂类和唯一确定其无序对。证明在野完成展开归一化范数的有限对数，首两个非零坐标在至少两条边上给出 \((i^2,i^4)\) 的抛物线，第三条边的低权例外由更高项和模 \(p^2\) 原方程处理。第二情形的两条非平衡原边在这两个低权上都直接给出抛物线。因此此前设想的第一情形“小商轨道”没有实际输入，多标签点数窗口需要的少数直线也不能覆盖任一原边。第一情形仍可在**单个标记**上限制可读谱：若 \(p\nmid e\)，权一相位排除 \(q\) 整除任一坐标；因而上述森林关系若能在该处的真实偶伪单位读数上成立，就会直接矛盾。使用普通类群谱来代替这些含野分量的幂类没有依据。[野处满轨道](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#wild-orbit-after-deleting-one-character) · [三条边的二项乘积唯一性](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md#all-three-wild-norm-orbits-are-sidon)

<a id="second-case-fixed-real-class-test"></a>

**不限制实际维数或支撑来源的固定域判据【本稿推导】。** 令 \(R\ne0\) 为实不分歧根式空间，\(\Theta=\langle\theta_{2h}:2\le h<g\rangle\) 为有效的圆分单位幂类空间。预选 \(R\) 的一个超平面 \(L\)，在所选实嵌入内取 \(T=F(\sqrt[p]{\Theta+L})\)，即添入这些幂类代表的实根。记 \(b(D)\) 为 \(D\) 的普通类群除去野素上方素理想生成的子群后的 \(p\)-秩，\(i(p)\) 为不规则指标数。若
\[
                          b(T)-b(F)<g-2-i(p),
\]
则每个第二情形整数初态及每个真实后继的**全部**实范数比都在 \(F\) 开根。为证此点，用共同坐标把每边写成 \(U_{XY}=v_X-v_Y,\ W_{XY}=[n_a/n_b-1]=D_{XY}-q_0-v_Y\)，其中 \(D_{XY}\in\Theta\)。初态 \(q_0=0\)，上一步全部比值已开根时下一步仍有 \(q_0\in\Theta\)。若本层实际空间非零，按一个线性泛函的取值分块，给每条跨块边选择整数 \(j_e\)，使 \(W_e+j_e U_e\in\Theta+L\)。跨块边的野素投影张满至少 \(g-2-i(p)\) 维的空间，对应交换子给同一 \(T\) 中独立于底域的普通不分歧字符，违反上界。对一般 \(p\) 这个类群上界仍待证明。若全部实际空间逐层落在同一条线，三对指定标签允许只用三个固定圆分单位生成的实根域，所需的类群秩增量上界为一。[固定域、独立性与三单位情形，§§4–4.2](research/SECOND_CASE_SIMULTANEOUS_UNRAMIFIED_CHARACTERS_FROM_ONE_REAL_STATE.md)

**两种情形的范围。** 共同坐标的范数差恒等式与取共轭后的剩余符号计算在两种情形都可写。上述从射线像相等推出原域根、根相位择边以及固定域的不分歧字符，均使用第二情形的野素局部根和后继 \(J_0^2\)。第一情形不同标签的比在野完成已有开根障碍。指数 \(157\) 的第一情形依赖 Eichler 定理，一般第一情形的缺口独立保留。[两种情形的野处比较](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md) · [指数 157 的两种情形](#second-case-157-matrix)

<a id="second-case-two-lines-ray-descent"></a>

**两条可检测直线上的非共线态一定有严格后继【本稿推导】。** 设 \(p\ge37,\ g=(p-1)/2\)，在任一规范第二情形实态中写 \(V_i=[n_i/n_1]\)。若全部 \(g\) 个标签点能由两条仿射直线覆盖，且各线的方向 \(U\) 都能由一对第一层圆分 \(p\)-单位的杯积检出，则存在不同标签 \(i,j\)，使 \(n_i/n_j\in F^{\times p}\)。两条直线可以方向不同，也无需实域对合或预先知道某个比值开根。若已核实 \(p\nmid h(F)\)，已有的逐权生成定理保证每条非零方向都可检出。[检测的类群条件](research/FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

当各直线的方向都属于单一特征权且可被圆分杯积检出时，可以放宽到三条直线，方向也可不同。若一条线上的 \(t\) 个标签给出两两不同的实际点，则 \(7t\le 2g+7\)。证明对同一纯权选择最高和最低的两个配对输入：最高输入改写为负幂，两变量同时清分母，最低输入给原多项式的次数界；两者间的距离由高总次 Manin 多项式在 \(1\) 的零点重数控制。当 \(g>21\)，三条线能容纳的点数之和小于 \(g\)。当 \(g\le21\)，\(p\le43\) 中实不分歧根式至多一维，且非零时可检测，二维定理已给出全部比值开根。因此该三线判据覆盖所有 \(p\ge7\)。在饱和射线层，若给定子群的根式原像是可检测纯权直线，子群外的带重数例外标记来自 \(c\) 颗不同实素理想，且 \(g-c>\lfloor(2g+7)/7\rfloor\)，每层都能找到一对标签严格下降：至少 \(g-c\) 个标签在同一条平移线上，幸存标记的统一倍乘保持子群归属。[纯权直线界](research/SECOND_CASE_PURE_DIRECTION_THREE_LINE_BOUND.md) · [例外标记在各层的保持，§6](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

证明取圆分幂等元 \(\theta_{2m}=e_{2m}[1-\zeta_p]\)，以及在普通实根式 \(U\) 的 Artin 字符上读取的杯积 \(H\)。对每条线置
\[
 r_U=\operatorname{rank}\big(H(\theta_{2m},\theta_{2n},U)\big)_{2\le m,n\le g-1}.
\]
最高非零总和 \(m+n\) 对应的纯权投影有两对不同的非零无序输入。它们占据四个不同下标，将相应列反序得到对角非零的三角子矩阵，故 \(r_U\ge4\)。因此可选一个圆分测试消去最后 \(r_U-1\) 列且仍有非零读数。现在在线内取参考分母。若没有两个标签相碰，任一线内差 \(V_i-V_j\) 是 \(U\) 的非零倍数。交替性给 \(H(z,U,U)=0\)，使同一坐标对的所有不同分母共用一个常数。双变量边方程遂给这条线上的标签数上界
\[
                  \left\lceil\frac{g-r_U}{2}\right\rceil+1 .
\]
它在 \(g\) 偶数时至多 \(g/2-1\)，在 \(g\) 奇数时至多 \((g-1)/2\)。分别对两条线计数，均不足以覆盖 \(g\) 个不同标签。所以至少一条线内有相同幂类，取实根即得支撑严格缩小的后继。[双分母多项式、配对秩及所有端点，§§6–6.1](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

**能从任意一层启动的迭代版本。** 在射线深度 \((2M-1)p\ge(s_0+1)g+1\) 已达到的实态中，取单位对数格饱和指数 \(s_0\) 所对应的有限射线 \(p\) 群 \(G\)。每个在当前态或后继中可能进入非高标签的实素理想 \(P\) 赋予射线类 \(y_P=v_P(\mathfrak X)\pi[P]\)。若有子群 \(\Gamma\le G\)，使 \(\Gamma\cap G[p]\) 在根式到射线群的映射下的原像恰为一条可检测直线，而落在 \(\Gamma\) 外的标记至多 \(\lfloor g/2\rfloor\) 个，则此态不可能存在。确实，每个例外标记至多影响一个非高标签，余下至少 \(\lceil g/2\rceil\) 个标签落在同一条可检测仿射直线上，超过上界。取已迫出的根后，标记支撑缩小，各保留标记的重数统一乘二，\(\Gamma\) 与例外数上界均可沿用，于是不断严格下降。若原像是有非零圆分面积读数的二维平面，至多 \(\lfloor(g-3)/2\rfloor\) 个例外标记也足够。当已另获首根时，还可按其真实相位把标记分两批，分别用不同子群检验首后继与此后一切后继。一般非正则指数尚须证明某个可达态满足这种射线分布，或从其余非共线分布迫出根。[射线标记的两批支撑和逐层证明，§§5–6](research/SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md) · [射线深度及充要开根条件](research/SECOND_CASE_SUCCESSOR_RAY_CLASSES_AND_MULTIPLICITIES.md)

<a id="second-case-actual-partner-descent"></a>

**哪些非共线态已有可重复的下降。** 设 \(p=2g+1\equiv1\bmod4\)，取参数 \(AB/(A+B)^2\) 受实域对合固定的规范态。在包含范数比幂类的稳定空间中有 \(w\) 个不同权，且每个实际非零纯权投影均可由第一层圆分单位杯积检出。沿用上文的 \(O,P,H\)，令 \(B\) 为有同一实际奇向量 \(\beta\) 同时使 \(H(\beta,O,O)\) 和 \(H(\beta,P,P)\) 非零的半权集，\(b=|B|\)。令 \(P_*\) 为有实际偶向量 \(v\) 使 \(H(v,O,P)\ne0\) 的偶半权集。这两个集合只计真正参与方程的投影。置 \(D(w)=2w(5w-1)(7w+8)/3\)。在 \(g\ge3D(w)\) 时，下列任一条件足以使本态的全部 \(n_i/n_j\) 在 \(F\) 开 \(p\) 次根。

- \(P_*\) 中每个模 \(g\) 的和至多有一种无序二项表示（允许两项相等），且 \(b^4\le w^3/8\)。
- \(w\ge40\)，而 \(B\) 或 \(P_*\) 可由两个循环区间覆盖，两区间直径之和至多 \(w^2/2\)。两区间的位置任意。

其关键是换分母后仍使用同一对坐标。若某个高圆分输入确实读出非零投影，交换输入槽可知其补指标必在 \((B+P_*)\cup((B+B)\cap(P_*+P_*))\) 中，同时同一目标的成对补指标有固定的和。第一条限制一对补指标能有多少表示，第二条限制其指数支撑能占据哪些区间。相应的列分离与多项式零阶界消去全部非常数频率。若对合后继都受同一个检测空间和相应的集合上界约束，每层选对合边 \(r^p=n_i/n_j\)，都有 \(\sigma r=r^{-1}\)，故对称性保持，\(\#\operatorname{Supp}(J_0\prod J_i)\) 严格减小。只有起点满足这些条件时，所得结论止于那一层。一般指数尚须从原方程推出能传给后继的谱限制。[换槽、两种求和界及逐层下降，§§2.3–2.4](research/SECOND_CASE_THE_SAME_ODD_VECTOR_IN_TWO_CUP_PRODUCTS.md)

<a id="second-case-first-edges-splitting"></a>

**同一对整数坐标的不同分母迫使哪些素数进入高因子。** 写 \(A^p+B^p+C^p=0,\ p\mid C,\ |A+B|=p^{p v_p(C)-1}u^p\)。在 \(\mathbf F_p^\times\) 中取奇阶 \(d\ge5\) 的元素 \(t\)，并设整数起点的一条边 \(n_1/n_t\) 已在 \(F\) 开根。由于起始坐标有理，对 \(a\in\langle t\rangle\) 的根 \(r_a^p=n_1/n_a\) 有 \(r_{ab}=r_a\sigma_a r_b\)。每颗 \(q\mid u\) 若模 \(p\) 的阶为奇数且被 \(d\) 整除，则在其每个复素分支上同时有
\[
                         r_a\equiv\zeta^{c(1-a)} .
\]
这里 \(c\) 对该分支的全部 \(a\) 相同。因此把第 \(a\) 个后继的标签写成 \((1-a)k\) 后，这些素对每个后继贡献完全相同的指数，可在首后继范数之比中逐颗约去。剩下的是 \(q\mid u\) 中模 \(p\) 为奇数阶且其阶**不被 \(d\) 整除**的素数。

对 \(p\ge29,\ M=\lfloor(p-5)/6\rfloor\)，令 \(J_M\) 为 \(6m,6m+2\)（\(1\le m\le M\)）中的不规则指标集。只计还满足
\[
 v_p(q^{p-1}-1)+v_p(v_q(u))\le(2M+1)(2p v_p(C)-3)+11M+7
\]
的素数，上述剩余集合仍有至少 \(M-|J_M|\) 个元素。证明把同一颗素在所有分母的分配写成一行，用野素处的有限精度恢复多组精确迹。若 \(g=(p-1)/2\) 本身是素数，则任意一条不同标签的首根都生成整个标签群的根，因而 \(u\) 中至少有 \(\max(M,2M-5)-|J_M|\) 颗满足上述界且 \(q\equiv1\bmod p\) 的不同素。独立的首根判据与这条计数不相容时，即排除相应整数点。这里用到的整组共轭在普通后继一般已经消失；实际上只有实域对合交换两标签时，首后继参数才有非平凡稳定子。[逐素抵消及所有分母的秩证明，§§4–5](research/SECOND_CASE_COMPARING_REAL_SUCCESSORS_BY_FROBENIUS.md) · [后继参数的稳定子，§2](research/SECOND_CASE_ARCHIMEDEAN_SIGNATURES_OF_EVERY_REAL_DESCENT_SUCCESSOR.md)

**原中央奇根何时能返回实态。** 设 \(p\ge7\)，\(K=\mathbf Q(\zeta_p)\)，\(U_i=\beta_i/\bar\beta_i,\ \beta_i=(A+\zeta^i B)/(1-\zeta^i)\)。在 \(q\mid C,\ q\nmid p(A+B)\) 上置 \(t_0=1+\min_q v_p(v_q(C))\)，定义唯一的分式理想 \(\mathfrak a_i\) 使 \((U_i)=\mathfrak a_i^{p^{t_0}}\)。若其完整理想类的阶为 \(p^\ell\)，则 \(U_i\) 在原 \(K\) 中可开的最大 \(p\) 幂次数恰为 \(p^{E}\)，\(E=t_0-\ell\)。充分性来自复共轭消去实单位，以及野处排除剩余的非平凡 \(p\) 次单位根。若 \(E\ge1\)，首个范数一后继只有 \(s_q=v_p(q^{p-1}-1)\ge E\) 的 \(q\mid u\) 能进入非高理想。所有 \(s_q<E\) 的 \(q\mid u\) 又使返程候选比在当地约化为 \(1\)。若这些分裂条件同高 \(s_q\) 素所生成的完整根理想类合在一起，只容许零实幂类，则该后继的每个不同标签比都能在原实域开根，得到严格缩小支撑的一次两步返回。一般返回后的深度和标记仍需重新建立。[准确开根高度、相反符号与返回空间，§8](research/SECOND_CASE_ODD_PHASE_AND_RATIONAL_PRIME_FACTORS.md)

**两种情形的适用范围。** 换分母的范数恒等式和由共轭比较单位的代数步骤对两种情形都成立。本节的开根和返回结论使用第二情形在野素可开根的普通不分歧幂类，以及 \(v_p(A+B)=p v_p(C)-1\)。第一情形不同实标签在野完成已遇开根障碍，其有向根理想仍可用原始重数和奇权投影约束。例如两个坐标模 \(p\) 相等时，写 \(h=v_p(A-B)\)，原非线性余因子的正 \(p\) 次根为 \(W\)，已有 \(h\ge2+\min_{q\mid W}v_p(v_q(W))\)。两类条件若要合为同一指数的费马结论，须分别闭合。指数 \(157\) 的第一情形已由相对类秩二和 Eichler 界闭合。[野素处两种情形的比较](research/FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md) · [第一情形的重数及对角深度，式 (4)](research/FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md) · [指数 157 的证明](#second-case-157-matrix)

<a id="second-case-first-norm-one-integer-primes"></a>

**开出一个中央奇根后，原线性因子必须有多少颗不同素数【本稿推导】。** 对任意 \(p\ge7\) 的第二情形整数起点，若某个 \(Q_h=\beta_h/\beta_{-h}\) 在 \(K\) 中已开 \(p\) 次根，首个范数一后继的全部 \(p-1\) 个非高根理想有**两两不同的绝对范数**。证明比较 \(r^p=Q_h\) 给出的 \(b_i=(r-\zeta^i)/(1-\zeta^i)\)。野处对数的一阶迹已分开 \(ij\ne h^2\) 的不同标签。余下的 \(ij=h^2,\ i\ne j\) 分支，前两阶项相等，归一化的三阶迹为 \((k-k^{-1})^3/135\ne0\bmod p,\ k=i/h\)。因此至多一个非高根理想为单位理想，原 \(A+B\) 的非野素因子上方至少有 \(p-2\) 颗不同的实素理想。[完整野处展开、余项及两个有限迹，第 7 节](research/FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md)

进一步令 \(S=\{q\ne p:q\mid A+B\}\)，\(f_q\) 为 \(q\) 在 \(F\) 中的剩余次数。每个 \(q\) 分给各标签的实素理想重数都固定为 \(v_q(C)\)。不同的绝对范数因而给出 \(p-1\) 个不同的分配向量，而每个 \(q\) 总共只可分配 \(g/f_q\) 颗实素理想。对这些非负整向量用几何级数和算术–几何均值，得到
\[
                      |S|\ \ge\
          \left\lceil\frac{\log(p-1)}{\log(3\sqrt3/2)}\right\rceil .
\]
若 \(p\nmid h(F)\)，普通奇根式空间为零，中央奇比的开根条件自动满足；假想反例的 \(A+B\) 遂必须满足此界。它也适用于 \(p\equiv3\bmod4\)，不要求辅助素数或解析猜想。带各 \(f_q\) 的逐素不等式及更深的重数分支见专题。大支撑仍可能满足这些必要条件；此论证没有给出从任意范数一后继返回实态的边。[有理素因子数及原始线性因子的高度，第 7.1 节](research/FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md)

**已有的单边秩界。** 上面的短迹给出了各个具体标签的重数和分离。若只问不同有理素的总数，单边的多阶迹能给更大的下界。原实首边满足 \(a^2+b^2\ne0\bmod p\) 时，\(u\) 中奇数阶素至少有 \(2\lfloor(p-5)/6\rfloor-|J|\) 颗，\(J\) 为全部不规则指标集。对中央奇首根，\(p\ge257\) 和已证的 \(v_p(C)\ge3\) 下，\(A+B\) 中不同非野素至少有 \(g-1-|J|\) 颗。新得的跨分母比较把计数限制到指定分裂类型，准确奇根高度还限制了可用素的 \(s_q\)。[实首根的多阶迹秩](research/SECOND_CASE_FIRST_ROOT_AND_PRIME_DIVISOR_RANK.md) · [中央奇根在两条线性因子上的秩](research/SECOND_CASE_ODD_PHASE_AND_RATIONAL_PRIME_FACTORS.md) · [跨分母筛选](#second-case-first-edges-splitting)

**原实圆分域的首边还限制哪些素可以出现。** 对 \(p\ge11\)，若起点的 \(n_a/n_b\) 已在 \(F\) 开根，首个实后继的 \(g\) 个非高根理想中，同一绝对范数至多出现三次。令 \(y=i^2,\ \alpha=a^2,\ \gamma=b^2\)；野处首个有效迹按非零常数归一后等于
\[
                  y^2-\frac{2\alpha\gamma(\alpha+\gamma)}{y}
\]
加一个公共常数。对合边 \(\alpha+\gamma=0\) 时，每个绝对范数恰出现两次。在实后继中，能够进入非高因子的有理素还须满足 \(\operatorname{ord}_p(q)\) 为奇数。故 \(A+B\) 至少含 \(\lceil\log(g/d)/\log4\rceil\) 颗这样的不同非野素，通常可取 \(d=3\)，对合边可取 \(d=2\)。在整数点的实际圆分方向均可检测且其频率数 \(m\) 满足 \(g\ge2B_m\) 时，已有定理使所有起始比开根，因此不满足这条支撑界的整数反例直接排除，也包括没有实域对合的指数。对满足界的原点，仍须用后继约束给出下一条边或独立矛盾。当 \(a^2+b^2\ne0\bmod p\) 时，还能把整个标签集中同范数的不同无序对数压到至多三对。这里先用野处可除深度超过整迹的实绝对值界，推出两个整迹精确为零，再用一个三次式恢复可能的标签和。[两个整迹与三对例外，第 8.1 节](research/FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md) · [真实实根的首后继与素分配，第 8 节](research/FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md) · [整数点的频率与原域开根，第 3 节](research/SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md)

对最常用的指定边，可以完全分离所有标签。若 \(p\ge7\) 且 \(n_a/n_{2a}\) 在 \(F\) 开根，首个实后继的全部 \(g\) 个非高根理想的绝对范数两两不同。以 \(a=1\) 为代表，前四阶迹把不同标签的共同解限制到一个整数结式的素因子；平方条件和第五阶迹排除其全部可能，\(p=7,11,13\) 直接用有理迹。故沿这条边的整数起点必须满足
\[
  \#\{\,q\ne p:q\mid A+B,\ \operatorname{ord}_p(q)\text{ 为奇数}\,\}
                    \ \ge\ \lceil\log(g)/\log4\rceil .
\]
这个结论只用到 \(n_a/n_{2a}\) 一条真实首边。若整数点的全部起始比已经开根，便可直接选它。它证明了首后继根理想的分布；对大支撑的一般首后继，能否在原域再开出范数比仍需另证。[固定倍号边、整数结式与所有例外，第 8.2 节](research/FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md)

<a id="second-case-three-actual-odd-classes"></a>

**同一整数点的一条侧边如何约束全部后继。** 仍写 \(A^p+B^p=C^p,\ p\mid C\)。对 \(D=A,B\) 置 \(O_D=(D-\zeta_p C)/(D-\zeta_p^{-1}C)\)，令 \(r_D\) 是这一个元素的幂类及其共轭所张空间的维数。对任意 \(k<p,\ S=k(k+1)/2\)，若 \(2^k>p^{r_D}\)，则每颗奇素 \(q=ep\pm1,\ p\nmid e\) 满足
\[
                       216eS^2<p^2,\qquad 24eS<q
\]
就必有 \(q\mid C\)。这是只要求一条实际侧边的有限判据。若 \(q\nmid C\)，两个不同子集的幂类和相等，会使 \(\prod_j f_x(Z^j)^{b_j}\) 的 \(e\) 次幂在全部 \(\mu_p\) 上取 \(1\)，其中 \(x=D/C\bmod q,\ f_x(Z)=Z(x-Z)/(xZ-1)\)。最后一个非零标签有一个前面所有标签均不具有的零点，其阶由 \(x\) 的乘法阶决定。函数域公零点上界随即给出矛盾。负号素的实标记从此逐层留在高因子。若它们联合检出全部奇不分歧根式，则每层的中央共轭比均为幂。已进入起点的正号标记 \(q<p^3\) 也因此逐层留高；若它们联合检出全部偶不分歧根式，则任意两分母的实范数比在 \(F\) 开根，得到 \(\mathfrak X'=J_0^2\) 的严格下降。两个联合检测条件只涉及指定的有限素集。[两组标记及单侧实际权，第 2、4 节](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md)

在所需数域的 Dedekind \(\zeta\) 函数满足 GRH 时，充分大的第二情形反例的两条侧边**各自**须有 \(r_D\gg p^{1/4}/(\log p)^{3/2}\) 个实际奇权；此外固定同一标签时，两条侧边加上中央边 \(\beta/\bar\beta,\ \beta=(A+\zeta_p B)/(1-\zeta_p)\)，所得三个幂类必须线性无关。后一证明把短关系化为三对互逆点的除子等式。在 \(AB\equiv C^2\bmod q\) 这一退化处，两个侧因子之积在标签 \(Z\) 上等于 \(Z^2\)，与其不分歧奇类的权 \(\omega\) 投影为零矛盾。若 \(A\equiv B\bmod q\)，原方程则迫使 \(2\) 为 \(p\) 次幂，可用同时检测 \(2\) 的分裂素消去。若两侧的实际幂类不同，取直接检出它们之差的一个标记即可，因为在 \(q\mid C\) 或 \(A\equiv B\bmod q\) 时该差均约化为零。这些解析推论尚未排除三个独立的奇类或具有许多实际权的侧边。[三条实际边及其退化，第 3–4 节](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md) · [带同一上素的正负号 Artin 检测](research/SECOND_CASE_POSITIVE_AND_NEGATIVE_RESIDUE_PRIMES_IN_THE_TWO_CLASS_GROUPS.md)

**第一情形的适用范围。** 当 \(p\ge5,\ p\nmid ABC\)，重排带符号的三个整数，使中心 \(-C\) 模 \(p\) 与另两者均不同。对同一窗口内的 \(q\)，Furtwängler 两条素因子同余已排除 \(q\mid ABC\) 及 \(q\mid D+C\)。所以同一个单侧论证给 \(2^k\le p^{r_D}\) 对两条侧边均成立。这时 \(r_D\) 在全幂类群中计数，野处的侧类未必不分歧。原实域的后继构造以及上段的三条普通不分歧奇类都需要第二情形的假设。[两种情形逐项检查，第 4 节](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md)

在已经取得的一条真实边 \(r^p=n_i/n_j\) 上，另可检验高标记何时传到后继。若该标记的局部符号消去后继各实范数比，且 \(r\bmod\mathfrak q=\xi^m,\ m\ne0\)，则实圆分单位的符号函数必为 \(f(h)=a(h^2-1)\)。此时后继奇类 \(W(r)=\sum_{j\ne0}j^{-1}[(r-\zeta_p^j)/(1-r\zeta_p^j)]\) 的局部符号恰为 \(4am\)。这个标量保留了同一个全局实根的约化；若它不为零，逐层留高仍需要额外算术输入。[二阶差分、实际根及其后继符号](research/SECOND_CASE_SECOND_DIFFERENCES_AND_THE_ARTIN_SYMBOL_OF_A_REAL_SUCCESSOR_ROOT.md)

**正负标记只需在实类群中比较它们的张成空间。** 对已经迫入 \(C\) 的 \(q\equiv\pm1\bmod p\)，正组取 \(q<p^3\)。令 \(B_+,B_-\subseteq\mathrm{Cl}(F)/p\) 分别由两组所选实素理想的类张成。只要 \(B_+\subseteq B_-\)，这些标记沿任意真实开根的后继都留在高因子：负号素的实剩余域没有阶 \(p\) 的单位，因此每层的实际奇根式都被负组消去；该包含关系使正组也消去它们，从而排除正标记转入非高因子。原整数两条侧边产生的奇类及全部共轭本来就在两组标记的共同核中，所以容许这个共同核非零。若两条侧边已张成全部奇根式空间，甚至可取负组为空。正组在偶根式上的剩余核若为零、为一条可检测线、或符合上面的实际交替形式消元条件，都给出严格下降。这些是对指定有限标记的判据；对所有指数给出足够标记的存在性仍待证明。[两个 Artin 张成空间、逐权选择与本原素分支，第 5 节](research/SECOND_CASE_PROPORTIONAL_ODD_CLASSES_OF_THE_TWO_INTEGER_SIDES.md)

同一对全局侧根还给出曲线 \(X^p-Y^p=(A-B)Z^p\) 上的共轭点。把这些点与有理点之差投影到对角自同构的各个有理因子，再取带圆分系数的迹，可得每个因子上的有理点在野处的对数张成整个切空间。因此雅可比的有理秩至少为 \((p-1)(p-2)/2\)。写 \(A-B=u^p\delta\)，\(\delta\) 无 \(p\) 次幂因子。对斜率 \((1,1)\) 的商应用 Shu 的局部 Kummer 像，得
\[
 \sum_{q\mid\delta}\frac{p-1}{\operatorname{ord}_p(q)}
 \ \ge\ \#\{\,2\le j\le g:\ j\ {\rm 偶},\ p\nmid\operatorname{num}B_j\,\}
       +2-\dim_{\mathbf F_p}\mathrm{Cl}(\mathcal O_K[1/(p\delta)])[p].
\]
若差本身为整数 \(p\) 次幂 \(d^p\)，仅用 \(A-C=d_A^p,\ B-C=d_B^p\) 就得到严格较小的本原第一情形解 \(d_A^p+(-d_B)^p=d^p\)。一般扭转 \(\delta\) 仍需全局算术输入。第一情形自身的 \(p\)-单位坐标不满足上述侧根假设，其归一化因子与 1 的差在野素处赋值恰为 1。[迹的线性无关、Selmer 界与跨情形高度下降，第 1–3 节](research/SECOND_CASE_THE_DIAGONAL_FERMAT_CURVE_FORCED_BY_THE_TWO_ROOTED_SIDES.md) · [Shu 的局部像，定理 4.8](https://arxiv.org/pdf/1809.09285#page=32)

特别地，秩八单线分支若 \(c\ne0\)，则每个坐标素在未检出线所定的 \(L/K\) 中都须分裂。进一步，凡 \(\ell\ne p\) 整除 \(AB(A^2-B^2)(A^2+B^2)(A^2+AB+B^2)(A^2-AB+B^2)\)，也须在 \(K\) 的所有上素处通过同一分裂检验。对于 \(\ell\nmid AB\) 的新增分支，\(A/B\) 的剩余阶属于 \(1,2,3,4,6\)，各标签的归一化值可用圆分单位和有理因子表示，未检出权的投影消失。因而 \(2,3,5,7\) 中任一处若检出这条线，便强制 \(c=0\)，为整数初态给出全部原域根。继续下降到任意后继仍需独立理由。[低阶坐标比与同一系数的检验](research/SECOND_CASE_SPLITTING_AT_THE_SMALL_ORDER_COORDINATE_RATIOS.md)

**秩八的三个可见指标的间距。** 写 \(r_1<r_2<r_3\)，\(L_0=r_3-2,\ D_0=(r_3-r_1)+(r_3-r_2)\)。若 \(p\ge50\,000D_0\) 且 \(p-L_0\ge32D_0\)，则第二情形整数反例不可能存在，容许三个周期多项式的首行全部重合。证明在四个尖点比较三列消去后的消失阶，再用二次 Hecke 关系引入另四个点，Wronskian 的总次数给出费用低于 \(p+2\) 的三阶子式，与六方向几何下界矛盾。对四单权中恰三权可见的余支，若 \(p-L_0<32D_0\)，与可见指标互补的未检出指标小于 \(33D_0\)，它的 Bernoulli 分子必须被 \(p\) 整除。合并得剩余整数反例必须有 \(\log p\le66D_0\log(33D_0)\)。这排除了任意固定可见跨度下所有充分大的 \(p\)。[四点与八点 Wronskian、特征限制及末端估计，第 5–6 节](research/SECOND_CASE_THREE_VISIBLE_DIRECTIONS_AT_CLASS_RANK_EIGHT.md)

<a id="second-case-three-visible-span"></a>

**覆盖所有素指数的一族秩八反证。** 设负部有四个不同的单重权、普通类秩八，恰有三个可见指标 \(r_1<r_2<r_3\)。若其跨度 \(r_3-r_1\le70\)，两个费马情形均无解。第一情形用相对类秩四与 Eichler 不等式。对第二情形，仍记 \(L_0=r_3-2,\ D_0=(r_3-r_1)+(r_3-r_2)\)。八点 Wronskian 中保留旧四点的第三个消失阶，得到 \(p>612(D_0+1)^2,\ p-L_0\ge D_0+1\) 即与六方向下界矛盾。此步只用普通类秩八与三个可见指标。

若可见指标中有一对之和为 \(p+1\)，此前的子式已给矛盾。否则唯一未检出指标 \(s\) 与某一可见指标 \(r_v\) 之和为 \(p+1\)。更精确的充分条件是 \(D_0+(r_3-r_v)\le208\)。在这条件下，HHO 已验证 Vandiver 的区间与普通秩八、负部秩四不相容；其余 \(p>2^{31}\) 满足上式的大小要求。若八点判据尚未排除反例，奇偶性给 \(s=p-L_0-1+(r_3-r_v)\le206\)。未检出的一维权要求 \(p^2\mid\operatorname{num} B_s\)，而这些 Bernoulli 分子中重素因子只有 \(5,7\)。跨度 \(w\le70\) 时 \(D_0+(r_3-r_v)\le3w-2\le208\)。特别地，三个连续偶指标只会留下 \(s\le8\)，已由 \(B_2,B_4,B_6,B_8\) 的分子全为 \(\pm1\) 排除。[八点不等式、两种情形与完全分解，第 7 节](research/SECOND_CASE_THREE_VISIBLE_DIRECTIONS_AT_CLASS_RANK_EIGHT.md) · [Hart、Harvey 和 Ong 的验证范围](https://arxiv.org/abs/1605.02398)

<a id="second-case-first-successors-rank"></a>

**系数 \(c=0\) 后的共同曲线。** 设 \(p\equiv1\bmod4\)，唯一未检出线受 \(F\) 的对合 \(\tau\) 变号。写 \(E=F^\tau,\ e=[E:\mathbf Q]=(p-1)/4\)。对标签的每个对合轨道 \(I=\{i,\tau i\}\) 置 \(P_I(T)=(T-x_i)(T-x_{\tau i})\)。整数起点 \(c=0\) 给全部首根。按每个轨道取对合标签之比的根 \(r\)，首后继的 \(t=-r/(r-1)^2\) 仍在 \(E\)。此时根式线反不变，所以任意两个轨道有 \(P_I(t)/P_J(t)\in E^{\times p}\)。因此对于任何一条固定的曲线
\[
          \mathcal C_{IJ}:\quad w^p=P_I(T)/P_J(T),\qquad I\ne J ,
\]
初态与全部 \(e\) 个不同首后继都给出 \(E\)-点。它们相对基点 \((\infty,1)\) 给出的除子类在自同态系数域 \(E\) 上线性独立。证明在同一野处圆盘取阿贝尔对数，\(e\) 个首后继的首项矩阵由 \((x_i-x_{\tau i})^2\) 的共轭组成；各特征和非零，误差估值足以保持可逆，另一个微分分离出整数初态。故每条曲线都必须满足
\[
       \operatorname{rank}_{\mathbf Z}\operatorname{Jac}(\mathcal C_{IJ})(E)
            \ \ge\ e(e+1).
\]
对其中任一条证明秩小于此值就可排除 \(c=0\) 的这个分支。现有下界来自真实后继，仍缺独立上界。[曲线模型、积分与秩的证明](research/SECOND_CASE_PAIRED_NORM_CURVES_AND_THE_RANK_FORCED_BY_FIRST_SUCCESSORS.md)

在 \(K\) 上记 \(\delta(T,w)=(T,\zeta_p w),\ \lambda=1-\delta\)。两个分支函数 \((T-x_i)/(T-x_{\tau i})\)、\((T-x_j)/(T-x_{\tau j})\) 给出雅可比群模 \(\lambda\) 到两个乘法幂类群的单射。在一个首后继点上，其两项依次就是对应的两个对合标签范数比。只要其中一项为零，该后继就在 \(F\) 中严格下降，且保持对合。初态及 \(e\) 个首后继所生成的自由群里，至少 \(e-1\) 维模 \(p\) 系数组合确有全局 \(\lambda\)-原像。这个组合维数还容许每个首后继的两个读数都非零。[分支函数、同源配对及单边取值，第 4 节](research/SECOND_CASE_PAIRED_NORM_CURVES_AND_THE_RANK_FORCED_BY_FIRST_SUCCESSORS.md)

把整数参数 \(t\) 先换成不定元 \(T\)，在代数闭常数域上加入全部首层根 \(((x_i-T)/p^2)^{1/p}\) 及 \(\sqrt{1-4T}\)。在所得函数域中，\(e\) 个首后继各自的 \(e\) 条对合边共 \(e^2\) 个幂类仍然独立。证明在无穷远的不同上点逐个读出各边的赋值；其余首层绝对根在无穷远只增加常值方向。因此要从首层恒等式再开出一条边，还须用整数特化的算术性质或更深的后继约束。在真实整数初态，各首后继共轭，任一首后继有一条边开根，就使其余首后继各有一条对应的开根边。[无穷远赋值与整数特化，第 5 节](research/SECOND_CASE_PAIRED_NORM_CURVES_AND_THE_RANK_FORCED_BY_FIRST_SUCCESSORS.md)

在 \(h=7\) 的分支中，设 \(d\) 是唯一被检出的奇类群权，其余三权为 \(-d,f,-f\)。若 \(p\equiv1\bmod3\)，原整数点的六个置换在三循环商上迫使按算术权模三排列的秩至少为 \((2,2,1)\)，从而排除 \((d,f)\equiv(0,0),(2,\pm1)\pmod3\)。在任意规范实态上，可用实伪单位继续检验剩下的三个根式方向。专题给出在指定有效权至少为八时，由两个非零线性泛函及两个混合标量中至少一个非零推出全部比值开根的条件。该非零性是有待证明的全局算术输入。[秩七的置换与互补方向](research/SECOND_CASE_RANK_SEVEN_THREE_UNDETECTED_AND_TWO_COMPLEMENTARY_PAIRS.md) · [实伪单位测试及有效权条件](research/SECOND_CASE_FOUR_SIMPLE_WEIGHTS_AND_REAL_VIRTUAL_UNIT_TESTS.md)

此外，若只选 \((1,2),(1,3)\) 两对范数进行真实下降，所有后继的补数局部类都落在两条固定圆分单位类的线性张成空间内。因此对 \(p\ge11\)，一个只依赖 \(p\) 的相对次数 \(p^2\) 的域足以检验任意多层。与此互补，多个失败的标签在同一域上给出独立字符，未标记素 \(J_c\) 的剩余值可由三个圆分标签求出。一般最小态仍须在至少一处获得与这些必要条件冲突的全局输入。[固定域与可达状态](research/SECOND_CASE_ONE_FIXED_BICYCLIC_CIRCULAR_UNIT_FIELD_FOR_ALL_DESCENT_STEPS.md) · [多标签字符](research/SECOND_CASE_SIMULTANEOUS_UNRAMIFIED_CHARACTERS_FROM_ONE_REAL_STATE.md) · [其余根理想的取值](research/SECOND_CASE_SPECIALIZATION_OF_THE_CENTRAL_CHARACTER_AT_OTHER_FACTORS.md)

在第一情形，两个原坐标比生成的乘法子群的阶严格大于 320。三项式范数筛处理非等边分支，Gunderson 小阶引理闭合等边例外。对任意剩余阶，三次多项式 \(X^3-mX^2+(m-3)X+1\) 的两个单位在第四圆分层给出秩二、指数 \(p^4\) 的处处不分歧商。可将原 \(a+b+c,ab+bc+ca\) 中与 \(pabc\) 互素的全部素同时指定为初层分裂素。还须独立限制这个商。[小阶引理与新的类群商](research/FIRST_CASE_CYCLIC_CUBIC_UNITS.md) · [三项式范数定理](research/FIRST_CASE_FERMAT_QUOTIENT_POLYNOMIAL.md#任意阶的三项式范数与共同子群)

第二情形中，\(D,J\) 的反共轭射线等式首次失效于 \(\lambda^{(h-1)(p-1)}\)，该层的差恰为 \(p\) 阶。取同一加法射线字符后，另一个相位及原费马侧理想给出两个精确非零的三次首项。第一情形中，五阶与十二阶分支已分别强制 \(p^5\mid F_{p-1}\) 与 \(p^5\mid U_{p-1}(4,1)\)，第四个圆分层具有次数 \(p^4\) 的相对不分歧商。[第二情形的精确射线层](research/SECOND_CASE_OPPOSITE_FACTORS_AND_CUBIC_RAY.md) · [第一情形的第五位与不分歧商](research/FIRST_CASE_FERMAT_QUOTIENT_POLYNOMIAL.md#用原余因子的权重一互反再提升一层)

第二情形的两组辅助因子 \(I,J\) 在共同根域里约化到同一个显式费马点。三个圆分因子的 Artin 读值满足保留原重数的式 (4)，不同素的逐权三列矩阵满足式 (8)。对 \(p\ge13\)，允许进入 \(J\) 的有理素的上自然密度至多 \(p^{-p}/(2p(p-1))\)；在实类数与 \(p\) 互素时，任何 \(\ell\mid J\) 还须满足 \(\ell\ge1+p(3p-1)/2\)。上述条件作用于假想整数起点，继续下降仍需同一反例的因子分配或后继保持。[辅助点、谱与素因子界](research/SECOND_CASE_AUXILIARY_FERMAT_POINT_AND_ARTIN_RELATIONS.md)

第一情形中，式 (2) 把 \((1-h+h\zeta_p,p)_{p}\) 的指数写为 \(\kappa_p(h)/p\bmod p\)。在原解的任意坐标比上，所得费马商多项式正是式 (4a) 的逐权和。对阶五、十二，原三角形的第四位分别强制 \(p^4\mid F_{p-1}\) 与 \(p^4\mid U_{p-1}(4,1)\)。设 \(F=\mathbb Q(\sqrt5),\mathbb Q(\sqrt3)\) 分别对应这两阶，\(K_r=\mathbb Q(\zeta_{p^r})\)。对 \(1\le r\le3\)，\(v_p(h(FK_r))\ge v_p(h(K_r))+r\)。阶八、十的保留层数由底数二、五的深度控制。以上均为特定坐标比分支的必要条件。[全阶公式、Lucas 数与不分歧扩张](research/FIRST_CASE_FERMAT_QUOTIENT_POLYNOMIAL.md)

第一情形的原 \(p\) 次理想幂使 \(\chi_a(p)=\chi_a(A_a)=1\)，在 \(sA_a\) 上每颗素都单独分裂于对应有理字符的核。配对符号只剩 \(\chi_a(L_a)\)。若 \(b/c\bmod p\) 的阶为三、四或六，取相应二次域中范数 \(p\) 的生成元，迹 \(\tau\) 必满足 \(\tau^{p+1}-\tau^2+p\equiv0\bmod p^2\)。四阶、六阶还分别要求 \(2^{p-1}-1,3^{p-1}-1\) 被 \(p^4\) 整除。第一情形的全局矛盾仍须约束剩余素的共同读值。[分子消去、局部逆定理与二次域判据](research/FIRST_CASE_PAIRED_NUMERATOR_RECIPROCITY.md)

第一情形的原余因子之间已有三个可逐素核验的约束。对每个 \(a\)，令 \(M_a=(a^2-bc)/\gcd(a+b+c,ab+bc+ca)\)。三个 \(M_a>1\) 且两两互素。在 \(\ell\mid M_a\) 上 \(R_b/R_c\) 的阶为 \(p^2\)（\(p\equiv1\bmod3\)）或 \(3p^2\)（\(p\equiv2\bmod3\)）。式 (19) 给精确的整数最大公因子，式 (20) 给 \(M_a\) 指定支上保留重数的字符，式 (21) 控制两个来源的重数差。[原三元组、公共赋值与原余因子的比值](research/FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md#将配对代回原三元组)

对第一情形的补因子，式 (7) 给底域字符的全局加权积，式 (8) 给每个实际素上的指定分支。两式之间已有精确的根域比较。对于 \(p=37,59,67,101,103,131,149,157\)，任取少于 \(p-1\) 个固定分支根式，其域即使含全部多项式根和 \(\zeta_{p^2}\)，也不含 \((1-\zeta_p)^{1/p}\)。一般 \(p\) 的分支数下界随 \(p\) 增长。原整数解给出的跨素相容性仍有待利用。[分支数定理与配对范数式 (13)](research/FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md#少数补因子分支的底域交域)

- **第一情形。** 同一原三元组在 \(\ell_p\) 处的权重一读值给至多 \(\ell_p-2\) 个候选。正则偶权 \(k\) 再比较同一有向对的模 \(p\) 参数与指定辅助素上的剩余符号。当 \(p\nmid R_k^{\mathrm{int}}\) 时，原坐标及根理想支撑逐素在相应圆分单位扩张中分裂。辅助素可有零费马商，实际例 \(3511\) 用 \(2\) 排除第一情形。仍须消去实际候选的指定目标行或全退化轨道。有限域模型 \(p=191,\ell=67\) 只核对偶权相对于旧筛的独立性。[最小底数与候选](research/FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md) · [偶权读值、实际支撑和相位接口](research/FIRST_CASE_EVEN_RESIDUE_SYMBOLS_AND_SUPPORT.md)
- **第二情形的固定域支撑下降。** 对实态，证明某个实际 \(n_i/n_j\) 在 \(K\) 中可开 \(p\) 次方即可严格缩小支撑。指定极点保证满足数值界的辅助素进入每个后继的高因子。一般情形仍缺适当窗口中的共同检测，或足以约束最小态实际支撑的原整数关系。[式 (4) 与检测定理](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md) · [整数起点与保持](research/FERMAT_COMMON_PHASE_AND_JOINT_DESCENT.md)
- **第二情形的联合迹。** 同一原点给非挠 \(T\in\lambda^4J(K)\cap J(\mathbb Q)\)。\(h=v_p(c)\ge3\) 时，其 \(\mathbb Q_p\) 上的整 \(p\) 深度至少为 \(h-1\)。指定单指标谱下有 \(\lambda^{p+3}\) 全局可除性。指数 \(16843\) 的指定杯积可把已有的整 \(p\) 深度移到 \(\mathbb Q\)。一般谱的剩余权重、实际 \(k(X_j)\) 和除法后继续保持是不同缺口。[第五层障碍](research/FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [有理整幂与非整幂同源](research/FERMAT_INTEGRAL_DIVISIBILITY_AND_KUMMER_SOURCE.md) · [指定杯积](research/FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)

指数 \(3,4\) 与所有正则奇素数已分别处理。就有理整数解而言，HHO 已发表的类群计算配合项目的几何论证覆盖 \(p<2^{31}\)，再接上表外八颗素数，手稿给出的连续范围为 \(2<n<2\,147\,483\,867\)。早期逐段复验得到的 \(163\,635\,007\) 和特定文献方法对第一情形给出的 \(6.7\cdot10^{15}\) 分属各自的证明链。若容许坐标取在整个 \(\mathbf Q(\zeta_p)\)，则须按相应的全域定理另计范围。[HHO 区间的依赖](research/FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [八颗素数的接续](research/FERMAT_EIGHTH_PRIME_ABOVE_THE_HHO_TABLE.md) · [全圆分域的已证区间](research/FERMAT_INKERI_SEPARATE_PRIME_WITNESSES_AND_CYCLOTOMIC_FIELDS.md)

### 6.2 按专题追溯

2026-11-24 [混合进位行与半区间字符和](research/FIRST_CASE_MIXED_CARRIES_AND_HALF_SUMS.md)对同一轨道的两个有限对数作乘法反演，再按实际两个切点网格分部求和。定理 1 保留斜率有公因子的情形，得到此前标准行未包含的 (2)。三点轨道的 \(2\) 坐标可在原轨道以外的伴随底数求值。在 \(2^n=\pm1\) 时，定理 2 将 \(-1\) 坐标的剩余问题接到导子至多 \(2n\) 的本原奇半区间和，规范后的范数界排除最小费马商窗口内的有界阶方向。式 (6) 可直接消去指定目标行，因而排除 \(n=(\ell_p-1)/2\) 且该匹配存在的非退化分支。若原轨道有阶 \(\ell_p\) 的参数，式 (7) 缩短首分母窗口。普通调和版的混合进位对旧退化扰动仍全部为零。矩阵例 \(p=53,n=22\) 的秩从 \(9\) 到 \(10\)，但不满足底数 2 必要条件。一般指定目标行、增长字符阶与实际二阶余项仍开放。

2026-11-24 [第一情形首分母的分配关系与本原字符](research/FIRST_CASE_PRIMITIVE_DENOMINATOR_CHARACTERS.md)使用真实低分母等式 \(W_{j,n/q}(\rho)=\sum_k\rho^kW_{j+k n/q,n}(t)=0\)，其中 \(\rho^q=t\) 且 \(\rho\) 来自同一重排轨道。若 \(q\parallel n\)，已有一列因公因子消失，故 \(q-1\) 个根足以排除该坐标。三点轨道的 \(-1\) 坐标经反射与分配仅含本原偶字符。混合行化为 \(S_{\chi,n}(2)\)，奇数 \(n\) 还需同一字符的 \(S_{\chi,n}(-2)\)。Gauss 和排除 \(\operatorname{ord}_p(2)=2n\) 的全部偶分母及 \(\operatorname{ord}_p(2)\in\{n,2n\}\) 的全部奇分母上的 \(-1\) 坐标。定理 3 将纤维和推广到明示条件下的其它参数。推导使用局部伪单位配对、Granville–Monagan 引理 11 的有理函数恒等式与有限 Fourier 变换。非共振实例表明加入分配后矩阵仍可降秩，但两个实例的 \(q_p(2)\) 均非零。待证的是实际剩余字符、三点轨道的 \(2,1/2\) 坐标和一般六点轨道的定向消元。指数覆盖未变。

2026-11-24 [第一情形共振矩阵行与费马商二阶矩](research/FIRST_CASE_RESONANT_ROWS_AND_SECOND_MOMENT.md)在 \(u^n=t^m\)、\(\gcd(n,m)=1\) 且 \(m<n\) 已消失时，保留共同极点的二阶项，取得首分母的加权行 (2)。\(p=37,n=18\) 的三点矩阵模型中，它在定理 4 原始单点及混合行的共同核上非零。上文新增的分配行也消去这个核，并统一处理旧定理 2 未排除的字符。对目标系数全零的分支，旧稿定理 3 的扰动保持所有普通分母行、反射、Bernoulli 分配律与共振一阶矩。二阶比较 (10) 恢复非零目标系数，尚须用实际整数来源控制右端的组内零和分量。

2026-11-24 [范数一态的共同相位与联合严格下降](research/FERMAT_COMMON_PHASE_AND_JOINT_DESCENT.md)加强上一稿。相反支撑上，补项消去后实际标签 \(s,2s\) 的两个因子之比就是 \(2\)。定理 1 因而处理任意一条偶特征线，无需圆分单位代表和高端权重界。定理 2 用 Laurent 指数区间在全部可见权重 \(k>(p-1)/2\) 时强制共同相位。定理 3 通过同一个实际圆分单位系数校准多颗检测素的相位。定理 4 用全局实范数比同步约化类型，对满足共同检测和窗口的所有后继给严格下降。奇部未消去时，所得最小状态必须在全部辅助处约化为 \(A/B=1\) 且所有实际 \(Q_i\) 非零。\(353,1217\) 的实际复算覆盖双线和三线，后者可由两颗分别漏掉一线的素数联合检测。指数覆盖未变。一般谱、真实支撑上的联合检测及第一情形仍待解决。

同稿定理 5 对整数起点使用共享单位线传递高支，此后保持全部辅助素支撑。它允许任意谱位置和非零奇部，要求选定素数组共同检测偶部，在奇部上分裂，且每个共享分量各有一个 \(p\nmid e_\ell\) 与一个 \(\psi_\ell(2)\ne0\) 的见证。两条件可由不同素承担。\(1217\) 的另一组复算展示缺失权重可由 \(\psi(2)=0\) 的素补齐。满足这些条件的定量存在性仍待证明。[整数起点同步](research/FERMAT_COMMON_PHASE_AND_JOINT_DESCENT.md#41-整数起点同步与高支保持)

2026-11-24 [范数一态的相反分支与固定域返回](research/FERMAT_NORM_ONE_OPPOSITE_SUPPORT_RETURN.md)将真实检测支撑扩到 \(Z^p+1\) 的指定素因子。若同一有理素数的全部上方分支都在该支撑，且检测到实际一维类差 \(V=\mathbf F_p[U_{p-3}]\)，则定理 2 迫使一次返回。定理 3 把权重推广为 \(p-1-d\)，其中 \(d\) 可随 \(p\) 增至常数倍 \(\sqrt{\log p}\)。二者不限制辅助素数大小。发出态满足 \(Z^p+1=(A-B)/\bar\beta_i\)，保留原 \(A-B\) 的相反支撑与重数。若有旧侧支单位根非零读值，则定理 4 也处理只核实单个相反分支的情形。任意最小后继的真实相反支撑仍可能全在分裂素中，尚须保证命中目标或取得独立矛盾。

同稿定理 5 在 \(R^-=0\)、\(R^+\) 恰为上述一条线时，将两种约化返回合为所有实态上的严格下降。单个完全分裂检测素数若满足 \(p^2\nmid\ell-1\) 及 \(108(\ell-1)<(p-2)^3\)（\(p\ge17\)）即足够，正则单位上的符号无额外要求。第 5.2 节核实 \(p=16843\) 的实类群条件与 \(\ell=1135588747\) 的实际读值。此为已覆盖指数上的新下降判据。一般谱和合格检测素数的统一存在性仍待证明。[固定域严格下降](research/FERMAT_NORM_ONE_OPPOSITE_SUPPORT_RETURN.md#51-只检测一条不分歧线的完整下降判据)

2026-11-24 [完整费马曲线的尖点支撑与圆分辅助素数](research/FERMAT_CUSPIDAL_FUNCTION_CLASSIFICATION_AND_DIRICHLET_WINDOW.md)证明，对 \(p\ge7\)，完整费马曲线上任意使 \(f,1-f\) 的全部零极点都在尖点的非常数函数，必来自一对坐标的比值。映射次数只有 \(p,2p,p^2\)，其中 \(p^2\) 恰为自然映射的目标置换。较小平面次数下，非尖点重数只要求被 \(p\) 整除也可归入同一分类。无需预给平面表示时，推论 2.1 给出 \(p\ge37,\ \deg f\le5p-26\) 等区间。因此若从三组尖点制造新的下降等式，仍需实际非尖点支撑或特殊求值所产生的算术关系。

同稿核对已公开独立验证的 Dirichlet 临界线结论。它给单位根符号非零的完全分裂素数及 \(p^{2+\varepsilon}\) 起的均匀素数主项。第一情形在完全分裂处使用全谱短关系的两种计数窗口，均已落入旧轨道秩判据。第二情形的强制高因子结论扩到 \(r_++1\le c_0p^{1/4}/(\log p)^{3/2}\)，仍需在该窗口内取得实际不分歧偶根式的检测，或从反例高度下界得到独立矛盾。Dirichlet 结果未给出相应非阿贝尔目标的 Hecke 临界线。

2026-11-24 [圆分符号整行计数与两情形的严格判据](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)将第二情形直接接到任意后继实态。偶谱关系经驯分歧 Kummer 覆盖点数界给指定极点的重数消失，迫使相应辅助素数的全部共轭支进入高根理想。可用素数标签的独有极点去掉系数和非零条件。随后只需在实际偶根式的各权重上取得共同检测，其余由式 (4) 在固定实圆分域严格缩小支撑。第一情形对有理三对比值用可见奇谱关系与实际单位根符号得到独立排除，适用于剩余域范数在式 (11) 内的最小非零费马商底数。一般指数的有效检测存在性与大剩余域分支仍开放。

同稿第 5 节在 \(16843,2124679\) 上由同一颗辅助素数重新完成两种情形，并接续核验 \(163625003\le p<163635007\) 的全部 \(562\) 个素数。新增区间使用发表的不规则指标与类群有限计算，本地重新核对 \(278\) 个实际单位符号。因此现有文献辅助连续界推进至 \(p<163635007\)。同稿第 6 节另证明一维范数一态的真实支撑检测足以返回实态，并给侧素读值可能形成的三禁线差集约束。所有相关素理想若都在所需扩张中分裂，仍须处理实际来源与 \(A[p]\cap pA\)。

2026-11-24 [圆分因子的支撑刚性与交替下降](research/FERMAT_SUPPORT_RIGIDITY_AND_ALTERNATING_DESCENT.md)证明：只用实范数参数 \(T=(A+B)^2/(AB)\)，若要求 \(U,1-U\) 在原支撑外的除子次数为 \(p\) 倍，则 \(U\) 必为一次分式。若高点送到 \(1\) 且零极点用两个非高因子，唯一选择是原范数比。复圆分参数还允许二次反射商，且对 \(p\ge17\) 上述模 \(p\) 条件已完整分类。新下降可先用一个消失的奇根式类进入范数一态，再用两组同下标和的偶类之和相等返回实态。往返在同一 \(K\) 严格缩小支撑，无需指定小辅助素数。尚须证明实际奇类及偶类碰撞。一维无碰撞配置必须是特定的 Sidon 置换图，已有精确反例与相关式，一般可实现性仍待排除。

2026-11-24 [指定圆分杯积与有理整幂可除性](research/FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)证明，当 \(B_{p-3}\) 不规则且 \(B_{p-5}\) 正则时，第四层受限局部化 \(\theta\ne0\) 等价于实际杯积 \(\langle\eta_5,\eta_{p-8}\rangle_{p-3}\ne0\)。对 \(p=16843\)，Sharifi 定理 5.6 的生成元条件由模 \(p^2\) 的 Hecke 特化认证，完整 Steinberg 矩阵给指定坐标相对值 \(15204\)。因此该指数 \(W_4=0\)，\(J(\mathbb Q)\cap p^a J(\mathbb Q_p)=p^a J(\mathbb Q)\) 对所有 \(a\ge1\) 成立，假想第二情形有 \(T\in p^{h-1}J(\mathbb Q)\)，其中 \(h\) 为原重数。对同一非零杯积条件下的一般谱，任意当地可除 \(p\) 的有理点全局至少可除 \(\lambda^6\)，下一可能权重是 \(A^{(7)}\)。仍缺有限预算之后的保持性、一般谱的其余权重和两种情形的统一排除。

同稿定理 3 把适当的较高奇权重障碍化为同一个第四层有限系数空间的另一个实际杯积。对 \(2124679\)，沿联合迹可到 \(\lambda^{1422780}\)，尚差权重 \(1422781\) 才能到第一次整 \(p\) 除法。改走定理 4 的小分裂素数支撑下降，则用 \(50992297\) 上两条实际偶权符号完成了该固定指数的第二情形，结合底数 2 的费马商证明两种情形。它保留非主公共理想和原重数。该指数已在既有连续覆盖中，新增的是直接证书和含两个不规则指标的可迭代实例。

2026-11-24 [整幂可除性的全局判据与第五层障碍的点来源](research/FERMAT_INTEGRAL_DIVISIBILITY_AND_KUMMER_SOURCE.md)证明主商曲线的任意整 \(p\) 幂在 \(\mathbb Q\) 上满足局部–全局可除性。若 \(p\) 上可除而全局不可除，任意预先指定的充分高阶扭点域中都有完全分裂的好素数检出。第五层同源的处处局部平凡核仍恰为 \(\Xi_{je+5}\) 一线（在有关不规则分支上）。指定谱时，加上扭点校准允许非零 \(k\) 当且仅当式 (3) 的 \(W_{p-5}\ne0\)。式 (5) 将 \(k\) 读成 \(F_6=K(M_6)\) 的指定交换子 Artin 值。第一情形有 \(D_2\gg\log p\) 与 \(D_5\gg(\log p)^2\) 两个小阶界。第一界的常数已用完整整数两两和提高到 \(3\sqrt3/(20\log 2)\)。第二界排除充分大 \(p\) 上五个指定单位同时低阶的子情形。原目标系数全零只约束 \(D_2\)，仍缺另外三个单位的耦合关系。

2026-11-24 [第五层全局读值与联合迹的整幂可除性](research/FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)给出两项全局接口。对任意 \(Z\in J(\mathbb Q)\cap\lambda^4J(K)\)，第五层的唯一单位坐标 \(\gamma(Z)\) 可由一颗 \(\ell\equiv1\bmod p,\ v_p(\#J(\mathbb F_\ell))=5\) 的好素数精确计算。属于该集合的原坐标素因子必须集中在一个坐标上。三个第五层函数在几何上同时独立于三组第四层坐标，指数 7 和 37 有可复算的剩余域函数。第二情形中若唯一不规则指标为 \(p-3\)，则 \(T\in\lambda^{p+3}J(K)\)。越过第一次整 \(p\) 除法的条件是式 (5)–(8) 的 \(k(X_j)=0\)。非零候选由式 (10) 的实际有限系数类承载，在各完备域均消失。未加校准时的全局点来源仍待判定。式 (12) 另给偶数剩余次数下对原整数的筛，需要已有的完整 \(p\) 次可除性和短除子界。

2026-11-24 [联合迹与第五层 Chabauty 攻击](research/FERMAT_JOINT_TRACE_AND_CHABAUTY_ATTACK.md)证明三张循环商曲线的第四层扭点标签相消。同一原点产生 \(T=D_A+D_B+D_C\ne0\)，且 \(T\in\lambda^4J(K)\)。第二情形在 \(p\ge11\)、\(B_{p-5}\) 正则时达 \(\lambda^6\)，只有 \(p-3\) 可能不规则时达 \(pJ(\mathbb Q)\)。第五层必需非尖点支撑。联合 Coleman 方程已给出尖点零点界，仍须认证一般指数的全局系数并排除非尖点。

2026-11-24 [费马商曲线的第四层下降](research/FERMAT_QUOTIENT_FOURTH_SELMER_ATTACK.md)将实际三组根理想的指定投影放入同一个原费马点的 Jacobian 下降。对 \(p\ge7\)，每个商曲线像的除子类 \(D\) 在 \(K\) 上满足 \(D-kP_1\in\lambda^4J(K)\)，其中 \(k\) 唯一。三组原线性因素的乘积已不能提供第五层独立坐标，现有低阶配对也缺少对应合法对偶分量。一般严格下降及全局非尖点仍待解决。

2026-11-24 第一情形的[最小非零费马商攻击](research/FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md)把目标化为式 (5) 的分母加权和。若轨道有一处目标系数非零，便存在分母至多 \((\ell_p-1)/2\) 的首个联合秩障碍。用原三整数在 \(\ell_p\) 处的权重一剩余配对又得到 (8)–(9)，将模 \(p\) 候选限制为至多 \(\ell_p-2\) 个值。仍须对这些候选消去目标行，或排除整个轨道阶整除 \(\ell_p-1\) 的分支。

1. 第一情形：如何利用三个特殊二项式之间的加法关系，排除它们共同产生的非零 p 阶理想类？不能把任意 p 阶理想类都设为零；p=37 时该群实际非零。
2. 第二情形：如何在非正则素数下控制第 5 节的理想类及单位，使下降过程严格闭合？公式 (B) 与理想分解本身没有给出矛盾。

这些是待证内容，不是可以直接引用的引理。本文没有使用现代费马大定理证明去替代它们，也没有完成它们。

2026-11-05 进展：上述第一情形问题已进一步约化为明确的局部奇次系数系统，见 research/FIRST_CASE_LOCAL_LOG.md。该文独立推导了三阶、五阶判据，并覆盖 p=37、59、67、16843 的第一情形。正则素数的第二情形已在 research/SECOND_CASE_DESCENT.md 中相对于明确基础补齐并逐式复核。对任意非正则素数的两种情形仍未统一闭合。

同日早期的全局输入在 [GLOBAL37_INPUTS.md](research/GLOBAL37_INPUTS.md) 中。该稿以圆分单位剩余矩阵证明 \(37\nmid h(\mathbb Q(\zeta_{37})^+)\)，用高次幂和证明 \(v_{37}(B_{1184})=2\)。有限矩阵和幂和已在本机 Lean 中核验。指数 37 的完整依赖使用下面的重建稿。

同日明确排除一条推广路线：research/UNIT37_GLOBAL_LOCAL_OBSTRUCTION.md 构造 u≡1 (mod 37O) 的实单位，局部是 37 次方、全局不是，且 v_λ(u−1)=38，不能满足有理整数根的 λ⁷⁴ 深同余。因此不能把正则单位引理或普遍加深命题直接推广来处理所有不规则素数。

同日后续闭合了具体指数 37：research/REAL_REFLECTION_PRINCIPALIZATION.md 和 research/HISTORICAL_DESCENT_CONDITIONAL.md 展开反射及历史严格支撑下降；research/UNIT37_DEEP_LEMMA.md 用独立双算法的局部对数矩阵补上深单位条件，不调用完整 FLT 或历史伯努利判据。与既有第一情形合并，证明链汇总于 research/FERMAT37_RECONSTRUCTION.md。全部指数和两种情形的统一证明仍未完成。

一般化进展见 research/UNIT_LOG_SATURATION_CRITERION.md：在单位指数与 p 互素下，历史深单位条件等价于矩形对数矩阵存在缩放左逆 WM=pI 模 p²，亦等价于提升映射 δ 单射。剩余单位障碍识别为 H_p/(H_p∩E^p)≅ker δ；尚未证明费马产生的特定单位比不能落入其非零类。157 的多深度 1 方向实例已双算法核验，但不代替任意素数的统一证明。

特殊单位及保持性的新约束见 research/GALOIS_STATE_AND_RATIONALITY.md 与 research/HISTORICAL_UNIT_CLASS_DYNAMICS.md：整数起点的单位类确实位于障碍空间，但下一轮变量比必生成整个实圆分域；成功下降的右侧单位类满足显式仿射递推，且 p≥7 时第一轮系数不是全局 p 次方。这些结果用于追踪真正保持的数据，不能把整数起点特有的性质用作后续归纳假设。

局部增强状态给出每个成功步骤的左右变量均局部为 \(p\) 次方，以及全局实单位的局部 \(p^k\) 根与对数条件的对应。对整数起点，旧深度 \(p^2\mid z\) 已加强为第 5 节所引的 \(p^3\mid z\)。局部模型和单位降层例给出后继保持性的限制。[局部幂滤过](research/LOCAL_POWER_FILTRATION.md) · [原整数的深度三](research/SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#1-整数输入与第一层投影)

## 7. 对局部同余候选的检验【排除一条不足的策略】

不能期望仅证明“对每个 p，存在 m，使费马方程模 p^m 在 p 不整除 xyz 时无解”。p=7 已提供反例。

固定 x=1、z=31。y=30 满足 1+y^7≡31^7 (mod 49)。若 y_m 满足模 7^m 的方程，m≥2，令 y_{m+1}=y_m+t7^(m−1)。二项式展开给出

    1+y_{m+1}^7−31^7
    ≡1+y_m^7−31^7+t7^m y_m^6 (mod 7^(m+1))。

因为 7 不整除 y_m，存在唯一 t∈{0,…,6} 消去下一位。故对每个 m 都有三个变量均非 7 倍数的局部解。这不产生整数反例，却严格表明这类局部策略不足。

## 参考边界

第 6 节的[新点数判据](research/FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)使用圆分类域对偶与 Herbrand 的必要方向。有限域一支使用驯分歧 Riemann–Hurwitz 和 Hasse–Weil，扩大次数窗的一支另用 Corvaja–Zannier 定理 2。新增连续区间有单独的外部有限类群输入与本地复算。其范围和各条界见专题第 2、3、5 节。

后续研究材料：`RESEARCH_STATUS.md` 给出进展和未闭合项目；`research/ALGEBRA_OBSTRUCTION.md` 给出非正则方向的明确算术证据；`research/CANDIDATE_AUDIT.md` 记录候选证明关键步骤的审查。它们均不把当前稿件提升为完整证明。

用于核对经典路线和类数实例，而非作为费马大定理完整证明的黑箱：
Keith Conrad, Fermat’s Last Theorem for Regular Primes,
https://kconrad.math.uconn.edu/blurbs/gradnumthy/fltreg.pdf
