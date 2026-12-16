# 第三障碍的循环提升与坐标素的精确范数条件

设 \(a^p+b^p+c^p=0\) 为本原非零整数解，\(p\ge37,\ H=v_p(c)\ge3\)，\(V=c^{2p}-(ab)^p\notin\mathbf Q^{\times p}\)。取 \(K=\mathbf Q(\zeta_p)\)，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，记 \([\gamma]\ne0\) 为第三障碍的纯 \(\omega^{-2}\) 类。其根式域 \(D_1=K(\sqrt[p]\gamma)\) 的相对 Galois 群有权 \(\omega^3\)。在坐标素 \(Q\mid q\mid abc,\ q\ne p\) 处，\([\gamma]_Q=[C_2]_Q\)，其中 \(C_2=\prod_{h=1}^{p-1}(1-\zeta_p^h)^{h^2}\)。记 \(R\) 为 \(D_1/K\) 的实际有理温和分歧素集。其元素都是 \(V\) 的非零相位素，且 \(p\nmid v_\ell(V),\ \nu_\ell=v_p(\ell-1)\ge2\)。本稿讨论的较高循环域允许在 \(p\) 分歧。[第三障碍的坐标素值与导子](FERMAT_THIRD_OBSTRUCTION_AT_COORDINATE_PRIMES.md) · [原三座纯域的范数阈值](FERMAT_COORDINATE_NORMS_IN_THE_THREE_PURE_FIELDS.md)

## 1. 最大循环提升的高度

记 \(e_3=(p-1)^{-1}\sum_{h=1}^{p-1}\omega(h)^{-3}\delta_h\in\mathbf Z_p[\Delta]\)，其中 \(\omega\) 是 Teichmüller 字符。定义 \(X_R\) 为 \(K\) 中允许在 \(pR\) 分歧的最大阿贝尔 pro-\(p\) 扩张的 Galois 群的 \(e_3\) 分量。则有非典范直和
\[
              X_R\simeq \mathbf Z_p\ \oplus\
                      \bigoplus_{\ell\in R}\mathbf Z/p^{\nu_\ell}.       \tag{1}
\]
其中各有限加数分别是 \(\ell\) 的惯性像的权三分量。设 \(\chi:X_R\to\mathbf F_p\) 为给出 \(D_1\) 的非零字符，选定其标量。以 \(n_*=\min_{\ell\in R}\nu_\ell\)，空集的最小值为无穷。存在 \(\Delta\)-稳定的循环 \(p^n\) 次扩张 \(D_n/K\)，第一层是 \(D_1\)，其温和支撑恰为 \(R\)，当且仅当
\[
                               1\le n\le n_* .                          \tag{2}
\]
各允许层可沿同一座塔相容选择。即使容许在其他温和素新增分歧，有 \(R\ne\varnothing\) 时也不能提高 (2) 的上界。

**证明。** 先取 \(R=\varnothing\)。在射线互反正合列中，\(p\) 处单位的权三 \(p\)-进对数格秩一；复共轭下任何整体单位与其共轭之商是单位根，唯一的 \(p\) 次单位根字符是权一，故整体单位在权三没有像。普通类群有限，因而 \(X_\varnothing\) 的 \(\mathbf Z_p\) 秩一。另一方面，\(X_\varnothing/p\) 的 Kummer 对偶来自负二权且只在 \(p\) 可分歧的根式。其在 \(p\) 的赋值也必为零模 \(p\)，因为该素固定。Kurihara 的 \(e_{-2}\mathrm{Cl}(K)\{p\}=0\)、偶权单位的秩一及 \([C_2]\ne0\) 表明这个对偶只有 \(\langle[C_2]\rangle\) 一条线。因此 \(X_\varnothing\simeq\mathbf Z_p\)，其唯一次数 \(p\) 子层为 \(K(\sqrt[p]{C_2})\)。[Kurihara，推论 3.8 及圆分类本原性](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf) · [该圆分类计算为 \(C_2\)](CANONICAL_THIRD_UNIT_AND_CUBIC_FROBENIUS.md)

向模数添入 \(R\)，射线正合列给 \(X_R\to X_\varnothing\) 的核是这些素上的局部单位 pro-\(p\) 群取权三后的像。映入的核至多来自整体单位在 \(pR\) 的闭包，在此权为零。每颗 \(\ell\) 完全分裂，其剩余乘法群的 \(p\) 部在每个上素为 \(C_{p^{\nu_\ell}}\)；对整轨道投影给一份这样的循环群。由于 \(X_\varnothing\) 自由，正合列分裂，给 (1)。\(\chi\) 在每个有限加数上非零，因为 \(R\) 是实际分歧集。选择其在各循环生成元及自由生成元上的整数提升，再模 \(p^n\)，在 \(n\le n_*\) 时得到所需满字符 \(\chi_n\)。反向，在 \(\ell\in R\) 处，惯性在循环 \(p^n\) 群的模 \(p\) 商非零，故它必须是整个循环群。当地阿贝尔温和惯性是 \(\mathbf F_\ell^\times\) 的商，逼出 \(p^n\mid\ell-1\)。这是在原地方的限制，新增别处的导子不能改变它。[Milne，《Class Field Theory》，射线类群与伊代尔互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 每一层的齐次坐标范数

固定 (2) 的一个提升 \(\chi_n:X_R\to\mathbf Z/p^n\)，设 \(J_n\) 为 \(D_n/\mathbf Q\) 中一个 \(\Delta\) 补群的固定域，\([J_n:\mathbf Q]=p^n\)。对 \(q\mid abc,\ q\ne p\)，任选 \(Q\mid q\)，置 \(y_q=e_3\mathrm{Frob}_Q\in X_R\)。换上素只使其乘以一个 Teichmüller 单位。写 \(x=(a/b)^r(b/c)^s\)。在 \(\ell\in R\) 取 \(a/c=\rho z^{u_\ell},\ b/c=\rho^2z^{v_\ell}\bmod\ell\)。则
\[
\begin{split}
 x\in N_{J_n/\mathbf Q}J_n^\times\quad\Longleftrightarrow\quad&
  v_q(x)\chi_n(y_q)=0\bmod p^n\qquad(q\mid abc,\ q\ne p),\\
 &r(u_\ell-v_\ell)+s v_\ell=0\bmod p
                    \qquad(\ell\in R,\ \nu_\ell=n).                   \tag{3}
\end{split}
\]
对 \([C_2]_Q\ne0\) 的坐标素，\(\chi_n(y_q)\) 始终为单位，故第一行恰是 \(p^n\mid v_q(x)\)。若 \(q^3\ne1\bmod p\)，则 \(y_q=0\)，所有层都不给条件。

**证明。** 由于 \(D_n/K\) 为循环扩张，Hasse 范数定理把局部的充要条件整体化。\(D_n=KJ_n\)，两个底域线性无交；对有理数的反向下降可把 \(x^{p-1}\) 与 \(x^{p^n}\) 的 \(J_n\)-范数原像用 Bézout 合并。在 \(p\) 的唯一地方，\(\mathbf Q_p^\times\) 的局部 Artin 像被 \(\Delta\) 固定，而值群在 \(\omega^3\) 权，因此这些有理局部元都取零。在 \(q\mid abc,\ q\ne p\)，扩张不分歧，局部互反只读赋值，在 \(K\) 中该赋值就是 \(v_q(x)\)。分解群 \(\langle q\bmod p\rangle\) 固定 \(Q\)，故 \(q^3\ne1\bmod p\) 时其权三投影为零。在每颗 \(\ell\in R\)，当地扩张温和全分歧 \(p^n\) 次；单位范数恰是剩余 \(p^n\) 次幂的原像。\(x\) 的剩余阶整除 \(3p\)，故 \(n<\nu_\ell\) 时总通过，而 \(n=\nu_\ell\) 时必须消去其 \(p\) 相位。这正是第二行。其余有限素均不分歧且 \(x\) 为单位。

因此，原三座纯域中某颗 \(\ell\in R\) 的首次非范数层 \(\nu_\ell+v_p(v_\ell V)=\nu_\ell\)，在循环提升存续到该层时给出完全相同的相位行。坐标素则另有独立变化：对 \(n\le n_*\)，
\[
 x^{p^{n-1}}\in N_{J_n/\mathbf Q}J_n^\times
 \quad\Longleftrightarrow\quad
 p\mid v_q(x)\ \text{对每颗 }q\mid abc,\ q\ne p,\ [C_2]_Q\ne0 .         \tag{4}
\]
这是将 (3) 作用于 \(x^{p^{n-1}}\)；在 \(n=1\) 时所有 \(\nu_\ell\ge2\) 也排除第二行。若一颗 \(q\mid c\) 满足 \([C_2]_Q\ne0,\ p\nmid v_q(c)\)，则 \((a/c)^p,(b/c)^p\) 在原三座纯域**每一层**均为整体范数，却在**每一个**上述循环二层 \(J_2\) 均非范数。对于 \(p=16843,2124679\)，已有实际除数分别为 \(q=370547,135979457\)，且 \(v_q(a+b)=p v_q(c)\)。这两例中，若 \(a/c\) 或 \(b/c\) 本身是任一 \(J_2\) 的范数，则 \(p^3\mid v_q(a+b)\)，从而 \(|a+b|\ge p^{pH-1}q^{p^3}\)。此处只用同一颗实际素。[原纯域的齐次 \(p\) 次幂范数，式 (3b)](FERMAT_COORDINATE_NORMS_IN_THE_THREE_PURE_FIELDS.md) · [两个坐标素证书，第 4 节](FERMAT_THIRD_OBSTRUCTION_AT_COORDINATE_PRIMES.md)

## 3. 消去二层提升的选择

给定同一个 \(x\)，问是否至少有一座保持原温和导子的纯权三循环二层 \(J_2\) 使其为范数。除以下三个条件外没有其他障碍。

1. \([C_2]_Q\ne0\) 的 \(q\mid abc,\ q\ne p\) 全部满足 \(p^2\mid v_q(x)\)。
2. \(\ell\in R,\ \nu_\ell=2\) 的全部相位行满足 (3)。
3. 令 \(I=\{q\mid abc:q\ne p,\ [C_2]_Q=0,\ p\nmid v_q(x)\}\)，\(\bar y_q=y_q\bmod pX_R\)。对所有 \(\sum_{q\in I}a_q\bar y_q=0\) 的模 \(p\) 关系，均有
   \[
                \chi\left(p^{-1}\sum_{q\in I}\widetilde a_q y_q\right)=0 , \tag{5}
   \]
   其中 \(\widetilde a_q\) 是任意整数提升，括号内任选一个 \(p\) 倍等于该和的元素。

改变 \(\widetilde a_q\) 给括号加若干 \(y_q\)，各被 \(\chi\) 杀掉。改变除法所得元素只差 \(X_R[p]\)；(1) 中的 \(\nu_\ell\ge2\) 保证 \(X_R[p]\subset pX_R\)。故 (5) 没有选择歧义。固定一个二层提升 \(\chi_2^0\)。所有其他提升恰为 \(\chi_2^0+pL\)，其中 \(L\in(X_R/pX_R)^\vee\)。对 \(q\in I\)，(3) 要求 \(L(\bar y_q)=-\chi_2^0(y_q)/p\)。这些局部数值能由同一泛函实现，当且仅当右侧对所有线性关系求和为零。按 (5) 除以 \(p\) 后，其和就是 \(-\chi(p^{-1}\sum\widetilde a_q y_q)\)。对 \(\chi(y_q)=0\) 且 \(p\mid v_q(x)\) 的素，(3) 无需另加条件。这就证明充要性。特别是若两颗 \(I\) 中的素有相同 \(\bar y\)，它们可在同一个提升中同时分裂，当且仅当 \(\chi((y_q-y_{q'})/p)=0\)。

## 4. 温和导子为空时的整座塔

若 \(R=\varnothing\) 且 \([\gamma]\ne0\)，则 \(D_1=K(\sqrt[p]{C_2})\)，并有唯一的权三 \(\mathbf Z_p\) 塔 \(D_\infty/K\)，其全部有限子域 \(D_n\) 兼容。可在 \(D_\infty/\mathbf Q\) 中同取一补群并定义 \(J_n\)。在 \(X_\varnothing\simeq\mathbf Z_p\) 中记 \(t_q=v_p(y_q)\)；零元取无穷。对于任何有理素 \(q\ne p\)，有
\[
                  t_q<\infty\quad\Longleftrightarrow\quad
                                     q^3\equiv1\bmod p .               \tag{6}
\]

证明剩余次数三也成立的方向。置 \(D=\langle q\bmod p\rangle\subset\Delta\)，\(K_0=K^D\)。取 \(Q\) 在 \(K_0\) 的收缩 \(\mathfrak q\)，选 \(h>0\) 及 \(\alpha\in K_0\) 使 \(\mathfrak q^h=(\alpha)\)。\(q\) 在 \(K_0\) 完全分裂，而 \(K/K_0\) 在 \(\mathfrak q\) 不分歧且惰性，故 \(\alpha\) 的 \(\Delta/D\) 个共轭在 \(K\) 中生成互不相交的素理想幂。这些共轭在 \(p\) 均为单位，其 \(p\)-进对数在 \(\mathbf Q\) 上线性无关：清分母后，若乘积的对数为零，它便是当地单位根，因而也是整体单位根，再看各自的独立赋值即可。可同时将各共轭取同一正整数次幂进入对数收敛的主单位群。Brumer 定理将线性无关提升至代数数系数。当 \(q^3=1\bmod p\)，\(\omega^3\) 在 \(D\) 上平凡，各陪集在 \(e_3\log_p\alpha\) 中的系数均为非零代数数，故该投影非零。由主元互反，\(h y_q\) 等于 \(\alpha\) 的 \(p\)-局部单位对 \(X_\varnothing\) 的权三 Artin 像的相反数；射线正合列中 \(p\) 处权三单位的像仅差有限指标且注入。故 \(h y_q\ne0\)。反向已在 (3) 的证明中给出。[Brumer，《On the units of algebraic number fields》](https://doi.org/10.1112/S0025579300003703) · [项目先前对完全分裂有理素的论证](FERMAT_COORDINATE_SPLITTING_IN_ORDINARY_CLASS_GROUPS.md)

对 \(i=a,b,c\)，定义三个由实际坐标决定的有限整数
\[
                 b_i=\min_{\substack{q\mid i,\ q\ne p\\ q^3=1\bmod p}}
                         \{t_q+v_p(v_q(i))\}.
\]
每个坐标的非线性余因子均含至少一颗 \(q\equiv1\bmod p\)，故由 (6) 三个最小值都有限。将其从小到大排为 \(b_{(1)},b_{(2)},b_{(3)}\)，写 \(\Gamma=\langle a/b,b/c\rangle\)。由 (3) 得各层的完整群型
\[
 \Gamma/\bigl(\Gamma\cap N_{J_n/\mathbf Q}J_n^\times\bigr)\simeq
   C_{p^{(n-b_{(1)})_+}}\oplus C_{p^{(n-b_{(2)})_+}},\qquad
 \Gamma\cap\bigcap_{n\ge1}N_{J_n/\mathbf Q}J_n^\times=\{1\}.           \tag{7}
\]
确实三个条件是 \(r,\ s-r,\ s\) 分别被 \(p^{(n-b_a)_+},p^{(n-b_b)_+},p^{(n-b_c)_+}\) 整除。三线中任二条的行列式均为单位，所以最强两条已蕴含第三条。每坐标有不同的非线性素也保证 \(r,s\) 是 \(\Gamma\) 上无冗余的整数指数。[非线性坐标素的存在，第 5 节](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

## 5. 在包含第一纯根域的合成层取得实际范数

取前稿的 \(M=K(V^{1/p})\subset T=K(V^{1/p},\sqrt[p]{Y_{m,d}}:m=1,3,5)\)，\(T'=T D_1\)，并置 \(E_n=T D_n\)。在 \(T/K\) 的 Galois 群中只出现权 \(1,2,4,6\)，而 \(D_n\) 的唯一次数 \(p\) 子域的群权三，故 \(T\cap D_n=K\)。若 \(P=\operatorname{Gal}(T/K)\)，则 \(\operatorname{Gal}(E_n/K)=P\times C_{p^n}\)。有实际范数群恒等式
\[
      \boxed{\quad N_{E_n/K}E_n^\times
          = N_{T'/K}T'^\times\ \cap\ N_{D_n/K}D_n^\times .\quad}     \tag{8}
\]

证明用到从 \(E_n\) 到 \(T'\) 的自然投影。它在整个整数外平方上是同构：交叉项 \(P\otimes C_{p^n}\to P\otimes C_p\) 同构，因为 \(P\) 被 \(p\) 杀掉，单个循环因子自身的外平方为零。由 \(T'/K\) 处处局部循环，每个分解群外平方在 \(T'\) 的全局外平方的像都为零；由自然性及刚证的单射，\(E_n\) 的各当地外平方在其全局外平方的像也为零，此处无需假设 \(E_n/K\) 仍处处局部循环。因此 Tate 范数障碍群在 \(E_n\to T'\) 下也是同构，且此映射就是把同一底域元素看作子域的范数候选。若 \(x\) 已在 (8) 右侧，则在两域处处可取当地范数。当地阿贝尔互反说明它在合成域也处处为范数，因为两个限制共同检测相应分解群。其在 \(T'\) 的范数障碍为零，由同构在 \(E_n\) 也为零。反向用范数传递性。[Pollio，引理 5、11 关于实际范数障碍的函子性](https://arxiv.org/pdf/1307.5156#page=3) · [基域 \(T'\) 的局部循环性及实际根式范数，第 9–10 节](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

对 \(\mathbf Q\) 上补群固定域同用互素次数下降。因为 \(J_n\) 的齐次范数条件已蕴含第 9 节 \(T'\) 的坐标条件，式 (3) 也是 \((E_n)^\Delta\) 的齐次范数充要条件。选补群固定实根 \(V^{1/p}\)，则 \((E_n)^\Delta\) 包含第一纯根域 \(L=\mathbf Q(V^{1/p})\)。它与原三座 \(K_{i,j}=\mathbf Q((V/i^{2p})^{1/p^j})\) 在 \(L\) 上线性无交：前稿已算出 \(K K_{i,j}\) 的最大 \(K\)-阿贝尔子域恰为 \(M\)，所以 \(E_n\cap K K_{i,j}=M\)。\(E_n/M\) 正规给出合成次数，下降到 \(\mathbf Q\) 后再比较两边次数即得。[原纯根域的最大阿贝尔子域，第 11 节](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

**第三障碍本身。** 已有 \(D^2y=f,\ \gamma=N_{M/K}y\)，其中 \(D=\sigma-1,\ \sigma\in\operatorname{Gal}(M/K)\)。对每个选定的相容提升塔，存在同一非零幂类的代表 \(\gamma'=\gamma b^p\)，在所有允许层 \(E_n/K\) 同时为实际元素范数，并保持 \(\gamma'=N_{M/K}(by),\ D^2(by)=f\)。

当 \(R\ne\varnothing\)，只须在最高一层 \(n=n_*\) 构造。记 \(\chi_{n,v}\) 为 \(D_n/K\) 的当地 Artin 值，\(A_v\subset C_{p^n}\) 为当地分解群。处处有 \(\chi_{n,v}(\gamma)\in pA_v\)。若 \(D_1\) 在 \(v\) 分裂，则 \(\gamma\) 本身在 \(K_v\) 是 \(p\) 次幂。若不分裂，则 \(A_v=C_{p^n}\)，而 \(\gamma\) 是 \(D_1/K\) 的当地范数，因为 \(\sqrt[p]\gamma\) 在这个奇数次域的范数为 \(\gamma\)。这给出所需的整除性。逐处取 \(d_v\in A_v\) 使 \(pd_v=-\chi_{n,v}(\gamma)\)，在几乎所有处取零。由整体互反，\(\sum_vd_v\) 属于 \(C_{p^n}[p]\)。可在一颗未使用的全阶 Frobenius 素处将 \(d_v\) 调整这个 \(p\)-挠值，使总和为零。整体互反正合列于是给 \(b\in K^\times\) 逐处实现这些 Artin 值；循环 Hasse 范数定理使 \(\gamma b^p\) 成为 \(D_n/K\) 范数。前稿已证 \(\gamma\) 和所有 \(K^{\times p}\) 都是 \(T'/K\) 的范数，代入 (8) 得到同一 \(E_n/K\) 原像，范数传递给其余层。

当 \(R=\varnothing\)，写 \([\gamma]=e[C_2]\)。可直接取 \(\gamma'=C_2^e\)。它为 \(p\)-单位，每座 \(D_n/K\) 在 \(p\) 外不分歧，故其 Artin 值在 \(p\) 以外全零。\(p\) 只有一个上素，由主元互反，该处也为零。再用循环范数定理及 (8) 即得全部层共用的同一底域代表。各层的范数原像可分别选取。

在无温和导子分支，(7) 与 (8) 因而同时确定两件事：每个非平凡齐次坐标比会退出全部较高层，而适当选定的第三障碍代表在每层都仍是整体范数。要从这些结果导出费马矛盾，仍须证明某个已被 (3) 或 (7) 排除的坐标比必须是同一座循环提升的范数，或者由上述相容代表推出第三个共轭原像。

## 6. 对全部温和支撑使用同一座固定圆分塔

记 \(W_\infty/K\) 为 (1) 去掉全部温和惯性所得的权三 \(\mathbf Z_p\) 塔，\(W_n/K\) 为其 \(p^n\) 次层，故 \(W_1=K(\sqrt[p]{C_2})\)。不论 \(R\) 是否为空，都可形成
\[
      A_n=T'W_n,\qquad L_n=A_n^\Delta,\qquad B_n=W_n^\Delta .
\]
补群取为相容，使 \(L_n\) 包含原实纯根 \(V^{1/p}\)。这条塔在 \(R\ne\varnothing\) 时固定原来的第三障碍层 \(D_1\)，只继续提升圆分字符。记 \(\Gamma=\langle a/b,b/c\rangle\)。则对每个 \(n\) 都有
\[
 \Gamma\cap N_{L_n/\mathbf Q}L_n^\times
      =\Gamma\cap N_{B_n/\mathbf Q}B_n^\times .                       \tag{9}
\]
故 (6)、(7) 对这条固定塔的齐次范数商成立，包括 \(H=3\) 且 \(R\ne\varnothing\) 的情况。

事实上，\(W_n/K\) 在 \(p\) 外不分歧。在 \(q\mid abc,\ q\ne p\) 的上素，若 \(C_2\) 非幂，则 \(W_n/K\) 的当地剩余次数为 \(p^n\)，因此通过该地范数的齐次 \(x\) 自动通过 \(T'/K\) 的 \(p\mid v_q(x)\) 检验。\(T'/K\) 在其他地方的齐次检验已由原方程满足。各地阿贝尔互反于是给 \(x\) 在 \(A_n/K\) 的当地范数。对 \(R\ne\varnothing\)，\(T'\cap W_n=K\)，因为 \(T'\) 的唯一负二权根式 \(\gamma\) 有温和分歧，而 \(W_n\) 的唯一次数 \(p\) 子域是 \(W_1\)。当 \(R=\varnothing\)，\(T'\) 已含 \(W_1\)，且 \(A_n=TW_n\)。两种情形 \(\operatorname{Gal}(A_n/K)\) 都只有一个升成 \(C_{p^n}\) 的权三因子，其余全是指数 \(p\)、权属于 \(1,2,3,4,6\) 的因子。Tate 范数障碍为全局外平方的商；所有外平方权落在 \(2,\ldots,12\)，故无平凡权。于是有理数 \(x\) 的障碍消失，再按第二节互素次数下降即得 (9)。反向由域包含得到。[齐次范数的各处检验与外平方下降，第 9 节](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

二次权圆分乘积的坐标定理表明，全体能检测 \([C_2]\) 的温和坐标素至多来自一个坐标。因此三个 (7) 中的 \(b_i\) 至少有两个为正。若检测坐标只能是 \(c\)，包括已认证的 \(37\le p<10^{11}\) 第二情形，则 \(b_a,b_b\ge1\)，\(a/b\) 在 \(L_1\) 是范数。更一般地，在每一允许的 \(D_n\) 提升中，\((a/b)^{p^{n-1}}\) 必为 \(J_n\) 及 \(E_n^\Delta\) 的范数。对 \(W_n\) 及 \(L_n\) 也如此。即使存在有效检测素，齐次商的较小循环因子阶也至多为 \(p^{n-1}\)。这些结论在第一层以后只保证所列幂次。[三个整体标量及惟一可能的检测坐标](FERMAT_ONE_COORDINATE_FOR_THE_QUADRATIC_CYCLOTOMIC_CHARACTER.md)

对 \(R\ne\varnothing\) 还可将原 \(p^2\) 提升中决定 \(a/b\) 的第二个数位所需参数压缩到 \(|R|-1\) 个。假定检测素只可能整除 \(c\)。在 \(X_R/pX_R\) 的对偶中，\(\chi\) 与圆分塔的一层字符 \(\psi\) 线性无关，因为前者有温和分歧。对于 \(q\mid ab\)，\(\chi(y_q)=\psi(y_q)=0\)。所以第三节要检验的 \(\bar y_q\) 全部在余维二的交核中，其张成空间维数至多为 \(|R|-1\)。特别当 \(R\) 仅有一素时，所有这些 \(y_q\in pX_R\)；此时 \(\chi_2(y_q)/p=\chi(y_q/p)\) 与提升选择无关。若这颗导子素还满足 \(\nu_\ell=2,\ u_\ell-v_\ell\ne0\)，则 (3) 已迫使 \(a/b\) 在每一座 \(J_2\) 都非范数。

**由 \(\gamma\) 自身检测 \(R\)。** 可取代表 \(\gamma_0\in\mathcal O_{K,pR}^{\times}\) 且 \([\gamma_0]=[\gamma]\)。在 \(pR\) 外除子除以 \(p\) 取理想类给 \(S\)-伪单位的标准正合列；其负二权余项 \(e_{-2}\mathrm{Cl}(\mathcal O_{K,pR})[p]\) 为零，因为负二权普通 \(p\)-类群本已消失。这便给出所需 \(S\)-单位代表。对 \(R\) 各 \(\ell\) 在 \(X_\varnothing\simeq\mathbf Z_p\) 取 (6) 所定义的 \(t_\ell\)，记 \(t_*=\min_{\ell\in R}t_\ell\)，空集取无穷。因为 \(\ell\equiv1\bmod p\)，每个 \(t_\ell\) 都是有限整数。则
\[
                  \gamma_0\in N_{W_n/K}W_n^\times
                     \quad\Longleftrightarrow\quad n\le t_* .          \tag{10}
\]
当 \(n\le t_*\)，所有 \(R\) 上素在 \(W_n/K\) 完全分裂，其他 \(p\) 外上素不分歧且 \(\gamma_0\) 为单位；唯一野素由整体互反补足，循环 Hasse 范数定理得解。当 \(n>t_*\)，某颗 \(\ell\in R\) 的上素在 \(W_n/K\) 剩余次数被 \(p\) 整除，而 \(\gamma_0\) 在该处赋值素于 \(p\)，该处对同类的**每个代表**都排除范数。

当三个整体标量构成坐标单位向量，坐标定理还给全部 \(\ell\mid V\) 在 \(W_1\) 完全分裂，故 \(t_*\ge1\) 且 \(A_1/K\) 处处局部循环。在此条件下，(10) 同样是 \(\gamma_0\) 为 \(A_n/K\) 范数的充要条件。确实 \(\gamma_0\) 的根已在 \(A_1\)，因局部次数至多 \(p\)，它处处为当地范数；第 10 节的奇数范数指数引理使 \(K^{\times p}\subset N_{A_1/K}A_1^\times\)，故其范数障碍保持负二权，被 \(A_1\) 的外平方消去。群投影 \(\mathrm{Gal}(A_n/K)\to\mathrm{Gal}(A_1/K)\) 在全局外平方仍为同构，理由同 (8)。因此
\[
            N_{A_n/K}A_n^\times
             =N_{A_1/K}A_1^\times\cap N_{W_n/K}W_n^\times ,
\]
从 (10) 即得该充要性。这里的非分歧基变换只用于 \(A_1\)；无需把 \(A_n/K\) 的每个分解群假定为循环。[坐标标量给 \(V\) 上全分裂及 \(A_1\) 的局部结构，式 (7)–(9)](FERMAT_ONE_COORDINATE_FOR_THE_QUADRATIC_CYCLOTOMIC_CHARACTER.md)

## 7. 两条侧边的根理想给出 \(a/b\) 退出范数群的层数上界

记 \(|e_3\mathrm{Cl}(K)\{p\}|=p^{N_3}\)。\(X_\varnothing\) 在 \(p\) 的惯性格 \(I_p\) 的指数恰为 \(p^{N_3}\)，因为除去惯性即得普通类域的权三分量。设 \(\lambda=(1-\zeta_p)\)；在 \(K_\lambda\) 取 \(p\)-进对数。写 \(\tau_3=e_3\zeta_p\)，则 \(e_3\log(\mathcal O_{K_\lambda}^{\times})=\tau_3\mathbf Z_p\)。事实上主单位模 \(1+\lambda^2\mathcal O\) 仅有权一；对数在 \(1+\lambda^2\mathcal O\) 上与指数互逆。由整环的幂基及 \(e_3\zeta_p^j=\omega(j)^3\tau_3\) 知 \(e_3\mathcal O_{K_\lambda}=\tau_3\mathbf Z_p\)，且首两个分次没有权三。局部互反把此格同构到 \(I_p\)，因为全局单位的权三为零。

取带标记的两个整理想
\[
              I_a^p=(b+\zeta_p c),\qquad I_b^p=(a+\zeta_p c).
\]
例如 \(q\mid b+\zeta_p c\) 表示某颗 \(Q\mid q\) 整除该因子。\(q\ne p\) 且 \(b,c\) 在 \(q\) 是单位，因此 \(\zeta_p\equiv-b/c\bmod Q\) 选出完全分裂的 \(q\) 的唯一分支，\(q\nmid b+c\)。因 \(b^p+c^p=-a^p\)，相应 \(I_a\) 中的实际重数为 \(v_q(a)\)。另一侧同理。记 \(A=e_3\operatorname{Art}(I_a),\ B=e_3\operatorname{Art}(I_b)\) 于 \(X_\varnothing\simeq\mathbf Z_p\)。在这个自由格中有
\[
      v_p(A)=v_p(B)=v_p(A-B)=N_3+H-1,\qquad
                     v_p(A+B)=N_3+2H-1 .                             \tag{11}
\]

主元互反把 \(pA\) 表为 \(b+\zeta_p c\) 在 \(p\) 的权三局部 Artin 像的相反数。除去有理标量 \(b\)，有
\[
       e_3\log(1+\zeta_p X)=\tau_3 g(X),\qquad
       g(X)=\sum_{\substack{j\ge1\\p\nmid j}}
                         \frac{(-1)^{j+1}\omega(j)^3}{j}X^j .
\]
代入 \(X=c/b\) 的级数收敛，系数 \(p\) 整，首项为 \(X\)。对 \(pB\) 的同一计算代入 \(Y=c/a\)。由 \(v_p(a+b)=pH-1\) 得 \(X=-Y+O(p^{(p+1)H-1})\)。故 \(g(X)-g(Y)\) 的首项为 \(-2Y\)，而 \(g(X)+g(Y)\) 的首项为 \(-\omega(2)^3Y^2\)。结合 \(I_p\) 的格指数，再除去理想的同一 \(p\) 次方，给出 (11)。

将 \(A\) 和 \(B\) 各按其实际素分解，若每一项的赋值都严格大于 \(N_3+H-1\)，其和无法有 (11) 的精确赋值。因此 (7) 定义的两个侧边指标均满足
\[
       b_a,b_b\le H+N_3-1 .
\]
在已经确定 \(C_2\) 只可能于 \(c\) 检出的分支，第一个使 \(a/b\) 退出 \(L_n/\mathbf Q\) 范数群的层数 \(n_{a/b}\) 遂有
\[
                 2\le n_{a/b}=1+\min(b_a,b_b)\le H+N_3 .              \tag{12}
\]
当 \(p\nmid\operatorname{num}B_{p-3}\)，Herbrand 定理给 \(N_3=0\)，上界即 \(H\)。这个结论在 \(R\ne\varnothing\) 时仍适用于固定的 \(A_n\) 塔。它对 \(D_n\) 的另一个推论是：若 \(n\ge H+N_3+1\) 且 \(n\le n_*\)，则任一提升 \(\chi_n\) 与其另一提升 \(\chi_n+p\psi_n\) 至少有一座不能以 \(a/b\) 为范数，其中 \(\psi_n\) 是固定塔的权三字符模 \(p^n\)。事实上两者若都接受 \(a/b\)，分别取 (3) 在所有 \(q\mid ab\) 的差，将给 \(p\,v_q(a/b)\psi_n(y_q)=0\bmod p^n\)，与 \(\min(b_a,b_b)\le H+N_3-1\) 冲突。

**两个 Bernoulli 例外。** 在 \(p=16843,2124679\)，均有 \(N_3=1\)。为证上界，取 Stickelberger 整元
\[
    (2-\delta_2)\theta=\sum_{p/2<j<p}\delta_j^{-1},\qquad
    \theta=p^{-1}\sum_{j=1}^{p-1}j\delta_j^{-1}.
\]
它消去普通类群，且在权三上的标量是 \(c_3=\sum_{p/2<j<p}\omega(j)^{-3}\)。亦可从每颗完全分裂素的 Jacobi 和的主理想分解得到该消去子：任一理想类均有这种一次素代表，对 Hilbert 类域的普通类应用切博塔廖夫，选取适当的标记即可。\(e_3\mathrm{Cl}(K)\{p\}\) 是 \(X_\varnothing\simeq\mathbf Z_p\) 的商，因而循环。[Jacobi 和的整消去子及字符标量](FERMAT_WEIGHT_THREE_S_UNITS_AND_EXACT_TAME_CONDUCTORS.md)

| \(p\) | \(c_3\bmod p^2\) | \(c_3/p\bmod p\) |
|---:|---:|---:|
| 16843 | 243650838 | 14466 |
| 2124679 | 4059156735920 | 1910480 |

两种整数算法独立计算了表中标量。第一种使用 \(\omega(j)\equiv j^p\bmod p^2\)，逐项取 \(j^{p(p-4)}\) 求和。第二种以模 \(p\) 的原根 \(g=2,3\) 分别遍历 \(j=g^i\bmod p\)，同时对权值作等比递推，公比为 \((g^{-3})^p\bmod p^2\)，仅在 \(2j>p\) 时累加。两颗素上均有 \(v_p(c_3)=1\)，故 \(N_3\le1\)。又因为 \([C_2]\) 全局非零且这两例在 \(p\) 分裂，其根式给非平凡普通权三类域，故 \(N_3=1\)。因此这两个指数在 (12) 中的上界为 \(H+1\)。例如 \(H=3\) 时，在已经认证的 \(37\le p<10^{11}\) 范围，\(a/b\) 在含 \(T'\) 的固定塔中至迟第三层退出，两例外至迟第四层退出。[圆分乘积、辅助素及 Stickelberger 标量的复算程序](verify_third_obstruction_at_coordinate_primes.py) · [Bernoulli 例外与圆分乘积的局部首项](FERMAT_EXPLICIT_CYCLOTOMIC_PRODUCT_FOR_THE_THIRD_OBSTRUCTION.md)

## 8. 所有原始齐次方向在同一层失败

仍令 \(h=H+N_3\)。式 (11) 分别在两个互素的实际坐标中给出一颗见证素，故对于每个 \(j\ge0\) 有
\[
             \Gamma\cap N_{L_{h+j}/\mathbf Q}L_{h+j}^\times
                            \ \subseteq\ \Gamma^{p^{j+1}}.              \tag{13}
\]
事实上，\(x=(a/b)^r(b/c)^s\) 通过 \(a\) 上素必须满足 \(p^{h+j-b_a}\mid r\)，通过 \(b\) 上素必须满足 \(p^{h+j-b_b}\mid s-r\)。两指数均至少为 \(j+1\)，于是 \(p^{j+1}\) 同时整除 \(r,s\)。特别在同一个 \(L_h\) 中，三条原坐标比全部失去范数性。这个上界不需要 \(e=(0,0,1)\)；该等式用于确定第一层的肯定范数 \(a/b\)。

第三个带标记的根理想也有精确深度。取 \(I_c^p=((a+b\zeta)/(1-\zeta))\)，其中 \(\zeta=\zeta_p\)。因 \(p\mid a+b\)，除去 \(1-\zeta\) 后不含野素；每颗温和除素来自非线性余因子，唯一标记处的根理想重数正是 \(v_q(c)\)。令 \(C_0=e_3\operatorname{Art}(I_c)\)，则
\[
                       v_p(C_0)=N_3+pH-2.                              \tag{14}
\]
证明中令 \(u=(a+b)/b,\ v_p(u)=pH-1,\ e=p-1\)。主元等于 \(-b(1-u/(1-\zeta))\)。有
\[
             \frac{e_3((1-\zeta)^{-1})}{e_3\zeta}
                               \equiv \frac1{120}\pmod p .
\]
为直接核对常数，置 \(s=\zeta-1,\ T=\sum_{k=1}^{6}(-1)^{k+1}s^k/k\)。对 \(d\in\{1,\ldots,p-1\}\)，截断形式级数给 \(\delta_dT=dT+O(s^7)\)，且 \(d\equiv\omega(d)\bmod p\)。故投影到权三时，在 \(O(s^4)\) 精度内只保留 \(T^3\) 项，亦可用于最低阶为 \(-1\) 的 Laurent 级数（取逆的误差为 \(O(s^5)\)）。由
\[
   (1-\zeta)^{-1}=-T^{-1}+\tfrac12-T/12+T^3/720+O(s^4),
        \qquad \zeta=1+T+T^2/2+T^3/6+O(s^4)
\]
即得常数，因为两投影之比属 \(\mathbf Q_p\)，而 \(v_p(e_3\zeta)=3/e\)。现在 \(e_3\log(1-u/(1-\zeta))/(e_3\zeta)\) 的一次项赋值恰为 \(pH-1\)。第 \(k\ge2\) 项赋值至少 \(k(pH-1-1/e)-v_p(k)-3/e>pH-1\)。与第 7 节相同，局部惯性像的格指数贡献 \(N_3\)，而 \(I_c^p\) 的 \(p\) 次方贡献 \(-1\)，给出 (14)。这还把 \(b_c\) 的上界 \(N_3+pH-2\) 定位在 \(c\) 的非线性余因子；此前在 \(a+b\) 上强迫的坐标素与这里的见证具有不同支撑。[三个原非线性余因子的标记素与理想](FERMAT_COORDINATE_SPLITTING_IN_ORDINARY_CLASS_GROUPS.md)

## 9. 让同一坐标比成为高层范数所需的最小温和惯性

固定 \(x\in\Gamma,\ n\ge1\)。以下比较所有在 \(K\) 上循环、次数 \(p^n\)、含 \(W_1\) 且对 \(\Delta\) 稳定的扩张；温和分歧素可以另选。其 Galois 群上必为 Teichmüller 权三，因为补群到 \((\mathbf Z/p^n)^\times\) 的素于 \(p\) 阶作用被其模 \(p\) 约化唯一确定。对 \(q\ne p,\ v_q(x)\ne0\)，令 \(\alpha_q=v_p(v_q(x))\)，\(t_q\) 为 (6) 的固定塔 Frobenius 深度。定义
\[
  \mathcal E_n(x)=\{q:t_q+\alpha_q<n\},\qquad
  s_x(n)=\begin{cases}
             n,&\mathcal E_n(x)=\varnothing,\\
             \min_{q\in\mathcal E_n(x)}t_q,&\mathcal E_n(x)\ne\varnothing .
         \end{cases}                                                   \tag{15}
\]
定理采用一个支撑条件：比较的提升在 \(x\) 的全部温和除素上不分歧。下文构造的全部新分歧素都避开 \(pabcV\) 及原来的温和导子。

**定理（本稿推导）。** 在上述支撑条件下，\(s_x(n)=0\) 时无提升能以 \(x\) 为范数。若 \(1\le s=s_x(n)\le n\)，有一个提升 \(U/K\) 满足
\[
   x\in N_{U/K}U^\times,\qquad U\cap W_\infty=W_s .
                                                                         \tag{16}
\]
若 \(s<n\)，其温和分歧支撑可只用一颗有理素 \(\ell\)；置 \(r=n-s\)，可同时要求 \(v_p(\ell-1)=r\)，且 \(\ell\) 在 \(K(\mu_{p^r},a^{1/p^r},b^{1/p^r},c^{1/p^r})\) 完全分裂。若 \(s<n\)，能实现 (16) 的提升中最大的温和惯性阶最小恰为 \(p^{n-s}\)。任一让 \(x\) 成为范数的提升至多与固定塔共有 \(W_s\)，且须有一颗温和素 \(\ell\equiv1\) 或 \(-1\bmod p^{n-s}\)。当 \(s=n\) 时直接取 \(U=W_n\)。在第 6 节的记号下，取相容补群还有
\[
              x\in N_{(T'U)^\Delta/\mathbf Q}((T'U)^\Delta)^\times .
                                                                         \tag{17}
\]

**必要性。** 写 \(U\cap W_\infty=W_j\)。在共同层的生成元选择至多相差单位。若 \(q\in\mathcal E_n(x)\) 且 \(j>t_q\)，则 \(U\) 在 \(q\) 的 Frobenius 仍恰有深度 \(t_q\)。因 \(U\) 在此不分歧，\(x\) 违背赋值范数条件。故 \(j\le s\)。在循环群 \(C_{p^n}\) 中各子群按包含排列，全部温和惯性生成的群就是其中最大的一群；它的不动域只在 \(p\) 分歧，必为固定权三塔的子层，又包含 \(W_j\)，所以它恰是 \(W_j\)。若 \(j<n\)，最大惯性阶恰为 \(p^{n-j}\)。设在 \(\ell\) 达到。惯性是剩余域乘法群的 \(p\) 商，\(\ell\) 次 Frobenius 在上面以 \(\ell\) 乘法作用；其在 \(\Delta\) 的像以 \(\omega(\ell)^3\) 作用。两者模 \(p^{n-j}\) 相同。先模 \(p\) 得 \(\ell^2\equiv1\)，故 \(\omega(\ell)=1\) 或 \(-1\)，再得 \(\ell\equiv\pm1\bmod p^{n-j}\)。

**在一颗辅助素上指定多个完整的 Frobenius 值。** 令 \(r\ge1,\ K_r=\mathbf Q(\mu_{p^r})\)，在 \(\operatorname{Gal}(K_r/\mathbf Q)\) 中取 Teichmüller 补群 \(\Delta\)。令 \(S\) 是不含 \(p\) 的一组有理素。对每个 \(q\in S,\ q^3=1\bmod p\)，选一个 \(Q\mid q\) 于 \(K\) 及任意 \(d_q\in\mathbf Z/p^r\)。则有一颗新的有理素 \(\ell\) 及权三字符 \(\phi:X_{\{\ell\}}\to\mathbf Z/p^r\)，在这些 \(\operatorname{Frob}_Q\) 取指定值，在 \(\ell\) 有满阶惯性，且 \(\ell\) 满足 (16) 后的两个分裂条件。

在 \(K_r\) 取模数 \(\mathfrak m=\prod_{q\in S}\prod_{P\mid q}P\)。每个剩余域内单位的 \(p^r\) 次剩余符号给到 \(\mu_{p^r}\) 的满射。选定 \(\zeta_{p^r}\)，以其指数记符号。在每个指定 \(Q\) 上任选一颗 \(P_q\) 赋值 \(d_q\)，在其他 \(P\mid Q\) 赋值零。沿 \(\Delta\) 共轭用 \(\omega(h)^3d_q\) 延拓。这没有重叠冲突：当剩余次数 \(f=\operatorname{ord}_p(q)\) 整除三时，\(Q\) 的 \(\Delta\) 稳定子阶为 \(f\)，而 \(K_r/\mathbf Q\) 的分解群是由 \(q\) 生成的循环群，包含这个全体素于 \(p\) 阶的 Teichmüller 子群。故它逐个固定每个 \(P\mid Q\)，并在赋值上作用为一。其他轨道取零。该符号数组来自 \((\mathcal O_{K_r}/\mathfrak m)^\times\) 的 \(p\) 主群的纯 \(-2\) 权元素 \(v\)：先任取原像，然后用 \(e_{-2}\) 投影，共轭在符号值 \(\mu_{p^r}\) 上额外作用以 \(\omega(h)\)。

设 \(D=K_r(a^{1/p^r},b^{1/p^r},c^{1/p^r})\)，\(D'=D K_{r+1}\)。在 \(D/K_r\) 中 Galois 群嵌入 \(\mu_{p^r}^3\)，作用纯权一，因为三个被开根数有理。\(K_{r+1}/K_r\) 的群则纯权零，两域在 \(K_r\) 上线性无交。射线类群中 \(v\) 的像 \(g\) 权 \(-2\) 且普通理想类平凡，因此 \(g\) 在射线类域与 \(D'\) 的交上为零。这个交在 \(p\) 不分歧，其权零商亦平凡：若有非零权零商，其子域须为 \(K_{r+1}\)，而该域在 \(p\) 全分歧。因此在 \(D'\) 上指定对 \(D\) 恒等、在 \(K_{r+1}/K_r\) 非平凡的自同构，与 \(g\) 相容。切博塔廖夫定理给具有这一对 Frobenius 的次数一素理想 \(\mathfrak l\)；它可避开预定有限素集。其有理底素 \(\ell\) 在 \(D\) 完全分裂且 \(v_p(\ell-1)=r\)。\(\mathfrak l\) 有模 \(\mathfrak m\) 等于 \(v\) 的生成元 \(\pi\)，因为 \(g\) 正是该剩余主元的射线类。[射线类群主元序列与指定 Frobenius，Milne 第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

将 \([\pi]\in K_r^\times/K_r^{\times p^r}\) 投影到 \(-2\) 权，再开 \(p^r\) 次根；所规定的剩余数组已在该权，故仍保留。在 \(\mathfrak l\) 的赋值是 \(1/(p-1)\bmod p^r\)，因为其 \(\Delta\) 共轭各异。将该 Kummer 字符经 \(\zeta_{p^r}\) 识别为**常系数** \(\mathbf Z/p^r\) 值字符 \(\theta\)，置 \(\phi=\operatorname{Cor}_{K_r/K}\theta\)。余限制与 \(\Delta\) 作用交换，故 \(\phi\) 仍有权三的共轭规律。在指定的 \(Q\) 处，每个 \(K_{r,P}/K_Q\) 不分歧，局部余限制把非分歧字符在 \(\operatorname{Frob}_P\) 的值原样贡献给 \(\operatorname{Frob}_Q\)：经局部互反是把 \(K_Q\) 的一致化元嵌入 \(K_{r,P}\)，在那里赋值仍为一。对 \(P\mid Q\) 求和，恰有指定的那一项。对 \(\ell\) 上的同一 \(Q\)，各 \(P\mid Q\) 完全分裂，只有一个 \(P\) 的投影赋值为单位，其余局部字符在惯性上为零。这是因为 \(\operatorname{Gal}(K_r/K)\) 和 \(\Delta\) 在 \(\mathfrak l\) 的全共轭轨道上无交地给出两个指标。故 \(\phi\) 在 \(\ell\) 确有满阶 \(p^r\) 惯性，此外只可能在 \(p\) 分歧。这个余限制步骤保留全部 \(r\) 位，即使 \(q\) 在 \(K_r/K\) 有非平凡剩余次数也成立。

**构造提升。** 设 \(s<n,\ r=n-s\)，令 \(S\) 为 \(x\) 的温和支撑。以 \(\psi_n\) 表示固定塔的满字符。对 \(\mathcal E_n(x)\) 中的 \(q\)，指定 \(d_q=-\psi_n(\operatorname{Frob}_Q)/p^s\bmod p^r\)，这因 \(t_q\ge s\) 有定义；对 \(S\) 中其他可指定的 \(q\) 取零。取上段的 \(\phi\)，置 \(\chi=\psi_n+p^s\phi\) 于允许 \(p,\ell\) 分歧的权三射线群。它保留 \(W_s\) 及满性，在 \(\mathcal E_n(x)\) 上将 Frobenius 改为零，在 \(S\) 别处保持原值。若 \(q^3\ne1\bmod p\)，两字符都在该处 Frobenius 取零。唯一新的温和分歧素 \(\ell\) 处，\(\psi_n\) 不分歧且 \(x\) 是单位，\(\phi\) 的指数是 \(p^r\) 且 \(x\) 为当地 \(p^r\) 次幂，故 \(\chi_\ell(x)=0\)。在 \(p\) 处有理数的 Artin 像因权三非平凡而为零。其余素不分歧且 \(x\) 为单位。循环 Hasse 范数定理给 (16)。由必要性它恰与固定塔交于 \(W_s\)，且此唯一温和惯性的阶达到下界。最后，一旦 (16) 成立，\(x\) 通过 \(W_1\) 的检验，故也通过第 6 节 \(T'/K\) 的各地检验。合成域当地检验由阿贝尔互反通过，整体外平方仍仅含权 \(2,\ldots,12\)，有理下降给 (17)。

在 \(C_2\) 只可能于 \(c\) 检出的分支，\(x=a/b\) 有 \(s_x(n)\ge1\) 对每个 \(n\) 成立。于是 (13)、(16) 在同一高度对同一原坐标比给出两种结论。自 \(n=H+N_3\) 起，实现肯定范数的域必须在第 \(s_x(n)+1\) 层或更早离开固定塔。若要求这些肯定层组成一座循环 \(\mathbf Z_p\) 塔，每个温和惯性在 \(\mathbf Z_p\) 中均为零，便只能取 \(W_\infty\)，与 (13) 冲突。原方程是否提供这种兼容的范数提升仍待证明。

**同一提升接受的全部坐标比。** 若只要求包含 \(W_1\)，在 \(n>1\) 时取 \(s=1,\ r=n-1\) 应用一次完整字符校正，\(n=1\) 取 \(W_1\)，取 \(S\) 为 \(abc\) 的全部温和素，在每颗 \([C_2]_Q=0\) 的素上都把 Frobenius 改成零，余素保留原值。于是只用同一座 \(U\) 就得到
\[
  \Gamma\cap N_{(T'U)^\Delta/\mathbf Q}((T'U)^\Delta)^\times
     =\{x\in\Gamma:\ p^n\mid v_q(x)\ \text{对所有检出 }[C_2]\text{ 的 }q\mid abc,\ q\ne p\}.
                                                                        \tag{18}
\]
在检测素处任何这样的提升都必须有满阶 Frobenius，所以这是在原坐标支撑不添分歧时可达到的最大范数子群。由单坐标定理，(18) 的齐次坐标范数商至多循环；与 (13) 比较，原关系若能把这个肯定结论移到固定塔的同层，即可导出矛盾。

**允许在坐标素分歧时的下界。** 取消定理的支撑条件，仍有一个对所有肯定提升都成立的界。令 \(b(x)=\min_{q\ne p,\ v_q(x)\ne0}(t_q+\alpha_q)\)，取 \(x=a/b\) 时右侧是 (12) 的 \(n_{a/b}-1\)。若 \(x\) 是任一上述提升 \(U/K\) 的范数，则由范数传递，\(x\) 也是 \(U\cap W_\infty\) 的范数；所以在 \(n>b(x)\) 时两域至多共有 \(W_{b(x)}\)。由温和惯性的群论计算，至少有一颗分歧素满足 \(\ell\equiv\pm1\bmod p^{n-b(x)}\)。因此，对任一预定有限温和支撑 \(S_0\)，使 \(a/b\) 为范数的提升高度至多
\[
      n\ \le\ n_{a/b}-1+
        \max\bigl(\{0\}\cup\{v_p(\ell^2-1):\ell\in S_0\}\bigr).        \tag{19}
\]
这里允许 \(S_0\) 包含全部坐标素、全部 \(V\) 的素和任意其他有限组素。若从原解能在同一有限支撑内证明任意高的肯定提升存在，(19) 即给矛盾，甚至无需先证明不同深度的域组成嵌套。上面的单素构造可以随高度更换外部素，不能保证这一有限支撑条件。

## 10. 允许在坐标素分歧时的完整当地检验

固定 \(x\in\Gamma,\ n>s\ge1\)，置 \(r=n-s\)。对 \(q\ne p,\ v=v_q(x)\ne0\) 且 \(q^3=1\bmod p\)，仍写 \(\alpha_q=v_p(v)\)。若 \(q=1\bmod p\)，令 \(\nu_q=v_p(q-1)\)，并写 \(x=q^v u_q\)。把 \(\bar u_q\in\mathbf F_q^\times\) 相对于任意原根的离散对数记为 \(d\)，令 \(\beta_q=\min(\nu_q,v_p(d))\)。该数与原根无关；若剩余的 \(p\) 主部分平凡，取 \(\beta_q=\nu_q\)。定义
\[
 m_q(r)=\begin{cases}
  \min\bigl(r,\alpha_q,\beta_q+\max(0,r-\nu_q)\bigr),&q=1\bmod p,\\
  \min(r,\alpha_q),&\operatorname{ord}_p(q)=3 .
 \end{cases}
\]
则存在包含 \(W_s\) 的权三循环 \(p^n\) 扩张 \(U/K\)，使 \(x\) 为其范数，**当且仅当**
\[
                 t_q+\alpha_q\ \ge\ s+m_q(r)
     \qquad(q\mid x,\ q\ne p,\ q^3=1\bmod p).                         \tag{20}
\]
这里 \(q\mid x\) 表示 \(v_q(x)\ne0\)。除这些坐标素与 \(p\) 外，只需另加一颗满足 \(v_p(\ell-1)=r\) 的外素。若要求 \(x\) 是 \((T'U)^\Delta/\mathbf Q\) 的范数，结论相同。

**必要性。** 归一化该提升的满字符 \(\chi\)，使它模 \(p^s\) 与固定字符 \(\psi_n\) 相同，则 \(\chi=\psi_n+p^s\phi\)，其中 \(\phi\) 是模 \(p^r\) 的权三字符。于 \(q=1\bmod p\)，完成 \(K_Q=\mathbf Q_q\)。模 \(p^r\) 的当地字符可在一致化元上任意赋值，在剩余单位群生成元上可赋任意 \(p^{\max(0,r-\nu_q)}\) 倍的值。因此可取的 \(\phi_Q(x)\) 恰为理想 \(p^{m_q(r)}(\mathbf Z/p^r)\)。于剩余次数三的素，分解群在权三目标上平凡，在温和惯性上却按 \(q\) 作用，两者模 \(p\) 即不同，故 \(\phi_Q\) 只能不分歧；于是其在 \(x\) 上取值的理想亦如式。再用 \(\psi_{n,Q}(x)=v\,\psi_n(\operatorname{Frob}_Q)\)，令 \(\chi_Q(x)=0\)，即得 (20)。在 \(q^3\ne1\bmod p\) 处，有理元固定于分解群而目标角色非平凡，取值自动为零。

**充分性。** 由 (20)，在每个指定 \(Q\) 可选上述当地字符，使 \(p^s\phi_Q(x)=-\psi_{n,Q}(x)\)；共轭地方按权三延拓。以下证明可把它们同时整体化。对于 \(q=1\bmod p\) 及 \(P\mid Q\) 于 \(K_r=\mathbf Q(\mu_{p^r})\)，未分歧次为 \(p^{(r-\nu_q)_+}\)。每个 \(\mathbf Z/p^r\) 值的 \(\mathbf Q_q^\times\) 字符都可延拓为 \(K_{r,P}^\times\) 上的同阶数上界的字符。一致化元相同；若 \(\nu_q\ge r\)，两个当地域相同；若 \(\nu_q<r\)，较大剩余域的单位 \(p\) 主群阶恰为 \(p^r\)，原群是其中阶 \(p^{\nu_q}\) 的唯一子群。原生成元的字符值必被 \(p^{r-\nu_q}\) 整除，故可以延拓。局部主单位为 pro-\(q\) 群，字符取零即可。在剩余次数三处所需的字符不分歧，同样可通过统一一致化元延拓。每个 \(Q\) 只选一支延拓，其他 \(P\mid Q\) 取零，沿 \(\Delta\) 延拓全部数据。次数三稳定子固定该不分歧字符，因而选择相容。经局部 Kummer 对偶，这些字符给 \(K_{r,P}^\times/K_{r,P}^{\times p^r}\) 中一组纯 \(-2\) 权当地类。

用 \(z\in K_r^\times\) 弱逼近全部这些当地类，记 \(\mathfrak b\) 为 \((z)\) 去掉指定坐标素后的理想，\(\mathfrak m\) 为这些指定素的无重乘积。取整数群环中的 \(E\)，模充分高的 \(p\) 幂等于 \(e_{-2}\)，同时其各系数被射线类群素于 \(p\) 部分的指数整除；中国剩余定理给出这样的系数。精度取到同时覆盖 \(p^r\) 和射线类群 \(p\) 部分的指数。于是 \(z^E\) 保留指定的全部当地类，\(\mathfrak b^E\) 的射线类纯 \(-2\) 权、阶为 \(p\) 幂。第 9 节的同一切博塔廖夫构造给一颗 \(\mathfrak l\) 代表此射线类，其有理底素 \(\ell\) 在 \(D\) 分裂且 \(v_p(\ell-1)=r\)。故可取 \(\eta\equiv1\bmod\mathfrak m\)，使 \((\eta)=\mathfrak l(\mathfrak b^E)^{-1}\)。在每颗指定地方 \(\eta\) 为主单位，可开 \(p^r\) 次根；\(\pi=z^E\eta\) 保留所需当地类，且在指定坐标素外其理想仅为 \(\mathfrak l\)。现在对 \(\pi\) 的幂类再作 \(-2\) 权投影、开根并作常系数余限制，正如第 9 节，得到具有指定全部当地字符的整体 \(\phi\)。\(\chi=\psi_n+p^s\phi\) 的新外素因 \(x\) 为当地 \(p^r\) 次幂而通过检验，其他地方照 (16)。从 \(U\) 到 (17) 的论证只用 \(x\) 已在 \(W_1/K\) 及 \(T'/K\) 为当地范数，故依然成立。

**任意高度的判据。** 若某颗 \(q\mid x,\ q\ne p\) 检出 \([C_2]\)，则任意含 \(W_1\) 的权三循环 \(p^n\) 提升使 \(x\) 为范数，都有
\[
 n\le
 \begin{cases}
      \alpha_q+\nu_q,&q=1\bmod p,\\
      \alpha_q,&\operatorname{ord}_p(q)=3 .
 \end{cases}                                                        \tag{21}
\]
直接看局部分解也可得此界。模 \(p\) 的未分歧 Frobenius 非零，故高层分解群为整个 \(C_{p^n}\)；在完全分裂的 \(q\) 处，温和惯性至多有阶 \(p^{\nu_q}\)，而剩余次数须整除 \(v_q(x)\)。在剩余次数三处惯性全零。这给 (21)，并且提升即使在其他任何素分歧也受此界约束。反之，若 \(x\) 的温和支撑没有检测素，(18) 给每个 \(n\) 一座使 \(x\) 为范数的提升。因此在允许各深度分别选择域、允许原坐标素分歧的条件下，**一个齐次坐标比能在任意高度成为范数，当且仅当其温和支撑避开全部检测素**。对于 \(p=16843,2124679\) 的已知 \(q\mid c\) 单素证书，两者均有 \(\nu_q=1\)，故 \(x=b/c\) 的所有提升高度至多 \(v_p(v_q(c))+1\)。同时 \(a/b\) 在每个高度均可找到肯定提升；(19) 说明这些提升需要随高度引入新的温和素。

事实上可由同一数据求出**所有可能提升中的最大高度**。对每颗检出 \([C_2]\) 的 \(q\mid x,\ q\ne p\)，令
\[
 M_q(x)=\begin{cases}
  \alpha_q+\nu_q-\beta_q,&q=1\bmod p,\ \alpha_q>\beta_q,\\
  \alpha_q,&\text{其余情形}.
 \end{cases}
 \qquad M(x)=\min_q M_q(x),\quad\min\varnothing=\infty.               \tag{22}
\]
则 (17) 所列肯定提升存在的高度恰为 \(1\le n\le M(x)\)。对于 \(n=1\)，这是 \(W_1\) 的未分歧赋值判据。对于 \(n>1\) 在 (20) 取 \(s=1\)：\(t_q\ge1\) 的素自动通过；\(t_q=0\) 且剩余次数三的素要求 \(n\le\alpha_q\)。在 \(q=1\bmod p,\ t_q=0\) 的地方，\(n\le\alpha_q\) 总通过。若 \(n>\alpha_q\)，不等式化为 \(\alpha_q\ge1+\beta_q+\max(0,n-1-\nu_q)\)，这恰为 \(\alpha_q>\beta_q\) 且 \(n\le\alpha_q+\nu_q-\beta_q\)。这给 (22)。特别在两例 \(\nu_q=1\) 的指定素上，超过 \(\alpha_q\) 的那一层还要求 \(\alpha_q\ge1\) 且 \(\bar u_q\) 不是 \(\mathbf F_q^\times\) 中的 \(p\) 次幂。这个单位取自同一有理数 \(x\) 去掉其 \(q\) 幂后的实际剩余。

给定温和支撑后，可用一座有限射线类群的初等因子求出全部提升中的最高范数层。对于原坐标及 \(V\) 的支撑，带标记的两边主元还消去一整组温和读值；所有底域单位的同时开根正规闭包在非平凡纯权上只提供被 \(p\) 杀掉的阿贝尔商。[固定素集的充要判据及野素界](FERMAT_FIXED_TAME_SUPPORT_FOR_THE_COORDINATE_NORM.md)
