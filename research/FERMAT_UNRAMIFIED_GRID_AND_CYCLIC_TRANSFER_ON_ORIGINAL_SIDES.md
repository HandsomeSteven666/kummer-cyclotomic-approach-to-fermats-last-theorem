# 原侧素的循环扩张与圆分域范数原像的首个非零系数

后续的 (5)、(13) 给出了本稿两侧范数乘积在原素上达到各个有限局部幂次的充要条件。(25)、(30) 又把同一非零整数剩余联系到中间行的原根理想、余因子和整数指定的上层分支，适用于每个 \(h\ge3\)。[支撑判据及中间两理想的精确读数](FERMAT_LOCAL_POWERS_IN_FIXED_CYCLOTOMIC_NORM_FIBRES.md)

设 \(p\ge11\) 为素数，\(d^p+f^p+c^p=0\) 为假想的本原非零整数解，\(p\mid c\)，\(h=v_p(c)\ge3\)。可交换 \(d,f\) 使用以下结果。记
\[
 K=\mathbb Q(\xi),\quad F=\mathbb Q(\eta),\quad
 \eta^p=\xi=\zeta_p,\quad W^p=-c/d,\quad M=F(W),\quad
 Y=\eta W,\quad E=K(Y).
\]
本稿对 \(p\nmid h\)、\(d\notin\mathbb Q^{\times p}\) 给出 \(E\) 上一个阶恰为 \(p^2\) 的循环字符。它在 \(p\) 完全分裂，在原侧根理想的**每颗标记素的每个分支**重现权一塔第二层的值。它的共轭差由 \(K\) 上普通类群的一个显式字符给出。深度 \(h=3\) 时两项假设都自动成立。

在 \(h=3\) 时，另有一个完全在固定圆分域 \(F\) 中的结论。对原线性因子构成的同一指定范数 \(P\)，只使用原素的范数原像一定存在。其在 \(\pi=1-\eta\) 的权一局部幂类中，第一个非零系数精确为第 \(3p-2\) 位的 \((c/p^3)/d\)。若改取在 \(p\) 处可开根的原像，式 (20) 指出其分母必须包含哪类额外素。

## 1. 原整数给出的理想与扩张

取带符号整数根 \(m_d^p=d+c,\ m_f^p=f+c,\ n^p=p(d+f)\)，并写
\[
 A_k=d+\xi^k c,\quad (A_1)=J_d^p,\quad
 B=d+f+\xi(f+c)=A_1+(1+\xi)f,\quad (B)=J_dH_d.                    \tag{1}
\]
对 \(k\ne0\bmod p\)，\((A_k)\) 均为 \(p\) 次理想幂，\(A_0=m_d^p\)。原侧理想 \(J_d\) 在每个 \(q\mid NJ_d=|f/m_d|\) 上仅取标记 \(\xi=z=-d/c\bmod q\) 的一颗素 \(\mathfrak q\)，重数 \(w_q=v_q(f)\)。这样的 \(q\equiv1\bmod p^2\)，且 \(c\equiv m_f^p,\ d\equiv-zm_f^p\) 均为剩余 \(p\) 次幂。选 \(\theta^p=z\) 可得 \((-n/(m_f\theta))^p=p\bmod q\)。坐标在 \(p\) 处满足 \(d,f\in\mathbb Q_p^{\times p^3}\)、\(v_p(d+f)=ph-1\)。在 \(h=3\)，另一侧 \(J_f\) 有一颗重数素于 \(p\) 的素，其重数等于 \(d\) 的相应素因子重数，故 \(d\) 非有理 \(p\) 次幂。[原侧输入及带重数的式 (3)–(6d)](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md) · [坐标在 \(p\) 的深度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

以下假设 \(p\nmid h\)、\(d\notin\mathbb Q^{\times p}\)。局部群 \(K_\lambda^\times/K_\lambda^{\times p}\) 中，\([-c/d]\) 的整赋值为 \(h(p-1)\not\equiv0\bmod p\)，\([\xi]\) 为非零单位类。故两类局部独立、整体也独立。用 \(\nu W=\xi W,\ \nu\eta=\eta,\ \sigma W=W,\ \sigma\eta=\xi\eta\) 生成 \(\operatorname{Gal}(M/K)\simeq C_p^2\)。写 \(s=\sigma\nu^{-1}\)，则 \(E=M^{\langle s\rangle}\)。\(M/K\) 在 \(p\) 处全分歧。确实，每个次数 \(p\) 子域或含赋值非 \(p\) 倍的开根，或为全分歧的 \(F/K\)。惯性的商若非平凡，必有一个不分歧次数 \(p\) 子域。特别地，\(E\) 只有一个 \(p\) 上素，\(M/E\) 在此全分歧，在所有其他有限素处不分歧，后者也由 \(M=EF\) 得到。

## 2. 在 \(p\) 分裂的不分歧类

置 \(g_k=1-\eta^kW\)，下标取模 \(p^2\)。有
\[
 \prod_{k\bmod p^2}g_k=1-W^{p^2}=(-f/d)^p,\qquad
 \prod_{i=0}^{p-1}\nu^i g_k=1+\xi^k c/d=:P_k.                     \tag{2}
\]
对 \(0\le k<p\) 记 \(E_k=K(\eta^kW)\)。在 \(E_k\) 内，\(V_{k,j}=g_k^{(\nu-1)^j}\) 对 \(j\ge1\) 有 \(p\) 次理想幂。事实上在 \(p\) 外，当 \(W\) 为单位，\(g_k\) 的 \(p\) 个 \(\nu\) 共轭中至多一项有零点，其赋值由 \(P_k=A_k/d\) 决定。零点处 \(d\) 为单位，(1) 保证其重数被 \(p\) 整除。\(W\) 有极点时各因子极点等重，群环指数的系数和为零。\(W\) 有零点时各因子都是单位。这里对 \(W\) 的赋值可在上方域检查，共轭因子及 \(P_k\) 均在 \(E_k\)，对于零点的重数直接在 \(E_k\) 使用 (2)。

用 \(v_p(p)=1\) 规范化，\(v_p(\eta^k W)=h/p>1/(p-1)\)。对数与指数在此互逆，且
\[
 \log V_{k,j}
   =-\sum_{n\ge1,\ p\nmid n}\frac{(\eta^kW)^n(\xi^n-1)^j}{n},
 \qquad v_p(\log V_{k,j})=h/p+j/(p-1).                              \tag{3}
\]
首项唯一达到最低赋值。当右端严格大于 \(p/(p-1)\)，可将对数除以 \(p\) 后取指数，得到当地 \(p\) 次根。非 \(p\) 素处用赋值准则，故这些根式在所有有限素处不分歧，且在 \(p\) 完全分裂。\(E_k\) 均为全虚域。[一条未扭曲的比值根线及其局部计算](SECOND_CASE_SIDE_RATIO_CLASS_MODULE.md)

取最大的整数 \(0\le r\le p-2\) 使 \(h(p-1)>p(r+1)\)。对 \(3\le h<p\) 有 \(r=h-2\)。将 \(E_k\) 的根式送入 \(M^\times/M^{\times p}\)，用加法写类
\[
 X_{k,u}=(\nu-1)^{p-1-u}[g_k]\quad(0\le u\le r),\qquad
 X_{k,0}=[P_k].
\]
末式用 \((\nu-1)^{p-1}=\sum_{i=0}^{p-1}\nu^i\) 于模 \(p\) 群环。将 \(k\mapsto[P_k]\) 在 \(\mathbb F_p\) 插值为 \(\sum_{t=0}^{p-2}v_t k^t\)，并记 \(S=\{t:v_t\ne0\}\)。次数至多 \(p-2\)，因 \(\prod_k P_k=(-f/d)^p\)（此处 \(k\bmod p\)）。\(v_0=[P_0]=-[d]\ne0\)。确实，\(K\) 的根式在 \(M\) 变成 \(p\) 次幂的核为 \(\langle[\xi],[-c/d]\rangle\)；\(p\) 处赋值先消去第二项，再在 \(d\) 的一颗重数非 \(p\) 倍的有理素处取赋值。提升 \(\delta\in\Delta=\mathbb F_p^\times\) 使其固定 \(W\)，在 \(\eta\) 上作用为 Teichmüller 幂。由 \(\delta P_k=P_{\delta k}\)，非零的 \(v_t\) 权重两两不同，线性独立。

若 \(\rho(0)=0,\ \rho(n)=1+((n-1)\bmod(p-1))\) 对 \(n>0\)，则
\[
 \dim_{\mathbb F_p}
 \frac{\operatorname{Cl}(M)}
 {\operatorname{Cl}(M)^p\langle[\mathfrak P]:\mathfrak P\mid p\rangle}
 \ \ge\ \sum_{u=0}^{r}
 \left|\{\rho(t+i):t\in S,\ 0\le i\le u\}\right|
 \ \ge\ (r+1)(r+2)/2.                                                \tag{4}
\]
为证维数，对第 \(u\) 层同时施以 \((\sigma-1)^i(\nu-1)^{u-i}\)，\(0\le i\le u\)。在 \(g_k\) 的轨道上 \(\sigma=\nu^k\)，且 \((\nu-1)^p=0\)，所以所得列为 \((k^i[P_k])_{i=0}^u\)；此前所有层都映为零。展开插值后，各列为以 \(k\) 为变量的向量值多项式。不同约化次数的系数由互不相交的基向量 \(e_i\otimes v_t\) 组成，故独立。次数 \(0,\ldots,p-1\) 的单项式在 \(\mathbb F_p\) 上也是独立函数。如此逐层相加得到第一个下界，而 \(0\in S\) 给出第二个。最后用 Kummer 对偶及 Hilbert 类域将根式维数转为所列的类群商。[类域互反与 Hilbert 类域](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 把圆分单位的非零符号移到普通类群

对 \(j\in\mathbb F_p^\times\) 写 \(\widehat j=j^p\bmod p^2\)，并取
\[
 b=\prod_{j=1}^{p-1}(1-\eta^{\widehat j}Y),\quad b_i=s^i b,\quad
 Z=\prod_{i=0}^{p-1}b_i^{\,p-1-i},\quad
 C=N_{M/E}b=\Phi_p(Y^p)=\frac{(-f/d)^p}{1-Y^p}.                    \tag{5}
\]
这里 \(\Phi_p(X)=1+X+\cdots+X^{p-1}\)。同样 \(N_{M/F}b_i=C\)，且 \(sZ/Z=C/b^p\)。在 \(M^\times/M^{\times p}\) 有 \([Z]=(s-1)^{p-2}[b]\)。对一个 \(j\) 因子，\(s\) 的作用恰等于 \(\nu^j\)，该因子是某个 \(\nu^a g_k\)，其中 \(k=1+j\bmod p\)。展开 \((\nu^j-1)^{p-2}\) 后只剩 \((\nu-1)^{p-2},(\nu-1)^{p-1}\) 两项。因此 \([Z]\) 为第 2 节各线上的不分歧类之和，在 \(p\) 完全分裂；各 \(j\) 的加数本身就在对应的 \(E_{1+j}\) 上有此性质。

在原标记 \(\mathfrak q\mid J_d\)，\(Y^p=-\xi c/d\equiv1\)，而 \(\eta^p\equiv z\)。故 \(\mathfrak q\) 在 \(M/K\) 完全分裂。先选 \(Y\equiv1\) 的 \(E\) 素，再任取其上的 \(M\) 素，即 \(\eta=\theta,\ \theta^p=z\)。记 \([t]_{\mathfrak Q}\in\mathbb F_p\) 由 \(z^{[t]_{\mathfrak Q}}=t^{(q-1)/p}\bmod\mathfrak Q\) 定义。此处 (5) 逐项回到上一稿的圆分乘积，归一化因子的指数 \(p(p-1)/2\) 是 \(p\) 倍。对 \(h=3\) 因而有
\[
 \sum_{q\mid NJ_d} w_q[Z]_{\mathfrak Q_q}
       =(c/p^3)/d\ne0\quad\text{于 }\mathbb F_p .                   \tag{6}
\]
这为保持原重数的理想 \(\prod_q\mathfrak Q_q^{w_q}\) 指出一个普通不分歧字符，故其类在 (4) 的商中非零。选择另一 \(\theta\) 不影响 (6)，因为 \(sZ/Z=C/b^p\) 且 \(C\equiv p\) 是剩余 \(p\) 次幂。[原单位的加权等式 (14)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

还有一个逐素结论。在 \(Y=1\) 的每颗所选素处，\(j\) 与 \(-j\) 两项的加法符号相同。对 \(x_i=\theta^{\widehat j(1+p)^i}\) 用 \(1-x_i^{-1}=-x_i^{-1}(1-x_i)\)；额外单位根的指数模 \(p\) 是 \(-j\sum_i(p-1-i)=0\)，其余相位属于 \(\mu_p\subset\mathbb F_q^{\times p}\)。从 (6) 可选同一颗 \(q\)，其 \(p\nmid w_q\)，且至少有一对 \(j,-j\) 的符号同时非零。这在两个不同的次数 \(p\) 子域 \(E_{1+j},E_{1-j}\) 的普通类群上都检出了同一颗有理素。两个域不同由第 1 节的根式独立性保证。分别先对 \(q\) 加权求和，也至少有一对的两项总和各自非零。

## 4. 阶 \(p^2\) 的循环字符及其导子

\(C\) 在 \(M\) 非 \(p\) 次幂。确实 \(1-Y^p=1+\xi c/d\) 在 \(p\) 的赋值为零，若其类在 \(K\) 属于 \(\langle[\xi],[-c/d]\rangle\)，先由 \(p\) 处赋值消去第二项。在 \(d\) 的一颗重数非 \(p\) 倍的素处，\(d+\xi c\) 为单位，分母 \(d\) 又给出矛盾。置
\[
 D=\frac{1-\xi^2Y^p}{1-\xi Y^p}=\frac{A_3}{A_2},\qquad
 G=-\frac{dB}{fD},\qquad
 \mathcal A=CZ^pG^p=\frac{B^p}{1-Y^p}\left(\frac ZD\right)^p.       \tag{7}
\]
取 \(t^{p^2}=CZ^p,\ u=t^p/Z\)，则 \(u^p=C\)。在 \(M(t)\) 提升 \(s\) 为 \(s(t)=tu/b\)，由 (5) 可知它固定 \(u\)，且 \(s^p(t)=t\)。与 \(V(t)=\eta t,\ V|_M=1\) 比较，\(V(u)=\xi u,\ s(\eta)=\eta\xi\)，故 \(sV=Vs\)。因为 \(C\) 非 \(p\) 次幂，\(V\) 的阶为 \(p^2\)，于是 \(M(t)/E\) 的群是 \(C_{p^2}\times C_p\)。令 \(\Phi^0(V)=1,\ \Phi^0(s)=0\)，并加入 \(p\chi_G\)，其中 \(\chi_G\) 是按 \(\xi\) 取坐标的 Kummer 字符。这在 \(M\) 上给出按 \(\eta\) 取坐标的 \(p^2\) 次根式 \(\mathcal A\)。

在 \(M\) 的 \(p\) 进完备化，\(1-Y^p=1+\xi c/d\) 为 \(p^2\) 次幂，由 \(h-2>1/(p-1)\) 可知。\(B=\xi m_f^p(1+(d+f)/(\xi m_f^p))\) 为 \(p\) 次幂，因 \(\eta^p=\xi\) 且括号足够深。\(D\) 属于 \(1+p^hO_{K_\lambda}\)，\(Z\) 由第 3 节局部为 \(p\) 次幂。因此 (7) 是当地 \(p^2\) 次幂。所得 \(E\) 字符在唯一 \(p\) 上素的局部限制经 \(\operatorname{Gal}(M/E)\) 分解。扣去唯一一个经 \(\operatorname{Gal}(M/E)\) 分解且有此局部值的整体字符，得到 \(\Phi_d:G_E\to\mathbb Z/p^2\)。它在 \(p\) 完全分裂，在 \(M\) 上仍由 (7) 给出。其模 \(p\) 约化是 \(E\) 上的 \(\chi_C\)，因为构造中的 \(s\) 固定 \(u\)。

对任何 \(\mathfrak P\nmid p\) 处的标准整赋值，其分歧判据为
\[
 \Phi_d\ \text{在 }\mathfrak P\text{ 分歧}
 \quad\Longleftrightarrow\quad
 v_{\mathfrak P}(H_d\mathcal O_E)+v_{\mathfrak P}(d)/p
                   \not\equiv0\pmod p.                              \tag{8}
\]
在 \(d\) 的素上，\(p\,v_{\mathfrak P}(Y)=-v_{\mathfrak P}(d)\)。在 \(M\) 上，\(Z,D\) 的赋值都被 \(p\) 整除，(1) 给 \((B)^p/(1-Y^p)=(d)H_d^p\) 的分式理想等式。\(M/E\) 在 \(p\) 外不分歧，局部含 \(\mu_{p^2}\) 的 \(M\) 中可用 Kummer 赋值读取惯性。故 (8) 成立，每个非平凡惯性群阶恰为 \(p\)。特别地，\(\Phi_d\bmod p\) 处处不分歧。

所有可能的温分歧有理素 \(\ell\mid d\,NH_d\) 均避开上一稿式 (19) 的额外素。在 \(H_d\) 的标记上 \((-n/m_f)^p=p\xi\)。若 \(\ell\mid d\)，则 \(z'=-f/c\bmod\ell\) 满足 \((z')^p=1\)，且 \((-n/m_d)^p=pz'\bmod\ell\)。当 \(\ell\equiv1\bmod p^2\) 时，\(\mu_p\) 内每项均可在有理剩余域开根，故 \(p\) 也是 \(\ell\) 处的 \(p\) 次幂。[额外素的精确条件 (19)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

## 5. 每个分支的 Frobenius 与有理重数

\(\mathfrak q\mid J_d\) 在 \(E\) 上的 \(p\) 个素记为 \(\mathfrak q_l\)，取 \(Y\equiv z^l\)，\(l\in\mathbb F_p\)。由 (1)，\(B/f\equiv1+z\bmod\mathfrak q\)，而 \(D\equiv(1-z^2)/(1-z)=1+z\)，所以 \(G\equiv-d\) 为剩余 \(p\) 次幂。\(C=\Phi_p(Y^p)\equiv p\)，由 \(\mathcal A=C(ZG)^p\) 可用单位直接计算 Frobenius。定向与权一塔相同，有
\[
 \boxed{\quad \Phi_d(\mathfrak q_l)=c_2(\mathfrak q)
        \quad\text{于 }\mathbb Z/p^2,\qquad 0\le l<p.\quad}         \tag{9}
\]
在 \(l=0\)，两边皆为 \(p\) 倍，将其除以 \(p\) 后用 \(z\) 取幂，即得 \(p^{(q-1)/p^2} Z(1)^{(q-1)/p}\)；这里 \(Z(1)\) 表示 (5) 在 \(Y=1,\ \eta=\theta\) 的有限域值。这正是权一塔公式 (3)。一般 \(l\) 时，第 \(j\) 项的序列 \(1-\theta^{\widehat j(1+p)^i}\) 被平移 \(l/j\) 位。把加权乘积平移一位，其商为序列总积除以首项的 \(p\) 次幂。故符号总差为 \(l\sum_{j\ne0}j^{-1}[1-z^j]_{\mathfrak q}\)。\(j,-j\) 配对后为零，因为 \(-z^{-j}\) 是 \(p\) 次幂。这证明 (9)，也说明式 (6) 的各 **整项** \(Z\) 读数对任意分支相同。[第二层的有限域坐标与方向，式 (3)](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md)

特别地，若 \(\min_q v_p(w_q)=h-3\)，则任意选择每颗素的一个分支，均有
\[
 \sum_q \frac{w_q}{p^{h-3}}\Phi_d(\mathfrak q_{l(q)})
          =p\,\frac{c/p^h}{d}\pmod{p^2}.                            \tag{10}
\]
这取自同一批原素及原重数的权一等式 (6)。在 \(h=3\) 自动适用，右端非零，两侧原根理想各得到一个精确阶 \(p^2\) 的字符。

## 6. 共轭差与向圆分域的传递

用 \(G\) 作用于系数的方向搬运字符，即 \((\nu\Phi)(g)=\Phi(\nu^{-1}g\nu)\)。这里 \(\nu\) 固定 \(\eta\)。取整数 \(\bar j\equiv j^{-1}\bmod p\)，置
\[
 D_*=\prod_{j=1}^{(p-1)/2}
       \left(\frac{1-\xi^jY^p}{1-\xi^{-j}Y^p}\right)^{\bar j}
     =\prod_{j=1}^{(p-1)/2}
       \left(\frac{A_{1+j}}{A_{1-j}}\right)^{\bar j}\in K.
\]
它的赋值均为 \(p\) 倍，在 \(p\) 局部为 \(p\) 次幂。共轭差满足
\[
                   \nu\Phi_d-\Phi_d=p\,\chi_{D_*}|_E.               \tag{11}
\]
在 \(M\) 上由 (7) 只须计算 \(\nu Z/Z\) 的模 \(p\) 类。将第 \(j\) 项的序列平移 \(1/j\) 位，如第 5 节，它给出 \(j^{-1}[1-\xi^jY^p]\)。配对并在模 \(p\) 改写指数即得 \(D_*\)。等式两侧在 \(E\) 的唯一 \(p\) 上素均分裂，它们的差经 \(M/E\) 分解，而该扩张在此全分歧，因此整体相等。

再在 **\(K\) 自身** 插值 \([A_k]=\sum_{m=1}^{p-2}a_m k^m\)。常项为零由 \(A_0=m_d^p\) 得到，最高可能次数为 \(p-2\) 由 \(\prod_k A_k=(-f)^p\) 得到。于是
\[
 [D_*]=\sum_{j\ne0}j^{-1}[A_{1+j}]
       =-\sum_{m=1}^{p-2}m\,a_m,\qquad
 \langle\Delta[D_*]\rangle_{\mathbb F_p}
       =\langle[A_k]:k\bmod p\rangle_{\mathbb F_p}.                 \tag{12}
\]
展开 \((1+j)^m\)，在 \(\mathbb F_p^\times\) 上求和只留下二项展开的一次项。各 \(a_m\) 为互异权重的分量，且 \(m\) 均为模 \(p\) 单位，给出第二式。该空间中的类全部在 \(p\) 局部平凡，因为 \(A_k=d(1+\xi^k c/d)\) 且 \(d\in\mathbb Q_p^{\times p^3}\)。故限制到 \(E\) 后仍是单射，第 1 节中 \(E/K\) 的开根类在 \(p\) 的赋值非 \(p\) 倍。

这给出一个下降判据。若全部 \(A_k\in K^{\times p}\)，则 \(\Phi_d\) 的循环扩张在 \(K\) 上正规。其 Galois 群中，阶 \(p^2\) 的核由 (11) 得到中心性，\(p\) 上的分解群同构于 \(\operatorname{Gal}(E/K)\)，因为上层在 \(p\) 分裂。于是该群为 \(C_{p^2}\times C_p\)，\(\Phi_d\) 可延为 \(K\) 上在 \(p\) 分裂的字符。若有一个 \(A_k\) 非 \(p\) 次幂，则 (11) 非零，\(\Phi_d\) 自身不能延到 \(K\)。此时正规闭包在 \(E\) 上的字符群由 \(\Phi_d,p\chi_{D_*}\) 生成，类型 \(C_{p^2}\times C_p\)。二者的阶 \(p\) 方向独立，因为在 \(M\) 上 \([C]=-[P_1]\) 有非零平凡权重 \([d]\)，而 \([D_*]\) 仅有非平凡权重。后一类在 \(M\) 仍非零，由其在 \(p\) 局部平凡和第 1 节的局部独立性即知。正规闭包在 \(K\) 上的群因此为非交换的 \((C_{p^2}\times C_p)\rtimes C_p\)，仍由 \(p\) 上的分解群提供截面。

最后直接计算送回 \(F\) 的余限制。由 (5)，\(N_{M/F} Z=C^{p(p-1)/2}\)，而 \(B,D,1-Y^p\in K\)，故
\[
 N_{M/F}\mathcal A\equiv(1-Y^p)^{-p}\pmod{F^{\times p^2}}.         \tag{13}
\]
在含 \(\mu_{p^2}\) 的域上，这是 \(\operatorname{cor}_{M/F}(\Phi_d|_M)\) 的 Kummer 代表，阶至多为 \(p\)，作为 \(\mathbb Z/p^2\) 值字符的模 \(p\) 约化为零。故再向 \(L=F^\Delta\) 取投影也不能得到旧稿的 \(\Theta_d\) 提升。旧判据要求在 \(L\) 上保留原标记素的非零模 \(p\) 惯性，(9) 在 \(E\) 上保留的是同一颗素的第二层 Frobenius。即使 (11) 允许直接延到 \(K\)，在这些完全分裂的原标记素上，延伸的惯性仍为零。如何从整数解保留旧判据所需的惯性，或用 (8)、(11) 的约束直接制造矛盾，仍是第二情形的缺口。[实子域上不等系数的提升障碍 (18)–(20)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

## 7. 把分歧限制到单个余因子，仍保留原侧的非零值

在同一个 \(E\) 加入未扭曲因子的贡献。写
\[
 b'_i=1-\xi^{-i}W,\qquad Z_0=\prod_{i=0}^{p-1}(b'_i)^{p-1-i},
 \qquad \prod_i b'_i=P_0=m_d^p/d .
\]
由于 \(s b'_i=b'_{i+1}\)，第 4 节的直接积证明可将 \(b,C,Z\) 换为 \(b'_0,P_0,Z_0\)。加入 \(p\chi_{1/m_d}\)，并扣除在 \(p\) 的唯一圆分项，得到 \(E\) 上的 \(\Psi_0\)。它在 \(M\) 上的代表为 \(d^{-1} Z_0^p\)。这里 \(d\) 在 \(p\) 是局部 \(p^2\) 次幂，\(Z_0\) 的类由 \((\nu^{-1}-1)^{p-2}[g_0]\) 给出，故可以作同样的局部修正。在 \(E\) 上 \(\Psi_0\bmod p=\chi_{d^{-1}}\)。又 \(\nu b'_i=b'_{i-1}\)，故 \(\nu Z_0/Z_0\equiv P_0^{-1}\equiv d\bmod M^{\times p}\)。如 (11) 在 \(p\) 归一化，得到 \(\nu\Psi_0-\Psi_0=p\chi_d|_E\)。

置 \(\Upsilon_d=\Phi_d+\Psi_0\)。两项在 \(d\) 的素上惯性相消，其余温分歧完全由原余因子决定。具体为
\[
 \begin{aligned}
 \Upsilon_d|_M&\ \longleftrightarrow\
       \frac{B^p}{A_1}\left(\frac{Z Z_0}{D}\right)^p,\\
 \Upsilon_d\bmod p&=\chi_{A_1^{-1}}|_E,\qquad
 \nu\Upsilon_d-\Upsilon_d=p\chi_{dD_*}|_E,\\
 \mathfrak P\nmid p\ \text{分歧}
     &\quad\Longleftrightarrow\quad
            p\nmid v_{\mathfrak P}(H_d\mathcal O_E).
 \end{aligned}                                                       \tag{14}
\]
它在 \(p\) 完全分裂。第一行直接相乘即得，其中 \((B^p/A_1)=H_d^p\)。因 \(M/E\) 在 \(p\) 外不分歧，第一行的赋值证明第三行，包括支撑重合或扩张后重数成为 \(p\) 倍的素。第二行的共轭差始终非零，因 \([d]\) 在 \(M\) 有非零平凡权重，而 \([D_*]\) 仅有非平凡权重。

**在 \(h=3\)**，对每颗原标记任选 \(\mathfrak q_{l(q)}\)，写 \(\mathcal J=\prod_q\mathfrak q_{l(q)}^{w_q}\)。则
\[
                 \Upsilon_d(\mathcal J)
                       =p\,\frac{c/p^3}{d}\ne0\pmod{p^2}.            \tag{15}
\]
为核对新增的 \(\Psi_0\) 在此总和为零，先取 \(Y=1,\ W=\theta^{-1}\) 的分支。在剩余域把 \(b'_i=1-(\theta z^i)^{-1}\) 写成 \(-(\theta z^i)^{-1}(1-\theta z^i)\)。额外符号与根相位合起来为 \(p\) 次幂，而把指数 \(p-1-i\) 换成 \(-i\) 多出的因子为 \((1-z)^{p-1}\)，其中 \(1-z=(m_d/m_f)^p\bmod q\)。故 \([Z_0]\) 逐素等于旧圆分乘积 \(Q=\prod_i(1-\theta z^i)^{-i}\) 的符号。其按原重数的和为零。另取 \(d^{1/p}=-\theta m_f\bmod q\)。\(\sum_q w_q[\theta]=-T_d,\ \sum_q w_q[m_f]=T_d\)，其中 \(T_d=(c/p^3)/d\)，所以 \(d^{1/p}\) 的带权符号亦为零。由 \(d^{-1} Z_0^p\) 得 \(\Psi_0(\mathcal J)=0\)。改变 \(l(q)\) 时，\(\nu Z_0/Z_0\) 的符号为 \([d]=0\)，因而每一项都与分支无关。结合 (10) 即证 (15)。[单边圆分乘积消失，式 (8)](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md) · [两个有理项的带权值，式 (14) 下的复核](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

由 (14)–(15) 可把原侧分为两个可检验的情形。

- 若 \(A_1\notin K^{\times p}\)，由于 \([A_1]\) 在 \(p\) 局部平凡，其在 \(E\) 仍非零。于是 \(\Upsilon_d\) 恰为 \(E\) 上原线性因子字符 \(\chi_{A_1^{-1}}\) 的阶 \(p^2\) 提升。它只在 (14) 指出的单个余因子的素处分歧，却在原根理想给出 (15)。此分支也有 (12) 的非零普通类。
- 若 \(A_1=\alpha^p\) 于 \(K\)，则各 \(A_k\) 都是 \(p\) 次幂，可将 \(\alpha\) 的相位取成在 \(K_\lambda\) 为 \(p\) 次幂。确实 \(A_1=d(1+\xi c/d)\) 在当地是 \(p^2\) 次幂。置 \(T=B/(\xi\alpha)\in K\)，则 \((T)=H_d\)，且 \(T\) 在 \(p\) 当地为 \(p\) 次幂。因 \(\Upsilon_d\bmod p=0\)，用 \(p\mathbb Z/p^2\simeq\mathbb F_p\) 定义
  \[
                      \Omega_d=\Upsilon_d/p-\chi_T|_E .              \tag{16}
  \]
  在 \(M\) 上其 Kummer 代表可取 \(\xi Z Z_0/D\)。\(\xi=\eta^p\)，其余三个因子的理想均为 \(p\) 次幂，故 (16) 在 \(p\) 外全不分歧，在 \(p\) 也分裂。它的共轭差为 \(\chi_d|_E\)，来自 (12)、(14)。

为计算 (16) 对 \(\mathcal J\) 的读数，在原素处，\(\prod_{k\ne1}A_k\equiv p(cz)^{p-1}\)，由 \(\prod_k A_k=(-f)^p\) 得
\[
 (B/\alpha)^p\equiv -(1+z)^p\,p\,c^{p-1}/z .
\]
在剩余域取 \(\beta^p=p\)。开根后 \(T\) 的符号等于
\([1+z]+[\beta]+(p-1)[m_f]-[\theta]\)，额外 \(\xi^{-1}\)、符号及相位均可开根。此分支 \(A_3/A_2\) 是 \(p\) 次幂，所以 \([1+z]=0\) 逐素成立。\(\sum w_q[\beta]=0\) 为有理 \(p\) 的开根互反；余下两项的总和为零，仍由 \(\sum w_q[m_f]=-\sum w_q[\theta]=T_d\)。因此
\[
                \Omega_d(\mathcal J)=T_d\ne0,\qquad
                N_{E/K}\mathcal J=J_d=(\alpha).                     \tag{17}
\]
这证明在所有原线性因子已可开根的分支，任意选支的 \(\mathcal J\) 都给出 \(E\) **普通类群的范数核**中一个元素，而且该元素在 (4) 所用的模 \(p\)、令 \(p\) 分裂的类群商（以 \(E\) 代 \(M\)）仍非零。[有理 \(p\) 的开根互反，式 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 8. 在固定圆分域中，任何满足局部幂条件的范数原像都必须有额外分母

取 \(h=3\)。以下等式直接追踪 \(F=\mathbb Q(\mu_{p^2})\) 上的主理想。选整数 \(t_j\equiv j^{-1}\bmod p,\ t_1=1,\ t_{p-j}=-t_j\)，\(1\le j<p\)。在 \(K\) 有唯一的根 \(P\) 满足
\[
       P^p=\prod_{j=1}^{p-1} A_j^{t_j},
       \qquad P\in1+\lambda^2O_{K_\lambda},\qquad\lambda=1-\xi.       \tag{18}
\]
其右端具有 \(p\) 次理想幂，在 \(p\) 局部为 \(p\) 次幂，其 Kummer 类具有权重一；若非零，将与普通类群的平凡权重对偶。该权重为零，因为任一不变 \(p\) 类的全部共轭之积为有理主理想的延拓。各 \(t_j\) 的和为零，使右端落在 \(1+\lambda^{3(p-1)+1}O_{K_\lambda}\)。对数除以 \(p\) 后取指数给出指定的 \(P\)，其余整体根与它相差一个 \(\mu_p\) 元素。它在 \(\mathfrak q_j=\delta_j\mathfrak q,\ \delta_j(\xi)=\xi^j,\ \mathfrak q\mid J_d\) 上的赋值为 \(w_q t_j\)，在其余素处为零。[同一主元的高精度规范，式 (1)](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md)

考虑所有满足
\[
      X\in F^\times,\qquad N_{F/K}X=P,\qquad
            X\in F_\wp^{\times p}\quad(\wp\mid p)                    \tag{19}
\]
的元素。这个集合非空。\(P\) 的非零除子都在 \(F/K\) 分裂，在其余 \(p\) 外素处它是单位，故处处为当地范数。详细核对 \(p\) 处，可在 \(K_\lambda\) 取 \(P_1^p=P\) 且 \(P_1\in1+\lambda^pO_{K_\lambda}\)。其 \(p\) 次根扩张不分歧，将根写成 \(1+\lambda T\) 所得整方程的剩余式为可分的 \(T^p-T-u\)。因此单位 \(\xi\) 在这个不分歧字符上互反值为零。交换 Hilbert 符号，\(P_1\) 是 \(F_\wp/K_\lambda=K_\lambda(\sqrt[p]\xi)/K_\lambda\) 的范数。选当地 \(N z=P_1\)，则 \(z^p\) 是 \(P\) 的一个当地范数原像。循环扩张的 Hasse 范数定理先给整体原像 \(X_0\)。用局部 Hilbert 90 写 \(z^p/X_0=\sigma t/t\)，再以 \(F^\times\) 元素近似 \(t\)，乘上相应整体范数一因子，即在范数纤维内达到开条件 \(X\in F_\wp^{\times p}\)。[循环范数定理与局部互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

称有理素 \(\ell\) 满足条件 \((*)\)，若 \(\ell\equiv1\bmod p^2\) 且 \(p^{(\ell-1)/p}\ne1\bmod\ell\)。对其上每颗 \(K\) 素 \(\mathfrak l\) 任取一颗 \(F\) 素 \(\mathfrak L\)，用 \(\xi\) 为底取加法符号 \([p]_{\mathfrak l}\)。令
\[
       m_{\mathfrak l}(X)=
          \sum_{r=0}^{p-1}r\,v_{\sigma^r\mathfrak L}(X)\pmod p.
\]
任何满足 (19) 的 \(X\) 均有
\[
 \boxed{\qquad
   \sum_{\ell\ \mathrm{满足}\ (*)}
     \ \sum_{\mathfrak l\mid\ell}
            m_{\mathfrak l}(X)[p]_{\mathfrak l}
             =(p-1)\,\frac{c/p^3}{d}\ne0\quad\text{于 }\mathbb F_p .
       \qquad}                                                       \tag{20}
\]
这些 \(\ell\) 不整除 \(NJ_d\)，故 \(\sum_r v_{\sigma^r\mathfrak L}(X)=0\)。改变 \(\mathfrak L\) 不影响 \(m_{\mathfrak l}(X)\)；只有有限多项非零。

证明。令 \(b_0=N_{F/L}(1-\eta)\)、\(b_r=\sigma^r b_0\)，取上一稿的全局实单位 \(U=\prod_r(b_r/b_0)^{p-1-r}\)。在 \(F^\times/F^{\times p}\) 有 \([\sigma U]-[U]=[p]\)，由 \(\prod b_r=p\) 及 \(\sum_r(p-1-r)\equiv0\bmod p\) 即得。于是对于 \(F/K\) 分裂的 \(\mathfrak l\nmid p\)，
\[
          [U]_{\sigma^r\mathfrak L}
                  =[U]_{\mathfrak L}-r[p]_{\mathfrak l}.
\]
对 \(X\) 用 \(U\) 的 Kummer 整体互反。\(U\) 为全局单位，在 \(p\) 外不分歧；在 \(p\) 处 (19) 使 \(X\) 的互反项为零。故 \(\sum_{\mathfrak L\nmid p}v_{\mathfrak L}(X)[U]_{\mathfrak L}=0\)。在原 \(\mathfrak q_j\) 上，\([p]=0\)，且 \([U]_{\delta_j\mathfrak L}=j[U]_{\mathfrak L}\)，因 \(U\in L\)，\(\delta_j\) 在 \(\mu_p\) 上为 \(j\) 次幂。这些素的总贡献为
\(\sum_{q,j} w_q t_j j[U]_{\mathfrak L_q}=(p-1)T_d\)，末式为原侧的真实重数等式 (6)。其余不分裂的 \(\mathfrak l\nmid p\) 因范数是单位，唯一上方素的赋值为零；分裂处因各赋值之和为零，贡献为 \(-m_{\mathfrak l}(X)[p]_{\mathfrak l}\)。只有 \((*)\) 的有理素才可能给出非零项。事实上 \(\ell\not\equiv1\bmod p\) 时有理剩余域中 \(p\) 已是 \(p\) 次幂；若 \(\ell\equiv1\bmod p\)，其 \(K\) 剩余次数为一，进一步分裂到 \(F\) 要求 \(\ell\equiv1\bmod p^2\)。合并得到 (20)。[实单位及原标记和，式 (14)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

因此任何 (19) 的解在某颗满足 \((*)\) 的有理素上，都必须同时有零点与极点，且其上方赋值并非全被 \(p\) 整除。该素在两个 \(p\) 单位坐标 \(d,f\) 和两个侧余因子以外。对坐标及余因子分别用 (8) 之后的有理剩余幂计算并交换 \(d,f\) 即得。这个结论指向范数原像的实际分子与分母，不要求这些素属于原费马解。反过来，对预定的有限批满足 \((*)\) 的素，可以选 (19) 的原像在它们上方全为单位。因为这些素分裂且 \(P\) 为单位，局部可指定单位范数原像，再在上述 Hilbert 90 修正中同时作弱逼近。此时 (20) 的非零量必由其他素承担。

若 \(P_d,P_f\) 分别从两条边构造，任一 \(p\) 局部为 \(p\) 次幂、整体范数为 \(P_d^xP_f^y\) 的元素，式 (20) 的右侧相应为 \((p-1)(x-y)T_d\)。这是同一主理想互反对乘积的结果。它在 \(x\ne y\bmod p\) 时严格非零，正好指出若要由真实整数分解推出矛盾，需要给**这个指定范数**造出一个在所有 \((*)\) 素处一阶加权赋值为零的原像。[实子域提升障碍和例外素的原判据 (18)–(19)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

## 9. 只用原素的范数原像与 \(p\) 处的精确导子

式 (20) 中的局部条件和分母条件可以各自实现。为使两种原像有**完全相同的范数**，在 (18) 取 \(N\ge1\) 使 \(p^N\) 杀掉 \(\operatorname{Cl}(F)\) 的 \(p\) 部，选 \(t_j\equiv\omega(j)^{-1}\bmod p^N\)，仍取 \(t_1=1,\ t_{p-j}=-t_j\)。则存在 \(X_S\in F^\times\)，满足
\[
      N_{F/K}X_S=P,\qquad
      v_{\mathfrak L}(X_S)=0
          \quad\text{对所有不在 }NJ_d\text{ 上的 }\mathfrak L .       \tag{21}
\]

先证 \(\operatorname{Cl}(F)[p^\infty]\) 的 \(\omega\) 分量为零。在 \(K\) 上这是 Stickelberger 消去定理的权一分量：整消去子 \(\sum_{j=1}^{p-1}j\delta_j^{-1}\) 在此的特征值模 \(p\) 等于 \(p-1\)。记 \(A=\operatorname{Cl}(F)[p^\infty]\)，则 \(A/(\sigma-1)A\) 与 \(K\) 的普通 \(p\) 类群经范数同构。确实，在 \(F\) 的 Hilbert \(p\) 类域中杀掉 \((\sigma-1)A\) 后，扩张在 \(K\) 上阿贝尔，因为阶 \(p\) 的循环商和中心核共同生成全群。唯一分歧素在 \(p\)，该处惯性群同构于 \(\operatorname{Gal}(F/K)\)。杀掉惯性给 \(K\) 的一个不分歧阿贝尔 \(p\) 扩张。反过来，\(K\) 的全部 Hilbert \(p\) 类域与 \(F\) 相交于 \(K\)，其合成确实包含于上述域。这证明了范数同构，且与 \(\Delta\) 相容。在 \(\omega\) 分量模 \(p\) 上 \((\sigma-1)^p=0\)，故该分量的余不变量为零迫使整个分量为零。[底层权一分量及圆分域记号](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md) · [Hilbert 类域与理想范数](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

任取 \(F\) 的理想 \(\widetilde J\) 在每个原标记上方只选一支、重数仍为 \(w_q\)。令 \(\mathfrak A=\prod_j(\delta_j\widetilde J)^{t_j}\)，则 \(N\mathfrak A=(P)\)，且复共轭将 \(\mathfrak A\) 取逆。按 \(t_j\) 的选择，其理想类的 \(p\) 部落在刚证为零的 \(\omega\) 分量，故存在 \(p\nmid m\) 使 \(\mathfrak A^m=(z)\)。元素 \(z/\bar z\) 的除子为 \(\mathfrak A^{2m}\)。\(P\bar P=1\)，由 (18) 的反对称和局部相位可知。因此 \(N(z/\bar z)/P^{2m}\) 是所有共轭绝对值均为一的单位，即 \(K\) 的单位根。它可由 \(F\) 中单位根作范数消去，因为 \(N\eta=\xi,\ N(-1)=-1\)。得 \(x\) 仅用所选原素，且 \(Nx=P^{2m}\)。选整数 \(u,v\) 使 \(2mu+pv=1\)，置 \(X_S=x^uP^v\) 即证 (21)。

记 \(\chi_{U,\wp}\) 为 \(F_\wp\) 上 \(U\) 的 Kummer 字符，采用局部算术互反与全局乘积公式的方向。第 8 节同一证明对任意 \(N X=P\) 给
\[
 \chi_{U,\wp}\bigl(\operatorname{rec}_\wp X\bigr)
        =\sum_{\ell\ \mathrm{满足}\ (*)}\sum_{\mathfrak l\mid\ell}
           m_{\mathfrak l}(X)[p]_{\mathfrak l}-(p-1)T_d .            \tag{22}
\]
特别地，任一 (21) 的原像在当地这个字符上的值恰为 \(-(p-1)T_d\ne0\)，与所选 \(m,z,\widetilde J\) 无关。

这个当地字符在 \(F_\wp\) 的导子指数恰为 **\(3p-1\)**。为计算它，在 \(L=F^\Delta\) 中以 \(b_0\) 为均匀化元。已知 \(\gamma=\sigma b_0/b_0\equiv1+b_0\bmod b_0^2\)，且 \(\varepsilon=p/b_0^p\equiv1+b_0^{p-1}\bmod b_0^p\)。由
\[
      \sigma U/U=\varepsilon\gamma^{-p(p-1)/2}
                  \equiv1+b_0^{p-1}\pmod{b_0^p}
\]
可得
\[
        U\equiv 1-\tfrac12 b_0^{p-2}\pmod{b_0^{p-1}},\qquad
        v_F(U-1)=(p-1)(p-2).                                       \tag{23}
\]
确实 \(U\) 为主单位。对首项 \(u=1+A b_0^k+\cdots\)，\(1\le k<p\)，其 \(\sigma u/u\) 在 \(b_0^{k+1}\) 的系数为 \(kA\)，剩余系数可取有理提升。若 \(k\ge p-1\)，该商已是 \(1\bmod b_0^p\)。于是必有 \(k=p-2,\ (p-2)A=1\bmod p\)。[两个输入单位的首项，式 (20) 及其证明](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

在 \(F_\wp\) 令 \(v_F(1-\eta)=1,\ m_0=(p-1)(p-2)\)。\(m_0<p^2,\ p\nmid m_0\)。取 \(y^p=U\)，二项展开给 \(v_F(y-1)=m_0/p\)，故局部扩张全分歧。选 \(i,j\) 使 \(i m_0+jp=1\)，上方均匀化元可取 \((y-1)^i(1-\eta)^j\)。自同构 \(y\mapsto\xi y\) 对 \(y-1\) 的相对误差在上方标准赋值为 \(p^2-m_0\)，因 \(v_F(\xi-1)=p\)。\(p\nmid i\)，故对均匀化元有同一相对误差，其唯一上跳跃为 \(p^2-m_0=3p-2\)。局部 Artin 导子即 \(3p-1\)。由此 (20) 的假设可放宽为 \(X\in F_\wp^{\times p}(1+\mathfrak p_F^{3p-1})\)，而任何 (21) 的原像都不在这一当地子群。在第 \(3p-2\) 层，该局部字符确实非平凡；这条精度断言指当地字符本身。[局部互反、单位滤过与导子](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

### 原支撑解的第 \(3p-2\) 位

还可在相同规范下确定 \(X_S\) 的一个实际系数。置 \(\pi=1-\eta\)，\(\overline U_n\) 为 \(1+\pi^nO_{F_\wp}\) 在 \(F_\wp^\times/F_\wp^{\times p}\) 中的像，用
\(e_1=(p-1)^{-1}\sum_j j^{-1}\delta_j\) 取模 \(p\) 权一投影。对每个满足 (21) 的 \(X_S\)，有
\[
 \boxed{\quad e_1[X_S]\equiv
       [1+T_d\pi^{3p-2}]\pmod{\overline U_{3p-1}},
       \qquad T_d=\frac{c/p^3}{d}\ne0\bmod p .\quad}                 \tag{24}
\]
右端可取 \(T_d\) 的任一整数提升。

先看任意 \(N X=P\) 的原像。它在 \(\wp\) 为单位，且 \(N(e_1[X])=0\) 于当地模 \(p\) 幂类，因为 \(P\) 在 \(K_\lambda\) 是 \(p\) 次幂。滤过第 \(n\) 个剩余系数的 \(\Delta\) 权重为 \(n\bmod(p-1)\)，来自 \(\delta_j\pi\equiv j\pi\bmod\pi^2\)。在 \(3p-2\) 以前，权一只可能在 \(n=1,p,2p-1\) 出现。第 \(p\) 层在幂类中为零，由 \((1+t\pi)^p\equiv1+t^p\pi^p\bmod\pi^{p+1}\) 即得。

第 1 层的范数由 \(N\eta=\xi\) 给出非零首项，而 \(N(1+\pi^2O_F)\subset1+\lambda^2O_K\)。为核对后者，局部不同理想的 \(F\) 赋值为 \(p(p-1)\)，由 \(O_F=O_K[1-\eta]\) 及 Eisenstein 多项式的导数得出。故 \(\operatorname{Tr}(\pi^sO_F)=\lambda^{\lfloor(s+p(p-1))/p\rfloor}O_K\)，这是不同理想的迹对偶定义。展开 \(N(1+x)\)，除了 \(N x\) 以外，各正次初等对称项都按长度 \(p\) 的轨道分组成迹；当 \(v_F(x)\ge2\)，这些项和 \(N x\) 都在 \(\lambda^2O_K\)。因此第 1 层不能出现在范数幂类为零的元素中。

第 \(2p-1\) 层用对数和迹。此时已在对数互逆区。上面的迹公式在 \(s=2p-1,2p\) 分别给 \(\lambda^p,\lambda^{p+1}\)，故范数在两滤过商之间诱导非零同构。\(K_\lambda\) 中第 \(p\) 层的非零剩余系数确实给非零幂类，由第 8 节的 Artin–Schreier 剩余式可知。因此 \(e_1[X]\in\overline U_{3p-2}\)。

最后校准这一维商上的字符。写 \(a=U-1,\ b=\pi^{3p-2}\)，在当地以 \(\{u,v\}=\chi_u(\operatorname{rec}_\wp v)\) 记加法 Hilbert 符号。交错性及 Steinberg 关系应用于 \(-a(1+b)\) 和 \(-a\)，给
\[
    \{1+a,1+b\}=-\{1+ab/(1+a),-a(1+b)\}.
\]
事实上 \(1+a+ab=(1+a)(1+ab/(1+a))\)，展开配对即可。令 \(k=ab/(1+a)\)，则 \(v_F(k)=p^2=v_F(\lambda^p)\)。\(1+k\) 的 \(p\) 次根给不分歧字符：根写作 \(1+\lambda t\)，剩余式为 \(t^p-t=\overline{k/\lambda^p}\)。算术 Frobenius 在根上的乘子为 \(\xi^{-\overline{k/\lambda^p}}\)，故上式等于 \(v_F(a)\overline{k/\lambda^p}\)。由 \(b_0\equiv-\pi^{p-1}\bmod\pi^p,\ \lambda\equiv\pi^p\bmod\pi^{p+1}\) 和 (23)，\(\overline{k/\lambda^p}=1/2\)，而 \(v_F(a)=(p-1)(p-2)\equiv2\bmod p\)。得到 \(\chi_{U,\wp}(\operatorname{rec}_\wp(1+\pi^{3p-2}))=1\)。因 \(U\) 被 \(\Delta\) 固定，该字符只读输入的权一分量。将 (22) 用于 (21)，其值为 \(-(p-1)T_d=T_d\)，证明 (24)。若改用任意范数原像，(24) 的系数就是 (22) 的整个右端。[Hilbert 符号、范数准则与互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

因此项目在 \(h=3\) 有一个固定域内的整数问题。对 (18) 的同一个 \(P\)，原支撑解 (21) 与满足当地深度的解 (19) 都已构造出来。对两条边分别取 (21) 的解相乘，两项 (24) 在同一位置恰好抵消；只取一条边则在该位精确非零。完整排除这个深度还需要从整数费马方程同时保住所需的当地条件和原素之外赋值的控制，或者排除 (15)–(17) 中的理想类。一般第一情形及第二情形的其他深度也仍待闭合。

有限复算在六个剩余域的 243 个分支核对 (9) 的两种计算，其中 182 个分支同时满足三条整数侧根的剩余条件；另取重数 \(1,2\) 合计构造 12 个模 \(q^{pw+1}\) 的费马点，核对有零点处的单位首项。四个指数 \(p=11,13,17,37\) 的圆分整数运算均给出 (23) 的系数和 (24) 的局部符号 \(1\)。为从整体独立检验符号方向，再取七个真实圆分数 \(X=\sigma(t)/t,\ t=u-\eta\)，它们的范数为一。在 \(p\) 处直接将 \(e_1[X]\) 展开至 \(3p-2\) 位，另一边完整分解整数 \(\Phi_{p^2}(u)\)，在每颗素取 \(\eta=u\) 算 \([p]\)。两端的七个值逐一相同，例如 \(p=11,\ u=2,3\) 分别得到 \(6,2\bmod11\)。整体验算使用范数为一的圆分数；涉及费马解的 (20)、(24) 由上文互反与整数理想等式给出。[复算程序](verify_unramified_grid_cyclic_transfer.py)
