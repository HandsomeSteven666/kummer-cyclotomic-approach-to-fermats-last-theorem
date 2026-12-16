# 第一情形最小非零费马商的定向消元

后续对任意奇素底数应用引理 18，证明可以在同一原点同时选择非零商与非共振坐标，进而在不预设最小底数性质时得到首败分母。[具有非零商的非共振素底数](FIRST_CASE_NONRESONANT_PRIME_BASES_AND_UNCONDITIONAL_FIRST_FAILURE.md)

第一情形六点轨道令 \(n\) 为共同首个非零导数分母。满足 [(L1)](#commuting-lerch-sums-beyond-twice-the-first-denominator) 的 \(w\ge0\) 将加权 Bernoulli 和的全消失推到 \(2n+w\)；同一范围内凡非全轨道共振的素底数，费马商均为零。

本稿式 (5) 所给的共同首败分母现已导出无条件窗口 \(\ell_p\gg(\log p/\log\log p)^{1/3}\)。现有的最小非零费马商上界仍容许该窗口。[混合行的全分母证明与例外计数](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

后续用首个失败分母的整系数子式证明，每个原坐标比必须是一个代数单位多项式的约化。重排 \(t,1-t\) 及非零 Bernoulli 权对同一根的限制给出计数界，固定实代数轨道还要求 \(\ell_p\gg_\tau\sqrt{\log p}\)。[子式的两个极端项、固定轨道与有限检验](FIRST_CASE_POLLACZEK_MINORS_AND_THE_LEAST_NONWIEFERICH_BASE.md)

后续的[共振矩阵行与二阶矩](FIRST_CASE_RESONANT_ROWS_AND_SECOND_MOMENT.md)用共同极点扩充第 3 节的标准联合行，并将目标退化时的不可见方向推广到所有普通分母行与共振一阶矩。二阶比较恢复非零目标系数，尚需独立证明真实余项消失。

[首分母的分配关系与本原字符](FIRST_CASE_PRIMITIVE_DENOMINATOR_CHARACTERS.md)在标准行之外消去更小分母所控制的组内和。三点轨道的 \(-1\) 坐标只剩本原偶字符。指定乘法阶下可统一排除该坐标，其它乘法阶则需控制明确的字符和。

[混合进位行与半区间字符和](FIRST_CASE_MIXED_CARRIES_AND_HALF_SUMS.md)给式 (5) 的实际目标系数匹配条件，并缩短轨道包含阶 \(\ell_p\) 参数时的首分母窗口。它还给三点轨道 \(2^n=\pm1\) 分支的半区间约束，证明普通调和进位仍无法区分目标全零时的扰动。

2026-11-24，第二次独立攻击。设 \(p\ge5\)，反设原始非零整数 \(a,b,c\) 满足 \(a^p+b^p+c^p=0\) 且 \(p\nmid abc\)。两条路径都可统一使用最小非零底数 \(\ell_p\)。第一条给出 Granville–Monagan 递推的目标行，并把降秩追到第一个非零的较小分母。第二条在 \(\ell_p\) 上保留同一组三个整数的剩余，将模 \(p\) 的候选轨道压到至多 \(\ell_p-2\) 个参数，并给出可再叠加的不规则权重条件。一般第一情形未闭合。

## 1. 最小底数及两类窗口

费马商只在 \(p\nmid a\) 时按 \(q_p(a)=(a^{p-1}-1)/p\) 定义，以下读其模 \(p\) 的值。乘法给 \(q_p(ab)\equiv q_p(a)+q_p(b)\pmod p\)。对奇 \(p\)，展开 \((-1+p)^{p-1}\) 得 \(q_p(p-1)\equiv1\)，所以 \(\ell_p\le p-1\)。若最小底数是合数，两个更小因子的商均为零，矛盾。因此 \(\ell_p\) 是素数。对 \(p=2\)，沿用单位底数的定义有 \(\ell_2=3\)，而对所有正整数直接测试 \(a^{p-1}\not\equiv1\bmod p^2\) 会先得到 \(2\)。

| 来源 | 适用范围与界 |
| --- | --- |
| [Lenstra，1979，定理 3](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1979e/art.pdf) | 所有奇素数有 \(\ell_p<4(\log p)^2\)。每个固定 \(\varepsilon>0\) 对充分大的 \(p\) 可用常数 \(4e^{-2}+\varepsilon\)。原文的小指数部分引用有限计算，定理 3 无条件。 |
| [Granville，1991，定理 3](https://dms.umontreal.ca/~andrew/PDF/Smooth2.pdf) | 所有 \(p\ge5\) 有严格界 \(\ell_p<(\log p)^2\)。定理 5 是由该结果推出的平方自由性检测。原文第 4 节用互素光滑整数对计数，也给出渐近常数 \(e^{-2}+\varepsilon\)，由其一般定理取 \(q=p^2,t=2\)。 |
| [Bourgain–Ford–Konyagin–Shparlinski，定理 1、3、4](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf) | 定理 1 无条件给 \(\ell_p\le(\log p)^{463/252+o(1)}\)，即每个固定 \(\varepsilon>0\) 对充分大的所有素数可取指数 \(463/252+\varepsilon\)。第 9 节说明可把估算有效化，定理未列出数值起点。指数 \(59/35+\varepsilon\) 只在 \(Q^{1-\delta}<p\le Q\) 中至多一个例外的意义下成立。指数 \(5/3+\varepsilon\) 对 \(p\le Q\) 容许 \(O(Q^{1-\delta})\) 个例外。 |
| [Shkredov–Solodkova–Vyugin，定理 28](https://arxiv.org/pdf/1302.3839) | 后续无条件估计 \(\ell_p\le(\log p)^{5977/3276+o(1)}\)，指数约为 \(1.82448\)。 |

\(\log\) 为自然对数。直接计算得 \(\ell_3=2>(\log 3)^2\)，\(\ell_5=\ell_7=2\)。以上渐近式不能直接代入小 \(p\)。BFKS 第 1 节另外转述的 Ihara 特定素数幂加权和估计有 ERH 前提，本稿不用它。

应区分两种窗口。上述结果约束非零商最早出现的位置。由假想第一情形反例推出的**无条件消失窗口**可先用 Granville–Monagan 定理 7(i) 的所有素底数 \(\le89\)，再按 [Suzuki 判据及连续区间复算](FERMAT_JACOBI_COMPARISON_AND_SMOOTH_DISK.md) 扩至所有素底数 \(\le113\)。Granville 1991 第 5 节明确把增长窗口 \(q\le\max\{97,\,3+1.643(\log p)^{1/4}\}\) 归于其 1990 文集论文两个矩阵猜想之一，并另需关于最小非零商落入该窗口的猜想。BFKS 第 1 节转引同一文集论文猜想 10 的 \(\ell_p=o((\log p)^{1/4})\)。即使把这项更强的上界当作假设，增长窗口仍需证明。Granville 1985 定理 1、2 的升位则假设整族素数 \(p\) 的低阶同余，用于得到无限子序列上的较高阶同余，不能应用于一个指定的假想指数。[Granville–Monagan](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf) · [Granville 1991，第 5 节](https://dms.umontreal.ca/~andrew/PDF/Smooth2.pdf) · [Granville 1985](https://dms.umontreal.ca/~andrew/PDF/FermQuot.pdf)

## 2. 最小性在有限对数与分母群环中的读值

记 \(\ell=\ell_p\)。所有素因子小于 \(\ell\) 且与 \(p\) 互素的整数，其费马商均为零。对 \(x\in\mathbb Z_{(p)}\)，记
\[
L_1(\bar x)=\sum_{j=1}^{p-1}\bar x^j/j
          \equiv (1-x^p-(1-x)^p)/p \pmod p.
\]
对 \(1\le j<\ell\)，分子以 \(\ell^p\) 通分，直接得到
\[
                   L_1(j/\ell)=q_p(\ell)\ne0.                 \tag{1}
\]
因此假想反例的任一 Kummer–Mirimanoff 参数不能落入这些分数的重排轨道。若 \(p>2\ell^2\)，这些分数及其六种变换的模 \(p\) 并集恰有 \(3(\ell-1)\) 个点，适用于所有充分大的 \(p\)。在有理数上，每条轨道只有 \(j/\ell,1-j/\ell\) 两个点在 \((0,1)\)，其他四点在区间外。此处 \(\ell\) 为奇数，区间内参数不会等于 \(1/2\)，也没有实的六次根退化。两点若模 \(p\) 重合，交叉差绝对值至多 \(2\ell^2\)，故在有理数上相等。式 (1) 只在 \(\ell\) 为奇数时使用这个点数结论，\(\ell=2\) 已由 Wieferich 条件排除。

最小性也给出较小底数所生成子群的无条件阶下界。令 \(d_0\) 为 \(1,\ldots,\ell-1\) 在 \(\mathbb F_p^\times\) 生成的子群阶。因为这些整数自身是模 \(p^2\) 的 Teichmüller 单位，若两个分数 \(a/b,a'/b'\)（四数皆介于 \(1\) 与 \(\ell-1\)）模 \(p\) 相等，它们必模 \(p^2\) 相等。交叉差绝对值小于 \(p^2\)，所以两个有理数相等。数既约分数得到
\[
                     d_0\ \ge\ 2\sum_{j=1}^{\ell-1}\varphi(j)-1.
\]
其中 \(1\) 计一次，严格小于 \(1\) 的分数和其倒数各计一次。在[小底数进位矩判据](FIRST_CASE_NARROW_CARRY_INTERVAL.md)中，用全部较小底数后，共同漏项为 \(m\equiv1\bmod d_0\)，所以上式控制随 \(\ell\) 增长的一批进位矩。例如 \(2\le m\le 2\sum_{j<\ell}\varphi(j)-1\) 内没有这种共同漏项。这里 \(m\) 仍须属于原判据的适用指标。这是小底数的子群阶 \(d_0\)，原三组比值各自的乘法阶须另行检验。

以下取 \(1\le r<p\)。定义 \(D_r(j)=r^{p-2}(B_{p-1}(j/r)-B_{p-1})\bmod p\)（\(0\le j<r\)）。Bernoulli 多项式差的系数都在 \(\mathbb Z_{(p)}\)。由倍乘公式和 \(pB_{p-1}\equiv-1\bmod p\) 得
\[
\sum_{j=0}^{r-1} D_r(j)
=(1-r^{p-1})B_{p-1}\bmod p=q_p(r).
\]
记 \(U(r)=(\mathbb Z/r)^\times\)，令 \(P_r=\sum_{1\le j<r,\,(j,r)=1}D_r(j)\)，取 \(P_1=0\)。由于 \(D_r(dj)=d^{-1}D_{r/d}(j)\) 对 \(d\mid r\) 成立，按约分分组并作 Möbius 反演即得
\[
                   P_r=\sum_{d\mid r}\frac{\mu(d)}{d}\,q_p(r/d).        \tag{2}
\]
对与 \(r\) 互素的 \(s\)，记 \(C_{r,s}(t)=\sum_{j=1}^{r-1}t^{[j/s]_r}D_r(j)\)，其中方括号是模 \(r\) 的最小非负代表。这是 Granville–Monagan 的 \(C_{r,s}\)。在 \(U(r)\) 中平均，按每个既约分母 \(b\mid r\) 分组。因为 \(U(r)\to U(b)\) 满射，每个 \(u\in U(b)\) 出现次数相等，故
\[
\frac{1}{\varphi(r)}\sum_{s\in U(r)} C_{r,s}(t)
=\sum_{\substack{b\mid r\\b>1}}\frac{P_b}{(r/b)\varphi(b)}
                             \sum_{u\in U(b)}t^{(r/b)u}.              \tag{3}
\]
指数中的 \(u\) 取 \(1,\ldots,b-1\) 的代表。对 \(r<\ell\)，最小性消去 (3) 的全部既约分母平均，亦即每个 \(D_b|_{U(b)}\) 的平凡字符。\(D_b(b-j)=D_b(j)\)，所以奇字符已自动消失。非平凡偶字符仍可能参与每一条 \(C_{r,s}\) 行。公式 (2) 同时覆盖合分母，不需要假设每个分母都是素数。

## 3. 只提取 \(q_p(\ell)\) 的行与首个降秩分母

用 \(G\subset\mathbb F_p\setminus\{0,1\}\) 表示由 \(t=-b/a\bmod p\) 经原三坐标重排得到的轨道。Granville–Monagan 的引理 7、定理 1 给 \(G\times G\) 的配对条件。记 \(W_{j,s}(t)\) 为 \(e^{jX}/(1-te^{sX})\) 在 \(X=0\) 的第 \(p-2\) 阶导数。对 \(r,s\) 互素，原文引理 16(ii) 给
\[
C_{r,s}(t)=\sum_{j=1}^{s-1}t^{[j/s]^+_r}W_{j,s}(t)
\quad(t\in G),                                                     \tag{4}
\]
其中 \([\,]^+_r\) 取 \(1,\ldots,r\)。右边的 \(W\) 来自分母 \(s\)，左边的 Bernoulli 向量来自分母 \(r\)。取 \(r=\ell>2,\ h=(\ell-1)/2\)。由 \(C_{\ell,s}=C_{\ell,\ell-s}\) 以及 (3) 的素数情形，将 \(1\le s\le h\) 的行相加，再约去 \(j/s\) 的公因子。若 \(j/s=k/d\)，则 \(W_{j,s}=(s/d)^{-1}W_{k,d}\)。因此得到直接针对最小底数的等式
\[
\boxed{\quad
\frac{t^\ell-t}{2(t-1)}q_p(\ell)
=\sum_{d=2}^{h} H_{\lfloor h/d\rfloor}
                \sum_{\substack{1\le k<d\\(k,d)=1}}
                        t^{[k/d]_{\ell}}\,W_{k,d}(t),\qquad
H_m=\sum_{i=1}^m 1/i .
\quad}                                                            \tag{5}
\]
这里 \(k/d\not\equiv0\bmod\ell\)，所以两个代表约定相同。式 (5) 表明只须消去右边的特定线性泛函。证明每个 \(W\) 都为零是充分条件。若使用其他已知的齐次行 \(M\)，一条可直接检验的充分条件是该泛函属于 \(\operatorname{row}(M)\)。满列秩只是这种检验的一种实现。

若有 \(t\in G\) 满足 \(t^{\ell-1}\ne1\)，式 (5) 迫使至少一个分母 \(d\le h\) 的 \(W\) 非零。令 \(n\) 是整个 \(G\) 中首个这样的分母。\(W_{0,s}=s^{p-2}f_{p-2}(t)=0\)，而 \(W_{k,n}\) 在 \(\gcd(k,n)>1\) 时由更小分母缩放而来。因此非零项来自分母 \(n\) 的单位列。对承载该非零向量的 \(t\)，Granville–Monagan 定理 4(a) 的单点矩阵与 4(b) 的全部 \(u\in G\) 的混合行均适用，因为**整个轨道**在所有较小分母上已经消失。它们的联合矩阵必有非零核，且 \(n\le(\ell-1)/2\)。这项必要条件无需在各步骤选取同一个高阶参数，也不把「每个阶有参数避开」换成「存在一个参数避开所有阶」。[原文第 4–6 节](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf)

**乘法阶分支。** 若对整个 \(G\) 有 \(t^{d}=1\)，其中 \(d=\ell-1\)，式 (5) 的目标系数全部为零。对通常的六点轨道，令
\[
R_d=\operatorname{Res}\big((X^d-1)/\Phi_6(X)^{[6\mid d]},\ (1-X)^d-1\big).
\]
两个复单位 \(z,1-z\) 同时在单位圆上时 \(z\) 必为本原六次根，所以剥除后 \(R_d\ne0\)。每个轨道点 \(t\) 的 Teichmüller 提升 \(T\) 是 \(d\) 次单位根，且 \(L_1(t)=0\) 给 \(1-T\equiv\omega(1-t)\bmod p^2\)。六点互异且避开剥除的两根。在 \(\mathbb Z_p[X]\) 中取出这六个首一线性因子，由结式乘法性给 \(p^{12}\mid R_d\)。这一步只使用这六个根，允许 \(d\nmid p-1\)。由 \(|R_d|\le(2^d+1)^d\)，当 \(12\log p>d\log(2^d+1)\) 时，此分支被排除。三点轨道 \(\{-1,2,1/2\}\) 应单独用 \(p^2\mid 2^d-1\)，因为此时 \(t=2\) 的升位就是 \(q_p(2)=0\)。它要求 \(d>2\log p/\log 2\)。两点轨道对应 \(t^2-t+1=0\)，在原文所处理范围内由其引理 13（Gunderson 对小阶证明的修正）排除。该文从 \(p>6\cdot10^9\) 起算，更小指数已有[项目的有限覆盖](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)。六点结式估计至多处理约 \(\sqrt{\log p}\) 的阶窗口，不能覆盖现有无条件 \(\ell_p\) 上界。[局部多对数](FIRST_CASE_CARRY_EQUIVALENCE.md) · [原稿的提升交点](FIRST_CASE_TEICH_SUBGROUP_RESULTANT.md) · [历史小阶前提](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf)

**用于验证的实际缺口。** 从有限几何级数得到
\[
W_{j,s}(t)=\frac{1}{1-t}\sum_{a=0}^{p-1}t^a(j+sa)^{p-2}\bmod p.       \tag{6}
\]
因为截到 \(p-2\) 阶时 \(e^{psX}=1\bmod p\)，分母化成 \(1-t\)。置 \(k=[j/s]_p\in\{1,\ldots,p-1\}\)，换元 \(b=a+k\bmod p\)。对 \(1\le b<k\) 的折回项多出因子 \(t^p=t\)。在 \(L_1(t)=0\) 时便有 \(W_{j,s}(t)=-s^{-1}t^{-k}\sum_{1\le b<k}t^b/b\)。由此可按既约分数区分目标行中的部分和。当 \(p>h^2\) 时，所有既约 \(j/s\)（\(0<j<s\le h\)）给不同的模 \(p\) 端点。

用 (6) 在 \(p=1093\) 计算，\(\ell_p=3\)、\(q_p(2)=0,\ q_p(3)=312\)，且 \(L_1\) 在 \(\{-1,2,1/2\}\) 全为零，但是 \(W_{1,2}(2)=357\ne0\)。同样在 \(p=3511\) 得 \(q_p(3)=7,\ W_{1,2}(2)=1329\)。这排除了用最小性与整条轨道的一阶有限对数代替 Frobenius 初始递推的做法。完整 Kummer–Mirimanoff 系统在这些例子上还有其他约束。

原文第 6 节的 \(n=14\) 单点降秩也可复算。取 \(p=41,t=3\)，其阶为 8，矩阵的第 \((m,j)\) 元为 \(t^{[j/14]^+_m}\)，其中 \(m\) 遍历 \(1\le m<28\) 的素于 \(14\) 的整数，\(j=(1,3,5,9,11,13)\)。秩为 5，核向量可取 \((9,27,40,32,14,1)\)。这组矩阵数据只反驳单点普遍满秩，不作为真实整数点。另在 \(p=20771\) 有 \(q_p(5)=0\) 而 \(D_5\) 的四个值为 \((14744,6027,6027,14744)\)，平凡字符消失，非平凡偶字符非零。这个例子只检验 (2)–(3) 中「平均」与「逐分量」的区别。

## 4. 在最小非零底数读取同一组三个整数

下面的判据允许任意素数 \(\ell<p\) 且 \(q_p(\ell)\ne0\)，特别可取 \(\ell_p\)。圆分域 \(K=\mathbb Q(\zeta_p)\) 在这颗素数上不完全分裂。取一个 \(K\) 的 \(\ell\) 上素理想，其剩余域为 \(\mathbb F_{\ell^f}\)，\(f=\operatorname{ord}_p(\ell)\)，记所选 \(\zeta_p\) 的像为 \(\xi\)。令
\[
e=p-1,\qquad E=(\ell^f-1)/p,\qquad
\xi^{\mathcal D_\xi(Y)}=Y^E\quad(Y\in\mathbb F_{\ell^f}^\times).
\]
因为 \(q_p(\ell)\equiv(e/f)E\bmod p\)，可在 \(\mathbb F_p\) 除以 \(E\)。对 \(A,B\in\mathbb F_\ell\) 不同时为零，定义
\[
       T_\ell(A,B)=\frac1{eE}\sum_{i=1}^{p-1}i^{-1}
                                  \mathcal D_\xi(A+B\xi^i)\in\mathbb F_p.        \tag{7}
\]
所有被取符号的值都是单位。若 \(AB\ne0\)，等于零将使 \(\xi^i\in\mathbb F_\ell^\times\)，但 \(p>\ell-1\)。共同缩放 \(A,B\) 不改变该值，换 \(\xi\) 为 \(\xi^h\) 时分子的 \(\mathcal D_\xi\) 指数按 \(h^{-1}\) 变换，而重标 \(i\) 产生 \(h\)，所以 (7) 与选支无关。互换 \(A,B\) 利用 \(B+A\xi^i=\xi^i(A+B\xi^{-i})\)，给 \(T_\ell(B,A)=1-T_\ell(A,B)\)。

**定理。** 若反设的本原整数解存在，记 \(A,B,C\) 为原三坐标在 \(\mathbb F_\ell\) 中的像。则 \(ABC\ne0\)，而且对三对循环指标同时成立
\[
 T_\ell(A,B)=\frac{b}{a+b},\qquad
 T_\ell(B,C)=\frac{c}{b+c},\qquad
 T_\ell(C,A)=\frac{a}{c+a}\qquad\text{于 }\mathbb F_p.                        \tag{8}
\]

**证明。** 对原整数取 \(U=(a+b\zeta_p)/(a+b\zeta_p^{-1})\)。互素圆分分解给有限处赋值均为 \(p\) 的倍数，且共轭反演 \(U\)。记 \(\mathcal V^-\) 为这类模 \(p\) 次幂的奇伪单位空间。将赋值除以 \(p\) 得到到 \(\operatorname{Cl}(K)[p]^-\) 的映射，核是单位模 \(p\) 次幂的奇部，即 \(\mathbb F_p[\zeta_p]\)。这是由单位与共轭之商为根单位得到的。用 \(e_1=e^{-1}\sum_{i=1}^{p-1}i^{-1}\sigma_i\)，\(\sigma_i\zeta_p=\zeta_p^i\)。Stickelberger 整数湮灭元 \(\sum_i i\sigma_i^{-1}\) 在该权重上的值是 \(p-1\not\equiv0\bmod p\)，所以权重一的类群分量为零。故 \(e_1[U]\) 是某个 \(\zeta_p\) 的幂。

在 \(\lambda=1-\zeta_p\) 处，\(U=1-2b\lambda/(a+b)+O(\lambda^2)\)。由于 \(\sigma_i\lambda\equiv i\lambda\bmod\lambda^2\)，投影保留这个一次项，而单位的 \(p\) 次方没有一次项。因此 \(e_1[U]=2b/(a+b)[\zeta_p]\)。在所选 \(\ell\) 处取符号，等式左侧在重标 \(i\mapsto-i\) 后读成 \(2E T_\ell(A,B)\)，右侧为 \(2E b/(a+b)\)，证明首式。其余从同一个解循环重排。若 \(A=0\)，因本原性 \(B\ne0\)，而 (7) 给 \(T_\ell(0,B)=1\)，和 \(a\not\equiv0\bmod p\) 矛盾。换序排除 \(B=0,C=0\)。这里的全局输入是三个原圆分因子的实际 \(p\) 次理想幂。没有要求 Vandiver 或整个类群消失。[根理想与权重一](FIRST_CASE_MONOMIAL_CORRECTION_AND_COMMON_AUXILIARIES.md) · [Stickelberger 与 Herbrand](https://math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

**轨道压缩。** 因 \(p>\ell-1\)，取 \(p\) 次幂在 \(\mathbb F_\ell^\times\) 上是双射，可将同一组剩余归一为
\[
 A=1,\qquad B^p=-\eta,\qquad C^p=\eta-1,\qquad
          \eta\in\mathbb F_\ell\setminus\{0,1\}.                         \tag{9}
\]
这是原完整整数方程在 \(\ell\) 上的约束。给定 \(\eta\)，令 \(r=T_\ell(1,B)\)。若 \(r=0,1\)，已和 (8) 矛盾。否则模 \(p\) 的原轨道参数只能为 \(t=-b/a=r/(r-1)\)。它决定归一后的模 \(p\) 三坐标 \((1,-t,t-1)\)，可代入 (8) 的后两式。这给一个至多 \(\ell-2\) 个参数的集合，只有三式同时成立者才保留。等价地，可用所有保留参数的 \(\prod(X-t)\) 表示同一个必要条件。取 \(\ell=\ell_p\) 时，参数数目由第 1 节的无条件上界控制。

该有限域筛与原坐标重排相容。交换前两坐标使 \(\eta\mapsto1/\eta\)，交换后两坐标使 \(\eta\mapsto1-\eta\)。通过三式的模型在重排后仍通过，因为反向对的值由 \(T_\ell(B,A)=1-T_\ell(A,B)\) 给出。模 \(p\) 的参数 \(t\) 在重排下服从同样两种变换。因此 \(\eta\) 轨道长度必须是 \(t\) 轨道长度的倍数。对 \(\ell=2\)，(9) 为空。对 \(\ell=3\)，只有一个固定点，模 \(p\ge5\) 的轨道不能有长度 1。对 \(\ell=5\) 只能落到三点分支，对 \(\ell=7\) 只能落到两点或三点分支。这些是从共同整数三元组得到的限制，未把较大的 \(\ell\) 当作小素数处理。六点分支只能来自完整六点的 \(\eta\) 轨道。

**非分裂处还能看到的权重。** 设
\[
 G_k(A,B)=\frac1e\sum_{i=1}^{p-1} i^{-k}\mathcal D_\xi(A+B\xi^i)
 \quad (k\bmod e).
\]
Frobenius 给 \(\mathcal D_\xi(A+B\xi^{\ell i})=\ell\,\mathcal D_\xi(A+B\xi^i)\)。换元得 \(G_k=\ell^{1-k}G_k\)，所以只有 \(k\equiv1\bmod f\) 可能非零。奇 \(k\) 的 \(2G_k\) 正是 \(e_k[U]\) 的指定剩余读值。若 \(k\ne1\) 且 \(p-k\) 不是不规则指标，Herbrand 的必要方向与上述单位核给 \(e_k[U]=0\)。对 (9) 的三对可以额外施加这些零行。实际新增的奇权重来自 \(k\equiv1\bmod f,\ k\ne1\)，即候选偶指标是 \(f\) 的倍数。\(f=p-1\) 时，有限域 Frobenius 本身已只留一条线，不能把这一情形解释为多条独立约束。[完整奇谱及其前提](FIRST_CASE_MONOMIAL_CORRECTION_AND_COMMON_AUXILIARIES.md)

## 5. 检验局部方程能否独自排除三点分支

实算取 \(p=61,\ell=7\)。有 \(f=60,\ E\equiv40\bmod61\)，所以 \(q_{61}(7)=40\)。在 \(\mathbb F_7[X]/(\Phi_{61})\) 中直接核得
\[
                 (1+5X)^{(7^{60}-1)/61}=X^{19}.
\]
因 \(19\equiv2E\bmod61\)，又 \(7\) 在模 \(61\) 的乘法群生成全部非零类，Frobenius 给 \(T_7(1,5)=2\)。由互换 \(T_7(5,1)=-1\)，且 \(T_7(1,1)=1/2\)。因此 \((A,B,C)=(1,1,5)\) 匹配 \((a,b,c)\equiv(1,1,-2)\bmod61\) 的三条权重一关系。所有量都在实际有限域中算得，各非权重一通道已由 \(f=60\) 自动消失。

该剩余组也在 \(\mathbb Z_7\) 上同时实现原费马等式和三组线性根与商幂等式。取 \(a=b=1\) 及唯一满足 \(c^{61}=-2\) 的 \(7\) 进单位 \(c\)。有 \(c\equiv5\bmod7\)。因为 \(61\) 与 \(6\) 及 \(7\) 互素，单位的 \(61\) 次幂映射为双射。三线性和 \(2,1+c,1+c\) 都是 \(7\) 进单位，可分别取 \(61\) 次根。每条循环商式 \((a^{61}+b^{61})/(a+b)=(-c/M_c)^{61}\) 随原等式及 \(a+b=M_c^{61}\) 自动成立。

此模型说明，单独在一个非零费马商素数上，三组共同分支、完整 \(\ell\) 进幂等式以及可见的权重约束仍可容纳三点退化。这里 \(\ell=7\) 并非 \(\ell_{61}\)，且 \(q_{61}(2)=36\ne0\)，所以模型在模 \(p^2\) 的第一情形条件上已经失败。它检验的是「用 (8)–(9) 和一个辅助处的完整局部等式自动排除降秩」这一步；对真实 \(\ell_p\) 还要纳入该处的最小性和模 \(p\) 各阶约束。

## 6. 当前未闭合的两条分支

- 若所有轨道阶都整除 \(\ell_p-1\)，(5) 的目标系数为零。已有结式或三点上的整数幂高度只覆盖第 3 节给出的窗口。无条件最小底数上界允许超出该窗口。
- 若至少一处目标系数可逆，(5) 给出首个非零分母 \(n\le(\ell_p-1)/2\) 上的真实联合矩阵核。待证的是用 (1)–(3) 的最小性与 (8)–(9) 的原整数耦合排除这个核，或直接证明 (5) 的目标行对实际 \(W\) 为零。没有证明 \(\ell_p\) 的符号筛所得参数必落入 (1) 的禁区，也没有证明联合矩阵在这些参数上一律满秩。

项目中的短支撑、平移、极点预算与伯努利权重约束仍可对 (9) 的候选参数逐一施加。那些结论控制的是原指数 \(p\) 处的谱与支撑，并未给出 (5) 的目标行必然消失的推导。本稿使用两条可追溯的桥梁来区分已知和待证输入，未使用已有完整 FLT 证明。

具体地，若 \(L_m(t)=\sum_{j=1}^{p-1}t^j/j^m\)，原文的 \(f_n(t)\) 对 \(1\le n\le p-2\) 等于 \(L_{p-1-n}(t)/(1-t)\)。Kummer 条件给 \(B_k L_k(t)=0\)（\(2\le k\le p-3\) 为偶数），Kummer–Mirimanoff 的配对条件给 \(L_m(t)L_{p-m}(u)=0\)（\(2\le m\le p-2\)）。单点的 Skula 进位表述和含 \(L_1=0\) 的 Bernoulli 加权条件之间有等价关系，不能把它们当成独立的附加行。混合配对则使用原三对的共同支撑。Wieferich 同余作用在有理小底数，式 (2) 说明它与单行的分母向量之间损失的字符。项目的三族秩下界要求六点、排除二次重合并满足 \(3N(N+1)\le p-1\)。短支撑判据则需要完整奇不规则谱上的非零湮灭关系及 \(2\sum_{b\in I}b\le p-1\)，不能仅用若干消失底数代替该关系。[原文定理 1](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf) · [Agoh–Mori 第 2 节](https://dml.cz/handle/10338.dmlcz/107575) · [进位等价](FIRST_CASE_CARRY_EQUIVALENCE.md) · [三族秩界](FIRST_CASE_FULL_THREE_ORBIT_RANK.md) · [短支撑判据](FIRST_CASE_SHORT_SUPPORT_AND_GEOMETRIC_SPECTRA.md)

## 附录　有限例证复算

下面只复算第 3、5 节的例证。最后一个幂等式分别用二进制平方和特征 7 的 Frobenius 展开计算。

~~~python
from itertools import permutations
from math import gcd, isqrt


def quotient(p, a):
    return (pow(a, p - 1, p * p) - 1) // p


for p in (41, 61, 1093, 3511, 20771):
    assert all(p % a for a in range(2, isqrt(p) + 1))

for p, q3, expected in ((1093, 312, 357), (3511, 7, 1329)):
    assert (quotient(p, 2), quotient(p, 3)) == (0, q3)
    for t in (p - 1, 2, pow(2, -1, p)):
        assert sum(pow(t, b, p) * pow(b, -1, p) for b in range(1, p)) % p == 0
    w = -sum(pow(2, a, p) * pow(1 + 2 * a, p - 2, p) for a in range(p)) % p
    endpoint = pow(2, -1, p)
    partial = sum(pow(2, b, p) * pow(b, -1, p) for b in range(1, endpoint))
    assert w == -pow(2, -1 - endpoint, p) * partial % p == expected

p = 41
assert pow(3, 4, p) == p - 1
cols = [j for j in range(1, 14) if gcd(j, 14) == 1]
rows = [m for m in range(1, 28) if gcd(m, 14) == 1]
matrix = [[pow(3, (j * pow(14, -1, m) - 1) % m + 1, p) for j in cols]
          for m in rows]
kernel = (9, 27, 40, 32, 14, 1)
assert all(sum(a * b for a, b in zip(row, kernel)) % p == 0 for row in matrix)
determinant = 0
for perm in permutations(range(5)):
    inversions = sum(perm[i] > perm[j] for i in range(5) for j in range(i + 1, 5))
    term = (-1) ** inversions
    for i, j in enumerate(perm):
        term *= matrix[i][j]
    determinant += term
assert determinant % p == 33

p = 20771
assert quotient(p, 5) == 0
h = [0]
for i in range(1, p):
    h.append((h[-1] + pow(i, -1, p)) % p)
inv5 = pow(5, -1, p)
assert [-inv5 * h[j * inv5 % p - 1] % p for j in range(1, 5)] == [
    14744, 6027, 6027, 14744
]

p, ell = 61, 7
assert set(pow(ell, i, p) for i in range(p - 1)) == set(range(1, p))
exponent = (ell ** (p - 1) - 1) // p
assert exponent % p == quotient(p, ell) == 40
assert quotient(p, 2) == 36


def multiply(left, right):
    result = [0] * p
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[(i + j) % p] += a * b
    return [a % ell for a in result]


one = [1] + [0] * (p - 1)
factor = one.copy()
factor[1] = 5
binary = one
n = exponent
while n:
    if n % 2:
        binary = multiply(binary, factor)
    n //= 2
    factor = multiply(factor, factor)

digit_expansion = one
n, index = exponent, 1
while n:
    n, digit = divmod(n, ell)
    factor = one.copy()
    factor[index] = 5
    for _ in range(digit):
        digit_expansion = multiply(digit_expansion, factor)
    index = index * ell % p

# 长度 p 的向量使用模 X^p-1。模 Phi_p 再减去各项系数相同的向量。
assert binary == digit_expansion
assert len({(coefficient - (i == 19)) % ell
            for i, coefficient in enumerate(binary)}) == 1
~~~

<a id="commuting-lerch-sums-beyond-twice-the-first-denominator"></a>

## 7. 六点轨道上越过首分母两倍的消失区间

**定理。** 设 \(p\ge7\) 是第一情形假想本原整数反例的素指数，底域为 \(K=\mathbf Q(\zeta_p)\)，不限制普通类秩。假定原负比轨道 \(G\) 有六个不同成员。选三个有向循环比 \(t,u,v\)，故 \(tuv=-1\)，它们及各自的倒数恰为 \(G\)。令
\[
 D=\operatorname{lcm}(2,\operatorname{ord}_p(t),\operatorname{ord}_p(u),
                         \operatorname{ord}_p(v)).
\]
设 \(n\ge4,\ 2n<p\)，对所有 \(z\in G,\ 1\le s<n,\ 0\le j<s\) 都有 \(W_{j,s}(z)=0\)。可以取实际首个非零导数分母为 \(n\)。若非负整数 \(w_0\) 满足
\[
  2n+w_0<p,\qquad 2w_0(w_0+1)<2n+w_0,\qquad
                     4w_0^2<\varphi(D),                              \tag{L1}
\]
则对每个 \(1\le r\le2n+w_0\)、每个 \(s\bmod r\) 以及每个 \(z\in G\)，
\[
 C_{r,s}(z):=\sum_{j=0}^{r-1} z^j D_r([sj]_r)=0,\qquad
 D_r(b)=r^{p-2}\bigl(B_{p-1}(b/r)-B_{p-1}\bigr)\bmod p .             \tag{L2}
\]
方括号取最小非负代表，\(D_r\) 的自变量按模 \(r\) 延拓。这里 \(D_1(0)=0\)。若 \((s,r)=1\)，(L2) 即 §2 的原定义；一般 \(s\) 下它是本节的扩充定义。特别地，
\[
 r\le 2n+w_0,\quad r\text{ 为素数},\quad D\nmid r-1
                  \quad\Longrightarrow\quad q_p(r)=0 .             \tag{L3}
\]
在 (L1) 的末项可以用 \(2w_0^2\log3<\log p\) 作为充分条件。事实上模 \(p^2\) 的 Teichmüller 三角形给出 \(2\log p\le\varphi(D)\log3\)，见[原点三个阶的范数估计 (2)](FIRST_CASE_NONRESONANT_PRIME_BASES_AND_UNCONDITIONAL_FIRST_FAILURE.md)。

### 7.1 最早的非零行及其全部因子

记 \(C_r(z)\) 为关于 \(s\) 的整行。\(D_r\) 的反射给 \(C_{r,-s}=C_{r,s}\)；换 \(j\) 为 \(r-j\) 得 \(C_r(z^{-1})=z^{-r}C_r(z)\)。写 \(P_a(X)=1+\cdots+X^{a-1}\)。对 \(g=(r,s)\)，按 \(j\bmod r/g\) 分组，由 \(D_r(gj)=g^{-1}D_{r/g}(j)\) 得
\[
                C_{r,s}(z)=g^{-1}P_g(z^{r/g})C_{r/g,s/g}(z).
\]
对 \(r\le2n\) 的单位 \(s\)，反射后总能取 \(1\le s<n\)（\(r=1\) 直接处理）。由式 (4) 知 \(C_{r,s}(z)=0\)。这是[Granville–Monagan 引理 16(ii)、17，印刷页 342](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=14)的应用，原始定义在[印刷页 337–338](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=9)。上式同时处理非单位。对任一素数 \(\ell<p\)，由 §2 可得
\[
         \sum_{s\bmod\ell} C_{\ell,s}(z)
                 =q_p(\ell)\frac{z^\ell-z}{z-1}.                   \tag{L4}
\]
这既证明 (L2) 到 (L3) 的推论，又给出以下反演所需的条件。

反设 (L2) 有例外，选择最小的 \(r\)，写 \(w=r-2n\)。则 \(1\le w\le w_0,\ 2w(w+1)<r\)。所有 \(C_r(z)\) 只可能在
\[
                  n\le s\le r-n,\qquad (s,r)=1                    \tag{L5}
\]
非零。对每颗素数 \(\ell<r\)，要么 \(q_p(\ell)=0\)，要么 \(z^\ell=z\) 对全部 \(z\in G\) 成立。后一结论来自 (L4)，并未假定共振底数的费马商消失。

### 7.2 在非单位乘子处交换两条行

对 \(d\mid r\) 写 \(m=r/d\)。对每个 \(a\mid d\) 以及 \(x\bmod m\) 置
\[
 F_a(x;z)=\sum_{j=0}^{a-1} C_{ma,x+mj}(z).
\]
首先不作首败假设，证明
\[
 \begin{aligned}
 &\sum_{a\mid d}\mu(d/a)P_{d/a}(z^{ma})F_a(x;z)\\
 &\hspace{6mm}=\sum_{b\mid d}\mu(b)C_{m,bx}(z^d)+L_d(z),\\
 &L_d(z)=
 \begin{cases}
   \displaystyle\frac{q_p(\ell)}m\left(P_r(z)-P_m(z^d)\right)
              &d=\ell^h,\ \ell\text{ 素},\ h\ge1,\\
   0&\text{其余}.
 \end{cases}                                                       \tag{L6}
 \end{aligned}
\]
证明用到 Bernoulli 倍乘公式及 \(pB_{p-1}\equiv-1\bmod p\)，它们给
\[
          \sum_{j=0}^{a-1}D_{ma}(b+mj)=D_m(b)+q_p(a)/m .
\]
对于 \(0\le k<r\)，令 \(g=(a,k)\)。展开 \(P_{d/a}F_a\)，标号为 \(k\) 的 \(z^k\) 项的乘子为
\[
 \sum_{j=0}^{a-1}D_{ma}(k(x+mj))
             =D_m((k/g)x)+q_p(a/g)/m .
\]
这里先约去 \(g\)，再用 \(k/g\) 置换模 \(a/g\) 的剩余类。按 \(\mu(d/a)\) 求和时，若某个 \(\ell^h\Vert d\) 不整除 \(k\)，第一项在 \(v_\ell(a)=h,h-1\) 间相消。因此只余 \(k=dj\)，此时 \(k/g=(d/a)j\)，即 (L6) 的第一和。第二项按素数展开 \(q_p(a/g)\)，每颗素数的贡献都与其他素数的指数无关，故只可能在 \(d=\ell^h\) 时留下 \(q_p(\ell)\mathbf1_{d\nmid k}/m\)。这证明 (L6)。

回到最小的 \(r\)。若 \(d<r\)，(L6) 左侧只余 \(F_d\)。又 \(L_d(z)=0\)，因为唯一需考虑的情形有 \(z^{\ell}=z\)，故 \(z^d=z\) 且 \(P_r(z)=P_m(z^d)\)。因此任取 \(1\le i<r\)，有
\[
      \sum_{s\bmod r} t^{[is]_r} C_{r,s}(u)
        =\sum_{s\bmod r} u^{[is]_r} C_{r,s}(t)
                    \qquad(t,u\in G).                               \tag{L7}
\]
事实上取 \(d=(i,r),\ j=i/d\)。左边按 \(s\bmod m\) 分组，用 (L6) 后为
\[
 \sum_{b\mid d}\mu(b)
       \sum_{\alpha,\beta\bmod m}
       (t^d)^\alpha (u^d)^\beta
                   D_m(b j^{-1}\alpha\beta),
\]
其中两个指数用 \(0,\ldots,m-1\)，\(j^{-1}\) 在模 \(m\) 下取。这个式子对称。只对单位 \(i\) 交换求和不足以保证下一步所需的连续方程。

### 7.3 连续方程和三个循环坐标比

对 \(a=1,\ldots,w,\ a\equiv r\bmod2\) 写
\(c_{t,a}=C_{r,(r-a)/2}(t)\)，其余 \(a\) 视为零。中点 \(r/2\) 若为整数，则为非单位。由 (L5)，非零 \(c_{t,a}\) 必有 \((a,r)=(2,r)\)。在 (L7) 取 \(i=2j,\ 1\le j\le2(w+1)\)。这些 \(i<r\)，当 \(w=1\) 用 \(r\ge9\)，其余由 \(2w(w+1)<r\) 得到。又 \(aj<r\)，故
\[
 \sum_a c_{t,a}\big(u^{aj}+u^r u^{-aj}\big)
       =\sum_a c_{u,a}\big(t^{aj}+t^r t^{-aj}\big).                 \tag{L8}
\]
两边合计至多 \(4\lceil w/2\rceil\le2(w+1)\) 个非零底数。将相同底数合并，按 \(j\) 作 Vandermonde 反演，每个底数的系数分别相等。

称阶大于 \(2w\) 的比为大阶比。三个循环比中至少两个是大阶比。否则以两个小阶比及 \(-1\) 生成全部，得 \(D\le8w^2\)，与 \(\varphi(D)\le D/2\) 和 (L1) 冲突。对大阶比 \(u\)，所有 \(u^{\pm a}\) 两两不同，所以一旦某条 \(C_r(t)\) 非零，(L8) 迫使每个大阶比的行非零。由取逆公式，可从三个循环比中选大阶的 \(t,u\)，并取 \(c_{t,a}\ne0\)。匹配 \(u^a\) 及其逆底数的系数可得
\[
             u^a=t^{\epsilon b},\qquad u^r=t^{\epsilon r},
       \qquad 1\le b\le w,\quad \epsilon\in\{1,-1\}.                \tag{L9}
\]
确实正向匹配的两个系数之比为 \(t^r\)，反向则为 \(t^{-r}\)。

若第三个 \(v\) 阶至多 \(2w\)，则 \(t^{a+\epsilon b}=(-v)^{-a}\)。当 \(a+\epsilon b\ne0\)，在 \(\langle-1,v\rangle\) 的商中计 \(t\) 的阶，得 \(D\le4w\cdot2w\)，仍与 (L1) 冲突。当 \(a+\epsilon b=0\)，有 \((tu)^a=(tu)^r=1\)，故 \(tu=\pm1\)，排除。

若 \(v\) 也是大阶比，同一个 \(a\) 给 \(v^a=t^{\eta c},\ v^r=t^{\eta r}\)。令 \(J=a+\epsilon b+\eta c\)，则 \(t^J=(-1)^a\)。若 \(J\ne0\)，有 \(\operatorname{ord}_p(t)\mid 2|J|\) 且 \(u^a,v^a\in\langle t\rangle\)，故 \(D\le 2|J|a\le6w^2\)，矛盾。因此 \(J=0\)。当 \(r\) 奇时三项全奇；当 \(4\mid r\) 时由 (L5) 三项均为 \(2\bmod4\)。只剩 \(r=2m,\ m\) 奇，且 \(1+\epsilon+\eta=\pm1\)。因 \(tuv=-1\)，(L9) 及其对 \(v\) 的版本给 \(t^r=u^r=v^r=1\)。

### 7.4 最后的偶分母用半分母消去

此时 \(t\) 的阶恰为 \(r\)。若其阶为真因子 \(b\mid r\)，取单位 \(s\)，在 \(C_{r,s}(t)\) 内按 \(j\bmod b\) 分组。由 §7.2 的倍乘公式，结果为 \(C_{b,s}(t)+P_b(t)q_p(r/b)/b=0\)，与 \(C_r(t)\ne0\) 冲突。因此 \(D=r\)。

对模 \(m\) 的函数置
\[
        (T_y f)(s)=\sum_{j=0}^{m-1}y^j f(sj).
\]
所有 \(T_y\) 及所有伸缩 \(s\mapsto ks\) 彼此交换。由 (L6) 取 \(d=2\)，
\[
 F_2(s;t)=C_{m,s}(t^2)-C_{m,2s}(t^2),\qquad T_t F_2=0,
\]
因为 \(T_t D_m=C_m(t)=0\)。由 (L5)，\(F_2\) 偶且只支持在模 \(m\) 的 \(\pm1,\ldots,\pm w/2\) 上。合并时两个原标号相隔 \(m>w\)，故 \(F_2\ne0\)。对 \(1\le i<2m/w,\ (i,m)=1\)，在 \(s=i^{-1}\bmod m\) 处计算 \(T_tF_2=0\)，用 \(t^m=-1\) 得
\[
          \sum_{b=1}^{w/2} F_2(b;t)
                         \big((t^i)^b-(t^i)^{-b}\big)=0 .          \tag{L10}
\]
乘 \((t^i)^{w/2}\) 后是次数至多 \(w\) 的非零多项式。不同 \(i\) 给不同根。容斥给 \(i\) 的数目至少 \(2\varphi(m)/w-2^{\omega(m)}\)，其中 \(\omega\) 数不同素因子。因 \(m\) 奇，\(2^{\omega(m)}\le\sqrt{2\varphi(m)}\)，逐个素幂比较即可。又 \(\varphi(m)=\varphi(D)>4w^2\)，故根数大于 \(w\)，矛盾。这证明了 (L2)。

**对实际首分母的附加行。** 对每个 \(1\le a\le w_0,\ (a,n)=1\)，在 (L2) 取 \(r=2n+a,\ s=n\)，由 (4) 得
\[
          \sum_{j=1}^{n-1} t^{[j/n]^+_{2n+a}} W_{j,n}(t)=0
                         \qquad(t\in G).                            \tag{L11}
\]
故任一非全轨道共振、费马商非零的素底数都严格大于 \(2n+w_0\)。本节从同一导数前缀得到这些附加条件，未证明加行矩阵总满秩。三点轨道只有一个非平凡的大阶逆对，(L9) 中的两对匹配不再可用。

**复算。** [整数脚本](verify_first_case_central_support.py)直接用调和前缀求 \(D_r\)，在 \(37107\) 组 (L6) 中有 \(10410\) 组的修正非零。另核对 \(21888\) 组保留修正的交换式及 \(800\) 组短支撑矩阵。形式例 \(p=2693,\ r=1346,\ w=12,\ (t,u,v)=(2677,2437,2407)\) 满足乘积和阶条件；只用 (L8) 留一维核，加入 (L10) 后为零。这个例子只检验两个线性步骤的区别。
