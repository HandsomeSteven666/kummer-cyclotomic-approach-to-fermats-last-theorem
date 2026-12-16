# 导子七的三次单位与第一情形对角轨道的缺项

第一情形指非零整数的本原解 \(x^p+y^p+z^p=0,\ p\nmid xyz\)。本稿给出两个可直接排除的分支。

* 置 \(\alpha=2\cos(2\pi/7)\)，\(A_n=|N_{\mathbf Q(\alpha)/\mathbf Q}(\alpha^n-1)|\)。若 \(p>7\) 是某个 \(A_n\) 的素因子，乘以 \(\alpha^n-1\) 的整数矩阵有一个 Smith 因子恰含一位 \(p\)，则指数 \(p\) 的第一情形成立。特别地，\(A_n\) 本身为大于七的素数时一律排除。这个条件对全部有序坐标轨道适用。
* 对假想第一情形反例的三点轨道，\(p>500000\) 时，每个 \(m=3,5,\ldots,73\) 以及 \(m=111,283\) 均强迫 \(p^2\mid |A^{(m)}(K)|\)，其中 \(K=\mathbf Q(\zeta_p)\)，\(A^{(m)}(K)\) 是普通类群的奇权 \(m\) 分量。特别是 \(B_{p-3},B_{p-5},\ldots,B_{p-73}\) 的 36 个高端指标全部不规则。此前 5050 个指标的对角窗口在这一区间内仍给一个可能缺项；本稿将它排除。配合既有六点、两点结果，这 36 个指标适用于所有第一情形反例。[原窗口与轨道分类](FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md)

## 1. 从七行调和和到一个三维整数递推

用 Dilcher–Skula 的第一情形必要条件。对 \(p>7\) 的假想反例，七个和
\[
                    \sum_{kp/7<i<(k+1)p/7}\frac1i=0\pmod p,
                       \qquad 0\le k<7
\]
都消失。其原定理覆盖每个分母 \(N\le46\)。在第 \(k\) 个区间将 \(i\) 换成 \(j=7i-kp\)，即知 \(1\le j<p,\ j\equiv-kp\bmod7\) 的倒数之和也为零。令 \(\zeta=\zeta_7\)。按 \(j\bmod7\) 分组，对每个整数 \(a\) 都有 \(\sum_{j=1}^{p-1}\zeta^{aj}/j=0\bmod p\)。由二项系数 \(\binom pj/p\equiv(-1)^{j-1}/j\bmod p\)，在 \(\mathbf Z[\zeta]\) 中得到
\[
                          (1-\zeta^a)^p\equiv1-\zeta^{ap}\pmod {p^2}.
\]
三次单位 \(\alpha=\zeta^{-1}(1-\zeta^4)/(1-\zeta^2)\) 的分母在 \(p\) 上可逆。故 \(\alpha^p\equiv\sigma_p\alpha\bmod p^2\)，其中 \(\sigma_p(\zeta)=\zeta^p\)。这一步是已知首导子同余的特例，本稿使用它检验整数矩阵的初等因子。[Dilcher–Skula 原文](https://doi.org/10.1090/S0025-5718-1995-1248969-6) · [圆分单位的当地幂条件](FIRST_CASE_LERCH_EXTENSIONS_AND_CLASS_CHARACTERS.md)

写 \(F=\mathbf Q(\alpha)\)。有 \(\mathcal O_F=\mathbf Z[\alpha]\)：全体 \(\zeta^i+\zeta^{-i}\) 由首一的 Chebyshev 递推得到，且它们和 1 张成复共轭固定的整格。具体可取 \(\zeta,\zeta^2,\ldots,\zeta^6\) 为全圆分整数环的整基，复共轭将其两两置换。由 \(\sum_{i=0}^{6}\zeta^i=0\) 得
\[
                       P(X)=X^3+X^2-2X-1,\qquad P(\alpha)=0.
\]
因此只用三个整数就能复算。将 \(a+b\alpha+c\alpha^2\) 乘 \(\alpha\) 的变换为 \((a,b,c)\mapsto(c,a+2c,b-c)\)。置 \(j=\min(p\bmod7,(-p)\bmod7)\)。把 \(X^p-C_j(X)\) 对 \(P(X)\) 取余，其中
\[
                C_1=X,\qquad C_2=X^2-2,\qquad C_3=1-X-X^2 .
\]
三个余系数均为 \(p\) 的倍数。假想第一情形反例要求三者均为 \(p^2\) 的倍数。反向若其中一个除以 \(p\) 后非零模 \(p\)，即得该指数的反证。

## 2. 素因子的重数与惯性次数

对 \(n\ge1\)，考察 \(\alpha^n-1\) 在 \(\mathcal O_F\) 上的乘法矩阵。因 \(\alpha\) 为非挠单位，其行列式非零。设 \(p>7\)，且 \(p\) 上各素的剩余次数为 \(f\)，即 \(p\equiv\pm1\bmod7\) 时 \(f=1\)，否则 \(f=3\)。在每颗 \(\mathfrak q\mid p\) 处，反复作 Frobenius 得 \(\alpha^{p^f-1}\equiv1\bmod{\mathfrak q}^2\)。若 \(\alpha^n\equiv1\bmod\mathfrak q\)，则 \((\alpha^n)^{p^f-1}\equiv1\bmod{\mathfrak q}^2\)，而 \(p^f-1\) 可逆，展开一次即得 \(\alpha^n\equiv1\bmod{\mathfrak q}^2\)。这里允许 \(p\mid n\)。

因为 \(p\) 在 \(F\) 不分歧，\(\mathcal O_F\otimes\mathbf Z_p\) 分成各个不分歧局部整数环。在 \(\mathfrak q\) 分量，乘法矩阵与 \(p^{v_{\mathfrak q}(\alpha^n-1)}\) 乘一个可逆矩阵等价，所对应的 \(f\) 个 Smith 赋值全相等。因此，若 \(p\) 是第一情形反例指数，矩阵的每一个正 Smith 赋值都至少为二。若模 \(p\) 的余核维数为 \(r\)，便要求 \(v_p(A_n)\ge2r\)。特别是惰性素的必要赋值为至少六。

这个判据给出一整族素数值的排除，无需对 \(n\) 另设上界。取矩阵行列式与素性证明逐项复算，在 \(1\le n\le337\) 中恰有四个 \(A_n\) 是超过 \(2^{64}\) 的素数，其下标为 \(79,107,191,337\)。例如
\[
 A_{79}=5974908775224406737314214943,\qquad
 A_{107}=41793326302255959426680463578475094327 .
\]
四个指数的第一情形皆由本判据排除。这个论证与 Sun–Sun 对 Fibonacci、Lucas 素数指数的判据使用不同次数的单位。未证明该三次序列有无穷多个素数项。[Sun–Sun，*Fibonacci numbers and Fermat's last theorem*](https://doi.org/10.4064/aa-60-4-371-388)

再取明确的非正则素数
\[
       p=159562251828620181390358590156239282938769,\qquad
       B_{66}=\frac{9229p}{64722}.
\]
此处 \(p\equiv5\bmod7\)，故惰性。由于 \(N_{F/\mathbf Q}\alpha=1\)，假想解要求在 \(n=p^2+p+1\) 时 \(\alpha^n=\alpha^{p^2}\alpha^p\alpha\equiv1\bmod p^2\)。实际模 \(p\) 确实等于一，但 \((\alpha^n-1)/p\) 的常数坐标为
\[
                     97420423517730150487713371922943666439337
                     \pmod p .
\]
它非零，故 \(v_p(A_n)=3\)。同一素数还有一个较短的独立核对：模 \(p^2\) 作二进制乘方，给 \(q_p(2)\equiv30066128231297532340892850404150668104936\bmod p\)，故它也违反经典的 Wieferich 必要条件。这个例子的三次范数读数表明，只检查 \(p^2\mid A_n\) 会留下已可排除的情形。素性、Bernoulli 等式及整个三维向量见[整数复算](verify_first_case_cubic_unit_prime_divisors.py)。

## 3. 高端 Bernoulli 窗口的完全分解证书

令 \(T_0=1,\ T_n=\sum_{k=0}^{n-1}\binom nk T_k\) 为有序 Bell 数。在对角轨道 \(\{-1,2,1/2\}\) 上，前稿证明若 \(p\nmid T_{m-1}\)，则奇权 \(m\ge3\) 活动，且 \(p^2\mid |A^{(m)}(K)|\)。活动还使三处的 \(D_m(t)=\sum_{j=1}^{p-1}t^j/j^m\) 均为零，并迫使 \(p\mid\operatorname{num}(B_{p-m})\)。[奇权二次整除](FERMAT_FIRST_CASE_THREE_POINT_AGGREGATE_RECIPROCITY.md) · [有限对数的互补条件](FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md)

对 \(m=3,5,\ldots,73\) 及 \(111,283\)，取上述递推得到 \(T_{m-1}\)，重建其完整素因子分解。这 38 行共有 70 颗不同的 \(p>500000\) 候选，最大因子有 608 位。对全部 70 颗，第一节的三维剩余向量均非零；分别以底数二重算，也都有 \(2^{p-1}\not\equiv1\bmod p^2\)。因此任一第一情形反例都不可能在这 38 行留下例外。证书逐项核验因子乘积，并以证明性素数检验核验每个因子。[完整因子表](first_case_diagonal_exception_factors.csv) · [FLINT 的精确素性检验](https://flintlib.org/doc/fmpz/index.html#primality-testing)

具体地，三点上的 \(D_1,\ldots,D_{74}\) 全部消失，因为偶数行由既有 5050 窗口给出。原稿中的半区间乘积 \(\prod_{j=1}^{(p-1)/2}(1-X/j)^{-1}\) 于是模 \(X^{75}\) 恒等于一。若整个 5050 窗口仍有一个正则高端指标 \(p-e\)，其奇数 \(e\) 至少为 75，并且不等于 \(111,283\)。这不决定其余未完全分解的权，也未排除一般三点轨道。

## 4. 在惰性剩余域中排除小乘法阶

同一个判据还能只用模 \(p\) 的乘法阶来排除指数。取 \(\ell\in\{7,11,23\}\)，\(d=(\ell-1)/2\)，\(F_\ell=\mathbf Q(\zeta_\ell)^+\)，\(\alpha_\ell=\zeta_\ell+\zeta_\ell^{-1}\)。设 \(p>46,\ p\not\equiv\pm1\bmod\ell\)。由于 \(d\) 是素数，\(p\) 在 \(F_\ell\) 惰性。写 \(o_p(\alpha_\ell)\) 为其在 \(\mathbf F_{p^d}^\times\) 中的乘法阶。置
\[
 M_\ell=\prod_{a=1}^d\max\{1,|2\cos(2\pi a/\ell)|\}.
\]
若指数 \(p\) 有第一情形反例，则对每个满足
\[
 T\in\mathbf Z_{\ge0},\qquad 2^d M_\ell^{(d-1)T}<p^{2d}
\]
的 \(T\)，都有 \(o_p(\alpha_\ell)\ge(T+1)^{d-1}\)。特别可不算实对数，直接用充分条件 \(2^{1+(d-1)T}<p^2\)。导子 23 的下界是十次幂，适用于模 23 除 \(0,1,-1\) 外的全部 20 个剩余类。

证明。以 \(\sigma\) 记 \(p\) 的 Frobenius。对 \(\alpha_\ell\) 的 \(d\) 个共轭，唯一的有理乘法指数关系方向是全一向量。事实上，单位模挠点张量 \(\mathbf Q\) 后，从 \(\mathbf Q[C_d]\) 到这组单位所张空间的映射杀掉范数和；其余直和因子 \(\mathbf Q(\zeta_d)\) 为单模，且 \(\alpha_\ell\) 有绝对值大于一的嵌入，故其余因子上单射。因此 \(\sigma^i\alpha_\ell\ (0\le i<d-1)\) 乘法独立。它们模 \(p\) 都是 \(\alpha_\ell\) 的幂。若以 \(0,\ldots,T\) 为每个指数的 \((T+1)^{d-1}\) 个乘积中有两个模 \(p\) 相同，则其比值 \(\beta\ne1\)。第一节的证明对分母 \(\ell\le46\) 原样成立，各共轭模 \(p^2\) 都是阶与 \(p\) 互素的单位。因此 \(\beta=1\bmod p^2\)，给出
\[
    p^{2d}\le |N_{F_\ell/\mathbf Q}(\beta-1)|
              \le 2^d M_\ell^{(d-1)T}.
\]
末步逐嵌入用 \(|z-1|\le2\max(1,|z|)\)，并用单位取逆与共轭均保持 Mahler 测度。与假设矛盾。若只从普通剩余域中的碰撞出发，同一范数论证的左端仅为 \(p^d\)；上述模 \(p^2\) 提升使阶下界能适用更大的 \(T\)。
