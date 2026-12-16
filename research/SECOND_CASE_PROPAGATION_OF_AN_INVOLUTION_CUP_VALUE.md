# 一个变号方向时，非零杯积值可沿对合下降逐层保持

设 \(p\equiv1\bmod4\)，\(K=\mathbf Q(\zeta_p)\)，\(F=K^+\)，\(g=(p-1)/2\)。在 \(F\) 上用 \(\sigma\) 表示唯一的阶二自同构，选 \(v\bmod p\) 使 \(v^2=-1\)，则 \(\sigma\) 对应于 \(v\)。在实不分歧根式空间 \(R\) 中，假设 \(\sigma\) 的变号空间恰为一维，记为 \(\mathbf F_p E\)，其 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 权为 \(k\equiv2\bmod4\)。本稿不限制 \(\sigma\) 不变空间的维数。这里的“变号”专指实域上的这个对合。

令 \(t=AB/(A+B)^2\)，只考虑 \(\sigma(t)=t\) 的规范实态。整数反例给出这样的初态。以 \(X=b^2\in\Gamma=(\mathbf F_p^\times)^2\) 作标签，写 \(x_b=(2-\zeta_p^b-\zeta_p^{-b})^{-1}\)，在 \(p\) 外虚单位的实幂类空间中置
\[
       P_X=[x_b-t],\qquad C_X=[x_{vb}-x_b],\qquad
       \bar P=g^{-1}\sum_X P_X .
\]
于是 \(P_{-X}=\sigma P_X\)，所有 \(P_X-\bar P\) 都在 \(R\)，每个 \(P_{-X}-P_X=[n_{vb}/n_b]\) 都在 \(\mathbf F_p E\)。又 \((n_{vb}/n_b)-1\) 的幂类等于 \(C_X-P_X\)。若这一比值开根，取唯一实根 \(r\) 后有 \(\sigma r=r^{-1}\)，后继参数 \(t'=-r/(r-1)^2\) 仍被 \(\sigma\) 固定。因此只取这种标签对就能逐步使用同一论证。[对合及原域后继](SECOND_CASE_INVOLUTION_DESCENT.md) · [整体虚单位与坐标均值](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

固定任一实圆分 \(p\)-单位类 \(z\)，令 \(\psi(q)\in\mathbf F_p\) 是杯积 \((z,q)_S\) 在 \(E\) 所定的 Artin 字符上的值（按固定 \(\zeta_p\) 取指数）。定义
\[
       d_X=\psi(P_X-C_X),\qquad m=\psi(\bar P-2[p]).
\]
对每个这种实态，以下三式同时成立：
\[
 \frac1g\sum_X d_X=m,\qquad
 d_X\ne0\ \Longrightarrow\ [n_{vb}/n_b]=0,\qquad
 m'=2d_X\ \text{于以该标签对取得的后继态}.                 \tag{1}
\]
第一式来自 \(\frac1g\sum_X C_X=2[p]\)。事实上 \(x_{vb}-x_b\) 是实圆分 \(p\)-单位，随 \(b\) 构成一条完整轨道。其平凡权投影是 \(-e_0[\kappa]\)，\(\kappa=(1-\zeta_p)(1-\zeta_p^{-1})\)，且 \(\mathrm N_{F/\mathbf Q}\kappa=p\)，故 \(-e_0[\kappa]=-g^{-1}[p]=2[p]\)。第二式由实际补数零化等式 \(M((n_{vb}/n_b)-1)[n_{vb}/n_b]=0\) 和变号空间只有一维得到。最后，所有实态均满足 \(\bar P=2[p]-2[A^p+B^p]\)，新态的 \(A',B'\) 为 \(r,-1\)，故 \(\bar P'=2[p]+2(P_X-C_X)\)。最后一步无需假设其他标签的值。[逐边零化，第 9 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [均值的根理想推导，第 4 节](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

**下降定理。** 给定一个对合不变参数的实际规范态，只要有一条上述对合边满足 \(d_X\ne0\)，就得到矛盾。第一步按 (1) 严格下降，后继的 \(m'\ne0\)。因为它是后继全部 \(d_X\) 的平均，其中至少一项仍非零；再用 (1) 即可无限重复。支撑是非负整数，每步严格减少。特别地，假想的整数反例必须使所有对合边的 \(d_X\) 对每个测试 \(z\) 都为零。这一步在同一实域中持续传递，允许以后的 \(A',B'\) 为非有理元素。它也说明单个 \(d_X=0\) 不能充当开根失败的证据。

**一个与状态坐标无关的算术推论。** 取纯权 \(\ell\) 的 \(z\)，令 \(s\equiv2-k-\ell\bmod p-1\)，取 \(0\le s\le p-3\) 的偶代表。设 \(4\mid s,\ s\ge4\)。置 \(h=s/2,\ \theta_s=e_s[1-\zeta_p]\)，并假定
\[
 \psi(\theta_s)\ne0,\qquad
 2^{h+1}(-1)^{h/2}-4\not\equiv0\bmod p,\qquad
                       \psi(R_s)=0.                                \tag{2}
\]
最后一项在 \(R_s=0\) 时自动成立，尤其在 \(s\) 为正则指标时成立。此时所有对合不变态都存在一条 \(d_X\ne0\) 的边，从而该 \(p\) 的第二情形成立。证明中 \(\psi\) 只读权 \(s\)，因为输入还有权 \(\ell\) 的 \(z\) 和权 \(k\) 的 \(E\)。所有 \(P_X-\bar P\) 都在 \(R\)，(2) 遂使 \(\psi(P_X)\) 与 \(X\) 无关。另一方面，圆分单位差的权公式给出
\[
 e_s C_X=\big((v+1)^s+(v-1)^s-2v^s-2\big)X^h\theta_s
        =\big(2^{h+1}(-1)^{h/2}-4\big)X^h\theta_s .
\]
这里用 \((v+1)^2=2v,\ (v-1)^2=-2v\)，且 \(h\) 是偶数。因为 \(0<h<g\)，\(X^h\) 在 \(\Gamma\) 上非常数，所以 \(\psi(C_X)\) 不能恒等于 \(\psi(P_X)\)。事实上 \(\psi(P_X)=\psi(C_X)\) 至多有 \(\gcd(h,g)\) 个标签解，至少有 \((g-\gcd(h,g))/2\) 对对合边可用。[圆分差的纯权公式，第 10 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

当 \(p\equiv5\bmod8\) 时，(2) 的模 \(p\) 标量自动非零。它为零等价于 \((-4)^{s/4}=2\bmod p\)，但 \(-4=(1+v)^4\) 为四次幂，而 \(2\) 是二次非剩余。特别地，若取 \(z=[p]\)，则 \(s=p+1-k\)。若这个互补指标正则，且 \(([p],[1-\zeta_p])_S\) 在变号方向 \(E\) 上非零，该指数的第二情形随即成立，不需限制不变方向的个数。对 \(p<1000\) 所需杯积非零可用 Sharifi 的有限范围定理。[Sharifi，推论 5.9](https://arxiv.org/pdf/math/0501236#page=27)

当 \(R_s\) 非零并且能被 \(\psi\) 检出，(1) 仍要求假想解满足 \(\psi(P_X)=\psi(C_X)\) 于全部标签。对有理整数初态，\(P_X=\sigma_bP_1\)，故对上述 \(s,\ell\)，此要求等价于指定值 \(\psi(P_1)=(2^{h+1}(-1)^{h/2}-4)\psi(\theta_s)\)。此处尚无一般排除这项相等的证明。第一情形缺少 (1) 第二式所需的实不分歧根式条件；相对类秩较大时，也须另行核验第一情形的判据。

## 1. 从一层的实际权启动整条下降

沿用上文的唯一变号线 \(\mathbf F_pU=R^-\)、\(P_X,\bar P,C_X\)。设 \(W=\langle P_X-\bar P:X\in\Gamma\rangle\subset R\) 是某一个对合态的实际空间。令 \(s\) 为 \(4\) 的正倍数，\(4\le s\le p-3\)，取纯权实圆分 \(p\)-单位 \(z\) 使
\[
 \psi(q)=H(z,q,U),\qquad \psi(\theta_s)\ne0,\qquad
 \mathrm{wt}(z)+s+\mathrm{wt}(U)\equiv2\bmod(p-1),\qquad
 \gamma_s=2(-4)^{s/4}-4\ne0\pmod p.
\]
在 \(p\equiv5\bmod8\) 时最后的标量条件自动成立。此处 \(H(z,c,V)\) 为上文的杯积 Artin 读数，\(V\) 在最后一槽。

**单态条件【本稿推导】。** 若 \(\psi(W)=0\)，则该态不能存在。事实上所有 \(\psi(P_X)\) 等于 \(\psi(\bar P)\)，而
\(\psi(C_X)=\gamma_s X^{s/2}\psi(\theta_s)\)
是非常数函数。故至少一条对合边具有 \(d_X\ne0\)；其后继的平均值为 \(2d_X\ne0\)，同一测试可以逐步选出新的非零边，得到无限严格下降。这里仅须在出发的那一态证明 \(\psi(W)=0\)，以后每一态依靠平均值选边。若 \(W=0\)，条件直接满足；对三条整数边的全部复因子已经开根的分支，中央轨道即给这样的起点。[三边的原域根，第 4 节](SECOND_CASE_SIDE_ORBITS_AND_THE_LINEAR_PRIMES_OF_THE_HIGH_COORDINATE.md)

有三个可在出发态直接核对的充分条件。

1. 设 \(r\) 为该态 \(X\mapsto[n_a/n_1]\) 的非恒定 Fourier 频率数，\(r\ge1,\ g\ge2B_r\)，其中 \(B_r=(3r+1)(8r^2-2r-1)+r+2\)。若 \(U\) 有圆分 \(p\)-单位代表，则 \(\psi(W)=0\)。事实上频率定理给 \(W\subset R_0\)，这里 \(R_0\) 消去两枚圆分 \(p\)-单位的所有杯积。对 \(V\in W\)，两根式槽的交替性给 \(H(z,V,U)=-H(z,U,V)=0\)。更一般地只须 \(H(z,U,R_0)=0\)。实际包全为零时无需对 \(U\) 加圆分代表假设。[稀疏行定理，第 3–4 节](SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md)
2. 在有理整数起点，若 \(m=\dim W\le5,\ U\in W\)，且 \(z=\theta_\ell\) 的有效权 \(\ell\ge4\)，则四、五维定理给 \(H(z,W,U)=0\)。这在环境正部有任意多权的情况下成立。[实际维数至多五的消失定理](SECOND_CASE_THE_FOUR_DIMENSIONAL_ACTUAL_INTEGER_RADICAL.md)
3. 在有理整数起点，若 \(m>0\)，每个实际半权均大于 \(B_m\)，且 \(z=\theta_\ell,\ \ell\ge4\)，则外部测试消失式给 \(H(U,z,V)=0\) 对每个 \(V\in W\) 成立。交换前两槽及末两根式槽即得 \(\psi(V)=0\)，此处允许 \(U\) 在实际包之外。[任意实伪单位做第一输入，第 3 节式 (5)](SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md)

## 2. 未被排除的状态在指定权上须取什么值

保留上节的 \(z,s,U\) 与 \(\gamma_s\)。若假设存在对合态，则所有 \(d_X\) 必为零，否则已由平均值反证。从而
\[
 \psi(P_X-\bar P)=\gamma_s X^{s/2}\psi(\theta_s)
                 \qquad(X\in\Gamma).                               \tag{2}
\]
这里用 \(0<s/2<g\) 消去了 \(X^{s/2}\) 的平均。这个等式给出实际幂类在该权的整个投影：
\[
                   e_s(P_X-\bar P)=\gamma_s X^{s/2}\theta_s.         \tag{3}
\]
为证，\(\psi(\theta_s)\ne0\) 保证圆分类 \(\theta_s\) 全局非零。非平凡偶权的实单位格秩一，逐权圆分单位指数公式保证此时实类群权 \(s\) 的 \(p\) 部为零。实 \(p\) 外伪单位在该权上都由同权单位表示：把 \(p\) 外赋值除以 \(p\) 得一个被 \(p\) 杀死的 \(S\)-理想类，权 \(s\) 的这一群为零；唯一野素主理想且只增加平凡权。因此该权的伪单位空间就是 \(\mathbf F_p\theta_s\)。\(\psi\) 仅读此权且在它上面单射，(2) 便给 (3)。特别地 \(\theta_s\in R\)，\(s\) 必是不规则指标。等式对任意后继只约束该一个权，并不要求该态的全体标签构成有理整数的共轭轨道。[逐权单位指数及所用文献](FERMAT_SELF_FACTOR_AND_FIXED_CIRCULAR_UNITS.md) · [Greither 的实类群与圆分单位商公式](https://aif.centre-mersenne.org/articles/10.5802/aif.1299/)

在整数起点令 \(V_s=e_s[n_1]\)。有 \([n_a]=\sigma_a[n_1]\)，且 \(P_X-\bar P=[n_a]\)，因为 \((A+B)^2\) 是有理公因子、\(\prod_{a/\pm} n_a\) 是有理 \(p\) 次幂。因此 \(V_s=\gamma_s\theta_s\)。每个满足上节条件的 \(s\) 都贡献一个非零实际权；若有 \(b\) 个不同的这种 \(s\)，则 \(m\ge b\)。对任一可开根的标签对 \(X,Y\)，还有 \((X/Y)^{s/2}=1\) 对这些权同时成立。

**用一对不变圆分单位排除小维整数点。** 设两个不同的非平凡有效权 \(s,\ell\) 均被四整除，\(H(\theta_\ell,\theta_s,U)\ne0\)，且 \(\gamma_s,\gamma_\ell\ne0\)。交换两个输入，(3) 同时给 \(V_s=\gamma_s\theta_s,\ V_\ell=\gamma_\ell\theta_\ell\)。所以
\[
          H(V_\ell,V_s,U)=\gamma_\ell\gamma_s
                             H(\theta_\ell,\theta_s,U)\ne0.          \tag{4}
\]
若实际维数 \(m\le5\) 且 \(U\) 有圆分单位代表，则 \(U\) 是其唯一纯权上的 \(\theta_k\) 的非零倍数，其中 \(k\) 是不规则指标、\(k\ge4\)。由于 \(V_\ell,V_s\in W\)，两次交替将 (4) 化为 \(H(U,V_\ell,V_s)\ne0\)，与 \(W\) 上全部有效圆分交替形式消失矛盾。这一步允许 \(U\notin W\)。若 \(U\in W\) 也可直接用内部三元形式消失。于是这种非零对迫使整数起点实际维数至少六。在 \(p\nmid h(F)\) 时，实不分歧根式每权都来自圆分单位：实类群的 \(p\) 部为零先给每个伪单位以 \(p\)-单位代表，再用圆分单位的指数素于 \(p\)。所需那一对不变输入的杯积非零仍是单独的算术条件。若 \(p\equiv1\bmod8\)，也须核对两个 \(\gamma\)；一般内部高次非消失定理允许两个输入同时在对合下变号。
