# 唯一低重数素在原圆分域的二阶 Artin 符号及在根式域中的分裂商

设 \(p\ge11\)，\(a^p+b^p+c^p=0\) 是本原非零第二情形整数解，例外坐标的 \(p\) 赋值为三。记 \(s=a+b+c,\ g=\gcd(s,ab+bc+ca)>0,\ F=\mathbf Q(\rho),\ K=\mathbf Q(\zeta_p),\ E=FK\)，其中 \(\rho\) 为本原三次单位根。假设三个互素正整数 \((b^2+bc+c^2)/g\) 及其轮换的全部素因子中，恰有一颗 \(q\) 的重数 \(n\) 素于 \(p\)。取该轴为第一轴，另外两条有向轴约去公因子后为 \(x^p,y^p\)，其中 \(x,y\in\mathbf Z[\rho]\) 互素。再设
\[
         q\mid N_{F/\mathbf Q}D_1,\qquad D_1=(x^p+y^p)/(x+y).
\]
在三循环、普通 \(p\) 类秩六且奇权杯积全零的 A、D 分支，这最后一项来自两幂行有权乘积的第二位非零，以及各轴素的权一首位全零。一般谱也可用两幂行稿式 (17) 所列权分离条件。以下在其他谱上单独要求上述素因子条件。[两幂行及其权一塔，第 8 节](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md) · [单例的严格适用条件与分解](SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

## 1. 原圆分域中的一个循环 \(p^2\) 类域【本稿推导】

写 \(\omega\) 为模 \(p\) 圆分特征，\(r_j=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)^{\omega^j}\)。在项目的三循环 A 型中，奇权 \(d,-d\) 的维数为三、一，实权 \(1-d\) 的维数为二，\(p\equiv d\equiv1\bmod3\)。若
\[
               2^{1+d}\ne1\bmod p,\qquad 3^{1+d}\ne1\bmod p,          \tag{1}
\]
则 \(q\) 在 \(K\) 上 **Galois 群取 \(\omega^{-d}\) 作用的唯一循环 \(p^2\) 次不分歧扩张中完全分裂**。这里“唯一”只在所指定的特征分量内使用。即使该分量阶更高，结论仍适用于其唯一 \(p^2\) 次商。

先记录一般的二阶读数。令 \(\alpha\in\mu_3\) 是 \(x/y\) 在两幂行稿中的 \(p\) 进 Teichmüller 部分，令 \(m=(x+\zeta_p y)/(\alpha+\zeta_p)\)。在 \(E\) 中，\((m)\) 的理想分解包含每个有理素 \(\ell\mid ND_1\) 上方恰一颗 \(\mathfrak L_\ell\)，其赋值 \(n_\ell=v_\ell(ND_1)\) 即原轴重数。所有这些素在 \(E/\mathbf Q\) 一次，故 \((N_{E/K}m)=\prod_\ell\mathfrak l_\ell^{n_\ell}\)，其中 \(\mathfrak l_\ell=\mathfrak L_\ell\cap K\)。前稿已由全部虚单位的互反证明 \(q\) 在 \(K\) 或 \(E\) 的初等 Hilbert \(p\) 类域完全分裂。对 \(K\) 的任何普通类群特征 \(\theta:\mathrm{Cl}(K)\to\mathbf Z/p^2\)，在该主理想取加法 Artin 符号并除以 \(p\)，得
\[
 n\,\frac{\theta(\mathfrak l_q)}p
    =-\sum_{\substack{\ell\mid ND_1\\v_p(n_\ell)=1}}
       \frac{n_\ell}p\,\bar\theta(\mathfrak l_\ell)
                    \quad\text{于 }\mathbf F_p,\qquad \bar\theta=\theta\bmod p.
                                                                    \tag{2}
\]
在 \(E\) 中将 \(N_{E/K}m,\mathfrak l_\ell\) 换成 \(m,\mathfrak L_\ell\) 得同式。若二阶读数非零，必有另一颗实际有理素 \(\ell\mid ND_1\)，重数恰被 \(p\) 整除一次，且在同一字符的第一次数 \(p\) 子域不分裂。求和须保留 \(x+\zeta_p y\) 选取的方向。[带标记的理想分解及虚单位互反，第 1 节](SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

A 型有 \(r_{-d}=1\) 且 \(v_p(|\mathrm{Cl}(K)^{\omega^{-d}}\{p\}|)\ge2\)。前者使该有限阿贝尔分量循环，后一个下界来自该权零杯积迫使岩泽特征多项式的每个因子至少二重，在 \(T=0\) 特化。故有题设的循环商。令 \(L_1/K\) 为其中的次数 \(p\) 子域，它的 Kummer 根式线权为 \(\omega^t,\ t=1+d\bmod(p-1)\)，因为 Kummer 配对值在 \(\mu_p\)。在 A 型 \(t\) 为非平凡偶权，且 \(r_t=0\)。任一不分歧 Kummer 根式的除子是 \(p\) 倍，用“全局单位模 \(p\) 次幂 \(\to\) 虚单位 \(\to\) 类群 \(p\) 挠”的正合列在 \(t\) 权取投影，该线遂属于真单位。此权的真单位模 \(p\) 只有一维。逐特征 Gras 定理及 \(r_t=0\) 给圆分单位在该线上的满射；素导子 \(p\) 的圆分单位由 \((1-\zeta_p^j)/(1-\zeta_p)\) 及单位根生成。因此 \(e_t[1-\zeta_p]\) 张成这条线。这里 \(e_t=(p-1)^{-1}\sum_{v\in\mathbf F_p^\times}v^{-t}\sigma_v\)，\(\sigma_v\zeta_p=\zeta_p^v\)，方括号取模 \(p\) 幂类。由于 \(t\ne0\)，分歧素的赋值在此投影自动消失。[秩六谱，第 1 节及同阶特征的常数项界](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md) · [Greither，圆分单位与逐特征的 Gras 定理](https://aif.centre-mersenne.org/articles/10.5802/aif.1299/)

任一 \(\ell\mid ND_1\) 均在互素的第一轴，具有非零原费马相位。A 型只有两个不规则指标，故即使在边界相位，该素上的 \(1+\rho\zeta_p^u\) 对所有 \(u\) 均可开 \(p\) 次根。换三次根取向由
\(1+\rho^{-1}\zeta_p^u=\rho^{-1}\zeta_p^u(1+\rho\zeta_p^{-u})\) 及 \(\ell\equiv1\bmod p^2\) 得同一结论。取 \(E/K\) 的范数，用以下单位恒等式
\[
   (1+\rho\zeta)(1+\rho^{-1}\zeta)
     =\frac{1+\zeta^3}{1+\zeta}
     =\frac{(1-\zeta^6)(1-\zeta)}{(1-\zeta^2)(1-\zeta^3)}.
\]
于是这些范数的 \(t\) 权正是 \((2^t-1)(3^t-1)e_t[1-\zeta]\)。由 (1)，所有 \(\mathfrak l_\ell\) 都在 \(L_1\) 完全分裂。式 (2) 右端为零，\(p\nmid n\)，从而 \(\theta(\mathfrak l_q)=0\bmod p^2\)。该循环类域在 \(\mathbf Q\) 上正规，得到 \(q\) 的全部上素分裂。若 \(2,3\) 都是模 \(p\) 的非三次剩余，则两者的阶均被三整除，而 \(3\nmid t\)，此为 (1) 的一个充分判据。[实际轴的非零相位，第 2 节](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md) · [有限不规则支撑下的逐素消去，含中心重合的第 7 节](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

D 型也有同一奇特征的循环 \(p^2\) 商，但 \(r_{1+d}=1\)，从虚单位降到圆分单位的一步在此未得到。式 (2) 仍然成立。在 A 型若 (1) 某一因子为零，通过本范数得到的 \(t\) 权读数为零，因而该计算不能检测 \(L_1\)。上述分布系数在项目原有二次型判据中已出现；这里的新步骤是将全部带权素的第一次数 \(p\) 分裂通过 (2) 提升到唯一低重数素的第二次分裂。[二次型的偶权分布系数与例外集合，第 2、5 节](SECOND_CASE_ZERO_FIBER_QUADRATIC_ARTIN.md)

**不依赖 (1) 的三条边判据。** 在 A、D 任一型，若三项
\[
           e_t[a+\zeta_p b],\qquad e_t[b+\zeta_p c],\qquad
           e_t[c+\zeta_p a]                                             \tag{2a}
\]
至少一项在 \(K^\times/K^{\times p}\) 非零，则同一颗 \(q\) 也必在 \(\omega^{-d}\) 的循环 \(p^2\) 类域完全分裂。因 \(t\) 为非平凡偶权，交换某条边的两个输入只差复共轭与一个单位根，保持该投影。故可为证明重排到 \(p\mid c\)。

三个投影都属于不分歧根式线 \(\mathcal R_t\)。两条含 \(c\) 的边在野素处除以有理单位后分别是 \(1\bmod p^2\)，因而当地可开 \(p\) 次根；在野素外的赋值均为 \(p\) 倍数。对中央边，\((a+\zeta_p b)/(1-\zeta_p)\) 在野素处除以 \(-b\) 后是 \(1\bmod(1-\zeta_p)^{p+1}\)，也当地可开根。在 A 型，刚证 \(e_t[1-\zeta_p]\) 张成 \(\mathcal R_t\)；在 D 型该幂类反而为零，因为实权 \(t\) 类群非零，逐特征 Gras 指标使圆分单位子格包含于真单位秩一格的 \(p\) 倍。故中央边的原投影在两型中也属于 \(\mathcal R_t\)。\(r_{-d}=1\) 给 \(\dim\mathcal R_t=1\)。在每一 \(\ell\mid ND_1\) 上，原三条边的剩余符号为全零相位函数加一个常数；取非平凡权 \(t\) 后这个常数消失。因此任何一项 (2a) 非零，都会迫使全体 \(\mathfrak l_\ell\) 在 \(L_1\) 分裂，式 (2) 给断言。特别地，若 \(q\) 的第二层读数非零，则三条边的 (2a) 必须**同时在全局幂类空间为零**，并且必须存在式 (2) 检出的另一颗精确 \(p\) 倍重数素。A 型此时还须违反 (1)。[中央边除去分歧因子的当地开根及三边的读数公式，第 2 节](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md) · [圆分单位子格与实类群权的等价判据，第 1 节](SECOND_CASE_PRODUCT_CLASS_WEIGHT_CONSTRAINT.md)

## 2. 在显式不分歧扩张中算出同一素的全部 Frobenius【本稿推导】

本节只取导言的单例条件。置 \(B=E(\sqrt[p]q)\)，\(T=E(\sqrt[p]{\sigma m}:\sigma\in\mathrm{Gal}(E/\mathbf Q))\)。前稿已证 \(\mathrm{Gal}(T/B)\simeq(C_p)^{2p-3}\)，处处不分歧且在野素完全分裂。令 \(\mathfrak Q=\mathfrak L_q\)，\(r=\zeta_p\bmod\mathfrak Q=-x/y\)，\(\psi(z)=\log_r(z^{(q-1)/p})\)，\(A=N_Fx,\ C=N_Fy\)（此处 \(N_F=N_{F/\mathbf Q}\)）。定义
\[
 f(i)=\psi(A-Cr^i),\quad H(u)=f(1+u),\quad
 M_j=\sum_{u\in\mathbf F_p^\times}u^jH(u),\quad
 k=\#\{j\bmod(p-1): M_j=0\}.
\]
则 \(T/B\) 中使 **所有 \(q\) 上素完全分裂** 的最大子扩张 \(T_0/B\) 满足
\[
        \dim_{\mathbf F_p}\mathrm{Gal}(T_0/B)=2k-1,\qquad
        k\text{ 为偶数},\qquad k\ge2.                                 \tag{3}
\]
若 \(f\ne0\)，则 \(q\) 的每颗 \(B\) 上素在 \(T/B\) 的剩余次数均恰为 \(p\)。

以 \(\tau\) 表示只共轭 \(F\) 的自同构。取 \(m_u=\sigma_um\)，用 \(m_u,\tau m_u\) 的根给 \(\mathrm{Gal}(T/E)\) 取两组共 \(2(p-1)\) 个坐标，Kummer 乘子取相对于同一 \(\zeta_p\) 的指数。每个 \(q\) 上素的惯性线仅占对应一个坐标，\(B/E\) 全分歧。由于 \(\prod_um_u\,\tau m_u=q^n b^p\) 对某个 \(b\in\mathbf Q^\times\) 成立，\(\mathrm{Gal}(T/B)\) 恰为坐标和等于零的超平面。故对应 \(\mathfrak Q\) 的 \(B\) 素的相对算术 Frobenius 可以从所有未分歧坐标及坐标和恢复；\(B/E\) 全分歧保证剩余域仍为 \(\mathbf F_q\)。同向的 \(u\ne1\) 坐标全零，因为 \(x+r^u y=y(r^u-r)\)，其中 \(y,r,1-r^{u-1}\) 及分母 \(\alpha+r^u\) 均在该处可开 \(p\) 次根。反向坐标为 \(H(u)\)，由
\[
                   ry(\bar x+r^u\bar y)=Cr^{1+u}-A
\]
以及反向分母的可开根性得到。剩下的 \(u=1\) 同向坐标为零，因为 \(f(1)=0\) 且 \(\sum_i f(i)=\psi(A^p-C^p)=0\)。这最后一项用到了原坐标的范数差。[实际有理范数差与反向互反，第 2、3 节](SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

所以一个取向的 Frobenius 向量仅支撑于相反的半边，其余向量由 \(\mathbf F_p^\times\) 平移及非零标量取得。另一个取向给另一半边的同一组。乘法群的全部 \(p-1\) 个特征在 \(\mathbf F_p\) 中一次分解，因此 \(H\) 的全部乘法平移张成 \(p-1-k\) 维。这两组 Frobenius 合计张成 \(2(p-1-k)\) 维，证明 (3) 的等式。前稿的 \(H(u)=uH(u^{-1})\) 给 \(M_j=M_{-1-j}\)；\(j\mapsto-1-j\) 在模 \(p-1\) 上没有不动点，又 \(M_0=0\)。故 \(k\) 为偶数且至少为二。任一向量非零时，全部共轭向量均阶 \(p\)。

至少三维的共同分裂子域可直接写出。在 \(E\) 上对两种取向分别将
\(\prod_um_u,\ \prod_um_u^{[u^{-1}]}\) 开 \(p\) 次根，此处 \([u^{-1}]\) 为模 \(p\) 的整数代表。四个幂类由互异素上的赋值线性独立，并包含定义 \(B\) 的乘积类。它们在 \(\mathrm{Gal}(T/B)\) 上与所有上述 Frobenius 配对为零，因为 \(M_0=M_{-1}=0\)。再与 \(K\) 的初等 Hilbert \(p\) 类域合成，两者在 \(E\) 上无交，来自 \(T/E\) 的惯性线张满其全群。后者的全部 \(p,q\) 上素均分裂，故要求所有 \(p,q\) 上素分裂的 \(B\) 普通类群商的 \(p\) 秩至少 \(2k-1+d_p\mathrm{Cl}(K)\)，在 A、D 型至少为九。

对前稿的检验对 \(p=11,\ x=1453-14519\rho,\ y=1-x\)，\(N_F D_1\) 是素数且 \(f\ne0,\ \sum f=0\)。通过所有二十个剩余嵌入逐一计算二十个共轭根式，得
\[
 (M_0,\ldots,M_9)=(0,1,8,6,5,5,6,8,1,0).
\]
相对 Frobenius 的 \(20\) 阶矩阵在 \(\mathbf F_{11}\) 上秩十六，共同分裂商秩三。该对只检验本节用到的根式互反、范数差剩余条件及秩公式，没有给出一个费马点。[全矩阵与离散 Fourier 系数复算](verify_single_prime_genus_frobenius.py)

## 3. 同时指定若干 \(q\) 上素的无限不分歧塔【本稿推导】

若 \(d_p\mathrm{Cl}(K)\ge3\)，记 \(\nu=1\) 或 \(2\) 为 \(F\) 中 \(p\) 的上素数。任取 \(B\) 中位于 \(q\) 上方的至多 \(p-2-\nu\) 颗素，则存在 \(B\) 上无限的不分歧 pro-\(p\) 扩张，使这些指定的素与 \(p\) 的全部上素在整塔完全分裂。三循环 A、D 型有 \(\nu=2\)，因而可同时指定 \(p-4\) 颗。全体 \(q\) 上素共有 \(2(p-1)\) 颗。

取 \(K\) 的不分歧初等阿贝尔扩张 \(H/K\) 次数 \(D=p^3\)。唯一野素主，故在 \(H\) 完全分裂；\(q\) 的全体上素也由虚单位互反完全分裂。置 \(M=EH,\ B'=MB\)。\(M\cap B=E\)，且 \(B'/B\) 不分歧、所有 \(p,q\) 上素都分裂。\([M:E]=D\)，\(M\) 有 \(2D(p-1)\) 颗 \(q\) 上素、\(\nu D\) 颗野素及 \(r_2(M)=D(p-1)\) 个复位对。

以所有 \(q\) 上素之积为 \(M\) 上的模，并要求野素分裂，取对应的最大初等阿贝尔 \(p\) 类域。射线类群正合列和单位秩给该群维数至少 \(2D(p-1)-D(p-1)-\nu D\)；因 \(M\) 全虚且含 \(\mu_p\)，单位模 \(p\) 的维数恰为 \(r_2(M)\)。该域包含 \(B'\)，而 \(B'/M\) 在 \(q\) 上素全分歧，吸收所有阶至多 \(p\) 的温和惯性。在 \(B'\) 上再要求指定的 \(b\le p-2-\nu\) 颗 \(B\) 素的全部上素分裂，至多再消去 \(bD\) 维，故严格不分歧 pro-\(p\) 群所需生成元数满足
\[
                    d'\ge D(p-1-\nu-b)-1\ge D-1.
\]
普通不分歧塔的关系数减生成元数至多为 \(r_2(B')=Dp(p-1)\)；为全部野素及指定素加 Frobenius 关系后，该差至多再增 \(\nu pD+bD\)。以 \(r'\) 记新的极小关系数，即 \(r'-d'\le D[p(p-1+\nu)+b]\le D(p^2+2p)\)。对 \(p\ge11,\ D=p^3\)，
\[
 (D-1)^2-4[D-1+D(p^2+2p)]
 =D[D-4p^2-8p-6]+5>0.
\]
因此 \(d'^2>4r'\)，Golod–Shafarevich 定理给无限性。在 \(B'\) 的每一有限正规 \(p\) 层取其有限多个 \(B\) 共轭后合成，各被指定的 \(B\) 素仍彻底分裂，且仍是不分歧 \(p\) 扩张。这样得到所求 \(B\) 上的无限塔。[Hajir–Maire，亏格与 Golod–Shafarevich 界](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/on-the-invariant-factors-of-class-groups-in-towers-of-number-fields/AC22FB298FC118401575692724F13D67) · [Hajir–Maire–Ramakrishna，不分歧塔群的关系数界](https://arxiv.org/abs/2103.09508)

三个结论分别给出原圆分域的二阶读数、全部 \(q\) 上素的有限分裂商，以及指定 \(q\) 上素在无限塔中的分裂。一般单例要产生矛盾，还须从实际坐标取得与已证明的同层分裂相反的 Artin 读数。
