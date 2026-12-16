# 高阶尖点同源的严格局部下降与标记素的精确损失

设 \(J\) 是费马曲线的一个有理商 Jacobian，\(K=\mathbf Q(\zeta_p)\)，\(\mathcal O=\mathbf Z_p[\zeta_p]\)，\(\lambda=\zeta_p-1\)，\(e=p-1\)，\(p\ge37\)。在 \(J^\vee\) 的 CM 挠点滤过中取
\[
 B_m=(J^\vee/J^\vee[\lambda^m])^\vee,\qquad
 B_0=J,\quad \phi_{m,j}:B_m\longrightarrow B_j
 \qquad(0\le j<m<e).
\]
所有子群都在 \(\mathbf Q\) 上稳定。底部 \(J^\vee[\lambda]\) 为有理尖点线。以下结论适用于一个在野素已知可除 \(p\) 的有理点，不要求它是全局的 \(p\) 倍。费马第二情形中，六个去中心尖点的排列列各有当地深度至少 \(p^{H-1}\)，且 \(H\ge3\)。[野素整格及六列](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

## 1. 有理点的障碍只读普通类群的一层

每个 \(\phi_{m,m-1}\) 的核是 \(\mathbf F_p(m)\)。事实上乘以 \(\lambda^{m-1}\) 将 \(J^\vee[\lambda^m]/J^\vee[\lambda^{m-1}]\) 标到有理尖点，且 \(g\lambda g^{-1}/\lambda\equiv\omega(g)\bmod\lambda\)。原商的 Galois 特征为 \(\omega^{1-m}\)，Cartier 对偶给 \(\omega^m\)。因 \(1\le m<e\)，在 \(\mathbf Q_p\) 以及 \(\mathbf Q\) 上没有相应的非零有理核元素；沿复合取滤过，\(\phi_{m,j}\) 在这两个域的有理点上也单射。

设 \(X\in J(\mathbf Q)\cap pJ(\mathbf Q_p)\)，已具有一个提升 \(X_{m-1}\in B_{m-1}(\mathbf Q)\)。因 \(\phi_{m,0}\) 的核被 \(p\) 杀，有定义在 \(\mathbf Q\) 上的反向同源 \(\psi:J\to B_m\)，满足 \(\phi_{m,0}\psi=[p]\)。写当地 \(X=pZ\)，则 \(\psi(Z)\) 是 \(X\) 的 \(B_m(\mathbf Q_p)\) 提升，它与 \(X_{m-1}\) 的相容性来自 \(\phi_{m-1,0}\) 的当地单射。若 \(X\) 原有 \(p^j\) 可除，提升后仍至少 \(p^{j-1}\) 可除，损失至多一整层且独立于 \(m<e\)。

在 \(\ell\ne p\) 处，良约化阿贝尔概形上的同源有限 étale，拉回有理截面得到非分歧边界。在野素，上一段的相容提升使 \(\phi_{m,m-1}\) 的边界为零。于是有唯一障碍
\[
 \delta_m(X_{m-1})\in
 \ker\!\left(H^1_{\{p,\infty\}}(\mathbf Q,\mathbf F_p(m))
             \longrightarrow H^1(\mathbf Q_p,\mathbf F_p(m))\right)
 \ \simeq\ \operatorname{Hom}(\mathrm{Cl}(K)/p,\mathbf F_p(m))^\Delta .
 \tag{1}
\]
限制到 \(K\) 后系数变平凡，\(|\Delta|=e\) 可逆。当地零的同态经类域论通过普通类群，并在 \(p\) 处完全分裂；\(p\) 上唯一的素理想 \((\lambda)\) 为主，所以这个分裂条件自动满足。逆向的当地下降也用局部限制核为零。右侧仅读 \(\mathrm{Cl}(K)/p\) 的 \(\omega^m\) 分量。

底部 \(B_1(\mathbf Q)\to J(\mathbf Q)\) 由覆盖的闭点范数恒等式满射。第二层在全部有理点上也满射。确切地，\(H^1_{\{p,\infty\}}(\mathbf Q,\mathbf F_p(2))\) 的 Kummer 描述只取 \(\omega^{-1}\)；相应奇权的 \(S\) 单位为零，\(\mathrm{Cl}(K)[p]^{(\omega^{-1})}=0\) 则由 Herbrand 及 \(B_2=1/6\) 得到。因此这两层均为有理群双射。[第一层的范数证明](FERMAT_LIFTED_CUSPIDAL_PHASE_AND_THREE_UNCONDITIONAL_KERNEL_CLASSES.md)

由此，若 \(3\le m<e\) 且 \(\mathrm{Cl}(K)^{(\omega^j)}/p=0\) 对 \(3\le j\le m\) 全部成立，则 \(X\) 逐层具有唯一的 \(B_m(\mathbf Q)\) 提升。特别地，\(p\nmid B_{p-3}\) 即足以把原六列同时提到 \(B_3(\mathbf Q)\)。这里使用的是 Herbrand 在权三的单向蕴含；第三层不要求整个 \(H^1_{\{p,\infty\}}(\mathbf Q,\mathbf F_p(3))\) 消失。

## 2. 反向同源在标记素处只损失 \(m-2\) 个 \(\lambda\)

在上述有理提升存在时，若全局 \(X=p^H Y\)，取 \(Y\) 的唯一有理提升 \(Y_2\in B_2(\mathbf Q)\)。令 \(\psi_{2,m}:B_2\to B_m\) 为 \(\phi_{m,2}\) 的反向同源，合成为 \([p]\)；这用到 \(m-2<e\)。由有理单射，
\[
             X_m=p^{H-1}\psi_{2,m}(Y_2).                              \tag{2}
\]
在任一分裂的好素 \(\mathfrak q\) 上，经 \(K\) 上的 CM 同构将各层标到同一 \(\mathcal O\) 格后，\(\phi_{m,2}\) 的标量是 \(\lambda^{m-2}\) 乘单位。故 (2) 的约化在 \(\lambda^{He-(m-2)}B_m(\mathbf F_q)\) 内。如果标量 Frobenius 满足
\[
                 v_\lambda(\rho_s(\mathfrak q)-1)\le He-m+2,          \tag{3}
\]
则约化群上所有来自 (2) 的点都有零 \(p\)-主分量，因为有限域的这一主分量具有循环 \(\mathcal O\) 模 \(\mathcal O/(\rho_s-1)\) 的结构。这里的有理后向检测不需假定 \(Y_2\) 自身提升到 \(B_m\)。

当 \(m=3\)，两个非线性侧余因子上的一般标记界 \(\le He-1\) 都已满足 (3)。若 \(p\nmid B_{p-3}\)，则两侧还可各自取一颗标记素使 \(v_\lambda(\rho_s-1)\le (H-1)e+3\)；这对每一个 \(3\le m\le e-1\) 同时满足 (3)。点的存在仍逐层由 (1) 决定。原六列在侧素投到底部尖点线，故其 \(B_m\) 提升约化落在 \(B_m[\lambda^{m+1}]\)；当 \(m+1\le e\) 时，系数的 \(p\) 倍项不能改变任何这样的有限点读数。新的独立读数还需在该层实际计算相位。[含重数的侧余因子标记素界，式 (3)、(4)](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md)

## 3. 六排列的任意线性组合何时有几何二阶提升

令 \(B\) 为费马平面曲线，\(f:B\to C_{u,v}\)，\(f_\sigma=f\circ\sigma\)，其中 \(\sigma\) 置换齐次坐标。对整系数 \(c_\sigma\) 置 \(D=\sum_{\sigma\in S_3}c_\sigma f_{\sigma,*}:J_B\to J\)。则 \(D\) 存在经 \(B_2\to J\) 的阿贝尔簇同态提升当且仅当
\[
                     \sum_{\sigma\in S_3}\operatorname{sgn}(\sigma)c_\sigma=0
                             \pmod p.                                 \tag{4}
\]
取 \(G=\mu_p^2\) 的两甲板生成元 \(x,y\)，并记 \(T=H_1(J,\mathbf Z_p)\)。费马曲线同调是 \(\mathbf Z_p[G]\) 上由 \(\kappa=(1-x)(1-y)\delta\) 生成的循环模，\(\delta(t)=(t^{1/p},(1-t)^{1/p})\) 是标准有向弧。商覆盖给 \(f_*H_1(B,\mathbf Z_p)=\lambda T\)。因为 \(f_*(g\kappa)\) 在 \(\mathcal O\) 上都是 \(f_*\kappa\) 的倍数，故 \(f_*\kappa\) 自身生成 \(\lambda T\)；特别它在 \(\lambda T/\lambda^2T\) 的像非零。模 \(p\) 同调对甲板增广理想取商后是至多一维，上一非零像保证恰为一维。\(S_3\) 正规化甲板群而作用于这条线。交换前两坐标反向 \(\delta\)，从而送 \(\kappa\) 至 \(-\kappa\)，故整个 \(S_3\) 在这条线上的特征是符号。每个 \(f_{\sigma,*}\) 模 \(\lambda^2T\) 都通过这同一余不变量线。因此 \(D_*\) 模 \(\lambda^2T\) 为零当且仅当 (4) 成立。该格的指数仅为 \(p\) 的幂，在 \(p\) 进同调上检验已经等价于复格上的因式分解。提升唯一，并从复数下降到 \(\mathbf Q\)。[Otsubo，费马曲线整同调与有向弧](https://doi.org/10.4153/CMB-2016-012-0) · [二阶同源及完全对称迹](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

这个充要条件决定了去掉四个一次侧读数后另一个方向的性质。对普通的非超椭圆商，令 \(t_1=u,t_2=v,t_3=w,\ w=-u-v\)，\(m=(u,-v,-w)\)，\(P(T)=\prod(T-t_i)\)。以 \((c,b,a),(b,c,a),(a,b,c)\) 为三个代表，交换原 \(a,b\) 得对应三列。在反对称三列取 \(c_i\) 和 \(-c_i\)，四个原侧读数为零等价于
\[
                        \sum_i m_ic_i=\sum_i t_i m_ic_i=0 .
\]
因 \(t_i\) 互异，解线可归一为 \(m_ic_i=1/P'(t_i)\)。原三个代表的符号为 \((-,+,+)\)，故 (4) 的左侧是
\[
             -2\sum_i\frac{1}{t_iP'(t_i)}
                   =-\frac{2}{uvw}\ne0.
\]
最后一式在 \(z=0\) 代入 \(1/P(z)=\sum_i1/(P'(t_i)(z-t_i))\)。所以这一反对称剩线对任意整提升的系数都没有几何二阶提升。完全对称迹的交错和为零；再加入任意倍的这个迹也不能改变上述非零值。各个有理点在第二层仍有算术提升，想读取这个反对称方向，须确定该算术提升的侧素相位，或使用另一种检测。[四条侧读数的反对称矩阵](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md)
