# 三件原理想在坐标差上的联合关系与第三个方向的阶

设 \(p\ge37\)，\(a^p+b^p+c^p=0\) 为假设的本原非零整数解。令 \(K=\mathbf Q(\xi)\)，\(\xi=\zeta_p\)。循环取 \((u,v,w)=(a,b,c),(b,c,a),(c,a,b)\)，并令 \(I_w^p=(u+\xi v)_{(p')}\)，\(T_w=I_w/\bar I_w\)，\(D_w=NI_w\le|w|\)。置 \(d_{uv}=|u-v|\)，\(H=\max(|a|,|b|,|c|)\)，\(h=(p-1)/2\)。以下所有射线类均在完整射线群中计算。

在 \(d_{uv}\) 上，三件原理想的反共轭比有两个已知的 \(p\) 挠方向 \(T_w,\ T_uT_v\)。本稿证明，任意指定的若干共轭在这两族同时出现时仍可直接证明独立。第三个方向由 \(\mathbf Q(\xi,\sqrt[p]2)\) 中的一组乘法独立单位控制。特别，第二情形 \(p\ge257\) 时，只用两个大坐标差，三件理想的共轭所生的群模去三件乘积的共轭，已经至少有 \(2^{p(p-1)}\) 个不同的类。以下为本稿推导。

## 1. 同一条差上，两个指定的 \(p\) 挠方向

设 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，\(\sigma_i(\xi)=\xi^i\)。对 \(\theta=\sum_i n_i\sigma_i\in\mathbf Z[\Delta]\)，写 \(\partial_i\theta=n_i-n_{-i}\)，以及 \(w(\theta)=\sum_{i=1}^h|\partial_i\theta|\)。定义
\[
 g_w=\frac{u+\xi v}{\xi u+v},\qquad
 g_\circ=g_ag_bg_c,\qquad T_\circ=T_aT_bT_c.
\]
各 \(g_w\bar g_w=1,\ (g_w)=T_w^p\)，野理想在共轭商中抵消。在 \(d=d_{uv}\) 上，\(g_w\equiv g_\circ\equiv1\)。前者由 \(u=v\bmod d\) 得到；后者同样逐项可得。它事实上保留 \(V=|(a-b)(a-c)(b-c)|\) 的全部重数，即使三个差交于三也成立。所有所用分母在 \(d\) 的各上素处可逆。[原乘积恒等式及保留野素的证明，§§1、5–6](FERMAT_HEIGHT_FREE_NORM_BOUND_FOR_THE_FULL_PRODUCT_RAY_RELATION.md)

若 \((T_w)^\theta(T_uT_v)^\phi\) 是模 \(d\mathcal O_K\) 的射线主理想，且两行的反共轭系数不同时为零，则
\[
                        d^{p-1}\ \le\
                2^{p-1}D_w^{w(\theta)}(D_uD_v)^{w(\phi)} .             \tag{1}
\]
取其生成元 \(Z\equiv1\bmod d\)，令
\[
    Y=(Z/\bar Z)^{(1-p)/2}\,g_w^\theta(g_\circ/g_w)^\phi .
\]
直接算得 \((Y)=(Z)\)，且 \(Y\equiv1\bmod d,\ Y\bar Y=1\)。各 \(D_s>1\) 且两两互素，每个 \(I_s\) 在其范数的每颗有理素上只用一颗完全分裂的上素。因此 \((Y)\) 的分母范数恰为 (1) 中的两个 \(D\) 因子的乘积。至少一行非零还给 \(Y\ne1\)。对 \(Y-1\) 清理想分母取范数，所有复绝对值至多为二，即得 (1)。

在 \(d>2H^{7/8}\) 时，第一族任选 \(m_1\) 个代表 \(1\le i\le h\) 的 \(\sigma_i[T_w]\)，第二族任选 \(m_2\) 个这样的 \(\sigma_i[T_uT_v]\)。同族内下标互异，两族间允许相同。写 \(m=m_1+m_2\ge1\)。若
\[
                 m!\,2^{m_2}\left({8p\over7(p-1)}\right)^m<p,         \tag{2}
\]
则所选的 \(m\) 个类在同一射线群中模 \(p\) 线性独立。确实，两族均被 \(p\) 杀。若有非零关系向量 \(b\in\mathbf F_p^m\)，格 \(\mathbf Z b+p\mathbf Z^m\)（\(b\) 取任一整数提升）的余体积为 \(p^{m-1}\)。对加权范数 \(\sum_{j\le m_1}|z_j|+2\sum_{j>m_1}|z_j|\)，半径 \(R\) 球的体积为 \(2^mR^m/(m!\,2^{m_2})\)。由 (2) 可取 \(R<7(p-1)/8\) 使体积严格超过 \(2^mp^{m-1}\)。Minkowski 凸体定理给非零格点；其模 \(p\) 不为零，因为 \(R<p\)。用它作为新的关系并代入 (1)，即得 \(d\le2H^{R/(p-1)}\)，矛盾。

在第一情形，三条差都满足这里的 \(d>2H^{7/8}\)；在第二情形 \(p\mid H\) 时也成立。事实上对 \(0<x<y<H\)，两条大差 \(H+x,H+y>H\)，小差 \(y-x\ge(H/(2p))^{1-1/p}\)。第一情形 \(H>4^p\)；若 \(p\mid H\)，由 \(p(x+y)=t^p,\ p\mid t\) 得 \(H>p^{p-1}/2>4^p\)。一并用 \(4^{p/8-1}>4p\)（从 \(p=37\) 起递增比较）即得。其余第二情形 \(p\ge10000\) 的小差由已有逐差下界覆盖。[小差及第一情形整数根高度，§§5–6](FERMAT_HEIGHT_FREE_NORM_BOUND_FOR_THE_FULL_PRODUCT_RAY_RELATION.md) · [另一第二情形的逐差界，§4](SECOND_CASE_ALL_THREE_COORDINATE_DIFFERENCES_AND_THE_RAY_CLASS_OF_THE_PRODUCT.md)

例如 \(p>2^{31}\) 时，任意九个代表，无论如何分到两族，都独立；若全在第一族，任意十一个代表都独立。式 (2) 的阶乘使一般保证的项数随 \(p\) 至少按 \((1-o(1))\log p/\log\log p\) 增长。这一结论指完整原理想类，给每个固定字符分别投影可能降低秩。

## 2. 第三个方向由 \(\sqrt[p]2\) 的整单位专化

令 \(\beta=2^{1/p}>0,\ E=K(\beta)\)，置
\[
   d_j=1-\xi^j\beta\quad(j\in\mathbf F_p),\qquad
   U_i={1-\xi^i\beta\over \xi^i-\beta}
       =\xi^{-i}{d_i\over d_{-i}} .
\]
全部 \(d_j\) 都是整单位，因为其积为 \(-1\)。它们模根单位的全部整数乘法关系恰好是各指数都相同。证明如下。由于二在 \(K\) 不分歧，二处赋值一排除 \(2\in K^{\times p}\)。因此 \(\mathrm{Gal}(E/K)=C_p\) 将下标作全部平移。从 \(\mathbf Q[C_p]\) 到 \(E^\times\otimes_\mathbf Z\mathbf Q\) 的同态将标准基映到这组单位，核含常向量。余下的有理增广表示不可约，因为 \(\Phi_p\) 在 \(\mathbf Q\) 上不可约。实际 \(0<|d_0|=\beta-1<1\)，故像非零。因此核恰是常线。由此 \(U_1,\ldots,U_h\) 在模根单位意义下乘法独立。这里 \(\sigma_i\) 可按固定 \(\beta\) 的方式延拓到 \(E\)。

在 \(d=d_{uv}\) 的剩余环，令 \(r=-w/v\bmod d\)。原方程给 \(r^p=2\bmod d\)，且
\[
 g_w=1,\qquad g_u={1-\xi r\over\xi-r},\qquad g_v=g_u^{-1}
                        \quad \pmod {d\mathcal O_K}.                   \tag{3}
\]
\(\xi-r\) 是单位，因为 \(\xi^p-r^p=-1\)。其余 \(1-\xi^ir\) 同理由乘积 \(-1\) 可逆。故 (3) 对整个合数 \(d\) 合法，不要求 \(d\) 平方自由，也不要求在 \(E\) 完全分裂。

令 \(\theta_a,\theta_b,\theta_c\in\mathbf Z[\Delta]\)。若
\(\prod_s T_s^{\theta_s}\) 在模 \(d\) 的射线群中为零，且 \(w(\theta_u-\theta_v)>0\)，则
\[
 \boxed{\quad d\ \le\ 2^p(1+2^{1/p})^{2p\,w(\theta_u-\theta_v)}.\quad} \tag{4}
\]
同一结论适用于该乘积的射线类落在 \(T_\circ\) 的共轭所生群中，因为减去一个公共算子不改变差行。

证明。将射线关系升 \(p\) 次幂，得 \(\prod_s g_s^{\theta_s}\) 在模 \(d\) 时来自全局单位。其与复共轭之商遂来自一个全局根单位，因为整单位除以共轭的所有复绝对值都是一。(3) 因而给 \(g_u^{2(\theta_u-\theta_v)}=\eta\bmod d\)，其中 \(\eta\in\mu_{2p}\)。记 \(n_i=\partial_i(\theta_u-\theta_v)\)，\(W=\sum_{i=1}^h|n_i|\)。在 \(K[X]\) 写
\[
 P(X)=\prod_{i=1}^h (1-\xi^{\operatorname{sgn}(n_i)i}X)^{2|n_i|},\qquad
 Q(X)=\prod_{i=1}^h (1-\xi^{-\operatorname{sgn}(n_i)i}X)^{2|n_i|},
\]
零指数的因子略去。吸收一次根单位后有 \(\eta'\in\mu_{2p}\) 使 \(P(r)-\eta'Q(r)=0\bmod d\)。上一段的独立性证明 \(P(\beta)-\eta'Q(\beta)\ne0\)。取
\[
 R=\operatorname{Res}_X(X^p-2,\ P(X)-\eta'Q(X))\in\mathcal O_K .
\]
\(R\ne0\)。在模 \(d\) 下，\(X^p-2\) 有因子 \(X-r\)，故结式的乘法性给 \(R=0\bmod d\)，包括 \(d\) 中的二与野素。每个复嵌入下，\(R\) 是 \(p\) 项的乘积，每项的模至多 \(2(1+\beta)^{2W}\)。由 \(d^{p-1}\le|N_{K/\mathbf Q}R|\) 即得 (4)。证明只在整系数多项式环取模，无需将剩余同态延至 \(\mathcal O_E\)。

特别，在这一条差的完整射线群中令 \(G=\langle\sigma T_a,\sigma T_b,\sigma T_c\rangle_\sigma\)，\(P_0=\langle\sigma T_w,\sigma(T_uT_v)\rangle_\sigma\)。若 \(m\) 是 \([T_u]\) 在 \(G/P_0\) 中的阶，或是 \([T_u^p]\) 在原射线群中的阶，则
\[
                    m\ge {\log d-p\log 2\over 2p\log(1+2^{1/p})}.     \tag{5}
\]
前一种情形将等式 \([T_u]^m\in P_0\) 升 \(p\) 次幂，因 \(pP_0=0\) 得 \([T_u^p]^m=1\)。后一种情形直接从 \((g_u^m)\) 的射线主性取得 \(g_u^{2m}=\eta\bmod d\)，再用上述结式。这样 (5) 测量的是两个已知 \(p\) 挠方向以外的一个实际类。

## 3. 两条大差同时限制三行；第二情形的定量

写 \((a,b,c)=(x,y,-H)\)。在 \(M_2=(H+x)(H+y)\) 的射线群中，设 \(\mathcal G=\langle[\sigma T_s]:s=a,b,c,\ \sigma\in\Delta\rangle\)，\(\mathcal P=\langle[\sigma T_\circ]:\sigma\in\Delta\rangle\)。设一个三行乘积属于 \(\mathcal P\)。对第一条大差使用 (4)，比较 \(a,c\) 两行；对第二条大差比较 \(b,c\) 两行。于是任何非零差行 \(w_*\) 都满足
\[
                       w_*>{\log H-p\log2\over2p\log(1+2^{1/p})}.     \tag{6}
\]
故若两条差行均低于此界，三个整数反共轭行必字面相等。这是从同一整数点获得的全局关系限制。实际原乘积的两类 \(p\) 挠关系在此处分别对应 (3) 的同向行及遗漏行；第三行受不同的整单位约束。

第一情形还有具体阈值。按 \(s^p=H-x\) 取整数 \(s\)，已知 \(s\ge p/\log(4p)-1\)，且 \(H>s^p\)。当 \(p>2^{31}\)，后一个 \(s\) 下界大于 \(2^{26}\)：在端点直接计算，且 \(p/\log(4p)\) 递增。因 \(1+\beta<2^{1+1/1000}\)，(6) 右边大于 \(25/2.002>12\)。所以在这两个大差的合模数上，两条差行的重量若均至多 12，落入 \(\mathcal P\) 必须三行相等。若进一步假设三行乘积在三条差乘积 \(V\) 的完整射线群中等于单位元，则再由原乘积最短关系的重量为 \(p\)，推出公共行的重量必须为零或至少为 \(p\)。[三差上的原乘积范数界，§6](FERMAT_HEIGHT_FREE_NORM_BOUND_FOR_THE_FULL_PRODUCT_RAY_RELATION.md)

第二情形 \(p\ge257\) 下，
\[
                            |\mathcal G/\mathcal P|\ \ge\ 2^{p(p-1)}. \tag{7}
\]
证明取 \(\theta_c=0\)，在另两行中独立指定各 \(h\) 个代表上的指数为 \(0,\ldots,2^p-1\)。若有两个这样的配置给出相同陪集，则比较 (6)；每条行差的重量至多 \(h(2^p-1)\)。而第二情形的已发表高度定理给 \(\log H\ge(5/2)^{p-1}\log p\)。由于 \(\log(1+\beta)<1\)，且 \((5/4)^{p-1}>4p^2\) 从 \(p=257\) 成立、两边比此后递增，(6) 右边大于 \(h2^p\)。两配置只能相同，共有 \((2^p)^{2h}\) 个。[Mihăilescu–Rassias，定理 1](https://arxiv.org/pdf/2108.08580#page=2)

还可判定这里可能只见 \(p\) 部时要付出的剩余深度。第二情形 \(p\nmid d\)。设 \(b_d=\max_{\ell\mid d}v_p(\ell^{p-1}-1)\)。\([T_u^p]\) 来自 \((\mathcal O_K/d)^\times\)；模素幂到模素的核是 \(\ell\) 群，而 \(\ell\) 在 \(K\) 的剩余次数 \(f_\ell\mid p-1\)。因此该类阶的 \(p\) 部至多 \(p^{b_d}\)。由 (5) 其阶的非 \(p\) 部至少为
\[
                 {\log d-p\log2\over 2p^{1+b_d}\log(1+2^{1/p})}.
\]
若这件类的阶是 \(p\) 幂且 (5) 的右边大于一，则 \(p^{b_d}\) 至少达到 (5) 的右边，必有一颗实际差素给出相应的高次幂同余。式 (7) 本身给完整射线类群的大小；它对 \(p\) 部的大小没有作同样断言。

## 4. 用差素的 Hasse 导数检验普通类及射线阶的最高一层

给定 \(d=d_{uv}\)，令 \(R=(\mathcal O_K/d)^\times\)，\(R^-=\{x:x\bar x=1\}\)。自然映射 \(R^-/\operatorname{im}\mu_{2p}\to\mathrm{Cl}_{d}(K)\) 的核被二杀。事实上若 \(x=\varepsilon\bmod d\) 来自全局单位，则 \(x^2=\varepsilon/\bar\varepsilon\bmod d\) 来自根单位。因此 \(U_i(r)\) 在 \(R^-/\operatorname{im}\mu_{2p}\) 中的乘积阶，和对应三个原类的 \(p\) 次幂所给射线阶，具有完全相同的奇素部分。这给出了不必计算全局基本单位的有限环判据。

更具体地，设实际有理素 \(q\mid d,\ q\equiv1\bmod p\)，置 \(b_q=v_p(q-1)\)，在 \(\mathbf F_q\) 取阶 \(p\) 的 \(z\)，以实际标记 \(r=-w/v\bmod q\) 规定次数至多 \(p-1\) 的 \(P(X)\in\mathbf F_p[X]\)：
\[
               z^{P(i)}=(1-rz^i)^{(q-1)/p}\quad(i\in\mathbf F_p).
\]
所有因子均非零。写 \(P^{[t]}(0)\) 为 \(X^t\) 的系数，即原点的 Hasse 导数。对所有奇 \(3\le t\le p-2\)，令 \(\chi=\omega^t\)。在模 \(q\mathcal O_K\) 的射线类群的 \(p\) 主部有充要条件
\[
  \operatorname{ord}(e_\chi[T_u^p])=p^{b_q}
                    \quad\Longleftrightarrow\quad P^{[t]}(0)\ne0.        \tag{8}
\]
若 (8) 成立，则 \(e_\chi[T_u]\) 及 \(e_\chi[T_v]\) 在该射线群内的阶都恰为 \(p^{b_q+1}\)，在普通类群内的阶都为 \(p\)。

证明以 \(\xi\mapsto z^i\ (i\ne0)\) 标记 \(q\) 上素。群元 \(\sigma_j\) 作用在指标函数为 \(i\mapsto ji\)。因 \(q\) 完全分裂，剩余单位 \(p\) 主部每个字符分量均为循环群 \(C_{p^{b_q}}\)。从此循环群到 \(\mu_p\) 的映射由取 \((q-1)/p\) 次幂给出，其核是 \(p\) 倍子群。取离散对数后，\(e_\chi\) 在所有 \(i\ne0\) 的函数上保留单项式 \(i^t\) 的系数。对 \(U_i(r)\) 的读数为
\[
                   P(i)-P(-i)-i(q-1)/p .
\]
\(t\ge3\) 时该系数恰为 \(2P^{[t]}(0)\)。全局单位的奇 \(p\) 主分量只有 \(\omega\)，所以这个 \(\chi\) 的剩余单位群单射到射线群。式 (3) 给 \(e_\chi[T_v^p]=-e_\chi[T_u^p]\)，即得 (8) 及两件射线类的阶。普通类均被 \(p\) 杀，而普通零类的原像所在射线核在此权指数仅为 \(p^{b_q}\)，所以它们的普通像均非零。[实际差素的 Hasse 读数与取向，§§1、3](FERMAT_REGULAR_HASSE_DERIVATIVES_AT_THE_ACTUAL_COORDINATE_DIFFERENCES.md)

该值还是一个普通类群上的线性泛函。记 \(R_\chi=C_{p^{b_q}}\) 为上述射线核的 \(\chi\) 分量。对 \(\mathrm{Cl}(K)[p]^\chi\) 中的 \(A\)，任取射线 \(p\) 主部的 \(\chi\) 提升 \(\widetilde A\)，定义
\[
       \delta_{q,t}(A)=p\widetilde A\bmod pR_\chi
                  \in R_\chi/pR_\chi\simeq\mathbf F_p .
\]
提升的差在 \(R_\chi\)，故该定义良好，且为线性。末端同构取上述离散对数 \(i^t\) 的系数，以主理想 \((x)\) 对应剩余 \(x\) 为约定。按 \((T_u,T_v,T_w)\) 三个普通类的 \(\chi\) 投影排列，实际取值依次为
\[
               (\,2P^{[t]}(0),\ -2P^{[t]}(0),\ 0\,).                   \tag{9}
\]
因此，同一 \(t\) 若在两条不同坐标差中各有一颗这样的素且两处导数均不为零，则三个指定普通理想的 \(\chi\) 像共同张成至少二维。因为两条差给两条不同的向量直线，且两行线性独立。反过来，只要这三件的普通像秩至多一，便有至少两条差的每一颗完全分裂素均满足该导数为零。两种费马情形都适用；可逐权使用普通三类的实际秩。这也把此前经实镜像类群所得的两轴消失同原理想的精确射线阶联系起来。

这些结果仍与原乘积具有非零射线像相容。全局反证还要求在同一批实际素上另行证明一个已经排除的三行关系，或强迫 (9) 的秩超过独立算得的普通秩。[整结式、取向、Hasse 读数及参数复算](verify_three_row_ray_resultants.py)
