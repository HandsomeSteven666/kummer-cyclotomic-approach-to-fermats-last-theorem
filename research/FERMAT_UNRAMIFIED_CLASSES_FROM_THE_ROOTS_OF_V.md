# 从 \(V\) 的一个原素因子得到非属类域与无限类域塔

在 \(H=3\) 可将普通类群秩下界加强至 \(2p-5\)。若在至少两个不同方向上出现重数素于 \(p\) 的素，下界至少为 \(4p-8\)。[高权顶点行与多素射线模数，式 (6)–(6a)](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

设 \(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(p\ge37,\ H=v_p(c)\ge3\)。置
\[
 V=i^{2p}-(jl)^p,\quad t_i=jl/i^2,\quad d_i=V/i^{2p}=1-t_i^p,\quad
 L=\mathbf Q(\sqrt[p]V),\quad K=\mathbf Q(\zeta_p),\quad M=LK
\]
（\(i,j,l\) 循环排列）。在 \(H=3\) 时，三轴迹定理给出一颗 \(\ell\) 属于轴方向，\(p\nmid v_\ell V\)。在该素处三个 \(t_i\) 的剩余全有精确阶 \(p\)，且 \(\ell\equiv1\bmod3p^2\)。本文证明以下必要条件。[三轴迹及范数障碍](FERMAT_COORDINATE_NORMS_IN_THE_THREE_PURE_FIELDS.md)

1. \(L\) 有一个处处不分歧、在 \(pcV\) 上方完全分裂的循环 \(p\) 次扩张，其与 \(L\mathbf Q^{\rm ab}\) 的交恰为 \(L\)。在 \(M\) 上取它的所有共轭，得到秩 \(p-2\) 的初等阿贝尔不分歧扩张。
2. 若至少两个不同的相位方向各有一颗素 \(\ell\) 满足 \(p\nmid v_\ell V\)，则有两个独立的非属扩张，两者的合成仍与 \(L\mathbf Q^{\rm ab}\) 交于 \(L\)。两组显式根式在 \(M\) 上一共给秩 \(2p-3\)，其中这两个非属扩张的全体共轭给秩 \(2p-4\)，且都在 \(pV\) 上方分裂。仅有 \(v_p(v_\ell V)\le H\) 不足以代入这一条件。
3. 单是上述一颗轴素就给出
\[
    \dim_{\mathbf F_p}\mathrm{Cl}(M)/p\ \ge (3p-5)/2 .
    \tag{1}
\]
该秩界本身在 \(p\ge47,\ H=3\) 时已给出无限的处处不分歧 \(p\) 类域塔。另一种温和惯性论证覆盖所有 \(p\ge37,\ H=3\)，并可指定 \(p\) 上各素在塔中完全分裂。这里 \(M\) 是由原整数 \(V\) 确定的次数 \(p(p-1)\) 数域。以上为本稿推导。无穷塔使用经典 Golod–Shafarevich 判据。[保留惯性幂关系的证明](FERMAT_TAME_INERTIA_AND_THE_UNRAMIFIED_TOWER_OF_THE_PURE_CLOSURE.md)

## 1. 一个重数素于 \(p\) 的素确定整轨道的所有幂类关系

取 \(P=p^n,\ n\ge1,\ F=\mathbf Q(\xi),\ \xi=\zeta_P\)，\(\theta=d_i^{1/P}>0,\ E=F(\theta)\)，\(\sigma\theta=\xi\theta\)。记 \(\eta_j=1-\xi^j\theta\)。有 \(\prod_{j=0}^{P-1}\eta_j=t_i^p\)。若有 \(\ell\mid V\) 满足 \(p\nmid v_\ell V,\ t_i\not\equiv1\bmod\ell\)，则在 \(E^\times/E^{\times p}\) 中
\[
 \dim_{\mathbf F_p}\langle[\eta_0],\ldots,[\eta_{P-1}]\rangle=P-1 .
 \tag{2}
\]
即开出这 \(P\) 个数的 \(p\) 次根，在 \(E\) 上得到精确次数 \(p^{P-1}\)。在 \(H=3\) 时，(2) 对三个 \(i\) 和所有 \(n\) 同时成立。

**证明。** \(F/\mathbf Q\) 在 \(\ell\) 不分歧，\(\theta\) 的赋值分母是 \(P\)。故 \(E/F\) 循环 \(P\) 次且在每个 \(\ell\) 上素完全分歧。令 \(T=\sigma-1\)，以下以加法记幂类。轨道是单个 \(\mathbf F_p[T]/T^P\) 的商，唯一待验的是 \(T^{P-2}[\eta_0]\ne0\)，因为 \(T^{P-1}[\eta_0]=[\prod\eta_j]=0\)。取
\[
 B=\prod_{j=0}^{P-1}\eta_j^j,\qquad
 \frac{\sigma B}{B}=\frac{\eta_0^P}{t_i^p}.
 \tag{3}
\]
在群环中 \((X-1)\sum jX^j=-\sum X^j=-(X-1)^{P-1}\)，故 \([B]=-T^{P-2}[\eta_0]\)。设 \(B=y^p\)。有 \(\sigma y/y=\zeta_p^k\eta_0^{P/p}/t_i\)。记复共轭为 \(\iota\)，则 \(\iota\sigma\iota=\sigma^{-1}\)，且
\[
  B\,\iota B=(t_i^p/\eta_0)^P,\qquad
  y\,\iota y=(t_i^p/\eta_0)^{P/p}.
\]
后一式因 \(p\) 奇且两边均实而成立。把 \(\sigma y/y\) 取复共轭，并以后一式代换 \(\iota y\)，所得右边前后分别为 \(\zeta_p^{-k}\eta_0^{P/p}/t_i\) 和 \(\zeta_p^k\eta_0^{P/p}/t_i\)，故 \(k=0\)。在上述全分歧素处 \(B,y\) 都是单位，惯性给 \(\sigma y/y\equiv1\)，而 \(\eta_0\equiv1\)。这将要求 \(t_i\equiv1\bmod\ell\)，矛盾。

同一计算适用于任一实 \(f_0\in E^\times\)，若 \(f_j=\sigma^jf_0,\ \prod f_j=t^p,\ t\in\mathbf Q^\times\)。在全分歧素上各项为单位时，加权乘积为 \(p\) 次幂必要地要求 \(\bar t=\bar f_0^{P/p}\)。它对多组 \(f_j\) 的整次幂乘积同样成立。加权乘积这一函数形式见费马曲线的 Heisenberg 覆盖；这里用复共轭和原素的惯性判定其在具体数域中的特化非零。[Banerjee、Merel，Heisenberg 覆盖的函数域方程](https://doi.org/10.4153/S0008414X24000476)

## 2. 在第一层得到普通不分歧扩张

现在取 \(P=p,\ i=c\)，写 \(\Theta=V^{1/p},\ \theta=\Theta/c^2,\ \zeta=\zeta_p\)。取
\[
 u_j=\zeta^{-j}\eta_j/\eta_0=(1-\zeta^{-j}/\theta)/(1-1/\theta).
\]
令 \(U\) 为这些数在 \(M^\times/M^{\times p}\) 中的张成空间。它由 \([u_1]\) 循环生成，因为 \(\sigma u_j=u_{j+1}/u_1\)。又 \([u_1]=T[\eta_0]-[\zeta]\)，\(T[\zeta]=0\)。由 (2)，\(T^{p-3}[u_1]=T^{p-2}[\eta_0]\ne0,\ T^{p-2}[u_1]=0\)，故 \(U\) 是长度 \(p-2\) 的单个 Jordan 块。

证明 \(M(U^{1/p})/M\) 的分歧与分裂断言。在 \(p\) 和 \(c\) 的素处 \(\Theta\) 是单位，\(1/\theta\) 有正赋值。在 \(p\) 处其绝对正规化赋值是 \(2H>p/(p-1)\)，两项 \(1-\zeta^{-j}/\theta\) 均有当地 \(p\) 次根，由对数或 Hensel 引理即得。在 \(c\) 的其余素处用温和 Hensel 引理。在 \(\ell\mid V\) 处 \(u_j\equiv\zeta^{-j}\)，且 \(p^2\mid\ell^{\operatorname{ord}_p(\ell)}-1\)，所以该剩余有 \(p\) 次根。在 \(q\nmid pcV\) 处，\(\eta_j\) 都是整数单位，除非 \(q\mid ab\)。后一情形若 \(\eta_j\) 非单位，其余 \(p-1\) 个共轭均为单位，因为 \(\mu_p\) 在剩余中各不相同。乘积 \(t_c^p\) 遂给每一项 \(p\) 的倍数赋值。温和 Kummer 扩张由此处处不分歧。以上分裂与不分歧遍及所有上素。[两中心定理对 \(V\) 的所有素的同余](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

取 \(\Delta=\mathrm{Gal}(M/L)=(\mathbf Z/p)^\times\)，以 \(\omega\) 记模 \(p\) 圆分特征。\(\delta_h u_j=u_{hj}\)，而 \([\sigma^r u_1]\equiv[u_1]\bmod TU\)，故 \(\Delta\) 在 \(U/TU\) 上的特征为 \(\omega\)。在 \(T^k U/T^{k+1}U\) 上则为 \(\omega^{k+1}\)，因为 \(\delta_h T\delta_h^{-1}\equiv hT\bmod T^2\)。这些 \(p-2\) 个权各出现一次。取 \(e_\omega[u_1]\) 为权一投影，它仍循环生成 \(U\)。相应 Kummer 扩张的对偶特征为 \(\omega\omega^{-1}=1\)，故这个循环 \(p\) 扩张在 \(L\) 上正规，且 \(\Delta\) 平凡作用于核。群阶为 \(p(p-1)\)，循环补群的提升可调到阶整除 \(p-1\)，得到唯一的次数 \(p\) 子域 \(L'/L\)。由于 \(M/L\) 的次数与 \(p\) 互素，\(L'/L\) 不分歧，且在上列已分裂的素完全分裂：任何非平凡的 \(p\) 次分歧或当地次数均不能被素于 \(p\) 的基变换消去。

若 \(L'\subset L\mathbf Q^{\rm ab}\)，则 \(ML'\subset M\mathbf Q^{\rm ab}\)，而 \(M\mathbf Q^{\rm ab}/K\) 阿贝尔，因为 \(M/K\) 循环。因此该 Kummer 线必须被 \(\sigma\) 保持。一条被 \(p\) 阶元保持的 \(\mathbf F_p\) 直线必被逐点固定，但这条线生成长度 \(p-2>1\) 的块。矛盾。于是 \(L'\) 与属域线性无交。

## 3. 来自两个 \(p\) 单位坐标的另一组类

设
\[
 h_j=(a^2-\zeta^j\Theta)/(b^2-\zeta^j\Theta),\qquad
             \prod h_j=(b/a)^p .
\]
它们给出的扩张均不分歧且在 \(pV\) 上方分裂。在 \(q\ne p\) 处，\(a^2-\zeta^j\Theta\) 是整数，若有非单位项则 \(q\mid bc\)、\(\Theta\) 为单位，且恰有一个这样的下标。乘积 \((bc)^p\) 说明其赋值被 \(p\) 整除。对 \(b\) 同理。在 \(V\) 的任一素处 \(\bar h_j=(a/b)^2\)：非零相位的比值阶整除 \(3p\)，且 \(\ell\equiv1\bmod3p^2\)；其余比的剩余阶素于 \(p\)。所以在这些地方有局部 \(p\) 次根。

在 \(p\) 处，\(V/a^{2p}\in1+p^{pH}\mathbf Z_p\) 有 \(p\) 次根，故可在 \(\mathbf Q_p\) 选 \(\Theta_0\) 同时接近 \(a^2,b^2\) 至深度 \(pH-1\)，此处用 \(v_p(a+b)=pH-1\)。除一个下标外，\(b^2-\zeta^j\Theta\) 的绝对赋值均为 \(1/(p-1)\)。此时 \(h_j-1=(a^2-b^2)/(b^2-\zeta^j\Theta)\) 的赋值大于 \(p/(p-1)\)，故这些 \(h_j\) 都是当地 \(p\) 次幂；剩余的一项由整个乘积也是当地 \(p\) 次幂得到。

若某颗重数素于 \(p\) 的相位素上 \((b/a)^3\not\equiv1\)，第 1 节一般判据应用于 \(h_j\) 给长度 \(p-1\) 的单块 \(W\)，因为 \(\bar h_0=(a/b)^2\)，其目标是 \(b/a\)。若有两个不同的这种重数素于 \(p\) 的非零方向（允许其中一个消去 \((b/a)^3\)），则 \(U,W\) 的 \(\sigma\) 不动线线性无关。事实上，若这两条加权乘积之 \(r,s\) 次幂的乘积为 \(p\) 次幂，第 1 节迫使每颗全分歧相位素上
\[
          t_c^{\,r}(b/a)^{3s}\equiv1 .
\]
对两种方向取相位后，\(t_c=(a/b)(b/c)^2,\ (b/a)^3=(a/b)^{-3}\) 给行列式 \(6\ne0\bmod p\)。故 \(r=s=0\bmod p\)。两个循环块若有非零交，交中必有非零的 \(\sigma\) 不动元，故它们直和。以下只需假设两方向存在；例如可由原坐标素的一个剩余检验推出。[从坐标素检出第二个非幂方向](FERMAT_COORDINATE_PRIMES_DETECT_A_SECOND_NORM_DIRECTION.md)

在 \(W/TW\) 上 \(\Delta\) 作用平凡，因 \(h_0\) 为实有理基域 \(L\) 中的元。故 \(W\) 的权一线在 \(TW/T^2W\) 非零，并循环生成长度 \(p-2\) 的子块。它同第 2 节的权一线给 \(L\) 的两个非属循环类域。任何非零线性组合在对偶的 Kummer 线中仍不被 \(\sigma\) 固定，因为两块直和。故这两个次数 \(p\) 类域的合成与 \(L\mathbf Q^{\rm ab}\) 线性无交。两整块 \(U\oplus W\) 给 \(M\) 上秩 \(2p-3\) 的普通类域；上述两条权一线的共轭给其中秩 \(2p-4\) 的子扩张。

## 4. 第一层正规闭包中的无限类域塔

用第 1 节开头的轴素 \(\ell\)。它在 \(K\) 完全分裂为 \(p-1\) 颗素，且在 \(M/K\) 的各上素完全分歧。取 \(K\) 模 \(\ell\mathcal O_K\) 的最大初等阿贝尔 \(p\) 射线类域 \(R\)。各剩余域中的 \(\mu_p\) 都是 \(p\) 次幂。由 Dirichlet 单位定理和射线正合列，每个剩余群提供一维，而全局单位在全体剩余群模 \(p\) 次幂的像维数至多 \((p-3)/2\)，因此
\[
      \dim_{\mathbf F_p}\mathrm{Gal}(R/K)\ge (p+1)/2 .
\]
具体地，剩余群模单位之商嵌入射线类群，任一有限阿贝尔群的 \(p\) 秩不小于其子群的 \(p\) 秩。这一步允许 \(K\) 的普通类群含 \(p\) 扭。\(R\) 在 \(\ell\) 处的温和惯性为循环且指数至多 \(p\)，在其余有限素不分歧。与完全分歧的 \(M/K\) 合成后，在 \(\ell\) 处也不分歧（在最大不分歧扩张上只有一个次数 \(p\) 的温和扩张）。故 \(RM/M\) 提供至少 \((p-1)/2\) 维普通不分歧扩张。

更精确地，只取 \(R\) 的子域 \(R'\)，使 Galois 群保留平凡权和全部奇权。每个这样的权在 \(R'/K\) 中至少有一维。确实，完全分裂素的各个剩余群给正则置换模；每个字符在这些群模 \(p\) 次幂中出现一次。单位自由部分在 \(\mathbf Z_p\) 上只有非平凡偶权（复共轭下单位之商是单位根，有理数域的单位秩为零），奇权单位根 \(\mu_p\) 在各个剩余群中又全是 \(p\) 次幂。将射线正合列逐权投影，剩余群模单位的该权分量嵌入射线类群，故上述 \((p+1)/2\) 个权各有非零的初等商。和 \(M\) 合成至多损失一维。

因为 \(R'M/K\) 阿贝尔，\(R'M/M\) 的 Kummer 子空间被 \(\sigma\) 逐点固定。其 \(\Delta\) 权为 \(\omega^{1-j}\)，其中 \(j=0\) 或为奇数，因为它是该 Galois 群向 \(\mu_p\) 的对偶。另一方面 \(U\) 的唯一 \(\sigma\) 不动线的权为 \(\omega^{p-2}=\omega^{-1}\)，既非偶权亦非 \(\omega\)。故两者交为零，相加得 (1)。\(M\) 的签名为 \((0,p(p-1)/2)\)。Golod–Shafarevich 的充分条件是普通 \(p\) 类秩大于 \(2+2\sqrt{1+p(p-1)/2}\)。代入 (1) 后化为 \(p^2-46p+65>0\)，对 \(p\ge47\) 成立。[Hajir–Maire，定理 3，取空分歧集](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/642EE0EB7DF3C8BF2E566C7D809EDA42/S0010437X01000525a.pdf)

若 \(\ell_1,\ldots,\ell_g\mid V\) 是全部满足 \(p\nmid v_{\ell_j}V,\ \ell_j\equiv1\bmod p\) 的有理素，则各 \(\mathbf Q(\mu_{\ell_j})\) 的次数 \(p\) 子域给 \(L\) 的独立普通属扩张。因此第 2 节在 \(H=3\) 还给 \(\dim\mathrm{Cl}(L)/p\ge g+1\)，两方向时为 \(g+2\)。其独立性来自不同导子，且 \(L/\mathbf Q\) 次数 \(p\) 非正规，与有理阿贝尔扩张交于 \(\mathbf Q\)。[原属域的分歧检查](FERMAT_PURE_GENUS_FIELDS_AND_EXPLICIT_NORM_IDEALS.md)

## 5. 在第二个根式层已有五个独立的非属扩张

取一般 \(H\ge3\)。设有 \(\ell\mid V,\ p\nmid v_\ell V,\ t_c\not\equiv1\bmod\ell\)。令 \(P=p^n>2H(p-1)\)，\(E=\mathbf Q(\xi,\theta)\)，\(\theta=d_c^{1/P}\)，\(\Delta_0\subset(\mathbf Z/P)^\times\) 为阶 \(p-1\) 的子群，令它固定实根、照常作用于 \(\xi\)。写 \(D_n=E^{\Delta_0}\)。则 \(E\) 有秩 \(2H(p-1)-2\) 的初等阿贝尔不分歧扩张，在 \(pcV\) 上方全部分裂；而 \(D_n\) 有秩 \(2H-1\) 的初等阿贝尔不分歧扩张，同样分裂，且与 \(D_n\mathbf Q^{\rm ab}\) 线性无交。特别在 \(H=3,\ n=2\) 时，前者的秩为 \(6p-8\)，后者的秩为五。这里 \(D_n=\mathbf Q(d_c^{1/P})\,\mathbf Q(\xi)^{\Delta_0}\)，已指明所需的圆分底域。

**证明。** 取 \(k=P-2H(p-1)+1\)，则 \(k\ge2\)。由 (2)，\(T^k[\eta_0]\) 及其平移生成长度 \(P-1-k=2H(p-1)-2\) 的块。在任何 \(p\) 素处置 \(x=1/\theta\)，有 \(v_p(x)=2H/p^{n-1}\)。为避免在低阶单位上将对数零误作开根，对整形式幂级数直接作差。令 \(f_0(X)=1-X\)，递推
\[
 f_{m+1}(X)=f_m(\xi^{-1}X)/f_m(X),\qquad
 f_m(X)-1\in(1-\xi)^m X\,\mathbf Z[\xi][[X]] .
\]
所列整除从 \(m=0\) 归纳，因为把 \(X\) 换为 \(\xi^{-1}X\) 后减去原式，每个正次项的系数都再含 \(1-\xi\)，且分母常数为一。\(m\ge2\) 时在 \(x\) 求值恰为 \(T^m\eta_0\) 的乘法代表：\(\eta_0=-\theta(1-1/\theta)\)，而 \(T^2(-\theta)=1\)（用乘法记号）。由 \(v_p(1-\xi)=1/\varphi(P)\)，
\[
       v_p(f_k(x)-1)\ \ge\ 2H/p^{n-1}+k/\varphi(P)>p/(p-1).
\]
故在每个野素处有当地 \(p\) 次根。对 \(q\mid c,\ q\ne p\)，有 \(v_q(x)>0,\ f_k(x)\equiv1\)。对 \(\ell\mid V\)，直接取 \(\eta_j\equiv1\)。其余有限素中，只有 \(q\mid ab\) 可能给非零赋值；此时 \(\mu_P\) 的剩余只容许一个 \(\eta_j\) 非单位，其赋值由乘积 \(t_c^p\) 确知被 \(p\) 整除。这给出了整个块的不分歧性和分裂性。

第 \(j\) 个幂次 \(T^j[\eta_0]\) 在逐次商上有 \(\Delta_0\) 权 \(\omega^j\)。从 \(j=k\) 到 \(P-2\)，权一恰出现 \(2H-1\) 次，因为 \(P\equiv1\bmod p-1\)，这一段从权二开始，在权负一结束。由于 \(\Delta_0\) 阶素于 \(p\)，可以同时取出全部权一分量，并由第 2 节的素于 \(p\) 次下降得到 \(D_n\) 上的扩张。该块的唯一 \(\sigma\) 不动线在 \(j=P-2\)，权为 \(\omega^{-1}\)，故权一子空间中的任何非零线都不可能由 \(D_n\mathbf Q^{\rm ab}\) 提供；其基变换包含于 \(E\mathbf Q^{\rm ab}\)，后者在 \(\mathbf Q(\xi)\) 上阿贝尔。证毕。

上述结论把 \(H=3\) 的反例约束落实到若干实际数域的普通类群。若能对这个 \(L\) 证明它的普通 \(p\) 类域全来自属域，或证明上述 \(D_2\) 的非属初等商维数至多四，即可排除此支。这样的上界须用三个原坐标的额外关系。举例说，单取 \(p=37,\ t=31607/37^6,\ d=1-t^{37}\)，已有 \(v_p(t)=-6\)，且在 \(\ell=65713\) 处 \(t\) 的剩余阶为 37、\(v_\ell(d)=1\)。第 5 节关于高层非属秩的证明可原样用于这一个有理参数：在 \(t\) 的分母素处用 \(1/\theta\)，在分子素处用 \(1-\xi^j\theta\) 的乘积 \(t^p\)，其余有限素全为单位或为 \(d\) 的零点。故在这一独立算例的第二层也确有五维非属商，不需要假设费马整数解。三个原因子共同满足的另一条算术恒等式见二重差定理。[群环系数、权重与温和分歧算例](verify_unramified_classes_from_roots_of_v.py) · [三因子的整体关系](FERMAT_SECOND_DIFFERENCE_OF_THE_THREE_ORIGINAL_FACTORS.md)
