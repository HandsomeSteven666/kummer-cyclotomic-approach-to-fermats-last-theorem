# 三循环商的一条深有理类与固定扭点域的分裂类群

令 \(p\ge37,\ p\equiv1\bmod3\)，\(K=\mathbf Q(\zeta_p)\)，\(F=K^{H_3}\)，其中 \(H_3\) 是阶三子群，\(f=(p-1)/3\)。取具有三循环对称的费马商 \(J=J_s\)，\(s^2+s+1=0\bmod p\)，取几何三循环 \(\rho\) 在有理尖点线上的特征值 \(h\)。以 \(\mathcal M=e_h^{\rm geom}J[p^\infty]\) 记相应的 \(p\)-可除群分量。令 \(\pi\in\mathbf Z_p[\zeta_p]\) 满足 \(\delta\pi=\omega(\delta)\pi,\ \pi^{p-1}=-p\)，置 \(\theta=\pi^3\)，以及只依赖商和整数 \(N\) 的域
\[
 E_N=F\big(\mathcal M[\theta^N]\big).
\]
写 \(B(E_N)=\mathrm{Cl}(\mathcal O_{E_N}[1/p])\{p\}\)。它的商对应普通不分歧且在全部 \(p\) 上素完全分裂的阿贝尔 \(p\) 扩张。

**定理。** 若存在第二情形本原解，\(H=v_p(c)\)，且 \(\dim\mathrm{Cl}(F)/p=1\)，则对 \(4\le N\le (H+1)f+1\) 有满射
\[
                    B(E_N)\twoheadrightarrow
                    \mathcal O_{F_p}/\theta^{\,N-3}
                    \quad\text{（加法群）}.                            \tag{1}
\]
特别地，\(E_f\) 已是固定的 \(p\) 挠点域，\(B(E_f)\) 的 \(p\)-秩至少 \(f-3\)。在仅多四层的 \(E_{f+4}\) 上，(1) 给
\[
            B(E_{f+4})\twoheadrightarrow
               \mathbf Z/p^2\mathbf Z\ \oplus\
                    (\mathbf Z/p\mathbf Z)^{f-1}.                     \tag{2}
\]
若 \(p\nmid\operatorname{num}(B_{p-3})\)，则 (1) 可用 \(N-1\) 代替 \(N-3\)，相应地 (2) 在 \(E_{f+2}\) 上已成立。各 \(E_N/F\) 都是阿贝尔 \(p\) 扩张，且在 \(p\) 外不分歧。

## 1. 直接在 \(F\) 上作除法

几何三循环在 \(J\) 的整个 \(p\) 进 Tate 模上以 \(\sigma_h\) 共轭圆分标量。由 \(\pi\) 将三个几何特征循环互换，所以三个特征在张量 \(\mathbf Q_p\) 后有相同的 \(\mathbf Q_p(\theta)\) 维数。整个模在 \(\mathbf Z_p[\zeta_p]\) 上秩一，故几何 \(h\) 等型格在 \(\mathcal O'=\mathbf Z_p[\theta]=\mathcal O_{F_p}\) 上自由秩一。此处 \(\theta^f=-p\)，\(\theta\) 是次数 \(f\) 的全分歧域的一致化元。几何作用有理，\(\theta\) 在 \(F\) 上定义，故 \(G_F\) 在此格上按标量 \(\rho_h:G_F\to(\mathcal O')^\times\) 作用。其 \(\theta\)-核阶为 \(p\)，包含有理尖点生成元 \(L\)，故剩余作用平凡。限制到 \(G_K\) 时，这个标量就是原 \(J_s\) 的圆分 Tate 标量：后者因与几何三循环交换而属于 \(\mathcal O'\)，在每个等型格上是同一个元素。[三循环对标量与尖点的作用，第 4 节](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

上述手稿从实际费马三元组构造 \(X\in e_h^{\rm geom}J(\mathbf Q)^{\wedge p}\)，其自由商像 \(p\)-本原，且 \(X\in p^{H+2}e_h^{\rm geom}J(\mathbf Q_p)^{\wedge p}\)。取 \(M=e_h^{\rm geom}J(F)^{\wedge p}\)。由 \([F:\mathbf Q]=f\) 素于 \(p\)，取迹保证 \(X\notin pM\)。因此使 \(X\in\theta^j M\) 的最大 \(j\) 满足 \(0\le j<f\)。令 \(\xi=\omega^3\) 为 \(\mathrm{Gal}(F/\mathbf Q)\) 的忠实 \(p\) 进特征，按幂等元选择 \(\theta^jR=X\) 的 \(\xi^{-j}\) 权原像。它唯一，因为 \(\mathcal M[\theta^j]\) 的分次权为 \(1,\xi^{-1},\ldots,\xi^{1-j}\)。同样的唯一性在野素 \(v\) 也成立。因此 \(R_v\) 可除 \(\theta^{(H+2)f-j}\)：先取 \(X\) 的当地 \(p^{H+2}\) 原像，乘以 \(\theta^{(H+2)f-j}\) 及相应符号后，再投影至 \(\xi^{-j}\) 权即可。

对 \(N\le(H+1)f+1\)，取严格局部零的 Kummer 余循环
\[
 c_N=\partial_{\theta^N}(R):G_{F,S}\longrightarrow
                    \mathcal M[\theta^N]\simeq\mathcal O'/\theta^N.
 \tag{3}
\]
这里固定 \(p\) 上的分解群，并利用上一段的当地原像使代表在其上恒零。具体地，先在 \(e_h\) 几何分量取 \([p^k]\)-Kummer 除法，\(kf\ge N\)，再以 \(\theta^f=-p\) 推到 \(\theta^N\) 除法。这样 (3) 也适用于有限生成群的 \(p\) 进完成中的 \(R\)，由好约化知它在 \(p\) 外不分歧。在 (3) 选使 \(\theta^{N-1}P_N=L\) 的系数基，则 \(c_N\bmod\theta=\partial_\theta(R)\ne0\)。非零性来自 \(R\notin\theta M\)。其限制是 \(F\) 的普通分裂类域字符，一维假设下生成该字符空间。此构造全程在 \(F\) 上进行。

## 2. 一个全局标量与一个野分解群标量

**全局一阶。** Greenberg 证明 \(J[\pi^3]\subset J(K)\)。Kurihara 命题 4.1 确定每个费马商 \(J_s(K)[p^\infty]\) 恰是 \(J_s[\pi^3]\)。特别 \(J[\pi^4]\) 上有非平凡的 \(G_K\) 作用，已有的三层则全部固定。秩一标量表示因而存在 \(g_1\in G_K\) 使 \(v_\pi(\rho_h(g_1)-1)=3\)，即 \(v_\theta(\rho_h(g_1)-1)=1\)。这是对实际商的全局非零性。[Kurihara，原刊第 232 页，命题 4.1](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf#page=10) · [Greenberg，费马商的挠点域](https://www.numdam.org/item/CM_1980__42_3_345_0/)

**局部至多三阶。** 在 \(G_{K_p}\) 上考察 \(\log\rho_h\bmod\pi^{10}\)。三循环参数使任意奇 \(i\) 的参数系数为 \(1+s^i+s^{2i}\)，故 \(\pi^3,\pi^9\) 的系数分别为 \(3\gamma_3,3\gamma_9\)。每个 \(\gamma_i\) 按 \(1\mapsto\zeta_p\) 扭为 Kummer 类后，所张成的线等于 \(\eta_i=e_{1-i}[1-\zeta_p]\) 的线，允许两个同为零。这来自全部商的 Jacobi 指数关系和 Greenberg 对全体费马商 \(p\)-挠点域的定理。所用两个系数的指数小于 \(p-1\)，所以在这段截断对数中没有整圈进位。[商族的 Tate 系数推导，第 2 节](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md) · [Greenberg，定理 4](https://www.numdam.org/item/CM_1980__42_3_345_0/)

若 \(w=p-i\)，且 \(p\nmid\operatorname{num}(B_w)\)，则 \(\eta_i\) 在 \(K_p\) 非零。以下只用这个方向。取 \(a\) 使 \(a^w\ne1\bmod p\)，令 \(v_a=(1-\zeta_p^a)/(a(1-\zeta_p))\)。模 \((\zeta_p-1)^{w+1}\) 取截断变元 \(T=\log(1+(\zeta_p-1))\)。在该截断环中，Galois 作用按 \(T\mapsto bT\)。从 \(\log((\exp X-1)/X)\) 的有理展开得到
\[
 [T^w]\log v_a=\frac{(a^w-1)B_w}{w\,w!}.
\]
这是剩余特征 \(p\) 的有限计算，所用最高阶 \(w+1<p-1\)。该系数非零即使取权 \(w\) 的单位仍非 \(p\) 次幂。在该非平凡权中 \(a\) 的投影为零，而 \(v_a\) 的投影为 \((a^w-1)\eta_i\)，故断言成立。

若所选当地分解群的所有标量均为 \(1\bmod\theta^4\)，其在 \(G_{K_p}\) 上的两个系数都会消失，迫使 \(p\mid\operatorname{num}(B_{p-3}),\operatorname{num}(B_{p-9})\)。Herbrand–Ribet 给出 \(A_K^{(3)}\ne0,\ A_K^{(9)}\ne0\)。这两个权在 \(H_3\) 下均固定，由理想范数和延拓，它们属于 \(\mathrm{Cl}(F)/p\) 的两个不同分量，与秩一矛盾。遂存在野分解群中的 \(\tau\) 使 \(1\le b=v_\theta(\rho_h(\tau)-1)\le3\)。若 \(p\nmid\operatorname{num}(B_{p-3})\)，同理已有 \(b=1\)。[Ribet，§1](https://math.berkeley.edu/~ribet/Articles/invent_34.pdf#page=2)

## 3. 用交换子读出分裂类群

取 \(g\in G_{F,S}\) 使 \(c_N(g)\bmod\theta\ne0\)。把 \(g\) 送至仿射元 \((c_N(g),\rho_h(g)\bmod\theta^N)\)，因线性部交换，而 \(c_N(\tau)=0\)，交换子 \(\tau g\tau^{-1}g^{-1}\) 的线性部为一、平移部为
\[
                          (\rho_h(\tau)-1)c_N(g).
\]
它属于 \(I=c_N(G_{E_N,S})\)，是赋值恰为 \(b\) 的元素。限制到 \(G_{E_N,S}\) 后 (3) 是普通同态，在 \(E_N\) 的每一处野素都为零。确实，相应野分解群是原分解群的共轭与标量核之交，而对线性部为一的元素共轭只把其平移乘以单位。因此类域论给 \(B(E_N)\twoheadrightarrow I\)。

该像 \(I\) 是加法子群，且稳定于 \(\rho_h(g_1)\)。故它对 \(x=\rho_h(g_1)-1\) 的乘法稳定。由 \(v_\theta(x)=1\)，\(x\) 生成整数环 \(\mathcal O'\)：\(F_p/\mathbf Q_p\) 全分歧，\(x\) 是一致化元，首一最小多项式为 \(f\) 次 Eisenstein 多项式。因而 \(I\) 是 \(\mathcal O'/\theta^N\) 的理想，即 \(\theta^a\mathcal O'/\theta^N\)，其中 \(a\le b\)。将此理想作为加法群商到 \(\mathcal O'/\theta^{N-b}\)，即得 (1) 与加强形式。最后 \(\mathcal O'/\theta^{f+1}\) 的加法群模 \(p\) 维数为 \(f\)，而其 \(p\) 倍子群阶为 \(p\)，故分解为 (2) 中所列的群。

式 (2) 对应的循环 \(p^2\) 次扩张的底域是 \(E_{f+4}\)。要把同阶的严格分裂类域降到 \(F\)，仍须控制有理整圈进位中的 Bockstein 类；仅知道 \(F\) 的模 \(p\) 类群一维，不能将进位方程中全部含低层 Tate 系数的项消去。第一情形已有 \(A_K^{(3)}\) 及 \(A_K^{(9)}\) 两个普通类群非零分量，因此在 \(p\equiv1\bmod3,\ \dim\mathrm{Cl}(F)/p=1\) 时，可直接排除所有第一情形轨道。[Mirimanoff，定理 I，第 54 页](https://gdz.sub.uni-goettingen.de/id/PPN243919689_0128?tify=%7B%22pages%22%3A%5B58%5D%7D) · [整圈进位及类群提升的区分，第 5 节](FERMAT_NINTH_WEIGHT_MASSEY_AND_THE_INTEGRAL_BOCKSTEIN.md)

## 4. 任意子域类秩下的局部标量首项及类群商

**定理【本稿推导】。** 仍取 \(p\ge37,\ p\equiv1\bmod3,\ f=(p-1)/3\)。用普通 Bernoulli 数定义整数
\[
 b_0=\min\{\,m:1\le m<f,\ m\text{ 为奇数},\
                p\nmid\operatorname{num}B_{p-3m}\,\}.
\]
这个集合恒非空。设 \(t=\dim_{\mathbf F_p}\mathrm{Cl}(F)/p\)，则
\[
 b_0=\min_{\tau\in G_{F_v}}v_\theta(\rho_h(\tau)-1)
 \ \le\ \min(2t+1,f-11).
 \tag{4}
\]
若有第二情形反例，对每个 \(b_0<N\le(H+1)f+1\)，有满射
\[
                B(E_N)\ \longrightarrow\ \mathcal O'/\theta^{N-b_0}.
 \tag{5}
\]
特别在仅由指数与特殊商确定的 \(E_f\) 上，野素全分裂类群的 \(p\) 秩至少 \(f-b_0\)；在 \(E_{4f+1}\) 上它有商
\[
       (\mathbf Z/p^4)^{12}\ \oplus\ (\mathbf Z/p^3)^{f-12}.
 \tag{6}
\]
这里 \(E_f\) 是同一几何特征分量的 \(p\) 挠点域，\(f\ge12\)。式 (5) 还保留实际 \(b_0,H\) 给出的更高精度。

**局部标量。** 取 \(w=p-3m\)。它是 \(4\le w\le p-3\) 的偶数。第 2 节的截断单位计算在这一权是充要条件：设 \(\lambda=\zeta_p-1\)，单位滤过的 \((1+\lambda^n)/(1+\lambda^{n+1})\) 具有权 \(n\)（此处省略各幂乘当地整环）。当地 \(\mu_p\) 的权是一，而 \(1+\lambda^{p+1}\mathcal O\) 全是 \(p\) 次幂，这是对 \(1+\lambda^2\mathcal O\) 取通常的收敛对数得到的。在 \(2\le n\le p\) 中权 \(w\) 恰好出现一次。该层自身保留在模 \(p\) 幂商中，因为主单位的 \(p\) 次幂属于 \(1+\lambda^{p+1}\mathcal O\)（先扣除 \(\mu_p\)）。因此 \(\eta_{3m}\) 在当地非零当且仅当第 2 节中的系数 \((a^w-1)B_w/(w\,w!)\) 非零，其中 \(a^w\ne1\bmod p\)。这一步的形式变元 \(T\) 仅用于次数小于 \(p-1\) 的截断环。

在 \(G_{K_p}\) 上，\(\log\rho_h\bmod\theta^f\) 的奇次系数为 \(3\gamma_{3m}\)，偶次为零，且 \(\gamma_{3m}\) 的当地消失与 \(\eta_{3m}\) 相同。首次非零系数的次数与 \(\rho_h-1\) 的首次非零次数一致。两个当地标量像 \(\rho_h(G_{F_v})\) 与 \(\rho_h(G_{K_p})\) 相等，因为前者是 pro-\(p\) 群而两域的次数为三。为见 \(b_0\le f-11\)，在 \(p\ge43\) 取两个正奇数 \(m=f-11,f-13\)，这时 \(p-3m=34,40\)。Bernoulli 数的有理值为
\[
            B_{34}=2577687858367/6,\qquad B_{40}=-261082718496449122051/13530 .
\]
两个分子的最大公因数为一，至少一个在 \(p\) 处为单位。在剩余的 \(p=37\) 处，第一个分子模 \(37\) 为 \(12\)，取 \(m=f-11=1\) 即可。这也保证已经在截断范围内遇到非零系数。所有正奇数 \(m<b_0\) 都对应一个非零类群权 \(3m\)，由 Herbrand–Ribet 和范数这些互异的权均在 \(A_F\) 中。因此 \((b_0-1)/2\le t\)，证明 (4)。

**交换子与群的阶。** 第 1 节的深本原点在每一个子域类秩下存在，秩一假设只曾用于说明首字符张成整个对偶。这里仅用其非零性来选 \(g\)。在 (4) 选达到最小值的 \(\tau\)，第 3 节的交换子随即给 \(I\) 内赋值恰为 \(b_0\) 的平移。全局一阶标量由同一 Kurihara 定理给出，也独立于 \(t\)。第 3 节的理想论证即得 (5)。取 \(N=f\) 得秩界。取 \(N=4f+1\)，由 \(H\ge3\) 可用此层；又 \(N-b_0\ge3f+12\)，故可以再商到 \(\mathcal O'/\theta^{3f+12}\)。因 \(\theta^f=-p\)，后者作为加法群有十二个 \(p^4\) 因子和 \(f-12\) 个 \(p^3\) 因子，即 (6)。

例如 \(p=379\) 的全部不规则指标为 \(100,174\)，只有 \(100\equiv1\bmod3\)，故其 \(F\) 的模 \(p\) 类群秩一。又 \(376\) 是正则指标。于是第二情形反例会要求固定域 \(E_{126}\) 的分裂类群秩至少 \(125\)，并要求 \(B(E_{128})\) 有 \(\mathbf Z/379^2\oplus(\mathbf Z/379)^{125}\) 商。这一算例只代入已验证的底域指标，尚未计算这两个扭点域的类群。[HHO 指标及小素数独立复算](FERMAT_HHO_CLASS_GROUP_WEIGHTS_MODULO_THREE.md)

## 5. 降到有理数上的 \(p\) 幂次域并保留循环商的阶

取 \(k\ge1\)，令 \(D_{kf}=E_{kf}^{\widetilde\Delta}\)，其中 \(\widetilde\Delta\) 是 \(\Delta'=\mathrm{Gal}(F/\mathbf Q)\) 的驯补群。这个定义有效，因为几何幂等元 \(e_h\) 在 \(\mathbf Q\) 上定义，算术作用又将 \(\theta^{kf}\) 变成其单位倍，所以 \(E_{kf}/\mathbf Q\) 正规。其在 \(F\) 上的核是有限阿贝尔 \(p\) 群，\(|\Delta'|=f\) 素于 \(p\)。Schur–Zassenhaus 保证补群存在且共轭，故 \(D_{kf}\) 的嵌入依赖该选择，而所得数域互为共轭并在 \(\mathbf Q\) 上同构。其次数是 \(p\) 的幂。记 \(B(D)=\mathrm{Cl}(\mathcal O_D[1/p])\{p\}\)。

**定理。** 若有第二情形反例，则对 \(2\le k\le H+2\) 总有
\[
                         B(D_{kf})\twoheadrightarrow\mathbf Z/p^{k-1}.
 \tag{7}
\]
若再有 \(\dim\mathrm{Cl}(F)/p=1\)，则对 \(1\le k\le H+2\) 有
\[
                         B(D_{kf})\twoheadrightarrow\mathbf Z/p^k.
 \tag{8}
\]
特别取 \(k=5\)。定理给出固定数域 \(D_{5f}\) 的一个野素全分裂循环 \(p^4\) 次商，子域底类群秩一时给出循环 \(p^5\) 次商。

沿用第 1 节的有理深点 \(X=\theta^jR,\ 0\le j<f\)。其首层普通字符 \(u=\partial_\theta(R)\) 的函数权为 \(j+1\)，即 \(u(\delta g\delta^{-1})=\xi(\delta)^{j+1}u(g)\)。这个权不是平凡权，否则范数与延拓给它来自 \(\mathrm{Cl}(\mathbf Q)/p=0\)。故
\[
                 i_0=f-j-1\in[1,f-1].
\]
现在固定较高的域 \(E_{kf}\)，而对 \(R\) 只作 \(N=kf-j\) 层除法。因 \(X\) 当地可除 \(p^k\)，\(R_v\) 可除 \(\theta^N\)。故 \(c_N\) 仍可选得在野分解群恒零。限制到 \(G_{E_{kf}}\) 后它是普通同态，对所有野素都为零，且不随对其作余边界校准而改变。上一节交换子实际属于无限标量 \(\rho_h\) 的核，因为其像群交换。特别该交换子属于 \(G_{E_{kf}}\)，在这一较高域内的读数仍是 \((\rho_h(\tau)-1)c_N(g)\)。只要 \(N>b=v_\theta(\rho_h(\tau)-1)\)，同一全局一阶标量也稳定这个限制像。因此 \(B(E_{kf})\) 的像 \(I'\) 含 \(\theta^b\mathcal O'/\theta^N\)。这一步直接在较高域中检测元素的阶。

计算 \(\widetilde\Delta\) 对 \(I'\) 的作用。取满足 \(\theta^{N-1}P_N=L\) 的系数基，使 \(\delta P_N=\xi(\delta)^{1-N}P_N\)。该选择由驯补群的特征幂等元得到，因为在最上分次上述等式已由 \(L\) 有理给出。Kummer 类在作用下变以 \(\xi^{-j-N}\)，其中 \(\delta R=\xi^{-j}R\)，取 \(\theta^N\) 原像再减 \(N\) 权。对 \(g\in G_{E_{kf}}\) 把限制同态写作 \(v(g)P_N\)，即得
\[
               v(\delta g\delta^{-1})
                   =\xi(\delta)^{j+1}\,\delta\bigl(v(g)\bigr).
\]
等式不依赖 \(\delta\) 的绝对 Galois 提升，因为在该限制群上系数作用平凡，余边界也为零。因此 \(B(E_{kf})\to I'\) 在上述半线性作用下等变。第 \(i\) 个 \(\theta\)-分次的特征是 \(\xi^{j+1+i}\)。对任一 \(b\le i<N,\ i\equiv i_0\bmod f\)，对首项在第 \(i\) 级的元素作 \(\widetilde\Delta\) 平均，得到同样首项的实际不变元，它的加法阶是 \(p^{\lceil(N-i)/f\rceil}\)。延拓、范数及驯平均给 \(B(D_{kf})=B(E_{kf})^{\widetilde\Delta}\twoheadrightarrow (I')^{\widetilde\Delta}\)。由有限阿贝尔群结构定理，相应的整阶也给出循环商。

一般情形总可取 \(b\le f\)。若 \(i_0\ge b\)，取 \(i=i_0\)，则 \(N-i=(k-1)f+1\)，得到 \(p^k\) 阶。若 \(i_0<b\)，取 \(i=i_0+f\)，此时 \(k\ge2\) 保证 \(N-i=(k-2)f+1>0\)，得到 \(p^{k-1}\) 阶，同时保证了所用的 \(N>b\)。这证明 (7)。

在秩一情形，若 \(p\nmid\operatorname{num}(B_{p-3})\)，第 2 节给 \(b=1\le i_0\)。若 \(p\mid\operatorname{num}(B_{p-3})\)，则 \(A_K^{(3)}\ne0\)，由 \(H_3\) 不变量下降及秩一，它就是 \(A_F\) 的唯一非零分量，在 \(\Delta'\) 上的权为 \(\xi=\omega^3\)。故 \(u\) 的函数权迫使 \(j+1=1\)，于是 \(i_0=f-1\ge3\ge b\)。两支皆可取 \(i=i_0\)，即证 (8)。这里的循环类域底域为驯补群固定域 \(D_{kf}\)，并保留其全部野素上的完全分裂。
