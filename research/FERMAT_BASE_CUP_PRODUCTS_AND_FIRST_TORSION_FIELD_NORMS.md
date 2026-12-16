# 底域的两条杯积及低层挠点域的理想范数

取素数 \(p\ge37\)，\(e=p-1\)，\(K=\mathbf Q(\zeta_p)\)，\(S\) 由唯一的 \(p\) 上素 \(\mathfrak p\) 与无穷处组成。令 \(A=\operatorname{Cl}(K)/p\)，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，用 \(A_d\) 表示 Teichmüller 权 \(\omega^d\) 分量，下标均模 \(e\)。置
\[
 U=H^1_S(K,\mu_p),\qquad
 C_i:U\longrightarrow H^2_S(K,\mu_p)=A,\qquad a\longmapsto\chi_i\cup a
 \quad(i=3,5).
\]
最后的等号来自 Kummer 正合列、\(\mathfrak p\) 主及 \(\operatorname{Br}(\mathcal O_K[1/p])[p]=0\)。后者来自局部不变量和公式，因为允许的有限位置只有一个，且无实位置。这里把有 \(\mu_p\) 系数的 \(U\) 与有平凡系数的两个特征 \(\chi_i\) 明确区分。后者的上同调权是 \(-i\)，故 \(C_i(U_b)\subset A_{b-i}\)。

**底域判据（本稿推导）。** 对每个 \(d\in\mathbf Z/e\mathbf Z\) 定义
\[
 Q_d=A_d\big/\big(C_3(U_{d+3})+
                      C_5(\ker C_3\cap U_{d+5})\big).                    \tag{1}
\]
设 \(J\) 为费马商曲线 \(w^p=t(1-t)\) 的 Jacobian。每一个满足 \(T\in J(\mathbf Q)\cap p^2J(\mathbf Q_p)\)、\(T\notin pJ(\mathbf Q)\) 的点，都迫使某个 \(Q_d\ne0\)。这个 \(d\) 由 \(T\) 在 \(K\) 上的首个除法失败唯一确定。故若所有 \(Q_d=0\)，则该指数的本原第二情形以及第一情形中有一对所选坐标模 \(p\) 相等的分支都排除。这两种输入均已有从同一费马点提取上述 \(T\) 的证明。[整点的本原类及精确当地深度](FERMAT_SPLIT_CLASS_GROUP_OF_THE_FIFTH_TORSION_FIELD.md)

## 1. 本原点的第一条底域特征

记 \(O=\mathbf Z_p[\zeta_p]\)，取满足 \(\varpi^e=-p\)、\(\delta\varpi=\omega(\delta)\varpi\) 的一致化元。记 \(M_n=J[\varpi^n]\)，\(P_1\) 为有理尖点线的生成元。用 \(M=J(K)^\wedge_p\)、\(M_{\mathfrak p}=J(K_{\mathfrak p})^\wedge_p\) 作 \(O\) 模运算。完备化不改变相应的有限商。因圆分度数 \(e\) 素于 \(p\)，取迹见 \(T\notin pM\)。遂有唯一 \(0\le j<e\) 满足 \(T\in\varpi^j M\setminus\varpi^{j+1}M\)。取权 \(-j\) 的原像 \(R\) 使 \(\varpi^j R=T\)。可以对任一原像作权投影；任何两个同权原像之差在 \(M_j(K)\)，其分次权 \(0,-1,\ldots,1-j\) 均异于 \(-j\)，故此 \(R\) 唯一。将当地的 \(\varpi^{2e}\) 原像同样投影，便得 \(R|_{\mathfrak p}\in\varpi^{2e-j} M_{\mathfrak p}\)，这里也用了 \(M_j(K_{\mathfrak p})\) 的同一权重排除。

写 \(\delta_n(R)\) 为对 \(\varpi^n\) 的 Kummer 类。有限层映射由 Tate 模 Kummer 映射在完备化上定义，也可与真正的代数同源 \((1-\zeta_p)^n\) 比较，两者只差 \(O\) 中的单位。令
\[
       d=j+1,\qquad \delta_1(R)(g)=u(g)P_1 .
\]
由 \(j\) 的最大性，\(u\ne0\)。在好约化处，素于剩余特征的同源原像扭子不分歧；在 \(\mathfrak p\)，\(u=0\)。因此 \(u\) 来自 \(A\)，且 \(u(\delta g\delta^{-1})=\omega(\delta)^d u(g)\)，故 \(u\in A_d^*\)，其中星表示 \(\mathbf F_p\) 线性对偶。一般地 \(\delta_n(R)\) 的上同调权为 \(-j-n\)，因为对应原像的权要再减 \(n\)。由 \(A_0=0\) 也可排除 \(d=0\)。这一基础权只用一般谱的局部及整体可除性。[首层纯权重与有限层规范](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)

## 2. 同一个余循环的两个紧支撑关系

在 \(G_K\) 的标量表示上有
\[
 \rho(g)=1+\chi_3(g)\varpi^3+\chi_5(g)\varpi^5\bmod\varpi^6.
\]
两个特征全局均非零，且在共轭下分别按 \(\omega^3,\omega^5\) 变换。原证明用主商参数 \(1\) 的 Jacobi 和、权 \(-2,-4\) 的实类群消失及逐权单位指数。这里允许 \(\chi_3,\chi_5\) 在 \(\mathfrak p\) 上的任意消失情形。[低层表示及两个单位线的输入](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [Greenberg，第 4–5 节](https://www.numdam.org/item/CM_1980__42_3_345_0/)

取 \(K(M_6)/\mathbf Q\) 的一个 \(\Delta\) 补群。由分次权重和 \(p\nmid e\)，可取纯权重 \(1-i\) 的基 \(P_i\in M_i\)，使 \(\varpi P_i=P_{i-1}\)（\(2\le i\le6\)）。\(M_6\) 此处是六维 \(\mathbf F_p\) 空间。取 \(f=\sum_{i=1}^6 b_iP_i\) 代表 \(\delta_6(R)\)，由当地深度减去一个余边界，可令整个 \(G_{K_{\mathfrak p}}\) 上 \(f=0\)。所有 \(b_i\) 均可视作 \(G_{K,S}\) 的连续 cochain。最高三个坐标是普通特征，因为 \(\rho-1\) 把 \(M_6\) 送进 \(M_3\)。其中
\[
       b_6=u,\qquad b_4=v\in A_{d+2}^* .
\]
权重计算取系数基的自然权 \(1-i\) 减去整个类的权 \(-j-6\)。最高三个坐标在改变余循环代表时不变，且在 \(\mathfrak p\) 消失。取平凡系数微分 \(db(g,h)=b(g)+b(h)-b(gh)\)，余循环关系逐坐标给
\[
       db_3=-\chi_3\cup u,\qquad
       db_1=-\chi_5\cup u-\chi_3\cup v .                              \tag{2}
\]
因为 \(b_3,b_1\) 自身在 \(\mathfrak p\) 上恒为零，这两条关系在紧支撑复形中都给零类。具体地，\(\widetilde u=(u,0)\)、\(\widetilde v=(v,0)\) 是规范紧支撑提升。次数零的全局至当地限制为同构，复无穷处采用修正上同调，故 \(H^1_c(K,\mathbf F_p)\) 正是 \(A^*\)。与 \(U\) 中任意类作杯积并取迹，再用算术对偶 \(H_c^1(K,\mathbf F_p)\times H_S^2(K,\mu_p)\to\mathbf F_p\)，得到
\[
              u C_3=0,\qquad u C_5+v C_3=0 .                         \tag{3}
\]
Artin 互反与对偶配对取一致的符号；调换两个次数一的因子对第二式两项同时改变符号。故 \(u\) 杀掉 (1) 的分母。反过来，给定 \(u\in A_d^*\) 杀掉该分母，映射 \(a\mapsto-u C_5(a)\) 在 \(U_{d+5}\) 上经 \(C_3\) 的像分解。将所得线性泛函延拓到 \(A_{d+2}\)，即得满足 (3) 的 \(v\)。因此 (1) 准确表达 **这两条线性条件** 对 \(u\) 的全部要求；由满足它们的泛函重建 Mordell–Weil 点另需证明。[Milne，Arithmetic Duality Theorems，第 II 章](https://www.jmilne.org/math/Books/adt.html) · [既有指定权重的紧支撑杯积](FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)

例如当 \(A_{d+2}=0\) 时，(1) 分母是 \(C_3(U_{d+3})+C_5(U_{d+5})\)。若同时 \(\dim A_d=1\)，任一杯积有一个非零值即排除此 \(d\)。有相邻权重时，保留第二项的 \(\ker C_3\) 表示两式共用同一个 \(v\) 所容许的精确消元。

## 3. 将单个杯积的像精确写为理想范数

以下结论适用于任一非零 \(\alpha\in H^1_S(K,\mathbf F_p)\)。置 \(L=\bar K^{\ker\alpha}\)（在固定代数闭包中取与特征对应的扩张），选 \(\alpha(\sigma)=1\) 的 \(\sigma\in\operatorname{Gal}(L/K)\)。令 \(B=\operatorname{Cl}(\mathcal O_L[1/p])/p\)，\(H_L/L\) 为对应的最大处处不分歧、在所有 \(p\) 上素完全分裂的初等阿贝尔 \(p\) 扩张。\(H_L/K\) 正规，令 \(\Gamma=\operatorname{Gal}(H_L/K)\)。有正合列 \(1\to B\to\Gamma\to\langle\sigma\rangle\to1\)。定义
\[
 P=\langle x^p:x\in\Gamma\rangle\subset B,\qquad
 \bar B=B/P .
\]
底域的分裂初等类域 \(H_K\) 包含在 \(H_L\) 中，因为 \(LH_K/L\) 满足同样分歧、分裂与指数条件。对 \(B\) 的限制映射至 \(\operatorname{Gal}(H_K/K)=A\) 正是理想范数 \(N=N_{L/K}\)。因 \(A\) 的指数为 \(p\)，\(N\) 通过 \(\bar B\)。

**范数公式（本稿推导）。** 记理想延拓为 \(\iota:A\to B\)。则 \(P=\iota(A)\)，因而以下右侧只需两个数域本身的 \(S\)-类群：
\[
  \operatorname{im}(\alpha\cup -:U\longrightarrow A)
       =N(\bar B^\sigma)=N\big((B/\iota(A))^\sigma\big).
                                                                         \tag{4}
\]
若 \(\alpha|_{\mathfrak p}\ne0\)，还有
\[
             \operatorname{im}(\alpha\cup-)=N(B^\sigma).               \tag{5}
\]
这里取的是模 \(p\) 的 \(S\)-类群内的不动元，理想类在整 \(p\)-群中是否有不动提升对 (4) 并无要求。

**证明。** 给定 \(u\in A^*\)。由紧支撑对偶与杯积的结合律，\(u(\alpha\cup U)=0\) 当且仅当 \(\alpha\cup\widetilde u=0\) 于 \(H^2_c(K,\mathbf F_p)\)。在映射锥中，这等价于存在 \(G_{K,S}\) 的连续函数 \(t\)，满足
\[
             t(xy)=t(x)+t(y)+\alpha(x)u(y),\qquad t|_{\mathfrak p}=0 .
                                                                         \tag{6}
\]
当地修正项的零次微分为零，因为系数是平凡模。三元组 \((\alpha,u,t)\) 给到三阶幺幂上三角矩阵群的同态，依次放在第 \(12,23,13\) 位。该群对奇素数 \(p\) 的指数为 \(p\)。限制到 \(G_L\) 后像为初等阿贝尔群；由 (6)，在 \(p\) 上各共轭分解群与 \(G_L\) 的交也给零矩阵的三个坐标。故整个同态经 \(\Gamma/P\) 分解。

令 \(l=t|_{\bar B}\)。对 \(\sigma\) 的任一提升作共轭，由 (6) 得
\[
              l(\sigma b)-l(b)=u(Nb),\qquad b\in\bar B .             \tag{7}
\]
因此 \(u\) 杀 \(N(\bar B^\sigma)\)。反之，若 \(u\) 杀此空间，则由有限维线性代数 \(\operatorname{im}((\sigma-1)^*)=(\ker(\sigma-1))^\perp\)，存在 \(l\in\bar B^*\) 满足 (7)。群 \(\Gamma/P\) 的指数为 \(p\)，故任一 \(\sigma\) 的提升 \(s\) 都给循环补群。若 \(\alpha|_{\mathfrak p}\ne0\)，选定 \(\mathfrak p\) 上素的分解群在 \(\Gamma\) 中同构于 \(\operatorname{Gal}(L/K)\)，因为 \(H_L/L\) 在该处全分裂；在此分解群选择 \(s\)，有 \(u(s)=0\)。若 \(\alpha|_{\mathfrak p}=0\)，\(\Gamma\) 中该分解群已经平凡。现在将 \(b\) 映到坐标 \((0,u(Nb),l(b))\)，将 \(s\) 映到 \((1,u(s),0)\)。由 (7) 保持半直积的共轭关系；两个群的相应生成元均满足幂关系 \(s^p=1\)。这个同态给出了 (6) 所需的当地零修正 \(t\)。

这证明了两侧的零化子相同，从而得到 (4)。当 \(\alpha|_{\mathfrak p}\ne0\)，上述分解群已在 \(\Gamma\) 自身提供阶 \(p\) 的补群。把全部论证中的 \(\bar B\) 改为 \(B\)，用这个补群构造逆向同态即得 (5)。当 \(\alpha|_{\mathfrak p}=0\) 时，直接使用 \(\bar B\) 可以保留任一提升必须满足的 \(p\) 次幂关系。

为识别 \(P\)，取 \(K\) 的一颗 \(S\) 外素 \(\mathfrak q\)，使 \(\alpha(\operatorname{Frob}_{\mathfrak q})=1\)。设 \(\mathfrak Q=\mathfrak q\mathcal O_L\) 为惰性唯一上素，\(s\in\Gamma\) 为任一相应 Frobenius。按算术 Frobenius 的互反约定 \(s^p=[\mathfrak Q]=\iota[\mathfrak q]\in B\)。对 \(b\in B,\ 1\le i<p\)，有
\[
       (bs^i)^p=\operatorname{Tr}_\sigma(b)+i[\mathfrak Q]\quad\text{于 }B,
       \qquad \operatorname{Tr}_\sigma=\sum_{k=0}^{p-1}\sigma^k .
\]
因此 \(P=\operatorname{Tr}_\sigma B+\mathbf F_p[\mathfrak Q]\)，而 \(\operatorname{Tr}_\sigma B=\iota(NB)\)。由 \(H_K\subset H_L\)，\(NB=\operatorname{Gal}(H_K/(H_K\cap L))\)。若 \(\alpha|_{\mathfrak p}\ne0\)，有 \(H_K\cap L=K\)，故 \(NB=A\)。若 \(\alpha|_{\mathfrak p}=0\)，有 \(L\subset H_K\)，故 \(NB=\ker(\alpha:A\to\mathbf F_p)\)，再加上 \([\mathfrak q]\) 即为整个 \(A\)。两种情形均得 \(P=\iota(A)\)。

写 \(I=(\sigma-1)\subset\mathbf F_p[\operatorname{Gal}(L/K)]\)。范数还诱导同构 \(\bar B/I\bar B\simeq NB\)。确实，\(\Gamma/P=\bar B\rtimes\langle s\rangle\) 的阿贝尔化为 \((\bar B/I\bar B)\oplus\langle s\rangle\)。为得到 \(A\)，只需商去各野素分解群的像，因为这个阿贝尔化已经有指数 \(p\) 且在 \(S\) 外不分歧，并包含整个 \(H_K/K\) 对应的商。若 \(\alpha|_{\mathfrak p}=0\)，分解群平凡，则 \(\bar B/I\bar B\) 对应于 \(\ker\alpha\)。若 \(\alpha|_{\mathfrak p}\ne0\)，按上文取当地补元 \(s\)，所有共轭分解群在阿贝尔化中的公共像恰为 \(\langle s\rangle\)。此时 \(\bar B/I\bar B\) 对应整个 \(A\)。进一步，乘 \(\sigma-1\) 从 \(\bar B/I\bar B\) 满射至 \(I\bar B/I^2\bar B\)，其核恰为 \(\bar B^\sigma\) 的像：若 \((\sigma-1)b\in I^2\bar B\)，可从 \(b\) 减去 \(I\bar B\) 中的元使之不变。因此
\[
              NB\big/\operatorname{im}(\alpha\cup-)
                    \ \simeq\ I\bar B/I^2\bar B .                     \tag{4a}
\]
若 \(\alpha=\chi_i\)，此同构从左侧权 \(d\) 映至右侧权 \(d+i\)，由 \(\delta(\sigma-1)\delta^{-1}\equiv\omega(\delta)^i(\sigma-1)\bmod I^2\) 可见。在 \(\alpha|_{\mathfrak p}\ne0\) 时原 \(\Gamma\) 亦有当地补群，\(\Gamma^{\rm ab}\) 已为初等阿贝尔群；结合 (5)，(4a) 右侧也可用 \(IB/I^2 B\)。McCallum–Sharifi 的引理 6.1 给出了整类群的范数及余不变量，命题 6.3 在相应分裂假设下以整类群不动元的范数给出 \(S\) 单位的杯积像。(4) 的第二个因子取全部 \(U\)，包含 \(S\) 单位和来自 \(A[p]\) 的坐标。[McCallum–Sharifi，第 6 节](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf)

对 \(\alpha=\chi_3\)，\(L=K(M_4)\) 在 \(K\) 上仅 \(p\) 次。如果 \(u\notin\mathbf F_p\chi_3\)，则 \(u_L=u\circ N\ne0\)，(6) 给 \(l\in B^*\) 满足 \((\sigma-1)^*l=u_L\)。由第 2 节 \(b_3\) 的限制可取 \(l\) 为权 \(-(d+3)\) 的线性泛函：它也是 \(\delta_4(R)\) 在 \(G_L\) 上的底坐标，此时系数恒定，故限制与 \(\Delta\) 等变。来自底域的字符全在 \((B^*)^\sigma\)；其中限制核至多为 \(\mathbf F_p\chi_3\)，集中于底域权 \(3\)，而 \(d+3\ne3\)。所以逐权有
\[
                 \dim B_{d+3}\ \ge\ \dim A_{d+3}+1 .                 \tag{8}
\]
特别，若 \(p\nmid B_{p-3}\)，则 \(\chi_3|_{\mathfrak p}\ne0\)，任何 \(u\in A^*\setminus\{0\}\) 均独立于它，(8) 总对首个失败权适用。对 \(\chi_5\) 也能各自使用 (4)。计算 (1) 的第二项仍须把 \(C_5\) 作用于 \(C_3\) 为零的同一批自变量，单知两个像空间不能确定该项。

## 4. 任一野素非零方向的交换子

设当地分解群中有 \(h\) 满足 \(s=v_\varpi(\rho(h)-1)\le e-1\)，写 \(c_s=(\rho(h)-1)/\varpi^s\bmod\varpi\ne0\)。置 \(E=K(M_{s+1})\)、\(B_E=\operatorname{Cl}(\mathcal O_E[1/p])/p\)。本原点的 \(R\) 在当地可除 \(\varpi^{s+1}\)，故 \(\delta_{s+1}(R)\) 有余循环代表 \(F\) 在该分解群上恒零。其限制到 \(G_E\) 为从 \(B_E\) 出发的同态，记为 \(\phi\)。理由是 \(M_{s+1}\) 在 \(E\) 上恒定，且 \(J\) 在 \(p\) 外好约化。在其它 \(p\) 上素，\(G_E\) 内共轭的局部元素仍给零值。对任意 \(g\in G_K\)，标量作用可交换，故 \([h,g]\in G_E\) 且
\[
              \phi([h,g])=(\rho(h)-1)F(g)=c_s u(g)P_1.                 \tag{9}
\]
这里利用 \(\varpi^s F=\delta_1(R)\) 以及 \(M_1\) 上只见首系数。当 \(u(g)\ne0\)，该指定交换子在 \(B_E\) 中非零。对 \(K(M_{s+1})/\mathbf Q\) 的任一 \(\Delta\) 补群，\(\phi\) 满足 \(\phi(\delta b)=\omega(\delta)^{j+s+1}\delta\phi(b)\)，因其上同调类为权 \(-j-s-1\) 且限制上没有余边界。故 (9) 的理想类投影到 \(B_{E,d+s}\) 后读数仍非零。若 \(u|_{G_E}=0\)，则 \(\phi(B_E)\subset M_s\)，\(\rho(h)-1\) 杀掉这个模，故 (9) 甚至在 \(B_E/(h-1)B_E\) 上仍可读出。若 \(u|_{G_E}\ne0\)，取 \(\phi\) 的 \(P_1\) 坐标 \(l\)，可得 \(l(hb)-l(b)=c_s u(N_{E/K}b)\)，从而另须 \(u\big(N_{E/K}(B_E^{h})\big)=0\)。

当地 \(\chi_3\) 非零时取 \(s=3\)，只需次数 \(p\) 的域。当地 \(\chi_3=0,\ \chi_5\ne0\) 时可取 \(s=5\)，只需次数 \(p^2\) 的 \(K(M_6)\)，此时 \(u\in\mathbf F_p\chi_3\) 的情况也由 (9) 保留。对其余谱，主商的权 \(e-3\) 当地 Jacobi 和首系数因子为 \(2-2^{-3}=15/8\bmod p\)，相关 Bernoulli 数为 \(B_4=-1/30\)，故总可取 \(s=e-3\)。所以本节统一在 \(K(J[p])\) 的子域内成立。[Greenberg 的当地计算](https://www.numdam.org/item/CM_1980__42_3_345_0/) · [权 \(e-3\) 的标量及整幂限制定理](FERMAT_INTEGRAL_DIVISIBILITY_AND_KUMMER_SOURCE.md)

整 \(p^a\) 限制定理用权 \(e-3\) 的当地标量和权 \(3\) 的全局标量规范化余循环，再用权 \(0,e-1\) 的当地生成元排除规范同态；其论域是有理类和含完整 \(J[p^a]\) 的域。这里在较小的 \(E\) 上使用单独的 \(\varpi^{s+1}\) 类以及实际同一 \(R\)，故无需把那条整幂定理的结论外推到较小系数。对一般不规则指数，仍须算出 (1) 的分母或与 (8)、(9) 不相容的类群数据，方可得到矛盾。

## 5. 第八层给出的权七杯积与秩二排除

对 \(i=7\) 用 \(\log\rho\) 的系数定义加法特征 \(\chi_7\)，写 \(C_7(a)=\chi_7\cup a\)。给定一个第 1 节的纯权 \(-j\) 原像 \(R\)，假设 \(R_{\mathfrak p}\in\varpi^8 M_{\mathfrak p}\) 且 \(A_{d+1}=0\)，其中 \(d=j+1\)。第 1 节的 \(T\in p^2J(\mathbf Q_p)\) 自动满足所需当地深度。则同一个非零 \(u\in A_d^*\) 有 \(v\in A_{d+2}^*,\,w\in A_{d+4}^*\) 满足
\[
        uC_3=0,\qquad uC_5+vC_3=0,\qquad uC_7+vC_5+wC_3=0.          \tag{10}
\]
三个式子分别在 \(U_{d+3},U_{d+5},U_{d+7}\) 上取值。

**标量的六次项和余循环的权。** 模 \(\varpi^8\) 可把 \(O/(\varpi^8)\) 写成 \(\mathbf F_p[\varpi]/(\varpi^8)\)，因为 \(e>8\)。\(\log\rho\) 从次数三起，非平凡偶权由 \(\rho\bar\rho=\chi_{\rm cyc}\) 排除，而其有理权零的对数分量在 \(pO\) 中。故取指数给
\[
  \rho=1+\chi_3\varpi^3+\chi_5\varpi^5+
              \tfrac12\chi_3^2\varpi^6+\chi_7\varpi^7\bmod\varpi^8 ,
                                                                         \tag{11}
\]
其中 \(\chi_3^2(g)=\chi_3(g)^2\) 是显式函数。单位群的对数证明这里的 \(\chi_7\) 为加法特征，且其共轭权为 \(7\)。主商的 Jacobi 和系数为 \(2-2^7=-126\)，对本稿的 \(p\) 是单位；在 Vandiver 条件下相应的圆分单位 \(\eta_7\) 非零。式 (10) 的形式无需事先假定其杯积非零。[Greenberg，第 4–5 节](https://www.numdam.org/item/CM_1980__42_3_345_0/) · [圆分单位与点的低层表示](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)

先将 \(\partial_{\varpi^8}(R)\) 的代表校准为在 \(G_{K_{\mathfrak p}}\) 恒零。为同时保存纯权重，取包含 \(K(M_8)\) 和此余循环分解域的有限正规扩张，再合成它的各 \(\Delta\) 共轭域，记所得域为 \(\Omega\)。它在 \(K\) 上是 \(p\)-扩张，因为有限余循环与标量联立给出的仿射群像是 \(p\) 群。固定 \(\Omega\) 在 \(p\) 上的一颗素，因 \(K\) 上只有一个野素，其在 \(\operatorname{Gal}(\Omega/\mathbf Q)\) 的分解群映满 \(\Delta\)。由 Schur–Zassenhaus 在这个分解群内选取 \(\Delta\) 补群。它保持 \(K\) 上的野素分解子群。在 cochain 空间对已校准的代表作权 \(-j-8\) 的幂等投影，因该上同调类本来就是此权，仍代表同一类，且各个投影项在所选分解子群上仍为零。

以该补群选取权 \(1-i\) 的相容基 \(P_i\)，写投影后的余循环为 \(\sum_{r=0}^7 f_rP_{8-r}\)。则每个函数满足 \(f_r(\delta g\delta^{-1})=\omega(\delta)^{d+r}f_r(g)\)。最高三个 \(f_0,f_1,f_2\) 是普通特征，其类依次在 \(A_d^*,A_{d+1}^*,A_{d+2}^*\)，且 \(f_0=u\)。由 \(A_{d+1}=0\)，作为函数有 \(f_1=0\)。于是 \(df_4=-\chi_3\cup f_1=0\)，故 \(f_4\) 也是在野素分裂的处处不分歧普通特征，权为 \(-(d+4)\)。取 \(v=f_2,\ w=f_4\)。底坐标的完整等式为
\[
  df_7=-\chi_7\cup f_0
        -\tfrac12\chi_3^2\cup f_1-\chi_5\cup f_2-\chi_3\cup f_4 .       \tag{12}
\]
这里第二项意为函数 \((g,h)\mapsto\tfrac12\chi_3(g)^2 f_1(h)\)，由 \(f_1=0\) 消失。再用 \(df_3=-\chi_3\cup f_0\)、\(df_5=-\chi_5\cup f_0-\chi_3\cup f_2\) 及三个修正函数 \(f_3,f_5,f_7\) 在野素恒零，按第 2 节的紧支撑对偶即得 (10)。

具体消去 \(v,w\) 时，令
\[
 D_d(a,b,c)=(C_3 a+C_5 b+C_7 c,\ C_3 b+C_5 c,\ C_3 c)
\]
从 \(U_{d+3}\oplus U_{d+5}\oplus U_{d+7}\) 映至 \(A_d\oplus A_{d+2}\oplus A_{d+4}\)。三式对 \(u\) 的联合要求恰为 \(u\big((A_d\oplus0\oplus0)\cap\operatorname{im}D_d\big)=0\)，其中把该交识别为 \(A_d\) 的子空间。因为其余两行坐标上的函数可以从子空间线性延拓；等价地，满足 (10) 的三元组就是 \((\operatorname{im}D_d)^\perp\)。这保留了 (10) 中两次出现的同一个 \(v\)。

**Vandiver 且底域秩二。** 设 \(A^+=0\)，\(\dim_{\mathbf F_p}A=2\)。若 \(C_3,C_5,C_7\) 中任一个在 \(U\) 上的像非零，则该指数的第二情形排除。

事实上假想反例给 \(2\le\dim W\le\dim A=2\)，其中 \(W=\ker(J(\mathbf Q)/p\to J(\mathbf Q_p)/p)\)。由 \(\varpi\) 滤过得到的各分次 \(W_j/W_{j+1}\hookrightarrow A_{j+1}^*\) 的维数差均非负，且总差为零。故在每个权 \(d=j+1\) 上该射都是满的。[秩二下界与逐权的首层射](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

对一般 \(W_j\) 的代表只有当地 \(p\) 可除性，故其 \(R_{\mathfrak p}\) 的保证深度为 \(e-j\)。若 \(j>e-8\)，对应权为 \(-6,-5,-4,-3,-2,-1,0\)。偶权由 \(A^+=0\) 消失；奇权 \(-5,-3,-1\) 的 Herbrand 判据分别用 \(B_6=1/42,B_4=-1/30,B_2=1/6\)，在 \(p\ge37\) 均给零分量。因此每个有贡献的 \(d\) 都有 \(e-j\ge8\)；又 \(d\) 必为奇数，故 \(A_{d+1}=0\)。式 (10) 遂适用于每个 \(A_d^*\) 的任意 \(u\)。第一式对全 \(u\) 给 \(C_3=0\)，第二式继而给 \(C_5=0\)，最后第三式给 \(C_7=0\)。这证明了判据。无需选用数值杯积时，就已得到假想秩二反例对三个权的共同消失条件。

**去除秩二判据中的 Vandiver 假设。** 对任意 \(\dim A=2\) 的指数，只要 \(C_3,C_5,C_7\) 中一个在 \(U\) 上非零，就能排除第二情形。

设实部非零，选 \(A_a\ne0\) 的偶权 \(a\)。因 \(A_0=0\)，这是非平凡偶权。\(U_a\) 中 \(S\) 单位已有一维，类群的 \(p\) 挠再提供至少一维，当地同权的 \(K_{\mathfrak p}^{\times}/K_{\mathfrak p}^{\times p}\) 恰为一维。故有一个非零全局 Kummer 类在当地平凡；它在 \(p\) 外不分歧，去掉 \(\mu_p\) 的扭转后给 \(A_{1-a}^*\) 中非零元。这就是此处使用的反射不等式。总秩为二，故非零谱恰为 \(a,1-a\)，每权一维。[反射的当地单位维数证明](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)

两权不能相邻。否则其中某个权 \(x\) 满足 \(x+1=1-x\bmod e\)，故 \(x=0\) 或 \(x=e/2\)。后者来自 \(K\) 的唯一二次子域 \(k\)：扩张 \(K/k\) 的度数素于 \(p\)，延拓和范数识别 \(p\) 类群同 \(\operatorname{Gal}(K/k)\) 不变量。\(k\) 的判别式绝对值为 \(p\)，Minkowski 理想界使每个类有范数不超过 \(\sqrt p\) 的整理想。范数为 \(n\) 的整理想数至多为除数个数 \(\tau(n)\)，故
\[
 h_k\le\sum_{n\le\sqrt p}\tau(n)
       \le\sqrt p(1+\log\sqrt p)<p .
\]
于是 \(A_{e/2}=0\)。这证明对每个有贡献的 \(d\)，\(A_{d+1}=0\)，无需预设 \(A^+=0\)。

检查尾权时，\(A_{-2}=A_{-4}=0\) 已由 Kurihara 与 \(K_8(\mathbf Z)=0\) 无条件给出；\(A_{-1},A_{-3},A_{-5},A_0\) 如前消失。余下的 \(d=-6\) 有 \(e-j=7\)，足以应用 (3)。故全权仍先后给出 \(C_3=C_5=0\)。当 \(d\ne-6\) 时，所有可能非零的权均可用 (10) 得 \(C_7(U_{d+7})=0\)。最后 \(U_1\) 仅由 \(\zeta_p\) 张成，因为单位的奇部为根单位，而 \(A_1=0\)。Greenberg 定理 4 将 \(K(M_8)\subset K(J[p])\) 包含在圆分单位的 \(p\) 次根合成域里，故 \(\chi_7\) 换成 \(\mu_p\) 系数后属于圆分 \(p\) 单位子空间。对每个 \(1\le t<p\)，\(t\,\{\zeta_p,1-\zeta_p^t\}=\{\zeta_p^t,1-\zeta_p^t\}=0\) 是 Steinberg 关系；相应的 \(S\)-整数杯积也为零。因此 \(C_7(U_1)=0\)。这一步只配对明确的圆分 \(p\) 单位，故同样适用于 \(A_{-6}\ne0\) 的情形。至此所有目标权均已覆盖。[Greenberg，定理 4](https://www.numdam.org/item/CM_1980__42_3_345_0/) · [McCallum–Sharifi，推论 2.6、引理 4.1 的符号计算](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf) · [权 \(-2,-4\) 的原文依据](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)
