# 三循环迹的整饱和与高指数分裂类群商

设 \(p\equiv1\bmod3,\ p\ge37\)，有本原非零第二情形解 \((a,b,c)\)，\(H=v_p(c)\ge3\)。取任一三循环费马商 \(C\)，记其三循环为 \(\rho\)、\(B=C/\langle\rho\rangle,\ A=\mathrm{Jac}(B)\)。置 \(K=\mathbf Q(\zeta_p),\ E=K^{\mathrm{Gal}(K/\mathbf Q)[3]},\ l=[E:\mathbf Q]=(p-1)/3,\ \mathfrak l\mid p\) 为 \(E\) 的唯一野素。以下的 \(\eta\) 表示 \(\mathfrak l\) 的一致化元。小商的 \(p\) 进 Tate 格在 \(\mathcal O_{E,\mathfrak l}\) 上秩一，\((p)=\mathfrak l^l\)。整复乘由 \(\rho\)-不变子簇继承，拉回与推前在 \(p\) 处确定它与 \(A\) 的积分同构，因两个复合在该部分均为乘三。[小商的有理模型、整复乘、第一核与逐层特征，第 1、6 节](FERMAT_CYCLIC_PERMUTATION_QUOTIENT_AND_RANK_GROWTH.md)

**定理。** 两条费马排列轨道的和与差记为 \(Z,V\)，经典二次迹记为 \(G\)，下文固定其素于 \(p\) 的倍数和对称尖点基点。在 \(A(\mathbf Q_p)\) 的无挠 \(p\) 进格中，\((G,V,Z)\) 的三个 Smith 指数精确为 \(0,H,2H\)。在 \(A(\mathbf Q)\) 中设 \(m=v_{p,\mathbf Q}(Z)\) 为最大有理整除深度，则 \(0\le m\le H-2\)，而 \(P=Z/p^m\) 在野素的精确整除深度是 \(2H-m\)。

对每个 \(1\le n\le2H-m\)，存在一个 \(0\le k<l\)，使固定挠域 \(F_n=\mathbf Q(A[p^n])\) 满足
\[
 \mathrm{Cl}(\mathcal O_{F_n}[1/p])/p^n \twoheadrightarrow
 \eta^k A[p^n]\simeq
       (\mathbf Z/p^n)^{\,l-k}\oplus(\mathbf Z/p^{n-1})^{\,k}.          \tag{1}
\]
其中 \(k\) 由 \(P\bmod p\) 的首非零层决定，与 \(n\) 无关。在秩六 A 型，\(k=(p-1-d-2)/3\)，故满阶 \(p^n\) 的因子恰有 \((d+2)/3\) 个。在 D 型则 \(3k+2\) 属于 \(\{p-1-d,1+d\}\)。更小的域 \(\mathbf Q(A[\mathfrak l^{nl-k}])\) 也有同一分裂类群商。特别地，毋须知道反例坐标，对任一三循环商，\(F_5\) 的分裂类群至少有一个 \(p^5\) 因子及 \(l-1\) 个至少 \(p^4\) 的因子；若这个固定有限域不满足该条件，便排除该指数的第二情形。

## 1. 三条迹在整局部格中的深度

在 \(\mathrm{Jac}(C)\) 取 \(C_0\) 为首坐标为零的尖点。两条排列轨道的积分迹为
\((1+\rho+\rho^2)([Q(u_i)-C_0])\)，其中两点分别由第一坐标为 \(c\) 的两个排列得到。由推前和拉回把它们看作 \(A\) 的 \(p\) 进有理点；因 \(\pi^*\pi_*=1+\rho+\rho^2\)，也可直接在 \(A\) 取两条轨道代表的推前。不同原尖点选择在该不变部分只改变素于 \(p\) 的挠点。定义 \(Z\) 为两迹的和，\(V\) 为其差。\(G\) 取前稿中经典二次迹的六倍，再用三个尖点的和作对称校准；与原无挠类只差素于 \(p\) 的倍数。记 \(\Lambda_0\) 为大商整模型 Picard 群的 \(\rho\)-不变李格。

在该不变部分，\(A(\mathbf Q_p)\) 的 \(p\) 进完备群经李对数恰是 \(\Lambda_0\)。确实，大商的 \(p\) 进局部挠群是有理尖点线，在 \(\rho\) 下为非平凡特征；整模型的 Picard 群与全部当地群的商被二消去。第一形式邻域的对数为 \(p\Lambda_{\rm Lie}\)，而全整群对数在 \(\Lambda_{\rm Lie}\) 中的余指数为 \(p\)。更精确地，特纤维有正合列 \(0\to k\bar L\to\mathcal P_k\xrightarrow{\beta}\mathbf G_a(\Lambda_{\rm Lie}/p)\to0\)；在 \(k=\mathbf F_p\) 点取余核得到 \(H^1(k,k\bar L)\)。其 \(\rho\) 特征和尖点线相同，因为 \(\rho\) 在剩余域平凡。于是余核没有三循环不变部分；用 \(3^{-1}(1+\rho+\rho^2)\) 取不变量，得到所称整满格。相应地，该小商在第一形式邻域的局部条件就是在 \(A(\mathbf Q_p)\) 完备群内被 \(p\) 整除。[局部核、对数格与特殊纤维正合列](FERMAT_CRITICAL_FORMAL_DIVISION_AND_THE_UNRAMIFIED_LAST_STEP.md)

两参数可写成
\[
 u_1=(-c/a)(-b/a)^h,\qquad u_2=(-c/b)(-a/b)^h,
\]
其中 \(h\) 为尖点参数的整数指数。LTE 给 \(v_p(a+b)=pH-1\)。写 \(-b/a=1+\delta\)，则 \(v_p(\delta)=pH-1\)，故 \(v_p(u_i)=H,\ v_p(u_1+u_2)\ge(p+1)H-1>2H\)，而 \(u_1/p^H,u_2/p^H\) 的剩余相反。前稿在整格中得到轨道对数 \(\Phi(U)=v_1U+v_2U^2+\cdots\)，并证明 \(\log G,v_1,v_2\) 的剩余线性独立。令 \(b_0=u_1/p^H\bmod p\ne0\)。于是
\[
 \log V/p^H \equiv 2 b_0v_1,\qquad \log Z/p^{2H}\equiv 2 b_0^2v_2\pmod p.
\]
这里已包括 \(p=2953\) 的另一个非零子式。故 \(\log G,\log V/p^H,\log Z/p^{2H}\) 是当地整格的某一组基的前三项，得精确 Smith 指数。全局深度 \(m\le H-2\) 来自真实强侧的非线性素，在其良约化上，\(Z\) 的第二同源提升有非零二次值，且 \(v_p(q-1)\le H-1\)。若有 \(p^{H-1}\) 有理根，其提升也须有同样的根，与该素的 Frobenius 深度界冲突。在小商上取根会经 \(\pi^*\) 给出大商上的根，所以上界保留。小商没有有理 \(p\) 挠，\(P=Z/p^m\) 可取实际有理点，素于 \(p\) 的挠项可吸收。上面的整格计算给出其精确局部深度。[三列的有理子式及例外素的核查](FERMAT_CYCLIC_GROSS_TRACE_AND_THREE_INDEPENDENT_LOCAL_LOGARITHMS.md) · [强侧素和第二同源提升的二次值，第 3–4 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

在这三点所张成的有理空间内，\(G\) 的整直线是整体 \(p\) 饱和格的直和因子。若某个 \(p^j\) 倍在三点的 \(\mathbf Z_{(p)}\) 格中，则由当地整基读 \(G\) 坐标知其系数可被 \(p^j\) 整除。除去该有理倍数的 \(G\) 后，剩余点属于 \(\langle V,Z\rangle_{\mathbf Q}\) 的整体饱和。因此即使容许三个点混合开根，经典迹在这三维空间中也不贡献额外的严格方向。

**A 型的精确有理格。** 设 \(L\) 为 \(\langle V,Z\rangle_{\mathbf Q}\) 在有理无挠格内的饱和，再张量 \(\mathbf Z_p\)。有 A 型时，存在唯一 \(\beta\bmod p^{H-m}\)，使
\[
 L=\mathbf Z_p\frac{Z}{p^m}+
        \mathbf Z_p\frac{V+\beta Z}{p^H}.                             \tag{1a}
\]
事实上若 \(sV+tZ\in L\)，当地整基先给 \(v_p(s)\ge-H\)。若 \(v_p(t)=-M<-H\)，乘 \(p^M\) 后便有一个模 \(p\) 为非零 \(Z\) 倍数的原格组合全局可除 \(p^M\)，与强侧的同一个二阶读数冲突；在该处两轨道的提升约化都被 \(p\) 杀死，所以 \(p\) 倍系数不会改变读数。此有限群检验亦对 \(\mathbf Z_p\) 系数成立，按模 \(p^{M+1}\) 取整数近似即可。故 \(v_p(t)\ge-H\)。若一切 \(s\) 的赋值均大于 \(-H\)，则整个 \(L\) 的两维模 \(p\) 都在当地 \(p\) 倍中，因为 \(\log Z\) 的深度是 \(2H\)；这与 A 型该几何特征只许一个严格类矛盾。因此 \(s\) 的投影恰为 \(p^{-H}\mathbf Z_p\)。其核为 \(\mathbf Z_p Z/p^m\)。取投影生成元便得 (1a) 及所列唯一性。由 §1 的三条当地整基，整个三点全局饱和格在自身当地饱和中的 Smith 指数因而精确为 \(0,0,2H-m\)。特别对每个良约化素 \(q\ne p\)，同一剩余系数 \(\beta\bmod p^{H-m}\) 都须满足 \(V_q+\beta Z_q\in p^H A(\mathbf F_q)\)；若若干良素给出的这些实际线性同余无公共解，即排除 A 型。强侧同源检验给 \(H-m\ge2\)。[强侧二阶行与 A 型的一维严格上界](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

## 2. 挠域的中心标量与全部 Kummer 阶

令 \(N_n=KF_n\)。小商 \(A=\mathrm{Jac}(B)\) 本身有有理主极化，故其 Weil 配对已给 \(K\subseteq F_n\)；保留 \(N_n\) 的记号以标明标量所用的底域。在 \(G_K\) 上复乘作用为 \(\mathcal O_{E,\mathfrak l}\) 的标量；又 \(A[\mathfrak l]\) 的绝对 Galois 特征为 \(\omega^{-1}\)，故 \(\operatorname{Gal}(N_n/K)\) 是 \(1+\mathfrak l\) 的有限商内的 \(p\) 群。在所选 \(p\) 上方的绝对惯性中取 \(N_n/K\) 与 \(K/E\) 的三阶驯提升。具体地，\(K/\mathbf Q\) 在此全分歧，所选惯性群满射到 \(K/E\) 的三阶子群的原像后，其核为 \(p\) 群；Cauchy 定理给出映到三阶生成元的阶三元素 \(\tau\)。它固定 \(E\)，在秩一复乘模 \(A[p^n]\) 上遂为 \(\mathcal O_{E,\mathfrak l}/p^n\) 的单位。其剩余在 \(A[\mathfrak l]\) 上为 \(\omega^{-1}(\tau)\ne1\)。因为三可逆，\(X^3-1\) 的每个剩余根在该局部环唯一提升，此单位正等于 \(\mathbf Z_p^\times\) 中对应的三次 Teichmüller 根 \(a_0\) 的剩余。因此 \(\tau\) 在 \(\operatorname{Gal}(F_n/\mathbf Q)\) 的像是一个中心标量，且 \(a_0-1\) 可逆。此论证同时适用于每个非零的 \(\mathfrak l\)-幂挠群与其所有分次商。

对任意到 \(M=A[p^n]\) 的群余循环 \(f\)，比较 \(f(\tau\sigma)\) 和 \(f(\sigma\tau)\) 即有 \((a_0-1)f(\sigma)=(\sigma-1)f(\tau)\)。故 \(H^1(\operatorname{Gal}(F_n/\mathbf Q),M)=0\)。膨胀–限制正合列给
\[
    H^1(\mathbf Q,A[p^n])\hookrightarrow
       \operatorname{Hom}(G_{F_n},A[p^n]).
\]
有理本原点 \(P\) 的 \(p^n\)-Kummer 类 \(\delta_n(P)\) 有精确阶 \(p^n\)，由此限制后仍有精确阶 \(p^n\)。在 \(\ell\ne p\)，费马 Jacobian 和其有理同源因子均有好约化；\(p^n\) 次除法是阿贝尔概形上的有限平展覆叠，有理点的原像可在最大不分歧扩张中取得。因此 \(\delta_n(P)\) 在所有这些素的惯性上为零。在 \(p\) 处当 \(n\le2H-m\) 时，\(P\) 已在 \(\mathbf Q_p\) 有 \(p^n\) 次原像。其限制在 \(F_n\) 的所有野素分解群上恒为零。由全局类域论，限制同态从 (1) 左端分解，像的指数恰为 \(p^n\)。中心标量的论证保留了全部 \(n\) 层。

## 3. 一致化元迫使 Kummer 像为完整的复乘理想

在 \(K\) 上，Jacobi 标量的第三个对数系数是非零圆分单位字符 \(\gamma_3\) 乘以 \(b_3(s)=1+s^3+(-1-s)^3\)。在三个分支权为一次缩放的三次单位根的参数上，\(b_3(s)=3\)。因此可取 \(g\in G_K\) 使大商标量 \(\varphi(g)-1\) 在 \(K_\lambda\) 的赋值恰为三；小商上作用为同一标量的限制。该标量固定于 \(\operatorname{Gal}(K/E)\)，因为它与几何 \(\rho\) 交换，而 \(\rho\) 在圆分乘法环上诱导这个三阶群的生成元。故 \(\xi=\varphi(g)-1\in\mathcal O_{E,\mathfrak l}\) 的赋值恰为一。这里使用的是模 \(\lambda^4\) 的初项，因而对整个 Tate 格有效。第三单位的非零性由权 \(-2\) 的类群消失及圆分单位指数公式保证。[统一 Jacobi 系数及其 Kummer 根式](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md) · [Greenberg 原文，定理 4](https://www.numdam.org/item/CM_1980__42_3_345_0/) · [Kurihara，推论 3.8](https://www.numdam.org/item/CM_1992__81_2_223_0/)

限制同态的像 \(I_n\) 在全 Galois 群作用下稳定，因为原类在 \(\mathbf Q\) 上定义。特别在 \(\varphi(g)\) 及 \(\xi\) 下稳定。完全分歧的 \(l\) 次扩张 \(E_{\mathfrak l}/\mathbf Q_p\) 的任一一致化元生成整数环：\(1,\xi,\ldots,\xi^{l-1}\) 的赋值模 \(l\) 互异，既给域基，也说明整元素在此基的系数均整。因此 \(I_n\) 是 \(\mathcal O_{E,\mathfrak l}\)-子模，亦即 \(I_n=\mathfrak l^{k_n}A[p^n]\)。其有元素的阶为 \(p^n\)，故 \(0\le k_n<l\)。按一致化元幂基逐层计数，作为加法群有 (1) 的两种指数。

为确定 \(k_n\)，将 \(\delta_n(P)\) 经 \(p^{n-1}:A[p^n]\to A[p]\) 推至 \(\delta_1(P)\)。设 \(P\bmod p\) 在三循环不变严格类滤过的首非零权为 \(t\)；这是一个非零普通类字符。该滤过由逐步同源的全局提升给出，因此 \(\delta_1(P)\) 可取值在 \(A[p]\) 的第 \(k=(t-2)/3\) 个 \(\mathfrak l\) 层，且在下一分次的投影限制至 \(K\) 为非零普通类字符 \(\chi_t:G_K\to k(t)\)。这里各 \(\mathfrak l^a A[p]/\mathfrak l^{a+1}A[p]\) 的算术权为 \(2+3a\)：大商的 \(\lambda^b\) 层有权 \(b+1\)，\(\rho\)-不变部分选 \(b=1,4,\ldots,e-2\)。另一种核对是从末线 \(\omega^{-1}\) 每向下退一层减去三。[严格类首层注入和补齐余循环](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [循环几何特征对应的算术权](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

该首层字符在 \(G_{N_n}\) 仍非零。否则它经 \(\operatorname{Gal}(N_n/K)\) 分解；三阶元 \(\tau\) 在此群上共轭平凡，因为经其在 \(A[p^n]\) 上的作用可将此群忠实嵌入标量群，\(\tau\) 自身作用为中心标量。但在首字符的值域上 \(\omega^t(\tau)\ne1\)，因 \(t\equiv2\bmod3\)。由等变性得 \(\chi_t=0\)，矛盾。所以在较大的 \(G_{F_n}\) 上也读得这一首层。因此 \(k_n=k\) 精确成立。A 型在 \(t\equiv2\bmod3\) 的唯一普通类群权为 \(e-d\)，D 型的两个权为 \(e-d,1+d\)，于是得定理中的数值。[秩六谱及权重数](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

最后可缩小域。令 \(M=A[p^n]\)，\(M'=\mathfrak l^k M=A[\mathfrak l^{nl-k}]\)。因 \(k<l\)，乘 \(p^{n-1}\) 给出 \(G_{\mathbf Q}\)-同构 \(M/M'\simeq A[p]/\mathfrak l^kA[p]\)。故 \(\delta_n(P)\) 在 \(M/M'\) 上为零，可举为 \(H^1(\mathbf Q,M')\) 中的类。全局及野素当地的 \(M/M'\) 不变量均零，因为上述野惯性内的三阶元在其中为 \(a_0\)。所以该提升唯一，并在 \(\mathbf Q_p\) 为零。在其他有限素，惯性平凡作用于所有系数模，惯性限制的同态值经 \(M'\hookrightarrow M\) 可直接检验为零。限制到 \(F'=\mathbf Q(M')\) 后得到从其分裂类群出发的同态；再限制到 \(F_n\) 已给全 \(M'\)，故原同态也满。这给出较短同源层挠域的断言。

式 (1) 全部来自一个相对类群分量。令 \(T=\langle\tau|_{F_n}\rangle\) 为上述中心三阶群，\(L=F_n^T\)。在分裂类群的 \(p^n\) 商上，用
\[
  e_{a_0}=3^{-1}(1+a_0^{-1}\tau+a_0^{-2}\tau^2)
\]
取特征 \(a_0\)。限制同态在 \(T\) 下等变，靶上 \(\tau\) 为乘 \(a_0\)，故该幂等元的像已满射到 (1) 全部右端。它位于 \(F_n/L\) 的相对分裂类群内，因为范数对共轭不变而 \(a_0-1\) 是单位。故检验时，只要该相对特征分量的指数或任一不变因子低于 (1)，便排除反例。较短的挠域同样适用。

## 4. 全部素指数上的普通商

取任一普通非超椭圆商 \(J=J_s\)，\(e=p-1,\ p\ge37\)，不要求 \(p\equiv1\bmod3\)。由五维严格类的构造，有全局 \(p\) 本原的有理点 \(Y\)，在 \(\mathbf Q_p\) 可除 \(p^{H+2}\)；可取此前三条深代表中的一条。令 \(F=\mathbf Q(J[p^n])\)，其中 \(3\le n\le H+2\)。则分裂类群 \(\mathrm{Cl}(\mathcal O_F[1/p])/p^n\) 的一个商含有加法子群
\[
       (\mathbf Z/p^{\,n-2})^{\,e-7}\ \oplus\
       (\mathbf Z/p^{\,n-3})^{\,7}.                                    \tag{2}
\]
对全部 \(p\ge37\) 均可固定 \(n=5\)。这时要求 \(e-7=p-8\) 个至少 \(p^3\) 的不变因子和另外七个至少 \(p^2\) 的不变因子。[普通商三条深而本原的有理代表](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

证明中对高层的唯一损失可直接在 Tate 模上检验。给定 \(g\in G_K\)，记其标量为 \(\varphi(g)\in\mathbf Z_p[\zeta_p]^\times\)。复共轭 \(c_0\) 在圆分端同态上为通常的共轭，故 \(\varphi(c_0 g c_0^{-1})=\overline{\varphi(g)}\)。主极化的 Weil 配对及 Rosati 对合给出 \(\varphi(g)\overline{\varphi(g)}=\chi_p(g)\)，其中 \(\chi_p\) 是 \(p\) 进圆分特征。在 \(G_K\) 中可取 \(\chi_p(g)=1+p\)，因为 \(K=\mathbf Q(\mu_p)\)。故 \(F\) 的 Galois 群确有中心标量 \(1+p\)；上一节的中心元余循环恒等式使 \(H^1(\operatorname{Gal}(F/\mathbf Q),J[p^n])\) 被 \(p\) 消去。因此 \(\delta_n(Y)\) 在 \(G_F\) 上的像含有至少 \(p^{n-1}\) 阶的元素。好约化及野素处分裂同第 2 节，故该像仍是所称分裂类群的商。[复乘标量、复共轭与 Weil 配对](FERMAT_SIX_POINT_SATURATION_WITHOUT_GLOBAL_ISOGENY_SURJECTIVITY.md)

取两个 \(G_K\) 元素，一个使第三系数非零，另一使第三系数为零、第五系数非零。这可行，因为 \(\gamma_3,\gamma_5\) 为两个不同驯权的非零字符，故线性独立。普通商的 \(b_3,b_5\) 均非零，前者正比于 \(s(1+s)\)，后者正比于 \(s(1+s)(1+s+s^2)\)。于是相应的 \(\varphi(g)-1\) 有精确 \(\lambda\) 赋值三和五。限制同态的像在两标量下稳定。它们生成的闭 \(\mathbf Z_p\) 代数包含 \(\lambda^8\mathcal O_{K,\lambda}\)：每个整数 \(j\ge8\) 都是 \(3a+5b\)，相应乘积给一个精确 \(j\) 阶元素。剩余域为 \(\mathbf F_p\)，从任一 \(\lambda^8\) 倍数逐步减去首系数后取极限，即得所称包含。[第三及第五圆分单位的非零性](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [各商对数的统一系数](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)

视 \(J[p^n]\) 为 \(\mathcal O_{K,\lambda}/\lambda^{ne}\) 的秩一模。像中给定至少 \(p^{n-1}\) 阶的元素，其 \(\lambda\) 赋值至多 \(2e-1\)。乘以上面的整环理想便覆盖 \(\lambda^{2e+7}J[p^n]\)，其加法不变因子正是 (2)。由于有限阿贝尔 \(p\) 群的子群各阶不变因子逐项受母群支配，(2) 也给原分裂类群的所称不变因子下界。

## 5. 秩六时有同时保留全部阶数的深点

在任一普通非超椭圆商 \(J\)，设有前述秩六四谱之一。令 \(b\) 为普通类群里不同的非零奇权数，即在 C 型取一，在 A、B、D 型取二。至少可同时选 \(r\ge3-b\) 条有理本原深点，首非零普通类权记作 \(t_1,\ldots,t_r\)。对每个 \(1\le n\le H+2\)，这些点在 \(F_n'=\mathbf Q(J[p^n])\) 上受限的 Kummer 同态都具精确阶 \(p^n\)。同一个分裂类群的联合像含
\[
          \bigoplus_{i=1}^r\lambda^{t_i+7}J[p^n].                     \tag{3}
\]
在 \(3\le n\le H+2\)，特别得到 \(r\) 份 (2) 中将两种指数各提高一阶后的群作为其子群。故 \(n=5\) 时，A、B、D 型至少要求 \(p-8\) 个 \(p^4\) 因子和另外七个 \(p^3\) 因子（均为不变因子的下界），C 型可同时取两份。未通过这一固定挠域检验的谱即被排除。

置 \(N_\infty=K(J[p^\infty]),\ \Gamma=\operatorname{Gal}(N_\infty/K)\)。\(J[\lambda^3]\) 已在 \(K\) 上定义，所以 \(\Gamma\) 通过 CM 标量嵌入 \(1+\lambda^3\mathcal O_{K,\lambda}\)。\(p\) 进对数将其识别为 \(\mathcal O_{K,\lambda}\) 内的闭 \(\mathbf Z_p\) 子模，驯群 \(\Delta\) 按圆分系数共轭作用。每个驯权在 \(\mathcal O_{K,\lambda}\otimes\mathbf Q_p\) 至多一维；因 \(|\Delta|\) 是 \(p\) 进单位，这对 \(\Gamma/p\Gamma\) 同样逐权成立。又由 \(\varphi(g)\overline{\varphi(g)}=\chi_p(g)\)，\(\log\varphi(g)\) 的偶部完全在 \(\mathbf Q_p\) 中，故所有非零、非平凡的偶指标在 \(\Gamma/p\Gamma\) 根本不出现。这里对数作用在深度三上单射，故没有损失有限挠方向。[Greenberg，第一个挠点定理及其标量表示](https://www.numdam.org/item/CM_1980__42_3_345_0/)

取三条已有深点在 \(J(\mathbf Q)/p\) 的张成空间 \(\mathcal U\)，其维数为三。给它限制普通类首字符的同源滤过。各权 \(t\) 的分次注入相应普通类字符空间，记其像为 \(D_t\)，则 \(\sum\dim D_t=3\)。底域野素主，这些字符在野素全分裂，且其权均非平凡。取到 \(G_{N_\infty}\) 的限制。\(D_t\) 的核由能够经 \(\Gamma\) 分解的字符组成，故非平凡偶权核为零，每个奇权的核至多一维。至多有上述 \(b\) 个奇权实际出现。因此各 \(D_t\) 限制后的总维数 \(r\ge3-b\)。不同权的限制仍独立，因为 \(\Delta\) 的共轭在 \(G_{N_\infty}^{\rm ab}\) 上可用来自 \(G_{\mathbf Q}\) 的实际提升检验各特征，选一固定 \(k\) 值基后不同共轭特征不能抵消。选这些限制的基，分别举回滤过和原三个深点的整数组合，所得本原点依然可在野素除 \(p^{H+2}\)。[同源滤过、逐权普通类群与首字符](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)

对所选点，以其首权 \(t_i\) 计，\(\delta_1(Y_i)\) 可取值在 \(\lambda^{t_i-1}J[p]\)，在下一分次读出该首字符。限制到 \(G_{N_\infty}\)，所有余边界恒零。于是可选 \(g_1,\ldots,g_r\in G_{N_\infty}\)，使首字符的标量值为单位矩阵；这是所选 \(k\) 值同态线性独立的等价表述。对任意 \(n\)，同时限制 \(\delta_n(Y_i)\) 并在 \(g_j\) 求值，得到一个在 \(J[p^n]^r\) 中的列组。乘 \(p^{n-1}\) 后逐行恢复 \(\delta_1(Y_i)(g_j)\)。因此在圆分整 Tate 基中，这个列矩阵为 \(\operatorname{diag}(\lambda^{t_i-1})\,U\)，其中 \(U\bmod\lambda\) 可用各行单位归一成单位矩阵，故可将 \(U\) 提升为整可逆矩阵。特别每行首值都保证该点的限制类有阶 \(p^n\)，并对同一个点同时适用于所有上述 \(n\)。各 \(g_j\) 均在 \(G_{F_n'}\)，所以这些列已在所称联合类群商中。其像受同一套对角标量作用稳定；第 4 节的两个标量提供 \(\lambda^8\mathcal O_{K,\lambda}\)。以这些标量取各列的线性组合，即包含 (3)。若只用各 \(t_i-1\le e-1\)，则每项包含 \(\lambda^{e+7}J[p^n]\)，其不变因子即为本节所述。其余深点的同时估计可以另使用三条深点的联合驯权格。

## 6. 秩六时按全部三条首权同时估计

在秩六 A–D 型中，给三维深空间取完整滤过基，首权为 \(t_1,t_2,t_3\)，在相同权上选取线性独立的普通类首字符。对 \(1\le n\le H+2\)，三点在 \(F=\mathbf Q(J[p^n])\) 上的联合 Kummer 像包含
\[
                   \bigoplus_{i=1}^3\lambda^{t_i+10}J[p^n].            \tag{4}
\]
与 (3) 相比，(4) 同时保留全部三点，(3) 对其首字符穿过整个挠域后仍独立的子族少损失三层。也可通过基点的驯迹积分饱和先得到不依赖首权的三份估计。

为证，取前节所用滤过基的有理深点 \(Y_i\)。其第 \(t_i-1\) 层有理同源提升到 \(K\) 上给 \(Q_i\in J(K)\)，可将识别中的圆分单位吸收而写成 \(Y_i=\lambda^{t_i-1}Q_i\)。下一层的连接类即 \(\delta_\lambda(Q_i)\)，到 \(G_K\) 为普通类首字符 \(\chi_i\)，允许按选择的核生成元乘以非零标量。因此三个 \(\chi_i\) 在 \(G_K\) 上独立，且均处处非分歧。

三个 \(Q_i\) 在 \(J(K)\) 的 \(p\) 进无挠圆分格中模 \(\lambda\) 独立。这一步需要考虑挠点。由 \(G_K\) 的标量都为 \(1\bmod\lambda^3\)，并有一元达到精确深度三，\(J(K)[p^\infty]=J[\lambda^3]\)。其除以 \(\lambda\) 的 Kummer 像为一条线，产生 \(K(J[\lambda^4])=K(\eta_3^{1/p})\)。该扩张在秩六四谱中均在野素分歧：四谱中在奇权 \(3\) 自带正实反射维数的情形均由 \(r_{-2}=0\) 排除，而 A 型若额外未分歧权 \(-d=3\)，则 \(r_d>0\) 与 \(B_4=-1/30\) 冲突。于是 \(r_3=0\)，这条非零单位扩张不可能处处非分歧。若 \(Q_i\) 在无挠格模 \(\lambda\) 有关系，实际 \(\lambda\)-Kummer 映射会将其变成 \(\sum\bar a_i\chi_i\) 落在上述挠线。左边不分歧，挠线上非零元素在野素分歧，故只可能是零；独立性给 \(\bar a_i=0\)。因此三个向量是某一组整圆分基的前三项。[第三单位的野分歧与底域第三权](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md) · [首层同源识别](FERMAT_STRICT_CLASS_GROUP_OBSTRUCTIONS_TO_HIGHER_CUSPIDAL_ISOGENIES.md)

设 \(N=KF,\ \Gamma_n=\operatorname{Gal}(N/K)\)，记 \(S_Q\) 为三条 \(\delta_n(Q_i)\) 在 \(G_N\) 上的联合像。此处只对 \(Q_i\) 用代数运算，不要求其在野素已有 \(p^n\) 原像。取 \(\mathcal O=\mathcal O_{K,\lambda}\) 基，令 \(L_Q\) 为 \(S_Q\) 在 \((\mathcal O/p^n)^3\) 内的 \(\mathcal O\)-张成。若行 \(a=(a_1,a_2,a_3)\) 与 \(L_Q\) 的标准整环点积恒零，则 \(\delta_n(\sum a_iQ_i)\) 限制到 \(G_N\) 为零。系数可按模 \(p^n\) 在圆分整数中取代表。\(\Gamma_n\) 为阿贝尔标量群，其中有 \(g\) 的标量减一等于 \(\lambda^3\) 乘单位。中心元余循环恒等式使膨胀核被 \(\lambda^3\) 消去，故在 \(J(K)\) 的无挠完备格中，\(\lambda^3\sum a_iQ_i\in p^n J(K)_{\rm free}^{\wedge p}\)。由上段三基的整饱和性，各 \(a_i\) 都被 \(\lambda^{ne-3}\) 整除。在有限主理想环 \(\mathcal O/\lambda^{ne}\) 上对 \(L_Q\) 取 Smith 形，行湮灭条件即给 \(L_Q\supseteq\lambda^3(\mathcal O/p^n)^3\)。

三点均在 \(K\) 定义，故 \(S_Q\) 受 \(G_K\) 的对角标量稳定。第 4 节的导子包含关系给 \(S_Q\supseteq \lambda^8 L_Q\supseteq\lambda^{11}(\mathcal O/p^n)^3\)。逐行乘 \(\lambda^{t_i-1}\) 回到原有理点 \(Y_i\)。在 \(G_N\) 上已得到 (4)，故在 \(G_F\) 上也得到。此时用 \(Y_i\) 的实际有理局部除法及好约化，联合像来自野素分裂类群，证明完成。

**固定第四层挠域上的加强。** 对 \(1\le n\le H+1\)，在同一个普通商 \(F=\mathbf Q(J[p^n])\) 上，野素分裂类群有一个商包含三份
\[
 \lambda^{11}J[p^n]\simeq
   (\mathbf Z/p^n)^{\,e-11}\oplus(\mathbf Z/p^{n-1})^{\,11}.           \tag{5}
\]
这里 \(Q_i\) 本身能经一次全局挠点校准而具有所需的当地除法。确实第三单位扩张在 \(K_\lambda\) 分歧，故有当地惯性元素的标量减一精确为 \(\lambda^3\) 倍单位。因此 \(J(K_\lambda)[p^\infty]=J[\lambda^3]=J(K)[p^\infty]\)。写 \(Y_i=p^{H+2}R_i\)，其中 \(R_i\in J(\mathbf Q_p)\)，在 \(K_\lambda\) 上置 \(Q'_i=(p^{H+2}/\lambda^{t_i-1})R_i\)。圆分系数是整数环中 \(p^{H+1}\) 的倍数，故 \(Q'_i\in p^{H+1}J(K_\lambda)\)。它与 \(Q_i\) 相差一个被 \(\lambda^{t_i-1}\) 消去的当地挠点，而该挠点已在 \(K\) 上有理。从全局 \(Q_i\) 减去它，保留 \(\lambda^{t_i-1}Q_i=Y_i\) 及无挠格的模 \(\lambda\) 独立性。于是 \(Q_i\) 的 \(p^n\) 次除法在 \(K\) 唯一的 \(p\) 位已经分裂。由 Jacobian 的有理主极化，Weil 配对使 \(\mu_{p^n}\subset F\)，因而 \(KF=F\)。用校准后的三点重新取第 6 节的 \(S_Q\)，即可在 \(F\) 的实际分裂类群商中得到 (5)。例如 \(n=1\) 时单一挠域 \(F=\mathbf Q(J[p])\) 的分裂类秩至少为 \(3(p-12)\)，\(n=4\) 时至少有 \(3(p-12)\) 个 \(p^4\) 因子和另外 33 个 \(p^3\) 因子。两层的适用性均由 \(H\ge3\) 保证。

这些条件只涉及依赖指数与曲线的指定有限域。由此尚无对全部候选谱通用的类群上界，三条循环迹本身的整体饱和也不能添出第七个严格类。
