# 第七层的局部除法与普通类秩二的整圈插值

这一必要条件已与已发表的圆分单位杯积生成定理对接，得到普通类秩二的矛盾。下文给具体几何输入与独立的二阶 Bernoulli 条件。[秩二反证及外部模符号定理](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

**定理一【本稿推导】。** 设 \(p\ge37\) 为素数，假设存在第二情形本原整数解 \(a^p+b^p+c^p=0,\ p\mid c\)。设 \(K=\mathbf Q(\zeta_p)\)，\(A=\mathrm{Cl}(K)/p\)，\(e=p-1\)，\(H=v_p(c)\)。若 \(B_{p-3},B_{p-5},B_{p-7}\) 中至少一个分子不被 \(p\) 整除，则对每个 \(s\ne0,-1\)、\(s^2+s+1\ne0\) 的参数，商 \(J_s=\mathrm{Jac}(y^p=t(1-t)^s)\) 有两条模 \(p\) 独立的有理本原类，各有在 \(\mathbf Q_p\) 可除 \(p^2\) 的有理代表。在 \(\dim A=2\) 时，三指标的条件自动满足。这里和下文使用的整数解满足 \(H\ge3\)，由此前的第二情形最低深度引理得到。[最低深度及所用经典同余](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [两行约化与有理饱和](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

**定理二【本稿推导，结合前稿的插值】。** 若 \(\dim A=2\)，任何第二情形反例均迫使非平凡偶权实圆分单位与整个 \(H^1_S(K,\mu_p)\) 的杯积为零，其中 \(S\) 由 \(p\) 上素和无穷素组成。另令 \(d\) 为非零奇类群权，\(r\equiv1-d\bmod e,\ 2\le r\le p-3\)，并令
\[
 k_r=r+e\big((r-(p+1)/2)\bmod p\big).
\]
当 \(p\equiv2\bmod3\) 时，每一这样的 \(d\) 都须满足 \(p^2\mid\operatorname{num}B_{k_r}\)。当 \(p\equiv1\bmod3\) 时，反例迫使 \(A\) 有且仅有两个不同的非零权，两者都是三的奇倍数，每权一维，其中至少一个满足同一二阶整除条件。两条结论均涵盖原坐标素在任意一侧全部较深的情形。第一情形在此类秩已由 Eichler 判据排除。[第一情形的秩界](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

## 1. 在实有的余因子素上测量圆分深度

置 \(\mathcal O=\mathbf Z_p[\zeta_p]\)，取纯权一致化元 \(\pi\)，满足 \(\sigma_a\pi=\omega(a)\pi\)。以 \(L\) 表示有理尖点生成元，\(T=\langle L\rangle\) 是 \(J_s(\mathbf Q)\) 与 \(J_s(\mathbf Q_p)\) 共同的 \(p\) 主挠子群，\(T\cap pJ_s(\mathbf Q_p)=0\)。以下用各点群的 \(p\) 进完成作除法。普通参数的两列 \(D_1,D_2\) 在当地可除 \(p^H\)；它们在分别整除 \(a,b\) 的素上的尖点读数构成可逆的二阶矩阵。固定一侧，在其不同素上的读数相同。[有理点、当地挠及两行的计算](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

对 \(i=a,b\)，令 \(j\) 为另一单位坐标，\(i=-M_i C_i,\ j+c=M_i^p\)，\(C_i>0\)。若 \(q\mid C_i\)，标记 \(K\) 中唯一满足 \(\zeta_p\equiv-j/c\pmod{\mathfrak q}\) 的素 \(\mathfrak q\)，其剩余域为 \(\mathbf F_q\)。记 \(\rho_s\) 为秩一圆分 Tate 模的标量作用。对奇数 \(3\le k<e\) 置 \(b_k(s)=1+s^k-(1+s)^k\)。只要 \(b_k(s)B_{p-k}\not\equiv0\bmod p\)，这侧至少有一颗标记素满足
\[
       v_\pi(\rho_s(\mathfrak q)-1)
           +e\,v_p(v_q(C_i))\le (H-1)e+k.                    \tag{1}
\]
这来自 \((j+c\zeta_p)=\prod_{q\mid C_i}\mathfrak q^{p v_q(C_i)}\) 的主理想公式。投影第 \(k\) 权，右侧所对应的 \(\log(j+c\zeta_p)\) 的赋值恰为 \(He+k\)。两侧分别应用该式即可，所选的素允许依赖 \(k,s,i\)。[标记素不等式的推导，式 (1)–(4)](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md)

反设一个系数模 \(p\) 非全零的组合 \(D=xD_1+yD_2\) 的全局自由商像可除 \(p^{H-1}\)。当地挠线与 \(p\) 倍群无交，故 \(D=p^{H-1}Y\) 在带挠群中也成立；再以同一条有理挠线校正 \(Y\)，可令 \(Y\in pJ_s(\mathbf Q_p)^\wedge_p\)。可逆读数给一侧，\(D\) 在此侧每一颗标记素的约化均是非零尖点。记 \(N=(H-1)e\)。在当地剩余群中这已迫使
\[
                       v_\pi(\rho_s(\mathfrak q)-1)\ge N+1.     \tag{2}
\]
确实，秩一 Tate 模的非零 \(\pi\) 核点的任一 \(\pi^N\) 原像都生成 \(\pi^{N+1}\) 核。可以在剩余群的 \(p\) 主部计算，且 \(p^{H-1}\) 与 \(\pi^N\) 相差当地环单位。以下须使这个**已选非零读数**在 (1) 的素上再可除 \(k\) 层。

## 2. 减去尖点后全局除到第四层

令 \(V_d\) 为 \(G_{K,S}\) 到 \(\mathbf F_p\) 的加法特征中满足 \(f(\delta g\delta^{-1})=\omega(\delta)^df(g)\) 的空间，视为上同调的逆共轭权 \(-d\)。换成 \(\mu_p\) 系数后，对应 Kummer 权 \(1-d\)。若 \(X\) 算术权为零且在 \(K\) 可除 \(\pi^{d-1}\)，按 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\) 投影得权 \(1-d\) 的原像。其首层障碍在 \(V_d\)。低于第 \(d\) 层的挠点权 \(0,-1,\ldots,2-d\) 均与原像权不同，故该纯权原像唯一。所有这些全局障碍均在 \(p\) 外不分歧，来自各商的好约化及 \(p\) 外的有限 étale 除法。

对 \(Y\) 的第一步，当地可除 \(p\)，其障碍在严格局部零空间 \((A^{(1)})^\vee=0\)。对 \(d=2,4,6\)，有 \(V_d=0\)：相应的 \(S\)-单位奇权 \(-1,-3,-5\) 都为零，唯一 \(p\) 上素的赋值项属平凡权，而 Herbrand 判据用 \(B_2,B_4,B_6\) 消掉这三个奇权的类群。故先有 \(Y=\pi^2Y_2\)。对 \(d=3\)，Kurihara 推论 3.8 给 \(A^{(-2)}=0\)，\(S\)-Kummer 正合列只余一维实单位权，故 \(\dim V_3=1\)。同文命题 4.1 与 Greenberg 给 \(J_s(K)[p^\infty]=J_s[\pi^3]\)。于是 \(L\) 有纯权的 \(\pi^2\) 原像 \(P_3\)，其 \(\pi\)-除法障碍非零，否则 \(K\) 将有阶理想恰为 \((\pi^4)\) 的点。该障碍遂张成 \(V_3\)，可取 \(l\in\mathbf F_p\) 使 \(Y_2-lP_3\) 的障碍为零。再用 \(V_4=0\)，得到
\[
                    Y-lL=\pi^4 R,\qquad R\text{ 的算术权为 }-4.       \tag{3}
\]
\(p^{H-1}(Y-lL)=D\)。减去 \(lL\) 后只用 (3) 的全局除法。[Kurihara，推论 3.8、命题 4.1](https://www.numdam.org/item/CM_1992__81_2_223_0/) · [各商的挠点与有理除法](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

## 3. 在同一标记素完成第五至第七层

对普通参数，
\[
 b_3=-3s(s+1),\quad b_5=-5s(s+1)(s^2+s+1),\quad
 b_7=-7s(s+1)(s^2+s+1)^2
\]
均非零。若 \(p\nmid\operatorname{num} B_{p-3}\)，(3) 已足以在 \(k=3\) 的标记素导出矛盾。考虑其余两种指标。

用纯权 \(\pi\) 展开 \(\log\rho_s\bmod\pi^e\)，记第 \(i\) 项系数为 \(\chi_{i,s}\in V_i\)。对 \(i=5\)，无条件有 \(V_5=\mathbf F_p\chi_{5,s}\)。确实，\(K_8(\mathbf Z)=0\) 的圆分类群推论给 \(A^{(-4)}=0\)，故 Kummer 空间的 \(-4\) 权由一条实单位线生成。Greither 的逐权单位指数公式使圆分单位在此线模 \(p\) 非零。Greenberg 定理 4 对全商 \(p\) 挠点合成域的描述，以及任意两商的 Jacobi 和主理想比较，给 \(\chi_{5,s}=b_5(s)\gamma_5\)，其中 \(\gamma_5\) 经 Kummer 扭后正张成该圆分单位线。此处需要的是全局生成性，即使 \(p\mid B_{p-5}\) 也成立。[类群权 \(-4\)，推论 7.1](https://arxiv.org/pdf/1910.11598) · [Greither，推论 4.15](https://aif.centre-mersenne.org/item/AIF_1992__42_3_449_0/) · [全商域与各参数系数的识别，第 2 节](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)

若 \(p\nmid\operatorname{num} B_{p-7}\)，亦有 \(V_7=\mathbf F_p\chi_{7,s}\)。Herbrand 给 \(A^{(7)}=0\)，故 \(V_7\) 到唯一野素的限制单射。当地 Kummer 权 \(-6\) 非 \(0,1\)，维数为一。取 \(z=1+(\zeta_p-1)^7\)，Greenberg 主理想公式给 \(\rho_s((z))\equiv 1+t_7(\zeta_p-1)^7\bmod(\zeta_p-1)^8\)，其中 \(t_7\equiv-b_7(s)B_{p-7}/(p-7)\not\equiv0\bmod p\)。改用 \(\pi\) 只乘非零首项常数，故 \(\chi_{7,s}\ne0\)。[主理想公式与 \(t_k\) 的计算](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md) · [Greenberg 原文](https://www.numdam.org/item/CM_1980__42_3_345_0/)

对 (3) 的同一个 \(R\) 考虑 \(\partial_{\pi^3}R\)。因 \(J_s[\pi^3]\) 在 \(K\) 上平凡，它的三个坐标各自是加法特征。在 \(P_3,\pi P_3,\pi^2P_3=L\) 基底中，取值权分别为 \(-2,-1,0\)，\(\pi^3\) 原像的算术权为 \(-7\)，故三坐标分别在 \(V_5,V_6,V_7\)。严格说这是 Kummer 类的等变性；在平凡系数上余边界为零，故它也是对实际特征的等式。乘 \(\pi^2\) 取首坐标便是 \(\partial_\pi R\)。

若 \(B_{p-5}\) 正则于 \(p\)，选 \(k=5\) 的标记素。由 (2)，\(\rho_s(\mathfrak q)\equiv1\bmod\pi^e\)，这里 \(N+1>e\)。故 \(\chi_{5,s}(\mathrm{Frob}_{\mathfrak q})=0\)，\(\partial_\pi R\) 在该素也为零。因其不分歧，Frobenius 零值保证整个分解群上为零，故 \(Y-lL\) 在此处可除 \(\pi^5\)。若 \(B_{p-7}\) 正则于 \(p\)，同样选 \(k=7\) 的标记素。此时 \(\chi_{5,s},\chi_{7,s}\) 都在该 Frobenius 取零且 \(V_6=0\)。三个坐标同时为零，故 \(R\) 在这一处可除 \(\pi^3\)，\(Y-lL\) 可除 \(\pi^7\)。由好约化，所得局部等式可降到 \(\mathbf F_q\)。在每一分支，\(D\) 的非零尖点读数要求 \(v_\pi(\rho_s(\mathfrak q)-1)\ge N+k+1\)，与同一素的 (1) 矛盾。

因此原平面在有理自由饱和格中的两个 Smith 指数均至多 \(H-2\)：若最大者较大，取对应的原平面本原基向量即得上述 \(D\)。饱和基向量的当地自由像从而均在 \(p^{H-(H-2)}=p^2\) 倍格。用有理尖点校正当地挠分量，就得模 \(p\) 独立的两个类及所需代表。以上 \(p\) 进格论证也给实际有理代表，因为有限生成 Mordell–Weil 群在其完成的有限商中满射，所用局部 \(p^2\) 可除条件是开闭的。最后，若三个指标都不规则，Herbrand–Ribet 给互异的 \(A^{(3)},A^{(5)},A^{(7)}\) 各至少一维；在秩二时不可能。定理一得证。[Ribet 原文](https://math.berkeley.edu/~ribet/Articles/invent_34.pdf)

## 4. 秩二时的全商推论

各普通商局部化核的逐权分次均嵌入对应的 \(A^\vee\) 分量。在秩二时定理一的二维平面占满整个核，故**每一模 \(p\) 核类**都有当地 \(p^2\) 可除代表。对所有普通商都可用同样的长度 \(e\) 作插值。整圈前的定理遂使每个非平凡偶权的实圆分单位与 \(H^1_S(K,\mu_p)\) 配对为零。在 \(p\equiv2\bmod3\) 时全部合法商都是普通商；跨越一整圈的插值遂给每个首字符的半圆分扭 \(\mathbf Z/p^2\) 提升。在 \(p\equiv1\bmod3\) 时，两个特殊参数遗漏，已有整圈混合插值只须补其中一个参数的一条实际深类。特殊商中两侧读数相等且非零的深点可用**至少一侧**必有的浅素控制整体深度，故对任意 \(H\) 已提供这个输入。于是至少一个非零纯权首字符具有相同提升。对奇权，有限层 Stickelberger 消去子在该提升上的求值给 \(p^2\mid\operatorname{num} B_{k_r}\)。[杯积插值，式 (3)–(6)](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md) · [特殊商的深点与至少一侧的界](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md) · [整圈与混合插值、二阶指标，式 (11)–(16)](FERMAT_NINTH_WEIGHT_MASSEY_AND_THE_INTEGRAL_BOCKSTEIN.md)

在 \(p\equiv1\bmod3\) 时取 \([K:F]=3\)。标记素第九层的定理给 \(\dim\mathrm{Cl}(F)/p\ge2\)，而延拓将这个空间认作 \(A^{\mathrm{Gal}(K/F)}\)。故秩二反例的每个非零权 \(d\) 都是三的倍数。平凡权由范数降到 \(\mathbf Q\) 消失，权一亦消失。对非平凡偶权 \(j\)，反射定理为 \(0\le\dim A^{(1-j)}-\dim A^{(j)}\le1\)。若 \(A^{(j)}\ne0\)，则 \(3\mid j\)，而所要求的非零反射奇权 \(1-j\equiv1\bmod3\)，矛盾。因此所有偶分量为零。反射不等式的另一端给每个奇分量至多一维。由总秩二，恰有两条互异奇权，都为三的倍数。特殊商给出的首字符因此必有实际对应的偶数不规则指标 \(r\)。这证明定理二，无需假设 Vandiver 猜想。[特殊商的两项指标及子域秩界，第 5 节](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md) · [反射不等式的使用及权一消失](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

二阶整除失败本身给一个独立的反证。对所有秩二素数，下一篇以 Wake–Wang-Erickson 的整系数同构及 Fukaya–Kato 的有限层相容性，证明非零奇分量可由第一层圆分单位杯积生成。此结论与定理二的消失冲突。对于更高秩，同一生成定理有逐权形式，整族几何输入尚未迫使相应分量全部消失。[底层杯积生成及秩二矛盾](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) · [原始圆分单位杯积问题](https://arxiv.org/abs/math/0202161)
