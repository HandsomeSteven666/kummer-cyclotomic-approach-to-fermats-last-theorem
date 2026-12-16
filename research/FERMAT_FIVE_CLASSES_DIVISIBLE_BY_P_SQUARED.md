# 五个核类在野素同时可除 \(p^2\) 的判据

本稿直接用有理同源处理 \(D_p(s)\ne0\) 或 \(B_{p-3}\) 分子为 \(p\) 单位的情形。另一个弥补有限素挠点误差的证明将整族结论推广到 \(p\nmid\operatorname{num}B_{p-5}\) 的情形。[第五权的局部除法及同一标记素上的矛盾，第 6 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

**定理【本稿推导】。** 设 \(p\ge37\)，假定存在第二情形的本原反例，\(H=v_p(c)\ge3\)。取 \(s\in\mathbf F_p\setminus\{0,-1\}\)，使 \(1,s,-1-s\) 两两不同且 \(1+s+s^2\ne0\)。置 \(J=\operatorname{Jac}(y^p=t(1-t)^s)\)。若
\[
 p\nmid\operatorname{num}B_{p-3}
 \quad\text{或}\quad D_p(s)=\frac{(1+s)^p-s^p-1}{p}\ne0\bmod p,
 \tag{1}
\]
则 \(J(\mathbf Q)/p\) 有五个线性独立的类，各有有理代表属于 \(p^2J(\mathbf Q_p)\)。其中三条可同时取属于 \(p^{H+2}J(\mathbf Q_p)\) 的有理代表。式中 \(D_p\) 是整系数多项式模 \(p\) 的值。

令 \(e=p-1,\ K=\mathbf Q(\zeta_p),\ \lambda=\zeta_p-1\)。沿用二阶迹稿的有理同源 \(A_j\to J\)，在 \(K\) 上识别为乘 \(\lambda^j\)。相邻同源 \(A_j\to A_{j-1}\) 的核为 \(\mathbf F_p(j)\)，由对偶尖点线的逐层特征和 Cartier 对偶得出。取 \(k=1\) 若 \(D_p(s)\ne0\)；在第一项成立时也可取 \(k=3\)。标记素定理给每一侧一颗完全分裂的实际素 \(q\)，使其 Frobenius 标量满足
\[
                   v_\lambda(\rho_s(q)-1)\le (H-1)e+k.             \tag{2}
\]
当 \(k=3\)，参数因子为 \(-3s(1+s)\ne0\)。[两侧标记素及单位系数，第 1–2 节](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md)

**有理提升。** 若 \(Y\in J(\mathbf Q)\cap pJ(\mathbf Q_p)\)，则 \(Y\) 可升入 \(A_{k+1}(\mathbf Q)\)。前两级在全部有理点上双射。当 \(k=3\)，还要提升到 \(A_3,A_4\)。对 \(j\le4\)，\(A_j\to J\) 的核被 \(p\) 消去，故 \([p]\) 可在 \(\mathbf Q\) 上经 \(A_j\to J\) 分解。这给出 \(Y\) 在每一级的当地提升；相邻核在 \(\mathbf Q_p\) 的有理点为零，因为 \(1\le j\le4<e\)。所以已取得的有理下一级提升与当地提升相容。每一级的有理障碍在 \(p\) 外不分歧，在 \(p\) 处为零。限制到 \(K\) 后由类域论嵌入 \(\operatorname{Hom}(\mathrm{Cl}(K)/p,\mathbf F_p(j))^\Delta\)。当 \(j=3\)，Herbrand 的必要条件及 (1) 第一项使三权类群为零；当 \(j=4\)，反射给 \(r_4\le r_{-3}\)，而 \(\operatorname{num} B_4=-1\) 给 \(r_{-3}=0\)。相应障碍均消失。[第二级有理双射](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [高阶同源的严格局部障碍](FERMAT_STRICT_CLASS_GROUP_OBSTRUCTIONS_TO_HIGHER_CUSPIDAL_ISOGENIES.md)

**饱和分母。** 在六排列构成的系数空间中取野素首行的核的一组基，得到五个有理点 \(D_i\)，均在 \(p^H J(\mathbf Q_p)\)。设一个系数模 \(p\) 非零的组合 \(D\) 在有理自由商可除 \(p^{H-1}\)。有理与当地的 \(p\) 主挠群恰为同一条阶 \(p\) 的尖点线，该线与 \(pJ(\mathbf Q_p)\) 交零。吸收素于 \(p\) 的挠点、扣除当地挠差后，可写 \(D=p^{H-1}Y\) 且 \(Y\in pJ(\mathbf Q_p)\)。由上段取 \(Y'\in A_{k+1}(\mathbf Q)\) 提升 \(Y\)。[野素整格及挠点校准](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

若四个一次读数之一非零，选择相应侧的 (2) 素。\(D\) 在 \(A_1(\mathbf F_q)\) 的有理提升约化为非零点，此点在 \(A_1[\lambda^2]\) 内。\(p^{H-1}Y'\) 的约化向该点投影，而 \(A_{k+1}\to A_1\) 在 \(K\) 上为乘 \(\lambda^k\)。取约化的 \(p\) 主部分，则 \(Y'\) 的该部分的 \(\lambda\) 阶至少为 \((H-1)e+k+1\)。在秩一圆分 Tate 模上，剩余域有理点的最大 \(\lambda\) 阶为 \(v_\lambda(\rho_s(q)-1)\)，与 (2) 矛盾。若四个读数全零，五维系数核中仅余六项全等的对称迹线。二阶尖点相位在原坐标的强侧非零，并已给全局整 \(p\) 深度至多 \(H-2\)。此强侧允许与前面按 (2) 选出的标记素不同。[四个一次读数](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md) · [六项迹的强侧界，第 3–4 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

因此五个有理点之格的饱和分母至多 \(p^{H-2}\)，其饱和格全体在当地自由商内可除 \(p^2\)。用同一有理尖点线校准，可取实际当地可除 \(p^2\) 的五个有理代表。按二阶迹稿的构造，先在三个对称方向校准原点到 \(p^{2H}\) 深度；它们自己的饱和分母仍至多 \(p^{H-2}\)，且构成整个饱和格的直和因子，故三条更深代表与这五条可以同时选取。

不加 Bernoulli 条件时，\(D_p\) 在 \(0,-1\) 处有单根，在其他每个根处至少二重，因为 \(D_p'(s)=(s+1)^{p-1}-s^{p-1}\)。次数为 \(p-1\)，故至少 \((p-1)/2\) 个合法参数满足 \(D_p(s)\ne0\)。两个三循环参数若存在均有 \(D_p(s)=0\)，再剔除至多三个超椭圆参数，仍有至少 \((p-7)/2\) 个商适用本定理。若 \(p\nmid\operatorname{num}B_{p-3}\)，则全部普通非超椭圆参数都适用。当地的第二个整 \(p\) 因子为共同余链矩阵的权起点平移整整一圈提供了所需长度。[整圈移动时的长度条件](FERMAT_CUP_MINORS_FOR_ARBITRARY_BASE_CLASS_RANK.md)
