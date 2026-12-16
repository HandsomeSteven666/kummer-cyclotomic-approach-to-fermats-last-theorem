# 两侧标记素在费马覆盖上的读数给出四个局部化核类

本稿的四类已足以处理 HHO 全表。第二层同源另给第五类，适用于表外，并把无条件的普通类秩上限提高到四。[二阶迹和新秩界](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [整段指数区间](FERMAT_ALL_EXPONENTS_THROUGH_THE_HHO_RANGE.md) · [一次提升与特殊三循环商](FERMAT_LIFTED_CUSPIDAL_PHASE_AND_THREE_UNCONDITIONAL_KERNEL_CLASSES.md)

**定理【本稿推导】。** 设 \(p\ge37\)，假设第二情形的本原反例 \(a^p+b^p+c^p=0\) 存在，按 \(p\mid c\) 排列，令 \(H=v_p(c)\ge3\)。取非零分支权 \(u,v,w\in\mathbf F_p\)，\(u+v+w=0\)，令
\[
 C:\ y^p=t^u(1-t)^v,\qquad J=\operatorname{Jac}(C),\qquad
 W=\ker\big(J(\mathbf Q)/p\longrightarrow J(\mathbf Q_p)/p\big).
\]
取曲线的光滑射影正规化，方程中指数取正整数代表。若 \(u,v,w\) 两两不同，且 \(\mathcal Q=u^2+uv+v^2\ne0\)，则 \(\dim_{\mathbf F_p}W\ge4\)。定理对假想反例中的全部整数坐标成立，不另设辅助素数、Vandiver 或 Bernoulli 正则条件。

## 一、在每一侧选一颗实际出现的非线性素

对 \(i=a,b\)，令 \(j\) 为另一坐标，写 \(j+c=M_i^p,\ i=-M_i C_i,\ C_i>0\)。对每颗 \(q\mid C_i\)，有 \(q\equiv1\bmod p\)，且 \(-j/c\bmod q\) 为本原 \(p\) 次单位根。在 \(\mathbf Q(\zeta_p)\) 取 \(\zeta_p\equiv-j/c\) 的素理想。将 \(s=v/u\) 归一化，所得 \(C\) 与 \(C_{1,s}\) 同构，可在乘 \(u^{-1}\bmod p\) 后从 \(y\) 中抽出 \(t,1-t\) 的整幂来给出有理同构。令 \(\rho_s\) 为圆分 Tate 模的算术 Frobenius 标量，\(e=p-1,\ \pi=\zeta_p-1\)。

标记素定理的主理想公式表明，对任何 \(1\le k<e\) 使 CM 型的 \(k\) 权系数 \(t_k\) 为单位，每一侧都能选一颗 \(q_i\mid C_i\)，使
\[
 v_\pi(\rho_s(\mathfrak q_i)-1)+e\,v_p(v_{q_i}(C_i))
                           \le (H-1)e+k.                            \tag{1}
\]
这里可统一取 \(k=p-2\)。标记素公式中相应的 Bernoulli 因子为 \(B_2/2=1/12\)，参数因子为
\[
    1+s^{p-2}-(1+s)^{p-2}=\frac{s^2+s+1}{s(1+s)}\ne0\bmod p .
\]
故两颗素都满足 \(v_\pi(\rho_s(\mathfrak q_i)-1)<He\)。以后只用这个严格不等式。它允许两颗素的 \(v_p(q_i-1)\) 相差很大。[主理想对数与两个因子，式 (1)–(4)](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md) · [Greenberg，Jacobi 和与费马商上的有理挠点](https://www.numdam.org/article/CM_1980__42_3_345_0.pdf)

## 二、覆盖和有理尖点的提升

取费马曲线 \(F:x^p+y_0^p=1\)，令 \(t=x^p,\ 1-t=y_0^p,\ y=x^u y_0^v\)。\(F\to C\) 的覆盖群为 \(\mu_p\)，几何生成元按 \((x,y_0)\mapsto(\zeta_p^v x,\zeta_p^{-u}y_0)\) 作用。该群在三个分歧纤维仍自由作用，因为 \(u,v,w\ne0\)。设 \(Q_0,Q_1,Q_\infty\) 为 \(C\) 的三个分歧点，\(D=Q_0-Q_\infty\)。有 \(\mathrm{div}(t)=pD\)，且 \(D\) 非主（正亏格曲线上一次极点不可能），故 \([D]\) 是有理阶 \(p\) 点。取 \(J\to J/\langle[D]\rangle\) 的对偶
\[
                            \phi:A\longrightarrow J .
\]
用 \(J\) 的标准主极化识别其对偶。其核是 \(\mu_p\)。沿以有理尖点为基点的 Abel 映射拉回所得 \(\mu_p\) 挠子即 \(F\to C\)，至多改变甲板群的生成元。确实在几何上，Abel 拉回在 \(\operatorname{Pic}^0\) 上的对偶自同构将对应的 \(p\) 挠线丛识别为 \([D]\) 或 \(-[D]\)，由 \(\mathrm{div}(t)=pD\) 得 Kummer 覆盖 \(x^p=t\)；常数扭由两边在同一有理尖点都各有有理提升消去。因而费马点之差可映入 \(A\)，甲板平移在 \(A\) 中就是加核线上的同一个元素。

实际上 \(\phi:A(\mathbf Q)\to J(\mathbf Q)\) 为双射。单射由 \(\mu_p(\mathbf Q)=1\)。对满射，\(C\) 有有理点，每个有理雅可比点可由避开三尖点的有理零次除子表示。连接映射由 \(t\) 在该除子上的值给出，包含从闭点域到 \(\mathbf Q\) 的范数。这个公式也可直接从上述挠子的拉回、点的加法以及 corestriction 与范数的相容性得到。在任一这样的闭点域的有限赋值处，若 \(v_0(t)>0\)，则 \(v_0(1-t)=0\)；若 \(v_0(t)<0\)，则 \(v_0(1-t)=v_0(t)\)。曲线方程与 \(p\nmid u(u+v)\) 迫使所有 \(v_0(t)\) 都是 \(p\) 的倍数。因此有理范数在每一有理素处的赋值都被 \(p\) 整除，且有理数的符号可取奇数次根，故连接映射为零。

特别地，有理尖点差在 \(A(\mathbf Q)\) 的唯一提升仍在线性阶 \(p\) 群 \(\langle L_A\rangle\) 内，\(\phi(L_A)=L\)，其中 \(L=v^{-1}[Q_0-Q_\infty]\)。各有理尖点在 \(F\) 上也有有理代表。两颗标记素均良约化；\(\phi\) 及提升映射在这些素处与约化相容。在 \(\mathbf F_{q_i}\)，\(L_A\) 的约化与 \(\ker\phi=\mu_p\) 独立，因前者投到非零的 \(L\)，后者投到零。\(A\) 与 \(J\) 在圆分域上有相同的有理 Tate 模；CM 作用保留尖点线，故 \(T_pA\) 与 \(T_pJ\) 都是 \(\mathbf Z_p[\zeta_p]\) 的秩一无挠格。在标记素处 Frobenius 作用为同一标量。于是 (1) 给
\[
                 p^H A(\mathbf F_{q_i})\{p\}=0.                      \tag{2}
\]
确实其 \(p\) 部分由 \(\pi^{v_\pi(\rho_s-1)}\) 湮灭。由此，落在 \(\langle L_A,\mu_p\rangle\) 内的非零点在该有限群中不可除 \(p^H\)。

## 三、六个排列的四个有限素读数

按 \(X/Z=-x,\ Y/Z=-y_0\) 写费马点。选六个坐标排列，各减去它在 \(p\) 处靠近的有理尖点，记得的点差为 \(X_\sigma\in J(\mathbf Q)\)。各取唯一有理提升。令 \(\tau\) 交换原数 \(a,b\)，将六点按 \(\tau\) 成对。取三对的代表
\[
       (c,b,a),\qquad (b,c,a),\qquad (a,b,c).
\]
在系数 \(\mathbf F_p^6\) 上，第一侧约化有两个标量读数，记为 \(M_a,N_a\)。前者是底层尖点 \(L\) 的倍数；后者是在 \(A\) 中扣去 \(M_aL_A\) 后的甲板相位，除以非零的 \(\log_\zeta(-b/c\bmod q_a)\)。第二侧同理得到 \(M_b,N_b\)，可按标记的取向对 \(N_b\) 乘 \(-1\)，使两个 \(N\) 行在 \(\tau\) 下互换。四个读数都只依赖系数模 \(p\)，因为这六个提升在两侧约化都在上述阶 \(p\) 平面内。

将每对点相加或按代表减去伙伴，以 \(M_+,N_+\) 表示第一侧在三对**和**上的行，以 \(M_-,N_-\) 表示第一侧在三对**差**上的行。直接得到
\[
\begin{array}{c|ccc}
 &0&1&\infty\\ \hline
 M_+&w-v&u-w&v-u\\
 N_+&1/w-1/v&1/u-1/w&1/v-1/u\\
 M_-&u&-v&-w\\
 N_-&1/w+1/v&-1/w-1/u&-1/u-1/v .
\end{array}                                                         \tag{3}
\]
具体地，在 \(X=0,Y=0,Z=0\) 三轴上分别用比值 \(-Y/Z,-X/Z,-X/Y\)。它们在甲板生成元下分别乘 \(\zeta^{-u},\zeta^v,\zeta^{-w}\)；选定的有理尖点提升处这三个比值均为 1。例如在 \(q_a\) 写 \(-b/c=\zeta^j\)，第一对的代表 \((c,b,a)\) 在无穷轴上，\(-X/Y=-c/b=\zeta^{-j}\)，除以斜率 \(-w\) 得相位 \(j/w\)。伙伴 \((c,a,b)\) 落在 \(Y=0\) 轴上，\(-X/Z=-c/b=\zeta^{-j}\)，除以斜率 \(v\) 得相位 \(-j/v\)。若改用中轴的倒数 \(-Z/X\)，则读数与斜率同时变号。底层 \(M\) 由三尖点相对 \(Q_\infty\) 的坐标 \(v,-u,0\) 直接相减。[三尖点及六排列的底层读数，第 2 节](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

在野素这六个点各属于 \(P^H\)，其中 \(P^\bullet\) 表示约化处的形式群滤过。先前的整格计算给一个 \(\mathbf F_p\) 线性泛函 \(\lambda\)；系数落其核时，相应的整数代表组合属于 \(p^H J(\mathbf Q_p)\)。\(\lambda\) 为反对称行，在上述三对差上除以同一单位后可写为
\[
                  (-w^2/u^2,\quad w^2/v^2,\quad 1).                \tag{4}
\]
[野素形式群、余维一条件和切线计算，第 1–2 节](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

在对称部分，(3) 的两行在各列的比为 \(-1/(wv),-1/(uw),-1/(uv)\)。三权两两不同，故两行独立。在反对称部分分别除以 \(M_-\) 的三个非零坐标后，\(M_-,N_-,\lambda\) 等价于 \(1,t,t^{-3}\) 在 \(t=u,v,w\) 处的取值。这里 \(N_-/M_-=-t/(uvw)\)，\(\lambda/M_-=-w^2/t^3\)。置 \(R=uvw,\ S_2=uv+vw+wu=-\mathcal Q\)，则在这三点有 \(t^3=R-S_2t\)。若 \(t^{-3}\) 在三点都等于某一仿射函数，则将该等式乘 \(R-S_2t\) 得到一个有三个不同根的至多二次多项式，它只能恒零；比较各系数与 \(S_2R\ne0\) 矛盾。因此这三行亦独立。交换配对的两个特征在奇特征下直和，故 \((M_a,M_b,N_a,N_b)\) 在 \(\ker\lambda\) 上秩为四。

## 四、有理自由格上的饱和

在 \(\ker\lambda\) 选四个向量，使四个读数构成可逆矩阵，取整数代表得到 \(D_1,\ldots,D_4\)。它们在野素均可除 \(p^H\)。任何本原整数组合 \(D\) 在至少一个标记素的有理提升约化非零，由 (2) 不可在 \(A(\mathbf Q)\) 中除以 \(p^H\)。由 \(\phi\) 在有理点上的双射，\(D\) 在 \(J(\mathbf Q)\) 亦不可除 \(p^H\)。

该上界在有理自由商仍成立。如果 \(D=p^H Y+T\) 且 \(T\) 为有理挠点，先将素于 \(p\) 的挠部分吸收到 \(Y\) 内。有理和当地的 \(p\) 主挠点都是同一阶 \(p\) 的尖点线，且该线与 \(pJ(\mathbf Q_p)\) 交为零。因为 \(D\) 已在 \(p^HJ(\mathbf Q_p)\)，所以 \(T=0\)。特别地四个 \(D_i\) 在自由商独立，否则清分母、除尽关系系数的公共因子会给本原挠关系。

在有理自由群的 \(p\) 进完成内取这四个点的饱和格。它的四个 Smith 指数均至多 \(H-1\)；若有指数至少 \(H\)，选相应的原格本原基向量便与上段矛盾。等价地，可先在局部化 \(\mathbf Z_{(p)}\) 上作 Smith 化，再完成。由于原格的当地自由像全部被 \(p^H\) 整除，饱和基在当地自由商中均可除 \(p\)。用同一条有理尖点线扣除当地挠差，并在有限商中取实际有理代表，即得四个模 \(p\) 线性独立的局部化核类，证明定理。[局部挠线与整幂校准](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

## 五、对费马反例的类秩限制

在 \(37,43,47,59,61,67,79,97,101,109\) 的全部 680 个合法参数上，按六个排列的轴位置及有向比值另行生成两侧读数。在 636 个普通非超椭圆、14 个三循环及 30 个超椭圆参数中，四行限制到野素首行的核后的秩依次为 \(4,3,2\)；三循环特征的细分和二阶交错积也逐项吻合。[从排列重建各行的复算](verify_lifted_cusp_phase_rows.py)

各商的核按首次圆分除法受阻的整数权取分次，并分别嵌入普通类群模 \(p\) 的对偶。故 \(\dim W\le h=\dim\mathrm{Cl}(\mathbf Q(\zeta_p))/p\)。非超椭圆普通商存在（例如 \(u=1,v=2\)，\(p\ge37\)）。于是任一第二情形反例都有 \(h\ge4\)，**所有类秩三指数都已排除，无需实塔稳定性**。第一情形在 \(h\le3\) 时由 Eichler 的相对类秩界排除。[首层单射与 Eichler 界](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

当 \(h=4\) 时，若一个实际奇权的圆分单位杯积非零，可在 \(3\le i<r/2\) 取非零测试元。每个普通非超椭圆商的核已经占满，故相应一阶子式必须在至少 \(p-7\) 个普通非超椭圆参数消失；次数 \(i-1<(p-3)/2\)，矛盾。当 \(h=5\) 时，只需两个不同非零奇权，或一个奇权内二维杯积像。首末行选取得到一个非零二阶子式，其次数至多 \(p-5\)，却有至少 \(p-7\) 个参数根和两个退化参数各二重根。故 \(h\le5\) 且 \(p\) 满足 Vandiver 时也排除第二情形。第一情形在 \(p\ge43,\ h\le5\) 已由 Eichler 排除；小于 43 的奇素数由正则素数及 \(37\) 的一维类群覆盖。[内部杯积非消失](FERMAT_HOMOGENEOUS_MANIN_SYMBOLS_AND_THE_RANK_THREE_SHIFT.md) · [二阶子式的首末行](FERMAT_INTERIOR_CUP_ROWS_AND_RANK_THREE_CONTRADICTION.md) · [缺三个超椭圆方向时的根数比较](FERMAT_MOMENTS_OF_CUP_ROWS_AND_HIGHER_MINORS.md)
