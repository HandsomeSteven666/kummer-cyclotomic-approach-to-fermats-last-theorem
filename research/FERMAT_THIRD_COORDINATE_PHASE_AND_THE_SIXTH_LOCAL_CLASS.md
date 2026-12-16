# 第三坐标的尖点读数、第六个局部核类与秩五的分裂条件

设 \(p\ge37,\ e=p-1,\ K=\mathbf Q(\zeta_p),\ \lambda=\zeta_p-1\)。假定有本原非零有符号整数解 \(a^p+b^p+c^p=0\)，其中 \(H=v_p(c)\ge3\)。取 \(u,v,w\in\mathbf F_p^\times,\ u+v+w=0\)，令 \(s=v/u\)，\(J\) 是分支权为 \((u,v,w)\) 的光滑射影费马商的 Jacobian。本文称参数为普通非超椭圆，当且仅当三个权两两不同，且 \(S_2=uv+vw+wu\ne0\)。记 \(R=uvw\)，\(N=(H-1)e\)，\(h=\dim_{\mathbf F_p}\mathrm{Cl}(K)/p\)，以及
\[
 W_s=\ker\big(J(\mathbf Q)/p\longrightarrow J(\mathbf Q_p)/p\big).
\]

**定理【本稿推导】。** 设 \(C_c>0\) 由 \(C_c^p=(a^p+b^p)/(p(a+b))\) 定义。

1. 在每个普通非超椭圆商，\(C_c\) 的任一素因子均给出与前两侧四行独立的第五行。加入前两侧上六点和的二阶读数，即可在实际坐标素上辨出所有六个原始有理点的任一本原关系。六点在有理无挠群中独立。此前已有利用素数二的秩六证明。[二进证明](FERMAT_QUADRATIC_GRID_AND_PERMUTATION_RANK.md)
2. 若有 \(q\mid C_c\) 满足 \(v_p(q-1)\le H-1\)，则至少 \((p-7)/2\) 个普通非超椭圆参数有 \(\dim W_s\ge6\)。若 \(p\) 不整除 \(B_{p-3},B_{p-5}\) 中至少一个的分子，则所有普通非超椭圆参数都有此结论。若 \(v_p(a^e-1)<H\)，全部这些参数也有此结论。
3. 若 \(h=5\)，则每个 \(q\mid C_c\) 满足 \(q\equiv1\bmod p^H\)，且 \(a^e\equiv b^e\equiv1\bmod p^{H+1}\)。对每个这样的 \(q\)、每个普通非超椭圆 \(s\) 和每个 \(\mathfrak q\mid q\)，还有
\[
   \rho_s(\mathfrak q)\equiv1\pmod{\lambda^{N+6}}.                       \tag{1}
\]
其中 \(\rho_s\) 是 \(J\) 的圆分 Tate 模的 Frobenius 标量。故一颗 \(q\) 须同时在所有 \(K(J_s[\lambda^{N+6}])\) 的合成域中完全分裂。第 3 节给出前两侧的相位限制。

## 1. 三个互素余因子和第五行

按惯例写 \(b+c=M_a^p,\ a+c=M_b^p,\ C_i=-i/M_i>0\ (i=a,b)\)。由提升指数公式 \(v_p(a+b)=pH-1\)。对 \(q\ne p\) 若 \(q\mid a+b\)，则 \((a^p+b^p)/(a+b)\equiv p a^{p-1}\not\equiv0\bmod q\)，故 \(v_q(a+b)=p\,v_q(c)\)。于是 \(p(a+b)=M_c^p\) 有带符号整根，而 \(C_c=-c/M_c\) 是正整数、与 \(pM_c\) 互素。正性来自奇幂差商为正。有 \(C_c>1\)：令 \(A=\max(|a|,|b|)\ge p^{pH-1}/2\)；同号时差商至少 \(A^{p-1}/2\)，异号时由等比求和至少为 \(A^{p-1}\)。因此 \(C_c^p\ge A^{p-1}/(2p)>1\)。每个 \(q\mid C_c\) 均不整除 \(pab(a+b)\)，\(-a/b\bmod q\) 的乘法阶恰为 \(p\)。这给完全分裂的实际素和非零的尖点标记。

令 \(P=(a:b:c), E=(1:-1:0)\)，\(X_\sigma=f_*\sigma_*[P-E]\)，其中 \(f\) 是上述费马商映射。记 \(A_2\to A_1\to J\) 为有理尖点同源，在 \(K\) 上每步为乘 \(\lambda\)，两步在有理点上均为双射。以 \(d_{\sigma,i}\) 表示输入 \(i\) 在输出位置上的分支权，三个坐标按 \((a,b,c)\) 循环取向。在 \(q\mid C_i\) 以剩余 \(\zeta_p^{j_i}\) 标记下一坐标与再下一坐标之负比值。底层读数 \(M_i\) 为两个有理尖点之差，除去该差的有理提升后，一阶读数除以 \(j_i\ne0\) 的第 \(\sigma\) 系数为
\[
 n_{\sigma,i}=-\mathrm{sgn}(\sigma)/d_{\sigma,i}.
\]
此式由甲板元 \((v,-u,0)\) 在缺失轴上的有向斜率得出。第三侧的底层 \(M_c\) 恒为零，因为原点与基点在同一轴。[有理同源与六个置换的有向斜率](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md)

前两侧四行在全系数空间的共同核是 \(\langle V,Z\rangle\)。这里 \(Z\) 的六个系数全为一，\(V_\sigma=\mathrm{sgn}(\sigma)x_i\) 当 \(d_{\sigma,c}=t_i\)，其中 \((t_1,t_2,t_3)=(u,v,w)\)，\(x_i=\prod_{j\ne i}(-t_j)/(t_i-t_j)\)。在零点取 Lagrange 插值得 \(\sum_i x_i=1,\ \sum_i t_ix_i=\sum_i t_i^2x_i=0\)。由于每个 \(t_i\) 出现两次，且 \(t_i^{-1}=(t_i^2+S_2)/R\)，第三侧有
\[
 N_c(Z)=0,\qquad N_c(V)=-2\sum_i x_i/t_i=-2S_2/R\ne0.              \tag{2}
\]
从而五行仅余 \(Z\)。在 \(C_a C_b\) 任一非线性标记 \(j\ne0\)，它的唯一有理二阶提升约化为非零的第二核点，系数为
\[
 \tfrac12 j^2 E_2,\qquad E_2=-(u-v)(u-w)(v-w)/R .
\]
这是对称迹的几何提升所得。六列的单项有理二阶提升在这些素上均约化于 \(A_2[\lambda^3]\)，被 \(p\) 杀死，故模 \(p\) 同余的系数向量读值相同。原六点都在 \(p^{H-1}J(\mathbf Q_p)\) 内，有理及当地的 \(p\)-挠群是同一条与 \(pJ(\mathbf Q_p)\) 交零的尖点线。若有非零整数关系模有理挠点成立，可先将系数除去最大公 \(p\) 因子，再乘挠群的素于 \(p\) 部分的阶。野素条件消去余下的 \(p\)-挠点，得到一个系数模 \(p\) 非零、三侧读数却全为零的关系，与 (2) 和二阶读数矛盾。[前四行的核、对称迹的提升与二阶读数](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md) · [直接枚举六个排列的验算](verify_lifted_cusp_phase_rows.py)

## 2. 从有限素的读数控制饱和分母

若某个本原组合在有理无挠群可除 \(p^{H-1}\)，上述挠点校准给 \(D=p^{H-1}Y\)。良素 \(q\equiv1\bmod p\) 的剩余 \(p\)-主群是秩一圆分 Tate 模上 Frobenius 减一的余核。若 \(A_j\) 中某点的约化可除 \(p^{H-1}\)，且其 \(\lambda\) 阶至少 \(l\)（指被 \(\lambda^l\) 消去所需的最小指数），便有 \(v_\lambda(\rho_s(\mathfrak q)-1)\ge N+l\)。尤其 \(l\ge1\) 时，由 \(\rho_s\bar\rho_s=q\) 得 \(v_p(q-1)\ge H\)。因此 \(v_p(q-1)\le H-1\) 的标记素上的任一非零读数均排除这样的整除。

置 \(D_p(s)=((1+s)^p-s^p-1)/p\)，作为整系数多项式取模 \(p\)。当 \(D_p(s)\ne0\)，每一侧 \(i=a,b\) 均有实际标记素使 \(v_\lambda(\rho_s(\mathfrak q)-1)\le N+1\)。若该侧的任一行非零，则 \(D\) 的唯一有理 \(A_1\) 提升在该处非零。将 \(Y\) 提升至 \(A_2(\mathbf Q)\)，再投影到 \(A_1\)，非零像要求 \(v_\lambda(\rho_s(\mathfrak q)-1)\ge N+2\)，矛盾。条件 \(D_p(s)\ne0\) 至少选出 \((p-7)/2\) 个普通非超椭圆参数，由导数的重根计数和剔除特殊参数得到。[标记素主理想公式](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md) · [多项式根数](FERMAT_FIVE_CLASSES_DIVISIBLE_BY_P_SQUARED.md)

当前四行均零，若 \(V\) 系数非零，在题设的 \(q\mid C_c\) 用 (2)。若只剩 \(Z\)，在 \(C_aC_b\) 中选 \(v_p(q-1)\le H-1\) 的已证必存标记素，用二阶读数。故原六列的秩六格在有理饱和格中的最大 \(p\) 初等因子至多 \(p^{H-2}\)。六点当地都可除 \(p^{H-1}\)，饱和格当地遂进 \(p\) 倍自由格，借共同有理挠线校准，即给出六个独立的 \(W_s\) 类。若用 \(B_{p-3}\) 或 \(B_{p-5}\) 的正则条件，对前四行在同一颗标记素改用三次或五次除法，得到整族断言。[第四级尖点校准与第五级当地障碍](FERMAT_TORSION_CORRECTION_BEFORE_THE_FOURTH_CUSPIDAL_ISOGENY.md)

## 3. 等号秩下每个原坐标素须满足的条件

因 \(\dim W_s\le h\)，当 \(h=5\) 时，第二节迫使所有 \(q\mid C_c\) 满足 \(q\equiv1\bmod p^H\)，遂有 \(C_c\equiv1\bmod p^H\)。令 \(\delta=(a+b)/a\)，其赋值为 \(pH-1\)。在 \(\mathbf Q_p\) 中有
\[
 C_c^p=a^e\,\frac{1-(1-\delta)^p}{p\delta}
       \equiv a^e\bmod p^{pH-1}.
\]
确实除最后的 \(\delta^{p-1}/p\) 项外，所有余项系数均在 \(\mathbf Z_p\)；最后一项也在 \(p^{pH-1}\mathbf Z_p\)。故 \(a^e\equiv b^e\equiv1\bmod p^{H+1}\)。反过来若 \(t_0=v_p(a^e-1)<H\)，则必有 \(q\mid C_c\) 满足 \(v_p(q-1)\le H-1\)。前两侧也各有这样的素，因为 \(p\log M_{a,b}^e\equiv \log a^e\mp ec/a\bmod p^{2H}\)，此时 \(\log C_{a,b}^e\) 均有赋值 \(t_0-1\)。故前四行直接由范数界控制，全部普通参数皆得六类。[两侧赋值与强素的证明](FERMAT_TWO_INDEPENDENT_SIDE_ROWS_AND_LOCALIZATION_KERNEL.md) · [类群维数上界](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)

现取 \(h=5\)。刚证 \(t_0>H\)，同一对数公式给 \(\log C_{a,b}^e\) 均有赋值 \(H-1\)。两侧各可选一颗 \(v_p(q-1)\le H-1\) 的标记素。固定任一普通非超椭圆参数。若原六列每个本原组合的有理无挠深度都至多 \(H-2\)，第二节的饱和论证就给 \(\dim W_s\ge6\)。故必存在 \(D=p^{H-1}Y\)，系数向量模 \(p\) 非零。前两侧的标记迫使它位于 \(\langle V,Z\rangle\)，且 \(V\) 系数非零，否则二阶迹已给矛盾。于是它在每一颗 \(q\mid C_c\) 的 \(A_1\) 约化均为非零的核点。取 \(Y-lL\) 的有理 \(A_4\) 举升，\(lL\) 是第四层校准所需的有理尖点。到 \(A_1\) 的映射是 \(\lambda^3\)，有理尖点的 \(A_1\) 提升被 \(p\) 杀死，故 \(A_4\) 剩余群必有 \(\lambda\) 阶至少 \(N+4\) 的点。这就给出 (1)。变更 \(\mathfrak q\) 使 Frobenius 标量圆分共轭，赋值保持。由于 \(Y-lL\) 在全局一次选定，这个条件同时约束 \(C_c\) 的所有素。[有理第四层校准](FERMAT_TORSION_CORRECTION_BEFORE_THE_FOURTH_CUSPIDAL_ISOGENY.md)

对 \(q\mid C_aC_b\)，按循环次序取规范 Heisenberg 根的标签 \(\kappa_q\)。由于 \(\overline{V_2}/\overline{Z_2}=(4\kappa_q+1)/E_2\)，同一个 \(D\) 还迫使两侧所有满足 \(v_p(q-1)\le H-1\) 的标记素共有一个标签 \(\kappa_*\)。凡 \(\kappa_q\ne\kappa_*\)，\(D\) 的二阶读数非零；同一个 \(A_4\) 举升投影到 \(A_2\) 是 \(\lambda^2\)，故每一普通参数须有 \(v_\lambda(\rho_s(\mathfrak q)-1)\ge N+3\)。这里 \(\kappa_*\) 与参数无关，因为每侧必有上述浅素，而 \(\kappa_q\) 只由有理原点和素决定。[规范根、交换子符号与二阶公式](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)

上述 \(N+4\) 和 \(N+3\) 各能再提高二。确实 \(A_6\to A_4\) 的核限制到 \(K\) 后是常群 \(J[\lambda^2]\)，障碍分为第五、第六权。第六权为零，第五权在每个普通商由 \(\log\rho_s\) 的第五权特征生成。此处只需该特征在全局生成，由 \(K_8(\mathbf Z)=0\) 的类群推论、逐权圆分单位指数及 Greenberg 的全商定理得出。前面已得的 Frobenius 深度使该第五权特征在所用良素上为零。故同一 \(Y_4\) 在此处可举至 \(A_6\)，投向 \(A_1,A_2\) 的映射分别为 \(\lambda^5,\lambda^4\)，得到 (1) 及前两侧偏离共同标签时的 \(N+5\) 下界。这两层是逐素提升。[局部两步举升](FERMAT_TORSION_CORRECTION_BEFORE_THE_FOURTH_CUSPIDAL_ISOGENY.md) · [第五权的全局生成](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md)

这些条件仍允许 \(C_c\) 的素全部深分裂、前两侧的浅素都给同一标签。线性因子还有一个排除判据：若 \(q\mid M_a M_b,\ v_p(q^{p-1}-1)\le H-1\)，且规范根在这个相位为零的费马尖点之上的中心标签非零，则对假定的 \(D\) 有非零二阶剩余。在 \(\mathbf F_{q^f}\) 以 \(f=\operatorname{ord}_p(q)\) 取范数界，\(v_p(q^f-1)=v_p(q^{p-1}-1)\)，仍矛盾。已有的相位分布定理按整数高度计数，各标签出现的素没有相应的 \(p\) 进深度上界。[线性素上的中心标签](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md) · [两种取向的标签和高度条件](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)

## 4. 将分裂条件传到全部费马商

**引理【本稿推导】。** 固定 \(q\equiv1\bmod p\)、\(\mathfrak q\mid q\) 和 \(m\ge1\)。若每个普通非超椭圆商的全部 Jacobi 和 Frobenius 标量都模 \(\lambda^m\) 同余于一，则每个三点分歧费马商均满足相同条件，包括两个特殊三循环参数（当存在）和三个超椭圆参数。

取一个阶 \(p\) 的剩余特征 \(\chi\)，写 \(j(A,B)=-\sum_x\chi^A(x)\chi^B(1-x)\)，各特征在零处取零。对 \(A B(A+B)\ne0\) 这给圆分 Tate 模的 Frobenius 标量，改变取向至多作同一圆分共轭。给定这样的 \(A,B\)，取 \(C\) 使 \((B,C),(A,B+C),(A+B,C)\) 三对都给普通非超椭圆商。确实对任一固定的非零首坐标，第二坐标与首坐标之比最多排除七个值，即 \(0,-1,1,-2,-1/2\) 和 \(s^2+s+1=0\) 的根；每对中该比值都是 \(C\) 的可逆仿射函数，故 \(p>21\) 保证存在可选值。于是
\[
       j(A,B)\, j(A+B,C)=j(B,C)\,j(A,B+C).
\]
该恒等式可从 \(g(A)g(B)=-j(A,B)g(A+B)\) 两次相乘得出；这里 \(g\) 是相对同一个非平凡加法特征的 Gauss 和，乘积按加数之和分组即得此式。所选三对的值在 \(\lambda\) 处均为单位，故原对继承同余。特别，(1) 和前两侧的 \(N+5\) 均可传给全部商。该推论谈的是各商的整挠点域。[Jacobi 和与商的对应，Greenberg 第 3 节](https://www.numdam.org/item/CM_1980__42_3_345_0/)

还有一个只依赖有理素大小的结果。若上述 \(j(A,B)\equiv1\bmod\lambda^m\)，则非零整数范数 \(|N_{K/\mathbf Q}(j(A,B)-1)|\ge p^m\)，而每个复共轭绝对值至多 \(\sqrt q+1\)，由 \(j\bar j=q\) 得出。因此每个 \(q\mid C_c\) 必须满足
\[
                     q\ \ge\big(p^{H-1+6/(p-1)}-1\big)^2 .
\]
两侧偏离共同标签的素同理将分子中的六换成五。绝对值界用的是单颗实际素，并不蕴含这类素必须整除一个给定的余因子。
