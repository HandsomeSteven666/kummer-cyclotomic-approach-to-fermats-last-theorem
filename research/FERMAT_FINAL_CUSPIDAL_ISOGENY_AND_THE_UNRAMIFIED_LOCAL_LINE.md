# 最后尖点同源的有理满射与野素的非分歧直线

令 \(p\ge37,\ e=p-1,\ K=\mathbf Q(\zeta_p)\)，取 \(1\le s\le p-2\)，\(J=\operatorname{Jac}(y^p=t(1-t)^s)\)。令 \(L=[Q_0-Q_\infty]\) 为有理阶 \(p\) 尖点，\(F=\mathbf Q_p\)，\(S=\{p,\infty\}\)。写 \(\mathscr P\) 为整模型的零次 Picard 群，\(P=\mathscr P(\mathbf Z_p)\)，\(P^1\) 为其约化核。取有理同源塔
\[
 A_j=(J^\vee/J^\vee[\bar\lambda^j])^\vee,\qquad
 \phi_j:A_j\longrightarrow A_{j-1},\quad A_0=J,\quad\lambda=\zeta_p-1 .
\]
以 \(J^\vee/J^\vee[p]\simeq J^\vee\) 的规范识别，有 \(A_e=J\)，复合 \(A_e\to A_0\) 为 \([p]\)。每步的核为 \(\mathbf F_p(j)\)；特别最后一步为 \(\pi:J\to J/\langle L\rangle=A_{e-1}\)。[有理同源塔及核特征](FERMAT_STRICT_CLASS_GROUP_OBSTRUCTIONS_TO_HIGHER_CUSPIDAL_ISOGENIES.md)

**定理。** \(\pi:J(\mathbf Q)\to A_{e-1}(\mathbf Q)\) 满射。令 \(\psi:A_{e-1}\to J\) 为其余各步的复合，则
\[
 \psi A_{e-1}(\mathbf Q)=pJ(\mathbf Q),\qquad
 \psi A_{e-1}(F)=P^1+pJ(F).                                                       \tag{1}
\]
若本原第二情形有反例，每个普通非超椭圆商都有
\[
 6\le \dim_{\mathbf F_p}W_s^{\rm ur}
    \le \dim_{\mathbf F_p}\mathrm{Cl}(K)/p,\qquad
 W_s^{\rm ur}=\ker\big(J(\mathbf Q)/p\longrightarrow J(F)/(P^1+pJ(F))\big).
                                                                                   \tag{2}
\]
因此普通类秩五也排除第二情形。\(W_s^{\rm ur}\) 与原来的局部化核 \(W_s\) 的维数至多差一。

## 1. 首同源的单位线

最后同源的对偶在主极化下是 \(\phi_1:A_1\to J\)，因为它是商去有理尖点线的对偶；\(\phi_1\) 的核为 \(\mu_p\)。其连接映射
\(\delta_1:J(F)\to F^\times/F^{\times p}\) 由函数 \(t\) 对闭点除子取范数积给出，所用等式为 \(\operatorname{div}(t)=p(Q_0-Q_\infty)\)。可移动除子使其支撑避开三个尖点。[首同源的闭点公式](FERMAT_LIFTED_CUSPIDAL_PHASE_AND_THREE_UNCONDITIONAL_KERNEL_CLASSES.md)

对每个这样的闭点，在其剩余域的归一赋值下有 \(v(t)\in p\mathbf Z\)。若 \(v(t)>0\) 则 \(1-t\) 为单位，若 \(v(t)<0\) 则 \(v(1-t)=v(t)\) 且 \(1+s\) 与 \(p\) 互素。两种情形都从 \(y^p=t(1-t)^s\) 得出。范数的赋值为剩余次数乘原赋值，故 \(\delta_1(J(F))\) 包含于单位线 \(\mathcal O_F^\times/\mathcal O_F^{\times p}\)。

为证这个像非零，取 \(r\in\mathbf F_p\setminus\{0,1,(1+s)^{-1}\}\)。在模 \(p^2\) 的 \(p\) 个提升中，恰有一个 \(T\equiv r\) 使 \(T(1-T)^s\) 为 \(F\) 的 \(p\) 次幂。确实该多项式的导数在 \(r\) 为单位，且固定非零剩余类中恰有一个模 \(p^2\) 的类是 \(p\) 次幂。若这样的 \(T\) 本身可开 \(p\) 次根，则 \(1-T\) 也可开根。它们模 \(p^2\) 分别是 \(r,1-r\) 的 Teichmüller 提升。因此
\[
                 E(r)=0,\qquad E(X)=\frac{X^p+(1-X)^p-1}{p}\bmod p .
\]
这条必要条件由任取整数代表、用 \(r^p,(1-r)^p\) 表示两个提升得到。\(E\) 是 \(p-1\) 次多项式，在 \(0,1\) 有单根，其余 \(\mathbf F_p\) 根均至少二重，因为 \(E'(X)=X^{p-1}-(1-X)^{p-1}\)。所以除去两个端点，至多 \((p-3)/2\) 个剩余类满足该条件；还可避开一个临界值。取 \(E(r)\ne0\) 的 \(r\)，所选点 \(P_T\in C(F)\) 满足 \(T\notin F^{\times p}\)。为规范零次取值，可减去一个 \(t\) 为非零 \(p\) 次幂的当地有理点：取 \(t=p^p\)，则 \(1-t\in F^{\times p}\)。于是 \(\delta_1([P_T-P_{p^p}])=[T]\ne0\)，证明
\[
                      \delta_1(J(F))=\mathcal O_F^\times/\mathcal O_F^{\times p}. \tag{3}
\]

## 2. 末同源在每个有理点上都满射

同源与对偶同源的当地 Kummer 像在 Tate 配对下恰互为正交补。这里的配对为
\[
 H^1(F,\mathbf F_p)\times F^\times/F^{\times p}\longrightarrow\mathbf F_p .
\]
由当地互反，(3) 的正交补恰是唯一的非分歧字符线，故 \(\pi\) 在 \(F\) 上的连接映射 \(\delta_\pi\) 满足
\[
         \delta_\pi(A_{e-1}(F))=H^1_{\rm nr}(F,\mathbf F_p).                     \tag{4}
\]
具体地，有限核到 \(J\) 的包含所诱导的 \(H^1\) 映射，其核由同源正合列等于 \(\operatorname{im}\delta_\pi\)。当地有限模对偶及阿贝尔簇 Tate 对偶把该映射的对偶识别为首同源的连接映射，故前者的核是后者像的正交补。[Milne，《Arithmetic Duality Theorems》，第 I 章 §§2–3](https://www.jmilne.org/math/Books/ADTnot.pdf#page=49)

对任意 \(T\in A_{e-1}(\mathbf Q)\)，其 \(\pi\) 边界是 \(\mathbf Q\) 的加性 \(\mathbf F_p\) 字符。\(J\) 在 \(\ell\ne p\) 良约化，次数 \(p\) 的同源在该处延为有限平展同源，故边界在 \(\ell\) 不分歧。由 (4) 在 \(p\) 亦不分歧；实素的分解群阶至多二。因此该字符处处不分歧，由 \(\mathrm{Cl}(\mathbf Q)=1\) 必为零。这证明满射，并立即给出 (1) 的有理等式。

## 3. 为什么模 \(p\) 的非分歧直线恰由 \(P^1\) 给出

令 \(E/F\) 为不分歧 \(p\) 次扩张，\(\Gamma=\langle\sigma\rangle\)。则 \(J[p](E)=\langle L\rangle\)。事实上 \(I_E=I_F\)，后者在圆分群 \(\Delta\) 上满射，\(J[p]\) 的 \(e\) 个组成商在惯性上的权为 \(0,-1,\ldots,1-e\)。其中平凡权仅出现一次，且 \(L\) 已给非零的平凡子模。

有 \(H^1(\Gamma,\mathscr P(\mathcal O_E))=0\)。约化核由形式对数识别为 \((p\mathcal O_E)^g\)，因不分歧整正规基，其正次数群上同调为零。特殊纤维连通光滑，Lang 定理与膨胀给 \(H^1(\Gamma,\mathscr P(\mathbf F_{p^p}))=0\)。光滑性保证约化满射，两项合起来证明所需消失。把 \(\sigma\mapsto L\) 看作 \(\mathscr P(\mathcal O_E)\) 中的余循环，于是有 \(Q\in\mathscr P(\mathcal O_E)\) 使 \(\sigma Q-Q=L\)。\(Y=pQ\) 是 \(F\) 上的点且在 \(P^1\)：特殊纤维的广义 Jacobian 在任何有限剩余域上均被 \(p\) 杀死，其局部单位商来自 \(\mathbf F_{p^p}[[z]]\) 与 \(\mathbf F_{p^p}[[z^2,z^p]]\)，每个单位的 \(p\) 次幂来自后者。若 \(Y=pQ_0,\ Q_0\in J(F)\)，则 \(Q-Q_0\in J[p](E)=\langle L\rangle\) 已被 \(\Gamma\) 固定，矛盾。故 \(Y\) 在 \(J(F)/p\) 中非零，而 \(\pi(Q)\) 在 \(F\) 上有理，且 \(\psi(\pi(Q))=Y\)。

旧野素整格给 \(pP\subseteq P^1,\ 2J(F)\subset P\) 且 \([P^1:pP]=p\)；末一指数也由 \(\log P^1=pV_0,\ [V_0:\log P]=p\) 得出。因此 \(P^1\cap pJ(F)=pP\)，且 \(P^1\) 在 \(J(F)/p\) 中恰为上述 \(Y\) 所生成的直线。另一方面 \(\psi\) 在 \(F\) 点上单射，因为其前 \(e-1\) 步的核权均非平凡。由 (4)，\(\psi A_{e-1}(F)/pJ(F)\) 是一维。两条线因共有非零点而相等，得 (1)。此外每个 \(P^1\) 点在同一不分歧 \(p\) 次扩张 \(E\) 上可除 \(p\)。[普通参数的整对数格与特殊纤维](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

## 4. 普通类群界允许第六条当地非分歧的独立类

令 \(S_j\subset W_s^{\rm ur}\) 表示有 \(A_j(\mathbf Q)\) 提升的类，\(0\le j\le e-1\)。这一定义不依赖代表，因为 \(pJ(\mathbf Q)\) 从每一级提升。按 (1)，\(S_0=W_s^{\rm ur},\ S_{e-1}=0\)。每个 \(X\in S_{j-1}\) 有唯一有理 \(A_{j-1}\) 提升；又由 (1)，它在 \(F\) 可一直提到 \(A_{e-1}\)，这些提升因当地单射而相容。于是相邻有理提升的边界在 \(p\) 处为零，且在其余素不分歧，由此得单射
\[
 S_{j-1}/S_j\hookrightarrow
   \operatorname{Hom}(\mathrm{Cl}(K)/p,\mathbf F_p(j))^\Delta,\qquad 1\le j<e.
\]
这里限制到 \(K\) 是单射，因为 \(|\Delta|\) 与 \(p\) 互素。各 \(j\) 的目标为不同纯权分量，维数之和至多 \(h=\dim\mathrm{Cl}(K)/p\)，得 (2) 上界。并且 \(\dim(W_s^{\rm ur}/W_s)\le1\) 是 (1) 的当地维数结论。[严格局部障碍的逐权识别](FERMAT_STRICT_CLASS_GROUP_OBSTRUCTIONS_TO_HIGHER_CUSPIDAL_ISOGENIES.md)

为得下界，取六个排列的有理点差。已证它们在有理无挠商中独立，均在 \(P^H=p^{H-1}P^1\)。任一本原的整数组合 \(D\) 若有非零的野素首行，则当地在无挠商中不可除 \(p^H\)，由整对数格的式 (5)。若首行为零，则四条有限素读数或完全对称迹的二阶读数排除其有理无挠商的 \(p^H\) 可除性。这一步是第五类证明中的四行加对称迹论证，读数都只依赖组合的系数模 \(p\)。故整个秩六格在有理无挠格内的 \(p\) 饱和之最大初等因子至多为 \(p^{H-1}\)。[野素首行与有限读数](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md#4-第五个核类与三个深代表) · [六列独立性](FERMAT_THIRD_COORDINATE_PHASE_AND_THE_SIXTH_LOCAL_CLASS.md)

取其有理饱和基。一项若须除以 \(p^j,\ j\le H-1\)，原组合在 \(P^H=p^jP^{H-j}\) 内，故有一个属于 \(P^1\) 的当地原像。全局与当地的 \(p\) 主挠群恰为同一条有理尖点线，素于 \(p\) 的挠差可除 \(p^j\)。先吸收素于 \(p\) 的挠差，再从有理原像减去与当地原像的 \(p\) 主挠差，便得到在 \(P^1\) 中的有理代表。饱和基的六个类在 \(J(\mathbf Q)/p\) 独立，这就证明 (2)。这第六条线在当地允许有一次非零的非分歧读数；把六条线用于严格局部零的余链子式时，直接得到的是前 \(e-1\) 个坐标的局部消失。
