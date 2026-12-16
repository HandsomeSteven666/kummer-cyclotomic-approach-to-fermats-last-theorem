# 三循环第三单位域中次数 \(p\) 的类数、主化与实单位范数

设 \(p\ge37,\ p\equiv1\bmod3\)。在本原第二情形反例、普通类秩六及零杯积分支的 A、D 谱上，令
\[
 K=\mathbf Q(\zeta_p),\quad e=p-1,\quad m=e/3,\quad
 N=K(\eta_3^{1/p}),\quad F=K^{\Delta[3]},\quad M=N^{\Delta[3]},\quad
 L=N^\Delta .
\]
驯补 \(\Delta\) 取在野素惯性中。\(M/F\) 循环 \(p\) 次，\(F/\mathbf Q\) 为 \(m\) 次 CM 扩张，\(L/\mathbf Q\) 为 \(p\) 次非正规扩张。三域各有一颗野素且剩余次数一。以下取 \(S\) 为野素，\(C_D=\mathrm{Cl}(\mathcal O_D[1/p])\{p\}\)，\(U_D=\mathcal O_D[1/p]^\times\)。\(\Delta[3]\) 在第三单位伽罗瓦线上作用平凡，故 \(M/\mathbf Q\) 正规，驯群 \(\Delta'=\Delta/\Delta[3]\) 在 \(\operatorname{Gal}(M/F)\) 上作用为忠实的 \(\tau=\omega^3\)。在 \(\Delta'\) 上以 \(t\bmod m\) 标记权 \(\tau^t\)。[三循环域和惯性](FERMAT_TRUE_CYCLIC_TORSION_TOWER_AND_THE_RELATIVE_CLASS_AT_THE_WRAP.md)

写谱参数 \(d=6k+1\)，并令
\[
 \alpha=(1-d)/3=-2k\bmod m,\qquad
 B=\ker(N_{M/F}:C_M\longrightarrow C_F),\qquad b_t=v_p(|B^{(t)}|).
\]
谱表中惟一能通过 \(\Delta[3]\) 的底层类权是 \(1-d\)，其模 \(p\) 重数为二。用驯延拓与范数可知整个 \(C_F\) 只在偶权 \(\alpha\)，且其 \(p\) 挠维数为二。\(K\) 的野素为主，故底层分裂类群与普通类群在这里一致。又 \(r_{-d}>0\)；若 \(d=7\)，由 Herbrand 定理将有 \(p\mid\operatorname{num}(B_8)=-1\)，不成立。\(d=1\) 已由 \(r_0=0\) 排除，故 \(k\ge2\)。[A、D 的谱](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

## 1. 循环 \(p\) 次扩张的逐权等式

令 \(c_t\) 为 \(C_F^{(t)}\) 在 \(M\) 中的主化核维数，\(w_t\) 为 \((U_F/N_{M/F}U_M)^{(t)}\) 的 \(\mathbf F_p\) 维数。两群都被 \(p\) 消去。则
\[
                         b_t-b_{t+1}=w_{t+1}-c_t.                 \tag{1}
\]
以下证明亦适用于一般的驯群正规化循环 \(p\) 次扩张，只要它在惟一野素全分歧、在其他素不分歧，且 \(t+1\) 表示乘以该循环伽罗瓦群的驯字符。

写 \(P=\operatorname{Gal}(M/F)=\langle\sigma\rangle\)。\(C_M\) 的分裂 Hilbert \(p\) 类域对 \(F\) 正规；其中一颗野素的惯性、分解群一致，均同构映到 \(P\)。以此为截面，伽罗瓦群为 \(C_M\rtimes P\)。其最大阿贝尔且野素完全分裂的商为 \(C_M/(\sigma-1)C_M\)。\(F\) 的分裂 Hilbert \(p\) 类域与 \(M\) 线性无交，且合成后属于上述域。由 Artin 互反，前一商与 \(C_F\) 通过理想范数同构。故 \(B=(\sigma-1)C_M\)。

在 \(\mathbf Z_p[P]\) 中对 \(\sigma-1\) 作驯共轭的 \(\tau\) 幂等投影，得 \(X\)。每个驯共轭为 \(\sigma^a-1=(\sigma-1)(1+\cdots+\sigma^{a-1})\)，括号模 \((p,\sigma-1)\) 的值为 \(\tau(\delta)\bmod p\)。故 \(X\) 是 \(\sigma-1\) 乘群环单位，有纯权一，核为 \(C_M^P\)，像为 \(B\)。比较 \(X:C_M^{(t)}\to B^{(t+1)}\) 及理想范数在权 \(t\) 的两个正合列，得
\[
      v_p(|(C_M^P)^{(t)}|)-v_p(|C_F^{(t)}|)=b_t-b_{t+1}.        \tag{2}
\]

强歧义 \(S\)-理想类均来自 \(F\)，因为 \(S\) 外没有分歧。对 \(S\)-分式理想与 \(S\)-主理想的正合列取 \(P\) 不变量，理想置换模的一次上同调为零，故歧义类除强歧义类得到 \(H^1(P,\operatorname{Prin}_S M)\)。再对 \(U_M\to M^\times\to\operatorname{Prin}_S M\) 取上同调、用 Hilbert 90，得到该群为 \(H^2(P,U_M)\to H^2(P,M^\times)\) 的核。在 \(F\) 中每个 \(S\)-单位是元素范数。在 \(S\) 外它是不分歧处的单位范数，在无穷处没有障碍，在惟一野素由互反律补齐，最后应用循环 Hasse 范数定理。

为确定驯权，用 \(\sigma\) 标定 \(H^2(P,U_M)\simeq U_F/NU_M\)。在扩张表示中取 \(\sigma\) 的提升 \(s\)，此同构读 \(s^p\bmod NU_M\)。若 \(\delta\sigma\delta^{-1}=\sigma^a\)，变换后的提升需先取 \(s^{a^{-1}\bmod p}\)，所以所得作用是单位的自然作用再乘 \(\tau^{-1}\)。因而 \((C_M^P)^{(t)}\) 除以底层权 \(t\) 的延拓像，阶恰为 \(p^{w_{t+1}}\)。延拓核阶为 \(p^{c_t}\)。代入 (2) 即证 (1)。[Li–Yu，\(S\) 类的 Chevalley–Gras 公式](https://www.numdam.org/item/10.5802/jtnb.1133/) · [Lemmermeyer，歧义类与强歧义类](https://arxiv.org/abs/1309.1071) · [Milne，类域论及循环 Hasse 范数定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 全部单位缺陷的位置及次数 \(p\) 域的类数

\(C_F\) 只在权 \(\alpha\)，故 \(c_t=0\) 除 \(t=\alpha\)，且 \(c=c_\alpha\in\{0,1,2\}\)。\(F\subsetneq K\) 不含 \(\mu_p\)。由 Dirichlet 的 \(S\)-单位定理，\(U_F\otimes\mathbf Q_p\) 在每个偶权恰一维、在奇权为零。这里惟一野素恰补回普通单位所缺的平凡权。\(\mathbf Z_p[\Delta']\) 半单分解且单位的 \(p\) 挠为零，故 \(w_t=0\) 于奇权，\(w_t\le1\) 于偶权。将 (1) 对全部权相加得 \(\sum_t w_t=c\)。

取
\[
 {\cal D}=\{a\in\{1,\ldots,m\}:w_{\alpha+a}=1\},\qquad b=b_\alpha .
\]
该集包含 \(c\) 个不同的偶数。对 \(1\le n\le m\)，(1) 的完整解为
\[
 b_{\alpha+n}=b+\#\{a\in{\cal D}:a>n\},\qquad
 V:=v_p\big(|C_M|/|C_F|\big)=mb+\sum_{a\in{\cal D}}(a-1).        \tag{3}
\]
特别 \(V\equiv c\bmod2\)。因为 \(2k<m\)，平凡权在 \(n=2k\) 出现，且 \(C_F^{(0)}=0\)。阶素于 \(p\) 的延拓与范数给 \(C_L=C_M^{\Delta'}\)。得到同一 \(M/F\) 数据和确切的次数 \(p\) 域类数公式
\[
 v_p|C_L|
   =\frac{V-\sum_{a\in{\cal D}}(a-1)}{m}
       +\#\{a\in{\cal D}:a>2k\}.                                 \tag{4}
\]
式 (4) 中 \(V\) 属于次数 \(pm\) 域 \(M\) 对次数 \(m\) 域 \(F\) 的相对类数，左边属于 \(L\)。三个域均用野素分裂的类群。

每一缺陷还可在对应的较小域上检验。设 \(D_t=\ker\tau^t,\ F_t=F^{D_t},\ M_t=M^{D_t}\)。则 \([M_t:F_t]=p\)，且 \(M_tF=M\)。在 \(p\) 进完备的单位群上对 \(D_t\) 平均，给 \((NU_M)^{D_t}=N(U_M^{D_t})\)；因子 \(|D_t|\) 与 \(p\) 互素。\(M_t\) 与 \(F\) 在 \(F_t\) 上线性无交，所以右边的范数也就是 \(N_{M_t/F_t}\)。故 \(w_t\) 可由 \(U_{F_t}/N_{M_t/F_t}U_{M_t}\) 的 \(\tau^t\) 分量算出。\(t\) 为偶数时 \(F_t\) 全实。

特别 \(t=0\) 时底域是 \(\mathbf Q\)，上域正是 \(L\)。其惟一野素 \(\mathfrak p_L\) 满足 \(\mathfrak p_L^p=(p)\)，且 \(N\mathfrak p_L=(p)\)。若其理想类阶为 \(s\in\{1,p\}\)，则 \(L\) 的 \(S\)-单位在该素的赋值组成 \(s\mathbf Z\)，从而其范数到 \(\mathbf Q\) 的 \(p\) 赋值组成同一子群。故 \(w_0=1\) 当且仅当 \(\mathfrak p_L\) 非主，等价于 \(2k\in{\cal D}\)。恢复野素类后有同一次数 \(p\) 域的普通类数等式
\[
                 v_p h(L)= b+\#\{a\in{\cal D}:a\ge2k\}.            \tag{4a}
\]
例如在 \(b=0\) 的分支，\(L\) 的普通 \(p\) 类数也至多为 \(p^2\)。

## 3. 来自两条几何首线的主化限制

在 \(N\) 的分裂类群模 \(p\) 中有两个独立的首权 \(1-d\) 长三商。一个是实际三循环点的 \(k_0[x]/x^3\)，另一个是形式三循环插值得到的同型商，\(k_0=\mathbf F_p\)。后者在 \(N=N_1\) 的长度为 \(\min(3,\lceil(d-1)/3\rceil)=3\)，且两首字符可在同一个满射中取独立；底层该权重数恰为二。三层的权均被 \(\Delta[3]\) 固定，故驯延拓降到 \(M\) 后两商仍独立。\(\sigma-1\) 在两商上均为 \(x\) 乘单位，因而其像 \(B\) 在权 \(\alpha+1,\alpha+2\) 都有二维初等阿贝尔商。得
\[
                 b_{\alpha+1}\ge2,\qquad b_{\alpha+2}\ge2.         \tag{5}
\]
[实际和形式首字符的联合满射，第 2 节](FERMAT_TRUE_CYCLIC_TORSION_TOWER_AND_THE_RELATIVE_CLASS_AT_THE_WRAP.md) · [形式根插值](FERMAT_FORMAL_CUBIC_SPECIALIZATION_IN_THE_SMALL_UNIT_FIELDS.md)

若 \(b\ge1\)，则由 \(w_{\alpha+3}=0\) 和 (5)，至少三个位置 \(\alpha+1,\alpha+2,\alpha+3\) 的值达到二，其余位置至少为一。故 \(V\ge m+3\)；若 \(b\ge2\)，则 \(V\ge2m\)。

若 \(b=0\)，(5) 给 \(c=2\) 且 \(w_{\alpha+2}=0\)。于是 \(C_F[p]\) **全部在 \(M\) 中主化**。两条缺失 \(S\)-单位范数的权分别为 \(\alpha+a_1,\alpha+a_2\)，其中
\[
    4\le a_1<a_2\le m,\quad 2\mid a_1,\ 2\mid a_2,\quad
    V=a_1+a_2-2\ge8,\quad v_p|C_L|=\#\{i:a_i>2k\}.              \tag{6}
\]
此时次数 \(p\) 域的整个分裂 \(p\) 类群阶至多 \(p^2\)。所以，若已知 \(V<m+3\)，则 \(V\) 必为至少八的偶数，且 (6) 的主化与两条单位亏损同时成立。反过来，若找到一条未主化的底层 \(p\) 挠类，或找到至少三个缺损的单位权，前者强迫 \(V\ge m+3\)，后者直接排除该谱。这里“单位亏损”是作为全局 \(S\)-单位不能由上层 \(S\)-单位取范数；这些底层单位全都是上层元素的范数。

以上条件给出度 \(p\)、\(m\)、\(pm\) 三个具体域之间的精确计算检验。进一步对相对核取整循环分解，度 \(p\) 域的分裂与普通 \(p\) 类群都是全分歧三次局部环的至多两个循环模的直和。两群的每个不变因子都由相邻两个增广层的范数指数确定；非主野素类在普通群的可除深度由一条整块长度唯一确定。非正规固定域的单位范数下降也可由群环平均及域范数基变换直接复核。[三次局部环、野素深度及相邻范数公式](FERMAT_CUBIC_LOCAL_MODULE_ON_THE_DEGREE_P_CLASS_GROUP.md)

对一般表外指数，尚缺这些固定域上独立的主化或单位范数计算，因而尚无 A、D 的无条件排除。
