# 第二情形的严格下降与圆分域上相对次数 \(p\) 的不分歧群检验

2026 年 12 月 5 日。本稿只处理第二情形。一个实范数比可能在野素有根而在原域无根。下面证明，若它无根，而且其与 \(1\) 之差在野素代表非零幂类，那么一个明确的次数 \(p\) 域上必有指定的非阿贝尔不分歧扩张。第 4 节证明每个实状态都能选到满足后一条件的一对标签。下降始终在同一个实圆分域进行。

## 1. 定理及所用的下降状态

设 \(p\ge7\) 素，\(K=\mathbf Q(\zeta_p), F=K^+\)，\(\lambda=1-\zeta_p,\ \kappa=\lambda\bar\lambda,\ g=(p-1)/2,\ H=\mathbf F_p^\times/\{\pm1\}\)。用 \([\,]\) 记模 \(p\) 次幂的类，用 \([\,]_\lambda\) 表示其在 \(K_\lambda\) 内的类。取实下降状态
\[
 (A^p+B^p)=(\kappa)^{Mp}D^p X^p,\qquad M\ge2 .
\]
\(A,B\in F^\times\) 是野素单位，\(D\) 是分式理想，\(X\) 是非零整理想，二者均与 \(p\) 互素，\((A)/D,(B)/D\) 是互素的整理想。任一整数第二情形反例按 \(p\mid Z\) 重排后给出一个这样的状态。置
\[
 t_s=(1-\zeta_p^s)(1-\zeta_p^{-s}),\quad x_s=1/t_s,\quad
 n_s=x_s(A+B)^2-AB,\quad u=n_a/n_b,\quad \delta=[u-1]_\lambda
\]
其中 \(a,b\in H\) 不同。已有理想分解给出 \(X=J_0\prod_{s\in H}J_s\)，各因子互素，所有 \(J_s\ (s\ne0)\) 非单位，且
\[
 (u)=(J_a/J_b)^p,\qquad
 (u-1)=(\kappa)^{(2M-1)p}(J_0^2/J_b)^p.                  \tag{1}
\]
\(u\) 在 \(K_\lambda\) 有根。若 \(u\in K^{\times p}\)，其唯一实根 \(r\) 属于 \(F\)（亦可用二次域范数和 \(2\) 模 \(p\) 可逆），后继为 \((r,-1,J_b^{-1},J_0^2,2M-1)\)。所以不同素理想支撑数 \(\#\mathrm{Supp}(X)\) 严格减少。[理想分解及支撑下降](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

**定理。** 若 \(\delta\ne0\)，令 \(P=K(\sqrt[p]{u-1})\)。下列两条至少有一条成立。

1. \(u\) 在 \(F\) 有 \(p\) 次根，且由式 (1) 得到严格下降。
2. \(P\) 存在伽罗瓦群为 \(\mathrm{UT}_3(\mathbf F_p)\) 的处处不分歧扩张，所有 \(p\) 上素在其中完全分裂。这里 \(\mathrm{UT}_3\) 是三阶上单位三角矩阵群，阶为 \(p^3\)。

此外，若状态来自整数，第二条中的 \(P\) 可以换为只依赖 \(p,a,b\) 的 \(P_{ab}\)，其定义见式 (6)。无需预先求出任何类数。

## 2. 将全部野分支压到同一条局部直线

假设 \(u\notin K^{\times p}\)。写 \(L=K(r)\)，\(r^p=u\)，取 \(\sigma r=\zeta_p r\)。由式 (1)，\(L/K\) 在 \(p\) 外不分歧，在 \(\lambda\) 完全分裂。取 \(K_\lambda\) 中靠近 \(1\) 的根 \(d\)，归一化 \(v_\lambda(\lambda)=1\)。深单位群上用对数或 Hensel 引理给出
\[
 v_\lambda(d-1)=2(2M-1)p-(p-1)=(4M-3)p+1.
\]
用 \(r=d\zeta_p^s\) 编号全部野分支，\(\sigma\) 使标签加一。另任选 \(i\ne j\) 于 \(H\)，定义
\[
 R=\frac{(r-\zeta_p^i)(r-\zeta_p^{-i})/t_i}
          {(r-\zeta_p^j)(r-\zeta_p^{-j})/t_j},\qquad
 h(s)=\mathbf1_{s=\pm i}-\mathbf1_{s=\pm j}.
\]
所有 \(p\) 外的赋值 \(v(R)\) 都被 \(p\) 整除。若 \(v(r)\ne0\)，各线性因子赋值相同。若 \(v(r)=0\)，各 \(\zeta_p^s\) 的约化互异，至多一个因子有正赋值；全部因子乘积是 \(u-1\)，可用式 (1)。

令 \(\eta_s=\zeta_p^{(1-s)/2}(1-\zeta_p^s)/(1-\zeta_p)\)（指数按模 \(p\) 取），\(\epsilon_0=p/\kappa^g\)。在全局实单位的模 \(p\) 次幂空间中定义
\[
 c(s)=[\eta_s]\ (s\ne0),\qquad c(0)=-[\epsilon_0].
\]
由 \(\eta_{-s}=-\eta_s\) 及 \(\epsilon_0=\prod_{s\in H}\eta_s^2\)，函数 \(c\) 为偶函数且其值之和为零。将其在 \(\mathbf F_p\) 上插值成次数至多 \(p-1\) 的向量值多项式，最高次系数等于其值之和的相反数，因此 \(\deg c\le p-3\)。设
\[
 b(s)=c(i+s)+c(i-s)-c(j+s)-c(j-s)-2c(i)+2c(j).
\]
偶性允许写成 \(c(s+i)+c(s-i)-c(s+j)-c(s-j)\) 加常数，两个最高次项消去，故 \(\deg b\le p-5\)。全部局部类满足
\[
 [R]_s=\operatorname{loc}_\lambda b(s)+h(s)\delta .       \tag{2}
\]
普通分支来自把 \(r\) 换为 \(\zeta_p^s\) 后的圆分单位比。当 \(s=i\) 时 \(c(0)\) 给出因子 \(\epsilon_0^{-1}\)，其余因子给出 \(\eta_{2i}/(\eta_i^2 L_{j,i})\)，其中 \(L_{j,i}=\eta_{j-i}\eta_{j+i}/\eta_j^2\)。唯一接近零的因子用 \(d-1\sim (u-1)/p\) 消去（\(\sim\) 表示比为局部 \(p\) 次幂）。分支 \(s=-i,\pm j\) 由偶性及交换分子分母得到，\(s=0\) 两项都为零。完整相位与单位公式见[全分支公式，第 1 节](FIXED_CIRCULAR_SATURATION_AND_FIRST_SUCCESSOR.md)。

写 \(D_\sigma=\sigma-1\)，其作用于元素时采用乘法群环记法。在分支函数上相应算子为 \(\Delta f(s)=f(s+1)-f(s)\)。取 \(k=p-5\ge2\)，选实圆分单位 \(\gamma\) 代表常数类 \(\Delta^k b(0)\)，置 \(\alpha=R^{D_\sigma^k}/\gamma\)。由次数界，\(\Delta^k b(s)\) 等于同一常数。故
\[
 [\alpha]_s=(\Delta^k h)(s)\delta\quad\text{对全部 }s.   \tag{3}
\]
这一步只除以一个全局单位。原来的 \(R\) 在普通分支可有多条野分歧方向。

## 3. 全局保留下来的三维模与非阿贝尔扩张

在 \(L^\times/L^{\times p}\) 取 \(w=[r-1]\)。直接将四个线性因子写成共轭，有
\[
 [R]=[t_j/t_i]+(\sigma^i+\sigma^{-i}-\sigma^j-\sigma^{-j})w .
\]
在 \(\mathbf F_p[C_p]=\mathbf F_p[D_\sigma]/(D_\sigma^p)\) 中，括号等于 \(D_\sigma^2 b_1(D_\sigma)\)，且 \(b_1(0)=i^2-j^2\ne0\)。再由 \(D_\sigma^{p-1}=\sum_{s=0}^{p-1}\sigma^s\) 得 \(D_\sigma^{p-1}w=[u-1]\)。该类在 \(L\) 非零，因为 \(\lambda\) 在 \(L/K\) 全分裂而 \(\delta\ne0\)。因此
\[
 D_\sigma^2[\alpha]=(i^2-j^2)[u-1]\ne0,\qquad
 D_\sigma^3[\alpha]=0.                                   \tag{4}
\]
特别地 \([\alpha]\) 的共轭张成一个长度三的循环模。首式中 \(D_\sigma\) 消去来自 \(K\) 的常数；第二式使用 \(D_\sigma^p=0\)。

令 \(N=L(\sqrt[p]{\sigma^s\alpha}:s\in\mathbf F_p)\)。由 Kummer 对应，\(N/K\) 正规，\(V=\mathrm{Gal}(N/L)\cong \mathbf F_p^3\)，商生成元在其上的作用是对偶的单一三阶幺幂 Jordan 块。此群扩张分裂：\(\mathrm N_{L/K}\alpha=\gamma^{-p}\)，因为 \(k\ge1\)。取 \(\sigma\) 的任一提升 \(z\) 和 \(y^p=\alpha\)。乘积 \(\prod_{s=0}^{p-1}z^sy\) 属于 \(\gamma^{-1}\mu_p\subset K\)，从而 \(z^p y=y\)。同理 \(z^p\) 固定其共轭根和 \(L\)，故每一提升均有阶 \(p\)。于是
\[
 G=\mathrm{Gal}(N/K)= V\rtimes C_p,\qquad
 G'=(z-1)V,\qquad N^{G'}=L(\sqrt[p]{u-1}).               \tag{5}
\]
最后一个等式由 (4) 得到包含关系；右侧次数为 \(p^2\)，因为 \(L\) 在 \(\lambda\) 分裂而 \(\delta\ne0\)。[Kummer 对应，Milne《Fields and Galois Theory》](https://www.jmilne.org/math/CourseNotes/FT.pdf)

任取在 \(\lambda\) 有幂类直线 \(\mathbf F_p\delta\) 且在 \(p\) 外不分歧的次数 \(p\) 循环 Kummer 域 \(P'/K\)。\(P\) 本身满足这一条件。其野处分歧指数为 \(p\)：一个非平凡的实局部幂类开根给出次数 \(p\) 局部扩张；复共轭能提升且反演其循环群，而在不分歧扩张上，剩余域的自同构彼此交换，反演不可能。对于 \(P'\) 同理，因两者野完备化相同。由 (3)，\(NP'/P'\) 的全部野素完全分裂；前述赋值检验及 \(\gamma\) 是单位说明其余有限素不分歧。各域全虚。

若 \(P'\subset N\)，则 \(P'\ne L\)。\(\mathrm{Gal}(N/P')\cap V\) 含 \(G'\) 且维数为二，恰等于 \((z-1)V\)。取固定 \(P'\) 且投影到 \(\mathrm{Gal}(L/K)\) 生成元的提升，它在此二维空间上按长度二的块作用且阶为 \(p\)。故 \(\mathrm{Gal}(N/P')\cong \mathrm{UT}_3(\mathbf F_p)\)。若 \(P'\not\subset N\)，则 \(P'\cap N=K\)，\(\mathrm{Gal}(NP'/P')\cong G\)；除去 \(V\) 中的一维固定子空间，得到同一 \(\mathrm{UT}_3\) 商。一个群为该商的子扩张即所求。对 \(P'=P\)，式 (4) 已保证 \(P\subset N\)。

## 4. 从整数起点到任意最小实态

整数起点取
\[
 c_{ab}=\frac{\eta_{b-a}\eta_{b+a}}{\eta_a^2\eta_b^2},\qquad
 \Omega_{ab}=c_{ab}/\epsilon_0^2,\qquad
 P_{ab}=K(\sqrt[p]{\Omega_{ab}}).                         \tag{6}
\]
整数理想分解给 \(\delta=[\Omega_{ab}]_\lambda\)。其四阶对数分量为 \(a^2b^2/240\)（取 \((p-1)\) 次幂后的单位归一化），故对 \(p\ge7\) 非零。它是实单位，故 \(P_{ab}\) 满足第 3 节对 \(P'\) 的全部条件。[整数起点的单位公式，第 5 节](FIXED_CIRCULAR_SATURATION_AND_FIRST_SUCCESSOR.md)

任意实态未必满足这个整数起点公式。不过，固定 \(b\)，由 \(u_{ab}-1=(A+B)^2(x_a-x_b)/n_b\) 及 \(x_a-x_b=\kappa^{-1}c_{ab}\)（符号在幂类中无影响），有
\[
 [u_{ab}-1]_\lambda-[u_{a'b}-1]_\lambda
       =[\Omega_{ab}/\Omega_{a'b}]_\lambda .              \tag{7}
\]
若 \(a,a',b\) 在 \(H\) 两两不同，右侧四阶分量为 \(b^2(a^2-a'^2)/240\ne0\)。因此对固定 \(b\) 至多一个其他标签使 \(\delta=0\)。特别地，\(b=1\) 时在 \(a=2,3\) 中总可用一个。这里的四阶检验仅用于辨别圆分单位的幂类，未向后继搬用整数分解。

对固定 \(p\)，所有用于最小实态的 \(P\) 也落在一个与状态无关的有限族内。确切地取
\[
 S_F=\{v\in F^\times:\operatorname{ord}_{\mathfrak q}(v)\equiv0
        \pmod p\text{ 对每个有限素 }\mathfrak q\}/F^{\times p}.
\]
由 (1)，\(u-1\) 给出其中的类。取主理想的 \(p\) 次理想根，得到正合列
\[
 1\longrightarrow\mathcal O_F^\times/\mathcal O_F^{\times p}
 \longrightarrow S_F\longrightarrow\mathrm{Cl}(F)[p]\longrightarrow1.
\]
末项的满性由取任一 \(p\) 挠理想类的代表并主化其 \(p\) 次幂得到。故只须考察 \(S_F\) 中野局部化非零的射影直线所给的有限族 \(K(\sqrt[p]v)\)。

**严格下降的充分条件。** 若对此指数 \(p\)，该族的每个域都没有野素完全分裂的处处不分歧 \(\mathrm{UT}_3(\mathbf F_p)\) 扩张，则第二情形矛盾。证明是取 \(\#\mathrm{Supp}(X)\) 最小的实态，按 (7) 选对，应用定理得到 (1) 的严格后继。更有针对性的检验只需对每个最小态找到一对符合此排除条件。若给定域中令野素完全分裂的不分歧阿贝尔 \(p\) 类群商是循环群，便已足以排除 \(\mathrm{UT}_3\)，因为其阿贝尔化为 \(C_p^2\)。一般指数上，这个类群或其非阿贝尔塔是否排除**实际出现**的商，仍待由圆分算术或原坐标的附加关系证明。

## 5. 在实根生成的域上，开根失败强制一个新的普通理想类群方向

仍设 \(\delta\ne0\)，取实根生成的域
\[
 T=F(\sqrt[p]{u-1})\subset\mathbf R .
\]
设 \(C_p^{\mathrm{sp}}(E)\) 表示把 \(E\) 中全部 \(p\) 上素的理想类除去后，普通理想类群的 \(p\) 部分；记 \(d_p(C)=\dim_{\mathbf F_p}(C/pC)\)。则有更直接的必要条件
\[
 u\notin F^{\times p}\quad\Longrightarrow\quad
 d_p C_p^{\mathrm{sp}}(T)\ \ge\ d_p \mathrm{Cl}(F)+1 .       \tag{8}
\]
这里 \(d_p\mathrm{Cl}(F)\) 指整个普通类群的 \(p\) 秩。\(T/F\) 次数 \(p\)，其正规闭包正是二面体扩张 \(P/F\)。\(T\) 的选定嵌入是实嵌入；每个 \(F\) 的实嵌入上只有一个实根。

**证明。** 在 \(\mathbf C\) 中选实根 \(r^p=u\)，以 \(c\) 表示复共轭。它固定 \(R,\gamma\)，而 \(c\sigma c^{-1}=\sigma^{-1}\) 于 \(L\)。由于 \(k=p-5\) 为偶数，\((\sigma^{-1}-1)^k=\sigma^{-k}(\sigma-1)^k\)，所以 \(c\alpha=\sigma^{-k}\alpha\)。于是 \(c\) 保持 \(N\)，\(N/F\) 正规，且 \(c\) 固定 \(T\)。写 \(H_0=\mathrm{Gal}(N/P)\)；由 (5) 及第 3 节，\(H_0\cap V=G'=(z-1)V\)，
\[
 [H_0,H_0]=[G,G']=(z-1)^2V .
\]
在 \(G/G'\) 上，\(c\) 是负恒等，因为它分别反演两个实根式 \(u,u-1\) 的 Kummer 群。在 \(G'/[G,G']\) 上它是恒等：模三重交换子，交换子是两变量双线性映射，而两个变量都变号。因而 \(H_0/[H_0,H_0]\) 上有一条正号线 \(G'/[G,G']\)，商线 \(H_0/G'\) 带负号。\(p\) 为奇数给出正负直和分解。将负号线及 \(c\) 映到恒等，得到 \(\mathrm{Gal}(N/T)=H_0\rtimes\langle c\rangle\) 的阶 \(p\) 商。记相应的循环扩张为 \(Y/T\)。

\(N/P\) 处处不分歧且全部野素分裂。因 \([P:T]=2\)，\(N/T\) 各有限处的惯性群阶至多为二，\(p\) 上的分解群阶亦至多为二。故 \(Y/T\) 处处不分歧且全部 \(p\) 上素分裂。实处在奇次伽罗瓦扩张中也不分歧。

再证所得字符独立于全部来自 \(F\) 的类群字符。\(\mathrm{Gal}(N/F)=G\rtimes\langle c\rangle\) 没有阶 \(p\) 商，因为 \(G/G'\) 全为负号。令 \(B/F\) 是普通类域中最大的初等阿贝尔 \(p\) 子扩张，则 \(N\cap B=F\)，否则交域将含循环 \(p\) 次子域。\(F\) 的唯一野素由 \(\kappa\) 生成，故它在 \(B/F\) 全分裂。由线性无关性，\(\mathrm{Gal}(TB/T)=\mathrm{Gal}(B/F)\) 且 \(N\cap TB=T\)（在 \(NB/F\) 的直积群中取不动域即可）。所以 \(Y/T\) 与 \(TB/T\) 给出 \(1+d_p\mathrm{Cl}(F)\) 个独立的不分歧字符，全部在野素平凡。类域互反给出 (8)。

因此，若一个最小态有一对 \(\delta\ne0\) 且其 \(T\) 满足 \(d_p C_p^{\mathrm{sp}}(T)\le d_p\mathrm{Cl}(F)\)，原固定域就有严格后继。式 (7) 保证每个最小态都有可测试的对。证明一般矛盾所需的是对同一状态中至少一对取得这个上界，或排除第 3 节带指定首层的非阿贝尔扩张。有限性本身不给出该上界。

## 6. 同一状态的 \(p\) 个检验域与下降后继的素支撑

可同时利用两个原状态数据。对每个 \(j\in\mathbf F_p\) 取整数代表并置
\[
 v_j=(u-1)u^j,\qquad P_j=K(\sqrt[p]{v_j}),\qquad
 T_j=F(\sqrt[p]{v_j})\subset\mathbf R,\qquad
 S=\{\mathfrak p_F\mid p\}\cup\mathrm{Supp}(J_0).
\]
改变代表只乘以已有元素的 \(p\) 次幂。用 \(C_S(E)\) 表示 \(E\) 的普通类群除去全部位于 \(S\) 上方的素理想类。若 \(\delta\ne0\) 且 \(u\notin F^{\times p}\)，则各 \(T_j/F\) 两两不同，并同时满足
\[
             \min_{j\in\mathbf F_p}d_p C_S(T_j)
                     \ \ge\ d_p C_S(F)+1 .                     \tag{9}
\]
这一形式允许直接用后继支撑来检验失败。计算单个域便可能排除一对标签。用于 (9) 的 \(p\) 个新字符分别属于不同底域。

先在 \(\mathfrak q\mid J_0\) 验证局部条件。由互素性和 (1)，\(v_{\mathfrak q}(u)=0,\ v_{\mathfrak q}(u-1)>0\)，而 \(\mathfrak q\nmid p\)。每个 \(\mathfrak l\mid\mathfrak q\) 的 \(K_{\mathfrak l}\) 都有 \(d^p=u,\ d\equiv1\bmod\mathfrak l\)，故 \(L/K\) 在这里分裂。式 (2) 在此处原样成立，只须把 \(\delta\) 换成 \([u-1]_{\mathfrak l}\)。具体地，非奇异线性因子以 \(r=d\zeta^s\) 或 \(\zeta^s\) 代入，相比为主单位，必是 \(p\) 次幂。在奇异分支用
\[
 \frac{u-1}{p(d-1)}=\frac{1+d+\cdots+d^{p-1}}p\equiv1\bmod\mathfrak l .
\]
各 \(t_i,\eta_i\) 是当地单位，剩下的圆分相位如式 (2) 只差一个显式 \(p\) 次幂。于是式 (3) 的共轭类在当地也都属于 \(\mathbf F_p[u-1]_{\mathfrak l}\)。不论该线是否为零，各 \(P_j\) 都使它消失，因为 \([u]_{\mathfrak l}=0\)。在 \(\lambda\) 同理。因此 \(N/P_j\) 在全部 \(S\) 上方素处完全分裂。

由 (5)，各 \(P_j\) 正是 \(N^{G'}/K\) 中除 \(L\) 外的 \(p\) 个次数 \(p\) 子域。其在 \(\lambda\) 上的局部幂类均为 \(\delta\)，故 \(P_j\ne L\)，相应的 \(\mathrm{Gal}(N/P_j)\) 全为 \(\mathrm{UT}_3(\mathbf F_p)\)。因为 \(P_j=KT_j\)，各 \(T_j\) 也互不相同。第 5 节的证明对每个 \(P_j,T_j\) 成立：\(\mathrm{Gal}(N/P_j)\cap V=G'\)，其交换子子群仍为 \((z-1)^2V\)，正号线给出一条新的不分歧循环扩张。上段的完全分裂及 \([P_j:T_j]=2\) 保证该扩张在所有 \(S\) 上方素处分裂。取 \(F\) 中由 \(C_S(F)/p\) 对应的初等阿贝尔类域再用同一交域论证，便得 (9)。

这把下一步缩成一个针对实际状态的问题：若每个可达的最小态都有 \(a,b,j\) 使 (7) 检出 \(\delta\ne0\)，且 \(d_p C_S(T_j)\le d_p C_S(F)\)，便能严格下降。\(S\) 中的非野素正是 \(X'=J_0^2\) 的支撑，须使用它们在这些特定域内的理想类；素因子数本身不能给出所需上界。

## 7. 两个理想范数的共同检验中恰有一个额外维数

记 \(w=u-1,\ s^p=w\)，取实根 \(s\)。设 \(E_0=F(r,s)\)，\(M_0=KE_0=N^{G'}\)，\(Z=[G,G']\)。为免遗漏在上层自动分裂的素，另取
\[
 S_{\rm lin}=\{\mathfrak p_F\mid p\}\ \cup\
    \{\mathfrak q\mid J_0:w\in F_{\mathfrak q}^{\times p}\}.
\]
设 \(X_S(E)=\mathrm{Hom}(C_S(E),\mathbf F_p)\)，以类域互反视为不分歧加法字符。对任意不同的 \(j,k\in\mathbf F_p\)，在 \(X_S(E_0)\) 中有下列**必要等式**，条件仍是 \(\delta\ne0\) 且 \(u\notin F^{\times p}\)：
\[
 \dim\big(\operatorname{res}_{E_0/T_j}X_S(T_j)
       \cap\operatorname{res}_{E_0/T_k}X_S(T_k)\big)
        =d_p C_{S_{\rm lin}}(F)+1 .                         \tag{10}
\]
把左侧改为全部 \(p\) 个像的交，所得子空间相同。

**先构造共同字符。** 取 \(Y=N^{Z\rtimes\langle c\rangle}\)，则 \(Y/E_0\) 循环且次数 \(p\)，因为 \(G'/Z\) 阶为 \(p\) 且复共轭作用平凡。第 5、6 节对 \(T_j\) 构造的正号字符限制到 \(E_0\) 时，在 \(\mathrm{Gal}(N/E_0)=G'\rtimes\langle c\rangle\) 上的核恰为 \(Z\rtimes\langle c\rangle\)。故适当乘以非零常数后，对每个 \(j\) 都得到同一个字符 \(\psi\)，对应 \(Y/E_0\)。\(N/F\) 没有循环 \(p\) 次子域，因此 \(\psi\) 独立于从 \(F\) 提升的不分歧字符。

**上界。** \(M_0/F\) 的群为 \(A\rtimes\langle c\rangle\)，其中 \(A=\mathrm{Gal}(M_0/K)\cong C_p^2\)，\(c\) 在 \(A\) 上为负恒等。任取左侧交中的 \(\chi\)，把它提升到 \(M_0\) 得 \(\tilde\chi\)。二次扩张 \(M_0/E_0\) 上的这个限制是单射。由于 \(\chi\) 来自 \(T_j\)，\(\tilde\chi\) 在共轭下受 \(\mathrm{Gal}(M_0/P_j)\) 固定；\(k\) 同理。这两条不同的直线生成 \(A\)，而 \(c\) 也固定 \(\tilde\chi\)。于是 \(\tilde\chi\) 的核在 \(F\) 的绝对伽罗瓦群中正规。对 \(x,y\in A\) 任取在 \(K\) 的绝对伽罗瓦群中的提升 \(\hat x,\hat y\)，定义
\[
 B_\chi(x,y)=\tilde\chi([\hat x,\hat y]).
\]
因为 \(A\) 交换，该交换子属于 \(M_0\) 的绝对伽罗瓦群；因为 \(\tilde\chi\) 对 \(A\) 不变，改变提升不改变其值。于是 \(B_\chi\) 对 \(x,y\) 是交替双线性的，对 \(\chi\) 线性。其目标 \(\mathrm{Hom}(\bigwedge^2 A,\mathbf F_p)\) 恰为一维。

若 \(\chi\ne0\) 且 \(B_\chi=0\)，\(\tilde\chi\) 给出的扩张 \(D/M_0\) 在 \(K\) 上的群 \(\widetilde A\) 是阿贝尔群，核 \(U=\mathrm{Gal}(D/M_0)\) 阶为 \(p\)。用 \(c\) 的正负幂等元在这个有限奇阶阿贝尔群上分解。因 \(c\) 在商 \(A\) 上反演、在 \(U\) 上平凡，\(\widetilde A^+=U\)，从而 \(\mathrm{Gal}(D/F)=\widetilde A\rtimes\langle c\rangle\) 有一个正号循环 \(p\) 商，给出延拓 \(\tilde\chi\) 的 \(F\) 字符 \(\theta\)。二次限制的单射性保证 \(\chi=\operatorname{res}_{E_0/F}\theta\)。反向，从 \(F\) 来的字符均消去交换子。

**底域字符可在哪些素上非零。** \(M_0/F\) 在 \(p\) 外不分歧，因为 \(L/K,P/K\) 都在 \(p\) 外不分歧，\(K/F\) 亦如此。因此 \(\tilde\chi\) 不分歧使 \(\theta\) 在 \(p\) 外也不分歧。在野处 \(L/K\) 全分裂，\(P/K\) 局部全分歧，所以 \(M_0\) 的完备化在 \(F_{\mathfrak p_F}\) 上是阶 \(2p\) 的二面体扩张，群没有 \(p\) 阶循环商。因 \(\tilde\chi\) 在这里平凡，\(\theta\) 也平凡。

在 \(\mathfrak q\mid J_0\) 处，\(u\) 在 \(F_{\mathfrak q}\) 有 \(p\) 次根。若 \(w\) 也有根，则 \(E_0\) 有一个一次完成：独立性给 \([E_0:F]=p^2\)，两条独立的根方程可同时取各自的当地根。因此这些 \(\mathfrak q\) 上 \(\theta\) 必为零。若 \(w\) 没有根，其赋值是 \(p\) 的倍数，当地剩余特征异于 \(p\)，剩余单位必为非幂。此时剩余域含 \(\mu_p\)，每个 \(T_j\) 在当地只有一个完成，且为不分歧 \(p\) 次扩张。任何 \(F\) 上的不分歧模 \(p\) 字符拉回该完成都会消失。于是上述线性映射的核恰为 \(\operatorname{res}_{E_0/F}X_{S_{\rm lin}}(F)\)。这次限制也单射，因为 \(M_0/F\) 没有阶 \(p\) 的循环商。

因此同底域字符相比至多多一维；共同字符 \(\psi\) 使上界取到。证明同时给出它在所有两两交与全交中的唯一性，均按底域字符取商。利用类域互反，置 \(V(E)=C_S(E)/p C_S(E)\)。式 (10) 的左侧也等于
\[
 \dim_{\mathbf F_p}
 \frac{V(E_0)}{
  \ker(\overline{\mathrm N}_{E_0/T_j})+
  \ker(\overline{\mathrm N}_{E_0/T_k})}.                       \tag{11}
\]
这里的映射是普通理想范数在 \(V\) 上的诱导映射。理由是限制字符对偶于理想范数，单个像就是相应核的零化子。[Milne《Class Field Theory》，第五章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

由此得到一个无需枚举各标签域的检验。固定 \(j=0,\ k=1\)；若对某个补数非幂的实际标签对，能用状态的标记理想证明 (11) 的维数至多为 \(d_p C_{S_{\rm lin}}(F)\)，则该对必在原域开根。当前的理想分解已经给出 \(S\) 和两条范数映射，仍缺使这个上界成立的全局关系。

## 8. 把分子、分母及差的三个根理想同时放进范数检验

取
\[
 S_*=\{\mathfrak p_F\mid p\}\cup\mathrm{Supp}(J_0J_aJ_b),\qquad
 S_{*,{\rm lin}}=\{\mathfrak p_F\mid p\}\cup
 \{\mathfrak q\mid J_0J_aJ_b : u,w\in F_{\mathfrak q}^{\times p}\}.
\]
仍设 \(\delta\ne0\) 且原域开根失败。则 (10)–(11) 在以 \(S_*,S_{*,{\rm lin}}\) 代替原来两集合时，对不同的 \(j,k\notin\{0,-1\}\) 全部成立。特别可固定 \(j=1,k=2\)。这三个理想正是式 (1) 中决定 \(u\) 及 \(u-1\) 全部非野零极点的根理想。

**证明。** 在 (4) 的模基 \([\alpha],D_\sigma[\alpha],D_\sigma^2[\alpha]\) 上用 Kummer 对偶，\(Z=(\sigma-1)^2 V\) 的零化子恰是后两个向量的张成空间（对偶中的算子是 \(\sigma^{-1}-1\)，与 \(D_\sigma\) 相差单位因子）。因 \(D_\sigma^2[\alpha]\) 与 \([w]\) 成非零比例，故
\[
 N^Z=M_0(\sqrt[p]{\alpha^{D_\sigma}}),\qquad
             \alpha^{D_\sigma}=R^{D_\sigma^{p-4}} .
\]
取 \(\mathfrak q\mid J_aJ_b\)，在 \(L\) 的任一上素，式 (1) 使 \(v(r)>0\) 或 \(v(r)<0\)。前一种情形，\(R/(t_{j'}/t_{i'})\) 的剩余为 \(1\)，此处 \(i',j'\) 是构造 \(R\) 时的第二对标签。后一种情形将分子分母同除以 \(r^2\)，所得剩余仍是 \(1\)。将 \(r\) 换成 \(\zeta^s r\) 结论相同。因而 \(R\) 的任一共轭都等于同一个当地单位乘主单位；取任一正阶差分后常数消失。在剩余特征异于 \(p\) 的这些完备化中，主单位均为 \(p\) 次方。这就证明 \(N^Z/M_0\) 在上述全部素处完全分裂。

在 \(\mathfrak q\mid J_a\) 时，\(w=u-1\) 是 \(-1\) 乘主单位；在 \(\mathfrak q\mid J_b\) 时，\(w/u=1-1/u\) 是主单位。因此在 \(K\) 的相应完备化中，\(v_m=w u^m\) 的幂类分别等于 \(m[u]\)、\((m+1)[u]\)。若 \(m\ne0,-1\)，\(P_m\) 在当地已经包含全部 \(M_0\) 的根，\(M_0/P_m\) 在这些素上全分裂。于是 \(N^Z/P_m\) 也全分裂。第 6 节的正号循环扩张 \(Y_m/T_m\) 包含于 \(N^Z\)，因为 \(\mathrm{Gal}(N/P_m)'=Z\)。\([P_m:T_m]=2\) 又保证 \(Y_m/T_m\) 的这些素全分裂。第 6 节已经处理野素和 \(J_0\)。因此共同字符 \(\psi\) 仍属于这些 \(m\) 的全部限制像。

对新标记的素，\(u,w\) 同时为当地幂时 \(E_0\) 有一次完成。若其中一个不是，则当地只有一条非零幂类直线；由上段的两个标量公式，每个允许的 \(v_m\) 都张成此线。其赋值是 \(p\) 的倍数，故在这个 \(F_{\mathfrak q}\) 上生成不分歧 \(p\) 次完成，正如第 7 节。于是交换子映射的核恰由 \(X_{S_{*,{\rm lin}}}(F)\) 拉回。上界和下界再次相等，得证。

特别地，可将 \(S_*\) 上所有素类先从普通类群除掉，才比较两条范数的核。要取得普遍下降，还须证明对某一实际标签对，所得两核之和的余维至多为 \(d_p C_{S_{*,{\rm lin}}}(F)\)。上述定理给出了开根失败时恰相差的一维及其全部指定分裂素；一般情形下，对剩余理想类的生成关系仍未确定。
