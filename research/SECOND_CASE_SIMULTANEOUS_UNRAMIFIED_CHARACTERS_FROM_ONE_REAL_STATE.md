# 第二情形同一最小实态在共同实根域中强制的类群秩

设 \(p\ge7,\ K=\mathbf Q(\zeta_p),\ F=K^+,\ g=(p-1)/2\)，\(i(p)\) 是 \(2\le2m\le p-3\) 间满足 \(p\mid\operatorname{num}(B_{2m})\) 的指标数。沿用固定域实下降的规范态，固定标签 \(b\in\mathbf F_p^\times/\{\pm1\}\)。对 \(a\ne b\) 置 \(u_a=n_a/n_b,\ w_a=u_a-1,\ \delta_a=[w_a]_\lambda\)，幂类均模 \(p\) 次幂。用 \(C_S(D)\) 表示数域 \(D\) 的普通类群除去所有位于 \(S\) 上方的素类，\(d_p\) 表示模 \(p\) 维数。

**定理【本稿推导】。** 设这个状态没有任何一对 \(n_a/n_b\) 在 \(F\) 中开出 \(p\) 次根。记
\[
 d_0=g-2-i(p),\qquad S=\{\mathfrak p_F\mid p\}\cup\mathrm{Supp}(J_0J_b).
\]
则对每个 \(1\le d\le d_0\)，可选实际标签集 \(I\)，\(|I|=d\)，使得对任意 \(m_a\in\mathbf F_p\setminus\{0,-1\}\)，取所有根为实根时，数域
\[
 T=F\!\left(\sqrt[p]{w_a u_a^{m_a}}:a\in I\right)
\]
都满足
\[
                [T:F]=p^d,\qquad
                d_p C_S(T)\ \ge\ d_p C_S(F)+d.                  \tag{1}
\]
因此，如果这个状态的一组相应域违反 (1)，便有一对实际范数比在原域开根，从而严格下降。一般指数下尚缺这种类群上界。[单标签的严格下降、正号字符与支撑分裂，第 3、5、8 节](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)

## 1. 在野处分离补数

所有 \([u_a]_\lambda=0\)。又有 \(w_a=(A+B)^2(x_a-x_b)/n_b\)。令 \(\eta_j=\zeta_p^{(1-j)/2}(1-\zeta_p^j)/(1-\zeta_p)\)，并写 \(c_{ab}=\eta_{b-a}\eta_{b+a}/(\eta_a^2\eta_b^2)\)。因为 \(x_a-x_b=\kappa^{-1}c_{ab}\)，对任意固定 \(a_0\ne b\) 有
\[
                \delta_a-\delta_{a_0}=[c_{ab}/c_{a_0b}]_\lambda .
\]
以下证明这些差的秩至少为 \(d_0\)，故可选 \(d\) 个原始的 \(\delta_a\) 线性无关。

取 \(z=\zeta_p-1\)，以截断 \(\log(1+z)\) 至 \(p-2\) 次的多项式作局部参数 \(W\)。其线性项是 \(z\)，而 \(K_\lambda\) 的整数环模 \(z^{p-1}\) 是 \(\mathbf F_p[z]/(z^{p-1})\)。对单位先除以其剩余的 Teichmüller 提升，再取同样意义下的截断对数。此映射可加且消去单位的 \(p\) 次幂。对 \(4\le 2m\le p-3\)，\(\eta_j\) 的第 \(2m\) 阶对数系数为
\[
        L_m(j^{2m}-1),\qquad L_m=\frac{B_{2m}}{2m(2m)!}.
\]
事实上 \(\zeta_p^j=\exp(jW)\bmod W^{p-1}\)，正负相位由 \(\zeta_p^{(1-j)/2}\) 相消。将分子分母各提出一次因子并除去剩余常数后，所得截断式为 \(\big(\sinh(jW/2)/(jW/2)\big)/\big(\sinh(W/2)/(W/2)\big)\)。\(\log(\sinh(X/2)/(X/2))\) 的系数由其导数 \(\tfrac12\coth(X/2)-1/X\) 展开即得。所有用到的阶乘和指标均与 \(p\) 互素；计算到 \(W^{p-3}\) 只须指数级数到 \(W^{p-2}\)。这是幂零商环里的截断恒等式。[野局部有限展开及参数](SECOND_CASE_JOINT_WILD_INERTIA_TEST_FOR_AN_ACTUAL_NORM_COLLISION.md)

记 \(X=a^2,\ B=b^2\)。上述函子在 \(c_{ab}\) 上，除去与 \(a\) 无关的常数后，给出 \(L_m f_m(X)\)，其中
\[
 f_m(X)=2\sum_{q=1}^{m-1}\binom{2m}{2q}X^q B^{m-q}.
\]
每个正则指标 \(2m\in[4,p-3]\) 给出一个 \(L_m\ne0\) 的行。\(f_m\) 的次数为 \(m-1\)，首项系数为 \(2\binom{2m}{2}B\ne0\)。不同的这些 \(f_m\) 与常数一线性无关，而所需最大次数为 \(g-2\)。去掉 \(b\) 后仍有 \(g-1\) 个不同的 \(X\)，所以在这些点求值保持独立；再减去 \(a_0\) 列只消去常数行。正则行数为 \(g-2-i(p)\)，证明所需秩界。

## 2. 把不同标签的字符限制到共同域

令 \(U_a=[u_a],W_a=[w_a]\in K^\times/K^{\times p}\)，\(I\) 取如上。由于 \(\lambda\) 处 \(U_a\) 全为零且 \(\delta_a\) 独立，\(W_a+m_a U_a\ (a\in I)\) 独立。Kummer 理论给 \([KT:K]=p^d\)。所选根均为实根，\(KT/T\) 为二次扩张，故 \([T:F]=p^d\)。

令 \(V\) 为这些 \(U_a,W_a\) 张成的全局幂类空间，\(M=K(\sqrt[p]{V})\)，\(E\) 为实际所有实根在 \(F\) 上生成的域。则 \(M=KE\)，\(E\) 是给定复共轭在 \(M\) 中的不动域，\(T\subset E\)。固定 \(\zeta_p\) 后，\(A=\operatorname{Gal}(M/K)=V^\vee\)。对每个 \(a\in I\)，单标签定理在 \(F(\sqrt[p]{w_au_a^{m_a}})\) 上给一个循环 \(p\) 次不分歧字符 \(\psi_a\)，在全部 \(S\) 上方的素均平凡。它在 \(M\) 上的限制来自一个中心扩张，其交换子交替形式（可对 \(\psi_a\) 作非零标量归一化）是
\[
               (x,y)\longmapsto
               x(U_a)y(W_a)-y(U_a)x(W_a),\qquad x,y\in A.        \tag{2}
\]
具体地，单标签的 \(N_a^{Z_a}/K\) 是阶 \(p^3\) 的 Heisenberg 扩张，最大阿贝尔子域恰为 \(M_a=K(\sqrt[p]{u_a},\sqrt[p]{w_a})\)。所以 \(N_a^{Z_a}\cap M=M_a\)。在 \(N_a^{Z_a}M\) 内取 \(x,y\) 的提升，其交换子在中心角色下取值，只依赖其在 \(\operatorname{Gal}(M_a/K)\) 的像。该二维商上的交替形式非零，故是所给行列式的非零倍数。单标签正号字符在该中心上非平凡，给 (2)。若在 \(M\) 的绝对伽罗瓦群上把几个这样的字符相加，相应交换子形式也相加。

(2) 的张量 \(U_a\wedge W_a\) 线性无关。事实上，对 \(v\wedge v'\) 施 \(v\otimes\operatorname{loc}_\lambda(v')-v'\otimes\operatorname{loc}_\lambda(v)\)，各项成为 \(U_a\otimes\delta_a\)。每个 \(U_a\ne0\) 且右因子独立，即得结论。从 \(F\) 提升的任一阿贝尔字符消去所有交换子。故上述 \(d\) 个字符拉回 \(T\) 后相互独立，并且与来自 \(X_S(F)=\operatorname{Hom}(C_S(F),\mathbf F_p)\) 的字符线性无关，否则进一步限制到 \(M\) 即与 (2) 矛盾。底域限制本身也是单射，因为 \(\operatorname{Gal}(M/F)=A\rtimes\langle c\rangle\) 中 \(c\) 反演 \(A\)，此群没有循环 \(p\) 阶商。基变换保持不分歧及标记素完全分裂，用普通类域互反即得 (1)。

不同斜率向量实际给出不同的域。具体地，记 \(T_{\boldsymbol m},T_{\boldsymbol n}\) 为两组斜率的实根域，令
\[
 r_{\boldsymbol m,\boldsymbol n}=
 \dim\operatorname{span}\{U_a:m_a\ne n_a\}.
\]
则 \([T_{\boldsymbol m}\cap T_{\boldsymbol n}:F]=p^{d-r_{\boldsymbol m,\boldsymbol n}}\)。事实上，两个底层幂类空间分别是 \(\sum e_aW_a\mapsto\sum e_am_a U_a\) 及相应 \(\boldsymbol n\) 映射的图。它们的交由两映射之差的核给出；Kummer 对应给两个正规闭包在 \(K\) 上的交次数，再取同一复共轭的不动域即得。由于 \(U_a\ne0\)，(1) 对固定标签集的 \((p-2)^d\) 个不同实根域同时成立。

它们在 \(F\) 上两两不同构，因为正规闭包 \(KT_{\boldsymbol m}\) 不同。各域在 \(p\) 外都不分歧；在 \(p\) 上只有一个素，其完成在 \(F_{\mathfrak p_F}\) 上全分歧且与斜率无关。为证，局部的 \(K_\lambda T_{\boldsymbol m}/K_\lambda\) 有阶 \(p^d\)，其根式空间正是 \(\operatorname{span}\{\delta_a\}\)。此空间内所有元素可由实局部域 \(F_{\mathfrak p_F}\) 中的元素代表。任一非零线的扩张若不分歧，复共轭反演其循环群便与剩余域自同构可交换矛盾。因此局部扩张没有非平凡不分歧商，必全分歧。\(u_a\) 在 \(F_{\mathfrak p_F}\) 本身有根，选这些根为 \(d_a\)，在同一局部代数闭包固定 \(s_a^p=w_a\)，便有 \(F_{\mathfrak p_F}(s_ad_a^{m_a}:a\in I)=F_{\mathfrak p_F}(s_a:a\in I)\)。这个域的次数至多 \(p^d\)，加入 \(K_\lambda\) 后的相对次数已经等于 \(p^d\)，遂实现所有斜率域的完成。局部次数已等于全局次数，只有这一颗素。特别是全部这些域的相对判别式也相同。

## 3. 三角形标签的五项关系留下哪一个项

取不同 \(i,j,k\)。记 \(e_{ij}=[n_i/n_j]\wedge[1-n_i/n_j]\)，
\[
 C=\frac{n_j-n_i}{n_j-n_k}=\frac{x_j-x_i}{x_j-x_k},\qquad
 v=n_k/n_i,\qquad h=n_j/n_i .
\]
\(C,1-C\) 都是圆分单位，而且 \(1-Cv=(1-C)h\)。取 \(x=n_i/n_j,\ y=n_k/n_j\)，形式外积边界 \(\partial(t)=[t]\wedge[1-t]\) 满足
\[
 e_{ij}+e_{jk}+e_{ki}
       =\partial(Cv)-\partial(C)
       =[C]\wedge[h]+[v]\wedge[1-C]+[v]\wedge[h].              \tag{3}
\]
第一式可由 \(1-Cv=(1-C)h\) 及 \(1-x=C(1-y)\) 逐项展开验证，且 \(-1\) 为 \(p\) 次幂。它正是该三标签下五项关系的外积形式。[Calegari、Garoufalidis、Zagier 关于五项关系的定义](https://math.uchicago.edu/~fcale/papers/CGZ.pdf#page=2)

将底域根式空间按圆分单位的张成空间取商后，(3) 只余 \([v]\wedge[h]\)，仍取决于两个原始范数比的独立性。对同一个 \(b\)，第 2 节表明至少 \(d_0\) 个实际字符可由野处的互异补数分量分开。三标签的五项关系因而不能直接使它们相消。

## 4. 在预先选定的实根域中同时检验所有分母【本稿推导】

设 \(p\ge7\)，\(F=\mathbf Q(\zeta_p)^+\)，\(K=\mathbf Q(\zeta_p)\)，\(g=(p-1)/2\)。取 \(S=\{\mathfrak p_F\}\)；下文若另行指定在每层都属于高根理想的素，也可将其加入。\(C_S(D)\) 指数域 \(D\) 的普通类群除去 \(S\) 上方全部素理想生成的子群。记 \(b_S(D)=\dim_{\mathbf F_p} C_S(D)/p\)，\(R\) 为普通不分歧实根式空间，\(\Theta=\langle\theta_{2h}:2\le h<g\rangle\)。对有限实幂类空间 \(B\subset F^\times/F^{\times p}\)，以 \(T_B\) 表示在 \(F\) 上添入 \(B\) 中代表的实 \(p\) 次根所得数域。实根唯一，使该定义与代表无关；\(KT_B\) 是相应的 Kummer 域。

**固定域判据。** 设 \(R\ne0\)，在 \(R\) 中任选一个超平面 \(L\)，令
\[
 T=T_{\Theta+L},\qquad d_0=(p-1)/2-2-i(p).
\]
若 \(b_S(T)-b_S(F)<d_0\)，则第二情形的每个整数起点和从它沿真实边到达的每个规范后继的全部范数比都在 \(F\) 中开根。这给出无限严格下降。\(L,T\) 可在选取整数坐标前固定，即使 \(R\) 有圆分杯积不能检出的方向也可这样选。\(R=0\) 时规范下降直接成立。

**同一平均类如何随真正的后继变化。** 置 \(\Gamma=(\mathbf F_p^\times)^2\)，记 \(x_X=(2-\zeta_p^a-\zeta_p^{-a})^{-1}\)（\(X=a^2\)），\(t=AB/(A+B)^2\)，\(P_X=[x_X-t]\)，\(\bar P=g^{-1}\sum_X P_X\)，\(v_X=P_X-\bar P\)，\(E=\langle v_X-v_Y\rangle\subset R\)。因 \(\sum_Xv_X=0\)，各个 \(v_X\) 都在 \(E\) 中。取 \(D_{XY}=[x_X-x_Y]-2[p]\in\Theta\)，其中 \([p]\) 为有理数 \(p\) 的幂类，并记 \(q=\bar P-2[p]\)。对每条不同标签的边有
\[
 U_{XY}=[n_a/n_b]=v_X-v_Y,\qquad
 W_{XY}=[n_a/n_b-1]=D_{XY}-q-v_Y,\qquad
 D_{XY}=\sum_{h=2}^{g-1}f_h(X,Y)\theta_{2h}.                  \tag{4}
\]
整数初态 \(q=0\)。若沿 \(X,Y\) 的边真正开根，后继的 \(q'=2q-2D_{XY}+2v_Y\)。因此只要在先前各态已经证得 \(E=0\)，当前的 \(q\in\Theta\)；从整数反例出发的第一态也满足这一条件。[全局平均类与精确递推，§4 式 (5)–(7)](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)

**全部跨块边的野处维数。** 以下 \(\operatorname{loc}\) 指 \(K\) 中野完成的幂类。全部 \(v_X\) 的局部像为零。令 \(D_\lambda=\langle\operatorname{loc}(q),\operatorname{loc}(\theta_{2h}):2\le h<g\rangle\)，\(d=\dim D_\lambda\)。对 \(\Gamma\) 的任何非平凡分块，全部跨块边的 \(\delta_{XY}=\operatorname{loc}(W_{XY})\) 都一起张满 \(D_\lambda\)。事实上消去这些向量的任何泛函给出标量多项式 \(c_0+\sum_h c_h f_h(X,Y)\)，在所有跨块对上为零。由跨块引理，\(c_0\) 与各 \(c_h\) 全零，即该泛函消去定义 \(D_\lambda\) 的全部向量。此推论在任一扩系数域上仍成立，因为多项式系数矩阵与各 Vandermonde 行列式的秩不变。§1 的局部对数给每个正则偶权 \(4\le 2h\le p-3\) 一个独立分量，故 \(d\ge d_0\)。[跨块引理及证明，§2](SECOND_CASE_ARBITRARY_VISIBLE_ACTUAL_PLANES.md)

**选择边的幂使根落入同一检验域。** 在 \(q\in\Theta\) 的态，若 \(E\not\subset L\)，选以 \(L\) 为核的 \(\ell:R\to\mathbf F_p\)，按 \(\ell(v_X)\) 的值分块。跨块边有 \(\ell(U_{XY})\ne0\)。取
\[
             j_{XY}=\ell(v_Y)/\ell(U_{XY}).
\]
则 \(W_{XY}+j_{XY}U_{XY}\in\Theta+L\)。若 \(0\ne E\subset L\)，改取 \(E\) 上任一非零线性泛函分块，所有跨块边直接取 \(j_{XY}=0\)。两种分块都非平凡，因为 \(v_X-v_Y\) 张成 \(E\)。这些 \(j\) 只用于归入共同数域；原域开根的结论尚未用到。取 \(d\) 条跨块边使 \(\delta_{XY}\) 构成一组基。

每条所选边均有 \(U_e\ne0,\ \delta_e\ne0\)。对 \(j_e\) 取整数代表，所选 \(T\) 包含 \(F(\sqrt[p]{(u_e-1)u_e^{j_e}})\)。单边定理 §6 对所有 \(j_e\)，含 \(0,-1\)，都给该小域一个在野素及 \(J_0\) 上方全裂的不分歧循环字符。经基变换仍满足这些局部条件。为检验其非零性与相互独立性，添入 \(\zeta_p\) 和 \(\Theta+L\) 及所有所选 \(U_e,W_e\) 的根，得到初等阿贝尔 Kummer 域 \(M/K\)。各字符在 \(M\) 上的交换子按 §2 读作 \(U_e\wedge W_e\) 的非零倍数：单边的 Heisenberg 商与阿贝尔域 \(M\) 的交就是其最大阿贝尔子域。将外积映为 \(U_e\otimes\delta_e\)，在此次选用的非零泛函（必要时从 \(E\) 线性延拓）上对第一因子取值，所得为 \(d\) 个互相独立的非零局部向量。因此这些字符独立，且独立于 \(F\) 上的类群字符，后者在交换子上全零。来自 \(F\) 的字符限制到 \(T\) 的映射为单射：\(KT/F\) 的复共轭反演 \(\operatorname{Gal}(KT/K)\)，因 \(p\) 为奇数，该群扩张无循环 \(p\) 次商。由此 \(E\ne0\) 必有
\[
                           b_S(T)-b_S(F)\ge d\ge d_0 .             \tag{5}
\]
若假设的严格反向界成立，便有 \(E=0\)。任取一条不同标签的边即使右端根理想从 \(J_0\prod J_i\) 变为 \(J_0^2\)；所有非高因子与 \(J_0\) 互素且非单位，支撑严格缩小。后继仍有 \(q'\in\Theta\)。归纳即得判据。此处对同一预选域累积了各条边的独立字符。改变 \(p\) 时的这个类群上界尚未证明。[全部整数斜率的单边定理，§§5–6](SECOND_CASE_A_DEGREE_P_FIELD_TEST_FOR_STRICT_REAL_DESCENT.md)

### 4.1 任意单态中多个实际方向的共同秩

在任意规范态设 \(m=\dim E>0\)，令 \(B=\Theta+\langle q\rangle+E\)，\(T=T_B\)。此处不要求从有理起点可达。所有 \(W_e\in B\)，因而所有 \(\delta_e\ne0,\ U_e\ne0\) 的边都可用 §4 的字符，取斜率零。置
\[
                     \mathcal A=\langle U_e\otimes\delta_e\rangle
                                 \subset E\otimes D_\lambda .
\]
则 \(b_S(T)-b_S(F)\ge\dim\mathcal A\ge m+d-1\)。首个不等式由交换子与局部化给出，张量为零的边不参与取基。为证第二个，在 \(\overline{\mathbf F}_p\) 上，若 \(\lambda\otimes\mu\) 杀 \(\mathcal A\)，其中 \(0\ne\lambda\in E^\vee\otimes\overline{\mathbf F}_p\)，按 \(\lambda(v_X)\) 的值分块。§4 给跨块的 \(\delta_e\) 张满 \(D_\lambda\)，故 \(\mu=0\)。因此 \(\mathbf P(\mathcal A^\perp)\) 与 Segre 嵌入的 \(\mathbf P^{m-1}\times\mathbf P^{d-1}\) 不交。后者维数 \(m+d-2\)，射影相交维数定理给 \(\dim\mathcal A\ge m+d-1\)；零化子为零时也直接成立。这里先在代数闭包上排除了所有秩一张量。[射影相交维数定理](https://stacks.math.columbia.edu/tag/0B2N)

对真实标记函数还可加强这个下界。设 \(s\) 为 \(v_X\) 的非零频率中有非零 Fourier 系数的个数，定义 \(C(s)=(2s+1)(8s^2-2s-1)+2\)。令 \(r\) 是 \(C(s)<h<g\) 中 \(2h\) 正则的个数。则 \(\dim\mathcal A\ge mr\)。确实，用每一这些权的当地泛函把 \(\delta_e\) 投到 \(f_h(X,Y)\) 加常数，并将其 \(f_h\) 系数归一为一。各泛函隔离相应特征，因正则权可在当地检出。若投影后未张满 \(E\otimes\mathbf F_p^r\)，存在一组不全零的协向量 \(\lambda_h\) 使 \(\sum_h(f_h+c_h)\lambda_h(v_X-v_Y)=0\)。对角也成立。在总频率 \(t\) 的混合位置，共同常数项全消失，余项逐列是 \(L_{h,t}\lambda_h(\widehat v_{t-h})\)。常数频率不给贡献；每个 \(t\) 至多有 \(s\) 个非零列系数。若 \(\nu\ne0\)，取 \(t=h+\nu\)，则 \(L_{h,t}\ne0\) 且 \(h>C(s)\)，由列分离定理它的系数 \(\lambda_h(\widehat v_\nu)\) 必为零。所有非常数 Fourier 系数张满 \(E\)，矛盾。对整数起点，每个实际权贡献一个非恒定频率，故可取 \(s=m\)。两项界即使 \(E\subset R_0\) 仍成立。[混合位置的列与分离定理，§2](SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md)

### 4.2 同一条未检出直线上的三个指定分母比

设 \(p\ge11\)。从一个假想第二情形整数点开始，只选 \((a,b)=(2,1),(3,1),(4,1)\) 三条边作真实下降。假设这个初态及所选路径每层的全部实际比值均落在同一给定直线 \(U\subset R\)。例如可先由独立的权消元证明此项。记三条边的普通实圆分单位幂类为 \(D_2,D_3,D_4\)（即 (4) 的 \(D_{a^2,1}\)），预先取
\[
             B=\langle D_2,D_3,D_4\rangle,\qquad T=T_B .
\]
若 \(b_S(T)-b_S(F)\le1\)，则每个所选可达态都至少有这三条边中的一条在 \(F\) 开根，可严格下降。\(T/F\) 次数至多 \(p^3\)，构造该域不需要选择 \(U\) 的生成元，判据对整条线圆分不可见的情形同样成立。

事实上，初始 \(q=0\)，且 (4) 的后继递推只加入 \(B\) 的元素与 \(v_Y\in U\)，故 \(q\in B+U\) 在指定路径上保持。反设该态的三条边均未开根，则每个 \(U_e\) 都生成 \(U\)，而 \(W_e\in B+U\)。对各边单独取 \(j_e\)，使 \(W_e+j_e U_e\in B\)。在野处，三个 \(\delta_e=\operatorname{loc}(D_e-q)\) 是同一次平移，仿射维数至少为二。具体地，分别用正则权四和权六的局部对数读数，归一后 \(D_e\) 的两坐标为
\[
                    (X,\ X(X+1)),\qquad X=4,9,16 .
\]
因为 \(p\ge11\)，三个 \(X\) 两两不同，且归一因子非零。三点仿射行列式为它们的 Vandermonde 行列式，故任意平移后可选两条线性无关的 \(\delta_e\)。两条对应的交换子 \(U_e\otimes\delta_e\) 独立，§4 的同一实域论证给 \(b_S(T)-b_S(F)\ge2\)，矛盾。所选根在原实域，故理想支撑严格缩小。这里有两个不同的全局条件：实际方向逐层落在 \(U\)，以及固定的三单位实根域满足类群秩上界。它们没有被假定对所有 \(p\) 成立。[权四、六的当地公式及固定单位的选取，§1](SECOND_CASE_ONE_FIXED_BICYCLIC_CIRCULAR_UNIT_FIELD_FOR_ALL_DESCENT_STEPS.md) · [两种情形的野素条件](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)
