# 普通类秩六时的终端 Frobenius 多项式

**本稿推导。** 设 \(p\ge37\)，\(e=p-1\)，\(K=\mathbf Q(\zeta_p)\)，假定有费马第二情形反例，且 \(D=(\mathrm{Cl}(K)/p)^\vee\) 六维。\(D_d\) 采用余链稿的整数权标 \(1\le d\le e\)。普通商指三分支权非零、两两不同且 \(u^2+uv+v^2\ne0\) 的 \(J_s\)。以 \(T_s\) 记可在野素提升至倒数第二层同源的有理模 \(p\) 类，以 \(W_s\) 记在野素可除 \(p\) 的类。此时 \(\dim T_s=6\)，\(\dim W_s\ge5\)。[六方向定理](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md) · [末同源的局部直线](FERMAT_FINAL_CUSPIDAL_ISOGENY_AND_THE_UNRAMIFIED_LOCAL_LINE.md)

对任意固定纯权 \(a\in D_d\)，存在三变量 \(X+Y+Z=0\) 上的对称齐次多项式 \(P_a\)，次数 \(e-d\)，线性依赖于 \(a\)。在选定共同余链归一化后，\(P_a(1,s,-1-s)\) 给出该输入方向实际有理点的最后一个野素非分歧 Frobenius 读数，差一个与互反配对约定有关的共同非零标量。核恰给 \(W_s\)。特别，如果某一普通商的严格当地核六维，则相对次数六的边界障碍对全部商同时为零。此时令 \(L_3=K(\eta_3^{1/p})\)，有
\[
             \dim_{\mathbf F_p}\mathrm{Cl}(\mathcal O_{L_3}[1/p])/p\ \ge 23.
\]
该结论改进了一般下界 21。在 \(3\mid e\) 时另有更大的既有界。[三权根式的 Jordan 块及全部边界权](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md)

## 1. 用严格紧支撑类记录最后一行

采用共同有限商 \(G\) 及在选定野素分解群上为零的严格一次余链空间。在 \(C^1_{\rm strict}(G)\) 中固定同一次线性投影到 \(D\)，并固定微分的一个等变左逆。对输入 \(a\in D_d\)，在标号 \(d\) 放 \(a\)，以下各坐标用旧稿齐次递推 \(F_j=-L H_j,\ H_j=\sum_{i>0}R_i\cup F_{j-i}\)，为简便省略首标号以外的零输入。Jacobi 标量系数 \(R_i\) 对称齐次 \(i\) 次，非恒定项含因子 \(XYZ\)。已证在 \(w\le e-1\) 时全部残差 \(dF_w+H_w\) 为零多项式，因而可以在整个参数平面上补算第 \(e\) 行。标量是一维群表示，模 \(z^e\) 的群乘法恒等式在齐次普适表达中也成立：各 \(\gamma_i\) 都是加性字符，截断指数在次数 \(<e<p\) 内乘法相容。其余循环方程逐项展开，给 \(dH_e=0\)。又每个右侧项的后一因子在野素分解群为零。膨胀到 \(G_{K,S}\)，二元组 \((H_e,0)\) 给出 \(H^2_c(K,\mathbf F_p)\) 的一个齐次多项式值类；这里 \(S\) 含唯一野素及无穷处。三个变量的对称性与次数 \(e-d\) 由递推保留。[内部多项式恒等式](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md) · [齐次余链递推](FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md#2-将一个未知首权的点放进同一组线性方程)

其终端算术权为零。Poitou–Tate 对偶把该权与 \(H^1_S(K,\mu_p)^{\Delta}=\langle [p]\rangle\) 完全配对。后式可直接由素于 \(p\) 次扩张的下降验证：有理数在 \(p\) 外的赋值皆被 \(p\) 整除时，其模 \(p\) 次幂类由 \(p\) 生成。因此可取
\[
                 P_a(X,Y,Z)=\big\langle[(H_e,0)],[p]\big\rangle_c .       \tag{1}
\]
这同时解释不同余链选择的范围。每个 \(P_a\) 在一套已固定的共同投影中定义；变更投影会变更六个方向使用的坐标。[Milne，紧支撑上同调与全局对偶](https://www.jmilne.org/math/Books/ADTnot.pdf#page=173)[紧支撑的配对和严格余边界](FERMAT_CUP_MINORS_FOR_ARBITRARY_BASE_CLASS_RANK.md#2-次数和零点重数)

固定普通参数。取 \(T_s\) 的一个点类，用当地末同源的非分歧性，选 \(p\) 次原像 \(Q\) 使余循环在野素分解群上只取值于终端有理尖点线，且在惯性上为零。两种这样的选择的差是 \(J_s[p]\) 的惯性不动点；其组成权中平凡权只出现一次，已由有理尖点线占据，故此差的全局余边界为零。加上全局 \(p\) 倍也保持这个余循环。取同一驯补群分解各坐标后，前 \(e-1\) 个是严格余链。在每个分次选独立实际首字符，旧稿的投影将它们送到 \(D\) 中有不同首坐标的六个独立向量；故在此固定归一化下取全体线性组合可以实现每个输入。对实现 \(a\) 的点，最后余链 \(b\) 满足 \(db=-H_e(1,s,-1-s)\)，其局部限制是一个非分歧字符。配对的局部边界公式和当地互反给
\[
                P_a(1,s,-1-s)=\pm e\, b(\operatorname{Frob}_{K_p}).
                                                                         \tag{2}
\]
这里 \(\operatorname{ord}_{K_p}(p)=e\)，并取终端尖点线生成元作系数基。符号对全部参数一致，可由紧支撑边界和当地互反的取向固定。当地零化等价于点类属于 \(W_s\)。对一般输入 \(a=\sum_d a_d\)，用各齐次部分之和评价。[整模型上的 Frobenius 公式](FERMAT_CRITICAL_FORMAL_DIVISION_AND_THE_UNRAMIFIED_LAST_STEP.md) · [局部 Kummer 线及其唯一性](FERMAT_FINAL_CUSPIDAL_ISOGENY_AND_THE_UNRAMIFIED_LOCAL_LINE.md)

## 2. 尖点重数和跨参数的零点检验

设 \(S_2=XY+YZ+ZX,\ S_3=XYZ\)。因 \(p>3\)，平面 \(X+Y+Z=0\) 的对称多项式环为 \(\mathbf F_p[S_2,S_3]\)；可先在三个独立变量中取一个提升，再平均并使用对称多项式基本定理。对于 \(e-d>0\)，(1) 被 \(S_3\) 整除。在 \(Y=0,X=1\) 的一阶导数，递推只保留 \(-(e-d)\gamma_{e-d}\cup a\)，当 \(e-d\) 为偶数时导数直接为零。奇数时，这一项与 \([p]\) 的紧支撑配对等于 \(a\) 对 \(\gamma_{e-d}\cup[p]\) 的取值，至多相差符号。秩六反例已迫使每个奇权底层圆分 \(p\)-单位杯积的实际像为零；\(\gamma_i\) 对应圆分 \(p\)-单位，故本项也为零。[内部非消失与秩六的反证](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md#4-对两种费马情形的推论) · [Jacobi 字符的单位归一化](FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md#4-确定每个-jacobi-系数的比例)

每个单项 \(S_2^iS_3^j\) 满足 \(2i+3j=e-d\)。若 \(d\) 偶，则 \(j\) 必为偶数，故 \(j\ge2\)。若 \(d\) 奇且 \(j=1\)，只能有唯一相应的 \(i\)，其在上述尖点的导数非零；刚证导数为零排除该项，故 \(j\ge3\)。于是
\[
                  S_3^{m(d)}\mid P_a,\qquad
             m(d)=\begin{cases}2& d\text{ 偶},\\3& d\text{ 奇}.\end{cases}       \tag{3}
\]
记 \(N\) 为已证 \(\dim W_s=6\) 的不同普通参数数目。若
\[
                           N>e-d-3m(d),                                  \tag{4}
\]
则 \(P_a=0\) 对全部 \(a\in D_d\) 成立。事实上除去 (3) 的尖点因子，余式在 \(N\) 个非尖点均为零，次数至多右端。这个检验允许各商的原有六个有理生成点和饱和分母都不同。若存在 \(q\mid C_c\) 满足 \(v_p(q-1)\le H-1\)，则可在 (4) 中取 \(N\ge(p-7)/2\)。[确有六条严格方向的商参数数目](FERMAT_THIRD_COORDINATE_PHASE_AND_THE_SIXTH_LOCAL_CLASS.md)

还有一个按同构轨道数计数的形式。在普通参数上 \(S_2S_3\ne0\)，令 \(J_0=S_3^2/S_2^3\)，置 \(n=e-d,\ m=m(d)\)。若 \(n<3m\)，则 \(P_a=0\)。否则有唯一的一元多项式 \(Q_a\)，使
\[
           P_a=S_2^{(n-3m)/2}S_3^m Q_a(J_0),\qquad
                 \deg Q_a\le M=\left\lfloor (n-3m)/6\right\rfloor .     \tag{5}
\]
这是将每个单项中的 \(S_3\) 指数写作 \(m+2j\) 得到的。因而 \(D_d\) 中至少有 \(\max(0,\dim D_d-M-1)\) 个独立输入，其在所有普通商的终端读数同时为零。若在 \(b\) 个互异的 \(J_0\) 上已知整权均严格，则该下界改为 \(\max(0,\dim D_d-\max(0,M+1-b))\)。特别是一个普通商的六条严格类即足以对所有 \(e-d=6,8,10\) 的偶权和 \(e-d=9,11,13\) 的奇权同时消去全族终端行。这里的共同输入使用第 1 节选择的底域余链坐标。

## 3. 相对次数六的边界权

在 \(d=e-6\) 唯有 \(P_a=c(a)S_3^2\)。在实际三次字符 \(\gamma_3\) 的三层提升中，余链障碍恰为该行除掉 \(b_3^2\) 的类，其中 \(b_3=X^3+Y^3+Z^3=3XYZ\)。原因是次数六只有指数型定义系统中 \(\gamma_3\) 的二重项，先前修正也只有相对三次的 \(f_3\) 参与。因而只需**存在一个**普通参数满足 \(\dim W_s=6\)，就有 \(c(a)=0\) 对该整权成立。由 (1) 的完全配对，所有这些三层障碍作为严格紧支撑类都为零；可以选野素分解群上恒为零的原函数。严格性在一次上同调中由形式直接得到：若 \((H,0)\) 为紧支撑边界，则存在 \(f\) 满足 \(df=H\) 且 \(f|_{G_{K_p}}\) 是零次余链的边界；常系数下后者为零。

三次字符对应的数域中，按 Jordan 块计数，旧界为 \(\ell_1=\ell_2=6,\ell_3\ge5,\ell_4\ge4\)。三层只可能漏 \(d=e-6\)；消去上述障碍得 \(\ell_3=6\)。第四层在 \(e-6\) 权的目标 \(U_3=0\)，另一个边界权 \(e-8\) 的目标 \(U_1\) 一维，故 \(\ell_4\ge5\)。四个下界之和即 23。反过来，若某个 \(c(a)\ne0\)，每个普通参数都有 \(\dim W_s=5\)，且每颗 \(q\mid C_c\) 均须满足 \(v_p(q-1)\ge H\)。[严格提升与块数的关系](FERMAT_RANK_SIX_POLYNOMIAL_IDENTITIES_AND_HIGHER_NORMS.md#3-一个指定数域的分裂类群必须有长-jordan-块)

单凭五条严格方向仍容许 (2) 有秩一。即使其中三条还能在当地多除若干个 \(p\)，这个维数条件本身仍与非零单行相容。例如在一维偶权 \(D_{e-6}\) 上指定 \(S_3^2\) 乘一个非零坐标，在另五个方向上取零，每个普通参数就有同一五维核，可在其中任取三维子空间。这个多项式例子仅验证这些条件的逻辑边界。要在无附加条件的算术问题上消去此行，需要独立提供一个参数的第六条严格方向，或者直接求出相应的严格三重障碍。

## 4. 改换野素 Selmer 条件的对偶项

对自对偶系数 \(M=J_s[p]\)，在野素分别取零局部条件 \(\mathcal F_0\) 和 (2) 所用的一维非分歧 Kummer 线 \(\mathcal F_1\)，其余各处均取通常 Kummer 条件。两者位于通常的当地 Kummer 像内，后者的维数是 \(g+1\)，由当地有理群的 \(\mathbf Z_p\) 秩 \(g\) 和一维 \(p\) 挠得到。在 Weil–Tate 配对下通常当地 Kummer 像自正交；\(\mathcal F_0,\mathcal F_1\) 的正交补均严格大于它们。写 \(\mathcal F_i^*\) 表示逐处取正交补。Poitou–Tate 比较正合列给出
\[
 \dim{\mathrm{Sel}_{\mathcal F_1}\over \mathrm{Sel}_{\mathcal F_0}}
 +\dim{\mathrm{Sel}_{\mathcal F_0^*}\over \mathrm{Sel}_{\mathcal F_1^*}}=1.
\]
本情形中有 \(\mathrm{Sel}_{\mathcal F_1}=T_s,\ \mathrm{Sel}_{\mathcal F_0}=W_s\)，这里通过通常 Kummer 映射识别有理点类。为证明前式，对整个 \(M\) 取同源塔的系数滤过 \(M=M^0\supset M^1\supset\cdots\supset M^{e-1}=\langle L\rangle\)，\(M^{j-1}/M^j=\mathbf F_p(j)\)。对 \(j<e\)，\(M/M^j\) 的各纯权是 \(1,\ldots,j\)，在 \(\mathbf Q,\mathbf Q_p\) 均无不动点，因此 \(H^1(M^j)\to H^1(M)\) 在两地均单射。一个已进入 \(H^1(M^{j-1})\) 的类的当地值由末尖点线里的非分歧类唯一给出。因此其第 \(j<e\) 个首坐标在 \(p\) 处为零；在好素惯性上系数均平凡，原类不分歧也使它的子模提升不分歧。故此分次限制至 \(K\) 后注入 \(\operatorname{Hom}_{\Delta}(\mathrm{Cl}(K)/p,\mathbf F_p(j))\)。最后 \(M^{e-1}\) 给出的是 \(\mathbf Q\) 上处处非分歧的平凡系数字符，只能为零。各分次之和至多 \(h=6\)，而 \(T_s\subseteq\mathrm{Sel}_{\mathcal F_1}\) 已六维，得前式；再令当地值为零就得后式。这个论证也适用于 \(p\)-Tate–Shafarevich 群未知的曲线。

于是 (2) 的整行在给定普通 \(s\) 上为零，当且仅当
\[
   [p]\in\operatorname{im}\!\left(
       H^1(G_{\mathbf Q,\{p,\infty\}},J_s[p])
          \longrightarrow H^1(G_{\mathbf Q,\{p,\infty\}},\mu_p)\right),     \tag{6}
\]
箭头由 Weil 配对与 \(L\) 定义。理由是在 \(p\) 外良约化处 Kummer 像等于非分歧子群，\(\mathcal F_0^*\) 在 \(p\) 则是整个当地群。因此 \(\mathrm{Sel}_{\mathcal F_0^*}\) 就是 (6) 左边的上同调群。其到 \(\mu_p\) 的值只可能落在 \(\langle[p]\rangle\)。一个类在 \(\mathcal F_1^*\) 内，恰当它的像与当地非分歧尖点字符的配对为零。按当地互反，\([p]\) 与该字符生成元的配对非零。以上比较正合列以及两个 Selmer 等式即给 (6)。通常 Kummer 像内的有理点与该线的配对为零，这也适用于同一商的 Gross–Rohrlich 点。秩奇偶性及 Cassels–Tate 配对的交替性本身没有构造 (6) 的全局原像。[Milne，Poitou–Tate 与局部阿贝尔簇对偶](https://www.jmilne.org/math/Books/ADTnot.pdf) · [Jacobian 秩奇偶定理的假设、结论与 Selmer 秩](https://doi.org/10.1112/plms.70083)

最后，通常 \(\Sha(J_s/\mathbf Q)[p]\) 注入当地 Kummer 像模有理点当地像与 \(\mathcal F_1\) 之和。确实，一个通常 Selmer 类若在该商取零，可减去有理点使其落入 \(\mathrm{Sel}_{\mathcal F_1}=T_s\)，故它已来自有理点。尤其通常的 \(\mathrm{Sel}_p(J_s)\) 的维数至多 \(6+g\)：除去 \(\mathrm{Sel}_{\mathcal F_1}\) 后，其余维数至多为当地 Kummer 空间模一维直线的维数 \(g\)。有理 \(p\) 挠线一维，于是
\[
             \operatorname{rank}J_s(\mathbf Q)+\dim\Sha(J_s/\mathbf Q)[p]
                               \le g+5 .
\]

## 5. 用一个挠点子域的普通理想类检验 \([p]\) 的提升

固定一个普通参数，令 \(F=K(J_s[p])\)，在 \(F\) 的一个野素固定惯性中的驯补群 \(\Delta_0\simeq\mathrm{Gal}(K/\mathbf Q)\)，并令 \(E=F^{\Delta_0}\)。取 \(E\) 中 \(p\) 上的全部素理想 \(\mathfrak P_1,\ldots,\mathfrak P_m\)。若存在 \(v_i\in\mathbf F_p\) 满足
\[
       \sum_i v_i[\mathfrak P_i]=0\quad\hbox{于 }\mathrm{Cl}(E)/p,
             \qquad\sum_i v_i\ne0,                                      \tag{7}
\]
则该商 \(W_s=T_s\)，(4) 和 (5) 可使用此参数。特别，若某个 \([\mathfrak P_i]\in p\mathrm{Cl}(E)\)，就已足够。

先证 \(F\) 的每个 \(p\) 上素有绝对剩余次数一。圆分 Tate 格秩一，尖点线有理，故 \(\Gamma=\mathrm{Gal}(F/K)\) 忠实地嵌入 \(1+\lambda\mathcal O/(p)\)，其中 \(\mathcal O=\mathbf Z_p[\zeta_p]\)。这群由 \(1+\lambda^j\) 滤过，非零商的 \(\Delta\) 权为 \(1\le j\le e-1\)，全非平凡；共轭作用来自 \(\mathcal O\) 上的通常 Galois 作用。由于 \(\mathcal O/(p)\) 有特征 \(p\) 且 \(\lambda^e=0\)，该阿贝尔群被 \(p\) 消去，其全部 \(\Delta\)-稳定子商均无不变元。在既定野素处，惯性满射到 \(\Delta\)，故有素于 \(p\) 阶的上述补群。相对 \(F/K\) 的当地分解群和惯性群分别记为 \(D_K,I_K\)。\(\Delta_0\) 保持二者，并在 \(D_K/I_K\) 上作用平凡，因为它自身属于 \(F/\mathbf Q\) 的惯性。故 \(D_K/I_K=0\)。\(K\) 的剩余域为 \(\mathbf F_p\)，而 \(F/\mathbf Q\) 正规，于是每个 \(\mathfrak P_i\) 的剩余域亦为 \(\mathbf F_p\)。

在 \(E\) 上，Weil 商 \(M\to\mu_p\) 有 Galois 等变的线性截面 \(\iota\)。事实上两模均在 \(F\) 上平凡，只需对 \(\Delta_0\) 在 \(\mathbf F_p\) 上平均任一截面。由 (7) 的第一式，取整数代表 \(v_i\) 及一个分式理想 \(\mathfrak a\)，使 \(\prod_i\mathfrak P_i^{v_i}\mathfrak a^p=(x)\) 为主理想。则 \(x\) 在 \(p\) 外的赋值都是 \(p\) 的倍数，给一个 \(H^1(G_{E,S},\mu_p)\) 类；由于各剩余次数为一，其有理范数的 \(p\) 处赋值模 \(p\) 为 \(\sum_i v_i\)。\(F/\mathbf Q\) 在 \(p\) 外不分歧，这来自良约化和 \(p\) 挠表示。因此 \(\operatorname{cor}_{E/\mathbf Q}\iota_*[x]\) 是 (6) 左边的类，Weil 商像为 \([N_{E/\mathbf Q}x]=(\sum_i v_i)[p]\ne0\)，证毕。

反过来，若这个商的终端行非零，则 \((v_i)\mapsto\sum_i v_i\) 在 \((v_i)\mapsto\sum_i v_i[\mathfrak P_i]\) 的核上为零。线性延拓给出普通类群的一个字符
\[
          \psi:\mathrm{Cl}(E)/p\longrightarrow\mathbf F_p,\qquad
                             \psi([\mathfrak P_i])=1\quad(1\le i\le m).
                                                                         \tag{8}
\]
于是 \(E\) 必有处处非分歧的循环 \(p\) 次扩张，所有 \(p\) 上素均在其中惰性，且其算术 Frobenius 是同一个生成元。特别地，若第 3 节的三重边界真非零，(8) 必在**每个普通参数**的这个挠点子域成立。此筛利用中间域的普通类群；底层已知的 \(\mathrm{Cl}(K)/p\) 维数六本身没有给出这些 \([\mathfrak P_i]\) 间的关系。

还可一次检验一个固定域。令
\[
 F_* = K\bigl(\eta_i^{\,1/p}:3\le i<e,\ i\text{ 奇}\bigr),\qquad
 E_*=F_*^{\Delta_0},
\]
此处在 \(F_*\) 的一个 \(p\) 上素选惯性补群。全部 \(F\) 都包含于 \(F_*\)：模 \(p\) 的 Jacobi 标量是这些 Kummer 字符乘参数系数后取截断指数，故在 \(G_{F_*}\) 上为一。\(F_*/K\) 的 Galois 群是若干非平凡纯权线的子模，其各权为上述 \(i\)，所以同一剩余域论证仍给所有 \(p\) 上素的绝对剩余次数一。若在 \(E_*\) 的普通类群中找到 (7) 的关系，同一个伪单位及其范数可经各商自己的 Weil 截面转移，给**所有普通商**同时取得 (6)。再用 (4)，每一个终端标量多项式都恒为零。反向，若任一参数确有非零终端读数，则这个固定域必存在满足 (8) 的类字符。[所有商的 Jacobi 系数及相应单位域](FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md#4-确定每个-jacobi-系数的比例)
