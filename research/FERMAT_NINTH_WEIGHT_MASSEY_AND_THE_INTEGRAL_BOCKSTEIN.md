# 一个循环扩张的三步范数、第九权及整圈的 Bockstein

后续标记素法已在普通类秩二时，给每个普通商补足式 (11)–(16) 所用的两条当地 \(p^2\) 深代表，覆盖任意 \(H\)。在 \(p\equiv1\bmod3\) 时，能取得提升的权必为奇权。底域杯积的生成定理另已排除全部秩二反例。[提升所需的几何条件](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md) · [秩二反证](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

沿用 \(p\ge37,\ e=p-1,\ K=\mathbf Q(\zeta_p),\ S=\{\mathfrak p\}\cup S_\infty\)、\(A=\operatorname{Cl}(K)/p\)、\(U=H^1_S(K,\mu_p)\)。取 \(J=\operatorname{Jac}(y^p=x(1-x))\)、\(\varpi^e=-p\)、\(M_n=J[\varpi^n]\)。\(P_1\) 是首层有理尖点线的生成元。全局 Tate 模作用 \(\rho\) 在 \(G_K\) 上是标量。记 \(\alpha=\chi_3,\ \beta=\chi_5,\ \gamma=\chi_7,\ \eta=\chi_9\) 为 \(\log\rho\) 中相应的系数，\(C_i(a)=\chi_i\cup a\in A\)。本稿给出三个不同深度的条件，分别使用长度 \(7,10,e+1\) 的系数。

## 1. 有理滤过中的挠点和深代表

设 \(W=\ker(J(\mathbf Q)/p\to J(\mathbf Q_p)/p)\)。滤过 \(W_j=W\cap(\varpi^jM/pM)\) 取在 \(M=J(K)^\wedge_p\) 中，\(0\le j\le e\)；写 \(M_v=J(K_{\mathfrak p})^\wedge_p\)。若 \(j<e\)，从 \(W_j\) 取 \(\Delta\) 不变的代表 \(X\in\varpi^j M\)。其权 \(-j\) 原像 \(R\) 唯一：两个原像之差在 \(M_j(K)\)，其分次权 \(0,-1,\ldots,1-j\) 避开 \(-j\)。当地亦然。若 \(X\) 改变 \(pY\)，先对 \(Y\) 作权零投影，则 \(R\) 只改变 \(-\varpi^{e-j}Y\)。因此 \(u=\partial_\varpi R\) 在 \(A_d^*\) 中良定义，\(d=j+1\)，花星表示 \(\mathbf F_p\) 对偶。核恰是 \(W_{j+1}\)。所有这些说法对含挠点的 \(M\) 成立，有理首层尖点 \(P_1\) 在 \(J(\mathbf Q_p)\) 不可除 \(p\)，故它在有理模 \(p\) 商中的非零类不属于 \(W\)。这里用到 \(\mathbf Q_p\) 的 \(p\) 主挠确为同一条阶 \(p\) 尖点线。[滤过及两个独立有理核类的证明](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

普通 \(W_j\) 代表只能保证 \(R_v\in\varpi^{e-j}M_v\)。若一条指定的本原 \(T\) 有当地 \(p^k\) 原像，取 \(j\) 为它的首个整体除法失败前的深度，则其指定 \(R_v\in\varpi^{ke-j}M_v\)，可用所有 \(n\le ke-j\)。第二情形中从两个原坐标侧素及尖点整对数得到一条 \(k\ge H+2\) 的本原 \(T\)，而两维整个 \(W\) 只被保证 \(k=1\)。高阶余循环以下用选定的 \(R\)；首层字符 \(u\) 与这些余循环的规范分别处理。[一条深本原代表的构造](FERMAT_SPLIT_CLASS_GROUP_OF_THE_FIFTH_TORSION_FIELD.md) · [纯权代表与野素校准同时成立](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

## 2. 三步提升恰由次数 \(p\) 域的二次增广核检测

置 \(L=\bar K^{\ker\alpha}\)，\(B=\operatorname{Cl}(\mathcal O_L[1/p])/p\)，\(\bar B=B/\iota(A)\)，其中 \(\iota\) 是理想延拓。取 \(\alpha(\sigma)=1\) 的生成元，记 \(D=\sigma-1\)，\(N:\bar B\to A\) 为理想范数。对 \(1\le m\le p-1\)，令 \(V_m=\mathbf F_p[z]/(z^m)\)，\(G_K\) 通过乘 \(\exp(\alpha(g)z)\) 作用。称 \(u\in A^*\) 在这一模上可提升，是指有一个系数在 \(V_m\) 的余循环，常数坐标为 \(u\)，在指定野分解群上为零且在 \(S\) 外不分歧。

**范数判据（本稿推导）。**
\[
 u\text{ 在 }V_m\text{ 可提升}
 \quad\Longleftrightarrow\quad u\big(N(\ker D^{\,m-1}|_{\bar B})\big)=0.
                                                                    \tag{1}
\]
当 \(\alpha|_{\mathfrak p}\ne0\)，右侧的 \(\bar B\) 也可取 \(B\)。这是关于一个指定系数模的等价，费马点对 \(m=3,4\) 提供哪些提升分别在下面证明。

**证明。** 设 \(H_L/L\) 是 \(B\) 对应的初等分裂类域，\(\Gamma=\operatorname{Gal}(H_L/K)\)。对仿射群 \(V_m\rtimes\mathbf F_p\)，所有元素的 \(p\) 次幂均为一。确切地，非平凡标量作用的 \(p\) 次迭代中，平移项乘 \(1+s+\cdots+s^{p-1}=(s-1)^{p-1}=0\)。因此一个可提升余循环连同 \(\alpha\) 给出的群同态经 \(\Gamma/\langle x^p:x\in\Gamma\rangle=\bar B\rtimes\langle\sigma\rangle\) 分解。在这里，野素不分裂时可选其分解群作为补群；在 \(L/K\) 中野素分裂时，它也在 \(H_L/K\) 中分裂。[该群和理想延拓的识别，第 3 节](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

在 \(\bar B\) 上，余循环成为 \(\sigma\)-等变线性映射 \(\ell:\bar B\to V_m\)，其常数坐标是 \(uN\)。取 \(t=\exp z-1\) 作 \(V_m\) 的变量，\(\sigma\) 就是乘 \(1+t\)。于是以 \(t\) 展开的最高坐标 \(l\) 满足 \((D^*)^{m-1}l=uN\)。反过来，若 (1) 右式成立，线性代数给这样的 \(l\)，由 \(l,D^*l,\ldots,(D^*)^{m-1}l\) 倒序组成 \(\ell\)；兼容最低坐标的关系来自 \(D^*(uN)=0\)。将补元映到标量 \(1\) 和一个常数坐标为 \(u(\sigma)\) 的平移向量。用当地补元时 \(u(\sigma)=0\)，取整个平移为零。由等变性及仿射群指数 \(p\)，这给所需同态。野素不分裂时原 \(\Gamma=B\rtimes\langle\sigma\rangle\) 也有上述当地补群，故可直接用 \(B\)。

设 \(R_v\in\varpi^7M_v,\ A_{d+1}=0\)。取 \(\partial_{\varpi^7}R\) 在野素恒零的纯权余循环，按离顶层的距离写坐标 \(f_r\)，\(f_0=u\)。因 \(f_1\in A_{d+1}^*\)，有 \(f_1=0\)。从 \(\rho\) 逐项取出
\[
 d f_3=-\alpha\cup u,\qquad
 d f_6=-\alpha\cup f_3-\tfrac12\alpha^2\cup u .                       \tag{2}
\]
幂 \(\alpha^2(g)=\alpha(g)^2\) 是函数。故 \(u+f_3z+f_6z^2\) 是在 \(V_3\) 上的真实提升。由 (1)，指定 \(u\) 杀 \(N(\ker D^2)\)。若 \(u|_{G_L}\ne0\)，等变像在 \(V_3\) 有首坐标非零的向量，此向量与其两次 \(D\) 作用张成 \(V_3\)。因而 \(\bar B\) 有长度三的循环 \(\mathbf F_p[\sigma]\) 模商，分次权为 \(d,d+3,d+6\)。

若有第二情形且 \(\dim A=2\)，则所有 \(u\in A^*\) 同时可在 \(V_3\) 提升，特别
\[
                    N(\ker D^2|_{\bar B})=0 .                         \tag{3}
\]
因为此时每个 \(A_d^*\) 都由实际 \(W_{d-1}\) 的分次满取；对每个非零目标，有 \(A_{d+1}=0\)。尾权 \(d=-5,-4,-3,-2,-1,0\) 已无条件消失，余下的 \(d=-6\) 仍有 \(e-(d-1)=7\)（在该式取 \(d=e-6\)）。所需的反射及二次子域验证在上稿第 5 节。(3) 比 \(C_3=0\) 给出的 \(N(\ker D)=0\) 多检验一个增广层。[秩二及无 Vandiver 的尾权证明](FERMAT_BASE_CUP_PRODUCTS_AND_FIRST_TORSION_FIELD_NORMS.md)

## 3. 四步 Massey 障碍的定义与第九权

先假设所有 \(u\in A^*\) 均可在 \(V_3\) 中提升。对 \(u\) 选取 (2) 所示的任何一组野素为零的 \(f_3,f_6\)，定义
\[
 {\cal M}_\alpha(u)=
 \left[\alpha\cup f_6+\tfrac12\alpha^2\cup f_3+
                       \tfrac16\alpha^3\cup u\right]
                \in H_c^2(K,\mathbf F_p).                             \tag{4}
\]
这是把 \(V_3\) 的余循环提升到 \(V_4\) 时的连接类，采用指数基给出的固定定义系统。表达式是紧支撑二次余循环，因为两个修正函数都在野素为零。其对 \(f_3,f_6\) 的选择无关：设两组一阶修正相差 \(b\)，则 \(b\in A^*\)；二阶修正之差 \(c\) 满足 \(dc=-\alpha\cup b\)。用 \(b\) 的 \(V_3\) 提升先匹配 \(c\)（二者的差是 \(A^*\) 中字符，因每个此类另有 \(V_2\) 提升而可吸收）。遂知 \(\alpha\cup c+\alpha^2\cup b/2\) 在紧支撑中是余边界。也可用系数短正合列及提升集的线性结构得到同一结论。式 (4) 为线性算子，并满足
\[
 {\cal M}_{h\alpha}(u)=h^3{\cal M}_\alpha(u)\quad(h\in\mathbf F_p),
 \qquad
 \ker{\cal M}_\alpha=
        N(\ker D^3|_{\bar B})^\perp .                                 \tag{5}
\]
缩放时同时以 \(h f_3,h^2 f_6\) 为两级修正；末式来自 (1) 的 \(m=4\)。这是指定定义系统的四重 Massey 障碍。[高阶杯积与整数类群的背景，Sharifi](https://arxiv.org/abs/math/0308165)

现假设第二情形且 \(\dim A=2\)。已知 \(C_3=C_5=C_7=0\)，且 (3) 给 (4) 的定义条件。设权 \(d\) 上的某个 \(u\) 有一个代表 \(R_v\in\varpi^{10}M_v\)。在 \(\partial_{\varpi^{10}}R\) 取野素为零的纯权代表，以 \(f_r\) 记坐标。\(f_1=0\)，\(f_2,f_4\) 是野素分裂的普通字符。模 \(\varpi^{10}\)，标量的八次项是 \(\alpha\beta\)，九次项是 \(\eta+\alpha^3/6\)。所以
\[
 -d f_9=\alpha\cup f_6+\tfrac12\alpha^2\cup f_3+
          \tfrac16\alpha^3\cup u+\eta\cup u+
                  \beta\cup f_4+\gamma\cup f_2 .                     \tag{6}
\]
最后两项的紧支撑类均零：与所有 \(a\in U\) 配对，用 \(C_5=C_7=0\) 及完美对偶。因而
\[
           {\cal M}_\alpha(u)=-\eta\cup\widetilde u
                         \quad\text{于 } H_c^2(K,\mathbf F_p).         \tag{7}
\]
若 \(A^+=0\)，类群可能的 \(d\) 都有 \(e-j\ge10\)，因为末端的奇权 \(-7,-5,-3,-1\) 分别由 \(B_8,B_6,B_4,B_2\) 消失。于是 (7) 在整个 \(A^*\) 成立。(5) 与对偶给出全部在 **一个 \(p\) 次域** 中的理想条件
\[
                          C_9(U)=N(\ker D^3|_{\bar B}).                \tag{8}
\]
对一般秩二谱，(7) 对 \(j\le e-10\) 的权及任何另有当地深代表的 \(u\) 仍成立。尾权 \(d=-6\) 若非零，则反射和秩二迫使谱为 \(\{-6,7\}\)，\(U_3=0\)（奇权 \(3\) 无单位且 \(A_3=0\)），这个权的两侧都落在零空间。尾权 \(d=-8\) 若非零，\(U_1=\langle\zeta_p\rangle\)，圆分单位的 Steinberg 关系给 \(C_9(U_1)=0\)，但普通 \(W_{d-1}\) 只提供九层当地深度，故此时 (7) 对该权还要另证更深代表或四步提升。

## 4. 两个商的比例能分开两项

对商 \(J_s=\operatorname{Jac}(y^p=x^s(1-x))\) 记 \(b_i(s)=1+s^i-(1+s)^i\bmod p\)。对任何奇数 \(3\le i\le p-2\)，在同一圆分基下有
\[
     b_i(t)\chi_{i,s}=b_i(s)\chi_{i,t},\qquad
                \chi_{i,s}=b_i(s)\,\gamma_i .
\]
这里需要实际系数比。证明用 \(E_s=1+\sigma_s-\sigma_{1+s}\)。Greenberg 第 3 节给 Frobenius 的 Jacobi 和 \(J_s(\mathfrak q)\) 的理想指数为 \(E_s\Theta\)，其中 \(\Theta\) 与 \(s\) 无关。因此 \(J_s(\mathfrak q)^{E_t}/J_t(\mathfrak q)^{E_s}\) 是所有复共轭绝对值为一的单位（两个群环元的增广都为一），因而是单位根。两个 Tate 标量均模 \(\varpi^3\) 为一，故其比值为一。由 Chebotarev 及取对数的 \(\omega^i\) 权投影即得第一式。多项式 \(b_i\) 次数为 \(i-1\le p-3\)，首项系数 \(-i\ne0\)，且 \(0,-1\) 都是根，故总有 \(1\le t\le p-2\) 使 \(b_i(t)\ne0\)。取 \(\gamma_i=\chi_{i,t}/b_i(t)\) 即得第二式，包含 \(b_i(1)=0\) 的情形。[Greenberg，第 3 节 Jacobi 和的理想分解](https://www.numdam.org/item/CM_1980__42_3_345_0/)

取 \(s=2\)，此时 \(b_3(2)/b_3(1)=3,\ b_9(2)/b_9(1)=639/17\)。其差
\[
               \frac{639}{17}-3^3=\frac{180}{17}\ne0\bmod p .
\]
若 \(u\) 在两个商均有满足第 3 节当地十层条件的 Kummer 代表，且底域的低权条件如第 3 节，则 (7) 在两商给出两条独立等式，迫使
\[
             {\cal M}_\alpha(u)=0,\qquad u C_9=0 .
\]
这个比较利用 (4) 对定义系统的独立性，不需将两商的坐标函数 \(f_3,f_6\) 逐项认作相同。一般商的六个排列在 \(J_2\) 上已给两个独立的有理模 \(p\) 核元素，侧素矩阵行列式为 \(-35\)。因此若第二情形反例的 \(\dim A=2\)，两商逐权的首层单射均满，每个 \(j\le e-10\) 都能将同一 \(u\in A_{j+1}^*\) 用于上述两式；两个商的低阶字符分别是固定字符的标量倍，故 (6) 中低阶的杯积校正对两商都消失。结合第 3 节的尾权说明，得到
\[
                    C_9(U)=0,\qquad
        N(\ker D^3|_{\bar B})\subseteq A_{-8}.                       \tag{8a}
\]
特别在 \(A_{-8}=0\) 时（包含 Vandiver 情形），此三次增广核的范数也必须为零。[一般商的两条有理局部核与 \(J_2\) 的实际点](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

这给出该次数 \(p\) 域的数值下界。由 \(\bar B/D\bar B\simeq NB\)，\(\bar B\) 的 \(\mathbf F_p[D]\) 幂零 Jordan 块个数为 \(\dim NB\)。每个长度至多 \(k\) 的块在 \(N(\ker D^k)\) 中贡献一个独立的头部，较长块的核已包含在 \(D\bar B\) 中。当 \(\alpha|_{\mathfrak p}\ne0\)，\(NB=A\)，故恰有两个块。由 (3) 块长均至少为三，由 (8a) 知 \(A_{-8}=0\) 时两块均至少为四。因此 \(\bar B\) 有模商 \((\mathbf F_p[D]/D^4)^2\)，特别其 \(p\) 秩至少八。若 \(A_{-8}\ne0\)，反射和总秩二给谱 \(\{-8,9\}\)，尤其 \(\dim A_{-8}=1\)；至多一块可长三，故 \(\dim\bar B\ge7\)。当 \(\alpha|_{\mathfrak p}=0\)，\(\alpha\ne0\) 本身保证 \(A_3\ne0\)，从而由同一反射排除 \(A_{-8}\ne0\)。此时 \(NB=\ker\alpha\) 为一维，唯一的块至少长四。

## 5. 整圈进位检验底域字符能否提升至 \(p^2\)

令 \(T\in J(\mathbf Q)\cap p^2J(\mathbf Q_p)\setminus pJ(\mathbf Q)\) 为指定的深本原点，不假设底域类秩为二。其 \(j<e\)，故 \(R_v\in\varpi^{2e-j}M_v\subseteq\varpi^{e+1}M_v\)。在长度 \(e+1\) 选取生成元 \(P\) 使 \(\varpi^eP=P_1\)，以 \(O/\varpi^{e+1}\) 的标量表示余循环 \(F=\partial_{\varpi^{e+1}}R\)，并校准为野素恒零。对 \(y\in\mathbf F_p\) 用整数 \(0,\ldots,p-1\) 中的代表 \(\widehat y\)。唯一地写
\[
 F(g)=\sum_{r=0}^e\widehat f_r(g)\varpi^r,\qquad
 \rho(g)=1+\sum_{i=1}^e\widehat r_i(g)\varpi^i
              \pmod{\varpi^{e+1}},\qquad f_0=u .
\]
此前计算均在 \(\mathbf F_p\) 代数内；过整圈后必须计入整数最低位的进位。置 \(\kappa_u(g,h)=(\widehat u(g)+\widehat u(h)-\widehat u(gh))/p\bmod p\)。将 \(F(gh)=F(g)+\rho(g)F(h)\) 在 \(\varpi^e=-p\) 处比较，只有最低坐标的整数进位仍落在可见范围，故
\[
         d f_e=\kappa_u-\sum_{i=1}^e r_i\cup f_{e-i},\qquad
         \beta_c(\widetilde u)
          =\left[\sum_{i=1}^e r_i\cup f_{e-i}\right]
                    \in H^2_c(K,\mathbf F_p).                        \tag{9}
\]
此处 \(\beta_c\) 由平凡系数 \(0\to\mathbf F_p\to\mathbf Z/p^2\to\mathbf F_p\to0\) 定义。和式中的每一项指相应函数的二次 cochain，整个和才是所需余循环。所有 \(f_r\) 在野素恒零，故等式保留紧支撑条件。

若 \(a\in U\) 由 \(a\mathcal O_{K,S}=\mathfrak a^p\) 表示，(9) 的和与 \(a\) 的对偶值为 \(\pm u([\mathfrak a])\)。理由是对偶连接映射来自 \(0\to\mu_p\to\mu_{p^2}\to\mu_p\to0\)。在 Kummer 的元素、理想复形中先把 \(a\) 提升至模 \(p^2\) 的元素，其理想赋值除以 \(p\) 给出 \(\mathfrak a\)，所得连接像是 \([\mathfrak a]\bmod p\)，符号取决于复形约定。等价地，在局部化后的 Dedekind 环上以线丛的 \(p\) 次幂平凡化表示 \(a\)，连接类就是其底线丛在 \(\operatorname{Pic}/p\) 中的像。特别地真实 \(S\) 单位配此和均为零。[算术对偶与连接映射](https://www.jmilne.org/math/Books/adt.html)

设 \(A_K=\operatorname{Cl}(K)\{p\}\) 为底数域的有限 \(p\) 类群。由紧支撑长正合列和单一野素，
\[
 \begin{split}
 \beta_c(\widetilde u)=0
 &\ \Longleftrightarrow\
 u\text{ 可提升为 }A_K\longrightarrow\mathbf Z/p^2\\
 &\ \Longleftrightarrow\
 u\text{ 杀 } A_K[p]\text{ 在 }A\text{ 中的像}.          \tag{10}
 \end{split}
\]
非零 \(u\) 的提升自动满射。这给出底域存在相应 \(p^2\) 次循环分裂类域的精确检验。深本原点提供的是 (9) 的具体右侧。若底域类群为初等群，(9) 对每个非零 \(u\) 反而必非零；要由费马方程反证这种情形，须令同一个和的类消失。目前 (2)、(7) 只控制这些高次项中的部分组合。

## 6. 整圈插值迫使第一圆分层的半圆分特化

假定第二情形有本原反例，\(\dim A=2\)，且在两个单位坐标各能选一颗侧素 \(q_i\)，使 \(v_p(q_i^{p-1}-1)\le H-1\)，其中 \(H\) 为非单位坐标的 \(p\) 赋值。对每个 \(1\le s\le p-2\) 且 \(s^2+s+1\ne0\bmod p\)，一般商 \(J_s\) 的两维有理局部核有当地 \(p^2\) 可除的代表。饱和的两维平面已满取 \(W(J_s)\)，故对任何权 \(d\) 及任何 \(u\in A_d^*\) 可在该几何输入中选取代表。取其权 \(-(d-1)\) 原像后野素深度 \(\ge2e-(d-1)\ge e+1\)。以下先假定 \(p\equiv2\bmod3\)，这时上述参数正好有 \(p-2\) 个。[一般商的第二层及侧素条件](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md) · [整圈以前的逐阶插值](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md)

写
\[
    \kappa(g)=(\chi_{\rm cyc}(g)-1)/p\bmod p\quad(g\in G_K).
\]
**定理（本稿推导）。** 上述条件下，每个 \(u\in A^*\) 满足
\[
                 \beta_c(\widetilde u)=-\tfrac12\kappa\cup\widetilde u.
                                                                         \tag{11}
\]
它等价于 \(u\) 可提升为系数 \(\mathbf Z/p^2\) 的余循环，在 \(p\) 外不分歧且在野分解群上为零，其中 \(g\) 作用为 \(1+p\kappa(g)/2\)。与 (10) 相比，(11) 的作用包含半个圆分特征。

**插值与进位。** 固定 \(d,u\)，对所有参数和全部权上有限组基的深代表，取一个共同的有限正规域 \(\Omega\)，使相应的至第 \(e+1\) 层的余循环与标量都在其上分解。再并入 \(K\) 的初等分裂类域。该域在 \(K\) 上为 \(p\)-扩张。在固定野素上取一个 \(\Delta\) 补群，就能保持同一处的严格局部零条件。以下使用这个有限群上的连续 cochain 空间；其在 \(S\) 外不分歧、在指定分解群恒零的普通一次字符恰为 \(A^*\)。选择一次函数空间到这些普通字符的 \(\Delta\)-等变线性投影。在其核上，平凡系数微分 \(d_{\rm coh}\) 单射。取线性的逆于其像上，再线性延拓到二次函数空间，记为 \(H_0\)。

对每个 \(s\)，将第 5 节的 \(F_s\) 取成纯权、严格局部为零的代表。依次用别的权的深代表将 \(f_1,\ldots,f_{e-1}\) 投影到普通字符的部分减为零。第 \(r\) 次减去的是一个长度 \(e+1-r\) 的实际余循环乘 \(\varpi^r\)，其所需首坐标在权 \(d+r\bmod e\)，由该商所有权都有当地 \(p^2\) 深代表而可实现。这个改动保留已确定坐标。即使 \(d+r\) 绕过一整圈，从权 \(d+r\bmod e\) 取得的深代表也有至少 \(e+1\) 的剩余深度。对 \(1\le r<e\)，各数字的取代表与权投影相容到该坐标，因为相差的 \(p\) 倍只从第 \(e\) 层起生效，而首坐标固定为 \(u\)。

置参数 \(X\)。由第 4 节，
\[
 L_i(X)=b_i(X)\gamma_i,\qquad b_i(X)=1+X^i-(1+X)^i
       \quad(i=3,5,\ldots,e-1).
\]
除这些奇次项外，\(\log\rho_X\) 在第 \(e\) 次的权零系数为常函数 \(-\kappa/2\)：\(\rho\bar\rho=\chi_{\rm cyc}\)，偶部对数等于 \(\log\chi_{\rm cyc}/2\)，且 \(\varpi^e=-p\)。设 \(r_i(X)\) 为取指数后的 \(i\) 次系数。对 \(i<e\)，\(\deg r_i\le i-1,\ r_i(0)=0\)。在第 \(e\) 次，除常数项外每项含至少两个奇次因子，故
\[
               \deg r_e\le e-2,\qquad r_e(0)=-\kappa/2 .
\]
形式指数在这一级只需 \(k\le e/3<p\) 的阶乘。即使更大的 \(k!\) 含 \(p\)，其相应项的 \(\varpi\) 赋值至少 \(3k-e\,v_p(k!)\ge2k\)（\(k\ge p\)），故不会进入截断。

起于 \(f_0(X)=u\)，用 \(H_0\) 对下级余循环方程求规范解，递推得到 \(\deg f_r(X)\le r-1,\ f_r(0)=0\) 对 \(1\le r<e\) 成立。这些多项式在每个有效 \(s\) 上等于刚才校准的余循环坐标。在所有严格局部零的二次 cochain 模一次 cochain 的边界的线性商中，作
\[
 {\cal P}_e(X)=\left[\kappa_u-\sum_{i=1}^e r_i(X)\cup f_{e-i}(X)\right],
 \qquad
 {\cal P}_e(0)=\left[\kappa_u+\tfrac12\kappa\cup u\right].             \tag{12}
\]
对于 \(i<e\)，非零乘积的次数至多 \((i-1)+(e-i-1)=e-2\)。故 (12) 的次数至多 \(e-2=p-3\)。端点的进位 \(\kappa_u\) 取自固定的同一首坐标。由 (9)，(12) 在所有 \(p-2\) 个 \(s\) 处消失，所以 (12) 为零多项式。取 \(X=0\) 得 (11)。只在取常数项后才需要把这个线性商中的元素视为紧支撑上同调类。对确切符号，用作用 \(1+p\kappa/2\) 对整数提升 \(\widehat u\) 取余边界，再除以 \(p\)，所得正是 \(\kappa_u+\kappa\cup u/2\)。

**有限类群的等价形式。** 置 \(K_1=\mathbf Q(\zeta_{p^2})\)，\(B_1=\operatorname{Cl}(K_1)\{p\}\)。取 \(\sigma\in\operatorname{Gal}(K_1/K)\) 满足 \(\kappa(\sigma)=1\)，整数 \(p/2\bmod p^2\) 意指 \(p\) 乘 \(2^{-1}\bmod p\)。在 \(K_1\) 上扭曲消失，且唯一野素为主理想。结论 (11) 对全部 \(u\) 成立等价于
\[
  B_1\big/\big(p^2 B_1+(\sigma-1-p/2)B_1\big)
                         \ \simeq\ (\mathbf Z/p^2)^2 ,                 \tag{13}
\]
其中模 \(p\) 后经 \(N_{K_1/K}\) 认作 \(A\)。事实上，选 \(A^*\) 的一组基并提升。限制到 \(K_1\) 是在 \(p\) 上分裂的两个普通同态，模 \(p\) 为两个 \(u\circ N\)，因 \(K_1/K\) 全分歧而独立。它们联立满射至 \((\mathbf Z/p^2)^2\)，由余循环共轭式满足 \(\psi(\sigma b)=(1+p/2)\psi(b)\)。另一方面，\(N:B_1/(\sigma-1)B_1\to\operatorname{Cl}(K)\{p\}\) 是同构，因为 \(K_1/K\) 循环且恰有一个野素分解群，\(K_1\) 与底域分裂类域线性无交。故 (13) 左端的模 \(p\) 维数只有二，已得满射迫使同构。[McCallum–Sharifi，引理 6.1](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf)

反之，\(B_1/p^2\) 对应的分裂类域在 \(K\) 上的 Galois 群由 \(B_1/p^2\) 与野分解群的阶 \(p\) 补群构成。将 (13) 给的等变同态放在前者，将余循环在补群上取零，即得所需严格局部零的半圆分提升。对偶的纯权投影给各权相同的论断。又因 \(\iota N=\sum_{j=0}^{p-1}\sigma^j\)，在 (13) 的商中该和作用为 \(p\bmod p^2\)，故 \(\ker(\iota:\operatorname{Cl}(K)\{p\}\to B_1)\subset p\operatorname{Cl}(K)\{p\}\)。这些结论允许底域自身的类群是初等群：作为群模的例子，\((\mathbf Z/p^2)^2\) 上令 \(\sigma\) 作用为 \(1+p/2\)，其普通余不变量就是 \((\mathbf Z/p)^2\)。

也可把 (13) 写作 Iwasawa 模上的必要条件。沿圆分 \(\mathbf Z_p\) 塔取类群范数逆极限 \(\mathcal X\)，令 \(T=\sigma_\infty-1\)，\(\sigma_\infty\) 提升上述 \(\sigma\)。逐层全分歧保证范数满射，故 \(\mathcal X\to B_1\) 满射。若 \(u\) 是权 \(d\) 的非零字符，则 \(\mathcal X_d\) 的每个实际湮灭元 \(F(T)\in\mathbf Z_p[[T]]\) 均满足
\[
                 F(0)+\tfrac p2 F'(0)\equiv0\pmod{p^2}.              \tag{14}
\]
例如已知该分支为 \(\mathbf Z_p\) 且 \(T\) 作用为 \(c\in p\mathbf Z_p\) 时，必须 \(c\equiv p/2\bmod p^2\)。若要以特征理想的生成元代入，须先知道它确为该模的湮灭元。

**\(p\equiv1\bmod3\) 的剩余项。** 此时两颗非平凡三次根的参数仍缺两条同时足够深的代表。对其它 \(p-4\) 个参数执行相同规范。因每个奇次 \(b_i(-1-X)=b_i(X)\)，(12) 也关于 \(X\mapsto-1-X\) 对称。其度数仍至多 \(p-3\)，全部可能残余因此精确限制为
\[
 {\cal P}_e(X)=-(2X+1)
       \frac{X^{p-1}-1}{(X+1)(X^2+X+1)}\,{\cal P}_e(0).               \tag{15}
\]
事实上右侧分式是首一多项式，其简单根恰为 \(p-4\) 个有效参数，次数 \(p-4\) 为奇数。对称性迫使商的剩余一次因子正比于 \(2X+1\)，其常数值确定 (15) 的符号。若能在任一缺失参数验证同一规范的 (12) 消失，(11)–(14) 即得恢复。一个直接覆盖两点的条件是两颗侧素都满足 \(v_p(q_i^{p-1}-1)\le H-2\)：此时即使特殊商只给 \(p^{H-1}\) 的两个独立点，侧素仍把整体饱和损失限制在 \(H-3\)，两代表的当地深度遂仍至少为二。

**特殊商至少补出一个非零权。** 若 \(p\equiv1\bmod3\)，只假设原来的两侧 \(v_p(q_i^{p-1}-1)\le H-1\)，则某个纯权 \(u\in A^*\setminus0\) 仍满足 (11)。从而在它的权 \(d\) 上有 (13) 所述作用的一条 \(\mathbf Z/p^2\) 商。证明分三步。

1. 取一颗非平凡三次根 \(s_*\) 作为商参数。对于每个尖点 \(Q_j\)，以 \(U_j\) 表示同一尖点的两枚费马排列各自扣除 \(Q_j\) 后相加，两排列相差交换 \(a,b\)。在任一尖点重排三个坐标后，近零的光滑参数取值形如 \(-c/a(-b/a)^h\) 及 \(-c/b(-a/b)^h\)，其中 \(h\) 是该图的整数指数，参数也可同时相差相同的符号。因 \(b/a=-1+O(p^{pH-1})\)，这两个参数模 \(p^{2H}\) 互为相反数。光滑截面的整 Abel 映射及形式群加法在模 \(p^{2H}\) 只见线性项，故 \(U_j\in P^{2H}\subset p^{2H-1}P\)，\(P\) 为该商的整局部群。两侧素上的约化都是 \(\sum_k l_k-3l_j\) 倍的尖点生成元；三个 \(l_j\) 不同，故至少一个 \(j\) 使其非零。由同一侧素深度界，选出的 \(U_j\) 在有理无挠群中的整体整幂深度至多 \(H-2\)。它的自由商像非零，因为有理和当地 \(p\) 主挠为同一条当地不可除 \(p\) 的尖点线。除去最大整体整幂并校准有理挠点，得非零本原类 \(T_*\)，当地深度至少 \((2H-1)-(H-2)=H+1\)。首个 \(\varpi\) 失败权给一条非零 \(u\in A_d^*\)。其纯权原像在野素可除 \(\varpi^{e+1}\)，故在这个特殊商已有一个首坐标为 \(u\) 的**实际**严格局部零整圈余循环 \(F_*\)。本步只需这一条深类。[一般商的光滑尖点参数、两侧标签、形式群深度与挠点校准](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

2. 在作 (12) 的共同有限域中再并入 \(F_*\) 的正规分解域。对任意首坐标 \(w\in A^*\)，前述规范递推本来就逐项定义了 \(f_j(w,X)\)。在所有 \(s\ne s_*,s_*^2\) 的有效参数上，它们由实际深代表取得。对 \(1\le j\le e-3\)，多项式
   \[
      d_{\rm coh} f_j(w,X)+
                    \sum_{i=1}^{j}r_i(X)\cup f_{j-i}(w,X)
   \]
   取值于二次 cochain **本身**，次数至多 \(j-1\le e-4\)，在 \(p-4=e-3\) 个参数上为零，故恒为零。这证明在 \(s_*\) 也已为 **每一个** \(w\in A^*\) 构造出长度至多 \(e-2\) 的严格局部零余循环，坐标正是递推所得。这里用线性代数构造短提升；无需假定特殊商每个 \(w\) 都来自当地 \(p^2\) 深点。

3. 在 \(s_*\)，奇数 \(i<e\) 的 \(b_i(s_*)=1+s_*^i+s_*^{2i}\)，故若 \(3\nmid i\)，有 \(r_i(s_*)=0\)。又 \(3\mid e\)。因此整圈顶端方程 (9) 只读 \(F_*\) 的下标为 \(0\bmod3\) 的坐标。按 \(r=3,6,\ldots,e-3\) 依次校准这些坐标。若前面已匹配，由余循环关系，当前 \(r\) 坐标与 \(f_r(u,s_*)\) 的差是严格局部零的普通字符 \(w\in A^*\)。由第二步可取长度 \(e+1-r\le e-2\) 的余循环，首坐标为 \(w\)。从 \(F_*\) 减去它乘 \(\varpi^r\)，便在保持下层及首坐标的同时除去此差；这段模的指数为 \(p\)，故不引入最低位进位。如此得到对 (9) 所需全部坐标的匹配，无须校准其它同余类的坐标。于是 \({\cal P}_e(s_*)=0\)。式 (15) 的标量在 \(s_*\) 非零，故该 \(u\) 有 \({\cal P}_e(0)=0\)，即 (11)。对该 \(u\) 的单条 \(\mathbf Z/p^2\) 商由限制到 \(K_1\) 得到，证明与 (13) 的正向相同。

因此在两侧均满足 \(H-1\) 的条件下，\(p\equiv2\bmod3\) 时可取全部 \(u\)，\(p\equiv1\bmod3\) 时总能取至少一条纯权非零 \(u\)。在 \(p\equiv1\bmod3\) 且 \(A^+=0\) 时，这一条必在奇权。

**指定的二阶不规则指标。** 设权 \(d\) 为奇数，且该权已得到一条具有 (13) 所指作用的 \(\mathbf Z/p^2\) 商。仅此一条商便足以得到该权的结论。令 \(2\le r\le p-3\) 为 \(1-d\bmod e\) 的偶数代表（第一权类群为零）。令
\[
       z_r=[r-(p+1)/2]_p,\qquad k=r+e z_r .
\]
则
\[
             2k\equiv1\bmod p,\qquad p^2\mid\operatorname{num}(B_k). \tag{16}
\]
所以在 \(p\equiv2\bmod3\) 且普通 \(p\) 类群有两个不同非零奇权时，两个指定指标都必须通过 (16)。在 \(p\equiv1\bmod3\) 且 \(A^+=0\) 时，至少一个指定指标必须通过。

证明只用有限层。取 \(N=p^2\)，\(c\) 为模 \(p\) 的一个正原根，\(\sigma_a(\zeta_N)=\zeta_N^a\)。Stickelberger 定理给整湮灭元
\[
 (c-\sigma_c)\Theta_N=\sum_{\substack{1\le a<N\\p\nmid a}}
             \lfloor ca/N\rfloor\,\sigma_a^{-1},\qquad
 \Theta_N=\frac1N\sum_{\substack{1\le a<N\\p\nmid a}}a\,\sigma_a^{-1}.
\]
在 (13) 的权 \(d\) 非零满阶坐标上，\(\sigma_a\) 作用为 \(\omega(a)^d\langle a\rangle^{1/2}\bmod p^2\)，其中 \(\langle a\rangle=a/\omega(a)\)。因为 \(k-1\equiv-d\bmod e,\ k-1\equiv-1/2\bmod p\)，\(\sigma_a^{-1}\) 的标量恰为 \(a^{k-1}\bmod p^2\)。于是 \(\sum^*\lfloor ca/N\rfloor a^{k-1}\equiv0\bmod p^2\)。[Stickelberger 定理，Sharifi 讲义第 4.5 节](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

写 \(h_a=\lfloor ca/N\rfloor\)，则 \(ca-Nh_a\) 遍历同一组既约剩余。取 \(k\) 次幂和，展开至模 \(N^2\)，得
\[
 k c^{k-1}\sum\nolimits^* h_a a^{k-1}
     \equiv (c^k-1)\frac{\sum^*a^k}{N}\pmod{p^2}.
\]
Faulhaber 公式给 \(\sum^*a^k/N\equiv B_k\bmod p^2\)。确切地，整和除以 \(N\) 后的一次校正是 \(kNB_{k-1}/2\)，在此为零；更高项含 \(N^2\)，\(k+1\) 素于 \(p\)，Bernoulli 数的分母至多含一个 \(p\)。去掉 \(p\) 的倍数修正被 \(p^{k-2}\) 整除。此处非零奇权对应不规则指标，故 \(r\ge4\)（\(B_2=1/6\)），从而 \(k\ge4\)。因 \(c^r\ne1\bmod p\)，得 (16)。

**用已发表的两个整数量检验 (16)。** 写 \(S(h)=\sum_{a=1}^{(p-1)/2}a^h\)，并记作者表中的两位 \(s_r=S(r-1)/p,\ t_r=S(r+p-2)/p\bmod p\)。由 \(a^{p-1}=1+p q_p(a)\)，
\[
 \frac{2S(k-1)}p
    \equiv (3-2r)s_r+(2r-1)t_r\pmod p .                              \tag{17}
\]
又由 Bernoulli 多项式在 \(1/2\) 展开，
\[
 S(k-1)=\frac{B_k((1+p)/2)-B_k}{k}
        \equiv (2^{1-k}-2)\frac{B_k}{k}\pmod{p^2}.
\]
一次项为零，二次项所含 \(B_{k-2}(1/2)\) 在 \(p\) 处整，因为 \(r\ne2\)；三次以上即使有一个 \(p\) 分母也不影响。故 (16) 总迫使 (17) 右端为零，包括 \(2^r\equiv1\bmod p\) 的退化情况。[Hart–Harvey–Ong，第 7 节，两个半和的定义](https://arxiv.org/pdf/1605.02398)

**有限表的实际覆盖。** 对 Buhler 公布的原始文件 \(\mathrm{To163.gz}\) 逐行检查解压后 MD5，得到作者所列的 \(\mathtt{a9b0eb7c97a5e9d2163936ea145d70a6}\)。将每个首次出现的素数及其全部不规则指标逐一与 Hart–Harvey–Ong 的独立公开指标表对读，以分段筛另行检查素数的连续性。作者网页显示的 \(694\,221\) 是旧文件中不规则度二的原始行数，其中含重复行。Buhler–Harvey 论文表 1 列 \(694\,218\) 个不规则度二的素数，与新指标表符合。两份旧来源将上界的十进制数写成 \(163\,577\,356\)，按所列 \(39\cdot2^{22}\) 的正确值是 \(163\,577\,856\)。Harvey 的报告及后续论文也明确写出后一数值。旧文件共 \(9\,163\,831\) 行，最后一颗素数为 \(163\,577\,833\)。[作者数据与 MD5](https://people.reed.edu/~jpb/bernoulli/) · [Buhler–Harvey 原文表 1](https://www.ams.org/mcom/2011-80-276/S0025-5718-2011-02461-0/S0025-5718-2011-02461-0.pdf) · [Harvey 的报告](https://web.maths.unsw.edu.au/~davidharvey/talks/vandiver-talk3.pdf) · [后续论文表 1 与第 9 节](https://arxiv.org/pdf/1605.02398)

有 \(64\,200\) 行与先前记录逐字节相同。首次出现记录缺以下两个素数区间（两端计入），合计缺 \(4\,896\) 颗不规则度二的素数。后续公开表给出缺行的不规则指标，作者表示两份独立实现所得的半和余数可索取。本次不把缺行计入数值排除。[Harvey 的数据目录](https://web.maths.unsw.edu.au/~davidharvey/index.php?page=research) · [Hart–Harvey–Ong，第 7 节](https://arxiv.org/pdf/1605.02398)

| 旧表缺失的素数区间 | 缺失素数数目 | 被逐字节重放的素数区间 |
|---|---:|---|
| \(63\,917\,461\) 至 \(64\,984\,559\) | \(59\,200\) | \(62\,855\,957\) 至 \(63\,917\,459\) |
| \(153\,567\,569\) 至 \(153\,660\,851\) | \(5\,000\) | \(153\,189\,437\) 至 \(153\,284\,431\) |

旧表一共覆盖了 \(689\,322\) 个**互异**的不规则度二素数，其中 \(343\,498\) 个为 \(1\bmod3\)，\(345\,824\) 个为 \(2\bmod3\)。连续无缺口的部分到 \(63\,917\,459\)，其中分别有 \(142\,526\) 和 \(143\,782\) 个，合计 \(286\,308\) 个。对每个已覆盖素数的两个指标分别检验 (17)。对 \(p<2000\) 的全部不规则指标，又直接模 \(p^2\) 作三个半区间幂和，逐项与所读取的两位及插值值比对。[本稿复核程序](verify_half_cyclotomic_bernoulli_digit.py)

全部 \(689\,322\) 个素数中，只有下列两个指标的 (17) 为零，二者均有 \(2^r=1\bmod p\)。对此直接由 (16) 证明中的有限 Voronoi 同余求 \(B_k\bmod p^2\)。取 \(c=3,5\) 分别计算；写 \(a=x+py\)，\(1\le x<p,\ 0\le y<p\)，则
\[
 a^{k-1}\equiv x^{k-2}\bigl(x+p(k-1)y\bigr)\pmod{p^2},\qquad
 \lfloor ca/p^2\rfloor=\sum_{j=1}^{c-1}{\bf1}_{c(x+py)\ge j p^2}.
\]
固定 \(x,j\) 后满足不等式的 \(y\) 为连续尾段，按其长度及整数和累加即得到下表。两次取 \(c\) 给相同结果。

| \(p\) | \(r\) | \(B_k/p\bmod p\) |
|---:|---:|---:|
| \(130\,811\) | \(52\,324\) | \(122\,668\) |
| \(599\,479\) | \(359\,568\) | \(175\,864\) |

因此每一个被覆盖的素数，其两个指标各自都违反 (16)。Hart–Harvey–Ong 在该区间已经验证 Vandiver 及普通 \(p\) 类群的结构为 \((\mathbf Z/p)^{i_p}\)。合用本节定理，对上述 \(689\,322\) 个素数排除两个单位坐标都能提供 \(v_p(q_i^{p-1}-1)\le H-1\) 的第二情形。由于 \(H=3\) 时两侧均必有这样的素数，对它们完整排除 \(H=3\)。若还有第二情形，则 \(H\ge4\)，且至少一个单位坐标的**每一颗**素因子 \(q\) 都满足 \(p^H\mid q^{p-1}-1\)。[普通类群结构的发表验证](https://arxiv.org/pdf/1605.02398) · [两侧见证素及 \(H=3\) 的证明，第 1 节](FERMAT_TWO_INDEPENDENT_SIDE_ROWS_AND_LOCALIZATION_KERNEL.md)
