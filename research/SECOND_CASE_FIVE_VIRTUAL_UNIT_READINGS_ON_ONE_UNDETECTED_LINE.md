# 秩八单盲根式线的五个实伪单位读数

设 \(K=\mathbf Q(\zeta_p),\ F=K^+,\ N=p-1,\ g=N/2\)，令 \(S\) 由野素和无穷处组成。记 \(r_j=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)^{(\omega^j)}\)，下标模 \(N\)。假设普通类群总秩为八，其负部恰有四条不同的一维特征线，且只有一条奇权 \(u\) 的第一层圆分 \(p\)-单位杯积投影全零。称它为盲权。对于非零奇权 \(j\)，取 \(U_j\) 为对应的实不分歧 Kummer 根式线的生成元；\(U_j\) 的特征权为 \(1-j\)。

**定理【本稿推导】。** 四个奇权可记为 \(u,-u,v,w\)。只要第 2 节表内五项中任意一项非零，每个规范第二情形实态的全部范数比 \(n_i/n_j\) 都在 \(F\) 有 \(p\) 次根，给出原域严格下降。五项同时为零，等价于所有实伪单位测试在这条根式线上的**可变边系数**全零。它们由底域圆分数、普通理想的 Artin 符号及一次基底选择决定，与实态的两坐标无关。

## 1. 从四个奇权到一条实际根式线

反射不等式给 \(r_{1-j}\le r_j\)。实部、负部的秩均为四，故逐项都有 \(r_{1-j}=r_j\)。单重奇权若有 \(r_{1+j}=0\)，其圆分杯积投影由 Wake–Wang-Erickson 推论 5.1.2 与 Fukaya–Kato 的底层相容性非零。由 \(u\) 盲，必有 \(r_{1+u}=1,\ r_{-u}=1\)。奇自反权如存在，它来自虚二次子域 \(\mathbf Q(\sqrt{-p})\)，其类数小于 \(p\)，从而 \(u\ne-u\)。以 \(v,w\) 标记另两权，允许 \(w=-v\)。权 \(1,-1\) 的普通奇类群均为零。[逐权生成、反射与二次权](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

在一份规范实态中取 \(V_X=[n_i/n_1]\)，其中 \(X=i^2\in\Gamma=(\mathbf F_p^\times)^2\)。四单权的逐目标消元定理用同一对坐标的边方程分别消去已检出的 \(-u,v,w\)，故存在函数 \(q:\Gamma\to\mathbf F_p\) 使
\[
                       V_X=q(X)U_u,\qquad q(1)=0.                  \tag{1}
\]
该消元所需的大素数条件已满足。确实 \(h^+=4\)，Hart–Harvey–Ong 的有限范围检查给 \(p>2^{31}\)。四列界 \(C(4)=1073\)，支撑界 \(K(6)=1925,\ K(12)=14651\)，所以 \(g>\max\{2C(4),K(12)+C(4),3K(6)+2\}=15724\)。这一步仅使用另外三条线的检测。[四单权定理第 3 节](SECOND_CASE_FOUR_SIMPLE_WEIGHTS_AND_THE_TWO_REFLECTION_CENTERS.md) · [Hart–Harvey–Ong](https://doi.org/10.1090/mcom/3211)

## 2. 五个固定读数及其完备性

写 \(\mathcal V=H^1_S(K,\mu_p)^+\) 为实伪单位空间。由二次扩张的限制和范数，实幂类都可取 \(F^\times\) 中的代表，且在 \(p\) 外的赋值都是 \(p\) 的倍数。对每个 \(j\in\{u,-u,v,w\}\)，取 \(W_j=\mathcal V^{(\omega^{1-j})}\) 及 \(Z_j\in W_j\) 使 \(U_j,Z_j\) 为一组基。事实上，普通类群与 \(S\)-类群相同，因唯一野素为主。实伪单位 Kummer 正合列的单位项在每个非平凡偶权上一维，类群 \(p\)-挠项在特征权 \(1-j\) 上也一维，故 \(\dim W_j=2\)。在其余非平凡偶权 \(\ell\) 上，类群项为零，单位线由 \(\theta_\ell=e_\ell[1-\zeta_p]\) 生成；平凡权由 \([p]\) 生成。等价地，在四个例外偶权上 \(\theta_{1-j}=0\)。[实伪单位正合列](SECOND_CASE_FOUR_SIMPLE_WEIGHTS_AND_REAL_VIRTUAL_UNIT_TESTS.md) · [Sharifi，§2 的逐权圆分单位判据](https://www.math.ucla.edu/~sharifi/publ/conjecture.pdf#page=3)

用 \(B_z(c,U_u)\) 表示 \(z\cup c\) 在 \(U_u\) 的不分歧 Artin 字符下的值，固定 \(\zeta_p\) 将其记作 \(\mathbf F_p\) 元素。对 \(z\in W_j\) 令 \(s_j\) 为 \(u+j\bmod N\) 在 \(0,2,\ldots,p-3\) 中的代表，并令
\[
 L_j(z)=
 \begin{cases}
    B_z(\theta_{s_j},U_u),&4\le s_j\le p-3,\\
    0,&s_j=0\text{ 或 }2 .
 \end{cases}                                                      \tag{2}
\]
后两种情形的零是可变系数的约定：平凡权汇入固定项，权二的不同分母差恒零。只有 \(s_j\) 能进入这一投影，因为辅助输入和圆分输入的权之和必须等于杯积靶的权 \(u+1\bmod N\)。

| 辅助特征权 | 有效圆分权的代表 | 需检验的标量 |
|---|---|---|
| \(1-u\) | \(2u\bmod N\) | \(L_u(Z_u)\) |
| \(1-v\) | \(u+v\bmod N\) | \(L_v(U_v),\ L_v(Z_v)\) |
| \(1-w\) | \(u+w\bmod N\) | \(L_w(U_w),\ L_w(Z_w)\) |

余下的 \(1+u\) 特征对应 \(j=-u\)，其 \(s_{-u}=0\)，故整个 \(W_{-u}\) 都没有可变读数。\(j=u\) 时，由 \(B_z(c,U)=-B_U(c,z)\) 对不分歧实根式 \(z,U\) 成立，得到 \(L_u(U_u)=0\)。该交替性来自杯积的反交换和循环 Kummer 扩张的理想范数公式。其余实伪单位权全部由圆分类生成，因 \(u\) 盲，其可变杯积读数全零。这证明表的完备性。另有某个 \(s_j=2\)，或 \(s_j\) 恰落入圆分类为零的例外权时，按 (2) 对应项直接为零。改变根式线生成元或各补基 \(Z_j\) 不影响五项是否同时为零。[边等式与交替性，第 9–11 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

## 3. 从任一非零读数取得全部根

选出表中的非零项，辅助输入记为 \(z\)，有效权记为 \(s\)，标量记为 \(L\)。原规范态的每条边都有归一化方程。由于所有 \(V_X\) 已位于同一条直线，交替的分母修正 \(B_z(V_Y,V_X-V_Y)\) 全部为零；固定的状态泛函限制于这条直线后只是一个标量 \(T\)。故对于任意不同的 \(X,Y\) 都有
\[
        \bigl(T+Lf_s(X,Y)\bigr)\bigl(q(X)-q(Y)\bigr)=0,\qquad
        f_s(X,Y)=\sum_{i=1}^{s/2-1}2\binom{s}{2i}X^iY^{s/2-i}.   \tag{3}
\]
此步允许 \(z\) 为实伪单位。它与实际补数在非野素处的赋值为 \(p\) 的倍数，野素的二元 Hilbert 符号则因两输入为实类而平凡，理由是复共轭固定两幂类却在 Hilbert 符号的值群 \(\mu_p\) 上取逆。真实范数给出的全局 Artin 零化还用到不分歧根式扩张在野素分裂，已在补数引理中证明。[任意实伪单位的逐素条件和 Artin 计算，第 7、9、11 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md)

单权混合频率分类用于 (3)，在 \(s\ge8\) 时给 \(q\) 恒定。在 \(s=4,6\) 时得到 \(q(X)=c+d/X\)。若 \(d\ne0\)，所有 \(q(X)-q(Y)\) 在 \(X\ne Y\) 时都非零。因此固定 \(Y\)，\(T+Lf_s(X,Y)\) 会有 \(g-1\) 个根。其次数恰为 \(s/2-1\)，最高项系数为 \(Ls(s-1)Y\ne0\)，而 \(s\le p-3\) 给 \(s/2-1<g-1\)，矛盾。故低权也只有常数解。由 \(q(1)=0\) 得所有 \(V_X=0\)。原实域的全部范数比于是开根，可以任选两不同标签得到严格更小的根理想支撑。[单权分类，第 2 节](SECOND_CASE_TRIANGLE_RELATIONS_FOR_COMMON_COORDINATE_CUP_VALUES.md) · [原域严格后继](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md)

原式 (3) 还说明五项同时为零时保留了什么。若此时有两个标签 \(q(X)\ne q(Y)\)，则对每个实伪单位 \(z\)，相应的固定状态泛函也必须在 \(U_u\) 上为零；这项必要条件仍涉及该状态。单野素的局部 Hilbert 符号全部为一，不能给出表中标量的非零证明。它们可由 McCallum–Sharifi 的全局理想范数公式评价。此处尚未证明所有秩八单盲谱都有一个非零表项。第一情形在上述负部秩四时由独立的 Eichler 判据排除。[McCallum–Sharifi，定理 2.4](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=7) · [Gras，定理 3.14](https://www.numdam.org/item/10.5802/pmb.a-128.pdf#page=24)

## 4. 从整数起点出发时固定项也可确定

**命题【本稿推导】。** 若上述五个标量全为零，则在整数起点及其沿任意真实开根边可达的每个后继，对每个实伪单位 \(z\) 与每条有向边 \(a,b\) 均有
\[
                         B_z([w_{ab}],U_u)=0 .
\]
因此只在这条线上检验当前的二元杯积方程，即使保留每个分母的固定项，也不能强迫一条边开根。

令 \(P_i=[x_i-t]\)，\(\bar P=g^{-1}\sum_iP_i\)，\(E=\mathbf F_pU_u\)。四权消元给出所有 \(P_i-P_j\in E\)，故 \(P_i-\bar P\in E\)。令 \(D_{ab}=[x_a-x_b]-2[p]\)，并以 \(\mathcal D\) 表示全部 \(D_{ab}\) 的张成空间。五标量的完备性与 \(D_{ab}=\sum_{s\ge4}f_s(a^2,b^2)\theta_s\) 给出 \(B_z(\mathcal D,U_u)=0\)。交替性给出 \(B_z(E,U_u)=0\)。在整数起点，有精确乘积 \(\prod_i(x_i-t)=-p^{-1}(C/(A+B))^p\)，故 \(\bar P=2[p]\)。若边 \(a,b\) 在原域开根，后继的平均类满足
\[
       \bar P'-2[p]=2(\bar P-2[p])-2D_{ab}+2(P_b-\bar P).
\]
归纳得每个可达态均有 \(\bar P-2[p]\in\mathcal D+E\)。实际补数类为 \([w_{ab}]=D_{ab}-(\bar P-2[p])-(P_b-\bar P)\)，也在 \(\mathcal D+E\)，命题得证。论证只沿已经取得真实根的边取后继，未假设这样的边一定存在。[平均类与后继的代数恒等式，第 4 节](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)
 
## 5. 带一个有理坐标的原域方程

在本专题的秩八单线假设下，令 \(x=(2-\zeta_p-\zeta_p^{-1})^{-1}\)。选 \(E\) 的一个实代表 \(\epsilon\in F^\times\)，使 \(N_{F/\mathbf Q}\epsilon=1\)。这样的选择总能做到。若 \(\sigma\) 生成 \(\operatorname{Gal}(F/\mathbf Q)\)，则 \(E\) 是非平凡特征线，\(\sigma-1\) 在其上可逆。对任一代表 \(U\) 取 \(\sigma(U)/U\)，其范数恰为一且仍生成原线。当原线能由普通单位生成时，这样选出的 \(\epsilon\) 也是普通单位。

**等价判据【本稿推导】。** 存在指数 \(p\) 的本原非零第二情形整数解，当且仅当下列 \(p\) 个方程中有一个解满足所示的域及赋值条件：
\[
 z^2+4x-1=4p^2\epsilon^c y^p,\qquad
 0\le c<p,\quad z\in\mathbf Q,\quad v_p(z)<0,\quad y\in F^\times .
 \tag{4}
\]
这里 \(p\) 个方程均只涉及 \(F\) 中的元素。它们使用同一个有理数 \(z\) 贯穿所有实嵌入。

设 \(A^p+B^p=C^p\)，取 \(p\mid C\) 的排列，令 \(t=AB/(A+B)^2,\ z=(A-B)/(A+B)\)。互素性和 \(A+B\equiv C\bmod p\) 给 \(v_p(z)<0\)。由第 4 节的整数初值与 \(P_i-\bar P\in E\)，有 \([x-t]=2[p]+c[\epsilon]\)。于是 \(x-t=p^2\epsilon^c y^p\)，再用 \(1-4t=z^2\) 得 (4)。此步同样包含 \(c=0\)。

反过来，给定 (4)，将 \((1+z)/(1-z)\) 写成既约整数比 \(A/B\)。因 \(v_p(z)<0\)，\(z\ne\pm1\)，故 \(A,B,A+B\) 均非零，且 \(p\mid A+B\)、\(p\nmid AB\)。于是 \(x-AB/(A+B)^2=p^2\epsilon^c y^p\)。圆分因子逐一相乘给出
\[
 N_{F/\mathbf Q}\!\left(x-\frac{AB}{(A+B)^2}\right)
       =\frac{A^p+B^p}{p(A+B)^p}.
\]
右侧原域表达式的范数是 \(p^{2g}(N_{F/\mathbf Q} y)^p\)。用 \(2g+1=p\)，得到
\[
             A^p+B^p=\big(p(A+B)N_{F/\mathbf Q}y\big)^p .
\]
括号内是有理数，其 \(p\) 次幂为非零整数，故它本身是非零整数 \(C\)。模 \(p\) 得 \(p\mid C\)，且 \(\gcd(A,B)=1\) 已给本原性。对出现负号的坐标移项即得通常的正整数形式。

在实际求解 (4) 时，设 \(D=-v_p(z)>0\)。因 \(F\) 在 \(p\) 处全分歧且 \(N\epsilon=1\)，有 \(v_\kappa(\epsilon)=0\)。由 \(v_\kappa(x)=-1\)、\(v_\kappa(p)=g\)，方程给
\[
       p\,v_\kappa(y)=-(p-1)(D+1),\qquad D\equiv-1\bmod p.
\]
给定满足 \(v_p(z)<0\) 的有理 \(z\)，(4) 在野处有根的充要条件是 \(z/(2p)\in\mathbf Q_p^{\times p}\)，与 \(c\) 无关。事实上 \(\epsilon\in E\) 在野处可开根，而 \(1+(4x-1)/z^2\) 与一之差的 \(\kappa\) 赋值为 \(2gD-1\ge g+1\)。该主单位在实完成中为 \(p\) 次幂，因为对数把 \(1+\kappa\mathcal O\) 同构到 \(\kappa\mathcal O\)，且 \(v_\kappa(p)=g\)。剩下的是 \((z/(2p))^2\) 的幂性；用 \(p\) 为奇数及 \([F_\kappa:\mathbf Q_p]=g\) 与 \(p\) 互素可降回 \(\mathbf Q_p\)。

特别地，对 \(c=0\) 和任意有限组有理素数，能找**同一个有理数 \(z\)** 通过该组全部地方以及野处的开根检验。令 \(M\) 为所选素数及 \(p\) 的不重复乘积，取 \(z=2p/M^{mp}\)。当 \(m\) 充分大时 \(v_p(z)<0\)，而在每个所选上素处 \(1+(4x-1)/z^2\) 充分接近一，属于当地开子群 \(F_\mathfrak q^{\times p}\)。同时 \((z/(2p))^2=M^{-2mp}\) 已是有理 \(p\) 次幂。实处因 \(p\) 为奇数总可取根。这一构造只在指定完成中给出 \(y\)。一般 \(p\) 上排除 (4) 仍须证明不存在**一个原域中的** \(y\) 与同一个 \(z\) 配合。上述等价只在整数起点成立。[原来的标签乘积与平均类](FERMAT_TWO_CASES_AND_THE_COMMON_COORDINATE_NORM_MATRIX.md)
