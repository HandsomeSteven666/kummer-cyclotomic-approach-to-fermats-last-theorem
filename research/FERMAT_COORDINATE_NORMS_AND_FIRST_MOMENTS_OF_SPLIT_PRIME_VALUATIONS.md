# 三条坐标因子的范数方程与分裂素赋值的一次矩

设 \(p\ge59\)，沿用第一情形满剩余次数秩一的假想本原点 \(a^p+b^p+c^p=0\)。置 \(V=a^{2p}+a^pb^p+b^{2p}\)，\(F=\mathbf Q(\rho)\)，\(E=F(\zeta_p)\)，\(M=E(\sqrt[p]V)\)。取 \(\rho\) 为本原三次根，\(\sigma(\sqrt[p]V)=\zeta_p\sqrt[p]V\)，\(S=\{v\mid p\}\)。令 \(\Delta=\mathrm{Gal}(E/F)\)，\(\iota\) 固定 \(\zeta_p\) 并交换两三次根，\(\chi_j=\varepsilon\omega^j\)，其中 \(\varepsilon(\iota)=-1\)。固定前稿的公共素取向 \(q=\pi\bar\pi,\ z=\pi/\bar\pi\)。以下各推论均为【本稿推导】。

取 \(W_1=a-\rho\zeta_pb,\ W_2=b-\rho\zeta_pc,\ W_3=c-\rho\zeta_pa\)。用 \(\mathbf F_p[\Delta\times\langle\iota\rangle]\) 中 \(\chi_2\) 幂等元的非负整数系数代表作用于 \(W_i\)，得到实际代数整数 \(\alpha_i\)。其主理想 \((\alpha_i)=\mathfrak a_i^p\)，\(\mathfrak a_i\) 只支撑在 \(V\) 的非零相位素上。每个 \(\alpha_i\) 都是 \(M/E\) 的元素范数。后一点在 \(p\) 用完全分裂，在 \(q\) 用剩余单位只有权一、在三用 \(\iota\) 惯性，其余不分歧处用赋值被 \(p\) 整除，最后应用循环 Hasse 范数定理。若 \([\alpha_i]=0\) 则直接取底域中的 \(p\) 次根。[坐标根理想与二阶导数](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md) · [各处分歧及范数验证，§1](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

**主要结论。** 每个非零相位素都在 \(E(\sqrt[p]{V/3})/E\) 完全分裂。因此对应非零坐标差的 \(\alpha_i\) 在每个有限完成有整范数原像，在 \(M\) 中却没有代数整数范数原像。局部比较用到已证明消失的 \(\chi_{p-3}\) 类群分量，证明在第 4 节。

## 1. 任一范数解都满足的加权等式

记 \(\xi_z\) 为 \(M(\sqrt[p]z)/M\) 的 Artin 字符，通过 \(\zeta_p\) 记值于加法群 \(\mathbf F_p\)。该扩张处处不分歧且在 \(S\) 分裂。它在删去 \(S\) 的 \(p\)-类群上只检测 \(\chi_1\) 分量 \(X\simeq C_p\)。对 \(M/E\) 中分裂的任一非野素 \(\mathfrak l\)，任取 \(\mathfrak P\mid\mathfrak l\)，令
\[
 t_{\mathfrak l}=\xi_z(\mathfrak P),\qquad
 m_{\mathfrak l}(y)=\sum_{j=0}^{p-1}j\,v_{\sigma^j\mathfrak P}(y)\pmod p .
\]
因为 \(z\in E\)、\(\mu_p\subset E\)，同一 \(\sigma\)-轨道上 \(t_{\mathfrak l}\) 恒定。当 \(Ny\) 是伪单位时，变更初始上素只给一次矩加上 \(\sum_jv_{\sigma^j\mathfrak P}(y)\) 的倍数，该和被 \(p\) 整除。定义
\[
                         I(y)=\sum_{\mathfrak l} t_{\mathfrak l}m_{\mathfrak l}(y).
                                                                         \tag{1}
\]
和式对 \(E\) 的上述分裂素求和，仅有限项有贡献。对任意三组精确元素范数解 \(Ny_i=\alpha_i\)，存在与解的选择无关的同一 \(\lambda\in\mathbf F_p^\times\)，使
\[
 (I(y_1),I(y_2),I(y_3))=\lambda\,(a-b,\ b-c,\ c-a)\pmod p .            \tag{2}
\]
这条公式直接限制范数解本身的除子。特别地，非零坐标差所对应的每一组解，都有一整轨道使 \(t_{\mathfrak l}\ne0\)，且至少两颗不同上素的赋值非零模 \(p\)。

**证明。** 对任意 \(\alpha\) 如上写 \((\alpha)=\mathfrak a^p\)，\(Ny=\alpha\)。对全体有限素存在分式理想 \(\mathfrak B\) 使
\[
                        (y)=j\mathfrak a\,\mathfrak B^{\sigma-1},
                        \qquad j=j_{M/E}.                               \tag{3}
\]
确实 \(N((y)/(j\mathfrak a))=1\)。在一元轨道上其赋值为零，在分裂的轨道上赋值和为零，逐轨道解相邻差分即得。将 (3) 送至理想类给 \((\sigma-1)[\mathfrak B]=-j[\mathfrak a]\)。

在 \(S\)-类群的 \(\iota\) 负 \(p\) 部，\(X\) 具有 \(\chi_1\) 权，\(Y\) 被 \(\sigma\) 固定，且
\[
  \sigma-1:X\xrightarrow{\sim}Y_2[p]=j(C_2[p]),\qquad
  C_2=\mathrm{Cl}(E)\{p\}^{\chi_2}
\]
是两条阶 \(p\) 直线间的同构。\(C_2\) 循环且 \(j\) 在其阶 \(p\) 子群上单射。因此 \(\xi_z(\mathfrak B)\) 由 \([\mathfrak a]\in C_2[p]\) 通过一个固定非零线性映射决定。[秩一时的差分与权二延拓，式 (1)](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [属域字符及根理想，§§8–9](FERMAT_PURE_FIELD_RELATIVE_UNITS_AND_THE_UNIQUE_RAMIFIED_LIFT_OBSTRUCTION.md)

计算 \(\xi_z(\mathfrak B)\)。非野一元轨道若不分歧，则 \(M/E\) 的当地不分歧次数为 \(p\)，底域单位在其剩余域全部成为 \(p\) 次幂，故在 \(z\) 为单位处其读数为零。分歧位仅可能在 \(q,3\)，两处的 \(z\) 已在 \(M\) 当地可开根。野素也分裂于属域。对于分裂轨道，令 \(b_j=v_{\sigma^j\mathfrak P}(\mathfrak B)\)，\(d=v_{\mathfrak l}(\mathfrak a)\)，则 \(v_{\sigma^j\mathfrak P}(y)=d+b_{j-1}-b_j\)。乘以 \(j\) 并求和模 \(p\)，用 \(p\mid\sum j\) 得 \(m_{\mathfrak l}(y)=\sum b_j\)。乘 \(t_{\mathfrak l}\) 后正好是该轨道对 \(\xi_z(\mathfrak B)\) 的贡献，故 (1) 等于 \(\xi_z(\mathfrak B)\)。

最后，权二伪单位 \([\alpha_i]\) 与 \([\mathfrak a_i]\) 在同一条线上的对应是同构。三条边的二阶局部导数共同去掉一个非零因子后依次为 \(a-b,b-c,c-a\)，且不全为零。于是得到 (2)。如果一条轨道对 (1) 贡献非零，其赋值和为零模 \(p\)，所以单个非零系数不够。[三条实际边的二阶导数，式 (9)](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md)

## 2. 只允许坐标因子及指定分母的范数

设 \(T\) 是有限组有理素，包含全部 \(V\) 的素因子；以后也用 \(T\) 指它们的全部上素。\(U_{L,S\cup T}\) 表示 \(L\) 中在这些素以外处处为单位的元素。取整数 \(r_1,r_2,r_3\)，置 \(A=\prod_i\alpha_i^{r_i}\)。有精确判据
\[
 A\in N_{M/E} U_{M,S\cup T}
 \quad\Longleftrightarrow\quad
 \begin{cases}
 \text{恒成立},&\text{若 }T\text{ 有一颗上素使 }z\text{ 在 }M\text{ 当地不可开 }p\text{ 次根},\\
 \sum_i r_i(a_i-a_{i+1})=0\bmod p,&\text{否则},
 \end{cases}                                                           \tag{4}
\]
其中 \((a_1,a_2,a_3,a_4)=(a,b,c,a)\)。当 \(T\) 仅取 \(V\) 的素时，第一行等价于至少一颗实际 \(\ell\mid V,\ \ell\ne3,p,q\) 同时满足
\[
 \ell\equiv1\bmod p,\qquad
 (V/\ell^{v_\ell(V)})^{(\ell-1)/p}=1\bmod\ell,\qquad
 3^{(\ell-1)/p}\ne1\bmod\ell .                                         \tag{5}
\]
因而，没有这样的原素时，任一非零坐标差对应的每个范数解在 \(pV\) 以外都有分母。这个结论允许另外再删去 \(3qabc\) 和三对坐标的 \(2p\) 次幂差的所有素。

**证明。** 无检测素时，若解是 \(S\cup T\) 单位，(1) 的每一项都为零；对任一精确解，(2) 及证明中的理想类映射给左读数为 \(\lambda\sum_i r_i(a_i-a_{i+1})\)。反向若此和为零，\(A\) 的权二幂类在 \(E^\times/E^{\times p}\) 为零，取 \(A=g^p\)。因 \(A\) 是 \(S\cup T\) 单位，\(g\) 亦是，且 \(Ng=A\)。若有一项贡献在 \(T\) 以外，由 \(A\) 在那里为单位可见该轨道赋值和在整数中为零，它同时有正、负赋值。

有检测素时，删去其所有共轭素杀去上层删素类群的整个 \(X\)，因为其上素类具有非零 \(\chi_1\) 投影。新的类群在 \(\chi_1\) 上全为零。对 \(M/E\) 的 \(S\cup T\) 单位使用模糊类映射
\[
   \mathrm{Cl}_{M,S\cup T}^{P}/\mathrm{Am}_{\rm st}
        \simeq (U_{E,S\cup T}\cap NM^\times)/N U_{M,S\cup T} .
\]
它把理想侧的 \(\chi_1\) 送到单位侧的 \(\chi_2\)，右群被 \(p\) 消去。这里 \(T\) 在全部群作用下稳定，故删素及取字符合法。\(A\) 已是元素范数，作为 \(S\cup T\) 单位模 \(p\) 次幂具有 \(\chi_2\) 权，因为这一单位幂类群单射到 \(E^\times/E^{\times p}\)。它在右端只能为零，得到精确单位范数。模糊类映射的证明对任意稳定素集相同，取 (3) 型差分后对主元用 Hilbert 90 即得。式 (5) 为前稿对 \(V\) 的局部测试。[模糊类映射及字符移位，§1](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md) · [原素检测及全部允许素，§§6、8](FERMAT_PURE_FIELD_RELATIVE_UNITS_AND_THE_UNIQUE_RAMIFIED_LIFT_OBSTRUCTION.md)

## 3. 三条范数方程可同时集中到一颗额外有理素

固定 \(i_0\) 使 \(a_{i_0}-a_{i_0+1}\ne0\bmod p\)，写 \(\alpha_*=\alpha_{i_0}\)。对任意预先指定的有限有理素集，存在无穷多在 \(M/\mathbf Q\) 完全分裂的有理素 \(\ell_*\) 避开该集及 \(pV\)，并可取精确解满足
\[
 (y_*)=j\mathfrak a_*\,\frac{\sigma\mathfrak P_*}{\mathfrak P_*},
       \qquad Ny_*=\alpha_*,\qquad \mathfrak P_*\mid\ell_* .           \tag{6}
\]
\(\ell_*\equiv1\bmod3p\)，且 \(z\) 在 \(\mathfrak P_*\) 当地不可开根。故对这组解，分母恰好是一颗一次素理想，重数恰为一；\(\ell_* y_*\) 是代数整数，有 \(N(\ell_* y_*)=\ell_*^p\alpha_*\)。

**证明。** 从任何一个精确解出发，在 (3) 用**普通**理想群保留所有素。选 \(\mathfrak P_*\) 代表 \([\mathfrak B]\) 的普通理想类，可同时要求其下有理素在 \(M\) 完全分裂。具体地，在 \(M\) 的普通 Hilbert 类域取 \([\mathfrak B]\) 对应的 Artin 元；该类域在 \(\mathbf Q\) 上正规，因 \(M/\mathbf Q\) 正规且自同构保持普通最大不分歧阿贝尔扩张。在 \(\mathbf Q\) 上用 Chebotarev，并在上层选对具体素使 Frobenius 为该元素本身。它限制到 \(M\) 为恒等，故给无穷多个所需的一次素。写 \(\mathfrak B/\mathfrak P_*=(g)\)，将原解乘 \(g^{1-\sigma}\) 即得 (6)，并且范数保持不变。式 (1)、(2) 或 \([\mathfrak B]\) 的 Artin 值均给 \(\xi_z(\mathfrak P_*)\ne0\)。

其余两条边与这一条在底域权二线上，取 \(s_i\in\{0,\ldots,p-1\}\) 表示 \((a_i-a_{i+1})/(a_{i_0}-a_{i_0+1})\bmod p\)。于是
\[
              \alpha_i=\alpha_*^{s_i}g_i^p,\quad g_i\in E^\times,
              \qquad y_i=y_*^{s_i}g_i,\qquad Ny_i=\alpha_i.
\]
各 \(g_i\) 只在 \(V\) 的上素可有非零赋值。更精确地 \((y_i)=j\mathfrak a_i\,(\sigma\mathfrak P_*/\mathfrak P_*)^{s_i}\)，因为 \(\mathfrak a_i=\mathfrak a_*^{s_i}(g_i)\) 是整理想。如此三条边的全部分母都集中在同一颗 \(\mathfrak P_*\)。一般元素范数的存在性因此允许把不平衡的支撑移到任意给定有限集以外。要排除秩一，仍须利用费马方程找到与 (2) 冲突的特定解，或在 (5) 全失败时给一个非零坐标差的 \(S\cup T\) 单位解。

## 4. 每颗非零相位素都使 \(V/3\) 当地成为 \(p\) 次幂

**定理。** 本节先只假设第一情形反例满足所有非零相位素的 \(v_\ell(V)\) 被 \(p\) 整除。对任一这样的素 \(\ell\) 及 \(v\mid\ell\)（\(v\) 为 \(E\) 的素），有
\[
            [V]_v=[3]_v\quad\text{于 }E_v^\times/E_v^{\times p}.
                                                                         \tag{7}
\]
特别地，它在 \(E(\sqrt[p]{V/3})/E\) 完全分裂。在满次数秩一分支写 \(V=3^u q^{d_0}w^p,\ u=0,1\)，于是 \(q^{d_0}/3^{1-u}\) 在每颗非零相位素均为 \(p\) 次剩余。当 \(3\mid V\) 时，\(q\) 本身就在这些素处全为 \(p\) 次剩余。

**高权上的全局零值。** 对 \(n=p-3\)，逐字符公式中的 \(T_n\) 模 \(p\) 是 \(\sum_{j=1}^{\lfloor p/3\rfloor}j^2\)。由平方和公式，它在 \(p\equiv1,2\bmod3\) 时分别为 \(-1/81,+1/81\bmod p\)。故 \(C_{p-3}=0\)。又 \(\chi_{p-3}\) 在实际复共轭上为负且不是根单位权，所以底域伪单位在这一权的幂类也全为零。这里的三条 \(W_i\) 在所有有限素均为伪单位，恰由非零相位的重数假设及零相位不在它们的支撑得到。[三等分和与普通类群的逐字符公式，式 (4)](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md) · [三条边的理想支撑](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

这一步的消失也有只用经典 Stickelberger 湮灭定理的证明。令 \(\Theta=(3p)^{-1}\sum_{(a,3p)=1,\,1\le a\le3p}a\sigma_a^{-1}\)，取 \(c>0\) 满足 \(c\equiv1\bmod p,\ c\equiv-1\bmod3\)。则整群环元 \((c-\sigma_c)\Theta\) 湮灭 \(\mathrm{Cl}(E)\)。在 \(\chi=\chi_{p-3}\) 上它按 \((c-\chi(c))B_{1,\chi^{-1}}\) 作用。第一个因子模 \(p\) 为 \(2\)，第二个由前引三等分和公式 (2) 是 \(T_{p-3}\) 乘以 \(p\) 进单位。因此一个单位标量湮灭该 \(p\) 主分量，结论即得。对下面 \(T_n\) 为单位的其余各权可用同一论证。[Stickelberger 湮灭元的表述](https://link.springer.com/article/10.1365/s13291-021-00233-5)

在 \(v\) 用加法记幂类。取 \(\rho\) 的取向，使三组坐标比分别约化为 \(\rho\zeta^{h_i}\)，故 \(h_1+h_2+h_3=0\bmod p\)。置
\[
 C_s=(1-\rho\zeta^s)/(1-\zeta^s)\quad(s\ne0),\qquad
 C_0=p\rho^{p-1}(2\rho^p+1)(\rho-\rho^2)=\pm3p\rho^{p-1}.
\]
定义 \(M_0=\sum_{s\in\mathbf F_p}[C_s]\)，\(M_j=\sum_s s^j[C_s]\)（\(j\ge1\)）。有
\[
                              M_0=[3],\qquad M_1=0.                   \tag{8}
\]
首式因 \(\prod_{s\ne0}(1-\rho\zeta^s)=(1-\rho^p)/(1-\rho)\in\mu_6\) 且 \(\prod_{s\ne0}(1-\zeta^s)=p\)。为证次式，令 \(A=\sum s[1-\rho\zeta^s]\)、\(B=\sum s[1+\rho\zeta^s]\)（\(s\ne0\)）。此前已证 \(V\) 上每颗素均有 \(B=0\)，这是六次根单位处的权负一分裂，也可由普通费马边的权负一幂关系平移下标得到。置 \(A'=\sum s[1-\rho^2\zeta^s]\)。倒数恒等式给 \(A'=-A\)，因为 \(\sum s^2=0\bmod p\)。再将 \(1-\rho^2\zeta^{2s}=(1-\rho\zeta^s)(1+\rho\zeta^s)\) 加权相乘，得 \(A+B=A'/2\)，故 \(A=0\)。同一倒数计算给 \(\sum s[1-\zeta^s]=0\)，这证明 (8)，不需要先假设 \(\zeta\) 在当地有 \(p\) 次根。[六次单位根的逐素分裂，§4](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md)

在权 \(n=p-3\)，局部公式的系数 \(j^{-n}\) 正好是 \(j^2\)，连同 \(j=0\) 取零也一致。从前述全局零值及消失因子的导数公式，对三条边分别得到
\[
 0=h_i^2[V]-\sum_s(s+h_i)^2[C_s]
   = h_i^2([V]-[3])-M_2 .                                               \tag{9}
\]
这是在局部幂类中比较整个角分量，遇到模 \(\ell\) 为零的因子时已先除去 \(V\) 并用简单根导数。非零相位时三个 \(h_i^2\) 不全相等，否则它们都为零，或所有 \(h_i\) 均为同一非零数的正负号；后者三项和不可能模 \(p>3\) 为零。两式相减即证 (7)，也得到 \(M_2=0\)。在共同零相位处，(9) 只给 \(M_2=0\)。[原坐标在消失因子上的局部恒等式，式 (2)、(3)](FERMAT_THREE_DIFFERENCES_AND_LOCAL_SPLITTING_OF_THE_WEIGHT_TWO_RADICAL.md)

在每个 \(\ell\mid V,\ \ell\nmid3p\) 上还得到一个与相位无关的圆分检验。令 \(D_2'=\sum_{s\ne0}s^2[1-\zeta^s]\)。倒数恒等式与 \(1-X^3=(1-X)(1-\rho X)(1-\rho^2X)\) 给 \([C_s]+[C_{-s}]=[1-\zeta^{3s}]-3[1-\zeta^s]\)。于是 \(2M_2=(3^{-2}-3)D_2'\)。此系数在 \(p\ge59\) 非零，故所有这些素处 \(D_2'=0\)。对非零相位及共同零相位，分别使用 (9) 的两个结论即可。

**更多局部矩。** 记 \(P_k(t)\) 为幂和多项式 \(\sum_{j=1}^t j^k\)，取 \(K\le p-3\) 为偶数。若 \(p\) 不整除 \(P_k(-1/3)\) 的分子对每个偶数 \(k=2,4,\ldots,K\) 成立，则在每颗非零相位素，\(M_1,\ldots,M_K\) 全为零；在共同零相位素，所有这些偶数阶的矩也为零。确实偶数 \(k\) 有 \(P_k(-2/3)=-P_k(-1/3)\)，故由同一字符公式 \(C_{p-1-k}=0\)。将 (9) 中的平方换成 \(k\) 次方，再代入 (7) 及低阶矩的消失，就剩 \(k h_i M_{k-1}+M_k=0\)。非零相位至少有两个不同的 \(h_i\)，逐阶归纳即可；共同零相位直接读出 \(M_k=0\)。例如 \(P_4(-1/3)=1/243\)，故每个 \(p\ge59\) 都能多取三、四两阶。

特别地，\([3K(K+1)]^{K+1}<p\) 是上述有限组非整除的一个充分条件。对正偶数 \(k\)，\(P_k(-1/3)=B_{k+1}(2/3)/(k+1)\ne0\)，因为 Bernoulli 多项式的奇次 Fourier 正弦级数在 \(2/3\) 处是非零常数乘 \(\sum_{m\ge0}((3m+1)^{-k-1}-(3m+2)^{-k-1})>0\)。另一方面由二类 Stirling 数展开，\(P_k(t)=\sum_{j=1}^k j!\,{k\brace j}\binom{t+1}{j+1}\)。在 \(t=-1/3\)，各二项系数绝对值至多一且分母均整除 \(3^{k+1}(k+1)!\)；又 \(j!{k\brace j}\le j^k\)。故约分后的非零分子绝对值至多 \([3k(k+1)]^{k+1}\)。这给随指数增长的全称区间。

**实际整范数方程。** 回到满次数秩一。由 (7)，在 \(M\) 的每一颗非零相位上素，\(3\) 已是 \(p\) 次幂。由定向比的局部公式 \([z]=\pm d_0^{-1}[3]\)，所有这些素的 \(t_{\mathfrak l}\) 均为零。现在任取 \(i\) 使 \(a_i-a_{i+1}\not\equiv0\bmod p\)。若 \(Ny=\alpha_i\) 有代数整数解，解的非零素赋值只能支撑在 \(\alpha_i\) 的上素，因为整解的所有赋值非负，理想范数在任一底素的赋值都是非负加权和。这些素全为非零相位，故 \(I(y)=0\)，与 (2) 矛盾。每个有限完成确有整解：已有元素范数解；若当地只有一颗上素，范数目标的赋值非负使原像的赋值非负；若分裂，将 \(\alpha_i\) 放在一个因子、其余因子取一即可。结合 (6)，在全体精确全局解中，分母理想的最少素因子数恰为一，而且可令其重数恰为一。三坐标差至少两个非零，故至少两条实际整范数方程同时有这种现象。

更一般地，对非负整数 \(r_i\)，\(\prod\alpha_i^{r_i}\) 是 \(M/E\) 的**整元素范数**当且仅当 \(\sum r_i(a_i-a_{i+1})=0\bmod p\)。充分性由底域的 \(p\) 次根给出，目标为整数使该根亦整；必要性仍用非零相位支撑。特别是，将原始三条边投影后构造一个违反该同余的整范数表示，就足以排除秩一。这个具体的整性结论比一般元素范数存在性多用了 (7)。

**若只允许 \(V\) 的分母或分歧。** 式 (4)、(5) 中真正能提供帮助的素现仅可能在共同零相位，且异于 \(3,p,q\)。这些有理素整除所有 \(a_i^2-a_j a_k\)。由第一情形的 McDonnell 同余，一旦满足 (5) 的 \(\ell\equiv1\bmod p\)，便有 \(\ell\equiv1\bmod 3p^2\)。因此当 \(p\equiv2\bmod3\)，允许全部 \(V\) 素的最高循环层指数只能为 \(1\) 或至少 \(3\)；能够升到阶 \(p^2\) 就能升到阶 \(p^3\)。若共同因子 \(g=\gcd(a+b+c,ab+bc+ca)\) 在 \(3,q\) 以外无满足 (5) 的素，则两类 \(p\) 在仅允许 \(pV\) 分歧时都无法升到阶 \(p^2\)。[全部允许素的精确高度](FERMAT_HEIGHT_OF_CYCLIC_LIFTS_AT_A_SINGLE_AUXILIARY_PRIME.md) · [McDonnell 同余与原轴素](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

若在 \(S\) 之外再删去**全部非零相位素**，得到的负 \(p\)-类群 \(A'\) 上，\(\sigma\) 处处平凡作用，但 \(A'^{\chi_1}=X\) 仍有阶 \(p\)。确实 (7) 使删去的各类在 \(\xi_z\) 上为零，因而 \(X\) 存活；而 \((\sigma-1)A=j(C_2[p])\) 由某条非零坐标边的根理想延拓生成，它的全部素现已删去。因此这条 \(X\) 的类在 \(A'\) 中成为模糊类。在 \(\chi_1\) 没有由不变理想表示的非零类：底域 \(C_1=0\)，分歧的 \(q,3\) 也不给该权的理想。因此在这些素上局部化后，权二单位中的元素范数模单位范数恰有阶 \(p\)，并由任一满足 \(a_i-a_{i+1}\ne0\bmod p\) 的实际 \(\alpha_i\) 生成。即便在其余所有非野素只要求原像赋值被 \(p\) 整除，这条 \(\alpha_i\) 仍不可能是这样的范数，由 (1) 即可判定。[模糊类与单位范数的字符移位，§1](FERMAT_FIRST_CASE_AMBIGUOUS_CLASSES_AND_THE_DEPTH_OF_TRANSFER.md)

## 5. 共同零相位为何需要另一条全局关系

前四节的一次矩恒等式在 3152 组完整素轨道赋值上复核。局部圆分计算另核对了 316 组 \((p,\ell)\) 的零阶、一次、二次矩，并在一次读数为零的有限域样本上比较 1440 组非零相位的平移值。[可重复的有限计算](verify_coordinate_norm_moments_and_cyclic_heights.py)

本节的局部构造也可同费马曲线上的正则范数比较。对通用覆叠 \(R^p=V\)，若整截面的范数等于单条权二坐标因子，其零点只能在全分歧处，故该截面在根式群下必为特征向量。这与坐标因子在不同相位的赋值模 \(p\) 不同相冲突。要利用上节的整范数矛盾，需要整数点自身的特殊幂重数。[通用覆叠的正则截面证明](FERMAT_INTEGRAL_COORDINATE_NORMS_ON_THE_GEOMETRIC_COVER.md)

对任意 \(r,m\ge1\)，固定 \(q=\pi\bar\pi\ne3,p\)，\(V_0=3^u q^{d_0}\)，\(p\nmid d_0\)。可以选无穷多 \(\ell\equiv1\bmod 3p^r\) 及一个 \(\mathbf Q_\ell\) 费马点，使三边相位全为零，\(V=V_0\ell^{pm}\)，且 \(V\) 是当地 \(p\) 次幂、三不是当地 \(p\) 次幂。这时还可使 \(E\) 的所有只在 \(p\) 有分母及零点的单位在所选上素是 \(p\) 次幂，并使 \(d_0[z]=-[3]\) 当地成立。

取 \(K=E(\mu_{p^r})\)，在 \(K^\times/K^{\times p}\) 中考察 \(E\) 的上述单位之像。模掉这些单位后，\([3],[V_0],[z]\) 线性无关：在 \(3\) 上和 \(q\) 的两个取向分别比较赋值，其非零因子来自 \(v_3(3)=2\) 以及向量 \((d_0,d_0),(1,-1)\) 的行列式 \(-2d_0\)。升到 \(K\) 在这些素不新增分歧。单位群有限生成，故 Kummer 配对与 Chebotarev 可在 \(K\) 完全分裂的有理素中，指定一处上素，使单位及 \(V_0\) 读数为零、\(3\) 非零、\(z\) 的读数为 \(-d_0^{-1}\) 倍的 \(3\) 读数。取 \(b=1\)，在 \(a\equiv\rho\bmod\ell\) 附近解 \(H(a)=V_0\ell^{pm}\)，\(H(X)=X^{2p}+X^p+1\)；在 \(c\equiv\rho^2\bmod\ell\) 附近解 \(c^p=-a^p-1\)。两式均为简单根提升，故确有 \(\mathbf Q_\ell\) 中的解。其 \(V\) 有指定的 \(p\) 倍重数，三个坐标的两两和也都在当地可开根，因为剩余分别为根单位，阶素于 \(p\)。这个构造只给局部点，说明即使加入任意给定的圆分深度和全部这些单位的剩余约束，也不能把 (7) 延伸到共同零相位；全局算术点还受其它素处和整性制约。
