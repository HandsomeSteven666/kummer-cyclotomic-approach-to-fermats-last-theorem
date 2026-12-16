# 第一情形三条有理边的素因子不能同时检测同一个圆分单位权

设素数 \(p\ge5\)，\(a_1^p+a_2^p+a_3^p=0\) 是本原第一情形点，\(u_i^p=a_j+a_l\) 是对面边的带符号整数根。写 \(K=\mathbf Q(\zeta_p)\)，\(K^+\) 为最大实子域，\(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，\(e_j\) 为 \(\omega^j\) 投影。三组素是各 \(|u_i|\) 的素因子；它们两两不交，每组至少有一颗在 \(F_2=\mathbf Q(\mu_{p^2},p^{1/p})\) 完全分裂的有理素。本文给出这些素之间的共同约束。任取不同组的两颗这种分裂素，其圆分单位剩余对数表在 \(\mathbf F_p^\times\) 上的卷积恒为零。该结论包含不规则权，不要求 Vandiver 猜想。对固定指数，三颗独立选取的分裂素满足这项必要条件的相对密度精确可算。[三条边各含真实分裂素，§§5–6](SECOND_CASE_DISTRIBUTION_OF_THE_HIGH_PRIME_FACTORS_AMONG_CUSPIDAL_BRANCHES.md) · [指定野处纤维的延拓与逐权检验](FERMAT_THE_EXACT_MIRIMANOFF_TEST_FOR_CUSPIDAL_EXTENSION_AND_JACOBI_SUM_WITNESSES.md)

## 1. 有理尖点的对角读数

在 \(K^\times/K^{\times p}\) 中按加法记类。对于偶 \(2\le k\le p-3\) 令
\[
 C_k=e_k[1-\zeta_p],\qquad
 A_{i,k}=e_k[a_j+\zeta_p a_l],\qquad (i,j,l)\ \text{按循环取向}.
\]
二者在所有有限素的赋值均为 \(p\) 倍数。第一式中唯一野素的赋值被非平凡投影消去；第二式来自第一情形的费马因子两两互素及乘积为带符号 \(p\) 次幂。对 \(\ell\mid u_h\) 及任意 \(\mathfrak l\mid\ell\) 记 \(\psi_{\mathfrak l}\) 为加法 \(p\) 次幂剩余符号，取固定的 \(\mu_p\simeq\mathbf F_p\) 标记。有
\[
               \psi_{\mathfrak l}(A_{i,k})
                   ={\boldsymbol 1}_{i=h}\,\psi_{\mathfrak l}(C_k).   \tag{1}
\]
实际上 \(\ell\mid a_h,\ a_j=-a_l\bmod\ell\)（\(j,l\ne h\)），另外两个坐标都是单位。对面切线化为有理单位乘 \(1-\zeta^n\)，另两族只给同一有理单位及其乘以 \(\zeta^n\) 的值。取投影消去有理常数和单位根即得 (1)，包括 \(\ell=2\)。所有 \(n\ne0\) 在 \(\mathfrak l\) 的剩余域约化后仍给本原单位根，故有关切线均为单位。更换标记不改变零性。这正是同一个费马点的全部尖点纤维在三个有理尖点的特化。

令 \(A=\mathrm{Cl}(K)\{p\}\)，\(a_k=\dim_{\mathbf F_p}(A/pA)_k\)。有等价式
\[
                       C_k\ne0\quad\Longleftrightarrow\quad a_k=0.    \tag{2}
\]
令 \(E^+,C^+\) 为 \(K^+\) 的单位和圆分单位。在非平凡偶权上 \(E^+\otimes\mathbf Z_p\) 是秩一格。素数导子时圆分子格由 \(\zeta^{(1-v)/2}(1-\zeta^v)/(1-\zeta)\) 的投影生成。取 \(v\) 为模 \(p\) 原根，\(\omega(v)^k-1\) 为单位，故子格生成元模 \(p\) 是 \(C_k\) 的非零标量倍。延拓及范数把实类群的 \(p\) 部与全类群正部等同。由 [Kolyvagin 的圆分单位 Euler 系统整除式，定理 4.4](https://murilocorato.github.io/pdfs/Euler_system_of_cyclotomic_units.pdf#page=7)，每个偶权上类群的 \(p\) 部阶整除 \(E^+/C^+\) 的相应阶。由[实圆分单位指数公式与逐权等式，(⋆even) 和定理 1.2](https://murilocorato.github.io/pdfs/Euler_system_of_cyclotomic_units.pdf#page=1)，全部权的乘积相等，所以逐权相等。这证明 (2)。这里用的文献直接取导子 \(p\) 的实子域。下段所需的正向蕴含另见[直接证明 (R56)](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#even-lines-and-circular-reference-matrices)，不必先证逐权阶相等。

若 \(C_k\ne0\)，由伪单位到 \(\mathrm{Cl}(K)[p]\) 的正合列，其全局权 \(k\) 维数为 \(1+a_k=1\)。故存在同一组三个标量 \(b_{i,k}\) 使 \(A_{i,k}=b_{i,k}C_k\)。若 \(\ell\mid u_h\) 且 \(\psi_{\mathfrak l}(C_k)\ne0\)，(1) 强制整个三元组 \((b_{1,k},b_{2,k},b_{3,k})\) 等于第 \(h\) 个标准基向量。因此对每个 \(k\)，**至多一组整数根的素因子能检测 \(C_k\)**。若 \(C_k=0\)，三组的值全部为零。对正则 \(k\) 已有更具体的局部累积量公式；(2) 在不规则权上也给出三组互斥，不依赖选择局部斜率。[正则权的单位系数](FERMAT_REGULAR_UNIT_COEFFICIENTS_ON_INTEGER_EDGES.md) · [全局伪单位正合列](FIRST_CASE_PAIRED_SPECTRUM.md)

## 2. 一个只用两张有限域表的必要恒等式

固定任意 \(H\ge2\)。在 \(F_H=\mathbf Q(\mu_{p^H},p^{1/p})\) 完全分裂的素数 \(q\) 上，选 \(\mathbf F_q\) 中本原 \(p\) 次根 \(\xi_q\)，对 \(a\in\mathbf F_p^\times\) 定义
\[
 f_q(a)=\log_{\xi_q}\big((1-\xi_q^a)^{(q-1)/p}\big)\in\mathbf F_p,\qquad
 \widehat f_q(k)=\sum_{a=1}^{p-1}a^{-k}f_q(a).
\]
由 \(-\xi_q^{-a}(1-\xi_q^a)=1-\xi_q^{-a}\)，而 \(-1,\xi_q\) 都可开 \(p\) 次根，得 \(f_q(-a)=f_q(a)\)。由 \(\prod_{a\ne0}(1-\xi_q^a)=p\) 且 \(p\) 可开根，得 \(\widehat f_q(0)=0\)。其余可能非零的坐标恰为非平凡偶权，\(\widehat f_q(k)/(p-1)\) 是 \(C_k\) 在相应标记素处的剩余符号。若 \(\xi_q\) 换成 \(\xi_q^s\)，此坐标乘 \(s^{k-1}\)，支撑保持。故任取不同轴的 \(q,q'\) 满足上述分裂条件，对每个 \(b\in\mathbf F_p^\times\) 均有
\[
                      \sum_{a\in\mathbf F_p^\times}
                               f_q(a)f_{q'}(b/a)=0.                 \tag{3}
\]
这是第 1 节逐权互斥的充要改写：乘法 Fourier 变换把左端送到 \(\widehat f_q(k)\widehat f_{q'}(k)\)，其逆存在。特别不必知道类群、分解理想或野处参数即可给两颗候选素作检验。原结论无门槛给出 \(H=2\) 的三颗不同素；若已知各坐标素更高的 \(p\) 进深度，仍可用相应 \(H\)。

## 3. 固定圆分单位域及精确的三素准入密度

置 \(d=(p-1)/2,\ R=d-1-\#\{k:\ 2\le k\le p-3,\ k\text{ 偶},\ a_k>0\}\)。固定域
\[
                    M_{\rm circ}=K(\sqrt[p]{C_k}:C_k\ne0)
\]
在 \(K\) 上次数 \(p^R\)。这里开根的代表可取任一整群环提升，不改变域。不同权独立，第 \(k\) 个相对 Galois 群的字符是 \(\omega^{1-k}\)。\(F_H/K\) 的初等商只含平凡字符与 \(\omega\)，分别来自圆分层和 \(p^{1/p}\)，故 \(F_H\cap M_{\rm circ}=K\)。

在 \(F_H\) 完全分裂的有理素中，每组 Fourier 支撑按每个权是否非零独立分布，单权零值比例 \(1/p\)。这是 Chebotarev 在上述合成域中的直接应用；支撑事件在对有理数的共轭下不变。因此在三颗分别不超过 \(X\) 的有序、互异、于 \(F_H\) 完全分裂的素数所成的三元组中，三对 (3) 同时成立的比例在 \(X\to\infty\) 时恰为
\[
                               \left(\frac{3p-2}{p^3}\right)^R.      \tag{4}
\]
单权有 \(p^3\) 种坐标三元组，其中恰 \(1+3(p-1)\) 种的非零项不超过一个。各素标记无需同一原根；去掉重合素不改变极限。式 (4) 计算候选三素通过此项检验的密度，与给定整数的素因子是否独立无关。

这里 \(R\ge(1/4-o(1))p\) 无须类群猜想。确实，非零实权的数目至多 \(\log h(K^+)/\log p\)。判别式为 \(p^{d-1}\)，Minkowski 给每个普通理想类一个范数不超过 \(X=p^{(d-1)/2}\) 的整理想。对 \(s=1+1/\log p\)，理想计数给 \(h(K^+)\le X^s\zeta_{K^+}(s)\le X^s\zeta(s)^d\le X^s(1+\log p)^d\)。第二个不等式逐素比较 Euler 因子即可。因而
\[
 R\ge\frac{d-1}{2}-\frac{d-1}{2\log p}
                      -\frac{d\log(1+\log p)}{\log p}.
\]
于是 (4) 至多为 \(\exp(-(\tfrac12-o(1))p\log p)\)。对每个实际点，由第 1 节还可对**整组素**同时下结论：某一组的全部上素在至少 \(\lceil 2R/3\rceil\) 个独立 \(K(\sqrt[p]{C_k})/K\) 中完全分裂；某两组共同在至少 \(\lceil R/3\rceil\) 个这样的域中完全分裂。这来自三个互不相交的可见支撑集。

若只保留普通不分歧层，取 \(J=\{k:p\mid B_k,\ a_k=0\}\)。在这些权 \(C_k\) 在野处为 \(p\) 次幂，由 \(B_k\) 的局部系数公式可见，故 \(K(\sqrt[p]{C_k})/K\) 普通不分歧。Herbrand–Ribet 与反射给 \(a_{p-k}=1\)，所以它恰是这个对偶权的完整初等 Hilbert 商。上段两条分裂结论可将 \(R\) 换为 \(|J|\) 并全部取普通类域。在 Vandiver 条件下，每个不规则指标均在 \(J\)，且这些线给完整的初等 Hilbert 类域。因此三组素理想各自生成的 \(\Delta\)-子空间，在 \(\mathrm{Cl}(K)/p\) 中具有两两不交的字符支撑，它们的和是直和。[反射秩与 Herbrand–Ribet](FIRST_CASE_PAIRED_SPECTRUM.md)

## 4. 三组素理想的射线类在野惯性方向没有关系

这个条件使用与 \(C_k\) 不同的一组固定数域。令 \(Y\subset K^\times/K^{\times p}\) 为全部有限赋值均是 \(p\) 倍数的伪单位。设奇数 \(3\le m\le p-2,\ k=p-m\)，并假定至少一条边的 \(M_m(-a_j/a_l)\ne0\)，其中 \(M_m(t)=\sum_{n=1}^{p-1}n^{m-1}t^n\)。记
\[
 \mathcal K_m=K(\sqrt[p]{Y_m}),\quad
 \Gamma_m=\operatorname{Gal}(\mathcal K_m/K),\quad
 I_m\subset\Gamma_m\ \text{为野惯性群}.
\]
这些域只由 \(p,m\) 决定。全局的 \(Y_m\) 有维数 \(a_m\)，因为奇权 \(m\ne1\) 没有单位贡献。由截断对数公式，被激活的那条边 \(\alpha=e_m[a_j+\zeta a_l]\) 在野处非零。由反射，\(a_m=a_k+1\)，而普通不分歧 Kummer 子空间为局部化核，维数 \(a_k\)。野分解群是一维；其非平凡根式的局部首项权为 \(m\ne1\)，避开不分歧根式线 \(U_p/U_{p+1}\) 的权一，故分解群等于惯性群。于是 \(\Gamma_m/I_m\) 正是普通初等 Hilbert 群的 \(\omega^k\) 商。

这时在同一个 \(\Gamma_m\) 中有
\[
 \left\langle\operatorname{Frob}_{\mathfrak l} :
              \mathfrak l\mid \ell,\ \ell\mid u_1u_2u_3\right\rangle
                            \cap I_m=0.                             \tag{5}
\]
证法与 (1) 有一处区别：对任何奇 \(m\ne1\) 有 \(e_m[1-\zeta]=0\) **在全局就成立**，因为 \((1-\zeta^{-1})/(1-\zeta)=-\zeta^{-1}\)，且复共轭在该权为负一。因此相同的三尖点特化给 \(\psi_{\mathfrak l}(\alpha)=0\) 对三组的全部素理想成立，而 \(\alpha\) 对野惯性的评价非零。它的核是避开 \(I_m\) 的超平面，证明 (5)。从而这些素生成的射线子空间单射到同一权的普通类群，任意一条在普通类群中成立的线性关系在 \(\Gamma_m\) 中仍成立。当 \(a_k=0\) 时，三组素的全部上素都在这一固定的循环 \(p\) 次扩张中完全分裂。一般情形由 (5) 得到某条野处分歧、三组素全部分裂的循环商；商本身可依赖整数点。

对 \(p>257\) 的六点轨道，已有整数结式证书同时激活 \(m=3,5,\ldots,255\)，故 (5) 在这 **127 个**固定域中同时成立。若其中有 \(b\) 个权满足 \(a_{p-m}=0\)，则三组素在其 \(p^b\) 次合成域都分裂，且 \(b\ge127-\dim_{\mathbf F_p}(\mathrm{Cl}(K^+)/p)\)。有 Vandiver 时这里全部 127 个域都是固定的循环分歧域。一般也可换入其它已严格激活的权。[六点轨道的统一激活定理及证书，§§1–2](FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md)

固定一个激活权集合 \(\mathcal M\) 并取三颗有序的、在 \(F_H\) 分裂的素。把 (5) 仅施于这三颗的上素，相应必要条件与 (3) 联合的精确相对密度为
\[
 \left(\frac{3p-2}{p^3}\right)^R
 \prod_{m\in\mathcal M}
    \mathbf E\!\left[p^{\,\operatorname{rank}(B_m)-3}\right],
 \qquad
 B_m\ \text{在 }\operatorname{Mat}_{a_{p-m}\times3}(\mathbf F_p)
       \text{ 上均匀}.                                              \tag{6}
\]
确实 \(\Gamma_m\) 具有偶非平凡字符 \(\omega^{1-m}\)，与各 \(C_k\) 的奇字符、不同 \(m\) 的字符、以及 \(F_H/K\) 的两个初等字符都不同，故这些初等商在合成域中独立。给定三个 Frobenius 投到 \(\Gamma_m/I_m\) 的列 \(B_m\)，它们的最后一行在 \(\mathbf F_p^3\) 中均匀。(5) 等价于这一行已在 \(B_m\) 的行空间，条件概率是 \(p^{\mathrm{rank}(B_m)-3}\)。\(\Delta\) 对每一权上的所有列只乘非零标量，改变三素的各自标记不影响判定。当 \(a_{p-m}=0\)，单权因子正是 \(p^{-3}\)。

例如 \(p=7,H=2\) 时，在满足 \(F_H\) 分裂条件的素中，\(15877,20287,59879,876611\) 的支撑分别为 \(\{2,4\},\{4\},\{2\},\varnothing\)。故前两者不能分属不同根，\(20287,59879,876611\) 所成三元组则通过 (3)。这是对有限域判据的检验。每个固定域中完全分裂的素仍有正密度，单凭 (4) 或 (6) 的稀少性无法排除三个实际整数各自含有可容许的素。[有限域对数、全部卷积及惯性行空间的独立复算](verify_disjoint_circular_spectra_at_the_three_integer_roots.py)

## 5. 用必出现的素数二直接排除一类野处轨道

无论三条边的其他素因子如何，\(2\) 必整除恰一个 \(u_i\)。事实上两个原坐标为奇数，剩下的为偶数。于是对前节的任意奇权 \(m\) 及任意原边，\(\alpha=e_m[a_j+\zeta a_l]\) 都在每颗 \(2\) 上素可开 \(p\) 次根。令 \(\theta\) 为 \(K\) 中在 \(2,p\) 以外处处为单位的数，\(k=p-m\)。若 \(e_k[\theta]\) 在 \(K_\pi\) 非零，则
\[
              M_m(t)=0\qquad\text{对全部六个有向坐标比 }t.           \tag{7}
\]
因为 \((\alpha,\theta)_v\) 在所有非野、非二素处为一（两者的赋值均是 \(p\) 倍数），在二上又因 \(\alpha\) 局部为幂而为一。全局 Hilbert 互反遂给野处符号为一。当地权 \(k,m\) 两条一维线的配对完美，故 \(\alpha\) 必局部为幂，截断对数即给 (7)。这直接检验第一情形的局部坐标比，独立于另外两组素的选择。用全圈圆分单位时只在 \(B_k\ne0\bmod p\) 激活，取二单位则可以在该局部圆分单位线消失时继续。

特别设 \(p\equiv1\bmod8\)，\(F=\mathbf Q(\sqrt p)\)，\(k=(p-1)/2,\ m=(p+1)/2\)。二在 \(F\) 分裂。写 \(\epsilon=(u+v\sqrt p)/2\) 为基本单位，选 \(\mathfrak q\mid2\) 及 \((\theta)=\mathfrak q^{h}\)，\(h=h(F)<p\)。令 \(\theta=(x+y\sqrt p)/2\)，则
\[
 \big(p\nmid v\ \ \text{或}\ \ p\nmid y\big)
 \quad\Longrightarrow\quad
 \sum_{j=1}^{p-1}(j/p)t^j=0\quad\text{对全部有向比 }t.              \tag{8}
\]
确实 \(x\) 是 \(p\) 单位，\(\theta/\theta'\) 之差一当 \(p\nmid y\) 时在 \(K_\pi\) 恰有赋值 \(k\)，故非平凡；基本单位的论证相同。这里 \(\theta'\) 为实二次共轭。两者当 \(p\mid y,v\) 时均落入 \(U_{p+1}\) 而可开根。并且 \(\epsilon,\theta/\theta'\) 已生成所有二单位在这一个权上的像：允许二素赋值的理想格仅比由 \((2),(\theta),(\theta')\) 生成的格大一个素于 \(p\) 的指数，因为 \(p\nmid h\)。在 \(K\) 中该二次权不增加新方向，向 \(F\) 取范数再延拓在该权为与 \(p\) 互素的 \([K:F]\) 倍。额外容许野赋值也只增加平凡权。因此 \(p\mid v,y\) 恰刻画**这组二单位**的局部配对全部失效；不保证实际费马点存在。对固定的 \(\mathfrak q\) 换生成元、或改取共轭素，不改变两系数同时为零的条件。

甚至可略去求类数和基本单位。若有一个代数整数 \((x+y\sqrt p)/2\) 的范数为带符号二的幂且 \(p\nmid y\)，(8) 就成立。特别对所有满足
\[
                 p=A^2\pm2^{n+2},\qquad A\text{ 为奇整数},\quad n\ge1
\]
的素数，取 \((A+\sqrt p)/2\)，其范数为 \(\mp2^n\)。这些指数的原轨道必须完全包含在 Fekete 多项式的模 \(p\) 零点中。对于四阶比，已有显式值
\[
       M_m(t)=-\tfrac12(t-1)(t-t^{-1})h(-4p)\ne0\bmod p .
\]
因此含四阶比的所有普通六点轨道被排除；若 \(p\equiv1\bmod3\)，三阶比的同式用 \(h(-3p)\) 代替，六阶比还有非零因子 \(2^m+1\)，故同时排除含三阶比的普通六点轨道及六阶的二点轨道。这项排除无需判断基本单位系数 \(v\) 或 \(B_k\)。多项式素值的无穷性并未用到。[三、四、六阶 Fekete 取值和类数的证明，§§5、7](FERMAT_THE_EXACT_MIRIMANOFF_TEST_FOR_CUSPIDAL_EXTENSION_AND_JACOBI_SUM_WITNESSES.md)

对 \(p<1000,\ 1\le n\le11\) 的上述全部 34 个素值，直接逐点计算 Fekete 多项式，其在 \(\mathbf F_p\setminus\{0,1\}\) 的根数至多五，且没有完整的坐标比轨道。故在这些已由经典结果覆盖的指数上，单用 (8) 已排除全部第一情形轨道。[逐素范数与坐标比检验](verify_disjoint_circular_spectra_at_the_three_integer_roots.py)

## 6. 虚二次域中二上素理想的阶下界

设 \(p\equiv7\bmod8\)，\(F=\mathbf Q(\sqrt{-p})\)，\(k=(p-1)/2\) 奇，\(m=(p+1)/2\) 偶，记 \(f_p(t)=\sum_{j=1}^{p-1}(j/p)t^j=M_m(t)\)。在这个奇偶性下仍可使用二单位，但对面坐标为偶数的那条边需要单列。具体地，若 \(F\) 有一个二单位 \(\theta=(x+y\sqrt{-p})/2\)，\(x,y\) 为整数且 \(p\nmid y\)，那么**另外两条边**的 Fekete 值必须同时为零。

事实上另外两族切线在所有二上素处约化为有理量或有理量乘 \(\zeta^n\)，其偶权 \(m\ne0\) 投影为 \(p\) 次幂。野处 \(\theta/\theta'\) 之差一恰有赋值 \(k\)，因为 \(p\nmid xy\)（范数为二的幂）。它在 \(H_k\) 非零。对这两族分别重复 (7) 的全局 Hilbert 配对，得到结论。其适用范围取决于**非零的边数**，反演得到的两个根只代表同一条边。

写 \(d\) 为 \(2\) 上一颗素理想 \(\mathfrak q\) 在 \(\mathrm{Cl}(F)\) 中的阶。若一个第一情形候选有至少两条边的 \(f_p\) 非零，便必有
\[
                           d>3\log_2 p-2 .                            \tag{9}
\]
因为 \((\theta)=\mathfrak q^d\) 给 \(x^2+p y^2=2^{d+2}\)，且 \(x,y\ne0\)。若 \(y=0\)，有理主理想在两颗二上素赋值相同；若 \(x=0\)，范数被 \(p\) 整除。上述两边检验强制 \(p\mid y\)，故 \(2^{d+2}>p^3\)。特别 \(p\equiv7\bmod24\) 的六阶轨道在每条边的 \(f_p\) 都非零：第 4 节所引六阶偶权公式的三个因子分别为 \(2^m-1=1,\ 3^m-1=3(3/p)-1\ne0,\ B_m/m=-h(-p)\ne0\bmod p\)。故 (9) 在这一整类轨道适用。对于 \(p=2^{n+2}-A^2\) 的素值（\(A\) 奇，\(n\ge1\)），\((A+\sqrt{-p})/2\) 具有非零根号系数及范数 \(2^n\)，可直接用两边检验。[二次类数的 Bernoulli 同余及既有的中权有限域检验，§4](FIRST_CASE_EVEN_RESIDUE_SYMBOLS_AND_SUPPORT.md)

还可精确对接先前的圆分单位检验。对 \((\theta)=\mathfrak q^d\)，\(p\nmid y\) 当且仅当 \(C_m=e_m[1-\zeta]\) 在 \(2\) 上的剩余符号非零。因为 \(B_m/m=-h(-p)\) 在 \(p\) 处是单位，故 \(C_m\) 局部生成野处权 \(m\)。在非野、非二素处配对均为一，\(\mathfrak q'\) 上方 \(\theta\) 也是单位。在选定 \(\mathfrak q\) 上，\(K/F\) 不分歧且 \(\theta\) 的各赋值皆为 \(d\)。其各上素的 \((C_m,\theta)\) 贡献相同，因为 \(\operatorname{Gal}(K/F)=\ker((\cdot/p))\)，相对作用 \(\omega^{1-m}\) 在其上平凡。因 \(d\mid h(-p)<p\)，且上素数目与 \(p\) 互素，该组局部项相乘非平凡恰当其中之一非平凡。比较野处配对即证。两颗二上素互为共轭，是否非零与选择无关。这给出了用普通二次型范数替代大剩余域运算的办法。

对底数二的 Wieferich 指数 \(3511\)，一个完整的第一情形反证只须以下两个证书。先有
\[
       629357^2+3511\cdot48913^2=2^{43},\qquad
       48913\equiv3270\bmod3511 .
\]
于是至少两条边的 \(f_{3511}\) 必为零。另一方面在 \(\mathbf F_{3511}[X]\) 有
\[
  \gcd(f_{3511}(X),X^{3511}-X)=X(X-1)(X^2-641X+1).
\]
非平凡根 \(1330,2822\) 互为倒数，均属于六个元素互异的轨道 \(\{690,922,1330,2182,2590,2822\}\)。因此该轨道只允许一条边取零，其他轨道没有零边，矛盾。此指数此前已有别的第一情形证明。这里的二次范数证书避免计算 \(\mathbf F_2[X]/\Phi_{3511}(X)\) 中的高次幂。

对 \(p<10000\) 中全部 308 颗 \(p\equiv7\bmod8\) 的素数，复算分别给出 \(x^2+p y^2=2^{h(-p)+2}\) 的整解，且逐项检验 \(p\nmid y\)。其中 113 颗已有 \(2^{h(-p)+2}\le p^3\)，可直接使用 (9)。对这 308 颗，模 \(X^p-X\) 取公因式再检查三个有向比，均没有两条边同时取零的轨道。因而此范围仅用虚二次范数与 Fekete 两边检验已排尽第一情形。证书的默认入口也直接逐点验算 \(3511\) 的所有非平凡根；带全区间选项时使用独立的多项式公因式算法。[复算，运行时可加 \(\texttt{--quadratic-range}\)](verify_disjoint_circular_spectra_at_the_three_integer_roots.py)
