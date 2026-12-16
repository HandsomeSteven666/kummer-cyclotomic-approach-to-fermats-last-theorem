# 第一情形三条原边的最高字符与共同全局范数

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 为非零本原整数解，\(p\nmid abc\)。令 \(i,j,k\) 表示三个不同的带符号坐标。写 \(j+k=s_i^p\)，\(R_i=-i/s_i>0\)，并取 \(K=\mathbf Q(\zeta_p)\)。三条线性幂等式由第一情形的互素圆分因子分解得到。本文将另外两条边同时用在 \(R_i\) 的同一颗素上。采用前稿的 \(I,J,U_n,A,B,L,L'\)。特别是 \(L'=K(\zeta_{p^2},\sqrt[p]{C},\sqrt[p]{p})\)，\(C\) 是全体实圆分单位，\(A\) 为其全局非零权集合。以下结论对三条边分别成立。[原理想与整数分解](FERMAT_COORDINATE_SUM_AND_EXTERIOR_FACTORS.md#1-小于原坐标高度的公共因子) · [单位权、存活指标及域的定义](FERMAT_REFLECTED_PAIRS_AND_GLOBAL_NORMS.md#1-哪些权会留下有理数的范数障碍)

## 1. 同一颗素给三个偶权方程

取 \(\ell\mid R_i\)，在 \(K\) 选使 \(\xi=\zeta_p\bmod\mathfrak q=-j/k\) 的素 \(\mathfrak q\)。此根有阶 \(p\)。因 \(\ell\mid i\)，另外两条线性幂给 \(j,k\) 在 \(\mathbf F_\ell\) 中均为 \(p\) 次方。故 \(\ell\equiv1\bmod p^2\)，\(\xi\) 与 \(1-\xi=(j+k)/k\) 都是当地 \(p\) 次方。记 \(\psi\) 为此标记处的加法剩余符号，对赋值为 \(p\) 倍数的伪单位先除去相应的均匀元幂。

令 \(w_h=(j+\zeta_p^h k)/(j+k)\)。前稿的插值多项式 \(D(X)\) 满足
\[
 D(1)=0,\quad D(-X)=D(X),\quad \deg D\le p-3,\quad
 \psi(w_h)=D(h-1)\quad(h\in\mathbf F_p).
\]
其系数 \(c_n=[X^n]D=-\psi(U_n)\) 对每个 \(n\in I\) 成立。事实上 \(t_h/t_1=\eta_h^2\)，而非平凡权的指数和为零，所以 \(\psi(U_n)=2\sum_{h\in\mathbf F_p^\times/\{\pm1\}} h^{-n}\psi(\eta_h)\)。对 \(D\) 傅里叶反演便得负号。[平移公式及缺失标记的乘积补全](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md#1-每个圆分因子支撑上的平移恒等式)

在 \(\mathbf F_p\) 中置 \(u=j/(i+j)=-j/k\)。它与模 \(\ell\) 的 \(\xi\) 属于不同剩余域。指向 \(j,k\) 的两个以 \(i\) 为首变量的参数为 \(u,u^{-1}\)，原边参数为 \(k/(j+k)=(1-u)^{-1}\)。三者均在 \(\mathbf F_p\setminus\{0,1\}\)。令 \(\kappa_1(X)=X,\ \kappa_{n+1}(X)=X(1-X)\kappa_n'(X)\)。对每个正则偶权 \(n\in I\setminus J\) 有
\[
 \begin{split}
 B_n[X^n]D(X-1)&=n\kappa_n((1-u)^{-1})c_n,\\
              \kappa_n(u)c_n&=\kappa_n(u^{-1})c_n=0 .                \tag{1}
 \end{split}
\]

证明。正则性给奇类群分量 \(A_{p-n}^{\rm cl}=0\)，反射不等式给偶分量 \(A_n^{\rm cl}=0\)。由伪单位正合列，全局伪单位的权 \(n\) 就是一维实单位线。\(U_n\) 在唯一的 \(p\) 处检出，故生成此线。令 \(e_n\) 为权 \(n\) 的投影，对于 \(W=(x+\zeta_p y)/(x+y)\)，在 \(\mathbf F_p[S]/(S^{p-1})\) 的坐标 \(\zeta_p=\exp S\) 下，其对数的 \(n\) 次系数为 \(\kappa_n(y/(x+y))/n!\)。取去常数项的形式对数，\(U_n\) 的同次系数为 \(2g B_n/(n\,n!)=-B_n/(n\,n!)\)，这里 \(g=(p-1)/2\)。前一系数可先除去权一相位，后一系数由 \(\log\eta_h\) 的 \(B_n(h^n-1)/(n\,n!)\) 相加得到。因此在**全局**幂类中
\[
     e_n[W]=-\frac{n\kappa_n(y/(x+y))}{B_n}[U_n].                   \tag{2}
\]
此处 \(\exp S\) 仅为截断环的坐标。[反射不等式与伪单位正合列](FIRST_CASE_PAIRED_SPECTRUM.md#1-全局伪单位的两个精确局部维数) · [局部权和截断对数的比较](FIRST_CASE_LOCAL_GLOBAL_PAIRING.md) · [圆分单位的 Bernoulli 系数](AUXILIARY_CHARACTER_COVERAGE.md#2-浅层对数核的字符恰为不规则指标)

在原边 \(\psi(e_n[W])=[X^n]D(X-1)\)。这恢复了前稿单边的 Bernoulli 比例。在有 \(i\) 的另两边，所有 \((i+\zeta_p^h j)/(i+j)\) 或 \((i+\zeta_p^h k)/(i+k)\) 都约化为 \(\xi^h\)，其符号为零。对三边使用 (2) 即得 (1)。该论证不需要实子域类数整体与 \(p\) 互素。[前稿的单边矩阵式 (4)](FIRST_CASE_SUPPORT_BERNOULLI_KERNEL.md#2-跨过低端不规则指标)

## 2. 指数本身给出的全分裂判据

若 \(D\ne0\)，令 \(n=\deg D\)。由 \(D(1)=0\)，它是正偶数。\(n=2\) 被 (1) 排除，因为 \(\kappa_2(u)=u(1-u)\ne0\)。对 \(n\ge4\)，
\[
              [X^{n-1}]D(X-1)=-n c_n\ne0.
\]
这个奇分量在全局单位中不存在，故其非零迫使奇类群权 \(n-1\) 非零。由 Herbrand，对应的 \(w=p+1-n\) 属于 \(J\)。若 \(n\) 还正则，由最高次在平移中不变，(1) 又给
\[
 \kappa_n(u)=\kappa_n(u^{-1})=0,\qquad
               n\kappa_n((1-u)^{-1})=B_n.                            \tag{3}
\]
设 \(S_p\) 收录全部 \(4\le n\le p-3\) 的偶指标，要求 \(p+1-n\in J\)，且 \(n\in J\) 或存在 \(u\in\mathbf F_p\setminus\{0,1\}\) 满足 (3)。这是只取决于 \(p\) 的有限集合。**若 \(S_p=\varnothing\)，则所有 \(\ell\mid R_aR_bR_c\) 在同一个 \(L'\) 完全分裂。** 确实此时 \(D=0\)，每个 \(\eta_h\) 均有零符号。而 \(1-\xi\) 与 \(\xi\) 都已是 \(p\) 次方，故所有 \(1-\xi^h\) 及其乘积 \(p\) 也是 \(p\) 次方。三条原余因子于是各自适用全局范数判据 (4)–(6)，三个整数用同一组反射指标对计原重数。[奇分量与 Herbrand 的指标](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md#2-低端空缺消去高端单位符号) · [全支撑的范数判据](FERMAT_REFLECTED_PAIRS_AND_GLOBAL_NORMS.md#4-对原整数的推论和可检验的缺口)

若 \(S_p\) 非空，对于固定的 \(u\) 和原标记，把上述奇系数消失、(1)、偶性与 \(D(1)=0\) 看成关于 \(D\) 的齐次线性条件，再加上 \(n\notin A\Rightarrow c_n=0\)。解空间的维数不超过 \(|S_p|\)，因为仅保留 \(S_p\) 上的系数即为单射，否则核中非零多项式的最高项违背刚证的结论。\(\psi(\zeta_p)=\psi(1-\zeta_p)=0\)，且
\(\psi(p)=-\sum_{n\in I}\psi(U_n)=\sum_{n\in I}c_n\)，末式由前稿 (3k) 取 \(m=1\) 得出。故一个这样的多项式决定在 \(L'\) 的全部 Frobenius 坐标。允许全部标记和参数后，必要素集在 \(\ell\equiv1\bmod p\) 中的相对密度至多为
\[
        \min\{1,(p-1)(p-2)p^{\,|S_p|-(|A|+2)}\}.
\]
这里对共轭取并使用 Chebotarev，故界只涉及规定的必要条件。[有理素 \(p\) 的圆分单位分解 (3k)](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#26-三条原边的共同分裂域与有理整数判据)

全分裂还作用于原根理想的类。设 \(S_p=\varnothing\)，\(m\) 为 \(3\le m\le p-2\) 的奇数，\(k=p-m\)，且 \(\kappa_m\) 在至少一个重排参数上非零。则 \(p^2\mid |A_m^{\rm cl}|\)。确实，非零局部奇分量给 \(r_m-r_k=1\)，\(r_j\) 为类群权 \(j\) 的 \(p\) 秩。若 \(r_k>0\)，即有 \(r_m\ge2\)。若 \(r_k=0\)，则 \(A_m^{\rm cl}\) 循环，且 \(k\in J\)。由实单位的分量指数公式，\(U_k\) 在全局非零，给出这个循环群的非平凡不分歧次数 \(p\) Artin 字符。刚证的全分裂使选定原根理想的权 \(m\) 类属于 \(p A_m^{\rm cl}\)。其 \(p\) 次方为主，而在 \(A_m^{\rm cl}[p]\) 中非零，因为全局奇伪单位的局部像非零且该权无单位核。由此得二次整除。此处不需要从 \(4\) 到 \(m+1\) 的低指标正则初段。[反射与 Artin 推理的详细依据](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md#3-从支撑符号进入类群的-p-倍部分)

## 3. 全部指数都带有逐边的全局范数

令 \(F_n(X)=\kappa_n(X)/(X(1-X))\)，\(F_n^*(X)=X^{n-2}F_n(1/X)\)。记 \(H_n=|\operatorname{Res}(F_n,F_n^*)|\)，约定 \(H_2=1\)。置
\[
 \mathcal T_p=\{n\in I\setminus J:p\nmid H_n\},\qquad
 E_p=K(\zeta_{p^2},\sqrt[p]{U_n}:n\in\mathcal T_p).
\]
对每个第一情形原整数点，三条 \(R_i\) **逐个**是 \(E_p/K\) 的元素范数，且 \([E_p:K]=p^{1+|\mathcal T_p|}\)。因为两个反向参数在 \(\mathcal T_p\) 上不能同时为零，(1) 使所有这些 \(U_n\) 在每个原素处均可开根。不同权在 \(\lambda\) 已独立，另有 \(\zeta_p\) 的独立线，所以 \(\lambda\) 的分解群是全群。每条 \(R_i\) 在 \(\lambda\) 外均为局部范数，主元互反补足 \(\lambda\)。范数障碍公式 (3) 遂给实际全局原像。进一步，任意指定每颗原素在 \(E_p\) 中的一个标记后，均可构造绝对范数为 \(R_i\) 的原像，保留指定标记的完整重数，分母只需至多两颗额外的完全分裂素，各出现一次。[Tate 的范数判据](FERMAT_REFLECTED_PAIRS_AND_GLOBAL_NORMS.md#1-哪些权会留下有理数的范数障碍) · [指定标记的原像 (9)](FERMAT_REFLECTED_PAIRS_AND_GLOBAL_NORMS.md#6-障碍为零时保留每个原标记只用两颗辅助素)

各 \(F_n\) 的根互异且全在 \((0,1)\)，故 \(1\le H_n\le ((n-1)!)^{2(n-2)}\)。这是原有 Rolle 导数论证对两个反向参数的直接运用。同时，\(B_n=\sum_{j=0}^n(-1)^j j!\,{n\brace j}/(j+1)\)，由 \(\log(1+Y)/Y\) 代入 \(Y=e^X-1\) 得到。因此其分子绝对值至多 \((n+1)!(n+1)n^n\)。于是对任意固定 \(0<c<1\) 和充分大的 \(p\)，所有偶数 \(2\le n\le c\sqrt{\log p/\log\log p}\) 均属 \(\mathcal T_p\)。[结式的实根证明与界](FIRST_CASE_CUMULANT_INCIDENCE.md#1-两种奇偶性共用的整数证书)

在密度一的素数集合上还能取得更大的共同域。固定 \(\alpha>1/2\)，置 \(M=\lfloor\sqrt p/(\log p)^\alpha\rfloor\)。则 \(2\le n\le M\) 中除 \(o(M)\) 个以外的所有偶数均属 \(\mathcal T_p\)。确实，在一个二进区间 \([X,2X]\) 上用区间内 \(M\) 的上界 \(M_X\)。所有 \(n\le M_X\) 的 \(H_n|\operatorname{num}(B_n)|\) 乘积的对数是 \(O(M_X^3\log M_X)\)。每次素数与指标的整除关联至少贡献 \(\log X\)。除以区间的素数个数，再除以 \(M_X\)，得平均失效率 \(O((\log X)^{1-2\alpha})\)。以其平方根为阈值用 Markov 不等式，再对二进区间求和，得到断言。这里求得的是每颗原素都必须满足的共同分裂以及实际的元素范数。

## 4. 最高项的整数证书

对正则的候选 \(n\ge4\)，设 \(B_n=b/d\) 为既约分数，令
\[
 G_n(X)=nd(1-X)^n\kappa_n((1-X)^{-1})-b(1-X)^n .
\]
若 (3) 有解，\(p\) 必整除 \(F_n,F_n^*,G_n\) 三个两两结式的最大公因数。可去掉其与 \(b(n+2)!\) 共有的全部素因子，因为候选须满足 \(p\ge n+3,\ p\nmid b\)。对余下素还须检验 \(p\mid\operatorname{num}(B_{p+1-n})\)。三个结式只用作必要条件，不需要假定从两两公共根能还原同一个根。

复算还直接在有限域检验 (3)。置 \(r=-t/(1-t)\)，由 \(t(1-t)d/dt=r\,d/dr\) 有
\[
    \kappa_n(t)=-\frac{\sum_{j=1}^{p-1} j^{\,n-1}r^j}{1-r^p}
    \quad\text{于 }\mathbf F_p(r),\qquad n\ge2 .
\]
因此可以用一次多项式卷积同时取得全部非退化 \(t\) 的值。程序对 \(p\le101\) 的全部允许偶权和参数，用定义中的逐次求导独立核对了该式及有限域计算。Bernoulli 数用生成级数求逆。[可复算的程序](verify_reflected_norms_and_first_case_support.py)

**不限制素数大小的 206 权界。** 对所有偶数 \(4\le n\le206\) 算出上述三个整结式并剥除 \(b(n+2)!\) 的素因子。只有下表四组 \((n,p)\) 留下。每行的两个共同零点在原边的 \(\kappa_n((1-u)^{-1})\) 也为零，故均不满足 (3)。表末还用完全独立的必要条件核查了这四行。

| \(n\) | \(p\) | \(u\) 使两侧同时为零 | \(B_n\bmod p\) | \(B_{p+1-n}\bmod p\) |
| ---: | ---: | --- | ---: | ---: |
| 6 | 13 | 4，10 | 9 | 3 |
| 10 | 61 | 14，48 | 1 | 25 |
| 14 | 43 | 7，37 | 37 | 8 |
| 48 | 73 | 9，65 | 41 | 34 |

故对任何素指数，正则最高权都大于 \(206\)。对假想第一情形整数解，前稿的 358 个素因子证书又给出 \(n\le206\) 全部正则。结合 \(w=p+1-n\in J\) 得到下述不依赖参数的结论。在每颗实际标记素上，要么 \(D=0\) 并有该素在 \(L'\) 完全分裂，要么
\[
                         208\le \deg D\le p-207 .                     \tag{4}
\]
本轮重新核验了这 358 个素因子的素性、因式乘积与底数二同余。另从生成级数独立重建 \(p\le20000\) 的全部不规则权。在其中 900 个不规则素指数的 1153 个反射候选上，没有一组两个侧参数同时为零，也没有不规则权互为所需伙伴。这给出该范围整套判据的交叉验证。这个范围属于项目已经排除的指数区间。[低权正则性的证明及因子证书](FIRST_CASE_CLASS_SQUARE_BLOCK.md#1-到-206-的低指标全部正则) · [结式与逐指数复算](verify_reflected_norms_and_first_case_support.py)
