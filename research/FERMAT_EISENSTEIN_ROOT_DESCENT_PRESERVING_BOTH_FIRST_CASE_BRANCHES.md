# 第一情形零商的艾森斯坦整数下降

**定理【本稿推导】。** 设 \(p>3\) 为素数，\((a,b,c)\) 为带符号、本原、非零的第一情形费马点。记
\[
 A=a^p,\quad B=b^p,\quad C=c^p,\quad A+B+C=0,\qquad
 V=(A^2+B^2+C^2)/2,\quad u=v_3(V),\quad W=V/3^u .
\]
则 \(u=0\) 当 \(3\mid abc\)，\(u=1\) 当 \(3\nmid abc\)。若 \(W=w^p\)，存在同一素指数的本原第一情形费马点 \((a',b',c')\)，其 \(u'=u,\ W'=w\)，且 \(\max(|a'|,|b'|,|c'|)<\max(|a|,|b|,|c|)\)。因此在每个非空的三进分支内都有一个点，使先前构造的相对分裂类群商非零。给定初始点，其全部三外支撑素沿下降原样保留。[指定的相对商及零商等价条件，第 2、4 节](FERMAT_FIRST_CASE_EISENSTEIN_ANGLES_AND_RELATIVE_CLASS_QUOTIENTS.md)

## 1. 共轭互素的整根

取 \(\rho^2+\rho+1=0\)，\(F=\mathbf Q(\rho)\)，\(\lambda=1-\rho\)，\(D=\rho-\rho^2\)，\(\alpha=B-\rho A\)。\(N\alpha=V\)。若 \(3\mid abc\)，则 \(3\nmid V\)。否则 \(A,B,C\) 皆为同一非零剩余类模三，\(V=(A-B)^2+3AB\) 给 \(v_3(V)=1\)。令
\[
                         \delta=\alpha/\lambda^u.
\]
当 \(u=1\) 时，\(\alpha\) 在三上的素理想恰有一次赋值，故 \(\delta\) 为代数整数且是该处的单位。若某个三外素理想同时整除 \(\alpha,\bar\alpha\)，两者相减可知其整除 \(A\)，继而整除 \(B\)，与本原性矛盾。故 \((\delta,\bar\delta)=1\)，且 \(N\delta=W=w^p\)。每个进入 \((\delta)\) 的素理想都在分裂有理素之上，其共轭不进入，赋值即是 \(W\) 在该有理素处的赋值。艾森斯坦整数环为欧几里得环，\(\mu_6\) 上可开 \(p\) 次根，故存在 \(\gamma=m+n\rho\) 使
\[
                   \delta=\gamma^p,\qquad N\gamma=w,\qquad
                   (\gamma,\bar\gamma)=1,\qquad 3\nmid w .
\]

## 2. 两套整数坐标

记 \(x_j=\rho^j\gamma,\ y_j=\bar x_j,\ j=0,1,2\)。根据三进分支分别取
\[
 S_j=
 \begin{cases}
 (x_j-y_j)/D,&u=0,\\
 x_j+y_j,&u=1 .
 \end{cases}
\]
三项皆是整数，和为零。当 \(u=0\)，把 \(\gamma\) 换成 \(\delta=B-\rho A\) 后，按 \(j=0,1,2\) 排列的三个差商为 \((-A,-C,-B)\)。当 \(u=1\)，代入 \(\delta=(B-\rho A)/(1-\rho)\)，三个迹为 \((-C,-B,-A)\)。因 \(j\mapsto pj\bmod3\) 为置换，
\[
 M_j=\begin{cases}
 (x_j^p-y_j^p)/D,&u=0,\\
 x_j^p+y_j^p,&u=1
 \end{cases}
\]
逐项遍历 \(-A,-B,-C\)。特别 \(M_j\ne0,\ p\nmid M_j\)。在各支中分别有如下整系数分解
\[
 M_j=S_jL_j,\qquad
 L_j=
 \begin{cases}
 \sum_{k=0}^{p-1}x_j^{p-1-k}y_j^k,&u=0,\\
 \sum_{k=0}^{p-1}(-1)^k x_j^{p-1-k}y_j^k,&u=1 .
 \end{cases}
\]
两个和式均为共轭不变的代数整数，故 \(L_j\in\mathbf Z\)。若有理素数 \(q\mid S_j\)，先有 \(q\ne p\)。取 \(q\) 上任一素理想 \(\mathfrak q\)。差商支有 \(x_j\equiv y_j\bmod\mathfrak q\)，迹支有 \(x_j\equiv-y_j\bmod\mathfrak q\)。因 \((\gamma,\bar\gamma)=1\)，两者都是该处单位。模 \(\mathfrak q\) 代入相应符号，两个和式都给 \(L_j\equiv p\,y_j^{p-1}\ne0\)。这同时处理 \(q=2\) 和 \(q=3\)。于是 \(\gcd(S_j,L_j)=1\)。由 \(M_j\) 为带符号整数的 \(p\) 次幂及 \(p\) 为奇数，\(S_j=(a'_j)^p\)，其中 \(a'_j\) 非零且素于 \(p\)。不同 \(S_j\) 分别整除两两互素的 \(A,B,C\)，故新点本原；\(\sum_j S_j=0\) 给出其费马方程。

## 3. 精确递推及下降深度

将 \(\gamma=m+n\rho\) 代回，得到
\[
\begin{array}{c|c|c}
u &(S_0,S_1,S_2)&(S_0^2+S_1^2+S_2^2)/2\\ \hline
0&(n,m-n,-m)&m^2-mn+n^2=w\\
1&(2m-n,-m-n,2n-m)&3(m^2-mn+n^2)=3w .
\end{array}
\]
这证明 \(V'=3^u w\)。因 \(3\nmid w\)，同支性和 \(W'=w\) 同时成立。令 \(H=\max(|a|,|b|,|c|)\)。为估计高度，可将同号的一对临时记为 \(A,B\)，于是 \(|C|=H^p\) 且 \(V=C^2-AB\le H^{2p}\)。各 \(S_j\) 的绝对值至多 \(2\sqrt w\)，故 \(H'\le(2H)^{1/p}<H\)，其中 \(H\ge2\)。又 \(W>1\)，因为 \(V\ge H^{2p}/2>3\)。设
\[
  e=\min_{q\mid W}v_p(v_q(W)).
\]
重复上述构造恰能走 \(e\) 步；终点满足 \(W_{\!*}=W^{1/p^e}\)，至少一颗支撑素的赋值素于 \(p\)。若第一情形有解，在任一实际出现的三进分支中取最小高度点，即得其指定相对商秩至少一。此结论只用艾森斯坦整数分解、第一情形的互素性及零商判据。它还给出从每个零商点到非零商点的具体变换。[原平方变换及其不同的下降量](FERMAT_SQUARE_TRANSFORM_AND_NONPOWER_REDUCTION.md)

对 \(|m|,|n|\le14\) 中 \(\gcd(m,n)=1,\ 3\nmid N\gamma,\ N\gamma>1\) 的整数输入，在 \(5\le p\le29\) 的八个素数和两个分支上，逐个复算了 5952 组迹或差商坐标及其逆映射，检验 17856 个整数的 Lucas 分解和两因子的最大公因子。此处检验的是有恒等式的整系数输入。[艾森斯坦整数的精确算术复核](verify_first_case_eisenstein_root_descent.py)

## 4. 原点的野素深度与整条根式塔

可固定新坐标的符号和顺序，使第 1 节的参数逐次取根。\(u=0\) 时取新坐标的 \(p\) 次方为 \((-S_0,-S_2,-S_1)\)，\(u=1\) 时取 \((-S_2,-S_1,-S_0)\)。代入上表均得 \((B'-\rho A')/\lambda^u=\gamma\)。因 \(F\) 中没有非平凡的 \(p\) 次单位根，每次开根唯一，故原点与终点的参数满足
\[
                  \delta=\delta_{\!*}^{\,p^e},\qquad
                  N\delta_{\!*}=W_{\!*}.
\]
终点也是第一情形点；其分量 \(\alpha_{\!*}\) 由已有的圆分因子局部同余在每个 \(F_v,\ v\mid p\) 中为 \(p\) 次幂。具体地，取 \(\eta^p=\rho\) 的三次单位根，则 \(\alpha_{\!*}\equiv(b_{\!*}-\eta a_{\!*})^p\bmod p^2\)，两边皆是单位；\(F_v/\mathbf Q_p\) 无分歧，\(1+p^2\mathcal O_v\subset F_v^{\times p}\)。第一情形的底数三条件 \(3^{p-1}=1\bmod p^2\) 使 3 是 \(\mathbf Q_p\) 的 \(p\) 次幂。由 \(\lambda^2=-3\rho\)，\(\lambda\) 同样是 \(F_v\) 的 \(p\) 次幂。于是原点满足
\[
          \delta\in F_v^{\times p^{e+1}}\quad(v\mid p),\qquad
          W^{p-1}\equiv1\pmod {p^{e+2}} .
\]
第二式来自取局部范数（分裂时取两分量的乘积），再对有理 \(p\) 进单位应用费马小定理和二项式展开。[终点的局部因子推导，第 2 节](FERMAT_FIRST_CASE_EISENSTEIN_ANGLES_AND_RELATIVE_CLASS_QUOTIENTS.md) · [第一情形的底数三条件](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

从原点的有理整数直接置 \(R=3^uW^{1/p^e}=V_{\!*}\)，并令 \(E=F(\zeta_p)\)。对 \(j\ge1\) 在固定复嵌入中取正实根，置
\[
 K_j=E^+(\sqrt[p^j]{R}),\qquad B_j=\mathbf Q(\zeta_p)^+(\sqrt[p^j]{R}).
\]
设 \(r_{\!*}\ge1\) 是终点四个指定元给出的秩，\(C_p^{\rm spl}\) 表示除去 \(p\) 上素类的普通 \(p\) 类群。则对所有 \(j\ge1\)，
\[
 \ker\!\left(N_{K_j/B_j}:C_p^{\rm spl}(K_j)\longrightarrow C_p^{\rm spl}(B_j)\right)
         \twoheadrightarrow (\mathbf Z/p)^{r_{\!*}} .
\]
证明如下。取 \(q\mid W_{\!*}\) 且 \(p\nmid v_q(W_{\!*})\)。\(q\ne3,p\)，后者用第一情形的 \(p\nmid V\)。\(q\) 在 \(E\) 不分歧。取 \(E^+\) 上方一素，由根的赋值 \(v_q(R)/p^j\)，局部和全局的次数均恰为 \(p^j\)，且此素逐层唯一延拓、全分歧。在 \(K_1\) 处固定这样一素，其在每个非平凡中间域 \(K_1\subsetneq I\subset K_j\) 中也全分歧（塔中局部分歧指数乘法及全次数上界）。由终点定理有处处不分歧、\(p\) 上各素全分裂的阿贝尔扩张 \(T_1/K_1\)，群为 \((\mathbf Z/p)^{r_{\!*}}\)，且 \(\mathrm{Gal}(K_1/B_1)\) 的非平凡元在此群上取负。于是 \(T_1\cap K_j=K_1\)；因 \(T_1/K_1\) 为 Galois，基变换保留全部次数。\(T_1K_j/K_j\) 仍不分歧且 \(p\) 上全分裂。两座实底域的次数之比为二，固定正实根并翻转 \(F\) 的自同构，与原有提升在交域上的作用相容，在基变换后的群上仍取负。奇数 \(p\) 时 \(1-\iota\) 的像属于范数核且在负商上给乘二，遂得所称满射。此论证只在实际的阿贝尔类扩张一侧使用正规性。[首层反作用与类域，第 2 节](FERMAT_FIRST_CASE_EISENSTEIN_ANGLES_AND_RELATIVE_CLASS_QUOTIENTS.md)

## 5. 逐个点的外部判据与三进检验

若引入已发表的模方法定理，原先的零商条件在每一个原始点上也可排除。当 \(u=0\) 时，\((ab)^p+w^p=(c^p)^2\) 给出 \(X^p+Y^p=Z^2\) 的非平凡本原解，违背 Darmon–Merel 主定理第 2 项。\(u=1\) 时，\((c^2)^p+(-ab)^p=3w^p\) 给出 Serre–Mazur–Kraus 方程在系数 \(3\)、幂次 \(1\) 的非零本原解，违背 Cohen 定理 15.5.3。这里 \(w\) 与 \(abc\) 互素，\(\gcd(c,ab)=1\)；\(|abc|>1\)，所以两处所引定理的本原性及非平凡性均满足。这两个逐点排除依赖椭圆曲线模性与降层；第 1–4 节的存在性、精确根深度及塔上商采用艾森斯坦整数下降。[Darmon–Merel 原文，第 2 页](https://perso.imj-prg.fr/loic-merel/wp-content/uploads/merel-pub/winding.pdf#page=2) · [Cohen 原著，第 15.5 节和定理 15.5.3](https://maths.dur.ac.uk/users/herbert.gangl/ch.pdf#page=532)

单独的三进整性条件对两个分支都有解。因 \(p>3\) 为奇素数，\(x\mapsto x^p\) 是 \(\mathbf Z_3^\times\) 的自同构。在 \(u=1\) 支，取 \(A=1,\ B=1+3t,\ C=-2-3t\)，其中 \(t\in\mathbf Z_3\)，则 \(V=3(1+3t+3t^2)\)，括号内以及三个坐标均可开 \(p\) 次根。在 \(u=0\) 支可取 \(A=3^p,\ B=1,\ C=-1-3^p\)，此时 \(V=1+3^p+3^{2p}\) 为可开根的三进单位。上述例子验证的是三进域中的方程及同一幂条件。整数下降的额外约束来自全局互素因子的整幂性。
