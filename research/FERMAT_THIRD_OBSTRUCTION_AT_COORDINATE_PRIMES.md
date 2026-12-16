# 三次共轭差的坐标素局部值与同一射线域

下文的坐标素读值也决定了两个有理数域中原坐标比范数核的差异。每个温和坐标素若检出 \(C_p\) 且该坐标重数素于 \(p\)，就在后一座域中排除一条指数方向。[两域上的整体范数，式 (9)–(10)](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

设 \(a^p+b^p+c^p=0\) 是本原非零整数解，\(p\ge37,\ H=v_p(c)\ge3\)，且 \(V=a^{2p}+a^pb^p+b^{2p}\) 非有理 \(p\) 次幂。取 \(K=\mathbf Q(\zeta_p),\ M=K(\Theta),\ \Theta^p=V,\ \sigma\Theta=\zeta_p\Theta,\ D=\sigma-1\)，以及
\[
 f=\prod_{i=a,b,c}(1-\Theta/i^2),\qquad
 C_p=\prod_{h=1}^{p-1}(1-\zeta_p^h)^{h^2}.
\]
已有 \(f=D^2 y\)。记 \(G\) 为 \([N_{M/K}y]\bmod\langle[V]\rangle\) 在 \(K^\times/K^{\times p}\) 中唯一的纯 \(\omega^{-2}\) 提升。本稿的 \(G/C_p\) 指这一提升与 \([C_p]\) 的商，开根不依赖代表。原稿已算出 \(G\) 在 \(p\) 处及每颗 \(\ell\mid V\) 处的相应局部类或赋值，也已处理线性和上的零相位素。[第三个原像的整体类，第 6–8 节](FERMAT_SECOND_DIFFERENCE_OF_THE_THREE_ORIGINAL_FACTORS.md)

## 1. 非零尖点相位也给出同一局部类

**定理（本稿推导）。** 对每颗整除 \(abc\) 的有理素 \(q\) 以及 \(K\) 中每颗 \(Q\mid q\)，均有
\[
                          [G]_Q=[C_p]_Q\quad\text{于 }K_Q^\times/K_Q^{\times p}.       \tag{1}
\]
若 \(q\ne p,\ q\mid i\)，结论同时覆盖 \(-j/l\bmod q\) 阶为 \(1\) 或 \(p\) 的两种原坐标情形。

**证明。** \(q=p\) 是原稿第 6 节的野素计算。设 \(q\ne p\)，\(q\mid i\)，另两坐标为 \(j,l\)。取 \(\theta_q\equiv-jl\bmod Q\) 的当地根。它由 \(V=(-jl)^p+i^{2p}\) 及 Hensel 引理给出。于是 \(M\otimes_K K_Q\) 分裂，\([V]_Q=0\)。记 \(z=\zeta_p\bmod Q,\ -j/l=z^r\)，对 \(k\in\mathbf F_p\) 以整数代表定义 \(b_k=\binom{k}{2}\bmod p\)。在当地乘法群模 \(p\) 幂中用加法记类，令 \(\eta_{J,k}=1-\zeta_p^k\theta_q/J^2\)。分支上的二阶差分给
\[
 [G]_Q=\sum_{k\in\mathbf F_p}b_k\bigl([\eta_{i,k}]+[\eta_{j,k}]+[\eta_{l,k}]\bigr).
\]
确实，将 \(f_k=y_{k+2}y_k/y_{k+1}^2\) 代入，\(b_k-2b_{k-1}+b_{k-2}=1\) 给出 \([\prod_k y_k]\)。在第一行 \([\eta_{i,k}]=[-\zeta_p^k\theta_q/i^2]\)，因两者之比为主单位；主单位在 \(q\ne p\) 时可开 \(p\) 次根。由 \(\sum b_k=\sum k b_k=0\bmod p\)，此行贡献为零。

第二行 \(\theta_q/j^2\equiv z^{-r}\)，故 \(k\ne r\) 时 \([\eta_{j,k}]=[1-\zeta_p^{k-r}]\)。完整一行的乘积是 \((il/j^2)^p\)，而 \(\prod_{h=1}^{p-1}(1-\zeta_p^h)=p\)，遂有 \([\eta_{j,r}]=-[p]\)。第三行的特殊位是 \(-r\)，同理 \([\eta_{l,-r}]=-[p]\)。这一步处理了特殊因子的全部赋值及其单位部分。合并三行，所得类为
\[
 \sum_{h=1}^{p-1}
   \bigl(b_{h+r}-b_r+b_{h-r}-b_{-r}\bigr)[1-\zeta_p^h]
       =\sum_{h=1}^{p-1}(h^2-h)[1-\zeta_p^h]=[C_p].
\]
末一步用 \(\prod_h(1-\zeta_p^h)^h\) 为 \(K\) 中的 \(p\) 次幂，此式也可直接配对 \(h,p-h\)，余下的根单位指数为 \(\sum_{h=1}^{(p-1)/2}h^2\equiv0\bmod p\)。证毕。

## 2. 射线域、次数 \(p\) 子域与坐标素分解

在每颗 \(\ell\equiv1\bmod3p,\ \ell^w\Vert V\) 处选一颗 \(P_\ell\mid\ell\)，以该处的 \(\bar\zeta_p\) 标记 \(a/c,b/c\) 的 \(p\) 部指数 \(u_\ell,v_\ell\)。置
\[
 D_\ell=u_\ell^2-u_\ell v_\ell+v_\ell^2,\qquad
 \mathcal R=\{\ell: wD_\ell\ne0\bmod p\},\qquad m=\prod_{\ell\in\mathcal R}\ell .
\]
改变标记只将 \(D_\ell\) 乘以非零平方。\(\mathcal R\) 非空时，\(L=K(\sqrt[p]{G/C_p})\) 对 \(K\) 循环，次数为 \(p\)，相对导子为 \(m\mathcal O_K\)，相对判别式为 \((m\mathcal O_K)^{p-1}\)。它在 \(pabc\) 的上素全分裂。\(H=3\) 时三轴迹定理保证 \(\mathcal R\ne\varnothing\)；若这时原三座纯域的逐层范数方向只有第 \(i\) 条轴，则
\[
                 m=\prod_{\substack{\ell^w\Vert U_i\\p\nmid w}}\ell .
\]
这是因为该轴外全部非零方向的重数都是 \(p\) 的倍数，而轴上非零方向的 \(D_\ell\) 都是非零平方。[非幂轴与唯一轴条件](FERMAT_COORDINATE_PRIMES_DETECT_A_SECOND_NORM_DIRECTION.md)

上述导子公式来自原稿式 (6) 及第 8 节的全部赋值。\(C_p\) 的 \(p\) 外赋值均为零，故 \(\ell\ne p\) 的上素分歧当且仅当 \(\ell\in\mathcal R\)。这些素全部温和分歧，非平凡字符的导子指数为一。式 (1) 给其余所述分裂，导子判别式公式给相对判别式。由此 \(\mathrm{Cl}_{m\mathcal O_K}(K)\) 在杀掉 \(p\) 倍元素和 \(pabc\) 的每颗上素的射线类后仍有阶 \(p\) 商。该商的 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\) 权为 \(\omega^3\)，因为 Kummer 配对的值在 \(\mu_p\)，根式的权为 \(\omega^{-2}\)。[Milne，《Class Field Theory》，V 定理 3.27](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=174)

设 \(d=\gcd(3,p-1)\)。\(L/\mathbf Q\) 的群为 \(C_p\rtimes\Delta\)，\(\delta_h\) 在 \(C_p\) 上乘 \(h^3\)。补群存在由两群阶互素得出，其固定域 \(J\) 的次数为 \(p\)，且
\[
 (r_1(J),r_2(J))=(1,(p-1)/2),\qquad
              |\operatorname{disc}(J)|=p^{p-1-d}\prod_{\ell\in\mathcal R}\ell^{p-1}.       \tag{2}
\]
事实上 \(J\) 的 \(p\) 个嵌入可标为 \(\mathbf F_p\)。复共轭作为线性部分为 \(-1\) 的仿射变换有恰一个不动点。每个 \(\ell\in\mathcal R\) 的惯性为平移群，温和全分歧，故判别式指数为 \(p-1\)。在 \(p\) 处 \(L/K\) 分裂，惯性同构于 \(\Delta\)，且在这 \(p\) 个嵌入上有一个固定点，另有 \(d\) 个长 \((p-1)/d\) 的轨道。温和判别式指数是总次数减去惯性轨道数，给 \(p-1-d\)。其他有限素不分歧。

若 \(q\ne p,\ q\mid abc\)，在 \(J\) 中 \(q\) 的分解型是 \(\mathbf F_p\) 上乘 \(q^3\) 的循环型。理由是 Frobenius 的线性部分为 \(q^3\)：若它不等于一，平移部分可由换原点消去；若等于一，提升到 \(K\) 次数 \(\operatorname{ord}_p(q)\) 素于 \(p\)，而 (1) 迫使此幂的 Frobenius 平凡，故平移部分本身为零。特别地，\(q^3\equiv1\bmod p\) 时完全分裂；其余情况下有一颗一次素及 \((p-1)/\operatorname{ord}_p(q^3)\) 颗次数 \(\operatorname{ord}_p(q^3)\) 的素。

**范数推论。** 若 \(x\in\mathbf Q^\times\) 的有限素支撑在 \(pabc\) 中，则
\[
 x\in N_{J/\mathbf Q}J^\times
 \quad\Longleftrightarrow\quad
 x\bmod\ell\in(\mathbf F_\ell^\times)^p\quad(\ell\in\mathcal R).
\]
各 \(q\mid abc,\ q\ne p\) 及实位有一次分支；在 \(p\) 处，\(L/K\) 分裂而 \(K/\mathbf Q\) 全分歧，故分解群等于惯性群，上述不动点同样给一次分支。导子素处温和全分歧，单位范数的剩余恰为 \(p\) 次幂，主单位均可在底域开 \(p\) 次根。其余有限素不分歧且 \(x\) 为单位。\(J\) 的正规闭包群为 \(C_p\rtimes C_{(p-1)/d}\)。两循环群的二阶整同调为零，非平凡标量的差是模 \(p\) 单位，混合的一阶同调亦为零；因此 Schur 乘子为零，已知的亚循环范数原理给出整体等价。[Hoshi–Yamasaki，定理 3.2](https://arxiv.org/pdf/2503.14365#page=6)

每个坐标比在全部导子素处都有整除 \(3p\) 的剩余阶，而这些素均为 \(1\bmod 3p^2\)，故每个齐次坐标比都是这同一个 \(J\) 的整体范数。若 \(H=3\) 且只余一条纯域范数方向轴，则在导子素上 \(p,j,l\) 全为 \(p\) 次剩余，\(i/l\) 的阶整除 \(3p\)，所以 \(p,a,b,c\) 也分别是 \(J\) 的整体范数。[唯一轴的坐标剩余检验，第 2 节](FERMAT_COORDINATE_PRIMES_DETECT_A_SECOND_NORM_DIRECTION.md)

## 3. 实际导子素与原坐标素的 Jacobi 和互反

续稿在同一导子上以饱和的权三 \(S\)-单位及 \(S\)-理想类取代直接的 Jacobi 和，给出不带 Bernoulli 例外的 \(r+\epsilon\) 个独立方向，并证明指定分歧向量的充要条件。[完整的 Frobenius 核与两个例外指数的维数下界](FERMAT_WEIGHT_THREE_S_UNITS_AND_EXACT_TAME_CONDUCTORS.md)

**命题（本稿推导）。** 令 \(q_1,\ldots,q_r\) 为任意互异的 \(q\mid abc,\ q\ne p,\ q\equiv1\bmod p\)。在各 \(q\) 上选 \(\mathfrak q\) 并令 \(\chi_{\mathfrak q}:\mathbf F_q^\times\to\mu_p\) 约化为 \(x\mapsto x^{(q-1)/p}\)。字符在零取零，记
\[
 J_{\mathfrak q}=\sum_{x\in\mathbf F_q}\chi_{\mathfrak q}^{-1}(x)\chi_{\mathfrak q}^{-1}(1-x),\qquad
 e_3=(p-1)^{-1}\sum_{s\in\mathbf F_p^\times}s^{-3}\delta_s .
\]
投影作用在模 \(p\) 幂类上；对所得类任选数域中的代表。令 \(T\) 为把所有 \(e_3[J_{\mathfrak q}]\) 的 \(p\) 次根加入 \(K\) 的域。则在 \(\mathrm{Gal}(T/K)\) 的加法记号下，
\[
             \sum_{\ell\in\mathcal R}v_\ell(V)D_\ell\,
                        \mathrm{Frob}_{P_\ell}(T/K)=0 .               \tag{3}
\]
若 \(p\nmid\operatorname{num}(B_{p-3})\)，则 \([T:K]=p^r\)。尤其当 \(\mathcal R\) 为单素集时，这颗实际素的上素在此 \(p^r\) 次扩张全部分裂；有多颗时，(3) 给带有实际重数、各系数均非零的线性关系。三个坐标均可各选一颗这样的 \(q\)：齐次圆分数 \((j^p+l^p)/(j+l)>p\)，在 \(p\) 的重数至多一，任何其他素因子 \(q\) 整除 \(i\) 且 \(-j/l\) 的阶为 \(p\)。三个坐标两两互素。[坐标素存在性的详细证明，第 5 节](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

**证明。** 设 \(\alpha\) 是 \(K\) 中任一仅在 \(pabc\) 上有非零赋值的数。对 \(G/C_p,\alpha\) 用 \(p\) 次 Hilbert 符号乘积公式。(1) 消去 \(pabc\) 的所有局部符号，非导子处若 \(\alpha\) 为单位则局部符号为一。在 \(\ell\in\mathcal R\) 的各上素，令 \(P_{\ell,t}\) 表示 \(\zeta_p\mapsto z^t\) 的标记，\(z=\zeta_p\bmod P_\ell\)。原稿式 (6) 给 \(G/C_p\) 的赋值为 \(-2v_\ell(V)t^{-2}D_\ell\bmod p\)。将 \(\alpha\) 的局部剩余符号从底 \(z^t\) 换到底 \(z\)，还需乘 \(t^{-1}\)；此时读取的是 \(\delta_t\alpha\) 在 \(P_\ell\) 的值。故乘积公式给
\[
               \sum_{\ell\in\mathcal R} v_\ell(V)D_\ell
                       [e_3\alpha]_{P_\ell}=0 ,
\]
其中 \([\,\cdot\,]_{P_\ell}\) 表示以 \(z\) 记的 \(p\) 次剩余符号指数，已消去共同非零因子 \(\pm2(p-1)\)。Jacobi 和在 \(q\) 外都是单位，故将每个 \(J_{\mathfrak q}\) 代入即给 (3)。换 \(P_\ell\) 时二次系数与 Frobenius 的变化互相抵消。

最后，所用 Jacobi 和的理想分解为 \((J_{\mathfrak q})=\mathfrak q^{\,C}\)，其中 \(C=\sum_{p/2<t<p}\delta_t^{-1}\)。在第三权上 \(C\) 的标量为
\[
              \sum_{p/2<t<p}t^{-3}=2B_{p-3}\pmod p .
\]
事实上以 \(t\mapsto p-t\) 化到下半和，再用 \(t^{-3}=t^{p-4}\bmod p\) 和 Bernoulli 多项式求和。因 \(B_{p-3}(1/2)=(2^{4-p}-1)B_{p-3}\)，下半和为 \(-2B_{p-3}\bmod p\)。故在所列 Bernoulli 条件下，每个投影在自己 \(q\) 上的理想赋值向量均非零模 \(p\)，在其他所选 \(q\) 上全为零，遂得幂类独立和所称次数。没有该条件时，(3) 仍成立。[所用取向和 Jacobi 和的理想分解，第 1 节](FERMAT_SINGLE_COFACTOR_JACOBI_LOGARITHMS.md)

**一个两行排除。** 对 \(p=37\)，下表为 (3) 的矩阵条目 \([e_3J_{\mathfrak q}]_{P_\ell}\)。行选 \(q\) 上的一颗素使 \(\zeta\) 约化为 \(g_q^{(q-1)/37}\)，列选 \(\ell\) 上的一颗素使 \(\zeta\) 分别约化为 \(154672,\ 596467\)。四个有理素均为 \(1\bmod 37^2\)，且 \(37\) 在四个剩余域中都是 \(37\) 次幂，故单独检验这两个条件不会排除此组合。

| 坐标候选素 \(q\) | \(g_q\) | \(\ell=714619\) | \(\ell=1289599\) |
|---:|---:|---:|---:|
|238207|5|15|32|
|1092463|7|1|31|

可按如下有限求和复算。置 \(c_k=\#\{x\in\mathbf F_q\setminus\{0,1\}:-\log_{g_q}x-\log_{g_q}(1-x)\equiv k\bmod37\}\)。对列底 \(z\)，该项等于
\[
 36^{-1}\sum_{t=1}^{36}t^{-3}
       \operatorname{ind}_z\!\left(\left(\sum_{k=0}^{36}c_k z^{tk}\right)^{(\ell-1)/37}\right)
 \pmod {37}.
\]
这两个列底分别是模 \(\ell\) 的原根 \(2,6\) 的 \((\ell-1)/37\) 次幂。行列式为 \(26\bmod37\)。因此若两颗行素都整除 \(abc\) 且 \(\mathcal R\ne\varnothing\)，实际导子支撑不可能包含在所列两颗列素中；若只知一颗行素整除 \(abc\)，该行的两个非零条目已分别排除相应的单素导子。此例说明如何使用同一原解的两组素。排除一般解仍需对其实际素建立统一的非消失结果。

## 4. 两颗辅助素直接检出非零局部类

两张证书也给第三障碍的每个循环 \(p^2\) 提升施加 \(p^2\mid v_q(x)\) 的范数必要条件。若其温和导子为空而障碍非零，全部权三循环层还有齐次范数商的精确群型。[实际导子决定的提升高度与坐标范数，式 (2)–(7)](FERMAT_CYCLIC_LIFTS_OF_THE_THIRD_OBSTRUCTION.md)

对 \(p=16843,\ 2124679\)，分别取 \((q,m)=(370547,22),\ (135979457,64)\)，其中 \(q=mp+1\)。两行的 \(p\) 次幂子群中均无 \(x+y=-1\)，所以原费马等式强迫 \(q\mid abc\)。取 \(\zeta_p\bmod q=118287,\ 88748035\)，对应的 \(C_p^m\bmod q\) 分别为 \(168587,\ 108227086\)，均非一。式 (1) 遂在这颗实际坐标素上给出 \(G_Q\ne0\)。该结论适用于任意 \(H\ge3\) 的非幂 \(V\) 分支。若 \(\mathcal R=\varnothing\)，原有的 \(G=e[C_p]\) 再给 \(e=1\)。[两张证书的素性、子群及圆分乘积复算](verify_third_obstruction_at_coordinate_primes.py) · [与其他指数合并的连续范围，第 6 节](FERMAT_EXPLICIT_CYCLOTOMIC_PRODUCT_FOR_THE_THIRD_OBSTRUCTION.md)

这两颗素还满足 \(p\nmid m\)。Furtwängler 第一定理要求每颗 \(q\mid ab\) 的 \(q^{p-1}\equiv1\bmod p^2\)，而 \(q=1+mp\) 与之冲突，故 \(q\mid c\)。因 \(a+c,b+c\) 都是整数 \(p\) 次幂，\(-a/b\bmod q\) 也是 \(p\) 次幂；其阶又整除 \(p\)，而 \(p^2\nmid q-1\)，所以 \(q\mid a+b\)，且提升指数公式给 \(v_q(a+b)=p\,v_q(c)\)。[Gras–Quême，备注 3(i)、(iv)](https://arxiv.org/pdf/1103.4692#page=17)

令 \(n=v_q(c)\)。原方程与三个线性根允许每个 \(n\ge1\) 的 \(q\) 进提升。整体上，对一族仅按 \(p,q\) 和剩余标记预选的斜率 \(k_j\)，移位圆分值 \(\Phi_p(k_j a/d,-b/d)\) 在 \(q\) 以外的 Frobenius 和在 \(j<n\) 为同一非零值，在 \(j\ge n\) 为零，其中 \(d=\gcd(k_j,b)\)。因此即使 \(p\mid n\)，第一项也强迫出现另一颗具有非零圆分单位字符且重数未被 \(p\) 整除的实际素。改用原侧根可从一次外部字符和读出 \(n\bmod p\)。[重数的整体互反公式 (2)、(3)](FERMAT_RECIPROCITY_FOR_THE_MULTIPLICITY_AT_A_FORCED_COORDINATE_PRIME.md)

两例均可在同一个原线性商 \(X/Y=(a+b+2c)/c\) 的既约式中找到严格更大的素。取 \(d=\operatorname{ord}_q(2)/p\)，分别为 \(22,32\)。则 \(q\) 在 \(\Phi_{pd}(X,Y)\) 的重数恰为一，且有 \(\ell>q\) 也整除该值，\(\operatorname{ord}_\ell(X/Y)=pd\)，其重数不被 \(p\) 整除，且在对应上素 \(C_p\) 非 \(p\) 次剩余。这对 \(n\) 的所有取值均成立。已知的整除关系将 \(\ell\) 放在这个原始圆分值中；\(\ell\mid c\) 仍需另外证明。[严格增素及其剩余方程](FERMAT_RECIPROCITY_FOR_THE_MULTIPLICITY_AT_A_FORCED_COORDINATE_PRIME.md#5-同一原线性商上必有严格更大的非分裂素)
