# 第二情形三组根理想的整体 Artin 正交

本页证明：在原始本原整数第二情形中，三组圆分根式的根理想对这三组根式的全部 Artin 配对为零。这里没有不规则指标数限制，不使用 Vandiver。结论是对每个**完整根理想**的加权消失，不是逐素理想分裂。使用的外部部分定理是 [Thaine 湮灭定理，第 3 定理](https://annals.math.princeton.edu/1988/128-1/p01)，正如[圆分单位不可见性](CIRCULAR_UNIT_BLINDNESS_AND_FACTOR_ORTHOGONALITY.md)第 1–2 节所列。没有调用完整 FLT。

## 1. 足够深的三组根理想都消去圆分单位符号

记 \(K=\mathbb Q(\zeta_p)\)、\(p\ge5\)、\(A=\mathrm{Cl}(K)\{p\}\)，\(\mathcal R\subset K^\times/K^{\times p}\) 为处处不分歧根式空间。对 \(u\in\mathcal R\)，写 \(\partial u=[I]\in A[p]\)，其中 \((u)=I^p\) 使用任一具体代表；改变代表只改变 \(I\) 的主理想因子。原因是各局部扩张不分歧，赋值必须被 \(p\) 整除。

令 \(C\) 为实圆分单位群，\(C_{\rm ur}\) 为其模 \(p\) 像与 \(\mathcal R\) 的交。对任意 \(c\in C\)，\(K(\sqrt[p]c)/K\) 在 \(p\) 外不分歧。定义对远离 \(p\) 的理想 \(I\) 取加法 Artin 值 \(\Psi_I(c)\)。则
对原始整数第二情形的三组根式
\[
 \beta_i=(x+\zeta_p^iy)/(1-\zeta_p^i),\qquad
 \alpha_{D,i}=(D-\zeta_p^iz)/(D-z)\quad(D=x,y)
\]
及其根理想 \(I\)，有
\[
 \boxed{\Psi_I(c)=0\qquad(c\in C).} \tag{1}
\]

证明。每个非平凡偶权重 \(k\) 的圆分单位格在全实单位格内秩一。若其模 \(p\) 像非零，则两格指数是 \(p\) 单位，Thaine 湮灭给 \(A_k=0\)。只需考察这种 \(k\)，因为其他圆分单位分量已是全局 \(p\) 次幂。平凡权重无贡献。对应圆分单位的 Artin 权重 \(t=1-k\bmod p-1\) 是不等于 1 的奇权重。设 \(M_t\) 为该权重的最大 \(p\)-分歧阿贝尔 pro-\(p\) 群，惯性格 \(L_t\simeq\mathbb Z_p\)，有 \(0\to L_t\to M_t\to A_t\to0\)。奇挠群 \(M_t[p]\) 与 \(A_k/pA_k\) 对偶，见[射线塔](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md)第 1–4 节；在当前 \(A_k=0\) 时它为零。

记 \(r=v_p(z)\ge2\)，见[整数起点第 8 节](LOCAL_POWER_FILTRATION.md)。有 \(\beta_i/x\in U_{(pr-1)(p-1)-1}\)、\(\alpha_{D,i}\in U_{r(p-1)+1}\)，其中 \(U_d=1+\lambda^dO_{K_\lambda}\)。两者的深度均严格大于 \(t+(p-1)\)。局部对数识别第 \(t\) 个单位格，其首深度为 \(t\)，非零项的深度只能为 \(t\bmod p-1\)。因此每个误差的该权重坐标都已进入 \(p^2L_t\)；有理的 \(x\) 只贡献平凡权重。对 \((u)=I^p\) 用全局互反，便有 \(p[I]_t\in p^2L_t\)。从 \([I]_t\) 减去一个 \(pL_t\) 中的元素，使差被 \(p\) 消去；但 \(M_t[p]=0\)，所以 \([I]_t\in pL_t\)。它被所有阶 \(p\) 字符消去，得式 (1)。单有局部 \(p\) 次幂不能代替这里的第二层深度。

## 2. 整体消去不需要逐素反射

设 \(x^p+y^p=z^p,\ p\mid z\) 为假想本原整数解；使用[三组不分歧根式与谱限制](SECOND_CASE_COFACTOR_SPECTRA.md)第 1 节。令 \(I_{0,j},I_{x,j},I_{y,j}\) 分别为 \(\beta_j,\alpha_{x,j},\alpha_{y,j}\) 的分式根理想。第一组只支持在 \(z\) 的非高余因子上；后两组可能含有理分母，但因 \(D-z\) 是整数 \(p\) 次幂，分母对应的是主根理想。由第 1 节证明可对实际分式根理想使用 \(\Psi_{I_{a,j}}(c)=0\)；以下在不分歧目标上也可直接改用分子的整数根理想。为了直接应用 (1) 到分子根理想，须注意所乘的有理主理想 \((D-z)^{1/p}\) 同样对圆分单位的非平凡 \(t\) 字符取值零：其远离 \(p\) 的部分 Galois 不变，而 \(t\ne0\)。

固定 \(j\ne0\bmod p\)。下面所有“单位公式”都只用于 \(i\ne0,j\)，使 \(1-\zeta_p^{i-j}\) 非零，且在所用素处理想赋值为零。记 \(c_i=(1-\zeta_p^i)/(1-\zeta_p)\)；除去 \(\mu_p\) 相位后这是实圆分单位。

- **\(I_{0,j}\) 上。** 在每个支持素处 \(\zeta_p^j=-x/y\)，两侧线性等式给 \(x,y\) 的剩余都是 \(p\) 次幂，故 \(\zeta_p\) 的符号为零。此处两组 \(\alpha\) 均约化为 \(1\)；\(\beta_i\) 的符号为 \(c_{i-j}/c_i\) 的符号。因此 \(\Psi_{I_{0,j}}(\beta_i)=0\) 对 \(i\ne j\) 成立。
- **\(I_{y,j}\) 的分子根理想上。** 每个支持素处 \(\zeta_p^j=y/z\)，且 \(x\equiv0\)。\(x-z\) 是整数 \(p\) 次幂，故 \(z\) 的符号为零。\(\beta_i/\bar\beta_i\) 在该处的符号为 \(i\) 倍的 \(\zeta_p\) 符号；三组不分歧谱不含权重 1，故 \(\zeta_p\)、\(y\) 的符号也为零。再用 \(y-z\) 为整数 \(p\) 次幂，得 \(1-\zeta_p^j\) 的符号为零。因此 \(\beta_i\) 的符号为 \(c_j/c_i\) 的符号（所有 \(i\ne0\)），而 \(\alpha_{y,i}\) 的符号为 \(c_{i-j}/c_j\) 的符号（\(i\ne j\)）；另一组 \(\alpha_{x,i}\) 的符号为零。式 (1) 消去所有这些加权值。
- **\(I_{x,j}\) 上。** 交换 \(x,y\)，\(\beta_i\) 变为 \(-\beta_{-i}\)。奇数 \(p\) 时符号不受负号影响，回到上一条。

每组的全部非零下标的乘积都是有理 \(p\) 次幂。因此同组缺的对角项由求和为零补出，不需要给非单位的零剩余取对数。令 \(U\) 为全部三组的根式类生成空间，则
\[
 \boxed{\langle\partial U,\ U+C_{\rm ur}\rangle_{\rm Artin}=0.} \tag{2}
\]
由 Galois 协变，第 \(m\) 个根理想坐标与第 \(k\) 个根式坐标只有 \(m+k\equiv1\bmod p-1\) 才可能配对。式 (2) 在这些互补权重上给出维数限制；例如若 \(U_k+C_{{\rm ur},k}=\mathcal R_k\)，则 \((\partial U)_{1-k}\subset pA_{1-k}\)。若该类群分量的指数为 \(p\)，便可在该分量主化。一般不能把 \(A[p]\cap pA\) 设为零，也不能从整个理想上的和为零反推每一素因子分裂。

此法去掉的是上一稿中**整体 Artin 消失**的谱稀疏限制；[侧余因子的联合平移](SECOND_CASE_SIDE_COFACTOR_JOINT_TRANSLATION.md)仍提供这里没有的逐素分裂。对全称排除仍缺一般类群的高阶检测、剩余偶根式及可迭代下降，第一情形也未闭合。

用 \(p=5,7,11,13,17,19,37\) 及各自一颗模 \(p^2\) 为 1 的素数，复算两类支撑各 2,070 个非特殊下标的有限域公式；另核对 80,900 组字符过滤的深度比较。侧支撑的 \(\beta_i\) 核验先保留 \(1-\xi\) 的符号，再用正文由 \(y-z\) 推出的条件将它换成 \(c_j\) 的符号。有限域核验不涉及非单位对角值，也不代替全局互反和 Thaine 定理。

<a id="primitive-weighted-first-root"></a>

## 3. 除去原重数的共同 \(p\) 次幂后怎样取得整数首根

设 \(p\ge11\)，沿用 \(x^p+y^p=z^p,\ p\mid z\)，置 \(h=v_p(z)\)、\(\lambda=1-\zeta_p\)、\(e=p-1\)、\(F=K^+\)。沿中央、\(x\)、\(y\) 三块，依次取整理想 \(I_s\) 的下列幂和匹配标记
\[
\begin{array}{c|c|c}
s&I_s^p&\zeta_p\bmod\mathfrak q_{s,q}\\ \hline
0&(\beta_1)&-x/y\\
x&(y-\zeta_p z)&y/z\\
y&(x-\zeta_p z)&x/z .
\end{array}                                                        \tag{3}
\]
每颗 \(q\mid R_s:=N_{K/\mathbf Q}I_s\) 完全分裂于 \(K\)，在 \(I_s\) 中只出现匹配的一颗 \(\mathfrak q_{s,q}\)。记 \(Q_s=\{q:q\mid R_s\}\)、\(m_{s,q}=v_q(R_s)\)。第二情形的原整数重数界给出
\[
 Q_s\ne\varnothing,\qquad
 \alpha_s=\min_{q\in Q_s}v_p(m_{s,q})\le h-3,\qquad
 D_s=\prod_{q\in Q_s}\mathfrak q_{s,q}^{\,m_{s,q}/p^{\alpha_s}},
 \quad D_s^{\,p^{\alpha_s}}=I_s .                                  \tag{4}
\]
三块分别取自己的最小值。重数界原文采用 \(a^p+b^p+c^p=0\)，在其式 (7) 中代入 \((a,b,c)=(x,y,-z)\) 并选择原根理想 \(J_i\)，侧块按被整除的坐标编号。式 (7) 也排除 \(R_s=1\)。侧块的分子与 \(\alpha_{D,1}\) 相差有理数 \(D-z\)，后者是非零整数 \(p\) 次幂。在 (4) 中先取分子整理想，故无须假设这个有理分母的根理想可以再开 \(p^{\alpha_s}\) 次方。[三块原理想的重数界，§2 式 (7)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md) · [三个原标记与完整 Artin 行，§11.1 式 (24)](SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md)

**归一化正交。** 以 \(\zeta_p\mapsto1\) 识别剩余符号值与 \(\mathbf F_p\)。令 \(f_{s,q}(j)\) 为 \((1-\zeta_p^j)/(1-\zeta_p)\) 在 \(\mathfrak q_{s,q}\) 的符号，\(j\ne0\)，并补 \(f_{s,q}(0)=0\)。它是偶函数，且 \(f_{s,q}(1)=0\)。每一块都有函数恒等式
\[
                  \sum_{q\in Q_s}\frac{m_{s,q}}{p^{\alpha_s}}\,
                         f_{s,q}=0\quad\text{于 }\mathbf F_p .       \tag{5}
\]
因而 \(D_s\) 在全部三个实际根式轨道张成的普通不分歧扩张中的 Artin 元为零。特别地，若某块只有一颗素达到最低重数 \(p\) 赋值，其匹配标记的完整圆分单位行及三个实际根式行都为零。

为证 (5)，对非平凡偶权 \(2\le k\le p-3\) 令 \(\theta_k=e_k[1-\zeta_p]\)，并取代表 \(3\le t\le p-2\) 满足 \(t\equiv1-k\bmod e\)。这里 \(e_k\) 在模 \(p\) 空间是特征幂等元，在 \(\mathbf Z_p\) 格上取 Teichmüller 提升。只须对 \(\theta_k\ne0\) 证明 \(D_s\) 消去它的符号。此时第 1 节的单位指数与反射结论给 \(A_k=0\)、\(M_t[p]=0\)。在惯性格 \(L_t\) 中，深度 \(N\) 的主单位的对数投影属于 \(p^{\lceil(N-t)/e\rceil}L_t\)，因为这个格的首个 \(\lambda\) 赋值为 \(t\)，每乘 \(p\) 赋值增 \(e\)。中央取 \(N=(ph-1)e-1\)，得指数至少 \(ph-2\)。侧块取 \(N=he+1\)，得指数 \(h\)。确实
\[
 \beta_1/x=1+\frac{(x+y)\zeta_p}{x(1-\zeta_p)},\qquad
 \alpha_{D,1}=1+\frac{z(1-\zeta_p)}{D-z};
\]
其余有理因子在 \(t\ne0\) 上投影为零。写 \(b_0=ph-2,\ b_x=b_y=h\)。对 (3) 的主理想用整体互反，在 \(M_t\) 中得到
\[
 p^{\,1+\alpha_s}e_t\operatorname{Art}(D_s)\in p^{b_s}L_t .
\]
由于 \(M_t\) 无 \(p\) 挠且 \(b_s\ge1+\alpha_s\)，可消去左端的 \(p^{1+\alpha_s}\)，得到 \(e_t\operatorname{Art}(D_s)\in p^{b_s-1-\alpha_s}L_t\subset pL_t\)。于是每个阶 \(p\) 的对应圆分单位字符都取零。对 \(\theta_k=0\) 该字符本来就为零。非平凡偶权生成实圆分单位的模 \(p\) 像，平凡权只有有理单位贡献。匹配素又有 \(q\equiv1\bmod p^2\)，故 \(\mu_p\) 的修正符号为零。这就逐 \(j\) 证明了 (5)。[圆分单位与类群的字符，§2 式 (3)–(5)](CIRCULAR_UNIT_BLINDNESS_AND_FACTOR_ORTHOGONALITY.md) · [奇权惯性格、挠群与镜像类群，§§1、4 式 (3)、(9)](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md)

对同一个 \(f=f_{s,q}\)，三个轨道 \((\beta_j,\alpha_{x,j},\alpha_{y,j})\) 的符号行在中央块为 \((f(j-1)-f(j),0,0)\)，在 \(x\) 块为 \((-f(j),0,f(j-1))\)，在 \(y\) 块为 \((-f(j),f(j-1),0)\)。这些等式包含分子有正赋值的匹配列，该列由整轨道乘积是有理 \(p\) 次幂补出。三组都是 \(f\) 的线性函数，故 (5) 给出所述普通 Artin 消失。[含匹配列的证明，§1](SECOND_CASE_PRODUCT_SYMBOL_RECOVERY.md)

**由普通类群消去一个实际范数权。** 置 \(n_j=\beta_j\beta_{-j}\in F\)，\(v_k=e_k[n_1]\)。令 \(V_t=(A/pA)_t\)，\(U_k=e_kU\)。普通类域论给出的 Kummer 配对在 \(V_t\times\mathcal R_k\) 上完美，因其值 \(\mu_p\) 的特征是权一。在 \(V_t\) 中取
\[
               Z_t=\langle e_t[D_0],e_t[D_x],e_t[D_y]\rangle .
\]
由 (5)，\(U_k\subseteq Z_t^\perp\)。因此 \(Z_t=V_t\) 即推出 \(U_k=0\)，特别是 \(v_k=0\)。例如若 \(A_t\) 为阶 \(p^{\alpha_s+1}\) 的循环群，且 \(e_t[I_s]\ne0\) 于 \(A_t\)，则 \(p^{\alpha_s}e_t[D_s]=e_t[I_s]\ne0\) 迫使 \(e_t[D_s]\) 生成该群。于是 \(v_k=0\)。当 \(\alpha_s>0\) 时，\(e_t[I_s]\) 自身在 \(V_t\) 中为零，必须保留 (4) 的完整重数。

只要消去中央 \(v_k\) 时，还可逐标记作更细的普通类检验。对三块全部匹配素的形式系数组成的空间 \(W=\bigoplus_s\mathbf F_p^{Q_s}\)，定义
\[
\begin{aligned}
 C_t(w)&=\sum_{s,q} w_{s,q}\, e_t[\mathfrak q_{s,q}]\in V_t,\\
 b_k(w)&=\sum_{s,q}w_{s,q}[X^k]P_{s,q}(X),\\
 P_{0,q}(X)&=f_{0,q}(X-1)+f_{0,q}(X+1)-2f_{0,q}(X),\\
 P_{s,q}(X)&=-2f_{s,q}(X)\qquad(s=x,y).
\end{aligned}                                                       \tag{6}
\]
各函数按 \(\mathbf F_p\) 上次数小于 \(p\) 的唯一插值多项式取系数。\(P_{s,q}\) 正是 \(n_j\) 的完整符号行。在 \(j\ne0\) 上，\(n_j=\sigma_j n_1\)，故其 \(X^k\) 系数为 \(v_k\) 的符号。因为 \(0<k<p-1\)，只对非零下标作字符投影与上述补零插值给出同一系数。于是对所有 \(w\) 有
\[
                  b_k(w)=\langle C_t(w),v_k\rangle,\qquad
                  Z_t\subseteq C_t(\ker b_k)\subseteq v_k^\perp.    \tag{7}
\]
第一项包含关系使用三条各自满足 (5) 的归一重数向量。若 \(C_t(\ker b_k)=V_t\)，则 \(v_k=0\)。在 \(C_t\) 满射时，\(v_k=0\) 等价于实际标记行的 \(k\) 次系数全零。在 \(C_t\) 未满射时，全零读数将 \(v_k\) 限制到 \((\operatorname{im}C_t)^\perp\)。这些结论只在普通类群上取张成空间，适用于 \(\theta_k=0\) 的互补方向。

**首根。** 令 \(g=(p-1)/2\)，把 \(\mathrm{Gal}(F/\mathbf Q)\) 标为 \(\mathbf F_p^\times/\{\pm1\}\)。取集合 \(S\)，含有全部尚未由上法或其他全局证据消去的可能非平凡偶权 \(k\)。初始可取 \(p\mid\operatorname{num}(B_k)\) 的不规则偶权，由普通不分歧配对及 Herbrand 定理已知 \(v_k\) 只能出现在其中。若
\[
                 \gcd\bigl(g,\{k/2:k\in S\}\bigr)>1                \tag{8}
\]
（\(S=\varnothing\) 时取 \(g\)），则在中央原整数态已有原域首根。事实上 (8) 给出模正负非平凡的 \(r\)，使 \(r^k=1\) 对所有 \(k\in S\) 成立。于是对任意非零 \(j\)，\([n_{rj}/n_j]=\sum_k j^k(r^k-1)v_k=0\) 于 \(K^\times/K^{\times p}\)；平凡权在比值中抵消。因 \([K:F]=2\) 与 \(p\) 互素，范数后用 Bézout 即得 \(n_{rj}/n_j\in F^{\times p}\)。取此根执行规范实后继时，右端理想从 \(J_0\prod_iJ_i\) 变为 \(J_0^2\)，其素理想支撑严格缩小。这是第二情形原整数点的一次严格下降。新态再次开根仍须在它的实际坐标上成立，整数共轭轨道与式 (3)–(6) 只在起点给出。[普通不分歧偶谱，§1](SECOND_CASE_COFACTOR_SPECTRA.md) · [实根构造与支撑严格缩小，§1](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

<a id="even-diagonal-first-root"></a>

## 4. 三条整数边的偶权对角表与非最高权的首根判据

保留 §3 的三块 \(s=0,x,y\)。固定偶权 \(2\le k\le p-3\)，记 \(t=1-k\bmod(p-1)\)。对块 \(s\) 的任一匹配标记或同块若干标记的 \(\mathbf F_p\) 线性组合，记其求值泛函为 \(\psi\)，相同组合的多项式为 \(f\)。定义
\[
 F_k(f)=[X^k]f(X),\qquad T_k(f)=[X^k]f(X-1),\qquad
 \eta_0=e_k[\beta_1]+\theta_k,\quad
 \eta_x=e_k[\alpha_{y,1}],\quad\eta_y=e_k[\alpha_{x,1}].
\]
表中使用标记素处的局部求值，在 \(\theta_k\) 可能于 \(p\) 分歧时也有定义。由于 \(k\) 非平凡，\((1-\zeta^j)/(1-\zeta)\) 的共同分母对 \(X^k\) 的系数没有贡献，故 \(F_k(f)=\psi(\theta_k)\)。对 §3 的三个完整原行取 \(k\) 次系数，即得
\[
 \begin{array}{c|ccc}
    &\psi(\eta_0)&\psi(\eta_x)&\psi(\eta_y)\\ \hline
   0&T_k(f)&0&0\\
   x&0&T_k(f)&0\\
   y&0&0&T_k(f).
 \end{array}                                                        \tag{9}
\]
若某块 \(s\) 有 \(F_k(f)\ne0\)，则 \(\theta_k\ne0\)，本权的全局伪单位空间是 \(\mathbf F_p\theta_k\)。事实上，圆分单位指数结论给 \(A_k=0\)，而全体有限赋值为 \(p\) 倍数的幂类到 \(A_k[p]\) 的核正是该权的单位线。故在此标记求值已能决定每个 \(\eta_j\) 的全局标量。特别对不同块 \(s,j\)，任取其中的组合 \(f_s,f_j\)，必有
\[
                      F_k(f_s)T_k(f_j)=0.                            \tag{10}
\]
这给出跨边的系数排除。例如一条侧边的某个 \(T_m\ne0\)，就迫使全部中央标记的 \(F_m=0\)。也可用 \(\theta_m=0\) 先行排除同一系数。[伪单位的单位核及非零圆分单位的字符结论，§11.1](SECOND_CASE_COPRIME_RESIDUE_DEGREES_AMONG_NONHIGH_LABELS.md)

**普通类群的秩界。** 若 \(k\) 是不规则权，则 \(\theta_k\in\mathcal R_k\)。确实其圆分单位代表在 \(p\) 外给不分歧根式，野处同权局部系数由 \(B_k\bmod p\) 给出，此时是当地 \(p\) 次幂。记 \(b(k)\) 为至少有一个匹配标记满足 \(T_k\ne0\) 的块数。在每个这样的块选择一颗标记，由 (9) 得到非零对角子矩阵，所以对应的 \(b(k)\) 个 \(\eta_s\) 在 \(\mathcal R_k\) 中线性无关。式 (5) 同时消去三族实际类与所有圆分单位，故归一理想给出的 \(Z_t\) 也消去 \(\theta_k\)，进而消去每个 \(\eta_s\)。由普通 Kummer 完美配对可得
\[
               b(k)+\dim_{\mathbf F_p}Z_t
                         \ \le\ \dim_{\mathbf F_p}(A/pA)_t .          \tag{11}
\]
因此左侧超过普通类群秩便直接排除候选整数点。在正则权上，(9)、(10) 仍成立；(11) 需要移入 \(\eta_0\) 的单位本身属于普通不分歧空间。[圆分单位在不规则权的当地开根，第 5 节及式 (16)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

**由非最高系数取得首根。** 若存在中央标记的线性组合 \(f\) 满足
\[
               F_k(f)\ne0,\qquad
        T_k(f)-F_k(f)=\sum_{m>k}\binom mk F_m(f)=0,                  \tag{12}
\]
则 \(e_k[\beta_1]=e_k[\alpha_{x,1}]=e_k[\alpha_{y,1}]=0\)，尤其 \(v_k=0\)。这里及以下 \(m\) 只取偶数，平移展开中的符号均为正。由 (9) 和本权一维性，(12) 先给 \(\eta_0=\theta_k,\ \eta_x=\eta_y=0\)，所述结论随即成立。侧块此权也有 \(F_k=T_k=0\)。实际检验可在全部中央标记的系数向量上判断 \(F_k\) 在 \(\ker(T_k-F_k)\) 的限制是否非零。当 \(\deg f>k\) 时，(12) 仍能消去不是阶梯基主元的权；无需用这些素生成全部普通类群。对破坏某个非平凡标签子群的全部候选权依次应用 (12)、(7) 或已知的消权条件，再由 (8) 得原域首根与一次严格下降。

**用相邻正则权自动消去尾和。** 设 \(k+2\le p-3\) 且 \(k+2\) 正则。若在一个中央组合 \(f\) 中 \(F_k(f)\ne0,\ F_{k+2}(f)=0\)，且其余 \(m>k+2\) 的非零系数至多出现在两个互异次数 \(m_1,m_2\)，则在只有零项或一项时，或在有两项且
\[
                         m_1+m_2\equiv2k+1\bmod p                   \tag{13}
\]
时，(12) 自动成立。如有两项，所需的对应关系也可写作 \(m_1+m_2=2k+1+p\)。可先用 (10) 由两条侧边删去不可能的 \(m\)，再在中央标记空间上选取使其余指定系数消失而 \(F_k\ne0\) 的线性组合。

证明是 \(e_{k+2}[\beta_1]=0\) 由正则性给出，故每个中央组合有 \(\sum_{m>k+2}\binom m{k+2}F_m(f)=0\)。当只有一个候选次数时，此关系已迫使其系数为零。有两个候选次数时，比值
\[
       \frac{\binom{m}{k+2}}{\binom{m}{k}}
              =\frac{(m-k)(m-k-1)}{(k+1)(k+2)}
\]
在反射对 (13) 上取同一非零值；所有次数均小于 \(p\)。除去该因子并用 \(F_{k+2}(f)=0\)，恰得 (12)。相邻权正则只提供一条独立线性方程，应用时仍须核对尾部支撑和 \(F_k\ne0\)。这些推论使用第二情形整数点的三个共轭轨道。
