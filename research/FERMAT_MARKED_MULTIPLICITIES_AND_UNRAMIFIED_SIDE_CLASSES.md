# 第二情形的带重数理想分解与两条侧边的不分歧类

把第 4 节的三个二次主因子在艾森斯坦域中拆开，保留模三二次字符，可以得到非零的整行读数。两个非中央方向各有一颗素在第 \(\nu+2v_p(c)+1\) 层未完全分裂。下文 (7) 仍为原圆分域中普通不分歧字符的关系。[二次字符分量的主理想及精确深度](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md#4-第二情形的精确深度和两个非中央方向)

设 \(p\ge7\) 为素数，\(a,b,c\) 是两两互素的非零整数，\(a^p+b^p+c^p=0,\ p\mid c\)。置 \(K=\mathbb Q(\zeta)\)，\(\zeta=\zeta_p\)，\(\lambda=1-\zeta\)。加法记号 \([u]\) 表示 \(K^\times/K^{\times p}\) 中的类。记 \(\mathcal E=\{2,4,\ldots,p-3\}\)，\(J=\{j\in\mathcal E:p\mid\operatorname{num}B_j\}\)，\(\mathcal R=\mathcal E\setminus J\)。本文用两个已证输入。两条侧边的正规化根式在所有有限素处不分歧并在 \(\lambda\) 分裂。三条边的正则偶权依次为 \(U_k/2,0,0\)，其中 \(U_k=e_k[2-\zeta-\zeta^{-1}]\)。[侧边根式的赋值](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#1-整数输入与第一层投影) · [正则单位系数](FERMAT_REGULAR_UNIT_COEFFICIENTS_ON_INTEGER_EDGES.md)

## 1. 每颗有理素的唯一标记

写 \(V=c^{2p}-(ab)^p=b^{2p}-(ca)^p=a^{2p}-(bc)^p\)，定义
\[
 \beta=ab-\zeta c^2,\qquad
 \mathfrak b_r=(\beta,\ b^2-\zeta^r ac)\quad(r\in\mathbb F_p).
\]
则
\[
 (\beta)=\prod_{r\in\mathbb F_p}\mathfrak b_r,\qquad
 \prod_r N\mathfrak b_r=\frac{V}{c^2-ab}.                                      \tag{1}
\]
各 \(\mathfrak b_r\) 两两互素，其绝对范数也两两互素。每个整除右侧的有理素 \(\ell\) 在乘积中出现于唯一的 \(\mathfrak q\) 和唯一的 \(r\)，且 \(v_{\mathfrak q}(\mathfrak b_r)=v_\ell(V)\)。

事实上 \(V\) 与 \(pabc\) 互素。若 \(\ell\mid c^2-ab\)，则 \(\Phi_p(c^2,ab)\equiv p(ab)^{p-1}\ne0\bmod\ell\)。对 \(\Phi_p(c^2,ab)\) 的素因子，\(ab/c^2\bmod\ell\) 的阶恰为 \(p\)，故 \(\ell\equiv1\bmod p\)，唯一一颗 \(K\) 上素满足 \(\zeta\equiv ab/c^2\)。在该处，\(V\) 的第一种差幂分解中只有这个因子有正赋值。第二种分解 \(V=\prod_s(b^2-\zeta^s ac)\) 同样只有一项有正赋值，故取两理想之和正好保留全部重数。特别地，此处 \(\ell\ne2,3\)。从 \(2V=a^{2p}+b^{2p}+c^{2p}\) 和 \(c^2-ab\le2H^2\)，\(H=\max(|a|,|b|,|c|)\)，得
\[
                     N(\beta)\ge H^{2p-2}/4>1 .
\]
这里不需要假定每个方向都有素。

式 (1) 的有理素分配也可从既有的射影方向 \(V_L\) 读出。这里将每个方向写成同一圆分域中的两生成元理想，供下文逐方向求 Artin 符号。[已有的三个余理想和有理方向分解](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md#1-余理想的共同有理支撑)

在这样标记的 \(\mathfrak q\) 处取 \(\xi=\bar\zeta\)，令 \(\xi^{\psi(u)}=u^{(\ell-1)/p}\)。两中心定理给 \(\psi(\xi)=0\)。取 \(\rho^p=(a/b)^p\bmod\ell\)，其中 \(\rho\) 为三次根。依次写
\[
 a/b=\rho\xi^{-z},\qquad b/c=\rho\xi^{-x},\qquad c/a=\rho\xi^{-y}.
\]
相除给 \(\xi^{y-x}=ab/c^2=\xi\)，\(\xi^{z-x}=b^2/(ac)=\xi^r\)。故同一方向的所有素都给出相同的标准化中心 \(0,1,r\)。两个侧中心相合的素恰好由 \(c^2-ab\) 分出。[两中心定理及三边一次系数](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md#2-对称整数的每一颗素因子)

## 2. 在一个方向上同时求出全部正则符号

置 \(L_j=e_j[b+\zeta c]\)，\(R_j=e_j[c+\zeta a]\)，\(j\in J\)，并记它们张成的空间为 \(W\)。各类都在 \(\lambda\) 为局部 \(p\) 次幂，开根扩张在全域不分歧。对于第二条边可用 \(c+\zeta a=\zeta(a+\zeta^{-1}c)\) 及 \(j\) 为偶数，归回 \(a\) 那条正规化侧边。有理常数的非零权投影为零。构造 \(W[T]\) 中的多项式（即系数属于向量空间 \(W\)）
\[
 \mathscr H(T)=\sum_{j\in J}\frac{2^{j+1}}{j+1}
  \left\{ B_{j+1}\!\left(\frac{T+1}{2}\right)R_j
                  -B_{j+1}\!\left(\frac T2\right)L_j\right\}.                    \tag{2}
\]
**定理。** 每个 \(\mathfrak q\mid\mathfrak b_r\) 都在下列各类的共同开根域完全分裂
\[
 [\zeta],\qquad [p]+\mathscr H(r),\qquad
 U_k-2[T^k]\mathscr H(r+T)\quad(k\in\mathcal R).                                 \tag{3}
\]
对给定 \(r\)，此域在 \(K\) 上的次数恰为 \(p^{2+|\mathcal R|}\)，在 \(\lambda\) 完全分歧。特别地，加入任何处处不分歧扩张后，该相对次数不减。允许 \(r=0,1\) 或 \(J\) 为空。

**证明。** 令 \(P(i)=\psi(\rho+\xi^i)\)，按 \(i\in\mathbb F_p\) 插值得 \(\deg P\le p-2\)。三条边模 \(\mathfrak q\) 的符号行是 \(P\) 的平移加常数。两个侧边和都是整数 \(p\) 次幂，且 \(\psi(\rho)=\psi(\xi)=0\)，故 \(P(y)=P(x)\)。中央边由 \(p(a+b)\) 为整数 \(p\) 次幂给 \(P(z)-P(x)=-\psi(p)\)。取 \(Q(T)=P(x+T)-P(x)\)，就有 \(Q(0)=Q(1)=0\)。在中心 \(0,1\)，其各正则偶项皆零，其不规则偶项分别为 \(\psi(L_j),\psi(R_j)\)。两个中心的偶部与函数值唯一确定次数至多 \(p-2\) 的多项式，由步长二的伯努利原函数得到
\[
              Q(T)=\psi(\mathscr H(T)).
\]
亦可直接比较两边在 \(0,1\) 的正偶次系数与函数值。右端是逐系数取符号。在 \(r\) 比较函数值和正则偶项，用中央边的系数 \(\psi(U_k)/2\) 即得 (3)。[伯努利重构及零、一步长处的取值](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md#1-两个中心的导数差)

在 \(K_\lambda^\times/K_\lambda^{\times p}\)，(3) 化为 \([\zeta],[p],U_k\)。其中 \(v_\lambda(p)=p-1\)，\([\zeta]\) 的首个单位层为 1，各 \(U_k\) 的首个单位层是不同的 \(k\)（首项为非零常数乘 \(B_k/k\)）。故它们线性无关。非零赋值类可开出完全分歧的 \(p\) 次扩张。对单位类，唯一不分歧的 Kummer 直线位于 \(1+\lambda^{p}O_{K_\lambda}\) 的像，故也不在该张成空间。可直接取 \(1+d\lambda^p\)，选适当单位 \(d\)，令根为 \(1+\lambda Y\)，约化得到不可约 Artin–Schreier 方程，给出该唯一直线。于是共同开根域在 \(\lambda\) 的分解群和惯性群都是全群。若与不分歧域的交非平凡，交域的任一 \(p\) 次子域在该处须同时分歧和不分歧，矛盾。

还有一个只含已知圆分数的结论。将 (3) 的后 \(1+|\mathcal R|\) 行的校正项按形式基 \(L_j,R_j\) 展开，取其系数矩阵的左核，核内每个关系给出 \([p],U_k\) 的纯圆分组合。连同 \([\zeta]\)，得到一个**仅依赖 \(p,r\)** 的分裂子域，其次数至少是
\[
                       p^{\,\max(1,\,2+|\mathcal R|-2|J|)}.                       \tag{4}
\]
核的求取不需要知道侧边类间的真实关系。尤当 \(k>\max J+1\) 时，式 (2) 在该次的系数已经为零，故 \(U_k\) 本身在整个 \((\beta)\) 的支撑上分裂。\(J=\varnothing\) 时 \(Q=0\)。

还能加进一个独立的、只依赖 \(p\) 的分裂条件。令 \(E=K(\sqrt{-3})\)，\(s^2-s+1=0\)。每颗 \(\mathfrak q\mid(\beta)\) 的剩余域含本原三次根，故在 \(E/K\) 分裂。其所有 \(E\) 上素在 \(C_p=\prod_{i=1}^{p-1}(1-s\zeta^i)^i\) 的开根域分裂。此类全局非零，且在 \(\operatorname{Gal}(E/K)\) 取负号。(3) 中来自 \(K\) 的类在该群下全固定。二次基变换也保留 (3) 的秩。因此在 \(E\) 上，每个方向的这些实际素同时在次数恰为 \(p^{3+|\mathcal R|}\) 的合成域中完全分裂。[循环单位的非零性与对两种情形的逐素证明](FERMAT_EISENSTEIN_CLASS_GROUP_AND_CYCLIC_UNIT.md#4-对称整数的全部真实素)

## 3. 回到有重数的全局互反

写 \(\mathscr H(T)=\sum_i H_i T^i\)。对于在所讨论理想支撑上不分歧的根式类 \(A\)，以 \(\chi_A(I)\in\mathbb F_p\) 表示乘法 Artin 符号取 \(\zeta\) 离散对数后的值，故每个局部值乘以其理想重数。取
\[
 \mathfrak M_m=\prod_{r\in\mathbb F_p}\mathfrak b_r^{\,\langle r^m\rangle},
 \qquad 0^0=1,
\]
其中 \(\langle\cdot\rangle\) 取 \(0,\ldots,p-1\) 的代表。则实际方向理想满足
\[
 \sum_i\chi_{H_i}(\mathfrak M_i)=0,\qquad
 \sum_{i\ge k}\binom ik\chi_{H_i}(\mathfrak M_{i-k})=0
                  \quad(k\in\mathcal R).                                        \tag{5}
\]
更精确地，\(-\chi_{[p]}(\mathfrak b_r)=\chi_{\mathscr H(r)}(\mathfrak b_r)\)，\(\chi_{U_k}(\mathfrak b_r)=2\chi_{[T^k]\mathscr H(r+T)}(\mathfrak b_r)\)。右边均只依赖 \(\mathfrak b_r\) 的普通理想类模 \(p\)。

为证 (5)，\(a,b\) 在 \(\mathbb Q_p\) 都是 \(p\) 次幂，\(p^3\mid c\)。于是 \(\beta=ab(1-\zeta c^2/(ab))\) 在 \(K_\lambda\) 可开 \(p\) 次根。类 \([p],U_k\) 都有 \(\lambda\) 外的单位代表，故与 \(\beta\) 的全局 Hilbert 乘积在 \(\lambda\) 为一，在 \((\beta)\) 支撑外也为一。其余项正给 \(\chi_{[p]}((\beta))=\chi_{U_k}((\beta))=0\)，符号正反约定不影响零值。将逐方向公式求和展开就得 (5)。所有 \(H_i\) 均给普通不分歧字符，故这些等式只涉及真实理想 \(\mathfrak M_m\) 的普通类。[整数 \(a,b\) 在 \(p\) 处开根](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#1-整数输入与第一层投影)

因而若某方向的 \(p\) 或正则单位在整个 \(\mathfrak b_r\) 上的 Artin 值非零，便证明了该方向理想在普通类群模 \(p\) 中非零。要以此完成下降，仍须从原方程推出这些方向理想或它们的类与 (3)、(5) 不相容。单位理想的方向在各式中自动贡献零。

**复算。** 在五个素指数上，对每个 \(r\) 构造有 \(v_\ell(V)=1,2,3\) 的局部费马点，分别在 \(\ell\equiv1\bmod6p\) 与 \(\ell\equiv1\bmod6p^2\) 的标记上核对 (1)，共 762 组。另以两中心的偶次系数逐次反解普通系数，与 (2) 的伯努利展开在六个素域的全部 322 个基向量上比较。局部点只用于检验重数与标记。[整数复算](verify_marked_reciprocity_and_eisenstein_class.py)

## 4. 改用另外五个主理想，消去无穷方向

写 \(X=ab/c^2,\ Y=b^2/(ac)\)。在原来 \(X=1,\ Y\ne1\) 的方向，以 \(Y\) 标记 \(\zeta\)，置 \(\mathfrak b_\infty=(ab-c^2,\,b^2-\zeta ac)\)。射影方向用 \((u,v)=(1,r)\) 或 \((0,1)\) 表示，故在该处 \(X=\xi^u,\ Y=\xi^v\)。考虑如下六个代数整数。表的第二列给出其零因子所要求的 \(\zeta\) 剩余 \(\xi^{l(u,v)}\)，第三列是在 \(\lambda\) 处除去后即可开 \(p\) 次根的全局单位。

| 代数整数 | \(l(u,v)\) | 单位 |
| --- | --- | --- |
| \(ab-\zeta c^2\) | \(u\) | \(1\) |
| \(b^2-\zeta ac\) | \(v\) | \(1\) |
| \(bc-\zeta a^2\) | \(v-u\) | \(\zeta\) |
| \(b^2+bc\zeta+c^2\zeta^2\) | \((u+v)/3\) | \(1\) |
| \(c^2+ca\zeta+a^2\zeta^2\) | \((v-2u)/3\) | \(\zeta^2\) |
| \(a^2+ab\zeta+b^2\zeta^2\) | \((u-2v)/3\) | \(1-\zeta+\zeta^2\) |

前三行来自 \(X,Y,Y/X\)。后三行来自三边的二次式，若 \(A/B=\rho\xi^{-t}\)，则 \(A^2+AB\zeta+B^2\zeta^2\) 消失的唯一标记是 \(\zeta=\xi^{-t}\)，当 \(t=0\) 时该方向不出现。事实上 \(y-x=u,\ z-x=v,\ x+y+z=0\)，所以 \(-x,-y,-z\) 正是表后三项。若 \(\ell\ne3\)，\(\mu_3\cap\mu_p=1\) 给唯一性。三上方的二次式若消失，就会使 \(\zeta\) 约化成 \(\mathbb F_3\) 中的元素，故不发生。每个出现的方向保留 \(v_\ell(V)\) 的完整重数，因
\[
    \prod_{i=0}^{p-1}(A^2+AB\zeta^i+B^2\zeta^{2i})=V
\]
且至多一个因子在所考察的素处消失。零向量不进入六个主理想的任一个。表中第三列的断言使用 \(p^3\mid c,\ a,b\in\mathbb Q_p^{\times p}\)，以及 \(a+b\equiv0\bmod p^{p v_p(c)-1}\)。末行的单位是 \((1+\zeta^3)/(1+\zeta)\)，故在全域确为单位。这样六个主理想均有在 \(\lambda\) 可开根的生成元。[较早的三个余理想读值](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md#3-两种情形下的整行互反) · [三条轴的有理素幂分配](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md#5-三条特殊方向给出可直接计算的整数和小重数素)

设 \(A\) 是在 \(\lambda\) 外不分歧的纯权 \(j\) 的 Kummer 类（包括普通不分歧的 \(L_j,R_j\)）。仅取 \(j\) 偶，定义 \(e\in\{1,\ldots,p-2\}\) 满足 \(e\equiv j-1\bmod p-1\)。写 \(y_r(A)=\chi_A(\mathfrak b_r)\)，包含 \(r=\infty\)。则
\[
             \sum_{(u,v)}l(u,v)^e y_{(u,v)}(A)=0                               \tag{6}
\]
对表中全部六行同时成立。证明只需六个主理想的 Artin 值为零，这是因为已找到了局部 \(p\) 次幂生成元，且根式在别处分歧的支撑为空。在 \(l(u,v)\ne0\) 的方向，改用 \(\zeta\equiv\xi^{l}\) 相当于将原理想取 \(\sigma_{l^{-1}}\) 共轭。根式权为 \(j\)，值域 \(\mu_p\) 权为一，故共轭理想的符号为 \(l^{j-1}y_{(u,v)}(A)\)。在 \(l=0\) 的方向没有因子，和式中也因 \(e>0\) 自动取零。

消去 \(y_\infty\) 后，令
\[
 \mathcal P_e=\left\langle 1,\ (T-h)^e-T^e:
                          h\in\{1,-1,2,1/2\}\right\rangle_{\mathbb F_p}.
\]
则 \(\sum_r g(r)y_r(A)=0\) 对每个 \(g\in\mathcal P_e\) 成立，此处只和遍有限方向。确实，除 \(u\) 外的五行按 \(v\) 系数归一后在无穷方向均为一，有限方向上则是 \(T-h\)，另含 \(h=0\) 的基准行。且 \(\dim\mathcal P_e=\min(5,e)\)。当 \(e\ge5\)，比较 \(T^{e-1},\ldots,T^{e-4}\) 的系数，其行列式相差非零标量等于四个互异非零 \(h\) 的 Vandermonde 行列式，常数行另独立。\(e=3\) 取其前两次非恒系数同理，\(e=1\) 全为常数。

将第 2 节的逐方向公式代入，便得到比单一主理想 (5) 更完整的普通类群关系
\[
 \begin{aligned}
 &\sum_{r\in\mathbb F_p}\chi_{\,g(r)\mathscr H(r)}(\mathfrak b_r)=0
                           &&(g\in\mathcal P_{p-2}),\\
 &\sum_{r\in\mathbb F_p}\chi_{\,g(r)[T^k]\mathscr H(r+T)}(\mathfrak b_r)=0
                           &&(k\in\mathcal R,\ g\in\mathcal P_{k-1}).            \tag{7}
 \end{aligned}
\]
在 \(g=1\) 时即为 (5)。按上表逐项复算了 4752 个标记及其完整重数，其中包含无穷方向。五维结论给出换标系数多项式的秩。代入真实普通理想类后，尚不能断定每行都给独立约束，或其中某个值必非零。
