# 第二情形的实范数与根理想类下降

令 \(p\ge5\)、\(K=\mathbb Q(\zeta_p)\)、\(F=K^+\)、\(\lambda=1-\zeta_p\)、\(\kappa=\lambda\bar\lambda\)、\(h=(p-1)/2\)。本页用实范数重建一条第二情形下降。它不要求全局 \(p\nmid h_F\)，但需要一组支撑上的单位检测，以及具体的根理想类等式。单位检测在整个局部可开根的实单位空间上进行，较[原深单位下降](HISTORICAL_DESCENT_CONDITIONAL.md)所需的空间更大。

## 1. 带公共分母理想的状态

取在 \(p\) 上赋值为零的非零分式理想 \(D\)（在 \(F\) 中），取 \(A,B,\Xi\in D\) 非零，均在 \(p\) 上为单位，且 \((A)D^{-1}\) 与 \((B)D^{-1}\) 互素。状态方程为
\[
A^p+B^p=\eta(\kappa^m\Xi)^p,\qquad m\ge2,\quad\eta\in O_F^\times .
\]
支撑指整除 \((\Xi)D^{-1}\) 的 \(F\) 素理想。整数第二情形反例给 \(D=O_F\) 的起点。旧的因子分解仍可用，因为在每个局部先除以 \(D\) 的一个生成元，因子互素及赋值计算完全相同。令
\[
\beta_j=\frac{A+\zeta_p^j B}{1-\zeta_p^j},\quad
q_0=\frac{A+B}{\kappa^{pm-h}},\quad n_j=N_{K/F}(\beta_j)
\quad(1\le j\le h).
\]
按[原赋值分解](REAL_REFLECTION_PRINCIPALIZATION.md#6-应用于实数形式的第二情形数据)，存在 \(p\) 上互素的整根理想 \(I_j\)（在 \(K\) 中）及 \(J_0\)（在 \(F\) 中），使
\[
(\beta_j)(DO_K)^{-1}=I_j^p,\quad
(q_0)D^{-1}=J_0^p,\quad
(n_j)D^{-2}=J_j^p,\qquad J_j=N_{K/F}(I_j).
\]
同一公式适用于 \(-j\)，其理想为 \(\bar I_j\)。取范数并用 \(J_jO_K=I_j\bar I_j\)，得到
\[
(\Xi)D^{-1}=J_0\prod_{j=1}^h J_j .
\tag{1}
\]
这里的 \(J_0,\ldots,J_h\) 两两互素。每个 \(J_j\)（\(j\ne0\)）均非单位理想。否则 \((\beta_j)=DO_K=(\bar\beta_j)\)，使 \(\beta_j/\bar\beta_j\) 为单位。该比值的各复共轭绝对值为 1，且 \(\beta_j/\bar\beta_j\equiv1\bmod\lambda^p\)，故由根单位判据只能等于 1。但 \(\beta_j-\bar\beta_j=(A+B)(1+\zeta_p^j)/(1-\zeta_p^j)\ne0\)。

## 2. 只用实范数的下降

假设两个不同的下标 \(j,k\in\{1,\ldots,h\}\) 满足
\[
[J_j]=[J_k]=2[J_0]\quad\text{于 }\mathrm{Cl}(F).
\tag{2}
\]
令 \(t_i=(1-\zeta_p^i)(1-\zeta_p^{-i})=\kappa u_i\)，其中 \(u_i\) 为实单位。直接计算有 \(n_i=(A+B)^2/t_i-AB\)，因此
\[
n_j-n_k=\kappa^{(2m-1)p}q_0^2\,\frac{u_k-u_j}{u_ju_k}.
\tag{3}
\]
这里 \(u_k-u_j\) 为单位。确实 \(t_k-t_j=(\zeta_p^j-\zeta_p^k)(1-\zeta_p^{-j-k})\)，两个因子各在 \(\lambda\) 上赋值 1，且没有其他素因子。

由 (2) 取 \(r,w\in F^\times\) 满足 \((r)=J_j/J_k,\ (w)=J_0^2/J_k\)。于是
\[
n_j/n_k=\varepsilon r^p,\qquad q_0^2/n_k=\varepsilon' w^p
\]
其中 \(\varepsilon,\varepsilon'\) 是实单位。各 \(\beta_i\) 都是局部单位，且 \(\beta_j-\beta_k\in\lambda^{(2m-1)p}\)，所以 \(n_j/n_k\) 属于 \(1+\lambda^{(2m-1)p}\) 并在局部为 \(p\) 次方。可用 \(K_\lambda\) 上的 Hensel 条件 \((2m-1)p>2(p-1)\)，再取 \(K_\lambda/F_{\kappa}\) 的范数降到实局部域。故 \(\varepsilon\) 的类属于
\[
W=\ker\big(O_F^\times/O_F^{\times p}\longrightarrow F_{\kappa}^\times/F_{\kappa}^{\times p}\big).
\]
若检测证明 \(\varepsilon=\tau^p\)（\(\tau\in O_F^\times\)），则将 (3) 除以 \(n_k\) 得到下一状态
\[
D'=J_k^{-1},\qquad A'=\tau r,\quad B'=-1,\quad
\Xi'=w,\quad m'=2m-1,\qquad
\eta'=\varepsilon'(u_k-u_j)/(u_ju_k).
\]
新三个相对理想分别为 \(J_j,J_k,J_0^2\)。它们保持互素和 \(p\) 上的单位条件，且由 (1) 严格减小支撑。全程无需给 \(I_j\) 选生成元，也无需主化准备步骤中的实伪单位。

额外有
\[
p[D']=2[D].
\tag{4}
\]
这由 \((n_k)=D^2J_k^p\) 直接得到。故从 \(D=O_F\) 出发，若某一步进入非零 \(p\)-初等幂阶类，后续每一步都使该类的阶再乘 \(p\)。这是对任何成功迭代链的另一项限制。

## 3. 检测条件与最小状态的类障碍

以下给出一种可保持的检测条件。固定一组 \(F\) 素理想 \(\mathcal S\) 及其在 \(K\) 上的选定素理想 \(\mathfrak q\)，要求：

1. 每个 \(\mathfrak q^+\in\mathcal S\) 的类在 \(\mathrm{Cl}(F)/p\mathrm{Cl}(F)\) 中为零；
2. 每个选定的 \(\mathfrak q\) 至少检测一个实圆分单位，即其 \(p\) 次剩余符号非平凡；
3. 全部选定剩余符号在 \(W\) 上共同单射。

考虑支撑包含 \(\mathcal S\) 的状态。对任何 \(i\)，奇伪单位 \(\alpha_i=\beta_i/\bar\beta_i\) 在 \(p\) 之外赋值为 \(p\) 的倍数，并满足 \(\alpha_i\equiv1\bmod\lambda^p\)。因此它的 \(p\) 次根扩张从 \(F\) 的不分歧循环扩张而来。证明沿用[反射的单位判别式和共轭作用](REAL_REFLECTION_PRINCIPALIZATION.md#3-构造反射所需的不分歧扩张)，不使用该文最后以 \(p\nmid h_F\) 消去扩张的步骤。条件 1 使 \(\mathfrak q\) 在每个这样的扩张上分裂。

若选定的 \(\mathfrak q\) 属于非高因子，则对 \(\alpha_i\) 在避开零分子、零分母的下标取符号，得到[支撑递推](SUPPORT_CLASS_INVARIANT.md#1-支撑中的局部引理无需额外范数条件)的同一有限域等式。带 \(D\) 的情形只需先在 \(\mathfrak q\) 上除以它的局部生成元；比值不变。递推使所有实圆分单位的符号平凡，违反条件 2。因此 \(\mathcal S\) 全在 \(J_0\) 中，下降后仍在支撑中。在这些高因子处，各 \(\beta_i\) 除去 \(D\) 的局部生成元后均同余于同一非零元，故 \(n_j/n_k\equiv1\)。而 \(r\) 是这些素处的单位，遂有 \(\varepsilon\) 的符号平凡。条件 3 给 \(\varepsilon=\tau^p\)，完成第 2 节下降。

**最小状态结论。** 若给定一个起点，其支撑含 \(\mathcal S\)，则在支撑包含 \(\mathcal S\)、且包含于起点支撑的全部状态中，取支撑最小者。至多一个 \(j\in\{1,\ldots,h\}\) 可满足 \([J_j]=2[J_0]\)。事实上，若有两个，便可下降。另一方面，每个差 \(c_j=[J_j]-2[J_0]\) 被 \(p\) 杀死，因为 \((q_0)=DJ_0^p,\ (n_j)=D^2J_j^p\)。并且 \(\sum_j c_j=0\)，由 (1) 得该和等于 \(-[D]-p[J_0]=0\)。非零差的个数介于 \(h-1\) 与 \(h\) 之间，不能全等于同一个非零差，否则其和不为零。因此起点支撑中的素理想类所生成的子群必含至少两个不同的非零 \(p\) 阶元。特别是，当这个支撑子群没有 \(p\)-挠时，三条检测条件足以排除这样的起点，无需对整个 \(\mathrm{Cl}(F)\) 作假设。

对整数起点，候选 \(\mathfrak q\) 可先用[两比值种子判据](SECOND_CASE_CUSP_AND_TWO_RATIO_SEEDS.md)的 \(p\nmid e\) 分支强制进入支撑，前提是满足条件 1。理由是重排因子 \(y-\zeta_p^i z,\ x-\zeta_p^i z\) 的理想都是 \(p\) 次幂，且各自与共轭之差在 \(\lambda^p\) 中，因为 \(p\mid z\)。它们的共轭比因此同样给从 \(F\) 来的不分歧扩张。在条件 1 下，所需的共轭符号对称成立。零坐标分支仍用初始 \(\alpha_i\) 的比值 \(\pm\xi^i\) 排除，非零坐标分支仍用两组比值。这个起点论证只用奇根式的分裂，无需反射主化。

## 4. 三条检测条件彼此相容

在不限制素数大小时，三条检测条件可以同时实现，甚至可取有理素数范数。令 \(H_F/F\) 为最大初等阿贝尔不分歧 \(p\) 扩张。\(H_FK/K\) 的根式空间是奇空间，因为复共轭在相对 Galois 群上作用平凡，而在 \(\mu_p\) 上取逆。另一方面，\(W\) 是偶空间。再取实圆分单位 \(v=\zeta_p^{-1/2}(1+\zeta_p)\)，指数按模 \(p\) 解释。其局部展开为 \(2+\lambda^2/4\bmod\lambda^3\)。任一局部单位的 \(p\) 次幂模 \(\lambda^p\) 同余于有理整数的 \(p\) 次幂，故这个二次项证明 \(v\) 不在 \(W\)。实局部域与 \(K_\lambda\) 的次数为 2，取范数保证此处的开根判定相容。

所以 \(W\)、\(v\) 的一维类、\(H_FK/K\) 的根式空间在 \(K^\times/K^{\times p}\) 中直和。Kummer 对偶允许为 \(W\) 的一组对偶基分别指定 Frobenius，并同时要求它在 \(v\) 上非零、在奇根式空间上为零。Chebotarev 给每一指定元正密度的 \(K\) 素理想。剩余次数大于 1 的素理想密度为零，可将其删去。这样得到三条检测条件。它没有给出落在两比值种子范围内的素数，也没有把这些素数放进一个假想反例的实际支撑。

本页还未证明所有假想起点的支撑子群无 \(p\)-挠。与 [Gras 的反射综述](https://numdam.org/articles/10.5802/pmb.a-128/)相同，奇伪单位与实类群配对是经典输入。这里的范数消元和相对理想状态给出另一条条件下降。[复算程序](second_case_norm_ideal_descent_checks.py)核对范数恒等式、类阶转移及相对理想支撑。
