# 第二情形的对合下降

**判据。** 设素数 \(p\equiv1\pmod4\)。若所有 \(2\le k\le p-3\)、\(k\equiv2\pmod4\) 的伯努利数 \(B_k\) 的分子均不被 \(p\) 整除，则 \(p\) 的费马第二情形成立。这里允许 \(k\equiv0\pmod4\) 的不规则指标，也无需实子域类数条件、深层伯努利整除检验或辅助素数。

设 \(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，\(h=(p-1)/2\)，\(\lambda=1-\zeta_p\)，\(\kappa=\lambda\bar\lambda\)。记 \(\sigma\) 为 \(\operatorname{Gal}(F/\mathbb Q)\) 的唯一对合。取 \(a^2=-1\bmod p\)，则 \(\sigma\) 由 \(\zeta_p\mapsto\zeta_p^a\) 限制到 \(F\) 得到。用 \(i\in(\mathbb Z/p)^\times/\{\pm1\}\) 标记共轭因子对，记 \(\sigma i=ai\)，故 \(\sigma i\ne i\)。

## 1. 用根理想记录右端

取非零分式理想 \(D\) 与非零整理想 \(X\)，均与 \(p\) 互素，取 \(A,B\in D\)，在 \(p\) 处为单位，且 \((A)D^{-1}\)、\((B)D^{-1}\) 互素。状态条件为
\[
(A^p+B^p)=(\kappa)^{mp}D^p X^p,\qquad m\ge2,\qquad
\sigma(A/B)\in\{A/B,B/A\}.
\tag{1}
\]
式 (1) 左边是元素生成的理想。若 \(x^p+y^p=z^p\) 是原始第二情形反例，取 \(D=O_F\)、\(X=(z/p^{v_p(z)})\)、\(A=x,B=y\)、\(m=h v_p(z)\)，即有初始状态。

令 \(t_i=(1-\zeta_p^i)(1-\zeta_p^{-i})=\kappa u_i\)，其中 \(u_i\) 为实单位。定义
\[
q_0=\frac{A+B}{\kappa^{pm-h}},\qquad
\beta_i=\frac{A+\zeta_p^iB}{1-\zeta_p^i},\qquad
n_i=N_{K/F}(\beta_i)=\frac{(A+B)^2}{t_i}-AB.
\]
在 \(\lambda\) 处，\(A+B\) 被 \(\lambda\) 整除，因其为实，赋值至少为 2。因此每个 \(A+\zeta_p^iB\) 的赋值为 1，\(v_\lambda(A+B)=2pm-(p-1)\)。在其他素处局部除以 \(D\) 的生成元，因子两两互素，其赋值均为 \(p\) 的倍数。取共轭因子的范数，得到
\[
(q_0)=DJ_0^p,\qquad (n_i)=D^2J_i^p,\qquad X=J_0\prod_i J_i.
\tag{2}
\]
这里 \(J_0,J_i\) 为两两互素且与 \(p\) 互素的整根理想。具体地，\((\beta_i)(DO_K)^{-1}=I_i^p\)，且 \(J_i=N_{K/F}(I_i)\)，\(J_iO_K=I_i\bar I_i\)。

每个 \(J_i\)（\(i\ne0\)）都非单位理想。否则 \((\beta_i)=(\bar\beta_i)=DO_K\)，从而 \(\beta_i/\bar\beta_i\) 是全局单位，在全部复嵌入下绝对值为 1。Kronecker 定理使其为根单位。由
\[
\beta_i-\bar\beta_i=\frac{(1+\zeta_p^i)(A+B)}{1-\zeta_p^i}
\]
可知该比值模 \(\lambda^{(2m-1)p}\) 为 1。\(K\) 的根单位中只有 1 能达到该精度，故 \(\beta_i=\bar\beta_i\)，与上式及 \(A+B\ne0\) 矛盾。

## 2. 对合配对并下降

令 \(R\subset F^\times/F^{\times p}\) 由理想为 \(p\) 次方且在 \(F_\kappa\) 中可开 \(p\) 次根的类组成，记 \(R^{\sigma=-1}\) 为对合下变号的部分。对任意不同 \(i,j\)，由 (2) 得
\[
(n_i/n_j)=(J_i/J_j)^p,\qquad
n_i-n_j=\kappa^{(2m-1)p}q_0^2\,\frac{u_j-u_i}{u_iu_j}.
\tag{3}
\]
\(u_j-u_i\) 为单位，因为 \(t_j-t_i=(\zeta_p^i-\zeta_p^j)(1-\zeta_p^{-i-j})\) 的两因子在 \(\lambda\) 处赋值均为 1，且在其他素处为单位。故 \(n_i/n_j\equiv1\bmod\lambda^{(2m-1)p}\)，其精度超过 \(2v_\lambda(p)\)。Hensel 引理在 \(K_\lambda\) 中给出 \(p\) 次根，再取二次范数并用 \(p\) 为奇数，将可开根性降回 \(F_\kappa\)。因此 \([n_i/n_j]\in R\)。

取 \(j=\sigma i\)。写 \(s=A/B\)，则
\[
\frac{n_i}{AB}=\frac{s+s^{-1}+2}{t_i}-1 .
\]
由 (1)，分子 \(s+s^{-1}+2\) 固定，故 \(\sigma(n_i/n_j)=n_j/n_i\)，即 \([n_i/n_j]\in R^{\sigma=-1}\)。若该子空间为零，则 \(n_i/n_j=r^p\) 对某个 \(r\in F^\times\) 成立，且 \(\sigma(r)=r^{-1}\)，因为实数中 \(p\) 次根唯一。又由 (2)–(3) 得
\[
(r)=J_i/J_j,\qquad
(r^p-1)=(\kappa)^{(2m-1)p}(J_0^2/J_j)^p.
\]
新状态直接取
\[
A'=r,\quad B'=-1,\quad D'=J_j^{-1},\quad X'=J_0^2,\quad m'=2m-1 .
\]
两相对理想分别为 \(J_i,J_j\)，所以互素，且在 \(p\) 处仍为单位。新坐标比 \(-r\) 在 \(\sigma\) 下取逆。由 (2) 和 \(J_i\ne O_F\)，\(X'\) 的素理想支撑严格小于 \(X\) 的支撑。取支撑最小的状态即得矛盾。

此处 \(X'\) 可以是非主理想。原[实范数下降](SECOND_CASE_NORM_IDEAL_DESCENT.md)要求 \([J_j]=2[J_0]\) 才能给右端选一个 \(p\) 次方元素。式 (1) 保存的是下一次分解所需的赋值，因而任意一对开得出 \(p\) 次根的比值即可下降。

对任意 \(p\ge5\)，若 \(R=0\)，可从状态条件中删去对合要求，在每一步任选 \(i\ne j\)。余下赋值和支撑论证相同。这也给出正则素数的第二情形，因为正则性使整个初等不分歧根式空间为零。

## 3. 所需的类群分量

在 \(K^\times/K^{\times p}\) 中，\(R\) 对应最大初等不分歧 \(p\) 扩张的偶根式空间。范数给出从 \(F^\times/F^{\times p}\) 的注入及偶类的实代表。在 \(p\) 以外，赋值被 \(p\) 整除等价于 Kummer 扩张不分歧。在 \(p\) 处，唯一素理想 \((\lambda)\) 为主，在任一不分歧阿贝尔扩张中分裂。于是局部条件正是可开根。使用 [Gras，定理 2.8 的 Kummer 对偶](https://arxiv.org/pdf/1103.4458#page=10)。

偶根式字符写为 \(\omega^k\)，其中 \(\omega\) 为模 \(p\) 圆分字符。因 \(\omega(a)\) 的阶为 4，\(\sigma=-1\) 恰对应 \(k\equiv2\bmod4\)。Kummer 配对取值于 \(\mu_p\)，故相应类群商字符为 \(\omega^{1-k}\)。Herbrand 定理给出
\[
\big(\mathrm{Cl}(K)/p\mathrm{Cl}(K)\big)_{\omega^{1-k}}\ne0
\quad\Longrightarrow\quad p\mid\operatorname{num}(B_k)
\qquad(2\le k\le p-3).
\]
因此判据中的条件使 \(R^{\sigma=-1}=0\)，第 2 节即排除第二情形。若 \(p\equiv1\bmod4\) 的第二情形失败，则至少存在一个 \(k\equiv2\bmod4\) 的不规则指标。这里只采用 [Herbrand 的类群结果](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)。

也可用辅助素理想检测 \(R^{\sigma=-1}\)。若它们能被强制放入整数起点的支撑、在任何含这些素处的状态中落于 \(J_0\)，且剩余符号在 \(R^{\sigma=-1}\) 上共同单射，则 \(n_i/n_{\sigma i}\) 在这些素处均同余于 1，以上下降原样成立。可沿用[原奇根式分裂及圆分单位检测条件](SECOND_CASE_EVEN_RADICAL_DESCENT.md)，因为其局部论证只用 (1) 的赋值和相对互素性。存在足够小的辅助素数仍需证明。对 \(p\equiv3\bmod4\)，\(\operatorname{Gal}(F/\mathbb Q)\) 的阶为奇数，本对合下降无法直接使用。

## 4. 可复算的指数

在 \(p\le10{,}000\) 内，以截断幂级数 \(T/(\exp T-1)\) 直接计算 \(B_k\bmod p\)，并与已有不规则对证书逐行核对。有 109 个不规则素数通过判据，例如 \(37\) 的唯一不规则指标为 \(32\)，\(929\) 的两项为 \(520,820\)。在有理系数的圆分商环中，程序另用五个指数精确核对了 96 组交换与范数差恒等式。

独立枚举 \(163600009\le p\le163605000\) 的 267 个素数，核对作者归档在两端之间无漏行。第一个不在本次判据或正则素数情形内的是 \(163600181\)，其不规则指标 \(12059742\equiv2\bmod4\)。此前一段的素数均正则，故与[旧连续区间](SECOND_CASE_QUOTIENT_BAND_EXTENSION.md)合并可得两种情形的连续范围 \(p<163600181\)。在这个边界之外，另有 10 个不规则素数由本页判据排除第二情形，包括 \(163602001\) 和有两个不规则指标的 \(163602337\)。第一情形在这些指数仍由[原整数同余筛](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)覆盖。此处较大指数的不规则对来自 [Hart–Harvey–Ong 原始归档](https://arxiv.org/abs/1605.02398)。

    python research/verify_second_case_involution_descent.py

[证书](second_case_involution_descent_checks.json)保存全部归档行、选中的指数、区间边界与源码哈希。程序核对代数恒等式和有限算术输入。一般判据的证明见第 1 至 3 节。
