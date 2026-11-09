# 第一情形的显式二阶圆分 Artin 公式

令 \(p\ge5\)，\(K=\mathbb Q(\zeta_p)\)，\(L=\mathbb Q(\xi)\)，\(\xi=\zeta_{p^2}\)、\(\xi^p=\zeta_p\)。记 \(\tau(\xi)=\xi^{1+p}\)，\(\Delta\subset\operatorname{Gal}(L/\mathbb Q)\) 为阶 \(p-1\) 的子群。以下假设 (P+)，即 \(p\nmid h(K^+)\)。用[唯一分歧素的类数传播](ONE_PRIME_CLASS_PROPAGATION.md)得到 \(p\nmid h(L^+)\)。这个传播也是经典 Iwasawa 引理的情形。[Greenberg 讲义](https://sites.math.washington.edu/~greenber/iwasawabook1.pdf)

## 1. 一个显式的修正因子

取非平凡偶字符 \(k\)，\(2\le k\le p-3\)，并假定 \(B_k\) 不规则。令 \(g\) 为模 \(p\) 的原根，\(\eta_g(Z)=Z^{(1-g)/2}(1-Z^g)/(1-Z)\)，相位指数按对应的奇数导体取整数代表。取
\[
 U=\prod_{\delta\in\Delta}\delta(\eta_g(\xi))^{r_\delta},
 \qquad r_\delta\equiv \frac{\omega(\delta)^{-k}}{p-1}\pmod{p^2},
 \qquad \varepsilon=N_{L/K}U.
\]
因此 \(U,\varepsilon\) 的模 \(p^2\) 单位类均在 \(\omega^k\) 下。圆分单位的范数恒等式 \(N_{L/K}\eta_g(\xi)=\eta_g(\zeta_p)\) 给出底域的 \(\varepsilon\)。其模 \(p\) 类在底域圆分单位的第 \(k\) 字符上非零：\(\eta_g(\zeta_p)\) 的共轭生成圆分单位模 \(p\)，因为 \(\sigma_a\eta_g=\eta_{ag}/\eta_a\) 且 \(g\) 生成模 \(p\) 乘法群。由 (P+) 和底层圆分单位指数，该类在全局单位模 \(p\) 中非零。由[底层对数公式](AUXILIARY_CHARACTER_COVERAGE.md)，不规则性使 \(\varepsilon\) 在 \(p\) 上局部为 \(p\) 次幂，故 \(E_1=K(\sqrt[p]{\varepsilon})/K\) 非平凡且不分歧。

用乘法群环记号定义
\[
 N=\sum_{j=0}^{p-1}\tau^j,\qquad
 D=\sum_{j=0}^{p-1}j\tau^j,\qquad
 \beta_0=U^{-D},\qquad
 \alpha_0=U^{N-pD}=\varepsilon\beta_0^p. \tag{1}
\]
由于 \((\tau-1)D=p-N\)，有精确恒等式
\[
 \tau(\beta_0)/\beta_0=\varepsilon/U^p.
\]
因此 \(\beta_0\) 自动满足[二阶提升定理](FIRST_CASE_HIGHER_ARTIN_CORRECTION.md)的赋值和扭曲条件。

**定理。** 在 (P+) 下，\(E_1\) 有不分歧循环 \(p^2\) 次提升，当且仅当 \(\alpha_0\) 在 \(L_\Lambda\) 中为 \(p^2\) 次幂。提升存在时，其对应的二阶根式在 \(L\) 上可取 \(\alpha_0\)。

**证明。** 充分性直接用二阶提升定理。必要性可把所取提升限制在 \(m=1-k\bmod p-1\) 类群分量上：任一提升特征在该分量上模 \(p\) 非零，因此其限制仍满到 \(\mathbb Z/p^2\)。Kummer 对偶经 \(\mu_{p^2}\) 扭曲，故相应的二阶根式 \(\alpha\) 在 \(\Delta\) 上属于第 \(k\) 字符。将生成元归一化，使 \(\alpha=\varepsilon\beta^p\)。因为 \(\alpha,\varepsilon\) 的模 \(p^2\) 类具有同一字符，而 \(\mu_p\subset L^{\times p}\)，\([\beta]\) 在模 \(p\) 商也具有该字符。

由提升定理，\(\beta\) 的所有有限赋值均被 \(p\) 整除。其根理想类在 \(\mathrm{Cl}(L)[p]^+\) 中，而 \(p\nmid h(L^+)\)，故该类为零。因此 \([\beta]\) 可由全局单位代表。因为它在复共轭下不变，也可由实单位代表：若 \(e\) 是单位代表，取 \((e\overline e)^{(p+1)/2}\)。实单位模 \(p\) 嵌入 \(L^\times/L^{\times p}\)，由次数 2 的范数或单位开根直接可见。

令 \(M_k=(\mathcal O_{L^+}^{\times}/(\mathcal O_{L^+}^{\times})^p)_k\)。Dirichlet 对数嵌入给出实单位在有理表示上是实 Galois 群的正则表示去掉平凡字符；所以其第 \(k\) 个 \(\Delta\) 字符的秩是 \(p\)。\(\Delta\) 阶与 \(p\) 互素，\(\mathbb Z_p\) 上的特征幂等元可约化，故 \(\dim_{\mathbb F_p}M_k=p\)。在 \(M_k\) 上 \(N=(\tau-1)^{p-1}\)，且 \(N[U]=[\varepsilon]\ne0\)，因为 \(E_1/K\) 不分歧，不能等于完全分歧的 \(L/K\)。于是 \([U],(\tau-1)[U],\ldots,(\tau-1)^{p-1}[U]\) 构成一条长度 \(p\) 的基，核 \(\ker(\tau-1)\) 恰为 \(\mathbb F_p[\varepsilon]\)。

\(\beta,\beta_0\) 的模 \(p\) 类都在 \(M_k\)，且在 \(\tau-1\) 下同像。因此 \([\beta/\beta_0]\) 是 \([\varepsilon]\) 的倍数。由于 \(\varepsilon\) 在 \(p\) 上局部为 \(p\) 次幂，\(\alpha\) 与 \(\alpha_0\) 在 \(L_\Lambda^\times/L_\Lambda^{\times p^2}\) 中同类。前者在该局部商为零，得必要性。整个证明只需要高层实类群消失，无需用高层实圆分单位指数重建全部单位。证毕。

结合反射，在 (P+) 下相应的非零 \(A_m\) 是循环群。因此这个局部判据也等价于 \(p^2\mid |A_m|\)。\(\alpha_0\) 的构造可独立执行，式 (1) 在没有 (P+) 时仍给充分条件；必要性证明用到了 (P+)。

## 2. 实际支撑上的加权和

当提升存在时，取实际费马支撑素理想 \(\mathfrak q\)，\(\ell=N\mathfrak q\equiv1\bmod p^2\)。取 \(\mathfrak Q\mid\mathfrak q\) 在 \(L\) 上，并把 \(\xi\bmod\mathfrak Q\) 记为 \(\theta\)。对有向因子 \(x+\zeta_p y\)，有 \(\theta^p=-x/y\bmod\ell\)。各项 \(\tau^j U\bmod\mathfrak Q\) 因而是显式有限域单位，可用 \(\eta_g\) 和 \(\theta^{1+pj}\) 计算。若第一级符号为零，则
\[
 \frac{\operatorname{ind}_{p^2,\mathfrak Q}(\alpha_0)}p
 =\frac{\operatorname{ind}_{p^2,\mathfrak Q}(\varepsilon)}p
 -\sum_{j=0}^{p-1} j\,\operatorname{ind}_{p,\mathfrak Q}(\tau^j U)
 \quad\text{于 }\mathbb F_p. \tag{2}
\]
该等式读出 \(\mathfrak q\) 在二阶类域中的第二位。取次数至多 \(p-1\) 的插值多项式 \(R(J)\)，使 \(R(j)=\operatorname{ind}_{p,\mathfrak Q}(\tau^j U)\)。底层符号是 \(\sum_jR(j)=-[J^{p-1}]R\)。所以它消失时，修正项恰是 \([J^{p-2}]R\)。更换提升素理想只会平移 \(j\)；在最高次项消失后，这个次高系数保持不变。

式 (2) 将此前存在性的修正因子换成一组可直接计算的圆分单位符号。要将 \(pA_m\) 再推入 \(p^2 A_m\)，仍需证明实际支撑上式 (2) 的加权和为零。

## 3. 局部 \(p^2\) 次幂的精确有限判据

设 \(\Pi=\xi-1\)、\(e=p(p-1)\)，以 \(U_d=1+\Pi^d\mathcal O_{L_\Lambda}\) 表示局部单位过滤。先把待测单位取 \(p-1\) 次幂，使其进入 \(U_1\)，不改变模 \(p^2\) 次幂类是否为零。设 \(b_d=1+\Pi^d\)。因为 \(\xi,\zeta_p\) 分别生成 \(U_1/U_2\)、\(U_p/U_{p+1}\) 且被 \(p^2\) 次幂消去，其余各层可逐层用 \(b_d\) 消去。对 \(2\le d\le p-1\)，二项式公式给
\[
 v_\Pi(b_d^p-1)=pd,\qquad v_\Pi(b_d^{p^2}-1)=e+pd.
\]
第一次的最小项来自末项，因为 \(d<p\)。第二次在深度 \(pd>p\)，最小项来自线性项。另一方面，局部对数在 \(U_{p+1}\) 上同构到 \(\Pi^{p+1}\mathcal O_{L_\Lambda}\)，故 \(U_{p+1}^{p^2}=U_{2e+p+1}\)。

因此在模 \(U_{2e+p+1}\) 的有限商中，\(p^2\) 次幂子群由 \(b_d^{p^2}\)（\(2\le d\le p-1\)）生成。它们有互异的首深度 \(e+pd\)，依次消去这些深度即可判定。因最浅的二次乘积深度为 \(2(e+2p)>2e+p+1\)，消元可直接用加法减去相应的 \(b_d^{p^2}-1\)。

**对 \(\alpha_0\)，消元后的首个非零深度只能是 \(2e+k\)。** 先在局部写 \(\alpha_0=(u\beta_0)^p\)，其中 \(u^p=\varepsilon\)。若扩张 \(T=L_\Lambda(\sqrt[p^2]{\alpha_0})\) 非平凡，则 \(T/L_\Lambda\) 的次数为 \(p\)，而式 (1) 的扭曲关系使 \(T/K_\lambda\) 交换。因 \(\alpha_0\) 在 \(\Delta\) 上属于第 \(k\) 字符，\(\operatorname{Gal}(T/L_\Lambda)\) 属于 \(m=1-k\ne0\)，而 \(\operatorname{Gal}(L_\Lambda/K_\lambda)\) 的 \(\Delta\) 作用平凡。按 \(\Delta\) 的幂等元分解这个交换扩张群，两部分各为 \(p\) 阶。故 \(T\) 是 \(L_\Lambda\) 与 \(K_\lambda\) 的一个循环 \(p\) 次扩张的合成，后者的根式属于第 \(k\) 字符。

底域局部模 \(p\) 单位的第 \(k\) 字符恰为一维。局部对数给单位无扭部分的有理表示为 \(K_\lambda\) 的加法表示，即 \(\Delta\) 的正则表示；单位根的 \(p\) 部分只有字符 1，赋值商只有字符 0。其第 \(k\) 个生成元可取 \(v_0=1+\lambda_0^k\) 的投影，\(\lambda_0=\zeta_p-1\)。投影保持深度 \(k\) 的首项，而底域主单位的 \(p\) 次幂深度至少为 \(p\)，故该投影非零。

将 \(v_0\) 送入 \(L_\Lambda\)，令 \(y=1+\Pi^k\)。由 \(\lambda_0=(1+\Pi)^p-1=\Pi^p+p\Pi+\cdots\)，有
\[
 v_0\equiv1+\Pi^{pk}\pmod{\Pi^{e+k+1}},\qquad
 y^p\equiv1+\Pi^{pk}+p\Pi^k\pmod{\Pi^{e+k+1}}.
\]
第一式的误差深度至少 \(e+1+p(k-1)>e+k\)。因此 \(v_0/y^p\) 的首深度是 \(e+k\)，投影到第 \(k\) 字符保持首项，因为 \(e\equiv0\bmod p-1\)。取该投影的 \(p\) 次幂，首深度恰为 \(2e+k\)。上段的下降说明，若 \(T\) 非平凡，则 \(u\beta_0\) 的模 \(p\) 类由这个底域字符的某个非零倍数给出。因此 \(\alpha_0\) 的模 \(p^2\) 类有一个首深度为 \(2e+k\) 的代表。若 \(T\) 平凡，则该类为零。由于消元可用的最大首深度是 \(2e\)，而 \(2e+k<2e+p+1\)，有限算法在非平凡时必恰好留下 \(2e+k\) 的首项。这样，消元后只需检查这个指定深度的一个余数。

[复算程序](first_case_explicit_artin_lift_checks.py) 在 \((\mathbb Z/p^3)[X]/(\Phi_{p^2}(X))\) 计算式 (1)，再用 \(X=1+\Pi\) 转到 Eisenstein 基。因 \(3e\ge2e+p+1\)，这个精度足以执行完整判据。对 \(p=3,5,7,11\) 用每个真实 \(b_d^{p^2}\) 检查消元，并用深度 1 的单位作反向检查。对 \((p,k)=(37,32),(59,44),(67,58)\)，显式单位均未通过局部 \(p^2\) 次幂判据。各首个障碍深度及输入哈希见[证书](first_case_explicit_artin_lift_checks.json)。三例已经在既有指数覆盖内。计算不采用类群阶数作为输入；将其解释为不分歧提升不存在，使用本页的 (P+) 定理。
