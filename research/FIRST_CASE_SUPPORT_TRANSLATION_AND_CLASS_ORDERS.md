# 第一情形的支撑平移与类群分量的二次整除

令 \(K=\mathbb Q(\zeta_p)\)，\(A=\mathrm{Cl}(K)\{p\}\)，\(A_i\) 为 Teichmüller 字符 \(\omega^i\) 的分量，\(r_i=\dim_{\mathbb F_p}A_i/pA_i\)。记 \(\chi_i\) 为 \(\omega^i\) 的模 \(p\) 字符。假设 \(p\ge7\) 且存在本原第一情形解 \(x^p+y^p=z^p\)。下文允许对带符号的三元组 \((x,y,-z)\) 重排。

**结论。** 取奇数 \(3\le m\le p-4\)，令 \(k=p-m\)。假设 \(B_4,B_6,\ldots,B_{m+1}\) 的分子均与 \(p\) 互素，并且在某个重排的参数 \(t=y/(x+y)\bmod p\) 上，截断对数系数 \(\kappa_m(t)\ne0\)。则

\[
 p^2\mid |A_m|. \tag{1}
\]

若 \(A_k=0\)，还能断言 \(A_m\) 为循环群且有阶 \(p^2\) 的元素。若 \(A_k\ne0\)，则 \(r_m\ge2\)。结论 (1) 因此无需假设整个实子域类数与 \(p\) 互素。以下用圆分域、类域论、反射差、Herbrand–Ribet 及 Mazur–Wiles 的分量公式。

## 1. 每个圆分因子支撑上的平移恒等式

写 \(s=x+y\)、\(\alpha_j=x+\zeta_p^j y\)、\(w_j=\alpha_j/s\)。因 \(p\nmid xyz\)，因子理想两两互素，\((\alpha_j)=\mathfrak a_j^p\)，且 \(s\) 是带符号的整数 \(p\) 次方。所有 \(w_j\) 都是伪单位，且 \(\prod_{j=0}^{p-1}w_j=(z/s)^p\)。本节与截断对数中带 \(\zeta_p\) 相位的归一化不同，省去的相位只影响 \(\chi_1\)。

取任意 \(\mathfrak q\mid\mathfrak a_1\)。其下有理素数 \(\ell\ne p\) 整除 \(z\)，而 \(x,y,s\) 均在 \(\mathfrak q\) 处为单位。剩余 \(\xi=\zeta_p\bmod\mathfrak q=-x/y\) 属于 \(\mathbb F_\ell\)，阶为 \(p\)。所以 \(\ell\equiv1\bmod p\)，\(\mathfrak q\) 的剩余次数为 1。由[第一情形的 Furtwängler 推导](FIRST_CASE_FOURTH_TEICH_LIFT.md)，\(\ell^{p-1}\equiv1\bmod p^2\)，因而 \(\ell\equiv1\bmod p^2\)。这使 \(\xi\) 在 \(\mathbb F_\ell\) 中为 \(p\) 次方。

记 \([a]_{\mathfrak q}\in\mathbb F_p\) 为 \(p\) 次剩余符号的离散指数。对伪单位先除去 \(\ell^{v_{\mathfrak q}(a)}\)，再取单位剩余的符号。因为这里 \(\ell\) 是局部统一化参数而赋值是 \(p\) 的倍数，所得映射在伪单位模 \(p\) 次方类上有定义。设 \(b(j)=[w_j]_{\mathfrak q}\)，并在 \(a\ne0\) 时置

\[
 d(a)=[\eta_a(\xi)]_{\mathfrak q},\qquad
 \eta_a(\xi)=\xi^{(1-a)/2}\frac{1-\xi^a}{1-\xi}.
\]

则 \(d(-a)=d(a)\)、\(d(1)=0\)。在 \(j\ne1\) 时直接约化得

\[
 w_j\equiv\frac{\xi^j-\xi}{1-\xi}
     =-\xi^{(j)/2}\eta_{j-1}(\xi)\pmod{\mathfrak q}.
\]

右端相位和负号均为 \(p\) 次方，故 \(b(j)=d(j-1)\)。定义 \(d(0)=-\sum_{a\ne0}d(a)\)。乘积恒等式给 \(\sum_j b(j)=0\)，把同一公式补到 \(j=1\)。这样在整个 \(\mathbb F_p\) 上得到

\[
 b(j)=d(j-1),\qquad d(-a)=d(a),\qquad \sum_a d(a)=0. \tag{2}
\]

令 \(D(X),B(X)\) 是分别插值 \(d,b\) 的次数至多 \(p-1\) 的多项式。偶性和零和给 \(D\) 为偶多项式且次数至多 \(p-3\)，因为零和等于 \(-[X^{p-1}]D\)。因此 \(B(X)=D(X-1)\)，且 \(B(0)=d(-1)=0\)。对偶 \(2\le k\le p-3\)，有

\[
 [X^k]D=-\sum_{a=1}^{p-1}a^{-k}d(a)=-2D_k(\mathfrak q), \tag{3}
\]

其中 \(D_k\) 是[既有圆分单位检测值](AUXILIARY_CHARACTER_COVERAGE.md)。同理，\([X^i]B=-\sum_{j=1}^{p-1}j^{-i}[\sigma_j w_1]_{\mathfrak q}\)（\(1\le i\le p-2\)）。特别是 \(\chi_i\) 投影在全局伪单位模 \(p\) 次方空间为零时，这个系数为零。

## 2. 低端空缺消去高端单位符号

若 \(D\ne0\)，则 \(d(1)=0\) 保证 \(n=\deg D\) 为正偶数。\(B(X)=D(X-1)\) 的 \(X^{n-1}\) 系数恰为 \(-n[X^n]D\ne0\)。对偶数 \(4\le R\le p-3\)，若 \(B_4,\ldots,B_R\) 的偶指标都正则，则 Herbrand–Ribet 给 \(A_{p-r}=0\)（\(r=4,6,\ldots,R\)）。这些奇字符在全局单位模 \(p\) 次方中也不出现。由[伪单位正合列](FIRST_CASE_PAIRED_SPECTRUM.md)，\([X^{p-r}]B=0\)。因此 \(n\) 不可能在 \([p-R+1,p-3]\) 内，否则 \(n-1=p-r\) 恰为一个被消去的奇位置。配合 (3)，得到

\[
 D_k(\mathfrak q)=0\quad
 (k\text{ 偶},\ p-R+1\le k\le p-3),\qquad \mathfrak q\mid\mathfrak a_1. \tag{4}
\]

这里取的是每个实际支撑素理想。若 \(B\) 的全部奇系数都为零，同一最高项论证直接给 \(D=0\)。这个有限域步骤只用一次平移与首项，避开经典半区间 Stickelberger 乘积的计算。

## 3. 从支撑符号进入类群的 \(p\) 倍部分

对满足结论假设的 \(m,k\)，重排到 \(\kappa_m(t)\ne0\) 的变量对。由[截断对数](FIRST_CASE_LOCAL_GLOBAL_PAIRING.md)，\(w_1\) 的 \(\chi_m\) 局部类非零。由[反射差公式](FIRST_CASE_PAIRED_SPECTRUM.md)，\(r_m-r_k=1\)。所以 \(A_k\ne0\) 时已经有 \(r_m\ge2\)，推出 (1)。

现在设 \(A_k=0\)。于是 \(r_m=1\)，\(A_m\) 为非零循环群。伪单位正合列的 \(\chi_m\) 部分无单位核，故 \(\mathfrak a_1\) 的 \(A_m[p]\) 投影非零。另一方面 \(p\mid\mathrm{num}(B_k)\)。记 \(C\) 为实圆分单位群，\(E\) 为全体实单位群。以 \(\zeta_p\) 代入第 1 节的 \(\eta_a\)，取 \(C/C^p\) 的 \(\chi_k\) 生成元 \(v_k=\prod_{a=1}^{(p-1)/2}\eta_a^{a^{-k}}\)，指数取模 \(p\) 的整数代表。Mazur–Wiles 的实圆分单位分量公式给 \((E/C)_{p,k}\) 与 \(A_k\) 同阶。故 \(A_k=0\) 保证这一生成元在全单位模 \(p\) 次方中仍非零。实单位嵌入 \(K^\times/K^{\times p}\) 仍单射，因 \([K:K^+]=2\)。[实单位分量公式与证明](https://webusers.imj-prg.fr/~christophe.cornut/ES/Ref/ESandKS.pdf)

由[浅层对数公式](AUXILIARY_CHARACTER_COVERAGE.md)，\(B_k\) 的不规则性使 \(v_k\) 在唯一的 \(p\) 上素处成为局部 \(p\) 次方。它在其他有限素处是单位。因此 \(K(\sqrt[p]{v_k})/K\) 是非平凡不分歧循环 \(p\) 次扩张，Artin 特征读出 \(A_m/pA_m\)，这里 \(m\equiv1-k\bmod p-1\) 来自 Kummer 对偶的 \(\mu_p\) 扭曲。式 (4) 取 \(R=m+1\) 给 \(D_k(\mathfrak q)=0\) 对每个 \(\mathfrak q\mid\mathfrak a_1\) 成立。Artin 元的乘法性使 \(\mathfrak a_1\) 在这个扩张中平凡，故其 \(A_m\) 投影属于 \(pA_m\)。已知该投影在 \(A_m[p]\) 非零，所以循环群 \(A_m\) 的阶至少为 \(p^2\)。

\(m=3\) 的结论对应 Vandiver–Kurihara 的经典必要条件。Sitaraman 论文第 2–4 章说明，为何不能假定某个生成 \(A_3\) 的素理想必在实际圆分因子支撑中。此处对**所有实际支撑素理想**证明符号消失，再取理想类投影，允许其投影是非零的 \(p\) 倍类。[Sitaraman 论文](https://thesis.caltech.edu/7715/) · [Kurihara 命题 4.5](https://www.numdam.org/item/CM_1992__81_2_223_0/)

当 \(p\ge11\) 时，\(m=3,5\) 的低端条件成立，因为 \(B_4=-1/30\)、\(B_6=1/42\)。\(\kappa_3\) 在重排轨道上不可能恒零。对 \(\kappa_5\)，额外因子是 \(1-12t(1-t)\)。六点轨道有三个不同的 \(t(1-t)\) 值，三点轨道含 \(t=-1\)，二点轨道有 \(t(1-t)=1\) 且只可能在 \(p\equiv1\bmod3\) 时出现。这三种情形都给某个非零值。Kurihara 的命题 3.7 加上 \(K_4(\mathbb Z)\)、\(K_8(\mathbb Z)\) 的消失，分别给 \(A_{p-3}=A_{p-5}=0\)。所以第一情形反例会同时要求 \(A_3,A_5\) 都有阶 \(p^2\) 的元素。[Kurihara](https://www.numdam.org/item/CM_1992__81_2_223_0/) · [Kupers 对 \(K_8\) 的证明](https://arxiv.org/abs/1910.11598)

## 4. 密度一的高端二次整除

任取 \(\alpha>1/2\)，置 \(M(p)=\lfloor\sqrt p/(\log p)^\alpha\rfloor\)。[Chen 等 2026 年预印本定理 1.1](https://arxiv.org/html/2602.05090v1) 给密度一素数集合，其上所有偶 \(k\le M(p)\) 正则。另由[结式的素数与权重计数](FIRST_CASE_CUMULANT_INCIDENCE.md)，取 \(0<\beta<2\alpha-1\)，在另一个密度一集合上，至多 \(O(M(p)/(\log p)^\beta)\) 个 \(m\le M(p)\) 有 \(p\mid R_m\)。当 \(p\nmid R_m\) 时，\(\kappa_m\) 在假想反例的重排轨道上至少一处非零。这是原结式计算直接给出的性质。

取两个集合的交。假想第一情形反例会使奇 \(3\le m\le M(p)-1\) 中除上述少数以外都满足 \(p^2\mid |A_m|\)。若 \(i(p)\) 是全部不规则指标数，由 Herbrand–Ribet 每个对应负分量已经至少贡献一位，故还得到

\[
 v_p(h^-(K))\ge i(p)+\big(\tfrac12-o(1)\big)M(p). \tag{5}
\]

这项必要条件无需假设 (P+)。如果 (P+) 成立，这些指定分量各有阶 \(p^2\) 的元素。对每个固定的有限奇权重初段，低指标 Bernoulli 数和非零结式只有有限多个素因子，因此对所有充分大的 \(p\) 都能取得该初段的 (1)，无需密度陈述。

## 5. 广义 Bernoulli 的有限复核

Mazur–Wiles 的负分量阶数公式给 \(v_p(|A_m|)=v_p(B_{1,\omega^{-m}})\)。由 \(\omega(a)\equiv a^{p^2}\bmod p^3\) 和广义 Bernoulli 定义可用整数模幂核验，式 (1) 等价于

\[
 \sum_{a=1}^{p-1} a^{1-mp^2}\equiv0\pmod{p^3}. \tag{6}
\]

也可写成普通 Bernoulli 数条件。令 \(N=(p-1-m)p^2+1\)，\(n=(p-1-m)p+1\)。式 (6) 的幂指数模 \(\varphi(p^3)\) 等于 \(N\)。Faulhaber 公式给 \(\sum_{a=1}^{p-1}a^N\equiv pB_N\bmod p^3\)。一次边界项含 \(B_{N-1}=0\)，二次边界项含 \(B_{N-2}\)，而 \(N-2\equiv k-2\not\equiv0\bmod p-1\)，故其分母不含 \(p\)。其余项即便 Bernoulli 分母含一位 \(p\)，也仍被 \(p^3\) 整除，因为对 \(j\ge4\)，\(j-v_p(j)-1\ge3\)。再由 \(N\equiv n\bmod p(p-1)\) 用模 \(p^2\) 的 Kummer 同余。两个指数均为 \(p\) 单位，且对应 Euler 因子模 \(p^2\) 都是 1，因此 (1) 也等价于 \(p^2\mid\mathrm{num}(B_{(p-1-m)p+1})\)。\(m=3\) 时正好是经典的 \(B_{(p-4)p+1}\)。[Kurihara 第 4 节](https://www.numdam.org/item/CM_1992__81_2_223_0/)

按原根递推只需线性次数的模乘。[复算程序](first_case_support_translation_checks.py) 用局部根提升重建 (2)，另计算 (6) 的实际残值。由 [Booker 等的有限 Wolstenholme 筛](https://doi.org/10.1007/s11139-021-00438-3)，在 \(p<10^{11}\) 时，\(m=3\) 的首位必要条件只剩 \(16843,2124679\)。两者的 \(B_{1,\omega^{-3}}/p\bmod p\) 分别为 14432、389813，均非零。这样可用第二位条件独立排除这两个候选。[复算记录](first_case_support_translation_checks.json)

这里的 \(p^2\) 整除针对广义 Bernoulli 数或负类群分量的阶。复算程序用五个 Hensel 提升模型核对符号平移和最高次项关系，所构造的是局部点。尚无高端二次整除数量的通用上界可与 (5) 矛盾。本页给出另一条有限排除路径，现有总体指数覆盖不变。
