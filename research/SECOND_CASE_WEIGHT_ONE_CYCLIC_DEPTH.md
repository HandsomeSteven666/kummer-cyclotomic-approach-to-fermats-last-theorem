# 权重一的循环字符与第二情形的余因子重数

将两个侧字符和中央字符一起用于 \(\ell\not\equiv1\bmod p\) 且 \(p^2\mid\ell^{p-1}-1\) 的素，可逐项区分原坐标的三个零点和三条对角线。三类余因子给出同一个消失字符 \(\chi_a-\chi_b-\chi_0\)，并在最低深度决定边界读数的精确密度。[六种位置的逐项公式，第 4–5 节](FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md)

下文第一层投影所得的素因子同余，可与两个圆分比族的联合范数界合用，给出第二情形三个非线性余因子各自的素数个数下界。对被 \(p\) 整除的坐标，须先从差商除去分歧因子 \(p\)。[两变量展开在第二情形的应用](FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md)

后续[侧比值根域的不分歧类与二阶比较](SECOND_CASE_SIDE_RATIO_CLASS_MODULE.md)将式 (16) 的上层圆分值转为普通类群值，并把式 (14) 的待证比较进一步移到两个阶 \(p^3\) 半直积扩张的中心。

[非高余因子的下一层同余](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)补充了对 \(-m/v\) 的同一有理互反，得到 \(R\equiv1\bmod p^3\)、\(a,b\in\mathbb Q_p^{\times p^3}\) 和 \(mv\in\mathbb Q_p^{\times p^2}\)。最低深度 \(h=3\) 的一般配置仍待排除。

设 \(p\ge5\)，本原非零整数满足 \(a^p+b^p+c^p=0\) 且 \(p\mid c\)。经典素因子同余给出 \(p^3\mid c\)。若三组非高余因子中的任一个是整数 \(p^r\) 次幂，则 \(p^{r+3}\mid c\)。证明从权重一投影构造定义在有理数域上的循环字符，逐层读出实际整数的圆分 Frobenius。最低剩余深度 \(v_p(c)=3\) 等价于两组带指定分支的圆分根式 Artin 值不同。推导只用整数分解、Kummer 理论和类域论。

## 1. 整数输入与第一层投影

令 \(h=v_p(c)\)、\(s=a+b\)，写
\[
 a+c=m^p,\quad b+c=v^p,\quad ps=n^p,\quad R=|c/n|.
 \tag{1}
\]
原始三变量两两互素。对 \(a^p+c^p=-b^p\) 使用线性因子和余因子的互素性得 \(a+c=m^p\)、\(m\mid b\)。交换 \(a,b\) 得另一式和 \(v\mid a\)。对 \(a^p+b^p\) 使用 \(v_p(s)=ph-1\) 及 \(p\) 外的同一互素性得 \(ps=n^p\)、\(n\mid c\) 和 \(R^p=(a^p+b^p)/(ps)\)。若 \(\ell\mid R\)，\(-a/b\) 在 \(\mathbb F_\ell\) 有阶 \(p\)，并等于 \((-m/v)^p\)，所以 \(\ell\equiv1\pmod{p^2}\)。故 \(R\equiv1\pmod{p^2}\)。从 \(b=s-a\) 展开，得到 \(R^p\equiv a^{p-1}\pmod{p^3}\)，交换亦然。于是 \(a,b\in\mathbb Q_p^{\times p^2}\)。这部分只需 \(h\ge1\)，因为 \(ph-1\ge4\)。[整数因子与本地幂](FURTWANGLER_COFACTOR_CONGRUENCES.md)

令 \(K=\mathbb Q(\zeta)\)、\(\zeta=\zeta_p\)、\(\lambda=1-\zeta\)、\(e=p-1\)。对 \(D=a,b\)，用 \(F\) 表示另外一个 \(p\) 单位坐标，置
\[
 g_D=\frac{D+\zeta c}{D+c},\qquad
 \rho_D=\frac{g_D}{\overline{g_D}}=\frac{D+\zeta c}{D+\zeta^{-1}c}.
 \tag{2}
\]
代数整数 \(D+\zeta c\) 的主理想是 \(J_D^p\)。确实，非零相位的各因子在 \(p\) 外两两互素，在 \(\lambda\) 都是单位，范数乘上 \(D+c\) 等于 \(-F^p\)。又 \(D+c\) 是有理 \(p\) 次幂，所以 \(g_D,\rho_D\) 的全部赋值都被 \(p\) 整除。两者在 \(\lambda\) 均属于 \(U_{he+1}=1+\lambda^{he+1}O_{K_\lambda}\)。有理局部 \(p\) 次幂 \(m^p,a\) 模 \(p\) 同余，故具有相同的 Teichmüller 部分，差 \(c\) 被 \(p^2\) 整除。于是 \(h\ge2\)，\(he+1>p\)。对数和指数给出 \(g_D,\rho_D\in K_\lambda^{\times p}\)，因此它们的开根扩张处处不分歧且在 \(\lambda\) 分裂。

记 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\)、\(\sigma_j(\zeta)=\zeta^j\) 和 \(\omega(j)\in\mathbb Z_p^\times\) 为 \(j\) 的 Teichmüller 提升。用
\[
 e_k=\frac{1}{e}\sum_{j=1}^{p-1}\omega(j)^{-k}\sigma_j
\]
投影到权重 \(k\)，在模 \(p\) 或模 \(p^2\) 的群环中用同一记号。不分歧 Kummer 根式的权重一与普通类群模 \(p\) 的权重零对偶，因为取值群 \(\mu_p\) 有权重一。权重零的 \(p\) 类群为零。全部 Galois 共轭的和是有理范数理想在 \(K\) 的延拓，处于不变部分时又是乘以 \(e\)。故 \(e_1[\rho_D]=0\) 于 \(K^\times/K^{\times p}\)。[Kummer 对偶与普通互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在 \(\ell\mid D\) 的任意上方素，\(\sigma_j(\rho_D)\equiv\zeta^{2j}\)。在 \(\ell\mid D-c\) 的上方素，剩余式为 \(\zeta^j\)，在 \(\ell\mid D+c\) 时为 \(-\zeta^j\)。这些约化都是单位，因为 \(\ell\ne p\) 且 \(\zeta\) 在剩余域有阶 \(p\)。素数 \(2\) 处两个符号一致。取 \(e_1\) 的整数代表，利用其系数 \(E_j\) 满足 \(\sum_j jE_j\equiv1\bmod p\)，由 \(e_1[\rho_D]=0\) 得 \(\zeta\) 在这些剩余域中是 \(p\) 次幂。若 \(f_\ell=\operatorname{ord}_{\mathbb F_p^\times}(\ell)\)，则
\[
 \ell^{f_\ell}\equiv1\pmod{p^2},
 \qquad \ell^{e}\equiv1\pmod{p^2}.
 \tag{3}
\]
这重证所需的 Furtwängler 同余。因 \(m\mid b,\ v\mid a\)，式 (3) 使 \(m,v\in\mathbb Q_p^{\times p}\)。由 \(c=m^p-a\) 及两项是同余模 \(p\) 的有理局部 \(p^2\) 次幂，得 \(h\ge3\)。Vandiver 在 1919 年原文第 7 节也直接给出第二情形的 \(p^3\mid c\)。[Vandiver，第 7 节](https://doi.org/10.2307/2007222) · [素因子同余，Gras–Quême 的 Remark 3(i)](https://arxiv.org/pdf/1103.4692#page=17)

## 2. 第二层投影下降到有理数域

取 \(E=\sum_j E_j\sigma_j\in\mathbb Z[\Delta]\) 为 \(e_1\bmod p^2\) 的任一代表。由第 1 节，存在 \(T_D\in K^\times\) 满足 \(T_D^p=\rho_D^E\)。在 \(\lambda\) 处取与
\[
 \exp\!\left(p^{-1}\log(\rho_D^E)\right)
 \in U_{(h-1)e+1}
\]
相同的根。这可通过乘以 \(\mu_p\) 唯一做到。因为 \(h\ge3\)，该局部根仍是 \(p\) 次幂，而非平凡的 \(\mu_p\) 元素在 \(K_\lambda\) 没有 \(p\) 次根。

设 \(w_j\) 是 \(\omega(j)\bmod p^2\) 的整数代表。\(\sigma_jE-w_jE=p^2B_j\)，故 \(\sigma_j(T_D)/(T_D^{w_j}\rho_D^{pB_j})\in\mu_p\)。该商在 \(\lambda\) 是 \(p\) 次幂，所以等于 \(1\)。从而 \([T_D]\) 的 Kummer 权重为一。若开根扩张 \(K(T_D^{1/p})/K\) 非平凡，它在 \(\mathbb Q\) 上正规，并且 \(\Delta\) 在其相对循环群上的共轭作用为平凡，因为根式和 \(\mu_p\) 的权重相同。将 \(\Delta\) 生成元的任一个提升乘以合适的相对自同构，可使其阶为 \(e\)。于是扩张是 \(K\) 与一个有理循环 \(p\) 次扩张的合成。用 \(\chi_D\) 表示后者的加法 Artin 字符，坐标通过 \(K\) 上对 \(T_D^{1/p}\) 的作用和 \(\zeta\) 固定。若根式为全局 \(p\) 次幂，则取零字符。两种情形中 \(p\) 均在字符核内且不分歧。

记 \(W_D=N_{K/\mathbb Q}J_D\)。对 \(\ell\mid W_D\)，\(-D/c\bmod\ell\) 的阶恰为 \(p\)，\(\ell\mid F\)，且有唯一的 \(\mathfrak q_\ell\mid\ell\) 满足 \(\zeta\equiv-D/c\)。在这颗素上
\[
 w_\ell=v_{\mathfrak q_\ell}(J_D)=v_\ell(W_D)=v_\ell(F),
 \qquad v_{\mathfrak q_\ell}(T_D)=(E_1-E_{p-1})w_\ell .
 \tag{4}
\]
第一式使用 \(D+c\) 与余因子的互素性，第二式来自 \(\sigma_1(\rho_D)\) 的零点及 \(\sigma_{p-1}(\rho_D)\) 的极点。其余相位都是单位。故 \(\chi_D\) 只可能在 \(W_D\) 的素因子处分歧，恰好在 \(p\nmid w_\ell\) 时分歧。此处的局部域是 \(\mathbb Q_\ell\)，且 \(\ell\equiv1\bmod p^2\) 由 (3) 及 \(\ell\mid F\) 得出。由于 \(T_D\) 在其余远离 \(p\) 的素处赋值为零，开根在这些素不分歧，其中包括 \(D,D-c,D+c\) 的素因子。

对满足 \(x^e\equiv1\bmod p^2\) 的有理 \(p\) 单位定义
\[
 \kappa_3(x)=\frac{x^e-1}{e p^2}\bmod p.
\]
它对乘法可加。对上节三种约化，令 \(d=2\) 对 \(\ell\mid D\)，令 \(d=1\) 对 \(\ell\mid D-c\) 或 \(\ell\mid D+c\)。以算术 Frobenius 为约定，在 \(\mathfrak q\mid\ell\) 上有
\[
 \zeta^{f_\ell\chi_D(\ell)}
 =T_D^{(\ell^{f_\ell}-1)/p}
 =(\rho_D^E)^{(\ell^{f_\ell}-1)/p^2}
 =\zeta^{d(\ell^{f_\ell}-1)/p^2}
 \quad\bmod\mathfrak q .
\]
最后一步用 \(\sum jE_j\equiv1\bmod p\)，而 \(-1\) 的符号被指数消去。于是
\[
 \chi_D(\ell)=d\,\kappa_3(\ell).
 \tag{5}
\]
在式 (5) 用到的三个有理整数上，\(\chi_D((x))\) 定义为全体素因子的算术 Frobenius 加权和。因此 \(\chi_D((D))=2\kappa_3(D)\)，\(\chi_D((D\pm c))=\kappa_3(D\pm c)\)。这些是主理想对远离导子的 Artin 值。

## 3. 有理主理想的值与侧余因子上的加权消失

对 \(\ell\mid W_D\)，令 \(d_{\mathfrak q_\ell}(x)\) 为 \(x^{(\ell-1)/p}\bmod\mathfrak q_\ell\) 相对 \(\zeta\) 的加法坐标，只用于局部单位。局部互反在单位 \(x\) 上的值为 \(-v_{\mathfrak q_\ell}(T_D)d_{\mathfrak q_\ell}(x)\)。这与算术 Frobenius 约定相符，因为交换 Kummer 符号两项取逆。用全局互反、(4) 和 \(E_1-E_{p-1}\equiv2/e\bmod p\)，对与 \(pW_D\) 互素的整数 \(x\) 有
\[
 \chi_D((x))=\frac{2}{e}\sum_{\ell\mid W_D}w_\ell\,d_{\mathfrak q_\ell}(x).
 \tag{6}
\]
其中 \(p\mid w_\ell\) 的项自动为零。这一公式不需要对导子上的均匀化元取值。

取 \(x=D\)。在每个 \(\mathfrak q_\ell\) 有 \(D\equiv-\zeta c\)，\(c\equiv F+c\bmod\ell\) 是 \(p\) 次幂，\(\zeta\) 也因 (3) 是剩余 \(p\) 次幂。故 \(\chi_D((D))=0\)。再记 \(M_D^p=D+c\) 为带符号的整数根，得 \(\chi_D((D+c))=p\chi_D((M_D))=0\)。

要把 (5) 的消失换为局部幂，第三圆分层的数字 \(\kappa_3(x)=0\) 意味着 \(x^e\equiv1\bmod p^3\)，即 \(x\in\mathbb Q_p^{\times p^2}\)。一般地，\(p\) 单位属于 \(\mathbb Q_p^{\times p^k}\) 当且仅当其主单位部分在 \(1+p^{k+1}\mathbb Z_p\)，等价于 \(x^e\equiv1\bmod p^{k+1}\)。因此 \(D,D+c\) 局部都是 \(p^2\) 次幂。两者模 \(p\) 同余，有相同的 Teichmüller 部分，故 \(p^3\mid c\)。也有 \(D-c\in\mathbb Q_p^{\times p^2}\)。

取 \(x=D-c\)。因 \(-D/c\) 的阶为 \(p\)，有 \(D-c\ne0\bmod\ell\) 且 \(D-c\equiv-(1+\zeta)c\bmod\mathfrak q_\ell\)。式 (6) 变为
\[
 \kappa_3(D-c)=\chi_D((D-c))=\frac{2}{e}\Psi_{J_D}(1+\zeta),
 \tag{7}
\]
其中 \(\Psi_{J_D}\) 是 \(K\) 上的加权 \(p\) 次剩余符号。因为左侧为零，这给出 \(\Psi_{J_D}(1+\zeta)=0\) 的互反律证明。取 \(u=\zeta^{-1/2}(1+\zeta)\)，指数中的 \(1/2\) 在 \(\mathbb Z/p\) 取值。\(u\) 是实圆分单位，其根相位在 \(J_D\) 的每颗素处是 \(p\) 次剩余，故 \(\Psi_{J_D}(u)=0\)。[所有实圆分单位的另一证明](SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md#1-足够深的三组根理想都消去圆分单位符号)

## 4. 任意层与实际整数重数

设 \(U\in K^\times\)、\(j\ge1\)，假定各有限素处的赋值都被 \(p^j\) 整除，并且 \(U\in U_d\) 于 \(\lambda\)，其中 \(d-je\ge p\)。取 \(E\) 为 \(e_1\bmod p^{j+1}\) 的整数代表。在 \(K\) 中可逐步选根 \(S_i^{p^i}=U^E\)（\(0\le i\le j\)），在 \(\lambda\) 与 \(\exp(p^{-i}\log U^E)\in U_{d-ie}\) 一致。对每层，
\[
 \frac{\sigma_k S_i}{S_i^{w_k} U^{p^{j+1-i}B_k}}\in \mu_{p^i}(K),
 \qquad \sigma_k E-w_k E=p^{j+1}B_k .
 \tag{8}
\]
这里 \(w_k\) 现取 \(\omega(k)\bmod p^{j+1}\) 的整数代表。式 (8) 左侧在 \(U_p\)，而 \(K\) 中的 \(p\) 幂阶单位根只有 \(\mu_p\)，且 \(\mu_p\cap U_p=\{1\}\)。已得到 \(S_i\) 且 \(i<j\) 时，其赋值皆为 \(p\) 倍，局部 \(S_i\) 的深度大于 \(p\)，开根扩张处处不分歧。于是 \(e_1[S_i]=[S_i]=0\) 给出 \(S_{i+1}\)，并可用 \(\mu_p\) 调整至指定的局部根。到 \(i=j\) 处，由权重一再按第 2 节得到 \(S_j\) 的有理循环字符。

最末层允许 \(d-je=p\)。在 \(K_\lambda\) 对 \(H\in U_p\) 考察多项式 \(((1+\lambda X)^p-H)/\lambda^p\)，其剩余多项式是 \(X^p-X-(H-1)/\lambda^p\bmod\lambda\)。一次项用 \(p/\lambda^e\equiv-1\bmod\lambda\)，后者来自 \(p=\prod_{k=1}^{p-1}(1-\zeta^k)\) 及 Wilson 定理。其余中间项模 \(\lambda\) 为零。剩余多项式可分，所以在某个有限不分歧扩张开根。因为 \(K_\lambda/\mathbb Q_p\) 的次数和 \(p\) 互素，有理循环字符也在 \(p\) 不分歧，足以对 \(p\) 单位使用全局互反。

若素数 \(\ell\ne p\) 上 \(U\) 的全部共轭都是单位，且 \(\sigma_k U\equiv\pm\zeta^{d_0 k}\) 对某个 \(d_0\not\equiv0\bmod p\) 成立，则开根给出 \(\ell^{f_\ell}\equiv1\bmod p^{j+1}\)。确实，\(S_j^{p^j}=U^E\) 说明 \(\zeta^{d_0}\) 在剩余域是 \(p^j\) 次幂，符号也为 \(p^j\) 次幂。再用剩余 Frobenius 得
\[
 \chi(\ell)=d_0\,\kappa_{j+2}(\ell),\qquad
 \kappa_{j+2}(x)=\frac{x^e-1}{e p^{j+1}}\bmod p
 \quad(x^e\equiv1\bmod p^{j+1}).
 \tag{9}
\]
下面分别将 (8)–(9) 应用于两种原始因子。

**侧余因子。** 设 \(W_D\) 为整数 \(p^{j-1}\) 次幂且 \(j\le h-1\)。取 \(U=\rho_D\)，则所有赋值都被 \(p^j\) 整除，且 \(d=he+1\) 满足深度要求。用 \(S_j\) 替代 \(T_D\)，式 (4) 和 (6) 中 \(w_\ell\) 换成 \(w_\ell/p^{j-1}\)。同样的局部单位条件给出 \(\chi((D))=0\)，而 \(\chi((D+c))=0\) 由 \(D+c=M_D^p\)。由 (9)，\(D,D+c\) 都是有理局部 \(p^{j+1}\) 次幂，给出 \(h\ge j+2\)。再有 \(D-c\) 是有理局部 \(p^{j+1}\) 次幂，故
\[
 0=\chi((D-c))=\frac2e \,\Psi_{J_D^{1/p^{j-1}}}(1+\zeta) .
 \tag{10}
\]
这里 \(J_D^{1/p^{j-1}}\) 是整理想。若某个 \(r\ge0\) 使 \(W_D\) 为整数 \(p^r\) 次幂，而 \(h\le r+2\)，取 \(j=h-1\) 就得到 \(h\ge h+1\)。因此
\[
 W_a\ \text{或}\ W_b\ \text{为整数}\ p^r\ \text{次幂}
 \quad\Longrightarrow\quad h\ge r+3 .
 \tag{11}
\]

**\(c\) 的非高余因子。** 写 \(\beta=(a+\zeta b)/(1-\zeta)\)，其根理想 \(I^p=(\beta)\) 有范数 \(R\) 与原重数 \(v_\ell(c)\)。在 \(\lambda\) 处 \(\beta/a=1+\zeta s/(a(1-\zeta))\)，故 \(U=\beta/\bar\beta\) 属于 \(U_{(ph-1)e-1}\)。若 \(R\) 是整数 \(p^r\) 次幂，反设 \(h\le r+2\)，取 \(j=h-1\)。则 \(j-1\le r\)，且 \(d-je>p\)。在 \(\ell\mid a\)、\(\ell\mid b\) 时 \(U\) 分别约化为 \(-\zeta\)、\(-\zeta^{-1}\)，故用 (9) 的 \(d_0=1,-1\)。新字符只可能在 \(R\) 的素因子处分歧，并在 \(p\) 分裂。在每个 \(\ell\mid R\)，因 \(a\equiv m^p,\ b\equiv v^p\bmod\ell\)，\(a,b\) 分别在局部单位互反中取零。全局互反使其理想字符值均为零。由 (9)，\(a,b\in\mathbb Q_p^{\times p^{j+1}}\)。又 \(m\mid b\)，故 (9) 在 \(m\) 的每个素因子上用 \(d_0=-1\)，由 \(\chi((m^p))=0\) 得 \(m^p\in\mathbb Q_p^{\times p^{j+1}}\)。于是 \(c=m^p-a\) 被 \(p^{j+2}=p^{h+1}\) 整除，矛盾。综上
\[
 R\ \text{为整数}\ p^r\ \text{次幂}
 \quad\Longrightarrow\quad h\ge r+3 .
 \tag{12}
\]

## 5. \(h=3\) 的准确剩余字符

在 \(B=K(\theta)\) 中取 \(\theta^p=\lambda\)。在 \(\lambda\) 上由 Eisenstein 判据知 \(B/K\) 次数为 \(p\)，且有唯一的 \(p\) 上方素。对 \(\ell\mid W_D\)，在原指定素 \(\mathfrak q_\ell\) 上
\[
 \left(\frac{M_D}{M_F}\right)^p
 =\frac{D+c}{F+c}\equiv1-\zeta=\lambda\bmod\mathfrak q_\ell .
\]
两整数根都是当地单位，故可在 \(B\) 指定一个次数一的分支 \(\theta\equiv M_D/M_F\)。以原重数 \(w_\ell\) 定义 \(\widehat J_D\)，使 \(N_{B/K}\widehat J_D=J_D\)。记 \(\mathcal S_D=\Psi_{\widehat J_D}(\theta)\)，即 \(B(\theta^{1/p})/B\) 在此理想上的加法 Artin 值。该开根扩张在 \(p\) 外不分歧，因为 \(\theta\) 在 \(p\) 外是单位。

式 (6) 也适用于与 \(pW_D\) 互素的有理数，因为两边对乘法均为加法。在 \(\ell\mid W_D\) 取 \(x=M_D/M_F\)，用指定分支读出右侧 \((2/e)\mathcal S_D\)。左侧由 (5) 确定，\(M_D\) 的素因子整除 \(D+c\)，\(M_F\) 的素因子整除 \(D\)。因此
\[
 \begin{split}
 \frac2e\mathcal S_a&=\kappa_3(m)-2\kappa_3(v),\\
 \frac2e\mathcal S_b&=\kappa_3(v)-2\kappa_3(m).
 \end{split}
 \tag{13}
\]
这里 \(m,v\) 都有资格取 \(\kappa_3\)，由第 1 节 \(m,v\in\mathbb Q_p^{\times p}\)。设 \(u=-m/v\)，则 \(u\in1+p^2\mathbb Z_p\)，且
\[
 u^p=1-\frac{s+2c}{b+c}.
\]
模 \(p^4\) 有 \(p(u-1)\equiv u^p-1\)，而 \(p^4\mid s\)。所以 \(\kappa_3(u)\equiv(u-1)/p^2\equiv-2(c/p^3)/b\bmod p\)。将两条 (13) 相减，并用 \(e\equiv-1\bmod p\)，得到
\[
 \boxed{\mathcal S_a-\mathcal S_b\equiv
             3\,\frac{c/p^3}{b}\pmod p.}
 \tag{14}
\]
因此 \(h\ge4\) 当且仅当这两个指定分支的值相等。系数 \(3\) 对所有 \(p\ge5\) 可逆。

也可用线性余因子表述同一缺口。记 \(\mathfrak C_D\) 为去掉 \(\widehat J_D\) 后的余因子，即
\[
 (M_D-\theta M_F)_{p'}=\widehat J_D\,\mathfrak C_D,\qquad
 N_{B/K}(M_D-\theta M_F)=D+\zeta c-\lambda F .
 \tag{15}
\]
在 \(\ell\mid W_D\) 上，范数右侧的两项赋值分别是 \(p w_\ell,w_\ell\)，所以在唯一指定分支恰好得到 \(w_\ell\)。其他分支都为单位，\(\mathfrak C_D\) 与 \(W_D\) 互素。两条线性的比值在 \(p\) 上是 \(p\) 次幂。写 \(x=m/v\)，则
\[
 \frac{m-\theta v}{v-\theta m}+1
     = \frac{(x+1)(1-\theta)}{1-\theta x}.
\]
因 \(x+1\in p^2\mathbb Z_p\)，右侧 \(p\) 进赋值至少为 \(2\)。对比值乘上 \(-1\) 后用对数、除以 \(p\) 再取指数即可开根。全局互反于是使这两条主理想对根式 \(\theta\) 的 \(p\) 外 Artin 值相等。故 (14) 还等于 \(\Psi_{\mathfrak C_b}(\theta)-\Psi_{\mathfrak C_a}(\theta)\)。

## 6. 第二圆分层上的同一个值

取 \(K_2=K(\xi)\)，\(\xi^p=\zeta\)，\(\sigma(\xi)=\zeta\xi\)；置 \(Y=1-\xi\)、\(D_\sigma=\sum_{i=0}^{p-1}i\sigma^i\)、\(Q=Y^{-D_\sigma}\)。由 \((\sigma-1)D_\sigma=p-\sum_i\sigma^i\) 得
\[
 N_{K_2/K}Y=\lambda,\qquad \sigma Q/Q=\lambda/Y^p .
\]
令 \(T^{p^2}=\lambda Q^p\)，取 \(\theta=T^p/Q\)。因为 \(\lambda\) 在 \(K\) 的 \(p\) 上赋值为一，它的模 \(p\) 幂类不在 \([\zeta]\) 的直线上，故 \(\lambda\notin K_2^{\times p}\)，\(K_2(T)/K_2\) 的次数是 \(p^2\)。将 \(\sigma\) 提升为 \(S(T)=T\theta/Y\)。它固定 \(\theta\)，且 \(S^p=1\)，由 \(N_{K_2/K}Y=\theta^p\) 直接核对。令 \(V(T)=\xi T\) 固定 \(K_2\)，则 \(V(\theta)=\zeta\theta\)。比较 \(SV\) 与 \(VS\) 在 \(T\) 上的值均为 \(\xi\zeta T\theta/Y\)，所以 \(K_2(T)/K\) 的群为 \(C_p\times C_{p^2}\)。映射 \(S\mapsto0\)、\(V\mapsto1\) 定义取值于 \(\mathbb Z/p^2\) 的循环字符 \(\Phi_\lambda\)。它在 \(p\) 外不分歧，模 \(p\) 为开根 \(\theta^p=\lambda\) 的字符。[一般的二阶圆分范数构造](SECOND_CASE_UPPER_BARLOW_ARTIN_TRANSFER.md#2-任意阶的显式不分歧提升判据)

对 \(J_D\) 的每颗素任取一个 \(K_2\) 上方素，用原重数记所得理想为 \(\widetilde J_D\)。由于所有 \(\ell\mid W_D\) 都满足 \(\ell\equiv1\bmod p^2\)，所选分支的相对次数是 \(1\)。其上 \(\lambda\) 是 \(p\) 次剩余，\(\Phi_\lambda\) 的值因此被 \(p\) 整除。由剩余式
\[
 (\lambda Q^p)^{(\ell-1)/p^2}=(\theta Q)^{(\ell-1)/p}
\]
逐素读出
\[
 \mathcal S_D=\Phi_\lambda(J_D)/p-\Psi_{\widetilde J_D}(Q)\pmod p .
 \tag{16}
\]
第一项是在 \(\mathbb Z/p^2\) 的子群 \(p\mathbb Z/p^2\) 中除以 \(p\)。第二项不随所选 \(K_2\) 分支改变，因为 \(\sigma Q/Q=\lambda/Y^p\) 在这些素处是 \(p\) 次剩余。式 (16) 把 (14) 里的比较也写成底层二阶循环值与上层圆分根式值的差，保留每颗素的实际重数。

## 7. 当前范围与依赖

第 1 节排除旧稿尚列出的 \(h=2\) 分支。第 4 节证明三组余因子只要有一个是整数 \(p\) 次幂，就排除 \(h=3\)。若 \(h=3\)，三组余因子各有一个重数非 \(p\) 倍的素因子，因此三条有理循环字符有非平凡、两两互素的分歧支撑。对其根式直接继续使用普通类群投影会遇到这些分歧。式 (14)–(15) 给出同一深度的具体待证关系，即两组指定分支的带重数 Artin 值相等。一般的 \(h\ge3\) 和一般第一情形仍待排除。[旧的条件循环提升](SECOND_CASE_RATIONAL_RATIO_IDEAL_TORSION_TOWER.md#6-最小-p-深度下的底域类群限制)

本页使用整数 LTE 和唯一分解、圆分域的分解及分歧、局部对数和指数、Hensel 引理、Kummer 对偶及局部与全局互反。模型或有限域代入用于核查公式中的次幂、符号及分支，正文的计算和互反给出全称推导。[Milne 的局部和全局互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf) [Gras–Quême 的经典同余](https://arxiv.org/pdf/1103.4692#page=17)

对 \(p=5,7,11,13,17,19\) 和 \(j=1,2,3\)，核对 2,628 项群环系数等式和 1,188 项含非完全分裂素的 Frobenius 数字。对 \(h=3,4,5\) 的 1,782 组本地输入复算 (14) 的符号和系数，另用 1,014 组 \(\xi,\theta\) 的相位复核 (16)。例如在 \(p=5,\ \ell=401\) 取 \(\zeta=318,\ \theta=92\) 模 \(\ell\)。此时 \(\theta^5=1-\zeta\)，而 \(\theta^{80}=318\ne1\)。这是一组有限域侧分支数据，说明原根式 \(\lambda\) 局部可开根时，指定根 \(\theta\) 仍可有非零剩余值。

