# 第一情形的奇次有理根、带系数后继与原域中的库莫尔条件

设 \(p\ge7\) 为素数，\(a^p+b^p+c^p=0\) 是本原第一情形解。以下只在用高度下降处选取同指数的最小解。已知当奇素 \(\ell<p\) 整除 \(c\)，且 \(a,b\) 同为整数 \(\ell\) 次幂时，开根产生系数 \(\ell\) 的后继。本文给出任意奇次根的完整系数，确定哪些根继续在原域 \(\mathbb Q(\zeta_p)\) 上满足库莫尔理想条件。还给出由浅素导出的原整数约束。[前稿 §§8、10 的极小点与带系数后继](FIRST_CASE_GLOBAL_DEPTH_ON_THE_TWO_QUADRATIC_COORDINATE_EDGES.md)

## 1. 两个系数及其比值

设 \(a=x^N,\ b=y^N\)，其中 \(N\ge1\) 为奇数，\(x,y\) 取带符号的整数根。由于 \((x,y)=1,\ p\nmid xy(x+y)\)，有 \((x+y,\Phi_p(x,-y))=1\)。对有理素 \(r\mid N\) 写 \(N_r=r^{v_r(N)}\)，定义
\[
 d=\prod_{\substack{r\mid N\\r\mid x^p+y^p}}N_r,\qquad
 e=\prod_{\substack{r\mid N\\r\mid x+y}}N_r .
\]
**定理 1【本稿推导】。** 存在带符号整数 \(U\mid Z\mid c\)，使
\[
    e(x+y)=U^p,\qquad d(x^p+y^p)=Z^p,\qquad
    (d/e)\Phi_p(x,-y)=(Z/U)^p.                                      \tag{1}
\]
\(d,e\) 的所有素因子整除 \(c\)，且 \(d/e\) 的所有素因子均为 \(1\bmod p^2\)。这里完整保留各 \(N_r\)，包括 \(N\) 中被 \(p\) 整除的重数。

证明。若 \(r\mid x^p+y^p\)，升指数给
\[
          p v_r(c)=v_r(x^p+y^p)+v_r(N).
\]
对于 \(r=2\) 直接用奇指数时的和因子分解。对 \(r\mid x+y\) 以 \(pN\) 为指数同理，且 \(r\ne p\)，故 \(p v_r(c)=v_r(x+y)+v_r(N)\)。于是 \(Z,U\) 的绝对值分别是从 \(|c|\) 选取以上两种素的完整素幂之积，符号由奇次根确定。比值即为第三式。若 \(r\mid d/e\)，则模 \(r\) 的 \(-x/y\) 阶为 \(p\)，故 \(r\equiv1\bmod p\)。第一情形的 Furtwängler 第一定理给每个 \(r\mid c\) 都有 \(r^{p-1}\equiv1\bmod p^2\)。二式合并便得到 \(r\equiv1\bmod p^2\)。[Furtwängler 定理及其互反证明](https://staff.math.su.se/shapiro/ProblemSolving/13%20Lectures%20on%20Fermat%27s%20Last%20Theorem.pdf#page=97)

**最小原点的严格限制。** 设 \(N>1\)。若 \(d\) 是整数 \(p\) 次幂，除去 (1) 中这个幂后得到另一个本原第一情形解 \(x^p+y^p=Z_0^p\)，其中 \(p\nmid Z_0\)，因为 \(x+y\not\equiv0\bmod p\)。原高度 \(H=\max(|a|,|b|,|c|)\ge2\)，新高度至多 \(2^{1/p}H^{1/N}<H\)。故在最小原点，对每一对原坐标定义 \(g_{ab}\) 为其最大共同幂指数的奇部，即 \(|a|,|b|\) 全体素赋值之最大公约数的奇部。三坐标绝对值均大于一，因为两个不同正整数的非零 \(p\) 次幂之差不可能为一。于是
\[
         {\rm rad}(g_{ab})\mid c,\qquad
         v_\ell(g_{ab})<p\text{ 对每一素数 }\ell .                    \tag{2}
\]
事实上分别取 \(N=\ell\) 与 \(N=\ell^p\)。若 \(\ell\nmid c\)，前者给 \(d=1\)；后者无论支撑如何都给 \(p\) 次幂。特别 \(p\nmid g_{ab}\)，三个边对的 \(g\) 两两互素。式 (2) 的第一项已见前稿 §8；第二项给每个共同素指数的重数上界。

## 2. 奇根何时仍在原域满足库莫尔条件

若 \(N\) 中每个 \(r\equiv1\bmod p^2\) 的重数都是 \(p\) 的倍数，(1) 给出正整数 \(\Phi_p(x,-y)\) 为 \(p\) 次幂。这条充分条件涵盖 \(N\le 2p^2\)，也涵盖任意大而没有这类素因子的 \(N\)。更精确地，只需对 \(r\mid d/e\) 检查这个重数，并且这是充要的。因为 \(\Phi_p(x,-y)\) 是 \((x+\zeta_py)\) 的范数，而所有共轭理想两两互素，\((x+\zeta_py)\) 本身是 \(p\) 次理想幂。互素性来自两共轭的差，唯一可能的公素在 \(p\) 上，已由 \(p\nmid x+y\) 排除。

\(e\) 中各素因子整除 \(c\)，故 \(e^{p-1}\equiv1\bmod p^2\)。再用 \(e(x+y)=U^p\) 得 \((x+y)^{p-1}\equiv1\bmod p^2\)。这样，适用上述重数条件时，\((x,y)\) 满足 Granville–Monagan 的完整 \(H_p\) 条件，\(-y/x\bmod p\) 属于 \(H_p^*\)。同一论证对所有 \(s\mid N\) 可分别用于 \(x^s,y^s\) 和剩余指数 \(N/s\)。这些原域结论只使用这一个有序整数对，对开根后其他坐标排列的全局理想条件需另证。[Granville–Monagan 原定义，第 332–333 页](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=4)

例如设 \(a=x^{3^j},b=y^{3^j},a\equiv b\bmod p\)。则 \(x\equiv y\bmod p\)，且 \(v_p(a-b)=v_p(x-y)\)。确实，\(-y/x\) 的阶为 \(2\cdot3^w\)，\(0\le w\le j\)。若 \(w>0\)，取中间的 \(s=3^{w-1}\)，该 \(H_p^*\) 元的阶正好是六，与 Granville–Monagan 引理 13 矛盾。剩下 \(w=0\)，所给赋值由 \(p\ne3\) 得到。此处沿用经典引理的大指数范围，较小指数由已发表的第一情形有限结果覆盖。[经典小阶引理的适用范围](FIRST_CASE_CYCLIC_CUBIC_UNITS.md)

## 3. 一百个浅乘数给出同一原整数的素因子

**定理 2【本稿推导及有限证书】。** 设 \(k\in\{6,12,\ldots,600\}\)，\(q=kp+1\) 为素数，\(p\nmid k\)。于每个假想原点，\(a^p/b^p\bmod q\) 恰为本原三次单位根。因此所有这样的 \(q\) 同时整除同一个整数
\[
            a^{2p}+a^pb^p+b^{2p}=(a^{2p}+b^{2p}+c^{2p})/2.           \tag{3}
\]
若 \(a=x^N,\ b=y^N\)，则必有 \(v_3(N)<v_3(k)\)。若奇素 \(\ell\mid c,\ (\ell,3k)=1\)，且 \(a,b\) 都为 \(\ell\) 次幂，则还必须有
\[
                              \ell^k\equiv1\bmod q.                   \tag{4}
\]

由 Furtwängler 定理和 \(q^{p-1}\equiv1-kp\bmod p^2\)，\(q\nmid abc\)。令 \(H=(\mathbb F_q^\times)^p=\mu_k\)。则 \(\alpha=(a/b)^p,\ \beta=(-c/b)^p=1+\alpha\) 均在 \(H\)。在复数中，单位根满足 \(1+\alpha=\beta\) 的解恰是两个本原三次根 \(\alpha\)，且 \(\beta=-\alpha^2\)。在 \(K=\mathbb Q(\zeta_k)\) 枚举非零的 \(1+\zeta_k^i-\zeta_k^j\) 并分解其绝对范数。若有限域等式未由一项复等式约化而来，则 \(q\) 必整除所枚举的范数之一。这是因为可固定任一 \(q\) 上素，将 \(\mu_k(K)\) 双射到 \(H\)。从全部非零范数的素因子中保留 \(q=kp+1,\ p\ge7,\ p\nmid k,\ p,q\) 均素，得到不同的 \(p\) 共 \(1006\) 个。最大者为 \(75648057205565332917833\)，且逐个严格检验 \(2^{p-1}\not\equiv1\bmod p^2\)，均由 Wieferich 必要条件排除。故实际 \(\alpha\) 确有精确阶三，(3) 成立。程序按 \((i,j)\) 的 Galois 轨道去重，逐个验证完整分解的乘积及每个素因子的素性。对任意其他 \(3\mid k\)，同理只要 \(q>3^{\varphi(k)}\)，绝对范数上界已经足够。

若 \(\alpha=(x^p/y^p)^N\)，其阶三须整除 \(k/(k,N)\)，即得 \(v_3(N)<v_3(k)\)。在 (4) 的情形置 \(u=(x/y)^p\)，则 \(u^\ell=\alpha\)。由于 \((k,\ell)=1\)，\(u\) 本身是本原三次根，\(1+u=-u^2\in H\)。又 \(p\ne\ell\)，\(\ell\mid c\) 及 \(x^{\ell p}+y^{\ell p}\equiv0\bmod\ell\) 给 \(\ell\mid x^p+y^p\)。使用 (1) 的 \(d=\ell\) 后知道 \(\ell(1+u)\in H\)，故 \(\ell\in H\)。特别，当 \(q=6p+1\) 为素数时，最小原点中三个 \(g\) 均不能被三整除，而它们的每个奇素因子都必须在模 \(q\) 为六次单位根。[完整范数与 606 组带符号赋值的复算](verify_first_case_odd_rational_root_descent.py)

## 4. 固定系数与增长窗口的外部排除

在 \(N=\ell,\ \ell\mid c,\ p\ne\ell\) 的分支，(1) 给 \(\ell(x^p+y^p)=Z^p,\ \ell\mid Z\)，于是
\[
                    x^p+y^p+\ell^{p-1}(-Z/\ell)^p=0.
\]
Serre 的广义费马定理对 \(p\ge11,\ p\ne\ell\) 及
\[
           \ell\in\{3,5,7,11,13,17,19,23,29,53,59\}
\]
排除所有 \(x^p+y^p+\ell^\alpha z^p=0,\ xyz\ne0,\ \alpha\ge0\)。取 \(\alpha=p-1\) 就排除了这十一种带系数后继。结合 (2)，若使用这一外部输入，则最小第一情形整数点没有任何一对坐标同时是这十一种度数的幂。Serre 的结论使用椭圆曲线模性及降层，它在这里作为独立参照。前三节的纯圆分论证尚容许未知指数缺少适用的浅素，或各对 \(g\) 全为一；这些分支仍需新的全局论证。[Serre 的原论证英译，§4](https://aghitza.github.io/publications/translation-serre-duke.pdf) · [Hellegouarch，定理 6.7.2 的无条件陈述](https://math.berkeley.edu/~avizeff/Fermat/Hellegouarch-Schneps.pdf#page=347)

Kraus 对任一奇素 \(\ell\) 不形如 \(2^n\pm1\) 给出了全部 \(\alpha\) 的一致排除条件
\[
                  p>\left(1+\sqrt{(\ell+1)/2}\right)^{(\ell+11)/6}.
\]
右侧的对数渐近于 \(\ell\log\ell/12\)。因此对任意 \(0<\epsilon<12\)，在充分大的最小原点，各个 \(g\) 在 \(\ell\le(12-\epsilon)\log p/\log\log p\) 内的素因子只能是 Fermat 或 Mersenne 素数。特别，若非此两类的奇素 \(\ell\mid c\) 位于一般 Lerch 窗口，则在此附加的模性输入下，前稿 §10 的二择一强制取非有理根分支，给所述底域上的 \(\ell-1\) 个不分歧方向。[Kraus 1997，推论 2，页 1141–1142](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/FEF2CCCEC964C8D0AAD3EE8F40875A4D/S0008414X00034258a.pdf#page=4)

## 5. 系数 \(31\) 的所有中间深度受同一个二次字符限制

Siksek 定理 10 针对 \(3\le\ell<100\) 的奇素、\(p\ge5\) 素、\(0<\alpha<p\) 及两两互素的非零坐标，排除了所有带系数解，唯一待处理的 \(\ell=31\) 所附的 Frey 曲线满足 \(E[p]\simeq F[p]\)，其中 \(F\) 为固定的 Cremona 曲线 \(62\mathrm A1\)。因此在 (2) 中，对 \(3\le\ell<100\) 只有 \(31\) 还可能整除 \(g\)。下面额外比较同一原点自己的不同后继。[Siksek，式 (8)–(10)、定理 10](https://samirsiksek.github.io/siksek.github.io/papers/ihpnotes7.pdf#page=12)

**推论【本稿推导，使用上述模性定理】。** 设 \(p>31\)，且 \(31^e\parallel g_{ab},\ e\ge1\)。则 \(1,\dots,e\) 均为模 \(p\) 的二次剩余。特别，\(p\equiv3,5\bmod 8\) 时 \(e\le1\)。

由 (2)，\(31\mid c,\ e<p\)。对每一 \(1\le j\le e\)，将两坐标开出带符号的 \(31^j\) 次根 \(x_j,y_j\)。模 \(31\) 的 \(31^j\) 次幂是恒等映射，故 \(31\mid x_j^p+y_j^p\)，第 (1) 式的完整系数恰为 \(31^j\)。得到原始方程
\[
                x_j^p+y_j^p+31^{p-j}z_j^p=0,\qquad z_j=-Z_j/31 .
\]
三坐标两两互素，且 \(31\nmid x_jy_j\)。Siksek 的归一模型 \(E_j\) 在 \(2,31\) 都乘法约化，其极小判别式绝对值为
\[
             2^{-8}31^{2(p-j)}|x_j y_j z_j|^{2p}.
\]
所以在 \(2\) 的赋值为 \(-8\bmod p\)，在 \(31\) 的赋值为 \(-2j\bmod p\)，均非零。对每个 \(j\) 固定一个全局同构 \(E_1[p]\simeq E_j[p]\)，其存在性来自与同一个 \(F[p]\) 的同构。

对乘法约化素 \(v\ne p\)，当两条曲线的极小判别式赋值 \(d_1,d_j\) 都是 \(p\) 单位时，这一同构关于 Weil 配对的行列式平方类等于 \(d_j/d_1\)。事实上在共同的非分歧二次局部扩张上取 Tate 模型，选取同一根 \(\zeta_p\) 的标准配对基。同一个驯惯性元素的矩阵在两组基下都是上三角幺幂矩阵，右上角分别为 \(d_1,d_j\) 乘同一个非零标量。共轭这两个非平凡矩阵的同构也上三角；若对角为 \(u,w\)，则 \(u d_1=w d_j\)，故行列式平方类为 \(d_j/d_1\)。因为全局同构已固定，这个平方类在 \(2\) 与 \(31\) 必须相同。前者等于一，后者等于 \(j\)，得证。这比较的是整数根塔全部中间层；单取 \(j=1\) 的同构无法给出该限制。[Tate 曲线的辛型判据及证明](https://www.claymath.org/library/proceedings/cmip08c.pdf#page=94)
