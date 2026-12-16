# 两侧字符的二阶提升与不分歧类群的共轭作用

取 \(p\ge11\)，沿用[有理 \(p\) 的范数判据](FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md)的第二情形记号，假设 \(v_p(c)=3\)。令 \(k=Q_1\)，\(\langle\sigma\rangle=\operatorname{Gal}(k/\mathbf Q)\)，\(S=S_a\sqcup S_b\) 仅含两侧有效导子素，\(m=|S|\ge2\)。写 \(\mathcal M=\prod_{q\in S}q\mathcal O_k\)。本稿从这组原素构造一座在 \(\mathbf Q\) 上正规、在 \(k\) 上阿贝尔的域。在将两侧的温和惯性提升至 \(p^2\) 后，它给出一个能确定共轭模结构的不分歧扩张。末节确定同一射线类域所给的整个指数至多 \(p^2\) 的商。

## 1. 取迹为零的射线字符

在 \(q\) 上方选一处，令 \(\ell_{q,r}(u)=[\sigma^ru]_q,\ 0\le r<p\)。用剩余单位对应其整数提升所生主理想的约定。记
\[
 \Theta_D=\sum_{q\in S_D}w_q\sum_{r=0}^{p-1}r\ell_{q,r},\qquad
 \Theta=\Theta_a+\Theta_b,\qquad
 T=\sigma-1,\quad N_\sigma=1+\sigma+\cdots+\sigma^{p-1}.
\]
以 \((\sigma\Theta)(u)=\Theta(\sigma u)\) 规定字符上的作用。所有 \(q\) 在 \(k\) 分裂。逐个循环移位给
\[
 T\Theta=-\operatorname{res}_k\bigl((p-1)(\chi_a+\chi_b)/2\bigr)\ne0,
 \qquad T^2\Theta=0.                                                  \tag{1}
\]
此处的限制是从有理绝对 Galois 群限制到 \(k\) 的绝对 Galois 群。有理字符在完全分裂的各位置有相同系数。等式从当地提升到射线字符时用到 \(\mathrm{Cl}(k)\{p\}=0\)。

原素上的单位 \(U\) 满足 \(\sum_{q\in S_a}w_q[U]_q=T_a\ne0\)，在 \(S_b\) 的和为 \(-T_a\)。两侧都存在 \([U]_q\ne0\) 的有效素。由[原根字符稿式 (14)–(18)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)，\(\Theta\) 有一条 \(\mathbf Z/p^2\) 值的射线提升 \(\phi_0\)，可取在 \(k\) 的唯一 \(p\) 素 \(\mathfrak p=(b_0)\) 分裂。该证明可直接以这里的 \(S\) 为模。确实，全部这些素的单位模 \(p\) 公共核为 \(\langle[\varepsilon]\rangle\)，其中 \(\varepsilon=p/b_0^p\)；任一上述有效素已达到秩 \(p-2\)。把 \(\Theta\) 的各当地系数提升到模 \(p^2\) 后，其在 \(\varepsilon\) 上须消去的末位为 \(T_a+T_b=0\)。用模 \(p\) 局部字符乘 \(p\) 可校正其余单位。又 \(\Theta_a(\mathfrak p)=-T_a\ne0\)，可用 \(p\Theta_a\) 把提升在 \(\mathfrak p\) 的末位调成零。这里从 \(\mathbf F_p\) 到 \(\mathbf Z/p^2\) 的嵌入写作乘 \(p\)。

还能在同一模数、同一 \(p\) 处分裂条件下，取阶 \(p^2\) 的字符 \(\phi\) 使
\[
     N_\sigma\phi=0,\qquad
     T\bar\phi=T\Theta,\qquad T^2\bar\phi=0,\qquad
                  \bar\phi=\phi\bmod p .                              \tag{2}
\]
证明如下。在一个 \(q\) 的 \(p\) 个位置，用相同的模 \(p^2\) 对数标定 \(\phi_0\)，写系数为 \(d_{q,r}\)，则 \(d_{q,r}\equiv w_qr\bmod p\)。\(N_\sigma\phi_0\) 的系数在每个轨道恒为 \(\sum_r d_{q,r}\)，且被 \(p\) 整除。因此它是一个有理模 \(p\) 字符 \(\nu\) 的限制，取值嵌入模 \(p^2\)。事实上可在各 \((\mathbf Z/q)^\times\) 独立取所需常数系数，组成有理 Dirichlet 字符；限制后局部系数相同，二者差为普通类群的 \(p\) 字符，故为零。各 \(p^2\mid q-1\)，所以 \(\nu\) 有同支撑内的有理模 \(p^2\) 提升 \(\widehat\nu\)。用 \(\phi_0-\operatorname{res}_k\widehat\nu\) 消去迹，因为有理字符的迹等于其 \(p\) 倍。此时模 \(p\) 的变化为有理字符，故不改 (1)。而 \(\nu(p)=0\)，因为 \(p\) 在每个 \(q\) 都是 \(p\) 次剩余。在 \(\mathfrak p\) 至多还要修正模 \(p^2\) 的末位；加适当倍数的 \(p\Theta_a\) 即可。其迹为零，因为每个轨道上 \(\sum r=0\bmod p\)。这就证明 (2)。允许变更的是模 \(p\) 字符的有理部分，\(T\bar\phi\) 及非零性已指定。

## 2. 一座最大类的 \(p\) 扩张

取 \(\phi\) 在 \(k\) 上的循环域及其全部有理共轭的合成域 \(H\)。记 \(\mathcal O=\mathbf Z_p[\zeta_p]\)，\(\pi=\zeta_p-1\)。则
\[
 \langle\sigma^i\phi\rangle_i\simeq\mathcal O/(\pi^{p+1}),\qquad
 [H:\mathbf Q]=p^{p+2},\qquad H^{\mathrm{ab}}=k K_{\chi_a+\chi_b} .  \tag{3}
\]
第一式是模的同构，其中 \(\sigma\) 作用为乘 \(\zeta_p\)；最后的记号指 \(H\) 的最大有理阿贝尔子域。

因为 \(N_\sigma\phi=0\)，循环模通过 \(\mathbf Z_p[\langle\sigma\rangle]/(N_\sigma)=\mathcal O\) 作用，\(T\) 对应 \(\pi\)。嵌入模 \(p^2\) 后 \(p\phi\) 就是 \(\bar\phi\)，故 \(pT\phi\ne0,\ pT^2\phi=0\)。离散赋值环中 \(p\) 等于一个单位乘 \(\pi^{p-1}\)，所以 \(\phi\) 的确切零化理想为 \((\pi^{p+1})\)。其对偶 \(A=\operatorname{Gal}(H/k)\) 有相同的循环模长度。具体地，对偶的 \(T^j\) 与原模上 \((\sigma^{-1}-1)^j\) 配对，二者与 \(T^j\) 仅差可逆因子。于是 \(A/TA\) 阶为 \(p\)，它是循环 \(\mathcal O\) 模，长度亦为 \(p+1\)。

各共轭字符在 \(\mathfrak p\) 分裂，故 \(p\) 的分解群将 \(\operatorname{Gal}(H/\mathbf Q)\to\operatorname{Gal}(k/\mathbf Q)\) 分裂，整群为 \(A\rtimes C_p\)。其交换子群为 \(TA\)，后继的下中心列为 \(T^2A,T^3A,\ldots\)，幂零类恰为 \(p+1\)，等于这个群的最大可能值。唯一的非零不变字符线由 \(pT\phi\) 生成，经 (1) 对应 \(\operatorname{res}_k(\chi_a+\chi_b)\)。因此最大有理阿贝尔子域正是 (3) 所列的双循环域。\(H/k\) 在 \(S\) 外不分歧，\(q\in S\) 的惯性阶为 \(p^2\)。确实，\(\bar\phi\) 在同一轨道的系数为 \(w_q r\) 加常数，至少一处非零；取全部共轭后每个上方位置都有阶 \(p^2\) 的惯性像。上界来自温和惯性为循环群且 \(A\) 的指数为 \(p^2\)。

## 3. 次数 \(p^3\) 的有理阿贝尔底域

取 \(x,y\in\mathbf F_p^\times,\ \eta=x\chi_a+y\chi_b\)。取一条有理阶 \(p^2\) 字符 \(\widehat\eta\) 提升 \(\eta\)，只在 \(S\) 分歧，并置 \(L=kK_{\widehat\eta}\)。其次数为 \(p^3\)，每颗 \(q\in S\) 的惯性阶为 \(p^2\)，且 \(K_{\widehat\eta}\) 在 \(p\) 分裂。最后一项用两侧各自的[有理开根读数 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)。确实对每个 \(q\) 取 \(\beta_q^p=p\bmod q\)，则 \(\widehat\eta(p)/p\) 是 \(\sum_{q\in S_D} w_q[\beta_q]_q\) 的线性组合，每侧和均为零。

**定理。** \(LH/L\) 在全部有限素不分歧，在 \(p\) 的全部上素完全分裂。其字符群是由 \(\phi|_L\) 生成的循环 \(\mathcal O\) 模，给出
\[
 \begin{array}{c|c|c}
  &\text{字符模}&\operatorname{Gal}(LH/L)\text{ 的阿贝尔群型}\\ \hline
 x=y &\mathcal O/(\pi^{p})& C_{p^2}\times C_p^{\,p-2}\\
 x\ne y&\mathcal O/(\pi^{p+1})& C_{p^2}^{\,2}\times C_p^{\,p-3}.
 \end{array}                                                         \tag{4}
\]
在 \(q\in S\)，\(LH/k\) 阿贝尔且指数至多 \(p^2\)，其温和惯性为循环群。\(L/k\) 在这些位置已取得全部 \(p^2\) 惯性，故 \(LH/L\) 不再分歧。其他有限素及实位的性质由 \(H/k\) 的分歧与分裂直接得到。\(L/\mathbf Q\) 阿贝尔，故 \(L\cap H\subset H^{\mathrm{ab}}\)。\(K_{\widehat\eta}\) 的唯一 \(p\) 次子域为 \(K_\eta\)，且温和部分与 \(k\) 线性无交。因此在 \(x=y\) 时交域为 \(kK_{\chi_a+\chi_b}\)，在 \(x\ne y\) 时为 \(k\)。限制 (3) 的字符模，在第一种情形恰除去唯一的不变阶 \(p\) 子模，在第二种情形核为零。最后用 \(p\mathcal O=(\pi^{p-1})\) 计算初等因子，即得 (4)。

于是 (4) 是 \(\operatorname{Cl}(\mathcal O_L[1/p])\) 的显式商，秩为 \(p-1\)。每行模的不变子群都只有一条阶 \(p\) 的线。非对角行的不变线来自有理字符 \(\chi_a+\chi_b\)；对角行的不变线由 \(\bar\phi|_L\) 生成。后一字符若来自有理域，则 \(\bar\phi\) 在 \(k\) 上与某有理字符的差必经过 \(L/k\)，也会为 \(\sigma\) 固定，与 (1) 矛盾。这确定了哪条线属于有理亏格域。特别地，阶 \(p^2\) 的字符本身随 \(\sigma\) 改变，前稿对中心不分歧字符的上界不能用来排除 (4)。

## 4. 整个指数 \(p^2\) 射线商和 \(p\) 的上素

令 \(X=\mathrm{Cl}_{\mathcal M}(k)/p^2\mathrm{Cl}_{\mathcal M}(k)\)，\(P=[(b_0)]\in X\)，\(d=pm-p+1\)。则
\[
 X\simeq C_{p^2}^{\,d}\times C_p,\qquad
 \operatorname{ord}_X(P)=
 \begin{cases}
 p & p^{(q-1)/p^2}=1\bmod q\quad\text{对全部 }q\in S,\\
 p^2 & \text{存在一颗 }q\in S\text{ 不满足此式}.
 \end{cases}                                                         \tag{5}
\]
这里 \(P\notin pX\)，由 \(\Theta_a(P)=-T_a\ne0\) 可见。

为求 \(X\)，用普通类群的 \(p\) 部为零，将射线正合列写成 \(mp\) 个模 \(p^2\) 的局部循环群除以单位像。记 \(E=\mathcal O_k^\times,\ \gamma=\sigma b_0/b_0\)。\(\gamma\) 的共轭生成 \(E\) 的一个指数素于 \(p\) 的子群。在 \(E/E^p\) 上联合局部像的秩为 \(p-2\)，核为 \(\langle[\varepsilon]\rangle\)。升到 \(E/E^{p^2}\) 后，任何一颗 \([U]_q\ne0\) 的有效素已把局部核限制到 \(\langle[\varepsilon^p]\rangle\)；其余位置也杀掉该元素。这些事实及单素的整初等因子在[单位剩余公式 (15)、(16)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)中逐项证明。故单位像的初等因子为 \(C_{p^2}^{p-2}\times C_p\)，在自由局部群里取 Smith 形，得到 (5) 第一式。

\(pP=[(p)]\)。该等式来自 \((b_0)^p=(p)\)。若 \(pP=0\)，则 \(p\) 在各位置模当地 \(p^2\) 次幂同时等于一个全局单位 \(u\)。在模 \(p\) 的剩余幂类中 \(p\) 处处为零，所以 \(u=\varepsilon^t v^p\)，\(v\in E,\ t\in\mathbf F_p\)，指数取任意整数代表。置 \(k_q=[\beta_q]_q\)；因各 \(q\equiv1\bmod p^2\)，这与根的选择无关。在 \(q\) 的位置 \(r\)，记 \(B_{q,r}=[\sigma^r b_0]_q\)。对上述等式开一次当地根，得到
\[
              [\sigma^r v]_q=(1-t)k_q+tB_{q,r}.
\]
对两边取 \(\Theta_a\)。左边是零，每个常数轨道亦为零，而 \(B\) 给 \(-T_a\ne0\)，故 \(t=0\)。向量 \((k_q)_q\) 因而属于 \(E/E^p\) 的局部像，且每个轨道上恒定。这个像由 \(\gamma\) 的共轭循环生成，维数 \(p-2\)，其不变子空间恰一维。\(U\) 的像在每个轨道恒定且在一处非零，故必有 \(k_q=s[U]_q\)，同一个 \(s\in\mathbf F_p\) 适用于所有 \(q\)。对 \(S_a\) 用原重数求和，左边由有理 \(p\) 的开根式为零，右边是 \(sT_a\)，故 \(s=0\)。这就证明 \(p\) 在每个 \(q\) 都为 \(p^2\) 次剩余。反向直接取单位一。结合 \(P\notin pX\) 即得 (5)。

令 \(J/k\) 是 \(X/\langle P\rangle\) 对应的类域。它包含 §3 的 \(L\)，相对扩张 \(J/L\) 不分歧，\(p\) 的上素全部分裂。给定 \(L\) 后，\(J\) 正是满足这些条件、并且在 \(k\) 上阿贝尔且指数至多 \(p^2\) 的最大扩张。确实任何这种扩张在 \(k\) 上只可能在 \(S\) 温和分歧，在 \(\mathfrak p\) 分裂，故导子整除 \(\mathcal M\)。反过来，\(L/k\) 在所有 \(q\in S\) 已有 \(p^2\) 惯性，所以加入 \(J\) 不再分歧。[射线类域的存在及导子，Milne 第 V 章](https://www.jmilne.org/math/CourseNotes/cft.html)
\[
 \operatorname{Gal}(J/L)\simeq
 \begin{cases}
 C_{p^2}^{\,d-1}&\operatorname{ord}_X(P)=p,\\
 C_{p^2}^{\,d-2}\times C_p&\operatorname{ord}_X(P)=p^2 .
 \end{cases}                                                         \tag{6}
\]
在第一行，阶 \(p\) 而不属于 \(pX\) 的元素在唯一短因子上的投影非零；在第二行，一个阶 \(p^2\) 的元素生成可拆的长因子。从 \(X/\langle P\rangle\) 再映满 \(\operatorname{Gal}(L/k)=C_{p^2}\)，可选一个阶 \(p^2\) 的原像拆出这一个长因子。这给 (6)。它同时界定了该做法在固定 \(k\)、固定导子和指数下所能给出的全部类群商。

## 5. 两颗实际素的算例

取 \(p=11\)。下列数独立检验构造用到的局部条件。对每个素 \(q\) 选模 \(q\) 的本原根 \(g\)，设 \(\xi_2=g^{(q-1)/121},\ z=\xi_2^{11}\)。用 \(b_i=\prod_{\delta\in\Delta}(1-\xi_2^{(1+p)^i\delta})\bmod q\) 计算，其中 \(\Delta\) 是模 \(p^2\) 的 Teichmüller 子群。

| \(q\) | \(g\) | \(z\) | \(b_0\) | \(U\bmod q\) | \([U]_q\) | 选取重数 |
|---:|---:|---:|---:|---:|---:|---:|
| 182711 | 7 | 38484 | 101894 | 108394 | 4 | 1 |
| 429551 | 13 | 208631 | 387780 | 195810 | 8 | 5 |

两素均有 \(v_{11}(q-1)=2\) 且 \(11^{(q-1)/121}=1\bmod q\)，两个加权读数是 \(4,-4\bmod11\)。故 §1 的提升、单位秩及开根消失条件在这两个实际导子上成立。独立取它们的有理字符后，(4) 给出次数 \(11^3\) 的底域上的两个不分歧商，(6) 第一行给 \(C_{121}^{11}\)。此处只构造字符与数域，没有给两颗素指定费马坐标。程序还在 \(p=5\) 的独立实例上检查了 (5) 的两种阶数，以及局部单位矩阵的初等因子。[有限域、群环与射线商复算](verify_fermat_wild_norms.py)
