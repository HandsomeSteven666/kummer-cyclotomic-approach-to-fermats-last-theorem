# 第一情形首分母在全部承载频率上的字符和

**定理【本稿推导】。** 设 \(t\in\mathbf F_p^\times\) 的阶为 \(D>2\)，\(p>2n\)，\((D,n)=1\)，\(n>1\)。设 \(1\le b<n\) 中与 \(n\) 互素的代表覆盖模 \(D\) 的全部剩余类。取唯一满足 \(X^n=t^{-1}\) 的 \(X\in\mu_D\)。对 \(U_n=(\mathbf Z/n)^\times\) 的任一 \(\overline{\mathbf F}_p\) 值字符 \(\chi\)，令 \(e\) 为其阶，\(B\) 为单位代表 \(1\le j<n\) 在单个模 \(D\) 剩余类中的最大个数。若 \(e=1\)，或
\[
                    p^{\operatorname{ord}_e(p)}>B^{\varphi(e)},       \tag{1}
\]
则 \(W_j=X^j\chi(j)\) 不能同时满足首分母的普通行和全部低分母分配行。在非单位下标处令 \(W_j=0\)。特别地，所有二次字符均被排除。轨道中只用到 \(t,t^{-1}\)，其他四个坐标的阶可以任意。可以用 \(B\le\lceil(n-1)/D\rceil\) 检验 (1)。

## 1. 普通行和复数提升

固定 \(b\in U_n\) 的标准代表，写 \(j\equiv bs\bmod n,\ 1\le s<n\)。普通行的指数为 \(\alpha=b+(j-bs)/n\)，故 \(t^\alpha W_j=t^b\chi(b)\chi(s)X^{bs}\)。令
\[
                  S_n(Z)=\sum_{1\le j<n,\ (j,n)=1}\chi(j)Z^j .
\]
普通行即 \(S_n(X^b)=0\)。覆盖假设和 \(\operatorname{ord}(X)=D\) 给出全部 \(D\) 个零点。因此 \(Z^D-1\) 整除 \(S_n(Z)\)，也即每个模 \(D\) 剩余类内的字符和在剩余域中为零。平凡字符由 \(S_n(1)=\varphi(n)\ne0\bmod p\) 直接排除。[普通行与低分母恒等式的来源，Granville–Monagan，定理 4](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf)

以下令 \(e>1\)。因 \(e\mid\varphi(n)<p\)，可在 \(\mathbf Z[\zeta_e]\) 中取与指定模 \(p\) 字符相容的提升 \(\widehat\chi\)。每个分组和 \(A\) 属于指定的 \(p\) 上素理想，其剩余次数为 \(f=\operatorname{ord}_e(p)\)。若 \(A\ne0\)，则 \(p^f\mid |N(A)|\)，而每个复嵌入下 \(|A|\le B\)。由 (1) 得 \(A=0\)。当 \(f=\varphi(e)\) 时，(1) 由 \(B<p\) 自动成立。对于 \(e=2\)，也可直接指出每个分组是绝对值小于 \(p\) 的整数。于是提升后的 \(S_n\) 在全部复 \(D\) 次单位根处也消失。下文继续记复字符为 \(\chi\)。

覆盖的一个充分条件是 \(\varphi(n)>D\,2^{\omega(n)}\)。固定模 \(D\) 剩余类，在区间 \(1\le b\le n\) 内用 Möbius 包含排除计数。对每个平方自由除数 \(v\mid n\)，由于 \((v,D)=1\)，数 \(v\mid b\) 恰占 \(n/(vD)\) 加上绝对值小于一的误差。因此计数与 \(\varphi(n)/D\) 相差不到 \(2^{\omega(n)}\)。端点 \(n\) 不是单位。

## 2. 相反奇偶性的全部谱分量

令 \(m>1\) 为 \(\chi\) 的导子，\(\psi\) 为相应本原字符。在非单位处各个 Dirichlet 字符按其各自模数补零。令 \(A=\{q\mid n:q\text{ 为素数},\ q\nmid m\}\)。在复数域上设
\[
 \Theta_c(Z)=\sum_{j\ge1}\chi_c(j)Z^j
    =\frac{\sum_{j=1}^c\chi_c(j)Z^j}{1-Z^c}\quad(c=m,n),
 \qquad
 P=\prod_{q\in A}(1-\psi(q)[q])\in\mathbf C[U_D],
\]
其中 \(\chi_m=\psi,\ \chi_n=\chi\)。对正整数 \(q\)，以 \(U_qF(Z)=F(Z^q)\) 表示有理函数的代入算子。用包含排除扣掉 \(q\mid j\) 的项，得有理函数恒等式 \(\Theta_n=\prod_{q\in A}(1-\psi(q)U_q)\Theta_m\)。限制到 \(\mu_D\setminus\{1\}\) 后，代入才只依赖 \(q\bmod D\)，即为群环算子 \([q]\)。此处 \((n,D)=1\) 保证分母非零，第 1 节给出 \(P\Theta_m=0\)。

写 \(\epsilon=\psi(-1)\)。对任意 \(U_D\) 的复字符 \(\eta\)，记 \(P(\eta)=\prod_{q\in A}(1-\psi(q)\eta(q))\)。我们证明
\[
                  P(\eta)=0\quad\text{若 }\eta(-1)=-\epsilon.        \tag{2}
\]
先设 \(\eta\) 非平凡，其导子为 \(h\mid D,\ h>1\)。用同一字母表示导子 \(h\) 的本原字符，取本原 \(h\) 次根 \(\zeta\)。对 \(\Theta_n(\zeta^a)=0\) 乘上 \(\overline{\eta(a)}\) 再对 \(a\in U_h\) 相加。变量替换 \(a\mapsto aq\) 给出
\[
  0=P(\eta)\sum_{a\in U_h}\overline{\eta(a)}\Theta_m(\zeta^a)
   =P(\eta)\tau(\overline\eta)L(0,\psi\eta).
\]
最后一式可先取半径 \(r<1\) 展开 \(\Theta_m(r\zeta^a)\)，用本原 Gauss 和公式，再令 \(r\uparrow1\)。非平凡周期字符 \(\lambda\) 的 Abel 极限为 \(-\sum_{j=1}^{c}j\lambda(j)/c=L(0,\lambda)\)，这里 \(c\) 是其模数。由于 \((m,h)=1\)，\(\psi\eta\) 本原且为奇字符，其 \(L(0)\ne0\)。这是 Dirichlet 在 \(1\) 的非消失及函数方程的直接推论。本原 Gauss 和也非零。[NIST 的 Dirichlet 函数方程](https://dlmf.nist.gov/25.15) · [Mathlib 的本原字符非消失定理](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/LSeries/Nonvanishing.html)

若 \(\eta=1\) 满足 (2) 的奇偶性，则 \(\psi\) 为奇字符。任取素数 \(r\mid D\)，对全部原始 \(r\) 次根相加。由于每个 \(q\in A\) 置换这些根，
\[
  0=P(1)\sum_{\operatorname{ord} y=r}\Theta_m(y)
    =P(1)(r\psi(r)-1)L(0,\psi).
\]
确实，对全部 \(r\) 次根取和会筛出 \(r\) 的倍数，给 \(r\psi(r)L(0,\psi)\)，再减去 \(\Theta_m(1)=L(0,\psi)\)。这里 \(r\psi(r)-1\ne0\)。这也涵盖 \(2\mid D\) 时取 \(r=2\)，从而完成 (2)。

## 3. 从谱消失取出一个实际分配行

由有限交换群的字符分解，(2) 等价于
\[
                           (1-\epsilon[-1])P=0 .
\]
在恒等群元 \([1]\) 处取系数。空子集的贡献为一，因为 \(D>2\)。必有非空子集 \(A'\subset A\) 使 \(K=\prod_{q\in A'}q\equiv1\) 或 \(-1\bmod D\)。取 \(h=n/K\)，则 \(m\mid h\)。相应选 \(\rho=t\) 或 \(t^{-1}\)，使 \(\rho^K=t\)。由 \((K,D)=1\) 及 \(X^n=t^{-1}\)，有 \(\rho X^h=1\)。低分母恒等式在 \(j=1\) 上给
\[
     0=\sum_{k=0}^{K-1}\rho^k W_{1+kh}
      = X\,\frac{\varphi(n)}{\varphi(h)}\ne0\pmod p .
\]
第二个等号用到 \(U_n\to U_h\) 满射及 \(\chi\) 从 \(U_h\) 诱导。纤维大小不超过 \(n<p\)。这个系数同样适用于 \(n\) 有重素因子的情形。第 2 节若 \(A\) 为空，投影在 \([1]\) 处直接给出矛盾。合数 \(K\) 的分配式直接来自有限几何和，不要求中间除数的相应根在原轨道内。[合数比分配及精确导子条件](FIRST_CASE_COMPOSITE_DISTRIBUTION_AT_SIX_DISTINCT_COORDINATES.md)

## 4. 允许多个字符的商群

取 \(H\le U_n\)，设每个模 \(D\) 的剩余类 \(a\) 内的标准单位代表 \(b\) 映满 \(G=U_n/H\)。考虑 \(W_j=X^j\sum_{\chi\in\widehat G}c_\chi\chi(j)\)。对固定 \(a\)，普通行给
\[
             \sum_{\chi\in\widehat G}c_\chi\chi(b)S_{n,\chi}(X^a)=0 .
\]
由于遍历整个 \(G\)，且 \(p\nmid |G|\)，每一活跃分量均有 \(S_{n,\chi}(X^a)=0\)。同一 \(K\equiv\pm1\bmod D\) 给出的分配行在所有 \(U_h\) 纤维上成立，各自除以 \(X^j\) 后，未从 \(U_h\) 诱导的字符的纤维和为零，其余不同字符仍是 \(U_h\) 上不同的字符。因此对于这样的 \(K\)，从 \(U_h\) 诱导的字符全部有 \(c_\chi=0\)。对每个满足 (1) 的字符分别应用第 2、3 节，便将它单独剔除，其他字符的加入不影响结论。

具体地若 \(s\mid n,\ G=U_s\) 为归约商，\(\varphi(n)>D\varphi(s)\,2^{\#\{q\mid n:q\nmid s,\ q\text{ 为素数}\}}\) 保证上述同时覆盖。固定 \(b\bmod D\) 和一个模 \(s\) 的单位类，先用中国剩余定理，再对 \(q\mid n,q\nmid s\) 作包含排除，主项为 \(\varphi(n)/(D\varphi(s))\)，每个平方自由项误差绝对值小于一。这个推论只涉及指定商的字符展开；一般首败向量的完整 \(U_n\) 展开仍可包含不能这样解耦的分量。

## 5. 用不完全字符和强制商群覆盖

对任意商 \(G=U_n/H\) 写 \(v=|G|\)。一个不要求逐格枚举的充分条件是
\[
 \frac{\varphi(n)}D>
 2^{\omega(n)}\{1+(v-1)\sqrt n(1+\log n)\}.                       \tag{3}
\]
固定 \(a\bmod D,\ g\in G\)，用复字符正交性计数映至 \(g\) 的单位代表。计数乘以 \(v\) 后，平凡字符给出第 1 节的主项及误差。每个非平凡字符在同一剩余类内的和，其绝对值至多 \(2^{\omega(n)}\sqrt n(1+\log n)\)。为验证这个界，先按导子 \(c>1\) 写为本原字符，再对 \(q\mid n,\ q\nmid c\) 作包含排除。每个留下的和是本原字符在某个有限连续区间上的和乘以一个模为一的常数，因为除掉一个平方自由因子后步长 \(D\) 与 \(c\) 互素。用本原 Gauss 和展开，该区间和的绝对值不超过
\[
  \frac1{\sqrt c}\sum_{1\le r<c}\frac1{|\sin(\pi r/c)|}
     \le\sqrt c(1+\log c).
\]
后一式用 \(|\sin(\pi r/c)|\ge 2\min(r,c-r)/c\)。因而 (3) 使每个格子的计数严格为正。

**推论。** 固定 \(\delta>0,\ E\ge2\)。当 \(n\) 充分大、\(2<D\le n^{1/2-\delta}\) 且 \((n,D)=1\) 时，所有模 \(D\) 的剩余类都映满 \(U_n/U_n^E\)。确实，该商的大小至多 \(E^{\omega(n)+1}\)，因为每个奇素数幂给一个循环因子，二的幂至多给两个。由 \(\omega(n)!\le n\) 与 Stirling 公式，\(\omega(n)\le(1+o(1))\log n/\log\log n\)。又 \(\varphi(n)\ge n/2^{\omega(n)}\)，故 (3) 成立。特别取 \(E=2\)，整个二次字符线性包与共同核的交为零。

还有一个适用于最小非零费马商的增长结论。固定 \(0<\gamma<\delta<1/2\)。对于 \(n\to\infty\)、\(n\le(\ell_p-1)/2,\ 2<D\le n^{1/2-\delta},\ (D,n)=1\) 的非零首败向量，\(X^{-j}W_j\) 的乘法字符展开必含有一个阶大于 \(\gamma\log\log n\) 的字符。证明取 \(k=\lfloor\gamma\log\log n\rfloor\)、\(E=\operatorname{lcm}(1,\ldots,k)\)。素数定理的 Chebyshev 函数形式给出 \(\log E=(1+o(1))k\)，故上述商的大小至多 \(n^{\gamma+o(1)}\)；(3) 仍成立。若全部活跃字符阶至多 \(k\)，则都来自此商。Bourgain–Ford–Konyagin–Shparlinski 定理 1 给出 \(\ell_p\le(\log p)^{463/252+o(1)}\)，所以 \(\log p\) 最终超过 \(k\log n\)。于是每个这些阶都满足 (1)，第 4 节逐个消去全部活跃分量，矛盾。在固定 \(u\ge1,\ \omega(n)\le u\) 的序列上，同理取任意 \(0<\gamma<\delta/(u+1)\)，可将阶下界提高为 \(\gamma\log n\)。若 \(n\) 是奇素数幂，\(U_n\) 本身循环，允许任取 \(\gamma<\delta\)。以上为谱支撑必要条件，仍允许高阶分量承载首败。[最小非零费马商，定理 1](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf#page=3)

## 6. 素数分母

**素数分母的直接推论。** 设 \(n\ge5\) 是素数且 \(O(t)\) 有六个元素，故 \(D=\operatorname{ord}_p(t)>2\)。若 \(D\ge n-1\)，任何满足 \(X^n=1/t\) 的根都有阶至少 \(D\)，因而普通行的 \(X,\ldots,X^{n-1}\) 互异。单字符的 \(S_n(Z)/Z\) 为次数 \(n-2\)、常数项一的多项式，不能在这 \(n-1\) 点全为零。若 \(D<n-1\)，则 \((D,n)=1\)，且 \(1,\ldots,n-1\) 覆盖全部模 \(D\) 剩余类，故本稿定理适用于规范选取的 \(X\in\mu_D\)。特别地，任意这样的六元轨道与素数分母均排除平凡或二次单字符方向。对于任意阶的单字符，若 \(2D>n-1\) 而 \(D<n-1\)，至少一个模 \(D\) 分组恰有一项，也能直接排除，无需范数估计。

在 \(D<n-1\) 的情形，其余 \(n\) 次根是规范根乘以非平凡 \(n\) 次单位根，故阶为 \(nD\)，也直接适用上述次数论证。

## 7. 可逐项相加的六元轨道实例

取 \(p=2012033,\ D=88,\ t=1715566,\ m=7,\ (q_1,q_2,q_3)=(109,23,43)\)，且 \(n=mq_1q_2q_3=754607\)。\(\operatorname{ord}_p(t)=88,\ X=1715565\)，实际六点轨道为
\[
      \{296468,459017,857460,1154574,1553017,1715566\}.
\]
模 \(7\) 的非平凡二次字符在三颗 \(q_i\) 上均为一。模 \(88\) 的剩余类 \(21,23,43\) 是同一个四元群的三个非恒等元，两个之积等于第三个。对这三颗素数的单个及两两乘积，轨道均不含 \(t\) 对应的根。但 \(K=107801\equiv1\bmod88\) 使 \(j=1\) 的分配行读出 \(X\varphi(K)=1810609\bmod p\)。程序逐项计算该读数，并在整数中直接相加全部 88 个分组。它们全部为零，故即使加上完全位于 \(\mu_{88}\) 的普通和混合行，仍须用额外分配关系剔除此向量。本例的底数二费马商为 \(1055008\)。

运行 \(\texttt{python research/verify_first_case_character_sums_at_all_carrier_frequencies.py}\) 可独立复算本例。[标准库逐项复算](verify_first_case_character_sums_at_all_carrier_frequencies.py)
