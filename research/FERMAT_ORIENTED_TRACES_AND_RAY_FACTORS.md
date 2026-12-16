# 有向初层迹、第一情形的差幂费马商与第二情形的射线类

后续已排除第 5 节式 (8) 的全部取向，三个奇权读值线性无关。两种情形的共同有理素及其重数另有逐素可达到的上界。[反共轭行列式与共同素](FERMAT_ORIENTED_DETERMINANT_AND_COMMON_PRIMES.md)

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 为假想本原非零整数解。第二情形排列为 \(p\mid c\)，记 \(h=v_p(c)\)。令 \(\xi=\zeta_p,\lambda=1-\xi,K=\mathbb Q(\xi),j(\xi)=\xi^{-1},e=p-1\)。以下各理想均在 \(O_K\) 中取，保留素因子重数。使用[原线性整数幂及其互素性](FERMAT_CANONICAL_CUBIC_FROM_LINEAR_ROOTS.md)与[未加取向的两个迹差](FERMAT_CUBIC_LAYER_INDEPENDENCE_AND_COFACTOR.md)。

## 1. 三条有向差的公共理想

写 \(X=b+c,\ Y=a+c,\ W=a+b,\ \kappa=1\) 或 \(p\)。三个整数 \(X,Y,\kappa W\) 两两互素且是带符号 \(p\) 次幂。初层实际比值 \(t=(-Y/X,-\kappa W/Y,-X/(\kappa W))\) 的目标为 \(\gamma=(\xi,\kappa\lambda/\xi,-1/(\kappa\lambda))\)。将每个比值差分别清分母并除去固定标量，得到
\[
 F=a+\xi b,\quad
 P_0=Y+\xi X=F+(1+\xi)c,\quad
 P_+=\lambda Y+\xi W=F+\lambda c,\quad
 P_-=W-\lambda X=F-\lambda c.                       \tag{1}
\]
这些差也可从三条有理迹恢复。对 \(t-\gamma\) 分别用符号行 \((1,1,1),(1,-1,-1),(-1,1,-1)\) 求和。每一行都来自同时给原输入和模型输入加符号，因为三个比值的符号乘积为一。行列式为四，倒置二后即可恢复全部有向差。这里没有使用符号变换后的域在 \(p\) 处不分歧。

令 \(\epsilon=0\) 或 \(1\) 对应两种情形，并取 \((F)=(\lambda)^\epsilon I^p\)。在 \(p\) 之外，\(I\) 在 \(\ell\mid c,\ \ell\nmid W\) 的每个有理素上取唯一相位 \(\xi=-a/b\)，重数为 \(v_\ell(c)\)。这由 \(N F=(a^p+b^p)/(a+b)\) 与本原性得到。在第二情形用 \(v_p(W)=ph-1\)。

存在三个整理想 \(D_0,D_+,D_-\) 使
\[
 (P_i)=(\lambda)^\epsilon I D_i,\qquad
 (D_i,D_k)=(1)\ (i\ne k),\qquad (D_i,(pc))=(1).      \tag{2}
\]
特别地，任两条有向差的分子就精确恢复 \((\lambda)^\epsilon I\)。证明如下。在 \(I\) 上，\(F\) 的赋值是 \(p\,v_\ell(c)\)，而三个修正项的赋值都是 \(v_\ell(c)\)，因为 \(1+\xi\) 为单位，\(\lambda\) 只在 \(p\) 处消失。其余 \(p\) 外的 \(c\) 上方均为单位。三个分子的两两差为 \(2\xi c,2c,2\lambda c\)，故其余共同素只可能在二上方。本原三元组模二有两奇一偶，代入 (1)，三个分子都非零，因为 \(\xi\bmod 2\) 阶为 \(p\)。在 \(p\) 上，第一情形三个剩余为 \(c,-c,-c\)，第二情形 \(F=W-b\lambda\) 的 \(\lambda\) 赋值为一，保持到三个 \(P_i\)。这证明 (2)。

在 \(p\) 外每个 \(P_i\) 的每颗素均为次数一。写成 \(\xi\) 的线性式，常数和一次系数同时为零会迫使 \(X,Y,W\) 中对应两项同时为零。三组各自满足
\[
 \mathfrak q\mid P_0:\ \xi\in k_{\mathfrak q}^{\times p},\qquad
 \mathfrak q\mid P_+:\ \kappa\lambda/\xi\in k_{\mathfrak q}^{\times p},
 \qquad
 \mathfrak q\mid P_-:\ \kappa\lambda\in k_{\mathfrak q}^{\times p}.    \tag{3}
\]
这里及下文的剩余域条件限于 \(\mathfrak q\nmid p\)。因为该处相应实际比值是非零有理 \(p\) 次幂并等于目标。(2) 因此给三组分裂条件不同、普通理想类相同的互素补因子。尤其 \(NI\equiv1\bmod p^2\)，由 \(I\) 上的第一条即得。

## 2. 第一情形中成对补因子的有理素读值

取 \(U=a+c,\ V=a+b,\ d=V-U=b-c\)。对交换 \(b,c\) 的两种取向，令
\[
 B=U+\xi d,\qquad B'=V-\xi d,\qquad
 n=NB=(U^p+d^p)/V,\quad n'=NB'=(V^p-d^p)/U .
\]
两者都是 (1) 的正号分子，分别去掉其对应的 \(I_c,I_b\) 后得 \(D,D'\)。定义 \(\delta_p(d)=(d^p-d)/p\bmod p\)，其中允许 \(p\mid d\)。在每个补因子的支撑上均取所选相位，按重数加权。两组在二层圆分扩张的 Frobenius 指数为
\[
 \frac{ND-1}{p}=\frac{\delta_p(d)}{V},\qquad
 \frac{ND'-1}{p}=-\frac{\delta_p(d)}{U}\quad\text{于 }\mathbb F_p . \tag{4}
\]
事实上 \(U,V\) 是 \(p\) 进单位的整数 \(p\) 次幂，故各自的 \(p\) 次幂模 \(p^2\) 等于自身。将此代入 \(Vn,Un'\)，再用 \(NI_b,NI_c\equiv1\bmod p^2\) 即得。每颗支撑素的范数就是其有理素 \(\ell\)，故乘积的指数等于 \(\sum_{\mathfrak q}v_{\mathfrak q}(D)(\ell-1)/p\bmod p\)，同理于 \(D'\)。由 (3)，在这些素上 \(\lambda\) 与 \(\xi\) 的 \(p\) 次幂剩余符号相等，故同一式也确定以 \(\lambda\) 为分子的加权剩余符号（取算术 Frobenius）。

对真实第一情形，(4) 两端实际均为零。为核对这一点，取 \(v=-c/b\bmod p\)。三个原坐标分别模 \(p^4\) 等于其 Teichmüller 代表，而原轨道的相反数条件给 \(1+\omega(v)\) 模 \(p^2\) 为 Teichmüller 代表（含零）。于是 \(d=b-c\equiv\omega(b)(1+\omega(v))\bmod p^2\)，故 \(\delta_p(d)=0\)。结合 (3)，两个补因子在 \(K(\zeta_{p^2},\lambda^{1/p})/K\) 中的**总** Artin 值都为一。[坐标的当地幂深度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [相反数条件与零剩余](FIRST_CASE_TEICH_SUBGROUP_RESULTANT.md)

还可保留其后两位。\(U,V\) 的整数 \(p\) 次根在 \(\mathbb Q_p\) 中都是 \(p^2\) 次幂，故 \(U^p\equiv U,\ V^p\equiv V\bmod p^4\)。写 \(d_0=\omega(b)-\omega(c)\)，于是
\[
 V(NI_c\,ND-1)\equiv d_0^p-d_0
       \equiv -U(NI_b\,ND'-1)\pmod {p^4}.                         \tag{4a}
\]
这是同一原解在两个有向支撑上的整重数乘积。若两边都含 \(\ell\not\equiv1\bmod p^2\) 的同一有理素，因 \(d\) 是剩余单位，其相位为 \(z=-U/d,\ z'=V/d\)，两者的阶均为 \(p\) 且 \(z+z'=1\)。又 \(z'/z=-V/U\) 是有理 \(p\) 次幂。在 \(\mathbb F_\ell^\times\) 中，阶为 \(p\) 的子群与 \(p\) 次幂子群交平凡，故 \(z'=z=1/2\)。这强制 \(\ell\mid\gcd(U+V,2^p-1)\)，且两个指定素理想也相同。因此 (4) 中的总和虽然为零，每组内部仍可能有不同素的抵消；两组间能共用的非分裂素只有此显式例外。上述关系对循环三组均成立。

## 3. 第二情形中两个互素补因子的精确射线层数

归一化 \(v_\lambda(\lambda)=1\)，记 \(s=c/b,\ x=(a+b)/b,\ A=ph-1\)，故 \(v_p(s)=h,\ v_p(x)=A\)。对 \(G\in K^\times\) 记 \(G^-=G/jG\)，同记号用于理想。令 \(R_\pm=P_\pm/F,\ R_*=R_+R_-\)，其主理想分别为 \(D_\pm I^{1-p}\) 和 \(D_+D_- I^{2(1-p)}\)。有精确赋值
\[
 v_\lambda(R_\pm^--1)=e(A+h)-1,\qquad
 v_\lambda(R_*^--1)=e(A+2h)-1.                                  \tag{5}
\]
证明取 \(u=\lambda/F\)。有
\[
 u-ju=(\xi^{-1}-\xi)(a+b)/(FjF),\qquad
 u+ju\equiv-2/b\bmod\lambda .
\]
前式赋值为 \(eA-1\)。\(R_\pm=1\pm cu,\ R_*=1-c^2u^2\)，与共轭相减再除以共轭单位就得 (5)。多出的 \(eh\) 来自 \(c^2(u-ju)(u+ju)\) 的精确赋值。

这两个数分别给普通射线群中的**最后相等层**。具体地，以 \(m\) 表示 (5) 的相应数，在模 \(\lambda^m\) 的射线群中，\((D_\pm)^-=(I^-)^{p-1}\) 或 \((D_+D_-)^-=(I^-)^{2(p-1)}\)。对任意 \(n>m\)，相应两边之商在模 \(\lambda^n\) 的射线群中恰有阶 \(p^{\lceil(n-m)/e\rceil}\)。事实上，对 \(z=R^-\) 有 \(jz=z^{-1}\)，且 \(v_\lambda(z^{p^t}-1)=m+te\)，由二项式展开成立。若要用全局单位 \(v\) 使 \(vz^{p^t}\equiv1\bmod\lambda^n\)，取与共轭之商得 \((v/jv)z^{2p^t}\equiv1\)。\(v/jv\) 是单位根（其所有共轭的复绝对值为一），且在此必须模 \(\lambda^2\) 为一，故等于一。又二与 \(p\) 互素，这就排除了提前消失。此证明直接在射线群定义中进行。[射线类群的定义及其 Artin 解释](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

原理想也有精确基准。由 \((F)= (\lambda)I^p\)，有 \((I^-)^p=(F/jF)\)。用单位根校正的 \(-F/(\xi jF)\) 与一之差的赋值为 \(m_I=eA-1\)，因为 \(F+\xi jF=(1+\xi)(a+b)\)。同一论证给出当 \(n>m_I\) 时 \(I^-\) 的阶恰为 \(p^{1+\lceil(n-m_I)/e\rceil}\)（其 \(p\) 次幂有非平凡的纯 \(p\) 幂阶）。例如在各自最后相等层，单个 \((D_\pm)^-\) 的阶为 \(p^{h+1}\)，而 \((D_+D_-)^-\) 的阶为 \(p^{2h+1}\)。这些约束作用在原来 \(c\) 支撑以外的素上。

## 4. 同一个奇权字符的逐素读数

沿用[权 \(\omega^{-1}\) 的射线字符及其逐素 Jacobi 和公式 (1)–(2)](SECOND_CASE_OPPOSITE_FACTORS_AND_CUBIC_RAY.md)。写该加法字符为 \(\Psi\)，\(E=e^{-1}\sum_{i=1}^{p-1}\omega(i)\sigma_i,\ d_0=E((1+\xi)/\lambda)\)，有 \(v_\lambda(d_0)=-1\) 及 \(\Psi((w))=E\log_p(w)/(pd_0)\) 对 \(p\) 处单位成立。定义在 \(t\in p^2\mathbb Z_p\) 上的函数
\[
 H(t)=\frac{E\log_p(1-t/\lambda)}{pd_0}.
\]
分解 \(F=-b\lambda(1-x/\lambda)\)，以及 \(P_\pm=-b(1\mp s)\lambda(1-x/((1\mp s)\lambda))\)，消去射线字符看不见的有理单位与公共的 \((\lambda)\)，得到
\[
 p\Psi(I)=H(x),\qquad
 \Psi(D_\pm)+\Psi(I)=H\bigl(x/(1\mp s)\bigr).                     \tag{6}
\]
所以三个表面独立的素因子加权和必须满足同一解析函数的取值关系。具体赋值为
\[
\begin{aligned}
 v_p(\Psi(I))&=ph-3,\\
 v_p(\Psi(D_\pm)-(p-1)\Psi(I))&=(p+1)h-2,\\
 v_p(\Psi(D_+)+\Psi(D_-)-2(p-1)\Psi(I))&=(p+2)h-2 .             \tag{7}
\end{aligned}
\]
为证，对任一上述反共轭元在 \(U_m\setminus U_{m+1}\) 取对数，其中 \(U_m=1+\lambda^mO_{K_\lambda}\)。因 \(m\equiv-1\bmod e\)，\(\sigma_i\) 在其首项上乘 \(i^{-1}\)，故 \(E\) 保留首项。除以 \(pd_0\) 后赋值为 \((m-(e-1))/e\)。反共轭对奇权读数只乘二。对 \(I\) 还须除一次 \(p\)。代入 (5) 和 \(m_I\) 得 (7)。特别是两个补因子各自非平凡，其 \(\Psi\) 值的赋值也都恰为 \(ph-3\)。

在该盘内 \(H\) 还可反演。由 \(E(1/\lambda)=d_0/2\)，级数 \(-2pH(t)\) 的线性项为 \(t\)。在 \(t,t'\in p^2\mathbb Z_p\) 上，第 \(k\ge2\) 项的差除以 \(t-t'\) 后的 \(\lambda\) 赋值至少为 \(2e(k-1)-(k-1)-e v_p(k)>0\)；这是展开对数、应用整投影并除以 \(d_0\) 得到的。因此高次余项是严格收缩，\(-2pH\) 等距双射该盘到自身。由 \(\Psi(I)\) 可以唯一还原 \(x\)，再由 \(s^p=(1-x)^p-1\) 在 \(\mathbb Q_p\) 的唯一性还原实际的 \(s\)，从而确定两个补因子的整个读值。存在性在此只对假想原解使用。反过来，每个 \(s\in p^3\mathbb Z_p\setminus\{0\}\) 都给出当地 \(x=1-(1+s^p)^{1/p}\) 并满足这些解析式；要推出整数矛盾仍需利用 (2)、(3) 中真实支撑与 (6) 中实际 Jacobi 和的联系。

## 5. 哪些解析读值能来自原整数支撑

对真正的第二情形整数点，\(\Psi(D_+)/\Psi(I)\) 和 \(\Psi(D_-)/\Psi(I)\) 均超越于 \(\mathbb Q\)。两个补因子之间还有如下二择一。它们的读值比超越，或者存在互素正整数 \(m,n\) 和 \(\sigma\in{\rm Gal}(K/\mathbb Q)\) 使
\[
 D_+^m=(\sigma D_-)^n,\qquad
 p\nmid mn,\quad v_p(n^{p-1}-m^{p-1})=h+1.                      \tag{8}
\]
特别地不可能有一个固定共轭把两组补因子连同重数彼此对应。

证明。在这些理想的有理素支撑的并集上，每个有理素 \(\ell\) 完全分裂。逐颗选一颗参考素 \(\mathfrak q_\ell\)，将其类数次幂取主生成元 \(\alpha_\ell\)。各 \(\sigma\alpha_\ell\) 的 \(p\) 进对数在 \(\mathbb Q\) 上线性无关：清分母后，对数为零的乘积是当地的单位根，由嵌入的单射性也是全局单位根，再在各单独支撑的指定素上取赋值。Brumer 定理将这些对数的线性无关提升到 \(\overline{\mathbb Q}\)；可先取共同正整数幂进入对数的收敛邻域。用第 4 节的主理想公式，应用投影 \(E\) 后即得各 \(\Psi(\mathfrak q_\ell)\) 在 \(\overline{\mathbb Q}\) 上线性无关，因为不同 \(\ell\) 对应互不相交的对数集合，每一组系数都非零。[Brumer 的 \(p\) 进对数定理](https://doi.org/10.1112/S0025579300003703)

\(I\) 的有理素支撑与 \(D_\pm\) 分离，三者的读值由 (7) 都非零，故各自与 \(I\) 的比值都超越。若 \(\Psi(D_+)/\Psi(D_-)\) 代数，则两组有理素支撑相等，而且在每颗素的参考读值上系数比都等于该常数。每个理想在每个 \(\ell\) 上方只占一个相位，其系数为正重数乘 \(\omega^{-1}(\sigma_\ell)\)。将这些代数数另嵌入复数取绝对值，先得每颗素的正重数比皆为同一既约正分数 \(n/m\)，再得相位比为同一个单位根。因 \(\omega^{-1}\) 忠实，这恰给 (8) 的理想等式。由 (7) 两个误差的和比单项更深，故其差与单项同深，得到
\[
 v_p\!\left(\Psi(D_+)/\Psi(D_-)-1\right)=h+1.
\]
另一方面，此比为 \((n/m)\omega^{-1}(\sigma)\)。其赋值为零强制 \(m,n\) 都是 \(p\) 单位；将比值提升为 \(p-1\) 次幂不改变它与一之差的赋值，得 (8)。

超越性在此确实去掉了一族当地参数。在零的充分小 \(p\) 进邻域，置 \(x(s)=1-(1+s^p)^{1/p}\)，给定正号或负号，令
\[
 g_\pm(s)=p\,H(x(s)/(1\mp s))/H(x(s))-1 .
\]
写 \(H(t)=-tV(t)/(2p)\)，\(V(0)=1\)。约去 \(x(s)\) 后有解析延拓 \(g_\pm(0)=p-1,\ g_\pm'(0)=\pm p\)。当地逆函数定理给出零处某小邻域到 \(p-1\) 处一邻域的双射，因此无穷多个非零当地 \(s\in p^3\mathbb Z_p\) 可使该比值为有理数。它们满足当地费马方程，但由本节定理不能来自原整数解。要闭合第二情形，仍须处理两个比值均为超越数的参数；有理的 \(s\) 本身不迫使 \(g_\pm(s)\) 代数。

文中复算直接使用模素数幂的幂和、有限域的有向相位及圆分整数环中的反共轭分子。覆盖七个指数的 2,386 组配对范数、15,694 个剩余相位、126 组尖点重数检查以及 63 组第二情形当地费马点，其中包含 \(p=37\)。[复算程序](verify_oriented_trace_ray.py)
