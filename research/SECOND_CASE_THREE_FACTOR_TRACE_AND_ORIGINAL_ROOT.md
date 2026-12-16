# 三条原线性因子的乘积与坐标差的实理想分解

取假想的本原第二情形解 \(a^p+b^p+c^p=0\)，\(p\ge5,\ p\mid c\)，置 \(K=\mathbf Q(\zeta)\)、\(F=K^+\)、\(g=(p-1)/2\)，其中 \(\zeta=\zeta_p\)。写 \(s_a^p=b+c,\ s_b^p=a+c,\ s_c^p=p(a+b)\)，\(h=v_p(c)\ge3\)，\(u=|s_c|/p^h\)，以及正整数 \(R_i=|i/s_i|\)。三条原边给出以下同一个代数整数和非零有理整数
\[
 \Gamma=\frac{(a+\zeta b)(b+\zeta c)(c+\zeta a)}
                   {\zeta(1-\zeta)},\qquad
 D=(a-b)(b-c)(a-c).
 \tag{1}
\]
用 \(R_c\) 素在 \(L=K(\mu_{p^2},\sqrt[p]{C_F})\) 完全分裂、\(R_aR_b\) 素在 \(L'=L(\sqrt[p]{p})\) 完全分裂的既有条件，其中 \(C_F\) 是实圆分单位群。以下给出原乘积取得全局 \(p\) 次根的检验，以及只开共轭比时仍然成立的原差分解。[原分裂定理 2.6](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#26-三条原边的共同分裂域与有理整数判据)

## 1. 原乘积的有理迹与互素性

写三个原整数因子
\[
 \alpha_c=(a+\zeta b)/(1-\zeta),\qquad
 \alpha_a=b+\zeta c,\qquad \alpha_b=\zeta^{-1}(c+\zeta a).
\]
则 \(\Gamma=\alpha_c\alpha_a\alpha_b\)，\((\alpha_i)=J_i^p\)，\(N J_i=R_i\)。侧边的 \(\zeta^{-1}\) 选定了与 \(p\) 进根相容的取向。三个 \(J_i\) 都与 \(p\) 互素，每颗支撑有理素只在一个次数一的标记出现。其重数是 \(v_q(R_i)\)，三个有理支撑两两不交。故取 \(J=J_cJ_aJ_b\) 有
\[
 (\Gamma)=J^p,\qquad (J,\bar J)=1,\qquad
 N_{K/\mathbf Q}\Gamma=(R_aR_bR_c)^p .
 \tag{2}
\]
事实上，原始标记对应一个本原 \(p\) 次单位根，其逆与它不同。于是同一有理素不能同时进入 \(J,\bar J\)。[原三条根理想及重数](FERMAT_THREE_PRIMES_ON_THE_ORIGINAL_SIDES.md)

令 \(G(X)=(a+bX)(b+cX)(c+aX)\)。反向三次式为 \(X^3G(1/X)\)。逐项展开得
\[
 G(X)-X^3G(1/X)=D\,X(1-X),
 \qquad \boxed{\Gamma+\bar\Gamma=D}.
 \tag{3}
\]
等式取的是 \(K/F\) 的相对迹。旧稿以反向三次式为分母写过同一交替乘积，用以计算差素上的 Jacobi 相位；这里保留生成原根理想 \(p\) 次方的整数 \(\Gamma\)。\(p\nmid D\)，因为 \(b\equiv-a\not\equiv0\bmod p,\ c\equiv0\bmod p\)。若两个坐标相等，由本原性它们均为 \(\pm1\)，剩余整数的 \(p\) 次幂须为 \(\pm2\)，故 \(D\ne0\)。由 (2)–(3)，\(\Gamma,\bar\Gamma\) 在 \(D\) 的所有素位上均为单位。[原有的交替乘积及差素上的相位](FERMAT_CYCLIC_PRODUCT_AND_DIFFERENCE_PRIMES.md#1-一个精确的交替乘积)

## 2. 所有原坐标素上的局部根

记 \(R\) 为 \(K^\times/K^{\times p}\) 的处处不分歧 Kummer 根式空间。三个 \([\alpha_i]\) 都属于 \(R\)，且在唯一的 \(p\) 上素已是 \(p\) 次幂。确实 \(b\equiv s_a^p,\ a\equiv s_b^p\bmod p^h\)，两者在 \(\mathbf Q_p\) 可开根。两侧因子除以相应的 \(b,a\) 后在 \(1+p^h\mathcal O_{K_p}\)。中央用 \(\alpha_c=-b+(a+b)/(1-\zeta)\)，\(v_p(a+b)=ph-1\)。三个更正因子的局部对数除以 \(p\) 都在指数收敛域。其他素处由 (2) 的倍数赋值得到不分歧。

**定理。** 对 \(pabc\) 的每一颗有理素，其在 \(K\) 的每个标记都可对 \(\Gamma\) 及其全部共轭开 \(p\) 次根。在 \(D\) 的所有标记上，\(\Gamma/\bar\Gamma\) 及其全部共轭也都有局部 \(p\) 次根。

先看高因子。对 \(q\ne p\)，每行下列余式对每个标记及每个共轭同时成立
\[
\begin{array}{c|c|c}
 q\text{ 的来源}&(a,b,c)\bmod q\text{ 的关系}&\Gamma\bmod q\\\hline
 q\mid u&c=0,\ b=-a&a^2b\\
 q\mid s_a&a=0,\ c=-b& b^2c\\
 q\mid s_b&b=0,\ a=-c& ac^2 .
\end{array}
\tag{4}
\]
各行的两个非零坐标在剩余域都是 \(p\) 次方。第一行用 \(s_b^p=a,\ s_a^p=b\)，第二行用 \(s_b^p=c\) 及 \(b=-c\)，第三行交换 \(a,b\)。直接代入 (1)，其中 \(\zeta\) 的校正与三个分子的相位抵消。因 \(q\ne p\)，单位剩余可由 Hensel 引理提升。这一步允许 \(q\) 在 \(K\) 的剩余次数大于一。

再看 \(q\mid R_i\)。在指定的一次标记记 \(\xi=\zeta\bmod q\)。两个非零坐标都是 \(p\) 次方。\(i=c\) 时由 \(s_a,s_b\) 直接得出。\(i=a\) 时 \(c=s_b^p\)，\(b/c\) 是负的 \(p\) 次单位根，而 \(q\equiv1\bmod p^2\)；\(i=b\) 同理。由圆分单位全分裂，各 \(1-\xi^j\)（\(j\ne0\bmod p\)）在 \(\mathbf F_q^\times/\mathbf F_q^{\times p}\) 有同一个类。对 \(i=a,b\)，\(p=\prod_{j=1}^{p-1}(1-\xi^j)\) 还可开根，故该共同类为零。

在 \(q\mid R_c\)，两侧的 \(\alpha_a,\alpha_b\) 的每个共轭是上述非零坐标乘一个 \(p\) 次单位根。中央的非奇异共轭是坐标和单位根乘 \((1-\xi^r)/(1-\xi^j)\)，\(r,j\ne0\bmod p\)。这些值均可开根。在 \(q\mid R_aR_b\) 上，各个非奇异因子的约化只用上述坐标、单位根与 \(1-\xi^j\) 的乘积或商，故也都可开根。对每个 \(q\)，只剩原边的一个奇异共轭。该边所有共轭的乘积是有理数 \(R_i^p\)，因而以此乘积除以已开根的其他项，该项在 \(K_{\mathfrak q}^\times\) 中也能开根，包括它的全部赋值。这个证明还给出各条 \(\alpha_i\) 在全部非高素上的逐个局部根。

最后由 (3)，\(\Gamma/\bar\Gamma=-1\bmod\mathfrak q\) 对 \(\mathfrak q\mid D\) 成立，且两项是单位。因为 \(p\nmid D\) 且 \(p\) 奇，Hensel 引理适用。将 \(\zeta\) 换成任一共轭即可。若 \(q\mid D\) 且 \(\operatorname{ord}_p(q)\) 为偶数，则 \(\Gamma\) 本身在 \(q\) 的每个标记也能开根。事实上，此时复共轭在分解群内，在 \(p\) 次剩余符号上作用为 \(-1\)，而 \(\bar\Gamma\equiv-\Gamma\) 使两者的符号相同。

## 3. 哪些原素足以给出全局根

设 \(H_S\) 是 \(pabc\) 的全部上方标记在 \(\mathrm{Cl}(K)/p\) 中张成的子空间，\(H_{S,D}\) 再加入 \(D\) 的标记。普通不分歧 Kummer 配对给
\[
 [\Gamma]\in H_S^\perp,\qquad
 [\Gamma/\bar\Gamma]\in H_{S,D}^\perp\cap R^- .
 \tag{5}
\]
全部共轭也在这些核中。特别地，\(H_S=\mathrm{Cl}(K)/p\) 时有 \(\Gamma=Y^p\)，\(Y\in\mathcal O_K\)。若 \(H_{S,D}\) 含有 \(\mathrm{Cl}(K)/p\) 的全部偶部，则已有 \(Z^p=\Gamma/\bar\Gamma\) 于 \(K\)，因为奇根式和偶理想类相配。后一个条件在 \(p\nmid h(F)\) 时自动成立。[普通类群与不分歧根式配对](FIRST_CASE_PAIRED_SPECTRUM.md)

可用高素辨认**哪条原边**已有根。对每个非平凡偶权 \(w\)，记 \(t_j=2-\zeta^j-\zeta^{-j}\)，\(U_w=\sum_{j\in\mathbf F_p^\times/\{\pm1\}}j^{-w}[t_j]\)。令 \(C_w,A_w,B_w\) 分别为实数 \(\alpha_c\bar\alpha_c,\alpha_a\bar\alpha_a,\alpha_b\bar\alpha_b\) 的权 \(w\) 投影，记 \(U=[U_w]\)。在固定素标记处记 \(p\) 次剩余符号为加法函数 \(\psi\)。有
\[
\begin{array}{c|rrrr}
 &g\psi(C_w)&g\psi(A_w)&g\psi(B_w)&\psi(U)\\\hline
 q\mid u   &0&0&0&\psi(U)\\
 q\mid s_a &-\psi(U)&\psi(U)&0&\psi(U)\\
 q\mid s_b &-\psi(U)&0&\psi(U)&\psi(U) .
\end{array}
\tag{6}
\]
在每处，先按 \(j\) 取所有共轭的读数再投影。\(q\mid s_a\) 时三项实范数的共轭分别为 \(b^2/t_j,\ b^2t_j,\ c^2\) 模该素。\(q\mid s_b\) 时交换两侧。在 \(q\mid u\) 的三个范数均不随 \(j\) 变化。常数在非平凡权消失。三项均属 \(R^+_w\)；\(w\) 不规则时 \(U\) 也属于该空间。式 (6) 的三种非零行线性无关。因此对每个不规则 \(w\)，若有 \(k\) 种高素来源各在某个标记检测到 \(U\)，就有 \(\dim R^+_w\ge k\)。若 \(C_w+A_w+B_w\ne0\)，则 \(\dim R^+_w\ge k+1\)，因为三种函数都消去该非零向量。[三边实范数的权分解及当地单位](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md)

特别设 \(R^+=\mathbf F_p U\) 仅一维，且 \(U\ne0\) 来自一条不规则圆分单位线。只要有一颗高素检测到 \(U\)，该读数就在整个实根式空间单射。若来自 \(u\)，三个原实范数全是 \(F\) 中的 \(p\) 次幂。若来自 \(s_a\)，至少 \(\alpha_b\bar\alpha_b\) 是 \(F\) 中的 \(p\) 次幂；若来自 \(s_b\)，对应的是 \(\alpha_a\bar\alpha_a\)。各实范数的权零分量由其全部实共轭乘积 \(R_i^p\) 消去。三种情形均有 \(\Gamma\bar\Gamma\in F^{\times p}\)，而另外两种来源的全部高素均须在 \(K(\sqrt[p]U)\) 分裂。实元素在 \(K\) 能开奇次根时，由二次范数与 Bézout 可在 \(F\) 开根。再若 \(R^-=0\)，则上述每个已开根的实范数均给相应的**原线性因子** \(\alpha_i\in K^{\times p}\)，而且 \(\Gamma\in K^{\times p}\)。理由是这些类此时均为偶类，取实范数在类上等于乘 2。单不规则指标数本身不保证这些维数条件。

## 4. 只开共轭比便得到 \(p\) 个互素的实理想

设 \(Z^p=\Gamma/\bar\Gamma\) 于 \(K\)，则 \(Z\bar Z=1\)，\((Z)=J/\bar J\)。对每个 \(j\in\mathbf F_p\) 定义
\[
 \mathfrak H_j=(1+\zeta^j Z)\bar J,\qquad
 \mathfrak H_j=\mathfrak d_j\mathcal O_K .
\]
第二式给唯一的 \(F\) 整理想 \(\mathfrak d_j\)。有
\[
 (D)\mathcal O_F=\prod_{j=0}^{p-1}\mathfrak d_j,\qquad
 (\mathfrak d_i,\mathfrak d_j)=1\ (i\ne j),\qquad
 [\mathfrak d_0]=\cdots=[\mathfrak d_{p-1}]\in\mathrm{Cl}(F)[p].
 \tag{7}
\]
整性来自 \((Z)=J/\bar J\) 和两理想互素。在 \(J\) 上 \(1+\zeta^jZ\) 是单位，在 \(\bar J\) 上其赋值与 \(Z\) 相同，乘回后 \(\mathfrak H_j\) 与 \(J\bar J\) 互素。由 \(\prod_j(1+\zeta^jZ)=1+Z^p=D/\bar\Gamma\) 得乘积是 \((D)\)。共同素若整除两个因子，在该处 \(Z\) 是单位且 \(\zeta^i-\zeta^j\) 约化为零，故该素在 \(p\) 上，与 \(p\nmid D\) 矛盾。又 \(\bar{\mathfrak H}_j=(1+\zeta^{-j}/Z)J=\mathfrak H_j\)。因 \(K/F\) 的有限分歧只在 \(p\)，且 \(\mathfrak H_j\) 不含此素，有唯一降至 \(F\) 的整理想。各理想之商在 \(F\) 上为主，具体生成元为
\[
 \zeta^{(i-j)/2}\frac{1+\zeta^j Z}{1+\zeta^i Z}\in F^\times
 \quad\text{生成 }\mathfrak d_j/\mathfrak d_i .
\]
把复共轭代入可直接核对实性，其中 \(1/2\) 在 \(\mathbf F_p\) 中取值。相同普通类被 \(p\) 消去由乘积式得到。

若 \(q\mid D\)，在 \(K\) 中固定其上方一素，\(-Z\bmod\mathfrak q\) 是某个确定的 \(p\) 次单位根 \(\xi^{-j}\)。下方实素在 (7) 的全部原重数都归入这个唯一的 \(\mathfrak d_j\)。若共同类非零，每个 \(\mathfrak d_j\) 均含素因子，故有严格的必要计数
\[
 \sum_{q\mid D}\frac{g}{f_q^+}\ \ge\ p,\qquad
 f_q^+=\min\{f>0:q^f\equiv\pm1\bmod p\}.
 \tag{8}
\]
因此左边小于 \(p\) 时，原联合根理想 \(J\) 已主化，因为所有 \(\mathfrak d_j\) 及其延拓均为主理想，而 \([\mathfrak H_j]=[\bar J]\)。这项推论只用共轭比的根，保留了 \(D\) 的完整支撑。此时写 \(J=(y)\)，可再取 \(\Gamma=\epsilon y^p\) 且 \(\epsilon\) 为实单位。事实上 \(Z/(y/\bar y)\) 为范数一全局单位，故是根单位；两者在 \(1-\zeta\) 模下都为 1，单位根属于 \(\mu_p\)。乘 \(y\) 以合适的 \(\zeta\) 幂可令 \(Z=y/\bar y\)，从而 \(\epsilon\) 固定于复共轭。

若已取得全根 \(\Gamma=Y^p\)，则 \(Y\) 与 \(\bar Y\) 是互素代数整数，可取 \(Z=Y/\bar Y\)。式 (7) 全由实整数实现，得到
\[
 Y^p+\bar Y^p=D,\qquad
 D=\prod_{j=0}^{p-1}\big(\zeta^{j/2}Y+\zeta^{-j/2}\bar Y\big)
 \quad\text{于 }\mathcal O_F .
 \tag{9}
\]
整乘积中单位根系数消去，每个因子生成相应的 \(\mathfrak d_j\)。后一节只需要共轭比的根。其存在后，各结论即与原坐标素是否在圆分单位域完全分裂无关。

## 5. 用 \(p\) 处的两个非零位分开 \(p-1\) 个原差因子

在 (7) 中乘 \(Z\) 以适当的 \(p\) 次单位根，使 \(Z\equiv1\bmod (1-\zeta)^2\)。写 \(M_j=N_{F/\mathbf Q}\mathfrak d_j\)，这是正整数，且 \(\prod_jM_j=|D|^g\)。对 \(j\ne0\)，记 \(t_j^*=[1/j]_p,\ s_j^*=[2/j]_p\) 为最小正剩余。对任意不同非零下标有精确等式
\[
 \boxed{\quad v_p(M_j^2-M_k^2)=
 \begin{cases}
 h,&t_j^*,t_k^*\text{ 奇偶不同},\\
 2h-1,&t_j^*,t_k^*\text{ 奇偶相同}.
 \end{cases}\quad}
 \tag{10}
\]
因此不论 (7) 的共同理想类是否为零，\(p-1\) 个 \(M_j\ (j\ne0)\) 两两不同。这一数位由原有理整数 \(x=c/a\) 决定。

为证 (10)，记 \(L_0=\zeta^{-1}-\zeta\)，\(\gamma_j=(\zeta^j-1)/(\zeta^j+1)\)，\(W=(Z-1)/(Z+1)\)。费马式在 \(p\) 处给 \(b/a=-1+O(p^{ph-1})\)。中央因子 \(\alpha_c/a\) 因除过 \(1-\zeta\)，仍为 \(1+O(p^{ph-2})\)。计算 \(\Gamma/\bar\Gamma\) 的对数，可将两个侧因子除以各自的有理常数，把 \(c/b\) 换成 \(-x\)，误差至少在 \(p^{3h}\mathcal O_{K_p}\)。于是
\[
 \log(\Gamma/\bar\Gamma)=
 \log\frac{(1-\zeta x)(1+\zeta^{-1}x)}
              {(1-\zeta^{-1}x)(1+\zeta x)}
       +O(p^{3h})=2xL_0+O(p^{3h}).
\]
这里偶次项精确相消，\(p\ge5\) 保证其余项 \(x^n/n\ (n\ge3)\) 均落入 \(p^{3h}\mathcal O_{K_p}\)。所选 \(Z\) 等于 \(\exp(\log(\Gamma/\bar\Gamma)/p)\)，因为指数给出一根，另外的根与它不相等模 \((1-\zeta)^2\)。因此
\[
 W=\tanh(\log Z/2)=(x/p)L_0+O(p^{3h-3}).
 \tag{11}
\]
最后的估计也可将 \((\exp(2y)-1)/(\exp(2y)+1)\) 展开至二次项，二次项为零，\(v_p(y)\ge h-1,\ p\ge5\)。

令 \(C_j=(2s_j^*-p)(-1)^{s_j^*}+p-1\)，直接有两条整数迹
\[
 \operatorname{Tr}_F(\gamma_j L_0)=-p(-1)^{t_j^*},\qquad
 \operatorname{Tr}_F(\gamma_j^2 L_0^2)=p C_j .
 \tag{12}
\]
这里 \(\operatorname{Tr}_F\) 表示 \(F/\mathbf Q\) 的迹。具体地在 \(X=\zeta^j\) 有 \(2/(1+X)=\sum_{r=0}^{p-1}(-1)^rX^r\)，\(\gamma_j=1-2/(1+X)\)。其平方在模 \(X^p-1\) 的系数为 \(c_r=(2r-p)(-1)^r+\mathbf1_{r=0}\)，因为两个交替和卷积在位置 \(r\) 的系数是 \((2r+2-p)(-1)^r\)。乘 \(L_0\) 或 \(L_0^2\) 后系数和为零，故 \(K/\mathbf Q\) 的迹为常数项的 \(p\) 倍。取一半给第一式及第二式的 \(p(c_{s_j^*}-c_0)\)。

生成 \(\mathfrak d_j/\mathfrak d_0\) 的实数有精确分解
\[
 \zeta^{-j/2}\frac{1+\zeta^j Z}{1+Z}=
 \frac{\zeta^{j/2}+\zeta^{-j/2}}2(1+\gamma_j W).
\]
第一项的绝对范数为 \(2^{-g}\)，因为 \(1+\zeta^j\) 是单位。由 (11)–(12)，计算第二项的范数至二阶给
\[
 N_{F/\mathbf Q}(1+\gamma_jW)
 \equiv 1-(-1)^{t_j^*}x-\frac{x^2}{2p}C_j\pmod {p^{2h}} .
 \tag{13}
\]
具体地，二次项为 \(((\operatorname{Tr}_F\gamma_jW)^2-\operatorname{Tr}_F(\gamma_j^2W^2))/2\)，其中前一平方已被 \(p^{2h}\) 整除。三次及更高项的赋值至少为 \(3h-3\ge2h\)。对 (13) 平方即可消去实范数符号，所得左边为 \(2^{2g}M_j^2/M_0^2\)。模 \(p\) 有 \(C_j=2s_j^*(-1)^{s_j^*}-1\)。因此 \(C_j=C_k\bmod p\) 当且仅当 \(k=\pm j\)；这两个下标的 \(t^*\) 奇偶相反。同奇偶的不同下标在二阶项的系数严格不同，异奇偶在首项已严格不同。因 \(p\nmid M_0\)，便得 (10)。

把 (10) 用回实际素因子。对 \(q\mid D\) 令
\[
 d(q)=v_p(q^{p-1}-1)+v_p\big(v_q(D)\big).
\]
则必须有
\[
 \boxed{\quad
 \sum_{\substack{q\mid D\\d(q)\le h}}\frac{g}{f_q^+}\ge g,
 \qquad
 \sum_{\substack{q\mid D\\d(q)\le2h-1}}\frac{g}{f_q^+}\ge p-2 .
 \quad}
 \tag{14}
\]
事实上，\(q\) 上某实素一旦进入 \(\mathfrak d_j\)，带入的重数恰为 \(v_q(D)\)，该素范数为 \(q^{f_q^+}\)。其对 \(M_j^{p-1}\) 的乘法贡献与 1 的差之 \(p\) 赋值为 \(d(q)\)，由提升指数公式及 \(p\nmid f_q^+\) 得到。每对 \(j,-j\) 的平方范数之差赋值为 \(h\)，且两者平方之比模 \(p\) 为 1。将其再取 \(g\) 次幂保持这个赋值。若该对支撑上的全部 \(d(q)>h\)，则二者的 \((p-1)\) 次幂都为 1 模 \(p^{h+1}\)，矛盾。这给第一式，因不同的指标对全由互素实理想支持。如果有两个非零下标的整个支撑都满足 \(d(q)\ge2h\)，同理违背 (10)，故至少 \(p-2\) 个不同的 \(\mathfrak d_j\) 各须含有一颗第二式指定的实素。两式按不同实素计数，同一有理素最多可占 \(g/f_q^+\) 个位置。

还能把零下标放入计数。若 \(e_2=v_p(2^{p-1}-1)\ne h\)，则每个 \(j\ne0\) 都有
\[
 v_p(M_j^2-M_0^2)=\min(e_2,h).
 \tag{15}
\]
这是因为 (13) 平方后的右边为 \(1-2(-1)^{t_j^*}x+O(p^{2h-1})\)，其与 \(2^{2g}\) 的差的两项赋值不等。在此条件下所有 \(p\) 个 \(M_j\) 两两不同，(14) 第二个下界提高为 \(p-1\)。此外，若 \(\mathfrak d_0\) 中没有 \(d(q)\le\min(e_2,h)\) 的素，则其余 \(p-1\) 个标签各自都必须含有这种素。

于是对给定的原整数，只要任一实际差素计数违反 (14) 或相应加强，共轭比就在 \(K\) 无根，且 (5) 给出非零奇不分歧根式，其在 \(pabcD\) 的全部上方标记分裂。若 \(p\nmid h(F)\)，则这一失败直接排除该组三元组。旧稿在两个大差的有理素上已有一次非零对数位，新计数使用 (7) 的全部实标记和两个可分辨的非零位。现有论证尚未由原费马等式强迫 (14) 在所有候选整数上失败。[有理差的对数及重数](FERMAT_CYCLIC_PRODUCT_AND_DIFFERENCE_PRIMES.md#6-第二情形中差的素因子能在圆分塔中分裂多深) · [迹、原标记、实因子及局部范数的复算](verify_three_factor_trace_and_original_root.py)
