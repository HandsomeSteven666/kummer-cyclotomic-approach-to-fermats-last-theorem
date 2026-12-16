# 第二情形中央导数的全局圆分单位与双重零点

设 \(p\ge5\) 为素数，\(\zeta=\zeta_p,\ K=\mathbf Q(\zeta),\ \lambda_i=1-\zeta^i\)。在假想本原整数反例 \(a^p+b^p+c^p=0,\ p\mid c\) 上，取 \(q\ne p,\ q\mid c,\ q\nmid a+b\)。整数分解给 \(a+c=m^p,\ b+c=v^p,\ p(a+b)=n^p\)。故 \(-a/b\bmod q\) 有阶 \(p\)，且是 \(p\) 次剩余，从而 \(q\equiv1\bmod p^2\)。本文把原中央因子在该根的导数读作同一实圆分单位的共轭，计算该条件与整数幂条件的联合密度，并给出所有圆分单位分裂时的逐素大小下界。【本稿推导】[中央因子的局部导数，式 (8)](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md#7-三条原坐标边的联合剩余条件)

## 1. 正则化导数的共轭公式

在 \(K^\times/K^{\times p}\) 用加法写类，以 \(\sigma_i\) 表示 \(\zeta\mapsto\zeta^i\)。对 \(j\in\mathbf F_p^\times\)，式 (8) 在取有限域符号以前的类为
\[
 D_j=-[\zeta]+b_j[\zeta^j/p]+
          \sum_{k\ne0,j}b_k[\zeta^j-\zeta^k],\qquad b_k=-2/k .
\]
取 \(e=p-1,\ d_i\in\mathbf Z,\ d_i\equiv i^{-1}\pmod p\)，置
\[
 E=\frac{\lambda_1^e}{p}\prod_{i=2}^{p-1}
               (\lambda_{i-1}/\lambda_i)^{d_i}.
\]
对任意提升得到相同的模幂类。可取 \(\sum_{i=1}^{p-1}d_i=0,\ d_1=1\)，此时 \(E\) 本身是实圆分单位。直接有
\[
                       \boxed{\,jD_j=-2\sigma_j[E]\,}.                 \tag{1}
\]
事实上写 \(k=ji\)。因 \(\sum_{k\ne0}b_k=0\)，提出各项的 \(\zeta^j\) 对总和无贡献，故
\[
 D_j=-[\zeta]+\frac2j[p]-\frac2j
               \sum_{i\ne0,1} i^{-1}[\lambda_{j(i-1)}].
\]
又 \(\sum_{i\ne0}i^{-1}[\lambda_i]=-[\zeta]/2\)，因为 \(i,-i\) 每对之和恰为 \([\zeta]\)。将此式的 \(\sigma_j\) 像代入 \(E\) 即得 (1)。现实性也可从 \(\lambda_i/\overline{\lambda_i}=-\zeta^i\) 核实。

令 \(e_l=(p-1)^{-1}\sum_{i\ne0}i^{-l}\sigma_i\)。对偶数 \(2\le l\le p-3\)，
\[
                    e_l[E]=l\,e_l[\lambda_1].                         \tag{2}
\]
这是因为 \(\sum_{i\ne0}(i-1)^l/i=l\)，展开后只有一次项留存。其余权为零，奇部由实性消去，平凡部由单位的有理范数为 \(\pm1\) 消去。实圆分单位由 \(\zeta^{(1-i)/2}\lambda_i/\lambda_1\) 和负号生成，故 \(\{\sigma_j[E]\}\) 张成全部实圆分单位在 \(K^\times/K^{\times p}\) 中的像，容许个别偶权本身消失。式 (1) 将前稿 (8) 直接归约到这一全局单位；(2) 的单位坐标已有独立计算。[单位 \(E\) 及其全部偶权，§§4–5](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md)

## 2. 标记处的整值和导数

固定 \(\mathfrak q\mid q\)，记 \(z\) 为 \(\zeta\) 的像，\(\psi(x)=\log_z(x^{(q-1)/p}\bmod\mathfrak q)\) 作用在单位上。设
\[
 g=(p-1)/2,\quad c_l=\psi(e_l[\lambda_1]),\quad
 P(X)=\sum_{2\le l\le p-3,\ l\ {\rm even}} c_l X^l=X^2 F(X^2).
\]
因为 \(e_0[\lambda_1]=-[p]\)，且 \(q\equiv1\bmod p^2\) 使 \(\psi(\zeta)=0\)，全部奇权读数消失。由 (1)–(2)，对每个 \(j\ne0\) 有
\[
               \psi(p\lambda_j)=P(j),\qquad
               \psi(D_j)=-2P'(j).                                     \tag{3}
\]
若 \(-a/b=z^j\bmod q\)，则 \(p(1-z^j)\equiv(n/v)^p\bmod q\)，中央因子的导数条件给 \(\psi(D_j)=0\)。两条件等价于
\[
                 F(j^2)=F'(j^2)=0,\qquad \deg F\le g-2.               \tag{4}
\]
因而 \(F\ne0\) 时至多 \(\lfloor(g-2)/2\rfloor\) 个无序取向对 \(\{j,-j\}\) 可以通过。\(F=0\) 等价于全部实圆分单位在该处为 \(p\) 次幂。已有原整数范数推导给出同样的两个矩，另有更强的整数余因子分裂约束。[两个矩与其他原整数条件，式 (3k)–(3m)](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md#26-三条原边的共同分裂域与有理整数判据)

通过 (4) 的指定 \(j\) 还能实现为精确局部点。任取 \(s\ge1\)，令 \(b=1,c=q^s\)，在 \(-z^j\) 上方用 Hensel 引理解 \(a^p=-1-c^p\)。三个单位 \(a+c,b+c,p(a+b)\) 的剩余分别为 \(-z^j,1,p(1-z^j)\)，都有当地 \(p\) 次根。由导数正规化，中央权一因子的符号也为零。这说明只用 (3) 和这些局部幂等式，仍容许任意给定的正重数 \(v_q(c)=s\)。

## 3. 两项必要条件允许哪些素

令 \(\mathcal A=\{l:2\le l\le p-3,\ l\text{ 偶},\ e_l[\lambda_1]\ne0\}\)。在 \(q\equiv1\bmod p^2\) 中，定义 \(\delta_p\) 为至少一对非零取向满足 (4) 的有理素的相对自然密度。换标记只会置换取向，故条件在有理素上良定。若 \(p\ge11\)，则无条件有
\[
 \boxed{\quad\frac g{p^2}-\frac{\binom g2}{p^4}
                    \ \le\ \delta_p\ \le\ \frac g{p^2}.\quad}         \tag{5}
\]
同样的密度适用于任意固定剩余类 \(q\equiv r\bmod p^s\)，其中 \(s\ge2,\ r\equiv1\bmod p^2\)。

确实，令 \(M=K(\sqrt[p]{C})\)，\(C\) 为实圆分单位群。相异有效权各张成一条独立直线，故 Kummer 配对使 \((c_l)_{l\in\mathcal A}\) 遍历全部独立坐标。任意 \(s\ge2\) 有 \(M\cap\mathbf Q(\mu_{p^s})=K\)。否则循环圆分塔的唯一首层 \(K(\sqrt[p]{\zeta})\) 落在 \(M\) 中，其根类是奇的，而 \(C\) 的像为偶。Chebotarev 因而给标记素位上的坐标均匀分布；在固定的有理素剩余类中，对标记不变的条件给出同一比例，因为相应集合为共轭类的并。

权 \(2,4,6,8\) 都有效。为验证，正规化实圆分单位 \(\eta_i=\zeta^{(1-i)/2}\lambda_i/\lambda_1\) 在野素的截断对数中，第 \(l\) 项为 \(B_l(i^l-1)/(l\,l!)\)。在 \(l\le p-3\) 的范围，单位的 \(p\) 次幂在此截断环中为常数；四个 Bernoulli 分子均为 \(\pm1\)。所以 \(F\) 的次数 \(0,1,2,3\) 四个系数独立均匀。[截断对数的系数及适用次数，式 (5)](SECOND_CASE_UNCONDITIONAL_NONHIGH_PRIME_EXCLUSION.md)

给定平方 \(y\ne0\)，\(F(y)=F'(y)=0\) 是两条独立方程，概率为 \(p^{-2}\)。给定相异平方 \(y_1,y_2\)，首四个系数到两对值的矩阵可逆，因为次数至多三的多项式若在两点各有二重零就恒为零。因此两件事件的交有概率 \(p^{-4}\)。对 \(g\) 个平方作两阶容斥得 (5)。若全部偶权有效，则全体 \(F\) 遍历次数至多 \(g-2\) 的多项式，精确公式为
\[
             \delta_p=\sum_{k=1}^g(-1)^{k+1}\binom gk\,
                         p^{-\min(2k,g-1)}.                            \tag{6}
\]
这是因为 \(k\) 个指定二重根要求被 \(\prod_{i=1}^k(X-y_i)^2\) 整除。若只有部分权有效，可将指数换成有效幂单项式在这 \(k\) 个点取值、取导的联合矩阵秩，对各子集分别求和。

对每个 \(p\ge11\)，可在指定标记上令 \(F(Y)=(Y-y)^2\)，因为前三个系数有效。这给出任一指定 \(\{j,-j\},\ j^2=y\) 为唯一存活对的正密度标记素。取 \(F=1\) 可将取向全部排除，取 \(F=0\) 则全部留下。更一般地，若 \(2,4,\dots,4t+2\) 均在 \(\mathcal A\) 中，对任意 \(t\) 个指定平方可取 \(F=\prod_{i=1}^t(Y-y_i)^2\)，恰好实现所给集合。每个固定 \(t\) 对充分大的 \(p\) 都有这一性质，因为有限个相应 Bernoulli 数的分子非零。以上密度是两项必要检验本身的密度；全体原整数余因子另须满足不分歧根式及其反射关系。

## 4. 完全分裂时，每颗原非高余因子素的下界

设 \(q\equiv1\bmod p^2\) 且全体实圆分单位在 \(\mathfrak q\) 处剩余可开 \(p\) 次根，即 \(F=0\)。令 \(H=\mu_p(\mathbf F_q)\)，\(\Gamma=(\mathbf F_q^\times)^p\)，\(G=|\Gamma|=(q-1)/p\)。所有 \(1-z^i,\ i\ne0\) 在同一陪集 \(\beta\Gamma\)，且它们的乘积 \(p\) 给 \([\beta]=-[p]\)。因 \(H\subset\Gamma\)，有 \(H-H\subset\beta\Gamma\cup\{0\}\)。对 \(\beta^{-1}H\) 应用 Hanson–Petridis 的差集界得到
\[
                     q\ge p^2(p-1)+1.                                 \tag{7}
\]
若 \(p\in\Gamma\)，则 \(H\cup\{0\}\) 的差亦在 \(\Gamma\cup\{0\}\)，于是 \(q\ge p^2(p+1)+1\)。若再有 \(2\in\Gamma\)，用 \((1-h^2)/(1-h)=1+h\) 对 \(h\in H\setminus\{1\}\) 得 \(1+H\subset\Gamma\)；这使 \((H\cup(-H)\cup\{0\})\) 的差满足同一包含关系，故 \(q\ge 2p^2(2p+1)+1\)。[Hanson–Petridis，推论 1.5](https://arxiv.org/pdf/1905.09134#page=5)

还有绝对常数 \(A>0\) 使
\[
                       q\ \ge\ A\,\frac{p^4}{(\log p)^{3/2}}.          \tag{8}
\]
若 \(G\ge q^{3/4}\)，从 \(G=(q-1)/p\) 已得 \(q>p^4\)。否则 \(|H|=p<\sqrt q,\ |\Gamma|<q^{3/4}\)，在 Shkredov 定理 16 中取 \(A'=A=H,\ s=0\)。其精确估计给 \(p^6\ll p^4G^{2/3}\log p\)，整理即得 (8)。[Shkredov，定理 16](https://arxiv.org/pdf/1508.03814#page=9)

特别地，在第二情形两种原余因子反射均刚性的范围（包括 \(p\ge11\)、不规则指标数至多 17）内，每个 \(q\mid c,\ q\nmid a+b,\ q\ne p\) 都满足 (7)–(8)。两侧的原非高余因子素亦有 (8)，且有更强的显式 \(q\ge p^2(p+1)+1\)，因为两侧已知 \(p\in\Gamma\)。中央与两侧亦可分别使用原范数定理 2.6 中各自的分裂范围。这里下界作用在每一个这样的实际整数素因子上，允许其重数任意。把这个下界变成一般反证，还需要迫使至少一个原整数余因子含较小素因子，或对多个大素之间的关系给出矛盾。[原整数反射，§§2、4](SECOND_CASE_COFACTOR_SPECTRA.md) · [17 个指标范围，§§5–6](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md) · [侧边额外有理根，定理 2.6](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md)

## 5. 整数复算

在下表中，取最小 \(t\ge2\) 使 \(z=t^{(q-1)/p}\ne1\bmod q\)。两列分别列出 \(P\) 与 \(P'\) 的非零下标根。

| \(p\) | \(q\) | \(z\) | \(P(j)=0\) | \(P'(j)=0\) | 共同取向 |
|---:|---:|---:|---|---|---|
| 11 | 1453 | 131 | 空 | 5,6 | 空 |
| 11 | 2663 | 2521 | 2,9 | 2,9 | 2,9 |
| 59 | 20887 | 4497 | 空 | 21,38 | 空 |
| 59 | 8598071 | 5729474 | 16,27,32,43 | 3,27,32,56 | 27,32 |

在 \(p=11\) 上穷尽 \(11^4=14641\) 个 \(F\)，其中 \(14040,600,1\) 个分别留下零、一、五个取向对，故 \(\delta_{11}=601/14641\)。程序逐 \(j\) 将 (1) 同各分子直接模乘的结果比较，又独立计算乘法傅里叶系数及当地费马等式。\(p=5,q=1151\) 还给出 \(p\) 本身不是五次剩余，但 \(H-H\) 的 20 个有序非零差都在同一非平凡陪集的例子。[逐项模乘、取导与完整多项式计数](verify_second_case_central_derivative_circular_unit.py)

## 6. 原坐标的另一颗素强迫中央素因子落在指定子群之外

令正整数 \(R\) 由 \(R^p=(a^p+b^p)/(p(a+b))\) 确定，则 \(-c=nR,\ n^p=p(a+b)\)，且 \((n,R)=1\)。本节 \(q\) 始终表示 \(R\) 的素因子；另取奇素 \(\ell\ne p\)、\(\ell-1\mid p-1\)，置 \(b_0=v_\ell(p-1),\ N=\ell^{b_0+1}\)。此时 \(p\equiv1\bmod\varphi(N)\)，所有单位 \(u\) 满足 \(u^p\equiv u\bmod N\)。又 \(p\nmid\ell-1\)，故 \(\ell\nmid R\)。原整数等式给
\[
 R\equiv
 \begin{cases}
 1 &\ell\mid c,\\
 p^{-1} &\ell\nmid abc,\\
 \big(p(1+a/b)\big)^{-1} &\ell\mid a,\\
 \big(p(1+b/a)\big)^{-1} &\ell\mid b
 \end{cases}\pmod N.                                                   \tag{9}
\]
在第一行，原方程模 \(\ell\) 给 \(\ell\mid s=a+b\)，且 \(v_\ell(s)=p v_\ell(c)\) 由升指数得到。将整系数多项式 \((a^p+b^p)/(a+b)\) 在 \(b=-a+s\) 展开，其常数项为 \(p a^{p-1}\)。故 \(R^p\equiv a^{p-1}\equiv1\bmod N\)，因为 \(p v_\ell(c)\ge b_0+1\) 且 \(p\) 在模 \(N\) 可逆。其余三行的 \(s\) 均是单位。第二行用 \(a^p+b^p\equiv s\bmod N\)；第三行用 \(a^p\equiv0,\ b^p\equiv b\bmod N\)。最后一行交换两坐标即可。对 \(\ell=2\) 改取 \(b_0=v_2(p-1), N=2^{b_0+2}\)，所有奇单位仍满足 \(u^p\equiv u\bmod N\)。此时只出现第一、三、四行，证明相同，且 \(2\mid c\) 时 \(v_2(s)=p v_2(c)\) 由奇数指数的差商得到。

若 \(\ell\nmid c\)，约化模 \(\ell\) 总有 \(R\equiv p^{-1}\bmod\ell\)。因此对任一乘法特征 \(\chi\) 及素数 \(r\)，若 \(\chi(p)\) 的阶具有 \(r\) 部分 \(r^d,\ d>0\)，必有 \(q\mid R\)，令 \(w_q=v_q(R)\)，使
\[
              v_r(\operatorname{ord}\chi(q))-v_r(w_q)\ge d .           \tag{10}
\]
因为 \(\chi(R)=\prod_{q\mid R}\chi(q)^{w_q}\) 在有限循环群中。尤其 \(p\equiv2\bmod3,\ 3\nmid c\) 时，有一颗 \(w_q\) 为奇数且 \(q\equiv1+4p^2\bmod6p^2\) 的中央素。这里结合了 \(q\equiv-1\bmod3\)、\(q\equiv1\bmod p^2\) 及奇偶性。

若 \(\ell\nmid abc,\ b_0\ge1\)，则 (9) 给 \(v_\ell(R^{\ell-1}-1)=b_0\)。将 \(R=\prod q^{w_q}\) 代入并对 \(q^{(\ell-1)w_q}-1\) 升指数，得到至少一颗真正的中央素
\[
 \boxed{\displaystyle
       q\equiv1\bmod p^2,\qquad
       v_\ell(q^{\ell-1}-1)+v_\ell(w_q)\le b_0 .}                     \tag{11}
\]
若 \(\ell\mid a,\ b_0\ge1,\ v_\ell(a)\ne b_0\)，第三行给 \(v_\ell(R-1)=\min(b_0,v_\ell(a))\)，因为 \(p(1+a/b)-1=(p-1)+p a/b\) 的两项赋值不同。对奇 \(\ell\)，可将 (11) 右端换为该最小值；\(\ell\mid b\) 同理。特别地，\(\ell=3,\ 3\nmid abc\) 时，每个 \(p\ge5\) 都有 (10) 或 (11) 的非平凡限制。第三行也说明，在 \(R\bmod N\) 既不是 \(1\) 又不是 \(p^{-1}\) 时，\(\ell\mid ab\) 且非单位坐标与另一坐标之比被确定模 \(N\)。

**两种局部逆命题。** 固定一件正的整数 \(R\) 素于奇素 \(\ell\)。在 \(\ell\nmid abc\) 的分支，存在满足费马等式、三个线性幂等式和指定 \(R\) 的精确 \(\mathbf Z_\ell\) 单位点，当且仅当 \(R\equiv p^{-1}\bmod N\)。充分性中，\(\mathbf Z_\ell^\times\) 的 \((p-1)\) 次幂像恰为 \(1+N\mathbf Z_\ell\)，这是单位群的 Teichmüller 分解和对数给出的。故可取 \(a=b\) 使 \(a^{p-1}=pR^p\)。令 \(n^p=2pa,\ c=-nR\)，则 \(c^p=-2a^p\)。因取 \(p\) 次幂是 \(\mathbf Z_\ell^\times\) 的自同构，且 \(c/a\equiv-2\bmod\ell\)，两侧的 \(a+c,b+c\) 都是可开根的单位。

在 \(\ell\mid c\) 的分支（含 \(\ell=2\) 及其上述 \(N\)），对任给的 \(d\ge1\)，存在取 \(v_\ell(c)=d\) 的精确局部点，当且仅当 \(R\equiv1\bmod N\)。取 \(n=\ell^d,\ c=-nR,\ s=n^p/p\)，并取单位 \(u\) 使 \(u^{p-1}=R^p\)。在二处用 \(\mathbf Z_2^\times=\{\pm1\}(1+4\mathbf Z_2)\) 得到相同的幂像描述。多项式 \(G(X)=(X^p+(s-X)^p)/(ps)\) 在 \(\mathbf Z_\ell[X]\) 中系数整：逐项二项展开可消 \(s\)，而 \(p\) 是单位。更有 \(G(X)\equiv X^{p-1}\bmod\ell^{pd}\) 成立于系数环。故 \(v_\ell(G(u)-R^p)\ge pd>2b_0\)，且 \(v_\ell(G'(u))=b_0\)。由 Hensel 引理取单位 \(a\) 使 \(G(a)=R^p\)，置 \(b=s-a\)。于是费马式成立，另两件线性和是可开 \(p\) 次根的单位。两种逆命题只保证在所指定 \(\ell\) 的局部实现。

**素数复核。** \(p=7,\ q=331339,\ z=195851\) 时，\(q\equiv1\bmod49,\ q\equiv4=7^{-1}\bmod9\)，式 (3) 对全部六个非零 \(j\) 均通过，\(v_3(q^2-1)=1=v_3(p-1)\)。单取 \(R=q\) 即在 \(\ell=3\) 通过全单位分支且 (11) 取等。\(p=11,\ q=2663\) 的唯一取向对为 \(\{2,9\}\)，且 \(q\equiv-1\bmod3\)，也通过对应的全单位分支。这些数值同时检验指定的两个局部素位；对 \(p=7\) 等具体指数，其他原坐标约束仍适用。对任何固定 \(p^k\) 及素于 \(p\) 的辅助模数 \(M\)，圆分单位根式的正规域与 \(\mathbf Q(\mu_{p^k})\) 的合成只在 \(p\) 可能分歧，与 \(\mathbf Q(\mu_M)\) 无交，因为交域在所有有理有限素均不分歧。故即使指定全部圆分单位分裂并令 \(q\equiv1\bmod p^k\)，仍可按 Chebotarev 同时实现任意与 \(M\) 互素的物理剩余类。这正区分了 (9)–(11) 对**实际乘积**的制约与对单颗候选素的筛选。[整数余数、模拟局部点与两颗实素](verify_second_case_central_derivative_circular_unit.py)
