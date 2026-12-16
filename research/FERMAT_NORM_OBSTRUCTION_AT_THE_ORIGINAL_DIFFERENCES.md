# 两个原坐标差的全局范数判据

设 \(p\ge5,\ p\mid c,\ a^p+b^p+c^p=0\)，三个整数非零、两两互素。令 \(D=a\) 或 \(b\)，以 \(D'\) 表示另外一个 \(p\) 单位坐标，\(x=D-c\)。先前已证明 \(x\) 是某个循环 \(p^2\) 次域的元素范数，且 \(x\) 的每颗整素因子都在更大的域 \(E_D\) 完全分裂。以下给出 \(x\) 在 \(E_D\) 中有元素范数原像的充要条件。在两侧，它们都只需同一个 \(p\) 次圆分底域上的计算。[逐素分裂及域的定义，式 (10)–(12)](FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md)

## 1. 三组有效素的分解群

取 \(a+c=m^p,\ b+c=v^p,\ p(a+b)=n^p\)。设 \(W_a=|b/m|,\ W_b=|a/v|,\ R=|c/n|\)。以 \(S_a,S_b,S_0\) 表示三者中重数 \(w_q\) 不是 \(p\) 倍的各颗素，称为有效素。它们两两不交，均为 \(1\bmod p^2\)。令 \(K_i\) 为对应字符 \(\chi_i\) 的域，\(Q_k\) 为有理 \(p\) 进圆分塔的 \(p^k\) 次层，\(F_k=Q_kK_aK_bK_0\)。在 \(F_2\) 的第一坐标使用算术字符
\(\Lambda(y)=\log_p(y^{p-1})/[p(p-1)]\bmod p^2\)。在有效 \(q\) 有 \(\Lambda(q)=p\kappa(q)\)，其中 \(\kappa(q)=(q^{p-1}-1)/[(p-1)p^2]\bmod p\)。按 \((\chi_a,\chi_b,\chi_0)\) 排列，Frobenius 在其余两个不分歧字符上的值如下。星号是惯性方向，表里只取模该方向的像。

| 素的支撑 | \(\chi_a\) | \(\chi_b\) | \(\chi_0\) |
| --- | --- | --- | --- |
| \(q\in S_a\) | \(*\) | \(2\kappa(q)\) | \(-\kappa(q)\) |
| \(q\in S_b\) | \(2\kappa(q)\) | \(*\) | \(\kappa(q)\) |
| \(q\in S_0\) | \(0\) | \(0\) | \(*\) |

事实上 \(q\mid W_a\) 给 \(b=0\bmod q\)，从而 \(\rho_b=(b+\zeta c)/(b+\zeta^{-1}c)\) 约化为 \(\zeta^2\)，而 \(\rho_0=-\zeta^{-1}(a+\zeta b)/(a+\zeta^{-1}b)\) 约化为 \(-\zeta^{-1}\)。涉及的各共轭分母均非零。当 \(q\mid W_b\)，取 \(a=0\bmod q\) 得 \(\zeta^2,-\zeta\)。当 \(q\mid R\)，取 \(c=0\bmod q\) 给两次一。对 \(\pm\zeta^j\) 应用权一根的 Frobenius 公式，得 \(j\kappa(q)\)。各行只有本组字符在单位上给非零映射，所以惯性恰为相应坐标线。最后，三个字符在 \(p\) 实际都分裂。写 \(e=p-1,\ h=v_p(c)\ge3\)，两个侧比在 \(1+(1-\zeta)^{he+1}O_{K_p}\)，中央比在深度 \((ph-1)e-1\)，其中 \(K_p=\mathbf Q_p(\zeta_p)\)。取权一投影后再开一次 \(p\) 次根，指定的 \(U_2\) 根的深度至多损失 \(e\)，所得仍大于 \(p\)。当地对数可再开一次根，且 \([K_p:\mathbf Q_p]=p-1\) 素于 \(p\)。[权一根、局部深度及 Frobenius 公式](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

当 \(h=3\)，三个字符都非零，两组侧有效素又各含一颗 \(\kappa(q)\ne0\) 的素。在[共同范数域的外平方公式 (3)](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md)中，令 \(e_a,e_b,e_0\) 对偶于三个字符。素 \(p\) 的分解群循环。在其他分歧处，圆分坐标在外平方中只看到模 \(p\) 的值，恒为零。因此所有当地外平方在 \(\bigwedge^2\operatorname{Gal}(F_k/\mathbf Q)\) 中的像恰张成
\[
          e_a\wedge(2e_b-e_0),\qquad e_b\wedge(2e_a+e_0).
 \tag{1}
\]
两者独立。全群外平方为六维，故对所有 \(k\ge1\)，\({\cal K}(F_k)\simeq\mathbf F_p^4\)。写 \(d\) 为 \(Q_1\) 的字符，一组对偶基是
\[
 d\wedge\chi_a,\quad d\wedge\chi_b,\quad d\wedge\chi_0,\quad
       (\chi_a-2\chi_0)\wedge(\chi_b+2\chi_0).
 \tag{2}
\]
最后一式各项系数按 \(ab,a0,b0\) 排列为 \(1,2,2\)，正好消去 (1)。于是在 \(F_k\) 处处为当地范数的数，要成为全局范数，可等价地在 (2) 所对应的四座双循环 \(p^2\) 次子域逐一检验。这些子域的分解群处处循环。此处给出的是实际范数类在子域间的映射。[范数类的函子性，Pollio 引理 11](https://arxiv.org/pdf/1307.5156#page=5)

## 2. 在 \(D-c\) 上逐点检验当地障碍

写 \(\chi_*=\chi_a-\chi_b-\chi_0\)，\(K_*\) 为其域，\(M=Q_1K_*\)。定义 \(E_D\) 为字符 \(\Lambda-p\chi_D,\chi_*\) 的共同域。若 \(\chi_*\ne0\)，则其群型为 \(C_{p^2}\oplus C_p\)，最大初等子域为 \(M\)。\({\cal K}(E_D)\to{\cal K}(M)\) 是同构，且二者均为 \(C_p\)。事实上在所有有效素处 \(Q_1\) 分裂，在 \(p\) 处 \(K_*\) 分裂，其余处不分歧，故 \(M\) 的分解群处处循环。将 \(E_D\) 的群投影到 \(M\) 在全群外平方上是同构，并把每个分解群满射到其像，因此也在当地像的商上给同构。若 \(\chi_*=0\)，三个互素导子均为空，\(E_D=Q_2\)，障碍群为零。下文凡含 \(\chi_*\) 的读数在此情形一律取零。

对 \(q\in S_D\) 令 \(z_q=-D/c\bmod q\)，这是其原根理想指定的本原 \(p\) 次单位根。则
\[
 D-c\text{ 处处为 }E_D/\mathbf Q\text{ 的当地范数}
 \quad\Longleftrightarrow\quad
             (1+z_q)^{(q-1)/p}=1\bmod q\quad(q\in S_D).               \tag{3}
\]
每个 \(q\mid D-c\) 已在 \(E_D\) 完全分裂，其余不分歧位的单位为当地范数。在 \(q\in S_{D'}\) 有 \(D=0\bmod q\)，故 \(D-c\equiv-c\bmod q\)，而 \(c\equiv D+c\) 是 \(p\) 次幂。在 \(q\in S_0\) 有 \(c=0\bmod q\)，故 \(D-c\equiv D+c\)。在 \(q\in S_D\)，\(D'=0\bmod q\) 给 \(c\equiv D'+c\) 是 \(p\) 次幂，且 \(D-c=-c(1+z_q)\bmod q\)。惯性在 \(\chi_*\) 上非零，阶恰为 \(p\)，当地单位范数恰为剩余域中的 \(p\) 次幂的原像。在 \(p\) 处 \(D-c\in\mathbf Q_p^{\times p^2}\)，实位分裂。这证明 (3)，也证明 \(D-c\) 在 \(M\) 处处为当地范数的条件完全相同。

已知 \(\sum_{q\in S_D} w_q\log_{z_q}((1+z_q)^{(q-1)/p})=0\bmod p\)，故只要 (3) 失败，同一侧就至少有两颗不同的有效素使它失败。当 \(p\ge7\)，写 \(J\) 为不规则偶权集。若 \(\{j\in J:j-2\in J,\ p+1-j\in J\}\) 为空，则每个有效侧素都使实圆分单位成为 \(p\) 次剩余。因 \(1+\zeta\) 只与实圆分单位 \(\zeta^{-1/2}(1+\zeta)\) 相差一个当地可开根的单位根，(3) 在两侧都自动成立。[加权和的证明，式 (7)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [逐素圆分单位判据，第 3.1 节](FERMAT_REGULAR_UNIT_COEFFICIENTS_ON_INTEGER_EDGES.md)

单在一个侧素处，原费马等式和三个线性整数的当地开根仍允许 (3) 失败。取 \(p=37,\ q=238207,\ z=151153\bmod q\)。此 \(z\) 有阶 \(37\)，且 \(37,1-z\) 均为 \(37\) 次剩余，而 \((1+z)^{(q-1)/37}=233589\ne1\bmod q\)。令 \(Z\) 为 \(z\) 在 \(\mathbf Q_q\) 的单位根提升。对任意 \(w\ge1\) 取 \(c=1,\ b=q^w,\ a=-Z(1+b^p)^{1/p}\)，根选为 \(1\bmod q\) 的 Hensel 根。则当地费马式成立，\(a+c,b+c,p(a+b)\) 都是当地 \(p\) 次幂，侧余因子根的赋值恰为 \(w\)，而 \(a-c\) 的剩余不为 \(p\) 次幂。这个局部点与上一段对同一组全局整数的逐素结论相区分。

## 3. 同一个圆分底域上的一个剩余值

这里先令 \(x\in\mathbf Q^\times\) 处处为 \(M/\mathbf Q\) 的当地范数，且 \(\chi_*\ne0\)。循环范数定理给 \(t\in Q_1^\times\) 使 \(N_{Q_1/\mathbf Q}t=x\)。选定 \(\tau\) 生成 \(\operatorname{Gal}(Q_1/\mathbf Q)\)。在 \(Q_1\) 的地方 \(w\)，令 \(\psi_w\) 为 \(M/Q_1\) 当地算术 Artin 映射的负值，与 \(\chi_*\) 的取向一致地识别到 \(\mathbf F_p\)。在 \(Q_1\) 不分裂的有理位，\(M/Q_1\) 当地平凡，因为 \(M\) 的当地群至多为循环 \(p\) 群，且其在 \(Q_1\) 的投影非零。在每个分裂有理位 \(\ell\)，列 \(w_i=\tau^{-i}w_0,\ i=0,\ldots,p-1\)，置
\[
        {\cal B}_*(x)=
          \sum_{\ell\ \mathrm{split\ in}\ Q_1}
             \sum_{i=0}^{p-1} i\,\psi_{w_i}(t)\quad\in\mathbf F_p .   \tag{4}
\]
每个内和中的 \(h_i=\psi_{w_i}(t)\) 满足 \(\sum_i h_i=0\)，因为 \(x\) 已是 \(K_*\) 的当地范数。这保证轮换 \(w_0\) 不改变 (4)。所有非零项只有有限多个。

**判据。** \(x\in N_M\) 当且仅当 \({\cal B}_*(x)=0\)。由 Hilbert 定理 90，同一有理范数的各原像为 \(t\,\tau(z)/z\)。记 \(d_i=\psi_{w_i}(z)\)。这样 \(h_i\) 变成 \(h_i+d_{i+1}-d_i\)。(4) 的改变量为 \(-\sum_w\psi_w(z)=0\)，故其值与原像无关。要消去所有 \(h_i\)，每个轨道需解 \(d_{i+1}-d_i=-h_i\)。当 \(h_i\) 可非零时当地像是整个 \(\mathbf F_p\)，此方程因 \(\sum h_i=0\) 有解。可取 \(d_0=0\)，并得 \(\sum_i d_i=\sum_i i h_i\)。添加常数不改变此和。在相对扩张分裂的轨道取全零。全局互反保证所有 \(d_w\) 可由同一个 \(z\in Q_1^\times\) 实现当且仅当总和为零。此时调好的 \(t\) 处处为 \(M/Q_1\) 的当地范数，循环范数定理给出全局原像。反过来只需取 \(t=N_{M/Q_1}(u)\) 即得零。改变 \(\tau\) 只使取值乘一个非零常数。[全局互反与范数核](https://kskedlaya.org/cft/sec_existence.html)

**把和式限制在三个原余因子上。** 仍取 \(x=D-c\) 并假定 (3)。令 \(h_1\) 为 \(Q_1\) 的普通类数，\(p\nmid h_1\)。事实上 \(Q_1/\mathbf Q\) 只有一个全分歧有限素 \(p\)，实位分裂，\(\pm1\) 均为范数。Chevalley 歧义类数公式给不变类群阶 \(p/p=1\)。非平凡有限 \(p\) 群受阶 \(p\) 群作用时必有非平凡不动点，因而整个类群的 \(p\) 部分为零。[Chevalley 公式，Chia-Fu Yu](https://arxiv.org/abs/1412.1458)

为每颗 \(\ell\mid x\) 在 \(Q_1\) 中任选上素 \(\mathfrak l\)，它的剩余次数为一。令 \(t_x\) 为 \(\prod_{\ell\mid x}\mathfrak l^{h_1 v_\ell(x)}\) 的生成元，调整符号使 \(N t_x=x^{h_1}\)。其支撑上的素全在 \(K_*\) 分裂。由 (4) 的可加性，得到有限公式
\[
 \boxed{\quad
 {\cal B}_*(x)=
   \frac{2}{(p-1)h_1}\sum_{q\in S_a\cup S_b\cup S_0}
      \epsilon_q w_q\sum_{i=0}^{p-1} i\,
      \log_{z_q}\!\left((t_x\bmod\mathfrak q_i)^{(q-1)/p}\right)
          \quad\bmod p .\quad}                                      \tag{5}
\]
这里 \(\epsilon_q=1,-1,-1\) 分别对应 \(S_a,S_b,S_0\)，每组的 \(z_q\) 依次取 \(-a/c,-b/c,-a/b\bmod q\)。\(\mathfrak q_i=\tau^{-i}\mathfrak q_0\) 在 \(Q_1\) 中，剩余域都规范识别为 \(\mathbf F_q\)。若取当地算术 Artin 的正值则整式变号。选此处的负值时，原根式在指定素的赋值 \(2w_q/(p-1)\bmod p\) 直接给 (5) 的正系数。\(p\) 处相对扩张已分裂，支撑外的不分歧素处 \(t_x\) 是单位，故所有其余项均为零。对 \(S_0\) 的赋值计算用 \((a+\zeta b)/(1-\zeta)\)，分母在 \(q\) 为单位。[带原重数的局部互反，式 (3)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

综上，对 \(D=a,b\) 各有
\[
     D-c\in N_{E_D}
          \quad\Longleftrightarrow\quad
           \text{式 (3) 逐素成立，且式 (5) 为零}.                    \tag{6}
\]
这在所有 \(h\ge3\) 成立。两侧共享 \(Q_1,\chi_*\) 和完全相同的三组带符号重数。两次计算所用的主理想生成元分别取自 \(a-c,b-c\)。第 2 节所引的不规则指标条件成立时，(6) 各侧只余一个 \(\mathbf F_p\) 等式。

## 4. 模五的数域实例与加法条件

以下取 \(p=5\)，直接算出 (4) 的非零值。例中给定两个互素整数与两座有理循环域，检验素分裂、\(5\) 进深度和加法关系这些条件能否单独消去全局障碍。

记 \(\vartheta_s(\ell)=\log_{\xi_s}(\ell^{(s-1)/5}\bmod s)\) 为导子 \(s\) 的五次字符。取 \(s=601,9851\)，分别用 \(\xi_{601}=423,\xi_{9851}=2234\)。令 \(E\) 为字符 \(\Lambda+5\vartheta_{601},\vartheta_{9851}\) 的共同域，\(M'=Q_1K_{\vartheta_{9851}}\)。于是 \([E:\mathbf Q]=125\)，\(M'\) 为它的最大初等子域。两颗素 \(7,193\) 都在 \(E\) 完全分裂。直接计算给
\[
 \begin{array}{c|rrr}
 \ell & \Lambda(\ell)\bmod25 & \vartheta_{601}(\ell)&\vartheta_{9851}(\ell)\\ \hline
 7&20&1&0\\
 193&0&0&0
 \end{array}
\]
两种温和字符均在 \(5\) 分裂。数 \(193\) 在 \(E/\mathbf Q\) 处处为当地范数。其唯一素因子已完全分裂，两个导子处它均为五次剩余，\(193^4=1\bmod125\) 又给 \(5\) 处的范数性。

在 \(Q_1\subset\mathbf Q(\zeta_{25})\) 取
\(\eta=\sum_{j\in\{1,7,18,24\}}\zeta_{25}^j\)。其最小多项式为
\(P(X)=X^5-10X^3+5X^2+10X+1\)，故 \(t=1-2\eta\) 有 \(N t=2^5P(1/2)=193\)。此多项式可由 \(\Phi_{25}\) 与 \(X-\sum Z^j\) 对 \(Z\) 取结式得到 \(P(X)^4\)，而 \(\eta\) 的五个不同共轭也由以下约化区分。在 \(q=9851\) 取 \(\zeta_{25}\mapsto169\)，其五次方为 \(2234\)。依次用 \(\zeta_{25}\mapsto169^{6^i}\) 的五个约化，得到
\[
 \begin{array}{c|rrrrr}
 i&0&1&2&3&4\\ \hline
 \eta&5834&1428&7342&5041&57\\
 t&8035&6996&5019&9621&9738\\
 \log_{2234}(t^{1970})&2&1&0&0&2
 \end{array}
\]
最后一行总和为零，加权和为 \(4\bmod5\)。除 \(9851\) 外，\(t\) 只可能在 \(193\) 的上素有非零赋值，该素在第二个字符分裂，自然无贡献。因此 \(193\notin N_{M'}\)，亦有 \(193\notin N_E\)。

现在取 \(A=8307,\ C=8500\)。有
\[
 \gcd(A,C)=1,\qquad 5^3\parallel C,\qquad A^4=1\bmod625,\qquad
 A+C=7^5,\qquad A-C=-193 .
\]
由 (2) 的幂范数定理应用于包含 \(E\) 的
\(Q_2K_{\vartheta_{601}}K_{\vartheta_{9851}}\)，且 \(7^4=1\bmod25\)，可知 \(A+C\in N_E\)。\(A-C\) 是处处当地范数，因 \(-1\) 是范数且刚算出的障碍非零，有 \(A-C\notin N_E\)。这样在两边的全部素因子都完全分裂、两数之差为 \(2C\)、且 \(C\) 的 \(5\) 进赋值恰为三时，那个全局障碍仍能出现。该例的字符是指定的 Dirichlet 字符。费马条件下的字符则由同一组三坐标产生，真实 \(S_a,S_b,S_0\) 上 (5) 的关系正是进一步下降可使用的额外输入。[幂范数定理 (2)](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md) · [本例、分解群行与最高层的复算](verify_fermat_norm_tower.py)

## 5. 在坐标差本身的素因子上检测同一个障碍

设 \(B/\mathbf Q\) 为一座 \(C_p^2\) 扩张，所有分解群均为循环群。可取 \(H/\mathbf Q\)，使其群为阶 \(p^3\)、指数 \(p\) 的 Heisenberg 群，最大阿贝尔子域为 \(B\)，且 \(H/B\) 在所有位不分歧。下面给出构造的存在性与分歧控制。

选定 \(B\) 的两个独立字符 \(\alpha,\beta\)。用 \((u,v,t)(u',v',t')=(u+u',v+v',t+t'+uv')\) 表示 Heisenberg 群。将 \((\alpha,\beta)\) 提升到这个群的障碍恰为 \(\alpha\cup\beta\in H^2(\mathbf Q,\mathbf F_p)\)，因为最后一个坐标所需的上链方程的右侧为 \(\alpha(g)\beta(g')\)。每一处两字符线性相关，且奇数 \(p\) 时一次类的杯平方为零。在 \(\mathbf Q(\zeta_p)\) 把 \(\mathbf F_p\) 识别为 \(\mu_p\)，由 Kummer 正合列与 Hilbert 定理 90，此类限制到该域后可在 Brauer 群中检测。局部全零，由 Albert–Brauer–Hasse–Noether 定理其限制为零。限制再核限制为乘 \(p-1\)，因此原类也为零。这给出连续提升；其像满射，因为两个投影独立的提升的交换子生成中心。[Albert–Brauer–Hasse–Noether 定理的证明](https://www.numdam.org/article/AST_1992__209__215_0.pdf)

在 \(B\) 的每个分歧素处，上层的分解群包含在一条直线的逆像里，故是指数 \(p\) 的阿贝尔群。有理局部单位群的指数 \(p\) 商至多一维，即使该素为 \(p\) 也是如此。所以惯性恰有阶 \(p\)，映到 \(B\) 的惯性是同构。在 \(B\) 不分歧但提升有额外分歧的素处，惯性在中心。对 \(s\ne p\)，非平凡中心惯性迫使 \(s=1\bmod p\)，可以用导子 \(s\) 的有理 \(p\) 次字符调整中心坐标，恰好消去这颗素的惯性。若 \(p\) 本身是额外分歧素，则其局部像同样在一条线的阿贝尔逆像里，使用导子 \(p^2\) 的圆分字符消去单位上的值。每次调整对别处的惯性均无影响。有限多次后取得所称 \(H\)。奇数阶也保证所有实位分裂。

对处处为 \(B\) 当地范数的有理数 \(x\)，在每个有限素 \(\ell\) 上取 \(B\) 的一个上素 \(w\)，记 \(f_\ell=f(w/\ell)\)。则 \(f_\ell\mid v_\ell(x)\)，且
\[
     \Gamma_H(x)=\sum_{\ell}\frac{v_\ell(x)}{f_\ell}
             \operatorname{Frob}_{w}(H/B)
       \ \in\operatorname{Gal}(H/B)\simeq\mathbf F_p,\qquad
             x\in N_B\ \Longleftrightarrow\ \Gamma_H(x)=0 .           \tag{7}
\]
由于 \(H/B\) 不分歧且位于中心，任选 \(w\) 得到的 Frobenius 相同。若 \(x=N_{B/\mathbf Q}(t)\)，在每个 \(\ell\) 有 \(v_\ell(x)=f_\ell\sum_{w\mid\ell}v_w(t)\)，故 (7) 的和就是主理想 \((t)\) 的 Artin 值，等于零。为证逆向，由塔稿式 (3) 的外平方公式知 \(|{\cal K}(B)|=p\)，只需证由此诱导的映射非零。取有理圆分域 \(P=\mathbf Q(\zeta_N)\) 包含 \(B\)，并使 \(N\) 为 \(B\) 的导子的倍数。因 \(H^{\rm ab}=B\)，交域为 \(B\)。可用 Chebotarev 取一颗 \(\ell\nmid N\) 在 \(P\) 分裂且在 \(H/B\) 具有指定的非零中心 Frobenius。这个有理数 \(\ell\) 在所有位是 \(B\) 的当地范数。它自身的素位完全分裂，在 \(B\) 的导子处用 \(\ell\equiv1\bmod N\)，在其余不分歧位是单位。因此 (7) 的和非零，证毕。[Chebotarev 密度定理，Milne 第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

取 \(B=M=Q_1K_*\)，\(\chi_*\ne0\)。选择上述一座 \(H_*\) 即可同时用于两侧。对 \(x=D-c\)，式 (3) 成立时，式 (6) 的最后一项等价于
\[
          \sum_{\ell\mid D-c}v_\ell(D-c)
               \operatorname{Frob}_{\ell}(H_*/\mathbf Q)=0
                \quad\text{于中心 }\operatorname{Gal}(H_*/M).       \tag{8}
\]
因为这些素全在 \(M\) 分裂，故 \(f_\ell=1\)，且它们不在 \(H_*\) 的导子支撑内。式 (5) 在三个互素余因子的素处检测，式 (8) 却只需坐标差本身的素。若前者非零，后者保证 \(D-c\) 中有一颗重数非 \(p\) 倍、在 \(E_D\) 完全分裂、在 \(H_*\) 不完全分裂的实际素。不同的允许提升 \(H_*\) 给出相同的消失判据。若两侧均满足 (3)，可直接对 \((a-c)/(b-c)\) 用 (7)，把两个差的中心读数相减。

## 6. 原余因子决定普通类群的整个余不变商

置 \(N=\#(S_a\cup S_b\cup S_0)\)，\(G_k=\operatorname{Gal}(F_k/\mathbf Q)\)。普通类群的余不变商是将每个理想类同它的全部 \(G_k\) 共轭相等同所得的商。当 \(h=3\)，对每个 \(k\ge1\) 都有
\[
  \boxed{\quad \operatorname{Cl}(F_k)_{G_k}
       =\operatorname{Cl}(F_k)\big/\langle\sigma C-C\rangle_{\sigma,C}
       \simeq(\mathbf Z/p)^{N+1}.\quad}                               \tag{9}
\]
其中四个商字符来自 (2) 的中心扩张。对那四个双循环子域分别按 §5 取 \(H_i\)，在 \(F_k\) 上合成。各个相对扩张经基变换仍不分歧。合成域在 \(F_k\) 上的群嵌入 \(\mathbf F_p^4\)，且在有理 Galois 群的中心。任取 \(G_k\) 的两元素并提升，交换子在这四个坐标的值正是 (2) 四个交错形式在这两元素上的取值。四形式独立，所以所有交换子生成 \(\mathbf F_p^4\)。由此相对群恰为 \(\mathbf F_p^4\)，也是整个有理扩张的交换子群。特别地，这个合成域的最大有理阿贝尔子域就是 \(F_k\)。

另对每个有效 \(q\) 加入 \(\mathbf Q(\zeta_q)\) 的唯一 \(p\) 次子域，和 \(Q_k\) 合成 \(P_k\)。有理字符按导子分解给 \(F_k\subset P_k\) 且 \([P_k:F_k]=p^{N-3}\)。因为每个 \(q\) 上 \(P_k/\mathbf Q\) 的惯性阶为 \(p\)，而该 \(q\) 已在 \(F_k\) 有惯性阶 \(p\)，这里没有新增惯性。在 \(p\) 处两者惯性阶同为 \(p^k\)。故 \(P_k/F_k\) 是普通类域中的初等扩张。它在有理数域上阿贝尔，与前一个中心扩张在 \(F_k\) 上线性无交。由此构造出维数 \(4+N-3\) 的中心不分歧初等商。

为证上界，取普通 Hilbert 类域中对应整个余不变商的 \(U/F_k\)。Artin 互反对共轭相容，故 \(U/\mathbf Q\) 为 Galois 扩张，且 \(W=\operatorname{Gal}(U/F_k)\) 位于 \(\widetilde G=\operatorname{Gal}(U/\mathbf Q)\) 的中心。由于 \(G_k\) 阿贝尔，交换子给出满射
\(\bigwedge^2 G_k\to[\widetilde G,\widetilde G]\)。在任一有限位，\(\widetilde G\) 的当地分解群的交换子映到 \(G_k\) 为一，且因剩余域扩张循环而属于惯性；\(U/F_k\) 不分歧，惯性与 \(W\) 交为一。因此每个当地分解群都是阿贝尔群，满射杀掉所有当地外平方像。由 (1) 或塔稿式 (3)，\(|[\widetilde G,\widetilde G]|\le p^4\)。

另一方面，\(U\) 的最大有理阿贝尔子域 \(A\) 包含 \(F_k\)，且 \(A/F_k\) 不分歧。于是 \(A/\mathbf Q\) 的惯性阶在 \(q\in S_a\cup S_b\cup S_0\) 为 \(p\)，在 \(p\) 为 \(p^k\)，其余有限素处为一。按 Kronecker–Weber 定理将 \(A\) 的每个字符分解成素数导子的局部分量。其在 \(q\ne p\) 的分量只能属于 \(\mathbf Q(\zeta_q)\) 的那条阶 \(p\) 字符线；在 \(p\) 的分量只能属于 \(Q_k\) 的字符群，因为 \(\mathbf Z_p^\times\) 的主单位群是 \(\mathbf Z_p\) 且其有限挠部分素于 \(p\)。故 \(A\subset P_k\)，得到
\[
    |W|=|[\widetilde G,\widetilde G]|\,[A:F_k]\le p^4 p^{N-3}.
\]
上下界相等，之前构造的初等商就是全部 \(W\)，即 (9)。这也确定了最大中心不分歧域本身为 \(P_k\prod_i H_i\)，与 §5 中允许的提升选择无关。[有理阿贝尔扩张与 Kronecker–Weber 定理](https://kskedlaya.org/cft/sec_kronweb.html)

同一上下界证明也适用于第一情形和第二情形的其余深度。若有 \(r\) 个非零余因子字符、共 \(N\) 颗有效素，取[塔稿式 (4)](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md) 中的可分解基，便得
\[
 \operatorname{Cl}(F_k)_{G_k}
       \simeq(\mathbf Z/p)^{\,N-r+\dim{\cal K}(F_k)} .                \tag{10}
\]
第一情形三字符均非零时最后一项由该稿式 (10) 明确给出。这里 \(N\) 只计数原重数非 \(p\) 倍的不同素。在 (9) 的最低深度，若能由同一费马点再得到一条独立于所列 \(N+1\) 条的普通不分歧不变字符，或一个阶 \(p^2\) 的此类字符，就会与这个精确上界矛盾。普通类群的非不变分量仍可能存在。

**相邻圆分层的两个映射。** 记上面求出的最大中心不分歧域为 \(U_k\)。所有可分解形式只用 \(G_k/pG_k=G_1\)，当地像在这个商中也与 \(k\) 无关，因而各层可取同一组 \(H_i\)。又 \(P_{k+1}=F_{k+1}P_k\)，故 \(U_{k+1}=F_{k+1}U_k\)。\(F_{k+1}/F_k\) 在 \(p\) 的上素全分歧，而 \(U_k/F_k\) 处处不分歧，所以两者交于 \(F_k\)。Artin 符号的范数相容性将类群范数对应到限制映射，给出
\[
 N_{F_{k+1}/F_k}:\operatorname{Cl}(F_{k+1})_{G_{k+1}}
       \overset{\sim}{\longrightarrow}\operatorname{Cl}(F_k)_{G_k},
 \qquad
 j_{F_{k+1}/F_k}:\operatorname{Cl}(F_k)_{G_k}
       \longrightarrow\operatorname{Cl}(F_{k+1})_{G_{k+1}},\quad j=0 .
 \tag{11}
\]
第二个映射由延拓理想诱导，因为先延拓再取范数等于乘 \(p\)，而 (10) 的群指数至多为 \(p\)。这说明扩张后的原理想类必落入共轭差所生成的子群；它在完整普通类群中的主化另需条件。

## 7. 哪些有理数是整座塔的范数

对尚待处理的 \(p\ge11\)，下式 (12) 的指数现已确定为 \(s_\infty=p\)。首个侧字符在 (13) 的和恰为 \(-(c/p^3)/a\bmod p\)，另一侧取其负值；在 \(h=3\) 两者均非零。还可由此求出反演 \(p\) 后类群余不变商的准确维数。[两侧非零值与全塔结论 (1)–(7)](FERMAT_WILD_PRIME_CLASS_AND_UNIVERSAL_NORMS.md)

在 \(h=3\) 时，[塔稿式 (5)、(11)](FERMAT_GLOBAL_NORMS_IN_THE_CYCLOTOMIC_TOWER.md) 给出
\[
 \bigcap_{k\ge1}N_{F_k}
    =\{\pm p^{s_\infty j}:j\in\mathbf Z\},\qquad s_\infty\in\{1,p\}.
 \tag{12}
\]
其中 \(s_\infty=1\) 当且仅当以下两项同时成立。

1. 对 \(q\in S_0\)，有 \((1-z_q)^{(q-1)/p}=1\bmod q\)，\(z_q=-a/b\bmod q\)。
2. 在 (2) 的四个双循环子域 \(B_i\) 上取 §5 的中心提升 \(H_i\)。对每个 \(i\)，\(p\) 的上素在 \(H_i/B_i\) 分裂。

只需检测 \(p\in N_{F_1}\)，因为 \(p^p\) 总是全塔范数。在侧素 \(q\in S_D\)，\(D'\equiv0,\ D\equiv-z_qc,\ c\equiv (D'+c)\bmod q\)，其中 \(c\) 是 \(p\) 次剩余，\(z_q\) 也是 \(p\) 次剩余。由 \(n^p=p(a+b)\equiv pD\bmod q\) 知 \(p\) 是 \(p\) 次剩余。在中央素 \(q\in S_0\)，有 \(c=0\bmod q,\ b\equiv v^p\) 且 \(n^p\equiv pb(1-z_q)\bmod q\)。故 \(p\) 是 \(p\) 次剩余当且仅当第一项成立。在 \(p\) 处所有温和字符分裂，而 \(p\) 是 \(Q_1\) 的范数，例如取 \(\pi=N_{\mathbf Q(\zeta_{p^2})/Q_1}(1-\zeta_{p^2})\)。至此第一项等价于 \(p\) 处处为 \(F_1\) 的当地范数。四个 \(B_i\) 在 \(p\) 的剩余次数都为一，故 (7) 对 \(x=p\) 的和恰各剩一个 Frobenius。再用 (2) 的四个障碍判据即得第二项。

对前两个 \(B_i=Q_1 K_D\)，甚至可以在一座只依赖 \(p\) 的圆分域里算出第二项所需的值。令 \(\tau\) 由 \(\zeta_{p^2}\mapsto\zeta_{p^2}^{1+p}\) 诱导，固定代数整数
\[
             V_p=\prod_{i=0}^{p-1}\tau^i(\pi)^i\in Q_1 .
\]
对每个 \(q\in S_D\) 在 \(Q_1\) 任选一处 \(\mathfrak q\mid q\)。将 \(t=\pi\) 代入 (4)，这座中心域在 \(p\) 的相对 Frobenius 为零的充要条件便是
\[
        \sum_{q\in S_D}w_q\log_{z_q}
          \big((V_p\bmod\mathfrak q)^{(q-1)/p}\big)=0\bmod p .
 \tag{13}
\]
这里乘掉了可逆的公共系数 \(2/(p-1)\)。\(\pi\) 的有理范数为 \(p\)，所以其余素位没有赋值贡献。还可直接核对 \(\tau(V_p)/V_p=\pi^p/p\)。在每个 \(q\in S_D\)，\(p\) 已为 \(p\) 次剩余，轮换 \(\mathfrak q\) 对应的轨道不影响 (13)。因此四项中心检验中的两个已落实到固定圆分数在两组原余因子上的带重数符号。
