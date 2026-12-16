# 第一情形三个原余因子的最大理想根在普通类群中的阶

设 \(p\ge11,\ a^p+b^p+c^p=0,\ p\nmid abc\)，三个坐标是本原非零整数。对三条循环边 \((A,B)\) 令 \(X_i=B+A\zeta,\ r_i=-A/B,\ y_i=r_i\bmod p,\ \eta_i=\omega(y_i)\)。在 \(K=\mathbf Q(\zeta_p)\) 中记 \(\zeta=\zeta_p,\ \lambda=\zeta-1\)，\(\omega\) 为 Teichmüller 提升，\(W_i>1\) 为 \(N_{K/\mathbf Q}(X_i)\) 的正 \(p\) 次根，\(d_i=\min_{q\mid W_i}v_p(v_q W_i)\)。有唯一整理想
\[
       \mathfrak b_i^{\,p^{d_i+1}}=(X_i),\qquad
       \mathfrak b_i=\prod_{q\mid W_i}
          \mathfrak q_{i,q}^{\,v_q(W_i)/p^{d_i}},\qquad
       \zeta=-B/A\bmod\mathfrak q_{i,q}.                              \tag{1}
\]
这是因各 \(X_i\) 的非平凡共轭在同一边内两两互素，每颗 \(q\mid W_i\) 完全分裂，仅有标记分支整除 \(X_i\)。目标是判断 \(\mathfrak b_i\) 自身的类，包含 \(d_i=0\) 的情形。下文给出权三、权五的三个理想类间全部线性关系，并把这两个普通类群分量已知的二次整除加强到含 \(d_i\) 的界。[各原边的局部精度及 \(W_i\) 的定义](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md#1-一个剩余类中的唯一零点) · [原有二次整除与支撑平移](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md)

## 1. 在同一个普通类群上计算三条边

GitHub 上正则素数证明蓝图的定理 4.7 在得到 \((X_i)=\mathfrak a_i^p\) 后，使用 \(p\nmid|\mathrm{Cl}(K)|\) 推出 \(\mathfrak a_i\) 主化。对本稿考察的 \(p\)，式 (2) 保留原理想的类，式 (4) 给出它何时为零。[正则素数证明蓝图，定理 4.7 的主理想化步骤](https://leanprover-community.github.io/flt-regular/blueprint/sect0004.html)

记 \(\mathcal A=\mathrm{Cl}(K)\{p\},\ \mathcal A_k=E_k\mathcal A\)，对奇数 \(3\le k\le p-2\) 置
\[
 E_k=\frac1{p-1}\sum_{u=1}^{p-1}\omega(u)^{-k}\sigma_u,\qquad
 \tau_k=E_k\zeta,\qquad J_k(z)=\frac{E_kz}{\tau_k}.
\]
这里 \(J_k:K_\lambda\to\mathbf Q_p,\ J_k(1)=0,\ J_k(\zeta^n)=\omega(n)^k\) 对 \(p\nmid n\) 成立。用 \(\zeta^u=(1+\lambda)^u\) 展开，\(\tau_k\) 模 \(\lambda^{k+1}\) 的首项为 \(\lambda^k/k!\)，因 \(u^{-k}\binom{u}{l}\) 在 \(l<k\) 时求和为零模 \(p\)。故 \(\tau_k\ne0\)，且 \(J_k(\mathcal O_{K_\lambda})=\mathbf Z_p\)，后式也可由整环的幂基直接读出。记
\[
       F_k(r)=J_k\log\frac{1-r\zeta}{1-r\zeta^{-1}} .
\]
对任意素于 \(\lambda\) 的理想 \(\mathfrak a\)，取 \(m>0,\ \mathfrak a^m=(v)\)，定义
\[
 \Lambda_k([\mathfrak a])=\frac{J_k(\log v)}{m}\bmod\mathbf Z_p
                                          \ \in\mathbf Q_p/\mathbf Z_p .
                                                                         \tag{2}
\]
当地单位先除去剩余单位根与 \(\mu_p\) 后可在 \(1+\lambda^2\mathcal O\) 取对数，故 \(J_k(\log v)\in\mathbf Z_p\)。任一整体单位 \(\epsilon\) 满足 \(\epsilon/\bar\epsilon\) 为单位根，因为它是每个复共轭绝对值都为一的代数整数。奇权上遂有 \(J_k(\log\epsilon)=0\)。两个 \(m\) 可换成一个公倍数，改换同类理想只给 (2) 加一个整数格中的元素。每个类都有素于 \(\lambda\) 的代表。因此 (2) 是普通类群同态，仅依赖该类的 \(\omega^k\) 分量。其在 \(c_i=E_k[\mathfrak b_i]\) 上的值为
\[
                    \Lambda_k(c_i)=
           \frac{F_k(\eta_i)}{2p^{d_i+1}}\bmod\mathbf Z_p .            \tag{3}
\]
先以 \(X_i=B(1-r_i\zeta)\) 代入 (2)，其有理因子的奇投影为零。由该边权一根在 \(q\mid AB\) 处的剩余阶，\(r_i=\eta_i\bmod p^{d_i+2}\)。当 \(r=\eta_i\bmod p^l,\ l\ge1\) 时，\((1-r\zeta)/(1-\eta_i\zeta)\in1+p^l\mathcal O\)，因为 \(y_i\ne1\)。对数落在 \(p^l\mathcal O\)，共轭分母亦然。故 \(F_k(r_i)-F_k(\eta_i)\in p^{d_i+2}\mathbf Z_p\)，证得 (3)。[该边单独给出的同余](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md#1-一个剩余类中的唯一零点)

若 \(\mathcal A_{p-k}=0\)，则 \(\Lambda_k\) 在 \(\mathcal A_k\) 上单射。可直接验证其 \(p\) 阶核。对 \(c\in\mathcal A_k[p]\) 取 \(\mathfrak a^p=(v)\)。各有限素赋值为 \(p\) 倍的元素模 \(p\) 次幂映到 \(\mathrm{Cl}(K)[p]\)，核为整体单位模 \(p\) 次幂。奇权 \(k\ge3\) 的这个单位核为零，所以 \(c\) 有唯一权 \(k\) 的幂类原像。可对 \(v\) 用模 \(p\) 的整数群环投影作代表，(2) 的零条件恰为 \(J_k\log v=0\bmod p\) 于此权。因为 \(E_k\log U_2=\tau_k\mathbf Z_p\)（\(U_2=1+\lambda^2\mathcal O\)，\(\tau_k\in\lambda^2\mathcal O\)），且当地根单位没有权 \(k\)，零条件等价于该代表在 \(K_\lambda\) 可开 \(p\) 次根。因此相应 Kummer 域处处不分歧。Kummer 对偶使这个域的群作用为 \(\omega^{1-k}=\omega^{p-k}\)；普通类域论及 \(\mathcal A_{p-k}=0\) 排除非平凡扩张。于是 (2) 的核没有非零 \(p\) 阶元，整个核为零。这个论证也表明镜像分量非零时，式 (3) 仍给同一同态，零值本身只把理想类放进其核。[伪单位正合列及对偶的具体字符](FIRST_CASE_PAIRED_SPECTRUM.md#1-全局伪单位的两个精确局部维数) · [Gras 对圆分费马问题中伪单位与反射的处理](https://arxiv.org/abs/1103.4458)

## 2. 权三和权五的确切阶及额外一位

对 \(k=3,5\) 有 \(\mathcal A_{p-k}=0\)。权三可用 Kurihara 推论 3.8，权五可直接用 Dutour Sikirić、Elbaz-Vincent、Kupers、Martinet 推论 7.1。因此对每条边及任意 \(z_i\in\mathbf Z\)，有
\[
\begin{split}
 \operatorname{ord}(E_k[\mathfrak b_i])
    &=p^{(d_i+1-v_p F_k(\eta_i))_+},\\
 \sum_i z_i E_k[\mathfrak b_i]=0
    &\Longleftrightarrow
       \sum_i \frac{z_i F_k(\eta_i)}{p^{d_i+1}}\in\mathbf Z_p .
\end{split}                                                            \tag{4}
\]
这里零取无穷赋值，正部取零。若 \(\eta_i=-1\)，则该边两个分量均为零，因为 \((1+\zeta)/(1+\zeta^{-1})=\zeta\)。对有限精度 \(d_i+1\) 取对数即可判断 (4)，无需先判定整个 \(p\) 进数是否为零。[Kurihara，推论 3.8](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf) · [权五镜像消失，推论 7.1](https://arxiv.org/pdf/1910.11598#page=20)

具体写 \(\eta=\omega(y),\ y\ne0,1\)，把 \((1-\eta\zeta)^p/(1-\eta)\) 展成 \(1+pG\)。其 \(\zeta^n\) 项在 \(G\bmod p\) 中系数为 \(-y^n/(n(1-y))\)（\(1\le n\le p-1\)）。有 \(F_k(\eta)=2J_k(\log(1+pG))/p\)，因而
\[
 \frac{F_k(\eta)}2\equiv-\frac1{1-y}\sum_{n=1}^{p-1}n^{k-1}y^n
 \equiv
 \begin{cases}
 -y(1+y)/(1-y)^3 & k=3,\\
 -y(1+y)(y^2+10y+1)/(1-y)^5 & k=5 .
 \end{cases} \pmod p .                                                 \tag{5}
\]
后一等式在 \(\mathbf F_p[X]\) 对 \((1-X^p)/(1-X)-1\) 施 \((X\,d/dX)^{k-1}\) 后代 \(X=y\) 即得。写 \(N_k=v_p|\mathcal A_k|\)，并令 \(S_3=\{i:y_i\ne-1\},\ S_5=\{i:y_i\ne-1,\ y_i^2+10y_i+1\ne0\}\)。则
\[
       N_k\ \ge\ 2+\max_{i\in S_k} d_i\qquad(k=3,5).                 \tag{6}
\]
两组 \(S_k\) 均非空。三个斜率在 \(y\mapsto1/(1-y)\) 下组成一个轨道，模 \(p\) 使用 \(a+b+c=0\)。若轨道有三点且不含 \(-1\)，至多两点是权五额外二次式的根。含 \(-1\) 时另两点为 \(2,1/2\)，其中在 \(2\) 的二次式等于 \(25\)。若轨道只有一点，则 \(y^2-y+1=0\)，故二次式等于 \(11y\)；在唯一可能的 \(p=11\)，六次本原单位根不存在。权三同理更直接。式 (4)、(5) 已给每个 \(i\in S_k\) 的理想类精确阶 \(p^{d_i+1}\)。

再说明 (6) 的最后一位。由单射，\(\mathcal A_k\) 循环且非零。原支撑平移稿式 (4) 对 \(R=k+1\) 给出，对每颗 \(\mathfrak q_{i,q}\) 有 \(D_{p-k}(\mathfrak q_{i,q})=0\)，因为 \(B_4,B_6\) 在此范围均正则。该稿第 3 节证明，由 \(\mathcal A_{p-k}=0\)，实圆分单位 \(v_{p-k}\) 在普通类域中给唯一检测 \(\mathcal A_k/p\mathcal A_k\) 的次数 \(p\) 字符。这些 \(D\) 正是它的逐素值。因此 (1) 保留任意实际重数后，仍有 \(E_k[\mathfrak b_i]\in p\mathcal A_k\)。一个阶 \(p^{d_i+1}\) 的元素位于这个循环群的 \(p\) 倍部分，群阶至少为 \(p^{d_i+2}\)。这证明 (6)。特别地，若 \(N_3=2\)，每条非对角边的 \(W_i\) 至少有一颗素因子的重数素于 \(p\)。若 \(N_3\le1\) 或 \(N_5\le1\)，第一情形已矛盾。项目已有对后一种排除的独立证明。[逐颗原支撑素的分裂及二次整除](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md#3-从支撑符号进入类群的-p-倍部分)

## 3. 去掉原重数以后可在每颗实际素上独立复算

对 \(q\mid W_i\) 取 (1) 所标记的素，令 \(\chi(x)\in\mu_p\) 约化为 \(x^{(q-1)/p}\)（零处取零）。置
\[
 \mathcal J_{i,q}=\sum_{x\in\mathbf F_q}\chi(x)\chi(1-x),\qquad
 T_k=\sum_{u=1}^{(p-1)/2}\omega(u)^{-k}.
\]
则在 \(\mathbf Q_p\) 中有确切等式
\[
  \sum_{q\mid W_i}\frac{v_q(W_i)}{p^{d_i}}\,
      J_k\log\mathcal J_{i,q}
      =\frac{T_k}{2p^{d_i+1}}F_k(r_i).                               \tag{7}
\]
此处保留 \(r_i\) 本身。对左侧除以 \(T_k\) 再取模 \(\mathbf Z_p\)，可用 \(\eta_i\) 取代 \(r_i\)，得到 (3)。事实上 \(\Theta=\sum_{u=1}^{(p-1)/2}\sigma_{u^{-1}}\) 满足 \((\mathcal J_{i,q})=\mathfrak q_{i,q}^{\Theta}\)。在 \(\sigma_{u^{-1}}\mathfrak q_{i,q}\) 的剩余是 \(\sum_x x^{M}(1-x)^M,\ M=(q-1)u/p\)。当 \(2M<q-1\) 时此和为零，当 \(2M>q-1\) 时只留一个非零二项式系数。\(\mathcal J_{i,q}\overline{\mathcal J}_{i,q}=q\) 使各非零赋值恰为一。这就直接验证了此处所需的 Jacobi 和理想式。在 (1) 施以 \(\Theta\) 再取 \(J_k\log\)，单位无贡献，得到 (7)。半和 \(T_k=(\omega(2)^k-2)B_{1,\omega^{-k}}\ne0\)，其中广义 Bernoulli 数的非消失来自奇原始特征的函数方程和 \(L(1,\chi)\ne0\)。恒等式可在 \(\sum a\omega(a)^{-k}\) 中以 \(2a\bmod p\) 换元验证。[Jacobi 字符与半和的原计算](FERMAT_DIVIDED_NORM_JACOBI_CHARACTER_AND_BRANCHES.md#2-对实际素因子求和的公式) · [GitHub 数学手稿中的 Dirichlet 非消失证明](https://github.com/leanprover-community/mathlib4/blob/cdb08df4ae069b7f33b0993a5042c7fb4d32b502/Mathlib/NumberTheory/LSeries/Nonvanishing.lean)

## 4. 六次斜率在其他奇权上的精确消去

对任意奇 \(3\le k\le p-2\)，若 \(\eta\) 的阶为六，有
\[
                   F_k(\eta)=(1+\omega(2)^k)F_k(\eta^2),
                       \qquad F_k(\eta^2)\ne0 .                      \tag{8}
\]
第一式将 \(1-\eta^2\zeta^2=(1-\eta\zeta)(1+\eta\zeta)\) 投影取对数，使用 \(-\eta=(\eta^2)^{-1}\)，以及由共轭得到的 \(F_k(\gamma^{-1})=-F_k(\gamma)\)。对第二式，写 \(\gamma=\eta^2\)，设相应加权 \(p\) 进对数和为零。Brumer 的定理使这些代数单位对数的任一有理基在代数系数上仍独立。每条有理关系清分母后给单位根乘积，故取任何复嵌入的对数绝对值都保留这些关系。把 \(\omega^k\) 送为模 \(p\) 的非平凡奇特征 \(\theta\)，就得到对 \(\gamma,\gamma^{-1}\) 两种嵌入的 \(\sum_u\theta(u)^{-1}\log|1-\gamma\zeta^u|\) 都为零。以模三的奇特征加权相加，所得为模 \(3p\) 的原始偶特征 \(\chi=\theta^{-1}\chi_3\) 的圆分对数和，至多差一非零特征值。该和为 \(-\mathfrak g(\chi)L(1,\bar\chi)\ne0\)，矛盾。此处特征 \(\theta\) 只需非平凡，模 \(p\) 即为原始。[圆分对数与原始 \(L\) 值的推导](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md#2-非对角单位根上的对数不为零) · [Brumer 原文](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

据此，六次斜率上的精确零值当且仅当 \(2^k=-1\bmod p\)。例如 \(p=19,\ y=8,12,\ k=9\) 给出两个精确零值。权三及权五在这些斜率非零，且在允许的 \(p\ge11\) 上由 (5) 可见都是单位。一般指数若要从 (6) 反证，仍需证明某条真实原余因子的幂深度超过相应普通类群容许的界，或用这些相同的标记素在 (7) 取得不相容的值。

## 5. 三个最大根的共同类数约束

令 \(u=b/a\bmod p,\ D=(u-1)(u+2)(2u+1),\ Q=u^2+u+1\)，并以 \([\mathfrak b_i]^-\) 记 \((1-\mathrm{conj})[\mathfrak b_i]/2\)。当 \(DQ\ne0\) 时有
\[
 \left\langle[\mathfrak b_i]^-:1\le i\le3\right\rangle
       \simeq\bigoplus_{i=1}^3\mathbf Z/p^{d_i+1},\qquad
 v_p(h^-(K))\ \ge\ i(p)+3+\sum_{i=1}^3 d_i ,                         \tag{9}
\]
其中 \(i(p)\) 是不规则偶指标个数。确实，以权 \(3,5,7\) 为行，对三个 \((X_i)\) 的主元取 \(J_k\log\)。模 \(p\) 得矩阵 \(M=(F_k(\eta_i)/2)\)。把 \(z=A/(A+B)=-y/(1-y)\) 代入，行值恰为 \(K_k(z)\)，这里 \(K_1(z)=z,\ K_{l+1}=z(1-z)K_l'\)。三条边的取向若与另一写法互换，奇权行值反号。原根理想稿式 (7) 所算行列式为 \(\pm4320D^2Q^3/[u(1+u)]^4\)，在本范围为单位。在 (3) 对三个 \([\mathfrak b_i]^-\) 的任一整数关系取此三个字符。由矩阵在 \(\mathbf Z_p\) 上可逆，关系系数的第 \(i\) 项必须被 \(p^{d_i+1}\) 整除。反过来 (1) 已给这些湮灭幂，证得直和。[三个主元矩阵及行列式](FERMAT_ORIGINAL_ROOTS_AND_EXTERIOR_IDEALS_AT_FINITE_LEVEL.md#4-第一情形的三个普通类与两个外部类)

行列式非零还给一个排列，使三行各有一个单位项且三项用完三条边。对其中 \(k=3,5\) 的两项已证 \(N_k\ge d_i+2\)。对 \(k=7\) 的单位项，(3) 给投影理想类阶恰为 \(p^{d_i+1}\)，此处阶的上界直接来自 (1)。若 \(\mathcal A_{p-7}=0\)，支撑平移可用 \(R=8\)，因为 \(B_4,B_6,B_8\) 都正则，故仍有该类属于 \(p\mathcal A_7\)，得到额外一位。若 \(\mathcal A_{p-7}\ne0\)，这个单位项使权七伪单位 \(X_i\) 的局部化非零。权七伪单位模 \(p\) 次幂同构于 \(\mathcal A_7[p]\)，其局部化核的维数是 \(\dim_{\mathbf F_p}\mathcal A_{p-7}[p]\)。因此 \(\mathcal A_7\) 至少需要两个生成元。既已有阶 \(p^{d_i+1}\) 的元素，总阶仍至少为 \(p^{d_i+2}\)。三行合计至少 \(6+\sum d_i\) 位；Herbrand–Ribet 对其余 \(i(p)-3\) 个不规则指标各给至少一位。它们位于不同奇特征分量，故得到 (9)。[一次局部化的核与镜像秩](FIRST_CASE_PAIRED_SPECTRUM.md#1-全局伪单位的两个精确局部维数) · [逐素平移中 \(R=8\) 的范围](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md#2-低端空缺消去高端单位符号)

当 \(D=0\) 时可以明确写出权三、五的关系。其余两条非对角边的斜率模 \(p\) 为 \(2,1/2\)，故两颗 Teichmüller 根互逆。令这些边为 \(i,l\)，并取 \(d_i\le d_l\)，则在两种权中都有
\[
 E_k[\mathfrak b_i]=-p^{d_l-d_i} E_k[\mathfrak b_l],\qquad
                   E_k[\mathfrak b_{\rm diag}]=0 .                   \tag{10}
\]
这是 (3)、(4) 及 \(F_k(\gamma^{-1})=-F_k(\gamma)\) 的直接等式。若 \(Q=0\)，则三个循环斜率相等，任意同样排序的两边在 (10) 的第一式中改取正号。这里两个退化轨道各自的结论均指最大理想根的原类。

在实际的 \(K=\mathbf Q(\zeta_{37})\) 中，取 \(\mathfrak q=(149,\zeta-16)\)。先在 \(\mathbf F_{149}\) 直接求 Jacobi 和，再在模 \(37^3\) 的圆分整环取投影对数，得到 \(\Lambda_5([\mathfrak q])=23/37\bmod\mathbf Z_{37}\)。另算实圆分单位 \(v_{32}\) 在同一标记的剩余符号，指数为 \(13\bmod37\)。在七颗有理素的 \(21\) 个标记上，两种算法所得分子与符号指数都相差同一个乘子 \(16\bmod37\)。同一程序另检验了 \(5724\) 个奇权对数的首位、\(192\) 个六次斜率恒等式和 \(504\) 个三边行列式。前一组普通素理想取自实际数域，所取的整数素因子作为 (2) 的检验使用。[普通理想类的两种数域计算及斜率复算](verify_ordinary_root_ideal_classes.py)
