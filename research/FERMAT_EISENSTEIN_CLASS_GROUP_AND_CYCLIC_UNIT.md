# 第一情形的三等分矩、普通类群分量与一个显式分裂域

这个显式域在唯一的 \(\varepsilon\omega^2\) 射线类域塔中是第一层。续稿给出每个非空标记方向在整座塔中的非零读数，并定量给出至少两颗实际素停止完全分裂的层数。[射线类域塔及方向理想](FERMAT_EISENSTEIN_RAY_TOWER_AND_VISIBLE_DIRECTIONS.md)

设 \(p\ge5\) 为素数，\(F=\mathbb Q(\sqrt{-3})\)，\(K=\mathbb Q(\zeta_p)\)，\(E=FK\)，\(\varepsilon\) 为模三的非平凡字符，\(\omega\) 为模 \(p\) 的 Teichmüller 字符。\(A_E\) 表示 \(E\) 的普通理想类群的 \(p\) 主部分，\(A_E^\chi=e_\chi A_E\)。取 \(s^2-s+1=0\)，\(\zeta=\zeta_p\)，构造
\[
 C_p(s)=\prod_{i=1}^{p-1}(1-s\zeta^i)^i,\qquad L_p=E(\sqrt[p]{C_p(s)}).
                                                                            \tag{1}
\]
下面证明 \(L_p/E\) 对每个 \(p\) 都有次数 \(p\)。若有本原第一情形反例，\(L_p\) 是字符 \(\varepsilon\omega^2\) 上**唯一**的普通不分歧 \(p\) 次扩张，且对称整数 \(V=a^{2p}+a^pb^p+b^{2p}\) 的每颗素因子在 \(E\) 的所有上素均在此处分裂。对其他偶权，三等分矩还给出普通类群各分量的确切阶数。

## 1. 三等分区间的精确字符公式

置 \(m=\lfloor p/3\rfloor\)。对偶数 \(2\le n\le p-3\)，在 \(\mathbb Z_p\) 中记 \(T_n=\sum_{v=1}^m\omega(v)^{-n}\)，其模 \(p\) 约化为 \(S_n=\sum_{v=1}^m v^{-n}\)。用本原字符的广义伯努利数，有精确等式
\[
              B_{1,\varepsilon\omega^{-n}}
                    =-2\varepsilon(p)\omega(3)^{-n}T_n .                       \tag{2}
\]
事实上字符的导子为 \(3p\)。在定义和 \((3p)^{-1}\sum_{a=1}^{3p}a\varepsilon(a)\omega(a)^{-n}\) 中，以 \(a=u+jp\) 分组，\(1\le u<p,\ 0\le j\le2\)。每组的三项 \(\varepsilon\) 之和为零，故只剩系数 \(\frac13\sum_j j\varepsilon(u+jp)\)。按 \(u\bmod3=0,1,2\)，这个系数在 \(p\equiv1\bmod3\) 时依次是 \((-1,-1,2)/3\)，在 \(p\equiv2\bmod3\) 时是 \((1,-2,1)/3\)。因为 \(n\) 偶，\(u\) 与 \(p-u\) 的 Teichmüller 项相同，而全和为零，因为 \(\omega^{-n}\) 非平凡。于是两种情形分别得到负二倍及正二倍的三的倍数那组，证明 (2)，包括任意 \(p\) 进精度。

普通相对类数公式立即给出
\[
 v_p(h^-(E))-v_p(h^-(K))
                    =\sum_{n=2,4,\ldots,p-3}v_p(T_n).                          \tag{3}
\]
新增的奇字符恰是 \(\varepsilon\omega^{-n}\) 的这些权和 \(n=0\) 的 \(\varepsilon\)。后者用本原导子三计算，\(B_{1,\varepsilon}=-1/3\)。两域的根单位数之比为三，Hasse 单位指数是 1 或 2，故这些常数在 (3) 中都无贡献。各 \(T_n\) 非零由奇本原字符的相对类数乘积非零给出。[阿贝尔数域的相对类数公式](https://www.numdam.org/item/10.5802/jtnb.1195.pdf#page=3)

若要区分同一类群中的不同分量，Mazur–Wiles 的逐字符公式给出
\[
                   |A_E^{\varepsilon\omega^n}|=p^{v_p(T_n)} .                 \tag{4}
\]
这里 \(\chi=\varepsilon\omega^n\) 是阶数与 \(p\) 互素的奇字符，\(\chi,\omega\chi^{-1}\) 都在 \(p\) 分歧，故都满足定理的局部条件，字符值环为 \(\mathbb Z_p\)。从字符切出的子域扩到 \(E\) 的次数素于 \(p\)，故延拓和范数在该分量上给同构。亦可采用 Rubin 给出的圆分 Euler 系统证明。[Rubin，定理 3.4.6 与推论 3.4.7](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=65)

对本原第一情形反例，前稿证明 \(2\le n\le M_p\) 的全部偶阶 \(S_n=0\)，其中 \(M_p=\min(p-3,\max(52,N_p))\)，\(N_p\) 为满足 \((3n)^{12n^2}<p\) 的最大正偶数，空集取零。故 (3) 强迫相对的 \(p\) 赋值至少为 \(M_p/2\)。(4) 进一步强迫 \(A_E/pA_E\) 有至少 \(M_p/2\) 个独立的、在 \(\operatorname{Gal}(E/K)\) 取负号的奇字符方向。特别地 \(p\ge59\) 时至少有 26 个。此处的独立性使用逐字符公式。[连续消失定理及其证明](FERMAT_DYADIC_CUMULANTS_AND_CONSECUTIVE_MOMENTS.md) · [前 26 阶的有限结式](FERMAT_ROTATED_RESULTANTS_AND_COMPLEMENTARY_BRANCH.md)

## 2. 六次单位根给出的全局非零类

每个 \(1-s\zeta^i\) 都是单位，因为 \(s\zeta^i\) 的阶为 \(6p\)，\(\Phi_{6p}(1)=1\)。在 \(E^\times/E^{\times p}\) 中，\(\sigma_t(\zeta)=\zeta^t\) 使 \([C_p]\) 乘 \(t^{-1}\)，由乘积下标置换即得。固定 \(\zeta\) 而交换 \(s,s^{-1}\) 的自同构使 \([C_p]\) 取负。确切地，用
\(1-s^{-1}\zeta^i=-s^{-1}\zeta^i(1-s\zeta^{-i})\)，及 \(\sum i\equiv\sum i^2\equiv0\bmod p\) 即得。故其字符为 \(\eta=\varepsilon\omega^{-1}\)，两种 \(s\) 给同一个域。

**非零性的证明。** 用 \(F\) 的 Bloch 群中的六次根符号 \([s^p]_{\!B}\)。因 \(1-s^p=(s^p)^{-1}\)，它的外积边界为零。在 Burns、de Jeu、Gangl、Rahm、Yasaki 的修正 Bloch 群约定中，取二倍即可同时处理符号边界的二挠。该文在 \(F\) 的四面体上算得交比 \(s\)，稳定子阶为 12，且有理校正项为零。因此其几何元为 \(2[s]_{\!B}\)，在无挠不可分解 \(K_3(F)\) 中生成指数为 \(|K_2(O_F)|\) 的子群。对共轭根同样成立。此处 \(|K_2(O_F)|\) 没有大于三的素因子。不同 Bloch 群约定在 \(p\ge5\) 的局部化后相同。于是 \([s^p]_{\!B}\) 对每个 \(p\ge5\) 在 \(B(F)/p\) 非零。[几何元的指数，推论 4.10](https://arxiv.org/pdf/1909.09091#page=30) · [四面体、交比与稳定子，第 5.2.5 节](https://arxiv.org/pdf/1909.09091#page=36) · [两种群的比较，定理 3.23](https://arxiv.org/pdf/1909.09091#page=22) · [Belabas–Gangl，已知的虚二次整环 \(K_2\)](https://math-sites.uncg.edu/sites/yasaki/data/k3gens/docs/K2.pdf#page=19)

Calegari、Garoufalidis、Zagier 的定理 1.2 给单射 \(R_\zeta:B(F)/p\to E^\times/E^{\times p}\)。这里 \(F\) 不含 \(\mu_p\)，且 \(p\nmid6\,\mathrm{disc}(F)|K_2(O_F)|\)。在其乘积公式中，\(s^p\) 的 \(p\) 次根 \(s\) 已在 \(F\) 内，乘积是 \(C_p(s)/D_\zeta(1)\)，其中 \(D_\zeta(1)=\prod_{i=1}^{p-1}(1-\zeta^i)^i\)。把 \(i,p-i\) 成对，残留的 \(\zeta\) 指数是 \(\sum_{i=1}^{(p-1)/2}i^2\equiv0\bmod p\)，故 \(D_\zeta(1)\) 是 \(p\) 次幂。又 \(C_p\) 已有 \(\omega^{-1}\) 权，因此其类就是定义中该权的唯一提升。得 \([C_p]\ne0\)，并由 Kummer 对偶得 \(\operatorname{Gal}(L_p/E)\) 的字符为 \(\omega\eta^{-1}=\varepsilon\omega^2\)。这也说明此 \(p\) 次根独立于任意从 \(K^\times/K^{\times p}\) 拉到 \(E\) 的根式空间。[Calegari–Garoufalidis–Zagier，定理 1.2、注 1.4 与公式 (8)–(9)](https://people.mpim-bonn.mpg.de/stavros/publications/calegari-unit.pdf#page=3)

## 3. 当地开根与普通类群的循环性

对所有 \(p\ge5\) 有
\[
 \begin{aligned}
  C_p(s)\in E_v^{\times p}\ (\text{每个 }v\mid p)
   &\ \Longleftrightarrow\ S_2=0,\\
  A_E^{\varepsilon\omega^2}
   &\ \simeq\mathbb Z/p^{v_p(T_2)}\mathbb Z .                                  \tag{5}
 \end{aligned}
\]
第一行可直接由局部单位过滤计算。确实 \([C_p]=(p-1)e_{p-2}[1-s\zeta]\)。在 \(p\) 的各完备化中，权 \(p-2\) 的单位类由第 \(p-2\) 层首项决定。该首项乘以非零常数后是 \(\log((1-se^Z)/(1-s))\) 的第 \(p-2\) 阶形式导数。写 \(q=-s\) 为三次本原单位根及 \(l_k(q)=(d/dZ)^k\log(1-qe^Z)|_{Z=0}\)。用 \(1+qe^Z=(1-q^2e^{2Z})/(1-qe^Z)\) 和 \(q^{-1}=q^2\)，对奇 \(k\ge3\) 得本导数为 \(-(2^k+1)l_k(q)\)。在 \(k=p-2\) 乘数为 \(-3/2\bmod p\)。又 \(l_{p-2}(q)=-(1-q^p)^{-1}\sum_{u=1}^{p-1}q^u/u^2\)。按模三分组并用 \(u,p-u\) 对称，这个和是 \(3^{-2}S_2\) 乘一个非零常数。因而开根等价于 \(S_2=0\)，在分裂和惰性两种情形均成立。非 \(p\) 素处单位开根皆不分歧。[局部系数和三等分和的推导](FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md#4-三等分倒数幂和)

为证第二行的**循环性**，应用 Keune 的单射（见下引论文引理 3.5 的证明）
\[
  \bigl(\operatorname{Pic}(O_E[1/p])/p\bigr)_{\omega^{-1}}
                    \hookrightarrow K_2(O_F)/p=0 .
\]
下标先只对 \(\operatorname{Gal}(E/F)\) 取商。其阶 \(p-1\) 素于 \(p\)，故商与等型分量一致。由于 \(p\) 在 \(E/F\) 每处完全分歧，删去的各素类在该群作用下全固定，删素不影响 \(\omega^{-1}\ne1\) 的分量。因此 \(A_E^\eta=0\)。由伪单位到根理想类的正合列，每个 \(\eta\) 权的不分歧根式都是单位模 \(p\) 次幂。该权的全局单位空间只有一维。事实上由 Dirichlet 单位定理，每个非平凡偶字符在单位格的有理表示中恰出现一次。因 \(p\nmid [E:\mathbb Q]\) 且各字符取值于 \(\mathbb Z_p\)，积分投影后模 \(p\) 仍如此，\(\mu_p\) 又只有 \(\omega\) 权。故这条直线由 \([C_p]\) 张成。通过不分歧 Kummer 对偶，\(A_E^{\varepsilon\omega^2}/p\) 至多一维。结合 (4) 即得 (5)。特别地，若 \(S_2=0\)，该分量唯一的 \(p\) 次类域就是 \(L_p\)。[Keune 单射与删去 \(p\) 处的正合列](https://people.mpim-bonn.mpg.de/stavros/publications/calegari-unit.pdf#page=20)

## 4. 对称整数的全部真实素

现在假定 \(a^p+b^p+c^p=0\) 有本原非零整数解。两种情形中，对每颗 \(\ell\mid V,\ \ell\ne p\)，以及 \(E\) 中任一 \(\mathfrak Q\mid\ell\)，都有
\[
                         \operatorname{Frob}_{\mathfrak Q}(L_p/E)=1 .           \tag{6}
\]
选择一条正规化分母 \(A+B\) 不被 \(p\) 整除的边。其理想 \((A+\zeta B)\) 为 \(p\) 次幂，故 \([A+\zeta B]\) 为伪单位。权 \(p-2\) 的奇单位分量为零，根理想类在该权也由 Herbrand 定理及 \(B_2=1/6\) 消失。于是 \(\prod_{i=1}^{p-1}(A+\zeta^iB)^i\) 是 \(K\) 中的 \(p\) 次幂。在 \(\mathfrak Q\) 处，取 \(\xi=\bar\zeta\)，\(\psi\) 为以 \(\xi\) 标定的幂剩余符号。\(A/B=\rho\xi^u\) 对某个三次根 \(\rho\) 成立，因为 \((A/B)^p\) 是三次根。令 \(P(i)=\psi(\rho+\xi^i)\)，其全和为零，因为 \(\prod_i(\rho+\xi^i)=1+\rho^p\) 为阶素于 \(p\) 的单位根。因此 \(\sum_i iP(i)\) 对平移下标不变。由刚才的全局 \(p\) 次幂知它等于零。若 \(\ell\ne3\)，\(-\rho^{-1}\) 是 \(s\) 或 \(s^{-1}\) 的约化，故正是 \(\psi(C_p)=0\)。若 \(\ell=3\)，三次根约化为一、六次根约化为负一，同一证明成立。[三条边的伪单位奇权支撑](FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md#1-同一函数在三个中心的展开)

第一情形强迫 \(S_2=0\)，且小阶引理给 \(p\nmid V\)。由 (5)、(6)，若 \(G=A_E^{\varepsilon\omega^2}\)，则 \(V\) 上每颗素类投影均属于 \(pG\)。这里先取理想类的 \(p\) 主分量再投影。特别地，\(v_p(T_2)=1\) 时这些投影全为零。给定 \(p\)，只要某个必须整除 \(V\) 的素在 (1) 处检测到非零值，便排除了第一情形。[第一情形在 \(p\) 的小阶排除](FIRST_CASE_CYCLIC_CUBIC_UNITS.md#1-六次单位根例外的范围) · [二阶必要同余](FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md#3-消去三个有理比值)

例如若 \(\ell=6p+1\) 为素数，第一情形的素因子同余使 \(\ell\nmid abc\)。在 \(\mu_6\) 中三个元素和为零只能是三次根的一个轨道（\(\ell>7\)），所以 \(\ell\mid V\)。任选模 \(\ell\) 的 \(p\) 次本原根 \(\xi\) 和六次本原根 \(\bar s\)，有一个不涉及内部坐标的判据
\[
       \left(\prod_{i=1}^{p-1}(1-\bar s\xi^i)^i\right)^6
                  \not\equiv1\bmod\ell
        \quad\Longrightarrow\quad\text{指数 }p\text{ 的第一情形成立（无解）}.     \tag{7}
\]
任何只允许三次根轨道为非零 \(p\) 次幂坐标的 \(\ell=ep+1,\ p\nmid e,\ 3\mid e\) 都有相同判据，外层的 6 换为 \(e\)。此时必须有 \(\ell\nmid abc\)，由第一情形的权一素因子同余保证。

**实际类群的例子。** \(p=205129\) 时直接得 \(T_2/p\equiv364\bmod p,\ S_4=111177\bmod p\)。所以即使不假定费马点存在，(5) 也给出 \(A_E^{\varepsilon\omega^2}\simeq\mathbb Z/p\mathbb Z\)。取 \(\ell=18p+1=3692323\)，模 \(\ell\) 的原根为二。在上素 \(\zeta\equiv262144,\ s\equiv2120130\) 处直接取积得 \(C_p(s)^{18}\equiv284025\bmod\ell\)。因此这颗具体素理想在上述普通类群分量的投影生成整个分量。枚举 18 个单位根，\(x,-1-x\in\mu_{18}\) 只有 \(x=1572193,2120129\)，正好是两个三次本原根。于是第一情形将强迫 \(\ell\mid V\)，与 (6) 冲突。这给出独立于四阶倒数和的排除。

对 \(7\le p\le20000\) 且 \(6p+1\) 为素数的全部 559 对，(7) 的乘积无一等于一，包括通过 Granville 外部坐标条件的全部 61 对。这个枚举只证明所列有限范围。另以导子 \(3p\) 的原始和核对了 (2) 的 4045 个字符，精度取模 \(p^4\)。在六次根的二次剩余代数中独立比较了 2045 个当地导数与有限和，含分裂与惰性素。[可重做的整数核验](verify_marked_reciprocity_and_eisenstein_class.py)

## 5. 同一个整数的素在任意多个独立类域中分裂

取偶数 \(2\le n\le p-3\)，令 \(k=p-n,\ \eta_n=\varepsilon\omega^{1-n},\ \chi_n=\varepsilon\omega^n\)，置 \(D_n=e_k[1-s\zeta]\)。在 \(E^\times/E^{\times p}\) 中它有完整字符 \(\eta_n\)。这是因为交换 \(s,s^{-1}\) 等于把 \(\zeta\) 取逆再加上 \([-s^{-1}\zeta]\)，而 \(k\) 为大于一的奇数。指标为二的 \(D_2\) 与第 2 节的 \([C_p]\) 相差非零标量。

**固定权的判据。** 假设 \(p\nmid2^{n-1}+1\)，则
\[
                 D_n\ne0\quad\Longleftrightarrow\quad A_E^{\eta_n}=0.           \tag{8}
\]
在此非零情形，\(A_E^{\chi_n}\) 循环，阶由 (4) 给出。若 \(S_n=0\)，\(D_n\) 定义其唯一的普通不分歧 \(p\) 次子扩张。确实，置 \(t=-s\)，则 \(t\zeta\) 为 \(3p\) 次本原根，
\[
        [1-s\zeta]=(\sigma_2-1)[1-t\zeta],\qquad
        \sigma_2(t\zeta)=(t\zeta)^2 .
\]
在 \(\eta_n\) 权上乘数是 \(-2^{1-n}-1\)，按假设可逆。偶字符 \(\eta_n\) 的导子为 \(3p\) 且在 \(p\) 分歧。圆分单位的逐字符指数定理给出该权单位格中 \(e_{\eta_n}(1-t\zeta)\) 张成子格的指数的 \(p\) 部分为 \(|A_E^{\eta_n}|\)。其定义中的未除群阶的和与 \(e_{\eta_n}\) 相差 \(p\) 进单位。从字符切出的子域回到 \(E\) 也只引入素于 \(p\) 的次数。因单位格在该权秩一，遂得 (8)。若 \(A_E^{\eta_n}=0\)，第 3 节的伪单位正合列使 \(\chi_n\) 上的不分歧群至多循环。当地首项的计算将第 3 节的 \(k=p-2\) 换为 \(k=p-n\)，所得首项是 \((2^{1-n}+1)S_n\) 乘可逆常数，因此 \(S_n=0\) 时 \(D_n\) 在所有 \(p\) 处可开根。[Rubin，圆分单位的定义 3.2.2 和逐字符指数推论 3.2.4](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=54) · [任意偶阶的三等分局部公式](FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md#4-三等分倒数幂和)

**同时分裂的定理。** 对任意给定的正整数 \(d\)，对所有充分大的素数 \(p\)，第一情形的本原反例将强迫 \(V\) 的每颗素因子在 \(E\) 的每颗上素都完全分裂于同一个、只依赖 \(p,d\) 的普通不分歧扩张
\[
         E\bigl(\sqrt[p]{D_2},\sqrt[p]{D_4},\ldots,\sqrt[p]{D_{2d}}\bigr)/E,
                    \qquad\text{次数恰为 }p^d .                               \tag{9}
\]
取幂类的任意代表开根。更确切地，以下条件足够
\[
 p>2d+2,\qquad (6d)^{48d^2}<p,\qquad
 p\nmid\prod_{n=2,4,\ldots,2d}
             (2^{n-1}+1)\,|\operatorname{num}B_n|\,|K_{2n-2}(O_F)|.             \tag{10}
\]
此处各偶数次 \(K\) 群是固定数域整环的有限群，故最后一个条件对固定 \(d\) 仅排除有限个素。对实际指数，也可以用 \(n\le M_p,\ A_E^{\eta_n}=0\) 分别代替 (10) 的增长界和相应的 \(K\) 群条件。

为验证 \(D_n\ne0\)，把 Lim 定理 4.2(ii) 中的幂精度取一，扭转次数取 \(i=n-1\)。由于 \(1\le i<p-1\)，且 \(p\) 在 \(E/F\) 的分解群阶为 \(p-1\)，定理给出 \(\mu_p^{\otimes i}\otimes(\operatorname{Pic}(O_E[1/p])/p)^{\omega^{-i}}\) 到 \(K_{2i}(O_F)/p\) 的单射。在 (10) 下右边为零。第 3 节的删素论证照用，得 \(A_E^{\eta_n}=0\)，进而由 (8) 得 \(D_n\ne0\)。\(n=2\) 时，这也给第 2 节非零性的另一个证明，只用圆分单位指数及 \(K_2(O_F)\)。连续三等分矩定理与 (10) 给 \(S_n=0\)，所以这 \(d\) 个域都不分歧。它们的 Kummer 字符互异，故合成域的次数为 \(p^d\)。[Lim，定理 4.2(ii) 及偶数次群的有限性](https://arxiv.org/pdf/2210.00168#page=8)

为证明逐素分裂，取第 4 节的多项式 \(P(i)\) 及三行中心。若有两个中心不同，三条整数边容许的奇次数都在 \(\{1\}\cup(p-J)\)，其中 \(J\) 为偶不规则指标集。这给出 \(\deg P\le1+\max(\{1\}\cup(p-J))\)。若最高次数为奇数，它属于容许集。若最高次数为偶数且超过此界，则次高系数在两个中心都为零，相减迫使最高系数为零。(10) 排除所有不超过 \(2d\) 的不规则指标，故对这里的每个 \(n\) 有 \(\deg P<p-n\)。若三个中心相同，则都为零，因为三者和为零且 \(p\ne3\)。由 \(B_n\not\equiv0\bmod p\)，单条边的 \(p-n\) 次系数已经为零。这包括 \(\ell=3\)。投影到 \(k=p-n\) 的剩余符号就是这个系数，两种三次根取向只差号，遂得 (9) 的逐素断言。[三边的奇权支撑、平移及次数界](FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md#1-同一函数在三个中心的展开)

因此任意固定多重分裂条件可以同时施加到整个 \(V\)。完成反证仍须让真实素因子的理想类检测到其中一维，或另外排除它们的乘积取费马式规定的整数值。扩张次数的增长本身容许完全分裂素存在。
