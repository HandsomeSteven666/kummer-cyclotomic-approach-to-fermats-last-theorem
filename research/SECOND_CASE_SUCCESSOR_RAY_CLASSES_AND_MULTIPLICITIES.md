# 后继实范数的射线类判据与保重数下降

设 \(p\ge5\) 为素数，\(F=\mathbf Q(\zeta_p)^+\)，\(g=[F:\mathbf Q]=(p-1)/2\)，\(\mathfrak p\) 为 \(F\) 中唯一的 \(p\) 上素理想。下文的射线模只取有限素处。我们给出任一实态内两标签能否全局开根的有限判据，并用同一个射线群排除一个对每个指数都适用的第二情形子族。各结论允许 \(p\mid h(F)\)。

在固定的 \(F\) 中，已有实态的非高标签为 \(i\in(\mathbf Z/p)^\times/\{\pm1\}\)，共有 \(g\) 个。记高理想为 \(J_0\)，非高理想为 \(J_i\)，实范数为 \(n_i\)，右端理想为 \(X=J_0\prod_iJ_i\)，深度参数为 \(M\ge2\)。各因子两两互素，与 \(\mathfrak p\) 互素。对 \(i\ne j\) 有
\[
 \alpha_{ij}=n_i/n_j,\qquad (\alpha_{ij})=(J_i/J_j)^p,\qquad
 v_{\mathfrak p}(\alpha_{ij}-1)=N,\qquad N=(2M-1)p .                  \tag{1}
\]
此处 \(v_{\mathfrak p}(p)=g\)，为复圆分域中 \(\lambda\) 赋值的一半。若 \(\alpha_{ij}=r^p\) 于 \(F\)，则可取新坐标 \(r,-1\)，新参数 \(M'=2M-1,\ X'=J_0^2\)。右端素理想的支撑严格变小。共同分式理想可以非主。[实态、精确差值及严格下降，式 (1)–(4)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#1-实根理想状态与下降)

## 1. 任意实态上的开根充要条件

写 \(E=\mathcal O_F^\times\)，\(F_v=F_{\mathfrak p}\)，\(\mathcal U_b=1+\mathfrak p^b\mathcal O_{F_v}\)（\(b\ge1\)）。因绝对分歧指数 \(g<p-1\)，局部对数与指数在 \(\mathcal U_1\) 和 \(\mathfrak p\mathcal O_{F_v}\) 之间互逆，\(\mathcal U_b^p=\mathcal U_{b+g}\)。\(F_v\) 不含非平凡 \(p\) 次单位根。令
\[
  \mathcal L=\log(E^{p-1})\otimes_{\mathbf Z}\mathbf Z_p
       \ \subset\ \mathfrak p\mathcal O_{F_v},\qquad
  \mathcal L_{\rm sat}=(\mathcal L\otimes_{\mathbf Z_p}\mathbf Q_p)
                                      \cap\mathfrak p\mathcal O_{F_v}.
\]
第一式取对数像张成的 \(\mathbf Z_p\) 格。实圆分域的 Leopoldt 定理给此格秩 \(g-1\)。取 \(s\ge0\) 使 \(p^s\mathcal L_{\rm sat}\subseteq\mathcal L\)。于是
\[
 \epsilon\in E,\quad \epsilon^{p-1}\in\mathcal U_{(s+1)g+1}
                  \quad\Longrightarrow\quad \epsilon\in E^p.         \tag{2}
\]
事实上相应对数属于 \(p^{s+1}\mathcal L_{\rm sat}\subseteq p\mathcal L\)。由对数在全球单位的 \(p\) 进完备化上单射，该单位的指数向量全被 \(p\) 整除。实单位的挠部分为 \(\{\pm1\}\)，取 \(p\) 次幂在其上双射。也可以用任一满秩圆分单位对数子格计算 \(s\) 的上界，因为它和 \(\mathcal L\) 有相同的饱和格。[Brumer 关于阿贝尔数域单位的定理](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

置 \(b=sg+1,\ \mathfrak m=\mathfrak p^b\)，记 \(G=\mathrm{Cl}_{\mathfrak m}(F)_{(p)}\) 为有限射线类群的 \(p\) 主部。令 \(\pi\) 为到此主部的典范投影。对 \(z\in\mathcal O_{F_v}^\times\)，选择在 \(\mathfrak p^b\) 模下等于 \(z\) 的 \(z_0\in F^\times\)，定义 \(\delta(z)=[(z_0)]_{\mathfrak m}\)，取主理想的正号。不同提升给相同射线类。由 (1)，存在唯一的 \(\rho_{ij}\in\mathcal U_{N-g}\) 使 \(\rho_{ij}^p=\alpha_{ij}\)。

**定理 1。** 在每个实态上都有
\[
 \alpha_{ij}\in F^{\times p}\quad\Longleftrightarrow\quad
 \pi[J_i/J_j]_{\mathfrak m}=\pi\delta(\rho_{ij}).
                                                                    \tag{3}
\]
只需知道 \(\rho_{ij}\bmod\mathfrak p^b\)。由唯一性可从任意一个基准标签 \(j_*\) 计算每个标签的值 \(\pi[J_i]_{\mathfrak m}-\pi\delta(\rho_{ij_*})\)，约定 \(\rho_{j_*j_*}=1\)。其中两个值相等，恰好给一次真正的严格下降。

**证明。** 在整个射线群内，\(v=[J_i/J_j]_{\mathfrak m}-\delta(\rho_{ij})\) 被 \(p\) 杀死，因为 \(\rho_{ij}^p=\alpha_{ij}\) 且 \((\alpha_{ij})=(J_i/J_j)^p\)。故投影到 \(G\) 不丢失 \(v\)。若有全局根 \(r\)，分式理想群无挠给 \((r)=J_i/J_j\)，局部根的唯一性给 \(r=\rho_{ij}\) 于 \(F_v\)，从而 \(v=0\)。反过来，\(v=0\) 给一个 \(r\in F^\times\)，使 \((r)=J_i/J_j\) 且 \(r/\rho_{ij}\in\mathcal U_b\)。于是 \(\epsilon=\alpha_{ij}/r^p\) 为实单位，且属于 \(\mathcal U_{b+g}\)。式 (2) 给 \(\epsilon\in E^p\)，故 \(\alpha_{ij}\in F^{\times p}\)。最后 \(\rho_{ij}=\rho_{ij_*}/\rho_{jj_*}\) 给所述标签判据。证毕。

若
\[
                            (2M-1)p\ge (s+1)g+1,                     \tag{4}
\]
则所有 \(\rho_{ij}\equiv1\bmod\mathfrak p^b\)，(3) 简化为 \(\pi[J_i]_{\mathfrak m}=\pi[J_j]_{\mathfrak m}\)。一旦某态符合 (4)，其每个后继都符合 (4)。

永久进入 \(J_0\) 的辅助素可以缩小 \(s\)。具体地，给定一组在所研究各态中均为高支的标记素 \(\Theta\)，只需在 (2) 中检验那些在 \(\Theta\) 处均为局部 \(p\) 次幂的实单位。因为在这些素将 \(A,B\) 同时按共同理想局部规范化后，\(A+B\equiv0\)，各 \(n_i\) 同余于同一个单位。于是 \(\alpha_{ij}\) 模该素等于一，在剩余特征异于 \(p\) 时可局部开根。在 (3) 的逆向证明中，\(\epsilon=\alpha_{ij}/r^p\) 自动满足这些条件。用这种较小的 \(s\) 时仍取相同形式的纯 \(\mathfrak p\) 射线模。特别地，若这些辅助素与 \(\mathfrak p\) 的当地 \(p\) 次幂条件已共同检测 \(E/E^p\)，可取 \(s=0\)，此时 \(G=\mathrm{Cl}(F)_{(p)}\)，因为 \((\mathcal O_F/\mathfrak p)^\times\) 的阶素于 \(p\)。

**去掉恒为零的权。** 写 \(\Delta=\mathrm{Gal}(F/\mathbf Q)\)。在有限 \(p\) 群 \(G\) 上，平凡权的投影为 \(e_0=g^{-1}\sum_{\sigma\in\Delta}\sigma\)。在 (3) 两边再施以 \(1-e_0\)，所得条件依然充要。事实上取全部共轭的乘积，有
\[
     N_{F_v/\mathbf Q_p}\rho_{ij}
             =\frac{\mathrm N J_i}{\mathrm N J_j}.
\]
两边的 \(p\) 次幂相等，因为 \(n_i/n_j\) 全正且具有 (1) 的理想，\(\mathbf Q_p\) 中没有非平凡 \(p\) 次单位根。理想 \(J_i/J_j\) 取全部共轭的乘积又是同一个有理数生成的主理想，故 (3) 两端的平凡权本来就相等。

更一般地，令 \(\mathcal T\subseteq\{2,4,\ldots,p-3\}\) 包含全部尚未排除的不规则权，令 \(P_{\mathcal T}\) 为这些权的投影之和。它可以作用在整个有限 \(p\) 群 \(G\) 上，因为 \(|\Delta|=g\) 素于 \(p\)，用 \(\mathbf Z_p\) 中的 Teichmüller 特征形成幂等元后按 \(G\) 的指数取模即可。在 (3) 两侧应用 \(P_{\mathcal T}\) 同样充要。为证此点，对任意一个处处不分歧的偶 Kummer 类，取实代表 \(z\)。它的各处赋值是 \(p\) 的倍数，且在唯一 \(p\) 上素处可局部开根，因为该素在 \(K=\mathbf Q(\zeta_p)\) 中为主，局部再由二次范数下降至 \(F_v\)。乘以 \(\kappa\) 的适当 \(p\) 次幂可令 \(z\) 在 \(\mathfrak p\) 处为单位。于是
\[
 [z]\ \longmapsto\ \pi\bigl([\, (z)^{1/p}\,]_{\mathfrak m}
                          -\delta(\sqrt[p]{z}\text{ 于 }F_v)\bigr)
                       \ \in G[p]                                      \tag{3a}
\]
是 \(\Delta\) 等变群同态，第一项的根取在分式理想群。改变实代表至 \(zv^p\) 同时改变两项一个 \([(v)]_{\mathfrak m}\)，故映射良定。Herbrand 必要方向与 Kummer 对偶给定义域的权只在 \(\mathcal T\) 中，像亦然。若使用 \(\Theta\) 缩小 \(s\)，等变性仍由 (3a) 自身给出，而对实际比值的零核结论由 (3) 给出。[偶不分歧根式的权限制](SECOND_CASE_INVOLUTION_DESCENT.md#3-所需的类群分量)

## 2. 全部后继共用的一组带重数射线类

利用每颗原标记在不同开根对上的共同相位，可以选出一条连续满足开根条件的分支。多个循环分量还给出保留原素重数的格点下界。[后继的选取与射线类的阶，第 2、4 节](SECOND_CASE_BRANCH_SELECTION_BY_RAY_MULTIPLICITY.md)

从任一满足 (4) 的实态开始，写 \(X_*=\prod_{\mathfrak q}\mathfrak q^{m_{\mathfrak q}}\)。只保留其支撑中剩余域含 \(\mu_p\) 的素理想，并可再删去已证明在以后每个含它的态中均属高支的素。确实，一个非高 \(J_i\) 的素因子在规范化的线性分解处给 \(-A/B=\zeta_p^{\pm i}\) 的剩余，故 \(p\mid(\mathrm N\mathfrak q-1)\)。对有理素 \(\ell\ne p\)，这等价于 \(f_\ell=\operatorname{ord}_p(\ell)\) 为奇数，此时 \(F\) 中有 \(g/f_\ell\) 个上方素。[非高素的剩余次数](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#12-由整数高因子限制连续下降次数)

在保留的每颗素理想上计算
\[
             y_{\mathfrak q}=m_{\mathfrak q}\pi[\mathfrak q]_{\mathfrak m}
                         \quad\text{于 }G.                            \tag{5}
\]
可将 (5) 的每个值再投影到 \(1-e_0\) 或 \(P_{\mathcal T}\)，以下全部断言对这些值同样成立。若 \(f_\ell\) 为奇数，则 \([\mathfrak q]_{\mathfrak m}\) 被 \(\Delta\) 中阶为 \(f_\ell\) 的分解群固定。因而只有满足 \(f_\ell\mid k\) 的权 \(k\) 才可能在 (5) 的投影中非零。若 \(f_\ell\) 不整除 \(\mathcal T\) 中任何元素，可把该素的所有标记去掉，容许任意重数。特别地，\(f_\ell=g\) 为奇数时连单独去掉平凡权就足够，因为整座 \(\Delta\) 固定这个理想。此处是对根理想射线类取权，所以可见条件为 \(f_\ell\mid k\)。

丢去零值后，记剩余标记数为 \(B\)，其中不同值的个数为 \(t\)。这两个数只从开始时的 \(X_*\) 计算一次。令 \(W_t(g)\) 为 \(g\) 个不同向量 \(v\in\mathbf Z_{\ge0}^t\) 的 \(\sum_v\|v\|_1\) 的最小值。若 \(t=0,\ g\ge2\)，置 \(W_0(g)=+\infty\)。对 \(t\ge1\)，从次数 \(0,1,\ldots\) 顺次取向量直至取足 \(g\) 个即可，各次 \(n\) 有 \(\binom{t+n-1}{t-1}\) 个。

**定理 2。** 若 \(B<W_t(g)\)，这样的实态不存在。特别地，\(B\le g-2\) 足以排除该态。若 \(t=1\)，充分条件为 \(B<g(g-1)/2\)。

**证明。** 到第 \(j\) 个可达态时，每颗幸存素的重数精确为 \(2^j m_{\mathfrak q}\)。每一步的互素分解把它的整个重数分给唯一的因子，而 \(X'=J_0^2\)。看每个非高 \(J_i\)，其射线 \(p\) 类是一部分 (5) 的和乘 \(2^j\)。不同 \(i\) 所用的素不交。用 \(t\) 个坐标记录每种非零值各用了几次。若全部 \(g\) 个射线类不同，这 \(g\) 个计数向量也必不同，故至少要用 \(W_t(g)\) 颗标记，与总数 \(B\) 矛盾。于是有一对射线类相等，由 (3)、(4) 在原实域取得全局根。新态仍服从上述分配，仍可开根，而有限支撑数每次严格下降。取可达态中支撑最小者即得矛盾。次数零只有一个向量，故 \(W_t(g)\ge g-1\)，而 \(W_1(g)=0+1+\cdots+(g-1)\)。证毕。

**同一 \(p\) 倍给出的加强。** 对任意两个标签，(1)、(4) 还给出 \(p\pi[J_i]=p\pi[J_j]\)。因此在 (5) 的有限多重集中，若无法选出 \(g\) 个两两不交的子集使其和互异且各自的 \(p\) 倍相等，严格下降也闭合，空集可用于一项。因为 \(2\) 素于 \(p\)，各后继的共同倍数 \(2^j\) 在 \(G\) 上是自同构。

特别地，若所有 \(y_{\mathfrak q}\) 张成一个阶 \(p^e\) 的非平凡循环群，任选其生成元 \(y\)，令 \(b_{\mathfrak q}\in[0,p^e-1]\) 满足 \(y_{\mathfrak q}=b_{\mathfrak q}y\)。存在实态的必要条件为
\[
                       \sum_{\mathfrak q}b_{\mathfrak q}
                                    \ \ge\ p^{e-1}g(g-1)/2 .           \tag{5a}
\]
事实上一次未能下降时，各非高标签用掉的整数系数和是 \(g\) 个互异的非负整数。它们的 \(p\) 倍模 \(p^e\) 相同，故都在同一模 \(p^{e-1}\) 的剩余类中。将它们从小到大排列便给 (5a)。同一生成元可沿整个下降链用于开始时的系数，再约掉统一的 \(2^j\)。可以对所有生成元取左侧最小值。单种非零值的数量要求因而从 \(g(g-1)/2\) 提高到 \(p^{e-1}g(g-1)/2\)。

## 3. 对原整数坐标的排除

本节的计数现在可以先删除永远不能进入非高因子的标记。对任意 \(p\ge7\)，若其在固定两层域 \(B/K\) 分裂而在所有 \(N_m/K\) 均未分裂，便可删去；若 \(p\nmid h(F)\)，只需检验后一个条件。其余标记沿用原重数和本节深度条件。[任意实类数的删除证明](SECOND_CASE_UNCONDITIONAL_NONHIGH_PRIME_EXCLUSION.md#3-如何从一般下降判据中删去这些素) · [实类数条件下的加强](SECOND_CASE_NONABELIAN_SPLITTING_AT_DESCENT_PRIMES.md#3-保留原整数及重数的下降判据)

写 \(C=|c|/p^h,\ h=v_p(c)\ge1\)。整数起点 \(M_*=gh,\ X_*=(C)\)。若 \(p(2gh-1)\ge(s+1)g+1\)，则用 (5) 对 \(C\) 的奇数阶有理素及其标记求 \(B,t\)，凡 \(B<W_t(g)\) 的原整数都不能是第二情形反例。若已有任何办法在整数起点取得一对实根，则可直接改从第一后继 \(X_*=(u)^2,\ M_*=2gh-1\) 起算。其中 \(|a+b|=p^{ph-1}u^p\)。这时只需检验 \(u\) 及 \(p(4gh-3)\ge(s+1)g+1\)，原非高余因子 \(R\) 的全部标记已在首步被剔除。首步也可以由整数起点的带局部修正判据 (3) 作出。

有一个只要求整数重数的子族。设 \(p^a\) 是 \(\mathrm{Cl}(F)_{(p)}\) 的指数，平凡群取 \(a=0\)。射线正合列给 \(\exp G\mid p^{a+s}\)。理由是模 \(\mathfrak p\) 的单位群阶素于 \(p\)，其余局部核由 \(\mathcal U_1/\mathcal U_{sg+1}\) 的商给出，指数至多 \(p^s\)。所以 (4) 在整数起点成立时，必要条件为
\[
 \sum_{\substack{\ell\mid C,\ f_\ell\ {\rm odd}\\
                  p^{a+s}\nmid v_\ell(C)}}\frac{g}{f_\ell}
                         \ \ge\ g-1 .                                \tag{6}
\]
若已有首步且 (4) 在第一后继成立，把 (6) 中的 \(C\) 换为 \(u\) 仍是必要条件，因为其标记重数为 \(2v_\ell(u)\)。比如固定任意 \(p\)，取满足上述深度的 \(h\)。凡 \(c=p^h C\) 的全部奇数阶素都以 \(p^{a+s}\) 倍的重数出现，该 \(c\) 都不可能出现在第二情形中。偶数阶素的重数可以任意。可以用射线群的实际指数或各标记的实际阶替代这个共同上界。这里用到的是有限实类群的指数及一个单位对数格的饱和上界，两者均只依赖 \(p\)。

使用 (3a) 时，(6) 的求和还可限制为 \(f_\ell\mid k\) 对至少一个 \(k\in\mathcal T\) 成立。特别地，若 \(g\) 为奇素数，在上述两种起点中，(6) 都能只对 \(\ell\equiv1\bmod p\) 求和，因为唯一另一种可能的奇数阶是 \(g\)。这个结论不需要枚举任何 Bernoulli 指标。

## 4. 指数 37 的有限射线群核验

对 \(p=37,\ g=18\)，不加任何辅助素即可取 \(s=1\)。既有单位证书在 \(\zeta\mapsto16\bmod149\) 的共轭剩余行得到模 \(37\) 满秩，从而 \(37\nmid[E:C_F]=h(F)\)。在 \(\mathfrak p\) 处，对十七个圆分单位的 \(\log(\eta_i^{36})\) 取 \(\kappa,\ldots,\kappa^{17}\) 的系数构成矩阵 \(A\)，证书给 \(WA=37I\bmod37^2\)。这直接给出 (2) 的 \(s=1\) 条件。[圆分单位指数证书](GLOBAL37_INPUTS.md) · [单位对数与深同余](UNIT37_DEEP_LEMMA.md)

在 \(\mathfrak p/p\mathfrak p\) 的基 \(37,\kappa,\ldots,\kappa^{17}\) 上，同一组对数的十七行秩恰为 \(16\)。此基由 \(\kappa\) 的 Eisenstein 性及 \(\mathcal O_{F_v}=\mathbf Z_{37}[\kappa]\) 得到。对数把 \(\mathcal U_1/\mathcal U_{19}\) 化为此十八维加法群，且普通类群 \(37\) 部分为零，故实际有
\[
        \mathrm{Cl}_{\mathfrak p^{19}}(F)_{(37)}
                    \simeq (\mathbf Z/37\mathbf Z)^2 .                \tag{7}
\]
秩 \(16<17\) 也说明单用 \(\mathfrak p\) 时 (2) 不能取 \(s=0\)。所有实态的 \(M\ge2\) 都满足 (4)。式 (7) 的平凡权恰一维。确实，\(\mathfrak p/p\mathfrak p\) 的平凡部分是 \(p\mathbf Z_p/p^2\mathbf Z_p\)，取 \(\Delta\) 不变量正合，而全局单位对数的迹为零。故只须比较一维的非平凡射线分量。此例 \(J=\{32\}\)，非高素的奇数阶仅可能为 \(1,3,9\)，后两者都不整除 \(32\)。因此 (5) 的带权标记只需保留 \(\ell\equiv1\bmod37\) 的素。本例用于校验导子、投影与重数处理。一般指数仍须从整数方程强制一次射线类相等，或证明实际带权标记无法组成互异的 \(g\) 个和。

独立核算权重时，取实域原根作用 \(\sigma_2(\kappa)=4\kappa-\kappa^2\)。以 \(\kappa\) 的最小多项式化简十七个正次幂，在 \(\mathfrak p/p\mathfrak p\) 的上述基上求商。对每个偶权 \(k\)，再除去 \(\sigma_2-2^k\) 的像，余维在 \(k=0,32\) 时各为一，其余全零。在项目根目录运行以下命令，可核验两个已存矩阵、(7) 的两个实际权、不交分配下界，以及循环群中同 \(p\) 倍条件的边界。

    python research/verify_successor_ray_multiplicities.py
