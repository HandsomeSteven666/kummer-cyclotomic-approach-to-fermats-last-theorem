# 一条未检出根式线上的普通单位范数与歧义类

取 \(K=\mathbf Q(\zeta_p)\)，\(N=p-1\)，\(A_H=\mathrm{Cl}(H)\{p\}\)，\(h_p(H)=|A_H|\)。沿用普通类秩八的四个单重奇权 \(u,-u,v,w\)，只有 \(u\) 的圆分单位杯积投影为零。对任一有非零类群分量的权 \(j\)，记 \(\chi_j\) 为对应的阶 \(p\) 类群特征，\(P_j/K\) 为其普通不分歧循环域。固定 \(L=P_u,\ G=\operatorname{Gal}(L/K)=\langle\sigma\rangle\)，故 \(L=K(\sqrt[p]{U_u})\)，\(U_u\) 的根式权是 \(1-u\)。奇权 \(t\) 的 \(P_t=K(\sqrt[p]{U_t})\) 有实根式，以下的结群论证也适用于正类群权 \(t\)。[秩八的谱、单线消去及五个整数反例必要读数](SECOND_CASE_FIVE_VIRTUAL_UNIT_READINGS_ON_ONE_UNDETECTED_LINE.md)

令 \(b\) 是 \(v,w\) 其中满足下述条件的权数：\(s=u+t\bmod N\) 的偶代表位于 \([4,p-3]\)，且 \(p\nmid\mathrm{num}(B_s)\)。则假想第二情形整数反例要求
\[
                          h_p(L)\ \ge\ p^{4+b}h_p(K).                  \tag{1}
\]
其中 \(p^4\) 的基准增长仅用给定谱与 \(u\) 未检出。每增加一个满足上述条件的 \(t\)，原整数反例使右边再增一因子 \(p\)。下文也分别给出只用字符奇偶性时的较弱基准，以及处理剩余镜像权所需的输入。

## 1. 一条测试行何时使全部普通单位成为元素范数

设 \(P=P_t\ne L\)，\(M=LP\)。两条阶 \(p\) 特征独立，故 \(D=\operatorname{Gal}(M/K)\simeq C_p^2\)，其两个自然商的权为 \(u,t\)。所有有限处不分歧，分解群循环；\(p\) 上的唯一素在 \(K\) 为主，在两条 Hilbert 类域子扩张中均全裂。每个 \(\varepsilon\in E_K=\mathcal O_K^\times\) 都是处处局部范数。Tate 结群公式给自然同构
\[
 (K^\times\cap N_{M/K}\mathbb A_M^\times)/N_{M/K}M^\times
                       \simeq \bigwedge^2D\simeq\mathbf F_p(u+t).
\]
因此单位的障碍只读 \(E_K/E_K^p\) 的权 \(s=u+t\)。此处的全局范数是域元素的范数，原像允许有分母。[Tate 公式，Frei–Loughran–Newton 定理 6.1 及引理 6.4](https://arxiv.org/pdf/1508.02518#page=34)

若 \(s\) 是上述有效正则权，Dirichlet 单位定理给这个非平凡偶权一维。实圆分单位类 \(\theta_s=e_s[1-\zeta_p]\) 在该线上非零：以圆分单位比作代表，选原根 \(a\bmod p\)，其权投影是 \((a^s-1)\theta_s\)，野处首项为非零倍的 \((a^s-1)B_s\)。所以只须决定这一条单位的障碍。双循环的一次矩公式与 McCallum–Sharifi 的理想公式给
\[
 \theta_s\in N_{M/K}M^\times\bmod K^{\times p}
                  \quad\Longleftrightarrow\quad B_{U_t}(\theta_s,U_u)=0 .
\]
这里可取任一普通单位代表；其障碍与模 \(p\) 选择无关，因为结群的指数为 \(p\)，特别是普通单位的 \(p\) 次幂均无障碍。由单线判据，假想整数反例强制右边成立，故 \(E_K\subseteq N_{M/K}M^\times\)。文中的 \(s=2\) 即使正则也不能仅凭标签差计入 \(b\)；不规则 \(s\) 上也没有用一条可能为零的圆分类代表全部单位。[正则权的普通单位与双循环范数，第 4、6 节](SECOND_CASE_GLOBAL_NORMS_OF_THE_COMPLEMENTS_IN_THE_UNRAMIFIED_RADICAL_FIELD.md) · [杯积与元素范数等价，第 1 节](SECOND_CASE_A_WEIGHT_TWO_CUP_PRODUCT_CERTIFIES_A_FIXED_NONNORM_AT_37.md) · [McCallum–Sharifi，定理 2.4](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=7)

## 2. 一次固定循环首层上的全部歧义类

若 \(E_K\subseteq N_{M/K}M^\times\)，则
\[
                      \chi_t(N_{L/K}A_L^G)=0 .                       \tag{2}
\]
取任一不动理想类的分式理想代表 \(\mathfrak a\)，写 \(\mathfrak a^{\sigma-1}=(y)\)。其范数 \(\varepsilon=N_{L/K}y\) 是普通单位。取 \(z\in M^\times\) 使 \(N_{M/K}z=\varepsilon\)。由 Hilbert 90，\(N_{M/L}z=y\,x^{\sigma-1}\) 对某个 \(x\in L^\times\) 成立，故 \((\mathfrak a(x))^{\sigma-1}\) 是一个从 \(M/L\) 降下的理想范数。若底素 \(\mathfrak q\) 在 \(L\) 分裂且 \(\chi_t(\mathfrak q)\ne0\)，其在 \(L\) 上方的各素均在 \(M/L\) 惰性。于是 \(\mathfrak a(x)\) 在这圈 \(p\) 个位置的相邻赋值差都是 \(p\) 的倍数，赋值总和亦是 \(p\) 的倍数。若 \(\mathfrak q\) 在 \(L\) 惰性，理想范数的赋值已自带因子 \(p\)。其余素对 \(\chi_t\) 的贡献为零。这就给出 (2)，证明涵盖所有不动理想类，无需它们有不动的理想代表。

在 \(L/K\) 循环不分歧时，\(K\) 的普通单位处处是当地范数，循环 Hasse 范数定理使它们都是 \(L^\times\) 的元素范数。Chevalley 歧义类数公式遂给
\[
                   |A_L^G|=h_p(K)/p .
\]
普通理想范数还给 \(N_{L/K}A_L=\ker(\chi_u:A_K\to\mathbf F_p)\)：核中任一类可在 \(K\) 的 Hilbert 类域中由指定 Frobenius 的素理想代表，它在 \(L/K\) 完全分裂，故为一颗上素的范数，再投到 \(p\) 主部。[Chevalley 公式，Yu 定理 1.1](https://arxiv.org/pdf/1412.1458#page=2)

若 \(q\) 条特征在模 \(\chi_u\) 的商中独立并都满足 (2)，它们的合并限制在 \(\ker\chi_u\) 上满射至 \(\mathbf F_p^q\)。于是 \(A_L/A_L^G\simeq(\sigma-1)A_L\) 有商 \(\mathbf F_p^q\)，给出
\[
                         h_p(L)\ \ge\ p^{q-1}h_p(K).                  \tag{3}
\]
这一步始终用同一个 \(L\)。不能把属于不同循环首层的类群下界相乘。

## 3. 四条自动的范数条件与镜像正权

互补奇权 \(t=-u\) 给 \(s=0\)。\(E_K/E_K^p\) 的平凡分量为零，因为 \(p\nmid [K:\mathbf Q]\) 且 \(\mathbf Q\) 的单位只有 \(\pm1\)。故全体普通单位自动为 \(LP_{-u}/K\) 的元素范数。对四个正类群权中的 \(t\ne1-u\)，\(s=u+t\) 是异于一的奇权。CM 单位模 \(p\) 的奇部仅由 \(\mu_p\) 的权一生成：对任一单位 \(\varepsilon\)，\(\varepsilon/\bar\varepsilon\) 全部共轭绝对值为一，是根单位。故这三个正权亦自动给 (2)。四条线和第 1 节的 \(b\) 条合计，式 (3) 已给出 \(h_p(L)\ge p^{3+b}h_p(K)\)。这个计数只用单位角色及单线读数。

最后一个正权是 \(t_0=1-u\)。其有效权为一，需要另证 \(\zeta_p\) 是 \(LP_{t_0}/K\) 的元素范数。由于 \(u\) 一维且未检出，该负部底层循环因子至少有阶 \(p^2\)。所以 \(\chi_u\) 有普通不分歧的 \(\mathbf Z/p^2\) 提升，其常系数 Bockstein 为零。取 \(U_u\) 的代表 \(U\)，\((U)=\mathfrak d^p\)，可在野素外取理想；野素为主。McCallum–Sharifi 引理 8.1 在固定 \(\zeta_p\) 的约定下给
\[
                   (\zeta_p,U)_S=[\mathfrak d]\otimes\zeta_p
       \quad\text{于 }(\mathrm{Cl}(K)/p)\otimes\mu_p .              \tag{4}
\]
该引理在一般含 \(\mu_p\) 的数域中成立。秩八给 \(A_K^{(t_0)}\) 一维模 \(p\)，故其 \(p\)-群循环。若该群阶至少 \(p^2\)，则 \([\mathfrak d]\) 的 \(t_0\) 分量被 \(p\) 杀掉而属于 \(pA_K^{(t_0)}\)，从而 \(\chi_{t_0}([\mathfrak d])=0\)。[盲单权的底层阶与特征多项式，第 4 节](SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md) · [McCallum–Sharifi，引理 8.1 与常系数 Bockstein](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=21)

若 \( |A_K^{(t_0)}|=p\)，则可取 \(U\) 为普通实单位，同样有 \([\mathfrak d]=0\)。具体地，奇权 \(u\) 未检出迫使其岩泽特征多项式的每个区别不可约因子至少二重。由主定理和插值，该权对应的 \(L_p(1,\omega^{t_0})\) 有赋值至少二。逐字符 Gras 指标给圆分单位在同权真单位格内的指数为 \(p\)，而 Leopoldt 对数公式给它在野处单位格内的指数至少为 \(p^2\)。因此同权真单位格的一个模 \(p\) 生成元在野处已有 \(p\) 次根，在野素之外是单位，所定的处处不分歧实根式线正是 \(U_u\)。格的这个论证只用 \(t_0\) 及 \(u\) 的分量，适用于此处的普通秩八。[盲权的插值整除，第 3 节](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md) · [同权真单位、野处格和饱和根式的推导，第 2 节](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md)

最后用 \(L\) 作中间域，将 (4) 在 \(\chi_{t_0}\) 上取值。双循环一次矩与 \((U,\zeta_p)_S\) 的该 Artin 值同时为零；交换两个杯积输入只改符号。因此 \(\zeta_p\) 是 \(LP_{t_0}/K\) 的元素范数。此处虽有奇根式扩张，但两个子域在所有有限处都不分歧，单位在各处均为局部范数，理想公式与一次矩证明均无实性要求。它们的野素全裂，普通与删野素的 Artin 字符一致。[双循环一次矩的充要性及 \(p\) 次幂，第 2 节](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

由此 \(t_0\) 也满足 (2)。四条互异的正类群特征、\(\chi_{-u}\) 及上述 \(b\) 条奇特征在模 \(\chi_u\) 后独立，故 \(q=5+b\)。代入 (3) 即得 (1)。即使 \(b=2\) 而全部七条其他特征均可计入，所得仍是普通不分歧扩张的类数增长条件；尚须独立的上界或矛盾以排除反例。
