# 第二情形三轴及总因子在同一整体范数群中的不变因子

设 \(p\ge5\)，有假想本原第二情形 \(a^p+b^p+c^p=0\)，\(p\mid c\)，\(h=v_p(c)\ge3\)。令 \(F=\mathbb Q(\rho)\)，\(\rho^2+\rho+1=0\)，\(K=\mathbb Q(\zeta_p)\)，\(E=FK\)，\(V=Q(a^p,c^p)\)，其中 \(Q(x,y)=x^2+xy+y^2\)。取
\[
 B_+=a-\rho c,\quad B_-=b-\bar\rho c,\quad B_0=b-\rho a,\quad
 A=a^p-\rho^p c^p,\qquad \eta(X)=X/\bar X .
\]
这里 \(h\ge3\) 是本原第二情形的已证必要条件。从 \(a+c=m^p,\ m\mid b\) 出发，原中央余因子的素因子同余给 \(a\in\mathbb Q_p^{\times p^2}\)，而 \(b\) 的每颗素因子满足 Furtwängler 同余，故 \(m\in\mathbb Q_p^{\times p}\)。于是 \(m^p,a\) 同为有理局部 \(p^2\) 次幂单位，且模 \(p\) 相同；两者 Teichmüller 部相同，差 \(c\) 被 \(p^3\) 整除。Vandiver 在 1919 年原文第 80 页第 7 节直接得到这一整除式。[本项目的完整推导，第 1 节式 (1)–(3)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [Vandiver 原刊扫描，第 80 页第 7 节](https://archive.org/download/jstor-2007222/2007222.pdf#page=9)

**定理【本稿推导】。** 在 \(F\) 的反圆分次数 \(p^{ph-1}\) 层，只要整数 \(x_0,x_+,x_-,y\) 不全被 \(p\) 整除，\(\eta(B_0)^{x_0}\eta(B_+)^{x_+}\eta(B_-)^{x_-}\eta(A)^y\) 就不是整体元素范数。在整座反圆分塔中，这四个数模所有层范数的交乘法独立。此结论对一般第二情形成立。第 1–3 节确定每一层的精确商群，并容许同时加入任意多个奇权的普通类域。第 4 节另给一个保留 \(A\) 本身的范数判据，纳入三个原坐标及 \(p\) 的根。

## 1. 五组素因子在普通奇类域与反圆分塔中的剩余次数

沿用 \(N B_i=gU_i\)，其中 \(g=N\gcd_F(B_+,B_-)\)。令 \(W\) 为 \(V\) 的三个轴以外、亦去掉公共部分后的全部素幂乘积。五个整数 \(g,U_0,U_+,U_-,W\) 两两互素且乘积恰为 \(V\)。这里 \(W\) 包含三个中点。对 \(q\mid V,\ q\ne3\)，由 \(A\) 固定 \(F\) 中的标记素 \((\pi_q)\)，记 \(n_q=v_q(V)\)。\(A\) 在该素的赋值为 \(n_q\)，在共轭素的赋值为零。三个 \(B_i\) 同取这一方向，恰当 \(q\mid gU_i\) 时有同样的赋值。三上因子被共轭固定，在所有 \(\eta(X)\) 的赋值为零。[有向因子与原重数，第 1 节](SECOND_CASE_EISENSTEIN_AXES_AND_PRIMITIVE_QUOTIENT_RAY_DEPTHS.md)

记 \(\mathcal A_m/F\) 为反圆分塔的第 \(m\) 层，\(\mathcal A_0=F\)。取 \(H/K\) 为在 \(\mathbb Q\) 上正规的任意普通不分歧阿贝尔 \(p\) 扩张，其中复共轭在 \(\operatorname{Gal}(H/K)\) 上乘 \(-1\)；允许 \(H=K\)。置 \(P=EH\mathcal A_m\)。若另取三循环秩六的 A、D 分支，还可把六中心定理中那座在 \(V\) 全部分裂、在 \(p\) 外不分歧的固定初等扩张 \(L'/E\) 同时加入 \(P\)。它的 Galois 群也由实际复共轭取负。各因子在 \(E\) 上均为阿贝尔 \(p\) 扩张，合成群是乘积的子群，无须假定线性无交。[固定扩张及对全部 \(V\) 素的分裂，第 7–8 节](FERMAT_SIX_REFLECTED_CENTRES_AND_THE_FULL_EISENSTEIN_UNIT_RANGE.md)

对 \(q\ne3\) 记 \(p^{k_q}\) 为其在 \(P/E\) 的剩余次数。所有上素给同一个阶，因为扩张在 \(\mathbb Q\) 上正规。该阶是 \(H/K\) 中的普通 Frobenius 阶及 \(\mathcal A_m/F\) 中标记素的 Frobenius 阶的最小公倍数。事实上 \(q\) 在 \(F\) 分裂，\(E/K\) 在该处的当地次数一，而 \(E/F\) 的剩余次数素于 \(p\)，故与 \(E\) 合成不改变上述两阶。对五块分别置
\[
 e_D=\max_{\substack{q\mid D\\q\ne3}}\max(0,k_q-v_p(n_q)),\qquad
          D=g,U_0,U_+,U_-,W,\qquad \max\varnothing=0.                \tag{1}
\]

**逐素的整体范数判据。** 对任意仅在这些 \(q\) 上取整数指数 \(t_q\) 的元素 \(\beta=\prod(\pi_q/\bar\pi_q)^{t_q}\)，有
\[
          \beta\in N_{P/E}P^\times
               \quad\Longleftrightarrow\quad
          p^{k_q}\mid t_q\ \text{对每颗 }q.                           \tag{2}
\]
有限阶六次单位不影响 (2)，因为它们可开任意 \(p\) 幂次根。野外各处不分歧，局部范数群的赋值恰是剩余次数的倍数，故右侧与全部野外范数条件等价。

还须检查 \(p\)。唯一的 \(K\) 野素为主，故在普通 \(H/K\) 中完全分裂。对于 \(\mathcal A_m E/E\)，若右侧成立，则 \(\beta\) 在野外所有地方的局部 Artin 值为零，主 idèle 的乘积公式给野处读数之和为零。若 \(p\) 在 \(F\) 惰性，\(E\) 只有一个野处，故该处值为零。若分裂，\(E\) 有两个被实际复共轭 \(j\) 交换的野处。由 \(j\beta=\beta^{-1}\) 及 \(j\) 在反圆分群上取逆，两处的局部 Artin 值相同。其二倍为零，故各自为零。若加入 \(L'\)，在秩六 A、D 分支每个 \(\pi_q/\bar\pi_q\) 都已是野处的 \(p\) 次幂，因而在这个初等阿贝尔扩张为当地范数。局部阿贝尔互反在合成群中的值由各投影决定，故这证明了全部局部条件。

最后 \(G=\operatorname{Gal}(P/E)\) 为阿贝尔 \(p\) 群，处处局部范数模整体元素范数的障碍群是 \(H_2(G,\mathbb Z)=\bigwedge^2G\) 的等变商。这来自 idèle 类正合列的 Tate 连接映射与全局基本类，对 \(P/E\) 的自同构自然。\(j\) 在 \(G\) 上取负，故在外平方和障碍群上取正。由于 \(j\beta=\beta^{-1}\)，其障碍同时被二与 \(p\) 的幂消去，必为零。这证明 (2)。[Tate 的范数障碍及同调描述，Macedo–Newton](https://doi.org/10.1017/S0305004121000268)

式 (2) 亦是 \(F\) 上一个数域的元素范数判据。取 \(\operatorname{Gal}(P/F)\) 中 \(\operatorname{Gal}(E/F)\) 的补群，记其不动域为 \(N\)，则 \(NE=P\)，\([N:F]=[P:E]\) 为 \(p\) 幂。范数从 \(N\) 延拓到 \(E\) 给一个方向；从 \(P/E\) 先取到 \(F\) 给 \(\beta^{p-1}\in N_{N/F}N^\times\)，再用 \(\beta^{[N:F]}\) 与互素指数给反向。当 \(P=E\mathcal A_m\) 可直接取 \(N=\mathcal A_m\)。

## 2. 四个实际共轭比的商群

写 \(\xi=\eta(B_0)^{x_0}\eta(B_+)^{x_+}\eta(B_-)^{x_-}\eta(A)^y\)。代入 (2)，在五块上将标记处赋值除以 \(n_q\) 后依次得到
\[
  l_g=x_0+x_++x_-+y,\qquad l_i=x_i+y\ (i=0,+,-),\qquad l_W=y .
\]
故 \(\xi\) 为整体元素范数当且仅当 \(p^{e_D}\mid l_D\) 对五块均成立。这五个线性式有唯一的本原关系
\[
                   l_g-l_0-l_+-l_-+2l_W=0.                         \tag{3}
\]
把 (1) 的五个指数从大到小排列为 \(e_{(1)},\ldots,e_{(5)}\)。四个数生成的群模其与整体范数群的交恰为
\[
                  \bigoplus_{i=1}^{4}\mathbb Z/p^{e_{(i)}}\mathbb Z . \tag{4}
\]
确实，(3) 的五个系数都是 \(p\) 进单位，删掉最小指数对应的行，其条件已由另四行推出。保留行的四阶行列式为 \(\pm1\) 或 \(\pm2\)，在 \(\mathbb Z_p\) 可逆。故对其四个模数的值可以独立指定，整数解由模最大 \(p\) 次幂的线性代数得到。即使若干块为空或某轴是高次幂，(4) 也保留相应的零或重数截断。

## 3. 反圆分第 \(ph-1\) 层无本原指数组合是范数

取 \(H=K,\ P=E\mathcal A_m\)。此前的反圆分深度计算记 \(Y_i=(p(\rho-\bar\rho))^{-1}\log_p\eta(B_i)\)，\(T=(p(\rho-\bar\rho))^{-1}\log_p\eta(A)\)。其首次非零层依次为
\[
 Y_+,Y_-:h,\qquad Y_+-Y_-:2h,\qquad Y_0:ph-1,\qquad T:ph .
\]
旧稿逐块相加，已证在第 \(h,2h,ph-1\) 层至少分别有 \(2,3,4\) 个不同的块，其带原重数的 Artin 和非零。若一块在第 \(s\) 层有非零和，其中至少一颗 \(q\) 满足 \(v_p(n_q)+v_p(A_q)\le s-1\)，其中 \(A_q\in\mathbb Z_p\) 为标记素的整塔 Artin 坐标。该素在第 \(m\) 层的 Frobenius 阶为 \(p^{\max(0,m-v_p(A_q))}\)。故按降序的四个指数在所有 \(m\) 满足
\[
 \begin{split}
 e_{(1)},e_{(2)}&\ge(m-h+1)_+,\quad
 e_{(3)}\ge(m-2h+1)_+,\\
 e_{(4)}&\ge(m-ph+2)_+,\qquad t_+=\max(t,0).                       \tag{5}
 \end{split}
\]
这些是式 (4) 中整体元素的阶；只按 Artin 总和取值时，目标始终只有一个循环因子。取 \(m=ph-1\)，保留的四个行模数均被 \(p\) 整除，其行列式为 \(p\) 进单位，遂迫使 \(p\mid x_0,x_+,x_-,y\)。更一般地，\(m\ge ph-1\) 时，范数组合的四个指数均被 \(p^{m-ph+2}\) 整除。令 \(m\) 趋于无穷，得导言的乘法独立性。这也证明在任何更大的上述合成域中，至少同样多的组合被排除。[两座射线塔中的精确读数及五块计数，第 2–4 节](SECOND_CASE_EISENSTEIN_AXES_AND_PRIMITIVE_QUOTIENT_RAY_DEPTHS.md)

## 4. 保留 \(A\) 的单奇权整体范数判据

设不规则指标数至多三，且 \(p\ge11\)。此前已证每颗 \(q\mid V\) 都使 \(a,b,c,p\) 在 \(\mathbb F_q\) 可开 \(p\) 次根，包括零相位及三。取单一普通奇权 \(\kappa\bmod p-1\)，满足 \(\kappa\ne-1,\ 2\kappa\ne0\bmod p-1\)。令 \(H_\kappa/K\) 为该权的任意普通阿贝尔 \(p\) 商，其 \(\Delta=\operatorname{Gal}(E/F)\) 作用按 \(\omega^\kappa\) 定标，所用商对该作用稳定。允许 \(H_\kappa=K\)。令
\[
 D=E(\sqrt[p]a,\sqrt[p]b,\sqrt[p]c,\sqrt[p]p),\qquad P_\kappa=DH_\kappa.
\]
则有
\[
 A\in N_{P_\kappa/E}P_\kappa^\times
 \quad\Longleftrightarrow\quad
 \operatorname{ord}(\operatorname{Frob}_{\mathfrak q}(H_\kappa/K))
              \mid v_q(V)\quad(q\mid V,\ \mathfrak q\mid q).          \tag{6}
\]
若 \(q=3\) 且 \(3\mid V\)，此项也要保留。确实在 \(F\) 唯一的三上素，\(v(A)=v_3(V)\)；\(K/\mathbb Q\) 在三不分歧，\(E/K\) 在三上分歧指数二、剩余次数一，故 (6) 所用 Frobenius 阶未改变。[全部 \(V\) 素的四个有理非零剩余，式 (15)](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

在 \(q\mid V\) 处 \(D/E\) 完全分裂，\(H_\kappa\) 不分歧，故 (6) 右边正是这些地方的条件。在 \(r\ne p,\ r\mid abc\) 上，按 \(r\mid c,a,b\)，\(A\) 的剩余分别为 \(a^p,-\rho^pc^p,-(1+\rho^p)c^p\)。它们皆是非零 \(p\) 次幂。由 Hensel 引理 \(A\) 为当地单位的 \(p\) 次幂，而惯性在初等 \(D/E\) 的像被 \(p\) 消去，在 \(H_\kappa\) 为零，故 \(A\) 为单位范数。在野素，\(A/a^p=1-\rho^p(c/a)^p\) 由对数或 Hensel 亦为当地的 \(p\) 次幂，普通部不分歧，仍为单位范数。其余各处不分歧且 \(A\) 为单位。

此次不用共轭比。\(G_\kappa=\operatorname{Gal}(P_\kappa/E)\) 的 \(\Delta\) 权只来自 \(\omega\) 及 \(\omega^\kappa\)，因四个根式全来自 \(\mathbb Q\)。因此外平方的权仅可能是 \(2,1+\kappa,2\kappa\bmod p-1\)，都非平凡。其任何商无 \(\Delta\) 不变元，而 \(A\in F^\times\) 的整体范数障碍由 \(\Delta\) 固定，必为零。此论证同样适用于非初等的普通奇权商，因为 \(|\Delta|=p-1\) 可逆，标量作用在整 \(p\) 群的张量积与外平方上相乘。这证明了 (6)；并可按第 1 节下降为 \(F\) 上一个数域的单一范数。

特别地取 \(H_\kappa=K\)，\(A\) 是 \(F(\sqrt[p]a,\sqrt[p]b,\sqrt[p]c,\sqrt[p]p)/F\) 的元素范数，\(V\) 是 \(\mathbb Q(\sqrt[p]a,\sqrt[p]b,\sqrt[p]c,\sqrt[p]p)/\mathbb Q\) 的元素范数。具体地，四个根均取实根，令 \(L_0\) 为它们在 \(\mathbb Q\) 上的合成，\(L=FL_0\)。由有理根式的同时幂类独立性，\(L_0\) 的绝对次数为 \(p\) 幂，且与 \(E\) 线性无交；因此在第 1 节的下降中可取 \(N=L\)。若 \(N_{L/F}x=A\)，范数传递给 \(N_{L_0/\mathbb Q}(N_{L/L_0}x)=V\)。[同时取实根的次数及无交性](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

在三循环 A 型，取 \(\kappa=-d,\ t=1+d\bmod p-1\)，且 \(H_\kappa\) 先取其唯一次数 \(p\) 子域。若 \(2^t,3^t\ne1\bmod p\)，此普通首层的根式 \(e_t[1-\zeta_p]\) 在一切非零方向素的符号已为零。因此 (6) 中若有失败，只能来自一颗 \(q\mid g,\ p\nmid v_q(V)\) 的零相位素，且 \(\operatorname{ord}_p(q)\mid d\)。最后一条件因为 \(\sigma_q\) 固定 \(\mathfrak q\)，却在其投影上乘 \(\omega(q)^{-d}\)。特别地，若 \(g\) 的三外重数均是 \(p\) 倍且 \(3^d\ne1\bmod p\)，则 \(A\) 确实从上述含普通首层的同时开根域取得整体元素范数。这项条件约束同一个 \(A\)，允许不同有理素的普通标记在理想类群里互相抵消时，式 (6) 仍逐素检验。[A 型普通首层的根式与两个分布系数](SECOND_CASE_COMMON_FACTOR_AND_SATURATED_CIRCULAR_SECOND_DIGIT.md) · [所有非零相位的单权及范围](SECOND_CASE_COLORED_DIFFERENCES_AND_QUARTIC_PHASE_PRIMES.md)

两种范数方向的交域也可确定。对每个 \(m\)，有 \(P_\kappa\cap E\mathcal A_m=E\)。确实，交域的相对群既是 \(G_\kappa\) 的 \(\Delta\) 稳定商，又是平凡 \(\Delta\) 权的反圆分群之商，而 \(G_\kappa\) 的 \(\Delta\) 权 \(1,\kappa\) 均非零。二者合成后，对每个 \(x\in F^\times\) 还有
\[
 x\in N_{P_\kappa E\mathcal A_m/E}
 \quad\Longleftrightarrow\quad
 x\in N_{P_\kappa/E}\ \text{且}\ x\in N_{E\mathcal A_m/E}.            \tag{7}
\]
这里 \(N\) 表示非零元素的范数群。右边由局部阿贝尔互反给合成域的处处局部范数。新增的平凡 \(\Delta\) 权群是一个循环群，其自身的外平方为零；它同 \(G_\kappa\) 的张量积只增加非平凡权 \(1,\kappa\)。故合成域的 Tate 障碍仍无不变元，右边即充分。式 (7) 表明 (6) 以外还须独立通过反圆分层的范数检验，才能进入同一合成域。两类约束之间尚缺同域矛盾。

## 5. 有限复核

直接枚举四个指数在有限环中的全部取值，在 \(p=3\) 核对五个块指数 \(0,1,2\) 的全部 \(243\) 种组合。在每个组合中比较群阶与被 \(p\) 消去的元素数，分别核对 (4) 的阶和不变因子；在 \(p=5,7\) 各核对 \(32\) 组二值组合。另用五个小素数和四种 \(h\) 对五块在三个临界层的重合关系共作 \(60\) 次复算。这些枚举针对整数矩阵及临界层；费马坐标的深度输入来自第 3 节引用的原式。[五块及整体商群的有限复核](verify_axis_frobenius_norm_invariants.py)

## 6. 一座固定的循环塔同时检测两个射线坐标

**定理【本稿推导】。** 在 \(F\) 的圆分、反圆分两座 \(\mathbf Z_p\) 塔的合成中，取整坐标
\[
    C(\pi)=p^{-1}\log_p N\pi,\qquad
    A_-(\pi)=(p(\rho-\bar\rho))^{-1}\log_p(\pi/\bar\pi).
\]
用 \(C+A_-\) 的核固定一座 \(\mathbf Z_p\) 扩张，记其第 \(m\) 层为 \(D_m/F\)。对每个 \(q\mid V,\ q\ne3\)，在 \(F\) 中取前述有向素的生成元 \(\pi_q\)，写 \(r_q=\min(v_p(C(\pi_q)),v_p(A_-(\pi_q)))\)，允许单个估值为无穷。对任意有限整数指数族，有
\[
 \prod_{q\ne3}\eta(\pi_q)^{t_q}\in N_{D_m/F} D_m^\times
       \quad\Longleftrightarrow\quad
       v_p(t_q)+r_q\ge m\quad\text{对所有 }q.                         \tag{8}
\]
这个塔的选择与坐标及 \(m\) 无关。事实上两座塔的整坐标独立且满，其和给循环商。在标记素及共轭素上的 Frobenius 坐标分别为 \(C+A_-\) 及 \(C-A_-\)，目标的赋值为 \(t_q,-t_q\)。因为二在 \(\mathbf Z_p\) 中可逆，两处不分歧范数条件恰给 (8)。在 \(p\) 处，(8) 已保证每个 \(\eta(\pi_q)^{t_q}\) 的对数属于 \(p^{m+1}(\mathcal O_F\otimes\mathbf Z_p)\)，由 \(F/\mathbf Q\) 在 \(p\) 不分歧及剩余单位的 Teichmüller 分解，该元素在各完成都是 \(p^m\) 次幂。其余处都是不分歧单位范数，最后用循环 Hasse 定理。这也证明把坐标和换为任意两个单位系数的线性组合，判据都相同。[两个整射线坐标及其满性，§2](SECOND_CASE_EISENSTEIN_AXES_AND_PRIMITIVE_QUOTIENT_RAY_DEPTHS.md)

因此这同一座循环塔中，四个 \(\eta\) 生成的精确商仍由 (4) 给出，只需在 (1) 把 \(k_q\) 换为 \((m-r_q)_+\)。四个不变因子中，至少三个在第 \(h\) 层已非平凡。在下述可直接检验的情形，四个在第 \(h\) 层全非平凡。令 \(\epsilon=1\) 当 \(3\mid V\)，其余取零，\(u=c/a\in p^h\mathbf Z_p\)。若
\[
 \begin{gathered}
      a^{2(p-1)}\not\equiv 3^{\epsilon(p-1)}\pmod {p^{h+1}},\\
      a^{p-1}\not\equiv 1+u,\ 1-u\pmod {p^{h+1}},
 \end{gathered}                                                       \tag{9}
\]
则第 \(h\) 层已经没有本原指数组合是范数。只要第一行的不等式在模 \(p^{2h+1}\) 成立，第 \(2h\) 层便有同一排除结论。

为证，按 (6) 对五块求带重数的**双坐标**和，并先去掉三处因子。若 \(3\mid V\)，三轴及总因子在唯一三上素的赋值均为一；其生成元 \(1-\rho\) 的射线坐标为 \((p^{-1}\log_p3,0)\)。故三个轴及总因子的向量均应先减 \((e,0)\)，其中 \(e=\epsilon p^{-1}\log_p3\)。写 \(L=p^{-1}\log_p a,\ d=u/p\)。给定修正后的公共块向量 \(x\)，在模 \(p^h\) 五块消失分别指 \(x\) 等于以下五个向量之一（依五块排序）
\[
 (0,0),\ (2L-e,0),\
 (2L+d-e,-d),\ (2L-d-e,-d),\ ((3-p)L-e,-d).                       \tag{10}
\]
这里 \(C(B_0)=2L,\ C(B_\pm)=2L\pm d,\ C(A)=2pL\bmod p^h\)，由 \(v_p(a+b)=ph-1\) 及 \(N(a-\rho c)=a^2(1+u+u^2)\) 的对数展开即得；负坐标取 §3 的 \(Y_i,T\)。最后一个向量等于三个轴向量之和减总因子向量后除二。因 \(v_p(d)=h-1\)，两行的第二坐标不同，后三个的前两个也不同，任一向量至多重复两次，故至少三块有非零和。五项两两不同的条件恰是 \(2L\ne e,\ (1-p)L\ne\pm d\bmod p^h\)。乘 \(p\) 并在主单位群上取指数就是 (9)，用到了 \(v_p(u^2)\ge h+1\)。这时至少四块有非零和；每块都含一颗 \(v_p(n_q)+r_q<h\) 的实际素。任意四行的行列式是 \(p\) 进单位，(8) 就排除了全部本原组合。

在模 \(p^{2h}\) 时，五项的负坐标仅第一、第二项还可能重合，详见 §3 引用的 \(Y_+-Y_-\) 的首个非零位。第二项的正坐标仍为 \(2L-e\bmod p^{2h}\)，因为 \(ph-2\ge2h\)。两项不相等恰由 (9) 第一行在更高模数下保证。这给出所述 \(2h\) 层结论。式 (9) 没有被证明对一切第二情形点强制成立；不满足它时，第 3 节的 \(ph-1\) 层仍适用。另以范数的模幂乘积逐项比较五个坐标的碰撞，在 \(p=5,7,11,13,17,\ h=3,4\) 的 3396 组输入上核对了 (9)、(10) 及去三修正。[有限复核](verify_axis_frobenius_norm_invariants.py)
