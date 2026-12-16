# 单个余因子的 Jacobi 对数、任意重数与全局消去的代价

后续用本稿 (3)、(7) 将 \(p=37\) 的有限排除提高到 \(851519\)，并证明两组余因子在完整交叉整除下恢复费马等式的充要判据。[重数精度、共轭高度与缺陷范数](FERMAT_MARKED_SUPPORT_PRECISION_AND_REAL_DESCENT.md)

令 \(p\ge5\) 为奇素数，\(a^p+b^p+c^p=0\) 为假设的非零本原整数点。固定坐标 \(a\)，令
\[
 \delta=[p\mid a],\quad A=(b^p+c^p)/(b+c)=p^\delta R^p,\quad
 g=(p-1)/2,\quad H=\max(|a|,|b|,|c|).
\]
三个坐标均可这样选取。本文证明每个 \(R\) 的最大素因子至少为 \(p^2\log\log(3H)/400000\)，并在式 (10) 中给出阈值外全部素幂的乘积下界。推导先把同一个 \(R\) 的重数放入其自身各颗素上的非齐次 Jacobi 对数方程。在 \(p=37,59,157\) 时，这些方程已能逐坐标排除一整段素数范围，重数任意。在一般指数上，局部线性组合能达到 \(p(g-1)v_q(R)\) 阶近似；若用同一组整数指数在全部支撑上把精度加倍，其大小受式 (6) 的下界约束。

## 1. Jacobi 和给出整个奇部的生成元

记 \(K=\mathbb Q(\zeta_p)\)，用 \(\sigma_s\zeta=\zeta^s\) 标记其 Galois 群 \(G\)，用横线表示复共轭。对 \(q^e\parallel R\)，\(q\ne p\)，有 \(v_q(a)=e\)，且 \(-b/c\bmod q\) 为非平凡 \(p\) 次单位根。取恰将 \(\zeta\) 约化为该根的素理想 \(\mathfrak v_q\)。在其完备域中
\[
                 v_q(b/c+\zeta)=pe.                                     \tag{1}
\]
事实上 \(v_q((b/c)^p+1)=pe\)，各根简单。又 \(q\equiv1\bmod p^2\)：当 \(p\nmid a\) 时，Furtwängler 第一同余用于 \(q\mid a\)，且 \(q\equiv1\bmod p\)。当 \(p\mid a\) 时，\(a+b,a+c\) 均为整数 \(p\) 次幂，使 \(-b/c\bmod q\) 本身为 \(p\) 次幂。[两种情形的线性因子与分裂素](FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md) · [Gras–Quême，Remark 3(i)](https://arxiv.org/pdf/1103.4692#page=17)

令 \(C=\sum_{p/2<i<p}\sigma_i^{-1}\)，下标 \(i\) 取整数。对每个分裂素理想 \(\mathfrak v\)，取参数 \(t=2\) 的 Jacobi 和 \(J(\mathfrak v)=\sum_x\chi_{\mathfrak v}^{-1}(x)\chi_{\mathfrak v}^{-1}(1-x)\)，其中 \(\chi_{\mathfrak v}(x)\) 约化为 \(x^{(q-1)/p}\)，在零处取零。有限域二项式求和给 \((J(\mathfrak v))=\mathfrak v^C\)。该公式对 \(t=2\) 成立，不要求二是模 \(p\) 的原根。[Jacobi 和的除子及特征方向](FERMAT_PRIMARY_ORIENTED_PRIMES_AND_TAME_RECIPROCITY.md)

在有理群环的奇部，乘以 \(C\) 可逆。对奇复字符 \(\chi\)，其特征值为
\[
       \frac{2-\chi(2)}p\sum_{i=1}^{p-1} i\chi(i)^{-1}.
\]
这是将 \(p\lfloor 2i/p\rfloor=2i-[2i]_p\) 换元所得。后一和非零，由相对类数公式即知。因此可算出 \(D\ge1,\ W\in\mathbb Z[G]\)，使 \(\sigma_{-1}W=-W\)及 \(WC=D(1-\sigma_{-1})\)。程序在基 \(\sigma_i-\sigma_{-i}\ (1\le i\le g)\) 上解有理线性方程，清除分母并逐系数乘回检验。这一步容许 \(p\mid D\)。[奇字符和非零所用的类数公式](LINEAR_REGULAR_UNIT_BLOCKS_AND_TARGET_MASS.md)

定义 \(T_q=J(\mathfrak v_q)^W,\ U=(b+\zeta c)/(b+\zeta^{-1}c)\)。有
\[
   (T_q)=(\mathfrak v_q/\bar{\mathfrak v}_q)^D,\qquad
   U^D=\epsilon\prod_{q\mid R}T_q^{p e_q},\qquad \epsilon\in\mu_{2p}.    \tag{2}
\]
各 \(b+\zeta^i c\) 在 \(p\) 外两两互素，范数为 \(A\)，在分歧素处的共轭赋值相消。因此两边理想相同。奇性又使每个 \(T_q\) 的所有复绝对值为一，\(U\) 亦然；商为单位根。这也算出绝对对数高度 \(h(T_q)=D\log q/(p-1)\)。

## 2. 直接在余因子的素数上读出重数

在 \(\mathfrak v_q\) 处，令 \(\mathcal L_q(u)=q^{-1}\log(u^{q-1})\in\mathbb Z_q\)，适用于所有当地单位。它模 \(q\) 就是费马商 \((u^{q-1}-1)/q\bmod q\)。对 \(j=2,\ldots,g\)，记
\[
 C_j=\frac{\zeta^j-\zeta}{\zeta^{-j}-\zeta},\qquad
 Y_j=p\sum_{\ell\mid R} e_\ell\,\mathcal L_q(\sigma_jT_\ell)
                             -D\mathcal L_q(C_j).
\]
这些项均为单位的对数，包括 \(\ell=q\)，因 \(j\ne\pm1\bmod p\)。写 \(y=b/c,\ y_0=-\zeta\)，则 \(\sigma_j U=(y+\zeta^j)/(y+\zeta^{-j})\)，在 \(y_0\) 的值恰为 \(C_j\)。式 (2) 给
\[
 Y_j=\frac{D(q-1)}q\log(\sigma_j U/C_j),\qquad
                   v_q(Y_j)=pe_q-1+v_q(D).                              \tag{3}
\]
后一等式来自 (1) 及此 Möbius 函数在 \(y_0\) 的单位导数。特别是模 \(q\)，要求**同一列原重数**同时满足 \(g-1\) 行非齐次方程。右边只使用圆分单位，左边的列由 \(R\) 自身的素数及其标记算出。上一稿固定圆分层所能自由指定的驯符号取值于 \(p\) 群；这里观测素 \(q\) 同时也是剩余特征，检测的是模 \(q^2\) 的主单位。

**未标记素的有限域检验。** 固定每颗候选素 \(\ell\) 的参考定向 \(\zeta\mapsto r_\ell\)。若实际标记为 \(r_\ell^{u_\ell}\)，则 \(T_\ell=\sigma_{u_\ell^{-1}}T_\ell^{\rm ref}\)。在观测素 \(q\) 的实际标记 \(t=u_q\) 下，行 \(j\) 用参考生成元在 \(tj/u_\ell\) 方向上的对数，自己的列总用 \(j\) 方向。将 \(u_\ell\) 换成 \(-u_\ell\) 只改变该列的符号。右端在 \(t,-t\) 相同，因为 \(\bar C_j/C_j=\zeta^{-2j}\)。因此即使放宽到每列系数可任取 \(\mathbb F_q\)，枚举模正负的标记已足以证明排除。

还可在枚举前限定标记为
\[
         (p^\delta(1-r_\ell^{u_\ell}))^{(\ell-1)/p}=1
                                      \quad\text{于 }\mathbb F_\ell.       \tag{4}
\]
事实上，第一情形与第二情形中央坐标 \(p\mid a\) 时，\(b,c\bmod\ell\) 均为 \(p\) 次幂，而 \(p^\delta(b+c)\) 是 \(p\) 次幂。若第二情形 \(p\) 整除 \(b,c\) 之一，两个和 \(a+b,a+c\) 中恰有一个需乘 \(p\) 才是 \(p\) 次幂。由于 \(b/c=-r_\ell^{u_\ell}\bmod\ell\) 已是 \(p\) 次幂，\(p\) 在当地也是 \(p\) 次幂，遂仍有 (4)。

## 3. 三个非正则指数的无界重数排除

设 \(P^+(R)\) 为 \(R>1\) 的最大素因子。在两种费马情形、任一坐标，都有下表的严格下界。这里用到了假想点三个 \(R\) 均大于一的[高度界](FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md)。

| \(p\) | \(P^+(R)\) 严格大于 | 范围内 \(1\bmod p^2\) 的素数 | (4) 留下的素数个数，\(\delta=0,1\) | 留下的标记数，模正负，\(\delta=0,1\) |
|---:|---:|---:|---:|---:|
| 37 | 450000 | 26 | 5，13 | 5，14 |
| 59 | 1100000 | 26 | 11，11 | 12，15 |
| 157 | 9000000 | 22 | 8，11 | 10，11 |

下面的有限计算证明表中每项。按升序取剩余候选的第一颗 \(q\)。假设 \(q\mid R\)，对它的每个允许标记 \(t\)，在 (3) 的模 \(q\) 矩阵中先加入其余候选素的所有允许列。若加入右端后秩上升，就已排除。否则可枚举每颗素的一列作同一检验。某颗候选素没有出现等价于允许其系数为零，故该排除涵盖所有含 \(q\) 的子集。删去 \(q\) 后重复，直至集合为空。Jacobi 和直接在整个剩余域求和，在 \(q\) 处将 \(\zeta\) 提升到模 \(q^3\)；某个因子本身赋值为一时先除以 \(q\)，再用其单位部分算费马商。程序分别检查所有这些赋值与式 (2) 完全一致。还以五个实际整数二元型分解作正向对照，其中 \(p=11,(b,c)=(29,12)\) 给出 \(67^2\cdot1409\cdot1871\cdot25147\)，直接代入原重数便满足各行。表中所有排除均无需输入重数上限或另两个余因子。[完整复算程序](verify_fermat_single_cofactor_logarithms.py)

例如 \(p=37,\delta=1,q=5477\) 时参考根为 4191，(4) 只留下 \(t=\pm4\)。若只用 \(q\) 一颗素，取 \(j=2,3\) 的自己的列为 \((1914,3095)\)，右端为 \((5315,179)\)，行列式模 \(5477\) 为 \(538\)。将范围内其余十二颗允许素的全部标记也一并放回，连同右端得到十五列。以候选素升序、各素的正代表 \(u\) 升序排列，方向 \(t/u\) 取模正负的较小正代表，在行 \(j=2,\ldots,16\) 取得十五阶行列式 \(4751\bmod5477\)。因此此处就有一个直接可查的满秩子式。

## 4. 局部各阶消去与全局整数指数

式 (3) 的各行还存在一组有确定精度的线性组合。令 \(m=g-1,\ v_j=\zeta^j+\zeta^{-j},\ s_j=\zeta^{-j}-\zeta^j\)。定义 \(1\le k\le m,\ 2\le j\le g\) 的方阵
\[
 B_{kj}=\frac{(v_1-v_j)^{k-1}}{s_j\prod_{2\le h\le g,\ h\ne j}(v_h-v_j)}.
\]
在每个选定的 \(\mathfrak v_q\) 处该矩阵整且可逆，因差值与 \(s_j\) 都是单位，去掉各列单位后为 Vandermonde 矩阵。精确地有
\[
       v_q\!\left(\sum_{j=2}^g B_{kj}Y_j\right)
                         =kp e_q-1+v_q(D),\quad 1\le k\le m.            \tag{5}
\]
为证，置 \(T=y+y^{-1}\)。由部分分式分解有
\[
 \sum_j B_{kj}\frac{d}{dy}\log\frac{y+\zeta^j}{y+\zeta^{-j}}
       =\frac{(T+v_1)^{k-1}}{y\prod_{j=2}^g(T+v_j)} .
\]
在 \(y_0=-\zeta\)，\(T+v_1\) 有单零点，其余因子均为单位。积分展开的首项为 \((y-y_0)^k\) 乘单位，因为 \(q>k\)。高于 \(k\) 的第 \(n\) 项至多从积分分母损失 \(v_q(n)\) 位，\((n-k)pe_q>v_q(n)\)（\(k<q-1\)）。代入 (1)、(3) 即得 (5)。若原对数矩阵在模 \(q\) 有满行秩，固定 \(e_q\) 所给深度后，仅这些整除条件就让指数向量落在指数为 \(q^{pe_q m(m+1)/2-m+m v_q(D)}\) 的仿射格内，前提是该仿射格非空。这由满行秩映射在 \(\mathbb Z_q\) 上满射及各行规定的模数直接得出，允许暂时把第 \(q\) 个坐标也视为自由变量。这一指数本身不能排除其中一个点。

另一方面，任取非零整数向量 \(n=(n_2,\ldots,n_g)\)，记 \(F(y)=\prod_{j=2}^g((y+\zeta^j)/(y+\zeta^{-j}))^{n_j}\)。在特征零下，\(F\) 在 \(y_0\) 的对数导数必非零。若要求在实际点对每颗 \(q\mid R\) 均有 \(F(y)/F(y_0)\equiv1\bmod\mathfrak v_q^{2pe_q}\)，则必有
\[
                  \sum_j |n_j| \ \ge\ R^{2p/(p-1)}/p
                      \ \ge\ H^2/[p(2p^\delta)^{2/(p-1)}].                \tag{6}
\]
证明如下。置 \(w_t=1/(\zeta^t-1)+1/2\)，则 \(w_{-t}=-w_t\)，且 \(w_1,\ldots,w_g\) 在 \(\mathbb Q\) 上线性无关。其共轭的每个奇字符分量均非零：由 \(1/(\zeta^t-1)=p^{-1}\sum_{i=1}^{p-1}i\zeta^{it}\)，相应字符和是一个非零 Gauss 和乘一个非零的 \(\sum_i i\chi(i)\) 再除 \(p\)。各奇字符重数一即得独立性。现在
\[
             \zeta F'(y_0)/F(y_0)=\sum_{j=2}^g n_j(w_{j-1}+w_{j+1}).
\]
以模正负的下标 \(1,\ldots,g\) 为顶点，\(j-1,j+1\) 为边；奇数顶点与偶数顶点各为一条步长二的链，最后一条边连接二链，合起来是树。\(g=2\) 时也是一条边。每行在对应的两个顶点有非零系数，逐次去掉叶子便知这些行独立。故上式非零。乘 \(1-\zeta\) 后成为代数整数 \(\alpha\)，每个复绝对值至多为 \(p\sum|n_j|\)，这里用了 \(|1-\zeta^t|\ge2\sin(\pi/p)\ge4/p\)。

在 \(\mathfrak v_q\) 处，把 \(F(y)/F(y_0)\) 展成 \(y-y_0\) 的幂级数，整数指数保证系数当地整，线性项系数为 \(F'(y_0)/F(y_0)\)。由 (1)，再消去 \(pe_q\) 位恰要求 \(\mathfrak v_q^{pe_q}\mid\alpha\)。由 \(\bar w_t=-w_t\) 还有 \(\bar\alpha=\zeta^{-1}\alpha\)，故在相异的共轭素处也有 \(\bar{\mathfrak v}_q^{pe_q}\mid(\alpha)\)。于是非零绝对范数至少为 \(R^{2p}\)，给出 (6) 第一式；第二式用 \(H^{p-1}\le 2p^\delta R^p\)。这说明为何 (5) 中依赖圆分域的系数不能直接改写成小整数指数的全局乘积。

反过来，要求一阶导数在每个 \(\mathfrak v_q\) 处消失 \(pe_q\) 位的整数指数格，指数恰为 \(R^p\)。每个单独的对数导数 \(s_j/[(y_0+\zeta^j)(y_0+\zeta^{-j})]\) 在这些素上都是单位，且各个局部商环就是 \(\mathbb Z/q^{pe_q}\)；只变动一个整数坐标已能经中国剩余定理实现所有剩余值。取 \(m=g-1,\ L=\lfloor R^{p/m}\rfloor\)，盒 \([0,L]^m\) 内有多于 \(R^p\) 个点，取同剩余值之差。于是实现这一阶额外消去所需的最小 \(\ell^1\) 范数介于 \(R^{p/g}/p\) 与 \(m\lfloor R^{p/m}\rfloor\) 之间。这两个界均保留所有素的原重数。

## 5. 一组支撑固定时的有效重数上界

给定任意一组非空有限素数，允许它们作为一个 \(R\) 的完整支撑；其余两个余因子任意。即使第 3 节的低位筛没有矛盾，也可对该支撑给出有限的有效搜索界。单一二元型固定素支撑的有效有限性属经典 Thue–Mahler 理论。这里将所需对数的个数具体压为 \(h+1\)，其中 \(h=\omega(R)\)，并显式给出其底数。

取 \(q\mid R\) 使 \(E=e_q=\max e_\ell\)，令 \(P_0=P^+(R),\ d=p-1,\ n=h+1,\ V=(D+4)\log P_0\)。任取 \(2\le j\le g\)，从 (2) 得
\[
 \Xi=v_q\left(C_j^{-2pD}\prod_{\ell\mid R}
                    (\sigma_jT_\ell)^{2p^2e_\ell}-1\right)
                         =pE+v_q(D).
\]
确实括号中减一之前为 \((\sigma_j U/C_j)^{2pD}\)，而 \(\sigma_j U/C_j-1\) 有精确赋值 \(pE\)，可直接提升赋值。因而该乘积不等于一。所有底数在观测素上均为单位，\(h(\sigma_jT_\ell)=D\log\ell/d\)，而 \(C_j\) 为单位且所有复绝对值在 \(1/p,p\) 之间。可用 \(V\) 同时控制高度、原文要求的复对数以及 \(\log q\)。应用 Yu 的显式 \(q\) 进对数界得
\[
 \begin{aligned}
 C_*&=7\cdot10^5(10nd)^{2(n+1)}P_0^{d}V^n\log(24ndV),\\
 E&<2C_*\log(8C_*dp^2D).                                                \tag{7}
 \end{aligned}
\]
所用的是原文印刷页 16 的第一条推论。底数所生成数域次数至多为 \(d\)，\(q\) 在其中完全分裂，故与此处采用的赋值归一化相同。代入时将 \(\sqrt{\log q}\) 下界为一，将 \(B=\max |b_j|\) 上界为 \(2p^2DE\)，得到 \(E<C_*\log(4dp^2DE)\)。若 \(x\le A\log(Fx)\) 且 \(A,F\ge2\)，在 \(2A\log(2AF)\) 处右边已小于左边，且此后差值递增，给出 (7)。实际支撑可小于给定集合，逐子集取界或把 \(h,P_0\) 增大即可。结合[部分标记恢复定理](FERMAT_DIRECTED_SYMBOL_REALIZATION_AND_COFACTOR_LATTICE.md)即得有限判定。第 3 节的数值结论仅用模 \(q\) 的等式，与这个很大的超越数论常数无关。[Kunrui Yu, *Linear forms in p-adic logarithms II*, pp. 15–16](https://www.numdam.org/item/CM_1990__74_1_15_0.pdf)

对变动的单个余因子，(7) 也给出一致的逐坐标估计。奇部矩阵的各项属于 \(\{-1,0,1\}\)，故 \(D\le g^{g/2}\)（取最小清分母，按 Hadamard 界）。将它代入 (7) 并用 \(H^{p-1}\le 2pP_0^{phE}\)，得
\[
 \log\log(3H)\ll p\log P_0+
       (h+1)\big[p\log(2p)+\log(2h+2)+\log\log(3P_0)\big].
\]
常数绝对有效。每一项分别来自 \(P_0^d,\ V^n,\ (10nd)^{2(n+1)}\) 或最终的高度换算。特别是固定 \(p\)，令 \(Y_0=P_0/p^2\)，由下一节的等差数列素数上界，\(h\ll Y_0/\log Y_0\)，故对每个坐标均有 \(\log\log(3H)\ll_p Y_0\)。

## 6. 三组支撑均变化时的高度约束

令 \(P=P^+(R_aR_bR_c),\ N=\omega(R_aR_bR_c),\ L=\log P\)，并令 \(E\) 表示三组中的最大重数。借助另外两组余因子的**有理**比值，可把 Yu 界中的数域次数降至一。取 \(q^E\parallel R_i\)，令 \(t=A_j/A_k\)。在观测素处，\(t\) 距某个非平凡 \(p\) 次单位根的精确赋值为 \(E\)，因而 \(v_q(t^p-1)=E\)。精确性可由 (1) 直接看出：将 \(x=a_i/a_k\) 及 \(\xi\equiv-a_j/a_k\bmod q\) 的单位根代入，有 \(t\equiv(\xi-x)/(1+x)\bmod q^{pE}\)，且 \(1+\xi\) 是单位。[余因子比的公式 (9)](FERMAT_DIRECTED_SYMBOL_REALIZATION_AND_COFACTOR_LATTICE.md)

现在 \(t^p=p^{p(\delta_j-\delta_k)}(R_j/R_k)^{p^2}\)。删去零指数后，共有 \(2\le n\le N\) 个不同有理素底数，各不等于 \(q\)，它们的对数高度及 \(\log q\) 均至多为 \(L\)。Yu 的同一推论给
\[
 E< 7\cdot10^5(10n)^{2(n+1)}
     \frac{q^2L^n}{(\log q)^{n+1}}\log(24nL)\log(2p^2 E).
\]
设
\[
 K_N=7\cdot10^5(10N)^{2(N+1)}(N+1)^{N+1},
 \qquad A_*=K_N P^2\log(24NL)/L .
\]
写 \(u=\log(P/q)\ge0\)，则 \(L/\log q\le1+u\)，且 \(e^{-2u}(1+u)^{n+1}\le(n+1)^{n+1}\)。因此
\[
 E<2A_*\log(4p^2 A_*),\qquad
 H^{p-1}\le2p P^{pNE}.                                                  \tag{8}
\]
特别是固定 \(N\) 时，\(\log H\ll_N P^2\log P\,\log(24N\log P)\)。对任意 \(N\)，(8) 给出 \(\log\log(3H)\ll N\log(2N)+\log P\)，其中常数绝对有效，因为 \(\log K_N=O(N\log(2N))\) 且 \(p^2<P\)。所有支撑素都是 \(1\bmod p^2\)，对 \(Y=P/p^2>2\)，Brun–Titchmarsh 不等式给 \(N\le 2pY/((p-1)\log Y)\)。因此在支撑与重数都没有预设上界时仍有
\[
                   \log\log(3H)\ll \log p+P/p^2.                        \tag{9}
\]
此处 \(P\) 是三组的联合最大素，不是每个 \(R_i\) 的最大素。(9) 限制任意大高度反例所需的大素，尚缺一个相冲突的全局上界。第 3 节对三个指定指数给出的是逐坐标排除。对任意支撑，式 (3) 或 (5) 的非齐次方程是否必在至少一处无解，仍未证明。[Montgomery–Vaughan, *The large sieve*, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

## 7. 每个余因子的大素幂总量

可以把 (9) 加强到**每个**余因子，且控制指定范围之外的总对数大小。这里用到 (6) 来保证一个较低高度的代数数非零。令 \(X\ge2p^2,\ s=\#\{\ell\mid R:\ell\le X\}\)，并完整保留重数，置 \(R_{>X}=\prod_{\ell\mid R,\ell>X}\ell^{e_\ell}\)。存在绝对有效常数 \(C_0\)，使
\[
 \boxed{\quad \log(3H)\le
   \exp\{C_0[\log X+(s+1)\log(2p(s+1))]\}
                 (1+\log R_{>X}).\quad}                                 \tag{10}
\]
固定 \(p,X\) 时，这要求阈值外的素幂占有一个有效的正对数份额。下面的证明给出对 \(p,X,s\) 一致的依赖。

**小系数的 Jacobi 和乘积。** 对 \(y=b/c\)，取 \(F(y)=U^{(1\pm\sigma_2)C}\)，其中群环只作用在系数 \(\zeta\) 上。将其写成第 4 节的共轭单项式时，\(U^C\) 在 \(j=1,\ldots,g\) 的每个指数为 \(1\) 或 \(-1\)，因为 \(C\) 在每对相反下标中恰选一个。可选正负号使 \(j=1\) 的指数为零，其余 \(n_j\) 绝对值至多二。这些数不全为零，因 \(C\) 在奇部可逆，且 \(2\not\equiv\pm1\bmod p\)。令
\[
 G_\ell=(J(\mathfrak v_\ell)/\bar J(\mathfrak v_\ell))^{1\pm\sigma_2}.
\]
按式 (2) 同样比较理想和全部复绝对值，有 \(F(y)=\epsilon'\prod G_\ell^{pe_\ell}\)。每个 \(G_\ell\) 的绝对对数高度至多 \(2\log\ell\)，在任一观测素 \(\mathfrak v_q\) 处均为单位（若 \(\ell=q\)，用刚消去的 \(j=1\) 系数）。高度估计来自 \(J\) 为代数整数且全部复绝对值为 \(\sqrt\ell\)。另有 \(h(F(y_0))\le 2g\log p\)，其中 \(y_0=-\zeta\)。

对每颗 \(q\mid R\)，有 \(F(y)/F(y_0)\equiv1\bmod\mathfrak v_q^{pe_q}\)。该比值不可能是单位根：若是，则因 \(q\nmid2p\) 它必为一，继而在全部支撑上均可消去到双倍精度，与 (6) 矛盾，因 \(\sum|n_j|\le2g\)，而 \(R\ge2p^2+1\)。因此可以对这个同一个非零的“乘积减一”应用对数界。

**把大素幂合并为一个底数。** \(s=0\) 时由高度界立即得 (10)。否则在不超过 \(X\) 的支撑中取 \(e_q=E\) 最大者。令最后一个底数为
\[
 \Gamma=F(y_0)^{-2p}\prod_{\ell>X,\ \ell\mid R}G_\ell^{2p^2e_\ell}.
\]
其高度至多 \(4p g\log p+4p^2\log R_{>X}\)。下式的最后一个指数恒等于一：
\[
    pE\le
    v_q\!\left(\Gamma\prod_{\ell\le X,\ \ell\mid R}G_\ell^{2p^2e_\ell}-1\right)
      <\infty.                                                         \tag{11}
\]
因此可用 Yu 的定理 \(2'\) 去掉大素幂高度旁的 \(\log E\) 因子。为核查常数的依赖，下列为具体代入。取 \(n=s+1,\ d_0=[\mathbb Q(\Gamma,\{G_\ell:\ell\mid R,\ \ell\le X\}):\mathbb Q]\le p-1\)，此处生成域只取实际出现的 \(G_\ell\) 及 \(\Gamma\)。观测素在该域的剩余次数为一，原定理中的 \(f_0\le2\)，辅助素数为二。前 \(n-1\) 个高度参数都取 \(V_0=3\log X\)，最后一个取 \(V_n=\max(V_0,10p^2(1+\log p+\log R_{>X}))\)。这也覆盖主值复对数，因为各 \(G_\ell\) 的复绝对值为一，\(\Gamma\) 的复绝对值只由 \(F(y_0)\) 的共轭控制。指数参数取 \(B_n=1,\ B=2p^2 E\)。最后的指数有最小的 \(q\) 进赋值零。

写原文定理中的 \(\Phi=K_q V_n\)。其因子除了绝对常数的 \(n\) 次幂以外，至多为
\[
 (n+1)^{2n+3}\,q^2\,d_0^{2n+2}\, V_0^{n-1}
       \max\{\log(2^{14}n^2d_0^3 V_0),\,2\log q\};
\]
分母 \((\log q)^{n+2}\) 可忽略。原文另一个量为 \(Q=q(20nd_0)^{2(n+1)}(4d_0^2V_0)^n\)。因此
\[
 \log(2+K_q)+\log(2+Q)\ll\log X+n\log(2np).
\]
这里 \(n\log\log X\le n\log(2n)+\log X\)。在定理 \(2'\) 中选 \(j=n\) 以及 \(\eta=\min(1/(4p),K_q/(8d_0))\)，则 \(0<\eta\le\omega\Phi/(4d_0V_n)\) 且 \(1\le\omega\le15/7\)。上界中的第二项 \(\eta B/B_n\le pE/2\)，由 (11) 排除。第一项是 \(\omega K_q V_n\log((2\eta)^{-1}\omega K_q Q)\)，其中 \(K_q/\eta=\max(4pK_q,8d_0)\)。这给出 \(E\le \exp\{C[\log X+n\log(2np)]\}V_n\)。代入 \(H^{p-1}\le2p(R_{>X}X^{sE})^p\) 并吸收 \(V_n\) 中的 \(p\) 因子即证 (10)。[Kunrui Yu，定理 \(2'\)，印刷页 21](https://www.numdam.org/item/CM_1990__74_1_15_0.pdf#page=8)

例如 (10) 可统一取 \(C_0=100\)。写 \(Z=\log X+n\log(2pn)>9\)。原定理中的 \(\rho'C'_1\le 2\cdot270348\cdot200^n\)。对 \(K_q\) 的上式逐因子取对数：此常数至多贡献 \(5Z\)，\((n+1)^{2n+3}\) 至多 \(4Z\)，\(q^2\) 至多 \(2Z\)，\(d_0^{2n+2}\) 至多 \(3Z\)，\(V_0^{n-1}\) 至多 \(Z\)（用 \(n\log(3\log X)\le n\log(3n)+\log X\)），末项至多 \(2Z\)。故 \(K_q\le e^{20Z}\)。由 \(Q\) 的定义同样有 \(Q\le e^{20Z}\)，这里 \(2(n+1)\log(20nd_0)\le6n\log(2pn)\)。于是 \((2\eta)^{-1}\omega K_q Q\le e^{45Z}\)，(11) 给 \(E\le e^{22Z}V_n\)。再用 \(V_n\le e^{2Z}(1+\log R_{>X})\) 和 \(s\log X\le e^{2Z}\) 代入高度式即足够。

有两个直接推论。

1. **绝对有效的逐坐标最大素界。** 对任意上述素指数和每个 \(R_i\)，存在同一绝对有效 \(c>0\)，使
   \[
                       P^+(R_i)\ \ge\ c\,p^2\log\log(3H).              \tag{12}
   \]
   令 \(X=P^+(R_i),\, h=\omega(R_i),\,Y=X/p^2\)。此处使用前稿已证的[支撑数推论 \(p<(73728h)^{24}\)](FIRST_CASE_ODD_ROOTS_AND_SPLIT_PRIME_POWERS.md)，故 \(\log p\ll\log(2h)\)。在 (10) 取 \(R_{>X}=1\)，得 \(\log\log(3H)\ll\log X+h\log(2h)\)。由 Brun–Titchmarsh，\(h\ll Y/\log Y\)，故 \(h\log(2h)\ll Y\)。同时 \(\log X=2\log p+\log Y\ll Y\)。显式地，\(h\le Y/2\)，所引支撑数界给 \(\log p<440\log(2h)\)，且 \(h\log(2h)\le 2.5Y\)。从而 \((h+1)\log(2p(h+1))\le 2210Y\)，\(\log X\le881Y\)。结合 \(C_0=100\)，(12) 可取 **\(c=1/400000\)**。
2. **增长阈值之外的素幂。** 对每个 \(0<\varepsilon<1\)，有仅依赖 \(\varepsilon\) 的有效 \(c_\varepsilon>0\)。固定 \(p\) 且 \(H\) 充分大时，对每个 \(R_i\) 都有
   \[
      \log (R_i)_{>c_\varepsilon p^2\log\log(3H)}
                              \ \ge\ (\log(3H))^{1-\varepsilon}.         \tag{13}
   \]
   写 \(T=\log\log(3H)\)，取 \(X=c_\varepsilon p^2T\)。当 \(T\) 超过依赖 \(p,\varepsilon\) 的有效门槛，有 \(\log p\le\log(c_\varepsilon T)\)。由 Brun–Titchmarsh，\(s+1\ll c_\varepsilon T/\log(c_\varepsilon T)\)，从而 \((s+1)\log(2p(s+1))\ll c_\varepsilon T\)，隐含常数绝对。再取 \(c_\varepsilon\) 足够小，使 (10) 指数至多为 \(\varepsilon T/2\)（\(\log X=o(T)\)）。所以 \(1+\log R_{>X}\ge\exp((1-\varepsilon/2)T)\)，给出 (13)。这一推论直接来自 (10)，不用前稿的支撑数推论。

(10)–(13) 允许三个余因子的素数及重数一起变化。它们要求大高度配有足量的大素幂；要闭合一般非正则指数，仍需用这些素上的标记或相互作用取得与此冲突的上界。
