# 第一情形的 Pollaczek 子式、共同坐标比与例外素数

设 \(p\ge5\) 为素数。第一情形指本原非零整数解 \(a^p+b^p+c^p=0\) 满足 \(p\nmid abc\)。以下的计数对象是一套可逐素检验的必要条件所留下的素数，故无须预设有反例。对每个 \(\varepsilon>0\)，到 \(x\) 为止通过这套条件的素数有
\[
       O_\varepsilon\!\left(x^{2/3}(\log x)^{118/105+\varepsilon}\right).       \tag{1}
\]
若指定原坐标比属于一个固定代数轨道，且这个轨道有实嵌入，则其未排除数至多为
\[
       O_{\tau,\varepsilon}\!\left((\log x)^{142/35+\varepsilon}\right).       \tag{2}
\]
特别包括坐标碰撞和黄金轨道。两个结论均为本稿组合推导；本文不主张文献优先权。以下单列所引定理、模素数的坏约化和原点的量词。

## 1. 最小非零费马商对每个实际坐标比的限制

记 \(\ell_p\) 为使 \(s^{p-1}\not\equiv1\bmod p^2\) 的最小正整数 \(s\)（限 \(p\nmid s\)）。费马商模 \(p\) 的可加性说明 \(\ell_p\) 为素数，且 \(q_p(p-1)=1\bmod p\) 保证 \(\ell_p<p\)。第一情形的 Wieferich 条件排除 \(\ell_p=2\)。对充分大 \(p\)，Granville–Monagan 的定理 3、定理 4(a) 和引理 18 可用于同一假想点的**每个**有序负坐标比 \(t\in\mathbf F_p\setminus\{0,1\}\)。局部反射参数 \(Y/(X+Y)=-Y/Z\bmod p\) 也在这同一轨道内，因为 \(X+Y+Z=0\bmod p\)。[Granville–Monagan 原文，印刷页 342–344](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=14) · [反射的逐权必要条件](FIRST_CASE_CUMULANT_RESULTANTS.md)

令 \(U(n)=\{1\le j<n:(j,n)=1\}\)，行列均按其自然顺序。设 \(m=n+b\)，其中 \(b\in U(n)\)。以 \(\alpha(j,n,m)\) 表示 \(j/n\bmod m\) 的最小正代表。定义
\[
 C_n(T)=(T^{\alpha(j,n,n+b)})_{b,j\in U(n)},\qquad
 F_n(T)=T^{-2\varphi(n)}\det C_n(T).                                      \tag{3}
\]
写 \(\ell_p=2h+1\)。若 \(t^{\ell_p-1}\ne1\)，则 \(F_n(t)=0\bmod p\) 对某个 \(4\le n\le h\) 成立。事实上，原文定理 3 给初始消失系统 \((W_{4,t})\)。这是要求全部较小分母的和消失的嵌套系统。若 \((W_{h+1,t})\) 成立，引理 18 取 \(m=h\) 给 \(q_p(2h+1)=0\)，矛盾。这也处理 \(h<4\) 时的空区间。否则取使 \((W_{n,t})\) 真而 \((W_{n+1,t})\) 假的首个 \(n\)。引理 9(iv) 消去非本原列，分母 \(n\) 的本原列给出非零向量。定理 4(a) 在所有 \(1\le m<2n,\ (m,n)=1\) 上给出这个向量的齐次方程。取出 (3) 的行即得结论。另一种可能 \(t^{\ell_p-1}=1\) 必须保留。

## 2. 一个首一且常数项为单位的子式【本稿推导】

每行的指数互异，因为 \(1\le j<n<m\)。指数 \(1\) 要求 \(j=n\)，不在列内。该行的最小值 \(2\) 仅在 \(j=n-b\) 达到，最大值 \(m-1\) 仅在 \(j=b\) 达到。两组列标各自遍历 \(U(n)\)。所以行列式展开的最低次项与最高次项都各由唯一的排列给出。最高次项系数为 \(+1\)，最低次项系数是置换 \(b\mapsto n-b\) 的符号。因此 \(F_n\in\mathbf Z[T]\) 首一，常数项为 \(\pm1\)，且
\[
 \deg F_n=\frac32(n-2)\varphi(n),\qquad \|F_n\|_1\le\varphi(n)!.             \tag{4}
\]
次数公式用 \(\sum_{b\in U(n)}b=n\varphi(n)/2\)，也适用于 \(F_2=1\)。若 \(|z|=r\ge2\)，每行对角元的绝对值 \(r^{m-1}\) 严格大于其余元的绝对值之和，因为其指数是 \([2,m-2]\) 内的不同整数。严格行对角占优给 \(\det C_n(z)\ne0\)。又因互补的列满足 \(\alpha(n-j,n,m)=m+1-\alpha(j,n,m)\)，反转各列对 (3) 给 \(T^{\deg F_n}F_n(1/T)=\pm F_n(T)\)。所以其所有复根都在 \(1/2<|z|<2\)。

对整数 \(L\ge3\) 取
\[
 U_L(T)=
   \prod_{n=2}^{\lfloor(L-1)/2\rfloor}F_n(T)
   \prod_{\substack{3\le r\le L\\r\ {\rm prime}}}(T^{r-1}-1),
 \qquad P=\operatorname{rad}(U_L),                                        \tag{5}
\]
其中 \(\operatorname{rad}\) 取各首一不可约因子一次。二者都是整系数首一多项式，根是代数单位，全部复根的模小于 \(2\)。整系数首一分解保证二者模任何素数都有相同根集。由 §1，只要 \(\ell_p\le L\)，同一原点的每个轨道值都满足 \(P(t)=0\bmod p\)。记 \(M(G)=|a|\prod_i\max(1,|z_i|)\) 为 \(G=a\prod_i(T-z_i)\) 的 Mahler 测度。由 (4)、\(M(F_n)\le\|F_n\|_1\) 及乘法性得
\[
             \deg P\ll L^3,\qquad \log M(P)\ll L^2\log(2L).                \tag{6}
\]
这里 \(M(F_n)\le\|F_n\|_1\) 也可由单位圆上 \(\log |F_n|\) 的平均值公式直接得到。平方自由化只会降低测度。

## 3. 同时保留 \(t\) 与 \(1-t\)【本稿推导】

令 \(Q(T)=(-1)^{\deg P}P(1-T)\)，\(H=\gcd_{\mathbf Q[T]}(P,Q)\) 取首一。三者均为整系数首一且 \(H\) 平方自由。即便约化会增加公因子，仍可用一个非零整数完整计入这一可能：
\[
 D_L=\left|\operatorname{Res}(P/H,Q/H)\right|\ge1,\qquad
                         \log D_L\ll L^6.                                \tag{7}
\]
空积及常数 \(1\) 的结式取 \(1\)。两商互素且首一，其全部复根分别满足 \(|z|<2,\ |z|<3\)，故两两根差绝对值至多 \(5\)，这就给出 (7)。若 \(p\nmid D_L\)，一切模 \(p\) 公共根均来自 \(H\)。第一情形要求 \(t,1-t\) 各为 \(P\) 的根，故这样的素数有 \(H(t)=0\bmod p\)。

**共同因子的次数。** 有绝对常数使
\[
                        \deg H\ll 1+\log M(P)\ll L^2\log(2L).              \tag{8}
\]
证明如下。除去 \(T^2-T+1\) 的至多两个根。其余每个首一不可约因子的根 \(\theta\) 和 \(1-\theta\) 都是代数单位。对 \(\theta\) 的所有共轭值 \(z\)，均有 \(|z|,|1-z|<2\)。置
\[
 B(z)=\max(|z|,|z|^{-1},|1-z|,|1-z|^{-1}).
\]
取绝对常数 \(\delta>0\) 使 \(B(z)\le1+\delta\) 时 \(|z^2-z+1|\le1/2\)。这样的 \(\delta\) 存在，因为两条单位圆 \(|z|=|1-z|=1\) 的交点正好是 \(z^2-z+1=0\)，且上述邻域可限制在紧集内。其余嵌入总有 \(|z^2-z+1|\le7\)。若因子次数为 \(e\)，其非零整数范数 \(\left|N(\theta^2-\theta+1)\right|\ge1\) 迫使至少 \(e\log 2/\log14\) 个嵌入满足 \(B(z)>1+\delta\)。于是 \(\sum_z\log B(z)\gg e\)。又
\[
 \sum_z\log B(z)
 \le\sum_z\left(|\log|z||+|\log|1-z||\right)
 =2\sum_z\bigl(\log^+|z|+\log^+|1-z|\bigr).
\]
等号用到两个单位的绝对范数都是一。对所有这些不可约因子求和，所有 \(z\) 互异，所有 \(1-z\) 也互异，并都在 \(P\) 的根中，故最后一式的总和至多 \(4\log M(P)\)。这证明 (8)。也可直接用 Zagier 对 \(h(\theta)+h(1-\theta)\) 的显式正下界得到 (8)。[Zagier，Algebraic Numbers Close to Both 0 and 1](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2152970/fulltext.pdf)

## 4. 与同一点上的非零 Bernoulli 权取结式

写 \(\kappa_1(T)=T,\ \kappa_{k+1}=T(1-T)\kappa'_k,\ A_k=\kappa_k/(T(1-T))\)（\(k\ge2\)）。对奇 \(3\le k\le p-2\)，第一情形的伪单位与反射给出
\[
 B_{p-k}\not\equiv0\bmod p\quad\Longrightarrow\quad
            A_k(t)=0\bmod p\quad\text{对每个实际轨道值 }t.                 \tag{9}
\]
这一区间的 Bernoulli 数都是 \(p\)-整的。Rolle 归纳给 \(A_k\) 的全部 \(k-2\) 个复根严格位于 \((0,1)\)，且首项系数的绝对值是 \((k-1)!\)。因此 \(\|A_k\|_1\le 2^{k-2}(k-1)!\)。对任一首一、常数项为单位的整数多项式，其根不可能与 \(A_k\) 有公共值：否则公共根的全部共轭均在 \((0,1)\)，其绝对范数严格介于零和一之间，违反单位条件。[局部伪单位、实根与结式](FIRST_CASE_CUMULANT_RESULTANTS.md)

式 (9) 也可直接从经典 Mirimanoff 条件核查指标。以 \(f_j(w)=\sum_{i=1}^{p-1}i^j w^i\)，原文定理 1(i) 给 \(B_{p-1-j}f_j(w)=0\)。在 \(\mathbf F_p(w)\) 中有 \(\sum_{i=0}^{p-1}w^i=(1-w)^p/(1-w)\)。令 \(z=w/(w-1)\)，则 \(1/(1-w)=1-z\)，且 \(w\,d/dw=z(1-z)\,d/dz\)。对等式取 \(j=k-1\ge1\) 次 Euler 导数即得 \(f_{k-1}(w)=-(1-w)^p\kappa_k(z)\)。当 \(w\) 遍历同一原点的轨道，\(z\) 也遍历该轨道，式 (9) 遂得。[Granville–Monagan 定理 1(i)](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=6)

特别地，以下全是可由整数运算得到的非零正整数：
\[
 E_{L,k}=|\operatorname{Res}(H,A_k)|,\qquad
      \log E_{L,k}\ll \deg(H)\,k\log(2k).                                \tag{10}
\]
高度估计在 \(H\) 的复根上计算 \(A_k\)，使用 \(|z|<2\)。故当 \(p\nmid D_L,\ \ell_p\le L\) 时，**每个**实际非零权 (9) 都要求 \(p\mid E_{L,k}\)。例如可仅以 \(U_L\) 代替 \(H\) 直接取结式，无须扣除 (7) 的素数；其次数成本为 \(O(L^3)\)。式 (8) 给出 (1) 所用的较小成本。

**逐素的两个最小指标。** 令 \(\delta_p\) 为满足 (9) 左边的最小奇数 \(k\)。前稿 §6 给其存在性，并给 \(\delta_p\le2\lceil\sqrt p\rceil-1\)。对每颗充分大的假想第一情形指数，另有绝对常数 \(c>0\) 使
\[
                  \ell_p^2\,\delta_p\log(2\delta_p)\ \ge\ c\log p.           \tag{10a}
\]
这里可直接使用与实际坐标比对应的**一个**子式。由 §1，取 \(S=F_n\)（\(n\le(\ell_p-1)/2\)）或 \(S=T^{\ell_p-1}-1\)，则 \(S(t)=0\)。由 (4)，\(\deg S=O(\ell_p^2)\)。同 (10) 的单位范数与高度证明给 \(0<|\operatorname{Res}(S,A_{\delta_p})|\le\exp(O(\ell_p^2\delta_p\log(2\delta_p)))\)，而 \(p\) 整除它。特别地，在 \(\ell_p\) 有固定上界的分支中，最小非零 Bernoulli 权至少为常数倍的 \(\log p/\log\log p\)，常数依赖该上界。

## 5. 素数计数与量词

以下给 (1) 一个与反例是否存在无关的明确定义。对每颗 \(p\) 用实际 \(\ell_p\) 构造 (5)，检查是否存在 \(t\ne0,1\) 使六个轨道值全都通过 (5)，且对**全部**满足 (9) 左边的权，这六个值全都通过 (9) 右边。记能通过的素数集合为 \(\mathcal C\)，有界的初始素可全部计入。它包含所有可能产生第一情形反例的素指数。取较大的 \(L\ge\ell_p\) 仍保留每个通过检验的坐标。下文不要求找出某个素数的实际反例。

用深二矩阵的计数引理。令 \(Z_d\) 表示 \(3\le k\le 2d-1\) 的所有奇权均有 \(B_{p-k}=0\bmod p\) 的素数（在 \(p>2d+1\) 使用）。在 \(X/2<p\le X\)、\(d\to\infty,\ d\le X^{1/3}/4\) 时，有一致估计
\[
                         \# Z_d(X/2,X]\ll X/d.                           \tag{11}
\]
为说明参数的一致性，取辅助素 \(2X/d^2\le q\le4X/d^2\)，置 \(m=dq\)。有 \(q>2d+1,\ q>\sqrt{2m}\)。在模 \(q\) 秩至少 \(d^2-2\) 的基矩阵中选单位子式，以全部 \(q\) 个细指标放大，得到非零的 \(N=(d^2-2)q\) 阶有理子式。在 \(Z_d\) 之素 \(p\) 上，该子式模 \(p\) 秩至多 \(p\)，且 \(p>2m,\ N-p\ge X/2\) 对充分大的 \(X\) 成立。分母中小素的总层数按对数计为 \(O(m/d+\sqrt m)=O(m/d)\)。其余整化指数及实位高度合计 \(O(dm^2(1+\log d))\)，常数绝对。乘积公式给个数 \(O(dm^2(1+\log d)/(X\log X))=O(X/d)\)。细指标的整化、张量公式和分母的逐素估计见前稿 §§3、4、7、8。[深二矩阵的有理子式与秩界](FIRST_CASE_DENSITY_ONE_FROM_BERNOULLI_NUMBERS_AND_DEPTH_TWO_MOMENTS.md)

对固定 \(\eta>0\)，置 \(\kappa=59/35+\eta,\ L=\lceil(\log X)^\kappa\rceil\)。Bourgain–Ford–Konyagin–Shparlinski 定理 3 给 \(\delta(\eta)>0\)，在 \(X^{1-\delta}<p\le X\) 至多一颗素数例外，其余有 \(\ell_p\le L\)。充分大时该区间包含 \((X/2,X]\)。若改用对所有 \(p\ge5\) 的 Granville 界 \(\ell_p<(\log p)^2\)，则取 \(\kappa=2\)，无需单计该例外素。[BFKS 定理 3](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf#page=3) · [Granville 定理 3](https://dms.umontreal.ca/~andrew/PDF/Smooth2.pdf)

记 \(J=L^2\log(2L)\)，取 \(d=\lfloor (X/J)^{1/3}/4\rfloor\)。在所考察区间中，通过检验的素或属于费马商至多一个的例外，或整除 \(D_L\)，或在 \(Z_d\)，或整除 \(\prod_{3\le k\le2d-1,\ k\ {\rm odd}}E_{L,k}\)。由 (7)、(8)、(10)、(11)，其总数至多
\[
 O_\eta\!\left(1+\frac{L^6}{\log X}+\frac Xd+
             \frac{Jd^2\log(2d)}{\log X}\right)
            = O_\eta(X^{2/3}J^{1/3}).
\]
这里每个区间内的不同素因子至少贡献 \(\log(X/2)\)。在二进区间上求和，并以任意小的对数幂吸收 \((\log\log x)^{1/3}\)，令 \(\eta\) 足够小，即得 (1)，其中 \(118/105=(2/3)(59/35)\)。只用 Granville 的逐素上界也得到 \(O(x^{2/3}(\log x)^{4/3}(\log\log x)^{1/3})\)。这两个估计针对上述联合检验 \(\mathcal C\)。此前只用 \(\operatorname{Res}(A_k,T^{k-2}A_k(1/T))\) 的筛有其自身的例外集合。

整数指数也可还原：若 \(a^n+b^n=c^n,\ (n,abc)=1\)，则 \(n\) 的每个奇素因子都在 \(\mathcal C\) 中。对任意 \(\sigma>2/3\)，(1) 给 \(\sum_{p\in\mathcal C}p^{-\sigma}<\infty\)，乘上素数 \(2\) 的单个 Euler 因子仍收敛。因此到 \(x\) 为止，这项检验给 \((n,abc)=1\) 型反例留下的整数指数至多 \(O_\sigma(x^\sigma)\)。

## 6. 固定实代数轨道

给定代数数 \(\tau\notin\{0,1\}\)，假定某个共轭为实。用 \(T\mapsto1-T,\ 1/T\) 生成的六种变换，先将该共轭变到 \(u\in(0,1)\)，再取 \(1/\min(u,1-u)\)。这样选定一个代数数 \(\theta\) 在那个嵌入下有 \(|\theta|\ge2\)。若一颗素上原坐标比轨道包含 \(\tau\) 的允许约化，则也包含 \(\theta\) 的约化，固定分母涉及至多有限颗素数。此说法同样适用于复轨道中某个变换的某个共轭具有 \(|\theta|\ge2\) 的情形。

取 \(\theta\) 的本原整系数极小多项式 \(g_\theta\)。由 §2 的严格对角占优及单位根的模，有
\[
 N_{\theta,L}=|\operatorname{Res}(P,g_\theta)|>0,\qquad
                        \log N_{\theta,L}\ll_\tau L^3.                    \tag{12}
\]
用首一 \(P\) 的各根处的 \(|g_\theta|\) 乘积即给高度估计。若 \(\ell_p\le L\) 且固定轨道通过第一情形检验，则 \(p\mid N_{\theta,L}\)。在 \(\sqrt X<p\le X\) 上统一用 §5 的 \(L\)。为用 BFKS 定理 3，将其覆盖为端点依次为 \(X,X^{1-\delta},X^{(1-\delta)^2},\ldots\) 的区间，直到下端不超过 \(\sqrt X\)。每组只有 \(O_\eta(1)\) 个费马商例外。其余素每颗对 (12) 贡献至少 \((\log X)/2\)，故个数为 \(O_{\tau,\eta}(1+(\log X)^{3\kappa-1})\)。再用 \(X=x,x^{1/2},x^{1/4},\ldots\) 到固定起点，几何求和给 (2)，其中 \(3(59/35)-1=142/35\)。单用 Granville 逐素界给 \(O_\tau((\log x)^5)\)。这里指定的是模素数的**整个轨道**，并不要求原有理坐标的比恒等于一个预先给定的数。

另有一个同样成立的固定轨道条件：某一轨道元素 \(\theta\) 不是代数单位。若它是 \(P\) 的复根便是代数单位，故 (12) 的非零性仍成立；(2) 的证明照用。

特别地，(2) 覆盖每个固定的奇数次代数参数，因为其极小多项式必有实根。它还覆盖全部二次参数：若在虚二次域中 \(\tau\) 与 \(1-\tau\) 都是单位，则各自的范数给 \(|\tau|=|1-\tau|=1\)，迫使 \(\tau^2-\tau+1=0\)，此分支由 Granville–Monagan 引理 13 排除。故次数至三的固定参数全部在范围内。四次已经能看到这一实根检验的界限：本原十次单位根 \(\zeta_{10}\) 的六个轨道值都是单位，且在每个嵌入下，其模只取 \(1,(1+\sqrt5)/2,2/(1+\sqrt5)\)。这是用 \(2|\sin(\pi j/10)|,\ j=1,3,7,9\) 计算 \(|1-\zeta_{10}^j|\) 的结果。这一例只检验固定轨道的充分条件。

**逐素增长窗口。** 在以上任一固定轨道上，存在 \(c_\tau>0\)，使得每颗充分大的该分支第一情形反例素数都满足
\[
                         \ell_p\ge c_\tau\sqrt{\log p}.                       \tag{12a}
\]
在 §1 给的单一 \(S=F_n\) 或 \(T^{\ell_p-1}-1\) 处用 (12) 的方法，得 \(0<|\operatorname{Res}(S,g_\theta)|\le\exp(O_\tau(\ell_p^2))\)，而 \(p\) 整除该整数。因此直到这个随 \(p\) 增长的窗口，所有底数的费马商都必须为零。对碰撞轨道可以给出常数。取 \(t=2\)，若进入首个失败分母 \(n\)，则首段子式 \(V_n(2)\) 也被 \(p\) 整除。它是奇数，因为常数项为单位。由首段次数与系数和上界，
\[
 \log_2 p \le
 \max\!\left\{\ell_p-1,\
 \frac{(\ell_p-1)^2}{8}+\frac{\ell_p-1}{2}\log_2\!\left(\frac{\ell_p-1}{2}\right)\right\}.
\]
首项处理 \(p\mid 2^{\ell_p-1}-1\)。在下降项用 \(\log_2|V_n(2)|\le (n-2)\varphi(n)/2+\log_2(\varphi(n)!)\) 与 \(n\le(\ell_p-1)/2\)。这给碰撞分支的 \(\ell_p\ge(\sqrt8-o(1))\sqrt{\log_2 p}\)。[首段的系数和与次数](FIRST_CASE_HEAD_POLLACZEK_MINOR_AND_ITS_FACTORS.md)

## 7. 有限计算和独立的逐素结论

碰撞时 \(t=2\)，首尾子式可直接在整数 \(2\) 处取值，圆分阶分支也可直接分解 \(2^{r-1}-1\)。逐一检验首个失败分母 \(4\le n\le256\) 的公素因子和全部所需乘法阶，得到每个假想碰撞指数的底数 \(r\le509\) 的费马商全为零。由带符号既约分数在模 \(p^2\) 单位群中的计数，已排除整个 \(p\le108524725899779136621164888661103079185147042302\) 的碰撞分支。[首段稿 §4 的底数证书及 §8 的圆盘区间证明](FIRST_CASE_HEAD_POLLACZEK_MINOR_AND_ITS_FACTORS.md)

直接按列子集展开尾子式，并对 (5) 的有理多项式进行整数运算，得到下表。每行的 \(H\) 均恰为 \(T^2-T+1\)，最后一列是 \(\lfloor\log_2 D_L\rfloor+1\)。

| \(L\) | \(\deg U_L\) | \(\deg P\) | \(\deg H\) | \(D_L\) 的二进制位数 |
|---:|---:|---:|---:|---:|
| 7 | 15 | 8 | 2 | 27 |
| 11 | 49 | 22 | 2 | 249 |
| 17 | 170 | 86 | 2 | 3618 |
| 23 | 456 | 274 | 2 | 34230 |

这些数列验证多项式的次数、平方自由化和坏约化的处理。计算还直接检查了每一行在若干小素数约化后的额外公共根，以及同各奇权 \(3\le k\le17\) 的非零整数结式。[精确复算](verify_first_case_pollaczek_minor_resultants.py)

**固定底数的有效命题。** 给定 \(N\ge4\)。设 (3) 的尾子式和取 \(m=b\in U(n)\) 的首段子式，剥去零根后的首一形式分别为 \(F_n,V_n\)。若对所有 \(4\le n\le N\)，其有理多项式最大公因式仅有圆分不可约因子，则对任意素数
\[
       p> 2^{10N^4}
       \quad\text{及任何第一情形反例，均有}\quad
       r^{p-1}=1\bmod p^2\quad
       (\text{所有素数 }r\le2N+1).                                          \tag{13}
\]
这给的是带显式起点的判据。首段的首一性、单位常数项、次数 \((n-2)\varphi(n)/2\) 和 \(\|V_n\|_1\le\varphi(n)!\) 由首段子式中的两个极端排列得到。[首段的证明与因式分解](FIRST_CASE_HEAD_POLLACZEK_MINOR_AND_ITS_FACTORS.md)

设 \(G_n=\gcd(F_n,V_n)\)。将两个子式同时约化时，除去
\[
                        d_n=|\operatorname{Res}(F_n/G_n,V_n/G_n)|
\]
的素因子后，两个子式的共同零点都是 \(G_n\) 的零点。用
\[
 |\operatorname{Res}(A,B)|\le 2^{ab} M(A)^b M(B)^a
 \quad(a=\deg A,\ b=\deg B)
\]
及两商的 \(\log_2 M\le\log_2(\varphi(n)!)\le n^2\)，代入 \(a\le3n^2/2,\ b\le n^2/2\)，给 \(d_n<2^{3N^4}\)。对 \(r=2\) 用经典 Wieferich 条件。若某奇素数 \(r\le2N+1\) 的费马商非零，用 §1 的论证将 \(\ell_p\) 换为 \(r\)；引理 18 只用 \(q_p(r)\ne0\)。对每个原轨道值，或它是 \(T^{r-1}-1\) 的根，或首个失败分母 \(4\le n\le (r-1)/2\le N\) 使头、尾二子式同时消失。所以每个原轨道值均满足一个圆分多项式，次数至多 \(N^2\)（或者它来自 \(T^{r-1}-1\)，其次数至多 \(2N\)）。对充分大素数的实际第一情形轨道，原文引理 13 已排除 \(T^2-T+1=0\bmod p\)；(13) 的起点大于原文使用的小素范围。[原文引理 13 和两种轨道，印刷页 340–341](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=12)

在同一颗素上分别对 \(t,1-t\) 选相应的 \(\Phi_u,\Phi_v\)。二者均可排除 \(\Phi_6\)。整数 \(\operatorname{Res}(\Phi_u(T),\Phi_v(1-T))\) 非零，因为复平面中若 \(z\) 与 \(1-z\) 同为单位根，两者均为本原六次根。其绝对值至多 \(3^{\varphi(u)\varphi(v)}\le3^{N^4}\)，根差估计来自 \(|z|=1,\ |1-w|\le2\)。模 \(p\) 有公共根迫使 \(p\) 整除该整数，与 (13) 的起点矛盾。由此也可用逐个 \(d_n\) 和实际圆分阶的结式替代粗起点，保留一个显式的有限素因子集合。它在求模公因式时不可直接丢弃。

取 \(N=63\)，式 (13) 的前提已经逐项验证。因此 \(p>2^{10\cdot63^4}\) 时，假想第一情形原点还迫使底数 \(127\) 的费马商为零。对 \(2\le n\le64\)，全部头尾公因子出现的圆分阶恰为 \(1,\ldots,30,32\)。每个圆分积都在整数环实际整除两个子式，所得两商模 \(1009\) 互素，这一检查即证明特征零结论。比如 \(n=19,p=71,t=2\) 时两个子式分别为零，而它们各自的核没有共同非零向量；叠起两组行后的列秩是 \(18\)。这是原文的全部行对坏约化仍可提供信息的实例。Suzuki 的底数至 \(113\) 判据没有这里的巨大指数起点。[头尾的有限证书与坏约化实例](FIRST_CASE_COMMON_FACTORS_OF_THE_TWO_POLLACZEK_MINORS.md) · [Suzuki，On the generalized Wieferich criteria](https://projecteuclid.org/journals/proceedings-of-the-japan-academy-series-a-mathematical-sciences/volume-70/issue-7/On-the-generalized-Wieferich-criteria/10.3792/pjaa.70.230.pdf)

**后续无条件的有限底数判据。** 上段 \(p>2^{10\cdot63^4}\) 的底数 \(127\) 结论记录了式 (13) 单独给出的历史界。现已结合 Suzuki 的低分母结论与其余分母的子式证书，控制 \(n\le99\) 的共同核条件，并对同一原点的三个轨道值在模 \(p^2\) 联合消元。这一步先涵盖底数 \(199\) 及以前的坏约化。在同一轨道进一步选取阶大于 \(125\) 的参数，并补齐 \(100\le n\le128\) 的证书，可得全部素底数 \(r\le257\) 都有 \(q_p(r)=0\)。结合带符号既约分数的圆内计数，第一情形反例必有 \(p>122204863959751338448016688817314\)。[共同核条件、三阶定理与一般指数下界](FIRST_CASE_THREE_ORDERS_AND_GENERALIZED_WIEFERICH_BASES.md)

对更大的残余素，仍须从非零 Bernoulli 权中选出一个使同一坐标比失败的权，或证明相应 Pollaczek 方程满列秩。任意分母的全部子式现有统一的特化定理；潜在的特征零降秩轨道和例外素数仍须排除。第二情形尚须在原点证明所需的全局开根，或在无法下降时另得矛盾。[全部子式的特化](FIRST_CASE_SPECIALIZATION_OF_THE_FULL_POLLACZEK_MATRIX.md) · [两次中央下降的检验](SECOND_CASE_TWO_CENTRAL_DESCENTS_AND_THE_HEIGHT_FREE_WILD_UNIT.md)
