# 第三乘数的中三分段、两条非零差商与黄金六次单位

令 \(p\ge7\) 为素数，假设本原整数三元组满足第一情形。对原三条无向边，以“零边”表示其完整 Artin 多项式为零。记
\[
 C_k(X,Y)=\sum_{a=1}^{p-1}X^aY^{[ka]}/a,
 \qquad L(T)=\sum_{a=1}^{p-1}T^a/a .
\]
方括号表示最小正代表。三条原伪单位的正交给原负坐标比轨道 \(G\) 中任何两个参数的全套 \(C_k\) 为零，包括同一参数及互逆参数。若正比 \(r\) 所在原边为零边，则对另一条边的任一正比 \(s\) 还有 \(C_k(r,-s)=0\)。当 \(r=1\) 时直接由 \(C_k(1,-s)=kL(-s)=0\)。交换两行的参数及取逆均由乘数 Fourier 式得到。[完整差商和混合符号的乘数，§1](FIRST_CASE_MELLIN_INVERSION_AND_QUADRATIC_LUCAS_CONGRUENCES_FOR_THREE_ZERO_QUOTIENTS.md) · [整个局部像的互补权正交，§1](FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md)

## 1. 两个符号分开第三乘数的中段

在 \(\mathbf F_p[T]\) 定义
\[
 H_j(T)=\sum_{1\le a<p,\ \lfloor3a/p\rfloor=j} T^a/a\qquad(0\le j\le2).
\]
给定 \(X,Y\in\mathbf F_p^\times\)，设 \(T=XY^3\)。则
\[
 C_3(X,Y)=H_0(T)+Y^{-1}H_1(T)+Y^{-2}H_2(T).                         \tag{1}
\]
这由 \([3a]=3a-p\lfloor3a/p\rfloor\) 逐项得到。\((-X)(-Y)^3=T\)，将两个参数同时变号给另一行，只改变中项的符号。因此
\[
 C_3(X,Y)=C_3(-X,-Y)=0
 \quad\Longrightarrow\quad H_1(T)=0,\quad H_0(T)+Y^{-2}H_2(T)=0.     \tag{2}
\]
若另有 \(L(T)=0\) 且 \(Y^2\ne1\)，则三个 \(H_j(T)\) 全为零。

若 \(r,s\) 是两条不同零边的两个正有向坐标比，则取 \((X,Y)=(r,-s)\) 即可使用 (2)。因取逆和交换边均可，固定多项式 \(H_1\) 必须在以下八个标记上消失，容许数值重合：
\[
       -r^{\pm1}s^{\pm3},\qquad -s^{\pm1}r^{\pm3}.                    \tag{3}
\]
至少有一个标记异于 \(\pm1\)。否则在同一个 \(s^3\) 下比较两个取向，得到 \(r^2\in\{1,-1\}\)，交换得 \(s^2\in\{1,-1\}\)。以两条边共有的坐标为分母后，三个坐标便都是四次单位根。若三根相异，由非零四次根群所有四元之和为零，它们的和也不可能为零。若三者全相等则 \(p=3\)。若恰有两个相等，以其中之一为分母使第三个为 \(-2\)，于是 \(p\mid16-1\)，也与 \(p\ge7\) 矛盾。这里若域中四次根不足四个，三根相异的情形自动消失。

这给一个只依赖 \(p\) 的**至少两条原边的完整 Artin 多项式非零**的充分条件。求 \(H_1\) 的非零有理根集 \(R\)。若 \(R\subseteq\{1,-1\}\)，已可断定；一般对每个 \(w\in R\) 求四次方程 \(r^3(r+1)=w\) 的有理根，取 \(s=-1-r\) 检验 (3) 是否全在 \(R\)。没有合格的 \(r\) 亦可断定。原因是两条无向边总能以公共顶点为分母，而 \(-s r^3=r^3(r+1)\) 正是 (3) 的一个标记。可继续用项目的双端次数下界约束所得两条非零边。[非零差商的双端次数下界](FIRST_CASE_ENDPOINT_JETS_AND_THE_LEADING_DEGREES_OF_THE_THREE_COORDINATE_QUOTIENTS.md)

在 \(7\le p<15000\) 的 1751 个素数中，1126 个已由 \(R\subseteq\{\pm1\}\) 处理。完整八标记测试排除其中 1750 个指数的任意两条零边。剩下 \(p=17\) 仅有 \(r=s=8\)，此时 \(R=\{1,4,13\}\)；它位于对角轨道。所以这个区间的普通六点轨道全部通过“两条非零边”判据。此处计数只用于衡量这一个局部测试。[根集、四次方程与小指数逐点复核](verify_first_case_third_multiplier.py)

对于 Wolstenholme 指数 \(16843,2124679\)，直接计算分别得到 \(R=\{1\}\)，因此两者在中三分段上均已排除一切两条零边的组合。

## 2. 黄金轨道全体立方根上的进位

黄金情形有一个 \(p\) 进嵌入使 \(\phi=(1+\sqrt5)/2\) 的剩余为黄金标记。六个原负比正是
\[
         \{\phi,-\phi,\phi^{-1},-\phi^{-1},\phi^2,\phi^{-2}\}\bmod p .
\]
原有五位提升给 \(\phi\) 为模 \(p^2\) 的 Teichmüller 单位。经典底数条件还给 \(3,5\) 同性质，故 \(\sqrt5\) 亦然，因为平方在两位主单位商上可逆。[黄金单位的提升，§2](FERMAT_SMALL_MULTIPLIERS_AND_THE_FOURTH_AND_FIFTH_ROOT_BOUNDS.md) · [第一情形小底数条件](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf)

对 \(T\in\{\pm\phi^{\pm2},\pm\phi^{\pm4}\}\) 都能取 \(X,Y\in\{\pm\phi,\pm\phi^{-1}\}\) 使 \(T=XY^3\)。两对 \((X,Y),(-X,-Y)\) 均在原负轨道内，所以 (2) 不要求任何原边为零边。并且 \(Y^2\ne1\)。下列特征零恒等式
\[
 1-\phi^2=-\phi,\quad 1+\phi^2=\sqrt5\,\phi,\quad
 1-\phi^4=-\sqrt5\,\phi^2,\quad 1+\phi^4=3\phi^2
\]
使 \(1-T\) 对全部八个标记都是模 \(p^2\) 的 Teichmüller 单位，负指数时除以适当的有符号单位幂即可。因此 \(L(T)=0\)，第 1 节给 \(H_0(T)=H_1(T)=H_2(T)=0\)。

在 \(\overline{\mathbf F}_p\) 中，令 \(y^3=T\)。换元 \(b=[3a]\) 得
\[
                 3L(y)=\sum_{j=0}^2 y^{-jp}H_j(T).                   \tag{4}
\]
这就证明 \(L(y)=0\) 对三种立方根全部成立。反向地，因为 \(p\ne3\)，在 \(\mathbf F_p[y]/(y^3-T)\) 中三个幂 \(y^{-jp}\) 为一组基，三个立方根上的消失也等价于三个分段全零。

在 \(T=\phi^{\pm2}\) 时还有一条已发表结果可直接提供立方根的有限对数消失。两标记本就在原负比轨道中，Granville–Monagan 的定理 3 给实际参数的分母二、三消失，几何分配即覆盖它们的立方根。故下节六次单位的两位条件也从这一经典输入推出。上面的第三乘数证明还处理列出的其余带符号标记。[Granville–Monagan，定理 3，印刷页 342](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=14)

## 3. 一个与原四次单位乘法独立的整单位

在实嵌入取 \(\beta=1-\phi^{2/3}\)。它满足首一整多项式
\[
             f(X)=(1-X)^6-3(1-X)^3+1 .
\]
平移前 \(T^6-3T^3+1\) 模二为 \(\Phi_9(T)\)，因 \(\operatorname{ord}_9(2)=6\) 而不可约。于是 \(f\) 是 \(\beta\) 的极小式，且 \(f(0)=-1\)，故 \(\beta\) 为绝对次数六的整单位。

任何黄金第一情形指数均满足整环内的同余
\[
                  X^N=1\pmod{p^2,f(X)},\qquad
     N=\begin{cases}
       p^3-1,&p\equiv1\pmod 3,\\
       p^2-1,&p\equiv2\pmod 3 .
     \end{cases}                                                       \tag{5}
\]
事实上 \(\phi\) 的共轭为 \(-\phi^{-1}\)，故 \(f\) 的六根是 \(1-y\)，其中 \(y^3=\phi^2\) 或 \(\phi^{-2}\)。两个右端是不同的单位剩余（其二次式判别式为 5），三根在 \(p\ne3\) 亦可分。当 \(p\equiv1\bmod3\)，每个右端的三个立方根都在 \(\mathbf F_{p^3}\)；当 \(p\equiv2\bmod3\)，各有一个根在 \(\mathbf F_p\)，乘三次根单位后全在 \(\mathbf F_{p^2}\)。取对应的不分歧局部扩张。因 \(y^3\) 是两位 Teichmüller 单位，\(y\) 的提升在此精度也是 Teichmüller 单位。式 (4) 和两位提升等价式使 \(1-y\) 亦如此，故各根的 \(N\) 次幂为一模 \(p^2\)。六个模 \(p\) 不同的根给单位 Vandermonde 行列式，因此 (5) 在整个商环成立。[不分歧扩张中的有限对数与两位提升，§3](FIRST_CASE_MELLIN_INVERSION_AND_QUADRATIC_LUCAS_CONGRUENCES_FOR_THREE_ZERO_QUOTIENTS.md)

旧黄金四次单位 \(\alpha=\phi+\sqrt\phi\) 所在的正规闭包包含在 \(\mathbf Q(\sqrt5,\sqrt\phi,\sqrt{-\phi^{-1}})\)，这是二次扩张的塔。对任何非零整数 \(m\)，\(\beta^m\notin\mathbf Q(\sqrt5)\)：在该二次域上，实共轭 \(1-\phi^{2/3}\) 与非实共轭 \(1-\omega\phi^{2/3}\) 的绝对值不同，\(\omega\) 为本原三次根。因 \(\mathbf Q(\sqrt5,\beta)/\mathbf Q(\sqrt5)\) 恰三次，\(\mathbf Q(\sqrt5,\beta^m)\) 亦有相对次数三。故 \(\beta^m\) 不在上述二次塔内；特别，\(\beta\) 对 \(\alpha,\phi\) 增加一个乘法独立的单位。(5) 的统一失效仍待证明。[旧四次单位与其模平方判据，§2](FIRST_CASE_THE_RECIPROCAL_HALF_SUM_AND_ITS_THREE_COORDINATE_ROOTS.md)

例如 \(p=2^{89}-1\) 时，(5) 左边减一所得余式的常数系数除以 \(p\) 后为 \(71908083801696651313980080\bmod p\)。所以该指数在这件六次单位上已经排除黄金分支。这个指数的黄金分支此前另有四次单位排除。[六次环模平方余式、Lucas–Lehmer 与三分段恒等式复算](verify_first_case_third_multiplier.py)
