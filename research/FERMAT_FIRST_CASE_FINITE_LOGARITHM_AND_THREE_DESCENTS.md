# 第一情形的有限对数与三条原边的普通不分歧下降

第 5 节已补齐部分坐标为有理 \(p\) 次幂时的下降次数。有限对数的零点还受另一项权一对数同余约束，结合偶坐标即可在 \(5\le p\le10^8\) 中全部导出矛盾。[额外同余及范围证明](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md)

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 为本原非零整数解，\(p\nmid abc\)。令 \(F=\mathbf Q(\xi),\ \operatorname{ord}(\xi)=p^2,\ \zeta=\xi^p\)，\(k=F^\Delta\)，其中 \(\Delta\) 为阶 \(e=p-1\) 的 Teichmüller 子群。取 \(\gamma\xi=\xi^{1+p},\ Y=\gamma-1\)。在 \(k^\times/k^{\times p}\) 中，三条有序边各指定一个 \(z_{AB}\)，在 \(k\) 的唯一 \(p\) 上素都有 \(p\) 次根，且
\[
   \boxed{\quad Yz_{AB}=-\frac{2A}{A+B}[A]-\frac{2B}{A+B}[B],
          \qquad(A,B)=(a,b),(b,c),(c,a).\quad}                        \tag{1}
\]
分式系数在 \(\mathbf F_p\) 取值。三个 \(Yz_{AB}\) 生成与 \([a],[b],[c]\) 相同的空间，系数矩阵的行列式恒为 \(16\bmod p\)。该结论覆盖坐标比在有理数中不能开 \(p\) 次根的分支。若三个坐标各自都不是有理 \(p\) 次幂，三条原边在同一数域上给出一个次数恰为 \(p^4\) 的普通不分歧扩张，且 \(p\) 上的素全部分裂。

## 1. 在第二圆分层算出一个当地幂类

本节独立于原整数方程。置 \(F_p'=\mathbf Q_p(\xi),\ k_p'=(F_p')^\Delta,\ T=\xi-1,\ E=p(p-1),\ m=p-2,\ N=pm+1=(p-1)^2\)。用 \(E_0=e^{-1}\sum_{\delta\in\Delta}\delta\) 表示模 \(p\) 幂类的权零投影。对 \(y\in\mathbf F_p^\times\setminus\{1\}\)，取 \(\eta\in\mu_{p-1}(\mathbf Q_p)\) 为其提升，\(d_i=(-1)^{m-i}\binom mi\)。固定 \(c_u\equiv(eu)^{-1}\bmod p^2,\ c_{-u}=-c_u\)，以 \(u\) 表示 \(\Delta\) 的元素。令
\[
 w_\eta=\prod_{u\in\Delta}\prod_{i=0}^{m}
 \left(\frac{1-\eta\xi^u\zeta^i}{1-\eta\xi^{-u}\zeta^i}\right)^{c_ud_i},
 \qquad Z(y)=E_0[w_\eta],\qquad
 Q(y)=\sum_{i=1}^{p-1}\frac{y^i}{i}.
\]
则 \(Z(y)\) 属于 \(F_p'{}^\times/F_p'{}^{\times p}\) 中由有理数 \(p\) 张成的直线，并且
\[
                      Z(y)=0\quad\Longleftrightarrow\quad Q(y)=0 .     \tag{2}
\]
更精确地，取 \(Z(y)\) 的代表 \(z=(N_\Delta w_\eta)^b\in k_p'\)，其中 \(be\equiv1\bmod p\)。则
\[
                 z=1-\frac{2Q(y)}{1-y}T^N\bmod T^{N+1}.              \tag{3}
\]

先证明直线断言。对 \(f_{u,i}=1-\eta\xi^u\zeta^i\)，\(\gamma\) 将下标 \(i\) 送到 \(i+\bar u\)。记 \(s\) 为行下标的形式平移，\(S=s-1\)。模 \(p\) 有 \(S^{p-2}(s^{\bar u}-1)=\bar u S^{p-1}=\bar u(1+s+\cdots+s^{p-1})\)。一整行相乘得 \(1-\eta^p\zeta^u\)。给分子和分母分别使用此式，再以 \(c_u\) 加权，对 \(w_\eta\) 得
\[
    Y[w_\eta]=\frac2e\left[\prod_{u\in\mathbf F_p^\times}
               (1-\eta^p\zeta^u)\right]
       =\frac2e\left[\frac{1-\eta^{p^2}}{1-\eta^p}\right]=0 .
\]
每个 \(f_{u,i}\) 的 \(\gamma\) 范数也等于 \(1-\eta^p\zeta^u\)，与 \(i\) 无关，故 \(\sum_i d_i=0\) 给 \(N_\gamma w_\eta=1\) 精确成立。于是 \(Y[z]=0\) 且 \(N_{k_p'/\mathbf Q_p}z=1\)。从 \(k_p'\) 到 \(F_p'\) 的次数素于 \(p\)，幂类限制单射。写 \(\gamma z/z=v^p\) 于 \(k_p'\)；该域不含非平凡 \(\mu_p\)，故 \(N v=1\)。Hilbert 90 给 \(z=d\,b_0^p\)，\(d\in\mathbf Q_p^\times,\ b_0\in k_p'{}^\times\)。其范数为一又给 \(d=(N b_0)^{-1}\)。当地圆分互反把 \(k_p'/\mathbf Q_p\) 的范数群确定为 \(p^\mathbf Z\mu_{p-1}(1+p^2\mathbf Z_p)\)。因后两个因子的乘积由有理 \(p\) 次幂组成，得 \(Z(y)\in\langle[p]\rangle\)。[Milne，局部互反的圆分描述](https://www.jmilne.org/math/CourseNotes/CFT.pdf) · [Hilbert 90 的形式化证明](https://github.com/leanprover-community/mathlib4/blob/c8a415f4eee10379273d69d8aa01d8d32a999044/Mathlib/RepresentationTheory/Homological/GroupCohomology/Hilbert90.lean)

为证 (3)，因 \(N+1\le E\)，模 \(T^{N+1}\) 是特征 \(p\) 计算，\(\zeta=1+T^p,\ \eta=y\)。用独立变量 \(v\) 替代 \(T^p\)，先模 \(v^{m+1}\) 计算；代回后丢掉的项次数至少为 \(p(m+1)=E>N\)。写 \(X=(1+T)^u,\ R(Z,X)=(1-yXZ)/(1-yX^{-1}Z)\)。在 \(R((1+v)^i,X)/R(1,X)\) 上取按 \(v\) 截断的对数，分母 \(1,\ldots,m\) 都可逆。置 \(w=\log(1+v)\)。其 \(w^d\) 项为
\[
     \frac{i^d}{d!}(Z\partial_Z)^d\log R(Z,X)\big|_{Z=1}
       \quad (1\le d\le m).
\]
这里对数导数按 \(R'/R\) 及其导数解释。有限差分 \(\sum_i d_i i^d\) 在 \(d<m\) 为零，在 \(d=m\) 为 \(m!\)。故相乘后，首次可能的项来自 \(v^m(Z\partial_Z)^m\log R|_{Z=1}\)。在 \(T=0\) 有 \(R=1\)；对 \(T\) 的一次导数为 \(\partial_T\log R|_{T=0}=-2uyZ/(1-yZ)\)。于是 \(v=T^p\) 后的 \(T^N\) 系数为
\[
 -2u(y\partial_y)^m\frac{y}{1-y}
 =-2u\frac{\sum_{i=1}^{p-1}i^{p-2}y^i}{1-y^p}
 =-\frac{2uQ(y)}{1-y}.
\]
中间恒等式可先在形式幂级数中按模 \(p\) 的指数同余类相加。对全部 \(u\) 乘回，使用 \(\sum u c_u=1\bmod p\)。再取 \(E_0\) 不改首项，因为 \(\delta_uT=\bar u T\bmod T^2\) 且 \(p-1\mid N\)。得 (3)。

最后，任何 \(F_p'\) 中的 \(p\) 次幂都不能在 \(1+T^N\) 有非零首项。若 \(v^p\equiv1\bmod T\) 则 \(v\equiv1\bmod T\)，令 \(h=v_T(v-1)\)。\(h<p\) 时 \(v_T(v^p-1)=ph\)；\(h\ge p\) 时 \(v_T(v^p-1)\ge p^2\)。这是用 \(v_T(p)=E\) 展开二项式的直接结果，而 \(p\nmid N,\ N<p^2\)。非零多项式 \(Q(X)\) 次数 \(p-1<p\)，且 \(Q(0)=Q(1)=0\)，因此存在 \(y_0\ne0,1\) 使 \(Q(y_0)\ne0\)。相应的 \(Z(y_0)\) 非零，张成前述直线。其每个非零倍数都有非零 \(T^N\) 首项，乘一个 \(p\) 次幂无法给该类造出 \(1\bmod T^{N+1}\) 的代表。故 \(Q(y)=0\) 时 (3) 迫使 \(Z(y)=0\)，证毕。

## 2. 原费马边给出当地零值和全局公差

对有序边 \((A,B)\)，令 \(r=-A/B,\ y=r\bmod p\)，第三个坐标为 \(C\)。第一情形有 \(y\ne0,1\)。原式给 \(1-r^p=(-C/B)^p\)。每个有理 \(p\) 进单位的 \(p\) 次幂模 \(p^2\) 等于其剩余的 Teichmüller 提升，故 \(1-\eta\equiv1-r^p\bmod p^2\) 本身模 \(p^2\) 是 Teichmüller 值。由二项展开
\[
 Q(y)=\bigl(1-\eta^p-(1-\eta)^p\bigr)/p\bmod p=0 .
\]
所以 (2) 的零分支对每条实际边都成立。

全局取循环 \(F\)-代数 \(L=F[\theta]/(\theta^p-r)\)，\(s\theta=\zeta\theta\)，以固定形式根 \(\theta\) 的提升作用 \(\gamma,\Delta\)。置 \(x=\prod_u((1-\theta\xi^u)/(1-\theta\xi^{-u}))^{c_u}\)。第一层范数 \(N_sx\) 是 \(K=\mathbf Q(\zeta)\) 的权一伪单位。其根单位相位为 \(\zeta^\ell,\ \ell=2A/(A+B)\bmod p\)，由共轭商在 \(\zeta-1\) 处的一次项得到。因此 \(y_1\in K^\times\) 可取到 \((\xi^\ell y_1)^p=N_sx\)，并用 \(y_1\equiv1\bmod(\zeta-1)^2\) 选定根。写 \(S^{p-1}=N_s+pB_s\)，则 \(N_s((\xi^\ell y_1)x^{B_s})=1\)，因为 \(\mathrm{aug}(B_s)=-1\)。Hilbert 90 给 \(st/t=(\xi^\ell y_1)x^{B_s}\)。定义
\[
             z_{AB}=E_0[x^{S^{p-2}}/t^p]\in k^\times/k^{\times p}.
\]
括号内的元素由 \(s\) 固定，故属于 \(F\)；\(t\) 的选择只改变一个 \(F\) 中的 \(p\) 次幂。如果 \(r\) 是有理 \(p\) 次幂，\(L\) 是 \(p\) 个 \(F\) 的乘积，同一构造在循环移位的各分支逐项成立。[第一层权一幂类及相位](FERMAT_DIAGONAL_PRIMES_AND_KUMMER_CHARACTERS.md#6-第一情形的三个余因子及两种情形的统一计数) · [循环代数的具体下降构造](FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md#1-固定下层根)

项目已由原整数分解和互反律证得 \(A,B,C\in\mathbf Q_p^{\times p^3}\)。因此可取 \(\theta_0\in\mathbf Q_p,\ \theta_0^p=r,\ \theta_0\equiv\eta\bmod p^2\)。在这一分支求值时，各 \(1-\theta_0\xi^{\pm u}\zeta^i\) 都是单位。以 \(\eta\) 代 \(\theta_0\) 的相对误差属于 \(1+p^2\mathcal O_{F_p'}\)，这里的每个元素都是 \(p\) 次幂，由当地指数与对数可知。于是 \(z_{AB}\) 的当地类正是 \(Z(y)\)，由 (2) 为零。从 \(F_p'\) 再按素于 \(p\) 的次数下降到 \(k_p'\)。[原整数的三次当地开根，式 (5)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#3-第一情形的三个加权等式)

在 \(L\) 中再次对整行作 \(S^{p-2}Y\)，得 \(Yz_{AB}=(2/e)[(1-r^p)/(1-r)]=-2[B]\)。这里 \(A+B\) 是有理 \(p\) 次幂，因为 \(A^p+B^p=(A+B)\Phi_p(A,-B)\)，两因子的最大公因子整除 \(p\)，而 \(p\nmid A+B\)。从 \(k\) 进入 \(L\) 的核是 \(\langle[r]\rangle\)，所以在 \(k\) 写 \(Yz_{AB}=-2[B]+d[r]\)。若 \([r]\ne0\)，取 \(q\ne p\) 使 \(w=v_q(r)\not\equiv0\bmod p\)。此时 \(L/F\) 在 \(q\) 全分歧，按惯性元 \(s\) 对 \(\theta\) 的作用，原下降式在 \(P\mid q\) 给
\[
 v_P(x^{S^{p-2}}/t^p)=-w\,\operatorname{ind}_{\bar\zeta}
             (\overline{\xi^\ell y_1}/\bar x)\bmod p .
\]
具体地，扩域中 \(v(\theta)=w\)，故 \(\overline{st/t}=\bar\zeta^{v(t)/w}\)，而 \(\overline{x^{B_s}}=\bar x^{-1}\)。在 \(q\mid A\) 时 \(\bar x=1\)，在 \(q\mid B\) 时 \(\bar x=\bar\xi^{2\sum u c_u}\)。从 \(P\) 换到 \(\gamma^{-1}P\)，右侧指数分别增加 \(\ell,\ell-2\)。投影到权零不改这些公差，因为 \(\gamma\) 与 \(\Delta\) 交换，各纤维上的两种增量分别相同。对照 \(Yz_{AB}\) 的赋值得 \(d=-\ell\)；若 \(q\mid B\)，要同时计入 \(v_q(-2[B])=-2v_q(B)=2w\)。若 \([r]=0\)，含 \(d\) 的项已消失。这就证明 (1)。[全分歧素处的赋值计算，式 (5)](FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md#2-侧边在-p-上的精确深度与三个公差)

## 3. 在同一域中合并三条边

将 (1) 按 \((a,b,c)\) 排列，行列式为
\[
 (-2)^3\frac{2abc}{(a+b)(b+c)(c+a)}=16\pmod p
\]
因为 \(a+b+c=0\bmod p\)。令 \(u\) 是三个坐标中非有理 \(p\) 次幂的个数。由互素性及有理幂类到 \(k\) 的单射，三个坐标的幂类秩恰为 \(u\)。取
\[
       L_\triangle=F\big(\sqrt[p]{-a/b},\sqrt[p]{-b/c}\big).
\]
从 \(k\) 到 \(L_\triangle\) 的限制核恰为两条比值的张成空间。这由先到 \(F\) 的单射及 Kummer 对应得出。三个 \(z\) 中可选 \(u\) 个，其 \(Y\) 像独立，故这 \(u\) 个在 \(k\) 模有理幂类仍独立，进入 \(L_\triangle\) 以后亦然。若 \(u=3\)，两条比值张成二维空间，还留下非零的 \([a]=[b]=[c]\)。因此 \(u=3\) 时三个指定的 \(z\) 和 \([a]\) 在 \(L_\triangle\) 中恰有四个独立方向；一般至少有 \(u+\mathbf1_{u=3}\) 个。

这些类在 \(L_\triangle\) 的每个非 \(p\) 素上的赋值均为 \(p\) 倍。事实上每条边在自己的开根域内由 \(x^{S^{p-2}}\) 给出；在 \(\theta\) 的零点和极点，共轭商的赋值均为零。在其他非 \(p\) 素，\(\prod_{i=0}^{p^2-1}(1-\theta\xi^i)=1-r^p=(-C/B)^p\)，不同因子不可能同时消失，故各因子赋值为 \(p\) 倍。再到合成域依然成立。对有理类 \([a]\)，在整除 \(a\) 的素上可用同一类的 \(b\) 代表，其余各素上 \(a\) 为单位。第 2 节已在 \(p\) 本身给出各类的根，故所得 Kummer 扩张在 \(p\) 完全分裂，在其他有限素不分歧。\(L_\triangle\) 全虚。类域论因此给
\[
       u=3\quad\Longrightarrow\quad
       \dim_{\mathbf F_p}\mathrm{Cl}(L_\triangle)/p\ge4,\qquad
       p^4\mid h_{L_\triangle}.                                      \tag{4}
\]
式 (4) 指定了四个取自原边的类。要用它排除第一情形，还需对这些指定类证明独立的不相容条件；单边的普通类群本就可能具有更大的 \(p\) 秩。[单边普通类群中已构造的空间，式 (9)](FERMAT_COORDINATE_ROOTS_AND_RAMIFICATION_AT_P.md#8-用实际坐标素算出普通不分歧根式的一个整块)

## 4. 当地开根的复核

在 \(\mathcal O_F/p^2\) 直接相乘 \(\Delta\) 范数和有限差分，继而逐次求 \(v\) 使 \(v^p\equiv z\bmod T^{p^2+1}\)。超过这个精度后可用当地指数开根。对 \(5\le p\le31\) 的九个素数遍历全部 \(137\) 个允许斜率，得到八个可开根的斜率，其余 \(129\) 个均在 \(T^{(p-1)^2}\) 处失败。另验 \(p=59\) 的 \(y=2,4\)，前者失败，后者确实可开根。这里 \(4^2-4+1\not\equiv0\bmod59\)，所以可开根的分支还包含六次单位根之外的斜率。程序另核对 \(2898\) 个三边系数矩阵的行列式。[整环乘法与实际逐次开根](verify_first_case_finite_log_descent.py)

有限对数 \(Q\) 的通常记号是 \(\operatorname{li}_1\)。当 \(p\equiv1\bmod3\) 时可取本原六次单位根 \(\eta\in\mathbf Q_p\)；此时 \(1-\eta=\eta^{-1}\)，(2) 的零分支直接出现。\(p=59\) 的独立全局参照可在 GitHub 历史证明项目的固定版本中找到，定理入口明确指定指数 \(59\)。本节的 \(59\) 计算只检验一个当地判据，(1)–(4) 的证明在前文。[Besser 的有限多对数定义](https://arxiv.org/abs/math/0006051) · [GitHub 手稿对应的 \(59\) 定理入口](https://github.com/isomorphic-ai/fermat/blob/07b35d10984632caa14b1af26ec5dec2363ee920/Fermat.lean#L90-L91)

## 5. 坐标素上的常数及所有分支的确切次数

沿用第 2 节三条边的规范下层根，记作 \(y_{ab},y_{bc},y_{ca}\)。取 \(\ell_{AB}\) 在 \(1,\ldots,p-1\) 中的整数代表，本情形还有 \(\ell_{AB}\ne2\bmod p\)。对坐标 \(a\) 及其循环置换定义
\[
 h_a^*=y_{ab}^{\,2-\ell_{ca}}y_{ca}^{\,\ell_{ab}},\qquad
 H_a=(h_a^*)^E,\qquad k_a(q)=\operatorname{ind}_{\bar\zeta,P}(H_a)
                       \quad(q\mid a,\ P\mid q\text{ 于 }K).
                                                                    \tag{5}
\]
这里 \(E=\sum c_u\delta_u\) 是原权一投影的模 \(p^2\) 代表。三个 \(h_D^*\) 的指数矩阵行列式是 \(\prod_i(2-\ell_i)+\prod_i\ell_i=-16\bmod p\)。对 (5) 的每颗 \(q\)，\(H_a\bmod P\in\mu_p\)，其指数与 \(P\) 无关。更精确地，在 \(k\) 的任一 \(\mathfrak q\mid q\) 有
\[
 v_{\mathfrak q}\big((\ell_{ca}-2)z_{ab}+\ell_{ab}z_{ca}\big)
                       =v_q(a)k_a(q)\pmod p .                        \tag{6}
\]
在左端对幂类用加法。为证此式，取第二层的一颗上素。原第 2 节的赋值对 \(q\mid a,\ w=v_q(a)\not\equiv0\bmod p\) 分别给
\(-w\,\operatorname{ind}(\xi^{\ell_{ab}}y_{ab})\) 与
\(w\,\operatorname{ind}(\xi^{\ell_{ca}-2}y_{ca})\)，两项所取剩余都在 \(\mu_p\)。所写线性组合恰消去全部 \(\xi\) 因子，给 \(w\,\operatorname{ind}(h_a^*)\)。对 \(\Delta\) 取平均等于取 \(H_a\) 的指数，因为对原先在 \(\mu_p\) 的剩余，\(\operatorname{ind}_{P}(\delta_u h_a^*)=u\,\operatorname{ind}_{\delta_u^{-1}P}(h_a^*)\)。这也证明平均与所选 \(P\) 无关。若 \(p\mid w\)，两条边的开根域在此不分歧，边的下降表达式在各处赋值为 \(p\) 倍，故 (6) 两侧都为零。省略 \(a\) 的边 \(z_{bc}\) 在 \(q\mid a\) 总有零赋值模 \(p\)，这可在其开根域中由 \(1-r_{bc}^p\) 的分解见此，且 \(r_{bc}\) 在该素为单位，扩张不分歧。

称 \(q\mid D\) 为该坐标的有效素，若 \(p\nmid v_q(D)\)。令 \(u\) 如第 3 节，为至少有一颗有效素的坐标数。当 \(u=1,2\) 时，令 \(\epsilon=1\) 表示某个有效坐标 \(D\) 存在两颗有效素使 \(k_D(q)\) 不同，否则令 \(\epsilon=0\)。取 \(\mathcal H/L_\triangle\) 为第 3 节中三条下降类及共同坐标类生成的普通不分歧根式域。则
\[
        \log_p[\mathcal H:L_\triangle]=
        \begin{cases}
            0,&u=0,\\
            u+\epsilon,&u=1,2,\\
            4,&u=3 .
        \end{cases}                                                   \tag{7}
\]
证明时先在 \(k\) 作用 \(Y\)。由 (1)，其在三条边张成空间上的像秩为 \(u\)。对系数向量 \(x\) 使 \(Y\sum x_i z_i=0\)，对应的和为唯一有理幂类 \([R_x]\)。事实上 \(k/\mathbf Q\) 循环且全实，写 \(\gamma v/v=t^p\) 时 \(Nt=1\)，两次对照即由 Hilbert 90 得 \(v\in\mathbf Q^\times k^{\times p}\)。有理幂类在 \(k\) 中单射，因为非平凡有理 \(p\) 次根不能生成一个全实循环 \(p\) 次扩张。每个 \(R_x\) 在 \(p\) 可开根，用同一论证在当地下降。在无效素及 \(abc\) 外的素其赋值为零模 \(p\)。对有效的 \(D\)，两条相邻边的系数由 (1) 满足一条非退化线性等式。例如在 \(a\) 它们必为
\((x_{ab},x_{ca})=\kappa_a(\ell_{ca}-2,\ell_{ab})\)。
故由 (6)，\(v_q(R_x)=\kappa_D v_q(D)k_D(q)\bmod p\)。这样的有理数落在 \(\langle[a],[b],[c]\rangle\) 中，当且仅当每个有效坐标内所有 \(\kappa_D k_D(q)\) 都相同。这由有理素的唯一分解及坐标两两互素得出。

当 \(u=2\)，两条线性条件连接全部三条边。系数核一维，其非零向量在两个有效坐标的 \(\kappa_D\) 均非零，故恰在 \(\epsilon=1\) 时多出一个有理方向。当 \(u=1\)，有效坐标处的 \(\kappa_D\) 取遍 \(\mathbf F_p\)，其余核向量只有无效素，故同样至多多一维。当 \(u=0\)，全是无有效素的有理类，故均为零。限制到 \(L_\triangle\) 的核是两条坐标比张成的空间，\(u<3\) 时它恰好消去整个坐标空间。\(u=3\) 时第 3 节已给三个非有理方向及一个共同坐标方向。这证明 (7)。

读数还能在对应坐标自己的素上直接测得。设 \(q\mid a,\ f=\operatorname{ord}_p(q),\ t=v_p(q^f-1)\)。由 \(y_{ab}^p=\bar\zeta^{-\ell_{ab}},\ y_{ca}^p=\bar\zeta^{2-\ell_{ca}}\bmod P\) 可知 \(t\ge2\)。在 \(F_t\) 上的剩余域仍为 \(\mathbf F_{q^f}\)。对 \(y_{ab}^{E_t},y_{ca}^{E_t}\) 分别开 \(p^t\) 次根，其 Frobenius 均恰为 \(p^2\) 阶，因为这两单位的剩余都恰为 \(p^2\) 阶，而 Frobenius 乘子为各剩余的 \((q^f-1)/p^t\) 次幂，此指数素于 \(p\)。对组合 \((h_a^*)^{E_t}\) 则乘子恰为 \(\bar\zeta^{\,k_a(q)(q^f-1)/p^t}\)，阶至多为 \(p\)。不同层的权一整数代表对 \(h_a^*\) 的剩余给同一个 \(H_a\)，因为其全部共轭的剩余在 \(\mu_p\)。这些乘子均在本节两座于 \(q\) 不分歧的子扩张中定义。[第二情形相应读数及 Frobenius 约定](FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md#31-在第一圆分域直接读出每个指数)

将两个相邻边的相位逐一代入有限域，在 \(5522\) 对剩余值上核对了各自的 \(p^2\) 阶及组合后的精确乘子，其中 \(3343\) 对使用剩余次数大于一的素。式 (7) 另用 \(1792\) 组有效素及常数配置，在两个相邻圆分共轭上直接计算赋值矩阵的秩。[剩余域和赋值矩阵复算](verify_three_marked_artin_families.py)
