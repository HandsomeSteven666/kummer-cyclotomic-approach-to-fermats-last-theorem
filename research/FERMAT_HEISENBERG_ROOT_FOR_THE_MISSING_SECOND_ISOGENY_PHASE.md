# 二阶同源剩余相位的 Heisenberg 根公式

用 \((a,b,c)\) 表示第二情形原整数，并取 \(p\ge37,\ H=v_p(c)\ge3\)。设 \(u,v,w\in\mathbf F_p^\times\) 两两不同、和为零，\(s_2=uv+vw+wu\ne0,\ s_3=uvw\)。令 \(J\) 为分支权 \((u,v,w)\) 的费马商 Jacobian，\(A_2\to A_1\to J\) 为逐次尖点同源。在 \(K=\mathbf Q(\zeta)\) 上以 \(\lambda=\zeta-1\) 实现这两步。下文用 \(V,Z\) 表示[五类稿，第 5 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)的标准反对称及全对称向量，及其对应的有理点。令
\[
 E_2=-\frac{(u-v)(u-w)(v-w)}{uvw}.
\]

**定理。** 取循环次序 \((i,j,k)=(a,b,c)\) 或 \((b,c,a)\)。对非线性余因子 \(C_i\) 的任意素因子 \(q\)，在 \(q\) 的一个上方选剩余根 \(\zeta\)，令
\[
  -j/k=\zeta^d,\qquad \rho(-i/k)=\zeta^b\pmod q,\qquad
                \kappa_q=b/d^2\ \in\mathbf F_p .                    \tag{1}
\]
这里 \(d\ne0\)，并用下一节定义的规范根 \(\rho\)。在 \(A_2(\mathbf F_q)\) 的第二核中，两个点的唯一有理提升满足
\[
        \overline{V_2}=\theta_q\overline{Z_2},\qquad
        \boxed{\ \theta_q=(4\kappa_q+1)/E_2\ }.                       \tag{2}
\]
因此两颗这样的素满足 \(\theta_q\ne\theta_{q'}\) 恰当 \(\kappa_q\ne\kappa_{q'}\)，可以属于同一侧或不同侧。右边的比较只由实际原整数及素因子决定，与所选普通非超椭圆商无关。公式给出了[原坐标规范根分布](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)与二阶有理同源的直接联系。

## 1. 固定有理下降与基点

在任一上述循环排列后用 \(x=-i/k,\ y=-j/k\) 作为原 Fermat 曲线 \(B:x^p+y^p=1\) 的坐标，在其函数域上取
\[
 {\cal H}:\ z^p=D(x),\qquad D(X)=\prod_{h=1}^{p-1}(1-\zeta^h X)^h .
\]
取正规化及光滑射影模型。对每个 \(1\le l<p\) 写 \(C_l(X)=\prod_h(1-\zeta^h X)^{\lfloor lh/p\rfloor}\)。规定 \(\sigma_{1/l}\) 半线性作用在 \(K\) 上为 \(\zeta\mapsto\zeta^{1/l}\)，在 \(x,y\) 上为恒等，在 \(z\) 上为 \(z^l/C_l(x)\)。这些公式同时在以 \(x=0\) 展开的形式根 \(D(x)^{1/p}\)（常数项一）上成立，故满足 Galois 群律。这里取 \(D^l/\sigma_{1/l}D=C_l^p\)。中心甲板 \(z\mapsto\zeta z\) 的算术字符是 \(\chi^2\)。

原点在这一有理下降的唯一有理举升由 \(z=\rho(x)\) 给出，规范化为
\[
  \rho(x)^p=D(x),\qquad
       \rho(x)^l/\sigma_{1/l}\rho(x)=C_l(x).
\]
存在性用 Fermat 原点的 \(\omega^{-1}\) 伪单位消元和 \(B_2=1/6\)，唯一性由给根乘 \(\zeta^t\) 后生成元的等式多出 \(\zeta^{(l-l^{-1})t}\) 得出。这个定义对两个循环图分别使用；每次都固定 \(C_{0,0}=(0,1,1)\) 这个有理基点。因而无需在两种取向之间另指认一个未知的中心平移。在轴上，所用下降的算术点作用为 \((d,b)\mapsto(rd,r^2b)\)，其中 \(C_{d,b}=(0,\zeta^d,\zeta^b)\)。也可以直接把 \(x=0,C_l(0)=1\) 代入下降式核对。因此在 (1) 换素上方所得 \(\kappa_q\) 不变。[规范根及两种取向，第 1–3 节](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [Banerjee–Merel 的 Heisenberg 模型](https://doi.org/10.4153/S0008414X24000476)

## 2. 为什么这个具体覆盖同时给六个二阶点

对一个输出排列 \(\sigma\)，令 \(F_{\sigma,1}:B\to A_1\) 为将 \(f\sigma\) 的 Abel 像第一次举升后，以 \(C_{0}=(0,1)\) 的像作零点。拉回 \(A_2\to A_1\) 得到带基点的覆盖 \(B'_\sigma\to B\)。在复拓扑上，它给非零满射 \(H_1(B,\mathbf F_p)\to\mathbf F_p\)：第一次 Jacobian 同态 \(J_B\to A_1\) 定义为商去推前核的单位分支，具有连通核，整同调满射。设 \(G=(\mu_p)^2\) 为对角作用。上述满射在 \(G\) 下不变，因为输出作用为 \(\zeta\) 的幂，模 \(\lambda\) 为一。\(H_1(B,\mathbf F_p)_G\) 是一维的。确切地，Otsubo 的整群环生成元 \((1-\alpha)(1-\beta)\gamma\) 给出维数至多一，刚才的满射给出另一向。[Otsubo 的整同调生成元](https://doi.org/10.4153/CMB-2016-012-0) · [首级同态及连通核](FERMAT_LIFTED_CUSPIDAL_PHASE_AND_THREE_UNCONDITIONAL_KERNEL_CLASSES.md)

另一方面 \({\cal H}_K\to B_K\) 是连通的无分歧 \(p\) 重覆盖，\(G\) 在它的甲板群上作用平凡。一方面各个因子 \(1-\zeta^h x\) 的除子在 \(B\) 上是尖点上 \(p\) 倍零点与共同无穷远极点之差，总极点系数 \(\sum h\) 也是 \(p\) 的倍数。另一方面下面两个显式提升有非平凡交换子，排除 \(D(x)\) 为几何函数域 \(p\) 次幂：若有几何根，\(\alpha,\beta\) 的任意根变换只与在 \(B\) 上互相交换的函数域作用相差常数 \(\mu_p\)，其乘法相位无法产生该交换子。[无分歧性及函数域非交换检验](ODD_REGULAR_HEISENBERG_LIFT.md)

两个非零 \(G\) 不变的同调字符的核相同，故两覆盖在几何上有带基点的唯一同构（不预设甲板生成元的标量）。两基点均有理，唯一性使同构下降到 \(\mathbf Q\)。由此得到有理映射 \(F_{\sigma,2}:{\cal H}\to A_2\)，\(F_{\sigma,2}(C_{0,0})=0\)。任一实际原点的规范举升经此映射的值，即 \(F_{\sigma,1}\) 在该原点的唯一有理二阶举升。无穷远中央尖点 \(E=(1:-1:0)\) 用于原始 \(X_\sigma\)；从当前基点改回 \(E\) 只需加两中央尖点差的唯一有理二阶举升。该差有阶整除 \(p\)，且底部尖点行消失的组合里其总和本身为零，因为两步在有理点上单射。良素的化约可在上述等式中进行：\(q\equiv1\bmod p\)，两步有限平展同源与 \(B,C\) 均有良模型。Heisenberg 盖作为其平展拉回在此也有良模型；在 \(x=0\) 邻域唯一正规化由 \(z^p=D(x)\) 给出，因 \(p z^{p-1}\) 为单位。

## 3. 单个排列的二阶轴上值

在点坐标上取
\[
 \alpha(x,y,z)=(\zeta x,y,(1-x)z/y),\quad
 \beta(x,y,z)=(x,\zeta y,z),\quad \tau(x,y,z)=(x,y,\zeta z).
\]
于是 \(\alpha\beta=\tau^{-1}\beta\alpha\)，且 \(\alpha\) 固定 \(C_{0,0}\)。记 \(d_{\sigma,i}\) 为输入 \(i\) 所在输出轴的权 \(u,v,w\)，置
\[
 n_\sigma=-\mathrm{sgn}(\sigma)/d_{\sigma,i},\quad
 m_\sigma=d_{\sigma,j},\quad m'_\sigma=d_{\sigma,i}.
\]
循环重标为偶置换，故这里使用原 \((a,b,c)\) 次序的同一个符号。取 \(T_1\) 为 \(A_1\) 中甲板元 \((v,-u,0)\) 在首核上的平移点，\(T_2\) 为将此 \(T_1\) 通过同一 \(K\) 上 \(\lambda\) 识别记入次核的点。取 \(T'_1\in A_2[\lambda^2]\) 为 \(T_1\) 的唯一权一提升：\(J[\lambda^2]\) 已在 \(K\) 平凡，\(\Delta\) 的阶素于 \(p\)，核线权二、商线权一。这给 \(\lambda T'_1=T_2\) 在相应 \(K\) 识别下的等式。

写 \(F=F_{\sigma,2}\)，\(B_\sigma=F(C_{1,0})\)。第一级有向轴标记给 \(\phi_{21}B_\sigma=n_\sigma T_1\)。在 \({\cal H}\) 上有仿射协变式
\[
 F(\alpha P)=\zeta^{m'_\sigma}F(P),\qquad
 F(\beta P)=\zeta^{m_\sigma}F(P)+B_\sigma .
\]
投影到 \(A_1\) 后两式由原商的对角作用与首级映射成立。两边的差遂在连通曲线上为有限核中的常数，在 \(C_{0,0}\) 取值确定该常数。由 \(\alpha\beta=\tau^{-1}\beta\alpha\)，中心平移 \(F(\tau P)-F(P)\) 等于
\[
 -(\zeta^{m'_\sigma}-1)B_\sigma=-m'_\sigma n_\sigma T_2
                                  =\mathrm{sgn}(\sigma)T_2 .
\]
对 \(d\) 迭代 \(\beta\)，得 \(F(C_{d,0})=dB_\sigma+\binom d2 m_\sigma n_\sigma T_2\)。把 \(B_\sigma=n_\sigma T'_1+b_\sigma T_2\) 代入，用 \(F\) 有理与复共轭在 \(C_{d,0}\) 上使 \(d\mapsto-d\)，在权二线为恒等，得 \(2b_\sigma=m_\sigma n_\sigma\)。所以
\[
 F_{\sigma,2}(C_{d,b})=
   d n_\sigma T'_1+
    \left(\mathrm{sgn}(\sigma)b+\tfrac12d^2m_\sigma n_\sigma\right)T_2 .
                                                                    \tag{3}
\]
中心符号在此由实际几何交换子固定，未把两个同调满射的比例自由归一。

## 4. 六个排列的求和及深度边界

对整系数 \(c_\sigma\) 写
\[
 \epsilon(c)=\sum_\sigma c_\sigma\mathrm{sgn}(\sigma),\qquad
 E_i(c)=-\sum_\sigma c_\sigma\mathrm{sgn}(\sigma)
                  \frac{d_{\sigma,j}}{d_{\sigma,i}},
\]
其中 \((i,j,k)\) 始终用循环取向。每侧 \(i=a,b\) 上，\(V,Z\) 的底部行、首级行皆为零，故 (3) 汇总后只余 \(\big(\epsilon(c)b+E_i(c)d^2/2\big)T_2\)。\(Z\) 六个系数皆一，\(\epsilon(Z)=0,\ E_i(Z)=E_2\)；后一式由交错行列式及循环换标得出。

标准 \(V\) 的系数为 \(\mathrm{sgn}(\sigma)x_{d_{\sigma,c}}\)，\(x_t\) 为在三个节点 \(t=u,v,w\) 的零点 Lagrange 取值权。因此 \(\sum x_t=1,\ \sum x_tt=\sum x_tt^2=0,\ \sum x_tt^3=s_3\)，最后一式用 \(t^3=-s_2t+s_3\)。固定 \(c\) 的轴权 \(t\)，另两轴权为 \(r,s'\)，\(r+s'=-t,\ rs'=s_3/t\)。对 \(i=a\) 的两种排列求和得
\[
 E_a(V)=-\sum_t x_t(r/s'+s'/r)=2-\sum_t x_tt^3/s_3=1 .
\]
同样 \(E_b(V)=-\sum_t x_t\,t(1/r+1/s')=1\)，且 \(\epsilon(V)=2\)。代入 (3) 即得 (2)。在第三轴 \(i=c\) 虽亦有 \(E_c(V)=-\sum_t x_t(r+s')/t=1\)，但首级系数为 \(-2\sum_t x_t/t=-2s_2/s_3\ne0\)。故 (2) 只取前两侧；第三轴本身已在第一级检出 \(V\)。

若 (1) 的两颗素满足 \(v_p(q-1),v_p(q'-1)\le H-1\) 且 \(\kappa_q\ne\kappa_{q'}\)，则对于满足低权条件的普通非超椭圆商有 \(\dim W\ge6\)。低权条件为 \(D_p(s)\ne0\bmod p\)，或 \(p\nmid\mathrm{num}B_{p-3}\)，或 \(p\nmid\mathrm{num}B_{p-5}\)。在前四行共同核上，两颗浅素的二阶行由 (2) 构成可逆矩阵；共同核外的组合由[第四及第六同源的饱和分母界](FERMAT_TORSION_CORRECTION_BEFORE_THE_FOURTH_CUSPIDAL_ISOGENY.md)检测。由此所有本原整数组合在有理自由群内的整 \(p\) 深度至多 \(H-2\)，而六列在野素均可除 \(p^{H-1}\)。共同挠线校准及 Smith 饱和给所述六维下界。既有规范根高度估计在其明示的高度范围保证非线性素上所有 \(\kappa\) 出现；该估计未控制承载不同 \(\kappa\) 的素数各自的 \(v_p(q-1)\)。[原坐标相位的高度范围，第 4–7 节](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)

**线性素的另一种见证。** 若 \(q\ne p\) 整除三边中任一坐标 \(i\) 并且另外两坐标之和被 \(q\) 整除，则该轴标记 \(d=0\)。在 \(K\) 的任一 \(q\) 上素处写 \(\rho(-i/k)\equiv\zeta^b\)。式 (3) 给 \(V,Z\) 在二阶核的读数分别为 \(2b,0\)。即使 \(i=c\) 也如此，因为 (3) 的首级项此时为零。在三轴的底部行，\(V,Z\) 已共同为零。各正规化等式可在 \(K_q\) 的剩余域计算；若 \(b\ne0\)，有理提升使第二核中的非零点在 \(\mathbf F_q\) 有理，故 \(q^2\equiv1\bmod p\)。若此素又有 \(v_p(q^{p-1}-1)\le H-1\)，则它检出共同核中所有 \(V\) 系数非零的组合。在 \(q\equiv-1\bmod p\) 时，扩至 \(\mathbf F_{q^2}\) 使圆分乘法定义，Frobenius 标量的范数为 \(q^2\)，且 \(v_p(q^2-1)=v_p(q^{p-1}-1)\)，给同一个全局深度上界 \(H-2\)。其余共同核方向 \(Z\) 在无条件存在的 \(C_a C_b\) 强素由 (3) 的非零二次项检测。因此一颗这样的线性素也足以在上述低权条件下取得六类。[两类强侧素的存在，式 (5)–(7)](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

独立代数验算在 \(p=7,11,13,17,37,43,67\) 各找一个实际有限域非轴点，直接代入覆盖方程及两种甲板变换，核对交换子为 \(\tau^{-1}\)。再对这些指数上 150 个普通非超椭圆参数的两轴逐项迭代仿射作用，验证 (2)。这项检验不需要假定存在费马有理反例。[交换子及归一相位的有限域验算](verify_heisenberg_second_isogeny_phase.py)

## 5. 标准反对称组合在 Heisenberg 曲线上恰能几何升到第三级

令 \(T=H_1(B(\mathbf C),\mathbf Z_p)\)，\(I\) 为 \(\mathbf Z_p[G]\) 的增广理想。以 \(\kappa\) 为 Otsubo 生成元，改用
\[
 \kappa'=\frac16\sum_{\eta\in S_3}\mathrm{sgn}(\eta)\,\eta\kappa .
\]
\(T/(p,I)T\) 是符号线，故 \(\kappa'\equiv\kappa\) 在其上成立；Nakayama 引理使 \(\kappa'\) 仍为整 \(p\) 进群环生成元，并且 \(\eta\kappa'=\mathrm{sgn}(\eta)\kappa'\)。\({\cal H}\to B\) 对整同调的像为 \(IT+pT\)：循环覆盖由 \(T\) 到上述一维空间的满射分类，核中的每个同调类可由一条回路代表，其在覆盖中的提升也闭合。记 \(L_\sigma=f_*\sigma_*\)。\(L_{\rm id}\kappa'\) 是 \(\lambda H_1(J,\mathbf Z_p)\) 的一个圆分格生成元，因为第一次同态的同调满射，且 \(T\) 由 \(\kappa'\) 循环生成、\(G\) 作用求值到 \(\mathbf Z_p[\zeta]\)。

对 \(g\in G\)，写 \(m_\sigma(g)\) 为输出上的圆分指数。求 \(V\) 作用于 \((g-1)h\kappa'\) 的同调像，除去共同的 \(L_{\rm id}\kappa'\) 后，所得为
\[
 \sum_\sigma x_{d_{\sigma,c}}\zeta^{m_\sigma(h)}
                                 (\zeta^{m_\sigma(g)}-1).
\]
其 \(\lambda\) 初项系数恒零。事实上对输入轴 \(a,b,c\) 的加权一次矩依次为 \(-\sum_t x_t t,-\sum_t x_t t,2\sum_t x_t t\)，都是零。来自 \(pT\) 的像也在 \(\lambda^3\) 中。因此在 \({\cal H}\) 上 \(V\) 经 \(A_3\) 作带基点的几何提升。整格判据及下降与前两级相同。反之设 \(g\) 把输入 \(a\) 乘以 \(\zeta\)；对 \((g-1)^2\kappa'\in IT\) 取值，首个可能的二次矩为
\[
 \sum_t x_t(r^2+s'^2)=\sum_t x_t(t^2-2s_3/t)=-2s_2\ne0 .
\]
故其像在原 \(J\) 的同调格内精确为 \(\lambda^3\) 阶；同一映射无法经 \(A_4\) 作几何提升。

在轴上 \(V_3(C_{d,0})\) 的第三权系数为 \(d^3 E_{3,i}(V)/6\)，其中
\[
 E_{3,i}(V)=-\sum_\sigma x_{d_{\sigma,c}}\,
                       \frac{d_{\sigma,j}^2}{d_{\sigma,i}} .
\]
证明可取三阶有限差分。在 \({\cal H}\) 的 Jacobian 上，带零点的 \(V_3\) 同态在 \((\beta-1)^2[C_{1,0}-C_{0,0}]\) 上的值等于
\(\sum_\sigma V_\sigma (\zeta^{m_\sigma}-1)^2 F_{\sigma,2}([C_{1,0}-C_{0,0}])/\lambda\)；乘 \(\lambda\) 后两同态相等，除法合法。因 \(\lambda F_{\sigma,2}([C_{1,0}-C_{0,0}])=n_\sigma T_2\)（按相容识别），得所写三次系数。点位于 \(K\) 上平凡的 \(\lambda^3\) 核内，权三分量由对 \(\Delta\) 的等变性必为 \(d^3\) 乘常数，三阶差分给出因子 \(3!\)。换 \(C_{d,0}\) 为 \(C_{d,b}\) 不改变第三权部分：中心甲板引起的位移投影到 \(A_2\) 后为常数 \(2T_2\)，连通性使它自身也为常数，而带基点的有理下降及中心的共轭权二使该平移点是纯权二。

直接代入三轴，利用 \(\sum x_t t^4=0\)，得到
\[
 E_{3,a}(V)=\sum_t x_t t^4/s_3-3\sum_t x_tt=0,\qquad
 E_{3,b}(V)=\sum_t x_t t^4/s_3=0,\qquad
 E_{3,c}(V)=2s_2^2/s_3 .
\]
第三轴原本在第一级已有非零读数。在前两轴，若原先两条标准方向的二阶相位在两素相同，这个新增的三阶反对称读数仍为零，不能通过这一层区分两素。
