# 三条原边在同一个实圆分域中的下降等式

式 (14) 的非零平方项也出现在每个充分高层的原整数圆分因子上。后续式 (9)、(11) 已将两组根式域的次数从最低深度推广到任意 \(H\)。第一情形的三边公差和当地开根见另一篇。[高层指定素与任意深度的域次数](FERMAT_RECIPROCITY_ON_THE_MARKED_PRIMES_OF_EACH_LAYER.md) · [第一情形的三边下降](FERMAT_FIRST_CASE_FINITE_LOGARITHM_AND_THREE_DESCENTS.md)

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 为本原非零整数解，\(p\mid c\)，\(H=v_p(c)\ge3\)。置 \(K=\mathbf Q(\zeta)\)，\(F=\mathbf Q(\xi)\)，\(\xi^p=\zeta,\ \operatorname{ord}(\xi)=p^2\)。\(\Delta\) 是 \(\operatorname{Gal}(F/\mathbf Q)\) 中阶为 \(e=p-1\) 的子群，\(k=F^\Delta\) 是实循环 \(p\) 次域。取 \(\gamma\xi=\xi^{1+p}\)。以下三条边始终使用同一个 \(k\)，即使某个坐标比在有理数中已经可以开根。

**定理。** 从有序边 \((c,a),(c,b),(a,b)\) 的圆分线性因子，可以分别构造 \(z_a,z_b,z_0\in k^\times/k^{\times p}\)。三者在 \(k\) 的唯一 \(p\) 上素均可开根。在以下等式中方括号表示模 \(p\) 次幂，\(Y=\gamma-1\)，幂类采用加法记号。则
\[
             Yz_a=-2[a],\qquad Yz_b=-2[b],\qquad
             Yz_0=-[a]-[b].                                           \tag{1}
\]
因此存在唯一的有理幂类 \([R]\in\mathbf Q^\times/\mathbf Q^{\times p}\)，满足
\[
             z_a+z_b-2z_0=[R]\ \text{于 }k,\qquad
             R\in\mathbf Q_p^{\times p}.                              \tag{2}
\]
第 3 节给出这个有理数在每颗素上的指数。第 4 节计算由三个指定元素及其共轭在共同开根域中产生的普通不分歧扩张的次数。第 5 节从同一组第一层根构造一座塔，在 \(p\) 读出三个非零值，再由互反律将它们写成原余因子上的有限和。

## 1. 固定下层根

对每条有序边 \((A,B)\) 置 \(r=-A/B\)。先在 \(L=F(\theta),\ \theta^p=r\) 计算。当 \(r\notin\mathbf Q^{\times p}\) 时，这是一座循环 \(p\) 次扩张。事实上 \(r\) 在阿贝尔域 \(F\) 中也不能开根。若能，\(F\) 包含 \(X^p-r\) 的实根。该实根生成的扩张次数为 \(p\)（取一颗 \(v_q(r)\not\equiv0\bmod p\) 的素比较分歧指数），且其他根并非全实，故该扩张不能是阿贝尔扩张的子域。令 \(s\theta=\zeta\theta,\ S=s-1,\ m=p-2\)。\(\gamma,\Delta\) 的提升固定实根 \(\theta\)。

对 \(\delta_u\xi=\xi^u\) 取整数 \(c_u\equiv (eu)^{-1}\bmod p^2\)，并取 \(c_{-u}=-c_u\)。置
\[
 U=\frac{1-\theta\xi}{1-\theta\xi^{-1}},\qquad
 x=\prod_{u\in\Delta}(\delta_uU)^{c_u},\qquad
 N_sx=\prod_{u\in\Delta}
       \left(\frac{1-r\zeta^u}{1-r\zeta^{-u}}\right)^{c_u}.
\]
由 \(1-r^p\) 为有理 \(p\) 次幂，右边在 \(K\) 的共轭商的全部有限赋值均为 \(p\) 倍。在分子分母的共同极点或唯一的 \(p\) 素，两者赋值相等；其余各素用 \(1-r^p=\prod_{i=0}^{p-1}(1-r\zeta^i)\)，不同的根在剩余域仍相异。纯圆分域的权一伪单位仅留下单位根幂类，故 \(N_sx\) 模 \(K^{\times p}\) 为 \([\zeta^\ell]\)。两条侧边上 \(v_p(r)=H\)，局部一次项给 \(\ell=0\)。中央边上 \(v_p(r-1)=pH-1\)，在乘积中以 \(1\) 代 \(r\) 得 \(\prod(-\zeta^u)^{c_u}=\zeta\)，其相对误差的赋值大于 \(p/(p-1)\)，所以 \(\ell=1\)。这里和下文均归一化为 \(v_p(p)=1\)。[权一伪单位的全局证明](FERMAT_MULTIPLICITIES_ALONG_THE_CYCLOTOMIC_TOWER.md#1-圆分塔中的权一伪单位)

取 \(y=\xi^\ell y_1,\ y_1\in K^\times,\ y^p=N_s x\)，并要求 \(v_p(y_1-1)>1/(p-1)\)。上述估计保证存在这样的根，且这个条件恰好从相差 \(\mu_p\) 的各根中选出一个。特别地 \(\gamma y/y=\zeta^\ell\)。在整数群环写 \(S^{p-1}=N_s+pB_s\)，其中 \(N_s=1+s+\cdots+s^{p-1},\ \operatorname{aug}(B_s)=-1\)。则 \(N_s(yx^{B_s})=1\)。取 \(st/t=yx^{B_s}\)，得到
\[
                 W=x^{S^m}/t^p\in F^\times .                         \tag{3}
\]
Hilbert 90 保证 \(t\) 存在，同一 \(y\) 的不同 \(t\) 只改变 \(W\) 一个 \(F\) 中的 \(p\) 次幂。也可从取范数为一的式子直接用共轭加权和构造 \(t\)。[GitHub 上 Hilbert 90 的固定版证明](https://github.com/leanprover-community/mathlib4/blob/c8a415f4eee10379273d69d8aa01d8d32a999044/Mathlib/RepresentationTheory/Homological/GroupCohomology/Hilbert90.lean) · [同一定理的可读陈述](https://leanprover-community.github.io/mathlib4_docs/Mathlib/RepresentationTheory/Homological/GroupCohomology/Hilbert90.html#groupCohomology.exists_div_of_norm_eq_one)

用 \(E_0=e^{-1}\sum_{u\in\Delta}\delta_u\) 取 \(W\) 的权零分量，以 \(\Delta\) 范数再取 \(e^{-1}\bmod p\) 次幂即可在 \(k\) 内表示。在中央边再扣去 \(E_0[C]\)，其中 \(C\) 是将 \(x^{S^m}\) 各项中的 \(\theta\) 以 \(1\) 代入所得的全局圆分单位。三条边所得依次为 \(z_a,z_b,z_0\)。换一组指定同余的 \(c_u\) 不改这些幂类。确实 \(x\) 的变化为 \(v^{p^2}\)，相应的 \(y\) 乘 \((N_s v)^p\)；这个乘子在 \(p\) 符合上述归一化，因为各侧共轭商在此近于一，中央的 \(N_s v\) 是符号乘 \(\mu_p\) 再乘深主单位，而反对称的指数使符号为正。可把 \(t\) 乘 \(v^{pS^m}\)，因为 \(pS^{m+1}=pN_s+p^2B_s\)。式 (3) 的分子和分母同时乘 \(v^{p^2S^m}\)。

若 \(r\) 为有理 \(p\) 次幂，改在循环代数 \(\prod_{i=0}^{p-1}F\) 中代入 \(\theta_i=\zeta^i\sqrt[p]{r}\)，以 \(s\) 平移表项。范数是各项的积，方程 \(st/t=g\) 在乘积为一时逐项递推可解，(3) 按所有分支给出同一元素。关于幂类、范数和局部估计的计算逐项照用。此时进入该乘积的 \(F\) 幂类限制核为零。

## 2. 侧边在 \(p\) 上的精确深度与三个公差

在侧边 \(r=-c/D,\ D=a,b\)。取 \(p\) 上的所有分支，\(v_p(\theta)=H/p>1/(p-1)\)。每个共轭商及其乘积 \(x\) 均在对数和指数互逆的主单位群内。有限差分给出收敛等式
\[
 \log(x^{S^m})=-\sum_{\substack{n\ge1\\p\nmid n}}
   \frac{\theta^n(\zeta^n-1)^m}{n}
                 \sum_{u\in\Delta}c_u(\xi^{un}-\xi^{-un}).
\]
\(p\mid n\) 的项为零。对其余 \(n\)，内和赋值至少为 \(1/(pe)\)；在 \(n=1\) 其 \(\xi-1\) 的一次项系数为 \(2\sum u c_u\equiv2\bmod p\)。故第一项是唯一最低项，给出
\[
            v_p\log(x^{S^m})=H/p+m/e+1/(pe)=1+(H-1)/p.             \tag{4}
\]
以 \(t'=\exp(p^{-1}\log(x^{S^m}))\) 取当地根。因 \(H\ge3\)，其对数赋值 \((H-1)/p>1/e\)。\(st'/t'\) 与 \(yx^{B_s}\) 的 \(p\) 次幂相同，二者也都在指数收敛圆盘上，故它们相等。若有多个分支，在其直积中取这些主根即可。因此 \(t/t'\) 当地属于基域，(3) 已是 \(F\) 在 \(p\) 处的 \(p\) 次幂。投影和素于 \(p\) 的次数下降得 \(z_a,z_b\) 在 \(k_p\) 也可开根。中央边可取 \(\theta_0\in\mathbf Q_p,\ \theta_0^p=-a/b,\ v_p(\theta_0-1)=pH-2\)。在这一分支 \(x^{S^m}\) 与 \(C\) 的商是当地 \(p\) 次幂，因代入误差的赋值至少 \(pH-2-1/(pe)>p/e\)。又 (3) 已在 \(F\)，所以同样给 \(z_0\in k_p^{\times p}\)。[中央修正及其圆分范数](FERMAT_COORDINATE_ROOTS_AND_RAMIFICATION_AT_P.md#7-去掉圆分单位后得到普通不分歧类)

在开根域中对 \(1-\theta\xi^u\) 有 \(\gamma-1=s^u-1\) 作用于其 \(s\) 轨道。因而 \(S^mY\) 在此轨道模 \(p\) 等于 \(\bar u N_s\)。施于 \(x\) 并求和，得到 \((2/e)[\Phi_p(1,r)]\)，其中 \(\Phi_p(1,r)=(1-r^p)/(1-r)\)。在侧边它等于 \((-f)^p/((D+c)D^{p-1})\)，\(f\) 为另一个单位坐标；\(D+c\) 已是有理 \(p\) 次幂。中央边的 \(\Phi_p(1,r)\) 幂类为 \([pb]\)，而修正项 \(Y E_0[C]=(2/e)[p]\)。故三边在进入相应的 \(L\) 以后都有 \(Yz=-2[B]\)。从 \(F\) 到 \(L\) 的幂类限制核为 \(\langle[r]\rangle\)，由循环 Kummer 理论即得；\(k\) 到 \(F\) 则单射。因此在 \(k\) 有 \(Yz=-2[B]+t_0[r]\)。

为确定 \(t_0\)，先取 \(q\ne p,\ w=v_q(r)\not\equiv0\bmod p\)。\(q\) 的 \(F\) 上素在 \(L\) 全分歧。在 \(F\) 上素 \(P\) 处，由 (3) 所用的 \(st/t\) 约化，可得
\[
 v_P(W)=-w\,\operatorname{ind}_{\zeta,P}(y/\bar x)\pmod p,\quad
 \bar x=1\ (q\mid A),\qquad \bar x=\bar\xi^{\,2\sum u c_u}\ (q\mid B).
                                                                        \tag{5}
\]
其中先在 \(P\) 的剩余域取商，再按阶 \(p\) 的 \(\bar\zeta\) 取指数。因 \(s\theta/\theta=\zeta\)，相对整数赋值为 \(v(\theta)=w\)，基域均匀化元赋值为 \(p\)，单位约化在惯性下不变，所以 \(\overline{st/t}=\bar\zeta^{v(t)/w}\)。这给 (5)。从 \(P\) 换到 \(\gamma^{-1}P\)，指数的增量为 \(\ell\) 或 \(\ell-2\)，因 \(\gamma y/y=\zeta^\ell\)。\(\Delta\) 平均保留这个增量，故比较 \(Yz\) 的赋值给 \(t_0=-\ell\)。若 \(r\) 的非 \(p\) 赋值全为 \(p\) 倍且 \(r\) 不是有理 \(p\) 次幂，则只能是侧边且 \(p\nmid H\)。此时 \(z,B\) 均在 \(k_p\) 可开根（\(B=a,b\) 在 \(\mathbf Q_p\) 已可开根），而 \(r\) 不可。后一断言因 \(\mathbf Q_p\) 不能在循环 \(p\) 次域 \(k_p\) 中获得一个新的有理元的 \(p\) 次根：任一此类非平凡根域次数为 \(p\)，若为伽罗瓦域则包含 \(\mu_p\)，与次数矛盾。因此此时仍得 \(t_0=0\)。若 \(r\) 本来可开根，\([r]=0\)，同一等式成立。这证明了 (1)。[单位坐标的当地幂性](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

## 3. 有理剩余类的逐素公式

若 \([v]\in k^\times/k^{\times p}\) 被 \(\gamma\) 固定，写 \(\gamma v/v=u^p\)。因 \(k\) 全实，\(Nu=1\)；Hilbert 90 给 \(u=\gamma t/t\)，于是 \(v/t^p\in\mathbf Q^\times\)。有理幂类在 \(k\) 单射，同第 1 节的实根论证。因此 (1) 给唯一的 (2)。三个局部类均为零，而 \(\mathbf Q_p^\times/\mathbf Q_p^{\times p}\to k_p^\times/k_p^{\times p}\) 也单射，故 \(R\in\mathbf Q_p^{\times p}\)。

对每条边 \(i=a,b,0\) 与每颗 \(q\ne p\)，在 \(k\) 任取 \(\mathfrak q\mid q\)。若 \(w=v_q(r_i)\not\equiv0\bmod p\)，令 \(b_i(\mathfrak q)\) 等于 (5) 的 \(\Delta\) 平均，即以任一 \(P\mid\mathfrak q\) 对 \(\delta^{-1}P,\ \delta\in\Delta\) 上的右端求平均。其余情况令 \(b_i=0\)。这是该边下降类的实际赋值模 \(p\)。确实在 \(w\equiv0\) 的非 \(p\) 素，\(L/F\) 不分歧；在 \(L\) 中非坐标素的赋值是 \(p\) 倍，由 \(1-\theta^{p^2}=1-r^p\) 的分解得出。坐标素的分子分母赋值相等，\(C\) 处处为单位。因 \(F/\mathbf Q\) 在 \(q\) 也不分歧，故有
\[
 d_q=b_a(\mathfrak q)+b_b(\mathfrak q)-2b_0(\mathfrak q)\pmod p,\qquad
             R=\prod_{\substack{q\mid abc\\q\ne p}}q^{[d_q]_{0,\ldots,p-1}} .
                                                                        \tag{6}
\]
左边的组合与 \(\mathfrak q\) 无关。\(p\) 的指数和其余素的指数均为零模 \(p\)，正号代表唯一，因 \(p\) 为奇数。特别 \(R^{p-1}\equiv1\bmod p^2\)。

在 \(q\mid c,\ q\ne p,\ q^{p-1}\not\equiv1\bmod p^2\)，(6) 有一个只读有理字符的写法。以 \(D=a,b\) 的侧根 \(y_D\) 定义 \(\chi_D\)，它在 \(K(\sqrt[p]{y_D})/K\) 的 Frobenius 作用按 \(\zeta\) 取指数，并下降到 \(\mathbf Q\)。此处的 \(c_u\) 正是模 \(p^2\) 的权一投影，根在 \(p\) 取主根，故同于原侧理想 \(J_D\) 的字符；具体地 \(\chi_D(q)=(2/e)\Psi_{J_D}(q)\)。置 \(f=\operatorname{ord}_p q,\ k(q)=(q^{p-1}-1)/(ep)\bmod p\)。在 \(q\mid c\) 的每颗 \(K\) 素上 \(y_D\bmod P\in\mu_p\)，且
\[
 f\,\chi_D(q)=\operatorname{ind}_{\zeta,P}(y_D)\,(q^f-1)/p .
\]
因 \((q^f-1)/p\equiv f k(q)\bmod p\)，(5) 在每个 \(\Delta\) 标记给同一数。于是
\[
 d_q=-v_q(c)\frac{\chi_a(q)+\chi_b(q)}{k(q)}\pmod p
                      \qquad(q\mid c,\ k(q)\ne0).                    \tag{7}
\]
当 \(k(q)=0\) 时上式之前的 Frobenius 等式给 \(\chi_a(q)=\chi_b(q)=0\)，(5) 本身仍能计算 \(d_q\)。所有 \(q\mid ab\) 均有 \(k(q)=0\)。[侧有理字符与原根理想的互反式](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#2-同一个字符的两种读值)

这里可以检验由 (2) 在 \(p\) 得到的条件是否给出矛盾。\(R^{p-1}\equiv1\bmod p^2\) 正要求 \(\sum_{q\mid c,\ q\ne p}v_q(c)(\chi_a(q)+\chi_b(q))=0\)。这两个侧和其实分别为零。各 \(y_D\) 在 \(p\) 由对数可再开一次根，因为 \(v_p(N_s x-1)\ge H\) 且 \(H\ge3\)，故 \(\chi_D(p)=0\)。在 \(J_a\) 的支撑上 \(b=0,\ c=b+c=m_b^p\) 于剩余域，在 \(J_b\) 的支撑上同样有 \(c=m_a^p\)。因此各自的 \(\Psi_{J_D}(c)=0\)。所以这一个有理同余由原方程自动满足。另一方面，若 \(p\nmid v_q(c)\) 的实际素中有一颗在 \((\chi_a,\chi_b)\) 上非零，就至少有两颗；若这些向量张成二维，则至少有三颗。它们均整除线性因子 \(a+b\)，因为中央非线性余因子的素都为 \(1\bmod p^2\)。这个计数来自非零向量之间由实际重数给出的一条关系。

### 3.1 在第一圆分域直接读出每个指数

三条边在 (5) 使用的 \(\xi\) 还可以全部消去。记中央的 \(y=\xi y_{01}\)，令
\[
 h_a=y_a y_{01}^2,\qquad h_b=y_b y_{01}^{-2},\qquad
 h_c=(y_a y_b)^{-1},\qquad
 H_D=\prod_{u\in\Delta}(\delta_u h_D)^{c_u}\in K^\times .
\]
这些实际元素满足 \(H_aH_bH_c=1\)。对每颗 \(q\mid D,\ q\ne p\)，任取 \(K\) 的上素 \(P\)，有
\[
                  H_D\bmod P\in\mu_p,\qquad
        d_q=v_q(D)\operatorname{ind}_{\zeta,P}(H_D)\pmod p .          \tag{7a}
\]
事实上 \(\sum u c_u=1\bmod p^2\)。在 \(q\mid a\)，侧边给 \(y_a/\xi^2\)，中央给 \(\xi y_{01}\)，均约化到 \(\mu_p\)，前者乘后者的平方恰为 \(h_a\)。在 \(q\mid b\)，对应的是 \(y_b/\xi^2\) 乘 \((\xi y_{01}/\xi^2)^{-2}\)，即 \(h_b\)。在 \(q\mid c\) 得 \(h_c\)。这也适用于重数为 \(p\) 倍的素，因为各下层范数约化的等式仍然成立，只是 (7a) 的右端为零。最后对任一这样的 \(h_D\)，\(\operatorname{ind}_{\zeta,P}(\delta_u h_D)=\bar u\,\operatorname{ind}_{\zeta,\delta_u^{-1}P}(h_D)\)。对实际元素作上面的乘积便精确给出 (5) 所需的平均值，并证明 (7a) 与 \(P\) 无关。

这个公式也能在 \(q^{p-1}\equiv1\bmod p^2\) 的素上用 Frobenius 计算。取 \(t=v_p(q^{p-1}-1),\ f=\operatorname{ord}_p q,\ b_q=(q^f-1)/p^t\bmod p\ne0\)。取兼容的整数系数 \(c_{u,t}\)，表示权一幂等元模 \(p^t\)，在 \(t=1,2\) 可取原来的 \(c_u\)，在高层用 Teichmüller 提升。置 \(H_{D,t}=\prod(\delta_u h_D)^{c_{u,t}}\)。这些元素在 \(q\mid D\) 的剩余都与 \(H_D\) 相同，因为各 \(\delta_u h_D\) 的剩余阶整除 \(p\)。置
\[
  F_t=\mathbf Q(\mu_{p^t}),\qquad
  P_t=F_t(\sqrt[p^t]{H_{a,t}},\sqrt[p^t]{H_{b,t}}).
\]
由于 \(H_{a,t}H_{b,t}H_{c,t}=1\)，第三个根也在 \(P_t\)。在 \(F_t(\sqrt[p^t]{H_{D,t}})/F_t\) 中，\(q\mid D,\ q\ne p\) 的素不分歧，底域的剩余域基数为 \(q^f\)。若其算术 Frobenius 在该根上的乘子为 \(\zeta^{j_D(q)}\)，则
\[
             d_q=v_q(D)\,j_D(q)/b_q\pmod p .                          \tag{7b}
\]
因为根的 Frobenius 比值约化就是 \(H_{D,t}^{(q^f-1)/p^t}\)，由 (7a) 已在 \(\mu_p\)，而 \(b_q\) 可逆。这里只在相应的一座不分歧子扩张取 Frobenius，另一个根可以在 \(q\) 分歧。相邻层的 \(H_{D,t+1}/H_{D,t}\) 是 \(K\) 中的 \(p^t\) 次幂，所以这些域构成嵌套的塔。

## 4. 最低深度时三边实际生成的普通扩张

取 \(p\ge11\)。设 \(d\) 为使 \(-a/b\) 是有理 \(p^d\) 次幂的最大整数。对每个 \(D=a,b\) 分别有
\[
 D\in\mathbf Q^{\times p^t}\ \Longrightarrow\ t\le H-3,\qquad d\le H-3.
                                                                        \tag{8}
\]
因为 \(D\) 的线性因子根与非线性因子根相互素。若 \(D\) 是 \(p^t\) 次幂，后者的绝对值 \(NJ_f\) 也必为 \(p^t\) 次幂。原根理想重数界给 \(t\le H-3\)。这是将旧重数界逐坐标应用；它也收紧了开根域稿中 \(2d\le pH-3\) 的估计。[原根理想的重数界，式 (6)–(7)](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md#2-第二情形的三个余因子都受同一重数界约束)

特别在 \(H=3\)，\([a],[b],[c]\) 在有理幂类中独立。前两个有各自重数非 \(p\) 倍的素，且 \(v_p(c)=3\)。置
\[
 \mathcal L=F\big(\sqrt[p]{-a/b},\sqrt[p]{-c/a}\big),\qquad
 \mathcal H=\mathcal L\big(\sqrt[p]{z_i^\sigma}:i=a,b,0,\
                                       \sigma\in\operatorname{Gal}(k/\mathbf Q)\big).
\]
第三个边比的根也在 \(\mathcal L\) 中。则 \(\mathcal H/\mathcal L\) 处处不分歧，在 \(p\) 上完全分裂，并且
\[
 \log_p[\mathcal H:\mathcal L]=
 \begin{cases}
 3,&R\in a^{\mathbf Z}b^{\mathbf Z}\mathbf Q^{\times p},\\
 4,&R\notin a^{\mathbf Z}b^{\mathbf Z}\mathbf Q^{\times p}.
 \end{cases}                                                          \tag{9}
\]
在各边的 \(L\) 中，(3) 所用的元素在非 \(p\) 素处赋值均是 \(p\) 倍，故开根不分歧；第 2 节证明在 \(p\) 局部可开根。这两项性质都在共同域中保持。从 \(k\) 到 \(\mathcal L\) 的限制核由两个有理比的类生成。过到 \(\mathcal L\) 后，三条边 (1) 的像均为 \(-2[a]\)，且 \([a]=[b]=[c]\ne0\)。在 \(k\) 内 \(z_a,z_b\) 对有理幂类线性独立，因为对任意关系施 \(Y\) 将得到 \([a],[b]\) 的关系。故进入 \(\mathcal L\) 后它们连同 \([a]\) 给出三维。由 (2)，再加 \(z_0\) 仅可能多一维，其充要条件是 \([R]\notin\langle[a],[b],[c]\rangle\)。因 \(R,a,b\) 在 \(\mathbf Q_p\) 均可开根，而 \(p\nmid v_p(c)\)，这里能删去 \([c]\)。Kummer 对偶给 (9)。特别是 (7) 在任何一颗实际 \(q\mid c\) 非零时，次数就是 \(p^4\)。

在 \(H=3\)，(7b) 中的共同域对每个 \(t\ge1\) 都有 \([P_t:F_t]=p^{2t}\)。取 \(J_a,J_b\) 各一颗重数非 \(p\) 倍的有效素，存在性由 (8) 所用的同一理想重数界给出。它们分别整除 \(b,a\)，都不同于 \(p\)。\(y_a,y_b,y_{01}\) 模 \(p\) 在各自的第一层根理想上具有非零赋值，三组支撑互不相交；在指定标记素上，两个共轭项给该理想重数的 \(2/e\) 倍。第 1 节的指数取模 \(p^2\)，因此这些根的模 \(p\) 幂类已有权一。也可直接验证这一点：置 \(U_*=(1-r\zeta)/(1-r\zeta^{-1})\)，中央先以 \(-\zeta^{-1}U_*\) 代替 \(U_*\)，这与 \(y_{01}^p\) 匹配。共轭乘积与它的 \(u\) 次幂之商为所有 \(U_*\) 的共轭的 \(p^2\) 次幂积；取一次根时的单位根因子由 \(p\) 上的主根规范消去。故在上述两颗标记素，\(H_a,H_b\) 的赋值矩阵模 \(p\) 是对角非奇异矩阵。\(F_t/K\) 在这两处不分歧，赋值矩阵在模 \(p^t\) 同样可逆。Kummer 理论给所称次数。其中 \(t=2\) 确实在两条单位坐标上出现：各侧 \(W_D\) 至少有一颗重数非 \(p\) 倍、为 \(1\bmod p^2\) 而非 \(1\bmod p^3\) 的素。[两侧首次非零的第三位，式 (9)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

还能判定 (9) 的两个次数能否从 (1) 和分歧支撑单独排除。允许同一支持内改变原主元的常数时，所有支撑于 \(\{q\ne p:p\nmid v_q(abc)\}\) 且在 \(\mathbf Q_p\) 为 \(p\) 次幂的有理类都能成为 (2) 的剩余。确实，已有一个三元组及其 \(R\)。要把 \(R\) 改成另一个合格类，取两者之商，按 \(a,b,c\) 的不交支撑分解为 \(D_aD_bD_c\)。\(a,b\) 上的素各在 \(\mathbf Q_p\) 为 \(p\) 次幂，故三个因子分别在当地可开根。把 \(z_a\) 乘 \(D_aD_c\)，把 \(z_b\) 乘 \(D_b\)。每颗新出现的有效素在相应的边域已经全分歧，普通不分歧性、在 \(p\) 处分裂及 (1) 全都保留。于是可分别取 \(R=1\) 或 \(R=q_0\)，其中 \(q_0\) 是中央非线性余因子的任一有效素。后一素存在，整除 \(c\) 且为 \(1\bmod p^2\)，故不在 \([a],[b]\) 的张成空间。这在同一共同域中分别实现 \(p^3,p^4\)，说明只用公差与所在素的集合不能决定原主元给哪一个次数。要利用原方程，可以在实际素上用 (7a) 或 (7b) 确定指定的 \(R\)，再从独立的全局关系限制这座普通扩张。Gras、Quême 的辅助域判据也保留额外的全局分裂假设。[作者的手稿及假设](https://arxiv.org/abs/1103.4692v2) · [有限域下降、局部深度及矩阵复算](verify_three_descended_classes.py)

## 5. 坐标素与 \(p\) 在同一座塔中的 Frobenius

在第 4 节的 \(H=3,\ p\ge11\) 情形，记 \(A_t=(\mathbf Z/p^t)^2\)。由赋值矩阵已证 \([P_t:F_t]=p^{2t}\)。则 \(P_t\) 是 \(K\) 与一个有理伽罗瓦域 \(E_t\) 的合成，且
\[
    \operatorname{Gal}(E_t/\mathbf Q)
      = A_t\rtimes C_{p^{t-1}},\qquad \gamma x\gamma^{-1}=(1+p)x
                                         \quad(x\in A_t).             \tag{10}
\]
事实上 \(H_{D,t}\in K\) 且其模 \(p^t\) 类为 \(\Delta\) 权一。故 \(P_t/\mathbf Q\) 正规，\(\Delta\) 的提升在 \(A_t\) 上作用平凡，根式的权与单位根上的作用恰好抵消。两个根在 \(K\) 上生成的域次数至多 \(p^{2t}\)，在 \(F_t\) 上仍达此数，故与 \(F_t\) 在 \(K\) 上线性无交。于是 \(\gamma\) 可提升为固定两个根、阶为 \(p^{t-1}\) 的自同构，这证明 (10) 所需的标量作用。提升 \(\Delta\) 的一个生成元，再在其生成的循环群中选阶 \(e\) 的生成像；这可行，因为核是 \(p\) 群。这个提升将 \(\gamma\) 共轭成 \(b\gamma,\ b\in A_t\)，反复 \(e\) 次给 \(eb=0\)，所以 \(b=0\)。所得阶 \(e\) 子群中心化整个 \(p\) 群，其不动域即 \(E_t\)。这个素于 \(p\) 的中心直因子唯一，因而与各层限制相容。

对 \(D=a,b,c\) 单取其根得有理子塔 \(E_{D,t}\)，其群把 (10) 的 \(A_t\) 换成 \(\mathbf Z/p^t\)。当 \(t\ge2\)，该群的中心为 \(p^{t-1}\mathbf Z/p^t\)，也是下中心列最后一个非平凡项，因为与 \(\gamma\) 取交换子就是乘 \(p\)。对 \(q\mid D,\ q\ne p,\ t=v_p(q^{p-1}-1)\)，\(q\) 在 \(E_{D,t}\) 不分歧，其 Frobenius 落在该阶 \(p\) 子群。确实，\(q\) 在 \(F_t^\Delta\) 完全分裂，在 \(K\) 的剩余次数为 \(f\)，故其有理 Frobenius 位于循环根式群，其 \(f\) 次幂就是 (7b) 的根式 Frobenius。因 \(p\nmid f\)，前者也在同一阶 \(p\) 子群中。对 \(t=1\) 用整个循环 \(p\) 群。有理 Frobenius 在上述标记下的指数为 \(J_D(q)=j_D(q)/f\)，故
\[
             d_q=v_q(D)\frac{J_D(q)}{(q^{p-1}-1)/(e p^t)}\pmod p .  \tag{11}
\]
特别地，\(t\ge2\) 时所有这些素在 \(E_{D,t-1}\) 分裂，在下一层可以有非零中心值。(9) 取较小次数的充要条件是存在两个常数，使 (11) 中的 \(J_D(q)/((q^{p-1}-1)/(e p^t))\) 对 \(a,b\) 各自的有效素分别等于这两个常数，且对 \(c\) 的全部非 \(p\) 有效素为零。这里“有效”仅指 \(p\nmid v_q(D)\)。

这批根在 \(p\) 自身的首次非零值也可算出，以下局部计算对全部 \(H\ge3\) 成立。取 \(\lambda=\zeta-1,\ T=(c/p^H)/a\bmod p\ne0\)，令
\[
 d_a^*=d_b^*=H-1,\qquad d_c^*=2H-1.
\]
在 \(F_{t,p}\) 对 \(H_{D,t}\) 开 \(p^t\) 次根。\(t<d_D^*\) 时根已在 \(K_\lambda\)；在 \(t=d_D^*\) 的第一层新扩张是**不分歧 \(p\) 次**。依次对 \(D=a,b,c\)，其算术 Frobenius 在根上的乘子为
\[
                   \boxed{\quad \zeta^{-2T},\qquad
                         \zeta^{2T},\qquad \zeta^{-4T^2}.\quad}        \tag{12}
\]
因此在 \(H=3\)，两侧在第二层已读到非零值，乘积的逆到第五层也读到非零值。这里 Frobenius 从 \(F_{t,p}\) 取，圆分底域自身在有理 \(p\) 上全分歧。

为证 (12)，令 \(r_D=-c/D\)，\(A_n=\sum c_u(\zeta^{un}-\zeta^{-un})\)。有 \(A_n=0\) 当 \(p\mid n\)，否则 \(A_n\equiv2n\lambda\bmod\lambda^2\)。故
\[
            p\log y_D=-\sum_{n\ge1} r_D^n A_n/n .
\]
两侧的 \(n=1\) 项给 \(\log y_D/(p^{H-1}\lambda)\equiv2(c/p^H)/D\bmod\lambda\)。中央的 \(\log y_{01}\) 赋值至少 \(pH-2-1/e\)，由第 1 节与 \(r=1\) 比较可知，故不改变 \(h_a,h_b\) 的此位。在 \(\log h_c=-\log(y_a y_b)\) 中，\(v_p(r_a+r_b)=(p+1)H-1\)，而 \((r_a^2+r_b^2)/p^{2H}\equiv2T^2\bmod p\)。于是唯一最低项来自 \(n=2\)，其系数为 \(4T^2\)。对 \(h_D\) 再施 \(c_{u,t}\) 的投影保留这些首项，因为 \(\delta_u\lambda/\lambda\equiv u\bmod\lambda\)。总之 \(\log H_{D,t}/(p^{d_D^*}\lambda)\) 的三个剩余分别是 \(2T,-2T,4T^2\)。

取 \(g=\exp(\log H_{D,t}/p^{d_D^*-1})\in K_\lambda\)。由 \(p/\lambda^{p-1}\equiv-1\bmod\lambda\)，\(g\in1+\lambda^p\mathcal O\)，且 \((g-1)/\lambda^p\) 的非零剩余 \(b\) 正是 (12) 的相应指数。令 \(w^p=g,\ w=1+\lambda x\)。多项式 \(((1+\lambda X)^p-g)/\lambda^p\) 约化为 \(X^p-X-b\)，在 \(\mathbf F_p\) 上不可约且可分，因为根的连续 Frobenius 平移 \(b\)，轨长恰好是 \(p\)。因此它生成不分歧 \(p\) 次扩张，Frobenius 在 \(w\) 上的乘子是一颗模 \(\lambda^2\) 等于 \(1+\lambda b\) 的 \(p\) 次单位根，即 \(\zeta^b\)。全分歧基变换 \(K_\lambda\to F_{t,p}\) 保留此扩张及该 Frobenius。各较低层的根则直接由指数给出。这同时证明第一层的准确位置及三个符号。

### 5.1 在实际余因子上求和

固定一行 \(D\) 并取 \(t=d_D^*\)，记 (12) 的指数为 \(b_D\)，选 \(\xi_t^{p^{t-1}}=\zeta\)，\(\pi_t=1-\xi_t\)。对 \(F_t\) 中非 \(p\) 素 \(\mathfrak q\) 定义单位的加法剩余符号 \(\psi_{\mathfrak q,t}(x)=\operatorname{ind}_{\xi_t}(x^{(N\mathfrak q-1)/p^t}\bmod\mathfrak q)\)。有精确的全局等式
\[
       \sum_{\mathfrak q\nmid p}
          v_{\mathfrak q}(H_{D,t})\,\psi_{\mathfrak q,t}(\pi_t)
                            =p^{t-1} b_D\ne0\pmod {p^t}.               \tag{13}
\]
在 \(p\) 上，\(\pi_t\) 是均匀化元，故其当地 Artin 在所选根上的乘子就是 (12)。在其余素处 \(\pi_t\) 为单位；将 \(H_{D,t}\) 写成单位乘均匀化元的幂，用驯 Hilbert 符号的反对称性，\(\pi_t\) 在该根上的乘子指数为 \(-v_{\mathfrak q}(H_{D,t})\psi_{\mathfrak q,t}(\pi_t)\)。所有局部乘子的积为一，得到 (13)。把 \(\pi_t\) 乘任一全局单位仍给同一个右端。[Milne，局部符号与全局乘积公式，第三章 §4、第五章 §5](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

左边只用对应第一层根理想的实际有理素和重数。若 \(W_a,W_b,W_0\) 分别为支撑在 \(b,a,c\) 上的三个非线性余因子根，则第 \(a\) 行只用 \(W_a,W_0\)，第 \(b\) 行只用 \(W_b,W_0\)，第 \(c\) 行只用 \(W_a,W_b\)。因为 \(y_a,y_b,y_{01}\) 的除子分别由这三组根理想的共轭组成，投影和升到 \(F_t\) 都不会增加素支撑。在任一行至少有一颗实际 \(\mathfrak q\)，使 \(s_{\mathfrak q}=v_p(v_{\mathfrak q}(H_{D,t}))<t\)，且 \(\pi_t\) 在其剩余域中不是 \(p^{t-s_{\mathfrak q}}\) 次幂。否则左边各项均为零。特别在 \(H=3\)，两侧非线性余因子在第五层必须共同给出 \(-4p^4 T^2\bmod p^5\)。若原整数的另一条关系能在这两组相同的实际素上迫使该和为零，便排除这个深度。目前 (11) 给的是 \(H_D\) 在对应坐标素处的读数，(13) 给的是 \(\pi_t\) 在另外两组余因子素处的读数，尚需连接这两个量。复算分别覆盖 \(60\) 个有限循环代数的实际下降、\(96\) 个圆分整数对数系数、\(1959\) 组各分支的坐标读数、\(53\) 个含高剩余次数的 Frobenius 读数，以及 \(1306\) 组共同域的秩比较。[局部算术和群作用的复算](verify_three_descended_classes.py)

式 (12) 的符号另由 \(192\) 个整环乘积独立核对。这些例子满足原方程到所用的 \(p\) 进精度。式 (13) 的归一化也有实际数域对照。在 \(K=\mathbf Q(\zeta_5)\) 取 \(g_\pm=1\pm2(\zeta_5-1)^5\)，由结式得到两者的绝对范数均为素数 \(52501\)。对 \(H_t=g_\pm^{5^{t-1}}\) 在 \(F_t\) 计算所有支撑素，式 (13) 应给 \(\pm2\cdot5^{t-1}\bmod 5^t\)。从第一层到第五层，正号的实算值依次为 \(2,10,50,250,1250\)。第五层有 \(125\) 颗贡献素，各自的剩余次数均为五，负号的总和为 \(1875\bmod3125\)。这组独立对照只检验互反和的符号、重数与剩余次数。

## 6. 两侧素支撑之间的跨层等式

对两条侧边单取 \(y_a,y_b\)，令 \(y_{D,t}=\prod_{u\in\Delta}(\delta_u y_D)^{c_{u,t}}\)。把 (13) 左边的 \(H_{D,t}\) 换为 \(y_{a,t},y_{b,t}\)，得到 \(A_t,B_t\in\mathbf Z/p^t\)。它们各自只用 \(W_a,W_b\) 中的实际素。置 \(r=H-1,\ s=2H-1\)。中央 \(y_{01}\) 的对数赋值大于 \(r+1/e\)，在第 \(r\) 层已有局部 \(p^r\) 次根，所以从整体互反看，其在此层的全部贡献之和为零。因此
\[
 A_r=-2p^{r-1}T,\qquad B_r=2p^{r-1}T\pmod{p^r},\qquad
 \boxed{\ A_s+B_s=-p^2 A_r B_r=p^2 A_r^2\ne0\pmod{p^s}.\ }           \tag{14}
\]
末式用 \(H_{c,s}=(y_{a,s}y_{b,s})^{-1}\) 及 (13)。\(A_r,B_r\) 可取任意整数代表，因为两者的赋值均为 \(r-1\)，乘 \(p^2\) 后结果与代表无关。这样在等式两侧都已去掉中央余因子的素。在 \(H=3\) 时，式 (14) 把两组原侧素的第五层之和精确写成这两组素各自第二层之积。

还可给出 \(A_t,B_t\) 全部高位的比值。选择相容的 \(\xi_{t+1}^p=\xi_t\)，有 \(N_{F_{t+1}/F_t}\pi_{t+1}=\pi_t\)。对 \(K_\lambda\) 的任一 \(x\in U_2=1+\lambda^2\mathcal O\)，在 \(F_{t,p}\) 用 \(\pi_t\) 的当地 Artin 作用于 \(x^{E_t}\) 的 \(p^t\) 次根，其中 \(E_t=\sum c_{u,t}\delta_u\)。以 \(\xi_t\) 为底的乘子指数在相邻层相容。这由当地互反的范数相容性及 \(x^{E_{t+1}-E_t}\in K_\lambda^{\times p^t}\) 得出。因此得到连续同态 \(L:U_2\to\mathbf Z_p\)。连续性也可逐层看出，各映射经由有限的当地幂类群。全局乘积公式给 \(A_t=L(y_a)\bmod p^t,\ B_t=L(y_b)\bmod p^t\)，这里无需更高层在 \(p\) 处不分歧，使用的是当地 Artin 元。

令 \(\omega\) 为 Teichmüller 特征，\(E_\omega=e^{-1}\sum\omega(u)^{-1}\delta_u,\ \tau=E_\omega\zeta\)。有 \(\tau=\lambda\bmod\lambda^2\)，且 \(\tau\) 张成 \(K_\lambda\) 的权一直线：该局部扩张的正规基给每个 \(\Delta\) 特征恰一次。由于 \(E_t\) 是 \(E_\omega\) 模 \(p^t\) 的代表，\(L\) 经由对数的权一分量分解。连续同态在对数格上为 \(\mathbf Z_p\) 线性，于是存在 \(C\in\mathbf Q_p\)，对所有 \(x\in U_2\) 有 \(L(x)=C(E_\omega\log x)/\tau\)。在 \(x=1+\lambda^p\) 上，第 1 层的 Artin–Schreier 计算给 \(L(x)=1\bmod p\)，而 \((E_\omega\log x)/(p\tau)=-1\bmod p\)。后式利用投影保留 \(\lambda^p\) 的首项，且商在 \(\mathbf Q_p\)。故 \(pC=-1\bmod p\)。

写 \(F(Z)=\sum_{n\ge1,\ p\nmid n}\omega(n)Z^n/n\)，此级数在 \(p\mathbf Z_p\) 收敛。由 \(E_\omega\zeta^n=\omega(n)\tau\) 以及第 5 节 \(\log y_D\) 的展开，得到
\[
 \begin{split}
   A_\infty&=C_p F(-c/a),\qquad B_\infty=C_p F(-c/b),\\
   C_p&=-2C\Big(\sum_{u\in\Delta}c_u\omega(u)\Big)/p,\qquad
                               p^2 C_p=2\bmod p .                    \tag{15}
 \end{split}
\]
这里 \(A_\infty,B_\infty\) 是相容有限和的逆极限。\(C_p\) 只依赖 \(p\)、单位根及第 1 节统一选定的整数投影。因为 \(F(Z)=Z+O(Z^2)\)，两数都非零；其比值在 (15) 中完全由原坐标决定。复算另在 \(64\) 组输入中分别乘回两端的第一层共轭范数积，验证比值的七位模 \(p\) 数字。[整环乘积检验](verify_three_descended_classes.py)

对假想的原整数解，这个比值必在 \(\overline{\mathbf Q}\) 之外。证明如下。两个有限集合 \(\{\log\delta y_a\}_{\delta\in\Delta}\) 与 \(\{\log\delta y_b\}_{\delta\in\Delta}\) 的有理张成空间无交。若有混合有理关系，清分母后指数化。所有元素在 \(U_2\)，得两组乘积互为逆。两组的全局素支撑不交，所以这两个乘积分别是全局单位。各 \(y_D\) 与其复共轭互为逆：\(p\) 次幂有此性质，唯一主根的规范消掉 \(\mu_p\) 因子。因 \(K/\mathbf Q\) 阿贝尔，各乘积的所有复共轭值绝对值均为一。Kronecker 定理使它们成为单位根，属于 \(U_2\) 的单位根只有一。故两个有理关系分开成立。从两组对数各取一个有理基，合并仍然独立。Brumer 的 \(p\) 进对数定理将这组独立性提升到代数数系数。\(E_\omega\) 的系数为代数数，而两侧的投影均非零，故二者的比值超越。由 (15) 即为所称结论。这个结论排除能用固定代数系数使两侧全塔之和恒为零的分支；实际有理素上的符号本身随层而变，尚无原整数强迫这种关系的证明。[Brumer 的原定理](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)
