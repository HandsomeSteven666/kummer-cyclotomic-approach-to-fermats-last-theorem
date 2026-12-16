# 费马商曲线的第四层下降与原三组理想

2026-11-24，第三次独立攻击。设 \(p\ge7\) 为素数，\(K=\mathbb Q(\zeta)\)，\(\lambda=1-\zeta\)。以下对商曲线的一族 Jacobian 证明同一个全局必要条件。若 \(P\) 是原有理费马点的商曲线像，\(D=[P-\infty]\)，\(P_1=[(0,0)-\infty]\)，则
\[
                   D-kP_1\in\lambda^4J(K)
                    \quad\text{对唯一 }k\in\mathbb F_p .
                    \tag{A}
\]
关键是第四层在其扭点域上有一条由**三组原线性因子**组成的立方权重坐标。它的常数修正、除子和降回 \(K\) 的条件都可算清。以下也给出两项检测限制。低阶 Cassels–Tate 配对所需的若干对偶权重为空。最小非零费马商底数处，低于该素的剩余次数的下降对有理点自动局部为零。第四层同余 (A) 尚不确定全局非尖点集。

## 1. 约定与文献输入

令 \(\mathcal F:r^p+s^p=1\)，取正整数 \(a_0,b_0\) 满足 \(a_0+b_0<p\)，用 \(C,J\) 表示
\[
 C:\ w^p=t^{a_0}(1-t)^{b_0},\qquad
 (r,s)\longmapsto(t,w)=(r^p,r^{a_0}s^{b_0}),\qquad J=\operatorname{Jac}(C).
\]
总取光滑射影模型。对 \(a_0=b_0=1\) 即本轮指定的曲线。三个全分歧点的 Riemann–Hurwitz 公式给 \(g(C)=(p-1)/2\)。记 \(\alpha:(t,w)\mapsto(t,\zeta w)\)，用同名自同态表示其在 \(J\) 上的作用，\(\lambda=1-\alpha\)。相对次数为 \(p\) 的 \(\mathcal F/C\) 的甲板元可取
\[
        \tau:(r,s)\mapsto(\zeta^{b_0}r,\zeta^{-a_0}s).
\]
这支覆盖无分歧。例如在 \(r=0\)、\(s=0\) 或无穷远，相关指数分别是 \(a_0,b_0,a_0+b_0\)，均不被 \(p\) 整除，因而没有固定点。CM 自同态环包含 \(\mathbb Z[\zeta]\)，在 \(p\) 的 Tate 模为秩一的 \(O=\mathbb Z_p[\zeta]\) 模。事实上 \(T_pJ\) 无挠，\(\mathbb Q_p\) 秩等于 \([\mathbb Q_p(\zeta):\mathbb Q_p]\)。Rosati 对合送 \(\alpha\) 至 \(\alpha^{-1}\)，故 \(\widehat\lambda\) 与 \(\lambda\) 相伴。每个 \(J[\lambda^n]\) 有 \(p^n\) 个点，\(n\le p-1\) 时被 \(p\) 消去。

以下外部输入用于指定层次，无须 BSD、Sha 有限性或 Vandiver 假设。

- Greenberg 给 \(J[\lambda^3]\subset J(K)\)。Kurihara 命题 4.1 给 \(J(K)[p^\infty]=J[\lambda^3]\)，推论 3.8 给 \(\operatorname{Cl}(K)\{p\}^{(p-3)}=0\)。其论文中的模型把 \(1-t\) 的指数归为 1。取 \(b_0\) 的模 \(p\) 逆元对 \(w\) 作幂并除去 \(t,1-t\) 的整数幂即可达到该模型，\(\lambda\) 只改变一个单位因子。McCallum–Tzermias（以下简称 MT）式 (2.2) 识别 \(J[\lambda^4]\) 的域为 \(L=K(\eta_{p-3}^{1/p})\)，其中 \(\eta_{p-3}\) 是圆分单位的 \(p-3\) 权重生成元。该域因 Kurihara 的扭点结论确为次数 \(p\)。[Greenberg 原文](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf) · [Kurihara 原文](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf) · [MT 第 2 节](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf)
- MT 的 \(\langle,\rangle_n\) 是 \(\operatorname{Sel}^{(\lambda^n)}(J/K)\times \operatorname{Sel}^{(\widehat\lambda)}(J/K)\) 上由 Sha 限制配对拉回的配对。真正全局点的 Kummer 类在左核。MT 定理 1.4 的非零构造假设 \(p\ge19\) 正则、\(p\equiv3\bmod4\)、约化为 tame 或 wild non-split，另有式 (1.7) 的非消失。其命题 2.3 使用特定范数的单位证人和不分歧提升；它不能给任意假想费马点一个非零配对。将证人只构造为元素范数或只求出 Sha 的非零元也不足够。[MT 定理 1.4、命题 2.1–2.3](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf)

## 2. 同一费马曲线上的四层函数

置 \(z=-s/r\)，对 \(j=1,2,3\) 记
\[
 f_j(X)=\prod_{i=1}^{p-1}(1-\zeta^iX)^{i^j},\quad S_j=\sum_{i=1}^{p-1}i^j,
 \quad \mathcal E=f_2(1).
\]
加法括号 \([\,]\) 表示函数域、数域或局部域中的模 \(p\) 次幂类。凡在函数域使用既约指数，均可用任意整数代表。由此前的线性与平方尖点恒等式，
\[
 [f_1(r)]=-[f_1(s)]=[f_1(z)]\ne0\text{（几何上）},\qquad
 [f_2(r)]+[f_2(s)]+[f_2(z)]=[\mathcal E].
 \tag{1}
\]
线性恒等式及几何非零性来自原显式 Heisenberg 根式。第三个线性恒等式也可在 \((1/r,z)\) 上应用线性根式，再用 \([f_1(1/r)]=-[f_1(r)]\)。平方恒等式使用已有三组根函数，保留实际常数 \(\mathcal E\)。[线性恒等式与非零性](EXPLICIT_THIRD_NILPOTENT_COVER_AND_TWISTS.md#1-三个实际根方程) · [平方恒等式与常数](THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md#1-把第三组根真正写回前两组)

三个原函数的旁路因子满足 \(1-r^p=s^p,\ 1-s^p=r^p,\ 1-z^p=r^{-p}\)。因此重标下标，写 \(x=r,s,z\)，就有
\[
\begin{aligned}
[f_1(\zeta^h x)]-[f_1(x)]&=0,\\
[f_2(\zeta^h x)]-[f_2(x)]&=-2h[f_1(x)],\\
[f_3(\zeta^h x)]-[f_3(x)]&=-3h[f_2(x)]+3h^2[f_1(x)].
\end{aligned}                                                     \tag{2}
\]
这是 \((i-h)^j-i^j\) 的二项式展开。常数项乘上 \(\prod_i(1-\zeta^i x)=1-x^p\) 的类，因此消失。

定义分属三层的三个坐标
\[
\begin{aligned}
 W_1&=f_1(r),\\
 W_2&=f_2(r)^{a_0}/f_2(s)^{b_0},\\
 W_3&=f_3(r)^{\,1/b_0} f_3(s)^{-1/a_0} f_3(z)^{-1/(a_0+b_0)} .
\end{aligned}                                                        \tag{3}
\]
指数在最后一行先取模 \(p\)，再取整数代表。原三个坐标在 \(\tau\) 下的相位位移依次为 \(h_x=b_0,-a_0,-(a_0+b_0)\)。式 (1)–(2) 给
\[
 (\tau-1)[W_1]=(\tau-1)[W_2]=0,\qquad
                     (\tau-1)[W_3]=-3[\mathcal E].                 \tag{4}
\]
最后一式中 \(3\sum_x h_x[f_1(x)]=0\) 恰由三条线性恒等式消掉。常数 \(\mathcal E\) 是 \(\prod_i(1-\zeta^i)^{i^2}\)。因 \(p\mid S_2\)，除去 \(\lambda^{S_2}\) 后它是一个圆分单位，模 \(p\) 幂类为 \((p-1)e_{-2}[1-\zeta]\)，\(e_k\) 为权重 \(k\bmod p-1\) 的幂等元。圆分单位由 \((1-\zeta^i)/(1-\zeta)\) 和根单位生成，故这一非平凡偶权重的圆分单位像由 \([\mathcal E]\) 张成。由 MT 的域公式及 Kurihara 的扭点结论，这个生成元非零，且
\[
                          L=K(\mathcal E^{1/p}).                    \tag{5}
\]
这也认证了旧三阶稿中常数 \(\mathcal E\) 在全部 \(p\ge7\) 都张成该全局单位线。若 \(p\mid\mathrm{num}(B_{p-3})\)，旧稿的局部截断对数使该单位在 \(p\) 处可开根。因此此时真实全局单位线不能靠在 \(p\) 上代值来确定。[全局与局部单位线](THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md#8-不规则边界中的真实三阶单位16843-的辅助检测)

**四层覆盖定理。** 令 \(X_n=C\times_{J,\lambda^n}J\)，其中 \(C\to J\) 以 \(\infty\) 为基点。沿自然投影将 \(X_1\) 认作 \(\mathcal F\)。在 \(K\) 上，\(X_2,X_3\) 的函数域分别是 \(K(\mathcal F)(W_1^{1/p})\) 和 \(K(\mathcal F)(W_1^{1/p},W_2^{1/p})\)。在 \(L\) 上，\(X_4\) 的函数域是
\[
                        L(\mathcal F)(W_1^{1/p},W_2^{1/p},W_3^{1/p}).
                        \tag{6}
\]
取函数字段等价时，以无穷远尖点的分裂纤维确定常数扭曲。

**证明。** 先认出 \(X_1\)。\(\operatorname{div}(t)=p((0,0)-\infty)\)，其根式为 \(r\)。\(\ker\lambda\) 由 \(P_1\) 生成，因为这个除子类非零且有阶 \(p\)；度数一的函数不能把两个点联成主除子。故几何覆盖为 \(\mathcal F/C\)。在 \(\infty\) 两个覆盖都分裂，\(X_1\) 的纤维是 \(\ker\lambda(K)\)，而 \(\mathcal F\) 的无穷远是 \(s/r=-\zeta^i\) 的 \(K\) 点。因此常数扭曲平凡。

在费马坐标上提升 \(\alpha\) 为 \((r,s)\mapsto(\zeta^u r,\zeta^v s)\)，取 \(a_0u+b_0v=1\bmod p\)。在几何函数域中，式 (2) 给
\[
\begin{split}
(\alpha-1)[W_1]&=0,\qquad
(\alpha-1)[W_2]=-2[W_1],\\
(\alpha-1)[W_3]&\equiv
   -\frac{3}{a_0b_0(a_0+b_0)}[W_2]\pmod{\langle[W_1]\rangle}.
\end{split}                                                         \tag{7}
\]
例如第三行中代入 \([f_2(z)]=-[f_2(r)]-[f_2(s)]\) 后，线性系数来自
\(u/b_0+(v-u)/(a_0+b_0)=1/(b_0(a_0+b_0))\) 及
\(-v/a_0+(v-u)/(a_0+b_0)=-1/(a_0(a_0+b_0))\)。
因此逐级独立。各 \(f_j(x)\) 的零点是重数 \(p i^j\) 的尖点，极点的重数为 \(S_j\) 的倍数，\(p\mid S_j\)，所以这些开根在几何上无分歧。

在给定底域上，由 (4)–(5) 得到的根式扩张在 \(C\) 上 Galois。其在 \(\mathcal F\) 上的核 \(H\) 为初等阿贝尔 \(p\) 群，\(\tau\) 对 Kummer 类作用平凡，故 \(H\) 居中，且整个群 \(G\) 阿贝尔。还须核对 \(G\) 的指数。圆分自同构 \(\sigma_d:\zeta\mapsto\zeta^d\) 固定 \(r,s,z\)，在第 \(j\) 个根式上作用为 \(d^{-j}\)。在相应的 Kummer 对偶线上作用为 \(d^{j+1}\)。在 \(G/H=\langle\tau\rangle\) 上作用为 \(d\)。乘 \(p\) 给从 \(G/H\) 到 \(H\) 的等变同态，后者只有权重 \(2,3,4\) 的所用部分，均非 \(1\)。因而同态为零，\(G\) 的指数为 \(p\)。在 \(L\) 上同样可用这项论证，因为 \(L/\mathbb Q\) 正规且这些自同构保持根式空间。

在几何 \(C\) 上，无分歧的 \(\mu_p\) 字符以 \(\operatorname{div}(f)/p\) 识别为 \(J[p]\)。由 Abel–Jacobi 的 \(\operatorname{Pic}^0\) 同构及对偶同源，\(X_n\) 的字符空间正是 \(J[\widehat\lambda^n]=J[\lambda^n]\)（\(n\le4\)）。上面构造的空间在 \(\mathcal F\) 上给 (7) 的 \(n-1\) 层，在 \(C\) 上多出由 \(t\) 张成的一层。于是全空间被 \((\alpha-1)^n\) 消去，维数为 \(n\)，与 \(J[\lambda^n]\) 相等。这也证明了几何连通性。

为下降到所述常数域，取无穷远点 \(r^{-1}=0,\ s/r=-1\)，因此 \(z=1\)。对 \(f_j(r), f_j(s)\) 的首项，\(p\mid S_j\) 且 \(p\mid\sum_i i^{j+1}\)，故其首项系数是 \(p\) 次幂。第三层坐标的 \(f_3(z)\) 在这里取 \(f_3(1)\)。它是伪单位，权重 \(-3=p-4\)，而该奇类群分量由 Herbrand 和 \(B_4=-1/30\) 消失（\(p\ge7\)），单位的这一奇权重也为零。因此 \(f_3(1)\) 是 \(K\) 中的 \(p\) 次幂。根式盖及 Jacobian 拉回盖均在这个基尖点分裂。几何同一的无分歧 Kummer 类相差常数，比较在有理尖点的正规首项即可消掉那些常数。证毕。

## 3. 保留原重数并降回固定底域

写原假想本原整数点为 \(A^p+B^p+C_0^p=0\)，令 \(r=-B/A,\ s=-C_0/A,\ z=-C_0/B\)。若在第二情形，固定 \(p\mid C_0\)。按[共同范数证人稿](SECOND_CASE_JOINT_NORM_CORRECTIONS_ATTACK.md)的 \(I_{g,i}\) 记整根理想。第一情形三个组都直接用 \((X+\zeta^i Y)=I_{g,i}^p\)。第二情形 \(r\) 的中央组用 \(((A+\zeta^i B)/(1-\zeta^i))=I_{0,i}^p\)，两侧仍直接取根。用加法除子，重新写三组的真实赋值等式为
\[
\begin{aligned}
 \tfrac1p\operatorname{div} f_j(r)&=\sum_i i^j I_{0,i}
       +\epsilon(S_j/p)(\lambda)-(S_j/p)\operatorname{div}A,\\
 \tfrac1p\operatorname{div} f_j(s)&=\sum_i i^j I_{A,i}-(S_j/p)\operatorname{div}A,\\
 \tfrac1p\operatorname{div} f_j(z)&=\sum_i i^j I_{B,i}-(S_j/p)\operatorname{div}B,
\end{aligned}                                                        \tag{8}
\]
其中第一情形 \(\epsilon=0\)，第二情形 \(\epsilon=1\)。\(I_{0,i},I_{A,i},I_{B,i}\) 各用原相位 \(i\) 的除子，未作相对范数，也未以无重数的素集合代替。第一情形的组名 \(0\) 指 \((A,B)\)。若在 \(j\) 阶类上写 \(e_{-j}\)，因模 \(p\) 系数为 \(i^j\)，(8) 的普通类读作 \((p-1)e_{-j}[I_{g,1}]\)，其中 \(\partial[f]=[\operatorname{div}(f)/p]\) 是伪单位正合列的映射，目标是 \(A_K[p]\) 本身，\(A_K=\operatorname{Cl}(K)\{p\}\)。

素于 \(p\) 的赋值和分母的贡献在 (8) 中都显式出现。中央在 \(p\) 上的主除子虽然在 \(\partial\) 的值中消失，元素层却仍有固定因子 \(f_j(1)\)。它对于 \(j=2\) 正是 \(\mathcal E\)，不能因 \((\lambda)\) 为主而略去。对 \(j=1,3\)，对应奇权重分别是 \(-1,-3\)，由 \(B_2=1/6,B_4=-1/30\) 及 Herbrand，其类群分量均为零，且两权重不同于 \(1\)，其单位模 \(p\) 部分也为零。因此原三个组的 \(f_1,f_3\) 在 \(K\) 中都是 \(p\) 次幂。对 \(j=2\)，Kurihara 给 \(A_K^{(-2)}=0\)，单位部分恰为一维（Dirichlet 单位表示），由 (5) 即为 \(\langle[\mathcal E]\rangle\)。

于是实际点在 \(K\) 上有第二层提升，在 \(L\) 上同时有第四层提升。同一个原费马点上，每个 \(a_0,b_0\) 都得到此约束。另可用 \((a_0,b_0)=(1,1),(1,2)\) 的 \(W_2\) 同时读出 \(f_2(r),f_2(s)\) 两个值，系数矩阵行列式为 \(-1\)，仍须以 (1) 补入第三组的固定常数。这无须断言任何一个组的单位类为零，且不把圆分域扩张中的消失当成 \(K\) 中的主化。

**降回 \(K\) 并去掉扭点。** 令 \(M_n=J[\lambda^n]\)。对 \(p\ge7\) 有
\[
                            K(M_5)=K(M_4)=L .                      \tag{9}
\]
为证此式，取 \(O\) 的纯权重一参数 \(\varpi\) 满足 \(\varpi^{p-1}=-p\) 且 \(\varpi/\lambda\equiv1\bmod\lambda\)。这由 Hensel 引理取得，且 \(\sigma_d\varpi=\omega(d)\varpi\)。它只在 \(p\) 进模及其有限商上使用。设 \(\rho:G_K\to O^\times\) 为秩一 Tate 模的作用。Greenberg 给 \(\rho\equiv1\bmod\lambda^3\)，故模 \(\lambda^5\) 写成 \(1+u_3\varpi^3+u_4\varpi^4\)，\(u_i\in\mathbb F_p\) 取 Teichmüller 代表。极化的 Weil 配对与 Rosati 对合给 \(\rho\,\overline\rho=\chi_{\rm cyc}\)。因 \(K\) 含 \(\mu_p\)，右侧在这一截断为 1（\(p\ge7\) 时 \(p\in(\lambda^6)\)）。左侧为 \(1+2u_4\varpi^4\)，故 \(u_4=0\)，证 (9)。

由第四层提升，\(\delta_{\lambda^4}(D)\) 在 \(L\) 限制为零，故由 inflation–restriction 落在
\[
H^1(\operatorname{Gal}(L/K),M_4)
                      \simeq M_4/M_1 .                            \tag{10}
\]
取生成元 \(g\)，其 \(g-1\) 是 \(\lambda^3\) 乘单位，故像为 \(M_1\)，且 \((g-1)^2=0\)。循环范数 \(p+\binom p2(g-1)=0\) 于 \(M_4\)。这证明 (10) 的群同构。若考虑 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 权重，右端还须扭 \(\omega^{-3}\)，因为 \(\operatorname{Gal}(L/K)\) 的生成线有权重 \(3\)，而 (10) 按生成元评价 1-余循环。\(M_i/M_{i-1}\) 的权重为 \(1-i\)，可由 \(\varpi^{i-1}\) 送到有理的 \(M_1\) 检查。因此 (10) 的三个权重为 \(-4,-5,-6\)。

将 Kummer 映射改用 \(\varpi^4\) 可使具体分量纯化。这与 \(\lambda^4\) 的 Kummer 映射只差一个 \(O^\times\) 因子，具有同样的核与限制核。对有理点 \(D\)，其 \(\delta_{\varpi^4}\) 的权重为 \(-4\)：作用 \(\sigma_d\) 于一个 \(\varpi^4\) 原像，相当于先对 \(D\) 乘 \(\omega(d)^{-4}\) 再取原像。故只需处理 (10) 的唯一一条 \(-4\) 线。由 (9) 可取 \(P_5\in M_5(L)\) 使 \(\varpi^4 P_5=P_1\)。\(gP_5-P_5\) 在 \(M_2/M_1\) 上非零，因为 \(g-1\) 的 \(\lambda\) 赋值恰为 3。因此 \(\delta_{\varpi^4}(P_1)\) 张成这条线。比较 \(D\) 与它，得 (A)，而非零性给 \(k\) 的唯一性。这里的同余是 \(J(K)\) 中实际的 \(\lambda^4\) 可除性，经由 Kummer 正合列所得，不只在 \(p\) 进完备化成立。

对由 (A) 消去已知扭点后的类，第五层若还有首个 Kummer 坐标，其权重为 \(-4\)，可把代表选在 \(p\) 进 Mordell–Weil 模的对应权重上。至少在 \(p\ge11\) 时，Kurihara 命题 3.7 与 \(K_8(\mathbb Z)=0\) 消掉 \(A_K^{(-4)}\)，故该坐标仍只能是单位类。这里未得到该第五层的显式函数或该单位的消失。第四层的 \(kP_1\) 是已知扭点的 Kummer 类，在 Sha 上已经为零，对任何合法级别的 Cassels–Tate 配对都没有贡献。[第五层权重所用的 \(K_8\) 结论](https://arxiv.org/abs/1910.11598)

## 4. 三组原线性因素的几何上限

这一步检查继续增加同类尖点乘积是否能给第五层一个新坐标。以下在 \(\overline K(\mathcal F)^\times/\overline K(\mathcal F)^{\times p}\) 中计算。记 \(M_x\) 为 \(1-\zeta^i x\) 的类生成的空间（\(x=r,s,z\)）。令 \(\gamma_x\) 在相应单坐标上作 \(x\mapsto\zeta x\)。\(M_x\) 是一个循环 \(\mathbb F_p[\gamma_x]\) 模，范数消掉其生成元 \([1-x]\)，因为 \(1-x^p\) 是 \(p\) 次幂。\((\gamma_x-1)^{p-2}[1-x]=-[f_1(x)]\) 由展开 \(\binom{p-2}{i}\equiv(-1)^i(i+1)\) 得出。式 (1) 确保这项非零，所以 \(M_x\) 的长度恰为 \(p-1\)。其 \(\ker(\gamma_x-1)^m\) 对 \(1\le m\le3\) 由 \(f_1(x),\ldots,f_m(x)\) 的类张成，可由 (2) 的非零次对角项检验。

记 \(\gamma_r=(\zeta r,s)\)、\(\gamma_s=(r,\zeta s)\) 在整个曲线上的作用。若 \(u_r+u_s+u_z=0\)，其中 \(u_x\in M_x\)，施加 \((\gamma_r-1)(\gamma_s-1)\) 消掉 \(r,s\) 两组，迫使 \(u_z\in\ker(\gamma_z-1)^2\)（两项在 \(z\) 上为相反位移）。分别改用 \((\gamma_r-1)(\gamma_r\gamma_s-1)\) 和 \((\gamma_s-1)(\gamma_r\gamma_s-1)\)，对另两项得到同样限制。于是任何三组关系已在一、二次权重中。再分别作两条位移，得到二次权重只有 \(f_2(r)+f_2(s)+f_2(z)=0\) 这一关系，低一层则是 (1) 的两条关系。

现在若 \(u_r+u_s+u_z\) 被 \(\tau\) 固定，把上段用于 \((\tau-1)u_x\)。因三个位移均非零，每个 \(u_x\) 必落在 \(\ker(\gamma_x-1)^3\)。在立方阶，式 (2) 及唯一的平方关系要求三个立方系数乘相应位移后相等，这给 (3) 的 \(W_3\)。减掉这一项，在平方阶须消去一条线性读值，得到唯一一条独立的 \(W_2\)；线性阶只有 \(W_1\)。因此
\[
                 (M_r+M_s+M_z)^{\langle\tau\rangle}
                                  =\langle[W_1],[W_2],[W_3]\rangle .
                                  \tag{11}
\]
该上限针对三个原线性因子的乘积和几何不变 Kummer 类。即便先转到使第五层扭点有理的常数域，再增加这三族的指数，也不会产生第五层独立的几何坐标。新的函数必须用到这部分尖点乘积空间之外的数据。

## 5. 第一个全局提升项与合法对偶类

设 \(S\) 为 \(K\) 的唯一 \(p\) 上素，\(G_{K,S}\) 表示允许在 \(S\) 分歧的 Galois 群。\(J\) 在 \(p\) 外有好约化，因而全局点的这些 Kummer 类在 \(p\) 外不分歧。由 \(J[\lambda]\simeq\mu_p\) 于 \(K\)，首层可取伪单位。若考虑指定 \(\Delta\) 权重，\(J[\lambda]\) 的生成元 \(P_1\) 是有理的，这一识别加上一个 \(\omega\) 扭曲。好的约化处，\(\lambda\) 的 Kummer 局部像正是不分歧子群。\(p\) 上必须另外检查 Faddeev 的像，不能只要求赋值整除。

各层使用普通的同源下降正合列
\[
0\longrightarrow J(K)/\lambda^nJ(K)
 \xrightarrow{\delta_{\lambda^n}}\operatorname{Sel}^{(\lambda^n)}(J/K)
 \longrightarrow \Sha(J/K)[\lambda^n]\longrightarrow0 .
\]
这条正合列无须 Sha 有限。\(\operatorname{Sel}^{(\lambda^n)}\) 中的一个类只有在所有地方满足局部 Kummer 条件时才可进入下述配对。

**第一个非恒定扭点模的连接映射。** 对
\[
0\longrightarrow M_1\longrightarrow M_4\xrightarrow{\lambda} M_3\longrightarrow0
\]
取基 \(\lambda P_i=P_{i-1}\)。\(G_{K,S}\) 固定 \(M_3\)，并按
\(gP_4=P_4+\chi_{\mathcal E}(g)P_1\) 作用。这是选定非零比例后的 \(\mathcal E\) Kummer 特征。用线性截面 \(P_i\mapsto P_{i+1}\) 算连接余循环，所得修正是
\[
            a\ \longmapsto\ \chi_{\mathcal E}\cup(\lambda^2_*a)
             \quad\text{于 }H^2(G_{K,S},M_1),                     \tag{12}
\]
两因子以 \(P_1\) 作 \(\mathbb F_p\) 坐标。确切地，\((g,h)\) 项只从 \(a(h)\) 的 \(P_3\) 坐标产生，其系数乘 \(\chi_{\mathcal E}(g)\)。这就是不分歧提升前需检验的一个全局项。对原 \(D\)，\(\lambda^2_*\delta_{\lambda^3}(D)=\delta_\lambda(D)=0\)。若先取 \(\lambda^2 R=D\)，这一坐标为 \(\delta_\lambda(R)\)，由 (3)、(6)、(8) 在 \(\langle[\mathcal E]\rangle\) 上，换选 \(R\) 也不改变，因为 \(J[\lambda^2](K)\subset\lambda J(K)\)。因此 (12) 为 \(\chi_{\mathcal E}\) 与自身标量倍的杯积，奇 \(p\) 下仍为零。这只消去连接映射，局部 Selmer 条件与 MT 配对公式中的范数和单位项须分别满足。[MT 引理 2.2 与命题 2.3](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf)

**对偶权重为空的判据。** 对 \(J(\mathbb Q)\) 中的 \(D_0\)，假设 \(D_0\in\lambda^m J(K)\)。在 \(p\) 进 Mordell–Weil 模取 \(\varpi^m R=D_0\)，可用 \(\Delta\) 幂等元选 \(R\) 为纯权重 \(-m\)，因为 \(\varpi^m\) 权重为 \(m\)。这里 \(J(K)/\lambda^n J(K)\) 与其完备化的同名商相同，使用完备化不会增加可作为全局类的像。于是 \(\delta_{\varpi^n}(R)\) 的权重为 \(-m-n\)。形式上，定义 \(\delta_{\varpi^n}=(\lambda/\varpi)^n\delta_{\lambda^n}\) 于有限扭点模，立刻得到
\[
\sigma_d\delta_{\varpi^n}(R)=
       \omega(d)^{-n}\delta_{\varpi^n}(\sigma_dR).
\]
Cassels–Tate 配对在自然 \(\Delta\) 作用下等变，\(\mathbb Q/\mathbb Z\) 上作用平凡。把 Selmer 类送往 Sha 用的是 \(M_n\hookrightarrow J\)，与单位规范的选择相容。故这个源权重只可能与 \(H^1(K,M_1)\) 中权重 \(m+n\) 配对，即以 Kummer 根式表示时的 \(k=m+n+1\bmod p-1\)。以 \(\widehat\lambda\) 或 \(\lambda\) 表示对偶首层都使用同一核 \(M_1\) 和同一局部像。

Faddeev 的局部像（MT 命题 4.1 的证明）在所有约化型上都没有 \(2\le k<(p-1)/2\) 的分量。如果 \(k\) 是该范围内的偶数，且 \(p\nmid\mathrm{num}(B_k)\)，则这一权重的全局对偶 Selmer 类也为零。它在 \(p\) 处因局部像为零而可开根，\(p\) 外因好约化而不分歧。故它来自处处不分歧 Kummer 类，权重 \(k\) 对应普通类群的 \(1-k\) 权重对偶。Herbrand 与 \(B_k\ne0\bmod p\) 给 \(A_K^{(1-k)}=0\)。这一论证用实际合法对偶空间，没有用局部形式符号代替属于 Selmer 群的类。[MT 第 4 节](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf) · [Herbrand 与反射](https://math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

在 MT 的 \(n=3\) 配对中，原 \(D\) 取 \(m=0\)，需要 \(k=4\)；先除以 \(\lambda^2\) 取 \(m=2\)，需要 \(k=6\)；用 (A) 去掉扭点再除以 \(\lambda^4\)，取 \(m=4\)，需要 \(k=8\)。这三条对偶线分别在 \(p\ge11,17,19\) 时为空。因此在这些指数范围内，MT 第三层配对对对应的整个源权重均为零，即使换成候选 Selmer 类，也无法从此处取得非零值。更高配对阶数及其他对偶级别仍需分别验算。

## 6. 最小非零费马商处的低阶局部检测

**定理。** 取任意 \(\ell\ne p\) 的有理素，\(v\mid\ell\) 为 \(K\) 的素，令 \(d=\operatorname{ord}_p(\ell)\)。若 \(1\le n<d\)，则
\[
          J(\mathbb Q_\ell)\ \subseteq\ \lambda^n J(K_v).
          \tag{13}
\]
此处使用任一第 1 节的商曲线。条件与 \(q_p(\ell)\) 的值无关。

**证明。** \(K_v/\mathbb Q_\ell\) 不分歧，次数 \(d\)。在最大不分歧域上取算术 Frobenius \(F\)。因好约化且同源的次数是 \(\ell\) 的单位，对 \(D\in J(\mathbb Q_\ell)\) 可找到同在不分歧域的原像 \(Q\)，使 \(\lambda^n Q=D\)。也可先在代数闭剩余域取原像，再用同源的 étale 性提升。\(M_n\) 被 \(p\) 消去。\(F\) 在 \(M_i/M_{i-1}\) 上作用为 \(\ell^{1-i}\)，因为 \(\lambda^{i-1}\) 把该商送到有理的 \(M_1\)，而 \(F\lambda=u\lambda\)、\(u\equiv\ell\bmod\lambda\) 为单位。\(n<d\) 时这 \(n\) 个特征值互异，故 \(F^d=1\) 于 \(M_n\)。令 \(x=(F^d-1)Q\in M_n\)，它读出不分歧 Kummer 类。由 \(FQ-u^{-n}Q\in M_n\) 得 \(Fx=u^{-n}x\)，因为 \(F^d\) 在同源系数上平凡。若 \(x\ne0\)，取其所在最小 \(M_i\)，则 \(\ell^{1-i}=\ell^{-n}\bmod p\)，迫使 \(d\mid n+1-i\)，与 \(1\le n+1-i\le n<d\) 矛盾。故 \(x=0\)，证 (13)。

取 \(\ell=\ell_p\)，有 \(\ell_p^d\ge p+1\)，故 \(d\ge\log(p+1)/\log\ell_p\)。结合 \(\ell_p<(\log p)^2\)，当前素数上能够产生非平凡局部下降的级别下界随 \(p\) 增长，至少为 \(\log(p+1)/(2\log\log p)\)。对任意固定 \(n\)，充分大的 \(p\) 下 (13) 在 \(\ell_p\) 上已经对所有有理局部点成立。检测在此处失效的原因是 Frobenius 权重，连用多个这类商曲线也一样。这并不排除全局 Selmer 条件或其它素数上的约束。本结论和上一轮的最小底数筛兼容，因那里读的是原线性理想的不同圆分权重。[最小底数筛第 4 节](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md#4-在最小非零底数读取同一组三个整数)

## 7. 与固定类群深位、严格下降和全局点集的接口

1. **固定底域类及坏素。** 式 (8) 直接读到实际 \(A_K[p]\) 坐标，因而形式上也保留 \(A_K[p]\cap pA_K\) 中同权重的类。现已识别的三层根式只读 \(-1,-2,-3\)，这些类群分量在所用范围内已经由已证明的部分定理消失。留下的是偶权重 \(-2\) 的实单位及它的固定修正，这里识别成扭点线。其余原类、深单位，以及第一轮 (7)–(8) 的指定共用主除子与角分量没有得到这些投影的控制。
2. **高阶字符。** \(\lambda^{p-1}\) 与 \(p\) 相伴。若想借扭点模的常值商承载普通 \(\mathbb Z/p^u\)-值 Artin 字符，单就指数而言必须有 \(n\ge(u-1)(p-1)+1\)。即使升到这个阶，因 \(K(M_4)\ne K\)，存在 \(g\) 使 \(\rho(g)-1\) 恰有 \(\lambda\) 赋值 \(3\)。所有这样的差都在 \((\lambda^3)\)，所以每个 \(M_n\) 的常值商恰是 \(O/(\lambda^{\min(n,3)})\)，仍被 \(p\) 消去。这条限制针对从单个扭点模直接取常值坐标。它不适用于任意非平凡系数的共同提升、条带商或算术配对。
3. **严格下降与点集。** (A) 是原 Jacobian 中的全局必要条件，等价于原点落在 \(p\) 个已按有理扭点平移的第四层纤维之一。反向追溯原点在这些商曲线上是精确的。若 \(P=(t,w)\in C(\mathbb Q)\) 且 \(t\ne0,1,\infty\)，在每个有理素处，\(t,1-t\) 的非零赋值或只有一项为正，或两项为同一负值。分别除以 \(a_0,b_0,a_0+b_0\bmod p\)，得到两者的全部赋值均为 \(p\) 倍数。因 \(p\) 奇，\(t=r^p,\ 1-t=s^p\) 在 \(\mathbb Q\) 有唯一解，且 \(w=r^{a_0}s^{b_0}\)。因此排除任一商曲线这批第四层纤维中的非尖点，足以排除原曲线的有理非尖点。当前同余尚未给出原实范数比在 \(K^+\) 开根，亦未证明一个严格变小且可迭代的整数状态。覆盖在基尖点分裂，特征零的局部同源像是开子群，所以每个完成域的适当尖点邻域还容许非尖点通过该级局部提升。

未使用既有完整 FLT 证明，也未判定一般第一或第二情形。此轮结论分成已证的第四层全局同余、现有配对与线性因子的检测范围，以及仍待证明的高阶输入。

## 附录　常数修正的有限域复核

取 \(p=7,\ \ell=43,\ \zeta\mapsto4\)，点 \((r,s)=(3,7)\) 满足 \(\mathbb F_{43}\) 上的原曲线方程。对 \((a_0,b_0)=(1,1)\)，\(\mathcal E\) 的七次剩余值为 \(35\)，\(W_3\) 在该点及 \(\tau\) 像上的读值分别为 \(16,4\)。二者之比为 \(11=35^{-3}\bmod43\)。这在真实有限域中检验了 (4) 的非平凡常数，不能直接在 \(K\) 上把它删去。这个点仅给出有限域证书。

~~~python
p, ell, zeta = 7, 43, 4


def moment(j, x):
    value = 1
    for i in range(1, p):
        value = value * pow(1 - pow(zeta, i, ell) * x, i ** j, ell) % ell
    return value


def residue(value):
    return pow(value, (ell - 1) // p, ell)


def coordinates(r, s):
    z = -s * pow(r, -1, ell) % ell
    assert (pow(r, p, ell) + pow(s, p, ell)) % ell == 1
    assert r * s * z % ell != 0
    assert all(pow(x, p, ell) != 1 for x in (r, s, z))
    e = moment(2, 1)
    quadratic_product = moment(2, r) * moment(2, s) * moment(2, z)
    assert residue(quadratic_product) == residue(e) == 35
    return (
        moment(3, r)
        * pow(moment(3, s), -1, ell)
        * pow(moment(3, z), pow(-2, -1, p), ell)
    ) % ell


assert pow(zeta, p, ell) == 1 and zeta != 1
assert 35 != 1
r, s = 3, 7
before = coordinates(r, s)
after = coordinates(zeta * r % ell, pow(zeta, -1, ell) * s % ell)
assert (before, after) == (13, 11)
assert (residue(before), residue(after)) == (16, 4)
assert residue(after * pow(before, -1, ell)) == pow(35, -3, ell) == 11
~~~
