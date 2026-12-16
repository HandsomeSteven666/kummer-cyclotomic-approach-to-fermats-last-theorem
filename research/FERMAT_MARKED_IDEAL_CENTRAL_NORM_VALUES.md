# 用原坐标的整除商计算反射对的中心值

固定 \(p\ge5\)、\(K=\mathbf Q(\zeta_p)\) 及前稿的一对不同存活偶权 \(k+l=p+1\)。设 \(k\) 不规则，取代表 \([U_k],[U_l]\) 的圆分单位 \(\alpha,\beta\)。它们在全局幂类中独立，\(\alpha\) 在唯一的 \(p\) 上素处已是 \(p\) 次方。写
\[
 E=K(\eta),\quad \eta^p=\beta,\qquad P=E(\sqrt[p]{\alpha}),
 \quad \sigma\eta=\zeta_p\eta .
\]
前稿给出 \(T_P/P\) 的不分歧中心，\(T_P/K\) 为指数 \(p\) 的 Heisenberg 群，\(T_P/E\) 为处处不分歧的初等阿贝尔扩张。本稿在单根式域 \(E\) 中给出读取该中心的一个元素，并在原整数模 \(R_i\) 的环上求其按重数的总值。[中心域、构造与群阶](FERMAT_REFLECTED_PAIRS_AND_GLOBAL_NORMS.md#3-每一坐标在一个-p3-次扩张内读取)

## 1. 由一个循环范数方程构造读数元素

取 \(\operatorname{Gal}(E/\mathbf Q)\) 中的补群 \(\Delta\simeq\operatorname{Gal}(K/\mathbf Q)\)，写 \(\omega\) 为圆分字符。\(e_1=|\Delta|^{-1}\sum_{\delta\in\Delta}\omega(\delta)^{-1}\delta\) 作用于模 \(p\) 幂类与模 \(p\) 除子。幂类暂用加法。任取
\[
 N_{E/K}y=\alpha,\qquad
 \operatorname{div}_E(y)=(1-\sigma)A,\qquad B=N_{E/K}A.
 \tag{1}
\]
这样的 \(y\) 存在。在 \(p\) 外 \(\alpha\) 是不分歧处的单位，在 \(p\) 处它是底域的 \(p\) 次方，因而处处为局部范数。循环范数定理给整体原像。由 \(\alpha\) 为单位，\(\operatorname{div}(y)\) 的理想范数为零。在每个素的循环轨道上，重数和为零的整数向量恰为 \(1-\sigma\) 的像，故 \(A\) 存在。[Milne，循环范数定理 VIII.3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

取 \([c]\in(K^\times/K^{\times p})_1\) 使 \(\operatorname{div}_K(c)\equiv e_1 B\bmod p\)。这一底域校正总能完成。事实上 \((\mathrm{Cl}(K)/p)_1=0\)，否则普通类域论与 Kummer 对偶会给一条处处不分歧的权零根式线。在 \(K\) 中其非零类可用有理数 \(v\) 代表，方法是取共轭乘积再对 \(p-1\) 取模 \(p\) 的逆。对各有理素 \(q\)，\(v_q(v)\) 都须为 \(p\) 的倍数，因为在 \(K/\mathbf Q\) 中的分歧指数素于 \(p\)。故 \(v\) 本身是有理 \(p\) 次方，矛盾。于是 \(e_1 B\) 模 \(p\) 是主除子，再把一个主元投影到权一便得所需 \(c\)。

定义 \(E\) 中的类
\[
 [H]=e_1\left[\prod_{h=0}^{p-1}(\sigma^hy)^h\right]-[c].
 \tag{2}
\]
它的每个素赋值都是 \(p\) 的倍数，且满足
\[
                    (\sigma-1)[H]=-[\alpha].                         \tag{3}
\]
确实，把 \(D=\sum h\sigma^h,\ N=\sum\sigma^h\) 写入 \(\mathbf Z[\langle\sigma\rangle]\)，有 \(D(1-\sigma)=N-p\)。故 \(\operatorname{div}(y^D)=B\mathcal O_E-pA\)，同时 \((\sigma-1)[y^D]=-[\alpha]\)。对 \(\delta\in\Delta\) 有 \(\delta\sigma\delta^{-1}=\sigma^{\omega^{1-l}(\delta)}\)。因 \((\sigma-1)^2[y^D]=0\)，得到
\[
        (\sigma-1)\delta[y^D]=-\omega^{\,k+l-1}(\delta)[\alpha]
                              =-\omega(\delta)[\alpha].
\]
对 \(\delta\) 加权求和即得 (3)。

选择中心生成元 \(Z=[X,Y]=XYX^{-1}Y^{-1}\)，其中 \(X\) 在 \(E\) 上为 \(\sigma\) 且固定 \(\sqrt[p]\alpha\)，\(Y\) 固定 \(E\) 且将 \(\sqrt[p]\alpha\) 乘以 \(\zeta_p\)。则存在 \(a\in\mathbf F_p\) 使
\[
        T_P=P\big(\sqrt[p]{H\zeta_p^a}\big),\qquad
        Z\sqrt[p]{H\zeta_p^a}=\zeta_p\sqrt[p]{H\zeta_p^a}.            \tag{4}
\]
特别地，对每颗在 \(P(\zeta_{p^2})\) 完全分裂的有理素，可以直接由 \(H\) 读出 (4) 中同一归一化的中心元素。

为证此式，在 \(T_P/E\) 的二维 Kummer 空间取对偶于中心的权一类 \(H_*\)。另外一线是 \([\alpha]\)，权 \(k\ne1\)。补群的作用可沿前述 \(\Delta\) 选择，因核为 \(p\) 群而 \(|\Delta|\) 素于 \(p\)。交换子非平凡，故将 \(H_*\) 乘以非零标量后可令 \((\sigma-1)[H_*]=-[\alpha]\)。若 \(X\sqrt[p]{H_*}=\sqrt[p]{H_*}\,d/\sqrt[p]\alpha,\ d\in E^\times\)，则对 \(\sqrt[p]{H_*}\) 比较 \(XY,YX\) 恰差因子 \(\zeta_p\)。这里 \(Y\) 在该根上的作用可以是任意 \(p\) 次单位根，比较结果相同。\(T_P/E\) 不分歧保证 \(H_*\) 是伪单位。

差类 \([H]-[H_*]\) 是 \(\sigma\)-不变的权一伪单位。若其非零，开根给出 \(E/K\) 上的一个阿贝尔提升，因为相对核居中且商循环。若该提升是循环 \(p^2\) 群，取 \(p\) 次幂会将商的非零权 \(1-l\) 同构到核的零权，违背补群等变性。因此该提升为初等阿贝尔扩张，差类来自 \(K^\times/K^{\times p}\)，且可用权一元素 \(v\) 代表。此 \(v\) 在各个不位于 \(p\) 之上的素处有 \(p\) 倍赋值，因为 \(E/K\) 在这些素不分歧。在唯一的 \(p\) 上素，赋值是平凡字符，权一元素的赋值模 \(p\) 也为零。上面证明的类群权一消失和伪单位正合列给 \([v]\) 来自全局单位。其权一线只有 \([\zeta_p]\)，因为单位模单位根的自由部分为偶部。这证明 (4)，并使 (2) 中所有范数、除子及主元选择在指定素上得到同一读数。

## 2. 原标记根理想的单个剩余环

给定本原有符号整数 \(x_i^p+x_j^p+x_h^p=0\)，取 \(\epsilon_i=[p\mid x_i]\)，写
\[
 \left((x_j+\zeta_p x_h)/(1-\zeta_p)^{\epsilon_i}\right)=J_i^p,
 \qquad m=R_i=NJ_i .
\]
假设 \(m\) 的所有素因子均在 \(P(\zeta_{p^2})\) 完全分裂。这是前稿的应用范围，此处只需单个反射对的域。\(m=1\) 时总值为零。设 \(m>1\)，则
\[
        \mathcal O_K/J_i\simeq\mathbf Z/m,\qquad
        \zeta_p\longmapsto r=-x_j/x_h\bmod m .                        \tag{5}
\]
事实上，每颗 \(q\mid m\) 上 \(J_i\) 只取一颗一次标记素，重数为 \(v_q(m)\)，且 \(q\nmid px_jx_h\)。由原因子的赋值为 \(p\,v_q(m)\)，可知在该重数的模上 \(\zeta_p\equiv -x_j/x_h\)。因此 (5) 的各个局部因子都是 \(\mathbf Z/q^{v_q(m)}\)。所有 \(1-r^h\) 对 \(1\le h<p\) 均为单位。[原理想、原重数与标记](FERMAT_THREE_PRIMES_ON_THE_ORIGINAL_SIDES.md#1-原整数给出的范数不等式)

把 \(\beta\) 在 (5) 约化，在 \(\mathbf Z/m\) 中任取其 \(p\) 次根 \(b\)。各处完全分裂且 \(p\) 为单位，由简单根提升与中国剩余定理知 \(b\) 存在。令 \(\eta\mapsto b\)，将 \(H\) 约化为 \(t\in(\mathbf Z/m)^\times\)。为使这一步对有分母的 \(H\) 也有精确意义，先将 \(H\) 乘一个 \(E\) 中元素的 \(p\) 次方，使它在 \(m\) 上所有素处均为单位。这可由各赋值为 \(p\) 倍及弱逼近达到。此后 \(H\) 可表示为 \(f(\zeta_p,\eta)/d,\ f\in\mathbf Z[X,Y],\ (d,m)=1\)，因为 \(\mathcal O_E[1/p]=\mathcal O_K[1/p,\eta]\)，由 \(X^p-\beta\) 的判别式及 \(\beta\) 为全局单位可见。若需要全程避免分解 \(m\)，可枚举上述表示及所乘的 \(p\) 次幂，逐个检验域内等式、\((d,m)=1\) 和 \((N_{E/\mathbf Q} f(\zeta_p,\eta),m)=1\)。有限环内的根也可枚举取得。这个方法证明可计算性，对运行时间没有多项式界。

此时，若 \(\mathfrak L\) 是由 \(r,b\) 选定、保留 \(J_i\) 重数的 \(E\) 理想，则中心值正是
\[
                 \zeta_p^{\,b_i(k,l)}
                 =\left(\frac{H}{\mathfrak L}\right)_p
                 =\left(\frac{t}{J_i}\right)_p .                    \tag{6}
\]
右边以 \(t\) 的任意整数提升计算。第一式由 (4) 及完全分裂给出，各 \(q\) 任选提升看到同一个居中的 Frobenius。第二式因每颗上方素的剩余域是同一个 \(\mathbf F_q\)，且 \(\zeta_p\) 在两边均映为 \(r\)。因此改变 \(b\) 或 \(H\) 的单位代表都保持 (6)。

## 3. 全体素因子的总值由一个整模置换给出

在 \((\mathbf Z/m)\setminus\{0\}\) 上让 \(r\) 作乘法。每个轨道都恰有 \(p\) 个元素。对每条轨道取一个代表 \(s\)，例如最小正代表。乘以 \(t\) 置换轨道，令 \(s'\) 为像轨道的代表，定义唯一的 \(d(s)\in\mathbf F_p\) 使 \(ts=r^{d(s)}s'\bmod m\)。则
\[
        \boxed{\displaystyle b_i(k,l)=\sum_s d(s)\pmod p .}         \tag{7}
\]
式 (7) 使用原坐标指定的 \(r\)、整数 \(m\) 和 (2) 的一次取值，允许不同素因子的非零符号彼此抵消。

变更轨道代表只会给各 \(d(s)\) 加上沿置换的相邻差，总和不变。对 \(m=q^v\)，先乘遍单位轨道的代表，在模 \(q\) 的乘法群中消去这些单位，得到
\[
   r^{\sum_{\text{单位轨道}}d(s)}
     =t^{\varphi(q^v)/p}
     =t^{(q-1)/p}\pmod q .
\]
最后等号来自 \(t^{(q-1)/p}\) 有阶整除 \(p\) 及 \(q\equiv1\bmod p\)。剩余非零、非单位经除以 \(q\) 与模 \(q^{v-1}\) 的非零元素等变同构。递推得到总和恰计 \(v\) 次局部值。

若 \(m=m_1m_2\) 互素，在中国剩余分解的两条坐标轴上，总和是两个小模数的和。对两边均非零的部分，若两边原轨道代表为 \(s_1,s_2\)，可取 \((s_1,r^a s_2)\)，\(a\in\mathbf F_p\)，作为配对轨道的全部代表。乘 \(t\) 后每个代表贡献的相位都是第一坐标的 \(d(s_1)\)，总计 \(p\) 次而为零。因此 (7) 精确等于 (6) 的逐素重数和。证明也表明单个原素处的判据与整模总值不能互相替换。

若能从费马整数等式证明这些具体轨道置换的相位和消失，前稿会给相应的全局范数原像。尚缺的是在所有实际坐标上限制 (7)，以及将这样的范数结论转为固定域下降所需的开根。

## 4. 同一颗辅助有理素直接读出三个原主元

前两节为每个 \(m_i=R_i>1\) 给出一个单位剩余 \(t_i\bmod m_i\)。若三边均满足相应分裂条件，因 \(m_i\) 两两互素且素于 \(p\)，可取同一颗有理素数
\[
                \rho\equiv1\bmod p^3,\qquad
                \rho\equiv t_i\bmod m_i\quad(i=a,b,c).
 \tag{8}
\]
省去 \(m_i=1\) 的同余。这样的素数由中国剩余定理和 Dirichlet 定理有无穷多颗。取模 \(\rho\) 原根 \(g\)，写 \(\xi=g^{(\rho-1)/p}\)。记 \(s_d\) 为 \(d^{-p}\bmod p^2\) 的任一整数代表。对 \(A_i=(x_j+\zeta_p x_h)/(1-\zeta_p)^{\epsilon_i}\)，在 \(\mathbf F_\rho\) 中有
\[
 \boxed{\quad
  \xi^{\,b_i(k,l)}=
   \left(\prod_{d=1}^{p-1}
       \left(\frac{x_j+\xi^d x_h}{(1-\xi^d)^{\epsilon_i}}\right)^{s_d}
   \right)^{(\rho-1)/p^2}.
 \quad}                                                               \tag{9}
\]
所有被取幂的元素都是单位，因为 \(N_{K/\mathbf Q}(A_i)=m_i^p\) 且 \(\rho\nmid m_i\)。公式在同一个有限域同时使用三条原主元 \((A_i)=J_i^p\)，并能读出非零的具体中心值。它也可替代第 3 节的整模轨道枚举。

**主理想的权一读数。** 对在 \(\rho\) 的所有上方素处为单位的 \(x\in K^\times\)，定义
\[
    L_\rho(x)=\sum_{d=1}^{p-1}s_d\,\log_g(x(\xi^d))\pmod{p^2}.
\]
\(s_d\) 正是 \(\omega(d)^{-1}\bmod p^2\) 的提升，所以 \(L_\rho(\delta_e x)=\omega(e)L_\rho(x)\)。其在全局单位上为零。对实单位将 \(d,-d\) 配对即得零。对任意单位 \(u\)，\(u/\bar u\) 是单位根，而 \(2L_\rho(u)=L_\rho(u/\bar u)\)。符号和 \(p\) 次单位根都给零，后者用到 \(p^3\mid\rho-1\)。

令 \(\chi_\rho(\mathfrak a)\in\mathbf F_p\) 为 \(K(\sqrt[p]\rho)/K\) 对 \(\rho\) 以外理想的算术 Artin 指数，以全局的 \(\zeta_p\) 归一化。该字符在全群上按权一变换，且对 \(\rho\) 处为单位的 \(x\) 有
\[
                 \chi_\rho((x))=L_\rho(x)\pmod p.                    \tag{10}
\]
事实上 \(\rho\in1+p^3\mathbf Z_p\) 在 \(p\) 处已是 \(p\) 次方。其余可能分歧的素只有 \(\rho\) 上方各标记。在 \(\zeta_p\mapsto\xi^d\) 的标记，\(\rho\) 的赋值为一。驯符号给当地单位 \(x\) 的 Artin 在该根上的乘子为 \((x(\xi^d)^{(\rho-1)/p})^{-1}\)。再将 \(\xi\) 换回全局单位根，以 \(d^{-1}\) 乘指数。主元乘积公式把全部这些局部值取逆，正给 (10) 的正号。[局部 Artin、范数剩余符号及主元互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

**用原主元除掉一个 \(p\)。** 任取整数群环元 \(\vartheta\) 提升模 \(p^2\) 的幂等元 \((p-1)^{-1}\sum_{d=1}^{p-1}\omega(d)^{-1}\delta_d\)。原理想类 \([J_i]\) 被 \(p\) 消去。第 1 节给权一的有限 \(p\) 类群模 \(p\) 为零，因此整个权一 \(p\) 类群也为零。所以 \(J_i^\vartheta=(v)\) 为主理想。因此 \(A_i^\vartheta/v^p\) 是全局单位，且 \(v\) 在 \(\rho\) 处为单位。两个权一泛函分别给
\[
    L_\rho(A_i)=L_\rho(A_i^\vartheta)=pL_\rho(v)
       =p\chi_\rho((v))=p\chi_\rho(J_i)\pmod{p^2}.
\]
最后 \(\rho\equiv t_i\bmod m_i\) 及 (6) 给 \(\chi_\rho(J_i)=b_i(k,l)\)。将上一式取 \(g^{(\rho-1)/p^2}\) 的幂即得 (9)。这里仅需 \(p\) 阶原理想类的权一消失，无需选择或计算主元 \(v\)。对任意 \(\rho\equiv1\bmod p^3\)，同一证明的右边都是 \(\xi^{\chi_\rho(J_i)}\)。式 (8) 的作用是将这个数指定为固定反射对的中心值。

可独立检验 (9) 中的正号和取幂层次。取 \(p=5,\rho=251,g=6,\xi=219\)。用三个主理想 \(J=(a+\zeta_5)^e\) 测试一般的 \((A)=J^p\) 计算，取 \(A=\zeta_5^e(a+\zeta_5)^{5e}\)。每个 \(q=|\Phi_5(-a)|\) 均为素数且 \(q\equiv1\bmod25\)。左侧可在 \(\mathbf F_q\) 用 \(\zeta_5\mapsto-a\) 直接计算，右侧只在 \(\mathbf F_{251}\) 计算。

| \(a\) | \(e\) | \(q\) | \(\chi_{251}(J)\) | 式 (9) 右边 |
| ---: | ---: | ---: | ---: | ---: |
| \(-7\) | 1 | 2801 | 3 | 113 |
| \(-24\) | 2 | 346201 | 2 | 20 |
| \(43\) | 3 | 3341101 | 3 | 113 |

表中验证的是实际圆分理想上的互反等式，三项未施加费马整数方程。前两项的指数之和为零，右边的乘积亦为一。程序完成了复合模上的 272 项相位比较，及原主理想的 136 项直接与互反比较。此前的权一互反给出有理循环字符，这里用 (2)、(6)、(8) 指定同一颗素在三个字符上的值。[此前的权一字符与驯互反](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [整模相位与辅助素复算](verify_marked_ideal_central_norm_values.py)

## 5. 全局幂类所需的最小层次

采用前稿的共同域 \(L,L'\) 及 \(T=T_{L'}\)，记 \(Z=\operatorname{Gal}(T/L')\)。设三条底域理想和主元 \(J_i,A_i\) 满足 \((A_i)=J_i^p\)，有理素支撑两两不交且每颗只有一个一次标记，并满足前稿适用于各行的完全分裂条件。对任意射线模数 \(\mathfrak m\) 与任意三个目标值 \(z_i\in Z\)，存在三颗互异、避开原有全部支撑的有理素 \(q_i\)，上方一次素 \(\mathfrak q_i=(d_i)\) 满足
\[
   d_i\equiv1\bmod\mathfrak m,\qquad J_i'=J_i\mathfrak q_i,\qquad
   A_i'=A_i d_i^p,\qquad b(J_i')=z_i .                              \tag{11}
\]
这里 \(b\) 是前稿 (6) 的全部反射坐标，三个 \(q_i\) 可同时要求在 \(L'\) 完全分裂，并避开任何额外给定的有限集。式 (11) 保留每颗已有素的标记和原重数、原理想类、原主元的整个全局模 \(p\) 幂类以及 \(\mathfrak m\) 指定的局部精度。新旧理想的商是射线主理想。若初始理想与模数互素，这也直接给出同一射线类。

证明。前稿 (5) 的每个 Heisenberg 域分别给一个交换子，它在全部其他坐标上为零。因此 \(\operatorname{Gal}(T/K)\) 的导群恰为 \(Z\)，而其最大阿贝尔子域是 \(L'\)。可先把 \(\mathfrak m\) 增大到包含其全部共轭的模数，取对应的 \(K\) 射线类域 \(D\)，它对 \(\mathbf Q\) 正规。\(D/K\) 阿贝尔保证 \(D\cap T\subseteq L'\)。于是任意中心元素 \(z_i-b(J_i)\) 和 \(D\) 上的恒等元在此交域相符，在 \(DT/\mathbf Q\) 确定一个自同构。用 Chebotarev 得无穷多具有该 Frobenius 共轭类的有理素。所取元素在 \(T\) 上居中，在 \(D\) 上为一，故可任取标记。素理想在 \(K\) 中次数一且为射线主理想，在 \(T\) 中按新增的一次重数贡献指定中心值。逐行避开有限集即得 (11)。[反射对的独立交换子](FERMAT_REFLECTED_PAIRS_AND_GLOBAL_NORMS.md#3-每一坐标在一个-p3-次扩张内读取) · [射线类域与 Artin 对应](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

当 \(Z\ne0\)，(11) 给全局首层资料不能决定中心总值的精确原因。换用 \(K^\times/K^{\times p^2}\) 的全局类后，若 \(A_i'/A_i=v^{p^2}\)，则 \(J_i'/J_i=(v)^p\)。故每个标记素的重数模 \(p\) 都保持，中心总值也保持。在这个理想问题上恰需第二层。式 (11) 得到的 \(A_i'\) 是圆分域中的元素，未要求它们仍是来自同一组三个有理整数的线性因子。要进一步限制 (9)，仍可使用这项整数结构。
