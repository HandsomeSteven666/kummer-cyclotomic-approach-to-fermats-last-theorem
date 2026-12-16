# 指定外素上的规范根商与实际余商的第四位

<a id="normalized-outer-roots"></a>

设 \(p\ge37\) 为素数，\(m=(p-1)/2\)，\(K=\mathbf Q(\zeta_p)\)。在两种情形的假想本原非零整数点，以进位等式唯一确定 \(\rho(x)^p=D(x)\)，并取
\[
 D(x)=\prod_{c=1}^{p-1}(1-\zeta^cx)^c,\qquad
 Z_i=\frac{G_i}{\bar G_i},\qquad G_i=\rho(-a_i/a_j)\rho(-a_i/a_k).
\]
另外，在 (H20) 的有限几何点 \(r\) 上，以原稿 (4) 的有理函数 \(K(t,z)\) 在 \(t=r_i/r_j,\ z=-r_k/r_j\) 的值定义 \(G_i\)，横线只作用于函数的圆分常数，先作用再取值。两个定义在整数点相合。下列整商结论使用整数点；野分歧计算使用有限几何点。[规范函数 (1)–(5a)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [有限分支、指定理想及正则权](INDEPENDENT_PROOF_GAP_AUDIT.md#specified-ideal-and-oriented-characters)

<a id="fourth-digit-of-the-whole-quotient"></a>

## 整个实际余商的逐层同余

沿用 (H9)–(H16) 的正整数 \(U=\prod n_i,\ V=\prod R_i,\ S=\sum a_i,\ w=S/U,\ h=U^{p-3}/\delta,\ k=w^3\)。\(R_i=|a_i|/n_i\)，\(\delta=1\) 或 \(p\)，\(N=\mathrm N_{K^+/\mathbf Q}(k-\kappa h)/((p/\delta)V)\)，\(\kappa=2-\zeta-\zeta^{-1}\)。各 \(q\mid N\) 有唯一符号 \(\epsilon_q\equiv q\bmod p\)，取 \(\epsilon=\prod_{q^u\Vert N}\epsilon_q^u\)。令 \(j\ge1\)。第一情形假定所有 \(R_i\) 是整数 \(p^{j-1}\) 次幂；第二情形只需野坐标的 \(R_c\) 是该次幂。则
\[
 V\equiv\epsilon N\equiv1\pmod{p^{j+2}},\qquad
                       N^2V^5\equiv1\pmod{p^{j+3}}.                 \tag{1}
\]
取 \(j=1\) 无需额外条件。若 \(v_p(V-1)=j+2\)，则至少一颗实际 \(q\mid N\) 满足 \(v_p(q-\epsilon_q)+v_p(v_qN)\le j+2\)。事实上 (1) 给 \(v_p(\epsilon N-1)=j+2\)，而 \(\epsilon N=\prod(\epsilon_qq)^{v_qN}\) 的各因子可用 LTE。

第一情形中，权一互反 (5) 及其证明给 \(n_i\in\mathbf Q_p^{\times p^{j+1}}\)、\(a_i\in\mathbf Q_p^{\times p^{j+2}}\)，三个坐标的 Teichmüller 提升之和被 \(p^{j+4}\) 整除。因此 \(p^{j+3}\mid S\)。所有 \(R_i\equiv1\bmod p\)，由坐标与线性根相除得 \(R_i\equiv1\bmod p^{j+2}\)。在范数多项式中令 \(k=0\) 得 \((-1)^m p h^m\)，包含 \(k\) 的项即使除以 \(p\) 也在本精度消失。由 \(UV=|a_1a_2a_3|\)、\(p-1\mid M\) 得
\[
 N\equiv(-1)^m U^{M}/V,\qquad
 N^2\equiv V^{-2M-2}\pmod{p^{j+3}},\qquad M=m(p-3).
\]
第二情形记 \(p\mid c,\ t=v_p(c)\)。同一权一互反式 (8) 及其证明给 \(t\ge j+2,\ R_c\equiv1\bmod p^{j+2}\)，另两坐标 \(a,b\) 在 \(\mathbf Q_p\) 是 \(p^{j+2}\) 次幂，\(n_an_b\) 是 \(p^{j+1}\) 次幂。因此 \(V=R_c|ab|/(n_an_b)\equiv1\bmod p^{j+2}\)，此处用 \(V\equiv1\bmod p\)。由 \(v_p(a+b)=pt-1,\ v_p(U)=t\) 得
\[
 w\equiv\pm R_c/(n_an_b)=\pm V/|ab|\pmod{p^{j+3}},\qquad
 N^2\equiv V^{6m-2}\pmod{p^{j+3}} .
\]
后式用了 \(h\equiv0\bmod p^{j+3}\) 及 \((ab)^{p-1}\equiv1\bmod p^{j+3}\)。最后 \(-2M-2\) 与 \(6m-2\) 都模 \(p\) 等于 \(-5\)，而 \(V\equiv1\bmod p^{j+2}\)，即得 (1)。[权一互反式 (5)、(8)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [完整范数 (H9)–(H16)](INDEPENDENT_PROOF_GAP_AUDIT.md#complete-cofactors-in-one-real-cyclotomic-norm)

<a id="top-phase-at-each-outer-prime"></a>

## 每颗实际外素的最高层相位

在 (H42) 指定的局部剩余代数内，三个 \(Z_i\) 都在阶为 \(q-\epsilon_q\) 的范数一群内。倒数对的进位恒等式给
\[
 \prod_i Z_i=\zeta^{1/2},\qquad
 \prod_i Z_i^{(q-\epsilon_q)/p^{b_q}}
     =\zeta^{(q-\epsilon_q)/(2p^{b_q})}\ne1,\qquad b_q=v_p(q-\epsilon_q).
                                                                    \tag{2}
\]
因而每颗 \(q\mid N\) 至少有一个顶点在 \(p^{b_q}\) 层不能开根。这一相位关系同样适用于全部有限几何分支。将三个函数 \(G_i\) 相乘并除以三个倒数对的有理因子 \(I(x)\) 之积，所得商的 \(p\) 次幂为一。对常数使用同一进位等式确定其常值为 \(\zeta^{1/4}\)，与共轭作比得到 (2)。[倒数对与三顶点乘积 (1)](CANONICAL_ROOT_QUOTIENT_DIVISORS.md#canonical-root-divisors)

若 \(1\le B\le\min b_q\)，每个括号内的三项之积在指定剩余域中属于 \(\mu_p\)，经指定的 \(\zeta\) 认回 \(K\) 后有
\[
 \prod_{q^u\Vert N}
 \left(\prod_i Z_i^{(q-\epsilon_q)/p^B}\bmod q\right)^{u\epsilon_q}
              =\zeta^{(\epsilon N-1)/(2p^B)} .                      \tag{3}
\]
这是将 \(\prod(\epsilon_q q)^u\) 展至模 \(p^{B+1}\) 的一次项。局部单项可取值于 \(\mu_{p^B}\)。例如 \(p=7,\ q=6287,\ \zeta=2397\)，按原程序三组根的递增顺序，把 (5a) 的高斯和多项式及其共轭分别代入再相除，得 \((3551,358,3393),(2011,5782,524),(3149,1946,4728)\)。三组乘积都为 \(6008=\zeta^4\)，它们的七次剩余符号指数为 \((6,0,2),(3,2,3),(5,3,0)\)。此例检验几何恒等式。[分支数据](verify_moving_root_obstructions.py)

<a id="ramification-of-the-specialized-quotient"></a>

## 匹配分支上的单位与分歧

令 \(L\) 为 (H24) 的正规分裂域。在 H42 指定的取向，分支参数与根函数中使用的单位根须满足 \(z^{-1}=\kappa=2-\zeta-\zeta^{-1}\)。这也是任取 \(\zeta^d\) 同时重标两边的条件。在 \(L\) 的一处 \(p\) 进完备域 \(F\) 中，用 \(v(\theta)=1\) 归一化，有
\[
 \theta=\zeta^{1/2}-\zeta^{-1/2},\quad k=\kappa=-\theta^2,\quad
 \xi^{m-1}=1,\quad \xi\ne1,\quad \eta^2=\xi,\quad
 s=1-r_0,\quad \bar s=1/\xi,\quad
 \overline{\theta r_\pm}=\pm\eta .
\]
上式的剩余横线指模 \(\theta\)。\(F/\mathbf Q_p(\zeta)\) 不分歧，\(r_0\) 是有限根。[分支展开 (H34)、(H39) 及 (*)](INDEPENDENT_PROOF_GAP_AUDIT.md#three-root-slopes-match-one-branch)

每个 \(Z_i\in\mathcal O_L^\times\)。确实 \(z,\lambda,r_i\) 在 \(p\) 外为单位，由 (H12)、三次式的常数项及 \(\prod_{d=0}^{p-1}(1+\zeta^d r_i/r_j)=-(r_k/r_j)^p\)，每个线性因子也为单位。在 \(p\) 处，有限根与大根的有向比给分子、分母相同的赋值。对两个大根，\(r_-+\zeta^d r_+\equiv\bar s+d\eta\bmod\theta\) 始终非零。否则 \(\eta^3\in\mathbf F_p\)，再由 \(\xi^p=\xi^3\) 得 \(\xi^6=1\)。因 \(3\nmid m-1\) 只能 \(\xi=-1\)，此时 \(p\equiv3\bmod4,\ \eta^2=-1,\ \eta^3\notin\mathbf F_p\)。因此大根间的各 \(1+\zeta^d r_+/r_-\) 赋值均为一。未匹配的共轭参数 \(\kappa_d\) 只将这里的 \(\eta\) 乘一个非零有理剩余标量，单位结论相同。于是开这些单位的任意 \(p\) 幂根并添入该层单位根，仅可能在 \(p\) 上分歧。

令 \(Z_{0,a}\) 表示保持 \(r\) 固定而把函数中全部 \(\zeta\) 换为 \(\zeta^a\) 的有限顶点值，\(1\le a<p\)；\(Z_0=Z_{0,1}\)。写 \(X_\pm=r_0/r_\pm\)。由 \(Z_{0,a}^p\) 的显式乘积，在 \(v(X_\pm)=1\) 处取对数得
\[
 \log Z_{0,a}=\sum_{\substack{n\ge1\\p\nmid n}}
 \frac{(-1)^{n+1}}n (X_+^n+X_-^n)
                 \frac{\zeta^{an}+1}{\zeta^{an}-1}.                \tag{4}
\]
用到 \(\sum_{c=1}^{p-1}c(v^c-v^{-c})=p(v+1)/(v-1)\)，其中 \(v\ne1,\ v^p=1\)。\(p\mid n\) 时该矩为零。令 \(T_n=X_+^n+X_-^n\)，可得
\[
 \begin{array}{ll}
 \log Z_{0,a}/\theta\equiv-(\bar s-\bar s^3)/a \pmod\theta,
          &\xi\ne-1,\\[2mm]
 \log Z_{0,a}\equiv\left(7/(9a)+a\right)\theta^3\pmod{\theta^5},
          &\xi=-1 .
 \end{array}                                                       \tag{5}
\]
为复核三次项，直接用
\[
 X_++X_-=\frac{(1-s)s^2k}{1-(1-s)sk},\qquad
 X_+X_-=\frac{(1-s)^2sk}{1-(1-s)sk}.
\]
由 Newton 递推得
\[
 \begin{aligned}
 \sum_{n=1}^4(-1)^{n+1}T_n/n^2
 &=V_1(s)k+V_2(s)k^2+O(k^3),\\
 V_1(s)&=s(1-s^2)/2,\qquad
 V_2(s)=-s^2(s-1)^2(s^2-10s-9)/24,\\
 \sum_{n=1}^4(-1)^{n+1}T_n/6&=-k+O(k^2)\quad(s\equiv-1\bmod k).
 \end{aligned}
\]
(H39) 的 (*) 在 \(\bar s=-1\) 给 \(s=-(1+13k/18)+O(k^2)\)。在该点 \(V_1(-1)=0,\ V_1'(-1)=-1,\ V_2(-1)=-1/3\)，合系数得 \(7k^2/18\)。再用
\((\zeta^{an}+1)/(\zeta^{an}-1)=2/(an\theta)+(an/6+1/(12an))\theta+O(\theta^3)\)；后续 \(T_n\) 在 \(n\ge5\) 的赋值至少六，得到 (5)。此展开仅需通常的有限 Taylor 系数，不使用 \(\log\zeta\) 作参数。

取 \(E=F(\mu_{p^2},Z_0^{1/p})\)。此扩张全分歧，群为 \(C_p^2\)，上分歧跳跃与相对判别式指数如下。

| \(\xi\) | \(\xi\ne-1\) | \(\xi=-1\) |
| --- | --- | --- |
| \(b_{\rm upper}\) | \(p-1\) | \(p-3,\ p-1\) |
| \(v_F(\mathfrak d_{E/F})\) | \(p(p^2-1)\) | \((p-2)(p-1)+p(p^2-p)\) |

事实上 \(Z_{0,a}\in1+\theta\mathcal O_F\)。若 \(Z_{0,a}\equiv1+A\theta\bmod\theta^2\)，则 \(\log Z_{0,a}/\theta\equiv A-A^p\)，因为 \(p/\theta^{p-1}\equiv-1\)。\(\xi\ne-1\) 时 \(\bar s^p=\bar s^3\)，故 \(A=-\bar s/a+c,\ c\in\mathbf F_p\)。\(\bar s\notin\mathbf F_p\)，所以 \(Z_0,\zeta\) 的一阶剩余线性无关。\(\xi=-1\) 时 \(A\in\mathbf F_p\)，唯一的单位根扭转消去一阶项；此时对数保深度，(5) 给精确深度三，首系数 \(16/9\)。对首项深度 \(1\le d<p\) 的单位 \(u\)，令 \(y=u^{1/p}-1\)。Newton 多边形给 \(v_{F(y)}(y)=d\)。取 \(hd+bp=1\)，则 \(y^h\theta^b\) 为素元；生成元作用于该素元的比减一有赋值 \(p-d\)。循环商故有跳跃 \(p-d\)；各非平凡字符的导子指数是该跳跃加一。将导子相乘得到表中判别式。所有 \(p\) 次循环商均全分歧，故 \(E/F\) 全分歧。因圆分局部塔的唯一次数 \(p\) 子域为 \(F(\mu_{p^2})\)，(5) 还给每个 \(h\ge1\) 在 \(F(\mu_{p^h})\) 添入 \(Z_0^{1/p^h}\) 的次数恰为 \(p^h\)。

<a id="projected-value-and-old-weights"></a>

## 逆字符投影可辨认的分支

取 \(u_a\in\mathbf Z,\ u_a\equiv a/(p-1)\bmod p\)，并设 \(Z_0^{(-1)}=\prod_a Z_{0,a}^{u_a}\)。这是对函数的圆分常数作 \(\omega^{-1}\) 投影后取值的模 \(p\) 幂类，取整提升的差只改变一个 \(p\) 次幂。在每个匹配分支上，它与 \([\zeta]\) 线性无关。\(\xi\ne-1\) 时由 (5) 得它的一阶剩余为 \(-\bar s+c,\ c\in\mathbf F_p\)；\(\xi=-1\) 时其对数三次系数是 \(7/9\)，因为 \(\sum_a a^2=0\bmod p\)。这与未投影商的 \(16/9\) 有别。

在 \(\xi=-1\) 或 \([\mathbf F_p(\eta):\mathbf F_p]>3\) 的任一匹配分支上，对 (H39) 的任一种标记平面 \(P\)，有
\[
 [Z_0^{(-1)}]\notin P+\langle[\zeta]\rangle+
     \langle[W_\ell(X_+)],[W_\ell(X_-)]:\ell\in\mathcal R\rangle .
                                                                    \tag{6}
\]
在后一范围，(H39) 的赋值与第一单位计算表明，在 \(P\) 中消去模 \(p\) 赋值后，其第一单位系数属于 \(\mathbf F_p\cdot y(2-y^2)\)，\(y=1/\eta\)。加上 \([\zeta]\) 后若能产生 \(-\bar s+c\)，则 \(y^2=A+B y(2-y^2)\) 对某 \(A,B\in\mathbf F_p\) 成立，迫使 \(y\) 的次数至多三。两条小比值上的所有正则权均由深度至少四的单位表示。在 \(\xi=-1\) 的范围，\(y(2-y^2)=3y\notin\mathbf F_p\)，故与 \([\zeta]\) 的第一单位系数独立。通常标记及大根带野标记时，(H39) 的赋值与第一单位系数在 \(P\) 上联合单射。有限根带野标记时，(H39) 给出余下一方向的精确深度二。故 \(P+\langle[\zeta]\rangle\) 中没有精确深度三的类，(5) 的投影给 (6)。这里两条边均以有限顶点为分子；另外两个大根间的边在高权时还需独立计算。

式 (2) 给出实际外商的逐素失败层数，式 (1) 约束原重数合成后的整数读数。要从中排除费马点，还须证明同一个顶点在指定实际素处、同一层应该开根，或以这些读数强迫严格下降。

<a id="wild-symbol-at-every-layer"></a>

## 野素处每一层的三边符号

设有两种情形之一的假想本原整数点。保留上文 \(U,V,h,k,N,\kappa\) 的定义。令 \(g=(k-\kappa h)/\kappa^{[\delta=1]}\)。对每一个 \(b\ge2\)，取

\[
 F_b=\mathbf Q_p(\eta),\quad \eta^{p^{b-1}}=\zeta,\quad F_1=\mathbf Q_p(\zeta),
 \qquad C_b=\prod_i\frac{a_i+\eta L_i}{L_i+\eta a_i},\quad L_i=S-a_i .
\]
在唯一的野素 \(\lambda_b\) 处，平凡边及全部非平凡因子均可逐边确定。三边乘积满足
\[
 (C_b,g)_{\lambda_b,p^b}=
 \begin{cases}1&(\delta=1),\\
 \eta^{\,2\log_p(VN)/p}&(\delta=p).
 \end{cases}                                                       \tag{7}
\]

这里 \(v_p(p)=1\)，\(\log_p\) 消去 Teichmüller 因子，指数模 \(p^b\) 解释。先证一个不需整数点的局部引理。对任一奇素数 \(p\) 和正整数 \(b\)，有
\[
 (A,B)_{F_b,p^b}=1\qquad
 (A\in1+p\mathcal O_{F_b},\ B\in1+p\mathcal O_{F_1}).              \tag{8}
\]
写 \(M=p^b,\ T=1+X,\ D=T\,d/dT,\ H^\varphi(T)=H(T^p)\)。分别以 \(1+pP(T),\ 1+pQ(T^{p^{b-1}})\) 提升 \(A,B\)，其中 \(P,Q\in\mathbf Z_p[T]\)，在 \(T=\eta\) 取值。它们的对数 \(a,c\) 属于 \(p\mathbf Z_p\langle T\rangle\)，尖括号表示系数趋于零的限制幂级数。第二个提升的指数均为 \(p^{b-1}\) 的倍数，故 \(Dc\in p^b\mathbf Z_p\langle T\rangle\)。Coleman 互反公式在此处的非分歧底域为 \(\mathbf Q_p\)，系数迹为恒等；按所取符号次序，求零只需下列留数模 \(M\) 消失。

\[
 \operatorname{Res}_X
 \frac{(Da)(c-c^\varphi/p)-(a-a^\varphi/p)(Dc)^\varphi}
      {T^M-1}\frac{dT}{T}.                                         \tag{9}
\]

公式中的 \(1/p\) 与微分 \(d\log(G^\varphi)\) 配对，换为 \(D\) 后使用 \(D(H^\varphi)=p(DH)^\varphi\)。取算术 Frobenius 的互反映射，正文约定 \((u,v)=\operatorname{rec}(v)(\sqrt[M]{u})/\sqrt[M]{u}\)。以 \(A=T,\ B=q_0\in1+p\mathbf Z_p\) 校准，(9) 为 \((p-1)\log_p(q_0)/p\)，正文符号的指数取其负。该符号差不影响 (8)，单位根因子在下文依正文约定单算。[Coleman 原文 §II 定理 1](https://www.numdam.org/article/BSMF_1981__109__373_0.pdf#page=6) · [Tavares Ribeiro 定理 0.3，允许任意 \(1+(p,X)\) 提升](https://www.numdam.org/item/10.5802/aif.2602.pdf#page=5)

具体地，对多项式 \(H=\sum h_nT^n\)，(9) 的留数泛函给出 \(\mathcal A_M(H)=M^{-1}\sum_{\tau^M=1}H(\tau)=\sum_{M\mid n}h_n\)。这是 Coleman 的完备 Laurent 环中的留数。用部分分式，\(T=\tau\) 在 \(X=\tau-1\) 的简单极点贡献 \(H(\tau)/M\)，而 \(T=0\) 的项在 \(|X|<1\) 解析；各根均在该开圆盘中。这个选系数运算连续，故可用于上述限制级数。其整除性 \(\mathcal A_M(DH)\in Mp^r\mathbf Z_p\) 仅用于导数项，条件是 \(H\in p^r\mathbf Z_p\langle T\rangle\)。普通项仅使用 \(\mathcal A_M\) 保持系数的 \(p\) 整除性。现在分子等于

\[
 (Da)(c-c^\varphi/p)-(a-a^\varphi/p)(Dc)^\varphi
 =D(ac)-aDc-\frac1pD(ac^\varphi)+\frac1p(aDc)^\varphi .
\]

两项导数的原函数 \(ac,ac^\varphi\) 都在 \(p^2\mathbf Z_p\langle T\rangle\)，即使后一项除以 \(p\)，平均仍被 \(M\) 整除。另两项使用 \(aDc\in p^{b+1}\mathbf Z_p\langle T\rangle\) 即足。由 (9) 得 (8)。

回到整数点，(H57) 取 \(j=1\) 给 \(g\in F_1^{\times p^2}\)，且 \(g\) 为单位。一个主单位在 \(F_1\) 的深度至少 \(1/(p-1)\)，取 \(p\) 次幂后深度至少 \(1+1/(p-1)\)，再取一次至少 \(2+1/(p-1)\)。故除去具有任意 \(p^b\) 次根的 Teichmüller 部分后，\(g\in1+p^2\mathcal O_{F_1}\)。第一情形 \(v_p(S)\ge4\)，所有 \(a_i\) 为野处单位。由 \(Y_{i,b}+1=(1+\eta)S/(S+(\eta-1)a_i)\)，分母赋值 \(1/((p-1)p^{b-1})\)，故每个 \(-Y_{i,b}\in1+p^2\mathcal O_{F_b}\)。(8) 给三条边各自符号为一。

第二情形记野坐标 \(c\)，另两坐标 \(a,b'\)；在下节把 \(b'\) 简写为 \(b\)。置 \(s=a+b',\ t=v_p(c)\ge3\)，则 \(v_p(s)=pt-1,\ v_p(S)=t\)。两条非野边仍有 \(-Y_{i,b}\in1+p^2\mathcal O_{F_b}\)。野边满足 \(\eta Y_{c,b}-1=(\eta^2-1)s/(s+\eta c)\)，右边赋值为 \((p-1)t-1+1/((p-1)p^{b-1})>2\)。故野边的符号等于 \((\eta^{-1},g)\)。[坐标深度及 (H56)–(H57)](INDEPENDENT_PROOF_GAP_AUDIT.md#whole-original-source-at-a-moving-level)

此时 \(\mathrm N_{F_b/\mathbf Q_p}g=(VN)^{2p^{b-1}}\)。按上述互反约定，\(\operatorname{rec}(g)\) 在 \(\mu_{p^{2b}}\) 上的指数是该范数的倒数 \(d\)。其 Teichmüller 部分为一，因为 \(\epsilon N\equiv V\equiv1\bmod p\)。对 \(\eta^{-1}\) 的 \(p^b\) 次根取值，指数为 \(-(d-1)/p^b\equiv 2\log_p(VN)/p\bmod p^b\)：展开 \(d=\exp(-2p^{b-1}\log_p(VN))\) 时二次起的误差被 \(p^{2b}\) 整除。即得 (7)。

<a id="resonant-digit"></a>

## 第二情形首个非平凡原层的唯一抵消数字

本节层数写作 \(\ell\)，坐标写作 \(a,b,c\)，其中 \(p\mid c,\ t=v_p(c),\ s=a+b,\ S=c+s\)。令 \(T_0=-b/a,\ J=p^{-1}\sum_{r=-m}^m T_0^r\)。有精确等式

\[
 R_c^p=(-ab)^mJ,\qquad
 V^p=\frac{R_c^p|ab|^{p-1}}{|1+cS/(ab)|},\qquad
 w=-\frac{V}{ab}(1+s/c).
\]

第一式由 \(R_c^p=(a^p+b^p)/(p(a+b))\) 配对相反指数得出。第二式用 \(n_a^pn_b^p=|(a+c)(b+c)|=|ab+cS|\)；第三式中的负号来自 \(abc=-UV\)。在 (H16) 中写 \(N=w^{3m}\psi_p(h/w^3)/V\)，\(\psi_p(Z)=\prod_{j=1}^m(1-\kappa_j Z)=1-pZ+O(Z^2)\)。取 \(p\) 进对数，消去 \(\log_p(ab)\)，得到

\[
 \log_p(V^2N)
 =m\log_p V-\log_p(1+cS/(ab))+\log_p J
   +3m\log_p(1+s/c)+\log_p\psi_p(h/w^3).
\]

这里 \(v_p(T_0-1)=pt-1\)，且 \(\sum_{r=-m}^m r=0\)，故 \(v_p(J-1)\ge2(pt-1)-1\)。另有 \(v_p(s/c)=(p-1)t-1\)，\(v_p(h/w^3)=(p-3)t-1\)。三项都深于 \(2t\)。因此

\[
 \log_p(V^2N)\equiv m\log_p V-\frac{c^2}{ab}\pmod{p^{2t+1}}.       \tag{10}
\]

设 \(B=v_p(V-1)\)。由 (7) 与 (H56)，原支撑和野处合积在任意层 \(\ell\ge2\) 为 \(\eta_\ell^{2\log_p(V^2N)/p}\)。特别地，在首个原支撑非平凡层 \(\ell=B\) 有以下三种取值。

- 若 \(B<2t\)，合积是 \(\eta_B^{-\log_p(V)/p}\)，恰有阶 \(p\)。这覆盖 \(B=3\)；在该层野项本身为 \(\eta_B^{-3\log_p(V)/p}\)。
- 若 \(B>2t\)，合积恰有阶 \(p^{B-2t+1}\)。
- 若 \(B=2t\)，合积为一当且仅当 \((V-1)/p^{2t}\equiv 2(c/(p^ta))^2\bmod p\)。这是唯一的抵消数字；其余数字均给阶 \(p\)。确实 \(ab\equiv-a^2\bmod p,\ m\equiv-1/2\bmod p\)，代入 (10) 即得。

即使在这唯一的数字上，也存在原支撑和合积同时非平凡的层。取带符号的整数 \(\Delta=\epsilon V^2N-1\)，其中 \(\epsilon\in\{1,-1\}\) 满足 \(\epsilon N\equiv1\bmod p\)。于是 \(D_0=v_p(\log_p(V^2N))=v_p(\Delta)\)。因为 \(V^2N>1\)，\(\Delta\) 是非零整数，故 \(D_0\) 有限。在 \(\ell=\max(B,D_0)\)，合积的阶是 \(p^{\ell-D_0+1}\)，原支撑的阶是 \(p^{\ell-B+1}\)。第一情形直接取 \(\ell=B\) 即得两个阶均为 \(p\)。全局互反将合积的逆值分配到实际外商和新增支撑；尚须控制两者按原重数的总贡献才能得到矛盾。

<a id="maximal-symbols-on-one-layer"></a>

## 同一层新增素处可同时取得满阶符号

固定素数 \(p\ge5\) 及 \(b\ge2\)，\(\eta\) 为本原 \(p^b\) 次单位根。存在正密度的有理素数 \(\ell\equiv1\bmod p^b\)，使得在同一个 \(\mathbf Q_\ell\) 费马点上，第一情形及第二情形三个野坐标位置对应的四套线性根标记都可提升。每种标记恢复的 \(g\) 及去除其已知因子后的 \(\widehat G\) 都可以在同一新增素上取得 \(p^b\) 阶驯符号。这是指定一个圆分层的局部可实现性；其中的 \(\ell\) 由构造选出。

\[
 \begin{gathered}
 K_b=\mathbf Q(\eta),\quad \zeta=\eta^{p^{b-1}},\quad
 P(X)=X^p+(1-X)^p-\eta^p,\quad P(u)=0,\quad F=K_b(u),\\
 (a_1,a_2,a_3)=(u,1-u,-\eta),\quad S=1-\eta,\quad
 (L_1,L_2,L_3)=(1-u-\eta,u-\eta,1),\\
 \widehat G=1-\kappa L_1L_2/S^3,\qquad
 E=F(L_1^{1/p},L_2^{1/p},p^{1/p}).
 \end{gathered}                                                       \tag{11}
\]

取 \(\kappa=2-\zeta-\zeta^{-1}\)，\(\boldsymbol\delta\) 遍历全一标记及三个单 \(p\) 标记。在 \(E\) 中选取各 \(t_i\)。因为 \(\mu_{p^2}\subset F\)，改变根的选择不影响 \(g_{\boldsymbol\delta}\) 模 \(p\) 次幂的类。由 \(S^3=U^3k\) 及 \(\prod L_i=U^3h\)，(12) 左式就是原式 \(g=(k-\kappa h)/\kappa^{[d=1]}\) 在该局部模型的值。

\[
 \begin{gathered}
 d=\prod_i\delta_i,\quad t_i^p=\delta_i L_i,\quad
 U_{\boldsymbol\delta}=\prod_i t_i,\quad
 g_{\boldsymbol\delta}=\frac{S^3\widehat G}
  {\kappa^{[d=1]}U_{\boldsymbol\delta}^{\,3}},\\
 \mathrm N_{F/K_b}(L_1)=\mathrm N_{F/K_b}(L_2)=\frac{(1-\eta)^p}{p}.
 \end{gathered}                                                       \tag{12}
\]

先证明 \(\widehat G\) 在 \(E\) 中没有 \(p\) 次根。在 \(K_b\) 的野素处，以 \(1-\eta\) 为素元，记 \(e=(p-1)p^{b-1}\)。\(P\) 的常数项赋值为 \(p\)，其余非零系数赋值均为 \(e\)，次数为 \(p-1\)。单斜边的高度差 \(e-p\) 与 \(p-1\) 互素，故 \(P\) 在该局部域不可约，添根后全分歧、次数 \(p-1\)。在 \(F\) 中将离散赋值 \(v\) 整值化，则 \(v(1-\eta)=p-1,\ v(\kappa)=2e,\ v(L_1)=v(L_2)=v(u)=p-e<0\)。于是 \(v(\widehat G)=3-p\)，而 \(L_1,L_2,p\) 的赋值均被 \(p\) 整除。Kummer 理论说明 \([\widehat G]\) 不属于定义 \(E/F\) 的根类张成空间，故在 \(E\) 仍非 \(p\) 次幂。

对未归一化的四个 \(g_{\boldsymbol\delta}\)，由 \(P(\eta)=(1-\eta)^p\)、首项系数 \(p\) 及对称 \(u\mapsto1-u\) 得到 (12) 的范数式。置 \(D=dL_1L_2=U_{\boldsymbol\delta}^p\)。其范数模 \(p\) 次幂，在 \(d=1\) 时为 \([p]^{-2}\)，在 \(d=p\) 时为 \([p]^{-3}\)。两类均非平凡。事实上若 \(p\in K_b^{\times p}\)，则实域 \(\mathbf Q(p^{1/p})\) 会成为一个阿贝尔扩张的子域，但由 Eisenstein 判据和非实共轭根，此实域并非正规扩张。故 \(D\notin F^{\times p}\)。取 \(\sigma\in\operatorname{Gal}(E/F)\) 使 \(\sigma U_{\boldsymbol\delta}/U_{\boldsymbol\delta}=\zeta\)。若 \(g_{\boldsymbol\delta}=v_0^p\) 于 \(E\)，则 \((\sigma v_0/v_0)^p=\zeta^{-3}\)，故 \(\sigma v_0/v_0\) 是 \(F\) 中的 \(p^2\) 阶单位根。对它作 \(\sigma\) 的 \(p\) 项乘积得到 \(\zeta^{-3}\ne1\)，而左式因 \(\sigma^p=1\) 必为一。这给出全部四个非零根类。

在 \(E\) 上添入这五个元素的 \(p\) 次根。其 Galois 群是相应根类空间的对偶；至多五个真超平面不能覆盖该对偶空间。确实 \(5\le p\)，而各超平面共有零，即使恰有 \(p\) 个，它们的并仍小于全空间。选取在所有五类上都非零的自同构，并在整个塔对 \(\mathbf Q\) 的正规闭包中取一个固定 \(E\) 的延拓。Chebotarev 定理给出此前者延拓的共轭类对应的正密度有理素。每颗可选一个上素使 Frobenius 恰为所取延拓，因而 \(E\) 有一个余度一的素，五个剩余类在同一个 \(\mathbf F_\ell\) 均非 \(p\) 次幂，全部标记的根已在其中。排除分歧、分母及所用非零元素退化的有限颗素即可。因 \(\mu_{p^b}\subset E\)，每个剩余类的 \((\ell-1)/p^b\) 次幂恰有阶 \(p^b\)。此处对每个选出的 \(\ell\) 只需一个合适的 \((\eta,u)\) 约化。[Chebotarev 定理](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=8)

为取得有限的精确重数，固定上述 \(\ell\)、相容的 \(\eta\in\mathbf Q_\ell\) 和任一整数 \(n\ge1\)。取 \(a_3=-\eta+\ell^n,\ a_1+a_2=1\)，以 Hensel 引理在 \(u\bmod\ell\) 处解 \(a_1^p+(1-a_1)^p=(\eta-\ell^n)^p\)。这里 \(P'(u)\ne0\)，其坏约化素已排除。沿新点用 \(S=\sum a_i,\ L_i=S-a_i\) 及 \(\widehat G=1-\kappa\prod_i L_i/S^3\) 更新各值；\(L_3=1\)，所有标记根仍可 Hensel 提升。置 \(Y_i=(a_i+\eta L_i)/(L_i+\eta a_i),\ T=\prod_iY_i\)。第三分子是 \(\ell^n\)。原约化点的其他两分子是 \((1-\eta)(u+\eta),(1-\eta)(1+\eta-u)\)，三个分母分别是 \((1-\eta)(1-u),(1-\eta)u,1-\eta^2\)，均为单位。驯符号等于相应单位的满阶剩余值的负 \(n\) 次幂。因此

\[
 v_\ell(T)=n,\qquad
 \operatorname{ord}\big((T,g_{\boldsymbol\delta})_{\ell,p^b}\big)
 =\operatorname{ord}\big((T,\widehat G)_{\ell,p^b}\big)
 =p^{\max(0,b-v_p(n))}.                                              \tag{13}
\]

例如 \(p=5,\ b=2,\ \ell=2851\)。在 \(\mathbf F_\ell\) 中 \(2\) 为原根，\(\eta=2^{114\cdot11}=1348,\ \zeta=2744,\ u=1423,\ 1-u=1429\)。此时 \(L=(81,75,1),\ \kappa=935,\ \widehat G=1396\)，且 \(5,81,75\) 的 \(570\) 次幂均为一。\(\widehat G^{570}=2025,\ \widehat G^{114}=2244\)。四个未归一化值如下。

| \(\boldsymbol\delta\) | \((t_1,t_2,t_3)\) | \(g_{\boldsymbol\delta}\) | \(g_{\boldsymbol\delta}^{570}\) | \(g_{\boldsymbol\delta}^{114}\) |
| --- | --- | ---: | ---: | ---: |
| \((1,1,1)\) | \((1899,941,1)\) | 1602 | 2744 | 789 |
| \((5,1,1)\) | \((216,941,1)\) | 455 | 2744 | 1165 |
| \((1,5,1)\) | \((1899,263,1)\) | 502 | 2744 | 789 |
| \((1,1,5)\) | \((1899,941,1581)\) | 455 | 2744 | 1165 |

表末列与 \(2244\) 均有阶 \(25\)。\(P'(1423)\equiv2296\bmod2851\)。取 \(n=1\) 时，模 \(2851^2\) 的第一步提升为 \(\eta=2430400,\ a_1=5267220\)，其第三分子恰为 \(2851\)。由 (13) 可见，要求一颗新增素上的驯符号平凡会排除完全符合该层费马方程和全部标记根条件的局部点。要约束整数点，仍需使用其实际新增素的选择或跨素、跨层关系。[单层数值复算](verify_moving_root_obstructions.py)

<a id="one-edge-without-collisions"></a>

## 同一颗素在所有层只出现在一条边上

在 (11)–(13) 中还可以要求，对固定 \(p,b\) 和选出的每颗 \(\ell\)，该局部费马点在任意 \(p^c\) 层（\(c\ge1\)）的其余两条边都没有新增因子。为此在 (11) 的初始点置 \(x_j=-a_j/L_j\)（\(j=1,2\)）。由 \(P(0)=1-\eta^p\)、(12) 及 \([F:K_b]=p-1\) 为偶数，得到
\[
 \mathrm N_{F/K_b}(x_1)=\mathrm N_{F/K_b}(x_2)
            =\frac{1-\eta^p}{(1-\eta)^p}=R.                          \tag{14}
\]
这个数属于 \(K_b^+\)。将 \(\eta\) 映为 \(\exp(2\pi i a/p^b)\) 时，它的值为
\[
 \frac{(-1)^{(p-1)/2}}{2^{p-1}}\,
 \frac{\sin(\pi a/p^{b-1})}{\sin(\pi a/p^b)^p}.
\]
\(a=1\) 和 \(a=p^{b-1}+1\) 都与 \(p\) 互素；分母均正，分子异号。若 \(R=y^2\) 于 \(K_b\)，则 \(\bar y=y\) 或 \(\bar y=-y\)。由于复共轭与每个嵌入相容，各实嵌入下 \(R\) 的符号在前一种情形全正、后一种情形全负。因此 \(R\) 绝非 \(K_b\) 中的平方，取范数表明两个 \(x_j\) 均非 \(F\) 中的平方。它们在奇次数扩张 \(E/F\) 后仍非平方。

在 \(E(\sqrt{x_1},\sqrt{x_2})/E\) 中可选一个自同构，同时取两个二次字符的值 \(-1\)。若两平方类相同，取唯一的非平凡自同构；若独立，则分别指定两个值。这个二次 Kummer 扩张与上节检测五个值的 \(p\) 扩张在 \(E\) 上线性不交。将两个已选自同构合并后，再按 (12) 后的 Chebotarev 论证取素，仍得到正密度的有理素数 \(\ell\)。在同一个余度一的素，五个满阶读数均保留，而两条 \(x_j\bmod\ell\) 均为非平方。

在 (13) 的任一精确重数 \(n\) 的提升上，两个 \(x_j\) 的剩余值不变。它们在 \(\mathbf F_\ell^\times\) 的阶为偶数，且在任一剩余域扩张中阶不变。\(p^c\) 层的素位要出现在第 \(j\) 边的分子或分母，必须有 \(x_j=\eta_c\) 或 \(x_j=\eta_c^{-1}\) 于剩余域，其中 \(\eta_c\) 的阶为 \(p^c\)。这排除了所有 \(c\ge1\) 的前两条边。第三条边有 \(x_3\equiv\eta\bmod\ell\)，其阶恰为 \(p^b\)，故它只在 \(c=b\) 出现，在相反两个圆分标记上分别给出零和极点。于是同一颗 \(\ell\) 只在所选层的一条边上承担 (13) 的符号。此处控制的是构造的局部点，实际整数点的新增素总积仍待确定。

例如取 \(p=5,\ b=2,\ \ell=23801\)，原根为 \(3\)，\(\eta=3^{9\cdot952}=13270,\ \zeta=21893,\ u=11145,\ (L_1,L_2,L_3)=(23188,21676,1)\)。两个比值是 \(21839,10568\)，各自的阶都恰为 \(23800\)。依次对 \(\widehat G\) 和上表四种标记的 \(g_{\boldsymbol\delta}\) 取 \(952\) 次幂，得到 \(13102,4228,6603,12159,16006\)，五个值各自的阶均为 \(25\)。[两条比值与五个读数的复算](verify_moving_root_obstructions.py)

**整个有理素的乘积。** 沿用上述同一局部点。在取 Chebotarev 素时，再排除所有 \(\widehat G_j=1-\kappa_j L_1L_2/S^3\) 在 (11) 的坏素，其中 \(\kappa_j=2-\zeta^j-\zeta^{-j}\)，\(1\le j\le(p-1)/2\)。这是有限集合：在上述野赋值处每个 \(\widehat G_j\) 都有赋值 \(3-p\)，因而都是非零数。取 \(S,L_i,a_i,p,\kappa_j\) 在所选素为单位。经过 Hensel 提升，\(\widehat G\) 和四个 \(g_{\boldsymbol\delta}\) 在每个圆分共轭位置都是单位。因而在 \(\mathbf Q(\mu_{p^c})\otimes\mathbf Q_\ell\) 内，所有 \(T_c=\prod_i(a_i+\eta_c L_i)/(L_i+\eta_c a_i)\) 为单位的位置，其驯符号都为一。

记 \(\mathfrak L\) 为 \(c=b\) 的定向零点素位，\(\iota\) 为复共轭，\(h\) 遍历 \(\widehat G\) 及四个 \(g_{\boldsymbol\delta}\)。仅 \(\mathfrak L\) 与 \(\iota\mathfrak L\) 有贡献。\(\iota T_b=T_b^{-1},\ \iota h=h\)，而 \(\iota\) 在符号值群 \(\mu_{p^b}\) 上也取逆。由局部符号对同构的相容性，两颗素的符号在同一个全局单位根群内相等。因此
\[
 \prod_{\mathfrak P\mid\ell}(T_c,h)_{\mathfrak P,p^c}
  =\begin{cases}
     (T_b,h)_{\mathfrak L,p^b}^{\,2},&c=b,\\
     1,&c\ne b .
    \end{cases}                                                       \tag{15}
\]
因 \(p\) 为奇数，平方保留 (13) 的精确阶。固定一个 \(h\)，让 \(n\) 取遍正整数，(15) 在第 \(b\) 层遍历整个 \(\mu_{p^b}\)，其他各层始终为一。五个 \(h\) 在同一点处相应的五个值随同一 \(n\) 变化。在 \(\ell=23801,\ n=1\) 的例子中，两个实圆分共轭处的 \(\widehat G\) 分别为 \(2142,3009\)，均非零。将各局部符号换回同一个 \(\eta\) 后，五个有理素总值依次为 \(21873,11178,2951,23297,9592\)，阶均为 \(25\)。

<a id="unit-gap-integer-models"></a>

## 相差一的完整整数根模型与跨层下界

固定素数 \(p\ge5\)。在第一情形及野坐标为 \(H\) 的第二情形，三条线性幂等式、原根的完整整数整除与本原性，均允许 (H66) 的三个对数公因子同时为 \(o(p^b)\)。先分别给出一个整点，再给出野深至少三的无穷族。选择

\[
 u=1,\quad v=\delta\,2^p-1,\quad d=(v^p+1)/2,\qquad
 H=(d^p/\delta+v^p+1)/2,\quad x=H-v^p,\quad y=H-1 ,
 \quad \delta\in\{1,p\}.                                             \tag{16}
\]

此时 \(v\) 为奇数，\(2^{p-1}\mid d\)，\(H/d=1+d^{p-1}/(2\delta)\) 是与 \(d\) 互素的整数。当 \(\delta=p\) 时，\(v_p(v+1)=1,\ v_p(d)=2\)，故在 \(p\) 处这个余因子也同余一。由 \(2^{p+1}\delta y=(1+v^p)^p+2^p\delta(v^p-1)\equiv-v\bmod v^2\) 得 \(v\mid y,\ (v,y/v)=1\)。三个正根分别给出 \(H-y=1,\ H-x=v^p,\ x+y=d^p/\delta\)；前两式与 \(v\mid y\) 给 \((H,y)=(H,x)=1\)，第三式与 \(d\mid H\) 给 \((x,y)=1\)。第一情形模 \(p\) 有 \((x,y,H)\equiv(1/2,1/2,3/2)\)，第二情形模 \(p\) 有 \((1,-1,0)\)。

对 (16)，直接由 \(v\ge2^p-1,\ d=(v^p+1)/2\) 得 \(H>2v^p,\ H>p\,2^p\)。因此 \(H/2<x\le y<H,\ S=x+y-H>0\)，而幂和误差严格为正：\(x^p>(H/2)^p>pH^{p-1}>H^p-(H-1)^p\)。各 \(R_i=|a_i|/t_i\) 均大于一。每个 \(q\mid R_i\) 都与 \(t_i\) 互素，且由三坐标本原、\(t_j\mid a_j\)，有 \(q\nmid a_jt_j\)（\(j\ne i\)）。写 \(L_j=t_j^p/\delta_j\) 时略去不影响赋值的符号。这样 \(q\) 在 \(-a_i/L_i\) 的赋值为正，在其他两比值的赋值为零，三比值乘法独立。故 (H66) 的 Corvaja–Zannier 证明原样适用，对每条边及任意固定 \(C\ge0\) 都有那个上界。这排除了从上述整数整除单独推出无穷多层上正比例的下界。这里小侧根取一，且点本身违反费马幂和等式；(16) 中的第二情形种子尚只有野深二。[真实点的上界与独立性论证](INDEPENDENT_PROOF_GAP_AUDIT.md#one-point-across-layers)

要同时满足第二情形的野深下界，取 (16) 的 \(\delta=p\) 为 \((v_0,d_0)\)。暂许中间根带符号，作如下整数递推。

\[
 \lambda_i=\begin{cases}1/p&i\ {\rm even},\\ p&i\ {\rm odd},\end{cases}
 \qquad
 v_{i+1}=\frac{1-\lambda_i d_i^p}{v_i},\qquad
 d_{i+1}=\frac{1+v_{i+1}^p}{d_i}.                                    \tag{17}
\]

说明递推的整性及重数。每步有 \(v_i\mid1-\lambda_i d_i^p,\ d_i\mid1+v_i^p\)，且 \((v_i,d_i)=1\)。种子满足这两式。先作 \(v'=v_{i+1}\) 的替换，于 \(d_i\) 的每个素处有 \(v'v_i\equiv1\bmod d_i^2\)（偶步 \(p\mid d_i\)），所以替换后 \(d_i\mid1+v'^p\)。再作 \(d'=d_{i+1}\) 的替换，有 \(d'd_i\equiv1\bmod v'^2\)。结合 \(\lambda_{i+1}\lambda_i=1\)、\(p\nmid v'\)，这给 \(v'\mid1-\lambda_{i+1}d'^p\)；奇步之后形成的 \(d'\) 被 \(p\) 整除见下。两次交换均保持 \(v,d\) 互素。两条整除在奇素处均保持完整重数：对未变的根，上述模该根平方的同余将相应分子变为原分子的单位倍；对刚交换的根，原根与新根的乘积就是分子，而二根在每颗奇素处互素，后者由原根的完整重数得到。种子在所有奇素处有此性质。

在 \(2\) 处，偶步有 \(k=v_2(d_i)\ge p-1,\ v_2(v_i+1)=k+1\)，初值 \(k=p-1\)。由于 \(pk>k+1\)，由 \(v'+1=(v_i+1-\lambda_i d_i^p)/v_i\) 得 \(v_2(v'+1)=k+1\)。奇指数给 \(v_2(1+v'^p)=v_2(1+v')\)，故 \(v_2(d')=1\)。下一步中 \(v_2(v'+1)\ge p\) 且 \(v_2(\lambda_{i+1}d'^p)=p\)，遂有 \(v_2(v_{i+2}+1)\ge p\)，\(v_2(d_{i+2})=v_2(v_{i+2}+1)-1\)。故各偶步在 (16) 重建 \(H\) 时，因子二恰给 \(v_2(H)=v_2(d_i)\)。

在 \(p\) 处，各 \(v_i\equiv-1\bmod p\)。在偶步记 \(r=v_p(v_i+1)\)、\(C_0=(v_i+1)/p^r\)、\(d_i=p^{r+1}D\)，其中 \(C_0,D\) 为单位。种子 \(r=1,\ D\equiv1\bmod p\)。下一步有 \((v'+1)/p^r\equiv-C_0\)、\(d'\equiv-C_0/D\bmod p\)，因为 \(v_i^{-1}\equiv-1\) 且 \((1+v'^p)/(p(v'+1))\equiv1\bmod p\)。再用 \(v_{i+2}+1=(v'+1-pd'^p)/v'\) 及 \(d_{i+2}=(1+v_{i+2}^p)/d'\)，得到

\[
 \begin{array}{ll}
 r=1,\ D\equiv1\bmod p &\Longrightarrow v_p(v_{i+2}+1)\ge2,\\
 r\ge2 &\Longrightarrow v_p(v_{i+2}+1)=1,\
                                  d_{i+2}/p^2\equiv1\bmod p .
 \end{array}                                                         \tag{18}
\]

第二行中 \((v_{i+2}+1)/p\equiv d'\bmod p\)。两种情况下都有 \(v_p(d_{i+2})=1+v_p(v_{i+2}+1)\)，这也验证偶步除以 \(p\) 的整性。由 (18) 得每个 \(i\equiv2\bmod4\) 都有 \(v_p(d_i)\ge3\)。

初值 \(d_0>2p v_0>2p\)，并且 (17) 给 \(|v_{i+1}|>2p|d_i|,\ |d_{i+1}|>2p|v_{i+1}|\)，可由绝对值及 \(p\ge5\) 归纳。因此分子从不为零，大小也严格增长。按两次交换后的符号，\((v_i,d_i)\) 依次循环经过 \((+,+),(-,-),(-,+)\)。取 \(i=6,18,30,\ldots\)，令 \(v=v_i,d=d_i\)，用 (16) 的 \(H,x,y\) 重建式及 \(\delta=p\)。各奇素完整重数、二进条件及 (18) 给出三条原根的完整整除，尤其 \(v_p(H)=v_p(d_i)\ge3\)。仍有 \(H>2v^p,\ H>p2^p\)，故本原性、幂和误差的正号、三个 \(R_i>1\) 以及全部 (H66) 上界同前。这给出每个 \(p\) 的无穷多个不同高度。要得到真实点的公因子下界，还须使用幂和等式或由它导出的其他全局约束。

第一情形也有无穷多个高度。以 (16) 的 \(\delta=1\) 为种子，在 (17) 中取所有 \(\lambda_i=1\)。前述整数整除、奇素重数、二进偶步条件、大小及符号的证明仍成立；此时奇素证明也直接适用于 \(p\)。为保证恢复的三个坐标在 \(p\) 处都是单位，记录下列四个整数的模 \(p\) 状态：
\[
 (s,v,d,t)=\big((1+v^p)/d,\ v,\ d,\ (1-d^p)/v\big),\qquad
 (s,v,d,t)\longmapsto(d,t,r,z),\quad
 r=(1+t^p)/d,\quad z=(1-r^p)/t .                                    \tag{19}
\]
此转移以及反向转移在真实轨道的有限剩余状态上均为单值。通常直接在 \(\mathbf F_p\) 中相除。若 \(d=0\bmod p\)，则 \(v\ne0\)，用 \(vt=1-d^p\) 消去分母 \(d\) 得 \(r=s/v^p\bmod p\)，因为 \(((1-d^p)^p-1)/d\equiv0\bmod p\)。若 \(t=0\bmod p\)，则 \(d\ne0\)，用 \(dr=1+t^p\) 同理得 \(z=-v/d^p\bmod p\)。反向在 \(t=0\) 时取 \(v=-zd^p\)，在 \(d=0\) 时取 \(s=rv^p\)，其余直接相除。故初态 \((2,1,1,0)\bmod p\) 周期性返回。取该周期与六的任意正公倍数作为 \(i\)，则 \(v_i,d_i>0\) 且都模 \(p\) 等于一，(16) 的重建式给第一情形本原点。两组无穷族均有 \(H-y=1\) 及 \(H/2<x\)；真实费马点在后一个范围必须满足 \(H-y>H/(p2^p)>1\)。故本结论精确检验完整整数整除的独立效力。

第二情形的野坐标还可放在较大的正坐标 \(y\)。取 (17) 中 \(i=10,22,34,\ldots\)，此时 \(d_i,v_{i+1}<0\) 且 \(v_p(d_i)\ge3\)。现在取 \(v=-d_i,\ d=-v_{i+1},\ u=1\)，有 \(d>2pv>0\)。令 \(H=(d^p+v^p/p+1)/2,\ x=H-v^p/p,\ y=H-1\)。所需的 \(v\mid d^p-1\) 即 \(d_i\mid1+v_{i+1}^p\)；\(d\mid1+v^p/p\) 即 \(v_{i+1}\mid1-d_i^p/p\)。二者在奇素处的完整重数都由交换到 \(v_{i+1}\) 后的中间态给出。在 \(2\) 处，\(v\) 为偶、\(d\) 为奇，而 \(v_2(d^p-1)=v_2(1+v_{i+1}^p)=1+v_2(v)\)，所以 \(v_2(y)=v_2(v)\)。故三根保留完整重数，尤其 \(v_p(y)=v_p(v)\ge3\)。\(H,x\) 模 \(p\) 均为一。本原性、实数次序和严格正的幂和误差与前述证明相同。

这些交换始终留下一个根为一，故不能靠调换大小位置得到野 \(x\)。事实上 \(0<x<y<H\) 时有 \(x+y>1,\ H-x>H-y\ge1\)，故只可能 \(H-y=1\)。若 \(p\mid x\)，则完整根条件要求 \(u^p=p(H-y)=p\)，与整数性矛盾。

<a id="cofactor-norms-on-the-three-root-cover"></a>

## 三根覆盖上原费马幂乘积的范数障碍

固定 \(p\ge5,\ h\ge2,\ 1\le m_s\le h\)，令 \(\zeta=\zeta_{p^h}\)。在三根覆盖上选取一条边 \(i\)，按 \((j,k,i)\) 排列坐标，取仿射片
\[
 (a_j,a_k,a_i)=(U,1-U,-v),\quad U^p+(1-U)^p=v^p,\quad
 (L_j,L_k,L_i)=(1-U-v,U-v,1).
\]
在 \(K_h(p^{1/p})\) 上添入 \(L_j,L_k\) 的 \(p\) 次根，因而全部四种标记都可取 \(t_s^p=\delta_sL_s\)。写 \(\mathcal R_s=a_s/t_s,\ x_s=-a_s/L_s\)。这里的 \(\mathcal R_s\) 是带符号的函数。符号及根的选择不影响下文的非 \(p\) 次幂判据。此片是把指定线性因子归一为一后的三根模型。幂级数与范数均以这个数域为常数域。[三根曲线及其几何不可约性](FERMAT_THREE_LINEAR_ROOT_COVER_AND_FIXED_PRIME_MASS.md)

令 \(b=h+1,\ \eta=\zeta_{p^b},\ \eta^p=\zeta\)，在 \(v=\eta\) 取 (11) 的根 \(u\)。写 \(K=K_b,\ H=K(u)\)，并写 \(E=H(p^{1/p},L_j(u,\eta)^{1/p},L_k(u,\eta)^{1/p})\)。选择这组根给覆盖上一个闭点，其剩余域为 \(E\)。\(P'(u)\ne0\)，因为 (11) 的 \(P\) 在零特征不可约。所有 \(L_s\) 在此非零，添入根的覆盖在此不分歧。故该闭点光滑，\(v^p-\zeta\) 是局部参数；在剩余域中，它在所选根处的导数为 \(p\eta^{p-1}\ne0\)。令
\[
 \mathcal Z=\frac{\prod_s(\zeta-x_s^p)}{\zeta(\zeta-1)^2}.
\]
其在该闭点的消失阶恰为一。事实上 \(x_i=v\)。在 \(H\) 的野赋值按 (11) 后的方式整值化，\(v_H(x_j-1)=v_H(x_k-1)=e-1>p-1\)，其中 \(e=(p-1)p^{b-1}\)。每个满足 \(y^p=\zeta\) 的 \(y\) 均有 \(v_H(y-1)=p-1\)，故另外两因子非零。分母与 (H80) 的各个线性因子分母在这条水平除子处均为单位。

(H80) 中的整数最大公因数来自整数点的本原化，不作为曲线上的函数；在下文有限素模型中各坐标与线性和均为单位，故这些因子不改变当地赋值。

每个 \(\mathcal R_s\) 的剩余都不是 \(E\) 中的 \(p\) 次幂。对 \(s=j,k\)，(12) 给 \(\mathrm N_{H/K}(\delta_sL_s)\) 模 \(p\) 次幂的类为 \([p]^{-1}\) 或 \([p]^{-2}\)，二者都非平凡。取 \(\sigma\in\operatorname{Gal}(E/H)\) 使 \(\sigma(t_s)/t_s=\zeta_p\)。若 \(a_s/t_s=w^p\) 于 \(E\)，则 \((\sigma w/w)^p=\zeta_p^{-1}\)，所以 \(\sigma w/w\) 为 \(H\) 中的 \(p^2\) 阶单位根；对 \(\sigma\) 作 \(p\) 项乘积与 \(\sigma^p=1\) 矛盾。若 \(s=i,\delta_i=p\)，同一论证用 \(p\notin H^{\times p}\)，这是因为 \([H:K]=p-1\) 且 \(p\notin K^{\times p}\)。

若 \(s=i,\delta_i=1\)，所需剩余类是 \([-\eta]=[\eta]\)。若 \(\eta\in E^{\times p}\)，Kummer 理论把它在 \(H^\times/H^{\times p}\) 中的类放入 \([p],[L_j],[L_k]\) 张成的空间。取 \(\mathrm N_{H/K}\) 并用 (12)，便有 \([\eta]\in\langle[p]\rangle\) 于 \(K^\times/K^{\times p}\)。然而 \(\eta^{1/p}\notin K\)，而 \(K(p^{1/p})\ne K_{b+1}\)，因为实非正规域 \(\mathbf Q(p^{1/p})\) 不能嵌入阿贝尔扩张 \(K_{b+1}/\mathbf Q\)。这排除了剩余一种情形。

于是对每种标记和每个 \(s\)，在该曲线的函数域添入 \(\mathcal R_s^{1/p^{m_s}}\) 后，上述水平素处不分歧，剩余次数恰为 \(p^{m_s}\)：在 \(E\) 中该二项式给出满次数 Kummer 扩张，导数为单位。局部范数的赋值必须被这个次数整除。因此 \(\mathcal Z\) 在上述三个函数域扩张中分别都不是范数，其零除子在此也不是整除子的范数。这排除了单凭通用三根方程构造 (H80) 所需范数恒等式的路线。这个赋值论证保留了数域常数。[局部范数与剩余次数](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

在有限素处也能取得同一障碍。对主稿范围 \(p\ge37\)，四种标记的三个 \(\mathcal R_s\) 共有至多六个不同剩余 \(p\) 次幂类。上面的证明给出六个非零类。按 (12) 后的线性代数及 Chebotarev 论证选择同时检测它们的自同构，并合入 (14) 的两个二次字符，可得正密度的有理素 \(\ell\equiv1\bmod p^{h+1}\)。在同一剩余点的各标记中，三个余因子都不是 \(p\) 次幂。按 (13) 令 \(v=\eta-\ell\) 并提升 \(U\) 和所有根；三坐标与全部线性因子均为 \(\ell\) 进单位。这些是局部本原点。在 \(K_h\) 的全部 \(\ell\) 上素中，只有 \(\zeta\mapsto\bar\eta^p\) 的定向素出现在 (H80) 的乘积中，重数为一。另两条比值的阶为偶数；边 \(i\) 则有 \(v_\ell(v^p-\eta^p)=1\)。因此这一处对三个余因子扩张均给出满剩余次数 \(p^{m_s}\)。取 \(v=\eta-\ell^n\) 可把重数改为任意指定的 \(n\ge1\)。这些点的 \(m_s\) 是预先固定的层数；真实整数点还以自身在 \(p\) 处的余因子决定 (H78) 的层数。局部实现也不决定实际全部带标记素的乘积。

作为直接复算，取 \(p=5,\ h=2,\ \ell=21001\)，模 \(\ell\) 的原根为 \(11\)。取 \(\eta=11^{168\cdot123}=5467,\ \zeta=\eta^5=17055,\ u=362\)，则 \((L_j,L_k,L_i)=(15173,15896,1)\)，\(P'(u)=20486\)。两条旁边的比值分别为 \(1391,18907\)，阶均为 \(7000\)。表中最后一列是三份带符号余因子 \(a_s/t_s\) 的 \(4200\) 次幂；所有项均非一。秩二类群或全局费马点均未参与这项检验。

| \((\delta_j,\delta_k,\delta_i)\) | \((t_j,t_k,t_i)\) | \((\mathcal R_j^{4200},\mathcal R_k^{4200},\mathcal R_i^{4200})\bmod21001\) |
| --- | --- | --- |
| \((1,1,1)\) | \((773,755,1)\) | \((17265,18938,13032)\) |
| \((5,1,1)\) | \((1619,755,1)\) | \((13767,18938,13032)\) |
| \((1,5,1)\) | \((773,2179,1)\) | \((17265,17265,13032)\) |
| \((1,1,5)\) | \((773,755,5714)\) | \((17265,18938,18938)\) |

**常数域的下降代价。** 设 \(k=K_h(p^{1/p})\)，且在有限常数扩张 \(k'/k\) 后，所选余因子的范数公式成立。曲线几何整，常数扩张在水平素处不分歧。写 \(E\otimes_k k'=\prod_\nu E_\nu\)，则 \(\sum_\nu[E_\nu:E]=[k':k]\)。每个分量上 \(\mathcal Z\) 的赋值仍为一，故 \(E_\nu\) 必须含有 \(\mathcal R_s(u,\eta)^{1/p^{m_s}}\)，于是 \(p^{m_s}\mid[k':k]\)。若在原图上 \(s=j\) 或 \(k\)（两条旁边），甚至加入任意有限阿贝尔数域常数也不能得到范数。事实上取包含 \(K\) 的有限阿贝尔数域 \(A/\mathbf Q\)，并令 \(\Omega\) 为 \(H/K\) 的正规闭包。其次数整除 \((p-1)!\)。若 \(\delta_s L_s\) 在 \(AH\) 中是 \(p\) 次幂，取全部 \(H/K\) 共轭就在 \(A\Omega\) 中为 (12) 的范数取得 \(p\) 次根，迫使 \(p^{1/p}\in A\Omega\)。但 \(p^{1/p}\notin A\)，且 \([A\Omega:A]\) 与 \(p\) 互素。故上面的 \(\sigma^p\) 论证在 \(AH\) 和 \(AE\) 间继续成立。

将**归一化曲线**的常数扩至 \(\overline{\mathbf Q}\) 则确有范数解。由 Tsen 定理，其一维函数域为 \(C_1\) 域。对次数 \(d\) 的函数域扩张，齐次范数方程 \(N(Y)-\mathcal Z T^d=0\) 在 \(d+1\) 个变量中存在非零解，而 \(T=0\) 会迫使 \(Y=0\)。这个解可以除以 \(T\)；上面的水平素给出下降至原常数域的障碍。若改为保留自由尺度的**仿射锥**，令 \(a_s\mapsto\lambda^p a_s,\ t_s\mapsto\lambda t_s\)，则 \(\mathcal Z\) 不变而余因子变成 \(\lambda^{p-1}\mathcal R_s\)。在上述水平除子上 \(\lambda\) 是独立变量，新余因子的剩余在 \(\lambda=0\) 赋值 \(p-1\)。故这个二维模型即使在代数闭常数域上，仍保留相同的非范数结论。整数本原性另行固定尺度。[Tsen 定理，Stacks Project 59.67.10](https://stacks.math.columbia.edu/tag/03RD)

固定归一化图的第 \(i\) 边也不能通过加入阿贝尔常数取得范数。若 \(\delta_i=p\)，上述 \([A\Omega:A]\) 与 \(p\) 互素还说明 \(p\notin(AH)^{\times p}\)，可直接用旋转 \(t_i\) 的自同构。若 \(\delta_i=1\)，改用另一边 \(k\) 的简单零点。在 \(L'_k=1\) 的临时坐标（撇号表示归一化前的数据）中，\(i\) 是旁边。由 \(\lambda^p=1/L'_i\) 将坐标乘 \(\lambda^p\)、根乘 \(\lambda\)，即回到原图 \(L_i=1\)；所需的 \(\lambda\) 已在该闭点的剩余根域中。原来第 \(i\) 边的余因子此时取值 \(a'_i/L'_i=-x'_i\)，容许乘一个 \(p\) 次单位根。归一化不改变 \(\mathcal Z\) 的简单零点。

若 \(x'_i\) 在与 \(A\) 合成的剩余根域中为 \(p\) 次幂，则它在 \(AH\) 的类属于 \([p]\) 及两条旁边线性因子类张成的空间。在 \(A\Omega\) 中取全部 \(H/K\) 共轭的乘积。由 (12)、(14)，得到 \(\theta=(1-\eta^p)p^a\in(A\Omega)^{\times p}\) 对某个 \(a\in\mathbf Z\) 成立，因次数与 \(p\) 互素，遂有 \(\theta\in A^{\times p}\)。然而在 \(K_0=\mathbf Q(\eta^p)\) 的唯一野素，\(\theta\) 的整值赋值模 \(p\) 等于一。若 \(y^p=\theta\) 且 \(y\in A\)，则 \(K_0(y)/\mathbf Q\) 阿贝尔；\(K_0(y)/K_0\) 的生成元 \(\tau(y)=\zeta_p y\) 与复共轭 \(\iota\) 可交换，故 \(y\iota(y)\in K_0\)。它的 \(p\) 次幂是 \(\theta\iota(\theta)\)，在同一野素的赋值模 \(p\) 等于二，矛盾。故即使把任意阿贝尔数域与原常数域合成，三份余因子各自仍有水平素排除范数公式。

<a id="separating-two-cyclotomic-values-on-the-fermat-curve"></a>

## 费马曲线上两条边的圆分取值

设 \(p\ge5\) 为素数。在特征零费马曲线上，令 \(x_i=-a_i/L_i,\ L_i=\sum_{s\ne i}a_s\)。若某个 \(x_i\) 的阶恰为 \(p^n,\ n\ge2\)，则另两条边的比值均不可能是 \(p\) 幂阶单位根。假设有两条边同时取这样的单位根，选较高阶者 \(t=x_i\)，设其阶为 \(p^n\)，写 \(u=x_j=t^d\)。令 \(L_i=1\)，则 \((a_i,a_j,a_k)=(-t,s,1-s)\)。费马方程及第 \(j\) 个比值给出
\[
 s^p+(1-s)^p=t^p,\qquad s(1-u)=u(t-1).
\]
若 \(u=1\) 则 \(t=1\)，而 \(s=0,1\) 又将给出 \(t^p=1\)，故均被排除。于是 \(s\in K_n=\mathbf Q(t)\)。关于 \(s\) 的方程在 \(K_{n-1}=\mathbf Q(t^p)\) 上次数为 \(p-1\)，而 \([K_n:K_{n-1}]=p\)，故 \(s\in K_{n-1}\)。但 \(s+(1-s)t^d-t^{d+1}=0\) 的三项系数均非零，指数 \(0,d,d+1\) 模 \(p\) 不可能全同。至少一个剩余类只出现一次，这与 \(1,t,\ldots,t^{p-1}\) 在 \(K_{n-1}\) 上线性无关冲突。(11)–(12) 的局部不可约性也直接给出 \(s\notin K_n\)。[纤维多项式及其牛顿多边形](#maximal-symbols-on-one-layer)

**底层商经投影后的除子。** 取 \(\zeta=\zeta_p,\ Y_x(z)=(z-x)/(1-zx)\)，置
\[
 h=\prod_{i=1}^3\frac{Y_{x_i}(\zeta)}{Y_{x_i^p}(\zeta)},\qquad
 h_\omega=\prod_{a=1}^{p-1}\sigma_a(h)^{c_a},\quad
 c_a\equiv a^{-1}\pmod p,\quad \sigma_a(\zeta)=\zeta^a .
\]
固定 \(t^p=\zeta\)，取 \(x_i=t\) 的纤维。此纤维有 \(p-1\) 个简单点。事实上，\(s^p+(1-s)^p\) 的临界值是 \((1+\rho)^{1-p}\)，其中 \(\rho^{p-1}=1,\ \rho\ne-1\)。复共轭使此式乘以 \(\rho^{p-1}=1\)，故临界值为实数，而 \(t^p=\zeta\) 非实，所以 \(x_i-t\) 在每一点都是局部参数。该处各坐标与 \(L_s\) 均非零：上面已排除 \(s=0,1\)，若 \(s=t,1-t\) 则有 \((1-t)^p=0\)。由两边分离，另两条边避开所有 \(p\) 幂阶单位根。由于 \(t\) 的阶为 \(p^2\)，第 \(i\) 边在每个 \(\sigma_a(h)\) 中的分子均为单位。该边的分母在 \(a=1\) 时为单零，在 \(a=p-1\) 时为单极，其余均为单位。因此
\[
                  v(h_\omega)=-c_1+c_{p-1}\equiv-2\pmod p .
\]
在所选图中，每个原线性因子 \(a_j+\zeta^d a_k\) 在此处均为单位，因为费马等式会把该因子的消失化为 \(a_i=0\)。任意边及任意共轭均如此。各个 \(\delta_sL_s\) 是单位，故加入标记的 \(p\) 次根在这些特征零素位均不分歧。于是将 \(h_\omega\) 乘以原线性因子的任意整数幂，无论在原曲线还是标记覆盖上，其除子均无法被 \(p\) 整除。这个计算排除了这种形式的普适恒等式。个别整数点的特化仍可能带来额外相消。

**两条固定层的有效公因数界。** 在两种情形的本原假想整数点处，将 \(x_i=A_i/B_i\) 写成既约正分数，置 \(T_{i,n}=\Phi_{p^n}(A_i,B_i)\)，其中使用齐次分圆多项式。固定 \(n,d\ge1,\ \max(n,d)\ge2\)，取 \(i\ne j\)。交换指标使 \(n=\max(n,d)\)。设
\[
 P(t,u)=[u(t-1)]^p+(1-ut)^p-t^p(1-u)^p,\qquad
 E_{p,n,d}=\left|\prod_{\operatorname{ord}(t)=p^n}
                      \prod_{\operatorname{ord}(u)=p^d} P(t,u)\right|.
\]
该积是 Galois 不变的代数整数，故为有理整数；若有因子为零，取 \(s=u(t-1)/(1-u)\) 即与开头的两式冲突，故该整数非零。此时 \(\gcd(T_{i,n},T_{j,d})\mid p E_{p,n,d}\)。为核对重数，取 \(q\ne p\)，设 \(q^e\) 同时整除两值。各既约分子与分母在 \(q\) 处均为单位，两个剩余比值的阶分别为 \(p^n,p^d\)。分圆单根给出 \(\mathbf Q_q\) 中有相应阶的提升 \(t,u\)，使 \(x_i\equiv t,\ x_j\equiv u\bmod q^e\)。由 \(p^n\mid q-1\)，可在 \(K_n\) 的同一个嵌入中辨认这两个根。上述两个原方程给出有理恒等式 \(P(x_i,x_j)=0\)，故 \(P(t,u)\) 模 \(q^e\) 为零，遂有 \(q^e\mid E_{p,n,d}\)。在 \(p\) 处，互素整数对的齐次分圆值由 LTE 只有零或一阶的赋值。所得界对每对固定层均有效，其中常数依赖这两层。


**两个底层及坐标尖点。** 当 \(n=d=1,\ p\ge37\) 时，两条边同时取 \(p\) 阶单位根的几何点只可能有 \(t,u=t^{-1}\)，上面的归一坐标随即满足 \(s=1\)。为证此式，固定 \(t=\zeta\)，写 \(u=\zeta^j\)，令 \(f_b=(1-\zeta^b)^p\)，指标按模 \(p\) 计。原多项式方程成为 \(f_{1+j}=f_1+f_j\)，并有 \(f_{-b}=-f_b\)。先设 \(j\ne-1\)。选取 \(\mathbf F_p^\times\) 的忠实乘法特征 \(\chi\)，使其取值在所选 \(p\) 进嵌入下约化为原自变量。和 \(B=\sum_{b\ne0}\chi(b)^{-1}f_b\) 非零，因为除以 \((1-\zeta)^p\) 后，各加数在剩余域中为 \(\chi(b)^{-1}b^p=1\)。先对不带权原等式作用每个 \(\zeta\mapsto\zeta^b\)，再乘以 \(\chi(b)^{-1}\) 求和。除以 \(B\)，得到 \(\chi(1+j)=1+\chi(j)\)。在复嵌入中，两个特征值模长均为一，故 \(\chi(j)\) 是本原三次单位根。由忠实性得 \(j^2+j+1=0\bmod p\)，原等式成为 \(f_1+f_j+f_{j^2}=0\)。

取共轭 \(\zeta\mapsto\exp(2\pi i (p-1)/(2p))\)。对 \(b=j,j^2\)，取它在 \((-p,p)\) 内唯一的奇整数代表 \(L\)。因正整数 \(L^2+L+1\) 被 \(p\) 整除，有 \(|L|\ge\sqrt p-1\)。由 \([0,\pi/2]\) 上的 \(\cos z\le e^{-z^2/2}\)，得
\[
 |f_b|/2^p=\cos(\pi L/(2p))^p
 \le \exp[-\pi^2(1-1/\sqrt p)^2/8]<0.43 .
\]
另一方面，由 \(\cos z\ge1-z^2/2\) 与伯努利不等式，\(|f_1|/2^p=\cos(\pi/(2p))^p\ge1-\pi^2/(8p)>0.96\)，与三角不等式冲突。剩下的 \(j=-1\) 确实满足方程，正好对应所述尖点。

在 \(E_{p,1,1}\) 的乘积中删去所有 \(tu=1\) 的对，所得值记为 \(E^*_{p,1,1}\)。上面已证这是正整数。沿用 \(R_k=|a_k|/g_k\)，其中 \(g_k\) 是 \(\delta_k L_k\) 的整数根绝对值。对两种情形的每一对边，均有
\[
 R_k\mid\gcd(T_{i,1},T_{j,1})\mid pR_k E^*_{p,1,1}
                       \qquad(\{i,j,k\}=\{1,2,3\}).
\]
在 \(q\nmid p a_1a_2a_3S\) 处，先前的提升保留完整共有重数。此时 \(x_ix_j-1=-a_kS/(L_iL_j)\) 是单位，故连剩余域中也不可能 \(tu=1\)，所以公因数在 \(p a_1a_2a_3S\) 外的全部部分整除 \(E^*_{p,1,1}\)。在 \(q\ne p,\ q\mid g_s\) 的坐标素处，\(x_s\) 有极点，另两个比值因 \(q\mid S\) 约化为一；而在坐标外的 \(S\) 的素位，三个比值全为一。这些温和素均无贡献。若 \(q\mid R_s\)，第 \(s\) 边的比值为零，故 \(s=i,j\) 时不能共有。最后设 \(q^e\Vert R_k\)，令 \(D=a_k/a_j\)，则 \(v_q(D)=e\)。由于 \(a_i+a_j=L_k\) 是单位，\(-a_i/a_j\bmod q\) 的阶恰为 \(p\)。由费马方程与 \(q\ne p\)，其提升 \(\xi\in\mu_p\) 满足 \(-a_i/a_j=\xi+O(q^{pe})\)。于是 \(x_i=(\xi+O(q^{pe}))/(1+D)\) 给出 \(v_q(x_i-\xi)=e\)；交换 \(i,j\) 得 \(x_j-\xi^{-1}\) 也恰有此赋值。其余分圆因子均为单位，故 \(T_{i,1},T_{j,1}\) 在这里的赋值都恰为 \(e\)。野素的贡献如上至多为 \(p\)。[坐标支撑与完整重数 (H9)](INDEPENDENT_PROOF_GAP_AUDIT.md#complete-cofactors-in-one-real-cyclotomic-norm)

