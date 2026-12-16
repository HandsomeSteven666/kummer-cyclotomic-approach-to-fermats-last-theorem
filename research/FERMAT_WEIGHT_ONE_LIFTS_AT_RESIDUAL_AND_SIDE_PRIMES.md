# 原费马因子在权一塔的高层 Frobenius

续稿将式 (3) 的圆分修正写成次数 \(p\) 实子域的全局单位，并用另一项开根互反式消去有理 \(p\) 的贡献。最低深度的每条原侧边都强迫一颗素在上层单位群的剩余矩阵达到秩 \(p-2\)。三个余因子也各有独立的重数界。[原边与余因子的新互反及全单位群，第 2、6 节](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

设 \(p\ge11\) 为素数，\(K=\mathbb Q(\xi)\)，\(\xi=\zeta_p\)。算术 Frobenius 在剩余域取范数次幂。本文先给出权一塔各层的有限域公式，再将它代入假想本原整数解 \(a^p+b^p+c^p=0\) 的原理想。第二情形在最低深度强迫两条原线性边各含一颗在第二层不分裂的素，有两条指定幂行时，还能在另外一组互素整数上强迫两颗这样的素。第一情形得到一组取决于剩余比值的有限深度，以及各高度上携带该深度的实际素因子。

## 1. 只在 \(p\) 分歧的权一塔

记 \(\Delta=\mathrm{Gal}(K/\mathbb Q)\)，\(\omega\) 为 Teichmüller 特征，\(E=(p-1)^{-1}\sum_d\omega(d)^{-1}\sigma_d\)，\(G=E(\xi^{-1})\)，\(\pi=1-\xi\)。有 \(G/\pi\equiv1\bmod\pi\)。对远离 \(p\) 的理想采用加法坐标 \(\Lambda\)，其在 \(p\) 进单位主元 \(v\) 上满足
\[
             \Lambda((v))=-E\log_p(v)/(pG).                         \tag{1}
\]
这个坐标也给出 \(K_\pi^\times\) 中单位上的函数 \(\Lambda_p(v)\)。其整性来自 \(E\log U_2=pG\mathbb Z_p\)。Stickelberger 消去子给出普通 \(p\) 类群的 \(\omega\) 分量为零，全局单位的奇分量只有单位根。因此权一的整条射线类群商为 \(\mathbb Z_p\)，首层是 \(K(p^{1/p})\)。这同时给出各有限层的唯一性。[射线类群证明，第 6 节式 (7)](FERMAT_SECOND_RADICAL_AND_BERNOULLI_DIGITS.md) · [Milne，局部及整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

下面构造该塔的整系数根式。取 \(N=p^n,m=p^{n-1},s=1+p,\ F_n=\mathbb Q(\eta)\)，其中 \(\eta\) 的阶为 \(N\)，\(\eta^m=\xi\)。令 \(\sigma(\eta)=\eta^s\)，\(\Delta_n\) 为模 \(N\) 的 Teichmüller 子群。置
\[
 b=\prod_{d\in\Delta_n}(1-\eta^d),\quad b_i=\sigma^i b,\quad
 U=\prod_{i=0}^{m-1}b_i^{s^{m-1-i}},\quad
 k=(s^m-1)/N,\quad R=\prod_{i=0}^{m-1}b_i^{(s^{m-1-i}-1)/p}.
\]
这里 \(\prod_i b_i=p\)，\(U=pR^p\)，\(\sigma U=U^s/b^{Nk}\)。\(p\) 在 \(F_n\) 不是 \(p\) 次幂，因为若是，则非正规域 \(\mathbb Q(p^{1/p})\) 将包含于阿贝尔扩张 \(F_n/\mathbb Q\)。故 \(w^N=U\) 给出次数 \(N\) 的 Kummer 扩张。两个自同构
\[
 \gamma|_{F_n}=1,\quad \gamma w=\eta w,\qquad
 S|_{F_n}=\sigma,\quad Sw=w^s/b^k
\]
交换，且 \(S^m w=w^{s^m}/U^k=w\)。故在 \(K\) 上群为 \(C_N\times C_m\)。\(\Delta_n\) 可固定 \(w\) 提升，它中心化 \(S\) 并以权一作用于 \(\gamma\)。扩张在 \(p\) 外不分歧，因为所有根式因子在这些素处均为单位，次数是 \(p\) 幂。因此 \(F_n(w)^{\langle S\rangle}\) 正是唯一的权一次数 \(N\) 层。元素 \(w^m/R\) 的 \(p\) 次方为 \(p\)，\(\gamma\) 作用的乘子为 \(\xi\)；\(S\) 固定它，可由 \(\sigma R=R^sp^{(s-1)/p}/b^{mk}\) 直接核实。

在相邻层取 \(\eta_{n+1}^p=\eta_n\)。由 \(N_{F_{n+1}/F_n}(b_{n+1})=b_n\) 和 \(s^m\equiv1\bmod N\)，将上层的乘积按下标模 \(m\) 合并可得 \(U_{n+1}/U_n\in F_{n+1}^{\times N}\)。故上层的 \(\gamma\) 限制到下层仍是所选生成元。记相应的加法坐标为 \(c_\infty\)，\(c_n=c_\infty\bmod p^n\)。存在固定单位 \(v\) 使 \(c_\infty=v\Lambda\)，且 \(v\equiv1\bmod p\)。为核对符号，取有理整数 \(u\) 及局部单位 \(x=1+u\pi^p\)。\(p/\pi^{p-1}\equiv-1\bmod\pi\) 给出 \(\Lambda((x))\equiv u\bmod p\)。在 \(x\) 的 \(p\) 次根中置 \(x^{1/p}=1+\pi Y\)，剩余方程为 \(Y^p-Y=\bar u\)，算术 Frobenius 在 \(x^{1/p}\) 上的乘子为 \(\xi^{-\bar u}\)。当地 \(v_\pi(p)=p-1\)，故 \(p\) 的互反元在此根上的乘子为 \(\xi^{\bar u}\)。由 Hilbert 符号的交错性和乘积公式，理想 \((x)\) 的算术 Artin 在 \(p^{1/p}\) 上的乘子也是 \(\xi^{\bar u}\)。取 \(u=1\) 即校准首位。以下只在**首个非零位**替换两个坐标。

## 2. 任意素的有限域公式

给定 \(\mathfrak q\nmid p\)，写 \(Q=N\mathfrak q\)，在其上选择 \(\eta\) 的剩余嵌入。取 \(0\le j<m\) 使 \(Q\equiv s^j\bmod N\)，并写 \(C_j=\prod_{i=0}^{j-1}b_i^{s^{j-1-i}}\)，\(C_0=1\)。因 \(S^jw=w^{s^j}/C_j^k\)，将 \(w^Q\) 与 \(\gamma^{c_n(\mathfrak q)}S^jw\) 比较，得到
\[
 \boxed{\ \eta^{s^j c_n(\mathfrak q)}=
              U^{(Q-s^j)/N}C_j^k\ } .                               \tag{2}
\]
两端在 \(F_n\) 的剩余域中计算。负指数合法。这包括 \(\mathfrak q\) 在圆分层有非平凡剩余次数的情形。

特别取一次素 \(\mathfrak q\) 位于 \(q\equiv1\bmod p^2\) 上，标记为 \(\xi=z\)。取 \(\theta^p=z\) 于 \(\mathbb F_q\)，并令
\[
 F(\theta)=\prod_{i=0}^{p-1}
 \left(\prod_{d\in\Delta_2}(1-\theta^{d s^i})\right)^{p-1-i}.
\]
若 \(p^{(q-1)/p}=1\bmod q\)，则
\[
 \boxed{\ z^{c_2(\mathfrak q)/p}
       =p^{(q-1)/p^2}F(\theta)^{(q-1)/p}
       =(\beta F(\theta))^{(q-1)/p},\qquad \beta^p=p.\ }             \tag{3}
\]
确实，式 (2) 中 \(j=0\)，且 \(U\equiv pF(\theta)^p\) 模乘法群的 \(p^2\) 次幂，因为 \(s^i\equiv1+pi\bmod p^2\)。将 \(\theta\) 替为 \(\theta^s\) 时 \(F(\theta^s)/F(\theta)=p/b^p\)。因此右端与 \(\theta,\beta\) 的选择均无关。仅检验 \(p^{(q-1)/p^2}\) 会丢掉第二因子。

### 圆分分裂与任意有限族底域根式仍允许所有高层读数

对任意 \(n\ge2\)、任意有限组 \(u_1,\ldots,u_r\in K^\times\)、任意给定整数 \(D\ge1\)，以及任意两数 \(A,B\bmod p^{n-1}\)，存在无穷多有理素 \(q\equiv1\bmod\operatorname{lcm}(D,p^n)\)，可选一个标记 \(\bar\eta=\eta\bmod q,\ z=\bar\eta^{p^{n-1}}\)，使所有 \(u_i\) 在该处都是 \(p\) 次幂，且
\[
       p^{(q-1)/p^n}=\bar\eta^{pA},\qquad
       c_n(\mathfrak q)=pB\bmod p^n .
\]
当 \(n=2\)，第一式的右端就是 \(z^A\)。这同时说明 \(p\) 本身总为 \(p\) 次幂。两读数可独立指定，甚至可令所有 \(u_i\) 的全部共轭也分裂。

证明。写 \(M=F_n(p^{1/p^n})\)，\(T=F_n(w)=F_nL_n\)，\(L_n\) 是权一第 \(n\) 层。取实根 \(p^{1/p^n}\)。在 \(M/K\) 上，\(\sigma\) 可固定实根提升，且共轭作用把 Kummer 生成元 \(\delta\) 送到 \(\delta^{1+p}\)。故交换子群恰为 \(\langle\delta^p\rangle\)，最大阿贝尔子域是 \(H=F_n(p^{1/p})\)。因 \(T/K\) 阿贝尔且含 \(H\)，有 \(T\cap M=H\)，所以 \(\mathrm{Gal}(MT/H)\simeq C_{p^{n-1}}\times C_{p^{n-1}}\)。进一步，\(MT/K\) 的交换子群投影到 \(\mathrm{Gal}(M/K)\) 的整个交换子群，而它固定 \(T\)；比较阶得 \(MT/K\) 的最大阿贝尔子域恰为 \(T\)。

将所有 \(u_i\) 的共轭及 \(p\) 的 \(p\) 次根合成到 \(K\) 上的初等阿贝尔扩张 \(P\)。令 \(Z=P F_n\mathbb Q(\mu_D)\)。则 \(Z/K\) 阿贝尔，且含 \(H\)。对任意 \(g\in\mathrm{Gal}(Z/K)\)，复共轭 \(\iota\) 的交换子 \(\iota g\iota^{-1}g^{-1}\) 在圆分部分平凡，在 \(P\) 上的阶整除 \(p\)，因而自身的阶整除 \(p\)。若 \(Z\cap MT\) 大于 \(H\)，它包含在 \(T\) 中。由于 \(T/H\) 循环，它必含 \(F_n L_2\)。但在后者上，存在阶 \(p^2\) 的权一生成元，复共轭使其取逆，所得交换子的阶为 \(p^2\)，与 \(Z\) 上的界矛盾。故 \(Z\cap MT=H\)。现在 \(MT/H\) 上的任意指定元素可同时在 \(Z\) 上取恒等，在 \(MTZ/\mathbb Q\) 中取这一元素的 Frobenius 共轭类。Chebotarev 定理和上方素的选择给出所需标记及无穷多 \(q\)。在实根上的乘子正是 \(p^{(q-1)/p^n}\)，在 \(w\) 上由 (2) 给另一读数。这一结论控制可由分裂条件选取的素。式 (4) 中额外的整除 \(q\mid d+\xi c\) 会将 \(q\) 限定在原坐标的有限支撑上，必须另用整数信息。[射线类域与 Chebotarev 密度定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 第二情形的两条原线性边

设 \(p\mid c\)，\(h=v_p(c)\ge3\)，\(v_p(a+b)=ph-1\)，\(p(a+b)=n_0^p\)。对 \(d=a,b\) 以 \(f\) 表示另一个 \(p\) 单位坐标，写 \(f+c=m_f^p\)。设 \(J_d^p=(d+\xi c)\)，\(e_q=v_{\mathfrak q}(J_d)\)，每个有理支撑素在此理想仅取 \(\xi=-d/c=z\) 的一颗素。于是 \(q\mid f\)，\(q\equiv1\bmod p^2\)，后一式用原侧因子的 Furtwängler 同余及 \(z\) 的阶为 \(p\)。[整数输入、根理想及式 (3)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

在这颗素处 \(\beta=-n_0/(m_f\theta)\) 满足 \(\beta^p=-pd/(cz)=p\)。因此原支撑的**每颗**素在权一首层分裂。其第二层读数完全由原整数给出
\[
 z^{c_2(\mathfrak q)/p}
   =\left(-\frac{n_0}{m_f}\frac{F(\theta)}{\theta}\right)^{(q-1)/p}.
                                                                         \tag{4}
\]
置 \(L(X)=\sum_{p\nmid r,\ r\ge1}\omega(r)X^r/r\)。由 \(E(\xi^{-r})=\omega(r)G\)、\(E(\xi^r)=-\omega(r)G\) 和 (1)，得
\[
        p^2\Lambda(J_d)=-L(-c/d),\qquad v_p(\Lambda(J_d))=h-2.       \tag{5}
\]
故 \(g_d=\min_{q\mid NJ_d}v_p(e_q)\le h-3\)。若 \(g_d=h-3\)，则对该边的实际重数有
\[
 \boxed{\quad \sum_{q\mid NJ_d}\frac{e_q}{p^{h-3}}\,
      \frac{c_2(\mathfrak q)}{p}
            \equiv \frac{c/p^h}{d}\pmod p .\quad}                    \tag{6}
\]
这是把 (5) 除以 \(p^{h-2}\) 后的首位，用到第 1 节的校准。特别在 **\(h=3\)**，两边总各有一颗 \(p\nmid e_q\) 且 (4) 不为一的实际素。两个右端模 \(p\) 互为负数，且支撑分别整除 \(b,a\)，所获有理素必不同。此结论对不规则指标数和幂行均无附加假设。任意 \(h\) 至少有一项 \(v_p(e_q)+v_p(c_\infty(\mathfrak q))\le h-2\)，其各层可由 (2) 检验。

### 同一组重数上的圆分读数

在 \(h=3\)，设 \(T_d=(c/p^3)/d\bmod p\)。每颗 \(q\mid NJ_d\) 有 \(q\equiv1\bmod p^2\)。将 (6) 与同一理想的有理范数比较，得到
\[
 \sum_q e_q\frac{c_2(\mathfrak q)}p=T_d,\qquad
 \sum_q e_q\frac{q-1}{p^2}=-T_d\qquad\text{于 }\mathbb F_p .       \tag{6a}
\]
为证后式，记 \(m_d^p=d+c\)，则 \(NJ_d=|f/m_d|\)。原整数的三阶局部幂条件给 \(d,f\in\mathbb Q_p^{\times p^3}\)，故 \(\log_p d,\log_p f\in p^4\mathbb Z_p\)。于是
\[
     p\log_p NJ_d=p\log_p f-\log_p(d+c)\equiv-c/d\bmod p^4.
\]
另一方面 \(p^{-2}\log_p NJ_d\equiv\sum_q e_q(q-1)/p^2\bmod p\)。[三阶局部幂和原侧余因子范数，第 4 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

因 \(\theta^{(q-1)/p}=z^{(q-1)/p^2}\)，对每个 \(k\in\mathbb F_p\)，用各自的 \(z\) 把
\[
    \left(-\frac{n_0}{m_f}F(\theta)\theta^{k-1}\right)^{(q-1)/p}
\]
写成指数，再按 \(e_q\) 求和，结果恰为 \((1-k)T_d\)。这里 \(k\) 的整数提升与 \(\theta\) 的选择均不影响指数。因此 \(k=1\) 给一条零式，其余每个 \(k\) 在原支撑上都必须有非零项。特别地，若某边在这两个读数中仅有一颗重数素于 \(p\) 的可见素，则它同时满足 \(v_p(q-1)=2\)、\(v_p(c_\infty(\mathfrak q))=1\)，且该处两个首位互为负数。若无这样的共同素，则至少两颗不同的素承担两种读数。

### 把相同深度的读数转到与 \(f\) 互素的整数

置 \(s_0=a+b,\ B_d=s_0+\xi(f+c)\)。有
\[
 B_d=(d+\xi c)+(1+\xi)f,\qquad
 (B_d)=J_d H_d,\qquad \gcd(NH_d,|f|)=1.                           \tag{6b}
\]
对 \(q\mid f\)，若一颗 \(\mathfrak q\mid q\) 整除 \(B_d\)，它必须整除 \(d+\xi c\) 且选取原标记。因 \(q\nmid d+c\)（否则 \(q\mid d,c\) 或该标记为一），费马分解在该处给 \(v_q(f)=e_q\)，而 \(v_{\mathfrak q}(d+\xi c)=pe_q\)。\(1+\xi\) 为全局单位，故 \(v_{\mathfrak q}(B_d)=e_q\)。反之 \(J_d\) 的每颗素都满足此式，证明 (6b)。若某素同时整除 \(s_0\) 和 \(f+c\)，代入费马式会使三个坐标模该素均为零，所以这两个整数互素。于是 \(B_d\) 的支撑全为一次素，每个有理素仍只取一颗，且 \(p\nmid NB_d\)。

对 \(t_f=s_0/(f+c)\) 有 \(p\Lambda((B_d))=L(-t_f)\)。所以
\[
 v_p(\Lambda(H_d)+\Lambda(J_d))=ph-2,\qquad
 v_p(\Lambda(H_d))=h-2.                                             \tag{6c}
\]
在 \(B_d\) 的**每颗**支撑素 \(q\) 上，\((-n_0/m_f)^p=p\xi\bmod\mathfrak q\)，故
\[
       c_1(\mathfrak q)=-(q-1)/p\bmod p.                            \tag{6d}
\]
也可在次数 \(p\) 的 \(K((p\xi)^{1/p})\) 中取 \(w^p=p\xi\)，直接核对 \(N_{K(w)/K}(n_0+m_fw)=pB_d\)。在 \(q\mid NJ_d\) 处唯一令 \(w\equiv-n_0/m_f\) 的素在此主元上的重数正是 \(e_q\)。

例如在 \(h=3\)，\(H_d\) 至少出现下列三种情形之一。其一，有 \(q\equiv1\bmod p^2\) 的重数素于 \(p\) 的素，它的权一第二层读数非零。其二，有 \(q\not\equiv1\bmod p^2\) 的素，其重数的 \(p\) 赋值恰为一。其三，至少有两颗不同的 \(q\not\equiv1\bmod p^2\) 的素，重数均素于 \(p\)。事实上 (6c) 给 \(v_p(\Lambda(H_d))=1\)；若首位和中有非零项，则至少有两项才能相消。若各首位项都为零，必有一项的加权赋值恰为一，按 (6d) 分成前两种。这里的余因子直接由原边的根理想切出，保留了 \(h-2\) 的深度。

### 所有深度的三次项

对 \(p\) 外理想设 \(\mathcal D(\mathfrak a)=\Lambda(\mathfrak a)+p^{-1}\log_p N\mathfrak a\)。这是取值于 \(\mathbb Z_p\) 的加法字符。每颗 \(J_d,H_d\) 上的标记素均满足 \(\mathcal D(\mathfrak q)\equiv0\bmod p\)，由 \(J_d\) 的双重首层分裂及 \(H_d\) 上的 (6d) 即知。对任意 \(h\ge3\)，两条原边与余因子分别有
\[
 \begin{aligned}
 p^2\mathcal D(J_a/J_b)
    &\equiv \frac{2(\omega(3)-1)}{3}(c/a)^3 \pmod {p^{3h+1}},\\
 p\mathcal D(H_a/H_b)
    &\equiv c/a-c/b \pmod {p^{h+1}} .                               \tag{6e}
 \end{aligned}
\]
因而相应赋值**恰为 \(3h-2\) 与 \(h-1\)**。相比之下，\(\Lambda(J_a/J_b)\) 和 \(p^{-1}\log_p N(J_a/J_b)\) 单独的赋值都是 \(h-2\)。这里必须采用 (1) 的完整规范化；从首位相同不能推出两个坐标在抵消以后的高位相同。

证明。写 \(x_d=c/d\)，\(x_a+x_b=c(a+b)/(ab)\) 的赋值为 \((p+1)h-1\)。由 \(NJ_d=|f/m_d|\)，
\[
 p\log_p N(J_a/J_b)
   =(p+1)(\log_p b-\log_p a)-\log_p(1+x_a)+\log_p(1+x_b).
\]
第一项的赋值为 \(ph-1\)，因 \(-b/a\in1+p^{ph-1}\mathbb Z_p\) 且该处首位非零。将 (5) 加入，置 \(\omega(n)=0\) 当 \(p\mid n\)。余下是 \(D(x_a)-D(x_b)\)，其中
\[
 D(X)=-L(-X)-\log_p(1+X)
       =\sum_{n\ge1}(1-\omega(n))(-X)^n/n.
\]
一次项为零，二次项含 \((x_a-x_b)(x_a+x_b)\)，三次项给第一式，其余满足 \(nh-v_p(n)\ge3h+1\)。\(p\ge11\) 保证 \(ph-1>3h\)。又 \(NB_d=(f+c)^{p-1}(1+t_f^p)/(1+t_f)\)，\(t_f=(a+b)/(f+c)\)。在模 \(p^{h+1}\) 的精度，\(\log_p N(B_a/B_b)\) 仅留下 \((p-1)(x_b-x_a)\)，而 \(p\Lambda((B_a/B_b))\) 被 \(p^{ph-1}\) 整除。代入 (6b) 并用第一式，即得第二式。特别地 \(H_a,H_b\) 的有理支撑并集中至少一项有 \(1\le v_p(\mathcal D(\mathfrak q))+v_p(e_q)\le h-1\)；两个支撑相交时应保留各自标记和重数。

### 两个新范数的公共部分有与坐标高度无关的界

设 \(q^k\mid\gcd(NB_a,NB_b)\)。两个标记在 \(\mathbb Z/q^k\mathbb Z\) 中可写为 \(z=-s_0/(b+c),\ w=-s_0/(a+c)=z^j\)，其中 \(z\) 有阶 \(p,\ 1\le j<p\)。这是因为分子分母互素，\(\Phi_p\) 在 \(q\ne p\) 只有简单根。由两个标记和 \(a+b=s_0\)，分别将 \(2a,2b,-2c\) 除以 \(s_0\)，得到 \(1+z^{-1}-w^{-1},\ 1-z^{-1}+w^{-1},\ 1+z^{-1}+w^{-1}\)。定义
\[
 T_j(X)=(1+X-X^j)^p+(1-X+X^j)^p-(1+X+X^j)^p,\qquad
 C_j=\big|N_{K/\mathbb Q}T_j(\xi)\big|.
\]
费马式给 \(T_j(z^{-1})=0\bmod q^k\)，故 \(q^k\mid C_j\)。\(T_j(\xi)\equiv 2-3^p\equiv-1\bmod(1-\xi)\)，所以没有零范数。由此
\[
    \gcd(NB_a,NB_b)\ \mid\ \operatorname{lcm}_{1\le j<p} C_j,
    \qquad 0<C_j\le3^{(p+1)(p-1)}.                                 \tag{6f}
\]
若 \(q\not\equiv1\bmod p^2\)，因 \(z/w=(a+c)/(b+c)=(m_a/m_b)^p\)，必有 \(z=w\bmod q\)，从而 \(j=1\)。这一整类素上的公共部分都整除单个显式整数 \(\big|N(2-(1+2\xi)^p)\big|\)。

**对全部非正则指数的有限排除。** 凡 \(p\ge11\) 为非正则素数，\(\gcd(NB_a,NB_b)\) 的每颗素因子都大于 \(10^6\)。为证此界，对每颗 \(q\le10^6\) 枚举 \(q-1\) 的全部素因子 \(p\ge11\)，总共 125747 对。写 \(m=(q-1)/p\)。当 \(p\nmid m\)，(6d) 给 \(z=(p^m)^{-m^{-1}\bmod p}\bmod q\)，剔除 \(z=1\)，只须检验 \((1+2z^{-1})^p=2\)。当 \(p\mid m\)，须先有 \(p^m=1\bmod q\)，余下 162 对。逐一遍历 \(x=z^{-1},y=w^{-1}\) 的全部本原 \(p\) 次根，检验 \((1+x-y)^p+(1-x+y)^p=(1+x+y)^p\)。整个范围唯一通过的是 \((q,p,z,w)=(148997,193,53073,53073)\)。直接计算偶指标 \(2,4,\dots,190\) 的 Bernoulli 数分子，均不被 193 整除，因此该指数正则。用 \(x=z^{-1}\) 的模 \(q^2\) 单位根提升还得到 \([2-(1+2x)^p]/q=128802\bmod q\)，所以这个有限条件的例外至多贡献一次。[两个独立方向的枚举及正则性复核](verify_weight_one_residual_lifts.py)

同样可把 \(NH_d\) 与原坐标、二次型 \(V=Q(a^p,b^p)\) 的公因子限制在有限集，并控制完整公因子重数。若 \(q^k\mid\gcd(NH_d,|d|)\)，则 \(-c/f=z^j\bmod q^k\) 为某个 \(p\) 次单位根，且 \(1+z(1-z^j)=0\bmod q^k\)。若 \(q^k\mid\gcd(NH_d,|c|)\)，则 \(-d/f=z^j\bmod q^k\)，且 \(1-z^j+z=0\bmod q^k\)。这里也允许 \(j=0\)。相应两组圆分范数在 \(1-\xi\) 处均约化为一；取各组范数的最小公倍数即给各自公因子的整数上界，\(NH_d\) 已与 \(f\) 互素。

若 \(q^k\mid\gcd(NH_d,V)\)，则 \(q>3,\ q\nmid abc\)。在模 \(q^k\) 有 \((d/c)^p+(f/c)^p=-1,\ (df/c^2)^p=1\)，后一式来自 \(V/c^{2p}=1-(df/c^2)^p\)。两项 \(p\) 次幂是互逆的本原三次根，故可写 \(d/c=\rho^2z^u,\ f/c=\rho z^v\)，\(\rho\) 为三次根，\(u,v\in\mathbb F_p\)。于是
\[
    \rho^2z^u+\rho z^v+z(1+\rho z^v)=0\bmod q^k .
\]
将 \(z,\rho\) 换成域 \(K(\zeta_3)\) 中的相应单位根，在 \(p\) 上的素处整个式子约化为 \(\rho\ne0\)，所以其绝对范数均非零。对 \(u,v\) 和三次根取向取这些范数的最小公倍数，即为 \(\gcd(NH_d,V)\) 的又一个显式倍数。这些定界只涉及 \(p\)。它们约束的是两个整数共同出现的重数；单独出现在某一侧的更高赋值仍可存在。

### 原边的局部方程允许任意指定的高层值

固定 \(h\ge3,\ e\ge1,\ n\ge2\)，并指定第 2 节的任意一对 \(A,B\bmod p^{n-1}\)。存在无穷多 \(q\)，不仅给所指定的两个 Frobenius 读数，而且在 \(\mathbb Z_q\) 上有费马方程的解，满足三条整数侧根式的当地版本，并在原标记上给出**恰为 \(e\)** 的根理想重数。还可同时要求任意给定有限族 \(K\) 元素在该素可开 \(p\) 次根。

在第 2 节的有限清单加入 \(1-\xi\)，用相容性定理选 \(q,z\)。以 \(\widetilde z\) 表示 \(z\) 在 \(\mathbb Z_q\) 中的 \(p\) 次单位根提升。取
\[
 c=p^h,\qquad f=cq^e,\qquad d=-c\widetilde z(1+q^{pe})^{1/p},
\]
括号取同余一的根。这三数给精确的 \(q\) 进费马解，\(v_q(d+\widetilde z c)=pe\)。因为 \(c,p,z,1-z\) 在剩余域均为 \(p\) 次幂，\(f+c,d+c,p(d+f)\) 也均为单位 \(p\) 次幂，再用 Hensel 提升即可。在 \(p\) 处可同时指定相同的 \(c=p^h\)：取 \(a=1,\ b=-(1+c^p)^{1/p}\)。\(1+c,\ b+c\) 分别在 \(1+p^h\mathbb Z_p,\ -1+p^h\mathbb Z_p\) 内，\(p(1+b)=-c^p(1+O(p^{ph-1}))\)，三者在 \(\mathbb Q_p\) 也均可开 \(p\) 次根。可为两条边分别选择不同的 \(q\) 和独立的读数；中国剩余定理给在任意预定有限精度满足这些方程与指定重数的整数数据。故即使保留每颗指定素的原局部费马方程和重数，排除 (6) 的某种分布仍须利用全体实际素因子之间的整数关系。

## 4. 二次型三行的精确抵消与另一颗高层素

沿用 \(A_i=jl-\xi i^2,\ (i,j,l)\) 为坐标的排列。记 \(x=bc/a^2,\ y=ca/b^2,\ u=c^2/(ab)=xy\)，\(H=v_p(x+y)=(p+1)h-1\)。后式用 \(a^2-ab+b^2\equiv3a^2\bmod p\)。由 (1) 得
\[
 p\Lambda((A_a))=L(x),\quad p\Lambda((A_b))=L(y),\quad
 p\Lambda((A_c))=-L(u),\qquad
 p\Lambda((A_aA_bA_c))\equiv-(1+\omega(2))u\bmod p^{2h+1}.          \tag{7}
\]
最后一式因 \(x+y\) 在所需精度为零且 \(x^2+y^2=(x+y)^2-2u\)。三行的赋值依次为 \(h-1,h-1,2h-1\)，乘积的赋值恰为 \(2h-1\)。若 \(x_d=fc/d^2\)，则
\[
 \Lambda((A_d))+p\Lambda(J_d)
    \equiv\frac{c(a+b)}{pd^2}\pmod {p^{H+h-1}} .                    \tag{8}
\]
事实上 \(x_d-(-c/d)=c(a+b)/d^2\) 的赋值为 \(H\)，\(L(X)-L(Y)=(X-Y)(1+O(p^h))\) 对 \(X,Y\in p^h\mathbb Z_p\) 成立。因此两个不同支撑上的读数相抵至赋值恰为 \(H-1\)。

现写 \(V=Q(a^p,b^p)\)，\(Q(X,Y)=X^2+XY+Y^2\)。用已有分解 \((A_i)_{p'}=\tau(I_i)I_jI_lD_i,\ \tau(\xi)=\xi^{-1/2}\)，其中 \(NI_i=U_i=Q(j,l)/\gcd(a+b+c,ab+bc+ca)\)，下标 \(p'\) 表示去掉 \(p\) 上的素。除三个轴和中点外的方向写为 \([1:t]\)，其整数积为 \(W=\prod_t V_{[1:t]}\)。对每颗 \(q^e\Vert V_{[1:t]}\)，由 \(a/c=\rho^2 z,\ b/c=\rho z^t\) 选定 \(\mathfrak q_t=(q,\xi-z)\)。\(f_i\) 依次为 \(t-2,1-2t,1+t\)。于是两种费马情形均有整条塔中的等式
\[
 \Lambda((A_aA_bA_c)_{p'})=
 (2+\omega(-1/2))\sum_i\Lambda(I_i)+
 \sum_t\left(\sum_i\omega(f_i)^{-1}\right)
           \sum_{q^e\Vert V_{[1:t]}} e\,\Lambda(\mathfrak q_t).       \tag{9}
\]
因为 \(D_i\) 所取的嵌入为 \(\xi=z^{f_i}\)，相应素理想为 \(\sigma_{f_i^{-1}}\mathfrak q_t\)。中点的两颗素共轭而相消。普通方向的系数模 \(p\) 为 \(-3(t^2-t+1)/\prod_i f_i\)。若 \(t^2-t+1=0\)，三个 \(f_i\) 互异、和与两两乘积之和均为零，所以它们是某个非零数乘全部三次单位根；此时提升后的系数也严格等于零。[原分解及方向上每颗素的重数，第 1 节](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

**推论。** 在第二情形，若不规则 Bernoulli 指标数至多 17，且两项 \(U_j,U_l\) 均为整数 \(p^{h-2}\) 次幂，则 \(U_iW\) 至少含两颗不同的有理素，各自的完整有理重数素于 \(p\)，在权一第一层分裂、第二层不分裂。其中至少一颗在第三轴 \(U_i\) 上。若该轴只有一颗符合条件，另一颗在某个 \(t^2-t+1\ne0\) 的普通方向上。

证明：逐素分裂定理给三个轴和 \(W\) 全部支撑的首层分裂及 \(q\equiv1\bmod p^2\)。两幂行第 8 节式 (15)–(17) 在第三轴给出一颗 \(p\nmid e,\ v_p(\Lambda(\mathfrak q))=1\) 的素；该处证明 (17) 只用 (15) 及轴素首层分裂，所以可直接代入此处的指标条件。原轴标记的变换仅乘 \(\omega(d)\) 单位。把 (9) 除以 \(p\) 后取模 \(p\)，左端由 (7) 为零，两条幂轴逐项为零。已知素的系数 \(2+\omega(-1/2)\equiv3/2\bmod p\) 非零，所以必有另一颗素贡献非零项。每个有理素只属于一个方向，因而两颗有理素确实不同。它们均可用 (3) 识别。\(V\) 与 \(abc\) 互素，故在 \(h=3\) 且两幂行成立时，此二素与 (6) 的两颗合计至少**四颗不同的有理素**。[三个轴和普通方向的首层分裂，第 5–6 节](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md) · [第三轴上的带重数非零项，第 8 节](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

## 5. 第一情形的非零极限

取 \(r_0\in\mathbb F_p^\times\setminus\{1,-1\}\)，\(\theta_0=\omega(r_0)\in\mathbb Q_p\)。定义
\[
       S_p(r_0)=\Lambda_p(\theta_0-\xi),\qquad
       d_p(r_0)=v_p(S_p(r_0)).
\]
**非消失定理。** 每个这样的 \(d_p(r_0)\) 都是有限非负整数。

令 \(m\) 为 \(\theta_0\) 的阶，\(m>2,\ m\mid p-1\)。在 \(D=\mathbb Q(\mu_m,\xi)\) 中，\(\theta_0-\xi\) 是全局单位，因为它是单位根乘 \(1-\zeta_{pm}^{\,a}\)，\(\gcd(a,pm)=1\)，且 \(pm\) 有两个不同素因子。先证单位群模扭结后，其在 \(\mathrm{Gal}(D/\mathbb Q(\mu_m))\) 的 \(\omega\) 投影非零（系数嵌入 \(\overline{\mathbb Q}\)）。在复嵌入中取与该权对应的本原忠实奇特征 \(\chi\bmod p\)。对每个奇的本原特征 \(\psi\bmod f,\ f\mid m\)，\(\chi\psi\) 是本原非平凡偶特征。其在 \(pf\) 的绝对值对数 Fourier 系数非零：将 \(\log|1-z|\) 沿半径从内部展开成余弦级数，对本原特征求和得非零 Gauss 和乘 Dirichlet 值 \(L(1,\chi\psi)\)，后者由 Dirichlet 非消失定理非零。在模 \(pm\) 上，限制到可逆剩余类使该系数多出每个 \(\ell\mid m,\ \ell\nmid f\) 的因子 \(1-(\chi\psi)(\ell)\) 或其共轭（随 Fourier 约定）。这一点也可逐素由 \(\prod_{k=0}^{\ell-1}(1-z\zeta_\ell^k)=1-z^\ell\) 得到，已在导子内的素不添因子。将 \(\zeta_{pm}\) 换成实际的 \(\xi/\theta_0\) 只乘非零特征值。[Sharifi，圆分单位与 Dirichlet 特征](https://math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

可选择 \(\psi\) 使这些因子全非零。若 \(4\mid m\)，取模 4 奇二次特征。若有 \(\ell_0\equiv3\bmod4\) 整除 \(m\)，取模 \(\ell_0\) 的 Legendre 特征。两种选择在导子外只取 \(\pm1\)，而 \(2\le\ell\mid m,\ \ell\nmid f\) 时 \(\ell<p-1\)，故 \(\chi(\ell)\ne\pm1\)。在余下情形，\(m\) 的奇部由 \(1\bmod4\) 的素数组成且大于一。在每个奇素幂 \(\ell^b\Vert m\) 可取任意指定奇偶性的本原特征：对循环单位群的生成元取特征指数 1 或 2，两者在 \(\ell\ge5\) 均本原。使总奇偶性为奇。尚可能缺的素只有 2；若需要，在此特征与其逆之间选一个，因 \(\chi(2)^2\ne1\)，二者不会同时使 Euler 因子为零。所得绝对值对数 Fourier 系数非零，说明该 \(\Delta\) 权的单位向量非零。

在这有限组共轭单位生成的群中选模扭结的有理基。其 \(p\) 进对数在 \(\mathbb Q\) 上线性无关，因为局部单位的对数核是单位根，任何整数乘法关系会给出全局扭结。Brumer 的 \(p\) 进对数线性无关定理将此独立性提升至代数系数；可先把各单位取同一个正整数次幂，置于当地对数收敛圆盘。于是非零的代数系数单位向量经此 \(p\) 进对数仍非零，即 \(E\log_p(\theta_0-\xi)\ne0\)。结合 (1) 的整性得证。因而对固定 \(p,r_0\)，逐位计算首个非零位必在有限步内终止。[Brumer，*On the units of algebraic number fields*](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

若 \(\alpha,\beta\in\mathbb Z_p^\times\) 模 \(p\) 均为 \(r_0\)，且 \(D_0=v_p(\alpha-\beta)\ge2\)，则
\[
  \Lambda_p(\alpha-\xi)-\Lambda_p(\beta-\xi)
       \equiv \frac{\alpha-\beta}{p(r_0-1)^2}\pmod {p^{D_0}}.        \tag{10}
\]
分母中的 \(r_0\) 可任取整数提升。展开对数 \(\log(1+(\alpha-\beta)/(\beta-\xi))\)，因
\(E((\beta-\xi)^{-1})/G\equiv-1/(r_0-1)^2\bmod p\)，一次项给所列符号。此同余由展开到 \(\pi\) 一次项即得，\(E(\pi)=G,\ E(\pi^2O_{K_\pi})=pG\mathbb Z_p\)。对数的二次及以上项经除以 \(pG\) 其赋值至少为 \(D_0\)。

## 6. 原比值的每个高阶因子及整数重数界

现在设 \(p\nmid abc\)。选一个有向比值 \(R=u/v=-i/j\)（分子分母互素），\(\bar R=r_0\notin\{0,\pm1\}\)。这样的坐标对必存在：三个坐标模 \(p\) 的和为零，任意两者不能互为相反数，三者也不能全相同。写 \(\tau=v_p(R^{p-1}-1)\)。取
\[
 P_k=(u^{p^{k-1}}-\xi v^{p^{k-1}})_{p'},\qquad k\ge1.
\]
乘上有理单位不影响 (1)。\(v_p(R^{p^{k-1}}-\theta_0)=\tau+k-1\)，故由 (10)，只要 \(\tau+k-1\ge2\) 就有
\[
      v_p\big(\Lambda(P_k)-S_p(r_0)\big)=\tau+k-2.                  \tag{11}
\]
若 \(\tau+k-2>d_p(r_0)\)，则 \(v_p(\Lambda(P_k))=d_p(r_0)\)。因而至少存在一颗 \(\ell^e\Vert NP_k\) 满足
\[
 \operatorname{ord}_{\mathbb F_\ell^\times}R=p^k,\qquad
 v_p(e)+v_p(c_\infty(\mathfrak l))\le d_p(r_0),\qquad
 \mathfrak l=(\ell,\xi-R^{p^{k-1}}).                                \tag{12}
\]
事实上 \(\Phi_p(u^{p^{k-1}},v^{p^{k-1}})\) 在 \(\ell\ne p\) 处的每个素因子都给出所列精确阶，并只取一颗一次素，保留全部重数。反之该阶蕴含整除。故不同 \(k\) 给不同的有理素，且 \(\ell\equiv1\bmod p^k\)，在权一第 \(d_p(r_0)+1\) 层不分裂。它们也都不整除 \(V\)：若 \(\ell\mid V\)，则 \((i/j)^p\) 是三次单位根，在 \(\ell\ne3\) 时阶恰为三，故 \(-i/j\) 不会有 \(p\) 幂阶。对 \(k\ge2\)，这些素还与 \(abc\) 互素，因为在第三坐标的素处 \(R^p=1\)，在另两坐标的素处 \(R\) 为零或无定义。

写 \(\mathcal W_l=|l/M'_l|\)，其中 \((M'_l)^p=i+j\) 为带符号的线性根；从原整数得 \(N P_1=\mathcal W_l^p\)。若三个 \(\mathcal W_l\) 均为整数 \(p^t\) 次幂，\(t\ge0\)，则 \(P_1\) 的各重数均为 \(p^{t+1}\) 倍。原三行互反给 \(a,b,c\in\mathbb Q_p^{\times p^{t+2}}\)，故 \(\tau\ge t+3\)。由 (11) 得到对每个合格有向坐标对都成立的界
\[
                   t+1\le d_p(-i/j\bmod p).                         \tag{13}
\]
具体地，可将 \(z=-a/b\bmod p\) 在 \(z\mapsto1-z,\ z\mapsto1/z\) 下的轨道记为 \(\mathcal O(z)\)。取
\[
 B(p)=\max_{z\ne0,1}\ \min_{y\in\mathcal O(z),\ y\ne-1}d_p(y).
\]
每个内层集合非空，第 5 节保证 \(B(p)\) 有限可计算；若 \(B(p)=0\)，则该指数的第一情形已被 (13) 排除。原第一位的有限多项式筛已有独立推导。这里额外得到的是所有合格剩余比值的非零极限、可逐位求出的深度和 (12) 的逐层素因子。更高阶整数因子随 \(k\) 增长；(12) 自身与有限高度的原点相容，不能用素因子数目无限直接推出矛盾。[三线性幂的原整数提升，第 3 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [第一位多项式与已有的范数界](FIRST_CASE_FERMAT_QUOTIENT_POLYNOMIAL.md)

## 7. 精确复算

有限域程序直接按 (2) 计算每个有理范数素因子的 Frobenius，再在独立的环 \((\mathbb Z/p^{2n+1})[X]/(\Phi_p)\) 上核查 (1)。后者把 \(v^{(p-1)p^n}\) 的 \(X^j\) 系数乘 \(\omega(j)\) 求和，除以 \(p^{n+1}(p-1)\) 后模 \(p^n\) 即给 \(\Lambda_p(v)\)。理由是 \(v^{(p-1)p^n}-1\) 在 \(p^n\pi^2O\) 中，对数的二阶及更高项经 \(E\) 投影都在 \(p^{2n+1}G\mathbb Z_p\) 中。对 \((p,n)=(5,2),(7,2),(11,2),(5,3)\)，由一个主理想定标，再验其他带符号的整数主元；得到 \(c_n/\Lambda\) 依次为 \(16,22,111,116\)（各模 \(p^n\)），均为一模 \(p\)。这覆盖圆分层中剩余次数大于一的素。[复算程序](verify_weight_one_residual_lifts.py)

在 \(p=37\)，将 (3) 的两个因子分别用 \(z\) 写成指数，得到

| \(q\) | \(z\) | 单看 \(p^{(q-1)/p^2}\) | 圆分修正 | 实际 \(c_2/p\) |
| ---: | ---: | ---: | ---: | ---: |
| 238207 | 200713 | 15 | 22 | 0 |
| 33406339 | 25137249 | 0 | 34 | 34 |

另在 \((q,z)=(238207,125501),(714619,235718)\) 按第 3 节提升原局部方程，两处 \(c_2/p\) 分别为 0、30。重数各取 \(e=1,2\)，逐一复核到 \(q^{37e+1}\)，并检查三条侧根式在当地可解。对 (6e) 另取 \((p,h)=(11,3),(13,4),(37,3),(59,5)\) 的 \(p\) 进费马点，以主元的投影对数和整数范数的有理对数独立计算，两组赋值依次为 \((7,2),(10,3),(7,2),(13,4)\)。

对 \(p=11,13,17,19,23,37,59,67,101,157\) 遍历第 6 节的全部合格剩余比值。仅 \(13,59\) 有 \(B(p)=1\)，其余 \(B(p)=0\)。每个首位均与既有的费马商多项式单独比较，且第一位为零时继续计算到首个非零位。例如 \(p=11\) 的 \(d_{11}(7)=d_{11}(8)=1\)，但相应轨道的最小值仍是零。这些数值各自只涉及所列指数。第 5 节对任意 \(p\) 的有限性使用 Brumer 定理。

## 8. 剩余的全局问题

第二情形式 (6) 给出了实际原根理想上必须非零的第二层表达式 (4)，式 (6a) 在同一层给出了带重数的零式。第 3 节证明，预给有限多组重数和高层值后，总能选到不同的素分别实现这些局部数据。可进一步利用 \(H_d\) 的整数来源、(6e) 的三次首项及 (6f) 的公共因子界，约束整批素因子的和。式 (9) 给二次型支撑另一条相消约束。第一情形尚须处理 (13) 的界允许 \(t=0\) 的指数和剩余轨道，或从 (12) 抽出有界高度的实际下降。一般非正则指数的两个情形仍未闭合。
