# 实际坐标根理想与外部因子的 Jacobi 和比较，及第一情形的整数圆盘界

下稿已把本文式 (7) 左端化为底数 2 的剩余符号，给出整数迹读数，并对所有素底数建立外部乘法阶公式。[坐标根理想的圆分单位消去、四个原坐标底数与外部乘法阶](FERMAT_CIRCULAR_UNIT_CANCELLATION_AND_EXTERNAL_ORDERS.md)

## 1. 第二情形的两个带重数乘积

假定 \(a^p+b^p+c^p=0\)，各坐标非零且两两互素，奇素数 \(p\ge5\) 整除 \(c\)。写 \(s=a+b,\ h=v_p(c)\ge1,\ F=\mathbf Q(\xi),\ \pi=\xi-1\)，取 \(v_\pi(\pi)=1\)。由 LTE 得 \(v_p(s)=ph-1\)。对 \(A=a,b\) 定义整理想
\[
 M_A=(c-\xi A),\qquad I_A^p=(c+\xi A).
\]
第二式的根理想唯一。分解 \(c^p+A^p\) 时不同线性因子的公素只能位于 \(p\) 或整除 \((c,A)\)，两种可能在此均排除；乘积为另一坐标的负 \(p\) 次幂。若 \(\mathfrak l\) 在上述任一理想的支撑中，则其有理素 \(\ell\ne p\)，\(\pm c/A\bmod\ell\) 的阶为 \(p\)，故 \(\ell\equiv1\bmod p\)。对固定理想和 \(\ell\) 只有一个取向的 \(\mathfrak l\) 出现。\(I_b\) 的有理支撑整除 \(a\)，而 \(M_a\) 的有理支撑与 \(abc\) 互素（若 \(\ell\mid b\)，代入 \(c^p=a^p=-a^p\bmod\ell\) 迫使 \(\ell=2\)，矛盾）。下文所有乘积均保留理想的实际重数。

令 \(\sigma_i(\xi)=\xi^i\)。对 \(1\le k\le p-2\)，取
\[
 T_k=\{i:1\le i<p,\ i+[ki]_p<p\},\quad j_i=[i^{-1}]_p,\quad
 \Theta_k=\sum_{i\in T_k}\sigma_i^{-1},
\]
其中方括号取最小非负代表。每对 \(i,-i\) 恰入选一个。对上面的 \(\mathfrak l\)，唯一选择特征 \(\psi:\mathbf F_\ell^\times\to\mu_p\) 使得 \(\psi(t)\equiv t^{(\ell-1)/p}\bmod\mathfrak l\)，置
\[
 J_k(\mathfrak l)=\sum_{t\ne0,1}\psi(t)^k\psi(1-t),\qquad
 J_k(\mathfrak d)=\prod_{\mathfrak l^e\Vert\mathfrak d}J_k(\mathfrak l)^e .
\]
有 \((J_k(\mathfrak l))=\mathfrak l^{\Theta_k}\)。事实上，把 \(\sigma_i J_k\) 模 \(\mathfrak l\) 化为 \(\sum t^m(1-t)^n\)，其中 \((m,n)=([ik]_p,i)(\ell-1)/p\)。若 \(m+n<\ell-1\)，和为零；若 \(m+n>\ell-1\)，唯一非零项是次数 \(\ell-1\) 的项，其二项式系数在模 \(\ell\) 下可逆。重数恰为一，因为 \(J_k\bar J_k=\ell\)。这个绝对值公式可由 Gauss 和直接得到：记 \(G(\eta)=\sum_{x\ne0}\eta(x)e^{2\pi ix/\ell}\)，展开平方并令 \(x=ty\) 得 \(|G(\eta)|^2=\ell\) 对非平凡 \(\eta\) 成立；在二重和中按 \(x+y\) 分组得 \(G(\psi^k)G(\psi)=J_kG(\psi^{k+1})\)，三个特征均非平凡。

还有 \(J_k(\mathfrak l)\equiv-1\bmod\pi^2\)。展开 \(\xi^r\equiv1+r\pi\)，常数为 \(\ell-2\)，线性系数模 \(p\) 为零，因为 \(\prod_{t\ne0,1}t^k(1-t)=(-1)^{k+1}\)，其特征为一。因而 \(J_k/\bar J_k\equiv1\bmod\pi^2\)，也适用于理想乘积。

## 2. 消除单位根，并在每一颗整除 \(c\) 的素上求精确深度

写 \(u_j=\xi^j,\ \alpha_j=c-u_j a,\ \beta_j=c+u_j b\)，定义
\[
 Q_{k,a}=\frac{J_k(M_a)}{\bar J_k(M_a)}
        \left(\frac{\bar J_k(I_b)}{J_k(I_b)}\right)^p,\qquad
 Q_{k,b}=Q_{k,a}\big|_{a\leftrightarrow b}.
\]
则
\[
 Q_{k,a}=\prod_{i\in T_k}t_{j_i}(a,b),\qquad
 t_j(a,b)=\frac{\alpha_j\bar\beta_j}{\bar\alpha_j\beta_j}.                 \tag{1}
\]
证明。由理想等式，\(\prod_{i\in T_k}\alpha_{j_i}/J_k(M_a)\) 为单位。每个复嵌入中分子与分母绝对值相同，因为 \(T_k\) 与其负集互补，分子绝对值平方为 \(N M_a\)，分母也如此。此单位由 Kronecker 定理为单位根。同理 \(\prod_{i\in T_k}\beta_{j_i}/J_k(I_b)^p\) 为单位根。两单位分别除以其复共轭后都属于 \(\mu_p\)，且模 \(\pi^2\) 都等于 \(\xi^{2\sum j_i}\)，因为 \(c\in\pi^2\mathcal O_F\) 且 \(p\nmid ab\)。\(\mu_p\) 在模 \(\pi^2\) 下注入，两个相位相同，故在 (1) 中精确消去。

**定理。** 固定有理素 \(\ell\mid c,\ \ell\ne p\)，固定 \(\mathfrak q\mid\ell\)，取 \(v_{\mathfrak q}(\ell)=1\)。对每个 \(k\) 有
\[
 \begin{aligned}
 \min_{d\in\mathbf F_p^\times} v_{\mathfrak q}(\sigma_d Q_{k,a}-1)&=v_\ell(cs),\\
 \min_{d\in\mathbf F_p^\times} v_{\mathfrak q}(\sigma_d(Q_{k,a}/Q_{k,b})-1)&=v_\ell(c^2s(a-b)).
 \end{aligned}                                                        \tag{2}
\]
在 \(\pi\) 处两行分别至少为 \(v_\pi(cs)+1,\ v_\pi(c^2s(a-b))+1\)。两行同时取等当且仅当 \(\sum_{i\in T_k}j_i\ne0\bmod p\)。这样的 \(k\) 总是存在。特别地，第二情形在 \(p\) 处 \(v_p(a-b)=0\)。

证明。记 \(D_{ab}=(c-u_j^{-1}a)(c+u_j b)\)。直接相减给出
\[
 t_j(a,b)-1=-cs(u_j-u_j^{-1})/D_{ab},\qquad
 D_{ba}-D_{ab}=c(a-b)(u_j+u_j^{-1}).
\]
故
\[
 \frac{t_j(a,b)}{t_j(b,a)}-1=
 \frac{-c^2s(a-b)(u_j^2-u_j^{-2})}{D_{ab}D_{ba}t_j(b,a)}.          \tag{3}
\]
在 \(\mathfrak q\mid c\) 处分母都是单位。把第一行各因子相乘，减一再除以 \(cs\)，其剩余类为 \((ab)^{-1}\sum_{i\in T_k}(u_{j_i}-u_{j_i}^{-1})\)。第二行除以 \(c^2s(a-b)\) 后得到 \(-(ab)^{-2}\sum_{i\in T_k}(u_{j_i}^2-u_{j_i}^{-2})\)。模 \(\ell\ne p\)，前一和对应的多项式（次数最多 \(p-1\)）无常数项，其余系数为 \(\pm1\)。即使 \(\ell=2\)，它也不可能是 \(\Phi_p\) 的倍数。因此它不能在全部 \(p-1\) 个非平凡单位根处消失。后一和的指标只是把指数乘二，结论相同。在 \(\pi\) 处，先把每个 \(u_j^m-u_j^{-m}\) 除以 \(\pi\)，剩余类为 \(2mj\bmod p\)；乘积的交叉项在这一层消失。这证明深度判别。最后，固定 \(i\)，它恰出现在 \(p-1-i\) 个集合 \(T_k\) 里，故 \(\sum_k\sum_{i\in T_k}i^{-1}=\sum_i(p-1-i)i^{-1}=1\bmod p\)。

**第一个取等的指标。** 写 \(C_k=\sum_{i\in T_k}\omega(i)^{-1}\)，\(L=\sum_i(p-i)\omega(i)^{-1}\equiv1\bmod p\)，其中 \(\omega\) 为 Teichmüller 特征。由补集指示数 \((i+[ki]_p-[(k+1)i]_p)/p\)，作变量替换得
\[
 C_k=L(1+\omega(k)-\omega(k+1))/p
 \equiv L\{kq_p(k)-(k+1)q_p(k+1)\}\pmod p.
\]
这里用 \(\omega(t)\equiv t^p\bmod p^2\)，\(q_p(t)=(t^{p-1}-1)/p\bmod p\)。若 \(m\) 是最小的正整数使 \(q_p(m)\ne0\)，第一个取等指标即 \(m-1\)。这样的 \(m\le p-1\)，因 \(q_p(p-1)=1\bmod p\)；乘法律还给出 \(m\) 必为素数。

由 (1)，对每颗 \(\mathfrak q\mid c,\ \mathfrak q\nmid p\)，实际外部乘积 \(J_k(M_a)/\bar J_k(M_a)\) 在 \(F_{\mathfrak q}\) 有 \(p\) 次根：其模 \(\mathfrak q\) 的根由 \(J_k(I_b)/\bar J_k(I_b)\) 给出，Hensel 引理适用。(2) 进一步测定两个乘积偏离相等时最先能被某个共轭检出的位数。

### 实际外部素重数与一个固定圆分数的互反等式

取 \(r=2\sum_{i\in T_k}j_i\ne0\bmod p\)，\(A=a\) 或 \(b\)，以 \(B\) 表示另一坐标，置 \(X=J_k(M_A)/\bar J_k(M_A)\)。写 \(M_A=\prod_\lambda\mathfrak m_\lambda^{e_\lambda}\)。对素于 \(N M_A\) 的正整数 \(t\) 定义
\[
 V_A(t)=\prod_{\lambda\mid N M_A}(t/\mathfrak m_\lambda)_p^{e_\lambda},
 \qquad U_p=\prod_{d=1}^{p-1}(1+\xi^{d-1})^{[d^{-1}]_p},              \tag{4}
\]
幂剩余符号取 \(t^{(\lambda-1)/p}\) 的单位根提升。\(U_p\) 只依赖 \(p,\xi\)；每个二进素理想处 \(v(U_p)=1\)，因为 \(d=1\) 给出 2，其余是范数 \(\Phi_p(-1)=1\) 的单位。因此 \(F(\sqrt[p]{U_p})/F\) 确实有次数 \(p\)，并在二上全分歧。

对原坐标的有理素因子有以下公式：
\[
 \begin{array}{ll}
 V_A(\ell)=1 &(\ell\mid c),\\
 V_A(\ell)=\xi^{-q_p(\ell)}=1 &(\ell\mid A),\\
 V_A(\ell)=(U_p/\mathfrak l)_p
       &(\ell\mid B,\ \ell\nmid c+A),\qquad \xi\equiv-c/A\bmod\mathfrak l .
 \end{array}                                                          \tag{5}
\]
最后一行中 \(\ell\) 完全分裂，标记唯一。若右端不为一，就有实际外部素 \(\lambda\)，同时满足 \(p\nmid e_\lambda\) 且 \(\ell\) 在 \(\mathbf F_\lambda\) 中不是 \(p\) 次幂。第一、二行对实际重数给出乘积约束。

证明。用算术 Frobenius 规范化 Artin 映射。\(X\) 在每个整除 \(c\) 的完备域有 \(p\) 次根。对剩余特征异于 \(p\) 的素已由 (1) 证明，在 \(\pi\) 处由 (1) 写 \(X=Y^pQ_{k,A}\)，有 \(v_\pi(Q_{k,A}-1)>2v_\pi(p)\)，在 1 处用 Hensel 引理即可。对主元 \(\ell\) 与根式 \(X\) 应用 Hilbert 乘积公式。在每个 \(\mathfrak m\mid NM_A\) 处的贡献是 \((\ell/\mathfrak m)_p^{-v_{\mathfrak m}(X)}\)，这是温和符号公式。在 \(\lambda\) 的共轭素上，\(v_{\mathfrak m}(X)=\pm e_\lambda\)，指标由 \((1-\sigma_{-1})\Theta_k\) 给出。因 \(\ell\) 有理，各剩余符号按相同 Galois 作用变换，乘起来正得 \(V_A(\ell)^{-r}\)。其余只有 \(\ell\) 上方可能贡献，故
\[
 V_A(\ell)^r=\prod_{\mathfrak l'\mid\ell}
       \mathrm{Art}_{\mathfrak l'}(\ell)(\sqrt[p]{X})/\sqrt[p]{X}.     \tag{6}
\]
对 \(\ell\mid c\)，右端为一（含 \(\ell=p\)）。对 \(\ell\mid A\)，第 2 节的精确相位给 \(X\equiv\xi^{-r}\bmod\mathfrak l'\)。置 \(f=\operatorname{ord}_p(\ell),\ g=(p-1)/f\)；右端为 \(\xi^{-rg(\ell^f-1)/p}=\xi^{-rq_p(\ell)}\)。[已重证的 Furtwängler 同余](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)在这些素上给 \(q_p(\ell)=0\)。因此不能以第二行假设存在非零费马商来逼出外部素。[Hilbert 乘积公式与局部互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf) · [Gras–Quême 的 Furtwängler 判据](https://arxiv.org/abs/1103.4692)

对最后一行，因 \(-c/A\) 的阶为 \(p\)，得 \(\ell\equiv1\bmod p\)，而 \(q_p(\ell)=0\) 进一步给 \(\ell\equiv1\bmod p^2\)。在选定 \(\mathfrak l\) 处把各共轭的符号都读回 \(\mu_p\)，式 (6) 右端等于 \((X^E/\mathfrak l)_p\)，其中 \(E=\sum_d [d^{-1}]_p\sigma_d\)：在 \(\sigma_d^{-1}\mathfrak l\) 处的符号要先用 \(\sigma_d\) 搬回，再将单位根取 \(d^{-1}\) 次幂。令 \(\alpha=c-\xi A\)。由第 2 节相位等式 \(X=\xi^{-r}\alpha^{(1-\sigma_{-1})\Theta_k}\)，而 \(E(1-\sigma_{-1})\Theta_k=rE\bmod p\)。因 \(\ell\equiv1\bmod p^2\)，所有单位根 \(\xi^t\) 在这里都是 \(p\) 次幂。故 \(V_A(\ell)=(\alpha^E/\mathfrak l)_p\)。在指定标记处，\(\sigma_d\alpha\equiv-A\xi(1+\xi^{d-1})\)；系数和 \(\sum_d[d^{-1}]_p=p(p-1)/2\) 可被 \(p\) 整除，于是恢复 \(U_p\)。这证明 (5)。特别地，虽然 \(U_p\) 的域全局非平凡，指定坐标的全部素仍可能在所选嵌入分裂；这个区别直接影响能否得到素于 \(p\) 的外部重数。

若 \(\ell\mid B\) 且 \(\ell\mid c+A\)，则 \((c-\xi^j A)/(c-\xi^{-j}A)\equiv\xi^j\bmod\mathfrak l'\) 在每颗上方素成立。由相位得 \(X\equiv\xi^{-r/2}\)，与第二行相同的计算给 \(V_A(\ell)=1\)。因此 (5) 连同此式已覆盖 \(abc\) 的全部有理素支撑。

再将第三行以 \(v_\ell(B)\) 为重数相乘。非线性支撑的标记正是 \(I_A\) 在 \(\ell\) 上方的唯一素，其重数为 \(v_\ell(B)\)。线性支撑没有贡献。由于 \(V_A(|A|)=1\)，且 \(-1\) 是 \(p\) 次幂，得到
\[
 (U_p/I_A)_p
   =V_A(|B|)
   =\prod_{\lambda\mid N M_A}
       \left(\frac{-B/A}{\mathfrak m_\lambda}\right)_p^{e_\lambda}.    \tag{7}
\]
右边的 \(-B/A\) 在每颗 \(\mathfrak m_\lambda\) 处都是 **2 的指定 \(p\) 次根**：\(c/A=\xi\bmod\mathfrak m_\lambda\) 且 \(a^p+b^p+c^p=0\)。因此 (7) 比“2 在外部素上是 \(p\) 次幂”多读一层，同时保留了坐标指定的根与两个理想的真实素重数。若能证明左端非平凡，就会在右端得到一颗 \(p\nmid e_\lambda\) 且该指定根不能再开 \(p\) 次根的外部素。若 \(2\mid B\)，二进素只可能在线性支撑上（非线性素必须完全分裂），不进入 \(I_A\)，故左端在所有情形都有定义。复算程序对独立构造的 24 个标记比较了 (5) 第三行的两端；其中 18 个符号非平凡。这些样本只满足计算该行所需的局部同余。

## 3. 权一射线字符首次分离的两层

取[前稿第 6 节](FERMAT_SECOND_RADICAL_AND_BERNOULLI_DIGITS.md)的加法字符 \(\Lambda\)，置 \(S(x)=\sum_{p\nmid n,\ n\ge1}\omega(n)x^n/n,\ z=c/a,\ v=-c/b\)。有 \(p\Lambda(M_a)=S(z),\ p^2\Lambda(I_b)=S(v)\)。后一式只对主理想 \(I_b^p\) 应用对数，无需为 \(I_b\) 选择全局生成元。把 \(a,b\) 互换即得另两式。令
\[
 D_a=\Lambda(M_a)-p\Lambda(I_b),\quad D_b=\Lambda(M_b)-p\Lambda(I_a),\quad
 H=(p+1)h-1 .
\]
则
\[
 v_p(D_a)=v_p(D_b)=v_p(D_a+D_b)=H-1,\qquad
 v_p(D_a-D_b)=H+h-1,\qquad v_p(\Lambda(I_a I_b))=2h-2.               \tag{8}
\]
证明。\(d=z-v=cs/(ab)\) 有赋值 \(H\)，而 \(v_p(z+v)=h\)。\(pD_a=S(z)-S(v),\ pD_b=S(-v)-S(-z)\) 首项皆为 \(d\)，其余各项均整除 \(p^{H+h}\)。相减时只余偶次项，首项为 \(\omega(2)d(z+v)\)，高次项均整除 \(p^{H+3h}\)。最后 \(p\Lambda(M_aM_b)=S(z)+S(-v)\) 的线性项赋值 \(H>2h\)，二次项赋值恰为 \(2h\)，余项赋值更高。以 \(D_a+D_b\) 的等式求 \(\Lambda(I_aI_b)\) 即得 (8)。该结论使“这两个坐标根理想的存在会自动再多消去一位”这一推断可以直接检验。

## 4. 第一情形的一个连续有限排除区间

使用 Suzuki 的已发表判据作为输入：若 \(p>113\) 是第一情形的反例指数，则对所有素数 \(q\le113\) 有 \(q_p(q)=0\)。Suzuki 的另一篇原文给出历史界 \(8.858\cdot10^{20}\)。以下用新的整数表独立复算由小底数判据推出的区间；未在本稿重做 Suzuki 用以建立其判据的消元。[Suzuki 的判据](https://doi.org/10.3792/pjaa.70.230)；[Suzuki 的有限界论文](https://ipsj.ixsq.nii.ac.jp/records/32379)；[Coppersmith 的计数法](https://research.ibm.com/publications/fermats-last-theorem-case-1-and-the-wieferich-criterion)

取分母为正的既约分数 \(a/b\)，其分子非零，\(|a|,b\) 的素因子均不超过 113。由判据，这些分数模 \(p^2\) 均属至多 \(p-1\) 个满足 \(x^{p-1}=1\) 的单位。若 \(a^2+b^2<P^2,\ P\le p\)，不同分数模 \(p^2\) 不同，因为两个向量行列式的绝对值严格小于 \(P^2\)。所以在给定圆盘内找到 \(C(P)\) 个这样的分数，就能一次排除闭区间 \([P,C(P)]\) 中的所有候选素数。

设 \(d_q=\lceil64\log_2q\rceil\)，由 \(q^{64}-1\) 的二进制位数算出。令 \(U_i=1+\lfloor(2^i-1)^{1/64}\rfloor\)。素数 \(q\) 只可进入分子、分母中的一方，因此既约正分数按两个坐标的总代价计数，母函数为
\[
 \prod_{q\le113,\ q\ {\rm prime}}
       \frac{1-(XY)^{d_q}}{(1-X^{d_q})(1-Y^{d_q})}.
\]
坐标总代价为 \(i\) 的整数至多为 \(U_i\)。加总 \(U_i^2+U_j^2<P^2\) 的系数，再乘以二计入负分子，即得可认证的下界。程序在模 \(2^{64}\) 的环内精确计算各行的前缀和，再以最小非负代表相加；每个真实前缀和非负，故模运算即使发生回绕，所得数仍是向下估计。坐标截断仅丢弃非负项。半径、平方、边界比较以及行间求和均用任意精度整数。

从 \(P=114\) 迭代 \(P\leftarrow C(P)\)，14 个首尾相接的区间达到 \(1\,006\,938\,865\,995\,316\,570\,030\)，再在 \(P=10^{21}\) 计得
\[
               C(10^{21})=1\,020\,217\,980\,312\,334\,252\,230.        \tag{9}
\]
小于 114 的奇素数逐个有 \(2^{p-1}\not\equiv1\bmod p^2\)，由 Wieferich 判据排除。因此采用上述文献输入时，第一情形的反例指数必须严格大于 (9)。这是本计算的覆盖范围。采用固定底数集，圆盘内计数至多按 \(\log P\) 的固定次幂增长，不能用这次迭代覆盖无穷多个指数。

## 5. 对全局证明尚需的输入

第二情形式 (2) 同时约束外部理想和坐标根理想，并且已经把整除 \(c\) 的每一颗有理素计入。其精确值也表明，仅由两个线性因子的坐标恒等式无法在同一处再取得一阶整除。若能从另一项全局条件推出式 (8) 的和在 \(p^H\) 下消失，或证明式 (2) 的第二个商在全部共轭上必然多一位，才会与本稿矛盾。目前没有这样的全局输入。第一情形中，超出 (9) 后仍须从原方程强迫额外底数，或取得另一项对无限指数有效的排除条件。

[连续区间和圆盘整数复算](verify_first_case_smooth_disk.py) · [Jacobi 因子、共轭深度及射线展开复算](verify_fermat_jacobi_comparison.py)
