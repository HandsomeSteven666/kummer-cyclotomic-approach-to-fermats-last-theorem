# 指定分支上两个整数理想各自的符号与第一情形的有限界

设 \(p\ge11\) 为素数，\(a^p+b^p+c^p=0\) 为假想本原非零整数解。记 \(F_b=\mathbb Q(\eta_b)\)，其中 \(\eta_b=\zeta_{p^b}\)、\(\eta_{b+1}^p=\eta_b\)，\(f_b\) 为其在 \(p\) 的完备化，\(\sigma(\eta_b)=\eta_b^{1+p}\)。本稿在算术 Frobenius 的规范下计算剩余符号。符号值取在 \(\mathbb Z_p\)。以下“代数系数”指固定嵌入 \(\overline{\mathbb Q}\hookrightarrow\overline{\mathbb Q}_p\) 的像。

## 1. 把每颗指定素上的整条符号写回固定域

给定 \(b\ge1\)，对 \(t\ge b\)、\(p\nmid j\) 定义
\[
 W_{j,t}=(1+\eta_t^j)^2/\eta_t^j,\qquad V_{j,t}=\sigma W_{j,t}/W_{j,t}.
\]
对 \(F_b\) 的素 \(\mathfrak q\nmid p\) 及在 \(F_t\) 中位于其上的 \(\mathfrak L\)，以 \(\eta_t\bmod\mathfrak L\) 为底，把 \(W_{j,t}^{(N\mathfrak L-1)/p^t}\bmod\mathfrak L\) 写成加法指数，遍加 \(\mathfrak L\)，再对 \(t\) 取逆极限，记为 \(D_b(\mathfrak q;j)\)。用 \(V_{j,t}\) 定义 \(C_b(\mathfrak q;j)\)。两者按赋值线性延拓到 \(p\) 外的分式理想，因为两族单位范数相容。[剩余域定义和相容性的证明，式 (23)–(24)、(29)](FERMAT_LOCAL_POWERS_IN_FIXED_CYCLOTOMIC_NORM_FIBRES.md)

置 \(N=p^b\)，\(G_b=\operatorname{Gal}(F_b/\mathbb Q)\)，其元素 \(\delta_d\) 作用为 \(\eta_b\mapsto\eta_b^d\)。取下列奇元素
\[
 h(X)=\frac{X-1}{X+1},\qquad
 A_{b,j}=j h(\eta_b^j),\qquad
 B_{b,j}=\big((1+p)\sigma-1\big)A_{b,j}.                            \tag{1}
\]
对任意 \(p\) 外理想 \(I\) 取正整数 \(n\) 和 \(\alpha\in F_b^\times\)，使 \(I^n=(\alpha)\)。则分别有
\[
 \boxed{\quad
 D_b(I;j)=\frac1{nN}\sum_{\gamma\in G_b}\gamma(A_{b,j})\log_p(\gamma\alpha),
 \qquad
 C_b(I;j)=\frac1{nN}\sum_{\gamma\in G_b}\gamma(B_{b,j})\log_p(\gamma\alpha).
 \quad}                                                             \tag{2}
\]
所有出现的对数取在固定域 \(f_b\)。整体单位的对数被复共轭固定，因为单位与其共轭之商为单位根，故奇系数使其迹为零。这也直接验证 (2) 与主元的选择无关。

证明。这里只需 Artin–Hasse 对单位根及圆分均匀化元的两个补充互反公式。沿用本项目算术互反，取局部指数的**负数**以计算主理想的 \(p\) 外符号和。对当地深单位 \(x\)，根式 \(\eta_t\)、\(1-\eta_t\) 的这两个负指数分别是
\[
 \frac1{p^t}\operatorname{Tr}_{f_t/\mathbb Q_p}(\log x),\qquad
 \frac1{p^t}\operatorname{Tr}_{f_t/\mathbb Q_p}
                \left(\frac{\eta_t}{\eta_t-1}\log x\right)\pmod{p^t}.
\]
第一个符号的方向也可由有理局部单位在圆分扩张中的逆范数作用核定。令 \(X=\eta_t\)，用 \(1+X^j=(1-X^{2j})/(1-X^j)\) 组合这两个公式。共轭 \(X\mapsto X^j\) 对值域也作用为 \(j\) 次幂，所乘的迹系数化为 \(j h(X^j)\)。对 \(V\) 再作同一共轭差，系数恰为 (1)。若 \(x\in f_b\)，则
\[
 \operatorname{Tr}_{f_t/f_b} h(\eta_t^j)=p^{t-b}h(\eta_b^j).
\]
逐层使用 \(\sum_{u^p=v}(1+u)^{-1}=p/(1+v)\) 即得。故在 \(f_t\) 的迹乘 \(p^{-t}\) 后正好降到固定的 \(f_b\) 乘 \(p^{-b}\)。令 \(x=\alpha\) 的一个足够大整数次幂，取遍 \(t\) 后用整体互反，在 \(\mathbb Q_p\) 中除去该次幂和 \(n\)，得到 (2)。可统一把 \(x\) 取进 \(1+p^2O_{f_b}\)，在每个上层均是深单位。两根式组合后的 \(W,V\) 都是整体单位，故 \(p\) 外只需要 \(I\) 的赋值。[Iwasawa，原文第 151 页的 Artin–Hasse 公式](https://www.jstage.jst.go.jp/article/jmath1948/20/1-2/20_1-2_151/_pdf/-char/en)

## 2. 单独标记的符号全部非零，全部代数线性关系可判定

称 \(I\) 在某个有限有理素集上取指定标记，若各素都在 \(F_b\) 完全分裂，\(I\) 在每个有理素上取恰好一支，重数为正。对这样的非单位 \(I\)，以及任意奇元素 \(k\in F_b\)，记
\[
       L_I(k)=\frac1{nN}\sum_{\gamma\in G_b}\gamma(k)\log_p(\gamma\alpha),
                \qquad I^n=(\alpha).
\]
若 \(I_1,\ldots,I_m\) 的有理支撑两两不交，且给每个 \(I_i\) 一组奇系数 \(k_{i,1},\ldots,k_{i,s_i}\)，则
\[
 \dim_{\overline{\mathbb Q}}\left\langle L_{I_i}(k_{i,j}):i,j\right\rangle
       =\sum_i \dim_{\mathbb Q}\left\langle k_{i,1},\ldots,k_{i,s_i}\right\rangle .
                                                                    \tag{3}
\]
对每个理想可取不同的 \(n_i\)。全部 \(\gamma\alpha_i\) 都是 \(p\) 单位，其非空除子彼此支撑不交。因此它们的局部对数在 \(\mathbb Q\) 上线性无关。否则清分母的乘法关系是一个当地单位根，亦是整体单位根，与任一单独标记上的非零赋值冲突。Brumer 定理将独立性推广至代数系数。于是剩下的关系恰由各个 \(I_i\) 的系数矩阵 \((\gamma k_{i,j})_{\gamma,j}\) 决定。对 \(F_b\) 的任一有理基，其完整嵌入矩阵可逆，故这些矩阵的秩就是 (3) 右边。证明对单颗素理想同样有效。[Brumer，On the units of algebraic number fields](https://doi.org/10.1112/S0025579300003703)

置 \(d_b=\varphi(p^b)/2\)。任取 \((\mathbb Z/p^b)^\times/\{\pm1\}\) 的整数代表集 \(R_b\)。则
\[
          \{A_{b,j}:j\in R_b\},\qquad \{B_{b,j}:j\in R_b\}
                     \quad\text{各为 }F_b^-\text{ 的有理基。}         \tag{4}
\]
这里 \(F_b^-=\{v:\bar v=-v\}\)。为证 (4)，先看 \(c(X)=(X+1)/(X-1)\)。对任意奇 Dirichlet 字符 \(\chi\bmod N\)，
\[
 \sum_{d\in(\mathbb Z/N)^\times}\chi(d)\cot(\pi d/N)
                      =\frac{2N}{\pi}L(1,\chi)\ne0 .
\]
此恒等式由余切的对称部分分式展开及 \(\chi(-1)=-1\) 得到。非消失用 Dirichlet 的 \(L(1,\chi)\) 定理，对非本原字符同样成立。因 \(c(e^{2\pi i d/N})=-i\cot(\pi d/N)\)，每个奇特征分量都出现在 \(c(\eta_b)\) 生成的共轭空间。又 \(h(X)=2c(X^2)-c(X)\)，算子 \(2\delta_2-1\) 在每个有限阶特征上可逆。\((1+p)\sigma-1\) 也可逆，乘上不为零的整数 \(j\) 不改变基的性质。由此得 (4)。

作一个与 (3) 直接相关的符号区分。改变上层指标的整数提升给 \(C_b(I;j')=(j'/j)C_b(I;j)\)，只要 \(j'\equiv j\bmod p^b\)。取相反剩余类时相应再带负号。这些比例来自 (1)，故 (4) 只取半数代表。所有结论均指未截断的 \(p\) 进值。

## 3. 把结论分别用到原中心根理想和余因子

设第二情形 \(p\mid c,\ h_0=v_p(c)\ge3,\ T=(c/p^{h_0})/a\bmod p\)。沿用 \(m_a^p=a+c,\ m_b^p=b+c\)，且
\[
 \left(\frac{a+\eta_1 b}{1-\eta_1}\right)=J_0^p,\qquad
 Y=\frac{m_a+\eta_2 m_b}{1-\eta_2},\qquad (N_{F_2/F_1}Y)=J_0H_0 .
\]
在每颗 \(q\mid N_{\!F_1/\mathbb Q}(J_0H_0)\) 上，取 \(\eta_2=-m_a/m_b\bmod q\) 指定的那一支，按 \(J_0,H_0\) 的各自完整重数得 \(\widetilde J,\widetilde H\)。这两个理想有理支撑不交，均非单位，\((Y)=\widetilde J\widetilde H\)。两支撑非空也分别由前稿 (30) 的非零首项得到。[精确理想等式及选支后的单位首项](SECOND_CASE_Z_SUPPORT_CANONICAL_LIFT.md) · [三个带重数的首项 (25)、(30)](FERMAT_LOCAL_POWERS_IN_FIXED_CYCLOTOMIC_NORM_FIBRES.md)

对每个固定的 \(p\nmid j\)，现在有
\[
 C_2(\widetilde J;j)\ne0,\qquad C_2(\widetilde H;j)\ne0,\qquad
       C_2(\widetilde J;j)/C_2(\widetilde H;j)
                   \text{ 在 }\mathbb Q\text{ 上超越。}               \tag{5}
\]
更精确地，这两个指定理想对全部 \(j\in R_2\) 的 \(p(p-1)\) 个值在代数数域上线性无关。若保留每颗实际有理素而暂不乘重数，设不同素共 \(s\) 颗，则秩恰为 \(s p(p-1)/2\)。这是由 (2)–(4) 对整数指定的标记得到的结论。

对一个底层理想 \(I=J_0,H_0\)，沿用其指定提升 \(\widetilde I\)。对 \(0\le r<p\) 写 \(u_r=(1+p)^r\)。在同一个指定分支上，有精确等式
\[
   \frac1p\sum_{r=0}^{p-1}u_r^{-1}C_2(\widetilde I;ju_r)=D_1(I;j).
                                                                    \tag{6}
\]
这也可直接由 (2) 得到。迹 \(\operatorname{Tr}_{F_2/F_1}h(\eta_2^j)=p h(\eta_1^j)\)，而 \(p^{-1}\sum_r u_r^{-1}B_{2,ju_r}=p A_{1,j}\)。对一个出自 \(F_1\) 的系数，\(L_{\widetilde I}(p A_{1,j})=D_1(I;j)\)，因为对数的迹给范数主元。\(\widetilde I\) 只取了每颗素的一支。

令 \(E_I(j)=C_2(\widetilde I;j)-D_1(I;j)\)，即指定值减去 (6) 的平均。对每个 \(I\)，这两个量 \(D_1(I;j), E_I(j)\) 在代数数域上线性无关，两个 \(I\) 合在一起为四维。事实上后者的核系数是 \(B_{2,j}-p A_{1,j}\)，其相对迹为零且非零，而前者的核系数非零且在底域。非零性也由 (4) 给出，因为同一个非平凡的 \(\sigma\) 轨道在半组基中有 \(p\) 个不同的成员。因此每个 \(E_I(j)\) 的赋值均为有限整数。再用前稿的三个首项，得到
\[
 \begin{gathered}
 v_p(D_1(J_0;j))=ph_0-3,\qquad v_p(D_1(H_0;j))=h_0-1,\\
 E_{J_0}(j)+E_{H_0}(j)\equiv p^{h_0-2}j^2 T\pmod{p^{h_0-1}}.       \tag{7}
 \end{gathered}
\]
对每个 \(j\)，若两个偏差有一个在 \(h_0-2\) 以前非零，它们必在同一位开始、在那里相消。若两项均达到该精度，至少一个恰在该位非零。判定两个单独理想各自的首位还需额外的赋值信息。

## 4. 同一批整数因子的全部奇次首项

对任意层 \(b\ge1\)，写 \(d=\varphi(p^b),\ g=d/2,\ X_b=(1+\eta_b)/(1-\eta_b)\)。\(X_b\) 生成 \(F_b\)，其共轭号为负，\(X_b^2\) 生成实子域。故
\[
                        X_b,\ X_b^3,\ldots,X_b^{d-1}
\]
为奇子空间的有理基。取奇元素 \(k_{b,r}\) 为此基在 \(p^{-b}\operatorname{Tr}\) 下的对偶，即 \(p^{-b}\operatorname{Tr}(k_{b,r}X_b^{2s+1})=\delta_{rs}\)，\(0\le r,s<g\)。这组对偶存在，因为迹配对在奇部上非退化。写 \(M_{b,r}(I)=L_I(k_{b,r})\)。由 (4)，每一项都是实际 \(C_b(I;j)\) 的有理线性组合。选择主元后，它也正是 \(n^{-1}(\log_p\alpha-\log_p\bar\alpha)/2\) 在 \(X_b^{2r+1}\) 上的系数。保留对偶基的分母就得到 \(\mathbb Q_p\) 坐标。

若 \(u,v\) 为有理整数，\(p\nmid uv,\ 1\le k=v_p(u+v)<\infty\)，置
\[
 A=(u+\eta_b v)/(1-\eta_b),\qquad Z=(u+v)/(u-v),\qquad l=2r+1.
\]
则有精确的首项
\[
         \frac{M_{b,r}((A))}{Z^{\,l}/l}\in1+p\mathbb Z_p,\qquad
         v_p M_{b,r}((A))=lk-v_p(l).                                \tag{8}
\]
确实，置 \(y=-u/v\)，有 \((y-\eta_b)/(1-\eta_b)=(1+ZX_b)/(1-Z)\)。去掉有理因子并取奇对数，得到
\[
                    \sum_{s\ge0}\frac{Z^{2s+1}X_b^{2s+1}}{2s+1}.
                                                                    \tag{9}
\]
为保证对偶投影后仍由该单项主导，写 \(X_b^{2s+1}=\sum_{r<g}a_{rs}X_b^{2r+1}\)。各有理系数项的 \(p\) 赋值在模 \(\mathbb Z\) 下互异，因为 \(v_p(X_b)=-1/d\)。所以
\[
 v_p(a_{rs})\ge-\lfloor(s-r)/g\rfloor .
\]
这个估计在整座圆分塔上一致。若 \(s\ge g,\ m=s-r\ge1\)，写 \(2s+1=d+v\)，则 \(1\le v=2(s-g)+1\le2m-1\)。若 \(v<p^{b-1}\)，有 \(v_p(d+v)=v_p(v)<m\)。若 \(v\ge p^{b-1}\)，则 \(d+v\le pv\le p(2m-1)<p^{m+1}\)。故在任一层 \(v_p(2s+1)\le m\)。相应项经投影后相对 \(Z^l/l\) 的赋值至少为 \(2mk-m-\lfloor m/g\rfloor>0\)，并随 \(m\) 趋于无穷。这里 \(g\ge2\)，因而证明对所有 \(p\ge5\) 都有效。即使 \(k=1\)，(8) 的首项也保留。

回到真实整数分解。分别代入 \((u,v)=(a,b),(a+c,b+c),(m_a,m_b)\)。由费马式和 \(m_a^p+m_b^p=a+b+2c\)，三个 \(Z\) 的赋值及单位首位依次为
\[
        (ph_0-1,-T/2),\qquad(h_0,T),\qquad(h_0-1,T).
\]
前两组取 \(b=1\)，第三组取 \(b=2\)。除去 \((A)=J_0^p\) 所带的 \(p\)，再由 \((NY)=J_0H_0\) 扣去较深的 \(J_0\)，得到
\[
 \begin{array}{c|c|c}
 \text{坐标} & p\text{ 赋值}&
          \text{除去相应 }p\text{ 幂后的剩余}\\ \hline
 M_{1,r}(J_0),\quad 1\le l\le p-2\text{ 奇}
       &l(ph_0-1)-1 &(-T/2)^l/l\\
 M_{1,r}(H_0),\quad 1\le l\le p-2\text{ 奇}
       &l h_0 &T^l/l\\
 M_{2,r}(\widetilde J)+M_{2,r}(\widetilde H),\quad
                  1\le l<p(p-1)\text{ 奇}
       &l(h_0-1)-v_p(l)& T^l/(l/p^{v_p(l)}).
 \end{array}                                                        \tag{10}
\]
每行 \(l=2r+1\)。所有首位均非零。这给出了对原 \(J_0,H_0\) 各 \((p-1)/2\) 个互相独立的次数，以及对整数指定分支的 \(p(p-1)/2\) 个次数。(3) 还表明第三行的每个单独加数非零，两者之比超越。式 (10) 的首位依赖的是原整数剩余 \(T\)，字符的有理线性组合只依赖 \(p,b,r\)。

**任意层和任意范数距离。** 固定互素 \(u,v\)，令 \(Y_b=(u+\eta_bv)/(1-\eta_b)\)，且保留 (8) 的 \(k,Z\)。对 \(t\ge0\) 有
\[
 N_{F_{b+t}/F_b} Y_{b+t}
     =\frac{u^{p^t}+\eta_b v^{p^t}}{1-\eta_b},\qquad
 v_p M_{b,r}\big((N_{F_{b+t}/F_b}Y_{b+t})\big)
      =l(k+t)-v_p(l).                                               \tag{10a}
\]
除去该 \(p\) 幂的首位为 \((Z/p^k)^l/(l/p^{v_p(l)})\bmod p\)。第一式由圆分范数逐层相乘。再令 \(y=-u/v=(1+Z)/(1-Z)\)。换到 \(y^{p^t}\) 后，
\[
 Z_t=\frac{y^{p^t}-1}{y^{p^t}+1}\equiv p^t Z\pmod {p^{k+t+1}} .
\]
这由 \((1+Z)^p-(1-Z)^p\) 的奇次二项式及两者之和的单位常数逐次得到。将 (8) 用于右侧主元就证得 (10a)。

若在每层使用同一原整数对 \(u=m_a,v=m_b\)，则可取 \(k=h_0-1\)。在 \(Y_b\) 上出现的任意有理素 \(q\) 都在 \(p\) 外，且 \(-u/v\bmod q\) 的阶恰为 \(p^b\)，因为它在标记素上是 \(\eta_b\) 的约化，互素性保证 \(u,v\) 在该处均为单位。各层的有理支撑因此两两不交，并由 (8) 知每层非空。对任意有限层集 \(\mathcal B\)，所有 \(C_b((Y_b);j)\)、\(b\in\mathcal B,\ j\in R_b\)，在代数数域上的秩恰为 \(\sum_{b\in\mathcal B}\varphi(p^b)/2\)。证明只需将 (3) 的对数独立性论证放入这些域的合成域，不同层的标记除子仍互不相交。\(b>2\) 的范数对象由 (10a) 的整数幂确定。原分解 \((Y_2)=\widetilde J\widetilde H\) 位于第二层。

## 5. 第一情形三条边上的有限多项式不能同时任意接近零

设 \(p\nmid abc,\ s=a+b+c,\ H=v_p(s)\)，\(H\ge1\)。对遗漏 \(i\) 的一行，令 \((i,j,k)\) 循环取值，记 \(r_i=-j/k\)，
\[
  L_p(X)=\sum_{n=1}^{p-1}\omega(n)^{-1}X^n,\qquad
  G(X)=(X+1)L_p(X)/X,\qquad b_i=v_p(G(r_i)).
\]
这些定义使 \(b_i=v_p(j-k)+v_p(L_p(r_i))\)。符号 \(\omega(n)\) 位于代数数域 \(E=\mathbb Q(\mu_{p-1})\)，系数取此前选定的 \(p\) 进嵌入。\(\omega(n)\) 全为代数整数单位。第一情形的偏差 \(\Delta_i=D_-(H_i)+(p+1)D_-(I_i)\) 已满足
\[
            \min(v_p(\Delta_i),2H)=H+\min(b_i,H).                   \tag{11}
\]
这直接来自前稿 (33)，其一次项除去 \(s\, (r_i+1)L_p(r_i)\) 后是单位。下面给出与坐标高度无关的界。[偏差的整数来源与有限多项式公式](FERMAT_LOCAL_POWERS_IN_FIXED_CYCLOTOMIC_NORM_FIBRES.md)

首先令
\[
  P(X)=\frac{1-X^p-(1-X)^p}{pX(1-X)}\in\mathbb Z[X],\qquad
  A_p=v_p\operatorname{Res}_X(P,G).
\]
结式非零。为证这一点，选 \(E\) 在 \(p\) 上的另一素，使系数的约化把 \(\omega(n)^{-1}\) 送到 \(n\bmod p\)，即在原嵌入前作复共轭。于是在此素
\[
    \frac{L_p(X)}{X}\equiv\sum_{n=1}^{p-1}nX^{n-1}
                =(1-X)^{p-2}\pmod p .                              \tag{12}
\]
最后的等式可由 \(\sum_{n=0}^{p-1}X^n=(1-X)^{p-1}\) 在特征 \(p\) 下求导得到。\(P(1)=1\)，所以 \(P\) 与 \(L_p(X)/X\) 在特征零互素，因为这两个多项式的首项系数都是单位，约化保持次数。此外 \(P(-1)\ne0\)，故亦与 \(X+1\) 互素。对真实整数比，\(r_i,1-r_i\) 是 \(p\) 单位，而 \(k^p+j^p=-i^p\) 给
\[
 v_p(P(r_i))= v_p\!\left(\frac{-i^p-(s-i)^p}{p k^p r_i(1-r_i)}\right)=H .
\]
用结式的整系数 Bézout 等式得到
\[
                       \min(H,b_i)\le A_p\quad\text{对所有三行}.       \tag{13}
\]
特别地，若 \(H>A_p\)，每一行在 \(H+b_i\le H+A_p\) 位都取得真实非零偏差。

还可把 \(H\) 从两条不同边的界中完全去掉。设 \(U=-j/k,\ V=-k/i\)。两数都是 \(p\) 单位，并且由费马式
\[
                       F(U,V)=1-V^p+(UV)^p=0 .
\]
置
\[
 R(X)=\operatorname{Res}_Y(G(Y),1-Y^p+(XY)^p),\quad
 B_p=v_p\operatorname{Res}_X(G(X),R(X)).
\]
这两个结式均在 \(O_E\) 内定义，最后一个是非零代数整数。事实上 \(G\) 的首末系数都是单位，且在 (12) 的那颗素上，\(G\) 的全部根都在 \(\{1,-1\}\)。若特征零有 \(G(U)=G(V)=F(U,V)=0\)，则 \(U,V\) 都是代数整数单位。在延拓的同一颗素上约化，\(F(\pm1,\pm1)\) 属于 \(\{1,-1,3\}\)，对 \(p\ge11\) 全非零，矛盾。因 \(G\) 首项为单位，取结式时降次不引入伪公共根，亦可用 \(G\) 全部根上的乘积直接看出。逐次应用 Bézout 等式，在所选 \(p\) 进嵌入处有
\[
                    \min(b_i,b_{i'})\le B_p
                     \qquad(i\ne i').                               \tag{14}
\]
确实 \(G(V)\) 整除 \(R(U)\) 于 \(\mathbb Z_p\)，这是第一次 Bézout 等式在 \(F(U,V)=0\) 处的取值。第二次结式属于 \(G(U),R(U)\) 生成的理想。任何两行按循环方向都可选作 \(U,V\)。因此对任一假想解，至少两行有 \(b_i\le B_p\)，无须先给坐标高度设限。本节的常数只需有限多项式运算，尚未强迫 (11) 与整数分解矛盾。

## 6. 第一情形的精确积分及六次根分支上的首个非零位

沿用 \(i,j,k,r=-j/k,s,H,\Delta_i\)，令 \(e=p-1\)。记前稿式 (32) 的局部投影为 \(\mathcal C=E_-/g_-\)，于是 \(\mathcal C\) 消去有理数，\(\mathcal C(O_{f_1})\subset\mathbb Z_p\)。其归一化单位记为 \(\kappa\)。设
\[
 B=\frac{j-k}{jk},\qquad t=\frac{sB}{1-s/j},\qquad r'=\frac{r}{1-t},
 \qquad D=v_p(r'-r)=H+v_p(j-k).
\]
\(j=k\) 与本原性、费马式不相容。事实上这会给 \((-i/j)^p=2\)。又 \(r,1-r^p\) 均为单位，故 \(D\ge1\)。在同一个剩余圆盘上有精确公式
\[
 \boxed{\displaystyle
 \frac{\Delta_i}{\kappa}=-\frac1e\int_r^{r'}
                          \frac{L_p(z)}{z(1-z^p)}\,dz .}             \tag{15}
\]
这里的积分指沿 \(r\) 的收敛幂级数逐项取原函数。按前稿的整数理想等式，
\(\Delta_i/\kappa=\mathcal C\log(1-s(1+\eta_1)/(k+j\eta_1))\)。
分式为 \(1/j+B/(1-r\eta_1)\)，所以对数的真数是有理常数 \((1-s/j)(1-t)\) 乘 \((1-r'\eta_1)/(1-r\eta_1)\)。利用
\[
 \mathcal C((1-z\eta_1)^{-1})=\frac{L_p(z)}{e(1-z^p)},
\]
对 \(\mathcal C\log(1-z\eta_1)\) 求导就得到 (15)。所有分母在此圆盘上均为单位。

置 \(f(z)=L_p(z)/(z(1-z^p))\)。对真实第一情形 \(L_p(r)\equiv0\bmod p\)。这是 \((1-r^p-(1-r)^p)/p\equiv\sum_{n=1}^{p-1}r^n/n\bmod p\) 及 \(v_p(P(r))=H\) 的推论。在当前嵌入处，\(L'_p(X)\bmod p=\sum_{n=1}^{p-1}X^{n-1}\)，在任意 \(r\bmod p\notin\{0,1\}\) 也为零。由于 \(f'(r)\in p\mathbb Z_p\)，(15) 给出
\[
 -\frac{e\Delta_i}{\kappa(r'-r)}\equiv f(r)\pmod {p^{D+1}}.        \tag{16}
\]
确实 \(f\) 在 \(r\) 的展开系数都是 \(p\) 整的。平均积分的一次误差为 \(f'(r)(r'-r)/2\)，次数 \(m\ge2\) 的误差赋值至少 \(mD-v_p(m+1)\ge D+1\)。与 (11) 相比，(16) 还读出等于截断界的那一位。

**六次根分支。** 假设某个 \(r_i\bmod p\) 是本原六次根。则 \(p\equiv1\bmod6\)，三条边都约化为同一根，记其在 \(\mathbb Z_p\) 的六次单位根提升为 \(\theta\)。定义
\[
 c_p=v_p(2^{p-1}-1)+v_p(3^{p-1}-1)-1,\qquad
 d_\theta=v_p(L'_p(\theta)),\qquad v_p(0)=+\infty .
\]
则存在整数 \(d\ge4\)，满足
\[
 \begin{split}
 H&=2d,\qquad v_p(r_i-\theta)=d\quad (i=a,b,c),\\
 \boxed{\displaystyle
 \min_i v_p(\Delta_i)
     =H+\min\{c_p,\ d+d_\theta,\ 2d\}.}                              \tag{17}
 \end{split}
\]
右侧三项若有唯一最小者，每一条边的赋值都等于 (17)。对满足第一情形全部整数条件的点，\(c_p\ge3\)，故三条边的偏差均至少到 \(H+3\) 位，且其中至少一条在 \(2H\) 位以内非零。如果 \(2^{p-1}-1\) 与 \(3^{p-1}-1\) 在 \(p\) 的赋值恰好都是二，则三条偏差都恰在 \(H+3\) 位。这里用到项目从整数理想导出的两条 Wieferich 必要条件以及三个坐标各为当地 \(p^3\) 次幂。[底数 2、3 的推导](FIRST_CASE_FOURTH_TEICH_LIFT.md) · [三坐标的局部幂深度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

先算常数项。取 \(\chi(n)=\omega(n)^{-1}\)，按模 \(p\) 延拓且令 \(\chi(p)=0\)，定义有理函数
\[
 T(z)=\frac{L_p(z)}{1-z^p}=\sum_{n\ge1}\chi(n)z^n .
\]
末式是形式幂级数，下面的恒等式于是对有理函数成立。由 \(\chi(-n)=-\chi(n)\) 有 \(T(z^{-1})=T(z)\)。分子在 \(1\) 消失，使该处成为可去奇点，\(T(1)=-p^{-1}\sum_{n=1}^{p-1}n/\omega(n)\) 的赋值恰为 \(-1\)。几何级数相加给 \(\sum_{\rho^m=1}T(\rho z)=m\chi(m)T(z^m)\) 对 \(m=2,3\) 成立。令 \(\rho=\theta^2\)，则 \(-\theta=\rho^{-1}\)，故
\[
 2T(\rho)=(3/\omega(3)-1)T(1),\quad
 T(\theta)=(2/\omega(2)-1)T(\rho),\quad v_p(L_p(\theta))=c_p.       \tag{18}
\]
最后一步使用 \(1-\theta^p\) 为单位，以及 \(v_p(m/\omega(m)-1)=v_p(m^{p-1}-1)\)。这解释了两个底数的赋值为何相加。

再算三条边随原坐标变化的项。由 \(F(U,V)=0\bmod p\) 有 \(V=1/(1-U)=U\bmod p\)，故三者确在同一圆盘。各坐标比模 \(p^4\) 已是其 Teichmüller 提升，故 \(v_p(r_i-\theta)\ge4\)。\(P(\theta)=P'(\theta)=0\)，直接求导得 \(P''(\theta)=-(p-1)\)，因为 \(\theta(1-\theta)=1,\ \theta^p=\theta\)。由 \(P\in\mathbb Z[X]\) 及 \(v_p(P(r_i))=H\) 得 \(v_p(r_i-\theta)=H/2=d\)。写 \(r_i=\theta+p^d z_i\)。对 \(V^p=(1-U^p)^{-1}\) 在 \(\theta\) 展开至模 \(p^{d+2}\)，得 \(z_{i'}=\theta^2 z_i\bmod p\)。三条边的 \(z_i\) 因而是三个互异非零剩余。

在 \(\theta\) 处有 \(L'_p(\theta)\equiv0,\ L''_p(\theta)\equiv1\bmod p\)。后一式由 \((X^{p-1}-1)/(X-1)\) 求导并用 \(\theta(\theta-1)=-1\) 得到。记 \(m=\min(c_p,d+d_\theta,2d)\)。在 \(\theta+p^d z_i\) 展开 \(L_p\)，除以 \(p^m\) 并约化，所得是关于 \(z_i\) 的同一个次数至多二的非零多项式。非零系数对应达到最小值的那些次数，三次以上的误差赋值至少 \(3d\)。三个 \(z_i\) 中至少有一个不为其根。只有一个次数达到最小值时，三者都不为根。此圆盘上 \(j-k\) 是单位，故 (16) 的 \(D=H\)，而 \(m\le2d=H\)。这就把最小赋值精确传回三个整数理想偏差，证得 (17)。

## 7. 任意剩余阶上的和，以及二、三、四阶的整数行

设 \(m>1,\ m\mid p-1\)。对上一节 \(T\) 的分布关系作 Möbius 反演，得到对该阶全部本原根的精确等式
\[
 \sum_{\operatorname{ord} z=m}T(z)
   =T(1)\prod_{\ell^\nu\parallel m}
             \left(\frac{\ell}{\omega(\ell)}\right)^{\nu-1}
             \left(\frac{\ell}{\omega(\ell)}-1\right).                \tag{19}
\]
其 \(p\) 赋值为 \(-1+\sum_{\ell\mid m}v_p(\ell^{p-1}-1)\)，不同素数各计一次。确实 \(d/\omega(d)\) 完全积性，且对 \(d\mid p-1\)，在 \(z=1\) 代入分布公式时会遇到的极点都是可去的。在 \(m=2,3,4,6\) 时，\(T(z)=T(z^{-1})\) 使所有本原值相同，项数又是单位，因此这一赋值就是每个 \(L_p(z)\) 的赋值。

对 \(m=2,3,4\) 可进一步与整数行中的 \(H\) 比较。假设 \(r=-j/k\) 的剩余阶为 \(m\)，取其 Teichmüller 提升 \(\theta\)，写
\[
 t_0=v_p(r-\theta),\qquad
 c=v_p(\ell^{p-1}-1)-1,\qquad
 \ell=2,3,2\ \text{分别对应 }m=2,3,4 .
\]
\(t_0\ge4\) 且有限，因非实单位根不可能等于有理 \(r\)，而 \(r=-1\) 已排除。式 (19) 给 \(v_p(L_p(\theta))=c\)。同时
\[
 P(\theta)=\frac{1-(1-\theta)^{p-1}}{p\theta},
 \qquad v_p(P(\theta))=c .
\]
在阶二用 \(1-\theta=2\)，在阶三、四分别用 \((1-\theta)^2=-3\theta,-2\theta\)。平方没有改变赋值，因为 \((1-\theta)^{p-1}\equiv1\bmod p\)。

又有 \(P'(\theta)=-(p\theta+1-2\theta)P(\theta)/(\theta(1-\theta))\)。当 \(c\ge1\)，在模 \(p\) 下 \(P''(\theta)=1/(\theta^2(1-\theta)^2)\ne0\)，可由分子求二阶导并用 \(P(\theta),P'(\theta)\equiv0\bmod p\) 得到。因此
\[
 H=\min(c,2t_0)\quad(c\ne 2t_0),\qquad H\ge2t_0\quad(c=2t_0).
                                                                    \tag{20}
\]
当 \(c=0\)，两侧由 \(P(r)\equiv P(\theta)\bmod p\) 直接比较。特别地，整数解的 \(H\ge4\) 强迫 \(p^5\mid\ell^{p-1}-1\)。若进一步 \(c\le t_0\)，则 \(H=c\)。由于 \(L'_p(\theta)\equiv0\bmod p\)，此时 \(v_p(L_p(r))=c\)，代入 (16) 得到
\[
  v_p(\Delta_i)=
   \begin{cases}
      2H+t_0,&m=2,\\
      2H,&m=3,4 .
   \end{cases}                                                       \tag{21}
\]
这里 \(v_p(j-k)=t_0\) 恰对应 \(m=2\)，其余两种阶有 \(v_p(j-k)=0\)。式 (21) 给出了旧截断式 (11) 无法分辨的一位及以上的读数。

## 8. 三条边的奇字符何时可能有精确线性关系

续稿已消去本节 (22) 的有限高度例外，并把奇字符独立性推广到第二情形。其证明将每条边的完整理想范数与整数高度比较，在三颗原坐标素处同时得到全部奇字符的可逆矩阵。[三颗原坐标素，第 1–3 节](FERMAT_THREE_PRIMES_ON_THE_ORIGINAL_SIDES.md)

仍在第一情形。令 \(A_i=j+\eta_1 k\)，\((A_i)=I_i^p\)，\((B_i)=I_iH_i\)，且 \(R_i=B_i/(-\eta_1\bar A_i)\)。对 \(G=\operatorname{Gal}(F_1/\mathbb Q)\) 的每个奇字符 \(\chi\) 定义
\[
 Y_{i,\chi}=\sum_{\gamma\in G}\chi(\gamma)\log_p(\gamma R_i).
\]
为处理不同边可能重叠的有理支撑，定义仅依赖 \(p\) 的正整数
\[
 W=\operatorname{lcm}_{1\le t<p}
       |\operatorname{Res}(\Phi_p(X),1-X-X^t)|,\qquad
 W^*=\prod_{\substack{q\mid W\\q\equiv1\bmod p^2}}q^{v_q(W)}.
\]
已由原费马等式证明 \(\gcd(NH_j,|abc|)\mid W^*\) 对每个 \(j\) 成立。[原整数分解的整重数结式界，第 5 节](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

**定理。** 若这 \(3(p-1)/2\) 个 \(Y_{i,\chi}\) 在代数数域上线性相关，则至少有一行满足
\[
                    NI_i\mid W^*,\qquad
           \max(|a|,|b|,|c|)^{p-1}<4(W^*)^p .                       \tag{22}
\]
更细地，若关系只使用一组行，则其中至少一行的范数整除 \(W^*\)。在 (22) 的高度范围以外，三个实际 \(\Delta_i\) 也在代数数域上线性无关，因为它们是同一奇字符的三个 \(Y_{i,\chi}\) 乘同一个非零常数。

用 \(Z_i=R_i/\bar R_i\) 代替 \(R_i\)，奇字符和恰变为原值的两倍。所有 \(\gamma Z_i\) 的复绝对值在每个嵌入下均为一，其 \(p\) 进绝对值也为一。对于这些数，对数的有理线性关系恰为它们的除子向量的有理线性关系。确实清分母后，除子为零的乘积是全部复绝对值为一的整体单位，Kronecker 定理使它成为单位根。反过来，对数为零的当地单位必为单位根。取这些对数的一个有理基，Brumer 定理给其在代数系数上的独立性。故任意代数线性关系都可逐素读作相应的加权赋值和为零。这一步允许同一颗有理素在多行反复出现。

若 \(\sum_{i,\chi}d_{i,\chi}Y_{i,\chi}=0\)，对任一 \(\mathfrak q\) 及其全部共轭取上述赋值。将 \(\mathfrak q\) 换为 \(\delta\mathfrak q\) 时，第 \(\chi\) 组的赋值和乘 \(\chi(\delta)\)，由变量代换即得。对 \(\delta\in G\) 作字符正交求和，所以每个 \(\chi\) 的赋值和各自在每颗素上为零。选一组非零系数，固定复嵌入，并选使 \(|d_{i,\chi}|\) 最大的行 \(i\)。

任取 \(q\mid NI_i\) 及其原标记，写 \(w=v_q(NI_i)>0\)。\(I_i\) 的范数整除 \(|i|\)，不同 \(I_i\) 的有理支撑两两不交，且 \(H_i\) 与 \(I_i\) 的有理支撑也不交。在这颗标记及其共轭的 \(R_i\) 赋值分别为 \(w,-pw\)。因此 \(Z_i\) 的加权赋值和，其复绝对值恰为 \(2(p+1)w\)。任意另一行 \(j\) 只能由 \(H_j\) 提供该有理素，而每个 \(H_j\) 在 \(q\) 上只取一支，其 \(Z_j\) 的相应绝对值至多 \(2v_q(NH_j)\)。所以选定的复嵌入给出
\[
                (p+1)w\le\sum_{j\ne i,\,d_{j,\chi}\ne0}v_q(NH_j).
\]
右边至多有两项，至少一项达到 \(w\)。又 \(q^w\mid |i|\)，故 \(q^w\mid W^*\)。对 \(NI_i\) 的每颗素如此比较，得到整除式。

最后设 \(M=\max(|j|,|k|),\ H_\infty=\max(|a|,|b|,|c|)\)。费马式给 \(H_\infty\le2^{1/p}M\)。同号时 \((j^p+k^p)/(j+k)\ge M^{p-1}/2\)，异号时由正幂的差商得下界 \(M^{p-1}\)。两种情况下均有
\[
   (NI_i)^p=\frac{j^p+k^p}{j+k}
        \ \ge\ \frac{H_\infty^{p-1}}{2^{\,1+(p-1)/p}}
        \ >\ \frac{H_\infty^{p-1}}4 .
\]
由此得 (22)。结合续稿的严格范数不等式，若能从原整数推出三行奇字符之间有非平凡精确线性关系，即得矛盾。[消去有限高度例外的证明](FERMAT_THREE_PRIMES_ON_THE_ORIGINAL_SIDES.md)

**复算。** [复算程序](verify_separate_marked_cyclotomic_trace.py)对两层中的八个实际主理想分解完整范数并在全部标记上的上层有限域中取符号，再与式 (2) 的固定域对数迹比较。例如 \(p=3,b=2,(u,v)=(26,1)\) 只有一颗范数为 \(102966067\) 的标记素，\(C_2(1)\equiv9\bmod81\)。对 \(p=5,b=2,(u,v)=(24,1)\) 的五颗标记素，带重数总和为 \(35\bmod125\)。另将原对数直接在 \(X_b\) 的最小多项式下展开，核对了含 \(p\mid l\) 及 \(b=4,k=1\) 在内的 399 个奇次坐标。对 \(11\le p\le10000,\ p\equiv1\bmod6\) 的 610 个素数，把 \(L_p(\theta)\) 直接算至模 \(p^3\)，其中 608 个赋值一，\(1093,3511\) 的赋值二，与 (18) 的两项底数计算逐个对得上。七个局部费马点通过 (16)–(17) 的检验，其中 \(1093,3511\) 的实例均有 \(H=8\)，三条偏差的赋值都等于十。式 (19) 对六个素指数的全部剩余阶逐项复算。式 (21) 还有三个 \(H=1\) 的局部检验，其中二阶分支的偏差赋值为六，四阶分支为二。这些局部点用于检验符号与精度。
