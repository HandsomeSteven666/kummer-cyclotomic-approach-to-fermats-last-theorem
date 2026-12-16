# 第二情形的侧边杯积与高坐标线性因子的素数

设 \(A^p+B^p=C^p,\ p\mid C\) 为假想本原非零整数解，\(p\ge7\)，\(K=\mathbf Q(\zeta_p)\)，\(F=K^+\)，\(g=(p-1)/2\)。记 \(\lambda=1-\zeta_p,\ \kappa_i=(1-\zeta_p^i)(1-\zeta_p^{-i})\)，\(S'\) 为 \(pABC\) 上的有限素。假定中央边实际谱包含于 \(4,6,\ldots,p-3\)，且其每个非零权 \(k\) 满足 \(\theta_k=e_k[1-\zeta_p]=0\)。中央首类为零是这一假设的特例。前稿给出了三边全部复因子在 \(S'\) 分裂、每个普通实圆分单位在 \(AB\) 及 \(q\mid C,\ q\nmid p(A+B)\) 上可开 \(p\) 次根，且 \(p^2\mid C\)。以下不对侧边的实际谱作同样的圆分单位消失假设。[三边分裂与野处深度，第 1–5 节](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)

固定一条侧边 \(D\in\{A,B\}\)。写
\[
 m_i=1+c_D\kappa_i,\qquad c_D=\frac{DC}{(D-C)^2},\qquad
 [m_1]=\sum_{j=1}^r v_j,\qquad v_j=e_{2a_j}[m_1]\ne0.
\]
\(1\le a_j<g\) 互异。平凡分量为零，因为 \(\prod_{i/\pm}m_i=\pm(D'/(D-C))^p\)，\(D'\) 为另一坐标。\(r\) 是这条侧边实际轨道的维数，每个 \(K(\sqrt[p]{v_j})\) 都在 \(S'\) 完全分裂。置
\[
 Q=\{q\text{ 为素数}:q\mid A+B,\ q\ne p,\ p\nmid v_q(C)\},
 \qquad C_{\rm side}(r)=(3r+1)(8r^2-2r-1)+r+2\quad(r\ge1).
\]
对 \(q\ne p,\ q\mid A+B\)，有 \(q\mid C,\ v_q(A+B)=p\,v_q(C)\)，由互素性及局部提升指数公式即得。

**高半权的实际剩余证据【本稿推导】。** 设 \(1\le m,h<g\)，在通常只删野素的圆分杯积上有
\[
  (\chi_{v_j}\otimes\log_{\zeta_p})
      ((\theta_{2m},\theta_{2h})_{\{\lambda\}})\ne0,\qquad
  h>C_{\rm side}(r).                                                   \tag{1}
\]
则在 \(Q\) 中存在一颗 \(q\)，使普通实圆分单位类 \(\theta_{2m}\) 在某个 \(K_{\mathfrak q},\ \mathfrak q\mid q\) 不是 \(p\) 次幂。该素满足
\[
              \operatorname{ord}_p(q)\mid 2m-1,\qquad
              p^2\nmid v_q(A+B).                                      \tag{2}
\]
特别地，若 \(g\ge2C_{\rm side}(r)\)，每个能被圆分 \(p\)-单位杯积检出的非零实际侧向 \(v_j\) 均要求出现这样的线性素。确实，已有内部非消失定理给一个非零对 \(m+h=g+a\)，其中 \(a\ge2,\ a+1\le m,h\le g-1\)。可交换两个输入，令 \(h\) 为较大者，则 \(h>g/2\)。两条侧边分别使用自己的 \(r\)，但约束的是同一 \(Q\)。若 \(Q\) 为空或其每颗素的模 \(p\) 阶均为偶数，则满足上述大小界的侧边没有可检出的实际方向。此结论在原整数点建立。[高总次内部对与选权，第 3 节](SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md)

## 1. 侧边补数的全局范数与野处一次矩

对 \(i\ne\pm b,\ i,b\ne0\bmod p\)，取
\[
 u=m_i/m_b,\qquad w=u-1=c_D(\kappa_i-\kappa_b)/m_b.
\]
\(u,w\) 均为 \(S'\)-单位。事实上 \(D-C\) 的素支撑在 \(D'\) 中，\(m_b\) 的分子仅在 \(D'\) 有素因子，且 \((\kappa_i-\kappa_b)^2=\kappa_{i+b}\kappa_{i-b}\)。取普通实圆分单位代表 \(z\)，假设它在 \(Q\) 的各颗上素均可开根。置 \(L=K(\sqrt[p]u)\)、\(P=K(\sqrt[p]z)\)。二域独立时 \(LP/K\) 的分解群处处循环：在 \(S'\) 中 \(L\) 全裂，在其余有限素两域均不分歧。各处 \(w\) 都是 \(LP/K\) 局部范数。只需解释 \(S'\) 中 \(P\) 未分裂的素。在野处，\(z,w\) 为实类，复共轭迫使 Hilbert 符号为一。在非野处只可能为 \(q\mid A+B,\ q\notin Q\)，由 \(q\mid C,\ D,D-C\) 为单位及 \(\kappa_i-\kappa_b\) 在该处为单位，得 \(v_{\mathfrak q}(w)=v_q(C)\equiv0\bmod p\)；而 \(P/K\) 在此不分歧。

现固定 \(N_{L/K}(\sqrt[p]u-1)=w\) 这个精确原像。它是 \(L\) 中的 \(S'\)-单位，因为 \(\sqrt[p]u\) 在 \(S'\) 外为单位，而 \(\sqrt[p]u-1\) 的范数在那里亦为单位。在 \(P\) 已全裂的地方一次矩为零；在 \(S'\) 外对不分歧字符计算单位也给零。对上述非野 \(q\notin Q,\ q\mid A+B\)，有 \(u\equiv1\bmod\mathfrak q\)，将根 \(r\equiv1\bmod\mathfrak q\) 的分支标为零。其余各分支 \(\zeta_p^j r-1\) 均为单位，故其 Artin 读数为零。第零分支在一次矩中的系数为零。处处局部范数保证移动原点不会改变矩。[双循环范数一次矩的充要性，第 2 节](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

野处取 \(v_\lambda(\lambda)=1,\ e=v_p(C)\ge2\)。平方差公式给 \(v_\lambda(\kappa_i-\kappa_b)=2\)，故 \(v_\lambda(w)=e(p-1)+2\)。在野处选实根 \(r\) 并标为零。其实剩余为一，且 \(v_\lambda(r-1)\) 为正偶数；在该深度 \(v_\lambda(r^p-1)=v_\lambda(r-1)+p-1\)，所以 \(v_\lambda(r-1)=(e-1)(p-1)+2\ge p+1\)。对 \(j\ne0\)，
\[
             \frac{\zeta_p^j r-1}{\zeta_p^j-1}\in U_p=1+\lambda^p\mathcal O_{K_\lambda}.
\]
\(U_p\) 的 Kummer 类仅给不分歧扩张，故与单位 \(z\) 的符号为一。可直接置 \(\pi=\zeta_p-1\)，对 \(1+\pi^p d\) 作换元 \(Y=1+\pi T\)，所得首一整式模 \(\pi\) 为 \(T^p-T-\bar d\)，在有限剩余域可分，开根至多需要不分歧扩张。再将 \(\zeta_p^j-1=\zeta_p^{j/2}(\zeta_p^{j/2}-\zeta_p^{-j/2})\) 分解，其中 \(j/2\) 模 \(p\) 解释。后一因子共轭变号，而 \(-1\) 是 \(p\) 次幂，故它与实 \(z\) 的野符号为一。前一因子与 \(z\) 的野符号由全局乘积公式亦为一，因为在非野处二者都是单位。因此全部非零编号分支的野 Artin 读数为零。野处 \(z\) 自身可产生分歧。这一计算也适用于任一在野处为单位、在非野处赋值均为 \(p\) 倍数的实伪单位 \(z\)，前提是在例外的温和素处满足上面的分裂或一阶矩条件。

一次矩判据现在给出 \(w\in N_{LP/K}(LP)^\times\)。为将其写回杯积，用 \(P/K\) 为第一层，\(L/K\) 为 Artin 测试。记 \(H'(z,w,u)\) 为 \((z,w)_{S'}\) 的理想类部分在 \(\chi_u\) 下的值。各处 Hilbert 符号为一，故该部分有定义；又 \(\chi_u\) 在 \(S'\) 全裂，从普通类群降到 \(S'\)-类群。上层 \(LP/P\) 处处不分歧且在 \(S'\) 全裂，理想杯积公式把这个值等同于上述双循环障碍（至多差符号）。因此
\[
                             H'(z,w,u)=0.                            \tag{3}
\]
若 \(u\) 或 \(z\) 平凡，式 (3) 由线性直接得到；若两者成比例，则 \(P=L\)，理想公式中的 \(P\)-理想范数被 \(\chi_u\) 消去，仍得 (3)。此证法不需要在野处对一个分歧的 \(P/K\) 取普通理想 Artin 字符。[McCallum–Sharifi，定理 2.4](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf#page=7) · [双循环障碍与 \(S\) 外理想公式](SECOND_CASE_SIMULTANEOUS_NORMS_FROM_THE_ACTUAL_INTEGER_RADICAL_FIELD.md)

## 2. 闭区间二项式列与圆分单位的剩余值

固定 \(z=\theta_{2m}\) 的普通实圆分单位代表。反设它在 \(Q\) 的所有上素都有根。由第一节，在 \(S'\)-幂类中将 (3) 的第二输入展开：
\[
 [w]=[c_D]+2\theta_0+
    \sum_{h=1}^{g-1}\big((i+b)^{2h}+(i-b)^{2h}\big)\theta_{2h}
    -[m_b].                                                         \tag{4}
\]
这是平方差公式及 \(e_{2h}[\kappa_1]=2\theta_{2h}\) 的直接结果，只在 \(i\ne\pm b\) 时写 (4)。右边各项同 \(z\) 的局部符号分别为一：普通虚单位与实 \(p\)-单位在野处由共轭处理；有理项 \(c_D\) 在仅余的未分裂温和素均有 \(p\) 倍赋值。在只删野素已定义的两输入上，扩大为 \(S'\) 是理想类的自然商；这不改变由在 \(S'\) 全裂的 \(v_j\) 所读出的数值。

令 \(b=1,\ X=i^2\in\Gamma=(\mathbf F_p^\times)^2\)，则 \([m_i]=\sum_j X^{a_j}v_j\)。置 \(t=1-m\bmod g,\ h_j=t-a_j\bmod g\)，取 \(0,\dots,g-1\) 的代表。纯权选择律 \(m+h+a_j\equiv1\bmod g\) 使 (3) 成为
\[
 \sum_{j:\,h_j\ne0} A_j (X^{a_j}-1) F_{h_j}(X)
         =B_0+\sum_{j=1}^r B_j X^{a_j},
 \quad F_h(X)=2\sum_{l=0}^h\binom{2h}{2l}X^l,\quad
 A_j=H'(z,\theta_{2h_j},v_j).                                    \tag{5}
\]
固定分母项和全部不依赖 \(X\) 的第二输入只给右侧所列频率。等式在 \(X=1\) 也成立，因原来的第三输入在此为零。比较 \(\mathbf F_p[X]/(X^g-1)\) 中的系数，令 \(C_h(l)=2\binom{2h}{2l}\) 于 \(0\le l\le h\)，其余剩余类取零，则第 \(j\) 列为 \(C_{h_j}(t-l)-C_{h_j}(l)\)。这里两端 \(0,h\) 均保留。

只留 \(A_j\ne0,\ h_j>0\) 的 \(s\le r\) 列，令 \(H\) 为其中最大的 \(h_j\)。在 \([1,H-1]\) 去掉 \(t\) 及右侧的至多 \(r\) 个非零频率，余下至少 \(H-2-r\) 个位置。先在 \(t\) 处分段，反射取 \(T-l\)，\(T=t\) 或 \(t+g\)。前向项在 \(l=h+1\) 起变零，至多 \(s-1\) 个切点；反向项在 \(l\equiv t-h\bmod g\) 起活动，每个 \(h\) 至多给一个切点，另一端 \(t\) 已删除。再删裸频率，至多 \(2s+1+r\) 段。每段上 \(C_H(l)\ne0\)，且活动项在底多项式 \(P_{g-h}(l),P_{g-h}(T-l)\) 上取值，其中 \(P_d(l)=\prod_{u=1}^{2d}(2l+u)/(2d)!\)；公共因子 2 无碍。包括端点的二项同余仍给 \(P_{g-h}(l)=\binom{2h}{2l}\)。同一 \(h\) 两项同时出现时，其差次数恰为 \(2(g-h)-1\)，因为 \(P_{g-h}(T-l)=P_{g-h}(l+h-T)\) 且 \(T\ne h\bmod p\)（\(a_j\ne0,\ 0\le T<p\)）。故全部活动底多项式线性无关，相邻两点间的超几何分母亦非零。既有差分行列式引理对最多 \(2s\) 项给每段长度至多 \(c(s)=8s^2-2s-1\)。从而
\[
                  H\le (2s+1+r)c(s)+r+2\le C_{\rm side}(r).
\]
这与 (1) 矛盾。最后，温和素 \(q\) 在 \(K/\mathbf Q\) 的 Frobenius \(\sigma_q\) 在当地剩余单位模 \(p\) 次幂上作用为 \(q\)，在 \(\theta_{2m}\) 上作用为 \(q^{2m}\)。非零剩余类迫使 \(q^{2m-1}=1\bmod p\)，证得 (2)。[差分行列式与反射底多项式，第 1–2 节](SECOND_CASE_CASORATIAN_BOUNDS_FOR_ARBITRARY_WEIGHT_SPECTRA.md)

**一维侧轨道的小指数【本稿推导】。** 若 \(r=1,\ g\ge5\)，则第一个输入在 \(Q\) 全裂时，(5) 给每个 \(1\le h<g\) 的 \(A_1=0\)，无需半权界。否则，因右端在 \(X=1\) 为零，除以 \(A_1\) 得 \((X^{a_1}-1)(F_h(X)-B)=0\)。于是 \(F_h-B\) 的系数支撑在 \(\mathbf Z/g\) 中按 \(a_1\) 平移不变。若 \(1\le h\le g-2\)，该支撑为 \([1,h]\) 或 \([0,h]\)，非空真区间没有非平凡的平移稳定子。若 \(h=g-1\)，对 \(X=i^2\ne1\) 有 \(F_h(X)=(1+i)^{-2}+(1-i)^{-2}=2(1+X)/(1-X)^2\)。这个非恒有理函数取值 \(B\) 的点至多两个，而 \(X^{a_1}\ne1\) 的点数为 \(g-\gcd(a_1,g)\ge3\)，矛盾。故只要内部杯积对检出这一侧向，**两枚**普通实圆分单位各自在 \(Q\) 中有见证，允许两颗素不同。

## 3. 在高坐标的线性素上相干选根

**侧边可见分量消失定理【本稿推导】。** 继续假设开头的中央谱条件。对任一侧边、任一非零实际方向 \(v_j\)，一个非零内部杯积对的半权 \(m,h\) 必须**同时**不超过 \(C_{\rm side}(r)\)，无论两枚单位在 \(Q\) 有怎样的剩余值。因此若 \(g\ge2C_{\rm side}(r)\)，该侧的实际轨道只含未被圆分杯积检出的方向。本节的结论是在原整数起点；它允许 \(Q\) 非空且其中各素确实有非幂圆分单位。

**紧支撑类与普通 Artin 读数。** 取 \(X=\operatorname{Spec}\mathcal O_{K,S'}\)，\(p\) 在 \(X\) 上可逆，\(K\) 无实处。这里的 \(H_c^1(X,\mu_p)\) 是算术紧支撑上同调，局部化正合列含
\[
 \mu_p(K)\longrightarrow\bigoplus_{v\in S'}\mu_p(K_v)
 \xrightarrow{\partial} H_c^1(X,\mu_p)\longrightarrow H^1(X,\mu_p)
 \longrightarrow\bigoplus_{v\in S'}H^1(K_v,\mu_p).
\]
复无穷处按修正 Tate 上同调取零。一个 \(S'\)-单位 \(d\) 及其在每个 \(v\in S'\) 的 \(p\) 次根定义紧支撑类，即 Kummer 挠子及指定的局部截面。所有根同时乘以同一全局 \(\zeta_p^a\) 不改此类。以加法记幂类，取双普通、一紧支撑的三重积
\[
 T(z,y,\widetilde d)=
       \operatorname{tr}_K(z\smile y\smile\widetilde d)
       \in H_c^3(X,\mu_p^{\otimes3})\simeq \mu_p^{\otimes2}.
\]
右侧将 \(H_c^3(X,\mu_p)\) 以算术迹识别为 \((\mathbf Q/\mathbf Z)[p]\)，再用 \(\zeta_p\) 将结果标量化。故 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 在未标量化的目标上作用为 \(\omega^2\)。若 \(z\smile y\) 在每一处的 Brauer 类为零，Kummer 正合列使其属于 \((\operatorname{Pic}(X)/p)\otimes\mu_p\)。在此子群上，此配对等于普通 Artin 评价，无关所选局部截面。具体地，对 \(v\notin S'\)，素理想的 Kummer 类为闭点的 Gysin 类；投影公式把与 \(\widetilde d\) 配对的迹化为闭点上的一次上同调类在 Frobenius 的取值。这就是 \(K(\sqrt[p]d)\) 在 \(v\) 的 Artin 字符，取相反的互反约定只产生一个全局公符号。素理想生成 \(\operatorname{Pic}(X)\)，得出所述相容性。[Milne，《Arithmetic Duality Theorems》第二章第 2–3 节，局部化、迹与对偶](https://www.jmilne.org/math/Books/ADTnot.pdf#page=173) · [Bleher 等，第 5 节，局部及整体对偶的 Artin–Hilbert 评价](https://arxiv.org/pdf/1705.07110#page=13)

**选择整个侧轨道的局部根。** 先对具体元素 \(m_1\) 选根。在每个非野 \(q\mid C,\ q\mid A+B\) 的上素选唯一剩余为一的根，存在性由 \(m_1\equiv1\) 和 Hensel 引理给出。在唯一野处取 \(F_\kappa=K_\lambda^{\langle\mathrm{conj}\rangle}\) 中的根。该局部域不含非平凡的 \(p\) 次单位根，故此根唯一。其余 \(S'\) 素已有根，把共轭的成对素处的选择配成共轭；若该素被复共轭固定，则可在其固定子域选根，因为局部扩张次数至多二而 \(p\) 为奇数。于是所得 \(\widetilde m_1\) 被复共轭固定。对所有 \(i\) 定义 \(\widetilde m_i=\sigma_i\widetilde m_1\)，它与 \(i\) 或 \(-i\) 的代表选择无关。这样在任何线性素上仍是唯一剩余为一的根，野处仍是实根。对 \(u=m_i/m_b\)，令 \(\widetilde u=\widetilde m_i-\widetilde m_b\)。此构造没有要求侧边幂类的全部线性关系也在相对选根后成立。

**用精确范数的投影公式计算。** 取普通实圆分单位 \(z\)，允许它在上述线性素和野处没有根。对 \(i\ne\pm b\)，令 \(Y/X\) 为 \(R^p=u\) 定义的有限 étale 挠子；\(w=u-1\) 与 \(u\) 为 \(S'\)-单位，故 \(R-1\) 在 \(Y\) 上是单位，且
\[
  [w]=\operatorname{cor}_{Y/X}[R-1],\qquad
  T(z,w,\widetilde u)
   =\operatorname{tr}_Y
      \big(\operatorname{res}z\smile[R-1]\smile\operatorname{res}\widetilde u\big).
\]
第一等式在 \(H^1\) 中来自元素范数 \(\prod_{j}(\zeta_p^jR-1)=u-1\)；第二等式是有限 étale 迹与杯积的投影公式。即使 \(u\) 在 \(K\) 为幂，\(Y\) 也是 \(p\) 个分支的并，这两个等式照常成立。

在 \(Y\) 上，\(R\) 是同一挠子的全局截面。故 \(\operatorname{res}\widetilde u\) 是一个局部 \(H^0\) 族的边界；在 \(v\in S'\) 的分支 \(R=\zeta_p^j r_v\) 上，其值为 \(\zeta_p^{-j}\)，其中 \(r_v\) 是所选局部根。由局部化的杯积相容性 \(\alpha\smile\partial b=\pm\partial(\operatorname{res}\alpha\smile b)\)，及迹在局部 Brauer 不变量上的求和公式，右端在固定取向下即
\[
           \pm\sum_{v\in S'}\sum_{j=0}^{p-1}
                        j\,\operatorname{inv}_v(z,\zeta_p^j r_v-1).
\]
这里 Hilbert 不变量统一用 \(\zeta_p\) 写成 \(\mathbf F_p\) 数。相对取标为 \(j\) 或 \(-j\) 只改变公符号；各处使用的起点一直是所选的 \(r_v\)。在每个非野线性素，\(r_v\equiv1\)，故 \(j\ne0\) 的分支均为单位，与单位 \(z\) 的温和 Hilbert 符号为一。野处的非零编号分支由第 1 节的 \(U_p\) 计算给零。其余 \(S'\) 素上的 \(z\) 本身为幂，第零分支的权又为零。于是
\[
                         T(z,w,\widetilde u)=0.                     \tag{6}
\]
此处没有设 \(w\) 在每处为 \(K(\sqrt[p]z)\) 的范数，也没有用各地方行和为零来换动局部起点。

**只有有理系数可以增加一个频率。** 固定 \(b=1,\ z=\theta_{2m},\ 1\le m<g\)，在 (6) 中代入 (4)。除 \([c_D]\) 外，所有第二输入同 \(z\) 的全体局部 Brauer 类均为零：它们在非野处是虚单位，在野处两项均为实幂类。因此这些项按上面的 Artin 计算只读到普通类 \(u=[m_i]-[m_1]\)，正好保留 (5) 的 \(r\) 条列及原有的裸频率。有理系数则通过整个紧支撑类读取，且对每个 \(i\) 精确地有
\[
 T(z,[c_D],\widetilde m_i-\widetilde m_1)
       =(i^{2-2m}-1)T(z,[c_D],\widetilde m_1).
\]
因为 \(z\) 的权为 \(2m\)，有理类 \([c_D]\) 为权零，而迹的目标权为二。用 \(X=i^2\) 及 \(t=1-m\bmod g\)，新增的项仅为 \(B(X^t-1)\)。式 (5) 在此修正后于整个 \(\Gamma\) 成立，在 \(X=1\) 两端直接为零。第 2 节的差分行列式证明原已删除 \(t\)，也没有使用频率零的位置；故它给出同一个 \(C_{\rm side}(r)\)。于是任何 \(h>C_{\rm side}(r)\) 的目标投影 \(A_j\) 均零。交换两枚圆分单位消去 \(m>C_{\rm side}(r)\) 的另一种情形。高总次内部非消失定理遂给本节开头的可见分量消失结论。

**一维实际侧轨道的直接排除【本稿推导】。** 对 \(r=1,\ g\ge10\)，有无条件于 \(Q\) 的结论：该实际方向不可能被圆分杯积检出。否则有高总次内部对，较大半权 \(h>g/2\)。设 \(a=a_1\)，\(t=a+h\bmod g\)，则修正后的 (5) 给单一非零列 \(C_h(l-a)-C_h(l)\)，其支撑包含于 \(\{0,a,t\}\)。区间 \([0,h]\subset\mathbf Z/g\) 及其平移 \(a\) 的对称差大小为 \(2\min(a,g-a,h+1,g-h-1)\)：可先取区间或其补中较短的一段，再将位移改为较短的正反位移，此时交叠长度是区间长度减去位移的正部。对称差内恰有一个二项式系数非零，故大小至多三。于是 \(a=1,\ a=g-1\) 或 \(h=g-1,g-2\)。

若 \(a=1\)，比较 \(l=2,\ldots,h\) 得 \(C_h(l-1)=C_h(l)\)。若 \(a=g-1\)，在 \(l=1,\ldots,h-2\) 得 \(C_h(l+1)=C_h(l)\)。然而在 \(0\le l<h\)，相邻二项数相等要求
\[
 (2h-2l)(2h-2l-1)-(2l+1)(2l+2)=(2h+1)(2h-2-4l)=0\bmod p.
\]
\(h<g\) 使首因子非零，故至多一个 \(l\) 可满足。这排除 \(g\ge10,\ h>g/2\) 的两个端位移。若 \(h=g-j,\ j=1,2\)，则 \(C_h(l)=2P_j(l)\) 在全部 \(0\le l<g\) 成立：当 \(l>h\) 时，\(2l+1,\ldots,2l+2j\) 中含 \(p\)，二者都为零。平移差在 \(l<a\) 与 \(l\ge a\) 两段上各是 \(P_j\) 的非零平移差乘以二，平移量为 \(g-a\) 或 \(-a\)，模 \(p\) 均非零。每段的多项式次数恰为 \(2j-1\)，故全列至多有 \(2(2j-1)\) 个零点。其支撑至多为三点，给 \(g\le 2(2j-1)+3\le9\)，矛盾。于是 \(p\ge23\) 的一维实际侧轨道只能落在所有圆分杯积的公共核中。更小的 \(p\) 均正则，本原第二情形整数点已由库默尔的正则指数定理排除。

若两条侧边的所有实际方向均已证可检测，且各满足 \(g\ge2C_{\rm side}(r)\)（或 \(r=1,\ p\ge23\)），则两条侧边的 \(m_i(D)\) 均在 \(F\) 开根。将这种侧边开根转为可反复迭代的规范实态下降，仍需单独证明。第一情形不具备这里使用的 \(p\mid C\) 与侧边野处分裂输入。

## 4. 同一整数点的三条复因子轨道

设 \(w\) 为 \(R\) 的非零偶权数，容许每权重数任意。若 \(p\nmid h(F)\) 且 \(w\ge1,\ g\ge2B_w\)，其中 \(B_w=C_{\rm side}(w)\)，则假想本原第二情形整数点的三个完整复轨道
\[
   \beta_i=\frac{A+\zeta_p^i B}{1-\zeta_p^i},\qquad
   \alpha_i(A)=\frac{A-\zeta_p^i C}{A-C},\qquad
   \alpha_i(B)=\frac{B-\zeta_p^i C}{B-C}\qquad(i=1,\ldots,p-1)
\]
全在 \(K^{\times p}\)。\(w=0,\ p\nmid h(F)\) 时也成立。

在实类数假设下，由反射及逐权圆分杯积生成定理，实不分歧根式中每个非零方向均可检出，即 \(R_0=0\)。中央整数轨道每权至多贡献一维，故 \(m\le w\)。由 \(B_m\) 的单调性及整数稀疏定理，所有 \([n_i/n_1]\) 为零。又 \(\prod_{i/\pm}n_i=C^p/(p(A+B))\in\mathbf Q^{\times p}\)，且 \(p\nmid g\)，故每个 \([n_i]=0\)。这样本专题开头所要求的中央实际谱为空。两侧的实际根式已在 \(R\) 中，维数分别至多 \(w\)，故同理由第 3 节得到所有 \([m_i(A)]=[m_i(B)]=0\)。当 \(w=0\) 时，中央及两侧的同一论证直接用 \(R=0\)。[逐权生成定理的假设](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md) · [整数中央轨道的判据，第 3 节](SECOND_CASE_SPARSE_FOURIER_ROWS_AT_THE_INTEGER_POINT.md)

由三边分裂定理，每个上述复因子的幂类都给 \(K\) 的普通不分歧 Kummer 扩张。其复共轭范数恰为 \(n_i\) 或 \(m_i(D)\)。因 \(p\) 奇且范数幂类为零，复因子的幂类都在复共轭的变号部分。普通不分歧根式和普通类群模 \(p\) 的完美 Kummer 配对取值于 \(\mu_p\)，故这一变号部分与普通类群的实部对偶。后者为零：扩张 \(K/F\) 次数二素于 \(p\)，理想范数与延拓在不变的 \(p\) 部分互逆至乘二，而 \(p\nmid h(F)\)。遂有全部所称的根。这些根存在于原整数三元组所定义的同一个域；可迭代的下降仍要求处理一般实后继。[完整复轨道的普通不分歧与坐标素分裂，第 5 节](SECOND_CASE_CENTERED_DIFFERENCES_AT_THE_PRIMES_OF_THE_HIGH_COORDINATE.md)
