# 第一情形两条二次边上的不同平方素因子

设 \(e^p+b^p+c^p=0\) 是第一情形的假想本原整数解，\(e\) 偶，\(b,c\) 奇。对 \(y=b,c\) 记
\[
  K_y=\mathbb Q(\sqrt{-ey}),\qquad
  u_y=\frac{\sqrt y+\sqrt{-e}}{\sqrt y-\sqrt{-e}} .
\]
同时改变根号的相对符号只使 \(u_y\) 取倒数。取两个可不同的整数 \(h_b,h_c\ge1\)，假设 \(u_y\in K_y^{\times p^{h_y}}\)。一般的二次边原点定理还给出这些边在原素处的开根深度，并处理未能全局开根时的不分歧扩张。[两条原坐标边上的全局深度](FIRST_CASE_GLOBAL_DEPTH_ON_THE_TWO_QUADRATIC_COORDINATE_EDGES.md)

**定理【本稿推导】。** 对 \(p>30\)，三个坐标中至少有 \(h_b+h_c+\max(h_b,h_c)\) 个不同的有理素数平方整除相应坐标，每一颗素的坐标赋值都是正偶数。其中 \(h_b\) 颗整除 \(b\)，\(h_c\) 颗整除 \(c\)，其余整除 \(e\)。两条边在偶坐标上共用的任何层素 \(q\) 都满足 \(q\equiv1\bmod4\)。

若偶坐标是三者中唯一的异号坐标，且 \(p\equiv3\bmod4\)，那么在 **每一条边的每一层** 都能从偶坐标、奇坐标各选一颗素数，所得 \(2(h_b+h_c)\) 颗素两两不同。这个结论对 \(p\ge7\) 即成立。特别在 \(h_b=h_c=1\) 时得到四颗，分别有两颗整除偶坐标，另外两颗分别整除两个奇坐标。所有计入的素均为奇素，且满足 \(q\equiv\pm1\bmod p^2\)。

## 1. 直接从二次边开根

固定一条边，简记 \(h=h_y,\ n=p^h,\ F=\mathbb Q(\sqrt y,\sqrt{-e}),\ A=\sqrt y+\sqrt{-e},\ B=\sqrt y-\sqrt{-e}\)。则 \(AB=e+y\) 是奇数且与 \(2eyp\) 互素。最后与 \(p\) 的互素性由原方程模 \(p\) 以及第三坐标为单位得到。\(A,B\) 在 \(F\) 中的理想互素，因为共同素必整除 \(2\sqrt y\) 与 \(2\sqrt{-e}\)，而二上两者 \(A,B\) 均为单位。

写 \(u_y=\lambda^n,\ \lambda\in K_y\)。对任一 \(\ell\mid e+y\)，\(F/\mathbb Q\) 在 \(\ell\) 不分歧。由于 \(A,B\) 的理想互素，在每个上素处 \(v(A/B)=\pm v_\ell(e+y)\)，故 \(n\mid v_\ell(e+y)\)。可取带符号整数 \(s\) 使 \(s^n=e+y\)。定义
\[
             g=\frac{A}{(s\lambda)^{(n-1)/2}},\qquad
             d=\frac{B}{(s/\lambda)^{(n-1)/2}} .
\]
由 \(A^2=(s\lambda)^n,\ B^2=(s/\lambda)^n\)，有 \(g^n=A,\ d^n=B,\ gd=s,\ g/d=\lambda\)。二者都是代数整数。由于 \(p\ge5\) 而 \(F\) 是至多双二次域，\(F\) 中没有非平凡 \(p\) 次单位根（\(p=5\) 的圆分域是循环四次域），故这些 \(n\) 次根在 \(F\) 内唯一。符号变换按带共同符号的置换作用在 \(g,d\) 上，和、差分别按 \(\sqrt y,\sqrt{-e}\) 的符号变化。

对 \(0\le i\le h\)，令 \(g_i=g^{p^i},\ d_i=d^{p^i}\)。有奇整数
\[
         U_i=\frac{2\sqrt{-e}}{g_i-d_i},\qquad
         V_i=\frac{2\sqrt y}{g_i+d_i}.                                  \tag{1}
\]
分母不为零，因为 \(A-B,A+B\ne0\)。两个商是奇次幂的差商与和商，因而为代数整数，且正被上述全部符号变换固定。为证它们在二上是单位，注意 \(\lambda\) 是二进单位，\(\lambda^n=A/B\equiv1\)；\(K_y\) 在二处的剩余域至多有四个元素，故 \(\lambda\equiv1\)。差商、和商模二各为奇数个相同的单位之和。在 \(p\) 上式 (1) 的两个分子均为单位，故 \(U_i,V_i\) 也都是 \(p\) 单位。特别 \(U_h=V_h=1\)。

对 \(1\le j\le h\) 令
\[
      P^-_{y,j}=\frac{g_j-d_j}{g_{j-1}-d_{j-1}},\qquad
      P^+_{y,j}=\frac{g_j+d_j}{g_{j-1}+d_{j-1}} .                       \tag{2}
\]
它们同样是非零有理整数，分别有 \(\prod_jP^-_{y,j}=U_0,\ \prod_jP^+_{y,j}=V_0\)。若 \(q\mid P^-_{y,j}\) 则 \(q\mid e\)，若 \(q\mid P^+_{y,j}\) 则 \(q\mid y\)，由 (1) 取赋值即得。此时 \(q\nmid 2ps\)，故在 \(q\) 上两根 \(g,d\) 均为单位。归约 (2) 的齐次和，前者给 \(\lambda\) 的精确阶 \(p^j\)，后者给 \(2p^j\)。确实，若 \(\lambda^{p^{j-1}}\) 等于相应的 \(1,-1\)，则差商或和商退化为 \(p\) 倍单位，和 \(q\ne p\) 冲突。因此固定一条边、固定符号的不同层两两互素。对负号的层素，\(g-d\) 在每个 \(q\) 上素非零，(1) 即给
\[
           v_q(e)=2v_q(U_0)=2v_q(P^-_{y,j}).
\]
正号同理有 \(v_q(y)=2v_q(P^+_{y,j})\)。

当使用本原素因子定理时，\((g,d)\) 与 \((g,-d)\) 都是 Lehmer 对。其和的平方及积为互素非零有理整数，这是因为 \((g\pm d)^2\) 分别整除 \(4y,-4e\)，且 \(gd=s\) 素于 \(2ey\)。根之比不挠，因为
\[
             u_y+u_y^{-1}=2(y-e)/(y+e).
\]
若此比为二次域中的单位根，右边只能为 \(0,\pm1,\pm2\)，分别要求 \(e=y\)、一个坐标是另一个的三倍、或某一坐标为零，均与原假设不合。包括 \(K_y=\mathbb Q\) 时也一样。对 \(p^j>30\)，Bilu–Hanrot–Voutier 定理分别给两条 Lehmer 序列的 \(p^j\) 项本原素因子。这些素因子落在 (2) 的本层，因为除掉的较早项均属于同一序列的低层。由此对 \(p>30\) 每层两类素均可取到。[本原素因子定理](https://doi.org/10.1515/crll.2001.080)

## 2. 两条边共用偶坐标素时的同余

若 \(q\mid P^-_{y,j}\)，则 \(v_q(e)\) 偶，令 \(e'=e/q^{v_q(e)}\)。置 \(\epsilon_y=\left(\frac{-e'y}{q}\right)\)。\(K_y\) 在 \(q\) 不分歧。在真正的二次域中，非平凡共轭将 \(\lambda\) 送到 \(\lambda^{-1}\)，因为 \(u_y\) 具有范数一，且 \(\lambda\) 的范数是有理 \(n\) 次单位根，只能为一。故由剩余 Frobenius 在阶 \(p^j\) 的 \(\lambda\) 上的作用，有
\[
                          q\equiv\epsilon_y\bmod p^j .                    \tag{3}
\]
在退化域 \(K_y=\mathbb Q\) 中 \(\epsilon_y=1\)，相同结论直接来自 \(\mathbb F_q^\times\)。正号的层素依其精确阶 \(2p^j\) 亦满足 \(q\equiv\pm1\bmod p\)，在该论证中改为除掉 \(y\) 的偶赋值。坐标素的 Furtwängler 定理给 \(q^{p-1}\equiv1\bmod p^2\)；结合其模 \(p\) 为 \(1\) 或 \(-1\)，便有 \(q\equiv\pm1\bmod p^2\)。[Furtwängler 第一定理的量词，注 3(i)](https://arxiv.org/pdf/1103.4692#page=17)

现在若同一 \(q\) 同时整除 \(P^-_{b,j}\) 与 \(P^-_{c,k}\)，用 (3) 的模 \(p\) 部分即有 \(\epsilon_b=\epsilon_c\)，因而 \(\left(\frac{bc}{q}\right)=1\)。另一方面 \(q\mid e\) 且原方程给 \((-b/c)^p=1\bmod q\)。某元素若有奇数阶，它在 \(\mathbb F_q^\times\) 中必为平方。于是 \(\left(\frac{bc}{q}\right)=\left(\frac{-1}{q}\right)\)，故 \(q\equiv1\bmod4\)。奇坐标 \(b,c\) 的素本来就不相交，且均与 \(e\) 互素。仅按各条边的不同阶计数，已得一般下界。

## 3. 唯一异号偶坐标的逐层四素判据

整体变号使 \(e<0,\ b,c>0\)。变号只将每个平方根乘以 \(i\) 及一个可选的符号，二次域及其比的全局可开根性保持。选两个平方根 \(\sqrt y,\sqrt{-e}\) 均为正实数，于是 \(F\) 全实，\(g,d\) 是相应的唯一实奇次根。特别 \(g_i+d_i>0,\ g_i-d_i>0\)，因为 \(A>|B|\) 且 \(A>0\)。设
\[
  E_i=-e/U_i^2,\qquad B_i=y/V_i^2 .
\]
它们是正整数，因 (1) 给 \(U_i^2\mid4e,\ V_i^2\mid4y\) 而这两个分母均为奇数。按 (1)，\(g_i=\sqrt{B_i}+\sqrt{E_i},\ d_i=\sqrt{B_i}-\sqrt{E_i}\)。对 \(j=i+1\) 取 \(k=(p-1)/2\)，二项展开得到
\[
 \begin{split}
   P^-_{y,j}&=\sum_{r=0}^{k}\binom p{2r+1} E_i^r B_i^{\,k-r},\\
   P^+_{y,j}&=\sum_{r=0}^{k}\binom p{2r} E_i^r B_i^{\,k-r}.
 \end{split}                                                             \tag{4}
\]
故两数都是大于一的正奇数，每层两种素均存在。这个实分支不用本原素因子定理。

由于 \(E_i\equiv-e\bmod4,\ B_i\equiv y\bmod4\) 且 \(E_i\) 偶，(4) 第一式只须保留前两项。当 \(p\equiv3\bmod4\) 时，\(k\) 奇、\(\binom p3\) 奇，遂对每一层有
\[
                         P^-_{y,j}\equiv -y-e\bmod4 .                     \tag{5}
\]
原方程模四给 \(b+c\equiv0\bmod4\)。故两条边恰有一条满足 \(y+e\equiv1\bmod4\)；在这同一条边的每一层，(5) 都等于三。由正性，每层均能选到 \(q_j\equiv3\bmod4\) 的素因子。其精确阶使这些 \(q_j\) 两两不同；由第 2 节，它们不整除另一条边的任何 \(P^-_{y',k}\)。在另一条边按层任选一个偶坐标素即可补足 \(h_b+h_c\) 个不同偶坐标素。再各取两条边的正号层素，便得到定理的 \(2(h_b+h_c)\) 个素数平方。

同一证明还覆盖一部分偶坐标与一个奇坐标同号的情形。归一 \(e<0\) 后，只要满足 \(y+e\equiv1\bmod4\) 的那一个奇坐标为正，该边就能由 (4) 逐层给出 \(3\bmod4\) 的素。另一条边用第 1 节的本原素因子定理。因此 \(p>30,\ p\equiv3\bmod4\) 时，这一情况下也有全部 \(2(h_b+h_c)\) 个不同平方素。

复算以整数二项展开重建 297 组层因子，并在相应有限二次代数中独立验证 348 个素因子的精确阶与 Frobenius 符号。对两条边共同的坐标素条件，还验算了 24,150 组剩余数据。这些检验使用二次根式的代数恒等式及原方程在所选素数的局部关系。[逐层因子和重合条件的精确复算](verify_first_case_distinct_square_primes_on_two_edges.py)

## 4. 奇素次根与原坐标中全部非整倍赋值的上界

此节换用任意一条有符号原边 \(a,b\)，第三坐标记 \(c\)，置 \(H=\max(|a|,|b|,|c|)\)。取奇素数 \(\ell<p,\ \ell\nmid abc\)，置 \(T=-a/b,\ \zeta=\zeta_\ell,\ \beta^\ell=T\)，\(E=\mathbb Q(\zeta,\beta)\)。当原点使 \(W_{j,\ell}(T)\) 全为零时考虑以下两种可能。此导数条件在已证的一般低分母窗口内成立。[一般低分母消失](FIRST_CASE_ALL_LERCH_INTERVALS_IN_A_GROWING_WINDOW.md)

* 设 \(\beta^\ell\) 的有理类非平凡，即 \(T\notin\mathbb Q^{\times\ell}\)。若一个商 \((1-\zeta^i\beta)/(1-\zeta^j\beta)\)（\(i\ne j\bmod\ell\)）不是 \(E\) 中的 \(p\) 次幂，则这些商在 \(E(\mu_p)\) 上给一个秩为 \(\ell-1\) 的初等不分歧 \(p\) 扩张，原素 \(p\) 上全部分裂。
* 若这些商均是 \(E\) 中的 \(p\) 次幂，则在每个 \(x\in\{a,b\}\) 的素因子中，有非空集合 \(G_\ell(x)\) 满足
\[
    \ell\mid v_q(|x|),\quad
    \operatorname{ord}_p(q)\mid \ell\ \text{或}\ \operatorname{ord}_p(q)\mid\ell-1,
    \quad q^{\operatorname{ord}_p(q)}\equiv1\bmod p^2
                       \qquad(q\in G_\ell(x)),                            \tag{6}
\]
\[
 \frac{|x|}{\prod_{q\in G_\ell(x)} q^{v_q(|x|)}}
       \le \big(|a|^{1/\ell}+|b|^{1/\ell}\big)^{\ell/p}
       \le 2^{\ell/p}H^{1/p}.                                           \tag{7}
\]
此结论对任意上述 \(\ell<p\) 有效。特别，若一端是无 \(\ell\) 次幂因子的整数，第二种可能被排除。

**三条边的表示。** 为在同一域计数，先取最大绝对坐标最小的第一情形反例。若两个坐标是有符号的 \(\ell\) 次幂 \(a=A^\ell,b=B^\ell\)，则 \(A^p+B^p\) 与 \((A^{\ell p}+B^{\ell p})/(A^p+B^p)\) 的公因子整除 \(\ell\)，实际因 \(\ell\nmid c\) 互素。所以 \(A^p+B^p=C^p\) 为带符号整数幂，\(p\nmid C\)，且 \(\max(|A|,|B|,|C|)<H\)。最后一步用 \(|C|\le 2^{1/p}\max(|A|,|B|)\) 及 \(\max(|A|,|B|)\ge2\)。此矛盾说明至多一个坐标是 \(\ell\) 次幂。由两个非平凡坐标的有理素支撑互不相交，三条有向边的 \(-a/b,-b/c,-c/a\) 在有理数模 \(\ell\) 次幂的类生成二维空间，任何两个独立。加上 \(\zeta\) 的次数为 \(\ell-1\)，这一结论仍成立。

三条边的根式域合成后，\(\mathbb Q(\zeta)\) 上的平移群为 \(\mathbb F_\ell^2\)。对单边，分裂群是 \(\mathbb F_\ell\rtimes\mathbb F_\ell^\times\)，在 \(1-\zeta^i\beta\) 的标签上作仿射变换。将 \(\mathbb F_p\) 上标签置换空间的增广部（坐标和为零）送至这些元素商的 \(p\) 次幂类。这是等变映射。增广部绝对不可约，因为扩标后，其在平移群下恰由全部 \(\ell-1\) 条互异非平凡字符线组成，伸缩群传递置换这些线。故一个非平凡标签商若是整体 \(p\) 次幂，就迫使全部商如此；若有一个商非零，像的维数即为 \(\ell-1\)。对于 \(\ell=3\)，令 \(Y_i^p=(1-\zeta^i\beta)/(1-\beta)\)。当一个商能整体开根时，在同一个六次域内已得
\[
                       Y_2^p-(1+\zeta)Y_1^p+\zeta=0 .
\]
两个非一系数均为六次单位根，而 \(p\ge5\)，遂给出该域上一点三坐标皆非零的费马曲线点。

在三根式合成域再加 \(\mu_p\) 的过程中，各单边域的扩张次数都素于 \(p\)，故幂类限制单射。不同边的增广表示在共同平移群所取的非平凡字符分别占据三条不同对偶直线去掉原点，因此存活的各边秩相加。在非野素位，若 \(v(\beta)\ne0\)，各线性因子的赋值相同；在 \(v(\beta)=0,\ q\ne\ell\) 时至多一个有正赋值，且总乘积 \(1-T=(a+b)/b\) 的赋值被 \(p\) 整除，因为 \(a+b=s^p,\ q\nmid b\)。在 \(\ell\) 上因 \(\ell\nmid abc\)，亦有 \(\ell\nmid a+b\)，全部为单位。在 \(p\) 处，\(T\) 是当地 \(p\) 次幂，故 \(\zeta^i\beta\) 也是。已设的全部 \(W_{j,\ell}(T)=0\) 给有限对数在这些根处为零，从而 \(1-\zeta^i\beta\) 在不分歧完备域内均为 \(p\) 次幂。由 Kummer 理论得第一项的分歧、分裂和次数陈述。[实际导数与本地开根，§1](FIRST_CASE_ACTUAL_DERIVATIVES_AND_GROWING_LERCH_CONDUCTORS.md)

**整体开根时的整数。** 取实的 \(A=\sqrt[\ell]a,B=\sqrt[\ell]b\)，改写 \(\beta=-A/B\)，并在 \(F=\mathbb Q(\zeta,A,B)\) 中取 \(L_i=B+\zeta^iA\ (0\le i<\ell)\)。所有 \(L_i/L_0\) 已假设是 \(p\) 次幂。因 \(\prod_iL_i=a+b=s^p\) 且 \((p,\ell)=1\)，全体 \(L_i=\gamma_i^p\) 皆可在 \(F\) 内开根。\(\gamma_i\) 为代数整数。\(F\) 在 \(p\) 上不分歧（\(p\nmid ab\ell\)），故其中没有非一的 \(p\) 次单位根，开根唯一。于是 \(\gamma_i/\gamma_j\) 正是已在 \(E\) 中的根。记 \(\Delta(v)=\prod_{i<j}(v_i-v_j)\)，则
\[
                 D_a=\Delta(L)/\Delta(\gamma)
                     =\prod_{i<j}\frac{\gamma_i^p-\gamma_j^p}{\gamma_i-\gamma_j}
                        \ \in\mathbb Z\setminus\{0\}.                    \tag{8}
\]
整性来自各个除法是整数系数的差商。有理性来自 \(\sigma L_i=\zeta^k L_{\pi(i)}\)，其中 \(\pi\) 是仿射置换。于是 \(\sigma\gamma_i=\xi\gamma_{\pi(i)}\)，\(\xi\in\mu_\ell,\ \xi^p=\zeta^k\)。次数 \(\ell(\ell-1)/2\) 可被 \(\ell\) 整除，两 Vandermonde 只能按相同的置换符号变号，商恒定。

若 \(q\mid D_a\)，从 \(\Delta(L)=\pm A^{\ell(\ell-1)/2}\Delta((\zeta^i)_i)\) 可知 \(q\mid \ell a\)。在任一整除某个差商的素位，\(\gamma_i,\gamma_j\) 都是单位。若 \(q\mid a\)，这是因为 \(q\nmid b\)；若 \(q=\ell\)，则所有 \(L_i\) 的乘积为 \(\ell\) 上单位。由于 \(q\ne p\)，几何和给 \(\gamma_i/\gamma_j\) 约化后的精确阶为 \(p\)。

不能有 \(q=\ell\)。确实，\(T\) 是有理 \(\ell\) 进单位；分离其 Teichmüller 部后写作 \(1+\ell v\)。Teichmüller 部本身可开 \(\ell\) 次根。在 \(\ell\mid v\) 时主单位也在 \(\mathbb Q_\ell\) 可开 \(\ell\) 次根（由当地对数），其余仅需加 \(\zeta\)。在 \(\ell\nmid v\) 时 \((1+X)^\ell-(1+\ell v)\) 为 Eisenstein 多项式，先给分歧指数 \(\ell\)，再与分歧指数 \(\ell-1\) 的单位根域合成。合成的分歧指数被两个互素次数同时整除，故仍全分歧。因此 \(E\) 的 \(\ell\) 上剩余域为 \(\mathbb F_\ell\)，不能容纳阶 \(p>\ell\) 的 \(\gamma_i/\gamma_j\)。

若 \(q\mid a,\ \ell\nmid v_q(a)\)，则 \(E/\mathbb Q(\zeta)\) 在 \(q\) 上的惯性含完整平移群，因为 \(v_q(T)/\ell\) 的分母为 \(\ell\)，且 \(q\ne\ell\)。取惯性元素 \(\tau\beta=\zeta\beta\)，并记 \(Y_i=\gamma_i/\gamma_0\)，\(Y_0=1\)。由唯一性有 \(\tau Y_i=Y_{i+1}/Y_1\)（下标模 \(\ell\)）。所有 \(Y_i\) 的剩余记 \(r_i\)，因 \(\beta\) 在该处有正赋值而有 \(r_i^p=1\)。惯性固定剩余，故 \(r_i=r_1^i,\ r_1^\ell=1\)，即全为一，与阶 \(p\) 矛盾。于是每个 \(q\mid D_a\) 都有 \(\ell\mid v_q(a)\)。此时 \(E\) 在 \(q\) 上不分歧，因为除去 \(\beta\) 的整次有理素幂后只需对单位开素于 \(q\) 的根。Frobenius 属于仿射群，若其线性部分为一，阶整除 \(\ell\)，否则有不动点而阶整除 \(\ell-1\)。精确阶 \(p\) 的剩余根给 (6) 的中项。Furtwängler 以及 \(q\bmod p\) 的唯一同阶提升给最后的模 \(p^2\) 同余。

**坐标规模。** 取 \(m=\ell(\ell-1)/2,\ X=|a|^{1/\ell}, B_0=|b|^{1/\ell}\)。在任一复嵌入下，
\[
 |\Delta(L)|=\ell^{\ell/2}X^m,\qquad
 |\Delta(\gamma)|\le\ell^{\ell/2}(X+B_0)^{m/p}.
\]
前式来自 \(\ell\) 次单位根的 Vandermonde。后式将每个 \(\gamma_i\) 除以 \((X+B_0)^{1/p}\)，使模长至多一，再对列为其 \(0\) 至 \(\ell-1\) 次幂的矩阵用 Hadamard 不等式。原点三个绝对坐标排序 \(x\le y< H\)，有 \(x^p=H^p-y^p\ge H^{p-1}\)。三元组的本原性及非零性给 \(H\ge3\)。由于 \(p-2\ge\ell\)，有
\[
              X^p\ge H^{(p-1)/\ell}>2H^{1/\ell}\ge X+B_0 .
\]
故 \(|D_a|>1\)。取 \(G_\ell(a)\) 为它的有理素支撑。在每个 \(q\in G_\ell(a)\)，因为 \(q\ne\ell\) 且 \(\Delta(\gamma)\) 整，故 \(v_q(D_a)\le(\ell-1)v_q(a)/2\)。结合无穷处下界得到
\[
 \left(\frac{|a|}{(X+B_0)^{\ell/p}}\right)^{(\ell-1)/2}
      \le |D_a|\le
       \left(\prod_{q\in G_\ell(a)}q^{v_q(|a|)}\right)^{(\ell-1)/2}.
\]
对倒边 \(1/\beta\)，标签商只按重排差一枚 \(\ell\) 次单位根，仍能全局开根。交换 \(a,b\) 后同理得到 \(G_\ell(b)\)，证得 (7)。还可读取 (8) 的有理同余。因为 \(\Delta(\gamma)\) 在 \(p\) 上为单位，有 \(D_a\equiv\Delta(\gamma)^{p-1}\bmod p\)。算术 Frobenius 按仿射置换 \(i\mapsto k+pi\) 作用，其符号为 \(\left(\frac p\ell\right)\)（平移是偶置换，乘法生成元作用为一个 \(\ell-1\) 周期）。所以 \(D_a\equiv\left(\frac p\ell\right)\bmod p\)。其素支撑已全部是坐标素，Furtwängler 再给
\[
                 D_a\equiv D_b\equiv\left(\frac p\ell\right)\pmod{p^2}.
\]

**三与五同时消失。** 设 \(p>5,\ 15\) 与 \(abc\) 互素，同一条边在 \(\ell=3,5\) 的两个增广像均为零。对 \(x=a,b\)，(7) 两次相乘，覆盖交集以外的所有素幂，给出
\[
       \frac{|x|}{\prod_{q\in G_3(x)\cap G_5(x)}q^{v_q(|x|)}}
                   \le 2^{8/p}H^{2/p}.                                  \tag{9}
\]
交集中的每颗素满足 \(15\mid v_q(|x|)\)。模 \(p\) 的阶同时落入 \(\{1,2,3\}\) 和 \(\{1,2,4,5\}\)，即只能为 \(1,2\)，故 \(q\equiv\pm1\bmod p^2\)。在 \(p>30\) 的项目范围内，\(H^{p-3}>2^8\)，而 \(|x|^p\ge H^{p-1}\)。因此 (9) 的交集在两个坐标上都确实非空。

对 (8) 的代数步骤，另用 27 个整数多项式的幂基行列式与独立的判别式商交叉检验，并核对全部 178 个指定仿射置换的阶、符号和 86 个三五交集的 Teichmüller 提升。这些样本检验行列式及群作用恒等式。[增补复算](verify_first_case_distinct_square_primes_on_two_edges.py)
