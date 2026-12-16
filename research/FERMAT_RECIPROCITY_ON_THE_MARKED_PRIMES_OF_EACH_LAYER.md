# 原坐标每个高层圆分因子的指定素与非零互反和

后续已把式 (4)、(12) 的稳定值推广到全部 \(j\ge2,\ 1\le t\le j\)，包括原整数自己的最高层。新的三阶矩阵同时处理两条侧边的测试理想，也给出中央原余因子的首次非零读数及三个线性范数的精确转移。[三族指定理想稿的式 (5)、(8)、(10)、(12)](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md)

设 \(a^p+b^p+c^p=0\) 为本原非零整数解，\(p\ge11\) 为素数，\(H=v_p(c)\ge3\)。令 \(T=(c/p^H)/a\bmod p,\ r=H-1,\ s=2H-1\)。取相容的本原单位根 \(\xi_t\) 阶为 \(p^t\)，\(F_t=\mathbf Q(\xi_t),\ K=F_1,\ \zeta=\xi_1,\ \pi_t=1-\xi_t\)。记
\[
 C_j=\Phi_{p^j}(a,-b)/p,\quad j\ge2 .
\]
对**每个** \(j\ge s\)，只用这个 \(C_j\) 的素因子及原重数，在两个固定圆分层 \(r,s\) 可算出
\[
 \boxed{\quad S_{a,j,s}+S_{b,j,s}
       =p^2 S_{a,j,r}S_{b,j,r}
       =-4p^{s-1}T^2\ne0\bmod p^s .\quad}                            \tag{1}
\]
各个和的定义见 (2)。因此在每个这样的 \(C_j\) 中，都有一颗实际素阻止其指定理想成为同一座循环扩张的理想范数。对完全相同的标记，第三条原边的和 \(S_{0,j,s}\) 恰为零。原方程还使标记素在三对根式的商上完全分裂；式 (13) 算出的 Galois 群说明这些分裂条件与 (1) 的非零值相容。

## 1. 从原整数取得指定理想

由提升指数公式 \(v_p(a+b)=pH-1\)，且 \(\Phi_{p^j}(a,-b)\) 的 \(p\) 赋值是一。若 \(\ell\mid C_j\)，则 \(-b/a\bmod\ell\) 的乘法阶恰为 \(p^j\)。这是在 \(\ell\ne p\) 处约化圆分多项式的结果。于是 \(\ell\equiv1\bmod p^j\)，不同层的这些有理素互不重复。它们都在 \(pabc\) 之外，在 \(c\) 的素因子处原式只容许该比值的阶整除 \(p\)。在 \(F_j\) 选 \(\xi_j=-b/a\bmod\ell\) 的唯一素，记其在 \(F_t\) 的限制为 \(P_{j,t}(\ell)\)，\(1\le t\le j\)。写 \(w_\ell=v_\ell(C_j)\)，则
\[
 X_{j,t}=N_{F_j/F_t}(a\xi_j+b)
          =a^{p^{j-t}}\xi_t+b^{p^{j-t}},\qquad
 (X_{j,t})=(\pi_t)\,\mathfrak D_{j,t},\quad
 \mathfrak D_{j,t}=\prod_{\ell\mid C_j}P_{j,t}(\ell)^{w_\ell}.
\]
第一个等式由 \(Z^{p^{j-t}}-\xi_t\) 的各根相乘得出。第二个等式可先在 \(F_j\) 比较绝对范数 \(pC_j\) 和唯一消失的分支，再取理想范数。这里的素都为剩余次数一。

对 \(D=a,b\)，采用三边稿的规范化 \(r_D=-c/D,\ U_D=(1-r_D\zeta)/(1-r_D\zeta^{-1}),\ y_D^p=U_D^E\)。这里 \(\Delta=\mathrm{Gal}(K/\mathbf Q)\)，以相容的 Teichmüller 提升表示 \(\delta_u\)，\(e=p-1,\ E=\sum c_u\delta_u,\ c_u\equiv(eu)^{-1}\bmod p^2,\ c_{-u}=-c_u\)。选 \(y_D\in K^\times\) 在 \(p\) 属于 \(1+(\zeta-1)^2\mathcal O_{K,p}\)。另取相容模 \(p^t\) 的整数群环 \(E_t=\sum c_{u,t}\delta_u,\ c_{u,t}\equiv(eu)^{-1}\bmod p^t\)，记 \(h_{D,t}=y_D^{E_t}\)。\(y_D\) 及 \(h_{D,t}\) 与其复共轭互逆。确实相应的 \(p\) 次幂乘积为一，且 \(y_D\bar y_D\) 为正实数。其除子的素支撑分别在 \(W_a=|b/m_a|,\ W_b=|a/m_b|\)，其中 \(m_a^p=a+c,\ m_b^p=b+c\)。这些根及支撑由原方程的互素因子分解和第一层权一幂类得到。[三边稿第 1、5、6 节](FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md) · [原余因子的分解及分裂](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

对 \(Q\nmid p\) 及 \(Q\) 处的单位 \(x\)，定义 \(\psi_{Q,t}(x)\in\mathbf Z/p^t\) 为 \(x^{(NQ-1)/p^t}\bmod Q\) 相对于 \(\bar\xi_t\) 的指数。令
\[
 S_{D,j,t}=\sum_{\ell\mid C_j}w_\ell\,\psi_{P_{j,t}(\ell),t}(h_{D,t}).
                                                                         \tag{2}
\]
它是 \(\mathfrak D_{j,t}\) 在 \(F_t(\sqrt[p^t]{h_{D,t}})/F_t\) 中的算术 Artin 指数。更换 \(E_t\) 的整数代表不影响它。

## 2. 消去原余因子处的贡献

记 \(L_{p,t}(x,h)\) 为 \(x\) 的当地 Artin 在 \(h\) 的 \(p^t\) 次根上的乘子指数，底取 \(\xi_t\)，用算术 Frobenius 归一化。则
\[
        S_{D,j,t}=-L_{p,t}(X_{j,t},h_{D,t}).                           \tag{3}
\]
为证此式，先核对导子素的分裂。\(q\mid W_D\) 时 \(-D/c\bmod q\) 的阶为 \(p\)，故 \(q\) 已在 \(K\) 完全分裂。取中央共轭商 \(-\zeta^{-1}(a+\zeta b)/(a+\zeta^{-1}b)\)。它在 \(p\) 属于 \(1+(\zeta-1)^2\mathcal O_{K,p}\)，在 \(p\) 外的赋值为 \(p\) 倍，故其权一投影是 \(K\) 中的 \(p\) 次幂。在 \(q\mid W_a\)（从而 \(q\mid b\)）投影剩余为 \(\bar\zeta^{-1}\)，在 \(q\mid W_b\) 为 \(\bar\zeta\)，因为 \(\sum u c_u=1\bmod p,\ \sum c_u=0\)。所以 \(q\equiv1\bmod p^2\)。在 \(q\mid W_a\) 时又有 \(c=m_b^p\bmod q\)，而 \(-a/c\) 阶为 \(p\)，在该剩余域可开 \(p\) 次根。故 \(a\) 也是 \(p\) 次幂。对 \(W_b\) 交换 \(a,b\)。[中央权一投影的整数输入](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

固定这种 \(q\) 上的一个 \(K\) 素，写 \(n=v_p(q-1)\)，在 \(F_t/K\) 的剩余次数为 \(f=p^{\max(t-n,0)}\)，其上共有 \(g=p^{t-1}/f\) 个素。若 \(v\in\mathbf F_q^{\times p}\)，则在任一上素 \(Q\) 有 \(pf\mid \psi_{Q,t}(v)\)（模 \(p^t\) 的整除记号）。取 \(v=v_0^p\) 并注意 \(\bar\xi_t^{\,\psi_{Q,t}(v_0)}\in\mathbf F_q\)，这个单位根的阶至多 \(p^{\min(t,n)}\)。这就给出所需的 \(f\)。用 \(\gamma:\xi_t\mapsto\xi_t^{1+p}\) 枚举该纤维，\(\psi_{\gamma^i Q,t}(v)=(1+p)^i\psi_{Q,t}(v)\)。几何和 \(\sum_{i=0}^{g-1}(1+p)^i\) 的 \(p\) 赋值为 \(v_p(g)\)。由于 \(h_{D,t}\in K\)，其赋值在该纤维上相同，所以有理 \(p\) 次幂剩余的加权贡献为零模 \(p^t\)。

在 \(q\mid W_a\)，\(X_{j,t}\) 的剩余为 \(a^{p^{j-t}}\xi_t\)，在 \(q\mid W_b\) 为 \(b^{p^{j-t}}\)。第一式剩下的 \(\xi_t\) 在所有 \(q\) 上素均有相同的 \(\psi_{Q,t}(\xi_t)=(q^f-1)/p^t\bmod p^t\)。将 \(Q\) 与其复共轭配对，\(v_Q(h_{a,t})+v_{\bar Q}(h_{a,t})=0\)，故该项也消失。在 \(\ell\mid C_j\) 上，只有指定素有 \(v_P(X_{j,t})=w_\ell\)，且 \(h_{D,t}\) 为单位。其余非 \(p\) 素两边均为单位，驯 Hilbert 符号为一。全局乘积公式于是给 (3)。[Milne，局部互反与全局乘积公式](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

现取 \(t=r\)。三边稿式 (12)、(14) 已算出 \(h_{a,r},h_{b,r}\) 开 \(p^r\) 次根在 \(p\) 上均为不分歧扩张，算术 Frobenius 的乘子分别为 \(\zeta^{-2T},\zeta^{2T}\)。因 \(v_{\pi_t}(X_{j,t})=1\)，得到
\[
     S_{a,j,r}=2p^{r-1}T,\qquad S_{b,j,r}=-2p^{r-1}T .
\]
对 \(h_{a,t}h_{b,t}\)，在 \(t<s\) 根已在当地底域，故 \(S_{a,j,t}+S_{b,j,t}=0\)。在 \(t=s\) 首次出现不分歧 \(p\) 次扩张，原稿 (12) 的第三行取了乘积的逆，故乘积本身的算术 Frobenius 为 \(\zeta^{4T^2}\)。代入 (3) 得 (1)。以上各式适用于所有 \(j\ge\max(2,t)\)。特别在 \(H=3\)，同一批 \(\ell\mid C_j,\ j\ge5\) 在第五层的和等于 \(-4p^4T^2\bmod p^5\)。因此 \(\mathfrak D_{j,s}\) 的 Artin 像非零，它不能是 \(F_s(\sqrt[p^s]{h_{a,s}h_{b,s}})\) 的分式理想范数。这条障碍全在 \(pabc\) 之外。

## 3. 同一非零值在新素上持续出现

令 \(A_\infty,B_\infty\in\mathbf Z_p\) 为三边稿式 (15) 的两个数，分别是 \(L_{p,t}(\pi_t,h_{a,t})\)、\(L_{p,t}(\pi_t,h_{b,t})\) 的逆极限。对 \(j\ge\max(2,t,2t-pH+2)\) 有
\[
               (S_{a,j,t},S_{b,j,t})=-(A_\infty,B_\infty)
                                      \pmod {p^t}.                    \tag{4}
\]
事实上置 \(d=j-t\)，有
\[
 X_{j,t}= -a^{p^d}\pi_t
    \left(1-\frac{a^{p^d}+b^{p^d}}{a^{p^d}\pi_t}\right).
\]
括号对一的偏差的归一化 \(p\) 赋值为 \(pH-1+d-1/\varphi(p^t)>t+1/(p-1)\)。由当地对数和指数，括号是 \(p^t\) 次幂。对有理因子，若 \(d\ge t\)，\(-a^{p^d}\) 自身已是 \(p^t\) 次幂。其余 \(d\) 也给平凡符号。事实上原坐标 \(a\) 在 \(\mathbf Q_p\) 可开 \(p\) 次根。对 \(u\in\mathbf Q_p^\times,\ h\in K_p^\times\)，\((u,h)_{p^t}\) 由 \(\mathrm{Gal}(F_{t,p}/K_p)\) 固定，故属于 \(\mu_p\)。从而 \((u^p,h)_{p^t}=1\)。对 \(h=h_{D,t}\) 使用此式，再代入 (3) 即得 (4)。[第二情形原坐标的当地开根](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

对任意固定的非零整数向量 \((m,n)\)，令 \(b_{m,n}=v_p(mA_\infty+nB_\infty)\)。三边稿用两组不交的真正理想支撑及 Brumer 的定理证明 \(A_\infty/B_\infty\) 超越，故此数有限。对每个 \(t>b_{m,n},\ j\ge2t\)，(4) 迫使至少一颗 \(\ell\mid C_j\) 满足
\[
 v_p(w_\ell)+v_p\!\left(\psi_{P_{j,t}(\ell),t}
                (h_{a,t}^{\,m}h_{b,t}^{\,n})\right)\le b_{m,n}.        \tag{5}
\]
对模 \(p^t\) 的零值将赋值记作 \(+\infty\)。因此这颗素在对应的循环扩张中的 Frobenius 阶至少为 \(p^{t-b_{m,n}}\)。取 \(t=\lfloor j/2\rfloor>b_{m,n}\) 得到随原层数增长的下界。对 \((m,n)=(1,0),(0,1),(1,1)\) 分别有 \(b_{m,n}=H-2,H-2,2H-2\)，由上节的首次非零值立即得出，无需超越性定理。[两组数的首项与超越性](FERMAT_THREE_DESCENDED_CLASSES_IN_THE_REAL_CYCLOTOMIC_FIELD.md#6-两侧素支撑之间的跨层等式) · [Brumer 的原论文](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

## 4. 原方程在同一颗素还强迫什么

在 \(j\ge t+1\) 置 \(L_j=F_j(\alpha),\ \alpha^p=\xi_j^p-1\)。给每个 \(\ell\mid C_j\) 取同时满足 \(\xi_j=-b/a,\ \alpha=c/a\bmod\ell\) 的一次素 \(\mathfrak L_\ell\)。原方程保证这个选择存在。对 \(v_a=1,\ v_b=-\xi_j\) 定义 \(L_j\) 的显式单位
\[
 V_{D,j,t}=\prod_{u,v\in\Delta}
   \left(\frac{v_D+\zeta^{uv}\alpha}{v_D+\zeta^{-uv}\alpha}
   \right)^{c_u c_{v,t}} .
\]
各因子是单位，因为 \(\prod_{i=0}^{p-1}(v_D+\zeta^i\alpha)\) 分别为 \(\xi_j^p,-1\)。在 \(\mathfrak L_\ell\) 取剩余，立即得到
\[
 V_{D,j,t}=h_{D,t}^{\,p}\pmod{\mathfrak L_\ell},\qquad
 \psi_{\mathfrak L_\ell,t+1}(V_{D,j,t})
        =p\,\psi_{P_{j,t}(\ell),t}(h_{D,t})\pmod {p^{t+1}} .         \tag{6}
\]
左边符号在剩余域 \(\mathbf F_\ell\) 以 \(\xi_{t+1}\) 为底。证明只在指定素取值时以 \(-b/a,c/a\) 替换 \(\xi_j,\alpha\)，此时 \(v_D\) 在两个乘积中分别给出 \(D/a\)。第一条同余还保留完整重数，即模 \(\mathfrak L_\ell^{w_\ell}\) 成立。事实上 \(v_{\mathfrak L_\ell}(\xi_j+b/a)=w_\ell\)，而 \(\alpha^p-(c/a)^p=\xi_j^p-(-b/a)^p\)。在两对单位根的对应分支，取 \(p\) 次幂的导数均为单位，故 \(v_{\mathfrak L_\ell}(\alpha-c/a)=w_\ell\)。所有代入的分母均为单位。故 (5) 的大阶 Frobenius 也出现在仅由 \(p,j,t\) 决定的这些单位根式中。另一方面，每一颗 \(\mathfrak L_\ell\) 在
\[
 L_j\left(\sqrt[p^{t+1}]{V_{a,j,t}/h_{a,t}^{\,p}},
          \sqrt[p^{t+1}]{V_{b,j,t}/h_{b,t}^{\,p}}\right)/L_j
                                                                         \tag{7}
\]
均完全分裂，因为两个被开根的单位在此处均为 \(1\bmod\mathfrak L_\ell\)，且剩余特征不为 \(p\)。因而 \(\prod\mathfrak L_\ell^{w_\ell}\) 确实是 (7) 的理想范数。

在最低深度 \(H=3\) 可精确比较 (6) 两侧的域。以 \(L_j\) 为底，对两个 \(h_{D,t}\) 开 \(p^t\) 次根得域 \(P\)，对两个 \(V_{D,j,t}\) 开 \(p^{t+1}\) 次根得域 \(U\)。则
\[
 \mathrm{Gal}(PU/L_j)\simeq
 (\mathbf Z/p^t)^2\times(\mathbf Z/p^{t+1})^2,\qquad
 \mathrm{Gal}(PU/(\text{式 (7) 的域}))=\{(v,pv):v\in(\mathbf Z/p^t)^2\}.
                                                                         \tag{8}
\]
为证前式，两侧各有一颗 \(q\mid W_D\) 的重数素于 \(p\)。在原标记上 \(v_Q(h_{D,t})\equiv(2/e)v_q(W_D)\ne0\bmod p\)，这是 \(E_tE\equiv E\bmod p\) 和原共轭理想两两互素的结果；另一个 \(h\) 在此为单位。\(L_j/\mathbf Q\) 在 \(p\) 外不分歧，因 \(\xi_j^p-1\) 仅在 \(p\) 有正赋值。\(U/L_j\) 也在 \(p\) 外不分歧，因开根对象都是单位。进入 \(U\) 以后这两颗素的赋值仍分别检测一个坐标，两个 \(h\) 仍生成 \((\mathbf Z/p^t)^2\) 的 Kummer 子群。

两个 \(V\) 模 \(p\) 的幂类就是原高层稿式 (5) 的两个单位类 \(u_a,u_b\)，因为两个权一投影卷积系数模 \(p\) 等于原系数。该稿式 (6a)、(6b) 独立证明这两类在 \(L_j\) 线性无关。既有 \(\mu_{p^{t+1}}\subset L_j\)，这种独立性逐次提升到模 \(p^{t+1}\)。具体地，若 \(w^{p^k}=v^{p^{t+1}}\)，则 \(w/v^{p^{t+1-k}}\in\mu_{p^k}\subset L_j^{\times p^{t+1-k}}\)；在两系数中除去公共的 \(p\) 因子再取模 \(p\) 即可。这证得两域的次数及直积。分别选两组根 \(\beta_D^{p^t}=h_{D,t},\ \delta_D^{p^{t+1}}=V_{D,j,t}\)，则 \(\delta_D/\beta_D\) 正是 (7) 的根，其乘子指数为 \(w_D-pv_D\)。故共同核正是 (8) 的图。式 (1) 排除每个高层的指定理想在乘积 \(h_a h_b\) 上为范数，而 (7) 的完全分裂只给出 (8) 的图条件。要令 (1) 产生全局矛盾，仍需在这个图上排除实际标记给出的非零元素。[两个单位模 \(p\) 的独立性与原点的指定素](FERMAT_ORIGINAL_PRIME_POWER_LAYERS_AND_RAY_CLASSES.md#31-两个二阶单位对所有指数均独立)

## 5. 所有深度的次数与一个整幂矛盾

对 \(D=a,b\) 置
\[
 d_D=\min_{q\mid W_D}v_p(v_q(W_D)),\qquad k_D=\min(t,d_D).
\]
空集时以 \(+\infty\) 为最小值。则在一切 \(H\ge3\)，(8) 仍是直积和同一张图，只需把第一因子准确换为
\[
     A_t=p^{k_a}(\mathbf Z/p^t)\times p^{k_b}(\mathbf Z/p^t)
          \ \subset\ (\mathbf Z/p^t)^2 .                              \tag{9}
\]
具体地，对 \(h_{D,t}\) 可在 \(K\) 中开 \(p^{k_D}\) 次根。其全部理想赋值都被这个数整除，且在原标记有 \(v_Q(h_{D,t})/v_q(W_D)\equiv2/e\bmod p\)，见第 4 节。权一伪单位模 \(p^{k_D}\) 只可能留下 \(\mu_p\)。这里从开有理分式理想根得到 \(\mathrm{Cl}(K)[p^{k_D}]\) 中的权一类，该分量为零；全局单位的奇部模奇数幂由单位根给出。投影合法，因为 \(h_{D,t}\) 模 \(p^t\) 属于 Teichmüller 权一。又 \(h_{D,t}\in1+(\zeta-1)^2\mathcal O_{K,p}\)，故留下的 \(\mu_p\) 也是一：若 \(h_{D,t}=\zeta^i u^{p^{k_D}}\) 且 \(k_D>0\)，则 \(u\equiv1\bmod(\zeta-1)\)，其 \(p\) 次幂的一次项为零。\(k_D=0\) 无需开根。[权一类群与圆分单位的证明](FERMAT_MULTIPLICITIES_ALONG_THE_CYCLOTOMIC_TOWER.md#1-圆分塔中的权一伪单位)

当 \(d_D<t\)，取到最小值的素上，刚取得的根有一个赋值素于 \(p\)。这颗素在 \(U/L_j\) 和 \(L_j/\mathbf Q\) 的分歧指数都是一，且另一边的根在此为单位。所以在 \(U\) 上继续开 \(p^{t-k_D}\) 次根，两边各有完整的次数，彼此独立。这证明 (9)，也证明任意 \(H\) 的 \(P\cap U=L_j\)。

在每一侧都可直接排除 \(d_D\ge H-2\)。若成立，取 \(t=r\)，则由刚才的全局开根有 \(h_{D,r}=g^{p^{r-1}}\)，其中 \(g\in K^\times\)。在 \(K_p=\mathbf Q_p(\zeta)\) 内，规范根 \(g'=\exp(\log h_{D,r}/p^{r-1})\) 与 \(g\) 只相差 \(\mu_p\)。将全局 \(g\) 乘这个根单位，使其等于当地的 \(g'\)；当 \(r\ge2\) 这不改 \(h_{D,r}\)。三边稿式 (12) 的当地计算于是给出非平凡不分歧扩张 \(K_p(\sqrt[p]g)/K_p\)。在每个 \(q\mid W_D\)，有 \(n^p=p(a+b)\)，而 \(a+b\bmod q\) 是第 2 节已证的非零 \(p\) 次幂。因此**有理整数 \(p\) 本身在每个 \(q\mid W_D\) 都是 \(p\) 次剩余**。在 \(K(\sqrt[p]g)/K\) 上对主元 \(p\) 用互反律，这些 \(q\) 上的驯项逐个为一，其余非 \(p\) 素也是一。可是在 \(p\) 处主元的赋值为 \(e=p-1\)，不分歧 Frobenius 的 \(e\) 次幂仍非平凡，矛盾。由此从同一个根式得
\[
                         d_a,d_b\le H-3 .                              \tag{10}
\]
所以从 \(t=H-2\) 起，两条原侧的循环因子都非平凡；若 \(W_D\) 自身是整数 \(p^{H-2}\) 次幂，已在这一处排除该解。这个独立论证也解释最低深度为何必有两个满阶因子。

还可以算出三边稿式 (10) 所用的另一座塔在任意 \(H\) 的次数。取中央根 \(y_{01}\) 及 \(W_0=|c/n|\)，同样定义 \(d_0\)。中央规范化只去一个根单位，在 \(p\) 外也有相同的标记赋值系数 \(2/e\)。对 \(h_{0,t}=y_{01}^{E_t}\) 应用上面的开根证明。三个 \(W\) 的支撑互不相交，因此在 \(F_t\) 上对 \(h_{a,t},h_{b,t},h_{0,t}\) 同时开 \(p^t\) 次根，其乘子指数群就是三个 \(p^{k_i}(\mathbf Z/p^t)\) 的直积，\(k_i=\min(t,d_i)\)。三边稿取的是其中两个组合 \(h_{a,t}h_{0,t}^2,\ h_{b,t}h_{0,t}^{-2}\)。其 Galois 群是该直积经 \((x,y,z)\mapsto(x+2z,y-2z)\) 的像。将 \(d_a,d_b,d_0\) 从小到大排为 \(d_{(1)},d_{(2)},d_{(3)}\)，得到
\[
        \mathbf Z/p^{(t-d_{(1)})_+}\ \times\
        \mathbf Z/p^{(t-d_{(2)})_+},                                  \tag{11}
\]
并约定 \(d=+\infty\) 时相应因子平凡。证明可先在 \(\mathbf Z_p\) 算三列 \((p^{k_a},0),(0,p^{k_b}),(2p^{k_0},-2p^{k_0})\) 的 Smith 标准形。条目的最小赋值为三个 \(k_i\) 的最小值，二阶子式的最小赋值是两个最小值之和，再对 \(p^t\) 约化即得 (11)。这将原来最低深度的次数计算延至每个 \(H\) 和每层 \(t\)。

直接数域复算在 \(\mathbf Q(\zeta_3)\) 取 \(g=2-3\zeta_3\)（范数 \(19\)），在 \(\mathbf Q(\zeta_5)\) 取范数 \(101\) 的整数作权一投影并去相位。用相应的反单位和原型线性因子 \(q\xi_j-1,\ \xi_j-q\)，逐一分解 \(C_j\)、选择上素、在真实剩余域取幂。两种取向共得到 \(22\) 个互反和，例如 \(p=5,\ j=t=2\) 得 \(10\bmod25\)。另复算 \(60\) 个导子纤维（其中 \(33\) 个剩余次数大于一）及 \(30\) 组有限域费马点的 \(108\) 个单位符号，包含指数 \(37,59\)。第五层的一个单位读数阶为 \(625\)。三支撑的群阶及指数另用 \(297\) 组有限群逐项计数核对。[标记素与实际数域的复算](verify_marked_layer_reciprocity.py)

## 6. 中央边在相同标记上的和恰为零

在 (2) 加入第三行 \(S_{0,j,t}\)，取 \(h_{0,t}=y_{01}^{E_t}\)。对全部 \(j\ge2,\ t\le j\)，成立
\[
 \begin{aligned}
 S_{0,j,t}&=-L_{p,t}(X_{j,t}/\pi_t,h_{0,t}),\\
 S_{0,j,t}&=0 \qquad\bigl(j\ge\max(2,t,2t-pH+2)\bigr).
 \end{aligned}                                                         \tag{12}
\]
所以在每个 \(j\ge s\) 的同一 \(C_j\) 上，\(S_{0,j,s}=0\)，而 (1) 的两侧之和非零。特别地，给 (1) 左侧加上任意倍数的中央行，仍是同一非零值。

为证第一式，将主元 \(X_{j,t}/\pi_t\) 代入整体互反律。只需证明 \(q\mid W_0\) 上方的非 \(p\) 项相加为零。此时 \(q\mid c\)，\(a=m_a^p,\ b=m_b^p\bmod q\)，且 \(z_q=-b/a\bmod q\) 的阶为 \(p\)。故 \(q\equiv1\bmod p^2\)。当 \(j>t\)，\(z_q^{p^{j-t}}=1\)，所以 \(X_{j,t}/\pi_t\) 的剩余就是 \(-a^{p^{j-t}}\)。第 2 节的有理剩余计算消掉每个纤维。剩下 \(j=t\ge2\)。

对 \(P\mid q\) 于 \(K\)，由 \(z_q=\bar\zeta^{\,i_P}\) 定 \(i_P\bmod p\)。在该纤维上 \(\sigma_P:\xi_t\mapsto\xi_t^{1-i_Pp^{t-1}}\) 固定 \(K\)，且 \(X_{t,t}\equiv-a z_q\,\sigma_P(\pi_t)\bmod Q\)。有理因子 \(-az_q=b\bmod q\) 已可开根。由剩余符号的 Galois 等变性，
\[
 \sum_{Q\mid P}\psi_{Q,t}(X_{t,t}/\pi_t)
    =-i_Pp^{t-1}\psi_{P,1}(1-\zeta)\pmod{p^t}.
\]
确实，左边扣去有理因子后是 \((-i_Pp^{t-1})\sum_{Q\mid P}\psi_{Q,t}(\pi_t)\)。约化模 \(p\)，后一个和等于 \(\psi_{P,1}(N_{F_t/K}\pi_t)\)：在剩余域取范数再取 \(p\) 次剩余符号，相当于直接在上层取一次 \(p\) 次剩余符号。又 \(N_{F_t/K}\pi_t=1-\zeta\)。把 \(P\) 与 \(\bar P\) 配对，\(i_P\) 和 \(v_P(h_{0,t})\) 都变号，而 \(\psi_{\bar P,1}(1-\zeta)=-\psi_{P,1}(1-\zeta)\)，因为 \(1-\zeta^{-1}=-\zeta^{-1}(1-\zeta)\) 且 \(-\zeta^{-1}\) 在该剩余域是 \(p\) 次幂。故乘上各自的赋值后两项相消。这证明同层的第一式。第二式由第 3 节对 \(X_{j,t}/\pi_t\) 的当地计算成立，那里只需要被开根元素属于 \(K_p\)。

中央行的单位也能在 \(F_j\) 中直接写出。对 \(j\ge t+1\) 令
\[
 V_{0,j,t}=\zeta^{-1}\prod_{u,v\in\Delta}
 \left(\frac{1-\xi_j^{-1}\zeta^{uv}}{1-\xi_j^{-1}\zeta^{-uv}}\right)^{c_u c_{v,t}}
               \ \in\mathcal O_{F_j^+}^{\times}.
\]
这些共轭商是圆分单位。复共轭把下标 \(i\) 的商乘 \(\zeta^{-2i}\)，而 \(\sum uv c_uc_{v,t}=1\bmod p\)，故写出的乘积为实数。在 \(\mathfrak L_\ell\) 的原重数处，\(r_0=-a/b\equiv\xi_j^{-1}\bmod\mathfrak L_\ell^{w_\ell}\)。中央根的相位为一，即 \(y_{01}^p=\zeta^{-1}((1-r_0\zeta)/(1-r_0\zeta^{-1}))^E\)。由此 (6) 和 (7) 的逐素公式也适用于 \(D=0\)。

三条单位 \(V_a,V_b,V_0\) 在 \(L_j^\times/L_j^{\times p}\) 线性无关。写 \(\nu\alpha=\zeta\alpha,\ \nu\xi_j=\xi_j,\ \tau\xi_j=\zeta\xi_j,\ \tau\alpha=\alpha\)。前两单位来自 \([1+\alpha],[1-\alpha/\xi_j]\) 的 \(\nu\) 循环空间，两空间长度均为 \(p-1\)；\(\tau\) 在其上分别为 \(1,\nu^{-1}\)。第三个来自 \(b_0=[1-\xi_j^{-1}]\) 的 \(\tau\) 循环空间，\(\nu\) 在上面平凡。这个空间在 \(L_j\) 中的长度也恰为 \(p-1\)。事实上在 \(F_j\) 中 \((\tau-1)^{p-1}b_0=[1-\xi_{j-1}^{-1}]\ne0\)：该元素在 \(F_{j-1}\) 中赋值为一，故不在使 \(F_j/F_{j-1}\) 开根的单位 \(\xi_{j-1}\) 的幂类直线上。进入 \(L_j\) 后恰好消掉这条范数线，因为 \((\alpha/\xi_j)^p=1-\xi_{j-1}^{-1}\)。

在三条循环空间中，对应单位都是平移差分算子的一次首项。两侧的一次系数为 \(2\sum uv c_uc_{v,t}=2\bmod p\)，中央改用 \(\tau^{-1}\) 因而取负，\(\zeta^{-1}\) 本身在 \(L_j\) 是 \(p\) 次幂。对三单位的一条关系作用 \((\tau-1)(\nu-1)\)，只留下第二侧的一项，其首项次数为三且 \(3<p-1\)。第二侧系数必为零。再作用 \(\nu-1\)，第一侧的二次项也必须为零，继而中央系数为零。由第 4 节的提升论证，三个单位在模 \(p^{t+1}\) 仍给三个满阶方向。

所以在 (8) 同时加入第三个原根与第三个单位后，商域的共同核准确地变为
\[
   \{(v,pv): v\in A_t\times p^{\min(t,d_0)}(\mathbf Z/p^t)\}
   \ \subset\
   \big(A_t\times p^{\min(t,d_0)}(\mathbf Z/p^t)\big)
                \times(\mathbf Z/p^{t+1})^3.                           \tag{13}
\]
这是因为三个原根的素支撑各自独立，在新加的不分歧于 \(p\) 外的单位域内，其标记赋值均保持，正如 (9) 的证明。第三边的零和已在 (12) 中用到了全部有理素及重数。三个逐素完全分裂条件本身仍容许图中第三坐标为零、前两坐标之和非零的元素。若要排除原解，需进一步限制哪些图中元素能由同一整数 \(C_j\) 的标记理想实际取得。

对同层中央边在真实剩余域中按纤维相加，共核对 \(68\) 项，配对前有 \(64\) 项非零，包含 \(28\) 个高剩余次数纤维。三个单位的独立性也有小证书。在 \(p=37,\ j=2,\ \ell=65713\) 取 \(\bar\xi_2=8348\)，在 \(\bar\alpha=64289,59262,2940\) 上，按 \(\bar\zeta=\bar\xi_2^{37}\) 读出的三个一次单位符号分别为 \((36,9,15),(11,20,15),(4,21,15)\)，行列式为 \(3\bmod37\)。\(p=59\) 在 \(\ell=139241\) 得行列式 \(29\bmod59\)。这些素用来检验通用单位域的次数。[中央纤维与三个单位的复算](verify_marked_layer_reciprocity.py)
