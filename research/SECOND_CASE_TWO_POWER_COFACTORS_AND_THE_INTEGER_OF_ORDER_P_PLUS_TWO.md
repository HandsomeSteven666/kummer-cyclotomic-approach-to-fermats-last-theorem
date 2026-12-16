# 第二情形两份圆分余因子同时为幂时的整数与高度排除

设 \(p\ge59\) 为素数，\(a^p+b^p+c^p=0\) 为本原非零整数点，\(p\mid c,\ h=v_p(c)\ge3\)。这里的 \(h\ge3\) 是已有的第二情形必要条件。记 \(S=a+b+c,\ g=\gcd(S,ab+bc+ca)>0,\ M=\max(|a|,|b|)\)。假设以下四个归一化二次因子均为正整数 \(p\) 次幂，定义其正根
\[
 g A_1^p=a^2-bc,\quad g B_1^p=a^2+ac+c^2,\qquad
 g A_2^p=b^2-ac,\quad g B_2^p=b^2+bc+c^2 .
\]
例如，若这些因子均为 \(p^D\) 次幂，取其整数 \(p\) 次根即可。四个归一化因子的逐对互素性、带符号整数 \(T\) 满足 \(T^p=p(a+b),\ T\mid c,\ v_p(T)=h\)，均沿用已证的逐素分解。[二次因子的分解，§3](SECOND_CASE_SIXTH_ORDER_CONTACT_AT_THE_COMMON_COORDINATE_OF_THREE_AND_P.md)；[原线性因子，§1](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

令 \(\delta_i=A_i-B_i,\ V_i=B_i^p\)。则
\[
 m=A_1^p-B_1^p=A_2^p-B_2^p=-Sc/g,\qquad
 \Delta=V_1-V_2=S(a-b)/g .
\]
有 \(m\Delta\ne0\)。事实上，若 \(a=b\)，本原性给 \(|a|=1\)，但 \(|c|^p=2\) 无解。又 \(S\ne0\)，因为同号两坐标之和的绝对值严格大于其 \(p\) 范数。函数 \(x\mapsto (x+m)^{1/p}-x^{1/p}\) 在 \(x,x+m>0\) 上严格单调，因此 \(\delta_1,\delta_2\) 同号且不相等。对 \(i=1,2\)，
\[
 C_i=\frac{\Phi_p(A_i,B_i)}p=\frac{m}{p\delta_i}
\]
为正整数且 \(p\nmid C_i\)。之前的末端判据表明，只要一个 \(C_i\) 不是 \(p\) 次幂，同一数域 \(\mathbf Q(\zeta_p,\sqrt[p]m)\) 就有一个长度至少四的普通类群商块，且可模去 \(pm\) 上的素类。[末端根类等价判据，§4](SECOND_CASE_A_PRESCRIBED_PAIR_OF_ROOTS_AT_THE_WILD_COORDINATE.md)

## 1. 两份余因子同时为幂时的整数【本稿推导】

若 \(C_1,C_2\) 都是 \(p\) 次幂，则
\[
 \frac{\delta_1}{\delta_2}=\frac{C_2}{C_1}=(u/v)^p,\qquad
 u,v>0,\quad (u,v)=1 .
\]
事实上以下必要条件仅用 \(\delta_1/\delta_2\in\mathbf Q^{\times p}\)。令 \(\gamma=(|\delta_1|,|\delta_2|)\)，则 \(|\delta_1|=\gamma u^p,\ |\delta_2|=\gamma v^p\)。我们研究正整数
\[
                        I=\gamma|u-v|^p.                               \tag{1}
\]
在 \(p\) 及所有 \(q\mid T,\ q\ne p,\ q\not\equiv1\bmod p\) 处，有以下精确赋值。第二行中 \(k=v_q(c)=v_q(T)\)，\(e=k+\mathbf1_{q=2}\)。

| 素数 | \(v(\gamma)\) | \(v(u-v)\) | \(v(I)\) |
| --- | ---: | ---: | ---: |
| \(p\) | \(2h-1\) | \(h-2\) | \((p+2)h-2p-1\) |
| \(q\) | \(2k\) | \(e+v_q(p-1)\) | \((p+2)k+p(v_q(p-1)+\mathbf1_{q=2})\) |

特别当 \(3\mid c\) 时，\(a^p+b^p\equiv0\bmod3\) 给 \(3\mid a+b\)，所以 \(3\mid T\)，第二行对 \(3\) 总适用。\(2\mid c\) 时也总有 \(2\mid T\)。

**证明。** 对 \(q\mid T,\ q\ne p\)，\(v_q(a+b)=pk,\ v_q(S)=k\) 且 \(q\nmid g\)，因为 \(ab+bc+ca\equiv-a^2\bmod q\)。因此 \(V_i,A_i^p\) 均为单位，\(v_q(m)=2k,\ v_q(\Delta)=e\)。其中奇 \(q\) 有 \(a-b\equiv2a\not\equiv0\bmod q\)，而 \(q=2\) 时 \(a-b=2a-(a+b)\) 的赋值恰为一。对于野素，同理 \(v_p(a+b)=ph-1,\ v_p(S)=h,\ p\nmid g,\ v_p(m)=2h,\ v_p(\Delta)=h\)。

在表中每颗素处，剩余域中的 \(p\) 次幂映射单射，从而 \(A_i/B_i\) 和 \(B_1/B_2\) 均约化为一。差幂提升给各 \(\delta_i\) 的赋值均为表内的 \(v(\gamma)\)。写
\[
 f(z)=\frac{p((1+z)^{1/p}-1)}z=\sum_{j\ge0}c_jz^j,\qquad
 c_0=1,\quad c_j=\frac{\prod_{\nu=1}^j(1/p-\nu)}{(j+1)!}.
\]
取与一同余的局部根。这一根在上述局部有理域中唯一。在 \(z_i=m/V_i\) 上幂级数均收敛且 \(f(z_i)\) 为单位。由此有精确等式
\[
 \frac{\delta_1}{\delta_2}=
       (B_1/B_2)^{1-p}\frac{f(z_1)}{f(z_2)} .                         \tag{2}
\]
在野处 \(v_p(c_j)=-j-v_p((j+1)!)\)，而 \(v_p(z_i)=2h,\ v_p(z_1-z_2)=3h\)。对 \(j\ge1\)，有
\[
 v_p(c_j(z_1^j-z_2^j))\ge h+j(2h-1)-v_p((j+1)!)>h-1.
\]
在驯处 \(v_q(c_j)\ge v_q(p-1)-v_q((j+1)!)\)，因为分子第一因子为 \((1-p)/p\)，其余皆整。由 \(v_q(z_i)=2k,\ v_q(z_1-z_2)=2k+e\)，得
\[
 v_q(c_j(z_1^j-z_2^j))\ge e+v_q(p-1)+2kj-v_q((j+1)!)>e+v_q(p-1).
\]
两式都可用 \(v_q((j+1)!)\le j\) 逐项核对，亦得此前所用的收敛及单位性。另一方面，\((B_1/B_2)^p-1=\Delta/V_2\) 给 \(v_p(B_1/B_2-1)=h-1,\ v_q(B_1/B_2-1)=e\)。再提升 \(1-p\) 次幂（在 \(2\) 处有 \(e\ge2\)），得到 \((B_1/B_2)^{1-p}-1\) 的赋值分别恰为 \(h-1,\ e+v_q(p-1)\)。由 (2)，\(\delta_1/\delta_2-1\) 的赋值也恰为这两个数。\(u,v\) 在相应素均为单位，\(u/v\) 约化为一，最后一次提升 \(p\) 次幂即得表中其余两栏。证毕。

## 2. 同一整数的实上界与两类排除【本稿推导】

写 \(Y=M^2/g,\ b_p=1-2^{-2/p}\)。若两份余因子的比是有理 \(p\) 次幂，则
\[
 \boxed{\quad
   I\ \le\ Y^{1/p}\frac{|Sc|}{M^2}
      \min\left(1,\frac{|S(a-b)|}{M^2}\right)^p .\quad}               \tag{3}
\]
左边同时被 §1 中所有所列完整素幂的乘积整除。这给一个涉及整数原坐标、\(p\) 及 \(T\) 的直接非幂判据。尤其下列两支各保证至少一个 \(C_i\) 非 \(p\) 次幂：
\[
 |c|\le \tfrac12 M^{1-2/[p(p+2)]},
 \qquad\text{或}\qquad
 |a-b|\le \tfrac12 M^{1-2/p^2}.                                      \tag{4}
\]

**证明。** 四个底 \(A_i^p,B_i^p\) 都至少为 \(b_pY\)。当 \(|c|\) 最大，变号及交换后可取 \(a=M\ge b>0,\ c=-H\)，有 \(H\ge M\)；两个 \(L\) 及 \(a^2+ac+c^2\) 都至少为 \(M^2\)，而 \(b^2-bH+H^2\ge3H^2/4\)。当最大坐标在 \(a,b\)，可设 \(a=M,\ b=-x,\ c=-y,\ x,y>0,\ x^p+y^p=M^p\)。有 \(x^2+y^2\ge M^2\)，故 \(b^2-ac,\ b^2+bc+c^2\) 均至少为 \(M^2\)；并有 \(a^2+ac+c^2\ge3M^2/4\)，以及 \(a^2-bc=M^2-xy\ge b_p M^2\)。最后 \(b_p\ge1/p\)，因为 \(p\mapsto(1-1/p)^p\) 在 \(p\ge2\) 递增且初值 \(1/4\)；递增性由 \(\log(1+t)<t\) 得到。

差幂余因子的 \(p\) 项都至少为 \((b_pY)^{(p-1)/p}\)，因而
\[
 \max_i|\delta_i|\le\frac{|Sc|}{p g(b_pY)^{(p-1)/p}}
                   \le Y^{1/p}\frac{|Sc|}{M^2}.
\]
在区间端点 \(V_1,V_2\) 间令 \(J(x)=\int_0^1(x+\theta m)^{1/p-1}d\theta\)。因为四个角点的实下界为 \(b_pY\)，在整个积分矩形上也有同一实下界；故 \(|J'(x)/J(x)|\le(p-1)/(p b_pY)\)。又 \(\delta_i=(m/p)J(V_i)\)，由正数的对数不等式
\[
 \frac{|u-v|}{\max(u,v)}
 \le|\log(u/v)|
 \le \frac{p-1}{p^2 b_p}\frac{|S(a-b)|}{M^2}
 \le\frac{|S(a-b)|}{M^2}.
\]
结合 \(I=\max_i|\delta_i|(|u-v|/\max(u,v))^p\) 即证 (3)。

对原方程有 \(0<|S|<|c|\)、\(|c|\le2^{1/p}M\) 及 \(|a-b|\le2M\)。第一式来自 \(a+b\) 与 \(c\) 异号且 \(0<|a+b|<2|c|\)：同号的 \(a,b\) 用严格凸性，异号时用 \(\big||a|-|b|\big|^p\le\big||a|^p-|b|^p\big|\)。因此 (3) 又给
\[
 I< 2^pY^{1/p}(|c|/M)^{p+2},\qquad
 I< 2^{1+2/p}Y^{1/p}(|a-b|/M)^p .
\]
任一 (4) 与 \(g\ge1\) 都使 \(I<1\)，和 (1) 冲突。

**全形状的高度下界。** 令 \(D_{\rm loc}\) 为 §1 表中出现的所有素幂 \(q^{v_q(I)}\) 的乘积，包含野素。两余因子之比为幂还强迫
\[
 M\ \ge\ \frac{\sqrt g}{2}\,
    D_{\rm loc}^{\,p/2}
    \left(\frac{p^2}{(p-1)\log(4/b_p)}\right)^{p^2/2}
 \ >\ \frac12\,p^{\,p(p+5)/2}
             \left(\frac{p}{\log(4p)}\right)^{p^2/2}.                \tag{4a}
\]
事实上全部四底介于 \(b_pY\) 和 \(4Y\) 间，两个差幂余因子 \(\Phi_p\) 之比及其倒数均至多为 \((4/b_p)^{(p-1)/p}\)。故 \(|u-v|/\max(u,v)\le|\log(u/v)|\le (p-1)\log(4/b_p)/p^2\)。用 \(\max|\delta_i|<(4Y)^{1/p}\)，在 (1) 代入并使用 \(D_{\rm loc}\le I\)，得第一式。第二式用 \(h\ge3,\ g\ge1,\ b_p\ge1/p\)。所以低于 (4a) 的点必有一份非幂余因子，无须预选哪一个坐标较小。

## 3. 两条固定根比在同一批坐标差素上同时满阶【本稿推导】

本节仅假定开头的四个底是 \(N=p^D,\ D\ge1\) 次幂，允许两份 \(C_i\) 任意。令 \(x_i^{N/p}=A_i,\ y_i^{N/p}=B_i\)，并取正整数根。把所有 \(q\mid a-b\) 中 \(x_1/x_2,\ y_1/y_2\) 模 \(q\) **同时**恰有阶 \(N\) 的素按其在 \(a-b\) 上的完整重数相乘，记为 \(G_\cap\)。则
\[
 G_\cap> 2^{-1-2/p}g^{2/p}M^{1-4/p}.
                                                                    \tag{5a}
\]
这些素均不整除 \(pabcT\)，且均在 \(\mathbf Q(\zeta_p,\sqrt[p]2)\) 完全分裂。在每颗素上，用一个 \(N\) 次单位根的生成元读出两根比的指数，所得二元向量在 \(\mathbf P^1(\mathbf Z/N)\) 上给出**严格超过 \(\sqrt N/5\) 个不同方向**。这批向量生成整个 \((\mathbf Z/N)^2\)。

**完整素幂下界。** 对 \(q^s\Vert a-b\)，\(q\ne p\)，因为 \(a-b\equiv2a\not\equiv0\bmod p\)。又 \(q^s\mid\Delta\)，而 \(A_1^p-A_2^p=B_1^p-B_2^p=\Delta\)。四底两两互素，故全为 \(q\) 单位，且两个初始根比的阶均整除 \(N\)。若 \(x_1/x_2\) 未达满阶 \(N\)，则 \(A_1/A_2\equiv1\bmod q\)，再由 \(q\ne p\) 得 \(q^s\mid A_1-A_2\)。对 \(B_1-B_2\) 同理。两差都非零，因为 \(\Delta\ne0\)。由 §2 中四个底均至少为 \(b_pY\)，各自满足
\[
             |A_1-A_2|,\ |B_1-B_2|
                   \ \le\ \frac{|S(a-b)|}{p g(b_pY)^{(p-1)/p}}.
\]
故两组全阶素各自的完整乘积均至少为
\[
 D_0=\frac{p b_p^{(p-1)/p}g^{1/p}M^{2-2/p}}{|S|}.
\]
对这些完整素幂作交，得 \(G_\cap\ge D_0^2/|a-b|\)。使用 \(|a-b|\le2M,\ |S|<2^{1/p}M,\ p b_p^{(p-1)/p}>1\) 即得 (5a)。在每颗这样的素，\(q\equiv1\bmod N,\ q\nmid ab\)；若 \(q\mid c\) 则 \(2a^p\equiv0\bmod q\)，矛盾。又 \(q\ne2,\ q\nmid a+b\)，故 \(q\nmid T\)。原方程给 \((-c/a)^p\equiv2\bmod q\)，其根为简单根，得到所称完全分裂。[坐标差与指定的 2 的根](FERMAT_EQUAL_COORDINATES_AND_RADICALS_OF_TWO.md)

另令 \(n_a^p=b+c,\ n_b^p=a+c\)，用原方程给出的带符号整数根。在 \(G_\cap\) 中没有使 \(n_a/n_b\bmod q\) 达到阶 \(p\) 的素，其完整素幂都整除非零的 \(|n_a-n_b|\le2(3M)^{1/p}\)，因为 \(n_b^p-n_a^p=a-b\)，两根与 \(a-b\) 互素（两根分别整除 \(a,b\)）。因此还能同时指定这一条原线性根比达到阶 \(p\)，保留的完整乘积至少为 \(G_\cap/(2(3M)^{1/p})>1\)；末式由 (5a) 和 \(M>2^{17}\) 得到。

**不同方向与生成。** 令 \(X=4M^2/g\)。四个正整数初始根至多为 \(X^{1/N}\)，因为各底最多为 \(3\max(|a|,|b|,|c|)^2/g<X\)。相同方向上的模 \(N\) 指数行彼此相差单位倍。在 \([0,\lfloor\sqrt N\rfloor]^2\) 的整数点中必有两点与该行的点积模 \(N\) 相同，相减得 \((i,j)\ne(0,0)\)，\(|i|,|j|\le\sqrt N\)。相应有理数 \(R=(x_1/x_2)^i(y_1/y_2)^j\ne1\)：四个根两两互素且互异，至多一个等于一，每个非零指数都在某个素赋值上可见。对该方向上的每个 \(q^s\Vert a-b\)，有 \(R\equiv1\bmod q\) 及 \(R^N\equiv1\bmod q^s\)。因 \(q\nmid N\)，得 \(R\equiv1\bmod q^s\)。因此这个方向的所有完整素幂乘积均整除 \(R\) 通分后非零的正负项之差，其绝对值至多 \(X^{2/\sqrt N}\)。

由此方向数至少是 \(\sqrt N\,\log(G_\cap)/(2\log X)\)。因 \(p^h\le|c|\le2^{1/p}M\) 且 \(h\ge3,\ p\ge59\)，有 \(M>2^{17}\)。由 (5a) 及 \(g\ge1\)，
\[
 \frac{\log G_\cap}{\log M}>
       1-\frac4{59}-\frac{1+2/59}{17}
       >\frac25\left(2+\frac2{17}\right)
       \ge\frac{2\log X}{5\log M}.
\]
即得所述方向数。将根取 \(N/p\) 次幂后，两比同时满阶 \(p\) 的素集仍恰为原集，所得指数行是原行模 \(p\) 的约化（至多相差非零标量）。以 \(N=p\) 重用方向数下界，得到至少两条不同直线；相应两行行列式模 \(p\) 非零，故在 \(\mathbf Z/N\) 上可逆。这证生成结论。

**两份交叉类或一批在第二座纯根域也分裂的素。** 令 \(K=\mathbf Q(\zeta_p),\ M_\Delta=K(\sqrt[p]\Delta)\)。若 \(G_\cap\) 中在 \(M_\Delta/K\) 非全分裂的素的两元行模 \(p\) 张满 \(\mathbf F_p^2\)，则 \(M_\Delta\) 的普通类群模去 \(p\Delta\) 上素后有初等 \(p\) 商，其秩至少为 \(2L'\)，其中
\[
 j'=\max(1,\lfloor p-h+h/p\rfloor+1),\qquad L'=p-1-j'\ge1.
\]
否则 \(G_\cap\) 中在 \(M_\Delta/K\) 完全分裂的素的完整乘积至少为 \(G_\cap/X^{2/\sqrt p}>1\)。后一种定量结论也包括 \(M_\Delta=K\)。同时在 \(\mathbf Q(\zeta_p,\sqrt[p]2)\) 与 \(M_\Delta\) 完全分裂的素满足 \(p\mid v_q(\Delta)\)，以及剥去该素幂后的单位为剩余 \(p\) 次幂。

为证第一支，取 \(\alpha^p=\Delta,\ \sigma\alpha=\zeta_p\alpha,\ t=\sigma-1,\ z_A=A_1-\alpha,\ z_B=B_1-\alpha\)。二者范数分别为 \(A_2^p,B_2^p\)。若两末端类间有关系，则存在模 \(p\) 非零的 \((i,j)\)，使 \(t^{p-2}[z_A^i z_B^j]=0\)。取整数代表 \(i,j\)，置 \(z=z_A^i z_B^j,\ b'=A_2^i B_2^j\)。此时 \(N(z)=(b')^p\)，且 \(z,b'\) 为实。按已有加权范数证明，对 \(\prod_k(\sigma^kz)^k=y^p\) 使用实共轭，得 \(\sigma y/y=z/b'\)。在任一所选例外素的完成，分解群是整个阶 \(p\) 群；\(z,b',y\) 均为单位。又 \(\sigma^kz\) 都约化为 \(A_1^iB_1^j\)，故
\[
          \bar y\in(\bar A_1^i\bar B_1^j)^{(p-1)/2}\mu_p
                                 \subset\mathbf F_q .
\]
于是 \(\overline{\sigma y/y}=1\)，所选每一行与 \((i,j)\) 的点积都为零，违背张满。这证两个末端类独立。对 \(z_A,z_B\) 分别重复局部差分证明，野处 \(v_p(\alpha)=h/p\)，故 \(j/(p-1)+h/p>p/(p-1)\) 时 \(t^j z_\bullet\) 为当地 \(p\) 次幂。非野处各赋值均为 \(p\) 倍数；在 \(\Delta\) 的驯素上 \(t^j z_\bullet\) 对 \(j\ge1\) 留数为一。由末端独立，次序 \(j',\ldots,p-2\) 的两串共 \(2L'\) 类独立：对任何关系按最小次序乘 \(t\) 的适当幂可得末端关系。Kummer 理论与普通类域论即证所称商。[加权范数、野处阈值与类群商，§2](SECOND_CASE_A_PRESCRIBED_PAIR_OF_ROOTS_AT_THE_WILD_COORDINATE.md)

在第二支，全部非全分裂的行至多位于一条模 \(p\) 射影直线上。对它应用本节 \(N=p\) 的二项式上界（读 \(A_i,B_i\)），即可从 \(G_\cap\) 中至多除去 \(X^{2/\sqrt p}\)。严格大于一由前述 \(\log G_\cap/\log X>2/5>2/\sqrt p\) 得到。此二择不预先判定 \(M_\Delta/K\) 在指定好素的分解。

## 4. 两份余因子之比为幂时的加强【本稿推导】

仍只需 \(\delta_1/\delta_2=(u/v)^p\)。在 \(q\mid a-b\) 逐素定义下列集合 \(\mathcal G\)。

1. 若 \(A_1/A_2,\ B_1/B_2\) 有一项模 \(q\) 的乘法阶为 \(p\)，收入 \(q\)。
2. 若上述两项模 \(q\) 都为一，而 \(u/v\) 模 \(q\) 的乘法阶为 \(p\)，也收入 \(q\)。此时 \(u,v\) 必是 \(q\) 单位，故定义有意义。

设 \(G=\prod_{q\in\mathcal G}q^{v_q(a-b)}\)，空积取一。所得整批素同时满足
\[
 q\nmid pabcT,\qquad q\equiv1\bmod p,\qquad 2\in\mathbf Q_q^{\times p}.
                                                                    \tag{5}
\]
尤其每一颗均在 \(\mathbf Q(\zeta_p,\sqrt[p]2)\) 完全分裂，并且其所在的坐标差上有以下完整重数下界：
\[
 \begin{split}
 G&\ge\frac{|a-b|}{|u-v|}\\
 &\ge \frac{p^2 b_p}{p-1}\frac{M^2}{|S|}
      \left(\frac{\gamma M^2}{Y^{1/p}|Sc|}\right)^{1/p}\\
 &>2^{-1/p-2/p^2}\gamma^{1/p}g^{1/p^2}M^{1-2/p^2}>1.              \tag{6}
 \end{split}
\]
这与 \(q\mid T\) 的指定对见证给出不相交的素族。若四个底原来是整数 \(p^D\) 次幂，那么第一种见证素使对应最初一对 \(p^D\) 次根之比具有恰 \(p^D\) 阶。第二种仅保证新的比 \(u/v\) 有阶 \(p\)。

**证明。** \(p\nmid a-b\)，因为 \(a-b\equiv2a\not\equiv0\bmod p\)。对任意 \(q^s\Vert a-b\)，有 \(q^s\mid\Delta\) 且 \(A_1^p-A_2^p=B_1^p-B_2^p=\Delta\)。由四底逐对互素得它们都是 \(q\) 单位。因此两交叉比约化的阶都整除 \(p\)。若都约化为一，因 \(q\ne p\)，差幂提升即给
\[
                A_1\equiv A_2,\quad B_1\equiv B_2\pmod{q^s}.
\]
若 \(\delta_i\) 为单位，两根差立即给 \(\delta_1/\delta_2\equiv1\bmod q^s\)。若其中一份根差模 \(q\) 为零，两份都是正赋值，且 \(q\mid m\)。两比 \(A_i/B_i\) 是主单位，故可再用 (2)。在任何 \(q\ne p\)，\(f\) 的所有系数都在 \(\mathbf Z_q\)，因为 \(c_j=p\binom{1/p}{j+1}\)，而所有 \(x\in\mathbf Z_q\) 在二项式多项式 \(\binom{x}{n}\) 下仍为整（从非负整数逼近 \(x\)）。这里 \(z_1,z_2\) 有正赋值，且 \(z_1-z_2\in q^{s+1}\mathbf Z_q\)，因此 \(f(z_1)/f(z_2)\equiv1\bmod q^s\)。结合 \(B_1/B_2\equiv1\bmod q^s\)，从 (2) 同样得到 \(\delta_1/\delta_2\equiv1\bmod q^s\)。两支均说明 \(u,v\) 是 \(q\) 单位，且 \(u/v\) 的剩余阶整除 \(p\)。若这份剩余也为一，提升 \(p\) 次幂得 \(q^s\mid u-v\)。所有未收入素的完整素幂遂同时整除 \(|u-v|\)。这证 (6) 第一行。

第二行由 §2 的两条估计直接相乘，分别用 \(\max(u,v)^p=\max|\delta_i|/\gamma\) 与 \(|u-v|/\max(u,v)\le(p-1)|S(a-b)|/(p^2 b_p M^2)\)；在这里消去非零的 \(|a-b|\)。第三行用 \(|S|<|c|\le2^{1/p}M,\ p^2b_p/(p-1)>1\)。由 \(M\ge2\) 且 \(1-1/p-4/p^2>0\) 得末项严格超过一。

见证使 \(p\mid q-1\)。由本原性 \(q\nmid ab\)；若 \(q\mid c\)，则原方程模 \(q\) 给 \(2a^p=0\)，与 \(q\equiv1\bmod p\) 冲突。又 \(q\nmid a+b\) 因为 \(q\ne2\)；故 \(q\nmid T\)。余下的同余 \((-c/a)^p\equiv2\bmod q\) 亦由 \(a\equiv b\bmod q\) 直接给出，且可提升至 \(\mathbf Q_q\)。这证 (5)。

## 5. 适用范围与检验

若只知一份 \(C_i\) 为幂，本稿的 \(\delta_1/\delta_2\) 条件尚未得到。两份都是幂且不落入 (3) 的排除区时，此处也没有导出矛盾。对单个固定 \(p\)，方程 \(p^{p-1}\Phi_p(A,B)=Z^p\) 的本原整数对只有有限多个；这是 Darmon–Granville 定理 1 的应用，因为二元形式有 \(p-1\) 个相异线性因子，所有重数为一，且 \((p-1)(1-1/p)>2\)。取 \(Z=p C_i^{1/p}\) 即含所讨论的单份余因子为幂情形。该有限性没有枚举这些对。[Darmon–Granville，定理 1](https://www.math.mcgill.ca/darmon/pub/Articles/Research/12.Granville/pub12.pdf#page=2)

有关局部点的复算直接提升 \(1+b^p+c^p=0\)，分别重新计算两份根差、根差之比的 \(p\) 次根和表中的准确赋值。实处复算取真实费马曲线上的正实根，检验 (3) 证明中的各项实不等式。坐标差复算包含 \(p=59,\ q=2296163\) 及 \(p=61,\ q=5678003\) 的局部点，并另取正根差可被 \(q\) 整除的配置。这些局部与实点分开检验，整数结论使用上面的证明。[复核程序](verify_two_power_cofactors_and_gap_contact.py)
