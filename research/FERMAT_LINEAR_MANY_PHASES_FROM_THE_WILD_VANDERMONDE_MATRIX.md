# 原坐标因子中至少三分之一的射影方向

**定理【本稿推导】。** 设 \(p\ge11\) 为素数，\(a^p+b^p+c^p=0\) 是假想的本原非零整数解，\(H=\max(|a|,|b|,|c|)\)，且 \(p\nmid g=\gcd(a+b+c,ab+bc+ca)\)。令 \(V=a^{2p}+a^pb^p+b^{2p}\)。若三条互素轴范数都是 \(M=p^e\) 次幂，\(e\ge1\)，则 \(V\) 的素因子至少给出 \(\lceil p/3\rceil\) 个不同的非零射影方向。若 \(e\ge2\)，至少有 \((p+1)/2\) 个。每个方向均由一颗不同的 \(\ell\equiv1\bmod 3p\) 实现。结论也适用于以 \(H\ge p^{M/2}\) 直接代替三条幂轴假设的情形。[原坐标的相位因子与取向](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md#1-精确的有理素幂分配) · [三条幂轴蕴含的高度下界，第 5 节](FERMAT_OSCULATING_CUBIC_AT_THE_COMMON_EISENSTEIN_PRIME.md)

取 \(\rho^2+\rho+1=0,\ F=\mathbf Q(\rho)\)。写
\[
 X=\frac{a}{\rho^2c},\qquad Y=\frac b{\rho c},\qquad
 \alpha=b^p-\rho^p c^p,\quad N\alpha=V.
\]
可循环置换坐标使 \(p\nmid c\)。此置换将 \(\alpha\) 乘以单位，将 \((X,Y)\) 变为 \((Y/X,1/X)\)，故只对相位向量作可逆线性变换。由于 \(a+b+c\equiv0\bmod p\)，若 \(p\mid V\)，则 \(p\mid a^2+ab+b^2\)，也就 \(p\mid ab+bc+ca\)，与 \(p\nmid g\) 矛盾。

对每颗 \(\mathfrak l\mid\alpha\)，令 \(h=v_{\mathfrak l}(\alpha)\)。\(c\) 在此是单位，且 \(X^p,Y^p\equiv1\bmod\mathfrak l^h\)。在当地无分歧扩张中选一枚本原 \(p\) 次根 \(\xi\)，写 \(X\equiv\xi^u,\ Y\equiv\xi^v\bmod\mathfrak l\)。换 \(\xi\) 仅将 \((u,v)\) 同乘非零标量。记零向量对应的所有完整素幂的范数积为 \(V_0\)，非零方向 \(L=[u:v]\in\mathbf P^1(\mathbf F_p)\) 对应的积为 \(V_L\)。各块给 \(V=V_0\prod_L V_L\)。三上素的相位为零。其余素均在 \(F\) 分裂且仅一个上素进入 \(\alpha\)，这是由于坐标互素、\(\alpha\) 与其共轭在三外互素。非零相位由原 \(X,Y\) 在一次剩余域中检出，故 \(p\mid\ell-1\)。

## 1. 一个多项式在整条相位线上同时消失

固定 \(L=[u:v]\)，令 \(t=(p+1)/2\)。在
\[
 0\le i,j<p,\qquad ui+vj=0\bmod p
\]
的 \(p\) 个代表中，至少 \(t\) 个满足 \(i+j\le p\)。其中有原点；若两分量均非零，一对相反向量的坐标和相加为 \(2p\)，所以至少一个代表落在三角形内；在坐标轴上所有代表都满足所需界。从中选含原点的 \(t\) 项。

置 \(r=\rho^{-p}\)，\(w=Y^p-1\)，于是 \(X^p=1-rw\)。单项式在零相位支的第 \(k\) 个系数乘 \(p^k k!\) 后为艾森斯坦整数
\[
 C_{k,ij}=
 \sum_{s=0}^{k}{k\choose s}(-r)^s
    \prod_{h=0}^{s-1}(i-ph)\prod_{h=0}^{k-s-1}(j-ph),
 \qquad C_{k,ij}\equiv(j-ri)^k\bmod p.
\]
选一颗 \(\mathfrak p\mid p\)，使 \(\lambda(i,j)=j-ri\) 在上述直线的 \(p\) 个剩余向量上取互异值。若 \(p\) 惰性，\(r\notin\mathbf F_p\)，其核为零。若 \(p\) 分裂，两处给出互异的 \(r\)，至多一处的核与给定直线重合。因此选取的 \(t\) 列及 \(0\le k<t\) 的方阵模 \(\mathfrak p\) 是可逆的 Vandermonde 矩阵。

在此处实际点 \((X_*,Y_*)=(X,Y)\bmod\mathfrak p\) 不等于 \((1,1)\)，否则 \(a=\rho^2c,b=\rho c\bmod\mathfrak p\) 同时给 \(p\mid a+b+c,\ p\mid ab+bc+ca\)。剩余域中 \(p\) 次幂是自同构。若 \(X_*^p\ne1\)，添列 \((p,0)\)；否则添列 \((0,p)\)。新列仍满足 \(ui+vj=0\bmod p\)，其模 \(\mathfrak p\) 的 \(t\) 个矩阵系数均等于原点列，而两列在实际点的评价不同。故在矩阵末添实际评价行得到的方阵行列式非零模 \(\mathfrak p\)。沿末行取带符号余子式作为系数，得总次数至多 \(p\) 的整系数多项式 \(D_L\in\mathcal O_F[X,Y]\)。其在实际点非零，第 \(0\) 至 \(t-1\) 个形式系数全消失。

对零相位和整条 \(L\) 上的每个 \(\mathfrak l\)，在完全局部域写
\[
 X=\xi^{u'}(1-rw)^{1/p},\qquad Y=\xi^{v'}(1+w)^{1/p},
 \qquad v_{\mathfrak l}(w)=h,\quad (u',v')\in L\cup\{0\}.
\]
分数幂取主单位根；由于 \(\mathfrak l\nmid p\)，相应二项展开的系数都在当地整数环内。所有入选列都满足 \(\xi^{u'i+v'j}=1\)，故同一批 \(t\) 个形式系数在整条相位线上逐项消失。由此
\[
 (V_0 V_L)^t
     \ \le\ \big|N_{F/\mathbf Q}\big(c^pD_L(X,Y)\big)\big|
     \ \le\ B^2H^{2p},                                            \tag{1}
\]
其中 \(B\) 为任一复嵌入下余子式系数绝对值之和的统一上界。右端来自 \(|a|,|b|,|c|\le H\)；左端已包含每颗素在 \(\alpha\) 中的完整重数。

取满 \(p\) 列也给一条整 \(p\) 次幂的证书。保留全部 \(p\) 个标准代表及那一列重复模 \(p\) 的指标，此时 \(d\le2p-2\)，矩阵取 \(0\le k<p\)。仍在同一 \(\mathfrak p\) 用全体 \(\lambda\) 的 Vandermonde 行列式，得到
\[
 (V_0 V_L)^p\le B_{\rm full}^2 H^{2d},\qquad
 B_{\rm full}=(p+1)p^{p/2}(2p^2)^{p(p-1)/2}.
\]
这是因为第 \(k\) 行绝对值至多 \((2p^2)^k\)。式 (1) 改用三角形内的半数列，使下一节的统一常数更小。

## 2. 系数高度及方向数

第 \(k\) 行每个系数在两种复嵌入下均至多 \(p^{2k}\)。事实上在上式连乘积中，\(i,j\le p\)，每一因子至多 \(p\max(1,k-1)\)，而 \(2\max(1,k-1)\le p\) 对 \(0\le k<t\) 成立；第零行全为一。Hadamard 行列式界给
\[
 B=(t+1)t^{t/2}p^{t(t-1)}.
\]
三条幂轴时，至少一个非平凡轴的 \(M\) 次根范数有 \(\ell\equiv1\bmod3p\) 的素因子，轴范数不超过 \(3H^2/g\)，从而 \(H\ge p^{M/2}\)。利用 \(t+1\le p\)，由 (1) 对每个 \(L\) 得
\[
 \log_H(V_0V_L)\le
 \kappa=\frac{2p}{t}+\frac4M\left(t-\frac12+\frac1t\right)
 =\frac{4p}{p+1}+\frac{2p}{M}+\frac4{Mt}
 <4+\frac{2p}{M}.                                                   \tag{2}
\]

令 \(r_0=\#\{L:V_L>1\}\)。换任意坐标对均有 \(V=(a^{2p}+b^{2p}+c^{2p})/2\ge H^{2p}/2\)。若 \(r_0=0\)，则 \(V=V_0\)，与 (2) 冲突。否则将 (2) 乘遍这 \(r_0\) 条线，左端各 \(V_0V_L\) 的乘积为 \(V V_0^{r_0-1}\ge V\)，故
\[
 r_0 > \frac{2p-\log_H2}{4+2p/M}.
\]
若 \(e=1\)，右端大于 \((2p-1)/6\)，取整得 \(r_0\ge\lceil p/3\rceil\)。若 \(e\ge2\)，因 \((p-1)(4+2/p)/2=2p-1-1/p\)，右端大于 \((p-1)/2\)，所以 \(r_0\ge(p+1)/2\)。每条线的见证是 \(V\) 的素因子；要把某个方向计入相对类秩，仍须检验其素重数能否被 \(p\) 整除。

下面的独立小计算枚举 \(11\le p<150\) 的全部 2290 条线，核对三角形所含点数及在分裂情形中两颗素位至少一颗给满组互异值。惰性情形的单射直接来自 \(1,r\) 在 \(\mathbf F_p\) 上线性无关。

~~~python
from sympy import primerange
for p in primerange(11, 150):
    roots = [r for r in range(p) if (r*r+r+1) % p == 0]
    for u, v in [(1, j) for j in range(p)] + [(0, 1)]:
        points = [(i, j) for i in range(p) for j in range(p) if (u*i+v*j) % p == 0]
        assert len(points) == p and sum(i+j <= p for i, j in points) >= (p+1)//2
        assert not roots or any(len({(j-r*i) % p for i, j in points}) == p for r in roots)
~~~

## 3. 移去三轴开根前提【本稿推导，使用经典 Barlow–Abel 分解及第一情形的 Furtwängler 定理】

保留 \(p\ge11,\ p\nmid g\)。原坐标本身即给如下方向数，无须预设三条轴能取根：
\[
 \#\{L:V_L>1\}\ \ge\
 \begin{cases}
 \lceil 4p/9\rceil,&p\nmid abc,\\
 \lceil 2p/5\rceil,&p\mid abc,\\
 \lceil 6p/13\rceil,&\text{例外坐标的 }p\text{ 赋值至少三}.
 \end{cases}                                                         \tag{3}
\]
第一情形证明中的实三角不等式也是 James–Inkeri 高度估计所用的经典不等式，下文给出足以覆盖 \(p\ge11\) 的短证。这里的方向数来自前两节的矩阵。[James–Inkeri 不等式及高度估计的出处](https://staff.math.su.se/shapiro/ProblemSolving/13%20Lectures%20on%20Fermat%27s%20Last%20Theorem.pdf#page=122)

第一情形写 \(x^p+y^p=z^p,\ 0<x<y<z=H\)。由互素性及 \(p\nmid xyz\)，标准分解给
\[
 z-y=r^p,\quad z-x=s^p,\quad x+y=t^p,\quad
 r\mid x,\ s\mid y,\ t\mid z,\quad 0<r<s<t .
\]
例如 \(z-y\) 与 \((z^p-y^p)/(z-y)\) 的公因子只能为 \(p\)，且 \(p\nmid z-y\)，其余两项同理。为证 \(r+s>t\)，反设 \(A=r/t,\ B=s/t,\ A+B\le1\)，置 \(U=1+A^p-B^p,\ Z=1+A^p+B^p\)。费马等式移项给 \(U^p=Z^p-(Z-2A^p)^p\le 2pA^p Z^{p-1}\)。当 \(B\le2/3\) 时，\(A\le1/2\)，有 \(U/A\ge2(1-(2/3)^p)>(4/3)(1+2(2/3)^p)\ge(2p)^{1/p}Z^{1-1/p}\)。当 \(B>2/3\) 时，\(U/A\ge(1-B^p)/(1-B)\ge\sum_{k=0}^5(2/3)^k>8/3\)，而 \(Z\le2,\ (2p)^{1/p}<4/3\)，仍得矛盾。两项常数界在 \(p=11\) 成立，此后继续成立。

Furtwängler 第一定理给每颗整除 \(xyz\) 的素数 \(q\) 有 \(q^{p-1}=1\bmod p^2\)。故 \(x,y,z,r,s,t\) 的 \(p\) 次幂均同余于自身模 \(p^2\)。原式给 \(z-x-y=0\bmod p^2\)，所以 \(r+s-t\equiv r^p+s^p-t^p=2(z-x-y)=0\bmod p^2\)。由 \(0<r+s-t<t\) 得 \(t>p^2\)，从而 \(H>(p^{2p})/2\)。第二情形若 \(p^h\) 恰整除例外坐标，另两坐标 \(u,v\) 都是 \(p\) 单位，LTE 给 \(v_p(u+v)=ph-1\)，故 \(2H\ge p^{ph-1}\)。[Furtwängler 的原坐标结论，Gras–Quême，推论 2 及注 3](https://arxiv.org/pdf/1103.4692#page=17)

代回式 (1) 的 Hadamard 界，无须再引入开根深度，有
\[
 \log_H(V_0V_L)
 \le\frac{4p}{p+1}+\frac{p+2/t_0}{\log_p H},\qquad t_0=(p+1)/2 .
\]
在上述三个高度范围，右边分别严格小于 \(9/2,\ 5,\ 13/3\)。直接置 \(\log_p H\ge2p-\log_p2,\ p-1-\log_p2,\ 3p-1-\log_p2\) 即得。将界乘遍非空方向，利用 \(\log_H V\ge 2p-\log_H2\)，且 \(\log_H2<1/3\)。三种下界的取整对应的误差依次小于 \(1/9,1/5,1/13\)，得到 (3)。在项目剩余的第一情形，\(p\nmid g\) 由三次小阶排除；在第二情形，\(V\) 是 \(p\) 单位。[第一情形的小阶排除及其依赖，§1](FERMAT_FIRST_CASE_EISENSTEIN_ANGLES_AND_RELATIVE_CLASS_QUOTIENTS.md)

特别是在第一情形秩一终点，唯一重数素于 \(p\) 的素属于零相位。这时式 (3) 在 \(V\) 中给出的至少 \(\lceil4p/9\rceil\) 颗不同的非零相位素 \(\ell\equiv1\bmod3p\)，每一颗都有 \(\ell^p\mid V\)。它们与那颗唯一有效素不同。若要由其中一颗得到新的分歧方向，还须处理其重数的这个 \(p\) 因子。
