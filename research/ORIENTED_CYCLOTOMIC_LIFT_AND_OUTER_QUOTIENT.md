# 从线性根选定第二圆分层的素位及其与外商的交因子

<a id="oriented-lift"></a>

设 \(p\ge37\) 为素数，\((a_1,a_2,a_3)=(x,y,-H)\) 是任一假设的本原非零费马整点。沿用 (H9)、(H16)、(H42)，记 \(S=\sum a_l,\ L_l=S-a_l=t_l^p/\delta_l,\ R_l=|a_l/t_l|,\ m=(p-1)/2\)。在第一情形任取 \(i\)，在第二情形取野坐标 \(i\)，于是其余两标记 \(\delta_j=\delta_k=1\)。取相容的 \(K_n=\mathbb Q(\zeta_n)\)，其中 \(\zeta_n\) 的阶为 \(p^n\)，记 \(K=K_1,\ \zeta=\zeta_1,\ \kappa=2-\zeta-\zeta^{-1}\)。\(\mathfrak n\) 为实子域中由 \(\kappa\equiv k_0/h\) 选定的外部理想，\(k_0=w^3,\ N\mathfrak n=N\)。以下区分理想范数 \(N_{K/\mathbb Q}\) 与整数 \(N\)。[完整余因子与外部理想](OUTER_QUOTIENT_IDEAL.md#outer-ideal) · [外商与坐标的同一素幂解 (H17)](INDEPENDENT_PROOF_GAP_AUDIT.md#whole-coordinate-cubic-modulo-quotient)

## 原整数根指定的上素


\[
 \Theta=t_j+\zeta_2t_k,\qquad T=N_{K_2/K}\Theta=L_j+\zeta L_k,\qquad
 P_i=N_{K_2/\mathbb Q}\Theta
 =\Phi_{p^2}(-t_j,t_k)=\frac{L_j^p+L_k^p}{L_j+L_k}.
 \tag{1}
\]

设 \(q^c\Vert R_i\)，取 \(K\) 中使 \(-a_k/a_j=\zeta\bmod\mathfrak Q\) 的定向素。由 (H47a)，\(b_q=v_p(q-1)\ge2\)，故 \(q\) 在 \(K_2\) 全分裂。在 \(\mathfrak Q\) 处，费马乘积分解使 \(v(a_k+\zeta a_j)=pc\)，因为仅此因子消失。由
\(T=(a_k+\zeta a_j)+(1+\zeta)a_i\) 得 \(v_{\mathfrak Q}(T)=c\)。模 \(q\) 有 \((-t_j/t_k)^p=-L_j/L_k=\zeta\)，故 \(-t_j/t_k\) 的阶恰为 \(p^2\)。\(\mathfrak Q\) 的 \(p\) 个上素仅一颗满足 \(\zeta_2=-t_j/t_k\bmod q\)，在它上面 \(v(\Theta)=c\)，其余各处为零。

记 \(H_i=G_i/\overline G_i\) 如 (H47)。在这个上素 \(H_i\equiv\zeta^{-1}\)，故当 \(b_q=2\)，用 \(\Theta\) 的指定赋值加权所得 \(p^2\) 次剩余符号为 \(\zeta^{-c(q-1)/p^2}\)，在 \(p\nmid c\) 时非平凡。当 \(b_q>2\)，升到 \(K_{b_q}\) 后，每一上素的未加权 \(p^{b_q}\) 次符号相同且阶为 \(p\)，而 \(\Theta\) 选定的二层素仍分裂成 \(p^{b_q-2}\) 颗。其整轨道乘积为一。绝对范数 (1) 的原坐标素重数在专稿中已有计算。[原高层读数](INDEPENDENT_PROOF_GAP_AUDIT.md#oriented-reciprocity-on-the-actual-quotient) · [第一情形的二级圆分值](FERMAT_FIRST_CASE_LOCAL_POWERS_OF_THE_THREE_COFACTORS.md) · [第二情形的二级圆分值](SECOND_CASE_THE_INVERSE_TEICHMULLER_DIGIT_OF_THE_TRUE_COFACTOR.md)

<a id="golden-intersection"></a>

## 同一嵌入的交因子


\[
 F_p(X,Z)=(1-Z)^pX^p+(1+ZX)^p-(X+Z)^p,\qquad
 D_p=\left|N_{K/\mathbb Q}\operatorname{Res}_X(X^2+X-1,F_p(X,\zeta))\right|.
 \tag{2}
\]

\[
 B_i=N_{K/\mathbb Q}\gcd(\mathfrak n\mathcal O_K,(T)),\qquad
 B_i\mid \gcd(N,D_p),\qquad
 \log_2 D_p<\tfrac{17}{12}p^2+38p .
 \tag{3}
\]

若 \(\mathfrak Q^a\) 同除两个理想 \(\mathfrak n\mathcal O_K\) 和 \((T)\)，(H16) 保证 \(2pS a_1a_2a_3\prod L_l\) 在此可逆。式 (H17) 给 \(\kappa=S^3/(L_iL_jL_k)\bmod\mathfrak Q^a\)；\(T=0\) 又给 \(\kappa=(L_j+L_k)^2/(L_jL_k)\)。相乘化简为 \((S+a_i)^2(S-a_i)=S^3\)。故 \(u=a_i/S\) 满足 \(u^2+u-1=0\)。同处另两归一化坐标为 \((1+\zeta u)/(1-\zeta)\) 和 \(-(u+\zeta)/(1-\zeta)\)。费马等式给 \(F_p(u,\zeta)=0\bmod\mathfrak Q^a\)，整系数结式恒等式保留全部 \(a\) 阶。若 \(q\equiv-1\bmod p\)，其剩余域内的非平凡 \(\zeta\) 不可能等于有理剩余 \(-L_j/L_k\)。若 \(q\equiv1\bmod p\)，在实选定素的两个上素至多一颗能实现该等式。各共同上素因而都是一次素，每颗的公重数不超过 \(v_q(N)\)，且共同理想整除上述结式的主理想。取范数得到 (3) 的整除部分。

若 (2) 的某个因子在特征零为零，上述三坐标就在 (H20) 的纤维上。事实上它们和为一、费马和为零，且由 \(u^2+u-1=0\) 有 \(\prod(1-r_l)=1/\kappa\)；三个坐标均非零，因 \(u\) 实且非零、\(\zeta\) 非实，故 \(\lambda=-\prod r_l\ne0\)，(H17) 的恒等式给 \(C_p(1/\kappa,\lambda)=0\)。在 (H34) 的 \(p\) 进处，\(u\) 是代数单位，故为唯一有限根，其剩余是 \(1-1/\xi\)。这给 \(\xi^2-3\xi+1=0\)。由 \(\xi^{m-1}=1,\ \xi\ne1\) 知 \(\xi^p=\xi^3\)。因此 \(\xi^3=\xi\) 或 \(\xi^{-1}\)。前者迫使 \(\xi=-1,\ p=5\)；后者给 \(\xi^4=1\)，其余可能 \(\xi^2=-1\) 迫使 \(p=3\)。故 \(D_p>0\)。[纤维 (H20)](INDEPENDENT_PROOF_GAP_AUDIT.md#common-external-divisor-and-auxiliary-forms) · [有限根与两条大根 (H34)](INDEPENDENT_PROOF_GAP_AUDIT.md#marked-kummer-obstruction-at-completely-split-primes)

<a id="sector-bound"></a>

### 十二段给出的显式界

设 \(u\) 取黄金方程的两个实根，\(Z=e^{\mathrm i\theta},\ c=\cos\theta\)。有 \(|1+Zu|=|u+Z|\)，故 \(|F_p(u,Z)|\le3M_u(c)^p\)，其中

\[
 M_u(c)^2=\max\{2(1-u)(1-c),\,2-u+2uc\}.
\]
将 \([0,\pi]\) 等分为十二段。两根的 \(M_u\) 在各段的上界乘积依次小于下列程序中 \(\texttt{bound}/100\)，十二项乘积小于 \(2^{17}\)。程序只用整数。两根端点来自平方比较 \(\sqrt5\)，余弦端点来自 \(\cos(\pi/12)=(\sqrt6+\sqrt2)/4,\ \cos(5\pi/12)=(\sqrt6-\sqrt2)/4\) 及 \(\pi/6,\pi/4,\pi/3\) 的精确值。两个双线性式在端点矩形的四个角上取到各自的极值。

```python
from math import prod

D = 10**6
lo = [D, 965925, 866025, 707106, 500000, 258819, 0,
      -258820, -500000, -707107, -866026, -965926, -D]
hi = [D, 965926, 866026, 707107, 500000, 258820, 0,
      -258819, -500000, -707106, -866025, -965925, -D]
bound = [115, 146, 195, 245, 280, 300, 303, 301, 343, 375, 395, 401]
roots = [(618033, 618034), (-1618034, -1618033)]

for j, b in enumerate(bound):
    sq = [max(max(2*(D-x)*(D-c), 2*D**2-x*D+2*x*c)
              for x in interval for c in (lo[j+1], hi[j]))
          for interval in roots]
    assert 100**2 * prod(sq) < b**2 * D**4
assert prod(bound) < 2**17 * 100**12
```

每段包含的 \(2\pi h/p,\ 1\le h\le m\) 至多 \(p/24+1\) 个。把上下半圆配对，得到 \(\log_2 D_p\le2(p-1)\log_2 3+2p(p/24+1)17\)，从而得 (3)。又由 (H25) 的 \(H>2^{p-1}\) 与外商下界得

\[
 \log_2 N>(p-1)\big(3m(1-4/p)-4\big)>\tfrac32p^2-13p,\qquad
 N/B_i>2^{p^2/12-51p}.
 \tag{4}
\]
特别是所有 \(p\ge613\) 均有正的指数剩余，包含项目全部剩余指数。\(B_i\) 只计两理想中较小的赋值；式 (4) 容许同一颗素在 \(N\) 中具有更高重数。[外商的点上高度界 (H25)](INDEPENDENT_PROOF_GAP_AUDIT.md#forbidden-frobenius-on-the-whole-quotient)

<a id="all-embeddings"></a>

## 不同嵌入仍有完整的整数公因子界

对 (H20) 的每个有序分支和任意两下标，\((1-r_j)/(1-r_k)\) 均非单位根。若分子、分母一有限一大，赋值不同。若两者均大，商的剩余为 \(-1\)。当地域在 \(\mathbb Q_p(\zeta)\) 上不分歧，其 \(p\) 幂阶单位根恰为 \(\mu_p\)，而素于 \(p\) 的单位根由剩余唯一确定。因此单位根只可能为 \(-\zeta^c\)。用 (H34) 的第一单位系数 \(b\)，有 \(b(-\zeta^c)\in\mathbf F_p\)，而大根之比的读数为 \(\pm j_0 A\)，其中 \(j_0\ne0\bmod p\) 是圆分下标，\(A=(2\xi-1)/(\xi\eta)=2/\eta-1/\eta^3\)，\(\eta^2=\xi,\ \eta^{p-3}=1\)。

若 \(A^p=A\)，由 \(\eta^p=\eta^3\) 得 \(2\xi^4-3\xi^3+1=(\xi-1)g(\xi)=0\)，其中 \(g(X)=2X^3-X^2-X-1\)。由 \(\xi\ne1\) 得 \(g(\xi)=g(\xi^3)=0\)。两多项式的整结式为 \(-5778=-2\cdot3^3\cdot107\)。在 \(p=107\) 的首一最大公因子为 \(X-4\)，而 \(\xi\in\mathbf F_p,\ \xi^p=\xi^3,\ \xi\ne1\) 时只能为 \(-1\)。这也排除了 \(107\)。

```python
from sympy import Poly, resultant, symbols

X = symbols("X")
g = 2*X**3-X**2-X-1
assert resultant(g, g.subs(X, X**3), X) == -5778
assert Poly(g, X, modulus=107).gcd(
    Poly(g.subs(X, X**3), X, modulus=107)).as_expr() == X-4
```

以 (H36) 的有序根代数 \(\mathscr A\) 取至指定三次的有序分裂为止，即在 \(\mathbb Z[1/(2p)]\) 上依次取 \(\kappa,\lambda,r_1,r_2\) 的首一方程，并令 \(r_3=1-r_1-r_2\)。它有限自由，特征零的点恰为 (H20)。令 \(C_p^*\) 为 \(\left|N_{\mathscr A}((1-r_j)^p+(1-r_k)^p)\right|\) 的既约分子。由非单位根结论此常数非零。若 \(q^a\mid\gcd(N,P_i)\)，(H17) 给原 \(a_l/S\) 到 \(\mathbb Z/q^a\mathbb Z\) 的实际求值，同处 \((1-r_j)^p+(1-r_k)^p=(L_j+L_k)P_i/S^p=0\)。有限自由代数的乘法特征多项式给出 \(N(B)\in B\mathscr A\)，故
\[
                     \gcd(N,P_i)\mid C_p^*. \tag{5}
\]
此式涵盖两个有理范数采用不同嵌入及约化有重根的情形。式 (3) 对同一嵌入给出显式的高度估计。[有序根的有限自由代数 (H36)](INDEPENDENT_PROOF_GAP_AUDIT.md#actual-root-slope-and-external-quotient)

还有 \(C_p^*<p^{8p^4}\)。各 \(r_l\) 在 \(p\) 外为整，这是由 \(\kappa^{-1}\in\mathcal O_{K^+}[1/p]\) 及定义 \(\lambda,r_l\) 的首一整方程得到的。在每个 \(p\) 上素，(H34) 给有理归一赋值 \(v_p(r_l)\ge-1/(p-1)\)，故 \(p(1-r_l)\) 是代数整数。纤维有 \(6m(m-2)<3p^2/2\) 个有序点，(H40) 的复嵌入估计给 \(|1-r_l|\le p^{5p}\)。因此 \(p^pB\) 的非零整数范数的绝对值至多 \((2p^{5p^2+p})^{6m(m-2)}<p^{8p^4}\)，且为 \(C_p^*\) 的倍数。于是 \(N/\gcd(N,P_i)>N/p^{8p^4}\)。[各复嵌入的大小估计 (H40)](INDEPENDENT_PROOF_GAP_AUDIT.md#common-slope-test-on-integral-candidates)

<a id="cyclotomic-base-change"></a>

同一计算还控制升圆分层的核。设 \(L\) 为 (H24) 的正规域，\(P\) 为 (H39) 的标记平面，\(W\) 由 (H44) 的两边正则权生成。在上述完成处，\(b(P)\subset\mathbf F_p A,\ b(W)=0\)，而 \(b(\zeta)\in\mathbf F_p^\times\)。故 \([\zeta]\notin P+W\)。因为 \([L:K]\) 素于 \(p\)，\(LK_n/L\) 对 \(n\ge2\) 是循环 \(p^{n-1}\) 次扩张，唯一次数 \(p\) 子域为 \(LK_2=L(\sqrt[p]\zeta)\)。Kummer 对应说明 \(L^\times/L^{\times p}\to(LK_n)^\times/(LK_n)^{\times p}\) 的核恰为 \(\langle[\zeta]\rangle\)。于是每一分支的标记和正则权在所有这些层的秩与 (H44)、(H44a) 相同。要得到全局矛盾，仍须在指定 \(N\) 的素因子上证明一次失败，或以其余实际支撑导出严格下降。[权空间在每个分支上的秩](INDEPENDENT_PROOF_GAP_AUDIT.md#rank-of-the-two-oriented-edges)

<a id="higher-layer-ratio"></a>

## 高层坐标比在指定外商与原余因子上的互反

此节 \(i\) 可取任一坐标，包括第二情形的非野坐标。任取 \(b\ge2,\ \eta=\zeta_b,\ f=k_0-\kappa h\)，写

\[
 Y=Y_{i,b}=\frac{a_i+\eta L_i}{L_i+\eta a_i},\qquad
 g_i=\gcd(|a_i|,|L_i|),\quad A_i=a_i/g_i,\quad B'_i=L_i/g_i,\qquad
 T_{i,b}=\Phi_{p^b}(-A_i,B'_i).
 \tag{6}
\]
在 \(K_b\) 取局部 Hilbert 符号 \((u,v)_{\mathfrak P,p^b}=\operatorname{rec}_{\mathfrak P}(v)(\sqrt[p^b]{u})/\sqrt[p^b]{u}\)，均匀子取算术 Frobenius。在不整除 \(p\) 的处，若首元是单位，符号就是其 \(p^b\) 次幂剩余符号的 \(v_{\mathfrak P}(v)\) 次方。若次元是单位，将参数互换并取倒数。[局部互反及乘积公式，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

对 \(K\) 的驯素 \(\mathfrak Q\)，当 \(v_{\mathfrak P}(u)=0\) 在其所有上素成立时，定义 \(S_{\mathfrak Q}(u)=\prod_{\mathfrak P\mid\mathfrak Q}(u/\mathfrak P)_{p^b}\)。固定 \(q^a\Vert R_i\)，在 (H42) 指定的实素上方两颗 \(K\) 素处，\(a_i=0,\ L_i\ne0\bmod q\)，故各个高层上素都有 \(Y=\eta\bmod\mathfrak P\)。这给

\[
 S_{\mathfrak Q}(Y)=\eta^{s(q^{d_0}-1)/p^b},\qquad
 d_0=p^{\max(0,b-t)},\quad s=p^{\min(t,b)-1},\quad t=v_p(q-1).
 \tag{7}
\]
这里 \(d_0,s\) 分别为 \(K_b/K\) 的剩余次数与上素数，且 \(t\ge2\)。在所选层 \(b=t\)，每个高层读数本身有阶 \(p^b\)，其整轨道乘积为 \(\zeta^{(q-1)/p^b}\)，恰为 (H47a) 未加权读数的倒数。计入 \(f\) 在两颗 \(K\) 素上的原重数，得到 \(\zeta^{2a(q-1)/p^b}\)；它非平凡恰当 \(p\nmid a\)。在 \(b<t\) 时 (7) 为一。对 \(t<b\) 的源素保留 (7) 的完整值。

对另一坐标 \(r\ne i\) 的 \(q\mid R_r\)，在 \(\mathfrak j_r\mathcal O_K\) 的底素 \(\mathfrak Q\) 有 \(a_i/L_i=-\zeta^d\bmod\mathfrak Q,\ d=\pm1\)，因为 \(L_i\) 约化为余下那个非零坐标，(H42) 选定这对根的迹。因 \(b\ge2\)，(6) 的两个线性因子在其上均为单位，且

\[
 S_{\mathfrak Q}(Y)=\left(\frac{1-\zeta}{\mathfrak Q}\right)_p^{-2d}.
 \tag{8}
\]
事实上，设 \(\sigma_u\eta=\eta^u\)。每个上素处的 \(Y\) 均约化为 \(-\zeta^d\,\sigma_{1-dp^{b-1}}(1-\eta)/\sigma_{1+dp^{b-1}}(1-\eta)\)。两自同构属于 \(\Gamma=\operatorname{Gal}(K_b/K)\)，自然性给 \(S_{\mathfrak Q}(\sigma_u v)=S_{\mathfrak Q}(v)^u\)。又 \(S_{\mathfrak Q}(-\zeta^d)=1\)，因为单个 \(\zeta^d\) 的符号阶至多 \(p\)，所有 \(s\) 个上素的值相同，且 \(p\mid s\)。取 \(p^{b-1}\) 次幂后改为一次符号，剩余域范数及 \(N_{K_b/K}(1-\eta)=1-\zeta\) 给 \(S_{\mathfrak Q}(1-\eta)^{p^{b-1}}=((1-\zeta)/\mathfrak Q)_p\)。这证明 (8)，也涵盖 \(q\) 在 \(K_b\) 不完全分裂的情形。

记 \(\mathcal N\) 为 \(K_b\) 中 \(\mathfrak n\) 的全部上素，\(\lambda_b\) 为唯一野素。\(\mathcal T\) 包含 \(K_b\) 中所有位于 \(T_{i,b}\) 之上、异于 \(\lambda_b\) 且不在 \(\mathcal N\) 的素。则

\[
 \left(\prod_{\mathfrak P\in\mathcal N}(Y,f)_{\mathfrak P,p^b}\right)
 \left(\prod_{r=1}^3\prod_{\mathfrak Q\mid\mathfrak j_r\mathcal O_K}
           S_{\mathfrak Q}(Y)^{v_{\mathfrak Q}(f)}\right)
 (Y,f)_{\lambda_b,p^b}
 \prod_{\mathfrak P\in\mathcal T}
       \left(\frac{f}{\mathfrak P}\right)_{p^b}^{-v_{\mathfrak P}(Y)}
 =1 .
 \tag{9}
\]
在 \(\mathcal N\) 中 \(Y\) 为单位时首项为原外商重数加权的剩余符号；有交素时照取完整 Hilbert 符号。对同一有理素在其他底素上出现的 \(Y\) 的非零赋值，式 (9) 最后一项仍予保留。证明是全局乘积公式：由 (H42)，\(f\) 的驯支撑恰为 \(\mathfrak n,\mathfrak j_1,\mathfrak j_2,\mathfrak j_3\) 的上素。由共轭，\(Y\) 的分子和分母的有理范数在除去 \(g_i\) 后均为 \(T_{i,b}\)。其余处两元为单位。野处的实际符号保留在 (9) 中。

若 \(\ell\ne p\) 整除 \(T_{i,b}\)，则 \(-A_i/B'_i\bmod\ell\) 必有精确阶 \(p^b\)。这里由互素性分子分母均非零，且 \(\Phi_{p^b}\) 在此剩余特征的根均是本原根。因此 \(\ell\equiv1\bmod p^b\)，且 \(\ell\nmid UVw\)。具体地，\(\ell\mid R_i\) 时 \(A_i\) 消失；\(\ell\mid R_r,\ r\ne i\) 时该比的阶为 \(p\)。若 \(\ell\mid t_i\)，则 \(v_\ell(L_i)=p v_\ell(a_i)\)，约去 \(g_i\) 后 \(B'_i\) 消失。若 \(\ell\mid t_r,\ r\ne i\)，或 \(\ell\mid w\)，则 \(\ell\mid S,\ \ell\nmid g_i a_i\)，该比为一。在 \(p\) 处，\(v_p(T_{i,b})=1\) 恰当 \(p\nmid A_i B'_i,\ A_i+B'_i=0\bmod p\)，其余为零；这是齐次圆分值的 LTE 公式。

固定 \(p,b\) 时还有
\[
 \gcd(N,T_{i,b})\mid
 \operatorname{num}\!\left|N_{\mathscr A}
       \Phi_{p^b}(-r_i,1-r_i)\right| \ne0 . \tag{10}
\]
右端取既约分子。特征零有序分支上的 \(-r_i/(1-r_i)\) 属于 \(L\)，而 \(L\) 在 \(\mathbb Q_p(\zeta)\) 上的完成不分歧，不含本原 \(p^b\) 次根。故 (10) 的范数非零。若 \(q^c\) 同除左端两数，\(g_i,S\) 为单位，利用齐次性及 (H17) 在模 \(q^c\) 的实际点求值，正如 (5) 即得整除。(9) 在指定 \(q\) 保留了高层未加权读数。野处和 \(\mathcal T\) 的符号以及原重数都参与同一乘积，尚需独立决定它们，才能从 (9) 推出指定外商的净符号。

<a id="overlap-angular-components"></a>

## 用有理数计算交素处的角分量

两种情形均取 \(n=p^b,\ d=p^{b-1},\ t=-a_i/L_i,\ I=[\text{第一情形}],\ g=(k_0-\kappa h)/\kappa^I\)。在完全分裂的 \(\ell\) 进素位记 \(\operatorname{ac}_\ell(x)=\ell^{-v_\ell(x)}x\bmod\ell\)。置 \(D(X)=\prod_{c=1}^{m}(X-\kappa_c)\)，其中 \(\kappa_c=2-\zeta^c-\zeta^{-c}\)；再置 \(F_0=N_{K^+/\mathbf Q}(k_0-\kappa h)\)。

设 \(\ell\ne p\) 整除 \(T_{i,b}\)。\(Y=(\eta-t)/(1-\eta t)\) 的零点位于满足 \(\eta\equiv t\bmod\ell\) 的唯一素位 \(\mathfrak P\)。取 \(u=v_\ell(\Phi_n(t))=v_\ell(T_{i,b})\)，记 \(\bar\kappa=2-t^d-t^{-d}\bmod\ell\)。则
\[
 A=\operatorname{ac}_\ell(Y)=-
 \frac{\Phi_n(t)/\ell^u}{(1-t^2)\Phi'_n(t)}\pmod\ell .
 \tag{11}
\]
事实上 \(\ell\nmid 1-t^2\)，在单根 \(\eta\) 处展开即得 \(\Phi_n(t)/(t-\eta)\equiv\Phi'_n(t)\)。若该素位同时位于指定的外商理想上，则 \(\bar\kappa=k_0/h\bmod\ell\)。置 \(e=v_\ell(N)\)。各共轭值 \(\kappa_c\bmod\ell\) 两两不同，所以 \(F_0\) 的其余 \(m-1\) 个因子均为单位，乘积模 \(\ell\) 为 \(h^{m-1}D'(\bar\kappa)\)。于是
\[
 G=\operatorname{ac}_\ell(g)=
 \frac{F_0/\ell^e}{\bar\kappa^I h^{m-1}D'(\bar\kappa)}\pmod\ell,\qquad
 (Y,g)_{\mathfrak P,n}\bmod\mathfrak P=
       (A^e/G^u)^{(\ell-1)/n}.                                      \tag{12}
\]
由剩余域取回 \(\mu_n\) 时将 \(\bar t\) 送至 \(\eta\)。因 \(n\) 为奇数，温和符号中的正负号在取剩余幂后消失。极点位于共轭素位 \(\overline{\mathfrak P}\)。复共轭同时将 \(Y\) 和 \(\mu_n\) 中的符号值取逆，固定 \(g\)，故两个素位的 Hilbert 符号相等，合计为 (12) 的平方。若 \(\bar\kappa\ne k_0/h\)，该对素位取 \(e=0,\ G=(k_0-\bar\kappa h)/\bar\kappa^I\)，这也包括 \(\ell\) 在另一实素位整除外商的情形。多条边共用一个素位时先乘各边的符号，再按素位计数。(11)–(12) 只用有理数除去 \(\ell\) 的原重数后所得的单位。[Weibel《K-book》§III.6.2 的温和符号](https://sites.math.rutgers.edu/~weibel/Kbook/Kbook.pdf)

<a id="periodic-outer-symbols"></a>

## 固定层上实际外商符号的共同周期

固定 \(B\ge2\)，取相容塔中的 \(b=B+j\)，置 \(Y_T(X)=(X-T)/(1-XT)\)。第二情形的野坐标取 \(J_i=1\)，其余坐标取 \(J_i=0\)。令 \(t_i'=-a_i/L_i,\ W_{i,b}=\eta_b^{J_i}Y_{t_i'}(\eta_b)\)。对 \(K_B\) 每个有限素位 \(v\)，包括野素位在内，均有
\[
 \prod_{w\mid v}(W_{i,b},g)_{w,p^b}^{p^j}
 =(\eta_B^{J_i}Y_{(t_i')^{p^j}}(\eta_B),g)_{v,p^B}.                \tag{13}
\]
将符号升至 \(p^j\) 次幂即取其在 \(p^B\) 次根上的作用。对每个完成域用局部范数投影公式，再将各范数相乘即得右端。这里 \(\eta_b\) 的范数是 \(\eta_B\)，对 \(X^{p^j}=\eta_B\) 的各根分别乘分子和分母即得右端分式。因而 (13) 也包括塔中发生分裂或惰性的各层。由 \(\Phi_{p^B}(X^{p^j})=\Phi_{p^{B+j}}(X)\)，新增有理素仍全部出自原来的 \(T_{i,b}\)。[Milne 的局部范数相容性及 Hilbert 互反律](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

取 \(j\ge B\)。野处归一化 \(v_p(p)=1\)，置 \(e_B=p^{B-1}(p-1)\)。费马等式给出 \(p\mid S\)。当 \(p\nmid a_i\) 时 \(t_i'\equiv1\bmod p\)。令 \(T=(t_i')^{p^j}\)，则 \(v_p(Y_T(\eta_B)+1)=j+v_p(t_i'-1)-1/e_B\)。第二情形的野坐标由 LTE 得 \(v_p(L_i)=p\,v_p(a_i)-1\)，故 \(v_p(t_i')<0\)，且 \(v_p(\eta_B Y_T(\eta_B)-1)=-p^jv_p(t_i')+1/e_B\)。两式深度都大于 \(B+1/(p-1)\)。用对数和指数即可取局部 \(p^B\) 次根，且 \(-1\) 本身是 \(p^B\) 次幂。这样每条 \(W_{i,b}\) 投影后的野符号都为一。

对 \(q\mid N\)，各 \(t_i'\) 均为 \(\mathbf F_q\) 中的单位。将它们的阶写成 \(p^{s_{iq}}m_{iq}\)，其中 \((p,m_{iq})=1\)。记 \(D\) 为所有 \(\operatorname{ord}_{m_{iq}}(p)\) 的最小公倍数，模数为一时按阶一计。若 \(j\ge\max_{i,q}s_{iq}\)，则 \(x_{iq,j}=(t_i')^{p^j}\bmod q\) 的阶与 \(p\) 互素，且只依赖 \(j\bmod D\)，所以 \(x_{iq,j}\ne\bar\eta_B^{\pm1}\)。给定 \(q^e\Vert N\)，遍历 \(K_B\) 中指定实素位上方的全部素位 \(v\)。每个素位投影后的外商贡献是唯一约化为下式的单位根
\[
 \left[\bar\eta_B^{J_i}
   \frac{\bar\eta_B-x_{iq,j}}{1-\bar\eta_B x_{iq,j}}\right]^
       {e(|k_v|-1)/p^B}\quad\text{于 } k_v^\times .                 \tag{14}
\]
若 \(q\equiv1\bmod p\)，则指定实素位在 \(K\) 中有两个互为共轭的上素；与 (12) 相同的两次取逆表明，两簇上素的乘积相等。若 \(q\equiv-1\bmod p\)，则在 \(K\) 中只有一个剩余次数为二的上素，将它在 \(K_B\) 中的所有上素各计一次，使用各自的完整剩余域大小。此时 (14) 已计入惰性贡献。若再取 \(b>\max_{q\mid N}v_p(q-1)\)，则每个 \(T_{i,b}\) 均与 \(N\) 在有理整数层互素。

对每条边及每个余类 \(j\bmod D\)，记 (14) 的乘积为 \(E_{i,j}\in\mu_{p^B}\)。在 \(q\mid R_i\) 处 \(t_i'\equiv0\)，在 \(q\mid R_s,\ s\ne i\) 处 \(t_i'\) 由 (8) 有阶 \(p\)，故 \((t_i')^{p^j}\equiv1\bmod q\)。如 (H56) 计入两个共轭底素后，该边的整个原支撑贡献为
\[
 O_i=\eta_B^{\,2(\log_p R_i+J_i\log_p V)/p}.                       \tag{15}
\]
因此，只要 \(O_iE_{i,j}\ne1\)，这一余类中每个充分大的 \(j\) 都有素数 \(\ell\mid T_{i,B+j}\)，使 \(g\) 在某个相应素位的 \(p^B\) 次剩余符号非平凡。由于 \(\operatorname{ord}_{\ell}(t_i')=p^{B+j}\)，同一条边在不同层得到的素数互异。特别地，只要某条边出现两个不同的 \(E_{i,j}\)，其中至少一个异于 \(O_i^{-1}\)。在 \(B=v_p(V-1)\) 处，(H56) 表明 \(\prod_i O_i\) 恰有阶 \(p\)。这些判据将每个假设整点的新增素符号*乘积*是否非平凡化为有限个固定层外商值的比较。仍须排除三条边的全部余类均满足 \(E_{i,j}=O_i^{-1}\) 的可能。


<a id="outer-logarithms-and-original-prime-towers"></a>

## 外商符号的对数与三条原圆分值序列的素因子

**定理。** 固定两种情形之一的任一假设整点，\(p\ge37\)，令 \(D\) 为 (14) 的周期。对这个整点存在可计算整数 \(d_{i,r}\ge0\) 和 \(b_0\)，其中 \(i\) 遍历三条边，\(r\in\mathbf Z/D\mathbf Z\)。对每个 \(b\ge b_0,\ b\equiv r\bmod D\)，都有有理素数 \(\ell\mid T_{i,b}\)，且 \(g\) 在其某个上素的 \(p^b\) 次剩余符号之阶至少为 \(p^{b-d_{i,r}}\)。三条边都使用 (6) 的原参数。按 (9) 原赋值加权的整份新增素乘积恰有阶 \(p^{b-d_{i,r}}\)。固定一条边，不同层所得的有理素数互异。

**单个外素上的相容提升。** 固定边 \(i\) 和 \(q\mid N\)，令 \(\tau\) 为 \(t_i'\bmod q\) 在 \(\mathbf F_q^\times\) 中阶与 \(p\) 互素的分量。记 \(m=\operatorname{ord}(\tau),\ H=\max_{i,q}s_{iq}\)，固定原层号 \(b\bmod D\) 的余类 \(r\)。在 \(L_0=\mathbf Q(\mu_m)\) 中选一颗 \(q\) 的上素，\(\tau\) 在该处唯一提升为 \(\mu_m\) 中的元，仍记为 \(\tau\)。置 \(L_n=L_0K_n\) 及
\[
 \xi_n=\tau^{p^{r-n}},\qquad
 G_n(X)=X^J\frac{X-\xi_n}{1-\xi_n X},\qquad A_n=G_n(\eta_n).
 \tag{16}
\]
新增素定理取 \(J=J_i\)，计算未经扭曲的外商符号则取 \(J=0\)。\(p^{r-n}\) 中的负指数按 \(p\) 模 \(m\) 的逆元解释，所以定义与 \(r\) 的代表无关。若 \(m=1,2\)，先约化为 \(Y_1=-1,\ Y_{-1}=1\)。每个 \(A_n\) 都是全局单位。事实上 \(m>1\) 时 \(\eta_n/\xi_n,\eta_n\xi_n\) 的阶 \(mp^n\) 含有两个不同素因子，因此 \(1-\eta_n/\xi_n,\ 1-\eta_n\xi_n\) 都是单位。由 \(\xi_{n+1}^p=\xi_n\) 并对 \(X^p=\eta_n\) 的根相乘，得 \(N_{L_{n+1}/L_n}A_{n+1}=A_n\)。

对指定实素位在 \(K\) 中的**每个**上素 \(\mathfrak Q\)，所选 \(L_0\) 素位确定 \(L_1\) 中的一颗上素 \(P\)。因 \(m\mid q-1\)，\(q\) 在 \(L_0\) 完全分裂，故 \(L_1,K\) 在这对素位的完成域相同；第 \(n\) 层在 \(P,\mathfrak Q\) 上方的素位也逐个对应且完成域相同。记 \(\eta_n^{a_{P,n}}\) 为 \(A_n\) 在这些上素的 \(p^n\) 次剩余符号乘积，此处各素位暂按重数一。范数相容性和 (13) 给出唯一的 \(a_P\in\mathbf Z_p\)，对每个 \(n\) 有 \(a_P\equiv a_{P,n}\bmod p^n\)。当 \(n=b-H\ge1\) 时，原外商符号从第 \(b\) 层投下所用的参数满足 \((t_i')^{p^H}\bmod q=\xi_n\bmod P\)。因此在这个底素处，计入 \(q\) 的重数之前，原符号的指数模 \(p^{b-H}\) 正是 \(a_P\)。固定损失 \(H\) 位，即可同时除去各 \(q\) 的 \(p\) 部分。

**将 \(P\) 的主理想幂转为野处的迹。** 在模 \(p^3\mathcal O_{L_1}\) 的射线类群中给 \(P\) 取一个正的消去指数 \(h_P\)，使 \(P^{h_P}=(\beta)\)，且 \(\beta\equiv1\bmod p^3\mathcal O_{L_1}\)。这两个选择在全塔中固定。对 \(z=\zeta_p\) 定义代数数
\[
 B_J(z,\xi)=J+\frac{z(1-\xi^2)}{(z-\xi)(1-\xi z)} .
\]
\(\xi=\pm1\) 时取 \(B_J=J\)。对所有嵌入 \(\iota:L_1\hookrightarrow\overline{\mathbf Q}_p\) 求和，有
\[
 a_P=\frac{1}{p h_P}\sum_{\iota}
    \iota\!\left(B_J(\zeta,\xi_1)\right)\log_p\!\left(\iota\beta\right).
 \tag{17}
\]

事实上，对 \((A_n,\beta)\) 用全局互反律，温和支撑仅在 \(P\) 上方。该处全塔不分歧，符号乘积为 \(\eta_n^{h_P a_{P,n}}\)。在每个野处，令 \(F\) 为 \(L_0\) 的不分歧完成域，工作于 \(F_n=F(\eta_n)\)。有 \(XG_n'(X)/G_n(X)=B_J(X,\xi_n)\)。在 \(X\) 接近一的坐标中，\(G_n\) 的 Coleman 范数等于对系数施算术 Frobenius，因为对 \(Y^p=X\) 的根相乘正是把 \(\xi_n\) 换为 \(\xi_n^p\)。所以 Coleman 附录 I 命题 14 中任意阶的范数假设均满足。用其坐标 \(1-X\) 时，因 \(1-\eta_n\mid1-\beta\)，且 \(\mathcal O_{F_n}=\mathcal O_F[1-\eta_n]\)，可取 \(T\mathcal O_F[[T]]\) 中的级数在 \(T=1-\eta_n\) 处表示 \(1-\beta\)。在本文算术 Frobenius 的约定下，野处 \((A_n,\beta)_{p^n}\) 的指数是
\[
 -p^{-n}\operatorname{Tr}_{F_n/\mathbf Q_p}
                  \left(\log_p\beta\, B_J(\eta_n,\xi_n)\right)\pmod {p^n}.
\]
其负号可在 \(G_n(X)=X\) 时校验，有理局部单位对单位根按逆元作用。对恒等式 \(\prod_{\omega^{p^{n-1}}=1}G_n(\omega X)=G_1(X^{p^{n-1}})\) 取对数导数，得
\(\operatorname{Tr}_{F_n/F_1}B_J(\eta_n,\xi_n)=p^{n-1}B_J(\zeta,\xi_1)\)。
所有野指数之和的负值等于 \(P\) 上方的温和指数，野处取迹后再相加恰给出 (17) 的全部嵌入。先对所有 \(n\) 在 \(\mathbf Z_p\) 中取逆极限，再在 \(\mathbf Q_p\) 中除以 \(h_P\)，故也允许 \(p\mid h_P\)。[Coleman，附录 I 命题 14，第 396 页，不分歧底域设于第 374 页](https://www.numdam.org/item/BSMF_1981__109__373_0.pdf#page=25)

**指定外商本身的判别。** \(P\) 在 \(L_1/\mathbf Q\) 中的分解群固定 \(\xi_1\)。若 \(q\equiv1\bmod p\)，分解群平凡；若 \(q\equiv-1\bmod p\)，其非平凡元将 \(\zeta\) 送至 \(\zeta^{-1}\)。由 \(B_J(z^{-1},\xi)=B_J(z,\xi)\)，每个分解群陪集上的系数相等，可将其对数合成 \(\prod_{\sigma\in D(P)}\sigma\beta\) 的一个共轭之对数。不同陪集对应的理想分别是不同共轭素的正次幂，支撑互不相交。这些数都是 \(p\) 进单位，故其对数在 \(\mathbf Q\) 上线性无关。任一有理线性关系清分母后，都给出对数为零的代数 \(p\) 进单位，因而是单位根，在每个素位的赋值均为零。由 Brumer 定理，这些对数在 \(\overline{\mathbf Q}\) 上仍线性无关。\(J=0\) 时 (17) 的系数非零当且仅当 \(\xi_1\ne\pm1\)。\(J=1\) 时系数总是非零；若 \(\xi_1\ne\pm1\) 而系数为零，则 \(2=\xi_1(\zeta+\zeta^{-1})\)，取复绝对值即矛盾。[Brumer《On the units of algebraic number fields》，定理 1](https://doi.org/10.1112/S0025579300003703)

当 \(q\equiv1\bmod p\) 时，(14) 的共轭关系表明**两个**底素的总读数相等；当 \(q\equiv-1\bmod p\) 时，次数为二的底素只计一次。两种情形均乘原来的 \(v_q(N)\)。不同有理素数 \(q\) 对应的对数空间也由各自的支撑及 Brumer 定理线性无关。因此，对一条未经扭曲的边，若每个 \(q\) 均有 \(\tau=\pm1\)，则其整份实际外商符号的阶至多为 \(p^H\)。若至少一个 \(q\) 有 \(\tau\ne\pm1\)，则对每个余类 \(r\)，在所有充分大的 \(b\equiv r\) 上，这个阶等于 \(p^{b-c_{i,r}}\)，其中 \(c_{i,r}\) 是按 (17) 计算的非零指数和的赋值。对单个满足条件的 \(q\) 及其全部上素，按原重数相乘，也有同样的结论。

**原圆分值新增支撑上的检测。** 现取 \(J=J_i\)。置 \(E_{i,r}=\sum_{q\mid N}v_q(N)\sum_{\mathfrak Q}a_P\) 以及
\[
 L_{i,r}=\frac{2}{p}\log_p(R_i V^{J_i})+E_{i,r},\qquad
 d_{i,r}=v_p(L_{i,r}).                                               \tag{18}
\]
\(E_{i,r}\) 中所有对数均来自仅在 \(N\) 上有素因子的代数数。整数 \(R_iV^{J_i}>1\) 与 \(pN\) 互素，其主理想在 \(pN\) 之外有素因子，因此其对数与从前述对数中选出的有理基线性无关。由 Brumer 得 \(L_{i,r}\ne0\)。更一般地，任取三条边的余类 \(r_i\)，所得三个 \(L_{i,r_i}\) 在 \(\overline{\mathbf Q}\) 上线性无关。事实上 \(R_i>1\) 两两互素，(18) 中这三个对数的系数矩阵除去公因子 \(2/p\) 后是 \(I+(J_i)_i(1,1,1)\)，行列式为 \(1+\sum_i J_i\)。

取 \(B_0=\max(2,1+\max_{i,r}d_{i,r})\)，则可用有限阈值
\[
 b_0=\max\left(2B_0,\ B_0+H,\ 1+\max_{q\mid N}v_p(q-1)\right).
\]
对给定整点，这些整数都可计算。分解有关整数，计算各个有限域中的阶，再以递增的 \(p\) 进精度计算 (18)，直至每个非零线性型出现首个非零位。射线主生成元可由射线类群运算求得，也可对逐次幂理想枚举满足所述同余的生成元。若 \(b\ge b_0\)，则在 (13) 投到 \(B_0\) 后野项为一，外项指数为 \(E_{i,r}\)，原项由 (15) 给出，而且 \(N\) 与 \(T_{i,b}\) 互素。因此 \(\mu_{p^b}\) 中新增素乘积的指数模 \(p^{B_0}\) 等于 \(-L_{i,r}\)，其赋值恰为 \(d_{i,r}\)。每个有贡献的局部因子均为 \(g\) 的剩余符号按 \(Y_{i,b}\) 实际赋值所取的幂，故至少一颗素的剩余符号之阶不小于总积之阶。由 (6) 的本原阶条件，不同层的素数互异。要推出全局矛盾，还需对这些实际新增素的符号给出与上述阶增长冲突的限制。


<a id="normalized-parameter-at-new-primes"></a>

## 同一圆分值序列新增素上的归一化参数

保留上一定理的两种情形及三条原序列。取 \(z=h/k_0,\ k_0=w^3\)，令
\[
 G=1-\kappa z=(k_0-\kappa h)/k_0,\qquad
 L^\flat_{i,r}=L_{i,r}-\frac{3J_i(p-1)}p\log_p(w),\qquad
 d^\flat_{i,r}=v_p(L^\flat_{i,r}),                                  \tag{19}
\]
使用满足 \(\log_p(p)=0\) 的岩泽对数。则 \(d^\flat_{i,r}\) 有限。对每个充分大的 \(b\equiv r\bmod D\)，第二参数取 \(G\) 的新增素乘积恰有阶 \(p^{b-d^\flat_{i,r}}\)。存在 \(\ell\mid T_{i,b}\) 的一个上素，使 \(G\) 的 \(p^b\) 次剩余符号之阶至少为 \(p^{b-d^\flat_{i,r}}\)。检测 \(g\) 与检测 \(G\) 的素数可以不同。

由 \(G/g=\kappa^I/k_0\)，在 \(V,N\) 的指定素位，赋值均保持原值。若 \(l\mid w,\ l\ne p\)，则 \(l\nmid Ua_1a_2a_3N\)。事实上若 \(l\mid t_s\)，则 \(v_l(L_s)=p\,v_l(t_s)>v_l(a_s)=v_l(t_s)\)，从而 \(v_l(S)=v_l(U)\)；若 \(l\mid R_s\)，则 \(L_s,S\) 均为单位。又由 (H16) 知 \((N,w)=1\)。所以 \(t_i'=-a_i/L_i\equiv1\bmod l\)，每个 \(l\) 上素都有 \(Y_{i,b}\equiv-1\)。同时 \(h,\kappa\) 为单位，故 \(v(G)=-3v_l(w)\)。未扭曲边在 \(l\) 处贡献一。对 \(W_{i,b}\) 则须在 \(l\) 的**全部**上素计入 \(\eta_b^{J_i}\)。置 \(f_l=\operatorname{ord}_{p^b}(l)\)，上素共有 \(\varphi(p^b)/f_l\) 颗，其中 \(\eta_b\) 按重数一的总指数为
\[
 \frac{\varphi(p^b)}{f_l}\frac{l^{f_l}-1}{p^b}
      \equiv\frac{p-1}{p}\log_p l\pmod {p^b}.                        \tag{20}
\]
因 \(v_p(l^{f_l}-1)\ge b\)，在除以 \(p^b\) 前把 \(l^{f_l}-1\) 换为 \(f_l\log_p l\) 的误差是 \(p^{2b}\) 的倍数。此式也适用于 \(l=2\)。乘 \(-3J_i v_l(w)\) 后求和，即得 (19) 的修正项。

在 \(p\) 处，即使 \(G\) 的赋值非零，(13) 的范数投影仍适用。若 \(b=B+j,\ j\ge B\)，此前已证**扭曲后**的第一参数在第 \(B\) 层是局部 \(p^B\) 次幂。因而对未扭边，\(J_i=0\) 时投影野符号为一，\(J_i=1\) 时等于 \((\eta_B^{-1},G)_{\lambda_B,p^B}\)。具体地，它在 \(\mu_{p^B}\) 中的指数是
\[
 \frac{J_i}{p}\log_p N_{K/\mathbf Q}G
 =\frac{J_i}{p}\{2\log_p(VN)-3(p-1)\log_p w\}\pmod {p^B}.           \tag{21}
\]
这里 \(K_B\) 的野素唯一，\(N_{K_B/\mathbf Q}G=(N_{K/\mathbf Q}G)^{p^{B-1}}\)，且
\(N_{K/\mathbf Q}G=((p/\delta)VN)^2/w^{3(p-1)}\) 在第二情形为 \(p\) 进单位。算术 Frobenius 约定下，有理局部单位对单位根按逆元作用，素元 \(p\) 对单位根作用平凡。第二情形由 (H49) 及费马小定理知 \(N_{K/\mathbf Q}G\equiv1\bmod p\)。令 \(u=N_{K_B/\mathbf Q}G\)，则 \(v_p(u-1)\ge B\)，且 \(1-u^{-1}\equiv\log_p u\bmod p^{2B}\)。在 \(\eta_B^{-1}\) 的 \(p^B\) 次根上应用该式，便得 (21) 的正号。指定外商上常数 \(\eta_B\) 的总指数由 (H56) 为 \(2\log_p N/p\)，故扭曲和未扭的两种算法给出同一 (19)。

\(w\) 的对数所用的素因子都在三个 \(R_i\) 的支撑之外。由于 \(R_i>1\) 两两互素且分别与 \(Nw\) 互素，(18) 的 Brumer 论证仍保留三个 \(\log_p R_i\) 的满秩系数矩阵，故 \(L^\flat_{i,r}\ne0\)。将 (18) 后阈值中的 \(d\) 换成 \(d^\flat\) 即可；(6) 已排除新增温和素整除 \(w\)。在满足 \(\eta_b\equiv t_i'\) 的检测素位上，所测值具体是 \(1-(2-(t_i')^{p^{b-1}}-(t_i')^{-p^{b-1}})z\bmod\ell\)。由此得到归一化参数的高阶剩余符号。要与 (19) 导出矛盾，还须利用 (6) 的真实素因子满足的算术条件排除这种阶增长。


<a id="quadratic-parity-across-original-edges"></a>

## 不同原边之间的二次互反

对两种情形中的任一假设整点，记 \(x_i=-a_i/L_i=\delta_iR_i/t_i^{p-1}>0\)，\(D_i=\delta_iR_i\)，\(\epsilon_i=1-J_i\)，奇正数 \(m\) 的 \(e(m)=(m-1)/2\bmod2\)，以及 \(M_{i,b}=T_{i,b}/p^{\epsilon_i}\)。三个 \(D_i\) 均为奇正数且两两互素。对 \(b\ge2\)，由 (6) 得 \(v_p(T_{i,b})=\epsilon_i\)，其余素因子处 \(x_i\) 的阶恰为 \(p^b\)，故 \(M_{i,b}\equiv1\bmod p^b\)。对 \(i\ne j\) 有 Jacobi 符号公式
\[
 \left(\frac{D_j}{M_{i,b}}\right)=
 (-1)^{e(M_{i,b})[e(R_j)+J_j e(p)]+J_i e(p)e(R_j)}.               \tag{22}
\]
它检测 \(x_j\) 的平方类。对 \(q\mid R_j\)，(8) 给出 \(x_i\bmod q\) 的阶恰为 \(p\)，于是 \(\Phi_{p^b}(x_i)\equiv p\bmod q\)。齐次化时补回的分母是单位，其指数 \(\varphi(p^b)\) 为偶数。因此 \((M_{i,b}/R_j)=(p/R_j)^{1-\epsilon_i}\)。由二次互反律及 \(R_j\equiv M_{i,b}\equiv1\bmod p\) 得 (22)。右端与 \(b\) 无关。事实上，将 \(x_i\) 写成互素正数的比，若其中一数为偶数，则齐次圆分值模四为一；若两数均奇，当 \(x_i\equiv1\bmod4\) 时该值模四为 \(p\)，当 \(x_i\equiv-1\bmod4\) 时为一。这直接来自步长 \(p^{b-1}\) 为奇数的几何级数。

二次互反还给出偶坐标已有条件的一个短证。若 \(q\mid R_j\)，则 \(x_i\) 有奇阶 \(p\)，故 \((D_i/q)=1\)。若 \(p\mid D_j\)，此时 \(i\) 为非野坐标，\((D_i/p)=(R_i/p)=1\)。所以 \((D_i/D_j)=(D_j/D_i)=1\)，从而任意不同的 \(i,j\) 满足 \(e(D_i)e(D_j)=0\)。记唯一偶坐标为 \(a_E\)，由其余两奇坐标的奇次幂和分解得 \(v_2(L_E)=p\,v_2(a_E)\)，故 \(v_2(S)=v_2(a_E)\)。若 \(v_2(S)=1\)，两个奇坐标的 \(x_i=-a_i/(S-a_i)\) 均为 \(-1\bmod4\)，对应的 \(t_i\) 也均为奇数。这会使两个 \(D_i\) 都为 \(3\bmod4\)，与上式冲突。故 \(4\mid S\) 且 \(4\mid a_E\)。两种情形在 \(p\ge11\) 时均有 \(4\mid a_E\)，已由本项目的同时二下降给出。[已有证明第 3 节](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

在余下分支中，两个奇坐标均有 \(x_i\equiv1\bmod4\)，故这两个 \(e(D_i)=0\)。\(x_E\) 的既约分子为奇数、分母为偶数。代入齐次圆分值模四的计算，即得
\[
 e(M_{i,b})=
 \begin{cases}
  J_i e(p), &i\ne E,\\
  (1-J_i)e(p), &i=E.
 \end{cases}
 \qquad
 \left(\frac{D_j}{M_{i,b}}\right)=1\quad(i\ne j).                   \tag{23}
\]
后一式用 \(J_iJ_j=0\) 将 (22) 的指数化为 \((e(M_{i,b})+J_i e(p))e(D_j)\) 即得。特别地，若 \(p\equiv3\bmod4\)，第一情形的每个 \(T_{E,b}\) 都有奇重数的素因子 \(\ell\equiv3\bmod4\)。第二情形若偶坐标和野坐标不同，则对应的两边各有此类素；若两者重合，则所有 \(M_{i,b}\equiv1\bmod4\)。这里从除去 \(p\) 的 \(M_{i,b}\) 中取素。跨边 Jacobi 符号为正仅规定非平方项的总重数为偶数，尚不能指定一颗与另一塔互异的素，也不能将二次检验的素与 (18)–(19) 检测 \(g\) 或 \(G\) 的素等同。


<a id="higher-fermat-errors-at-the-original-primes"></a>

## 原边素因子与高层费马误差

在两种情形中固定一个假设本原整数点及 (6) 的原数列 \(T_{i,b}\)，\(p\ge37\)。记 \(E_r=\sum_{s=1}^3a_s^{p^r}\)。对 \(\{s,j,k\}=\{1,2,3\}\) 记 \(H_{s,r}=L_s^{p^r}-a_j^{p^r}-a_k^{p^r}\)，其中 \(L_s=a_j+a_k\)。原费马等式给出 \(E_1=0\)。选取符号使 \(a_1,a_2,-a_3>0\)，则 \((-a_3)^p=a_1^p+a_2^p\)，严格凸性给出 \(r\ge2\) 时 \(E_r<0\)。各 \(H_{s,r}\) 对 \(r\ge1\) 均非零，因为对两个非零实数与大于一的奇幂，幂和等于和的幂只能发生在两数之和为零时，而 \(L_s\ne0\)。

对每个固定整数 \(C\ge0\) 和每条边 \(i\)，有
\[
 \log\gcd\!\left(T_{i,b},
       \prod_{r=2}^{b+C}|E_r|\,
       \prod_{s=1}^3\prod_{r=1}^{b+C}|H_{s,r}|\right)=o(p^b)
       \qquad(b\longrightarrow\infty).                                \tag{24}
\]
对 \(r\ge b\) 还有精确同余 \(E_r\equiv-H_{i,r}\pmod {T_{i,b}}\)。事实上，齐次多项式 \(\Phi_{p^b}(X,Y)\) 整除 \(X^{p^r}-Y^{p^r}\)。在 (6) 的 \((-A_i,B'_i)\) 处求值并乘回 \(g_i^{p^r}\) 即得。该同余保留野素和全部重数，因此两边与 \(T_{i,b}\) 所取的最小赋值逐素相等。

**(24) 的证明。** 记 \(u=x_i=-a_i/L_i\)。从各 \(R_s\) 选一颗素数 \(q_s\)。三颗素两两不同，均为温和素。在 \(q_s\) 处，三个坐标仅 \(a_s\) 的赋值为正，各 \(L_j=t_j^p/\delta_j\) 都是单位，三条边的比值也仅 \(x_s\) 有非零赋值。各行以 \(v_{q_s}(a_s)>0\) 为单位。取 \(y=a_1/a_3,\ z=a_2/a_3\)，则 \(y,z,u\) 的赋值列分别为 \(e_1-e_3,e_2-e_3,e_i\)，其中 \(e_s\) 为标准基。因此三数乘法独立。处理 \(H_{s,r}\) 时取 \(y=a_j/L_s,\ z=a_k/L_s\)。此时赋值列为 \(e_j,e_k,e_i\)。若 \(i=j\) 或 \(k\)，唯一待排的关系将迫使 \(L_i/L_s\) 的某个非零次幂为单位根。写三坐标为 \(a,b,-h\)，其中 \(0<a,b<h\)；三个 \(|L_s|\) 是 \(h-b,h-a,a+b\)，本原性及费马等式给出 \(a\ne b\) 及 \(h<a+b\)，故三数互异。由此这三元组也都乘法独立。

固定整数位移 \(d\)，写 \(r=b+d\)、\(n=p^{\min(b,r)}\)、\(m=p^{r-\min(b,r)}\)、\(k=p^{b-\min(b,r)}\)。在 \((y^n,z^n,u^n)\) 处，对 \(E_r\) 使用多项式 \(1+Y^m+Z^m\)，对 \(H_{s,r}\) 使用 \(1-Y^m-Z^m\)。两者各与 \(U^k-1\) 互素，并且在原点不消失。Levin 定理给出广义对数公因子上界 \(\epsilon n\max(h(y),h(z),h(u))\)，例外落在有限个真代数子群的平移中。由乘法独立性，每个平移至多含该三元组的一个幂点。对每颗 \(\ell\ne p,\ \ell\mid T_{i,b}\)，由 (6) 知还原整数值所需的分母均为单位，且 \(v_\ell(u^{nk}-1)\ge v_\ell(T_{i,b})\)。故该素对广义公因子的贡献至少为所求最小赋值乘以 \(\log\ell\)。(6) 还给出可能的野素贡献不超过 \(\log p\)。这就证明了固定 \(d\) 的小 \(o\) 界。[Levin，*Inventiones Mathematicae* 215 (2019)](https://doi.org/10.1007/s00222-018-0831-z) · [Xiao 定理 1.1 载有准确陈述](https://arxiv.org/pdf/2110.01751#page=1)

固定 \(K>0\)，由整数本身的大小，\(r\le b-K\) 的所有项的对数和是 \(O_{\mathbf a,p}(p^{b-K})\)。其余 \(K+C\) 个下标使用各自的固定位移界，并用 \(\gcd(M,AB)\mid\gcd(M,A)\gcd(M,B)\)。除以 \(p^b\) 后先令 \(b\) 趋于无穷，再令 \(K\) 趋于无穷，即得 (24)。这里的整数公因子逐素取两个重数的较小者。恒等式 \(E_1=0\) 本身并未给出任何非零高层误差与原圆分值的正比例对数公因子。

<a id="persistent-binomial-defects"></a>

## 连续二项误差的公共因子

设 \(p\ge5\) 为素数，\(k=\lfloor(p+1)/6\rfloor\)。若 \(p\equiv5\bmod6\)，令 \(m=1\)；若 \(p\equiv1\bmod6\)，令 \(m=2\)。定义
\[
 D_r(X,Y)=(X+Y)^{p^r}-X^{p^r}-Y^{p^r},\qquad
 B(X,Y)=XY(X+Y)(X^2+XY+Y^2)^m.
\]
在 \(\mathbf Q[X,Y]\) 上，\(D_1,\ldots,D_k\) 的最大公因子为 \(B\)，容许相差非零常数。在 \(\mathbf Z[X,Y]\) 上，\(pB\) 整除每个 \(D_r,\ r\ge1\)。

**证明。** 在射影直线 \(X+Y+Z=0\) 上考虑环境射影平面的逐坐标 \(p\) 次幂映射 \([p]\)。\(D_1\) 的零点恰是像仍落在直线上的点。三个具有零坐标的点是 \(D_1\) 的单零点，也都是每个 \(D_r\) 的零点。在 \(X+Y\ne0\) 的图上记 \(x=X/(X+Y)\)。因 \(p\) 与六互素，\(x=(1\pm\sqrt{-3})/2\) 是共同零点。对 \(x^p+(1-x)^p-1\) 作一阶求导，可知当 \(p\equiv5\bmod6\) 时两点均为单根。当 \(p\equiv1\bmod6\) 时一阶导数为零，而二阶导数在两点处等于 \(p(p-1)(x^{p-2}+(1-x)^{p-2})=p(p-1)\ne0\)。此时对每个 \(D_r\) 作同样的一阶求导，可得两点的重数均至少为二。

\(D_1=0\) 的其余不同点至多 \(p-3-2m=6(k-1)\) 个。坐标置换在这些点上的轨道大小均为六。换位的不动点或有两坐标相等，或有一个零坐标；非零坐标相等时的点 \((1:1:-2)\) 及其置换均不满足这条 \(p\) 次方程。三循环在此直线上的两个射影特征点正是上述两点。若 \(P\) 是 \(D_1,\ldots,D_k\) 的共同零点，则 \(P,[p]P,\ldots,[p]^{k-1}P\) 都落在单步零集中。若其中一个点有零坐标，\(P\) 也有；若其中一个点的各坐标比均为单位根，\(P\) 也有此性质。否则必有两个点在同一置换轨道。其指标记为 \(j<l\)，则 \([p]^{l-j}([p]^jP)=\sigma([p]^jP)\)。迭代到置换 \(\sigma\) 的阶，就迫使 \(P\) 的各坐标比为单位根。在复嵌入下，非零三坐标具有此性质且和为零，就有 \(|x|=|1-x|=1\)，故 \(x=(1\pm\sqrt{-3})/2\)。这已给出全部共同零点及其重数。又因 \(D_r\equiv0\bmod p\) 且 \(B\) 本原，由高斯引理得所述整系数整除。

存在只依赖 \(p\) 的可计算正整数 \(C_p\)，使每对满足 \(B(A,B')\ne0\) 的互素整数 \(A,B'\) 均有
\[
 p|B(A,B')|\ \mid\ \gcd_{r\ge1}|D_r(A,B')|\
 \mid\ \gcd_{1\le r\le k}|D_r(A,B')|\
 \mid\ p C_p |B(A,B')|.                                               \tag{25}
\]
事实上，齐次式 \(Q_r=D_r/(pB)\)，\(1\le r\le k\)，在射影直线上无公共零点。在两张仿射图上分别对非齐次式求出等于一的有理多项式 Bézout 恒等式，清去分母，取所得两个正整数的最小公倍数。对每颗素数，\(A,B'\) 至少一个是单位，在对应图上求值就得到保留重数的末项整除。

对假设整数点取 \(A=a_1^p,\ B'=a_2^p,\ A+B'=-a_3^p\)，则严格有 \(E_{r+1}=-D_r(A,B')\)。所以 (25) 的固定因子是 \(p|a_1a_2a_3|^p (A^2+AB'+B'^2)^m\)。对任一 \(q\mid a_i\) 及每个 \(b\ge2\)，
\[
 v_q(E_b)=p\,v_q(a_i)+(b-1)\mathbf1_{q=p}.                            \tag{26}
\]
由 \(a_j^p+a_k^p=-a_i^p\)，对奇数指数 \(p^{b-1}\) 用 LTE，得到 \(a_j^{p^b}+a_k^{p^b}\) 的赋值恰为右端；\(q=2\) 亦然。它严格小于 \(v_q(a_i^{p^b})\)。

更一般地，设 \(b\ge1\)，\(\ell^e\) 同时整除 \(E_b,\ldots,E_{b+k}\)，且 \(\ell\nmid a_1a_2a_3\)。取 \(X=a_1^{p^b},Y=a_2^{p^b},Z=a_3^{p^b}\)，则 \(Z\equiv-X-Y\bmod\ell^e\)，故 \(\ell^e\) 整除每个 \(D_r(X,Y)\)，\(1\le r\le k\)。因 \(X,Y,X+Y\) 均为 \(\ell\) 处单位，得到
\[
 e\le v_\ell(p C_p)+m\,v_\ell(X^2+XY+Y^2).
\]
特别地，在 \(3pC_pa_1a_2a_3\) 的素支撑以外，这样的素数上 \(X/Y\) 模 \(\ell\) 的阶恰为三，且 \((a_1/a_2)^{3p^b}\equiv1\bmod\ell^{\lceil e/m\rceil}\)。这个界控制连续窗口的共同素支撑；原费马方程本身只给出 \(E_1=0\)。


<a id="fixed-laurent-tests-on-the-five-invariants"></a>

## 五个原比值的固定 Laurent 多项式与精确公重数

沿用 (24) 的整数点、指数范围 \(p\ge37\) 和三条原边。置
\[
 \mathbf v=(a_1/a_3,a_2/a_3,x_1,x_2,x_3),\qquad
 \mathcal R=\mathbf Q[Y_1^{\pm1},Y_2^{\pm1},U_1^{\pm1},U_2^{\pm1},U_3^{\pm1}].
\]
对 \(\mathcal R\) 中的 \(F\ne0\) 及 \(j\ge0\)，记 \(\lambda_{i,j}=\operatorname{ord}_{\Phi_{p^j}(U_i)}F\)，约定 \(\Phi_1(U)=U-1\)。这组非负整数是各不可约因子在 Laurent 环中的重数，只有有限项非零。对 \(z\in\mathbf Q^\times\)，以 \(\nu(z)\) 表示最简分子的绝对值。对固定整数 \(C\ge0\) 定义
\[
 P_b(F)=\prod_{\substack{1\le r\le b+C\\F(\mathbf v^{p^r})\ne0}}
          \nu(F(\mathbf v^{p^r})),\qquad
 k_i(F,C)=(C+1)\lambda_{i,0}+\sum_{j\ge1}\lambda_{i,j}.
\]
向量按坐标取幂。对每个固定整数 \(m\ge1\)，有
\[
 \log\gcd(T_{i,b}^{\,m},P_b(F))
       =\min\{m,k_i(F,C)\}\log T_{i,b}+o(p^b).                         \tag{27}
\]
特别地，除以 \(\log T_{i,b}\) 后的极限等于式中的整数。令 \(b\) 趋于无穷时，整数点以及 \(F,C,m,i\) 均固定。

**乘法独立性。** 五个数在模单位根意义下的乘法关系可写成 \(\prod_s a_s^{d_s}x_s^{e_s}=\pm1\)，其中 \(\sum_s d_s=0\)。在 \(R_s\) 的一颗素因子处取赋值得 \(d_s+e_s=0\)，故 \(\prod_s L_s^{d_s}=\pm1\)。因 \(t_s\mid a_s\)，三个整数 \(|L_s|=|t_s|^p/\delta_s\) 两两互素；由 (24) 的证明知三者互异，其中至少两个大于一。对每个大于一的 \(|L_s|\) 取一颗素因子即可得 \(d_s=0\)，余下的指标由 \(\sum_s d_s=0\) 处理。因此所有指数均为零。由此 \(\mathbf v\) 的各不同单项式值的绝对值互异。对非零 \(F\)，在 \(F(\mathbf v^{p^r})\) 中，底数绝对值最大的一项对充分大的 \(r\) 主导全和，容许负指数和带符号系数。因此 \(P_b\) 只略去有限个零值。

**圆分因子的赋值。** 写 \(F=F_0\prod_{j\ge0}\Phi_{p^j}(U_i)^{\lambda_{i,j}}\)。取固定有限素集，包含 \(p\)、五个底数的全部分子及分母素因子以及 \(F,F_0\) 的系数分母素因子。对充分大的 \(b\)，每个温和素 \(\ell\mid T_{i,b}\) 均在该集以外，因为 \(\ell\equiv1\bmod p^b\)。这些素处以下各 Laurent 值均整。记 \(t=v_\ell(T_{i,b})\)。由 (6) 知 \(x_i\) 模 \(\ell\) 恰为 \(p^b\) 阶，分解 \(X^{p^b}-1\) 并用 \(x_i\) 的分母可逆，就有 \(v_\ell(x_i^{p^b}-1)=t\)。对 \(r\ge b\)，LTE 给出 \(v_\ell(x_i^{p^r}-1)=t\)；此时其余各 \(\Phi_{p^j}(x_i^{p^r})\)，\(j\ge1\)，均模 \(\ell\) 等于 \(p\)，是单位。对 \(r<b\)，只有 \(j=b-r\) 的因子有贡献，由 \(\Phi_{p^{b-r}}(x_i^{p^r})=\Phi_{p^b}(x_i)\) 知其赋值为 \(t\)；其余均由模 \(\ell\) 的精确阶知为单位。对充分大的 \(b\)，每个有贡献的层都超过所有被略去的零值层。于是每颗这样的 \(\ell\) 上，全部圆分因子的累计赋值恰为 \(k_i(F,C)t\)。

**其余因子。** 固定一个位移 \(r=b+d\)，置 \(n=p^{\min(r,b)}\)、\(h=p^{r-\min(r,b)}\)。在 \(\mathbf v^n\) 处比较 \(F_0(\mathbf X^h)\) 与 \(P(U_i)\)，其中 \(d\ge0\) 时取 \(P(U_i)=U_i-1\)，否则取 \(P(U_i)=\Phi_{p^{-d}}(U_i)\)。当 \(d<0\) 时 \(h=1\)，由 \(F\) 的分解知两式互素。当 \(d\ge0\) 时令 \(U_i=1\)，其余变量各自取 \(h\) 次幂给出单射，所得 Laurent 多项式仍非零。乘上单项式清去 Laurent 分母即得普通互素多项式，且 \(P\) 的常数项非零。若前一个多项式为常数，直接得有界公因子；否则如 (24) 应用五维 Levin 定理。由刚证的独立性，每个例外平移至多含循环群的一个幂点。对温和的 \(\ell\mid T_{i,b}\)，清分母的单项式在 \(\ell\) 处为单位，并且取 \(u_i'=x_i^n\) 时 \(v_\ell(P(u_i'))=t\)。因此对每一固定位移，各这样的素的 \(\min(t,v_\ell(F_0(\mathbf v^{p^r})))\log\ell\) 之和为 \(o(p^b)\)。将 \(t\) 换成 \(mt\) 至多损失常数因子 \(m\)。所有 \(r\le b-K\) 项的分子对数之和是 \(O_{F,\mathbf v,p}(p^{b-K})\)，因为固定 Laurent 多项式的值具有 \(O(p^r)\) 的高度。依 (24) 先令 \(b\to\infty\)，后令 \(K\to\infty\)，得 \(F_0\) 在累计公因子中的截断贡献为 \(o(p^b)\)。在野素 \(p\) 处即使最简分子分母发生约分，由 (6) 知公因子贡献也至多为 \(m\log p\)。

逐温和素把两部分赋值相加后再与 \(mt\) 取最小值。第一部分恰为 \(k_i(F,C)t\)，第二部分对最小值的改变不超过其自身在 \(mt\) 处的截断值。这就证明了 (27)。最后，将 \(x_i=A/B>0\) 写成最简正分数；由 \(S\ne0\) 知 \(A\ne B\)。齐次圆分值公式给出 \(\log T_{i,b}\sim (1-1/p)p^b\log\max(A,B)\)，主项系数为正。因此不含任何 \(\Phi_{p^j}(U_i)\) 的固定多项式只贡献趋于零的对数比例。若所测多项式或位移随被测素因子任意变化，则已超出 (27) 的量词。


**(18)–(19) 所检测参数的范数。** 记 \(F^+=\mathbf Q(\kappa)\)、\(I=[\mathrm{Case\ I}]\)，令 \(c\) 遍历 \((\mathbf Z/p\mathbf Z)^\times/\{\pm1\}\)。将下列任一整族接到 \(\mathbf v\) 的五个数之后，所得数族模单位根乘法独立：
\[
 G_c=1-\kappa_c h/k_0,\qquad
 g_c=(k_0-\kappa_c h)/\kappa_c^I.
\]
此处每次选取一个完整共轭族。由 (H16) 知 \(N>1\)，取 \(q\mid N\)。五个原比值、\(k_0,h\) 及各 \(\kappa_c\) 在 \(q\) 上方均为单位，且 \(q\equiv\pm1\bmod p\) 在 \(F^+\) 中完全分裂。在一个固定上素处，各 \(\kappa_c\) 的剩余值两两不同。事实上，若两个和 \(\zeta^c+\zeta^{-c}\) 相同，则两对互逆根的无序对相同，而 \(\zeta\bmod q\) 的阶为 \(p\)。因 \(k_0-\kappa h\) 的范数模 \(q\) 为零，恰有一个共轭因子具有正赋值。让上素取遍共轭，就能对每个 \(c\) 取到一颗这样的独占上素。在它们处分别取赋值，迫使新加的一族的全部指数为零，再用原五数的独立性即得。[外商 (H16) 及其指定素](INDEPENDENT_PROOF_GAP_AUDIT.md#complete-cofactors-in-one-real-cyclotomic-norm)

对 \(\alpha=g,G\) 分别令 \(B_r(\alpha)=\nu\!\left(N_{F^+/\mathbf Q}(\alpha^{p^r}-1)\right)\)。由刚给出的正赋值，各范数均非零。对固定的 \(C\ge0\)、\(m\ge1\) 及一条边 \(i\)，有
\[
 \log\gcd\!\left(T_{i,b}^{\,m},
     \prod_{r=1}^{b+C}B_r(g)B_r(G)\right)=o(p^b).                      \tag{28}
\]
事实上，\(x_i,\alpha\) 乘法独立。对每个固定的 \(r-b\)，采用 (27) 证明中的 \(n,h,P\)，在 \(F^+\) 上对 \((\alpha^n,x_i^n)\) 和多项式 \(Z^h-1,\ P(U_i)\) 应用 Levin 定理。充分高的层上，每个温和素 \(\ell\mid T_{i,b}\) 都避开固定分母，并在 \(F^+\) 中完全分裂。写 \(t=v_\ell(T_{i,b})\)，则各上素的赋值 \(s_{\mathfrak l}=v_{\mathfrak l}(\alpha^{p^r}-1)\) 非负，且有理范数的赋值为 \(\sum_{\mathfrak l\mid\ell}s_{\mathfrak l}\)。于是 \(\min(mt,\sum s_{\mathfrak l})\le m\sum\min(t,s_{\mathfrak l})\)。从归一化的域高度换回这些有理素的对数贡献，只需乘固定域次数 \([F^+:\mathbf Q]\)。在 \(r\le b-K\) 的前段，因 \(g,G\) 高度固定，各分子对数之和仍是 \(O(p^{b-K})\)。可能的野素贡献至多为 \(m\log p\)，由此得 (28)。该检验使用实际参数的 \(p^r\) 次幂，而 (18)–(19) 在温和检测素处的剩余符号所用指数含有随 \(\ell\) 改变的 \((\ell-1)/p^b\)。


<a id="rational-cofactor-symbol-matrix"></a>

## 三个有理余因子的剩余符号矩阵

固定两种情形之一的同一本原整数点，\(p\ge37\)，沿用 (6)、(13) 的 \(x_i,T_{i,b},R_s,J_i,W_{i,b}\)。记 \(\eta_h=\eta_b^{p^{b-h}}\)。对 \(\ell^e\Vert T_{i,b}\)、\(\ell\ne p\)，令 \(\lambda_{i\ell}\) 为 \(K_h\) 中使 \(\eta_h\) 的约化等于 \(x_i^{p^{b-h}}\) 的素理想。它是 \(K_b\) 中 \(W_{i,b}\) 在 \(\ell\) 上方唯一零素的限制。此处所有 \(\ell\) 都与各 \(R_s\) 互素。记 \(R_s\) 在该标记素的 \(p^h\) 次幂剩余符号为 \((R_s/\lambda_{i\ell})_{p^h}\)。对 \(h\ge2,\ b\ge2h\)，算术 Frobenius 约定给出
\[
 \prod_{\substack{\ell^e\Vert T_{i,b}\\\ell\ne p}}
       (R_s/\lambda_{i\ell})_{p^h}^{\,e}=\eta_h^{\,M_{is}},\qquad
 M_{is}=(\mathbf1_{i=s}+J_i)\frac{p-1}{2p}\log_p R_s
        \quad\text{in }\mathbf Z_p.                                    \tag{29}
\]
\(\eta_h\) 的指数取模 \(p^h\)。

**原支撑与符号。** 将 (13) 应用于 \((W_{i,b},R_s)\)，把 \(K_b\) 的全局乘积投影到 \(p^h\) 阶。第 \(h\) 层第一参数为 \(\eta_h^{J_i}Y_{x_i^{p^{b-h}}}(\eta_h)\)。由 (13) 后的深度计算，它在野素处是 \(p^h\) 次幂。对每个 \(q\mid R_s\)，若 \(i=s\) 则 \(x_i=0\bmod q\)；否则由 (8) 知 \(x_i\bmod q\) 的阶为 \(p\)。故第一参数在 \(q\) 的全部上素分别约化为 \(\eta_h^{J_i+1}\) 或 \(-\eta_h^{J_i}\)。负号本身是 \(p^h\) 次幂。记 \(f=\operatorname{ord}_{p^h}(q)\)，则 \(\varphi(p^h)/f\) 颗上素对单位 \(\eta_h\) 各给指数 \((q^f-1)/p^h\)。由 (20)，其和模 \(p^h\) 等于 \((p-1)\log_p(q)/p\)。再乘 \(v_q(R_s)\)，对 \(q\) 求和，得到原支撑的指数 \(2M_{is}\)。

在每颗温和 \(\ell\mid T_{i,b}\) 的零素处，\(v(W_{i,b})=e\)。按 (9) 所用的约定，投影后的 Hilbert 符号是 \((R_s/\lambda_{i\ell})_{p^h}^{-e}\)。在共轭极素处赋值变号，而 \(R_s\) 为有理数，共轭使剩余符号取逆，故贡献仍是同一个逆 \(e\) 次幂。原支撑和这些零极素以外的各温和素处两参数均为单位。全局 Hilbert 乘积为一，故 (29) 左端指数的两倍模 \(p^h\) 等于 \(2M_{is}\)。因二可逆，即得 (29)。特别地，有理参数 \(V=\prod_sR_s\) 在每条边上的行和指数均为 \((p-1)\log_p(R_iV^{J_i})/(2p)\ne0\)。

**同时选择三颗素与三个余因子。** 置
\[
 \Delta=v_p(\det M)=\sum_{s=1}^3\bigl(v_p(R_s-1)-1\bigr).
\]
事实上 \(R_s>1,\ R_s\equiv1\bmod p\)，且矩阵 \((\mathbf1_{i=s}+J_i)_{is}\) 的行列式为 \(1+\sum_iJ_i\)，其值为一或二。固定 \(h=\max(2,\Delta+1)\)。对三条边独立选取各自的层 \(b_i\ge2h\)。存在三颗互异有理素数 \(\ell_i\ne p,\ \ell_i\mid T_{i,b_i}\)，余因子指标的一个置换 \(\pi\)，及非负整数 \(d_i\)，使得记 \(e_i=v_{\ell_i}(T_{i,b_i})\)、\(\mathfrak P_i\) 为满足 \(\eta_{b_i}\equiv x_i\bmod\mathfrak P_i\) 的零素时，有
\[
 \operatorname{ord}\!\left((R_{\pi(i)}/\mathfrak P_i)_{p^{b_i}}^{\,e_i}\right)
       =p^{\,b_i-d_i}\quad(i=1,2,3),\qquad
 \sum_{i=1}^3 d_i\le\Delta .                                           \tag{30}
\]

对三条边素支撑并集中的每颗有理素 \(\ell\)，固定同一个 \(\mathbf F_\ell^\times\) 生成元 \(\gamma_\ell\)，令 \(u_{\ell s}=\log_{\gamma_\ell}(R_s\bmod\ell)\)，取模 \(\ell-1\)。若 \(\ell\mid T_{i,b_i}\)，则
\(x_i^{p^{b_i-h}}=(\gamma_\ell^{(\ell-1)/p^h})^{t_{i\ell}}\bmod\ell\)，其中 \(t_{i\ell}\) 是模 \(p^h\) 的单位。因此，以 \(\eta_h\) 为基，三个有理输入在该标记素上的局部行是 \(t_{i\ell}^{-1}(u_{\ell1},u_{\ell2},u_{\ell3})\bmod p^h\)。若另一条边也用到同一 \(\ell\)，则**未加权**的行只改变一个单位倍数，两条边随后各自乘本边的原重数。由 (29)，第 \(i\) 边的这些带权行之和等于 \(M\) 的第 \(i\) 行模 \(p^h\)。

按三个行和的多重线性展开 \(\det M\)。至少一项的 \(p\) 赋值不超过 \(\Delta<h\)；其中重复取同一有理素的项因两行成比例而为零。将所选项按置换再展开，必有一个 \(\pi\) 使对应三项的乘积赋值不超过 \(\Delta\)。单位倍数不影响赋值，故 \(d_i=v_p(e_i)+v_p(u_{\ell_i,\pi(i)})\) 满足 (30) 的界。所选三个离散对数的赋值均小于 \(h\)，与模 \(\ell_i-1\) 的代表无关。在标记素处，\(R_{\pi(i)}\) 的 \(p^{b_i}\) 次幂剩余符号具有相同的离散对数赋值，再升至 \(e_i\) 次幂便恰得 (30) 的阶。零素与极素的两个 Hilbert 因子给出其逆平方，阶相同。边与余因子的配对容许置换。此处三颗素检测的输入为有理数 \(R_s\)；要判定它们是否也检测 (19) 的 \(G\)，仍需另外的论证。


<a id="same-marked-prime-at-the-fermat-power"></a>

## 费马指数处两条或三条边在同一标记素的交集

固定两种情形之一的本原点，\(p\ge37\)，取最简正分数 \(x_i=A_i/B_i=-a_i/L_i\)。沿用 (H78) 的 \(h_s=v_p(R_s-1)\)，容许任意 \(H\ge\max(2,h_1,h_2,h_3)\)，三边都取 \(b_i=H+1\)。记 \(F_H=K_H\)、\(\zeta=\zeta_{p^H}\)、\(u_i=(A_i^p-\zeta B_i^p)/(1-\zeta)^{\epsilon_i}\)、\(\mathfrak b_i=(u_i)\)、\(M_i=T_{i,H+1}/p^{\epsilon_i}\)。这些正是在扩大后的圆分域上使用原费马指数的 (H80) 生成元。其三个 Artin 元在 \(F_H(R_s^{1/p^{h_s}}:1\le s\le3)/F_H\) 中仍满足 (H79)：原证只用 \(H\ge h_s\)、\(b_i-H\ge1\)，各列照旧投到 \(\mu_{p^{h_s}}\)。[原生成元与字符计算](INDEPENDENT_PROOF_GAP_AUDIT.md#three-cofactor-artin-elements-at-the-fermat-power)

令 \(D_{ij}=(A_iB_j)^p-(A_jB_i)^p\ne0\)。由本原性和方程知三坐标 \(a_i\) 互异，且 \(S\ne0\) 时 \(a\mapsto-a/(S-a)\) 为单射。理想的公因子由理想和给出。对不同的 \(i,j,k\)，
\[
 \begin{aligned}
 \mathfrak b_i+\mathfrak b_j&=(u_i,D_{ij}),&
 N(\mathfrak b_i+\mathfrak b_j)&=\gcd(M_i,|D_{ij}|),\\
 \mathfrak b_i+\mathfrak b_j+\mathfrak b_k&=(u_i,D_{ij},D_{ik}),&
 N(\mathfrak b_i+\mathfrak b_j+\mathfrak b_k)
   &=\gcd(M_i,|D_{ij}|,|D_{ik}|).                                      \tag{31}
 \end{aligned}
\]
由 (H76)，\(\zeta\mapsto x_i^p\) 给出 \(\mathcal O_{F_H}/(u_i)\simeq\mathbf Z/M_i\mathbf Z\)。在每颗 \(\ell\mid M_i\) 处，由 (6) 知所有 \(A_s,B_s\) 均为单位，\(1-\zeta\) 也是单位。故 \(u_j\) 在此商中的像在局部是 \(D_{ij}\) 的单位倍。这证明 (31) 保留了**同一标记素理想**处各重数的最小值。对给定点，只要 \(p^{H+1}>\max_{i<j}|D_{ij}|\)，三件理想就两两互素，因为各 \(\ell\mid M_i\) 均为 \(1\bmod p^{H+1}\)。同一有理素若有两个不同标记，仍可能整除两份有理范数。

**三件理想共有一颗素的统一界。** 对 \(t_1=1,\ t_2,t_3\in\mu_p\)，在 \(\mathbf Z[\zeta_p]\) 上取
\[
 C(Z)=1-\sum_{i<j}t_it_jZ^2+2t_1t_2t_3Z^3,\qquad
 P(Z)=\sum_i\prod_{j\ne i}(1-t_jZ)^p .
\]
当三个 \(t_i\) 互异时，置 \(C_*=C,\ P_*=P\)。若两值同为 \(t\)，余下一个为 \(v\ne t\)，取 \(C_*=1+tZ-2tvZ^2,\ P_*=2(1-vZ)^p+(1-tZ)^p\)。三值同为 \(t\) 时取 \(C_*=1+2tZ,\ P_*=3\)。后两种写法分别消去了坐标代换在 \(1-tZ=0\) 处引入的因子。各情形均有 \(C_*(1/t_i)\ne0\)：标记互异时 \(C(1/t_i)=\prod_{j\ne i}(1-t_j/t_i)\)，另两种情形直接代入即得。

对每组标记，结果式的绝对范数满足
\[
 1\le B(t_2,t_3):=
 \left|N_{\mathbf Q(\zeta_p)/\mathbf Q}\operatorname{Res}(C_*,P_*)\right|
 \le (27\cdot2304^p)^{p-1}.                            \tag{32}
\]
为证非零，设 \(z\) 为公共零点，置 \(X_i=t_i z,\ r_i=X_i/(X_i-1)\)。由上知各分母非零且 \(z\ne0\)。清分母可知，\(C\) 给出 \(\sum r_i=1\)，而 \(t_i^p=1\) 与 \(P\) 给出 \(\sum r_i^p=0\)。在每一复嵌入下均有 \(|r_i|=|z|\,|1-r_i|\)，且 \(\sum|1-r_i|^2=1+\sum|r_i|^2\)。故每个嵌入下都有 \(|z|<1\)。于是 \(z\) 的非零范数的绝对值小于一，\(z\) 不可能是代数整数。另一方面，\(C\) 的首项系数为二乘单位，故 \(z\) 在二以外各有限处均整。取 \(v\mid2\) 使 \(v(z)<0\)，则三个 \(r_i\) 都是整元且约化为一，它们的 \(p\) 次幂之和约化为 \(3\ne0\)，与费马等式矛盾。对上界，每一复嵌入下 \(C_*,P_*\) 的系数绝对值之和分别至多为 \(6,\ 3\cdot4^p\)，次数分别至多为 \(3,2p\)。在 Sylvester 矩阵上用 Hadamard 不等式，取域范数前的上界为 \(6^{2p}(3\cdot4^p)^3\)。

设 \(q\nmid pS a_1a_2a_3\)，且 \(q^e\) 整除全部 \(D_{ij}\)。由完整根分解知各 \(L_i\) 在此皆为单位。每个比 \(x_j/x_1\) 模 \(q^e\) 是 \(p\) 次单位根；因 \(q\ne p\)，在 \(\mathbf Q_q\) 中唯一提升为模 \(q^e\) 与之同余的 \(t_j\in\mu_p\)。在 \(\mathbf Q(\zeta_p)\hookrightarrow\overline{\mathbf Q}_q\) 的某个嵌入下以全局根标记它们。因 \(x_j-1=-S/L_j\) 为单位，在 \(\sum a_i/S=1,\ \sum(a_i/S)^p=0\) 两个严格等式中代入 \(Z=x_1,\ x_j\equiv t_jZ\bmod q^e\)，得到 \(C_*(Z)=P_*(Z)=0\bmod q^e\)。对结果式使用 Bézout 恒等式再取域范数，即得 \(q^e\mid B(t_2,t_3)\)。特别地，(31) 中任一共同标记素及其最小原重数 \(e\) 均满足此界。该素也和 \(S\) 互素，因为若 \(\ell\mid S\) 且坐标均为单位，便有 \(x_i=1\bmod\ell\)，与其阶为 \(p^{H+1}\) 矛盾。因此在 \(H\ge\max(2,h_1,h_2,h_3,12p^2)\) 时，原费马指数处的三理想**不可能共有同一标记素**，此处无需用坐标高度来排除三重相交。

还有一条不涉及辅助域的整数推论。第一情形记 \(I=1\)，第二情形记 \(I=0\)。令 \(C_p^{\rm tri}=\operatorname{lcm}_{t_2,t_3}B(t_2,t_3)\)、\(w=S/\prod_s|t_s^{\rm root}|\)，其中 \(t_s^{\rm root}\) 是 \(\delta_s L_s\) 原有的带符号整根，区别于上面的单位根标记。取 \(S>0\)，则
\[
 p^I w\ \mid\ \gcd_{i<j}|D_{ij}|\ \mid\ 3p^I w\,C_p^{\rm tri}.         \tag{33}
\]
在 \(q\mid a_s\) 处，只有 \(x_s\) 具有非零赋值：在 \(q\mid R_s\) 时为正，在 \(q\mid t_s^{\rm root}\) 时为负。其最简分子分母与另一边比较就知公因子在此为单位。前一种情形 \(S\) 为单位，后一种情形由 \(v_q(L_s)>v_q(a_s)\) 得 \(v_q(S)=v_q(t_s^{\rm root})\)。故 \(S\) 去掉坐标素支撑后恰为 \(w\)。在 \(q\mid S,\ q\nmid a_1a_2a_3\) 处，全部 \(x_i\equiv1\)；由 \(x_i-x_j=-S(a_i-a_j)/(L_iL_j)\) 及 LTE 可知公因子的赋值为 \(v_q(S)+\mathbf1_{q=p}+\min_{i<j}v_q(a_i-a_j)\)。末项至多 \(v_q(3)\)，因为若三个坐标模 \(q^m\) 全同余，由费马等式即有 \(q^m\mid3a_i^p\)。其中野素因子 \(p\) 恰在第一情形出现。其余全部素数适用 (32)。式 (31)–(33) 控制共同标记素及其重数；互素的理想仍可具有 (H79) 的独立 Artin 元。

<a id="auxiliary-prime-with-the-minimal-principal-norm-power"></a>

## 保持最小主范数幂次的辅助素数

固定第一或第二情形的一个假想本原整点，取 (H89) 中一对或数对互不相交的 \(q_s,r_s\)。令 \(D=\max_s(k_{q_s},k_{r_s})\)、\(k_*=\min(\max_s k_{q_s},\max_s k_{r_s})\)。三边均取原始费马幂所在层 \(b_i=m+1\)，记 \(F=K_m\)、\(m\ge2D\)、\(M_i=N\mathfrak b_i\)，并沿用 (H94) 的 \(\mathfrak C=(v)=(1-\zeta_{p^m})^{1-J}\prod_i\mathfrak b_i\)。假设 \(\prod_i M_i\) 不是有理数的 \(p\) 次幂。(H98) 保证固定整点后所有充分大的 \(m\) 均满足此条件。设 \(P=\{p\}\cup\{\ell:\ell\mid\prod_iM_i\}\)，固定 (H95) 在所选各对素上的满特征 \(\theta_0\)。存在无穷多辅助素数 \(\lambda\)，可选阶 \(p^D\) 的特征 \(z_\lambda\)，使
\[
 \lambda\equiv1\bmod p^{m+D},\qquad z_\lambda(t)=-\theta_0(t)\ (t\in P),
 \qquad \sigma(v)\bmod\lambda\in(\mathbf F_\lambda^\times)^{p^D}
       \quad\bigl(\sigma\in\operatorname{Gal}(F/\mathbf Q)\bigr).       \tag{34}
\]
最后一式在 \(F\) 中 \(\lambda\) 上任选一处约化；遍取共轭便涵盖该有理素上的每一处。[非幂条件 (H98)](INDEPENDENT_PROOF_GAP_AUDIT.md#independence-of-the-rational-norms-modulo-powers) · [原素的温和特征 (H93)–(H95)](INDEPENDENT_PROOF_GAP_AUDIT.md#one-auxiliary-prime-for-all-three-ideals)

**指定剩余符号的相容性。** 写 \(F'=K_{m+D}\)、\(R=\mathbf Z/p^D\)、\(\Gamma=\operatorname{Gal}(F/\mathbf Q)=\Delta\times H\)，其中 \(|\Delta|=p-1\)，\(H\) 为 \(p\)-群。在 \(F'^\times/F'^{\times p^D}\) 中，(34) 两族元素之间的任一关系写为 \([\prod_{t\in P}t^{b_t}]=[v^a]\)，其中 \(a\in R[\Gamma]\)，\(v^a\) 表示相应的共轭乘积。选取 \(p\nmid v_\ell(\prod M_i)\) 的温和素数 \(\ell\)。它在 \(F\) 完全分裂，\(F'/F\) 在此不分歧。用 \(\Gamma\) 标记 \(\ell\) 上的各素，将 \(v\) 的赋值列写成 \(w\in R[\Gamma]\)，其系数和为 \(v_\ell(\prod M_i)\)。平移素指标即得卷积式 \(aw=b_\ell N_\Gamma\)，其中 \(N_\Gamma=\sum_{\gamma\in\Gamma}\gamma\)。置 \(e_\Delta=|\Delta|^{-1}\sum_{\delta\in\Delta}\delta\)。在 \(e_\Delta R[\Gamma]\simeq R[H]\) 中，\(e_\Delta w\) 的系数和模 \(p\) 非零，故为单位；事实上有限 \(p\)-群的这个群环的极大理想由 \(p\) 和所有 \(h-1\) 生成。直线 \(R N_\Gamma\) 在乘法下稳定，于是 \(e_\Delta a\in R N_\Gamma\)。使用 \(\operatorname{Gal}(F'/\mathbf Q)\) 中提升 \(\Delta\) 的唯一 \(p-1\) 阶子群对原关系施加 \(e_\Delta\)。因左边是正有理数，得到 \(\prod t^{b_t}\) 在模 \(F'^{\times p^D}\) 后等于 \(N_{F/\mathbf Q}v\) 的某个幂。

在 \(F'\) 中能开 \(p^D\) 次根的正有理数已能在 \(\mathbf Q\) 中开根。否则 \(F'\) 包含一个正有理非 \(p\) 次幂的正实 \(p\) 次根，于是阿贝尔扩张将有非正规的 \(p\) 次子域。又 \(N_{F/\mathbf Q}v=p^{1-J}\prod_i M_i\) 的 \(\theta_0\) 值为零，因为在每颗原素处 (H93) 给出的总指数为 \(1-J+\sum_iJ_i-1=0\)。故每个关系中的 \(\prod t^{b_t}\) 的 \(\theta_0\) 值为零。Kummer 对偶遂在两族元素生成的群上给出同一个特征，在 \(t\) 上取 \(-\theta_0(t)\)，在所有 \(\sigma(v)\) 上取零。所得 \(F'\) 上的根式扩张在 \(\mathbf Q\) 上正规。由切博塔廖夫定理，无穷多个在 \(F'\) 完全分裂的有理素都可指定上方素处的 Frobenius 为该特征。用该处 \(\zeta_{p^D}\) 的约化读取幂剩余符号即得 (34)。

令 \(\theta_0+z_\lambda\) 定义 \(K'/\mathbf Q\)，置 \(M'=FK'\)。则 \(M'/F\) 是 \(p^D\) 次循环扩张。辅助惯性阶为 \(p^D\)，而 \(\lambda-1\) 含有 (34) 所给的更高 \(p\) 幂。(H95) 的不分歧基变换与整理想范数原像结论仍成立，并且
\[
 \min\{n\ge1:\mathfrak C^n=(N_{M'/F}y),\ y\in M'^\times\}=p^{k_*}. \tag{35}
\]
事实上，(H94) 在原温和素处要求同一个单位扭转指数 \(a\) 满足 \(a+2n=0\bmod p^{k_{q_s}}\) 与 \(a=0\bmod p^{k_{r_s}}\)，给出下界。若 \(p^{k_*}\mid n\)，选 \(z\) 使 \(z+n=0\bmod p^{\max k_{q_s}}\)、\(z=0\bmod p^{\max k_{r_s}}\)。由 (H94)，\(\zeta_{p^m}^{\,z}v^n\) 在各颗原分歧素处都是局部范数。在辅助素各处，两因子的剩余由 (34) 和 \(\lambda\equiv1\bmod p^{m+D}\) 均可开 \(p^D\) 次根，温和扩张在主单位上的范数满射，故该处也为局部范数。\((v)\) 的全部支撑在 \(M'/F\) 完全分裂，其余不分歧处则是单位范数。循环扩张的 Hasse 范数定理给出 (35)。结合 (H91) 中范数为一的理想计算可知，\(\mathfrak C\) 的任一整理想范数原像在 \(Q(M'/F)\) 中的类阶恰为 \(p^{k_*}\)。固定 \(m\) 时可对整数直接检验非幂条件；(H98) 所给充分高的层数阈值目前非有效。[局部条件与范数幂次 (H94)](INDEPENDENT_PROOF_GAP_AUDIT.md#exact-first-principal-norm-power)

<a id="integer-factorization-of-mutual-differences"></a>

## 整数费马点的三个交叉差

在两种情形的假想本原整数点 \((a_1,a_2,a_3)=(x,y,-H)\) 上，取 \(0<x\le y<H,\ p\ge37\)。记 \(S=\sum a_s,\ L_s=S-a_s,\ g_s=|t_s^{\rm root}|,\ w=S/\prod g_s,\ R_s=|a_s|/g_s\)。由完整余因子分解，(31) 的既约正比值满足 \(A_s=R_s,\ B_s=|L_s|/g_s=g_s^{p-1}/\delta_s\)。对互异的 \(i,j,k\)，置 \(a=a_i,b=a_j,c=a_k,\ G=g_i g_j,\ X=A_iB_j,\ Y=A_jB_i\)，其中 \(X,Y\) 互素。设 \(H_n(u,v)=\sum_{d=0}^{n-1}u^{n-1-d}v^d,\ \Phi_p=H_p\)。在第一情形或第二情形的 \(p\mid c\) 时取 \(\epsilon=1\)，其他情形取 \(\epsilon=0\)。存在正整数 \(J_k\) 满足
\[
 \begin{aligned}
 \Phi_p(X,Y)&=p^\epsilon R_kJ_k,&
 |D_{ij}|&=g_k w\,|a-b|\,p^\epsilon R_kJ_k,\\
 \operatorname{sgn}(c)w ab G^p\,p^\epsilon J_k
      &\equiv-pb^{2p}\pmod{|c|},&
 \gcd(p^\epsilon J_k,|c|)&=\gcd(p,|c|).
 \end{aligned}                                                        \tag{36}
\]
\(J_k\) 的每一颗素因子都模 \(p\) 为一，且与 \(pabcS(a-b)\) 互素。

取 \(u=a(a+c),\,v=b(b+c)\)，它们与 \(GX,GY\) 只差同一个符号。由 \(u-v=(a-b)S\) 得 \(|X-Y|=g_k w|a-b|\)。展开 \(u^p-v^p\)，代入 \(a^p+b^p=-c^p\)，得到
\[
 S\Phi_p(u,v)=-c^p H_p(a,b)
       +\sum_{d=1}^{p}\binom pd c^d H_{2p-d}(a,b).
\]
故 \(c\mid S\Phi_p(u,v)\)。由 \(S=Gg_kw\) 以及 \(R_k\) 与 \(Gw\) 互素，\(Q_k=\Phi_p(X,Y)/R_k\) 为整数。两边除以 \(c\) 再乘以 \(ab\)，由 \(abH_{2p-1}=bH_{2p}-b^{2p}\)，右边模 \(|c|\) 为 \(-pb^{2p}\)，得到所列关于 \(Q_k\) 的同余。\(c\) 的各素因子与 \(wabG\) 互素。另外 \(p\nmid R_k\)，且 \(p\mid X-Y\) 当且仅当 \(\epsilon=1\)；第一情形用 (33)，第二情形用 \(p\) 处唯一的非单位比值以及另两比值均模 \(p\) 为一。由 LTE 得 \(v_p(\Phi_p)=\epsilon\)，于是得到最大公因数等式与 \(J_k=Q_k/p^\epsilon\)。\(ab\) 的每颗素因子恰整除 \(X,Y\) 之一。\(\Phi_p\) 的素因子 \(q\ne p\) 使 \(X/Y\bmod q\) 的阶恰为 \(p\)，故不整除 \(X-Y\)。\(S\) 的素因子必整除某坐标或 \(w\)。这些事实给出上述支撑。[坐标分解 (H9)](INDEPENDENT_PROOF_GAP_AUDIT.md#complete-cofactors-in-one-real-cyclotomic-norm) · [原交叉差 (31)–(33)](#same-marked-prime-at-the-fermat-power)

存在只依赖 \(p\) 的可计算正整数 \(E_p\)，使每一对均满足
\[
                       \gcd(N,|D_{ij}|)\mid E_p .                     \tag{37}
\]
在 (H20) 的特征零有序外部纤维上，取归一坐标 \(r_s=a_s/S,\ x_s=-r_s/(1-r_s)\)，并固定 (H34) 在 \(p\) 上所用的素位。令 \(\theta_j=\zeta_p^{j/2}-\zeta_p^{-j/2},\ \theta=\theta_1\)。每个有序点有两坐标 \(r_\pm=\pm[\eta]/\theta_j+O(1)\)，方括号为 Teichmüller 提升，\(\eta^2=\xi\ne1,\ \eta^{p-3}=1\)。由 (H34) 的常数项可知第三坐标的剩余为 \((\xi-1)/\xi\)。所以 \(x_0\equiv1-\xi\ne1\)，另两项为 \(x_\pm=1\pm\theta_j/[\eta]+O(\theta^2)\)。后二者之比按 \(\theta\) 展开的一次项系数为 \(\pm2j/\eta\notin\mathbf F_p\)，因为 \(\eta\in\mathbf F_p\) 将给出 \(\eta^2=1\)。每个 \(p\) 次单位根的剩余为一，一次项系数属于 \(\mathbf F_p\)。因此在整个外部纤维上，三个 \(x_s^p\) 两两不同。[外部纤维 (H20)](INDEPENDENT_PROOF_GAP_AUDIT.md#common-external-divisor-and-auxiliary-forms) · [局部展开 (H34)](INDEPENDENT_PROOF_GAP_AUDIT.md#marked-kummer-obstruction-at-completely-split-primes)

为了计算整数证书，在方程 \(\sum r_s-1,\ \sum r_s^p,\ \psi_p(\prod_s(1-r_s))\) 上加入 \(Y_0\prod_s r_s(1-r_s)-1\)。由 (H17) 与 \(\prod r_s\ne0\)，其公共零点恰为 (H20) 的开纤维。再添上 \((r_i(1-r_j))^p-(r_j(1-r_i))^p\)。上段证明公共零点为空，故可在生成的 \(\mathbf Q\) 上多项式理想中求得表示一的等式。清去分母，对各对取公倍数即得 \(E_p\)。在 \(q^e\mid\gcd(N,D_{ij})\) 处，由 (H16)，\(S,\prod_s a_sL_s\) 均为单位，故 \(Y_0\) 在该处整。由 (H16)，\(\psi_p\) 值模 \(q^e\) 为零，而最后加入的多项式取值为 \(\pm(G/S^2)^p D_{ij}\)。将这些数值代入证书即得含重数的 (37)。

对每个 \(k\) 及每个 \(\varepsilon>0\)，\(J_k\) 中避开另两余因子及原外商的素数部分满足
\[
 \prod_{\substack{\ell^d\Vert J_k\\
        \ell\nmid pabcS\,N\prod_{s\ne k}J_s}}\ell^d
       \gg_{p,\varepsilon} H^{(2p-7)(p-1)/p-\varepsilon}.             \tag{38}
\]
事实上，与 \(N\) 共有的素因子均整除 \(E_p\)。两个 \(J_s\) 的共有素因子由 (36) 避开坐标与 \(pS\)，该素处三项 \(x_i^p\) 之间的两条相等又蕴涵第三条，所以它整除 (32) 的 \(C_p^{\rm tri}\)。固定 \(T\) 为 \(p E_p C_p^{\rm tri}\) 的素因子集。对互素正整数 \(X,Y\)，令 \(M=\max(X,Y)\)，则每个 \(\tau>0\) 都给出 \(\Phi_p(X,Y)\) 的 \(T\) 部分 \(\ll_{p,T,\tau} M^{2+\tau}\)。在每个整除 \(\Phi_p\) 的 \(q\ne p\) 处，\(X/Y\bmod q\) 对应于 \(\mathbf Q_q\) 中唯一同剩余的本原 \(p\) 次单位根 \(\zeta\)。其余因子均为单位，所以 \(|X-\zeta Y|_q=q^{-v_q(\Phi_p)}\)，且 \(|Y|_q=1\)。在这些素位取线性形式 \(X-\zeta Y,Y\)，其余素位及无穷处取 \(X,Y\)；\(\Phi_p\) 的 \(p\) 部分至多为 \(p\)。若上述界失效，则充分大的 \(M\) 使各绝对值的积小于 \(M^{-\tau/2}\)。对有限多套线性形式施用 \(p\) 进子空间定理，解落在有限条有理直线上，每条至多含一对本原正整数。[Schlickewei 的子空间定理，定理 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf)

在正坐标 \(s\)，\(R_s^p\) 为 \(H^p-t^p\) 的几何和除以 \(\delta_s\)，其中 \(t\) 是另一正坐标。负坐标则有 \(R_s^p=H^p/(\delta_s(x+y))\)。故每个 \(R_s\asymp_p H^{(p-1)/p}\)。每个 \(B_s=\delta_s^{-1/p}|L_s|^{(p-1)/p}\) 都以此为上界，而且 \(H-x\ge(1-2^{-1/p})H,\ x+y>H\)，每对至少有一个达到同阶下界。于是 \(M\asymp_p H^{2(p-1)/p}\)，再由 (36) 得 \(J_k\asymp_p H^{(2p-3)(p-1)/p}\)。除去完整的 \(T\) 部分，再取充分小的 \(\tau\)，即得 (38)，其中隐常数非有效。三项各有计入完整重数的大量独占素因子部分；要推出矛盾，尚需同一整数点对这些素因子的另一条约束。

