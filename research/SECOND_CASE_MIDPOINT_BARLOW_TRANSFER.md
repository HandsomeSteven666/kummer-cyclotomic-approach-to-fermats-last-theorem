# 第二情形中点理想的整数对照与 Barlow 根域转移

本页比较原费马坐标和三个整数线性因子所给出的二次型值。三条中点线的二次型理想在两套整数中都有保重数的对应。对每个中点，其余公共因子的重数有一个只依赖 \(p\) 的界。再从线性因子的整数 \(p\) 次根构造提升，得到明确的互补截线多项式和主理想范数公式。

## 1. 两个整数中的同一个保重数因子

沿用[中点相位稿](SECOND_CASE_MIDPOINT_PHASE_RAY.md)，取 \(p\ge5\)、\(K=\mathbb Q(\zeta)\) 及假想本原整数解 \(a^p+b^p+c^p=0\)，\(p\mid c\)。记 \(\Omega(X,Y)=X^2+XY+Y^2\)，\(A_c=c^2-ab\)，定义
\[
 H=\Omega(a^p,b^p),\qquad
 H'_c=\Omega((a+c)^p,(b+c)^p).
\]
对 \(a,b\) 中点按坐标置换定义 \(A_a,A_b,H'_a,H'_b\)。\(H\) 与用哪对原坐标无关。三个 \(A_C\) 是 \(p\) 单位（见中点相位稿第 2 节）。本节证明
\[
 \boxed{\quad v_\ell(H)=v_\ell(H'_C)=v_\ell(A_C)
                         \quad\text{对每个 }\ell\mid A_C.\quad}          \tag{1}
\]
因此 \(A_C\) 同时是 \(H,H'_C\) 的整除因子，且各自的商都与 \(A_C\) 互素。

证明以 \(c\) 中点为例。若 \(\ell\mid A_c\)，本原性迫使 \(a,b,c\) 都是 \(\ell\) 单位，原费马式也迫使每对坐标之和为单位。素数 \(2\) 不出现，因为模 \(2\) 恰两个坐标为奇数，而任何这种奇偶配置都使 \(c^2-ab\) 为奇数。由
\[
 H=c^{2p}-(ab)^p
\]
和 \(p\ne\ell\)，得到 \(v_\ell(H)=v_\ell(c^2-ab)\)。令
\[
 U=a+c,\quad V=b+c,\quad R=U/V,\quad T=c/V,\quad
 \tau(R)=R/(1+R),\quad
 f_R(X)=(R-X)^p+(1-X)^p+X^p .
\]
在这些素处 \(R\equiv a/c\) 且 \(1+R\) 是单位。直接计算
\[
 \begin{aligned}
 T-\tau(R)&=\frac{A_c}{V(U+V)},\\
 f_R(T)&=0,\qquad
 f_R(\tau(R))=\frac{R^{2p}+R^p+1}{(1+R)^p},\\
 f'_R(\tau(R))/p
   &=-\frac{R^{2(p-1)}-R^{p-1}+1}{(1+R)^{p-1}} .
 \end{aligned}                                                        \tag{2}
\]
模 \(\ell\ne3\)，\(R^p\) 是本原三次单位根，因 \(R\equiv a/c\) 且 \(H\equiv0\)。于是 \(y=R^{p-1}\) 具有奇数阶。若 \(y^2-y+1=0\)，在特征异于 \(2,3\) 时 \(y\) 的阶必为 \(6\)，故导数为单位。模 \(3\) 时，两个相应坐标比都等于 1，导数仍为单位。用 (2) 中的差商比较赋值即得 (1)。

## 2. 剩余公因子的固定界

令 \(E=K(\omega)\)，\(\omega\) 为本原三次单位根。对 \(i,j,k\in\mathbb F_p\)、\(\nu\in\{1,2\}\)，令
\[
 Z_{i,j,k,\nu}=1+\omega\zeta^i-
                      \omega^\nu\zeta^k(1+\omega^2\zeta^j).
\]
定义 \(M_p\) 为所有非零 \(Z_{i,j,k,\nu}\) 的绝对范数的最小公倍数。则对每个中点 \(C\) 都有
\[
                   \boxed{\ \gcd(H/A_C,\ H'_C/A_C)\mid M_p.\ }       \tag{3}
\]
更具体地，若 \(\ell^e\) 整除左侧，则它整除某一个非零 \(Z\) 的范数，且 \(\ell^e\le 4^{2(p-1)}\)。

证明以 \(c\) 为例。由 (1)，左边避开 \(A_c\)，因而也避开 \(3\)：若 \(3\mid H\)，原坐标模 \(3\) 必全是同一个单位，所以 \(3\mid A_c\)。\(p\nmid H\)。对 \(\ell^e\) 整除左侧，所有坐标及两两之和仍为单位。在 \(E\) 的一个上方素理想 \(\mathfrak q\) 选择 \(\omega\) 的对应约化方向。由 \(\ell^e\mid H\) 及原方程，模 \(\mathfrak q^e\) 有
\[
       a/c\equiv\omega\zeta^i,\qquad b/c\equiv\omega^2\zeta^j .
\]
这用 \(a^p/c^p\) 与 \(b^p/c^p\) 所在三次根的唯一分支，再由 \(p\) 次幂差保留重数。若 \(i=j=0\)，则 \(c^2\equiv ab\bmod\ell\)，已被排除。因此 \(\ell\equiv1\bmod3p\)，在 \(E\) 中完全分裂。由 \(\ell^e\mid H'_c\) 同样有 \((a+c)/(b+c)\equiv\omega^\nu\zeta^k\bmod\mathfrak q^e\)，所以 \(\mathfrak q^e\mid Z_{i,j,k,\nu}\)。

在特征零中，这个 \(Z\) 等于零恰当 \(\nu=1,\ i=k,\ j=-k\)。确实，\(\Phi_p\) 在 \(\mathbb Q(\omega)\) 上仍是最小多项式，且 \(Z\) 至多用四个幂次，小于 \(\Phi_p\) 的非零项数。故若 \(Z=0\)，先收集重合幂次后每个系数都为零。令所有 \(\zeta\) 的幂为 1，可排除 \(\nu=2\)，因为 \(1+\omega\ne\omega^2+\omega\)。对 \(\nu=1\)，分别比较 \(1,\omega\) 的系数便得到 \(j=-k,i=k\)。此时 \(ab\equiv c^2\bmod\ell\)，仍被排除。故 \(Z\ne0\)。每个复嵌入中的绝对值至多 4，给出 (3) 和所述幂界。其他两种中点由置换同样得到。

式 (3) 将相位不匹配的共同素数及其重数限制在固定清单内。关于费马曲线与线性截面的经典背景，见 [Tzermias](https://doi.org/10.4153/CMB-2007-030-7)。

## 3. 从整数线性根提升中点，保留全部重数

按欲考察的中点对坐标作置换，并写为 \((A,B,C)\)，中点是 \(C\)。对原来的 \(c,b,a\) 中点分别取 \((a,b,c),(a,c,b),(b,c,a)\)。由[三条精确整数线性幂](FURTWANGLER_COFACTOR_CONGRUENCES.md#1-两个额外的整数-p-次方)，\(U=A+C=m^p/\delta,\ V=B+C=v^p\)，其中 \(m,v\) 都是整数。原 \(c\) 中点取 \(\delta=1\)，另两种取 \(\delta=p\)。两整数根 \(m,v\) 在 \(p\) 外互素，因为若两个不同的坐标和同时在某素处为零，则三项费马式违反本原性。

固定 \(k\ne0,\ r_*=\omega\zeta^k,\ \rho^p=\delta r_*\)，令 \(L=E(\rho)\)。两种情况下扩张 \(L/E\) 次数都是 \(p\)。若 \(\delta=1\)，\(\rho\) 是本原 \(3p^2\) 次单位根。若 \(\delta=p\)，则 \(v_\lambda(p)=p-1\) 排除底域中的 \(p\) 次根。令
\[
 \tau_*=\tau(r_*),\qquad
 g_*(X)=\frac{f_{r_*}(X)}{X-\tau_*},\qquad
 \mathfrak V_*=\frac{(m-\rho v)_{p'}}
         {\gcd((m-\rho v),(C^2-AB))_{p'}} .                       \tag{4}
\]
\(f_{r_*}(\tau_*)=0\) 由 (2) 得出，\(g_*\) 的次数为 \(p-1\)。\(1+r_*\) 是单位，因为 \(\Phi_{3p}(-1)=1\)，故 \(\tau_*\) 和 \(g_*\) 的系数都是整元。\(m-\rho v\ne0\)，因为 \(\rho\) 在底域上的次数为 \(p\)。

若 \(\mathfrak Q\mid (m-\rho v)_{p'}\)，下方 \(\ell\ne3\)，因为 \(r_*\equiv (m/v)^p/\delta\) 是有理剩余，而模 \(3\) 的 \(r_*\) 仍有阶 \(p\)。同一同余在 \(\ell\ne3,p\) 给出 \(\ell\equiv1\bmod3p\)，且 \(\rho\) 的分支已经在 \(\mathbb F_\ell\) 中，故 \(\mathfrak Q\) 在 \(L/E\) 的剩余次数是 1。置 \(R=U/V,\ T=C/V\)，则 \(\mathfrak Q\) 上
\[
 e=v_{\mathfrak Q}(m-\rho v)=v_{\mathfrak Q}(R-r_*),\qquad
             f_R(T)=0,\quad v_{\mathfrak Q}(f_{r_*}(T))\ge e.
\]
在此处 \(T\equiv\tau_*\) 恰好是 \(C^2-AB\) 消失的条件。若消失，\(H'_C\) 的赋值等于 \(e\)，因为 \(R\mapsto R^{2p}+R^p+1\) 在 \(r_*\) 处为简单根，再用 (1)。所以 \(v_{\mathfrak Q}(C^2-AB)=e\)。其余素处 \(T-\tau_*\) 为单位，故 \(\mathfrak V_*\) 在该处具有原重数 \(e\)，并满足 \(v_{\mathfrak Q}(g_*(T))\ge e\)。当 \(A\) 为单位时，因 \(f_R-f_{r_*}\) 的差只来自 \((R-T)^p-(r_*-T)^p\)，这个赋值等于 \(e\)。可能使 \(A\) 为非单位的素数整除固定范数 \(\mathrm N_{E/\mathbb Q}(f_{r_*}(r_*))\)，其中 \(f_{r_*}(r_*)\ne0\)：若为零，\(|1-r_*|=1\) 会迫使 \(r_*\) 的阶为 6，而它的阶是 \(3p\)。

把 (4) 的最大公因子取范数到 \(K\)，恰得到真实的二次型中点格点 \(\mathfrak U_{k,-k}(\Omega),\mathfrak U_{2k,k}(\Omega),\mathfrak U_{k,2k}(\Omega)\) 中的对应项。理由是每颗实际格点素理想在 \(E\) 中恰有一个素处选择 \(r_*=\omega\zeta^k\) 的方向，然后 \(m/v\bmod\ell\) 恰选择 \(\rho\) 的一个分支。各次范数的剩余次数都是 1，且前段已经比较重数。反向从 \(T=\tau_*\) 得 \(A/C\equiv r_*,\ B/C\equiv r_*^{-1}\)，即所选中点。

因此普通类群中有 \([\mathfrak U_{\rm mid}(\Omega)]=-[N_{L/K}\mathfrak V_*]\)。若保留射线惯性项，两理想乘积是
\[
             (\,U^2+\zeta^k UV+\zeta^{2k}V^2\,)_{p'} .             \tag{5}
\]
这来自 \(N_{L/E}(m-\rho v)=m^p-\delta r_*v^p\)，再对三次单位根取范数。去 \(p\) 时除去有理因子 \(\delta^2\)。由 (3)，\(\mathfrak V_*\) 的有理素数支撑在 \(M_p\) 外避开 \(H\) 的全部素因子。其实际带重数 Artin 和仍待确定。

## 4. 互补截线在 \(p\) 处的精确分裂

令 \(\lambda=1-\zeta,\ n=p-1\)。在 \(E\) 的每个 \(p\) 上完备化中，\(\lambda\) 规范化为赋值 1。多项式
\[
      h_*(X)=\lambda^{-n} g_*(\tau_*+\lambda X)
\]
是整系数首项为 \(-1\) 的多项式，且其剩余多项式为
\[
 \overline{h_*}(X)=-X^{p-1}+
 \begin{cases}
     1,&p\equiv1\bmod3,\\
     -2\bar\omega^2,&p\equiv2\bmod3.
 \end{cases}                                                     \tag{6}
\]
证明。在 \(f_{r_*}(\tau_*+Y)\) 中，常数项为零，次数 \(1,\ldots,p-1\) 的项都含 \(p\)，首项为 \(-Y^p\)。除去 \(Y\) 后再代 \(Y=\lambda X\)，除以 \(\lambda^{p-1}\)，除首项和常数外的项全部消失。常数是 \((p/\lambda^{p-1}) f'_{r_*}(\tau_*)/p\)，用 \(p/\lambda^{p-1}\equiv-1\) 和 (2) 计算。模 \(\lambda\) 有 \(\bar r_*=\bar\omega\)，\(1+\bar\omega=-\bar\omega^2\)。当 \(p\equiv1\bmod3\) 时，\(f'_{r_*}(\tau_*)/p\equiv-1\)。当 \(p\equiv2\bmod3\) 时，约化为 \(2\bar\omega^2\)。这给出 (6)。

两种约化都可分，所以 \(g_*\) 在特征零可分。本地分裂域不分歧。当 \(p\equiv1\bmod3\) 时，\(g_*\) 在 \(E\) 的每个 \(p\) 上完备化中完全分裂。当 \(p\equiv2\bmod3\) 时，底域剩余域为 \(\mathbb F_{p^2}\)。写 \(C_0=-2\bar\omega^2\)，每个剩余根满足 \(x^p=C_0x\)，故 \(x^{p^2}=4x\)。因此本地分裂次数恰为 \(\operatorname{ord}_{\mathbb F_p^\times}(4)\)。合并 \(E\) 上所有 \(k\) 与两种 \(\omega\) 方向的分裂域，次数仍与 \(p\) 互素，因为每个 \(g_*\) 的置换群嵌入 \(S_{p-1}\)。

上述局部次数在基变到 \(L\) 后相同。事实上 \(L/E\) 在 \(p\) 上完全分歧：\(\delta=1\) 时是第二层圆分扩张，\(\delta=p\) 时 \(\rho\) 的赋值分母为 \(p\)。两种情况下相对剩余域保持不变。

## 5. 范数生成元的奇射线惯性

取 \(r_p=v_p(c)\ge2\)，奇权重 \(3\le t\le p-2\)，沿用[中点惯性的射线群与记号](SECOND_CASE_MIDPOINT_PHASE_RAY.md#3-完整余项的奇射线类)，设 \(\eta_t=e_t\zeta\) 且 \(Q_t=e_t(1/(1-\zeta))\)。式 (5) 的生成元记为 \(D_k\)，其奇射线惯性由 \(e_t\log D_k\) 给出。

在原 \(a,b\) 中点，分子 \(U=a+b\) 具有 \(p\) 赋值 \(pr_p-1\)，分母 \(V\) 为单位。提出 \(\zeta^{2k} V^2\) 后，
\[
 D_k/(\zeta^{2k}V^2)=1+\zeta^{-k}(U/V)+\zeta^{-2k}(U/V)^2 .
\]
因此 \(e_t\log D_k\in p^{pr_p-1}U_t\)。于是把这两种中点转移到互补截线理想，在模 \(p^{2r_p-1}U_t\) 的有限射线群中无需新的惯性修正。

在原 \(c\) 中点，令 \(x=\zeta^k,\ \varepsilon=1+U/V\)，则 \(v_p(\varepsilon)=r_p\)，因为 \(U+V=a+b+2c\)。\(D_k/V^2=1-x+x^2+\varepsilon(x-2)+\varepsilon^2\)，首个三项式是单位且与其共轭差一个单位根。因此
\[
 e_t\log D_k\equiv
 \varepsilon(3\omega(3)^t-1)(1-2\omega(2)^t)\omega(k)^t Q_t
                   \pmod{p^{2r_p}U_t}.                           \tag{7}
\]
这里 \(\omega(\cdot)\) 是 Teichmüller 特征，和第 2 节的三次根 \(\omega\) 按自变量区分。证明是取 \((x-2)/(1-x+x^2)\) 的反共轭部，得到 \((x^2-1)/(1-x+x^2)\)。后一式等于 \(3x^3/(1+x^3)-x/(1+x)-1\)，再用 \(x/(1+x)=x/(1-x)-2x^2/(1-x^2)\) 投影。误差经过奇投影属于 \(p^{2r_p}U_t\)。从原式的单位分母可见 \(e_t\log D_k\in p^{r_p}U_t\)。在 \(t=p-2\) 两个乘子 \(3\omega(3)^t-1,\ 1-2\omega(2)^t\) 都是 \(p\) 倍，而 \(pQ_t\in U_t\)，故实际进入 \(p^{r_p+1}U_t\)。

最后，在相位表中令 \(B_{ij}\) 为完整格点的第 \(t\) 射线类，\(\tau_c\) 为原 \(I_c(1)\) 的挠提升，均沿用中点稿第 3 节。原 \(c\) 中点与两个轴的比较为
\[
 B_{1,-1}-B_{1,0}-B_{0,-1}
    \equiv (2-\omega(2)^t)\tau_c
      -\iota_t\!\left(\frac ca(1+\omega(2)^t)Q_t\right)
                       \pmod{p^{2r_p-1}\iota_t(U_t)} .           \tag{8}
\]
在该稿的格点惯性公式中代入 \(G_{1,-1}-G_{1,0}-G_{0,-1}=1-1/(1-\zeta)-1/(1-\zeta^2)\) 即得。式 (5)、(7) 可在 (8) 中逐项替换 \(B_{1,-1}\) 的二次型贡献，保留低次数贡献与全部实际重数。仍须证明完整互补支撑上的加权普通 Artin 值满足消失条件，以及处理对应非轴位置的低次数分量。第二情形的严格下降与第一情形的一般论证仍未闭合。

## 6. 有限复算

在 \(p=5,7,11,13,17,19,23\) 与素数 \(\ell=6pv+1,\ 1\le v\le70\) 的范围内，用两坐标相位及 \(c=1\) 构造 43986 个模 \(\ell^6\) 的局部费马配置。直接比较 131958 项赋值，含 8268 项 (1) 的中点完全重数，以及 1089 个 \(c\) 中点之外的共同赋值。对后者逐个用模 \(\ell^e\) 的四项式 \(Z\) 检查 (3) 的来源。例 \(p=5,\ell=31,\zeta\mapsto16,\omega\mapsto25\) 有 \((a,b,c)\equiv(28,5,1)\)。两个整数 \(H,H'_c\) 同时消失，\(A_c\) 为单位，四项式由 \((i,j,k,\nu)=(1,0,4,2)\) 给出，其实际绝对范数为 31。这显示相位不匹配的有限例外可以发生于局部配置。

对同一组 \(p\)，各取四个满足 \(\ell\equiv1\bmod3p^2\) 且 \(p\) 为 \(p\) 次剩余的素数，在 \(\delta=1,p\) 两种情形逐一提升简单根。复算覆盖 504 个中点提升和 546 个互补提升，核对 (4) 的重数分配。另对 \(5\le p<300\) 的 60 个素指数直接核对 (6) 的常数和 Frobenius 乘子，并在整数圆分环有限精度商中核对 (7) 的 1776 个投影式和 264 个正则深度关系。

[Barlow 互补范数的整体约束](SECOND_CASE_BARLOW_COMPLEMENT_COUPLING.md)给出不同互补块及完整低次数余项之间的固定重数界，并比较三个完整互补范数的真实加权圆分值。
