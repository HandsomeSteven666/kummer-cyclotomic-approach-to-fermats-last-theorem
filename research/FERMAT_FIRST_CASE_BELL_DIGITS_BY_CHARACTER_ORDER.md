# 第一情形的逐权 Bell 整除层数与同阶特征约束

设素数 \(p>5\) 的第一情形有本原非零整数解，且负坐标比组成三点轨道。重排使 \(a\equiv b\equiv-c/2\bmod p\)。\(K=\mathbf Q(\zeta_p)\)，\(A_m\) 是普通 \(p\) 类群的 \(\omega^m\) 分量，\(h_m=v_p|A_m|\)。两条非对角边的最大理想开根深度记为 \(d_a,d_b\)，约定最大根满足 \(I_{i,d_i}^{p^{d_i+1}}=(X_i)\)。置
\[
 d=\min(d_a,d_b),\qquad D=\max(d_a,d_b),\qquad T=\max(d+2,D+1).
\]
有序 Bell 数 \(F_b\) 的指数生成函数为 \((2-e^X)^{-1}\)。下文的逐权不等式、移位边界式为本稿推导，具体整数剩余为本稿计算。[整对数与先前的正则权结论](FERMAT_FIRST_CASE_WEIGHT_85_COFACTOR_AND_THE_TWO_LOCAL_COLUMNS.md)

## 1. 所有奇权的类数都控制 Bell 数的精度

对每个奇数 \(3\le m\le p-2\) 以及 \(1\le n\le T\)，置 \(E_m(n)=1\) 若 \(p^n\nmid F_{mp^{n-1}-1}\)，否则取零。则有
\[
                    h_m\ \ge\ \sum_{n=1}^{T} E_m(n).                 \tag{1}
\]
即使 \(B_{p-m}\) 不规则，式 (1) 也适用。特别，第一位非零至少给类数两个 \(p\) 因子，第一位为零而第二位非零仍给一个。

**素数范围。** 本节与第 2 节只需 \(p\ge7\)。前稿统一写 \(p>500000\)，其中固定 5050 项的因子证书需要这个截点。这里所用的单边精度与共同深度聚合，可以从以下两步直接取得。

* 对 \(r_i=-B/A\equiv1/2\bmod p\) 的任一非对角边，权一根的逐素计算给 \(A,B,A+B\) 的每个有理素因子 \(q\) 均满足 \(q^{p-1}\equiv1\bmod p^{d_i+2}\)。这个计算对 \(p\ge5\) 成立。因此 \(r_i\) 和 \(1-r_i=(A+B)/A\) 模 \(p^{d_i+2}\) 都是同一剩余类 \(1/2\) 的 Teichmüller 提升；两者之和为一，故 \(r_i\equiv1/2\bmod p^{d_i+2}\)。[单边权一计算及和差素，第 1 节](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md)
* 对每个存活的实圆分单位 \(U_w\)（\(2\le w\le p-3\) 为偶数），分量指数公式给 \(A_w=0\)。在奇权 \(u=p-w\)，局部化核的对偶给射线模 \(\mathfrak X_u\) 无挠。由 \(r_a\equiv r_b\bmod p^{d+2}\)，有 \(L_{a,u}-L_{b,u}\in p^{d+2}\mathbf Z_p\)。在 \(p^{d+1}(x_{a,d}-x_{b,d})=\iota(L_{a,u}-L_{b,u})\) 消去 \(p^{d+1}\)，故两边对 \(U_w\) 的模 \(p\) 字符读数相同。未存活的单位读数都为零。两边的加权标记多项式因而有相同的全部正次系数，且都在 \(1\) 为零，故相等。各自属于 \(H_a,H_b\)，而 \(H_a\cap H_b=0\) 的三角矩阵证明从 \(p\ge7\) 起有效。这就逐项证明了两边在共同深度 \(d\) 的零聚合。奇权 \(3\le u\le p-2\) 均没有整体单位分量，局部主单位群 \(1+(\zeta-1)^2\mathcal O_{K_p}\) 上的对数为格同构，整伪单位核的论证亦涵盖 \(p=7\)。[三边标记直和的范围与证明，第 1 节](FIRST_CASE_CROSS_SIDE_KERNEL_REFINEMENT.md) · [不分歧根式的权与核，第 1 节](FIRST_CASE_PAIRED_SPECTRUM.md)

**证明。** 取已有的整线性泛函 \(J_m(\zeta^i)=\omega(i)^m\)（\(p\nmid i\)），\(J_m(1)=0\)，令 \(L=J_m\log(1-\zeta/2)\)，\(v=v_p(L)\)，允许 \(v=+\infty\)。在非对角边 \(X_i=A+B\zeta,\ r_i=-B/A\) 置 \(L_i=J_m\log X_i\)。单边的根式与底数二的同余给 \(r_i\equiv1/2\bmod p^{d_i+2}\)，从而 \(L_i\equiv L\bmod p^{d_i+2}\)。整局部插值给
\[
 L\equiv-2F_{mp^{n-1}-1}\pmod {p^n}.
\]
故 (1) 等价于 \(h_m+v\ge T\)。只需考虑 \(v<T\)。[参数精度与整局部插值，第 5 节](FERMAT_FIRST_CASE_WEIGHT_85_COFACTOR_AND_THE_TWO_LOCAL_COLUMNS.md)

普通类群同态 \(\Lambda_m:A_m\to\mathbf Q_p/\mathbf Z_p\) 在 \(E_m[I_{i,s}]\) 的值为 \(L_i/p^{s+1}\bmod\mathbf Z_p\)，此处 \(E_m\) 是群环投影。选深度为 \(D\) 的边和 \(s=D\)，先得 \(h_m+v\ge D+1\)（在 \(v\ge D+1\) 时自动成立）。余下只须证 \(h_m+v\ge d+2\)。[普通类同态的构造及核](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md#1-在同一个普通类群上计算三条边)

若 \(A_{p-m}\ne0\)，则 \(\ker\Lambda_m\) 至少含一个 \(p\) 阶元。确实，镜像分量给一个相应的处处不分歧 Kummer 扩张，野素是主理想，故在其上分裂。根式是权 \(m\) 的全局伪单位并且在野素处可开 \(p\) 次根。该奇权没有整体单位核，故它给非零的普通 \(p\) 阶理想类，且其 \(\Lambda_m\) 值为零。该核因子乘上深度 \(d\) 边同态值的阶 \(p^{\max(0,d+1-v)}\)，即得所需不等式；在 \(v\ge d+2\) 时无须使用同态值。[局部化核的 Kummer 对偶，第 1 节](FIRST_CASE_PAIRED_SPECTRUM.md)

若 \(A_{p-m}=0\)，野素外非分歧阿贝尔 pro-\(p\) 群 \(\mathfrak X_m\) 无挠，惯性格在其中的指数为 \(p^{h_m}\)。实圆分单位 \(U_{p-m}\) 是非零全局幂类，故其 Kummer 字符在这个秩一格上的核为 \(p\mathfrak X_m\)。三点轨道的聚合互反给两条边在共同深度 \(d\) 的标记皆为零，故 \(x_{i,d}=E_m\operatorname{Art}(I_{i,d})\in p\mathfrak X_m\)。由 \(p^{d+1}x_{i,d}=\iota(L_i)\) 以及 \(\iota(\mathbf Z_p)=p^{h_m}\mathfrak X_m\) 得 \(h_m+v_p(L_i)\ge d+2\)。用 \(L_i\equiv L\bmod p^{d+2}\) 即证。[射线格、单位字符与共同深度的零标记，第 1、2 节](FERMAT_FIRST_CASE_THREE_POINT_AGGREGATE_RECIPROCITY.md)

同一证明还能保留整个镜像秩。令 \(r_{p-m}=\dim_{\mathbf F_p}(A_{p-m}/pA_{p-m})\)。局部化核的对偶给 \(\ker(\Lambda_m)[p]\) 恰有此维数；在深度 \(D\) 的边读取同态值，故另有 \(h_m\ge r_{p-m}+\max(0,D+1-v)\)。于是 (1) 中的每个求和项还可按此下界逐权取较大者。

## 2. 每一批同阶权中必须有多少第二位零值

令 \(f\mid p-1\)，\((p-1)/f\) 为奇数，\(D_f=\varphi(f)\)，\(\delta_f=[f=p-1]\)，并令 \(J'_f\) 为权 \(3,5,\ldots,p-2\) 中字符阶恰为 \(f\) 的集合，其大小为 \(D_f-\delta_f\)。\(H_g=\sum_{i=1}^g1/i,\ g=(p-1)/2\)。由 (1) 和广义 Bernoulli 特征范数的已证上界，
\[
 \sum_{n=1}^{T}\#\{m\in J'_f:E_m(n)=1\}
 \le U_f=\delta_f+D_f\log_p
 \min\left\{\frac{(p-1)^2}{4p},\,\frac{\sqrt p}2 H_g\right\}.       \tag{2}
\]
因此若 \(Z_2(f)=\#\{m\in J'_f:p^2\mid F_{mp-1}\}\)，\(N_1(f)=\#\{m\in J'_f:p\nmid F_{m-1}\}\)，则
\[
 Z_2(f)\ \ge\ |J'_f|+N_1(f)-\lfloor U_f\rfloor .
\]
因 \(E_m(n)\) 随 \(n\) 单调不减，对每一层 \(n\le T\)，该层的非零权数还不超过 \(\lfloor U_f/(T-n+1)\rfloor\)。
特别，对任一真因子 \(f\) 有 \(Z_2(f)\ge(1/2-O(\log\log p/\log p))D_f+N_1(f)\)，常数与 \(f\) 无关。这是同一素数各个特征阶内部所受的限制。对 \(\varphi(f)=2,\ f<p-1\)，因 \(U_f<2\)，两权第一位全为零且至少一权第二位为零。对 \(p\equiv3\bmod4,\ p\ge7\)，\(f=2\) 只含 \(m=(p-1)/2\)，\(U_2<1\)，故此权所有前 \(T\) 位均须为零。[逐特征阶的范数上界及谐和数估计，第 1 节](FERMAT_FIRST_CASE_CHARACTER_ORDER_BOUNDS_AND_QUADRATIC_NORMS.md)

在 \(7\le p\le300000,\ p\equiv3\bmod4\) 的 13015 个素数中，用
\(\sum_{i=1}^{p-1}(\frac{i}{p})\,2^{-i}/i\) 检验二次权的第一位，唯一的零是 \(p=42083\)。此时 \(m=21041\)，且
\[
 F_{21040}\equiv8959p,\qquad F_{21041p-1}\equiv16649p\pmod{p^2}.
\]
第二个数未通过 \(f=2\) 的条件。这给出该批全部素指数三点分支的一项独立检验；这些指数已在已发表的第一情形数值范围内。[有限范围的已有来源](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md) · [逐素与双算法核验](verify_first_case_bell_digits_and_order_spectra.py)

### 二次权给出的正定二次型

若 \(p\equiv3\bmod4,\ p\ge7\)，令 \(\chi=(\frac{\cdot}{p})\)，\(\tau=\sum_{a=1}^{p-1}\chi(a)\zeta^a\)，则 \(\tau^2=-p\)。置
\[
 P=\prod_{\chi(a)=1}(2-\zeta^a)=\frac{S+V\tau}{2},
 \qquad S,V\in\mathbf Z.
\]
\(P\) 在 \(\mathbf Q(\sqrt{-p})\) 中为代数整数，且 \(P\bar P=2^p-1\)。模野素有 \(P\equiv1\)，故 \(S\equiv2\bmod p\)。若两个不同共轭 \(2-\zeta^a,2-\zeta^b\) 在某素理想同时为零，则该素理想整除 \(1-\zeta^{a-b}\)，只能是野素；而原因子在野素处为单位。故 \((P),(\bar P)\) 互素，且因 \(P\bar P>1\) 而 \(V\ne0\)。

在二次权 \(m=(p-1)/2\)，\(E_m\zeta=\tau/(p-1)\)；在 \(E_m\log(1-\zeta/2)\) 的分子中，两类各有 \(g\) 项，因子 \(2^{-g}\) 相消，故 \((p-1)E_m\log(1-\zeta/2)=\log(P/\bar P)\)。因此对这里选定的 Gauss 和，确有 \(\tau L=\log(P/\bar P)\)。写 \(u=V/S\)，展开即得
\[
  L=2u\sum_{j\ge0}\frac{(-p u^2)^j}{2j+1}.
\]
对 \(j\ge1,\ p\ge7\)，有 \(j-v_p(2j+1)\ge1\)，所以 \(v_p(L)=v_p(V)\)。由 (2)，三点反例强迫 \(p^T\mid V\)，因此下述正整数具有指定表示
\[
        4(2^p-1)=S^2+p^{2T+1}(V/p^T)^2,\qquad V/p^T\ne0.          \tag{2a}
\]
特别地，二次型 \(X^2+p^5Y^2\) 必须表示 \(4(2^p-1)\) 且 \(Y\ne0\)。实际要求落在上面由二次剩余选定的那个表示，即使该整数有多个表示也须检验其指定系数 \(V\)。与 \(2^{p-1}\equiv1\bmod p^{D+4}\) 合用还给 \(S\equiv2\bmod p^{\min(2T+1,D+4)}\)。底数二的这两位额外精度也可在本范围内直接得到。取深度 \(D\) 的边，令 \(M_i\) 为另两坐标之和的整数 \(p\) 次根。因 \(M_i\mid i\)，且缺位的 \(M_i^p=A+B\)，所有根的素因子均在上述 \(A,B,A+B\) 范围，故 \(M_i\equiv\omega(M_i)\bmod p^{D+2}\)。设 \(S_0=a+b+c,\ \Omega=\omega(a)+\omega(b)+\omega(c)\)。由 \(M_i^p\equiv-\omega(i)\bmod p^{D+3}\)，得 \(i\equiv S_0+\omega(i)\) 及 \(2S_0\equiv-\Omega\bmod p^{D+3}\)。若 \(p^k\mid\Omega,\ 1\le k\le D+3\)，则各 \(i\equiv\omega(i)\bmod p^k\)，代回原方程得 \(p^{k+1}\mid\Omega\)。从 \(k=1\) 归纳，遂得 \(p^{D+4}\mid\Omega=\omega(a)(2-\omega(2))\)。[单边传播公式 (8)](FERMAT_FIRST_CASE_THREE_POINT_AGGREGATE_RECIPROCITY.md)

对 \(p=42083\)，从 Gauss 乘积独立得到 \(V/p\equiv8785\bmod p\)，故其指定表示不通过 (2a)。复算利用 \(\sum_{\chi(a)=1}\zeta^{aj}=(-1+\chi(j)\tau)/2\)（\(1\le j\le g\)）。令 \(A(z)=(1-z)^{-1/2},\,B(z)=-\tfrac12\sum_{j=1}^g\chi(j)z^j/j\)。将 \(\prod_{\chi(a)=1}(1-z\zeta^a)\) 展至 \(z^g\)，其奇部除以 \(\tau\) 就是模 \(p^2\) 的 \(A(z)(B(z)-pB(z)^3/6)\) 截断至 \(g\) 次。取 \(z=1/2\) 并乘 \(2^{g+1}\) 得 \(V\bmod p^2\)。由于 \(g<p\)，这里的系数分母均可逆。复算还在七个小素数上将所有圆分因子逐项相乘，核对 \(S,V\) 的整值和范数恒等式。[Gauss 乘积与整数复核](verify_first_case_bell_digits_and_order_spectra.py)

## 3. 第二位与固定整数之间的移位边界

置 \(e=p-1,\ y=1/2\bmod p,\ \Phi_k(y)=\sum_{i=1}^{p-1}i^{k-1}y^i\)，下标按 \(e\) 周期解释。在任一奇数 \(3\le m\le p-2\) 满足 \(p\mid F_{m-1}\) 时有
\[
 \frac{F_{mp-1}-F_{m-1}}{mp}\equiv
 -\frac32 F_{m-2}+
 \sum_{\substack{2\le j\le p-3\\j\ {\rm even}}}
       \frac{B_j}{j}\Phi_{m-j}(y)\pmod p.                            \tag{3}
\]
左侧在 \(\mathbf Z_{(p)}\) 中。此恒等式不假定费马方程。为证，令 \(q_i=(i^{p-1}-1)/p\)，在 \(2F_s=S_s(1/2)\) 的几何和中按 \(i+\ell p\) 分块，其中 \(S_s(r)=\sum_{u\ge1}u^s r^u\) 作为有理函数使用。比较 \(s=mp-1,m-1\)：常数部分的差除以 \(mp\) 为 \(i^{m-1}q_i\)，\(\ell p\) 的线性项的差除以 \(mp\) 为 \(-\ell i^{m-2}\bmod p\)。\(p\) 的倍数因 \(m-1\ge2\) 均在模 \(p^2\) 消失。几何块的两个和在模 \(p\) 同为 \(2\)，因为 \(2^{-p}\equiv1/2\)。故左侧等于 \(\sum y^ii^{m-1}q_i-\Phi_{m-1}(y)\)。费马商的乘法字符展开为 \(q_i=c_0-1/(2i)+\sum_{j\ {\rm even},\,2\le j\le p-3}(B_j/j)i^{-j}\)。常数项被 \(\Phi_m(y)=F_{m-1}=0\bmod p\) 消去，且 \(\Phi_{m-1}(y)=F_{m-2}\bmod p\)，即证。[费马商的逐权展开，式 (4a)](FIRST_CASE_FERMAT_QUOTIENT_POLYNOMIAL.md)

对于三点反例，令 \(J=\{j:2\le j\le p-3,\ j\ {\rm even},\ p\mid\operatorname{num}B_j\}\)。在 \(j=m-1\) 时 \(\Phi_1(y)=0\)。在 \(j\ge m+1\) 时，非零项必有 \(j\notin J,\ j-m+1\in J\)，因为 \(\Phi_{m-j}=\Phi_{p-1+m-j}\)，活动奇权的镜像不规则。在 \(j<m-1\) 时则 \(\Phi_{m-j}(y)=F_{m-j-1}\bmod p\)。于是有限有理常数为
\[
 K_m=-\frac32F_{m-2}+\sum_{\substack{2\le j\le m-3\\j\ {\rm even}}}
                          \frac{B_j}{j}F_{m-j-1}.
\]
除 \(K_m\) 外，式 (3) 只读取从不规则下标 \(j-m+1\) 移到正则下标 \(j\) 的项。

专取前稿的 \(m=85,\ p\mid C\) 余支，\(N=10^6\)，再假定 \(B_{p-85}\) 正则。低偶权 \(2,\ldots,N\) 全部正则，高端 \(p-3,p-5,\ldots,p-999999\) 除 \(p-85\) 外全部不规则。由 (1) 此权 \(E_{85}(2)=0\)。记 \(S\) 为满足
\[
 N+84<j<p-999999,\qquad j\notin J,\quad j-84\in J
\]
的偶指标。在 \(j=p-85\) 的系数是 \(-B_{p-85}F_{168}/85\)。故 (3) 给这个孤立高权的明确值
\[
 B_{p-85}F_{168}\equiv \frac{F_{84}}p+85K_{85}
       +85\sum_{j\in S}\frac{B_j}{j}\Phi_{85-j}(1/2)\pmod p.         \tag{4}
\]
\(F_{168}\) 及 \(K_{85}\) 的分子分母与 \(C\) 均互素。由此给出一项可实算的排除判据：若 (4) 的右端为零，则该素因子的第 85 权正则分支被排除。式 (4) 仍需中段的真实不规则位置和系数。[合数定义与两端百万权的证书](FERMAT_FIRST_CASE_WEIGHT_85_COFACTOR_AND_THE_TWO_LOCAL_COLUMNS.md)

## 4. 高阶指数的降阶与两个相反方向的例子

写 \(\Delta_e F_b=F_{b+e}-F_b\)。若 \(1\le n\le m-1,\ t=m(p^{n-1}-1)/(p-1)\)，则
\[
 F_{mp^{n-1}-1}\equiv
       \sum_{k=0}^{n-1}\binom tk\Delta_e^k F_{m-1}\pmod{p^n}.         \tag{5}
\]
对 \(p\nmid i\)，有限二项式展开 \(i^{m-1}(1+(i^e-1))^t\) 的第 \(k\ge n\) 项被 \(p^n\) 整除；\(p\mid i\) 时同样成立，因为 \(m-1\ge n\)。乘 \(r^i\) 作形式求和，再代入 \(r=1/2\) 合法：各 \(S_b(r)\) 是仅以 \(1-r\) 的幂为分母的有理式，清分母即得模 \(p^n\) 的多项式恒等式。特别，
\[
             F_{mp-1}\equiv mF_{p+m-2}-(m-1)F_{m-1}\pmod {p^2}.      \tag{6}
\]
为一次得到所有奇权的第二位，在 \(\mathbf Z/p^2\) 取
\(P=\sum_{j<p}X^j/j!,\ Q=\sum_{s<p}pX^s/(p+s)!,\ R=(2-P)^{-1}\bmod X^{2p}\)。
对 \(0\le s<p\)，有
\[
 F_{p+s}\equiv\frac{(p+s)!}{p}\big(p[X^{p+s}]R+[X^s]QR^2\big)
 \pmod {p^2}.
\]
这来自特征零的等式 \((2-e^X)^{-1}\equiv R+(X^p/p)QR^2\bmod X^{2p}\)，乘去唯一可能的 \(p\) 分母后全在整数格上。因而全部双位值可用长度 \(2p\) 的幂级数求逆、乘法和 \(O(p)\) 个额外环运算求出。

| \(p\) | \(m\) | \(F_{m-1}\bmod p^2\) | \(F_{mp-1}\bmod p^2\) | \(B_{p-m}\bmod p\) |
|---:|---:|---:|---:|---:|
|7351|6867|10629546 \(=1446p\)|0|4291|
|8861|2127|0|61389008|2430|

所以即使要求 \(B_{p-m}\) 正则，\(p^2\mid F_{mp-1}\) 与 \(p^2\mid F_{m-1}\) 也不能互相替换。首例中取实际整数 \((a,b,c)=(1+p^3,1,-2)\)。其两个非对角有理参数均同余 \(1/2\bmod p^3\)，对角参数同余 \(-1\bmod p^3\)，故权 6867 的三个野素对数均被 \(p^2\) 整除。与此同时 \(h=v_p(a-b)=3\)，同一组参数在权三、权五的两列行列式赋值恰为 \(2h=6\)，因为两行消去共同 \(p^h\) 后的斜率差为 \(4536\ne0\bmod7351\)。在权 6867 自身，其斜率是 \(6737\bmod7351\)，与权三、权五分别相差 \(6529,3714\bmod7351\)；因此涉及这个双位零权的两个行列式也恰有赋值六。该组整数检验的是这几个局部条件彼此相容；它不满足费马方程。两个例子的高位值均以 (6) 和独立的有限几何和复算，另以小指标整数递推核对 (5)。[两列行列式的整局部证明](FERMAT_FIRST_CASE_WEIGHT_85_COFACTOR_AND_THE_TWO_LOCAL_COLUMNS.md#3-在第-85-权测到原来的两个坐标之差) · [双位恒等式与有限扫查复算](verify_first_case_bell_digits_and_order_spectra.py)
