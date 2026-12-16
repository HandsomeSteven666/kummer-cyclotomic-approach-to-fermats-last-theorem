# 三个坐标取向的循环乘积与坐标差中的外部素

后续把三个坐标对的 Jacobi 恒等式同时施加在非线性差因子的每颗标记素，取得两种情形下的全局范数方程和固定分母的低高度原像。对本文线性差的偶剩余次数素，后续式 (9) 将整张共轭单位符号表限制到非正则权。[三组反射与范数原像](FERMAT_THREE_REFLECTIONS_AT_DIFFERENCE_PRIMES.md)

设 \(x^p+y^p=Z^p,\ 0<x<y<Z\) 为本原整数解。下文讨论未由库默尔正则素数定理排除的 \(p\)，故 \(p\ge37\)。取带符号坐标 \((a,b,c)=(x,y,-Z)\)，允许轮换。记 \(\Delta=(a-b)(b-c)(c-a)\)。本稿在 \(Z+x,Z+y\) 中各找出一颗不整除 \(6pxyZ\) 的不同素 \(\ell\)。在同一颗素、同一嵌入上，单个坐标对的二元 Jacobi 和有非零相位，而三个实际根理想的 Jacobi 和相乘以后仍有非零相位差。式 (5) 给这些嵌入的加权重数下界。在第一情形及 \(p\mid Z\) 时，\(y-x\) 中还有第三颗互异的这种素。外部素在本文指不整除原三个坐标的素。

## 1. 一个精确的交替乘积

Bartolomé 与 Mihăilescu 的预印本在引理 4 的证明中也提到 \(x-y\) 这一取模位置。以下从三个取向的显式乘积推导所需的重数与符号。[预印本引理 4](https://arxiv.org/html/2108.08572v4#S3) · [项目对该预印本的复核](CANDIDATE_AUDIT.md)

写 \(F=\mathbf Q(\xi),\ \xi=\zeta_p,\ \pi=\xi-1,\ e=p-1,\ m=e/2\)。取
\[
 f(a,b)=\frac{a+\xi b}{b+\xi a},\qquad P=f(a,b)f(b,c)f(c,a).
\]
直接展开两个三次乘积给
\[
                    P-1=\frac{\xi(\xi-1)\Delta}
                     {(b+\xi a)(c+\xi b)(a+\xi c)} .                          \tag{1}
\]
两个乘积之差是交替多项式，次数为三；比较 \(a^2b\) 的系数即可核定符号。若 \(\ell\ne p\) 整除 \(\Delta\)，分母在每个上方素均为单位。举例，\(\ell\mid a-b\) 时 \(a,b\) 都是单位，且 \(c^p\equiv-2a^p\)。\(b+\xi a\) 约化为 \(a(1+\xi)\)，另外两因子若消失则须 \(c^p\equiv-a^p\)，矛盾。故各上方素的 \(v_\ell(P-1)\) **恰为** \(v_\ell(\Delta)\)，包括三个差都被 3 整除的情形。在 \(\ell\ge5,\ \ell\mid a-b\) 时，记 \(\beta=-c/a\bmod\ell\)，有 \(\beta^p=2\)。式 (1) 还给出下一位
\[
 \frac{P-1}{\Delta}\equiv
 \frac{\xi(\xi-1)}{a^3(1+\xi)(\xi-\beta)(1-\xi\beta)}\pmod\ell .
\]

对每一有序坐标对 \(u,v\)，遗漏项为 \(w\)。令 \(\nu_{uv}=1_{p\nmid w}\)，取 \(r_{uv}=v/(u+v)\bmod p\) 若 \(\nu_{uv}=1\)，否则取零。以 \(D_{uv},I_w,N_w\) 表示[上稿第 1 节](FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md)的归一化比值、根理想和范数，\(1<N_w\le |w|\)。逐对有
\[
 D_{uv}=(-1)^{1-\nu_{uv}}\xi^{\nu_{uv}-2r_{uv}}f(u,v).
\]
令 \(j_0=1_{p\mid abc}\)，\(S=\sum_{\rm cyc}(\nu_{uv}-2r_{uv})\bmod p\)。于是三个 \(D_{uv}\) 的乘积是 \((-1)^{j_0}\xi^S P\)。在第二情形总有 \(S=0\)：若 \(p\mid c\)，三个加数分别为 \(0,1,-1\)。第一情形若 \(p\mid\Delta\)，亦有 \(S=0\)：模 \(p\) 取 \(a=b,\ c=-2a\)，三个加数分别为 \(0,-3,3\)。这两个事实确定了分歧素处的归一化。

## 2. 三个根理想的相位能抵消到什么程度

设 \(J_w=J(\psi,\psi^2)(I_w)\)，取向始终为 \((a,b),(b,c),(c,a)\)。令 \(J_\circ=J_aJ_bJ_c,\ L_\circ=J_\circ/\bar J_\circ,\ N_\circ=N_aN_bN_c\)。写
\[
 T_2=\{i:1\le i<p,\ i+[2i]_p<p\},\
 \Theta=\sum_{i\in T_2}\sigma_{i^{-1}},\
 S'=\sum_{i\in T_2}\widehat{i^{-1}}\bmod p^2,\qquad \widehat d=d^p\bmod p^2.
\]
由各对的精确 Jacobi 恒等式，有 \(L_\circ^p=((-1)^{j_0}\xi^S P)^\Theta\)。在 \(\ell^k\Vert M=|a-b|\) 处及其循环轮换，三个根理想的乘积具有同一个参考根模板 \((-1)^{j_0}w_0^{S\widehat d}\)，其中在不分歧环内取 \(w_0^p=z,\ \xi\mapsto z^d\)。把 \(L_\circ\) 的第 \(d\) 个值除去该模板按 \(\Theta\) 的乘积，写成 \(z^{j_\circ(d)}\bmod\ell^k\)。这是 \(L_\circ\) 的实际剩余值。上述定义也可直接用 \(\ell^{v_\ell(\Delta)}\)，因为 (1) 给这一精度的模板。

令 \(H_\ell(d)=j_\circ(2d)-j_\circ(d)\)。所有情形均有 \(SS'=0\bmod p\)。第二情形已证 \(S=0\)，第一情形则由底数 2、3 的 Wieferich 条件和无进位和公式得 \(S'=0\bmod p\)。取
\[
 2b=S S'(\widehat2-1)/p\bmod p,\qquad
 V=\xi^{-b}\frac{\sigma_2 J_\circ}{J_\circ},\qquad \eta=(2/p)^{j_0}.
\]
这里及以下 \((\,\cdot\,/p)\) 是 Legendre 符号，\(S=0\bmod p\) 时取整数代表零。对 \(\ell\ne p\) 及每个差分别有
\[
              (\sigma_d V)^2\equiv z^{H_\ell(d)},\qquad V^p\equiv\eta
                        \pmod{\ell^k}.                                       \tag{2}
\]
平方公式来自 \(V\bar V=1\) 和参考根。为核第二个符号，三个分子之积在 \(a=b\bmod\ell^k\) 时为
\[
       a(1+\xi)\,\xi (a+\xi c)(a+\xi^{-1}c).
\]
将最后一对共轭因子按 \(\Theta\) 相乘得到有理范数。任一半系的 \((1+\xi^i)\) 乘积是符号乘以 \(\xi^{\sum i/2}\)：去掉该单位根后为实，平方为 \(\Phi_p(-1)=1\)。\(j_0\) 份分母 \(1-\xi\) 则给二次 Gauss 因子 \(G^{-j_0}\) 和一次单位根。因此 \(J_\circ^p\) 此处为有理单位乘 \(G^{-j_0}\xi^{S S'/2}\)，一次相位也可由和复共轭相除读出。在 \(\sigma_2 J_\circ^p/J_\circ^p\) 中只剩 \(\eta\)。换到另两个差只需轮换。若用整个 \(\Delta\)，只有 3 可能同时整除多个差，(1) 给 \(V^{2p}=1\bmod3^{v_3(\Delta)}\)，上式先确定模 3 的符号，再由平方根的唯一提升恢复全重数。2 至多整除一对差。

记 \(m''=2\#\{i:p/6<i<p/4\},\ \delta=m''/(2e)\)。三个 \(N_w\) 两两互素。在 \(\lambda^j\Vert N_w\) 的上方，\(V\) 的赋值除以 \(j\) 是 \(1_{T_2}(2i)-1_{T_2}(i)\)，允许取向平移。正负非零标签共 \(m''\) 个，见[上稿式 (4)](FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md)。故 \(V-\eta\ne0\)，范数分母至多 \(N_\circ^{e\delta}\)，每个复绝对值至多 2。设 \(z_\ell=\#\{d:H_\ell(d)=0\}/e\)，则对上述任意 \(M\)，有一个独立于单个坐标理想谱大小的**抵消重数上界**
\[
               \prod_{\ell^k\Vert M,\ \ell\ne p}\ell^{kz_\ell}
                 \ \le\ 2N_\circ^\delta .                                   \tag{3}
\]
因为 \(H_\ell(d)=0\) 时 (2) 给 \(\sigma_d V=\eta\bmod\ell^k\)，这对 2 也成立。若 \(p\mid M\)，必为第一情形；分母在 \(\pi\) 为单位，故 \(v_\pi(P-1)=e v_p(M)+1\)（此时只一对差被 \(p\) 整除）。由 \(V^{2p}=P^{\Theta(\sigma_2-1)}\) 以及 \(V\equiv1\bmod\pi^2\)，\(V-1\) 至少深 \(e(v_p(M)-1)+1\)。因而 (3) 右边还可除以 \(p^{v_p(M)-1}\)。将此估计用于 \(M=|\Delta|\) 也成立。

## 3. 单一取向与三取向乘积同时非零

对 \(M=|a-b|\) 再取该对自身的二元 Jacobi 和 \(J^{(1)}=J(\psi,\psi)(I_c)\)。在 \(a=b\bmod\ell^k\) 有 \(D_{ab}\equiv (-1)^{1-\nu_{ab}}\xi^{\nu_{ab}-2r_{ab}}\)。用这个模板定义 \(j_1(d)\)。记 \(B_\ell(d)=3j_1(d)-j_1(3d)\)，令 \(\beta_p=(1+m'/e)/2,\ m'=2\#\{i:p/6<i<p/3\}\)。则
\[
       \prod_{\ell^k\Vert M,\ \ell\ne p}
              \ell^{k\#\{d:B_\ell(d)=0\}/e}\le 2N_c^{\beta_p}.               \tag{4}
\]
证明与[线性和上的固定符号比较](FERMAT_SPLIT_JACOBI_PHASES_AND_THREE_COORDINATES.md)相同，这里说明坐标差所需的变化。取 \(J^{(1)}\) 的群环幂 \(3-\sigma_3\)，除以 \(N_c\)，再以一次单位根去掉参考根。因为 \(3-\widehat3=0\bmod p\)，此修正在整个 \(M\) 上相同。此处 \(J^{(1)p}\) 模 \(\ell^k\) 的 Gauss 因子是 \(G^{\nu_{ab}-1}\)：分子给 \(a(1+\xi)\)，其半系乘积去掉单位根后为有理数。于是归一化比较元的 \(p\) 次幂为 \((-3/p)^{\nu_{ab}-1}\)，平方为 \(z^{B_\ell(d)}\)。赋值行 \(3\,1_C-1_{C'}-1\) 及范数分母与上稿一致，直接减这个固定符号即得 (4)。若 \(p\mid M\)，则 \(r_{ab}=1/2,\nu_{ab}=1\)，元的修正消失。\(D_{ab}-1\) 的深度为 \(ev_p(M)+1\)，因为 \(D_{ab}=f(a,b)\)。同 (3)，此时右边可另除以 \(p^{v_p(M)-1}\)。

定义 \(\lambda_\ell=\#\{d:B_\ell(d)\ne0,\ H_\ell(d)\ne0\}/e\)。由两个零集的并界得到
\[
 \prod_{\ell^k\Vert M,\ \ell\ne p}\ell^{k\lambda_\ell}
 \ \ge\ \frac{M}{4N_c^{\beta_p}N_\circ^\delta}
       \begin{cases}
         1,&p\nmid M,\\
         p^{v_p(M)-2},&p\mid M .
       \end{cases}                                                            \tag{5}
\]
二元行仍有上稿式 (10) 的乘数 \((3-3^t)(2^t-2)B_{p-t}/(p-t)\) 于奇权 \(t>1\)，权一消失。由实际相位的 Frobenius 协变性，\(B_\ell\ne0\) 强迫某个 \(t\) 满足 \(\ell^{t-1}=1,\ 2^{t-1}\ne1,\ 3^{t-1}\ne1\bmod p\)。因此 2、3 均不会成为 (5) 的见证。一个差的 \(\ell\ge5\) 素因子不整除 \(abc\)，也不能同时整除另一个差，否则三个坐标模 \(\ell\) 相等而其 \(p\) 次幂和为零，会有 \(\ell\mid3\)。

**严格性。** 置 \(\tau=\beta_p+3\delta=\tfrac12+(m'+3m'')/(2e)\)。\(N_c\le Z,\ N_\circ\le Z^3\)，且 \(Z>5^{p-1}\) 由[上稿第 3 节](FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md)给出。\(M=Z+x,Z+y\) 两项都大于 \(Z\)。当 \(p\ge200\)，\(e(1-\tau)\ge(p-54)/12\)，故 \(5^{e(1-\tau)}>4p\)。对 \(37\le p<200\) 逐项计算，均有 \(5^{e(1-\tau)}>4\)，且 \(2^{p-1}\not\equiv1\bmod p^2\)；这些指数已由底数 2 排除第一情形，第二情形三个差皆是 \(p\) 单位。因此对两个大差 (5) 严格超过一。

当 \(p\nmid xy\) 时，\(Z-x=L^p,\ Z-y=K^p\) 是整数幂，\(L>K>0\)，因为这两个坐标和的遗漏项均为 \(p\) 单位。于是
\[
 y-x=L^p-K^p\ge L^{p-1}\ge (Z/(2p))^{1-1/p}.
\]
末式用 \(x\le 2^{-1/p}Z\) 和 \((1-1/(2p))^p>1/2\)。在 \(p\ge200\) 时 \(5^{(p-1)(1-1/p-\tau)}>8p^2\)，可由上段的线性指数下界从 200 起比较；这使第三个差的 (5) 也严格超过一。对 \(37\le p<200\) 只须处理 \(p\mid Z\)，此时 \(x+y=n^p/p,\ n\ge p^3\)，故 \(Z>p^{3p-2}\)。对这段的非正则指数逐一有 \((3p-2)(1-1/p-\tau)>2\)，而 \(p^2>8p\)。因此在整个第一情形及 \(p\mid Z\) 的第二情形得到三颗两两不同的外部素。

## 4. 同一颗外部素须满足的开根条件

取 \(M=|a-b|,\ \ell\ge5,\ell\ne p,\ \ell^k\Vert M\)。在 \(\mathbf Z/\ell^k\) 令 \(\beta=-c/a\)，原方程给 \(\beta^p=2\)。下面各个 \(p\) 次幂结论都在这个**有理剩余环**中成立，因而也在 \(\mathbf Z_\ell\) 的相应单位类中成立。

* 若 \(p\nmid c\)，则 \(1-\beta\) 是 \(p\) 次幂。如果 \(p\mid a\) 或 \(p\mid b\)，则 \(p\) 自身也是 \(p\) 次幂。
* 若 \(p\mid c\)，则 \((1-\beta)/p\) 是 \(p\) 次幂。
* 若 \(p\nmid c(a-b)\)，则 \(\ell^{p-1}=1\bmod p^2\)。

证明。\(a+b\equiv2a,\ a+c\equiv b+c\equiv a(1-\beta)\bmod\ell^k\)。每个坐标和按遗漏坐标是否被 \(p\) 整除，分别是有符号的 \(p\) 次幂或其 \(1/p\) 倍。若 \(p\nmid c\)，由 \(2a\) 及 2 均为 \(p\) 次幂先得 \(a\) 为 \(p\) 次幂；另外两和至少一个为 \(p\) 次幂，故得第一条。若二者中有一项被比例 \(1/p\) 修正，二者同余立即给 \(p\) 为 \(p\) 次幂。若 \(p\mid c\)，\(2pa\) 是 \(p\) 次幂，而 \(a(1-\beta)\) 也是，二者相除再用 2 为 \(p\) 次幂。最后一条中 \(\nu_{ab}=1,\ A=\nu_{ab}-2r_{ab}=(a-b)/(a+b)\ne0\bmod p\)。全部 Jacobi 行中至少一行的权一乘数非零，故 \(L_j^p=D_{ab}^{\Theta_j}\) 在剩余域内使一个本原 \(p\) 次单位根成为 \(p\) 次幂，得所述同余。[权一乘数的直接证明](FERMAT_SPLIT_JACOBI_PHASES_AND_THREE_COORDINATES.md)

特别地，当 \(p\mid Z\)，(5) 在 \(Z+x,Z+y\) 给出的两颗不同外部素均为底数 \(\ell\) 的 Wieferich 情形，并在同一指定的 \(2\) 的 \(p\) 次根 \(\beta\) 上使 \(1-\beta\) 开根，也使 \(p\) 开根。这两颗素位于**线性差**；旧稿两个非线性齐次圆分因子的非平凡开根条件使用不同的剩余映射。[非线性因子的两个根式](FERMAT_SECOND_RADICAL_AND_BERNOULLI_DIGITS.md)

## 5. 在循环相位仍有变化的外部素上计数字符权

对每个 \(M=Z+x,Z+y\)，仅保留那些 \(H_\ell\) 非零的 \(\ell\ne p\)。令 \(\mathcal A_M\) 为相应单个坐标对 \((a,b)\) 的全部 Jacobi 行在这些素上可见的正则奇权 \(t>1\) 的并集。写 \(\mathcal I=\{t\ge3\text{ 奇}:t\le p-2,\ p\mid{\rm num}(B_{p-t})\}\)，且
\[
 r=\left\lfloor m(1-3\delta)\right\rfloor-b_0,\qquad
 b_0=\min\{b\ge1:5^{2b}\ge4p\}.
\]
则
\[
              p^{1+|\mathcal I|+|\mathcal A_M|}
              \ \ge\ D(m,r)=\sum_j2^j{m\choose j}{r\choose j}.                \tag{6}
\]
证明。沿用[上稿式 (9)](FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md) 的整群环提升。若格点球内两点在权一、\(\mathcal I,\mathcal A_M\) 上同像，取其非零差向量 \(w\)，有 \(\sum|w_i|\le2r\)。在 \(H_\ell\ne0\) 的每颗素，差向量归一化后的全局元 \(U_0\) 在全部嵌入上等于同一个符号模 \(\ell^k\)；此处参考根改为第 3 节的坐标差模板，权一已消去。故这些素幂之积至多 \(2N_c^{r/m}\)。未保留的非 \(p\) 素用 (3)，若 \(p\mid M\) 则用其含 \(p^{v_p(M)-1}\) 的加强。结果为 \(M\le4pN_\circ^\delta N_c^{r/m}\)。这与 \(M>Z,\ Z>5^e\) 矛盾，因为 \(3\delta+r/m\le1-b_0/m\)。故映射单射，计数得 (6)。

令 \(\mathcal B\) 为上稿式 (11) 的权集合，即权一、非正则权及使 \(2^{t-1}=1,\ 3^{t-1}=1,\ 2^{t+1}=1,\ 3^t=1+2^t\bmod p\) 中至少一项成立的奇权。每个大差在所保留素上的不同合格权至少为 \(\max(0,\lceil\log_pD(m,r)\rceil-|\mathcal B|)\)。对 \(p<10000\) 的 497 个非正则指数，直接用整数递推计算整个 \(D(m,r)\)，496 个所得下界严格为正。例如 \(p=37,157,683,8101,8317\) 分别至少有 \(3,14,6,509,629\) 个。这些计数是每个大差分别成立的；相应的不同素集合在 \(2,3,p\) 以外互不相交，合格权本身排除了 \(2,3\)。

还可强迫实际素在实圆分域完全分裂。将 \(\gcd((t-1)/2,m)>1\) 的权也加入 \(\mathcal B\)，记扩大后的集合为 \(\mathcal B'\)。如 \(D(m,r)>p^{|\mathcal B'|}\)，每个大差在保留的素上至少有一个合格权满足 \(\gcd(t-1,p-1)=2\)。由 Frobenius 协变，承载该权的素 \(\ell\) 满足 \(\ell\equiv\pm1\bmod p\)。在 \(p\mid Z\) 时，两处均可再用第 4 节，于是
\[
                 \ell\equiv\pm1\bmod p^2,\qquad \ell\ge2p^2-1 .
\]
最后用到 \(\ell\) 为奇数。上述整数判据对所检 497 个指数中的 91 个成立，包括 \(59,131,683,1091,9923\)。因此在这些指数的这个分支，两颗外部素各自在第二层实圆分域完全分裂，并同时满足第 4 节的有理开根条件。对任意 \(p\) 且 \((p-1)/2\) 为素数时，式 (5) 自身已经足够：每个出现的奇权 \(3\le t\le p-2\) 都有 \(\gcd(t-1,p-1)=2\)。

余下 \(p=257\) 可用[上稿第 4 节](FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md)的 \(E_2=(2-\sigma_2)(\sigma_2-1)(2\sigma_2-1)\) 替代第 3 节的二元检验。其一次矩为零模 \(p\)，故坐标差模板仍可作统一修正。\(d_2=16\mid d_3=256\)，所得非零权满足全部条件。用 (4) 的同一范数证明，指数换成 \(\delta(E_2)\)，与 (3) 相加的总指数为 \(\delta(E_2)+3\delta\)。该数严格小于一且 \(5^{e(1-\delta(E_2)-3\delta)}>4p\)，故在 \(H_\ell\ne0\) 的同一颗素上亦有合格权。

## 6. 第二情形中，差的素因子能在圆分塔中分裂多深

在任意第二情形取 \(p\mid w\)，其余两个带符号坐标记作 \(u,v\)。令 \(h=v_p(w)\ge3,\ t=w/u,\ M_u=|u-w|,\ M_v=|v-w|\)。写 \(n_q=v_q(M_u)-v_q(M_v)\)，取在单位根上为零的有理 \(p\) 进对数。则
\[
 \sum_q n_q\log_p q\equiv
       -2\sum_{\substack{1\le i\le p-2\\i\ {\rm odd}}}\frac{t^i}{i}
       \pmod {p^{ph-1}},\qquad
 v_p\!\left(\sum_q n_q\log_p q\right)=h.                                \tag{7}
\]
由 \(v_p(u+v)=ph-1\) 可将左边的商写成 \(-(1-t)/(1+t-(u+v)/u)\)。展开两个主单位的对数即得 (7)。第 \(p\) 次项深度为 \(ph-1\)，更高次数的项深度至少如此。右边第一项深度恰为 \(h\)，其他项均更深。

这两个差均为 \(p\) 单位，且每个差的遗漏坐标为 \(p\) 单位。第 4 节的权一证明在此也适用于 2、3，因为只需在 \(\mathbf F_{q^{\operatorname{ord}_p(q)}}\) 中对本原 \(p\) 次单位根开根。因此每个 \(q\mid M_u M_v\) 都有 \(d_q=v_p(q^{p-1}-1)\ge2\)。由 \(v_p(\log_p q)=d_q\)，至少一颗素满足
\[
                 2\le d_q+v_p(n_q)\le h,\qquad n_q\ne0 .                \tag{8}
\]
若最小深度小于 \(h\)，至少两项达到这个最小值。若 \(h=3\)，还有更强的**逐侧结论**。权一互反已给 \(u^{p-1}\equiv v^{p-1}\equiv1\bmod p^4\)。对 \(D=u,v\) 各有
\[
              \log_p M_D\equiv-w/D\pmod {p^4}.                          \tag{9}
\]
故每个 \(M_D\) 中，要么有一颗 \(q\) 使 \(d_q+v_p(v_q(M_D))=3\)，要么至少有两颗不同的 \(q\) 使 \(d_q=2,\ p\nmid v_q(M_D)\)。两种情况可以并存。[坐标的第四位同余及其互反证明](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

后一种情况逐颗产生另一组外部素。取 \(I_D^p=(w+\xi D)\)，在 \(q\mid D-w\) 处，\(\rho=\xi^{-2}(w+\xi D)/(w+\xi^{-1}D)\equiv\xi^{-1}\)。权一 Artin 公式在 \(j=1\) 给 \(\chi_D(q)=-\kappa_3(q)\ne0\)，因为 \(d_q=2\)；它同时给 \((q/I_D)_p\ne1\)。于是存在 \(\lambda\mid |\Phi^{\rm h}_{pq}(-w,D)|\)，在其指定素上 \(-w/D\) 的阶恰为 \(pq\)，且另一个单位坐标与 \(D\) 的比值不能再开 \(p\) 次根。固定 \(D\) 时，不同的 \(q\) 产生不同的 \(\lambda\)。[权一 Artin 公式 (2)、(3)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) · [齐次圆分因子的互反公式 (2)](FERMAT_CIRCULAR_UNIT_CANCELLATION_AND_EXTERNAL_ORDERS.md)

**排除小素贡献。** 在 \(p<10000\) 的非正则指数上，所有 \(p\) 都有 \(3^{p-1}\not\equiv1\bmod p^2\)，仅 \(3511\) 有 \(2^{p-1}\equiv1\bmod p^2\)。故除这个指数外，(8)、(9) 中的见证本身都至少为 5。在 \(p=3511\)，\(d_2=2\)。若 2 整除所考察的一个差，组成此差的两个带符号坐标为奇数，其和由费马方程被 \(2^p\) 整除，其差遂恰被 2 整除一次。另一个差为奇数。因此 2 贡献深度 2，(7) 迫使另一颗 \(q\ge5\) 也在深度 2 作非零贡献；对 (9) 可逐侧作此论证。综之，这 497 个指数在任意第二情形均需至少一颗 \(q\ge5\) 满足 (8)，在 \(h=3\) 时每个差都需一颗加权深度至多 3 的 \(q\ge5\)。两差共同的素只可能为 3，因而逐侧得到的两颗 \(q\ge5\) 互异。在 \(q\ge5\) 处，这些素同时满足第 4 节对 \(2,p,1-\beta\) 的开根条件。

式 (5) 限制实际相位，式 (8) 限制分裂深度，两式的见证素是否重合仍待证明。有限复算覆盖 (1) 的整系数恒等式、同一局部费马点的三个取向、三个差在 3 处的总重数、(7) 的截断精度、(9) 的首位、以及式 (6) 对所列指数的整数下界。所用局部点只检验相应恒等式。[复算程序](verify_fermat_cyclic_difference_primes.py)
