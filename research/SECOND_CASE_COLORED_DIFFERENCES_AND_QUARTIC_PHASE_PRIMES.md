# 第二情形非零方向的素因子下界

设 \(p\ge37,\ p\equiv1\bmod3\)，假设有本原非零整数点 \(a^p+b^p+c^p=0,\ p\mid c\)。取普通类秩六、奇权杯积像均为零时的 A 或 D 型。记 \(g=\gcd(a+b+c,ab+bc+ca)>0\)，\(V=a^{2p}+a^pb^p+b^{2p}\)，\(t\) 为 \(1+d\bmod p-1\) 在 \([2,p-3]\) 中的偶代表，\(\log\) 为自然对数。

**定理。** 有绝对常数 \(c_0>0\)，使 D 型的每颗有理素 \(q\mid V/g\) 都满足
\[
 q\ \ge\ c_0\,\frac{p^4}{(\log p)^{3/2}}.                       \tag{1}
\]
A 型的每颗这样的 \(q\) 满足
\[
 q\ \ge\ c_0\,\frac{p^4}{r_q(\log p)^{3/2}},\qquad
 r_q\in\left\{1,\frac{p-1}{\gcd(t,p-1)}\right\}.               \tag{2}
\]
这里 \(r_q\) 恰是 \(1-\xi^u,\ 1\le u<p\) 在 \(\mathbb F_q^\times/(\mathbb F_q^\times)^p\) 中占据的陪集数。两型的同一条必要条件还可统一写成
\[
 q\ \gg\ \frac{p^3\min(\operatorname{ord}_p2,\operatorname{ord}_p3)}
                   {(\log p)^{3/2}} .                            \tag{3}
\]
各式适用于全部重数。有限指数仍可同时保留显式的 \(q\ge2p^3+3p^2+1\)。式 (1) 在充分大的 \(p\) 上把这项三次下界提高到四次除以对数因子。[原有显式界，式 (5)](FERMAT_MASKED_MOMENTS_AND_SPLIT_PRIME_BOUNDS.md)

## 1. 从实际整数点确定陪集数

在第二情形 \(p\nmid Vg\)。整数因子分配给出 \(V/g=U_aU_bU_cM_aM_bM_cW\)，其素支撑恰是两坐标相位不全为零的素，包括三个轴与三个中点。对这些素固定一个本原 \(p\) 次根 \(\xi\in\mathbb F_q\) 及本原三次根 \(\rho\)。置
\[
 H=\langle\xi\rangle,\quad \Gamma=(\mathbb F_q^\times)^p,\quad
 \psi(z)=\log_\xi z^{(q-1)/p},\quad E(u)=\psi(1-\xi^u)
 \quad(u\in\mathbb F_p^\times).
\]
两型奇类群支撑都只含 \(d,-d\)。Herbrand–Ribet 定理将可能的不规则指标限制在 \(1-d,1+d\)。因而每个非零方向、包括中点的已有逐素定理给出
\[
 q\equiv1\bmod3p^2,\qquad \psi(p)=0,\qquad 1+\rho H\subset\Gamma .
                                                                    \tag{4}
\]
特别地 \(H,\mu_3,\{-1,1\}\subset\Gamma\)。三中心圆分乘积恒等式又将 \(E\) 的非平凡乘法特征限在偶不规则指标 \(k\)，且非零系数必须满足 \((2^k-1)(3^k-1)=0\bmod p\)。常数系数为零，因为 \(\sum_{u\ne0}E(u)=\psi(p)=0\)。[原整数分解及中点证明，式 (2)、(7) 及第 7 节](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md) · [乘积恒等式，第 5 节](FERMAT_THREE_CENTERS_AND_THIRD_HARMONIC_SUMS.md) · [A、D 谱](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

若该偶特征的实类群非零，素导子圆分单位在相应的秩一真单位格内有 \(p\) 整除的指数，故 \(e_k[1-\zeta_p]=0\) 于模 \(p\) 幂类中。此处 \(k\ne0\bmod p-1\)，投影已杀掉唯一分歧素的赋值。相应的 \(E\) 系数遂为零。A 型在 \(1-d\) 的实秩为二，D 型在 \(1-d,1+d\) 的实秩为二、一，故
\[
 E(u)=\kappa_q u^t,\qquad
 \begin{cases}
 \kappa_q=0 &\text{在 D 型},\\
 \kappa_q(2^t-1)(3^t-1)=0 &\text{在 A 型}.
 \end{cases}                                                      \tag{5}
\]
\(\kappa_q\ne0\) 时，幂映射在 \(\mathbb F_p^\times\) 上的像大小给出式 (2) 的第二个值。由 (5)，\(\gcd(t,p-1)\) 至少为 \(\operatorname{ord}_p2,\operatorname{ord}_p3\) 两者的较小者，得到从 (2) 到 (3) 的推论。若 \(\kappa_q=0\)，从 (1) 与两阶均小于 \(p\) 得到 (3)。[逐特征圆分单位指数及 D 型的幂类消失](SECOND_CASE_SINGLE_PRIME_FROBENIUS_IN_THE_UNRAMIFIED_GENUS_FIELD.md) · [Greither，圆分单位逐特征指数](https://aif.centre-mersenne.org/articles/10.5802/aif.1299/)

## 2. 平移子群的商集只遇到指定陪集

以下仅用有限域条件 (4) 与 \(r_q=|E(\mathbb F_p^\times)|\)。置 \(Y=1+\rho H\)，它有 \(p\) 个非零元素。对 \(u\ne v\)，令 \(\lambda=(1+\rho\xi^u)/(1+\rho\xi^v)\)。由 (4)，
\[
 \lambda\in\Gamma,\qquad
 1-\lambda=\frac{\rho\xi^v(1-\xi^{u-v})}{1+\rho\xi^v},\qquad
 \psi(1-\lambda)=E(u-v).                                         \tag{6}
\]
每个 \(u-v\ne0\) 均出现。因此 \(Y/Y\setminus\{1\}\) 落在 \(\lambda\in\Gamma,\ 1-\lambda\in\beta\Gamma\) 的恰 \(r_q\) 种陪集条件之并。

令 \(\mathcal E(B,C)\) 为 \(b_1c_1=b_2c_2\) 的有序解数。Shkredov 的命题 14 在 \(p^2<q\) 时给出
\[
 \sum_{c,d\in-\rho^{-1}H}\mathcal E(H-c,H-d)
     \ll p^4\log p .
\]
每个 \(H-c\) 都是 \(Y\) 的非零常数倍，相应各项等于 \(\mathcal E(Y,Y)\)。除以 \(p^2\)，再对商的表示数用 Cauchy–Schwarz，得
\[
 |Y/Y|\ge p^4/\mathcal E(Y,Y)\gg p^2/\log p .                   \tag{7}
\]
去掉 \(1\) 只改变绝对常数。此处明确用了命题允许两个非平凡陪集的形式。[Shkredov，式 (15)、命题 14](https://arxiv.org/pdf/1508.03814#page=8)

写 \(G=|\Gamma|=(q-1)/p\)、\(r=r_q\)。若 \(G^4r\ge q^3\)，由 \(G<q/p\) 直接得 \(q>p^4/r\)。若 \(G^4r<q^3\)，对 \(r\) 个系数对 \((1,\beta)\) 应用 Mit'kin 的引理。其第二个条件 \(r\le33^{-3}G^2\) 对充分大的 \(p\) 成立，因为 (4) 给 \(G\ge3p\)，且 \(r\le p-1\)。有限个较小 \(p\) 由减小 (1)–(3) 共用的绝对常数覆盖。引理给出
\[
 \sum_{\beta}\#\{(x,y)\in\Gamma^2:x+\beta y=1\}
       \ll (G^2r^2)^{1/3}.
\]
由 (6) 左侧至少为 \(|Y/Y|-1\)。代入 (7) 得 \(G\gg p^3/(r(\log p)^{3/2})\)，遂得 (1)、(2)。当 \(r=1,\ \kappa_q=0\) 时，也可以直接由 \(H-H\subset\Gamma\cup\{0\}\) 应用 Shkredov 的定理 16；若 \(G\ge q^{3/4}\)，则已有 \(q>p^4\)。[Mit'kin 引理及单陪集定理，Shkredov 引理 13、定理 16](https://arxiv.org/pdf/1508.03814#page=8)

## 3. 两个平移陪集及 A 型的四次界

只假设 (4)，令 \(Y'=1+\rho^2H\subset\Gamma\)，后一个包含关系由 \(1+\rho^2x=\rho^2x(1+\rho x^{-1})\) 得到。写
\[
 P(u)=\psi(1-\rho\xi^u),\qquad k_2=\operatorname{ord}_p(-2).
\]
对 \(u,v\in\mathbb F_p\) 取 \(\lambda=(1+\rho\xi^u)/(1+\rho^2\xi^v)\)，这时 \(\lambda\in\Gamma\)，且
\[
 \psi(1-\lambda)=P(v-u).
\]
这是因为分子之差为 \(\rho^2\xi^v(1-\rho^2\xi^{u-v})\)，括号的读数为 \(P(v-u)\)。两个陪集 \(\rho H,\rho^2H\) 不交，因而 \(\lambda\ne1\)，且 \(v-u=0\) 也要计算。命题 14 现对 \(c\in-\rho^{-1}H,\ d\in-\rho^{-2}H\) 求和，得到与 (7) 相同的 \(|Y/Y'|\gg p^2/\log p\)。前节的 Mit'kin 计数可将 (2) 的分母 \(r_q\) 替换为 \(|P(\mathbb F_p)|\)。

由 \((1-\rho z)(1+\rho z)=1-\rho^2z^2\) 及 (4)，有 \(P(u)=P(-2u)\)。因此 \(|P(\mathbb F_p)|\le 1+(p-1)/k_2\)，得到
\[
 q\gg\frac{p^3\,\operatorname{ord}_p(-2)}{(\log p)^{3/2}}.       \tag{8}
\]
式 (8) 可用于 (4) 成立的每颗素。例如第二情形任意 \(|J|\le3\) 的指数均可在 \(V/g\) 的全部素上使用，毋须假定普通类秩六。若 \(k_2\) 是偶数，则 \(-1\in\langle-2\rangle\)，故 \(P(u)=P(-u)\)。对 \(u\ne0\)，分解 \(1-z^3=(1-z)(1-\rho z)(1-\rho^2z)\) 给出
\[
 2P(u)=P(u)+P(-u)=E(3u)-E(u).
\]
特别地，A 型若 \(3^t=1\bmod p\) 且 \(k_2\) 为偶数，则所有 \(u\ne0\) 有 \(P(u)=0\)。即便 \(P(0)\ne0\)，仍有 \(|P(\mathbb F_p)|\le2\)，故 (1) 的界对其全部非零方向素成立，可将绝对常数减半。

**明确的剩余类族。** 在 \(p\equiv1\bmod3\) 中，以下任一条件即使 A、D 均满足四次界。

1. \(2,3\) 都不是模 \(p\) 的三次剩余。
2. \(2\) 不是三次剩余，且 \(p\equiv5,7\bmod8\)。

事实上 \(t\equiv2\bmod3\)。若 \(b\) 非三次剩余，则 \(3^{v_3(p-1)}\mid\operatorname{ord}_p b\)，故 \(b^t\ne1\bmod p\)。第一条由 (5) 得 \(\kappa_q=0\)。第二条若 \(\kappa_q\ne0\)，则 \(3^t=1\)；这两种模八类同时给 \(({-2}/p)=-1\)，故 \(k_2\) 为偶数，可应用上段。

两条件之并在 \(p\equiv1\bmod3\) 的素数中具有相对密度 \(5/9\)。令 \(F=\mathbb Q(\rho)\)。\(2,3\) 在 \(F^\times/F^{\times3}\) 独立，因为 \(2\) 处赋值为一，而 \(3\) 处的 \(3\) 赋值为二。故 \(F(\sqrt[3]2,\sqrt[3]3)/F\) 为次数九的 Kummer 扩张，与次数四的 \(F(\zeta_8)/F\) 线性无交。Chebotarev 给出两个立方特征独立均匀，且与模八类独立；换掉 \(F\) 上的素只会同时取反立方特征，不改变是否为零。第一条概率为 \(4/9\)，第二条中新添 \(2\) 非立方、\(3\) 为立方且处于两个模八类，概率为 \(1/9\)。这是显式充分条件的密度。其它素也可能满足四次界。

## 4. 密度一的指数与实际整数高度

在全体素指数中有一个相对自然密度为一的集合，使其每个充分大的 \(p\) 均有
\[
 \min(\operatorname{ord}_p2,\operatorname{ord}_p3,\operatorname{ord}_p(-2))>
           \frac{\sqrt p}{\log\log(3p)} .
\]
固定 \(b=2,3,-2\)。若 \(\sqrt X<p\le X\) 违反相应不等式，则 \(p\) 整除 \(\prod_{1\le j\le J}|b^j-1|\)，其中可取 \(J=\lfloor\sqrt X/\log\log(3\sqrt X)\rfloor\)。该正整数的对数为 \(O(J^2)\)，每个不同素因子贡献至少 \((\log X)/2\)。故例外数为 \(O(X/((\log X)(\log\log X)^2))\)，另加 \(p\le\sqrt X\)，与素数定理比较即得。交于 \(p\equiv1\bmod3\) 的素数仍有该剩余类中的相对密度一。因而在此集合里的 A、D 候选指数，乃至其中任何 \(|J|\le3\) 的第二情形候选指数，其每颗实际非零方向素均满足
\[
 q\gg\frac{p^{7/2}}{(\log p)^{3/2}\log\log(3p)}.                 \tag{9}
\]
这是在全体素指数或指定算术级数内的密度陈述。A 型指数自身的分布仍是另一问题。

令 \(H_0=\max(|a|,|b|,|c|)\)。对任意一条 \(U_i=w^{p^e}>1,\ w\in\mathbb Z_{>0},\ e\ge1\) 的幂轴，取 \(w\) 的一个素因子 \(q\)。由 \(U_i=(j^2+jl+l^2)/g\) 得 \(3H_0^2\ge g q^{p^e}\)。特别地 D 型必有
\[
 H_0\ \ge\ \sqrt{g/3}
       \left(c_0\,p^4/(\log p)^{3/2}\right)^{p^e/2}.             \tag{10}
\]
A 型可用 (3)、(8) 或 (9) 的统一底数。在第 3 节的两个剩余类族或某条轴全部 \(\kappa_q=0\) 时同样可用 (10)。更一般地设 \(\Omega(V/g)=\sum_{q\mid V/g}v_q(V/g)\)，把各素的 (2) 按原重数相乘，得到
\[
 \frac Vg\prod_{q\mid V/g} r_q^{v_q(V/g)}
   \ \ge\ \left(c_0\,p^4/(\log p)^{3/2}\right)^{\Omega(V/g)}.
\]
这里明确排除了零向量单独贡献的 \(g\)。要从 (10) 推出费马矛盾，仍需要同一分支的高度上界，或必须出现小素的独立论证。[幂轴定义与原重数的分解](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

## 5. 有限域复算

取旧稿的 \(p=5\) 局部例子 \(q=289951,3345451,4760251\)，逐对核验 (6)，再遍历命题 14 用到的 \(25\) 对平移。三例的商集都含 \(21\) 个值，乘法能量都是 \(45\)。按核验程序给出的 \(\xi\) 取对数，\(E\) 值集合依次为 \(\{2\},\{0\},\{0\}\)。三例跨两行的商集各含 \(25\) 个值，能量各为 \(25\)，\(P\) 值集合则是 \(\{0\},\{0\},\{0,3\}\)。第三例的 \(E=0\)、\(P(0)=3\) 验证了第 3 节需要单留 \(u=0\)。第一例也说明仅有 \(r_q=1\) 本身允许非零常值，实际费马方向在第 1 节另用了 \(\psi(p)=0\)。这些例子检验有限域步骤，未代入 A、D 的类群假设。[有限域逐项核验](verify_colored_differences_and_quartic_phase_primes.py)
