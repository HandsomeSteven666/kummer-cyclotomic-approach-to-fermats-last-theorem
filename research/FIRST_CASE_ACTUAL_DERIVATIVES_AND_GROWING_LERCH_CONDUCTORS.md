# 从实际导数得到随原素增长的 Lerch 分母

设奇素数 \(p\) 是假想第一情形反例的指数，\(G\) 为它的负坐标比轨道。设在一个整数 \(L<p\) 之前（含 \(L\)），对每个 \(u\in G,\ 1\le k\le L,\ 0\le j<k\) 均有实际导数 \(W_{j,k}(u)=0\)。写 \(\ell_1(V)=\sum_{i=1}^{p-1}V^i/i\in\mathbb F_p[V]\)。以下为【本稿推导】。

**定理。** 若 \(G\) 含有精确阶 \(d\) 的 \(t\)，则对以下各塔中每个满足 \(K_d q^a\le L\) 的 \(a\ge0\)，有 \(V^{d q^a}-1\mid\ell_1(V)\)。等价地，\(M=dq^a\) 的全部 Lerch 区间均满足
\[
  \sum_{kp/M<r<(k+1)p/M}r^{-1}=0\bmod p,\qquad 0\le k<M .
\]

| \(d\) | \(q\) | \(K_d\) |
|---:|---:|---:|
|5|3|2|
|8|3|3|
|10|3|3|
|12|5|5|

四种阶都在经典引理 13 排除的 \(3,4,6\) 之外。若原点任一坐标的精确阶为 \(d\)，对上述定理及下文全部推论，可取
\[
                    L_d(p)=\left\lfloor
                         \sqrt{\frac{\log p}{2\varphi(d)}}\right\rfloor. \tag{0}
\]
为证，令 \(N\) 是整个轨道中第一个出现非零实际导数的分母，\(h=\varphi(N)\)。共同首败存在，且在它的实际承载坐标上普通与混合行有同一个核。取阶为 \(d\) 的坐标的本原圆分提升 \(\zeta_d\)；对应承载坐标的复提升是它的某个重排。各重排共用射影高度 \(H_d=\varphi(d)^{-1}\sum_{j\in U_d}\log\max(1,|1-\zeta_d^j|)\le\log2\)。在该承载重排上选特征零非零极大子式，实际素位的整范数界给
\[
              \log p\le \varphi(d)(h\log h/2+2NhH_d)<2\varphi(d)N^2 .
\]
这里只在同一个 \(N\) 上使用原核，允许阶为 \(d\) 的坐标与承载坐标不同。最后的不等式用 \(h\le N,\ \log N\le N\) 和 \(1/2+2\log2<2\)。故 (0) 中每个分母都严格小于 \(N\)。例如四行中都有 \(\varphi(d)=4\)，只要 \(K_dq^a\le\sqrt{\log p/8}\)，全部 Lerch 区间即消失。固定 \(d\) 时这给平方根量级的增长。[无条件存在共同首败](FIRST_CASE_NONRESONANT_PRIME_BASES_AND_UNCONDITIONAL_FIRST_FAILURE.md) · [承载重排上的射影子式估计，§1](FIRST_CASE_HEIGHT_OF_A_LIFTED_ORBIT_AND_COMPOSITE_EXPONENT_COUNTS.md) · [特征零全参数定理](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

## 1. 由根的所有实际导数转到圆分单位

在特征 \(p\) 的 \(Z^{p-1}=0\) 截断环中，可取指数级数到 \(p-2\) 次。若 \(y^k=u\ne1\)，有限几何和给
\[
 \sum_{j=0}^{k-1}y^j W_{j,k}(u)
 =\left(\frac{d}{dZ}\right)^{p-2}_{Z=0}\frac1{1-y e^Z}
 =\frac{\ell_1(y)}{1-y^p}.                                                \tag{1}
\]
最后一步用 \(\sum_{i=0}^{p-1}(y e^Z)^i/(1-y^p)\) 及 \(i^{p-2}=1/i\)（\(p\nmid i\)）。同一个分母的全部 \(W\) 消失与 \(\ell_1(y)=0\) 在全部 \(y^k=u\) 处成立等价，逆向用可分多项式的 \(k\) 个互异根和次数小于 \(k\)。

对一般的 \(d>2\)，置 \(K_d=\max_{a\in(\mathbb Z/d)^\times}\min([a]_d,[-a]_d)\)。取任意本原 \(dn\) 次根 \(y\)，其中 \(p\nmid dn\)。\(y^n\) 本原 \(d\) 次，故某个 \(1\le k\le K_d\) 使 \(y^{nk}=t\) 或 \(t^{-1}\)。两者都在原轨道里，故 \(nK_d\le L\) 时用 (1) 得 \(\ell_1(y)=0\)。此步适用于任意 \(d\)，不要求 \(d,n\) 互素。它使用整段真实低分母，可以由 \(t\) 与 \(t^{-1}\) 到达其他原始幂。

在 \(p\) 进非分歧圆分域提升 \(y\) 为同阶单位根 \(\eta\)，算术 Frobenius \(\sigma\) 将其送到 \(\eta^p\)。二项展开给
\[
 (1-\eta)^p-(1-\eta^p)\equiv-p\ell_1(\eta)\pmod {p^2}.
\]
非分歧整数环的单位唯一写成 Teichmüller 单位乘 \(1+pu\)。因此 \(v^p\equiv\sigma(v)\bmod p^2\) 等价于 \(v\) 在当地是 \(p\) 次幂。所有本原 \(dn\) 次根都在前一段覆盖，结论对每颗 \(p\) 上素同时成立。[同余与 Lerch 区间的 Fourier 判据](FIRST_CASE_LERCH_EXTENSIONS_AND_CLASS_CHARACTERS.md)

## 2. 从本原根下降到每个因子

在含所有所需单位根的一个有限非分歧 \(p\) 进域中，记 \(c_m(i)\) 为 \(1-\zeta_m^i\) 在单位模 \(p\) 次幂群中的加法类，\(i\in U_m,\ m>1\)。有 \(c_m(-i)=c_m(i)\)，因为两者相差单位根因子。若素数 \(l\ne p\)，本原 \(lm\) 次根的类已全为零，则

* \(l\mid m\) 时，本原 \(m\) 次根的全部 \(l\) 次根都有阶 \(lm\)，由 \(\prod_{z^l=y}(1-z)=1-y\) 得 \(c_m(i)=0\)。
* \(l\nmid m\) 时，惟有一颗 \(l\) 次根的阶为 \(m\)，同式得 \(c_m(i)=c_m(i/l)\)。若 \(\langle-1,l\rangle=U_m\)，这些类全相等。其和是有理数 \(\Phi_m(1)\) 的类。只要 \(p\nmid\varphi(m)\) 且该有理数当地为 \(p\) 次幂，所有类即为零。

下列模数只含 \(2,3,5\) 的素因子。原点的底数 \(2,3,5\) 均满足 Wieferich 同余，故 \(\Phi_m(1)\) 对每个所用 \(m>1\) 都满足要求：它在素数幂时是底素，其他时候是一。这里 \(p>5\)，\(p\nmid\varphi(m)\)。[第一情形的小底数判据](FIRST_CASE_THREE_ORDERS_AND_GENERALIZED_WIEFERICH_BASES.md)

先由 §1 对 \(0\le j\le a\) 得本原 \(d q^j\) 层的消失。下列说明覆盖每个除数；遇到模数一便终止，且 \(\ell_1(1)=0\)。

* \(d=5\)。从 \(5v\) 去掉五得到 \(v=3^j\)。\(5\) 生成 \(U_{3^j}\)，因为模三阶为二，且 \(v_3(5^2-1)=1\)。
* \(d=8\)。依次从 \(8v\) 降至 \(4v,2v,v\)，\(v=3^j\)。最后一步用 \(2\) 生成 \(U_{3^j}\)，由 \(v_3(2^2-1)=1\)。
* \(d=10\)。从 \(10v\) 去二得到 \(5v,\ v=3^j\)。在 \(j\ge1\) 时 \(2\) 在 \(U_{5v}\) 的阶为 \(\operatorname{lcm}(4,2\cdot3^{j-1})=4\cdot3^{j-1}\)，恰为群阶的一半。要在模五成为 \(-1\)，幂指数为偶数，而在模三成为 \(-1\) 须为奇数，故补入 \(-1\) 生成全群。\(j=0\) 直接用模五本原根二。再去五得到 \(v\)，与第一种相同。对本原奇阶 \(v>1\) 的根 \(\eta\)，\(1+\eta=(1-\eta^2)/(1-\eta)\) 给出 \(2v\) 层；\(v=1\) 用底数二。
* \(d=12\)。写 \(v=5^j\)。从 \(12v\) 去二得到 \(6v\)；去三则得 \(4v\)。后一断言在 \(j\ge1\) 用 \(3\) 模四阶二、模 \(5^j\) 阶 \(4\cdot5^{j-1}\)（\(v_5(3^4-1)=1\)），两边达到 \(-1\) 所需指数奇偶相反。因此 \(\langle3,-1\rangle=U_{4v}\)。在 \(6v\) 上去二可得 \(3v\)，同理用 \(2\) 模三阶二、模 \(5^j\) 阶 \(4\cdot5^{j-1}\)。从 \(4v\) 去二得 \(2v\)，再去二得 \(v\)，用 \(2\) 生成 \(U_{5^j}\)。在 \(j=0\) 两个小群 \(U_4,U_3\) 均由 \(-1\) 生成。

所有 \(M=dq^a\) 次根都已覆盖。在 \(\ell_1\bmod(V^M-1)\) 中，次项 \(V^{[-kp]_M}\) 的系数是第 \(k\) 个 Lerch 区间的倒数和除以 \(M\)：以 \(i=Mr-kp\) 直接代入即可。因此可分性给定理的全部齐次同余。这一步同时适用于每个 \(M\) 的因子。

## 3. 两层计入的广义 Bernoulli 数与类数

对表中任一 \(e\ge2,\ K_dq^e\le L\)，令 \(E_e=\mathbb Q(\zeta_{pdq^e})\)。有
\[
 v_p\bigl(h^-(E_e)/h^-(E_{e-1})\bigr)
                  \ \ge\ 2\big(\varphi(q^e)-\varphi(q^{e-1})\big)
                  =2(q-1)^2q^{e-2}.                                       \tag{2}
\]
证明如下。任取本原导子 \(q^e\) 的 \(\chi\)，再任取模 \(d\) 的 \(\psi\) 满足 \(\psi(-1)=\chi(-1)\)。\(\varphi(d)=4\)，故恰有两个这样的 \(\psi\)。令 \(\eta=\chi\psi^*\)，其中 \(\psi^*\) 取本原代表，\(m\) 为 \(\eta\) 的实际导子。它是 \(dq^e\) 的因子。该模数各区间消失，故所有前缀 \(H_{\lfloor ap/m\rfloor}\) 模 \(p\) 为零。对非平凡偶字符 \(\eta\)，幂和公式给
\[
  \sum_{a\in U_m}\eta(a)H_{\lfloor ap/m\rfloor}
  \equiv \frac{\eta(p)^{-1}m^{2-p}}{p-1}B_{p-1,\eta}\pmod p.
\]
其中 \(B_{p-1}(x)-B_{p-1}\) 在 \(p\) 整，非平凡字符消掉常数，且 \(p-1\) 偶，故可用反射与 \(a\mapsto[pa]_m\) 换标。于是 \(B_{p-1,\eta}=0\bmod p\)。[前缀与 Bernoulli 的幂和公式](FIRST_CASE_MIXED_CARRIES_AND_HALF_SUMS.md)

令 \(\omega_p\) 为模 \(p\) 的 Teichmüller 字符。还有 \(B_{1,\eta\omega_p^{p-2}}\equiv B_{p-1,\eta}/(p-1)\bmod p\)。为包括端点，令 \(G(s)=\sum_{i=0}^{p-1}(s+mi)\omega_p(s+mi)^{p-2}/(pm)\)，在非单位上将字符延拓为零。函数 \(G(s)-G(0)\) 周期为 \(p\)，步长 \(m\) 的差分是 \(\omega_p(s)^{p-2}\)。所以它整，模 \(p\) 等于 \(m^{p-2}(B_{p-1}(s/m)-B_{p-1})/(p-1)\)，二者在零及步长差分都相同。乘 \(\eta(s)\) 求和即得同余。

因而每对 \((\chi,\psi)\) 给一个不同的本原奇字符 \(\eta\omega_p^{p-2}\)，其一次 Bernoulli 因子有正整数 \(p\) 进估值。这些均在 \(E_e\) 的相对类数中新添。其余新添奇因子也在 \(p\) 处整：导子不含 \(p\) 时直接成立，含 \(p\) 时其非平凡 \(q^e\) 部分的字符和为零，按模 \(p\) 的剩余类合并分子即见能约去分母中的 \(p\)。单位根数之比为 \(q\)，Hasse 单位指数至多二，均为 \(p\) 单位。相对类数公式给 (2)。[相对类数公式，定理 9.15](https://tlovering.wordpress.com/wp-content/uploads/2015/02/cyclotomic-fields-and-flt9.pdf#page=53)

## 4. 首败层上实际向量的全部非平凡字符系数

设 \((n,d)=1,\ p\nmid n,\ t\) 有阶 \(d\)，记 \(X=t^{-1/n}\in\mu_d,\ \Omega=X^{-1}\)。用 \(p\) 进同阶单位根提升 \(t,\Omega\) 及所需字符。对任一非平凡 \(\chi\bmod n\)，原归一列的 Fourier 系数是
\[
 C_{\chi,n}=\sum_{j\in U_n}\chi(j)\Omega^j W_{j,n}(t).
\]
以下公式也适用于没有低层消失的单个分母。每个 \(\psi\) 取遍模 \(d\) 的字符，写 \(f\mid d\) 为其本原导子，并以同一字母记本原字符；\(\tau_f(\bar\psi)=\sum_{b\in U_f}\bar\psi(b)(t^{d/f})^b\)，\(f=1\) 时取一。定义 \(B^{[nf]}_{p-1,\chi\psi}\) 按模 \(nf\) 的单位求和，保留 \(\chi\) 可能有的非本原性。则在同一 \(p\) 上素处
\[
 C_{\chi,n}=
 \sum_{\substack{\psi\bmod d\\\psi(-1)=\chi(-1)}}
 \frac{\chi(d/f)(d/f)^{-1}\tau_f(\bar\psi)}{\varphi(f)\,\psi(n)}
 \prod_{\substack{l\mid d\\l\ {\rm prime},\ l\nmid f}}
       \frac l{l-1}\left(1-(\chi\psi)(l)^{-1}\right)
 \ B^{[nf]}_{p-1,\chi\psi}\pmod p .                                      \tag{3}
\]
每个所用非平凡乘性字符的 Bernoulli 数均整，因为 \(\chi\) 的素支撑与 \(f\) 互素、\(\chi\) 非平凡，常数项总被消掉。非零 Gauss 和为当地单位，因其与对偶 Gauss 和之积为 \(\psi(-1) f\)。因此式中一个扭转不可见恰在所列 Euler 因子之一为零时。

为证，先在特征零把 \(C_{\chi,n}\) 的生成函数合并为周期序列 \(\chi(v)\Omega^v\)：
\[
 \sum_{j\in U_n}\frac{\chi(j)\Omega^j e^{jZ}}{1-t e^{nZ}}
 =\frac{\sum_{v=1}^{nd}\chi(v)\Omega^v e^{vZ}}{1-e^{ndZ}} .
\]
右侧在零的表面极点可消去。取 \(p-2\) 阶导数，相当于取
\(- (nd)^{p-2}\sum_v\chi(v)\Omega^v B_{p-1}(v/(nd))/(p-1)\)。按 \(\gcd(v,d)=d/h\) 展开：每个 \(h\mid d\) 给倍率 \(\chi(d/h)(d/h)^{p-2}\)，剩下是模 \(nh\) 的单位和；加性根权在 \(U_h\) 上作乘性 Fourier 展开，每个 \(\psi_h\) 的倍率为 \(\tau_h(\bar\psi_h)/(\psi_h(n)\varphi(h))\)。若 \(\psi_h\) 由本原 \(f\) 诱导，这个 Gauss 和在 \(h=fa,\ (a,f)=1,\ a\) 平方自由时等于 \(\mu(a)\bar\psi(a)\tau_f(\bar\psi)\)，其余为零。这由单位指示函数容斥，将加性根按模 \(f\) 分组即得。相应广义 Bernoulli 数为 \(B^{[nf]}_{p-1,\chi\psi}\prod_{l\mid a}(1-(\chi\psi)(l)l^{p-2})\)，由分配公式或同一容斥得到。把 \(a\) 的平方自由选择逐素相乘，单素倍率为
\[
  1-\frac{(\chi\psi)(l)^{-1} l^{2-p}}{l-1}
                 (1-(\chi\psi)(l)l^{p-2})
 =\frac{l}{l-1}(1-(\chi\psi)(l)^{-1}l^{1-p}).
\]
用 \(l^{p-1}=1\bmod p,\ -1/(p-1)=1\bmod p\) 即得 (3)。全部整数分母 \(d,n,\varphi(d)\) 都是 \(p\) 单位。

特别若 \(d\) 是素数，(3) 化成
\[
 (d-1) C_{\chi,n}=(\chi(d)-1)B^{[n]}_{p-1,\chi}
       +\sum_{\psi\ne1}\frac{\tau_d(\bar\psi)}{\psi(n)}
                     B^{[nd]}_{p-1,\chi\psi}\pmod p ,
\]
其中奇偶不符的 Bernoulli 数本来就为零。当 \(d=5,\chi\) 偶且 \(\chi(5)=1\) 时，恰只剩模五二次字符的一个非零倍数。这一区分在实际首败层上仍有效：把这些已知系数代入完整混合矩阵，相当于直接检验原导数向量。假设存在某个抽象核向量并未要求它具有这些特定系数。

**在连续低分母上分出各个扭转。** 若 \(n=q^e,\ (q,d)=1\)，同一非平凡 \(\chi\) 升到 \(q^{e+i}\) 后，(3) 中每个 Bernoulli 数的素支撑不变，分配公式使其数值不变。各项随 \(i\) 的变化只有几何因子 \(\psi(q)^{-i}\)。若 \(q\) 的像生成 \(U_d/\{\pm1\}\)，同奇偶性的不同 \(\psi\) 在 \(q\) 上取不同值。故只要连续的 \(\varphi(d)/2\) 个层均有原 \(W\) 消失，Vandermonde 行列式就逐个迫出 (3) 中所有可见的 \(B^{[nf]}_{p-1,\chi\psi}\) 在同一上素为零。更精确可用系数非零的项数代替 \(\varphi(d)/2\)。这项反演只使用同一实际坐标及其不同低分母。

复算在含有全部所需字符值的有限域中检验了 37 个商环恒等式 (1) 和 151 个非平凡 Fourier 系数 (3)，其中 7 个 Euler 系数确实为零；另逐项核对了四种塔在前六层使用的 42 个群生成条件。[实际导数、全部扭转与圆分下降的复算](verify_first_case_actual_derivatives_and_growing_lerch_conductors.py)

## 5. 任一固定坐标阶在任一固定素幂塔上强迫增长

设原轨道中有阶 \(d\ge2\) 的 \(t\)（\(K_2=1\)）。任选固定素数 \(q\ne p\)，容许 \(q\mid d\)。写 \(d=cq^b,\ (c,q)=1\)，取 \(e\ge\max(2,b)\)，在 \(q=2\) 时再取 \(e\ge3\)。置
\[
 s_l=v_q(l^{q-1}-1)\ (q\text{ 奇}),\qquad
 s_l=v_2(l^2-1)\ (q=2),\qquad l\mid c\ \text{为素数}.
\]
假定 \(K_d q^{e-b}\le L,\ q^e<p\)。当 \(c>1\) 时再要求
\[
                     e>v_q(\varphi(c))+\max_{l\mid c}s_l .                \tag{4}
\]
则对每个本原 \(\chi\bmod q^e\)、每个 \(\psi\bmod c\) 且 \(\chi(-1)=\psi(-1)\)，有
\[
                         B_{p-1,\chi\psi^*}=0\bmod p .                    \tag{5}
\]
其中 \(\psi^*\) 取本原代表。对 \(c=1\) 用平凡字符，(4) 可省去。对 \(F_e=\mathbb Q(\zeta_{pcq^e})\) 从而有
\[
  v_p(h^-(F_e)/h^-(F_{e-1}))
              \ge \frac{\varphi(c)}2(q-1)^2q^{e-2}.                       \tag{6}
\]
固定 \(d,q\)，下限 (4) 为常数，(0) 保证对所有
\[
            q^e\le\frac{q^b}{K_d}\sqrt{\frac{\log p}{2\varphi(d)}},
            \qquad q^e<p,
\]
只要达到该下限，(5)、(6) 均成立。随着假想反例素指数 \(p\) 增大，所覆盖的最大 \(q^e\) 至少有 \(\sqrt{\log p}\) 的量级，容许常数依赖 \(d,q\)。§2 四个塔还给全部区间直接消失。

由 §1 对 \(M=cq^e=dq^{e-b}\) 得每个本原 \(M\) 次根 \(\eta\) 都有 \(\ell_1(\eta)=0\)。若 \(c=1\)，反复以 §2 第一项作 \(q\) 次范数，得到每个本原 \(q^j\) 次根、\(1\le j\le e\) 的同一结论，故全部 Lerch 区间消失，(5) 由 §3 的前缀公式得到。

设 \(c>1,\ n=q^e\)。取本原 \(n\) 次根 \(\xi\)，让 \(\Omega\) 遍历每个本原 \(c\) 次根，置 \(u=\Omega^n\)，它未必在原轨道。考虑实际导数的多项式
\[
                   P_\Omega(Z)=\sum_{j=0}^{n-1}\Omega^j W_{j,n}(u)Z^j.
\]
当 \(k\in U_n\) 时 \(\Omega\xi^k\) 恰有阶 \(M\)，故 (1) 给 \(P_\Omega(\xi^k)=0\)。这一小部分频率已经足够，因为对本原 \(\chi\bmod q^e\)，若 \(q\mid k\)，则 \(\sum_{j\in U_n}\chi(j)\xi^{-kj}=0\)：乘以一个 \(1\bmod q^{e-1}\) 而 \(\chi\) 非平凡的单位即知。作加法 Fourier 反演得
\[
  \sum_{j\in U_n}\chi(j)\Omega^jW_{j,n}(u)
       =n^{-1}\sum_{k\bmod n}P_\Omega(\xi^k)\sum_{j\in U_n}\chi(j)\xi^{-kj}=0 .
\]
现在对每个本原 \(c\) 次根基点 \(u\) 都能用 (3)，把其中 \(d\) 换为 \(c\)。以 \(u\mapsto u^v,\ v\in U_c\) 改变基点，每一项的 Gauss 和只多乘 \(\psi(v)\)。\(p\nmid\varphi(c)\)，所以正交性单独消去全部可见扭转。

这里 \(q^e<p,\ c\mid p-1\)，所以 \(p\nmid\varphi(q^e)\varphi(c)\)，字符根单位在约化时保持阶。若某条 \(\psi\) 不可见，则某颗 \(l\mid c,\ l\nmid f_\psi\) 有 \(\chi(l)\psi(l)=1\)。但在 \(q\) 奇时 \(\chi(l^{q-1})\) 有精确阶 \(q^{e-s_l}\)，在 \(q=2\) 时 \(\chi(l^2)\) 有精确阶 \(2^{e-s_l}\)。这是因为本原字符在 \(1+q\mathbb Z/q^e\)（二进时取 \(1+4\mathbb Z/2^e\)）这个循环子群上忠实，单位的阶由其与一之差的赋值给定。因 (4)，该阶超过 \(\psi(l)\) 可能的 \(q\) 部分，矛盾。所有扭转可见，得到 (5)。在 \(c=2\) 时同一正交论证只涉及一条偶字符，仍成立。

在 \(c>2\) 时，对每个 \(\chi\) 恰有 \(\varphi(c)/2\) 条 \(\psi\)。在 \(c=1,2\) 时，\(\psi\) 只有平凡字符，但恰有一半本原 \(\chi\bmod q^e\) 为偶：奇 \(q\) 时可独立改变驯部分的符号，\(q=2,e\ge3\) 时由 \(\langle-1\rangle\times\langle5\rangle\) 的分解。于是三种情形的配对数都由同一公式给出，§3 的一次 Bernoulli 扭转与相对类数公式给 (6)。


**与异素圆分塔稳定性的量词。** 式 (6) 的渐近陈述固定 \(d,q\)，让满足原点必要条件的素指数 \(p\) 趋于无穷。对某一固定 \(p\)，它只要求到 \(K_dq^{e-b}\le L\) 为止的一段有限层。Washington 对固定阿贝尔基域和固定两个不同素数证明类数的异素部分在充分高层恒定，并在原文首页说明稳定起点可作有效估计。用于本文 \(F_e\) 时，随 \(p\) 改变的还包括含 \(\zeta_p\) 的基域。[Washington，定理及有效性的说明，印刷页 87](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0049/PPN356556735_0049.pdf#page=92)

Ichimura 的显式结果更接近此处的扭转。将该文塔素写为奇素数 \(q\)，类群素写为 \(p\)，对固定实阿贝尔域 \(F\) 再附加 \(\zeta_p\)，其定理 3(I) 控制新层类群的 Teichmüller 分量。其充分条件写成 \(q^{h+1-n_0}>N_{F,q,p}\)，其中 \(n_0=v_q(p^{q-1}-1)\ge1\)，引言显式常数 \(N_{F,q,p}\ge p\)。例如可从 \(F=\mathbb Q(\zeta_{cq})^+\) 起塔，\(h=e-1\)。固定 \(c,q\) 及充分大 \(p\) 满足该文对基域导子与次数的互素条件。这个充分条件已经要求 \(q^e>p\)，与 (6) 检验的 \(q^e<p\) 分开。现引的稳定结果未在本文的可见窗口给出逐素矛盾。[Ichimura，定理 1、3，印刷页 264、268](https://www.impan.pl/shop/en/publication/transaction/download/product/82800#page=2)

复算另直接核验了 38 个本原加法/乘法投影及 64 个导子上界所用的精确局部阶。[全部计算](verify_first_case_actual_derivatives_and_growing_lerch_conductors.py)

## 6. 本原导子的独立不分歧扩张

固定坐标阶 \(d\ge2\)。在 \(d\equiv2\bmod4\) 时置 \(D=2d\)，其余置 \(D=d\)，另置 \(B=2d\)。如此 \(D\) 有本原 Dirichlet 字符。确实，在奇素幂模数 \(\ell^a\) 可选一个忠实字符；模 \(4\) 取非平凡字符，模 \(2^a,\ a\ge3\) 在 \(1+4\mathbb Z/2^a\) 上取忠实字符；然后按中国剩余定理相乘。记 \(P(D)\) 为这些本原字符的总数。\(K_2=1\)。置
\[
 X=\left\lfloor\frac{L_d(p)}{(D/d)K_d}\right\rfloor,\qquad
 S=D\,\operatorname{lcm}\{m:3\le m\le X,\ (m,B)=1\},\qquad K=\mathbb Q(\zeta_{pS}).
\]
空集的最小公倍数取一。以下渐近式固定 \(d\)，让假想第一情形的素指数 \(p\) 增长。对充分大的 \(p\)，\(K\) 的处处不分歧且在所有 \(p\) 上素分裂的初等阿贝尔 \(p\) 扩张，其最大秩至少为
\[
 \frac{P(D)\varphi(B)}{4B}
 \prod_{\ell\nmid B,\ \ell\ {\rm prime}}(1-\ell^{-2})^2\,X^2
       + O_d\big(X\log^2(2X)\big).                                      \tag{7}
\]
同一下界适用于 \(\operatorname{Cl}(K)/p\) 的负部，甚至适用于 \(\operatorname{Gal}(K/\mathbb Q(\zeta_S))\) 按模 \(p\) 圆分字符 \(\omega\) 作用的部分。因而秩下界为 \(\gg_d\log p\)。下面分别证明全局单位类的非零性和所计各线的独立性。

取 \(3\le m\le X,\ (m,B)=1\)，令 \(M=Dm,\ F=\mathbb Q(\zeta_M)^+\)，并置 \(u=(1-\zeta_M)(1-\zeta_M^{-1})\)。\(M\) 有至少两个不同素因子，故 \(\Phi_M(1)=1\)，且 \(u\) 为实单位。§1 应用于 \(n=M/d\)，给 \(1-\zeta_M^a,\ a\in U_M\) 在 \(\mathbb Q(\zeta_M)\) 每个 \(p\) 上素均为 \(p\) 次幂。故 \(u\) 的各共轭在 \(K\) 的这些素位均有 \(p\) 次根。

**单位格的模 \(p\) 饱和性。** 取 \(F\) 的实单位模 \(\{\pm1\}\) 的对数格，范数取各实嵌入下 \(|\log|\sigma v||\) 的最大值。每个非零格点的范数至少 \(\gamma=(\log2)/2\)。否则所有 \(0<(\sigma v)^2<2\)，使非零整数 \(|N(v^2-1)|<1\)。另一方面，\(u\) 的共轭均在 \([16/M^2,4]\) 内，因为 \(\sin(\pi/M)\ge2/M\)。它们的对数格点范数皆至多 \(2\log M\)。设其张成的格 \(\Lambda\) 的秩为 \(r\)，从共轭中选取 \(r\) 个独立向量生成子格 \(\Lambda_0\)。在其 \(r\) 维实张成空间，\(\Lambda_0\) 的基本平行体含于半径 \(2r\log M\) 的球。饱和格每个模 \(\Lambda_0\) 陪集在此有代表；以这些代表为中心的半径 \(\gamma/2\) 开球互不相交，比较同一 \(r\) 维空间的体积得
\[
 [\Lambda^{\rm sat}:\Lambda]\le[\Lambda^{\rm sat}:\Lambda_0]
            \le(1+8r\log M/\log2)^r .
\]
因 \(r\le M,\ M=O_d(\sqrt{\log p})\)，右端的对数为 \(O_d(\sqrt{\log p}\log\log p)<\log p\)。故对所有所选 \(M\)，共轭生成的群模 \(p\) 单射到 \(F^\times/F^{\times p}\)。这里也用到全局单位在 \(F^\times\) 中饱和，这是对每个有限素位取赋值得到的。

**本原偶字符。** 取模 \(D,m\) 各自本原的 \(\psi,\chi\)，满足 \(\psi(-1)=\chi(-1)\)，则 \(\theta=\psi\chi\) 为精确导子 \(M\) 的本原偶字符。上述格在特征零含 \(\theta\) 线。确实，对数的 \(\theta\) 投影有非零坐标
\[
 \sum_{a\in U_M}\overline\theta(a)\log|1-\zeta_M^a|^2
                 =-2\tau(\overline\theta)L(1,\theta)\ne0 .
\]
等式可将 \(\log|1-r\zeta|\) 在 \(0<r<1\) 时展开，取 Gauss 和后令 \(r\uparrow1\) 得到。最后用非主 Dirichlet 字符的 \(L(1,\theta)\ne0\)。[实圆分域相同对数因子的类数公式，定理 4.2.20](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

因 \(p\nmid\varphi(M)\)，扩标至含字符值的非分歧 \(p\) 进整数环后，\(\theta\) 的群环幂等元在整数上分裂此格，直和项的秩约化后保持。因此前段的饱和性给出 \(F^\times/F^{\times p}\) 扩标后的一条非零 \(\bar\theta\) 权线（此处上横线指模 \(p\) 约化）。在 \(K\) 中这些单位类仍非零，因为 \([K:F]\) 与 \(p\) 互素，限制后再取范数即乘该次数。具体地，\(p\) 充分大时 \(S\) 的每个素因子及其减一均小于 \(p\)，而 \(\zeta_p\) 只再带来次数 \(p-1\)。将所有权膨胀到 \(\operatorname{Gal}(K/\mathbb Q)\)，不同 \(m\) 给不同本原导子，同一 \(m\) 的不同字符对给不同权。由于 \(p\nmid[K:\mathbb Q]\)，这些互异权在约化中仍互异。由扩标保持维数可在 \(\mathbb F_p\) 上按全部这些权线计数。

对各 \(M\) 及全部共轭取 \(p\) 次根后，其在 \(K\) 上的 Kummer 扩张在 \(p\) 上全裂。其他有限位剩余特征异于 \(p\)，单位的 \(p\) 次根扩张不分歧。Kummer 对偶将根式权 \(\bar\theta\) 变为 Galois 权 \(\omega\bar\theta^{-1}\)，它在复共轭上取 \(-1\)。类域论给出所述负部商及其秩。

**计数。** 记 \(P(m)=(\mu*\varphi)(m)\)。奇数 \(m\) 的本原字符在 \(-1\) 上的值之和为 \(\mu(m)\)，这是因为对任一模数 \(f\mid m\) 的所有字符求该值之和，仅 \(f=1\) 给非零，再用 Möbius 反演。每个固定 \(\psi\) 因此配有 \((P(m)+\psi(-1)\mu(m))/2\) 个 \(\chi\)。令 \({\rm id}(k)=k\)，则 \(P=\mu*\mu*{\rm id}\)。把 \(m=abc\) 限制为 \((abc,B)=1\)，以
\(\sum_{c\le Y,(c,B)=1}c=\varphi(B)Y^2/(2B)+O_B(Y)\)
计数，得到
\[
 \sum_{\substack{m\le X\\(m,B)=1}} P(m)=
  \frac{\varphi(B)}{2B}\prod_{\ell\nmid B,\ \ell\ {\rm prime}}(1-\ell^{-2})^2\,X^2
   +O_B(X\log^2(2X)).
\]
误差分别来自 \(\sum_{ab\le X}X/(ab)\) 及补长主和时的 \(X^2\sum_{ab>X}(ab)^{-2}=O(X\log(2X))\)。舍去 \(m=1\) 和计入各奇偶差只花费 \(O_d(X)\)。对 \(P(D)\) 个 \(\psi\) 相加即得 (7)。

作为有限核验，取 \(p=241\)，在辅助完全分裂素处直接计算上述实单位的 \(241\) 次剩余符号，检测了十个不同导子上的 34 个本原偶字符分量。导子 \(60\) 另从 \(d=10,12\) 各重建一次。计算检验全局单位类及字符计数；各原素位的局部开根来自 §1 的原点假设。[精确剩余符号和本原字符计数](verify_first_case_actual_derivatives_and_growing_lerch_conductors.py)

<a id="first-carrier-fibre-cycles"></a>

## 7. 实际首分母的非零纤维与四项关系

设 \(p\ge5\)，在假想本原第一情形整数点的六重排轨道中，\(N<p\) 是首个出现非零导数的分母，\(t\) 是承载非零导数的坐标。对 \(Y=\{y\in\overline{\mathbf F}_p:y^N=t\}\) 记 \(d(y)=\ell_1(y)/(1-y^p)\)。式 (1) 给出 \(d\) 在 \(Y\) 上非零。若素数 \(\ell\mid N\)，每个 \(z=y^\ell\) 位于较小分母 \(N/\ell\) 的纤维，故 \(d(z)=0\)。有限对数的分配关系遂给
\[
                 \sum_{\omega^\ell=1}d(\omega y)=d(y^\ell)=0.
\]
有限对数在 \(y\mapsto1-y,1/y\) 下的性质还给出另一批零点。若有 \(v\in O(y),\,1\le m<N\) 使 \(v^m\in O(t)\)，则式 (1) 给 \(\ell_1(v)=0\)，从而 \(d(y)=0\)。[Avitabile–Mattarei，§3.1，式 (3)–(6)](https://arxiv.org/pdf/1809.01237#page=9)

**每个非零块的支撑。** 按 \(\mu_{\operatorname{rad}N}\) 的陪集将 \(Y\) 分块。每块可取 \(\ell\mid N\) 的素数方向作为直积坐标。每条坐标线的总和为零，故每个非零块的支撑至少有 \(2^{\omega(N)}\) 个点，其中 \(\omega(N)\) 是不同素因子数。沿一个方向分片，每个非零切片满足其他方向的关系，且整个块至少有两个非零切片，归纳即得。等号要求恰有两片且逐项相反；递推可见，每个方向各取两个值，整个盒子上的读数逐边变号。划分和非零支撑均在 Frobenius 下稳定。若一个非零块的轨道长为 \(f\)，它的轨道至少贡献 \(f2^{\omega(N)}\) 点；若等号成立，则对每个 \(\ell\mid N\) 有 \(p^f\equiv\pm1\bmod\ell\)，因为回到原块后，该方向的仿射作用 \(a\mapsto p^f a+c\) 保持一个两元集。

若 \(N\) 有两个不同素因子 \(\ell_1,\ell_2\)，把每个尚未消去的 \(y\) 画成连接 \(y^{\ell_1}\) 与 \(y^{\ell_2}\) 的边，两类顶点分开。两端的纤维零和恰是有向关联矩阵的核条件。若有 \(E\) 条边、\(V\) 个入射顶点、\(c\) 个连通分支，则核维数为 \(E-V+c\)，因为每个分支的生成树给出秩为顶点数减一的子矩阵。因此实际承载点必须留下至少一个圈。要继续删边，可对已由小分母确定的零集用四项关系
\[
 \ell_1(x)-\ell_1(y)+x^p\ell_1(y/x)+(1-x)^p\ell_1((1-y)/(1-x))=0.
\]
对 \(x\ne0,1\)，后三个自变量为已知零点即给 \(\ell_1(x)=0\)。

| \((p,N,t)\) | 只用 \(y^m\in O(t)\) | 加入 \(O(y)\) | 再用一轮四项关系 |
|---|---:|---:|---:|
| \((421,6,51)\) | \(6,2\) | \(4,1\) | \(1,0\) |
| \((3511,351,-1)\) | \(216,132\) | \(120,40\) | \(0,0\) |

每格列剩余边数、纤维零和核维数。两例的 \(Y\) 均完全分裂，参数均满足 \(\ell_1(t)=0\)。表中从假设 \(N\) 为实际首分母推出所有较小分母的零条件，再在 \(\mathbf F_p\) 中运算。第一例的四圈中，对 \(x=115,y=190\) 有 \(y/x=203,\ (1-y)/(1-x)=190\)。其中 \(190\in O(373),\ 373^5=388\in O(51)\)，且 \(203\in O(223),\ 223^2=51\)。所以这条边为零，圈不能承载非零流。第二例从 2059 个含 \(0,1\) 的假定零点出发，一轮即为全部 120 条剩余边各找到一个四项见证。该表排除这两组首分母参数；一般指数仍须处理实际的 \(p\mid I_N\) 及其混合行。[逐点复算](verify_first_case_carrier_fibres.py) · [首分母与特化整数](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

**只保留函数恒等式的边界。** 对每个 \(2\le N<p\)，可以在函数域构造满足上述六重排、四项和分配恒等式的函数，使全部较小分母消失而第 \(N\) 层非零。置 \(k=\overline{\mathbf F}_p,\ M=\operatorname{lcm}(1,\ldots,N)\)，在 \(T^M+U^M=1\) 的函数域 \(F=k(T,U)\) 中取 \(t=T^M\)。各 \(u\in O(t)\) 都是常数乘上 \(T^M,U^M\) 的 Laurent 单项式，故 \(m\mid M\) 时 \(u\) 的所有 \(m\) 次根都在 \(F\)。对 \(\zeta\in\mu_M\)，用点 \((\zeta,0)\) 的赋值 \(v_\zeta\)，以 \(U\) 为当地参数。取恰阶 \(N\) 的字符 \(w_\zeta=\zeta^{M/N}\)，置
\[
 D(a)=\sum_{\zeta\in\mu_M} w_\zeta v_\zeta(a),\qquad
 L^*(x)=x^pD(x)+(1-x)^pD(1-x),
\]
零因子项取零。由 \(D(ab)=D(a)+D(b)\) 及 \(D(k^\times)=0\) 展开即得两条六重排生成式及四项式。对 \(p\nmid h\) 且 \(y^h\ne1\)，由 \(\prod_{\omega^h=1}(1-\omega y)=1-y^h\) 及
\(\sum_{\omega^h=1}(\omega y)^p/(1-(\omega y)^p)=h y^{ph}/(1-y^{ph})\)，也得到 \(d^*(y)=L^*(y)/(1-y^p)\) 的分配式。

在 \(t=1\) 的这 \(M\) 个点，若 \(u\) 取值 \(0\) 或 \(\infty\)，则 \(y^m=u\) 时 \(v_\zeta(y),v_\zeta(1-y)\) 各自恒定，权重总和为零。余下的 \(u=t^{\pm1}\) 给 \(y=cT^{\pm M/m}\)。此时 \(v_\zeta(1-y)\) 在一个大小为 \(M/m\) 的陪集上等于 \(M\)，在其余点等于零；这是因为 \(1-T^M=U^M\) 且 \(p\nmid M\)。权重在此陪集上的和于 \(m<N\) 时为零，于 \(m=N\) 时非零。故模型具有所述首分母。这里 \(t\) 是超越元，且 \(L^*(x^p)=0\)；实际有限对数满足 \(\ell_1(x^p)=\ell_1(x)^p\)。上述模型界定了仅靠函数恒等式的推理范围，保留同一有限域的 Frobenius 和原六组混合行仍可能给出更强限制。
