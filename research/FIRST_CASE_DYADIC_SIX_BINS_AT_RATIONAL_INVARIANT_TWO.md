# 有理不变量 \(j=2\) 的二进六箱与三分之一区间字符和

设 \(n\ge5\)，\((n,6)=1\)。在 \(F_2(T)=(T^2-T+1)^3-2T^2(1-T)^2\) 的六个复根处，完整 Pollaczek 矩阵在以下每颗素数 \(q\) 的**每个**幂分母 \(n=q^a\) 都满列秩。指数 \(a\ge1\) 任意。

\[
     q=5,7,17,19,23,31,43,47,53,59,71,79,83,89,101,107,127,139,173,199.
\]

其中 \(q=7,19,31,43,79,127,139,199\) 的普通模三分箱在每一层都缺平凡字符，两个新根补足此处。任意有两个不同素因子的分母则有相反结果，六箱本身在特征二始终缺平凡字符。以下给出所有分母的精确检验，还给出非平凡字符造成失败的算例。【本稿推导】[此前三个有理不变量的分母族](FIRST_CASE_THE_THREE_RATIONAL_INVARIANTS_ON_WILD_DENOMINATOR_TOWERS.md) · [复算程序](verify_first_case_dyadic_six_bins_at_rational_invariant_two.py)

## 1. 同一向量的六根和三颗二重根

写 \(R=1/T\)，取 \(X^n=R\)。如特征零完整矩阵降列秩，按四行恒等式与列缩放得到同一非零向量 \(x\)，使
\[
 Q_b(Z)=\sum_{s\in U_n}x_{[bs]_n}Z^s,\qquad
 Q_b(X^b R^k)=0\quad(-2\le k\le1,\ b\in U_n).
\]
各剩余类均取最小正代表。把 \(Q_b\) 的偶、奇次部分分别记作 \(E_b,O_b\)。令 \(b'=[2b]_n\)，\(h=\lfloor 2b/n\rfloor\)。奇偶分别给 \(2[s/2]_n=s\) 或 \(s+n\)，故有多项式恒等式
\[
 Q_{b'}(Z^2)=E_b(Z)+Z^nO_b(Z).
\]
取 \(z=X^bR^k,\ k=-1,0\)。因 \(z^2=X^{b'}R^{h+2k}\) 且 \(h+2k\in[-2,1]\)，上述两个方程同时给 \(Q_b(z)=Q_{b'}(z^2)=0\)。\(z^n=R^{b+kn}\ne1\)，所以 \(E_b(z)=O_b(z)=0\)，并有 \(Q_b(-z)=0\)。四个原根与这两个负根在特征零互异，因为 \(R\) 非挠。[四行恒等式与归一化](FIRST_CASE_CONFLUENT_REDUCTION_OF_THE_FOUR_COMMON_ROOTS.md) · [不可约性和非挠性](FIRST_CASE_THE_THREE_RATIONAL_INVARIANTS_ON_WILD_DENOMINATOR_TOWERS.md)

在二进上素处，\(\bar R\) 是本原三次根。在局部分裂域选 \(X\) 使 \(\bar X\) 也为三次根，因为 \(3\nmid n\)。按这一处归一 \(x\)，使各坐标整且至少一项为单位。整系数环上的首一除法保留六根乘积的整除性。由于 \(-1=1\) 于剩余域，上述六根在那里恰好给每个三次根两次。于是
\[
             (Z^3-1)^2=Z^6-1\mid\bar Q_b(Z) \qquad(b\in U_n).
\]
这等价于六个指示函数 \(s\mapsto\mathbf1_{s\equiv i\bmod6}\) 的一切乘法平移与同一个 \(\bar x\) 正交。若六者生成的理想等于 \(k[U_n]\)，\(k=\overline{\mathbf F}_2\)，即得特征零矛盾。理想等于全环当且仅当每个字符 \(\chi:U_n\to k^\times\) 至少检测到一个指示函数，因为 \(k[U_n]\) 的极大理想恰为这些取值之核。此步容许 \(2\mid\varphi(n)\)。

## 2. 六箱的充要条件

令 \(\eta\) 为本原三次根，\(P_\chi(Z)=\sum_{s\in U_n}\chi(s)Z^s=E_\chi(Z)+O_\chi(Z)\)。倍乘二给
\[
 \chi(2)P_\chi(Z^2)=E_\chi(Z)+Z^n O_\chi(Z).
\]
若 \(P_\chi(\eta)=P_\chi(\eta^2)=0\)，因 \(\eta^n,\eta^{2n}\ne1\)，则 \(E_\chi,O_\chi\) 均在两处为零。六箱同时为零等价于两者在全部三个三次根为零，这是对每种奇偶分别作三点 Fourier 变换。在 \(Z=1\)，\(s\leftrightarrow n-s\) 给 \(E_\chi(1)=O_\chi(1)\)。每个字符均有 \(\chi(-1)=1\)，而奇代表恰从 \(U_n/\{\pm1\}\) 的每一类取一个元素。因此 \(O_\chi(1)=0\) 对每个非平凡字符成立，平凡字符则取 \(\varphi(n)/2\bmod2\)。

对非平凡 \(\chi\)，令 \(A_\chi=\sum_{1\le r<n/3,\ (r,n)=1}\chi(r)\)，\(H_\chi=\sum_{1\le r<n/2,\ (r,n)=1}\chi(r)=0\)。将 \(P_\chi(\eta)\) 按 \(s,n-s\) 配对，若 \(s\equiv -n\bmod3\) 则两项相消，否则该对值为 \((1+\eta^n)\chi(s)\)。从 \(0<s<n/2,\ s\equiv-n\bmod3\) 改写为 \(u=(n+s)/3\)，所得恰为 \(n/3<u<n/2\) 的所有单位，且 \(\chi(s)=\chi(3)\chi(u)\)。于是
\[
 P_\chi(\eta)=(1+\eta^n)\big[(1+\chi(3))H_\chi+\chi(3)A_\chi\big]
              =(1+\eta^n)\chi(3)A_\chi.
\]
换 \(\eta\) 为 \(\eta^2\) 也成立。故六箱检验对非平凡字符恰好要求 \(A_\chi\ne0\)。

对平凡字符，Möbius 容斥给
\[
 P_1(\eta)=(1-\eta^n)\sum_{d\mid\operatorname{rad}(n)}
                  \mu(d)\frac{\eta^d}{1-\eta^d}.
\]
若 \(n\) 含两个不同素因子，从这些素因子的子集到 \(U_3\) 的乘积映射的每个非空纤维均为偶数，右侧为零，且 \(4\mid\varphi(n)\)。若 \(n=q^a\)，\(q\equiv2\bmod3\) 时，右端的内和为一；\(q\equiv1\bmod3\) 时内和为零，须由 \(\varphi(n)/2\) 为奇数来补足。以上对 \(\eta^2\) 亦成立。

**判据。** 六箱的全部平移张满特征二群环，当且仅当 \(n=q^a,\ q\equiv5,7,11\bmod12\)，且每个非平凡特征二字符都满足
\[
                         \sum_{1\le r<n/3,\ (r,n)=1}\chi(r)\ne0.
\]
落在判据以外仅说明这个剩余理想是一个真理想。它不能推出原矩阵在特征零降秩。

## 3. 所有高导子的截断及其余导子的短多项式

若 \(\chi\) 从 \(N=q^b\ (b\ge1)\) 拉回，每个非平凡加法频率的和都乘以非零几何因子 \((1-\eta^{q^a})/(1-\eta^N)\)。所以每个非平凡乘性字符只须检验其导子，比底层新增的均有本原 \(q\)-部分。

对高导子应用一般圆分格的迹定理，取剩余特征 \(2\)，加法阶 \(3\)，\(K=\mathbf F_{2^f}\)，其中 \(f=\operatorname{ord}_{\mathrm{lcm}(3,q,(q-1)_{\rm odd})}(2)\)，\(Q=q^{v_q(2^f-1)}\)。圆分格定理证明只要求其中的整向量 \(v\) 满足 \(e_t\cdot v\ne0\) 对每个 \(t\) 成立；本稿程序选取并逐项检验这样的 \(v\)，随后按原来的公式精确计算 \(B,H,D\)。若
\[
          q^a>Q(4BH\cdot3QD)^{\varphi(q-1)},
\]
每个本原字符均有 \(P_\chi(\eta)\ne0\)。[圆分格的量化定理及格向量定义，§6](FIRST_CASE_CUBIC_REDUCTION_OF_THE_FULL_POLLACZEK_MATRIX.md)

剩余 \(a\) 层取生成元 \(g\bmod q^a\)，写 \(\alpha=\chi(g)\)，\(v_q(Q)=u\)，\(J=q^{\max(0,a-1-u)}\)。若 \(a>1\) 且 \(\chi\) 本原，\(\alpha\) 的 \(q\) 部分之阶为 \(q^{a-1}\)；若 \(a=1\) 取全部字符。于是 \(\alpha^J\in K\)，\([K(\alpha):K]=J\)。这是因为 \(q\) 为奇数，\(v_q((2^f)^d-1)=u+v_q(d)\)。假若所有六个箱字符和均为零，按 \(1,\alpha,\ldots,\alpha^{J-1}\) 的独立性，仅取指数为 \(J\) 的倍数就已给出六个等式
\[
 \sum_{0\le t<\varphi(q^a)/J}
          \mathbf1_{[g^{Jt}]_{q^a}\equiv i\bmod6}\,Y^t=0,\qquad
          Y=\alpha^J.
\]
写 \(d=(q-1)_{\rm odd}q^{a-1}/J\)。在特征二中，\(Y\) 的允许值为 \(Z^d-1\) 的根；若 \(a>1\) 还应除去 \(Z^{d/q}-1\)。对每个表内导子，六个显式多项式与这个平方自由的允许多项式的公共因子均为一。每个导子仅用上述一组 \(J\) 倍指数。恰在 \(q\equiv7\bmod12\) 的底层，合并每对相隔三的箱后，其公共因子为 \(Z-1\)。

| \(q\) | 5 | 7 | 17 | 19 | 23 | 31 | 43 | 47 | 53 | 59 | 71 | 79 | 83 | 89 | 101 | 107 | 127 | 139 | 173 | 199 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 逐项复核的最大 \(a\) | 7 | 8 | 22 | 24 | 50 | 35 | 57 | 111 | 116 | 142 | 115 | 111 | 203 | 181 | 158 | 272 | 155 | 214 | 411 | 261 |

每一列均有 \(Q=q\)。下一层起适用高导子定理。运行 \(\texttt{python research/verify_first_case_dyadic_six_bins_at_rational_invariant_two.py}\) 会重算各列，并打印 \(q\)、最大层、所用指数陪集个数、\(Q\) 与 \(f\)。[完整证书](verify_first_case_dyadic_six_bins_at_rational_invariant_two.py)

**非平凡字符确可使检验失败。** 取模 \(29,41,67,121\) 的原根分别为 \(2,6,2,2\)。在 \(Y=\chi(g)\) 的非平凡奇阶允许多项式上，三分之一区间的权多项式与六箱多项式组给出相同的公共首一因子，四例依次为 \(Y^3+Y+1,\ \Phi_5(Y),\ \Phi_3(Y),\ \Phi_{11}(Y)\)（系数在 \(\mathbf F_2\)）。尤其 \(n=121\) 缺的十个字符均有导子 \(121\)，虽其底层 \(n=11\) 的六箱检验全过。对这些见证的提升，非零频率的几何倍率保持其消失，故相应的整条上层塔同样留有此二进障碍。

## 4. 六箱与虚阿贝尔域相对类数的奇偶等价

【本稿推导，使用经典相对类数公式】取 \(n=q^a,\ q>3\) 为素数。记 \(L\) 为 \(\mathbf Q(\zeta_n)\) 中 \(U_n\) 的 Sylow 二子群所固定的子域，令 \(K=L(\sqrt{-3})\)。则 \(L\) 全实，\([L:\mathbf Q]=\varphi(n)_{\rm odd}\)，且 \(K^+=L\)。有精确等价
\[
 \boxed{\quad\text{六箱平移张满 }k[U_n]
   \quad\Longleftrightarrow\quad
   q\not\equiv1\bmod12\quad\text{且}\quad h^-(K)=h(K)/h(L)\text{ 为奇数}.\quad}
\]
特别地，开头二十座塔的相对类数在每一层均为奇数。

**区间和的复提升。** 固定二进上素。每个特征二字符惟一提升到复数中的奇阶字符 \(\chi\)，每个这样的字符均为偶字符。设 \(\chi\ne1\)，\(\delta\) 为导子三的二次字符。从 \(1\) 至 \(3n\) 按 \(s+tn,\ 1\le s\le n,\ 0\le t<3\) 分组。每组中 \(\sum_t\delta(s+tn)=0\)，而直接代入三个剩余类给
\[
 \frac13\sum_{t=0}^{2}t\delta(s+tn)
       =\delta(n)\left(\mathbf1_{s\equiv-n\bmod3}-\frac13\right).
\]
因 \(\sum_s\chi(s)=0\)，这给出
\[
 B_{1,\chi\delta}
 =\frac1{3n}\sum_{v=1}^{3n}v\chi(v)\delta(v)
 =\delta(n)\sum_{s\equiv-n\bmod3}\chi(s)
 =-2\delta(n)\chi(3)\sum_{1\le u<n/3}\chi(u).                     \tag{1}
\]
末步先把 \(s,n-s\) 配对，再用 §2 的 \(u=(n+s)/3\) 以及 \(\sum_{u<n/2}\chi(u)=0\)。这里字符在非单位上取零。若 \(\chi\) 的导子小于 \(n\)，其导子仍被 \(q\) 整除。于是按全周期 \(3n\) 求和与按本原导子 \(3\operatorname{cond}(\chi)\) 求和给同一个 \(B_1\)，因为二者的素因子集相同且完整周期的字符和为零。

**根数与单位指数。** \(K/\mathbf Q\) 的 Galois 群是奇阶群与二阶群的直积，惟一二次子域为 \(\mathbf Q(\sqrt{-3})\)。它至多在 \(3,q\) 分歧。若含本原 \(q\) 次根，则还含导子 \(q\) 的二次子域，矛盾。素数三的分歧指数为二，因为 \(L\) 在三处分歧指数为一，故 \(K\) 亦不含九次根。二及其他素处不分歧，综得 \(\mu(K)=\mu_6\)。对任一单位 \(\epsilon\)，\(\epsilon/\bar\epsilon\) 的所有共轭绝对值均为一，故它属 \(\mu_6\)。其到 \(\mathbf Q(\sqrt{-3})\) 的范数是它本身的 \([L:\mathbf Q]\) 次幂，又等于 \(\mathrm N(\epsilon)/\overline{\mathrm N(\epsilon)}\)，为 \(\mu_6\) 中的平方，因为底域单位全部是 \(\mu_6\)。奇数次幂保持平方类，故 \(\epsilon/\bar\epsilon=\zeta^2\) 对某个 \(\zeta\in\mu_6\) 成立，于是 \(\epsilon/\zeta\in\mathcal O_L^\times\)。这证明 Hasse 单位指数为一，亦包括 \(L=\mathbf Q\)。

**乘积与二进单位。** 虚阿贝尔域相对类数公式为 \(h^-(K)=Q_K|\mu(K)|\prod_{\theta\ {\rm odd}}(-B_{1,\theta}/2)\)，其奇字符正是 \(\chi\delta\)，其中 \(\chi\) 遍历 \(U_n\) 的奇阶字符。平凡 \(\chi=1\) 对应本原导子三，\(B_{1,\delta}=-1/3\)，它的因子 \(1/6\) 恰好抵消 \(|\mu(K)|\)。故
\[
     h^-(K)=\prod_{\chi\ne1}\left[\delta(n)\chi(3)
                                  \sum_{1\le u<n/3}\chi(u)\right].
\]
各因子均为代数整数，根数因子 \(\delta(n)\chi(3)\) 是二进单位。因此该有理整数为奇数等价于所有非平凡剩余字符的区间和非零。§2 处理平凡剩余字符，从而给出框中的双向等价。若 \(L=\mathbf Q\)，乘积为空，\(K=\mathbf Q(\sqrt{-3})\)，\(h^-(K)=1\)。[阿贝尔 CM 域的相对类数公式，命题 A.2](https://warwick.ac.uk/fac/sci/maths/people/staff/cwilliams/lecturenotes/lecture_notes_part_i.pdf#page=62) · [华盛顿定理 4.17 在相对类数行列式论文中的原式，第 177 页](https://doi.org/10.1017/S0027763000007959)

**整数与理想类群的独立核对。** 对 \(n=5,7,11,13,17,19,23,29,31,41\)，程序同时从 \(3n\) 周期 Bernoulli 加权和与三分之一区间构造整系数多项式，模全部非平凡字符的整多项式核验 (1)，再取整数结式得相对类数依次为
\[
  1,\ 1,\ 1,\ 1,\ 1,\ 9,\ 23,\ 8,\ 755,\ 16.
\]
例如 \(n=13\) 的障碍出在平凡剩余字符；\(n=41\) 的平凡字符通过，却有偶相对类数。后者还以理想类群独立验证。\(L\) 的定义多项式为 \(x^5+x^4-16x^3+5x^2+21x-9\)，判别式 \(2825761\)，类群平凡。与 \(x^2+x+1\) 所定二次域取复合，所得 \(K\) 的判别式为 \(-1940336830676403\)，类群为 \((\mathbf Z/2)^4\)。PARI/GP 的两次 \(\texttt{bnfcertify}\) 都返回 \(1\)，给出无条件认证的 \(h^-(K)=16\)。复算程序可用 \(\texttt{--gp path/to/gp}\) 同时重做理想类群认证。[PARI 的 bnfinit 与 bnfcertify 文档](https://pari.math.u-bordeaux.fr/dochtml/html-stable/General_number_fields.html#bnfcertify)
