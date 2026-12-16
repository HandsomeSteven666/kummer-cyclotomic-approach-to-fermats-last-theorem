# 三个完整差商的零值与原坐标给出的二次 Lucas 同余

设第一情形的原整数点为 \(a^p+b^p+c^p=0,\ p\nmid abc,\ p\ge7\)。沿用[完整差商的两端导数及零值条件](FIRST_CASE_ENDPOINT_JETS_AND_THE_LEADING_DEGREES_OF_THE_THREE_COORDINATE_QUOTIENTS.md)。本稿推导如下必要条件。若三个完整差商的 Artin 多项式全为零，固定原坐标 \(u\)，其余为 \(v,w\)，并写 \(z=vw/u^2\bmod p\)。则
\[
       \mathcal L_1(t)=0\quad\hbox{对每个 }t\in\mathbf F_{p^2}
                  \hbox{ 满足 }t^4=z^2.                               \tag{1}
\]
这种同时消失适用于三个 \(u\)，不限制不规则指标集或实际差商的素因子数。在整数上，对 \(s=vw,-vw\) 各有
\[
 \boxed{\quad p^2\mid U_{\,p-(s/p)}(2u,u^2-s)
                    \qquad\text{只要 }p\nmid u^2-s.\quad}              \tag{2}
\]
这里 \((s/p)\) 是 Legendre 符号，\(U_0=0,\ U_1=1,\ U_{n+2}=2u\,U_{n+1}-(u^2-s)U_n\)。六个带下标的检验至少五个适用。还可去掉多余前提：对 \(s=-vw\)，(2) 在任何第一情形原点成立；对 \(s=vw\)，只须对边 \((v,w)\) 的单个完整 Artin 多项式为零。因此只要正号的 Lucas 同余在某个顶点失效，就强迫对边的完整读数非零，次数至少 25。

## 1. 单个频率相乘再反演全部非零乘数

记 \([j]\in\{1,\ldots,p-1\}\) 为非零剩余的整数代表，\(\mathcal L_m(X)=\sum_{j=1}^{p-1}X^j/j^m\)，下标可模 \(p-1\) 读取。设 \(X,Y\in\mathbf F_p^\times\)。定义
\[
         C_k(X,Y)=\sum_{a=1}^{p-1}\frac{X^aY^{[ka]}}a
                      \quad(k\in\mathbf F_p^\times).
\]
直接令 \(b=[ka]\) 得到乘法 Fourier 恒等式
\[
 \sum_{k\ne0} k^{m-1}C_k(X,Y)
       =\mathcal L_m(X)\mathcal L_{p-m}(Y).
                                                                    \tag{3}
\]
因 \(p\nmid p-1\)，一个完整周期中的全部乘积为零，当且仅当每个 \(C_k\) 为零。

对两个不同的无向坐标对，令 \(r,s_0\) 分别为任一朝向的有理坐标比模 \(p\)。在三零假设下，以下三类的全部 \(C_k\) 都为零：
\[
                   (r,-s_0),\qquad (-r,s_0),\qquad (-r,-s_0).         \tag{4}
\]
前一项来自完整理想的零读数。确实，若某边正比 \(x\ne1\)，零值式给 \(\mathcal L_m(1/x)\kappa_m(1+1/x)=0\)，而 \(\kappa_m(1+1/x)\) 是 \(\mathcal L_{p-m}(1+x)\) 的非零标量倍数。因 \(a+b+c=0\bmod p\)，\(1+x\) 为另一个有向边的负比。反向读取原边覆盖第三个负比，再用 \(\mathcal L_j(t)=(-1)^jt^p\mathcal L_j(1/t)\) 可随意反转两边。中间项由交换 \(m,p-m\) 与两个坐标对得到。最后一项来自第一情形原伪单位相互正交，在这里就是旧稿全交换式 (19) 对所有排列的读数。具体地，取原边为 \((a,b)\) 且 \(x=b/a\)，式 (19) 的两因子是 \(\kappa_m(1+x)\) 和 \(\kappa_{p-m}(1+1/x)\)。转写后即给两个不同负坐标比 \(-c/b,-c/a\) 的互补有限多对数乘积为零。以上三项先覆盖 \(2\le m\le p-2\)。[全局互反与取向，式 (17)–(19)](FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md)

负坐标比永不为一，否则剩余坐标为零。凡 \(t\ne1\) 有 \(\mathcal L_0(t)=0\)。每个负坐标比 \(t\) 还满足 \(\mathcal L_1(t)=0\)，因为原坐标及其两两和在模 \(p^2\) 下都是 Teichmüller 代表，可对 \(1-t\) 用二项式展开。若正坐标比恰为一，仍有 \(\mathcal L_m(1)=0\) 对 \(2\le m\le p-2\)，边界频率也由负坐标比的 \(\mathcal L_1,\mathcal L_0\) 消失补齐。因此三项都对全部 \(m\bmod(p-1)\) 成立，(3) 得 (4)。

## 2. 一次及二次乘数分开上半和下半

乘数 \(k=1\) 给 \(C_1(X,Y)=\mathcal L_1(XY)\)。在 (4) 分别取同分母 \(u\) 的两种坐标比和两种符号，即得
\[
                   \mathcal L_1(z)=\mathcal L_1(-z)=0.                 \tag{5}
\]
写 \(h=(p-1)/2,\ H(T)=\sum_{a=1}^hT^a/a\)。因 \([2a]\) 仅在过半时从 \(2a\) 减掉 \(p\)，取 \(k=2\) 后有
\[
       Y C_2(X,Y)=(Y-1)H(XY^2)+\mathcal L_1(XY^2).                    \tag{6}
\]
对 \(T=-z\) 取 \(X=-v/w,\ Y=-w/u\)。对 \(T=z\) 取 \(X=v/w,\ Y=-w/u\)。两次都有 \(Y\ne1\)，而所取两对不同，故由 (4)、(5)、(6) 直接得 \(H(z)=H(-z)=0\)。同样把 \(X,Y\) 同时取倒数可得 \(H(1/z)=H(-1/z)=0\)，因为三个 \(C_k\) 条件允许每个比独立反向，且 (5) 在倒数时保持。这只用相同的 \(Y\ne1\)，覆盖 \(v=w\bmod p\) 的情形。

在 \(\mathbf F_{p^2}\) 任取 \(t\ne0\)。偶数指标和奇数指标（后者以 \(j=p-2a\) 反排）分别给出
\[
   \mathcal L_1(t)+\mathcal L_1(-t)=H(t^2),\qquad
   \mathcal L_1(t)-\mathcal L_1(-t)=-t^pH(t^{-2}).
\]
令 \(t^2=z\) 或 \(-z\) 即证 (1)。即使某个标记为一，有限和恒等式仍然成立。

分开使用 (4) 还可精确指出每个结论用到了哪条完整差商。首先，同分母的两个负坐标比给 \(\mathcal L_1(z)=0\)，只用原伪单位相互正交。若对边 \((v,w)\) 的完整多项式为零，才使用 \(C_2(v/w,-w/u)=0\)，这已经给 \(H(z)=0\)。取倒数同理给 \(H(1/z)=0\)，所以 \(t^2=z\) 处的 (1) 只需这一条边的零值。

对于 \(t^2=-z\)，全负的两种选择
\[
 (X,Y)=(-v/w,-w/u),\qquad (X',Y')=(-w/v,-v/u)
\]
具有同一 \(XY^2=X'(Y')^2=-z\)，其 \(C_2\) 都由原伪单位正交而为零。若 \(v\ne w\bmod p\)，两式 (6) 相减便给 \(H(-z)=0\)，再代回得 \(\mathcal L_1(-z)=0\)。换倒数又得 \(H(-1/z)=0\)。若 \(v=w\bmod p\)，此时 \(z=1/4\)；第一情形的二基和五基 Wieferich 必要条件使 \(-1/4\) 及 \(1+1/4=5/4\) 在模 \(p^2\) 均为 Teichmüller 代表，由下节 (7) 得 \(\mathcal L_1(-z)=0\)，反演亦给 \(\mathcal L_1(-1/z)=0\)。此时仍可直接用 (6)，因为 \(Y=1/2\ne1\)，换倒数时 \(Y^{-1}=2\ne1\)。这就无条件地证明了 \(t^2=-z\) 的 (1)。[小素数底的第一情形必要条件，Granville–Monagan 原文](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf)

## 3. 不分歧二次域中的开根与整数整除

令 \(E/\mathbf Q_p\) 为不分歧二次扩张，剩余域 \(\mathbf F_{p^2}\)，\([t]_{\rm T}\) 表示其中的 Teichmüller 提升。对 \(t,1-t\ne0\)，有
\[
      \mathcal L_1(t)=0
          \quad\Longleftrightarrow\quad
      1-[t]_{\rm T}\equiv[1-t]_{\rm T}\pmod {p^2\mathcal O_E}.          \tag{7}
\]
事实上，令 \(T=[t]_{\rm T}\)，则 \(\varphi(1-T)=1-T^p\)，\(\varphi\) 为不分歧 Frobenius。比较 \((1-T)^p\) 与 \(1-T^p\)，除以 \(p\) 后模 \(p\) 的差为 \(-\mathcal L_1(t)\)。对任一单位 \(y=[\bar y]_{\rm T}(1+ph)\)，有 \(y^p\equiv[\bar y]^p_{\rm T}\bmod p^2\)，而 \(\varphi(y)\) 同余此值恰在 \(h\equiv0\bmod p\) 时成立。这证得 (7)；也等价于该单位在 \(E\) 可开 \(p\) 次根。

对 (2) 的任一 \(s\)，在 \(E\) 中取 \(\sqrt{s}\)。因 \(a,b,c\) 均为模 \(p^2\) 的 Teichmüller 单位，\(\sqrt{s}/u\) 也是：其平方模 \(p^2\) 是 Teichmüller 单位，主单位商上二可逆。由 (1)、(7)，若 \(p\nmid u^2-s\)，则两个 \(u\pm\sqrt{s}\) 都是模 \(p^2\) 的 Teichmüller 单位。其比值 \(\rho\) 亦如此。若 \((s/p)=1\)，剩余比值属 \(\mathbf F_p^\times\)；否则剩余 Frobenius 互换两根，因而 \(\bar\rho^{p+1}=1\)。两种情形都给 \(\rho^{\,p-(s/p)}\equiv1\bmod p^2\mathcal O_E\)。用
\[
           U_n(2u,u^2-s)
             =\frac{(u+\sqrt{s})^n-(u-\sqrt{s})^n}{2\sqrt{s}}
\]
及 \(2\sqrt{s}\) 是单位，即得 (2) 的有理整数整除。

对 \(s=vw\)，三个 \(u^2-vw\) 模 \(p\) 都是同一 \(Q=a^2+ab+b^2\ne0\)。否则正坐标比为本原三次根，已由小阶引理排除。对 \(s=-vw\)，若两个不同下标都给 \(u^2+vw=v^2+uw=0\bmod p\)，则 \(u^3=v^3\)。本原三次比同样已被排除，\(u=v\) 又会给 \(u+w=0\)，与第三个非零坐标不相容。故最多缺一个检验。[Granville–Monagan 的小阶引理与整数参数](FIRST_CASE_CYCLIC_CUBIC_UNITS.md)

还有一个在六个坐标排列下不变的无条件推论。置 \(Q=a^2+ab+b^2\) 及 \(Z=(abc)^2/Q^3\bmod p\)，则
\[
                             \mathcal L_1(8Z)=0.                        \tag{8}
\]
在模 \(p^2\) 下 \(a+b+c=0\)，故三个 \(u^2-vw\) 仍同为 \(Q\)。两负边的 \(k=1\) 检验给 \(\mathcal L_1(vw/u^2)=0\)，从而 \(Q\) 是 Teichmüller 单位。上节的全负取向已无条件给 \(\mathcal L_1(-vw/u^2)=0\)。故 \(S_u=u^2+vw\) 若非零模 \(p\)，便也是模 \(p^2\) 的 Teichmüller 单位；若为零模 \(p\)，两项分别是相反剩余的 Teichmüller 单位，所以 \(S_u=0\bmod p^2\)。现在利用 \(S_u=2u^2-Q\) 与 \(\sum u^2=2Q,\ \sum u^2v^2=Q^2\bmod p^2\)，得
\[
                       \prod_u S_u=8(abc)^2-Q^3\bmod p^2.
\]
由于 \(2\) 和三个原坐标在模 \(p^2\) 都是 Teichmüller 单位，\(8(abc)^2/Q^3\) 及其与一之差均是模 \(p^2\) 的 Teichmüller 代表（容许差为零）。由 (7) 即得 (8)，若 \(8Z=1\) 则直接用 \(\mathcal L_1(1)=0\)。这一对称参数也出现于此前第三障碍的三对数公式中。[六个参数的共同商与三对数障碍](FERMAT_FIRST_CASE_TRILOGARITHM_ON_THE_SIX_POINT_QUOTIENT.md)

## 4. 小不规则指标集已能直接排除

令 \(J=\{j:\ 3\le j\le p-2,\ j\ {\rm odd},\ p\mid\operatorname{num}(B_{p-j})\}\)。若 \(J\subseteq\{3,5,\ldots,23\}\)，此前双端判据首先给三个完整 Artin 元平凡。这个特定分支事实上已经有矛盾。取一条正坐标比异于一的原边，其反共轭根理想类的 Galois 轨道张成循环半单模；已有不回绕多项式证明给维数至少 \(\max\{n:\ n(n+1)\le p-1\}\)。Herbrand 定理将出现的奇字符限制在 \(J\)，另有权一类群为零，而循环半单模在每个字符维数至多一。若 \(p\ge157\)，就必须有 \(|J|\ge12\)，与所给集合至多十一项冲突。\(p<157\) 的第一情形已在独立有限证明内。这个覆盖由既有轨道秩与有限定理得到；(1)–(2) 还适用于任意更大 \(J\) 而三个完整 Artin 元确实为零的分支。[原理想轨道秩的证明](FIRST_CASE_ORBIT_RANK.md) · [字符数与单个循环模，§5](CONSECUTIVE_INDEX_RELATIONS_AND_POLYNOMIAL_SPECTRA.md) · [小素数完整差商的有限证明，§9](FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md)

对一般 \(J\)，仍须证明这些原坐标导出的 Lucas 同余至少有一项不可能，或从同一支撑得到相反的 Artin 结论。式 (1)–(2) 不依赖于某颗素在差商中具有唯一的非 \(p\) 倍重数。[乘法反演、半和和二次整数递推的复算](verify_three_zero_quotient_mellin_lucas.py)
