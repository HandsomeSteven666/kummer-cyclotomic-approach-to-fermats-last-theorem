# 第一情形在增长区间内的全部 Lerch 同余

**定理 1【本稿推导】。** 设奇素数 \(p\) 为费马方程本原第一情形解的指数。若 \(R\ge4\) 为整数且 \(2R^3\log(2R)<\log p\)，则对**每个** \(1\le m\le R\) 及每个 \(0\le j<m\)，
\[
        \sum_{jp/m<i<(j+1)p/m}\frac1i=0\quad\text{于 }\mathbf F_p.       \tag{1}
\]
取 \(R\gg(\log p/\log\log p)^{1/3}\) 仍可满足这个条件。若负坐标比的轨道中有一个精确阶为 \(d\) 的成员，则 \(2\varphi(d)R^2<\log p\) 也足以推出 (1)。后者在三点轨道取 \(d=2\)，在任何固定阶分支均给平方根窗口。这些结论统一约束在同一个原三元组上。以往直接引用的 Dilcher–Skula 定理涵盖 \(m\le46\)，Cikánek 的上述显式指数判据有 \(11\le m\le89\) 的分母前提。[Dilcher–Skula 原文](https://doi.org/10.1090/S0025-5718-1995-1248969-6) · [Skula 对两项经典定理的准确陈述，第 5 节](https://www.cefres.cz/IMG/pdf/skula_2002_mala_fermatova_veta.pdf#page=6)

## 1. 在复数中排除一整个轨道的字符零点

设 \(m\ge2\)，\(\chi\) 是模 \(m\) 的任一 Dirichlet 字符，非单位处取零。置
\[
             A_\chi(Z)=\sum_{j=1}^{m-1}\chi(j)Z^{j-1}.
\]
若 \(z\ne0,1\) 且 \(O(z)=\{z,1-z,1/z,1/(1-z),-z/(1-z),-(1-z)/z\}\) 包含在 \(A_\chi\) 的零点中，则 \(z^2-z+1=0\)。

证明。常数项为一，首项系数为 \(\chi(-1)=\pm1\)。每个零点都是代数单位。六个轨道值均为单位，所以 \(J=(z^2-z+1)^3/[z^2(1-z)^2]\) 为代数整数。对每个嵌入，\(A_\chi\) 仍以一为常数项、其他系数模至多一，且共轭的六个轨道值都是它的根。六点覆盖引理只用这三个多项式性质，故可对每个嵌入应用，得 \(|P(J)|<1\)，其中 \(P(H)=H^4(H-1)(H^2-H+1)^2(H^2-2H+2)\)。整数范数强迫 \(P(J)=0\)。当 \(J\in\{1+i,1-i,(1+i\sqrt3)/2,(1-i\sqrt3)/2\}\) 时，原有三节点权在 \(A_\chi\) 上直接得矛盾。覆盖与最后四值都已有独立的纯整数区间证书。[六点覆盖，定理 1 的引理 2、式 (3)](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md) · [纯整数证书](verify_first_case_six_mixed_rows_rational_cover.py)

若 \(J=1\)，取轨道内 \(u=1/2+iv,\bar u\)，其中 \(v>0,\ |u|<0.656\)。以 \(\alpha=1+i/5,\ \gamma=-2/5-3i/10\) 置 \(a_j=\Re(\alpha u^{j-1}), b_j=\Re(\gamma u^{j-1})\)。由两个根条件，用系数 \((\alpha/2,\bar\alpha/2)\) 及 \((\gamma/2,\bar\gamma/2)\) 分别线性组合，得到 \(\sum_{j<m}\chi(j)a_j=\sum_{j<m}\chi(j)b_j=0\)（各和从一开始）。把后一式乘 \(\chi(2)\) 相加。因为 \(\chi(2j)=\chi(2)\chi(j)\)，常数构成的第一项 \(a_1=1\)，其余项的总绝对贡献在把两和延长到无穷后小于 \(0.919\)，截尾修正至多 \((|\alpha|+|\gamma|)|u|^{m-1}/(1-|u|)\)。对 \(m\ge11\) 这小于 \(0.066\)，产生矛盾。这里使用的第一项估计恰为 \(\sum_{j\ge2}|a_j+\mathbf1_{2\mid j}b_{j/2}|<0.919\)。[两项严格有理上界，§4](FIRST_CASE_ORBIT_MIXED_ROWS_IN_ALL_DENOMINATORS.md)

对于 \(2\le m\le10\)，直接保留前段的有限系数 \(a_j\mathbf1_{j<m}+\mathbf1_{2\mid j,\ j/2<m} b_{j/2}\)。其 \(j\ge2\) 的绝对值之和严格小于 \(0.919\)。独立的有理数证书实际上检验到 \(m=20\) 并给全部 \(m\) 的两点下界 \(\max(|A_\chi(u)|,|A_\chi(\bar u)|)>1/20\)。[两点及单根证明](FIRST_CASE_MULTIPLICATIVE_CHARACTER_POLYNOMIALS_AT_INVARIANT_ONE.md) · [有限系数和的精确复算](verify_first_case_multiplicative_characters_at_invariant_one.py)

于是只剩 \(J=0\)，即本原六次根。注意字符未必本原，上述论证对诱导字符同样成立。

## 2. 从原导数到全部区间

沿用 \(W_{j,k}(t)\) 和原轨道 \(O\)。若有不消失的 \(W\)，取整条轨道中最小分母 \(N\)。经典初始消失给 \(N\ge4\)，原点的同一向量给 \(p\mid I_N\) 及 \(\log p\le2N^3\log(2N)\)。在固定阶分支，取参数的圆分提升 \([\zeta_d:1]\)，把它按同一个置换重排到实际的承载点。有 \(h=\varphi(N)\)，故 \(\log p\le\varphi(d)(h\log h/2+2Nh\log2)<2\varphi(d)N^2\)。两种假设各自保证整个轨道在 \(k\le R\) 的每个 \(W_{j,k}\) 均消失。若需一个不依赖最低底数共振的 \(N\) 的存在证明，可直接用非共振底数定理。[共同首败与高度](FIRST_CASE_HEIGHT_OF_A_LIFTED_ORBIT_AND_COMPOSITE_EXPONENT_COUNTS.md) · [无条件首败](FIRST_CASE_NONRESONANT_PRIME_BASES_AND_UNCONDITIONAL_FIRST_FAILURE.md)

对 \(0\le j<m<p\) 定义
\[
       D_m(j)=m^{p-2}\big(B_{p-1}(j/m)-B_{p-1}\big)\bmod p .
\]
这项差在 \(p\) 整，\(D_m(0)=0\) 且 \(D_m(ej)=e^{-1}D_{m/e}(j)\) 对 \(e\mid m\) 成立。若 \(r=[ap]_m,\ 0\le a<m\)，Faulhaber 公式和 \(B_{p-1}(1-X)=B_{p-1}(X)\) 给
\[
                 H_{\lfloor ap/m\rfloor}=-m D_m(r)\pmod p .
\]
在 \(a=m\) 的末端使用 \(H_{p-1}=0\)。由于乘 \(p\) 置换模 \(m\) 的剩余类，全部 \(D_m\) 消失等价于所有区间和消失。

若有 \(m\le R\) 失败，取最小的这样的 \(m\)。于是 \(D_m\) 只在 \(U_m=(\mathbf Z/m)^\times\) 上可能非零，且在其上确实非零。对于每个 \(t\in O\)、每个 \(s\in U_m\) 取 \(1\le s<m\)，Granville–Monagan 引理 16(ii) 及 \(W\) 消失给
\[
            \sum_{j\in U_m} D_m(j)t^{[j/s]_m}=0 .                       \tag{2}
\]
左边就是 \(C_{m,s}(t)\)，其另一端只使用分母 \(s<m\) 的 \(W\)，不要求底数 \(m\) 为素数。由于 \(p>m\)，在 \(\overline{\mathbf F}_p\) 上字符基可逆。把 \(D_m(j)=\sum_\chi c_\chi\chi(j)\) 代入并换元 \(j=si\)，得到 \(\sum_\chi c_\chi\chi(s)\sum_{i\in U_m}\chi(i)t^i=0\)。至少一个 \(c_\chi\ne0\)；让 \(s\) 取遍 \(U_m\)，正交性给**同一个** \(\chi\) 满足 \(A_\chi(t)=0\) 对所有 \(t\in O\) 成立。模 \(p\) 的字符值在下节取其唯一同阶提升。[原引理 16(ii)](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=14) · [\(C_{m,s}\) 的两个表达式，式 (3)–(4)](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md)

## 3. 将复数断言送回同一个原素

令 \(K\) 为提升的 \(\chi\) 的值域，它的次数至多 \(\varphi(m)\le m-1\)。在固定的 \(p\) 上素的代数闭包中把首项为单位的 \(A_\chi\) 分成一次因子。因所有根整，约化给出全部剩余根，故有一个根 \(\theta\) 约化为原来的 \(t\)。\(t\) 避开 \(0,1\) 和本原六次根，故 \(\theta\) 也避开。第 1 节给至少一个重排 \(s(\theta)=B/C\) 使 \(A_\chi(B/C)\ne0\)，其中 \(B,C\) 各取自 \(1,\theta,1-\theta\) 及其负数。令 \(k=m-2\)，齐次值
\[
       U=\sum_{j=1}^{m-1}\chi(j) B^{j-1} C^{k-j+1}
\]
是 \(K(\theta)\) 中的非零代数整数。固定的上素整除 \(U\)，因为 \(C\) 在原点为单位且 (2) 给全部重排的零点。每个共轭根满足 \(|\theta'|<2\)（常数项及首项均为单位，其余系数模至多一，有限几何级数直接给根界）。于是每个共轭 \(|U'|\le m3^{m-2}\)，而域次数至多 \(m(m-2)\)。因此
\[
        \log p\le m(m-2)\big(\log m+(m-2)\log3\big)<2m^3 .
\]
这与一般窗口矛盾。若 \(m=2\)，多项式是常数一，已经在 (2) 矛盾。作逐素检验时还可保留剩余次数：若所选字符的阶为 \(e>1\)，则该上素在 \(\mathbf Q(\mu_e)\) 的剩余次数为 \(\operatorname{ord}_e(p)\)。故上述不等式左端可增加到 \(\operatorname{ord}_e(p)\log p\)，右端的次数因子可减到 \(\varphi(e)(m-2)\)；对 \(e=1\) 把剩余次数取一。这直接排除指定阶的字符。

若轨道有阶 \(d\) 的成员，改在 \(K(\zeta_d)\) 内取约化为该成员的 \(\zeta_d\)。可在固定的 \(\overline{\mathbf Q}_p\) 内同时提升 \(\chi\) 和该成员，规避两域交叠时选素不一致的问题。它的重排亦由 (2) 给零点。特征零中仍有一个重排使齐次值非零；此时每个嵌入的 \(|B|,|C|\le2\)，域次数至多 \(\varphi(d)(m-1)\)。于是
\[
         \log p\le\varphi(d)(m-1)\big(\log m+(m-2)\log2\big)
                       <2\varphi(d)m^2 .
\]
这与第二个窗口矛盾，证毕。

式 (1) 是原点对低导子圆分单位的局部开根条件。它给每个允许导子在每个 \(p\) 上素的限制。在同一圆分域合并独立的单位后，可以强迫不分歧扩张的秩随 \(p\) 增长。从这些限制到全局矛盾仍须另一条算术输入。以有理 Bernoulli 系数直接约化，另对五颗素数的 600 个区间检验了前缀差和除数缩放。[从消失窗口得到不分歧扩张的秩](FIRST_CASE_UNRAMIFIED_RANK_FROM_SMOOTH_AUXILIARY_CONDUCTORS.md) · [区间符号与字符数的独立复算](verify_first_case_lerch_character_windows.py)
