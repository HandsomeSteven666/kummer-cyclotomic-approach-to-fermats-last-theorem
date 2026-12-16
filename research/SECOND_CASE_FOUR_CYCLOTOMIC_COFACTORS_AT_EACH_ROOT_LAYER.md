# 第二情形四个圆分余因子的首位及原始非幂素

设 \(a^p+b^p+c^p=0\) 为本原非零整数点，\(p\ge59,\ p\mid c,\ h=v_p(c)\ge3\)。令 \(S=a+b+c,\ g=\gcd(S,ab+bc+ca)>0,\ \lambda=S/g\)。本稿的额外条件是下列四个整数都为 \(N=p^D,\ D\ge1\) 次幂。取正整数根
\[
 g x_1^N=a^2-bc,\quad g y_1^N=a^2+ac+c^2,\qquad
 g x_2^N=b^2-ac,\quad g y_2^N=b^2+bc+c^2 .
\]
四底两两互素且 \(p\nmid g\)。在实际第二情形，它们的每颗素因子都是 \(1\bmod p^2\)：逐素分解先给 \(1\bmod p\)，而两中心的 Bernoulli 恒等式对每颗 \(\ell\mid V\) 给 \(\ell^{\operatorname{ord}_p\ell}\equiv1\bmod p^2\)。故四个初始根都为 \(1\bmod p^2\)。[两中心恒等式，§2](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md) 记
\[
 m=x_i^N-y_i^N=-\lambda c,\qquad
 \delta=x_1^N-x_2^N=y_1^N-y_2^N=\lambda(a-b).
\]
则 \(v_p(m)=2h,\ v_p(\delta)=h\)。以下仅使用这四根；原先的其他两底可以没有整数根。[四底与根差](SECOND_CASE_TWO_POWER_COFACTORS_AND_THE_INTEGER_OF_ORDER_P_PLUS_TWO.md) · [归一化因子的素支撑，§3](SECOND_CASE_SIXTH_ORDER_CONTACT_AT_THE_COMMON_COORDINATE_OF_THREE_AND_P.md)

对 \(1\le d\le D\) 定义
\[
 H_{i,d}=\Phi_{p^d}(x_i,y_i)/p,\quad
 V_{x,d}=\Phi_{p^d}(x_1,x_2)/p,\quad
 V_{y,d}=\Phi_{p^d}(y_1,y_2)/p ,
\]
其中 \(\Phi\) 表示齐次圆分多项式。这些都是与 \(p\) 互素的正整数。顶层 \(H_{i,D}\) 是既有小纯根域末端判据中的原始余因子 \(\Phi_p(x_i^{N/p},y_i^{N/p})/p\)；另外两份顶层余因子对应另一幂差 \(\delta\)。

## 1. 四个余因子的首位展开【本稿推导】

必有 \(h\ge D+1\) 及 \(p^{D+1}\mid a^2-g\)。在 \(\mathbf F_p\) 中定义
\[
       k=\frac{a^2-g}{g p^{D+1}},\qquad j=\frac{ac}{g p^{D+1}} .
\]
所有四份余因子 \(C\) 都满足 \(C\equiv1\bmod p^d\)，其首位在每层相同：
\[
 \begin{array}{c|cccc}
 C&H_{1,d}&H_{2,d}&V_{x,d}&V_{y,d}\\ \hline
 (C-1)/p^d\bmod p&-k-j&-k+j&-k&-k .
 \end{array}                                                        \tag{1}
\]
每个非零格都强迫在该余因子中存在素数 \(\ell\)，使
\[
     v_p(\ell-1)=d,\qquad p\nmid v_\ell(C).
                                                                    \tag{2}
\]
该素处对应初始根比有精确阶 \(p^d\)，而 \(v_\ell(C)\) 恰为 \(v_\ell(m)\)（两横边）或 \(v_\ell(\delta)\)（两竖边）。因此，对任何一条首位非零的边，在其幂差中至少有 \(D\) 颗互异的低重数素，且顶层的原始余因子必非整数 \(p\) 次幂。不同边的见证另行计数，可能重合。

**证明。** 两归一底的差为 \(\delta\)，而 \((1+pz)^N\equiv1\bmod p^{D+1}\)，故 \(h\ge D+1\)。再由 \(p^{D+1}\mid c\) 及 \(gx_1^N=a^2-bc\)，得 \(p^{D+1}\mid a^2-g\)。因 \(v_p(a+b)=ph-1\ge D+2\)，有 \(b\equiv-a\bmod p^{D+2}\)；故第一组两个归一底减一后除以 \(p^{D+1}\) 的剩余同为 \(k+j\)，第二组同为 \(k-j\)。对 \(r\equiv1\bmod p\)，逐次二项展开给
\[
        (r^{p^D}-1)/p^{D+1}\equiv(r-1)/p\bmod p .
\]

对 \(u,v\in1+p\mathbf Z_p\) 写 \(F(u,v)=\Phi_p(u,v)/p\)。令 \(U=u-1,\ V=v-1\)，则多项式恒等式为
\[
 F(1+U,1+V)=\sum_{s=0}^{p-1}\frac1p\binom p{s+1}
                     \sum_{i=0}^s U^iV^{s-i}.                       \tag{3}
\]
这是将 \(\big((1+U)^p-(1+V)^p\big)/(p(U-V))\) 展开。只有 \(s=p-1\) 项系数不整。若 \(U,V\in p^d\mathbf Z_p\)，此项赋值至少 \((p-1)d-1\ge2d\)。因此模 \(p^{d+1}\) 有
\[
             F(u,v)\equiv1+\tfrac{p-1}2(U+V).
\]
代入各对的 \(u=r^{p^{d-1}}\)，其 \(U/p^d\equiv(r-1)/p\bmod p\)，即得 (1)。

由整数根两两互素，每个 \(\ell\ne p\) 整除 \(\Phi_{p^d}(r,s)\) 当且仅当 \(r/s\bmod\ell\) 有阶 \(p^d\)，此时 \(\ell\equiv1\bmod p^d\)。因 \(\ell\nmid p\)，其重数等于在全部 \(r^N-s^N\) 中的重数。野素在 \(\Phi_{p^d}(r,s)\) 中重数恰为一，可直接由 (3) 得出。于是
\[
 \frac{C-1}{p^d}\equiv
    \sum_{\ell\mid C}v_\ell(C)\frac{\ell-1}{p^d}\pmod p .
                                                                    \tag{4}
\]
若此和非零，至少有一项非零，给出 (2)。

**实际点的下一位。** 对开头的费马点，既有 \(x_i,y_i\equiv1\bmod p^2\) 使 \(h\ge D+2,\ p^{D+2}\mid a^2-g,\ k=j=0\)。此时可将 (1) 左边改为 \((C-1)/p^{d+1}\)，右边的 \(k,j\) 改为 \(k'=(a^2-g)/(g p^{D+2}),\ j'=ac/(g p^{D+2})\) 的剩余，结论仍逐项等于 \(-k'-j',-k'+j',-k',-k'\)。证明完全在 (3) 内：此时 \(u-1,v-1\) 均在 \(p^{d+1}\mathbf Z_p\)，且初始根的首个允许数字为 \((r-1)/p^2\)。该位非零只直接迫使某个因子满足 \(v_p(v_\ell C)+v_p(\ell-1)\le d+1\)，其中可有 \(p\Vert v_\ell C\)。下文 §4 通过端点的逐素分裂得到更强的非幂排除。

当 \(D=1\) 时，已证 \(a\in\mathbf Q_p^{\times p^2}\)，所以 \(a^{2(p-1)}\equiv1\bmod p^3\)。又 \(a^2/g\equiv1\bmod p^2\)，故 \(k=0\) 当且仅当 \(g^{p-1}\equiv1\bmod p^3\)。形式蕴涵
\[
 g^{p-1}\not\equiv1\bmod p^3\quad\Longrightarrow\quad
 H_{1,1},H_{2,1},V_{x,1},V_{y,1}
       \ \text{各有一颗满足 (2) 的素，四个均非 }p\text{ 次幂}.          \tag{5}
\]
是 (1) 的算术校验。在实际第二情形，两中心恒等式已使 (5) 左边不发生。[野处原坐标的 \(p^2\) 次根，§1](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

## 2. 两种配对的精确差与不共用的素【本稿推导】

每层还有两个完整的等式
\[
 \begin{split}
 v_p(H_{1,d}/H_{2,d}-1)&=h-D+d-1,\\
 v_p(V_{x,d}/V_{y,d}-1)&=2h-D+d-1 .
 \end{split}                                                        \tag{6}
\]
在两份 \(H\) 的素支撑对称差中，至少一颗素满足
\[
 v_p(v_\ell(m))+v_p(\ell-1)\le h-D+d-1.                             \tag{7}
\]
两份 \(V\) 亦然，将 \(m,h\) 分别换为 \(\delta,2h\)。特别地，(7) 只选恰一条横边的初始根比在该素有阶 \(p^d\) 的素。遍历全部 \(D\) 层时，每颗素最多涉及两个不同的层，因为两条根比各自只有一个剩余阶。因此这些横边不共用的素至少有 \(\lceil D/2\rceil\) 颗，每颗满足 \(v_p(v_\ell(m))\le h-D-1\)。

**证明。** 令 \(Q=p^{D-d+1}\)。任意 \(u,v\in1+p\mathbf Z_p\)，有
\[
      (u^Q-v^Q)/(Q(u-v))\equiv1\bmod p .
\]
这可将 \(Q\) 逐层分解，所有因子均为 (3) 的归一化和。在 \(u=r^{p^{d-1}},v=s^{p^{d-1}}\) 时，故 \(u-v\) 的首位即 \((r^N-s^N)/Q\) 的首位。若同时移动 (3) 的两变量，两个改变量 \(\eta_1,\eta_2\) 的赋值均至少为 \(t\ge1\)，则
\[
 F(u+\eta_1,v+\eta_2)-F(u,v)
       \equiv\tfrac{p-1}2(\eta_1+\eta_2)\pmod{p^{t+1}}.             \tag{8}
\]
对 (3) 中 \(2\le s\le p-2\)，单项式相减至少含一个 \(\eta\) 和另一个 \(p\) 因子；\(s=p-1\) 即使再除以 \(p\) 也有 \(t+p-3\ge t+1\) 的赋值。比较两条横边时，\(\eta_1,\eta_2\) 都与 \(\delta/Q\) 有相同首位，故 \(t=h-D+d-1\)，线性主项非零。比较两条竖边时，二者都与 \(m/Q\) 有相同首位，故 \(t=2h-D+d-1\)。所得差即与 (6) 中比值减一有相同赋值。

同一层的某颗素若同时整除 \(H_{1,d},H_{2,d}\)，在两边均取得 \(v_\ell(m)\)，所以在比值中完全约去。其余每颗素在比值中的指数恰为 \(\pm v_\ell(m)\)。提升指数给 \(v_p(\ell^{\pm v_\ell(m)}-1)=v_p(\ell-1)+v_p(v_\ell(m))\)。若每项都比 (7) 右边大，与 (6) 矛盾。竖边证明相同。

实际最浅深度是 \(h=D+2\) 或更大。取等时 (7) 的每一个横层见证有 \(v_p(\ell-1)\in\{d,d+1\}\)，若等于 \(d+1\) 则 \(p\nmid v_\ell(m)\)，若等于 \(d\) 则 \(p^2\nmid v_\ell(m)\)。是否必须有非幂见证由 §5 的更强判据决定。

## 3. 两类不同原始素给出的同域类群秩【本稿推导】

令 \(K=\mathbf Q(\zeta_p),\ M=K(\sqrt[p]m)\)。若两份 \(H_{i,D}\) 都非 \(p\) 次幂，又有一颗 \(p\nmid v_\ell(m)\) 的素只整除其中一份，则两条横边在 \(M\) 上的末端根类线性独立。故其普通类群模去 \(pm\) 上素类后有初等 \(p\) 商，秩至少为
\[
 2L,\qquad L=p-1-\max(1,\lfloor p-2h+2h/p\rfloor+1)\ge4 .
\]
这排除了两条横边一起只生成一个末端方向的可能。

确实，对每个 \(\ell\) 满足 \(\ell\mid H_{1,D}H_{2,D}\) 及 \(p\nmid v_\ell(m)\)，记一行，含两个普通根比 \(x_i^{N/p}/y_i^{N/p}\bmod\ell\) 相对同一 \(\mu_p\) 生成元的指数。由假设，至少有一行只一项非零，两列又各自都在某行非零。故行秩二。所选素均在 \(M/K\) 全分歧。对任一假设为零的末端线性组合，用加权范数判据在这些全分歧素逐一约化，该组合系数必须与每行正交，故只能全零。对两条末端类向下读取同一个有效的野处差分区间，取最低次非零项再乘群环差分，得到两条长度 \(L\) 的独立串。相关全分歧惯性公式及局部开根阈值见[显式末端类，§§2、4](SECOND_CASE_A_PRESCRIBED_PAIR_OF_ROOTS_AT_THE_WILD_COORDINATE.md)及[两个末端向量的检测，§3](SECOND_CASE_TWO_POWER_COFACTORS_AND_THE_INTEGER_OF_ORDER_P_PLUS_TWO.md)。

在实际点中 (7) 单独未必使顶层不共用素具有低重数。普通类群秩下界本身也没有给出矛盾。

## 4. 任意圆分层的端点素判据【本稿推导】

设 \(p\ge5,\ d,s\ge1\)，\(x,y\) 为非零互素整数且 \(p\mid x-y\)。若
\[
              \Phi_{p^d}(x,y)/p=W^{p^s}\qquad(W\in\mathbf Z),
\]
则每颗 \(\ell\mid xy\) 都满足
\[
              v_p\big(\ell^{\operatorname{ord}_p(\ell)}-1\big)
                         \ \ge\ d+s.                                \tag{9}
\]
其中 \(\operatorname{ord}_p(\ell)\) 指 \(\ell\bmod p\) 的乘法阶。特别在 \(\ell\equiv1\bmod p\) 时，(9) 就是 \(\ell\equiv1\bmod p^{d+s}\)。

**圆分层的权一类群。** 令 \(K_d=\mathbf Q(\eta)\)，\(\eta\) 为本原 \(p^d\) 次单位根。写 \(K_1=\mathbf Q(\zeta_p)\)，\(\Gamma=\mathrm{Gal}(K_d/K_1)\)，\(T\le\mathrm{Gal}(K_d/\mathbf Q)\) 为阶 \(p-1\) 的子群。记 \(\omega\) 为 \(T\) 的 Teichmüller 特征。\(\mathrm{Cl}(K_1)\) 的 \(p\) 部分在权 \(\omega\) 上为零：整数 Stickelberger 元 \(p\Theta=\sum_{a=1}^{p-1}a\sigma_a^{-1}\) 消去类群，且其在该特征的值为 \(\sum a/\omega(a)\equiv-1\bmod p\)。[Stickelberger 定理及特征分解，Sharifi 第 4 章](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)

这个消失对所有 \(K_d\) 成立。若某一高层的 \(\omega\) 分量非零，把它模 \(p\) 化，再取 \(\Gamma\) 的余不变量，有一个非零的阶 \(p\) 商（有限 \(p\) 群在特征 \(p\) 的增广理想幂零）。由普通类域论，其对应不分歧扩张 \(L/K_d\)，商的核在 \(T,\Gamma\) 下稳定。故 \(L/\mathbf Q\) 正规。群 \(E=\mathrm{Gal}(L/K_1)\) 是循环群 \(\Gamma\) 的中心扩张，所以阿贝尔。\(K_1\) 唯一的野素在 \(K_d/K_1\) 全分歧，在 \(L/K_d\) 不分歧；因此 \(E\) 中的惯性 \(I\) 同构映到 \(\Gamma\)。因 \(E\) 阿贝尔且在所有该素之上的素间传递，\(I\) 不依所选上素，又在 \(T\) 下稳定。于是 \(L^I/K_1\) 是非平凡的处处不分歧度 \(p\) 扩张，群 \(E/I\cong\mathrm{Gal}(L/K_d)\) 带权 \(\omega\)，违背底层消失。

**去掉野单位根。** 取
\[
           \rho=-\eta^{-1}\frac{x-\eta y}{x-\eta^{-1}y}\in K_d^\times .
\]
非野素若整除某个 \(x-\eta^u y,\ (u,p)=1\)，便不整除任何其他这样的因子，因为 \(x,y\) 互素，而不同单位根之差只有野素因子。因此 \(\rho\) 的每个非零非野赋值是 \(\Phi_{p^d}(x,y)\) 对应完整重数的正值或负值，在假设下被 \(p^s\) 整除。野素上分子分母的赋值相同。用 \(\pi=1-\eta\) 归一化当地赋值为 \(v(\pi)=1\)，绝对分歧指数为 \(e=(p-1)p^{d-1}\)。因 \(x-y\in p\mathbf Z\)，逐项整理给
\[
       \rho=\frac{1+(x-y)/(y(1-\eta))}
                  {1+(x-y)/(y(1-\eta^{-1}))}
                     \ \in 1+\pi^{e-1}O_{K_{d,p}}.                 \tag{10}
\]
对赋值全被 \(p^s\) 整除的幂类取权 \(\omega\)。其理想类的 \(p^s\) 挠已消失，所以只剩全局单位的像（将主理想的全部赋值除以 \(p^s\)，取其理想类，即得这个正合列）。复共轭的负单位部分由 \(\mu_{p^d}\) 生成：全局单位 \(v\) 的 \(v/\bar v\) 是所有阿基米德共轭绝对值均为一的代数整数，因而是单位根，且 \(2\) 在模 \(p^s\) 可逆。取整数群环元 \(E_\omega\) 代表模 \(p^s\) 的权一幂等元，遂有
\[
                     \rho^{E_\omega}=\eta^t z^{p^s},\qquad z\in K_d^\times .
\]
若 \(\eta^t\notin\mu_{p^d}^{p^s}\)，必有 \(r=v_p(t)<\min(d,s)\)，于是 \(v(\eta^t-1)=p^r\)。由 (10) 知 \(z\) 是野单位且剩余为一。对这样的单位迭代 \(v(z^p-1)\ge\min(pv(z-1),\,e+v(z-1))\)，得
\[
            v(z^{p^s}-1)\ge\min(p^s,p^{d-1}+1)>p^r .
\]
但 (10) 在 \(T\) 下稳定，左侧 \(\rho^{E_\omega}\) 与一之差的赋值至少 \(e-1>p^{d-1}\)。矛盾。故 \(\rho^{E_\omega}\) 本身为 \(K_d\) 中的 \(p^s\) 次幂。

**端点约化。** 对任意 \(\ell\mid x\) 或 \(\ell\mid y\)，\(\ell\ne p\)。在 \(K_d\) 的任一 \(\ell\) 上素处，\(\sigma_u\rho\) 分别约化为 \(-\eta^u\) 或 \(-\eta^{-u}\)。因 \(\omega(E_\omega)\equiv1\bmod p\)，\(\rho^{E_\omega}\) 的约化除去一个符号后仍为本原 \(p^d\) 次根。负号是奇次幂，故该剩余域中一个本原 \(p^d\) 次根为 \(p^s\) 次幂。令 \(f=\operatorname{ord}_p(\ell)\)，\(b=v_p(\ell^f-1)\)。提升指数给 \(\ell\) 在 \(K_d\) 的剩余度为 \(f_d=f p^{\max(0,d-b)}\)。剩余乘法群为循环群，遂有
\[
       d+s\le v_p(\ell^{f_d}-1)=\max(d,b),
\]
必有 \(b\ge d+s\)。这证 (9)。

## 5. 原始余因子的排除范围【本稿推导】

将 (9) 应用于开头的四根。其所有端点素数本来均为 \(1\bmod p\)。所以任一条边的第 \(d\) 层余因子若是 \(p^s\) 次幂，该边两个初始根的**每颗素因子**都必须是 \(1\bmod p^{d+s}\)。这比根整数乘积的一个同余更强；任何单颗不合格的端点素就迫使对面幂差中出现重数不被 \(p^s\) 整除、且在该边有阶 \(p^d\) 的实际素。

两份 \(H_{i,d}\) 若同时是 \(p^s\) 次幂，则四根均为 \(1\bmod p^{d+s}\)，四个底均为 \(1\bmod p^{D+d+s}\)。由 \(\delta\) 进而必须 \(h\ge D+d+s\)；再用 \(gx_1^N=a^2-bc\) 得 \(p^{D+d+s}\mid a^2-g\)。甚至 \(V_{x,d},V_{y,d}\) 只要其中一份是 \(p^s\) 次幂，就已强迫相应两个底之差 \(\delta\) 的赋值至少为 \(D+d+s\)。归纳为
\[
 h<D+d+s \ \Longrightarrow\
 \begin{cases}
  H_{1,d},H_{2,d}\text{ 至少一份非 }p^s\text{ 次幂},\\
  V_{x,d},V_{y,d}\text{ 各自非 }p^s\text{ 次幂}.
 \end{cases}                                                       \tag{11}
\]
用于真实第二情形点，新增的顶层范围为
\[
              D+2\le h\le2D,\qquad D\ge2 .
\]
其中两横边的**顶层原始余因子至少一份非 \(p\) 次幂**，而两份顶层竖边余因子都非 \(p\) 次幂。最先的一组是 \(D=2,\ h=4\)。若进一步有 \(g\not\equiv a^2+ac,\ a^2-ac\bmod p^{h+1}\)，则两份横边分别非幂：否则该行两底都须模 \(p^{2D+1}\) 为一，但模 \(p^{h+1}\) 的分子分别为 \(a^2+ac\) 或 \(a^2-ac\)。

此前的类群判据因此适用于两座底域：在 \(K_1(\sqrt[p]m)\) 至少有长度 \(L\) 的普通商块，在 \(K_1(\sqrt[p]\delta)\) 有至少一个长度 \(p-1-\max(1,\lfloor p-h+h/p\rfloor+1)\) 的块。两份竖边非幂本身只说明两份相应末端都非零；它们是否独立仍由惯性行判别。当 \(h\ge2D+1\) 但 \(p^{2D+1}\nmid a^2-g\) 时，两个横边的顶层亦不可能同时为幂。对于 \(D=1,\ s=1\)，(9) 对端点要求的两位分裂是旧结果所已保证的；一般的 \(h=3,\ D=1\) 仍待解决。

## 6. 在最浅野深度仍能使用的五处检验【本稿推导】

设 \(p\equiv3\bmod4,\ 5\nmid abc\)。下述余数 \(\kappa_p\in\mathbf F_p\) 完全由 \(p\) 决定。令 \(f=\operatorname{ord}_p(5)\)，在
\[
       R=\mathbf F_5[X]/\Phi_p(X),\qquad
       e_u\in\{1,\ldots,p-1\},\quad e_u\equiv-u^{-1}\bmod p
\]
中计算
\[
 \mathcal T=X^{-1}\prod_{u=1}^{p-1}
         \left(\frac{2-X^u}{2-X^{-u}}\right)^{e_u},\qquad
 \mathcal T^{(5^f-1)/p}=X^{\kappa_p}.                              \tag{12}
\]
**若 \(\kappa_p\ne0\)，则每一高度、每一根深度 \(D\) 都至少有一份顶层横边余因子非 \(p\) 次幂。** 若 \(a\equiv b\bmod5\)，两份顶层横边余因子各自非幂。若 \(a\not\equiv b\bmod5\)，还有一份顶层竖边余因子非幂。此处无需在整数中先分解余因子；特别包括 \(h=3,\ D=1\)。

**定义与证明。** 环 \(R\) 是有限域 \(\mathbf F_{5^f}\) 的直积。\(2\) 的阶为四，故所有分母可逆。对任意互素的普通根 \(A,B\)，若 \(\Phi_p(A,B)/p\) 为 \(p\) 次幂，§4 已证
\[
   \left(-\zeta_p^{-1}\frac{A-\zeta_p B}{A-\zeta_p^{-1}B}\right)^
        {\sum_{u=1}^{p-1} e_u\sigma_u}\in K_1^{\times p}.
\]
因为 \(e_u\) 给模 \(p\) 的权一投影。若 \(A/B\equiv2\bmod5\)，其投影约化为 \(\mathcal T\) 乘一个符号：\(\sum u e_u\equiv1\bmod p\)。符号是 \(p\) 次幂。若 \(A/B\equiv3=2^{-1}\bmod5\)，归一共轭比改为前者的倒数；其两项相乘恰为一。于是两种比值都必须使 (12) 的读数为零。存在唯一的 \(\kappa_p\)，因为在每个分量中提升指数后元素都在 \(\mu_p\)。把 \(X\) 换为 \(X^v,\ v\in\mathbf F_p^\times\)，投影类变成原类的 \(v\) 次方，故分量所读指数相对于相应 \(X\) 全相同。

在 \(\mathbf F_5^\times\) 内，\(p\) 次幂就是取逆。因此费马方程给 \(a^{-1}+b^{-1}+c^{-1}=0\)。将三坐标同乘一个单位后，其有序位置只有下表三种：固定 \(a=1\) 可直接枚举其余两个单位。这三种的 \(S\) 模五都非零，故 \(5\nmid g\)。普通根 \(A_i=x_i^{N/p},B_i=y_i^{N/p}\) 的 \(p\) 次幂是原四底；取根在 \(\mathbf F_5^\times\) 内亦是取逆。各齐次比中的缩放和 \(g\) 相消，剩余为

| \((a,b,c)\) 的射影代表 | \(A_1/B_1\) | \(A_2/B_2\) | \(A_1/A_2\) | \(B_1/B_2\) |
| --- | ---: | ---: | ---: | ---: |
| \((1,1,2)\) | 3 | 3 | 1 | 1 |
| \((1,2,1)\) | 2 | 4 | 2 | 4 |
| \((2,1,1)\) | 4 | 2 | 3 | 4 |

(12) 非零时，每个读数为二或三的格都排除对应原始余因子为幂。用整个直积环精确计算，\(p=59,67,71\) 的 \((f,\kappa_p)\) 依次为 \((29,37),(22,61),(5,64)\)。这些指数用于校验公式；对任意更大指数，定理仍以它自身的 (12) 为条件。没有推定所有素指数的 \(\kappa_p\) 都非零。

## 7. 同时强迫整除野坐标的辅助素【本稿推导】

令 \(q>3\) 为素数且 \(q-1\mid p+1\)，再要求 \(q^{p-1}\not\equiv1\bmod p^2\)。在 (12) 以 \(\mathbf F_q\) 代 \(\mathbf F_5\)，用 \(f=\operatorname{ord}_p(q)\) 和指数 \((q^f-1)/p\)，将常数 \(2\) 换为 \(t\in\mathbf F_q\setminus\{0,1\}\) 得 \(\kappa_{p,q}(t)\)。有 \(p\nmid q-1\) 且 \(q\ne p\)，所以分母均可逆。置
\[
       Z_{p,q}=\{t\in\mathbf F_q\setminus\{0,1\}:\kappa_{p,q}(t)=0\}.
\]
若 \(Z_{p,q}\cap(1-Z_{p,q})=\varnothing\)，则
\[
       H_{1,D},H_{2,D}\text{ 同为 }p\text{ 次幂}
                          \quad\Longrightarrow\quad q\mid c,\quad q\mid T,
       \qquad T^p=p(a+b).                                          \tag{13}
\]
所有满足该有限域检验的不同 \(q\) 可以同时收入 \(T\) 的因子。反之，若已知其中一个 \(q\nmid c\)，便在任意 \(h,D\) 强迫一份原始非幂余因子。

确实，由 \(q^{p-1}\not\equiv1\bmod p^2\)，第二情形的坐标素条件给 \(q\nmid ab\)，两中心公式给 \(q\nmid V\)。若 \(q\nmid c\)，则 \(p\equiv-1\bmod q-1\) 使模 \(q\) 费马方程成为 \(a^{-1}+b^{-1}+c^{-1}=0\)，即 \(P=ab+bc+ca=0\)。有 \(q\nmid S\)，否则 \(q\mid g\mid V\)。从 \(L_a=Sa-P,\ Q_b=S(a+c)-P\) 得
\[
 (A_1/B_1)^p=a/(a+c),\qquad (A_2/B_2)^p=b/(b+c)\pmod q ,
\]
且所有分母非零。因为 \(p\) 次幂就是求逆，两比等于 \(r=1+c/a\) 及 \(1+c/b=1-r\)，最后一式用 \(P=0\)。它们均不为零或一。如果两余因子均为幂，§6 的权一剩余检验强迫 \(r,1-r\in Z_{p,q}\)，矛盾。因此 \(q\mid c\)。此时 \(a^p=-b^p\bmod q\)，由 \(p\) 次幂在 \(\mathbf F_q^\times\) 上单射，\(q\mid a+b\)，故 \(q\mid T\)。[坐标素的权一同余，§1](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [\(V\) 的每个素因子的同余，§2](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

以已知指数 \(p=59\) 检查 (13)，\(q=5,7,11,13,31\) 的 \(Z\) 都仅为 \(\{-1\}\)，\(q=61\) 的 \(Z=\{24,28,60\}\)；六个集合均与相应的 \(1-Z\) 不交，且六个 \(q\) 均通过上述有理同余。故 (13) 在这例同时给 \(9\,464\,455\mid T\)。这项算例检验有限域计算及多素合并；一般指数的结论是可逐颗检验的 (13)。

[整数与局部复核](verify_four_cyclotomic_cofactors_at_each_root_layer.py)
