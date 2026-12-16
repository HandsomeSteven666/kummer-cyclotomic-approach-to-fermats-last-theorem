# 六个自然范数的公共因子与一条权一关系

固定素指数 \(p\ge5,\ e=p-1,\ F=\mathbf Q(\xi)\)。在本原整数解 \(a^p+b^p+c^p=0\) 上写 \(X=a+b,\ Y=b+c,\ Z=c+a\)，三数两两互素。设
\[
 F_0(X,Y,Z)=(X+Z-Y)^p+(X+Y-Z)^p+(Y+Z-X)^p .
\]
这是原方程在两两之和坐标下的齐次式。沿用[非尖点范数稿第 6 节](FERMAT_EXTERNAL_IDEAL_NORM_AND_LOCAL_FIBRES.md)的首一多项式 \(P=P_p\in\mathbf Z[T]\)，\(d=\deg P=e^2\)。写 \(H(X,Y)=Y^dP(X/Y)\)。让 \(X,Y,Z\) 作全部排列得到六个正整数。先前的有理素数范围估计控制每个值自身；下面比较同一整数点上的六个值，包括各坏素的共同重数。

## 1. 两个范数同时消失的全部几何点

\(P\) 的根集 \(\Lambda\) 分成 \(e\) 组，第 \(j\) 组 \(\rho\) 满足 \(F_0(\rho,1,s_j)=0,\ s_j=-\xi^j\)，去掉尖点根 \(1+s_j\)。各组的根均简单。固定一个 \(p\) 进嵌入，\(v_\pi(1-\xi)=1\)，则每个根有 \(v_\pi(\rho)=1\)，且
\[
 \rho/\pi\bmod\pi=j(1-2\alpha),\qquad \alpha^{p-1}=2.
\]
这 \(d\) 个标记互异，且都不在 \(\mathbf F_p\)。因为剩余 Frobenius 把 \(\alpha\) 送至 \(2\alpha\)，它把右式中的常数与 \(\alpha\) 项分开。

在 \(F_0=0\) 的特征零射影曲线上，分子不同的两个有向值没有共同零点。证明分三种排列。相反方向要求两根 \(\rho\sigma=1\)，与其赋值矛盾。同分母要求 \(F_0(\rho,\sigma,1)=0\)，首尾相接要求 \(F_0(\rho\sigma,\sigma,1)=0\)，但在 \(p\) 处两式都约化为 \(F_0(0,0,1)=1\)。同一对坐标不能同时为零，所以这些仿射图覆盖了可能的共同零点。

对共同分子 \(X\)，给定 \(X/Y=\rho\) 属第 \(j\) 组，唯一可能的 \(X/Z\) 是
\[
                          \sigma=\rho/s_j,\qquad Z/Y=s_j.                \tag{1}
\]
交换后两个坐标，\(F_0\) 的对称性给 \(F_0(\rho/s_j,1,1/s_j)=0\)，且尖点条件也随交换保持，故 \(\rho/s_j\) 确为第 \(-j\) 组的根。反之，若 \(F_0(\rho\sigma,\sigma,\rho)=0\)，令 \(z=\rho/\sigma\)。模 \(\pi\) 有 \(F_0(0,1,z)=(1+z)^p\)，所以 \(z\equiv-1\)。即 \(\sigma/\pi\) 的剩余恰是 \(-\rho/\pi\)，在全部根中只有刚才找到的根有此标记。这也给出了成对公共零点的确数 \(d\)。

## 2. 包含坏素重数的整数 gcd 界

对每个分子 \(X\)，令 \(I_c^p=(a+\xi b)_{(p')}\)，定义 \(J_X\) 为
\[
                      (Z+\xi Y)_{(p')}=I_c J_X .
\]
交换 \(Y,Z\) 使两个理想都变为复共轭（主元差一个单位根），故 \(N J_X\) 不变。此定义在第二情形的非中央排列也有效。在 \(r\ne p\) 若 \(r\mid c\) 且某个标记上 \(Z+\xi Y=0\bmod r\)，则 \(a+\xi b=0\bmod r\)，且 \(r\nmid a+b\)。圆分分解给 \(v_{\mathfrak r}(a+\xi b)=p v_r(c)\)，同一标记上 \(Z+\xi Y=(a+\xi b)+(1+\xi)c\) 的赋值恰为 \(v_r(c)\)。底素其余标记不消失。因此 \(NJ_X\) 与 \(c\) 互素。在每个 \(r\mid NJ_X\) 上，\(z=Z/Y\equiv s_j\bmod r^w,\ w=v_r(NJ_X)\)，而 \(x=X/Y\) 与 \(1+s_j\) 的差在模 \(r\) 下为单位，因 \(Z+Y-X=2c\)，且这样的 \(r\equiv1\bmod p\)。恒等式
\[
                 F_0(x,1,s_j)=(x-1-s_j)R_j(x)
\]
给 \(NJ_X\mid H(X,Y)_{(p')}\)，对 \(H(X,Z)\) 亦然。下标表示正整数去掉 \(p\) 部。写 \(D_{XY}^{\mathbf Q}=H(X,Y)_{(p')}/NJ_X\)，它是有理正整数。

存在仅由 \(p\) 决定的可计算正整数 \(C_p\)，使
\[
 \begin{split}
 NJ_X\ &\mid\ \gcd(H(X,Y)_{(p')},H(X,Z)_{(p')})\ \mid\ C_p\,NJ_X,\\
 \gcd(H(X,Y)_{(p')},H(U,V)_{(p')})&\mid C_p \qquad(U\ne X),\\
 \gcd(D_{XY}^{\mathbf Q},D_{UV}^{\mathbf Q})&\mid C_p
                          \qquad((X,Y)\ne(U,V)).
 \end{split}                                                            \tag{2}
\]
这里 \(U,V\) 是排列中的坐标名。以下给一个有限整数乘积作证书，不要求分解它。取 \(K\) 为含所有根和 \(\xi\) 的分裂域，以 \(|\operatorname{disc}P|\) 为初始因子，乘以下各非零代数整数的绝对范数：

- 对所有 \(\rho,\sigma\in\Lambda\)，取 \(1-\rho\sigma,\ F_0(\rho,\sigma,1),\ F_0(\rho\sigma,\sigma,1)\)。
- 除去 (1) 中的配对，对其余每对再取 \(F_0(\rho\sigma,\sigma,\rho)\)。
- 对所有 \(\rho\) 和 \(j\)，取 \(\rho-(1+s_j)\)。由首位标记在 \(\mathbf F_p\) 外，这些差均非零。

固定 \(r\ne p\)，延拓赋值并取 \(v(r)=1\)。在任何参与共同整除的比值里分母、分子都是单位，因为两两之和互素、\(P\) 首一、\(P(0)=p^e\)。对 \(x=X/Y\) 取使 \(v(x-\rho)\) 最大的根；其余各根 \(\rho'\) 满足 \(v(x-\rho')\le v(\rho-\rho')\)，故 \(v(P(x))\le v(x-\rho)+v_r(\operatorname{disc}P)\)。对另一比值同样取 \(\sigma\)，记这两个最佳逼近深度的较小值为 \(b\)。不匹配时，把实际比值代进列表中对应的整数式给零，故该常数的赋值至少为 \(b\)，已被其范数覆盖。

匹配时 \(v(Z/Y-s_j)\ge b\)。若 \(b>0\)，则 \(\xi^j\) 为有理剩余，底素分裂。若 \(r\nmid c\)，此标记贡献 \(v_r(NJ_X)=v(Z/Y-s_j)\)。若 \(r\mid c\)，前述中央赋值计算给 \(v_r(c)=v(Z/Y-s_j)\)，由 \(X/Y=1+Z/Y-2c/Y\) 得 \(v(\rho-1-s_j)\ge b\)。两种情况均得 (2)。这一步在固定坏素处也界住除去 \(NJ_X\) 后的共同指数。只删去一个固定素集会丢失这项信息。

实际局部模型会遇到这些坏素。按 \(XY,XZ,YX,YZ,ZX,ZY\) 的顺序，取 \(p=7,\ r=43,\ (X/Y,Z/Y)=(6,36)\bmod43\)。费马方程与三个第一情形 Barlow 根均可提升，使六个范数的赋值依次为 \((w,0,0,1,1,0)\)，已直接验算 \(w=1,2,3\)。在 \(p=5,\ r=271\) 同样得到 \((w,0,0,0,1,0)\)。单凭这些局部方程无法把 (2) 中的常数换成一。[坏素及 24 组匹配标记重数检验](verify_six_norms_and_residual_branches.py)

## 3. 第二情形下，两个近互素余因子的带重数关系

现取 \(p\ge11,\ p\mid c,\ h=v_p(c),\ H_0=v_p(X)=ph-1\)。取 \(D_Y,D_Z\) 为[自然范数稿式 (11)](FERMAT_EXTERNAL_IDEAL_NORM_AND_LOCAL_FIBRES.md)在两个顺序上的实际整理想，绝对范数就是 (2) 的 \(D_{XY}^{\mathbf Q},D_{XZ}^{\mathbf Q}\)。与它们相配的外部理想为 \(J_X,\bar J_X\)。任一在复共轭下取负的字符 \(\chi\) 都有 \(\chi(J_X\bar J_X)=0\)。因此两个余因子乘积的此类字符可直接由两个主元求出。

记 \(\Phi\) 为已标定的四个非权一字符，首行为 \(\psi_W\)；另取固定权一字符 \(F_P\)，其第一层为 \(F(p^{1/p})\)。在局部奇权 \(t\ne1\) 用格 \(E_t\mathcal O_{F_\pi}\)；权一对数格为 \(\mathbf Z_p pG_1,\ G_1=E_1\xi\equiv-\pi\bmod\pi^2\)，\(F_P\) 在该格上满射。[权一字符的局部标定](SECOND_CASE_LINEAR_COMPLEMENTS_FIXED_CHARACTER.md) · [其余四个字符](FERMAT_FOUR_IDEALS_IN_FIXED_CYCLOTOMIC_TOWERS.md)

置 \(U=(1+\xi)/\pi,\ S=Y+Z=X+2c,\ B=D_YD_Z\)。有
\[
 \begin{split}
     v_p\psi_W(B)&=H_0+h-1,\\
     \mathfrak A&=B^{YZ} I_c^{\,p(p+1)a S},\\
     \Phi(\mathfrak A)&\in p^{H_0+h}\mathbf Z_p^4,\qquad
                         v_p F_P(\mathfrak A)=H_0+h-1 .                  \tag{3}
 \end{split}
\]
允许负的整数幂。证明使用同一局部幂级数 \(K(t)=R_1(t)/R_1(0)\)。其对数的奇部分在一次项为 \(t(2pU^e-e)U/2\)：由前稿第 7 节令 \(x=t/\pi\) 展开，且 \(1/\pi=(1+U)/2,\ \bar U=-U\)。对 \(v_p(t)=H_0\)，对数的二次及更高项在 \(\pi^{2(eH_0-1)}\mathcal O_{F_\pi}\)，因为 \(K\) 在 \(t/\pi\) 的系数整，对数的分母损失由 \(m(eH_0-1)-e v_p(m)\) 控制。把 \(t=X/Y,X/Z\) 相加，线性系数的参数和为 \(XS/(YZ)\)，其 \(p\) 赋值 \(H_0+h\)。又 \(2pU^e-e\equiv-1\bmod\pi\)。唯一的极点分次为权 \(-1\)，故 \(\psi_W\) 的满射标定给第一式，其他非权一成分不能抵消。共同外部因子已通过复共轭抵消。

对第二式，中央主元 \(\beta=(a+\xi b)/\pi\) 有 \((\beta)=I_c^p\)，其对数奇部的一次项为 \((X/a)U/2\)。在 \(\mathfrak A\) 中合并后，线性项恰为
\[
                      XS\,U(pU^e+1).
\]
由 \((U+1)^p=(U-1)^p\)，有 \(pU^e+1=-\sum_{3\le j\le p-2,\ j\ {\rm odd}}\binom pj U^{p-j}\)。其中 \(j=3\) 在乘回 \(U\) 后首见于 \(\pi\) 次，系数为 \(1/6\bmod p\)，其余项更深。这用到 \(p/\pi^e\equiv-1,\ \pi U\equiv2\)。因此上述输入的首位在 \(\pi^{e(H_0+h)+1}\)，正属权一，其余权投影属于 \(p^{H_0+h}\mathcal O_{F_\pi}\)。前面的误差严格深于该首位。整体互反仅改变共同符号；按权一格还要除去一个 \(p\)，即得 (3)。由此在四个旧字符同时为零的第 \(H_0+h\) 层，第五个字符给出了确定的非零位。

式 (2) 阻止两个自然余因子依靠同一批素的任意大共同重数实现式 (3)。不同素的 Artin 和仍可抵消。要将这条限制用于反证，须从原整数点得到能约束不同支撑之间的带重数符号关系。

同一非零位可以在完整射线类群中直接定位。设 \(N=e(H_0+h)+1\)，写 \(\mathfrak B=\mathfrak A/\bar{\mathfrak A}\)，对每个 \(m\ge1\) 有
\[
          \operatorname{ord}_{\mathrm{Cl}_{\pi^m}(F)}[\mathfrak B]
             =p^{\max(0,\lceil(m-N)/e\rceil)}.                          \tag{3a}
\]
事实上写前稿的两个自然主元为 \(C_Y,C_Z\)，则 \((C_Y C_Z)=B J_X\bar J_X\)，故 \(\mathfrak B\) 为主，具有范数到实子域为一的生成元
\[
    g=\left(\frac{C_YC_Z}{\bar C_Y\bar C_Z}\right)^{YZ}
          \left(\frac{\beta}{\bar\beta}\right)^{(p+1)aS}.
\]
各因子在 \(\pi\) 处除去有理单位后属于深主单位。由上面的奇部计算，\(\log g\equiv XS\pi/3\bmod\pi^{N+1}\)，所以 \(v_\pi(g^b-1)=N+e v_p(b)\) 对每个非零整数 \(b\) 成立。在 \(m>N\) 时，若全局单位 \(u\) 使 \(u g^b=1\bmod\pi^m\)，则 \(u\equiv1\bmod\pi^2\)。单位的 \(u/\bar u\) 是单位根，模 \(\pi^2\) 为一只能等于一。取共轭之商给 \(g^{2b}\equiv1\bmod\pi^m\)。反之若 \(N+e v_p(b)\ge m\)，直接取 \(u=1\)。这证明了 (3a)。特别地，对每个 \(k\ge0\)，\([\mathfrak B^{p^k}]\) 生成 \(\mathrm{Cl}_{\pi^{N+ke+1}}(F)\to\mathrm{Cl}_{\pi^{N+ke}}(F)\) 的核：它非零，而该核是一个阶 \(p\) 的局部单位分次的商。

## 4. 六个互素部分的大小

为给 (2) 一个显式上界，无须对分裂域的次数作阶乘估计。可把证书列表中的每一类代数整数直接全部相乘，再取绝对值，代替逐个取绝对范数。列表在绝对 Galois 群下稳定，包括剔除零值的操作，故乘积仍为非零有理整数，且每个局部赋值都由相应乘积控制。置 \(R=10p\)。每个根 \(|\rho|\le R\)：若 \(|\rho|>R\)，把 \(F_0(\rho,1,s_j)\) 除以 \(\rho^p\)，三项与 \(1,1,-1\) 的差各至多 \(\exp(2p/|\rho|)-1<1/4\)，不能相加为零。于是可取
\[
                 C_p\le(30p)^{(6p+4)d^2}.                               \tag{4}
\]
确实，三个 \(F_0\) 因子族各有至多 \(d^2\) 项，每项至多 \((3R)^{2p}\)。每个逆序差不超过 \((3R)^2\)，判别式不超过 \((2R)^{d(d-1)}\)，剩余 \(de\) 个差各不超过 \(3R\)。

置 \(\mathcal T=\max(|a|,|b|,|c|)\)。每个 \(D_{XY}^{\mathbf Q}\) 均含有一个只由 \(1\bmod p\) 的素组成的因子 \(L_{XY}\)，六个 \(L_{XY}\) 两两互素，且
\[
 L_{XY}\ \ge\
 \frac{(NI_c)\,\mathcal T^{d-e}}{(40p)^{(6p+7)d^2}}.                  \tag{5}
\]
先看不分裂素 \(r\ne p\)。在 \(r\mid H(X,Y)\) 的情况下，局部分解群有元素在 \(F\) 上非平凡，因而将最佳逼近根 \(\rho\) 送往另一标签的 \(\rho'\)，二者与有理 \(X/Y\) 的距离相同。于是 \(v(X/Y-\rho)\le v(\rho-\rho')\le v(P'(\rho))\)，又 \(v(P'(\rho'))=v(P'(\rho))\)。与第 2 节的估计合用得 \(v_r(H(X,Y))\le v_r(\operatorname{disc}P)\)。删除六个整数的全部不分裂素后，把每颗余素指定给其赋值最大的一个整数，平局任择。任一整数因此失去的分裂部分是 \(C_p\) 的因子，因为每个被舍去的素幂完整出现在另一个整数中。

最后估计分子。对 \(M=\max(|X|,|Y|)\)，若 \(|X/Y|\ge2R\)，\(H(X,Y)\ge(M/2)^d\)。否则 \(|Y|\ge M/(2R)\)。将非实根按复共轭配对，实点到每对根的距离之积至少为 \(|\rho-\bar\rho|^2/4\)。因判别式为非零整数，全体根对差的绝对值之积至少为一，而所有差均至多 \(2R\)。相乘得统一下界 \(H(X,Y)\ge M^d/(4R)^{d^2}\)。前稿实不等式给 \(M\ge\mathcal T/(3p)\)，又 \(NJ_X\le(4\mathcal T)^e/(NI_c)\)，且 \(H\) 的 \(p\) 部至多 \(p^e\)（当 \(p\mid X\) 时逐根用 \(v_p(\rho)=1/e\)，否则为单位）。故 \(D_{XY}^{\mathbf Q}\ge (NI_c)\mathcal T^{d-e}/(40p)^{2d^2}\)。再除以 \(|\operatorname{disc}P|C_p\) 得 (5)。特别地在 \(\mathcal T>(40p)^{10p^3}\) 时，六个因子各至少含一颗互不相同的分裂素。该阈值由 \((6p+7)d^2/(d-e)<10p^3\) 得到。

若要排除任意预先指定的有限素集 \(S\)，还可使用整数根得到更强的渐近估计。将 \(C_p\)、前稿的固定坏素及 \(p\) 的所有素因子添入 \(S\)。令 \(L^{(S)}_{XY}\) 为 \(D_{XY}^{\mathbf Q}\) 的全部 \(S\) 外部分。六者两两互素，且对每个 \(\varepsilon>0\)
\[
       L^{(S)}_{XY}\gg_{p,S,\varepsilon}
                     (NI_c)\mathcal T^{\,d-e-2/p-\varepsilon}.          \tag{6}
\]
因为 \(n_X^p=\kappa_X X,\ n_Y^p=\kappa_Y Y\)，\((n_X,n_Y)\) 本原，包括 \(p\) 处。将 \(H(U^p/\kappa_X,V^p/\kappa_Y)\) 清常数分母，得到次数 \(pd\)、判别式非零的整数二元型。非零性由 \(P\) 无重根且无零根、无无穷远根得到。对 \((n_X,n_Y)\) 用 Bugeaud–Evertse–Győry 定理 2.4(i)，并用 \(H(X,Y)\asymp_p\mathcal T^d\)，得其 \(S\) 部 \(\ll_{p,S,\varepsilon}\mathcal T^{2/p+\varepsilon}\)。再用 \(NJ_X\ll_p\mathcal T^e/(NI_c)\) 即得 (6)。这一常数一般无效；(5) 不依赖此逼近定理。二者控制素幂总量，要与 (3) 冲突仍须控制这些素的特定 Artin 值。[Bugeaud–Evertse–Győry 原文，定理 2.4](https://irma.math.unistra.fr/~bugeaud/travaux/BuEvGy-AAdef.pdf)
