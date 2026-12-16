# 六个原二次因子在每一有限层的整体元素范数

取同指数同情形中高度最小的本原非零费马点 \(a^p+b^p+c^p=0\)，\(p\ge7\) 为素数，沿用 \(p\nmid V=a^{2p}+(ab)^p+b^{2p}\)。在第一情形这里采用原稿所引的小阶排除，第二情形直接有 \(p\nmid V\)。以下计算分数域的元素范数。写 \(x_a=a,x_b=b,x_c=c\)，按循环次序使用 \(i,j,k\)。定义
\[
 D_i=x_j^2+x_jx_k+x_k^2,\quad E_i=x_i^2-x_jx_k,\quad
 T=ac^4/b^5,\quad K_n=\mathbf Q(T^{1/p^n}).
\]
总取实根。若 \(T\) 为有理 \(p\) 次幂，本原性及 \(p\nmid 20\) 迫使三个坐标都是有符号整数 \(p\) 次幂。第一情形任选两坐标，第二情形选高坐标和一低坐标，其和又是整数 \(p\) 次幂，从而得到严格较小的同情形原点。因此 \(T\notin\mathbf Q^{\times p}\)，\([K_n:\mathbf Q]=p^n\)。[坐标根与极小性、六个因子的私有素](FERMAT_FROBENIUS_AT_THE_ACTUAL_SYMMETRIC_NORM_PRIMES.md)

## 1. 整体范数的充要条件【本稿推导】

令 \(g=\gcd(a+b+c,ab+bc+ca)>0\)，\(\mathcal G=\{D_a,D_b,D_c,E_a,E_b,E_c\}\)。原六因子定理给出 \(G/g>1\)，其支撑两两互斥且与 \(g\) 互素。每颗 \(q\mid G/g\) 都有 \(q\equiv1\bmod3p\)，\(d_q=v_q(G)=v_q(V)\)，且 \(T\bmod q\) 的乘法阶恰为 \(p\)。设
\[
 b_G=\min_{q\mid G/g}\{v_p(q-1)+v_p(d_q)\},\qquad
 h_G(n)=\max(0,n+1-b_G).
\]
令 \(u_i,v_i\in\mathbf Z,\ s=\sum_i(u_i+v_i)\)，
\[
 Y=\prod_i D_i^{u_i}E_i^{v_i}.
\]
则 \(Y\in N_{K_n/\mathbf Q}K_n^\times\) 当且仅当下列两组条件同时满足。

1. 对每个 \(i\)，有 \(p^{h_{D_i}(n)}\mid u_i,\ p^{h_{E_i}(n)}\mid v_i\)。
2. 对每颗 \(r\mid x_i,\ r\ne p\)，在 \(\mathbf F_r^\times\) 写 \(\eta=-x_j/x_k\)，故 \(\eta^p=1\)。取
\[
 \begin{aligned}
 \lambda_r&=v_p(r-1), & A_r&=v_p(v_r(T)),\\
 U_r&=T/r^{v_r(T)},&
 B_r&=\begin{cases}
 v_p((r-1)/\operatorname{ord}_r(\bar U_r)),&p\mid\operatorname{ord}_r(\bar U_r),\\
 +\infty,&p\nmid\operatorname{ord}_r(\bar U_r),
 \end{cases}\\
 k_r&=\min(A_r,B_r,\lambda_r),&
 w_r(n)&=\min\{\max(0,n-A_r),\lambda_r-k_r\}.
 \end{aligned}
\]
要求
\[
 x_k^{\,2s}\eta^{\,2u_k+v_i+2v_j}(\eta^2-\eta+1)^{u_i}
                  \ \in\ (\mathbf F_r^\times)^{p^{\,w_r(n)}}.       \tag{1}
\]
可将 (1) 写成一次离散对数同余，亦可直接把左侧升 \((r-1)/p^{w_r(n)}\) 次检验。若 \(r=2\) 则没有限制。\(A_r\) 有限，因为三个坐标在 \(T\) 的指数分别为 \(1,-5,4\)，且它们的素支撑互斥。

**证明。** 用 \(K_n\) 的 Hasse 范数原理。其正规闭包群是 \(C_{p^n}\rtimes(\mathbf Z/p^n)^\times\)，作用为自然标量；有理非 \(p\) 次幂在阿贝尔圆分域中仍非 \(p\) 次幂，因为其实 \(p\) 次根生成非正规 \(p\) 次域。补群循环，且对平移群作用的一个标量减一可逆。群同调谱序列给二阶整同调为零（循环核和商的二阶同调都为零，混合项 \(H_1((\mathbf Z/p^n)^\times,C_{p^n})=0\)）。由 Hoshi–Yamasaki 预印本定理 3.2 即得所需的范数原理。[Hoshi–Yamasaki 定理 3.2](https://arxiv.org/pdf/2503.14365#page=6) · [原项目的实根域范数原理、野素处满射](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

在 \(q\mid G/g\)，\(K_n\) 各分支都不分歧。模 \(q\) 的 \(X^{p^n}-T\) 的根均有阶 \(p^{n+1}\)，故各剩余次数是 \(p^{\max(0,n+1-v_p(q-1))}\)。单位在不分歧扩张为范数，赋值的条件正好给第 1 组。在 \(q\mid g\) 且 \(q\ne3,p\)，全部相位为零，两有向比 \(a/b,b/c\) 的三次部分相同。于是 \(T=(a/b)(b/c)^{-4}\equiv1\bmod q\)，有一次当地分支。三处若整除 \(V\)，也因 \(T\) 是单位且 \(p\nmid2\) 而有一次分支。

在 \(r\mid x_i,\ r\ne p\) 处，以 \(x_k\) 的剩余为尺度，三坐标约化为 \(0,-\eta,1\)。顺序 \(D_i,D_j,D_k,E_i,E_j,E_k\) 的剩余除以 \(x_k^2\) 后为
\[
       \eta^2-\eta+1,\quad 1,\quad \eta^2,\quad \eta,\quad \eta^2,\quad1 .
\]
全为单位，因为 \(p\ge7\) 且 \(\eta^p=1\)，或直接用 \((abc,V)=1\)。相乘即 (1) 左侧。§2 的单位范数公式给出右侧。对其余有限素 \(r\ne p\)，若 \(r\mid V\) 却未进入任何 \(G\)，则目标为单位，亦无障碍；在 \(r\nmid pabcV\) 域不分歧且目标为单位。野素 \(p\) 的当地合范数满射，实处有实分支。至此所有地方均已核对。[六个二次因子的精确分配](FERMAT_COMMON_AND_EXTERNAL_PRIMES_OF_THE_SIX_ROOTS.md)

## 2. 温和素处多个分支的单位范数

这个局部公式已见项目纯域稿式 (9)。下述证明通过各分支均匀元的比值算出单位像，对有分母的 \(T\) 同样适用。[旧稿中的单位范数指数](FERMAT_PURE_GENUS_FIELDS_AND_EXPLICIT_NORM_IDEALS.md)

令 \(q\ne p\)，\(k=\mathbf Q_q\)。在有限可分代数 \(k[X]/(X^{p^n}-T)\) 上取全部分支的合范数。设 \(A=v_p(v_qT),\lambda=v_p(q-1)\)，\(B\) 和 \(k_0=\min(A,B,\lambda)\) 如 §1（约定 \(v_p(0)=+\infty\)）。合范数群与 \(k^\times\) 的单位群相交后，其剩余像为 \((\mathbf F_q^\times)^{p^w}\)，其中
\[
                      w=\min((n-A)_+,\lambda-k_0).                 \tag{2}
\]
全部主单位都在合范数群中，因为它们在 \(k\) 本身可开 \(p^n\) 次根。

若 \(A\ge n\)，约去一个 \(p^n\) 次幂后 \(T\) 是单位，所有分支不分歧，得 \(w=0\)。设 \(A<n\)。各分支的分歧指数均为 \(e=p^{n-A}\)：在最大不分歧域之上所有单位均可开 \(p^n\) 次根，用 \(v_q(T)\) 即定分歧指数。每个分支的单位范数的剩余是 \(e\) 次幂，因为有限域范数满射。

若 \(k_0=\lambda\)，则 \(\lambda\le A<n\)，且 \(T=s_0^{p^\lambda}\) 可在 \(k\) 开根。各块 \(X^{p^{n-\lambda}}-\epsilon s_0\)（\(\epsilon\in\mu_{p^\lambda}\)）的元素 \(X\) 的块范数为 \(\epsilon s_0\)，在其他块补一即为全代数的范数。相除得到所有 \(\mu_{p^\lambda}\)；这连同单位的 \(e\) 次幂已生成全部剩余单位。此论证也包括 \(\lambda=0\)。

若 \(k_0<\lambda\)，取 \(s_0^{p^{k_0}}=T\) 于 \(k\)。此时 \(s_0\) 非当地 \(p\) 次幂，否则 \(T\) 可多开一层，与 \(k_0\) 的定义不符。所有 \(\epsilon\in\mu_{p^{k_0}}\) 在 \(k\) 可开 \(p\) 次根，故 \(X^{p^{n-k_0}}-\epsilon s_0\) 皆不可约（奇素数的二项式不可约判据）。这些分支都有次数 \(M=p^{n-k_0}\)、分歧指数 \(e\)、剩余次数 \(M/e\)。令 \(a_0=v_q(T)/p^A\)，取 \(u,v\in\mathbf Z\) 满足 \(u a_0+ve=1\)。在任一分支，以 \(\alpha_\epsilon\) 记 \(X\) 的像，则 \(\alpha_\epsilon^u q^v\) 是均匀元，其范数为 \((\epsilon s_0)^u q^{vM}\)。全部分支剩余次数相同，故任意合范数如果为单位，各分支原像的均匀元指数之和必为零。对上述显式范数相乘后，额外的剩余因子只落在 \(\mu_{p^{k_0}}\)。反过来各分支均匀元范数的比值收齐这组根，因为 \(u\) 为 \(p\) 单位。故单位合范数的剩余像是 \(e\) 次幂与 \(\mu_{p^{k_0}}\) 所生成的群，即得 (2)。

## 3. 稳定层的全局商和逐层的两个齐次方向【本稿推导】

设 \(B_*=\max_G b_G,\ W_*=\max_{r\mid abc,\,r\ne p}(\lambda_r-k_r)\)（空集取零）。对所有 \(n\ge\max(1,B_*-1+W_*)\)，六个原整数在全局范数商中所生成的子群本身恰为
\[
                \prod_{G\in\mathcal G} C_{p^{\,h_G(n)}}.           \tag{3}
\]
因为各指数一经符合第 1 组就被 \(p^{W_*}\) 整除，所有坐标素的 (1) 自动通过。只看六个私有方向的赋值，六个 \(V/G\) 的像也是 (3)，因为其指数矩阵为全一矩阵减单位阵，行列式为 \(-5\)，是 \(p\) 单位。这一投影舍去了六因子以外的素。六个 \(V/G\) 在整个范数商中生成的子群另见 §4。

现在只取 \(Y=\prod E_i^{v_i},\ \sum v_i=0\)。在 \(r\mid x_i\) 处 (1) 的左侧恰为 \(\eta^{v_j-v_k}\)。若 \(\eta\) 的阶为 \(p\)，仅当 \(w_r(n)=\lambda_r\) 时进一步要求 \(v_j=v_k\bmod p\)。由 (2)，这恰当且仅当
\[
  \operatorname{ord}_r(-x_j/x_k)=p,\quad
  T\notin\mathbf Q_r^{\times p},\quad
  n\ge v_p(r-1)+v_p(v_rT).                                         \tag{4}
\]
因此若记录齐次指数所形成的 \(\mathbf Z^2\) 在这座域中的范数商像，令 \(\ell_1\ge\ell_2\ge\ell_3\) 是三个 \(h_{E_i}(n)\) 的降序，\(d\) 是其中正者的个数再加满足 (4) 的**不同坐标标签**数。该群恰为
\[
 C_{p^{\max(\ell_1,\mathbf1_{d\ge1})}}
       \ \times\ C_{p^{\max(\ell_2,\mathbf1_{d\ge2})}}.             \tag{5}
\]
三个估值同余只提供最大的两个循环因子：选最小指数的坐标为从属变量，其余两坐标自由。若已出现两个正的估值同余，那么三个坐标模 \(p\) 都被迫为零，(4) 无增加。若只出现一个正的估值同余，任一 (4) 的行与该坐标行线性无关，于是再给恰好一个 \(C_p\)；没有正估值同余时，两条不同的差分行也线性无关。这用到 \(p>3\)，使 \(\sum v_i=0\) 平面上的三个坐标行和三个差分行有六个不同的核。

独立于 (4)，对任意 \(i\ne j\) 还有
\[
 \operatorname{ord}_{\mathbf Q^\times/N_{K_n/\mathbf Q}K_n^\times}
            \big[(E_i/E_j)^p\big]
     =p^{\max(0,n-\min(b_{E_i},b_{E_j}))}.                          \tag{6}
\]
坐标处的读数阶至多为 \(p\)，升 \(p\) 次后全消失，再应用第 1 组。由此同一个有理数在 \(n=\min(b_{E_i},b_{E_j})\) 为整体范数，到下一层明确失去范数性。在第二情形，两中心恒等式给全部非零相位素 \(q\equiv1\bmod 3p^2\)，故三个阈值都至少为二，三个 \((E_i/E_j)^p\) 在同一座 \(p^2\) 次域上都是范数。[第二情形的逐素同余，定理 (3)](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md)

式 (1)–(6) 给出特定原点的有限层充要检验。原点在相邻两层跨过阈值与范数的传递性相容；全局反证仍需要在同一层、同一数域得到相反结论。[温和惯性群与六个剩余数的独立复算](verify_exact_finite_norm_kernel_of_six_quadratics.py)

## 4. 第七个独立因子及三个原坐标根域中的比较【本稿推导】

以下取 \(p\ge11\)。定义
\[
 P_0=\operatorname{lcm}_{G\in\mathcal G}G,\quad
 P_T=\operatorname{lcm}(P_0,\gcd(V,|ac^4-b^5|)),\qquad
 W_T=V/P_T,\quad W_0=V/P_0.
\]
这些都是正整数，且 \(W_T>1\)。为证，令 \(M=\max_i|x_i|\)。原坐标的绝对值均大于一，否则两个不同正整数的 \(p\) 次幂须相差一；又三绝对值两两不同，故 \(M\ge4\)。\(ac^4=b^5\) 会由互素性迫使三坐标均为单位。以达到最大值的坐标写 \(V\) 为 \(X^2+XY+Y^2\)，配方给 \(V\ge M^{2p}/2\)。六因子之积至多为 \(216M^{12}\)，而 \(|ac^4-b^5|\le2M^5\)，所以 \(V/P_T\ge M^{2p-17}/864>1\)。此处也得到 \(W_0\ge W_T>1\)。

对于 \(q^d\Vert V\)，坐标与 \(q\) 互素。由 \(A+B+C=0,\ A^2+AB+B^2=V\)，三比 \(A/B,B/C,C/A\) 在模 \(q^d\) 下相同，且它们的三次方为一。故 \(T^p\equiv1\bmod q^d\)。当 \(T\equiv1\bmod q\) 时，因 \(q\ne p\)，得到 \(q^d\mid ac^4-b^5\)。由六标签分配，\(W_T\) 恰收集所有不在六标签及公共部分上、且 \(T\bmod q\) 阶 \(p\) 的素的整个 \(q^d\)。设
\[
 b_*=\min_{q\mid W_T}\{v_p(q-1)+v_p(v_qV)\},\qquad
 h_*(n)=(n+1-b_*)_+ .
\]
由于 \(W_T=\prod q^d>1\) 且各 \(q\equiv1\bmod p\)，升指数给 \(b_*\le v_p(W_T-1)\)。现将目标改为 \(V^zY\)。在 §1 的第 1 组条件中，把六个指数各加 \(z\)，并增加 \(p^{h_*(n)}\mid z\)。在坐标素的 (1) 左侧再乘上 \(x_k^{2pz}\)，由 \(V\equiv x_k^{2p}\bmod r\) 给出。得到的是每一层的整体充要条件，因为这些改动已经枚举全部有限素。

对 \(n\ge\max(1,\max(B_*,b_*)-1+W_*)\)，得
\[
 \left\langle[V],[V/G]:G\in\mathcal G\right\rangle_{K_n}
          \ \simeq\ C_{p^{h_*(n)}}\ \times\prod_{G\in\mathcal G}C_{p^{h_G(n)}} .
                                                                    \tag{7}
\]
同一批数 \(V,V/G\) 正是 \(V\)、三边的 \(\Phi_{3p}\) 和三边的 \(\Phi_p(x_i^2,x_jx_k)\)。它们与 \(V,G\) 互相整数生成。在后者的指数上用整数可逆变换 \((z,(z_G))\mapsto(z,(z+z_G))\)，坐标素的检验在所给层自动消失，七项的整个全局子群即为 (7)。固定原点升层，七个因子的阶全部增长。

令 \(H_G=\langle[G]:G\in\mathcal G\rangle\)，\(H_Q=\langle[V/G]:G\in\mathcal G\rangle\)，\(H=\langle H_G,H_Q\rangle\)。将 (7) 中的七个整数 \(h_*(n),h_G(n)\) 降序排列为 \(d_1\ge\cdots\ge d_7\)。在 (7) 的有效范围内，
\[
 H_Q\simeq\prod_{j=1}^{6} C_{p^{d_j}},\qquad
 H/H_Q\simeq C_{p^{d_7}},\qquad
 [H_Q:H_Q\cap H_G]=p^{h_*(n)} .
\]
事实上在 (7) 的坐标上，\(\prod_G(V/G)^{u_G}\) 的外部读数为 \(S=\sum u_G\)，六个私有读数分别为 \(S-u_G\)。这些七行中任取六行，行列式都是 \(p\) 单位。取六条私有行时行列式为 \(-5\)，取外部行和任意五条私有行时，将外部行减入另外五行即得行列式 \(\pm1\)。故指数最大的六行在 \(\mathbf Z_p\) 上给一组基，其余一行是这六行的 \(\mathbf Z_p\) 线性组合，它的模数 \(p^{d_7}\) 整除这六行的全部模数。在模 \(p^{d_1}\) 下解这六行，再分别按各行模数约化，即得第一式。模掉 \(H_Q\) 后各个 \([G]\) 均等于 \([V]\)，所以商由一个元素生成，比较阶得第二式。由 (3)、(7)，\(H_G\) 恰为外部坐标的核，而 \(H_Q\) 在外部坐标满射，得第三式。尤其在 \(h_*(n)>0\) 的稳定层，两组六元子群不同。

对照三个自然根域 \(K_n^{(i)}=\mathbf Q(T_i^{1/p^n}),\ T_i=x_jx_k/x_i^2\)。极小性使各 \(T_i\) 都非有理 \(p\) 次幂。在 \(T_i\) 上，自己的 \(E_i\) 标签和公共部分有剩余一，其余五种标签有剩余阶 \(p\)；\(W_0\) 的所有素也有剩余阶 \(p\)，因为 \(T_i\equiv1\bmod q\) 会给 \(q\mid E_i\)。令
\[
 b_0=\min_{q\mid W_0}\{v_p(q-1)+v_p(v_qV)\},\qquad h_0(n)=(n+1-b_0)_+.
\]
对各坐标素仍以 §1、§2 的 \(A_r,B_r,k_r,w_r(n)\) 计数，此处计算时把 \(T\) 换为 \(T_i\)。设 \(W^{(i)}=\max_r(\lambda_r-k_r)\)，并取
\[
 c_i=\max_{r\mid abc,\,r\ne p}
 \left(\lambda_r-k_r+v_p(\operatorname{ord}_r(E_i))-\lambda_r\right)_+
   =\max_{r\mid abc,\,r\ne p}\big(v_p(\operatorname{ord}_r(E_i))-k_r\big)_+ .
\]
所有 \(E_i\) 在这些素为单位。对所有充分大的 \(n\) 有
\[
 \left\langle[V],[V/G]:G\in\mathcal G\right\rangle_{K_n^{(i)}}
       \ \simeq\ C_{p^{h_0(n)}}\times
                    \prod_{G\ne E_i} C_{p^{h_G(n)}}\times C_{p^{c_i}}. \tag{8}
\]
具体可令 \(n\) 同时至少为一、为 \(\max(b_0,B_*)-1+W^{(i)}\)，并对每颗 \(r\mid abc,\ r\ne p\) 至少为 \(A_r+\lambda_r-k_r\)。这些 \(A_r\) 都有限。此时各坐标素单位指数已恒为 \(\lambda_r-k_r\)；六个具有增长约束的指数都被 \(p^{W^{(i)}}\) 整除。剩下只有 \(E_i\) 的指数要在坐标素处检验，单位的阶公式恰给 \(c_i\)。相应坐标可取 \(z,(z+z_G)_{G\ne E_i},z_{E_i}\)，其中前六项到达所给层后都不会影响坐标素。这样得到 (8)。这里的有界项 \([E_i]\) 恰是 \([x_i^2]\)，因 \(N_{K_n^{(i)}/\mathbf Q}(1-T_i^{1/p^n})=1-T_i=E_i/x_i^2\)。这就在同一层中同时给出自己的一个明确范数和其余六个方向的全局范数阶。

## 5. 第二情形的原线性根给出的整体范数【本稿推导】

现取 \(p\mid c,\ h=v_p(c)\)，不需要极小性。在更大的同一实根域中考察 \(V\)，置
\[
 L_n=\mathbf Q((a/b)^{1/p^n},(b/c)^{1/p^n}),\qquad
 b_{\mathrm{ph}}=\min_{\substack{q\mid V\\\text{坐标比相位不全为零}}}
             \{v_p(q-1)+v_p(v_qV)\}.
\]
由第二情形两中心定理及有界层见证素定理，\(2\le b_{\mathrm{ph}}\le h\)。令 \(p^{e_n}\) 为 \(V\) 在 \(L_n/\mathbf Q\) 元素范数商中的阶，则
\[
       (n+1-b_{\mathrm{ph}})_+\ \le\ e_n\ \le\
                    \max\{(n+1-b_{\mathrm{ph}})_+,(n-2)_+\}.                      \tag{9}
\]
所以 \(V\) 总是 \(L_1/\mathbf Q\) 的整体范数。它是 \(L_2/\mathbf Q\) 的范数当且仅当 \(b_{\mathrm{ph}}\ge3\)。若 \(b_{\mathrm{ph}}=2\) 或 \(b_{\mathrm{ph}}=3\)，**每一层**都恰有 \(e_n=(n+1-b_{\mathrm{ph}})_+\)。这覆盖 \(h=3\) 的整个分支。

证明时先处理原方程的加法根在坐标素上的作用。对每颗 \(r\mid x_i,\ r\ne p\)，可选 \(k\ne i\) 使 \(x_i+x_k\) 是一个普通的整数 \(p\) 次幂：若 \(x_i\) 为低坐标则选高坐标，若 \(x_i\) 为高坐标则任选低坐标。因而 \(x_k\bmod r\) 已是 \(p\) 次幂，而 \(V\equiv x_k^{2p}\bmod r\) 是 \(p^2\) 次幂。\(L_n\) 任一分支的驯分歧指数都整除 \(p^n\)，因为在最大不分歧域上，所有单位和全部 \(p^n\) 次单位根均可开所需根，两个坐标比的根都落在由同一素元的 \(p^n\) 次根生成的域中。故 \(V^{p^{(n-2)_+}}\) 的剩余在每个分支都是单位范数，主单位的差可在底域开任意 \(p\) 幂次根。这一层 \(p\) 的节省来自线性和取根。

在非零相位的 \(q\mid V\)，每个分支都不分歧。两个坐标比的根的剩余阶，其素于 \(p\) 的部分整除三，且至少一个根的 \(p\) 部分恰有阶 \(p^{n+1}\)，其余至多如此。对应剩余域因此恰有次数 \(p^{(n+1-v_p(q-1))_+}\)。这给 (9) 左端，也给这些素上取得同一上界所需的范数原像。在零相位且 \(q\equiv1\bmod p\) 处，两中心定理给 \(v_p(q-1)\ge2\)，两个根的剩余阶的 \(p\) 部分均至多为 \(p^n\)。因此每个分支的剩余次数整除 \(p^{(n-2)_+}\)。此处的证明没有要求两条坐标比在有理数模 \(p\) 次幂的商中独立。

若 \(q\mid V,\ q\not\equiv1\bmod p\)，两坐标比都是单位。在其生成的有理乘法格取整基的 Smith 标准形、除去已存在的有理 \(p\) 次幂，可将 \(L_n\) 写成一个或两个模 \(p\) 乘法独立的有理单位的分层实根域；这些新根式底数仍是 \(q\) 进单位（其某个幂是原比的单项式）。有限域中取 \(p\) 幂是双射，故可为每个独立底数在 \(\mathbf Q_q\) 选取有理根。它们同时给一次分支，因在有理数上各独立二项式的张量积是域，证明见所引实根合成域引理。其余有限素除 \(p\) 外不分歧且目标为单位；实处及野处有满的合范数群。最后对 \(L_n\) 用同一实根合成域的 Hasse 范数原理，得到 (9)。[两中心定理](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md) · [线性整数根与高坐标](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [同时开多个实根的局部与整体范数原理](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

**第一情形。** 对三个坐标中至少两个非有理 \(p\) 次幂的第一情形点（特别是极小点），以同一定义取 \(b_{\mathrm{ph}}\)，有 \(1\le b_{\mathrm{ph}}\le H\)，式 (9) 仍成立。极小点上该条件由普通线性根的严格下降推出。至少两个坐标各有一颗素，其重数不被 \(p\) 整除。原坐标的支撑两两不交，而三个坐标在两比 \(a/b,b/c\) 中的指数行为 \((1,0),(-1,1),(0,-1)\)，任意两行的行列式为单位。故两比在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中独立，所选根域次数为 \(p^{2n}\)，两项二项式可以独立择取当地分支。具体地，在零相位素，两比的剩余阶素于 \(p\)，于是对任意 \(n\) 均可同时选取有理根，给一次分支。在坐标素，用三个普通线性根中的任意合适一项仍得 \(V\) 的剩余是 \(p^2\) 次幂。其余地方的证明与上文相同。这时 \(V\in N_{L_1/\mathbf Q}L_1^\times\) 恰当且仅当 \(b_{\mathrm{ph}}\ge2\)，\(V\in N_{L_2/\mathbf Q}L_2^\times\) 恰当且仅当 \(b_{\mathrm{ph}}\ge3\)；若 \(b_{\mathrm{ph}}\le3\)，其在所有层的精确范数阶均已由 (9) 决定。

## 6. 两个坐标比同时开根时原整数 \(V\) 的每层确切范数阶【本稿推导】

现在对两种情形的任意本原点给出 \(e_n\) 的完全公式，保留文首 \(p\nmid V\) 的分支假设。对每一坐标定义整体根深 \(\delta(x)=\min_{r\mid x}v_p(v_r(x))\)，并记 \(\delta_I=\delta(x_I)\)。各坐标的绝对值均大于一，故根深有限。重新排列坐标为 \(x_A,x_B,x_C\)，使 \(\delta_A\ge\delta_B\ge\delta_C\)。此排列允许取比的倒数及乘积，生成的 \(L_n\) 相同。置
\[
  \psi=(x_A/x_B)^{1/p^{\delta_B}},\quad
  \theta=(x_B/x_C)^{1/p^{\delta_C}},\quad
  \theta'=(x_A/x_C)^{1/p^{\delta_C}},\quad
  m_1=(n-\delta_B)_+,\quad m_2=(n-\delta_C)_+ .
\]
于是 \(L_n=\mathbf Q(\psi^{1/p^{m_1}},\theta^{1/p^{m_2}})\)，后文记 \(\beta_1=\psi,\ \beta_2=\theta\)。事实上原来的两个实根若层数未及有理根深就已是有理数，其余层数正好由上式补足。三坐标的素支撑互斥，某颗 \(x_C\) 的素在 \(\theta\) 上的赋值素于 \(p\)，在 \(\psi\) 上为零；某颗 \(x_B\) 的素在 \(\psi\) 上的赋值素于 \(p\)。故 \(\psi,\theta\) 在 \(\mathbf Q^\times/\mathbf Q^{\times p}\) 中独立。两二项式的张量积是域：在圆分域 \(\mathbf Q(\mu_{p^n})\) 上模 \(p\) 独立性保留，Kummer 配对给出次数 \(p^{m_1+m_2}\)，而未添单位根前的次数至多为此数。因而可独立选择两个二项式的当地根。

对 \(q\mid V\)，置 \(\lambda=v_p(q-1),\ t_j=v_p(\operatorname{ord}_q\beta_j)\)，设
\[
       f_q(n)=\max\bigl(\{0\}\cup
                      \{m_j+t_j-\lambda:j=1,2,\ t_j>0\}\bigr).
\]
所有完成都不分歧，最小剩余次数恰为 \(p^{f_q(n)}\)，并整除全部剩余次数。因为每个有非平凡 \(p\) 部分的底数需要剩余根的 \(p\) 部分有阶 \(p^{m_j+t_j}\)；其余底数可直接在 \(\mathbf F_q\) 选根。升指数给出上述最小共同次数，根的独立选择保证它确实实现。故 \(V\) 在这里的当地商阶为 \(p^{(f_q(n)-v_p(v_qV))_+}\)。

对 \(r\mid x_i,\ r\ne p\)，选取一个 \(r\) 进单位底数 \(u\) 和一个有非零 \(r\) 赋值的底数 \(d\)，层数分别记 \(m,N\)。取
\[
\begin{array}{c|c|c|c|c}
     &u&m&d&N\\ \hline
 r\mid x_A&\theta&m_2&\psi&m_1\\
 r\mid x_B&\theta'&m_2&\psi&m_1\\
 r\mid x_C&\psi&m_1&\theta&m_2 .
\end{array}
\]
第二行使用 \(\theta'=\theta\psi^{p^{\delta_B-\delta_C}}\) 及 \(m_1\ge m_2-(\delta_B-\delta_C)\)；两个方向上均可用已在域中的实根乘除，故仍生成 \(L_n\)。其模 \(p\) 独立性也可由此换基的行列式一看出。

写 \(\lambda=v_p(r-1),\ t=v_p(\operatorname{ord}_r u)\)。若 \(t=0\)，令 \(\lambda'=\lambda\)；若 \(t>0\)，令 \(\lambda'=\max(\lambda,m+t)\)。再置
\[
 A=v_p(v_rd),\qquad R=v_p(\operatorname{ord}_r(d/r^{v_rd})),\qquad
 B'=\begin{cases}\lambda'-R,&R>0,\\+\infty,&R=0,\end{cases}
\]
以及
\[
 w'_r(n)=\min\bigl(\lambda,(N-A)_+,\lambda'-\min(A,B',\lambda')\bigr). \tag{10}
\]
则 \(L_n\) 在 \(r\) 的单位合范数剩余像为 \((\mathbf F_r^\times)^{p^{w'_r(n)}}\)。若 \(t=0\)，单位二项式有一次分支，与 \(d\) 的全部分支组合后已取得单根域的全部合范数；其余分支的范数由传递性均在这个群中，故 (2) 即给 (10)。若 \(t>0\)，单位的所有根各自生成同一个不分歧扩张 \(U/\mathbf Q_r\)，其剩余群阶的 \(p\) 赋值为 \(\lambda'\)。事实上其单位根部分的 \(p\) 阶恰为 \(p^{m+t}\)，素于 \(p\) 的部分和主单位都可在底域开根。由张量积性质，余下全部分支恰给 \(U[X]/(X^{p^N}-d)\) 的合范数，再取 \(N_{U/\mathbf Q_r}\)。多个相同的 \(U\) 只重复这个群；最终范数为单位当且仅当合并的 \(U\) 元素为单位。对 \(U\) 应用 §2（把 \(\mathbf F_r\) 换为 \(U\) 的剩余域，仍以 \(r\) 为均匀元），得到单位像的幂次指数，其 \(p\) 赋值为 \(\min((N-A)_+,\lambda'-\min(A,B',\lambda'))\)。有限域范数满射，向 \(\mathbf F_r\) 取范数后再截断到 \(\lambda\)，得到 (10)。

综上，对任意 \(n\ge1\) 精确有
\[
 e_n=\max\!\left(0,\
        \max_{q\mid V}\bigl(f_q(n)-v_p(v_qV)\bigr),\
        \max_{\substack{r\mid abc\\ r\ne p}}
          \bigl(w'_r(n)+v_p(\operatorname{ord}_r V)-v_p(r-1)\bigr)\right). \tag{11}
\]
空处略去。右侧只需要原有理整数的素因子、重数与剩余阶；野处、无穷位和其余素的论证已见 §5。在 §5 所列的适用范围内，式 (9) 以原方程的线性根统一压低坐标素对 (11) 的贡献，并在 \(b_{\mathrm{ph}}\le3\) 时免去所有这些逐素检验。

记 \(\delta_1=\delta_B,\ \delta_2=\delta_C\)。则由 (11) 得到单一的最终常数
\[
 C=\min_{\substack{q\mid V,\ 1\le j\le2\\t_j(q)>0}}
       \{v_p(q-1)+v_p(v_qV)+\delta_j-t_j(q)\}.
\]
取 \(n\ge\max_j\delta_j\) 后，来自 \(V\) 的最大项就是 \((n-C)_+\)。来自其余有限素的项有界于 \(\max_{r\mid abc,\,r\ne p}v_p(r-1)\)，于是当 \(n\) 还至少为 \(C+\max_r v_p(r-1)\) 时，精确有 \(e_n=n-C\)。在两条原比模 \(p\) 独立的分支，\(\delta_B=\delta_C=0\)，\(t_j(q)\) 的非零值一律等于一，故 \(C=b_{\mathrm{ph}}-1\)。这表明有限层的坐标单位条件会造成过渡；升层后可把确切阶写成不再含 \(n\) 的截距公式。
