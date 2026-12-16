# 原 \(V\) 根式域中由不同实际方向检测的普通类群与射线字符

取第一情形的假想本原解 \(a^p+b^p+c^p=0\)，\(p\ge59,\ 3\nmid abc\)，重排使偶坐标为 \(c\)。设 \(v_p(2^{p-1}-1)=v_p(3^{p-1}-1)=D+1,\ D\ge1\)。写 \(V=a^{2p}+a^pb^p+b^{2p}\)，\(K=\mathbf Q(\zeta_p),\ M=K(\sqrt[p]V)\)。非零相位素的方向 \(d=[x:y]\) 按三个循环比的相位 \(x,y,-x-y\) 定义。其重数记为 \(w_\ell=v_\ell V\)，\(\mathcal E_j=\{d_\ell:p^j\nmid w_\ell,\ d_\ell\text{ 非零}\}\)。本稿考察 \(|\mathcal E_D|=3\)。此前已证明此处 \(|\mathcal E_D|\le2\) 将强迫 \(v_p(3^{p-1}-1)\ge D+2\)。文中的立方根方向是 \(s=y/x,\ s^2+s+1=0\) 的两个几何点，只有在 \(\mathbf F_p\) 有根时才是有理方向。[底数二、三的既有加权关系，式 (12)](FERMAT_THE_THIRD_DIGIT_WITH_TWO_EXCEPTIONAL_PHASE_DIRECTIONS.md)

**定理【本稿推导】。** 以下两种配置均强迫 \(\mathcal E_1=\mathcal E_D\) 及 \(|\mathcal E_{D+1}|\ge5\)。

1. 三条浅方向恰含一条立方根方向。
2. 三条浅方向均非立方根方向，且在下面 (4) 的四维商中，\(\pi(W_*)\) 不在三条像的张成空间。

两种配置下，可从两个不同的新方向各取一颗实际素 \(\ell\)，它们在 \(M/K\) 全分裂，且 \(v_p(w_\ell)=D\)。在相应的 \(M\) 上素上，底数 \(2,3\) 的两行 \(p\) 次剩余字符组成可逆矩阵。对其中至少一颗素，\(3\) 的读数来自 \(M\) 的一个显式、野素全分裂的普通类群商。在配置 2 中，若另外两个坐标和 \(b+c,\ c+a\) 有一颗素因子 \(q\) 满足 \(v_p(q^{p-1}-1)=D+1\)，则可从**三个**不同的新方向取三颗素，使 \(2,3,q\) 的读数矩阵可逆，从而 \(|\mathcal E_{D+1}|\ge6\)。若没有这类 \(q\)，则这两个坐标和的每一颗素因子 \(q\) 都满足 \(v_p(q^{p-1}-1)\ge D+2\)。

## 1. 保留两个底数及坐标和的独立读数

令 \(B(d)\in\mathbf F_p^6\) 为六个线性形式
\((x,y,-x-y,2x+y,y-x,-x-2y)\) 的逐项倒数列，零分量仍取零。写
\[
 S=\langle B(d):d\in\mathcal E_D\rangle,\quad
 \Pi=\langle B(1,\eta),B(1,\eta^2)\rangle,\qquad \eta^2+\eta+1=0.
\]
\(\Pi\) 是定义在 \(\mathbf F_p\) 上的平面；若本原三次根非有理，取其 Galois 稳定子空间的下降。记六个原始比 \(Y_i\) 在野处的权一次数向量为 \(h\)，三处的指数为 \(k_{\rm unit}=(2,2,2,1,1,1)^\mathsf T\)。若有理素 \(q\) 整除缺位坐标 \(i\) 的另两坐标之和，其指数为 \(k_i\)，其中 \(k_c=(2,0,4,0,0,2)^\mathsf T\)，另两者为循环置换。特别 \(2\mid a+b\) 给 \(k_2=k_c\)。

固定 \(\lambda\in S^\perp\)。三条浅方向的整群环赋值矩阵在权一模 \(p\) 有满行秩；带号主子式提供整数群环核向量约化为给定的 \(\lambda\)。相应的实际元素 \(Z\) 在浅方向的每颗素赋值**精确为零**，且 \(Z=\zeta_p^{h\cdot\lambda}u^{p^D}\)。若 \(q\) 的指数为 \(k\)，在其每颗上素有
\(\bar u^{p^D}=\bar\zeta_p^{(k-h)\cdot\lambda}\)。因此只要 \(k_i-h\notin S\)，缺位 \(i\) 的坐标和的每颗素因子 \(q\) 都有 \(v_p(q^{p-1}-1)\ge D+1\)。此步只用了模 \(q\) 乘法群的阶。[整数消去、野处展开及坐标和的约化，§§3、6、7](FERMAT_THE_THIRD_DIGIT_WITH_TWO_EXCEPTIONAL_PHASE_DIRECTIONS.md)

事实上，只要 \(\mathcal E_D\) **未含整对**立方根方向，上述结论就同时适用于三个坐标和。模去 \(\Pi\) 后，任何至多三条不同的非立方根列独立，因此 \(S\cap\Pi\) 恰由实际出现的立方根列张成。每个 \(h-k_i\in\Pi\)，且不属于任一条单独的立方根列；例如 \(i=c\) 时其矩坐标的二阶 Hankel 子式除去非零归一化因子为 \(-4(t+1)^2(t^2+t+1)/9\)，\(t=a/b\bmod p\)，而单一立方根列的此子式为零。其它两项用坐标循环。于是对每个 \(q\mid(a+b)(b+c)(c+a)\) 均有
\[
                 v_p(q^{p-1}-1)\ge D+1 .                              \tag{1}
\]
特别 \(p^{D+2}\mid a+b+c\)，且 \(a,b,c\in\mathbf Q_p^{\times p^{D+1}}\)。因为每个带符号的 \((a_i+a_j)^{1/p}\) 是整数，其素因子皆满足 (1)，故该根在 \(\mathbf Q_p\) 是 \(p^D\) 次幂，随后用三个和的野处提升。[商去立方根平面的三列独立性，§6](FERMAT_THREE_AS_A_LOCAL_POWER_AWAY_FROM_EFFECTIVE_DIRECTIONS.md) · [二阶子式及三个坐标的野处提升，§§4、5](FERMAT_THE_THIRD_DIGIT_WITH_TWO_EXCEPTIONAL_PHASE_DIRECTIONS.md)

对 \(b_0=2,3\) 或坐标和的素因子 \(q\)（对 \(q\) 要求 (1)），写 \(\delta_{b_0}=(b_0^{p-1}-1)/p^{D+1}\bmod p\)。对 \(d\notin\mathcal E_D\) 取固定代表并选各 \(\ell\) 上素使 \(\zeta_p\) 的剩余 \(z_\ell\) 匹配，定义
\[
 A_d(b_0)=\sum_{\substack{d_\ell=d\\v_p(w_\ell)=D}}
          \frac{w_\ell}{p^D}\log_{z_\ell}
                   \big(b_0^{(\ell-1)/p}\bmod\ell\big).
\]
则在 \(\mathbf F_p^6/S\) 中有
\[
           2\sum_{d\notin\mathcal E_D} A_d(b_0)B(d)
                =\delta_{b_0}(k_{b_0}-h).                              \tag{2}
\]
对任意上述 \(\lambda\) 在 \((u,b_0)_p\) 上用 Hilbert 乘积。野处 \(b_0\) 是 \(p\) 次幂。\(b_0\) 上的贡献为 \(\delta_{b_0}(k_{b_0}-h)\cdot\lambda\)；这里在剩余域取 \(p\) 次剩余字符，即把 \(\bar u^{p^D}=\bar\zeta_p^{(k_{b_0}-h)\cdot\lambda}\) 升至 \((b_0^{f}-1)/p^{D+1}\) 次幂，再加上全部 \((p-1)/f\) 颗上素，\(f=\operatorname{ord}_p b_0\)。其余非零贡献限于式中精确深度 \(D\) 的素。每颗 \(\ell\) 的 \(\sigma_j\) 共轭上素，\(v(u)\bmod p\) 为 \(2j^{-1}(w_\ell/p^D)\lambda\cdot B(d)/(p-1)\)，而 \(b_0\) 的剩余符号对数乘上 \(j\)。驯符号的分母项给负号，累加正好是 (2) 左侧的负数。此证明允许不先将二、三配成野处费马商为零的输入。特别将 (2) 的二、三两式按 \(\delta_3,-\delta_2\) 合并即还原原式 (12)。

同一式还能用于真实的坐标和根 \(s_i=|a_j+a_k|^{1/p}\)：在 (2) 将各 \(q\mid s_i\) 的式子乘 \(v_q(s_i)\) 后相加，右侧正是 \(\delta_{s_i}(k_i-h)\)。这里 \(\delta_{s_i}=(s_i^{p-1}-1)/p^{D+1}\bmod p\)，由 (1) 及乘积展开得到。整和自身作为 \(p\) 次幂，其模 \(p\) 剩余读数为零。

## 2. 从方向加权和选到实际素

取满足 (2) 的输入 \(b_1,\ldots,b_j\)。若其右端向量在商 \(\mathbf F_p^6/S\) 中张成 \(j\) 维，则 \((A_d(b_m))_{d,m}\) 的列秩为 \(j\)。故可挑出 \(j\) 个不同方向使方阵可逆。每行是该方向实际素的读数行乘 \(w_\ell/p^D\) 的和；由行列式的多重线性展开，这些方向中各有一颗实际素，使
\[
   \det\left(\log_{z_{\ell_i}}
       (b_m^{(\ell_i-1)/p}\bmod\ell_i)\right)_{1\le i,m\le j}
          \ne0\bmod p .                                                \tag{3}
\]
这样选出的每颗素具有精确深度 \(D\)，且 \(M/K\) 在该处完全分裂。后者来自普通五次插值：\(\mathcal E_1\subseteq\mathcal E_D\)，且至多三条，因此每个方向不在 \(\mathcal E_D\) 的非零相位素都使 \(V\) 成当地 \(p\) 次幂。故 (3) 也是 \(M(\sqrt[p]{b_1},\ldots,\sqrt[p]{b_j})/M\) 的一组实际 Frobenius 矩阵；可逆性本身证明其次数为 \(p^j\)。换取向只使相应行乘一个非零标量。[普通五次插值，§§1–3](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md) · [第一情形的同一证明，§4](FERMAT_WEIGHT_MINUS_ONE_AND_SPLITTING_AT_ALL_NONZERO_PHASE_PRIMES.md)

下面判断右端的秩。令 \(\pi:\mathbf F_p^6\to\mathbf F_p^6/\Pi\)，\(W_*=k_c-k_{\rm unit}\)。若 \(\mathcal E_D\) 恰有一条立方根方向，\(h-k_c\notin S\) 已由第 1 节证明，且 \(\pi W_*\notin\pi S\)：另两列在进一步除去 \(W_*\) 和 \(e=(1,1,1,0,0,0)^\mathsf T\) 后仍独立。因此 \(k_c-h,\ k_{\rm unit}-h\) 在 \(\mathbf F_p^6/S\) 独立。若无立方根方向，则 \(S\cap\Pi=0\)，只要
\[
                       \pi W_*\notin \pi S,                            \tag{4}
\]
同一独立性亦成立。此时对任意 \(i\ne c\)，两个 \(k_i-h,k_c-h\) 在 \(\Pi\) 内独立；它们的两个坐标子式在归一化后是 \(12t/F,12t(t+1)/F,-12(t+1)/F\) 中的对应项，\(F=t^2+t+1\)。加入满足 (4) 的 \(k_{\rm unit}-h\)，即得三维。由 \(\delta_2,\delta_3\ne0\)，再用 (1) 处理 \(\delta_q=0\) 的另一支，便证得定理的二、三方向断言。对于旧输入 \(Q=2^{\delta_3}3^{-\delta_2}\)，\((Q,3)\) 和 \((2,3)\) 的读数相差一个可逆的基变换，因此也可直接取 \(Q\) 和 \(3\) 的两行作比较。

(4) 只需查四维矩阵的秩。若三个非立方根方向全为普通斜率 \(s_1,s_2,s_3\)，令 \(f(X)=\prod_i(X-s_i)=\sum_{j=0}^3c_jX^j\)。因其商列是三次矩曲线，(4) 精确等价于
\[
                         2c_0-c_1-c_2+2c_3\ne0.
\]
若含特殊方向，改用六个已列出的四维特殊向量与 \(6\pi W_*=(2,-1,-1,2)^\mathsf T\) 计算。满足反面等式的情形可以继续直接检验 (2) 的秩；上述充分条件没有给这类配置统一的第二个字符。[四维矩阵、列取向及全部特殊方向，§6](FERMAT_THREE_AS_A_LOCAL_POWER_AWAY_FROM_EFFECTIVE_DIRECTIONS.md)

## 3. 两条立方根方向都出现时的逐方向替换

若 \(\mathcal E_D\) 是两条立方根方向加一条其它方向 \(d_0\)，则 \(k_c-h\in S\)，而 \(k_{\rm unit}-h\notin S\)。后者因 \(W_*\notin \Pi+\langle B(d_0)\rangle\) 成立；再商去 \(W_*,e\) 后，\(B(d_0)\) 的像非零即足够。(2) 因而在底数二给齐次关系，在底数三仍给非零关系。具体地，记 \(\mathcal B_2=\{d\notin\mathcal E_D:A_d(2)\ne0\}\)。则
\[
 |\mathcal B_2|=0\quad\text{或}\quad|\mathcal B_2|\ge3.                \tag{5}
\]
因为 \(\sum_d A_d(2)\pi B(d)\) 只能是 \(\pi B(d_0)\) 的倍数；若左边只有一至两条外部方向，则把 \(d_0\) 加进去一共至多三个不同的非立方根方向，其像全独立，矛盾。

特别地，若 \(|\mathcal E_{D+1}|\le5\)，外部精确深度 \(D\) 至多占两条方向，故在**每一条**这类方向上都有
\[
         A_d(2)=0,\qquad A_d(2^{\delta_3}3^{-\delta_2})
                       =-\delta_2 A_d(3).                              \tag{6}
\]
至少一条方向的 \(A_d(3)\) 非零，该方向可以挑出一个实际素检测下节的普通类群商。如果同一方向只有一颗精确深度 \(D\) 的素，因 \(w_\ell/p^D\ne0\bmod p\)，式 (6) 还使 \(2\) 在那一颗素开根。一条方向有多颗素时，(6) 控制的是带实际重数的和。本节未将方向加总的零擅自分给每颗素。

## 4. 野素分裂的普通类群商

在定理的两种配置及第 3 节配置中均有 \(k_{\rm unit}-h\notin S\)，故 (2) 对底数三有某个 \(A_d(3)\ne0\)。若 \(|\mathcal E_1|\le2\)，则每颗 \(d_\ell\notin\mathcal E_D\) 的非零相位素均使 \(3\) 成当地 \(p\) 次幂，与这个非零系数矛盾。于是 \(\mathcal E_1=\mathcal E_D\)：三个方向各有一颗不同的 \(\ell\equiv1\bmod3p\)，在 \(M/K\) 已经驯全分歧。因此该域的普通非分歧 pro-\(p\) 塔可以使全部野素每层分裂且仍无限。[两方向对底数三的分裂，定理 1，及三颗分歧素的无限塔，§4](FERMAT_THREE_AS_A_LOCAL_POWER_AWAY_FROM_EFFECTIVE_DIRECTIONS.md)

\(3\nmid abc\) 使 \(a^p\equiv b^p\ne0\bmod3\)，写 \(a^p=b^p+3t\) 得 \(V=3(b^{2p}+3tb^p+3t^2)\)，故 \(v_3 V=1\)。所以 \(M/K\) 在三上全分歧。令 \(N=M(\sqrt[p]3)\)。\(K(\sqrt[p]3)/K\) 仅可能在 \(3,p\) 分歧，野处三因 \(s_3=D+1\ge2\) 在 \(\mathbf Q_p\) 已有 \(p\) 次根。在三上，\(N/K\) 是指数 \(p\) 的阿贝尔扩张，驯惯性循环，已被 \(M/K\) 的分歧吸收。因此 \(N/M\) 处处不分歧、野素全分裂，由 (3) 知其次数恰为 \(p\)。

更精确地，令 \(\mathrm{Cl}_{\rm spl}\) 表示普通类群除去 \(p\) 上素类，\(j_{M/K}\) 为理想延拓，\(\sigma\) 生成 \(\mathrm{Gal}(M/K)\)。Artin 映射给满商
\[
 \frac{\mathrm{Cl}_{\rm spl}(M)}
 {p\,\mathrm{Cl}_{\rm spl}(M)+(\sigma-1)\mathrm{Cl}_{\rm spl}(M)
                          + j_{M/K}\mathrm{Cl}_{\rm spl}(K)}
                  \ \twoheadrightarrow\ \mathrm{Gal}(N/M)
                         \simeq\mathbf F_p(\omega).                    \tag{7}
\]
确实 \(N/K\) 阿贝尔，故消掉 \(\sigma-1\)。对避开 \(3pV\) 的底理想 \(\mathfrak a\)，\(j\mathfrak a\) 的 Artin 元限制到 \(K(\sqrt[p]3)\) 等于 \(N_{M/K}(j\mathfrak a)=\mathfrak a^p\) 的 Artin 元，故为一；由不分歧性及类的避素代表，对全类群成立。固定 \(V^{1/p}\) 的圆分自同构通过 \(\mu_p\) 按 \(\omega\) 作用。(3) 说明在这些新方向里可挑到检测此商的实际素。相对地，底数 \(2\) 在 \(M\) 的每个二上素仍造成驯分歧：\(2\mid c\)，\(V\equiv a^{2p}\bmod2\)，在 \(K\) 的二上完成中它已开 \(p\) 次根，故 \(M/K\) 在此分裂；每个二上素的 \(v(2)=1\)。坐标和的第三个试素 \(q\) 同理，\(q\mid a_i\) 使 \(V\) 约化为另一坐标的 \(2p\) 次幂，且这些素与二、三不同。因此可逆的 Frobenius 矩阵中只有三对应上述普通不分歧扩张。已得的普通类群商与野素分裂无限塔相容；本论证没有给出将它们排除的上界。

复算对三个野处行列式及四维投影作了有理恒等式检验，并在五个素特征中检验了 1320 组三方向的秩，包括两条立方根方向同时出现时的齐次关系。所用有限配置仅用于查验线性代数。[临界方向 Frobenius 的复算](verify_independent_critical_frobenius.py)

## 5. 五条方向的下界与四条方向时的剩余配置

在第 3 节的两条立方根分支，\(A_d(3)\) **至少在两条不同的新方向非零**。否则对唯一可能的新列 \(B(d_1)\)，由 \(h-k_c\in\Pi\) 及 (2) 得 \(W_*\in\Pi+\langle B(d_0),B(d_1)\rangle\)。这两条非立方根列在进一步除去 \(W_*,e\) 后的像独立，故无法表示 \(W_*\)，矛盾。于是该分支也有 \(|\mathcal E_{D+1}|\ge5\)。恰好五条时，两个新方向**各自**满足 \(A_d(2)=0,\ A_d(3)\ne0\)。各有一颗素检测 (7) 的普通类群商，且 (6) 在这两个方向全部成立。若浅非立方根方向 \(d_0\) 与两新方向都为普通斜率，则在四维商中，三个斜率必须张成 \(\pi W_*\)，即其三次多项式 \(f(X)=\prod_{i=0}^2(X-s_i)\) 满足 \(f(\eta)+f(\eta^2)=0\)。这一步只用 (2) 以及临界二、三的已知深度。

现在放开对三个浅方向的配置假设。若 \(|\mathcal E_{D+1}|=4\)，则四条方向**全为非立方根方向，且至少一条特殊**。这四条还唯一确定野处的原坐标比 \(a/b\bmod p\)。确实，原先含一条或两条立方根时，前面已排除恰四条。因此三个浅方向中没有立方根。令 \(T=\langle B(d):d\in\mathcal E_{D+1}\rangle\)。分别取 (2) 的二与三得到 \(h-k_c,W_*\in T\)。若唯一的新方向为立方根，则其它三条在模 \(\Pi\) 的商中独立，故 \(T\cap\Pi\) 正是这个立方根列的一维空间，容不下 \(h-k_c\)。所以四条全为非立方根。它们在商中的任三列独立，而 \(h-k_c\in T\cap\Pi\) 非零。于是 \(\dim T=4,\ \dim\pi T=3\)，且 \(T\cap\Pi=\langle h-k_c\rangle\)。如四条均普通，则四个三次矩列 Vandermonde 可逆，与 \(\dim\pi T=3\) 矛盾。

具体地，在原矩基中，取任意生成 \(A^{-1}(T\cap\Pi)\) 的向量 \(m\)。由 \(h-k_c\) 的野处公式，其前三项正比于 \((t+1,-t,-1)\)，\(t=a/b\bmod p\)。因此
\[
                             t=-m_1/(m_0+m_1).                          \tag{8}
\]
分母必非零。用四条实际方向计算到的这条线在 \(\mathbf F_p\) 上有定义，包括 \(p\equiv2\bmod3\) 的情形。[矩基中的野处向量，§4](FERMAT_THE_THIRD_DIGIT_WITH_TWO_EXCEPTIONAL_PHASE_DIRECTIONS.md)

四条中若至少两条特殊，则根据 \(\pi W_*\in\pi T\)，通过它们的商超平面由此前七个三次式的表唯一选定。前四式最多容纳三条非立方根方向；后三式各容纳三条特殊与判别式 \(-135\) 的两个普通根。因此，在 \((-15/p)=-1\) 时该配置只能是**恰一条特殊加三条普通**。其余四向配置也需同时通过式 (8) 对真实野坐标的比较。这个必要条件没有证明所有四向配置都不可能。[七个超平面的特殊列与普通根，§6](FERMAT_THREE_AS_A_LOCAL_POWER_AWAY_FROM_EFFECTIVE_DIRECTIONS.md)


