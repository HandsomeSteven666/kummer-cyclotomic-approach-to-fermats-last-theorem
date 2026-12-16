# 原余因子共有素的有效重数界及一颗固定例外素的剔除

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 是非零本原整数点，\(p\mid c\)。记 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)，\(U=-b/m,\ V=-a/v,\ R=-c/n\)；后三个数均为大于一的正整数。写 \(x=X/Y=-p(m+v)/(2n)\) 为既约有理数，\(\Phi_p(X,Y)/p=B^2W\)，其中 \(B\mid n,\ (W,2pn)=1\)。\(B\) 收集 \(n\) 中满足 \(-v/m=1,\ R/m^{p-1}\ne1\) 的非野素幂，各取其完整原重数。写 \(d_T=\min_{q\mid T}v_p(v_qT)\)，\(H=\max(|a|,|b|,|c|)\)。以下所有 \(W\) 均取自这组原整数。[原分解和固定结果式](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md)

## 1. 固定素上的低重数和真正的外部部分

令 \(C_p=H_pE_p\) 为原轴的两个正整数，其中 \(\gcd(W,ab)\mid H_p\)，\(\gcd(W,c)\mid E_p\)。每颗共有素 \(q\) 都满足 \(q\equiv1\bmod p^2\)：\(q\mid W\) 给 \(X/Y\) 的阶为 \(p\)，而在 \(q\mid ab\) 用另外的圆分端点，在 \(q\mid R\) 用 \(-m/v\) 的阶 \(p^2\) 即得。对分到任一轴的素，有严格上界
\[
                   v_q(H_p)<p^3,\qquad v_q(E_p)<p^3.                 \tag{1}
\]
确实 \(H_p\) 是次数 \(p^2,p\) 的两个多项式的结果式，系数绝对和分别小于 \(3^p,(3p)^p\)。由 Sylvester 行列式的 Hadamard 界，\(H_p<3^{p^2}(3p)^{p^3}<(2p^2)^{p^3}\)。旧稿给 \(E_p\le(2p)^{p^2(p-1)/2}<(2p^2)^{p^3}\)。再用 \(q\ge2p^2+1\)。[结果式、范数及系数估计](SECOND_CASE_BLIND_COORDINATE_SPLITTING_AND_THE_SIZE_OF_THE_TRUE_COFACTOR.md#3-原外部余因子的无条件下界)

令 \(f=p^{p-1}-2^p\)，\(W_{\rm out}=\prod_{q\mid W,\ q\nmid2pabc}q^{v_q(W)}\)。令 \(\mathcal T\) 由满足下列任一条件的共有素 \(q\mid\gcd(W,abc)\) 组成：

- \(q\mid UVR\) 且 \(0<v_q(abc)<p^3\)；
- \(q\mid mv\) 且 \(q\mid f\)，对某个 \(j\in\{1,3\}\) 有 \(v_q(f)=j v_q(mv)\)。

对 \(p\ge10000\)，有逐点有效的界
\[
   \boxed{\qquad W_{\rm out}\prod_{q\in\mathcal T}q^{v_q(W)}
                         > H^{1-11/(5p)}.\qquad}                     \tag{2}
\]
第一组每颗素使所属那件真正非线性余因子的原重数满足 \(v_p(v_q(abc))\le2\)。第二组有 \(v_q(mv)<(p-1)/2\)，给真正原坐标的非 \(p\) 倍重数。

**证明。** \(\gcd(m,U)=\gcd(v,V)=1\) 来自非野圆分因子与线性因子的互素性；另外 \((n,R)=1\)，且 \(W\) 避开 \(n\)。因此共有素恰分进 \(UVR\) 和 \(mv\) 两组。在第一组，若 \(v_q(abc)\ge p^3\)，由 (1) 必 \(v_q(W)\le v_q(\gcd(W,abc))\)。在第二组，有 \(\gcd(W,|mv|)\mid f\)，故 \(q\mid f\)，且 \(e=v_q(f)<(p-1)/2\) 由 \(q>p^2,\ f<p^{p-1}\) 得到。已证的一阶或三阶展开给：相应的 \(j\) 取一或三，若 \(e\ne jv_q(mv)\)，则 \(v_q(W)=\min(e,jv_q(mv))\le e\)。所以 \(\mathcal T\) 外所有共有素在 \(W\) 中的完整部分至多 \(C_p f\)，不要求在第二组把 \(3v_q(mv)\) 误换为 \(v_q(mv)\)。用此前的 \(W>H^{1-21/(10p)}\)、\(\log_p C_p<8p^3\) 及 \(\log_p H>(5/2)^{p-1}/p^5\)，得 \(C_pf<H^{1/(10p)}\)，从而得到 (2)。[真侧边的一阶与三阶接触，式 (5)](SECOND_CASE_THE_ORIGINAL_COFACTOR_ON_BOTH_SIDE_ROOTS.md) · [原余因子的统一大小下界 (3)](SECOND_CASE_BLIND_COORDINATE_SPLITTING_AND_THE_SIZE_OF_THE_TRUE_COFACTOR.md)

一个可以不查逐素读数的充分条件是 \(d_U,d_V,d_R\ge3\)，并额外满足以下任一项：

1. 每颗 \(q\mid\gcd(mv,f)\)、\(q\equiv1\bmod p^2\) 的重数都避开上表第二组的两种相等情形；
2. \(d_R\ge p-3\)，或 \(d_U,d_V\) 同时至少为 \(p-3\)。

此时 \(W_{\rm out}>H^{1-11/(5p)}\)，没有关于 \(X/Y\) 的有限例外。事实上三件原余因子中的每个正重数均至少是 \(p^3\)。在第二项，若 \(q\mid m\) 为共有素，则 \(q\mid b\)，中央及对侧的幂条件分别给 \(v_p(q-1)\ge2+d_R,\ 2+d_V\)。对于 \(q\mid v\) 将 \(d_V\) 换成 \(d_U\)。所列深度使 \(q\ge 1+p^{p-1}>f\)，于是第二组亦为空。此结论给实际外部素，其重数仍可能全部被 \(p\) 整除。[四端点开根定理 (2)](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

另一组充分条件只要求中央的幂深度足以补偿两侧的较小深度。写 \(d_0=\min(d_U,d_V)\)。若
\[
      d_R\ge p-3,\qquad (d_R+2)p^{d_0}\ge\log_p H_p,                \tag{2a}
\]
则仍有 \(W_{\rm out}>H^{1-11/(5p)}\)。确实，中央共有素的原重数至少为 \(p^{d_R}>p^3\)。每颗 \(q\mid\gcd(W,ab)\) 在中央圆分值 \(R^p=\Phi_p(a,-b)/p\) 的非野端点给 \(q\equiv1\bmod p^{d_R+2}\)，因为已有 \(q\equiv1\bmod p\)。于是 \(q>f\) 排除线性素。两侧剩下的原重数至少为 \(p^{d_0}\)，而 \(v_q(H_p)<\log_p(H_p)/(d_R+2)\le p^{d_0}\)；故其在 \(W\) 中的完整重数至多 \(v_q(H_p)\)。由 (1) 的显式估计，\(p\ge10000\) 时 \(\log_pH_p<2p^3\)。特别地，完全不限制 \(d_U,d_V\) 时 \(d_R\ge2p^3\) 已足够；若两侧至少一次或至少两次成 \(p\) 次幂，则中央分别达到 \(2p^2\) 或 \(2p\) 即足够。

## 2. 在中央固定素上定位唯一的异常剩余

设 \(q\mid R\) 且 \(q\mid W\)。在 \(\mathbf Q_q\) 中归一化取 \(a=1\) 的比坐标 \(t=c/a\)，用 \(a\) 的当地 \(p\) 次根缩放 \(m,v,n\)；此根存在，因为 \(m^p/a=1+t\) 为可开根的主单位。可选缩放使 \(m\equiv1\bmod q\)。令 \(Z\in\mu_{p^2}\) 是 \(-v/m\) 的剩余的单位根提升，\(\sigma=Z^p\)。它们的阶分别恰为 \(p^2,p\)。令 \(n_0^p=p(1-\sigma)\)，选择与归一化实际 \(n\) 同余的分支。定义
\[
 x_0=-p(1-Z)/(2n_0),\qquad
 e_Z=v_q(x_0^p-1)
     =v_q\!\left(\frac{-p^{p-1}(1-Z)^p}{2^p(1-Z^p)}-1\right).
\]
此处 \(x_0\bmod q\) 是本原 \(p\) 次根。\(e_Z\) 有限且至少为一；相应实圆分数的非零绝对范数是 \(E_p\)，分母在 \(q\) 为单位，故 \(e_Z\le v_q(E_p)\)。在这个标记处存在唯一的 \(t_*\in q\mathbf Z_q\) 满足
\[
             v_q(t_*)=e_Z,\qquad
             v_q(W)=v_q(t-t_*) .                                     \tag{3}
\]
这里 \(t_*\) 是在相应成对根的解析分支上令 \(x(t_*)\) 等于 \(x_0\) 剩余的单位根提升得到的常数。于是若 \(v_q(c)\ne e_Z\)，准确有 \(v_q(W)=\min(v_q(c),e_Z)\)。若二者相等，要使 \(v_q(W)\ge L>e_Z\)，\((c/a)/q^{e_Z}\bmod q^{L-e_Z}\) 必落在唯一的单位剩余类。故 (2) 第一组中来自 \(R\) 的素可进一步仅保留 \(v_q(c)=e_Z\) 者；去掉的中央素的完整部分已由 \(E_p\) 控制。当两者相等时，若再按精度 \(L\) 排除一个剩余类，需将至多 \(q^{L-1}\) 的可能贡献另行计入。

**证明。** 在 \(t\in q\mathbf Z_q\) 上，所有下述非零常数分支由简单 Hensel 开根确定，级数系数在 \(\mathbf Z_q\) 中：
\[
 b=-\sigma(1+t^p)^{1/p},\qquad m=(1+t)^{1/p},\qquad
 v^p=b+t,\ v(0)=-Z,\qquad n^p=p(1+b),\ n(0)=n_0.
\]
因此 \(x(0)=x_0\)，且
\[
       x'(0)=-\frac{1+Z/\sigma}{2n_0}\in\mathbf Z_q^\times .
\]
分子不为零模 \(q\)，因为 \(Z/\sigma\) 的剩余具有奇数阶而 \(q\) 为奇素。对任意 \(t_1,t_2\in q\mathbf Z_q\)，\((x(t_1)-x(t_2))/(t_1-t_2)\) 在 \(t_1\ne t_2\) 时均为单位。故此解析映射从 \(q\mathbf Z_q\) 等距双射到 \(x_0+q\mathbf Z_q\)。在这个像上 \(p\) 次幂映射也保距离，且 \(q\nmid pBY\)，\(x(t)\not\equiv1\bmod q\)。最后 \(v_q(W)=v_q(x(t)^p-1)\)，即得 (3)。

### 2.1 两侧非线性素也只允许至多三种原重数

取 \(q\mid V,W\)，另一侧交换 \(a,b\)。用 \(c\) 的当地 \(p\) 次根归一至 \(c=1\)，\(t=a/c\)，\(w=v_q(t)=v_q(a)\)。这是可行的，因为 \(m^p/c=1+t\)；取 \(m(0)=1\)。固定 \(\sigma\in\mu_p\) 为 \(-b/c\) 剩余的提升，因 \(q\mid V\) 而非线性，\(\sigma\ne1\)。写 \(u^p=1-\sigma,\ n_0^p=-p\sigma\)，分别取与 \(v,n\) 同余的根。设
\[
  x_0=-p(1+u)/(2n_0),\qquad e=v_q(x_0^p-1),\qquad s_0=v_q(1+\sigma+u).
\]
\(q\mid W\) 意味着 \(x_0\bmod q\) 为本原 \(p\) 次根，\(1\le e\le v_q(H_p)\)。后一界由 \(u\) 在定义 \(H_p\) 的第一个多项式上精确消失，而第二个在 \(u\) 处的值为 \(2^p\sigma(x_0^p-1)\) 得出。

若 \(s_0=0\)，则 (3) 的结论逐字成立，将 \(e_Z,c\) 分别换成 \(e,a\)。若 \(s_0>0\)，且 \(e,s_0+w,2w\) 中的最小值唯一，则
\[
                  v_q(W)=\min(e,s_0+w,2w).
\]
所以若 \(v_q(W)>e\)，必有
\[
       w\in\{e-s_0,\ e/2,\ s_0\},\qquad
       \min(e,s_0+w,2w)\text{ 至少出现两次}.                           \tag{3a}
\]
只保留正整数候选。特别在两侧非线性组，(2)、(6) 只须保留简单情形 \(w=e\) 或 (3a) 允许的原重数，其余完整部分都由 \(H_p\) 控制。

为证，在这个圆盘中 \(b=-\sigma(1+t^p)^{1/p},\ m=(1+t)^{1/p},\ v=u+O(t^p),\ n=n_0(1-t/\sigma)^{1/p}+O(t^p)\)。取 \(\eta\in\mu_p\) 提升 \(x_0\bmod q\)。\(x(0)-\eta\) 赋值为 \(e\)，\(x'(0)=- (1+\sigma+u)/(2n_0\sigma)\) 赋值为 \(s_0\)。若 \(s_0>0\)，则 \(1+u=-\sigma\bmod q\)。将 \(x(t)-x(0)\) 乘常数与主单位后，其前两项取自
\[
           (1+t)^{1/p}+u-(1+u)(1-t/\sigma)^{1/p}.
\]
一次项模 \(q\) 为零，二次项模 \(q\) 是 \(\binom{1/p}2(1+1/\sigma)\ne0\)，因 \(q>p^2\) 且 \(\sigma\) 的阶为奇数。故 \(x(t)-\eta\) 的二次系数为单位，多于二次的项赋值严格大于 \(2w\)。得 (3a)。这里 \(1+\sigma+u\) 不会在特征零精确为零：否则 \((1+\sigma)^p+1-\sigma=0\)，经 \(\sigma\mapsto e^{2\pi i/p}\) 的嵌入，第一项的模 \((2\cos(\pi/p))^p>2\)，而 \(|1-\sigma|\le2\)。在 \(s_0>0\) 的标记上，这个非零圆分数模 \(q\) 消失，故双重情形还要求 \(q\) 整除只依赖 \(p\) 的整数 \(\left|N_{\mathbf Q(\zeta_p)/\mathbf Q}((1+\zeta_p)^p+1-\zeta_p)\right|\le(2^p+2)^{p-1}\)。

## 3. 通过一阶检验的 \(20939\) 被原权四排除

设 \(p\ge7\) 且 \(q\mid R,W\)，用 §2 的标记，并将 \(z=\sigma^{-1}\bmod q\) 作为 \(\zeta_p\) 的像。因为 \(B_4=-1/30\)，权四在此范围恒正则，原边在 \(K=\mathbf Q(\zeta_p)\) 有
\[
   \prod_{i=1}^{p-1}(1-\zeta_p^i(-b/a))^{[i^3]_p}\in K^{\times p}.
\]
在该 \(q\) 上素处，\(-b/a\equiv z^{-1}\)。\(i=1\) 为唯一消失项，不能直接代零。取 \(y=\zeta_p(-b/a)\)，则 \(y^p-1=(c/a)^p\) 且 \(y\equiv1\bmod q\)，故 \(1-y\) 的当地幂类为 \([1/p]\)，由 \(1+y+\cdots+y^{p-1}\equiv p\bmod q\) 及奇指数吸收符号即得。于是必要条件为
\[
    \left( p^{-1}\prod_{i=2}^{p-1}(1-z^{i-1})^{[i^3]_p}\right)^{(q-1)/p}
                         \equiv1\pmod q .                              \tag{4}
\]
这是已有自身素正则权条件在固定共同素上的直接检验。[规范根的存在，§7](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [自身素上奇投影的圆分单位条件](FERMAT_SELF_FACTOR_AND_FIXED_CIRCULAR_UNITS.md)

旧范数例中，\(p=19, q=20939\) 且 \(v_q(E_{19})=1\)。使固定圆分数消失的恰为 \(Z=1906,3878\) 两个剩余标记，两者都通过原中央的一阶导数检验。逐一代入 (4)，其左侧均为 \(15133\bmod20939\)。因此该素绝不同时整除实际的 \(R,W\)。同一个权四检验对 \((p,q)=(37,5477),(101,2142211),(103,5962259)\) 的所有范数零点也分别给出 \(820,1039412,5135801\)，剔除了这三颗中央共有素；后三颗也已经不满足一阶导数读数。[此前范数取向和导数的比较](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md#5-原中央根与较小幂差的公共部分来自固定整数)

在 \((19,20939)\) 上若只施加费马方程及三个本地切线根，(3) 的异常确可达到任何精度。选 \(Z\equiv1906\)，选 \(n_0\) 使 \(x_0\bmod q\) 为本原根。由 \(e_Z=1\)，取 \(t=t_*+q^L\)，每个 \(L\ge2\) 均给 \(v_q(c)=1\) 且 \(v_q(x(t)^p-1)=L\)，而所有根式和原方程精确成立于 \(\mathbf Q_q\)。式 (4) 说明这些局部模型不可能来自有理整数原点。[剩余、局部曲线及逐位提升的复算](verify_effective_shared_multiplicities.py)

## 4. 检出原坐标之外非 \(p\) 倍重数的三轴读数

置 \(d=X-Y\)，取 \(\mathcal L=\{\ell:\ell\mid UVR,\ \ell\nmid C_pf\}\)。对每颗 \(\ell\) 选满射 \(\psi_\ell:\mathbf F_\ell^\times\to\mathbf F_p\) 并写 \(\Psi=(\psi_\ell)_{\ell\in\mathcal L}\)。这些 \(\ell\) 都为 \(1\bmod p^2\)。定义在该处为单位的 \(\Omega_\ell\)：

- \(\ell\mid R\) 时，令 \(Z=-v/m,\ U_Z=(1-Z^p)/(1-Z)^p\) 于 \(\mathbf F_\ell\)，取 \(\Omega_\ell=p^{p-1}/U_Z+2^p\)。
- \(\ell\mid V\) 时，\(a\equiv0\)，令 \(u=v/m,\sigma=-b/c\)，取 \(\Omega_\ell=(p^{p-1}(1+u)^p-2^p\sigma)/\sigma\)。
- \(\ell\mid U\) 时，将上一行中的 \((a,b),(m,v)\) 分别互换。

于是对每一颗实际测试素，
\[
       \psi_\ell(W)=\psi_\ell\left(\frac{\Omega_\ell}{pB^2d}\right). \tag{5}
\]
事实上，中央有 \((n/m)^p=p(1-Z^p)\)，故 \(x^p-1=-\Omega_\ell/2^p\)。侧边有 \(u^p=1-\sigma,\ (n/m)^p=-p\sigma\)，故 \(x^p-1=\Omega_\ell/2^p\)。两式在模 \(p\) 次幂的群中均与 \(\Omega_\ell\) 同类。中央若此值为零，则 \(\ell\mid E_p\)；侧边若为零，则 \(u\) 是定义 \(H_p\) 的两多项式的公共根，故 \(\ell\mid H_p\)。这也证明 \(d\) 为当地单位。最后用 \(X^p-Y^p=pB^2Wd\)，去掉 \(Y^p\) 便得。

为除净已确定的共有部分，取
\[
 G=\prod_{q\mid\gcd(C_pf,abc)}q^{v_q(C_pf)},\qquad J_0=\gcd(W,G).
\]
计算 \(J_0\) 只需 \(W\) 在固定模数 \(C_pf\) 的剩余。对每个 \(q\in\mathcal T\) 取列向量 \(\Psi(q)\)。有能判出**正的外部非 \(p\) 倍重数**的条件
\[
 \left(\psi_\ell\left(\frac{\Omega_\ell}{pB^2dJ_0}\right)\right)_{\ell\in\mathcal L}
       \notin\left\langle\Psi(q):q\in\mathcal T\right\rangle_{\mathbf F_p}
 \quad\Longrightarrow\quad
       \exists\ q\mid W:\ q\nmid2pabc,\quad p\nmid v_q(W).             \tag{6}
\]
因为 \(W/J_0\) 中若仍有共有素，就在 \(\mathcal T\) 内，这是 §1 各轴的完整重数界。若所有外部重数被 \(p\) 整除，对 \(W/J_0\) 的整数分解施 \(\Psi\) 就得到右侧列空间中的向量，与 (5) 冲突。由 (3) 可将不共鸣的中央素从列中删除。尤其 \(\mathcal T\) 为空时，只要一个测试素使 (6) 左端的分量非零即足够。不同 \(\psi_\ell\) 的规范化只会逐行乘非零数，不影响检验。

取 \(p\ge10000\)，令 \(s=\lfloor((p-1)\log_p(5/2)-20)/5\rfloor\)。按原非线性坐标上所有 \(p^s\) 个正则相位向量的实现，\(U,V,R\) 各有至少 \(p^s\) 颗不同素，三组互不相交。所有从测试中删去的素均 \(\ge2p^2+1\)，而 §1 的界给 \(C_pf<(2p^2)^{2p^3}\)。故 (6) 有超过 \(3p^s-2p^3\) 个实际测试位置，未知例外列少于 \(2p^3\) 个。位置数不等于读数矩阵的秩；尚未证明每个原点必有非零商读数。[原非线性素上全部正则相位向量，定理 (10)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md#7-多个正则权同时取值)
