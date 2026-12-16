# 第二情形中央真相位的高层分裂与原余因子的大小

设 \(p\ge5\) 为素数，\(a^p+b^p+c^p=0\) 是本原非零有符号整数点，\(p\mid c\)，\(h=v_p(c)\ge3\)，\(H=\max(|a|,|b|,|c|)\)。取有符号整数根
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad
 U=-b/m,\quad V=-a/v,\quad R=-c/n .
\]
三件正整数 \(U,V,R\) 都大于一。特别 \(U^p=\Phi_p(a,-c),\ V^p=\Phi_p(b,-c)\)，采用齐次圆分式。记 \(d_F=\min_{q\mid F}v_p(v_qF)\)，\(d_*=\max(d_U,d_V)\)。三份深度的约束 \(\min(d_U,d_V)+\max(d_U,d_V,d_R)\le h-3\) 已有证明。本文用实际坐标 \(c\) 上的素获得另一个限制。[三份整数余因子及深度界 (5)](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

对每一颗 \(\ell^w\parallel n,\ \ell\ne p\)，取剩余标记 \(\varepsilon=-v/m,\rho=R/m^{p-1}\)。将 \(\varepsilon=\rho=1\) 的完整素幂归入 \(A\)，\(\varepsilon=1,\rho\ne1\) 的归入 \(B\)，其余归入 \(D\)。故 \(|n|=p^hABD\)，\(B,D\) 的所有素均为 \(1\bmod p\)。写既约分数 \(N/D=p(m+v)/n\)，置 \(\gamma=(N,2),\ X=N/\gamma,\ Y=-2D/\gamma,\ x=X/Y\)。则 \((X,Y)=1\)，且
\[
        \Phi_p(X,Y)=pB^2W,\quad W\in\mathbf Z_{>0},\quad (W,2pn)=1 .
\]
每颗 \(q\mid W\) 上 \(x\) 的剩余阶是 \(p\)。全部这些量均为原点的算术函数。[整数分解、精确重数与野深度](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

## 1. 在两侧权一端点均看不见的坐标素检验重数

记 \(K=\mathbf Q(\xi),\ \xi=\zeta_p\)，取偶数 \(2\le k\le p-3\)，\(p\nmid\operatorname{num}(B_k)\)。对 \(t=c/a\) 定义 \(b_i=[i^{k-1}]_p\)（最小非负代表），\(z_k(t)^p=\prod_{i=1}^{p-1}(1+\xi^i t)^{b_i}\)，取满足进位等式的规范根。在每颗 \(\ell\mid c,\ell\ne p\) 选 \(K\) 的一个上方素，写 \(z_k(t)\bmod\mathfrak l=\xi^{j_k}\)。将 \(a\) 换成 \(b\) 的根及读数记为 \(z'_k,j'_k\)。则
\[
 j_k\ne0\ \Longrightarrow\ v_p(\ell^{p-1}-1)\ge1+d_U,\qquad
 j'_k\ne0\ \Longrightarrow\ v_p(\ell^{p-1}-1)\ge1+d_V.             \tag{1}
\]
这包括在 \(K\) 不完全分裂的 \(\ell\)。[规范根和进位等式，§§1、7](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)

**证明。** 令 \(t_0=d_U\)。当 \(t_0=0\) 由费马小定理即得。对 \(t_0>0\)，在 \((\mathbf Z/p^{t_0})[\Delta]\) 中取 \(\chi=\omega^{1-k}\) 的幂等元 \(e_\chi\)，取整数群环提升 \(E\)。在模 \(p^{t_0}\) 的除子群中，\(e_\chi\operatorname{div}(z_k)=0\)。确实，若 \(q\mid a\)，各处的赋值均为 \(-((p-1)/2)v_q(a)\)，来自 \(\sum b_i=p(p-1)/2\)，是有理除子。在 \(q\nmid pa\) 上，分子只有 \(q\mid U\) 才出现，且每处仅有一个可能消失的线性因子，其赋值为 \(pv_q(U)\)。所以 \(z_k\) 的赋值为 \(b_i v_q(U)\)，已被 \(p^{t_0}\) 整除。唯一野素固定在 \(\Delta\) 下。

现在在 \(K^\times/K^{\times p^{t_0}}\) 中考虑 \(e_\chi[z_k]\)。零除子模 \(p^{t_0}\) 的核映向 \(\mathrm{Cl}(K)[p^{t_0}]\)，其核由全局单位给出。Herbrand 定理使类群的 \(\chi\) 分量为零。单位群的奇分量仅可能在 \(\omega\) 含 \(p\) 部，因为单位除以其复共轭是单位根。故 \(z_k^E\in K^{\times p^{t_0}}\)。在选定的 \(\ell\) 处，进位等式给 \(\sigma_i z_k\equiv\xi^{i^{1-k}j_k}\)，用的是同一个固定的 \(\xi\)。投影保持该剩余，所以若 \(j_k\ne0\)，一个本原 \(p\) 次单位根是剩余域中的 \(p^{t_0}\) 次幂。剩余域大小为 \(\ell^f,\ f=\operatorname{ord}_p\ell\)，而 \(v_p(\ell^f-1)=v_p(\ell^{p-1}-1)\)。这证明 (1)。在完全分裂素处，亦可把标记射线字符用于一个 \(p^{d_U}\) 次幂理想，直接得到同一结论。[射线字符的独立构造及规范化 (1)–(3)](FERMAT_MARKED_RAY_CLASSES_AND_TWO_ORIENTATION_PHASES.md)

当 \(\ell\mid n,\ell\ne p\) 时，\(-b/a=1\bmod\ell\)，两取向权二相位满足 \(j_2'=-j_2\)。因此只要 \(j_2\ne0\)，就有 \(\ell\equiv\pm1\bmod p^{1+d_*}\)。这里先由 Frobenius 给 \(\ell^2=1\bmod p\)，再用 (1) 提升相应的简单根。尤其，一颗有非零权二读数但 \(v_p(\ell^2-1)=1\) 的线性素，便证明 \(U,V\) 两件原整数各含有非 \(p\) 倍重数。

## 2. 真相位组中较浅素幂的乘积

以下取 \(p\ge10000\)，置 \(s=\lfloor((p-1)\log_p(5/2)-20)/5\rfloor\)，选 \(s\) 个互异正则偶权。将 \(B\) 中满足 \(v_p(\ell-1)\le d_*\) 的完整素幂相乘得 \(B_{\rm sh}\)。则
\[
 \boxed{\quad \log_H B_{\rm sh}<\frac{p-1+1/100}{p^{s+3}},
 \qquad \log_H(B/B_{\rm sh})>
 \frac{p-1-1/100}{p^3}-\frac{p-1+1/100}{p^{s+3}} .\quad}              \tag{2}
\]
事实上按 \(d_U,d_V\) 较大的那一侧读相位。交换 \(a,b\) 后 \(B\) 本身不变，因为 \(\varepsilon\) 改为其逆，并且在 \(\varepsilon=1\) 时 \(m^{p-1}=v^{p-1}\bmod\ell\)。由 (1)，较浅素的全部 \(s\) 个相位同时为零。在中央的固定底方向 \(\varepsilon=1,\rho\ne1\) 内，全零向量只占一个大小为 \(p-1\) 的轨道。联合质量上界给 (2) 第一式。用未细分的 \(B\) 下界相减即得第二式。这对允许无限多不同素数的支撑给出原点的排除条件。例如 \(d_*\ge1\) 而 \(B\) 全部由 \(1\bmod p\) 但非 \(1\bmod p^2\) 的素构成，便已矛盾。[联合质量定理 (4)](SECOND_CASE_SIMULTANEOUS_CUSPIDAL_AND_WEIGHT_TWO_PHASES_AT_SIDE_SUMS.md) · [各底方向纯有限质量 (5)](SECOND_CASE_UNIFORM_MASSES_ON_ALL_THREE_PAIR_SUMS.md)

## 3. 原外部余因子的无条件下界

中央另有 \(p\) 个两两不交的底方向 \(D_j\)，乘积为 \(D\)。由同一未细分的质量界，
\[
 \log_H D>\frac{p-1-1/100}{p^2},\qquad
 \log_H B<\frac{p-1+1/100}{p^3}.
\]
由于 \(\Phi_p(X,Y)\ge\max(|X|,|Y|)^{p-1}/2\) 且 \(|Y|\ge D\)，有
\[
        \boxed{\quad W>H^{1-21/(10p)}.\quad}                           \tag{3}
\]
具体用 \(\log_H(2p)<p^{-3}\)，在 \((p-1)\log_H D-2\log_H B-\log_H(2p)\) 代入上述界即可。所用统一高度下界为 \(H\ge p^{p^{5s+20}}\)。[质量界的高度输入及证明，§§4–5](SECOND_CASE_UNIFORM_MASSES_ON_ALL_THREE_PAIR_SUMS.md)

令 \(C_p=H_p E_p\) 为已有原轴结果式与绝对范数之积。早先的精确整除给 \(\gcd(W,|abc|)\mid C_p\)。同时
\[
 1\le C_p<(4p)^{4p^3}.
\]
确实，\(H_p\) 的两个有整系数的多项式是 \((1-Z^p)^p-1\) 和 \(p^{p-1}(1+Z)^p-2^p(1-Z^p)\)，次数是 \(p^2,p\)，系数绝对和分别至多 \(2^p+1,(2p)^p+2^{p+1}\)。用 Sylvester 行列式的 Hadamard 界，两种行的数目分别是 \(p,p^2\)，得 \(H_p<(4p)^{2p^3}\)。已有 \(E_p\le(2p)^{p^2(p-1)/2}\)。[三条原轴上的精确整除 (9)、(10)](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md) · [中央绝对范数的上界，§5](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

取 \(K_p=2^p\)。则有对原点逐个有效的整除商界
\[
 \boxed{\quad
    \frac{W}{\gcd(W,|abc|^{K_p})}>H^{1-11/(5p)} .
 \quad}                                                              \tag{4}
\]
对每颗素比较取小值，\(\gcd(W,|abc|^k)\mid\gcd(W,|abc|)^k\)。又 \(\log_p C_p<8p^3\)，且由 \(s\) 的定义 \(\log_p H>(5/2)^{p-1}/p^5\)。在 \(p\ge10000\)，\((5/4)^p>200p^9\)（起点即成立，其后比值递增），故 \(C_p^{2^p}<H^{1/(10p)}\)。与 (3) 相除即得 (4)。

于是若 \(W\) 的素全来自 \(abc\)，必有某颗 \(q\mid C_p\) 满足 \(v_q(W)>2^p v_q(abc)>0\)。更一般地，若在所有共有素上都满足反向不等式，则 (4) 左端恰为 \(W\) 中支撑在 \(2pabc\) 之外的完整部分，已经大于右端。例如 \(W\) 本身无 \(p\) 次幂因子时，其外部部分有这一下界，而且每颗外部素均给非 \(p\) 倍重数。这些约束均针对实际 \(W\)，无需假设候选幂差已经成幂。

## 4. 固定指数时外部支撑的全重数与有限例外

固定 \(p\ge10000\)。除去依赖于 \(p\) 的有限个有理比值 \(x\)，在所有其余比值上都满足
\[
       \prod_{q\mid W,\,q\nmid2pabc}q^{v_q(W)}> H^{1-21/(5p)}.     \tag{5}
\]
这里比较所有原始对 \((X,Y)\) 的有理近似，有限例外并未求出。具体令 \(S\) 为 \(C_p\) 的所有 \(1\bmod p\) 的素因子。对 \(q\mid W,\ q\in S\)，选取 \(\mathbf Q_q\) 中的本原 \(p\) 次单位根 \(\eta_q\equiv x\bmod q\)。\(q\nmid pYB\)，且其余圆分因子均为单位，故
\[
                    v_q(W)=v_q(x-\eta_q).
\]
在固定的 \(S\) 的任一子集上固定全部目标根。Ridout 的多处逼近定理给出，除有限个有理数外，局部逼近分母之积至多为 \(H(x)^{2+1/10}\)。此处是 \(q\nmid Y\) 的整单位，局部射影距离就是 \(|x-\eta_q|_q\)。子集和目标选择总数有限，故同一结论适用于 \(W\) 的整个 \(S\) 部。又 \(H(x)=\max(|X|,|Y|)\le3pD\le3p(2pH)^{1/p}/p^h<H^{1/p}\)。从 (3) 扣除即得 (5)，因为 \(W\) 和 \(abc\) 的所有共有素均在 \(S\)。若 \(S\) 为空，无需近似定理及有限例外。每个例外比值固定 \(|Y|\) 并限制 \(D\le|Y|\)，§3 的 \(D\) 下界还将原高度限制为有限范围。[Ridout，Mathematika 5 (1958), 40–48](https://doi.org/10.1112/S0025579300001339)

式 (4) 对每个假想点都有效。式 (5) 中外部素仍可能全部有 \(p\) 倍重数。

## 5. 只改变中央比的有理函数能否给出恒等下降

这一节对全部 \(p\ge5\) 成立。取几何费马曲线 \(F\colon a^p+b^p+c^p=0\)，取原双切线根的光滑射影曲线 \(\mathcal Y\)。在 \(F\) 上同时开出 \(v/m,n/m\) 得到 \(\mathcal Y\)，是几何连通的 \(p^2\) 次平展覆盖。令 \(x=-p(m+v)/(2n)\) 为其上的有理函数，与上面的整数点比值一致。若非常数 \(f\in\mathbf Q(T)\) 满足
\[
          1-f(x)^p\in\overline{\mathbf Q}(\mathcal Y)^{\times p},
\]
则
\[
        \boxed{\qquad \deg f\le p+1,\qquad
                     f(\zeta_p)\notin\mu_p .\qquad}                 \tag{6}
\]
第二项对任一本原 \(p\) 次单位根成立。因此所有保持原真相位为 \(p\) 次单位根的固定单变量有理代换，都不能在这座覆盖上给出费马恒等式。[双切线根覆盖、其平展性和局部参数，§2](SECOND_CASE_DISTRIBUTION_OF_THE_HIGH_PRIME_FACTORS_AMONG_CUSPIDAL_BRANCHES.md)

**证明。** 在 \(n=0\) 上有 \(p^2\) 个几何点，可由 \((\varepsilon,\rho)\in\mu_p^2\) 标记。\(\varepsilon\ne1\) 的 \(p(p-1)\) 个点各是 \(x\) 的一阶极点。其余各点取 \(t=c/a\) 为局部参数，在 \(\varepsilon=1\) 时有
\[
              x=\rho\left(1+\frac{(p-1)(2p-1)}{6p^2}t^2+O(t^4)\right).
\]
这由 \(m\) 与 \(-v\) 的局部级数 \(\alpha(1+t)^{1/p}\) 与 \(\alpha((1+t^p)^{1/p}-t)^{1/p}\) 相减，再用 \(n=-t\alpha/\rho\cdot(1+O(t^p))\) 得到。系数非零，每个 \(\rho\) 对应一点，且 \(x\) 在该点的局部次数恰为二。\(x\) 其余地方无极点，故 \(\deg x=p(p-1)\)。

若上述幂成立，\((f(x),\sqrt[p]{1-f(x)^p})\) 给从 \(\mathcal Y\) 到 \(F\) 的非恒定态射 \(\phi\)。两次 Riemann–Hurwitz 给 \(2g(\mathcal Y)-2=p^2(2g(F)-2)\)、\(\deg\phi\le p^2\)，因为 \(g(F)=(p-1)(p-2)/2>1\)。\(F\) 的第一坐标对 \(\mathbf P^1\) 的次数为 \(p\)，故 \(\deg f\cdot p(p-1)=p\deg\phi\)，这给第一界。

若 \(f(\eta)\in\mu_p\) 对某一本原 \(\eta\) 成立，有理性使全部 \(p-1\) 个本原输入都如此。对每个这样的输入取上面 \(x=\eta\) 的二次接触点。函数 \(1-f(x)^p\) 在此的消失阶是 \(2e_\eta(f)\)，因为目标的 \(p\) 次单位根是简单根。因此 \(p\mid e_\eta(f)\)。对 \(f:\mathbf P^1\to\mathbf P^1\) 计总分歧，得 \(2\deg f-2\ge(p-1)^2\)，与 \(\deg f\le p+1\) 冲突。证毕。

**全体 \(p\) 个相位上的最低改写次数。** 可实际构造保持 \(f(\eta)=\eta\) 并使所有 \(e_\eta(f)=p\) 的有理函数，最小次数恰为 \(1+p(p-1)/2\)。下界来自 \(2\deg f-2\ge p(p-1)\)。为构造上界，令 \(m_0=(p-1)/2\)，取次数至多 \(m_0\) 的有理系数多项式 \(P,Q\) 使
\[
 P(Z)-Q(Z)(1+Z)^{-1/p}=O(Z^p),\qquad
                 f(T)=T P(T^p-1)/Q(T^p-1).
\]
有 \(2m_0+2=p+1\) 个未知数和 \(p\) 个线性条件，故有非零解；\(P,Q\) 均不恒为零。令 \(r=v_0(Q)\)，则 \(v_0(P)=r\le m_0\)。约去 \(Z^r\) 后，\(f\) 在每个 \(\eta\) 处等于 \(\eta\)，且局部次数至少为 \(p-r\)。它不是常函数，因为 \(f(\xi T)=\xi f(T)\)。另一方面 \(\deg f\le 1+p(m_0-r)\)，故
\[
        p(p-r-1)\le 2\deg f-2\le 2p(m_0-r).
\]
这迫使 \(r=0\) 且两侧均为等号。故这正是所求的最低次数，全部分歧已由这 \(p\) 个点用尽。在 \(f^{-1}(\mu_p)\) 中，除了这 \(p\) 处，还恰有 \(p(\deg f-p)\) 个互异的一阶零点。因此高接触确能把原相位的重数改成 \(p\) 倍，却必然引入新的简单零点。

后续对中央投影的每一条纤维作了交数检验，已将 (6) 推进为所有非常数 \(f\) 均不能在这座覆盖上给出费马恒等式。特殊整数点的额外整除性仍需分别判断。[任意中央有理代换及两根单项式的排除](SECOND_CASE_NO_UNIFORM_FERMAT_DESCENT_THROUGH_THE_CENTRAL_RATIO.md) · [整数常数、相位投影、局部赋值与最低次数构造的复算](verify_blind_coordinate_and_true_cofactor.py)
