# 归一化根的共轭商与单个完整余因子

<a id="canonical-root-divisors"></a>

设 \(p\ge7\) 为素数，\(a_1^p+a_2^p+a_3^p=0\) 为任一假设的非零本原整点。在 \(K=\mathbf Q(\zeta_p)\) 写 \(\zeta=\zeta_p,\ e=p-1,\ m=e/2\)，上横线表示复共轭。取有符号整数 \(M_i^p=\delta_i(a_j+a_k)\)、\(R_i=-a_i/M_i>0\)，其中 \(\{i,j,k\}=\{1,2,3\}\)，\(\delta_i=p^{[p\mid a_i]}\)。\(R_i\) 与 \(p M_i\) 互素。使用满足进位等式的唯一归一化根 \(\rho(x)^p=D(x)=\prod_{s=1}^{p-1}(1-\zeta^sx)^s\)。记
\[
 J(x)=\rho(x)/\overline{\rho(x)},\qquad
 H_i=J(-a_i/a_j)J(-a_i/a_k)=G_i/\bar G_i .
\]
下文 \(\zeta\) 的分数指数在 \(\mathbf F_p\) 中解释。[归一化、局部公式及整系数恒等式 (1)–(5a)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [原坐标上的读数 (H47)–(H47a)](INDEPENDENT_PROOF_GAP_AUDIT.md#oriented-reciprocity-on-the-actual-quotient)

## 三个商的乘积与有限素处的赋值

置 \(I(x)=(-1)^m x^{-m}(1-x^p)/(1-x)\)。对各实际坐标比 \(x\)，有
\[
 \rho(x)\rho(1/x)=\zeta^{1/12}I(x),\qquad
 J(x)J(1/x)=\zeta^{1/6},\qquad H_1H_2H_3=\zeta^{1/2}.             \tag{1}
\]
确实，反向配对得 \(I(x)^p=D(x)D(1/x)\)。写 \(C_l(x)=\prod_s(1-\zeta^sx)^{\lfloor ls/p\rfloor}\)，则
\[
 C_l(x)C_l(1/x)=I(x)^{l-1}\zeta^{A_l},\qquad
 A_l=\sum_s s\lfloor ls/p\rfloor\equiv(l-l^{-1})/12\bmod p .
\]
这里用到 \(\lfloor ls/p\rfloor+\lfloor l(p-s)/p\rfloor=l-1\)。将最小正剩余的平方和 \(\sum_s[ls]_p^2=\sum_s s^2\) 展开模 \(p^2\) 即得同余。由进位等式 \(\rho(x)^l/\sigma_{1/l}\rho(x)=C_l(x)\)，取 \(l^2\ne1\bmod p\) 即唯一确定第一式的相位。将三个无序坐标对分别配对得乘积式。

对 \(q^a\Vert R_i\) 和任一 \(\mathfrak Q\mid q\)，选 \(1\le d<p\) 使 \(a_k+\zeta^d a_j\equiv0\bmod\mathfrak Q\)。用 \(v_{\mathfrak Q}(q)=1\) 归一化，有
\[
 (v_{\mathfrak Q}H_i,v_{\mathfrak Q}H_j,v_{\mathfrak Q}H_k)
   =a(0,\,2d-p,\,p-2d).                                             \tag{2}
\]
因为 \(p\,v_{\mathfrak Q}J(x)=\sum_s(2s-p)v_{\mathfrak Q}(1-\zeta^s x)\)，而在 \(x=-a_j/a_k\) 仅第 \(d\) 项的因子有正赋值 \(pa\)。对分子或分母中含小坐标 \(a_i\) 的比值，各因子赋值相同，系数之和为零。在各线性根的素处 \(q\mid M_i,\ q\ne p\)，消失的下标是零，故三个商均为单位。唯一的 \(p\) 上素理想在共轭下不动，也给三个零赋值。其余素处因子分解 \(a_j^p+a_k^p=-a_i^p\) 给出零赋值。

因此整系数组合 \(\prod H_i^{u_i}\) 消去 \(R_i\) 的赋值恰需 \(u_j=u_k\)（\(R_i>1\)）。同时消去两条非空支撑就得到 (1) 的常数幂。允许整群环系数时，在每个 \(q\mid R_i\) 上，(2) 的非零赋值向量都是同一个函数 \(d\mapsto2d-p\) 的平移再乘非零整数。平移具有相同的群环湮灭子，故消去两条支撑仍会同时消去第三条。

## 局部首项与单个余因子的整数范数

记 \(s_0=(-1)^m\zeta^{1/4}\)。在每个 \(q^a\Vert a_i,\ q\ne p\) 的任一上素处，精确接触阶如下。

| 支撑 | \(H_i\) | 另两商 |
| --- | --- | --- |
| \(q\mid R_i\)，\(d\) 如 (2) | \(v_{\mathfrak Q}(H_i-\zeta^{-d^2})=a\) | 赋值由 (2) 给出 |
| \(q\mid M_i\) | \(v_{\mathfrak Q}(H_i-1)=2a\) | \(v_{\mathfrak Q}(H_j/s_0-1)=v_{\mathfrak Q}(H_k/s_0-1)=a\) |

取 \(t=a_i/a_j,\ z=-a_k/a_j\)，则 \(z^p=1+t^p\)。原局部公式给 \(G_i=\zeta^{-d^2/2}A(t)A(-t/z)\)，其中 \(A(T)^p=D(-T),\ A(0)=1\)。第一行共轭商除去相位后的一次项是 \((\zeta+1)(1-z^{-1})t/(\zeta-1)\)。第二行有 \(z=1+O(t^p)\)，用 \(D(-t)D(t)=\prod_s(1-\zeta^{2s}t^2)^s\) 得首项为 \(-(\zeta^2+1)t^2/(\zeta^2-1)\)。两首项的系数均为当地单位。因 \(p\) 在这里可逆，整系数根的展开也适用于 \(q=2\)。

对第二行的另一商，在 (5a) 中以 \(w=a_i\) 为小坐标，另两坐标记作 \(u,v\)。常项 \(\prod_{s=1}^{p-1}(u+\zeta^{-s}v)\) 是有理当地单位。高斯和 \(S_0=\sum_s\zeta^{s(s+1)/2}\) 配方后有 \(\bar S_0/S_0=(-1)^m\zeta^{1/4}\)，因为 \(\overline{\sum_s\zeta^{s^2/2}}=(-1)^m\sum_s\zeta^{s^2/2}\)。除去此相位后的一次项为 \(w((u+\zeta v)^{-1}-(u+\zeta^{-1}v)^{-1})\)，括号为单位，因为 \(u+v\equiv0\bmod q\)。[局部展开与公式 (5a)](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md)

令 \(A\) 为 \(|a_1a_2a_3|\) 去掉全部 \(p\) 因子后的整数。定义
\[
 D_i=(R_jR_k)^{m^2}N_{K/\mathbf Q}(H_i-\zeta^{-1}).
 \qquad \gcd(D_i,A^2)=R_i^2 .                                      \tag{3}
\]
在 \(q\mid R_i\) 上，只有 \(d=\pm1\) 两处各贡献 \(a\)，因 \(q\) 完全分裂。在 \(q\mid R_jR_k\) 上，(2) 中的非零奇数遍历 \(\pm1,\pm3,\ldots,\pm(p-2)\)。其中负赋值的和为 \(-m^2 v_q(R_jR_k)\)，正赋值处 \(H_i-\zeta^{-1}\) 为单位。在各个 \(q\mid M_l,\ q\ne p\) 上，\(1,s_0\) 均不等于 \(\zeta^{-1}\) 的剩余类，因为 \(\zeta\) 模 \(q\) 的阶为 \(p\ge7\)。这也适用于剩余特征二。因此 \(D_i\) 是正整数且满足 (3)。这里的非零性亦由任一 \(q\mid R_jR_k\) 的 (2) 得到；三余因子均大于一。[余因子的非平凡性及旧的圆分多项式精确赋值 (1)、(4)](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

取 \(\gamma=g(a_i,a_j)g(a_i,a_k)\)，其中 \(g(u,v)=v^m\rho(-u/v)\)。有 \(H_i=\gamma/\bar\gamma\)、\(\gamma\bar\gamma=\delta_j\delta_k(R_jR_k)^p\)。纯虚数 \(\zeta^{1/2}\gamma-\zeta^{-1/2}\bar\gamma\) 除以 \(\zeta-\zeta^{-1}\) 后属于 \(K^+\)，故其有理范数为 \(p\) 乘一个有理平方。因为 \(m^2-pm=-m(m+1)\) 为偶数，(3) 给出
\[
 D_i=p^{\epsilon_i}d_i^2,\quad
 \epsilon_i\in\{0,1\},\quad\epsilon_i\equiv1-m[\delta_j\delta_k=p]\pmod2,
 \qquad \gcd(d_i,A)=R_i .                                           \tag{4}
\]
这里 \(d_i\) 取正整数。这个范数保留了指定余因子的全部原重数。

## 第二情形在 \(p\) 处的深度

设第二情形 \(p\mid a_b\)，\(h=v_p(a_b)\)，用 \(\pi=\zeta-1\) 且 \(v_\pi(p)=e\) 归一化。对 \(i\ne b\)，再用 (5a) 的展开。各 \(u+\zeta^{-s}v\) 的赋值均为一，因为 \(p\mid u+v\)。上式括号的赋值为 \(-1\)，而次数 \(r\ge2\) 的相对项至少深 \(r(eh-1)\)。因此
\[
 v_\pi(H_i/s_0-1)=eh-1\quad(i\ne b),\qquad
 v_\pi(H_b-1)=2eh-1.                                                \tag{5}
\]
第二式取 \(t=a_b/a_j,\ z=-a_k/a_j\)。\(z=(1+t^p)^{1/p}\) 是 \(1+p\mathbf Z_p\) 中的根，\(v_\pi(z-1)=e(ph-1)\)。在 \((t,z)=(0,1)\) 处常数为一的形式恒等式给 \(G_b=A(t)A(-t/z)\)。该恒等式可在此代入，因 \(v_\pi(t)\ge e\)，\(\log A(t)\) 和其指数均收敛。取共轭商的对数，在 \(p\nmid n\) 时第 \(n\) 项为
\[
 \frac{(-1)^{n+1}(\zeta^n+1)}{n(\zeta^n-1)}
       \bigl(t^n+(-t/z)^n\bigr) .
\]
\(p\mid n\) 时系数为零。一次项含 \(1-z^{-1}\)，二次项恰深 \(2eh-1\)，其余项更深。局部指数在此深度保赋值。式 (5) 还给 \(v_\pi(H_i-\zeta^{-1})=1\) 当 \(i=b\) 或 \(m\) 为偶数，在其余第二情形处为零。

局部对数消去单位根，所以三个对数的精确深度为 \(2eh-1,eh-1,eh-1\)，第一项对应野坐标。若在局部乘法群的 \(p\)-进完备化上施加 Teichmüller 角色 \(\omega^{-1}\) 的幂等投影，首项仍在，因为上述各深度均为 \(-1\bmod e\)，而 \(\sigma_r(\pi)/\pi\equiv r\bmod\pi\)。投影消去 \(\mu_p\)；在 \(1+\pi^2\mathcal O\) 上每开一层 \(p\) 次根将对数深度降低 \(e\)。所以投影后三者在 \(K_\pi\) 的确切可开层数分别是 \(2h-1,h-1,h-1\)。这些局部层数与 (3) 的余因子提取尚未给出高度下降，或强迫实际外部余商具有不相容的符号。[第二情形已知的整数幂上界 (11)–(12)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

## 全局开根与其他余因子的幂剩余符号

令 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\)，\(\sigma_r(\zeta)=\zeta^r\)，取 \(\omega^{-1}\) 幂等元 \(E=e^{-1}\sum_{r=1}^e\omega(r)\sigma_r\in\mathbf Z_p[\Delta]\)。在 \(K^\times\) 的 \(p\)-进完备化中工作，第 \(n\) 层的元素是 \(K^\times/K^{\times p^n}\) 中的类。在 \(E\) 分量上，除子映射给出到分式理想群模 \(p^n\) 次幂的相应分量的同构。事实上，全局单位模幂的奇分量只来自角色为 \(\omega\) 的 \(\mu_p\)。由 Herbrand 定理及 \(B_2=1/6\)，\(p\)-类群的 \(\omega^{-1}\) 分量为零。故主理想正合列模 \(p^n\) 后的核、余核在此权上均消失，这也消去了核中的类群 \(p^n\)-挠元。取逆极限后，只要所有除子系数可除，投影分量中的根就唯一确定。[此角色的单位与类群论证，§1](FERMAT_COMPLEMENTARY_ROOT_PHASES_ON_COORDINATES.md) · [Sharifi，Herbrand 定理，第 13 页](https://www.math.ucla.edu/~sharifi/misc/aws-iwasawa.pdf#page=13)

下标按循环顺序取值。对 \(\ell\mid R_t\) 及 \(\mathfrak L\mid\ell\)，定义 \(1\le\nu_t(\mathfrak L)<p\) 使 \(a_{t-1}+\zeta^{\nu_t(\mathfrak L)}a_{t+1}\equiv0\bmod\mathfrak L\)。以 \(\gamma_{\ell,n}\) 表示下列除子模 \(p^n\) 的唯一 \(E\) 分量原像，
\[
 E\sum_{\mathfrak L\mid\ell}\bigl(2\nu_t(\mathfrak L)-p\bigr)\mathfrak L .
\]
各层相容，得到完备化中的 \(\gamma_\ell\)。在每个 \(\mathfrak L\mid\ell\)，其赋值模 \(p\) 为 \(2\nu_t(\mathfrak L)\)，是单位，因为 \(\sigma_r\) 对应的下标为 \([\nu_t(\mathfrak L)/r]_p\)。记 \(A_t=\prod_{\ell\mid R_t}\gamma_\ell^{v_\ell(R_t)}\)、\(h_t=\min_{\ell\mid R_t}v_p(v_\ell R_t)\)、\(s_i=\min(h_{i-1},h_{i+1})\)。式 (2) 与除子同构给出
\[
 EH_i=A_{i-1}/A_{i+1},\qquad Z_i=(EH_i)^{1/p^{s_i}}.               \tag{6}
\]
这里以乘法记群环作用。因支撑互不相交且系数为单位，\(s_i\) 正是 \(EH_i\) 在全局投影分量中可连续开根的最大层数。\(Z_i\) 在该分量内唯一。计算其模 \(p^n\) 的类时，(6) 的原输入取到 \(n+s_i\) 层即可。

固定 \(q\mid R_i\)，令 \(b=v_p(q-1)\)、\(K_b=\mathbf Q(\mu_{p^b})\)。取 \(K\) 的 \(\mathfrak Q\mid q\) 与 \(K_b\) 中其上的 \(\mathfrak P\)，剩余域为 \(\mathbf F_q\)。记 \(d=\nu_i(\mathfrak Q)\)。在同一 \(\mathfrak Q\) 处，\(\sigma_rH_i\) 的剩余为 \(\zeta^{-d^2/r}\)。按 \(E\) 加权后的剩余为 \(\zeta^{-d^2}\)，因为模 \(p\) 的系数和为 \(e^{-1}\sum_r r/r=1\)。当 \(\ell\ne q\) 时，\(\gamma_{\ell,b}\) 的赋值模 \(p^b\) 为零，故在指定素处可取单位代表。于是
\[
 \frac{\displaystyle\prod_{\ell\mid R_{i-1}}
       (\gamma_{\ell,b}/\mathfrak P)_{p^b}^{\,v_\ell(R_{i-1})}}
      {\displaystyle\prod_{\ell\mid R_{i+1}}
       (\gamma_{\ell,b}/\mathfrak P)_{p^b}^{\,v_\ell(R_{i+1})}}
 =\zeta^{-d^2(q-1)/p^b}\ne1 .                                      \tag{7}
\]
幂剩余符号将单位剩余提升至 \((q-1)/p^b\) 次幂，再认作相应单位根。更换相差 \(p^b\) 次幂的单位代表保持符号。各因子必须使用**同一个** \(\mathfrak P\)。乘积属于 \(\mu_p\)，与从 \(\mathfrak Q\) 到 \(K_b\) 的提升无关。两处指定下标 \(d=\pm1\) 给出相同右端。因此每颗 \(q\mid R_i\) 都检出另一余因子的一颗素数，在保留该素数原重数后读值仍非平凡。再对不同的 \(q\) 作乘积时仍可能相消。等价地，\(s_i<b\)，且 \((Z_i/\mathfrak P)_{p^{b-s_i}}\) 等于 (7) 右端，因为此符号的指数为 \(p^{s_i}(q-1)/p^b\)。旧稿已从原坐标得到比 \(s_i<b\) 更强的 \(q\) 同余。[两种情形已有的界 (4)–(6)](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

## 三个原根的共同扩张与驯判别式

对每个 \(n\ge1\)，令 \(L_n=K_n(\sqrt[p^n]{Z_1},\sqrt[p^n]{Z_2},\sqrt[p^n]{Z_3})\)，各 \(Z_i\) 任选其第 \(n\) 层代表元。则 \(\operatorname{Gal}(L_n/K_n)\simeq(\mathbf Z/p^n)^2\)。事实上，\(U_t=A_t^{1/p^{h_t}}\) 在自己的支撑中有单位赋值，在另两支撑赋值为零。基变 \(K_n/K\) 在这些素处无分歧，所以三个 \(U_t\) 在 \(K_n\) 模 \(p^n\) 次幂仍独立。排列使 \(h_1\le h_2\le h_3\)，若交换改变循环方向则统一反号。改用加法记号后，
\[
 Z_1=p^{h_3-h_2}U_3-U_2,\quad Z_2=U_1-p^{h_3-h_1}U_3,\quad
 Z_3=-p^{h_2-h_1}Z_1-Z_2.
\]
前两式有单位子式。对 \(\ell\mid R_t\) 置 \(c_\ell=v_p(v_\ell R_t)-\max_{i\ne t}s_i\ge0\)。在 \(K_n\) 的任一 \(\mathfrak L\mid\ell\)，分歧指数及相对判别式的赋值为
\[
 e_\ell=p^{\max(0,n-c_\ell)},\qquad
 v_{\mathfrak L}(\mathfrak d_{L_n/K_n})=p^{2n}(1-e_\ell^{-1}).       \tag{8}
\]
因为 \(Z_i\) 的两个非零赋值系数中，较小的 \(p\)-进阶为 \(c_\ell\)。在当地最大无分歧扩张中，每个单位均可开 \(p^n\) 次根，因而这些赋值决定驯惯性指数。驯不同理想的指数为 \(e_\ell-1\)，取范数得到 (8)。其余非 \(p\) 素处均无分歧，特别是实际外部余商的所有素处。式 (7) 在不同的原余因子之间给出 Frobenius 约束，将此读数传到同一整点的外部余商仍是未决问题。

还可确定至少两颗不同素数在充分高层具有非循环驯分解群。对 \(q\mid R_i\) 置 \(b=b_q\)。\(Z_i\) 在 \(\mathbf F_q^\times\) 中剩余的 \(p\) 主部分恰有阶 \(p^{s_i+1}\)，因为其 \(p^{s_i}\) 次幂为 \(\zeta^{-d^2}\)。当 \(n\ge b\) 时，\(K_n\) 在 \(q\) 处的剩余次数为 \(p^{n-b}\)，故剩余域乘法群的 \(p\) 部恰有阶 \(p^n\)。开单位 \(Z_i\) 的 \(p^n\) 次根所得局部扩张因而无分歧，次数恰为 \(p^{s_i+1}\)。若 \(c_q=0\)，另有一行 \(Z_j\) 的赋值与 \(p\) 互素，给出次数 \(p^n\) 的全分歧扩张。由上面的三行可见，\(Z_i\) 在全局秩二模中本原。因赋值不同，这两行模 \(p\) 独立，所以是 \(\mathbf Z/p^n\) 上的一组基。此处的分解群恰为
\[
 C_{p^n}\times C_{p^{s_i+1}}\qquad(n\ge b_q,\ c_q=0).              \tag{9}
\]
取 \(h_i\) 最小的两条支撑，各选一颗使赋值阶达到该支撑最小值的素数，均有 \(c_q=0\)。两支撑互素。让 \(n\) 至少为两个 \(b_q\) 中的较大者，便在同一共同根域的两处得到 (9)。
