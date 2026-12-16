# 第二情形在不规则指标数不超过十八时的三边分裂

设 \(p\ge5\) 为素数，\(K=\mathbf Q(\zeta_p)\)，\(J\) 为 \(2\le w\le p-3\) 中满足 \(p\mid\operatorname{num}(B_w)\) 的全体偶数，\(d=|J|\)。沿用第二情形原整数起点的记号 \(p\mid c\)，中央非高余因子记为 \(R\)，两侧记为 \(R_a,R_b\)。令 \(C_F\) 为 \(K\) 中的实圆分单位群，并置
\[
   L=\mathbf Q(\mu_{p^2},\sqrt[p]{C_F}),\qquad L'=L(\sqrt[p]p).
\]

**定理。** 若 \(d\le100\)，每颗 \(\ell\mid R_aR_b\) 均在 \(L'\) 完全分裂。若 \(d\le18\)，每颗 \(\ell\mid R\) 也在 \(L\) 完全分裂。两条结论均适用于任意大小的指数。在 \(19\le d\le100\) 的中央边，可能例外的指数总共至多 \(186\) 个，每一个还必须是 Wolstenholme 素数，并有下面 (2) 的整段不规则指标。定理给出假设反例时每一颗原素因子的分裂性质。

## 1. 低权只有一列时的两种约束

在非高素上，取使圆分中心为 \(m=1\) 的标记。设相应的非零实际读数为 \(z_w\)，中央边对 \(v_w\) 取值，侧边对 \(V_w\) 取值。取最高非零权 \(w_0\)。阶乘子式界给出：当 \(p>6d^2+9d+6\) 时有 \(2w_0<p-1\) 且 \(w_0\le d(d+1)/2+1\)。因此 \(p>500000,\ d\le100\) 时，每一非零权均在 \(2,4,\ldots,5050\) 中。若 \(d=0\)，全部读数自然为零。[阶乘子式与反射尾部](FERMAT_FACTORIAL_MINORS_AND_SPARSE_REFLECTION_TAILS.md)

记 \(A_w=|\operatorname{num}(B_w)|\)，Euler 数的约定为 \(\sum E_nT^n/n!=1/\cosh T\)。以下两个整数估计采用第 3 节的精确计算：
\[
 \begin{split}
 \max\{q:\ q\ {\rm prime},\ q\mid\gcd(A_u,A_v),\
                2\le u<v\le5050,\ u,v\ {\rm even}\}&=129023,\\
 \max\{q:\ q\ {\rm prime},\ q\mid\gcd(A_w,E_w),\
                2\le w\le5050,\ w\ {\rm even}\}&=277.
 \end{split}                                                        \tag{1}
\]
在当前范围，若有非零读数，\(w=w_0\) 是此区间唯一不规则权。侧边两个端点矩中的零阶矩给 \(\sum_{k\ge2,\ k\ {\rm even}}\psi(U_k)=0\)。把式 (3f) 代入，在此列的系数为
\[
       g\sum_{k=2,4,\ldots,w}\binom wk E_{w-k}=-gE_w,\qquad
       g=(p-1)/2.
\]
此恒等式是 \(\cosh(T)\cdot(\cosh T)^{-1}=1\) 的 \(T^w\) 系数。由 (1)，\(gE_w\ne0\pmod p\)，故 \(z_w=0\)，矛盾。于是侧边全部读数为零。[实范数比 (3f) 及整数端点 (3k)](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md)

中央边用奇偶投影相乘的式 (3i)。因为 \(2w<p-1\)，末端修正为零。对每个 \(n=0,2,\ldots,w-2\)，取 \(h=w+2-n\)。这些行都在 \(4\le h\le p-3\) 中。该列的系数为 \(w!/(h-1)!\) 乘 \([T^n](T/2)\coth(T/2)\)，即 \(w!B_n/((h-1)!\,n!)\)。此处 \(B_0=1\)，且正偶数 \(n<w\) 在 (1) 的范围内与 \(w\) 不能同时不规则，故这些系数全非零。于是每行都必须是被删除的不规则行，因而
\[
       \{w\}\ \cup\
       \{p-1-w,\ p+1-w,\ldots,p-3\}\ \subset J,\qquad
                w/2+1\le d.                                         \tag{2}
\]
低权 \(w\) 与后面的 \(w/2\) 项互异，由 \(2w<p-1\) 保证。末项 \(p-3\) 来自 \(h=4\) 的实际方程。只用截断式 (3j) 会遗漏此行。

全部读数消失后，(3a)、(3f) 分别给中央权 \(k\ge4\)、侧边权 \(k\ge2\) 的全部圆分单位开根。中央用整数端点补权二，侧边用整数关系补 \(\sqrt[p]p\)；两边都有 \(\ell\equiv1\bmod p^2\)。上述结论在各标记的共轭下成立，由此得到 \(L,L'\) 中的完全分裂。[原分裂域定理 2.6](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md)

## 2. 排除中央边的小指标

在 \(p<500000\) 的已发表不规则谱中，按中央首行与两侧首行检查 \(16194\) 个不规则素数。侧边均通过；中央仅 \(16843\) 有末端不规则权，它的谱为 \(\{16840\}\)，适用单指标分裂定理。正则素数没有未知列。这给出两个素数区间交界处所需的全部情况。[首行及单指标定理 2.4](FERMAT_REAL_NORM_BRANCH_UNITS_AND_CONJUGATE_DIVISORS.md) · [Hart–Harvey–Ong 的已发表指标计算](https://doi.org/10.1090/mcom/3211)

由 (2)，\(p>500000\) 的中央例外必须整除 \(B_{p-3}\)。Booker、Hathi、Mossinghoff、Trudgian 已验证 \(p<10^{11}\) 时满足此条件的素数只有 \(16843,2124679\)。后者不整除 \(2\le w\le5050\) 的任一偶 Bernoulli 分子，直接逐项取余即可。因此可设 \(p>10^{11}\)。[Wolstenholme and Vandiver primes](https://arxiv.org/abs/2101.11157)

若 \(d\le18\)，(2) 给 \(w\le34\)。在这 \(17\) 个正偶权的精确分子分解中，唯一大于 \(10^{11}\) 的素因子是
\[
                      p_*=151628697551,\qquad A_{34}=17p_*.
\]
直接计算得到
\[
  \sum_{k=1}^{(p_*-1)/2}k^{-3}\equiv29794008402,\qquad
              B_{p_*-3}\equiv136731693350\not\equiv0\pmod{p_*}.
                                                                    \tag{3}
\]
这排除了最后一个指数。一般 \(d\le100\) 有 \(w\le198\)。将这 \(99\) 个 Bernoulli 分子的完整因子逐项验证，恰有 \(187\) 个不同素因子大于 \(10^{11}\)。剔除 (3) 后余下至多 \(186\) 个，且每个候选 \(p\) 的唯一权 \(w\) 和所需整段高权由 (2) 同时指定。[低指标分子因子](bernoulli_numerator_factors_to_206.json)

## 3. 计算证书

对 (1) 无须分解大 Bernoulli 分子。令 \(A=\prod_w A_w\)。用平衡乘积树计算 \(A\)，自根向叶用各节点乘积的平方取余。每叶得到 \(r_w=A\bmod A_w^2\)，于是 \(\gcd(A_w,r_w/A_w)=\gcd(A_w,\prod_{u\ne w}A_u)\)。仅分解这些公因子并检验每个素因子的素性，即得 (1) 首行。次行直接计算 \(A_w\) 与有符号 Euler 数的公因子。对已列出的 \(w\le198\) 的因子另作素性检验和全乘积检验。

为核对 (3)，对 \(p>5\) 置 \(N=(p-1)/2\)。Faulhaber 公式以及 \(B_m(1/2)=(2^{1-m}-1)B_m\) 给
\[
  \sum_{k=1}^{N}k^{-3}
   \equiv\frac{B_{p-3}(1/2)-B_{p-3}}{p-3}
   \equiv-2B_{p-3}\pmod p .
\]
计算时取 \(b=\lfloor\sqrt N\rfloor\)、\(f(X)=\prod_{i=1}^b(X+i)\)。对每个完整块的起点 \(x=jb\)，用多点评值求
\[
  2\sum_{i=1}^{b}(x+i)^{-3}
    = \frac{f'''(x)}{f(x)}
      -3\frac{f'(x)f''(x)}{f(x)^2}
      +2\left(\frac{f'(x)}{f(x)}\right)^3 .
\]
分母均非零。剩余不足一个块的项逐项相加。对 \(p=7,11,37,101,1009,16843\) 同时用直接求和及精确的 \(B_{p-3}\) 交叉检查，再计算 (3)。[完整复算程序](verify_uniform_small_irregularity_splitting.py)
