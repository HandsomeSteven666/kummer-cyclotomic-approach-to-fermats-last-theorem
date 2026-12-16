# 秩二浅侧素分支的二阶伯努利证书

下列数值证书现适用于秩二指数的全部第二情形深度。去掉侧素假设的证明在第七层专题，普通类秩二另已由圆分单位杯积生成定理统一排除。[整圈提升的几何输入](FERMAT_SEVENTH_KUMMER_LAYER_AND_FULL_RANK_TWO_INTERPOLATION.md) · [一般秩二证明](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)

**结论。** 对 \(37\le p<20000,\ p\equiv2\bmod3\) 且 \(\mathbf Q(\zeta_p)\) 的普通 \(p\) 类秩为二的全部 **97** 颗素数，每个不规则指标 \(r\) 有
\[
 v_p(B_k)=1,\qquad
 k=r+(p-1)\left((r-(p+1)/2)\bmod p\right).
                                                                    \tag{1}
\]
这里剩余取 \(0,\ldots,p-1\)，故 \(k\equiv r\bmod(p-1),\ 2k\equiv1\bmod p\)。共有 194 个经双算法核对的指定指标。在较小的 \(p<10000\) 范围有 56 颗素数、112 个指标。整圈插值和 Stickelberger 消去子要求第二情形反例在两侧均浅时满足 \(p^2\mid B_k\)。式 (1) 对每颗素数的两个权都导出矛盾，特别排除 \(v_p(c)=3\)。这里“两侧均浅”指 \(i=a,b\) 都能选 \(q_i\mid i\) 满足 \(v_p(q_i^{p-1}-1)\le v_p(c)-1\)。[半圆分特化及其伯努利必要条件](FERMAT_NINTH_WEIGHT_MASSEY_AND_THE_INTEGRAL_BOCKSTEIN.md) · [194 行证书](rank_two_half_weight_bernoulli_below_20000.csv)

## 1. 两条纯整数计算路径

对本次涉及的所有 \(k\)，有 \(k\ge4\) 为偶数、\(p-1\nmid k,\ p-1\nmid k-2\)。第一条路径仅需 \(p-1\) 项整数模幂：
\[
 B_k\equiv\frac1p
 \left(\sum_{i=1}^{p-1}i^k\bmod p^3\right)\pmod {p^2}.               \tag{2}
\]
先模 \(p^3\) 取非负代表再除以 \(p\)，分子被 \(p\) 整除。事实上 Faulhaber 恒等式给
\[
 \frac1p\sum_{i=0}^{p-1}i^k=
 \sum_{j=0}^k\binom{k}{j}B_{k-j}\frac{p^j}{j+1}.
\]
\(j=0\) 给 \(B_k\)，\(j=1\) 项因 \(B_{k-1}=0\) 消失，\(j=2\) 因 \(B_{k-2}\) 为 \(p\) 整而消失模 \(p^2\)。对 \(j\ge3\)，von Staudt–Clausen 给该项赋值至少 \(j-1-v_p(j+1)\ge2\)。这也证明了第一条路径在 \(k\) 高达 \(p(p-1)\) 时仍可直接使用。

第二条取 \(N=p^2\) 和 \(2\le c<p\) 使 \(c^r\ne1\bmod p\)。在 \(0\le a<N\) 上把 \(ca\bmod N\) 的 \(k\) 次幂展开至模 \(N^2\)，再用剩余置换，得
\[
 (c^k-1)\frac1N\sum_{a=0}^{N-1}a^k
 \equiv k c^{k-1}\sum_{a=0}^{N-1}\lfloor ca/N\rfloor a^{k-1}
 \pmod N .
\]
同一 Faulhaber 展开给左边的幂和除以 \(N\) 后同余 \(B_k\)。右边 \(p\mid a\) 的项全为零，\(c^k-1\) 是单位。所得即复算用的 Voronoi 同余。[Porubský，Voronoi 同余](https://doi.org/10.21136/CMJ.1984.101920)

将 \(a=i+pj,\ 1\le i<p,\ 0\le j<p\)。令
\[
 t_\ell=\left\lceil\frac{\ell p^2-ci}{cp}\right\rceil,\quad
 A_i=\sum_{\ell=1}^{c-1}(p-t_\ell),\quad
 E_i=\sum_{\ell=1}^{c-1}\left(\frac{p(p-1)}2-\frac{t_\ell(t_\ell-1)}2\right).
\]
因 \(\lfloor c(i+pj)/p^2\rfloor=\sum_{\ell=1}^{c-1}\mathbf1_{j\ge t_\ell}\)，
\[
 B_k\equiv\frac{kc^{k-1}}{c^k-1}
     \sum_{i=1}^{p-1}i^{k-2}\big(i A_i+(k-1)pE_i\big)\pmod{p^2}.     \tag{3}
\]
式 (3) 只需 \(O(cp)\) 次加乘与 \(O(p)\) 次模幂。它也说明 \(B_k/k\bmod p^2\) 只依赖 \(k\bmod p(p-1)\)：右侧除去 \(k\) 后，模幂的指数及 \((k-1)p\) 均以此为周期。因此选择 (1) 的标准代表不改变二阶整除结论。

## 2. 核验范围与精确有理数对照

先枚举素数，以 \(x/(\exp x-1)\) 在 \(\mathbf F_p\) 上的逆级数独立求全部不规则指标。已发表结果在此范围给普通类群的 \(p\) 秩等于不规则指标数，并给 Vandiver 成立。保留 \(p\equiv2\bmod3\) 且恰有两个指标者，分别独立计算 (2)、(3)，逐项比较剩余，并核实每行被 \(p\) 整除。194 行中没有零剩余。[Hart–Harvey–Ong，引言 (1)–(3)](https://arxiv.org/pdf/1605.02398) · [复算程序](verify_rank_two_half_weight_bernoulli.py)

| \(p\) | \(r\) | \(k\) | \(B_k\bmod p^2\) | \(B_k/p\bmod p\) |
|---:|---:|---:|---:|---:|
| 353 | 186 | 3354 | 41301 | 117 |
| 353 | 300 | 43596 | 96369 | 273 |
| 467 | 94 | 152476 | 140567 | 301 |
| 467 | 194 | 199176 | 103207 | 221 |

另用精确有理 Bernoulli 数 \(B_k\) 的分子分母直接取模。在 \((p,k)=(37,500),(59,856),(67,1642)\) 上分别得到 \(962,2714,2613\bmod p^2\)。三组较小的普通指标 \((7,4),(11,24),(17,30)\) 也均通过。每个精确有理数例同时使用两个合法乘数 \(c\) 核对 (3)。

## 3. 合入 \(p\equiv1\bmod3\) 的分支

在 \(37\le p<20000,\ p\equiv1\bmod3\) 的 88 颗秩二素数中，满足 \(r\equiv1\bmod3\) 的不规则指标数为 \(0,1,2\) 的素数分别有 \(58,26,4\) 颗。由三循环商的几何特征定理，指标数为零的 58 颗在所有第二情形深度下排除；指标数为一的 26 颗在两侧均浅时排除。这里用到 Vandiver 已在该区间认证，故 \(\mathrm{Cl}(K^{\langle\sigma_h\rangle})/p\) 的维数恰为这类指标的个数。[三循环商的子域定理](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md#4-三循环商把必要条件降到一个更小的数域)

其余四颗为 \(1297,9949,13411,14767\)。\(1297\) 已有整幂饱和证书。在后三颗各选一个不规则指标，按 Sharifi 定理 5.6 的判据分别用 \(T_2,T_3\) 检查，得到相同的 \(a_p\bmod p^2\)。两个广义 Bernoulli 值、导数的可逆性及完整不规则谱均复算。因此所选权 \(\langle[p],[1-\zeta_p]\rangle\) 非零，在这三颗的全局类秩恰为二的条件下，也排除全部第二情形。合并得到 \(37\le p<20000\) 全部 185 颗秩二素数均排除两侧均浅的分支。[秩二商族插值](FERMAT_INTERPOLATION_ACROSS_QUOTIENTS_AND_THE_CUP_WITH_P.md) · [Hecke 检验原理](FERMAT_WEIGHT_THREE_CUP_SATURATION_THROUGH_2003.md)

| \(p\) | 所验 \(r\) | \(B_{1,\omega^{r-1}},B_{1,\omega^{1-r}}\bmod p^2\) | \(D_2,D_3\bmod p\) | \(a_p\bmod p^2\) | \((a_p-1)/p\bmod p\) |
|---:|---:|---|---|---:|---:|
| 9949 | 4810 | 55326389, 48189624 | 9339, 7015 | 19151826 | 1925 |
| 13411 | 5974 | 98906125, 122375853 | 4123, 8331 | 27546195 | 2054 |
| 14767 | 238 | 30744894, 211777329 | 3618, 14073 | 170071540 | 11517 |

下列命令复算区间及三颗附加的 Hecke 证书。194 行 CSV 去掉表头后按 ASCII、LF 的 SHA-256 为 **9cc78d254e0bcf1da87fce51a72d048102e5c7ee9f49e6fe5c5d1e0c3c337b7b**；筛至 \(p<10000\) 的前 112 行摘要为 **c5c7907b8b8dd534701fcd840823aeb952565101a336d70e6d1b478525b3b27d**。这些指数的费马命题在早期有限计算的覆盖范围内，此处认证的是指定几何分支的算术必要条件失败。[Buhler 等，四百万范围的计算](https://doi.org/10.1090/S0025-5718-1993-1197511-5)

~~~text
python research/verify_rank_two_half_weight_bernoulli.py
python research/verify_rank_two_half_weight_bernoulli.py --bound 10000
python research/verify_cup_saturation_1000_to_2003.py hecke-witnesses
~~~
