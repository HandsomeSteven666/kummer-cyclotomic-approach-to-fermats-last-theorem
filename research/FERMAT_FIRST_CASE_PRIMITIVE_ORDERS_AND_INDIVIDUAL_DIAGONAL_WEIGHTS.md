# 第一情形的本原乘法阶与三点轨道缺项

设 \(p\ge5\) 为第一情形反例的素指数，令 \(n_p=\operatorname{ord}_p(2)\)，\(d_p=|\langle2\bmod p,3\bmod p\rangle|\)，后者约定 \(p>3\)。以下得到
\[
                       n_p\ge1229,\qquad d_p>100000 .
\]
前一排除覆盖全部 \(1\le n\le1228\) 及有限集合内的其他阶，并给出 5,475 个超过 \(2^{64}\) 的具体素指数的反证。第二个不等式来自一份完整的整数公因子枚举，只用底数二、三的必要同余。另对三点轨道，奇指标 \(3,5,\ldots,83\) 的高端类群阶数全部被 \(p^2\) 整除。这将此前连续至 73 的对角窗口推进了五个奇指标。[原有第一情形必要同余](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md) · [原有对角窗口](FERMAT_FIRST_CASE_CUBIC_UNIT_AND_THE_DIAGONAL_EXCEPTION.md#3-高端-bernoulli-窗口的完全分解证书)

## 1. 单个底数的本原除子

若 \(q\nmid a\) 为奇素数，\(n=\operatorname{ord}_q(a)\)，则
\[
                 v_q(a^{q-1}-1)=v_q(a^n-1)=v_q(\Phi_n(a)).
\tag{1}
\]
第一式来自 \(n\mid q-1\) 且倍数 \((q-1)/n\) 是单位，第二式因为 \(a^m-1\) 对 \(n\) 的每个真因数 \(m\) 均为单位。因此所有第一情形反例要求 \(p^2\mid\Phi_{n_p}(2)\)。若原坐标为三点轨道，更有 \(p^5\mid\Phi_{n_p}(2)\)，因为三个 Teichmüller 提升的和在该轨道迫使 \(\omega(2)\equiv2\bmod p^5\)。同理，若一行 \(2^m-1\) 已完全分解，它覆盖 \(n\mid m\)；若是 \(2^m+1\)，它覆盖 \(n\mid 2m,\ n\nmid m\)，此时 \(2^m\bmod p\) 有阶二。[三点深度及第五位必要条件，第 2 节](FERMAT_FIRST_CASE_SMITH_FACTORS_OF_THE_CARRY_POLYNOMIAL.md)

取 Cunningham 2022 年 4 月表的机器可读版本，含 2,296 行 \(2^m-1\) 及 1,642 行 \(2^m+1\)。另对第一张表加上指数 \(1207,1213,1217\) 的完整整数分解。其三个乘积直接重构 \(2^m-1\)；后续 Cunningham 主表也已列出这三项。取上述各行覆盖的所有 \(n\)，去重后有 2,341 个，最小漏项 1229，最大已列阶 5988。取所有分解中的不同素因子得 10,782 个，5,475 个超过 \(2^{64}\)。逐因子检验 \(2^{q-1}\bmod q^2\)，只有 \(1093\) 通过，且 \(q_{1093}(3)=312\bmod1093\) 将它排除。素数 3 的费马方程已由经典三次下降解决。[Cunningham 原始项目](https://homes.cerias.purdue.edu/~ssw/cun/) · [固定提交的二进制因数表与格式](https://github.com/postvakje/Reformatted-Cunningham-Project-tables/tree/dff2e282ff15399b16b4fb840a410aa2a37076b7) · [2026 年 11 月主表](https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt) · [三个补充乘积](first_case_extra_cunningham_rows.csv)

例如
\[
               q=\frac{2^{1459}-1}{14591\cdot 93377}
\]
是 431 位素数。它大于分母，故 \(q\) 在 \(2^{1459}-1\) 中恰好出现一次，式 (1) 即排除它。一般而言，取 \(m\) 为 \(n_p\) 的倍数时，\(p\mid m\) 会额外增加赋值。复算直接对素数 \(q\) 取 \(q-1\) 为指数，故不受这个额外重数影响。

## 2. 两个底数的本原公因子

定义
\[
 G_n=\gcd(2^n-1,3^n-1),\qquad
 C_n=\prod_{b\mid n}G_b^{\mu(n/b)} .
\]
对 \(q>3\)，设 \(d=|\langle2\bmod q,3\bmod q\rangle|\)，\(s=v_q(G_d)\)。则
\[
 v_q(C_n)=
 \begin{cases}
 s,&n=d,\\
 1,&n=dq^j,\quad j\ge1,\\
 0,&\text{其余}.
 \end{cases}                                                     \tag{2}
\]
事实上 \(d\) 是两个乘法阶的最小公倍数。只有在 \(d\mid n\) 时 \(q\) 才整除 \(G_n\)。写 \(n=dk\)，分别对两底数的 \(d\) 次幂作奇素数提升指数，便有 \(v_q(G_{dk})=s+v_q(k)\)。常数 \(s\) 的 Möbius 差分只保留 \(k=1\)，而 \(v_q(k)=\sum_{j\ge1}\mathbf1_{q^j\mid k}\) 的差分恰支持于各正次 \(q\) 幂。另有 \(2,3\nmid G_n\)。这也证明全部 \(C_n\) 为正整数；其中 \(q\nmid n\) 的素因子恰有真正的共同阶 \(d=n\)。

枚举 \(1\le n\le100000\)。以倍数筛精确实现 \(G_n=\prod_{b\mid n}C_b\)，逐次除法先检验整除。所有 \(C_n\) 的最大值仅为 \(1860411020004029131741\)。分解这些本原部分取得 **14,856** 个不同的 \(q\nmid n\)，全部满足 \(v_q(C_n)=1\)。其中最大素数 \(2839915919\) 的共同阶为 \(83719\)。程序对每个素数独立用 \(2^{n/\ell},3^{n/\ell}\) 的模 \(q\) 值（\(\ell\mid n\) 为素数）确认最小性，再确认二者在模 \(q^2\) 上至少有一项 \(n\) 次幂不为一。因此每个 \(q>2839915919\) 已无条件有 \(d_q>100000\)。在全部 \(q>3\) 中，\(d_q\le100000\) 也没有同时满足二、三两个 Wieferich 同余者。此项的素指数全集小于已有第一情形的发表有限界，表中的新信息是精确的共同阶及本原重数。

## 3. 对角轨道的有限对数与类数

置有序 Bell 数 \(F_0=1,\ F_n=\sum_{j<n}\binom nj F_j\)。三点轨道 \(\{-1,2,1/2\}\) 的 Mirimanoff 条件中，对 \(3\le m\le5049\) 奇，\(p\nmid F_{m-1}\) 强制奇权 \(m\) 活动。已有同两条标记边的分裂给 \(p>500000\) 时
\[
        p^2\mid \left|\mathrm{Cl}(\mathbf Q(\zeta_p))\{p\}^{(m)}\right|,
        \qquad p\mid\operatorname{num}(B_{p-m}).
\]
并且三点处的 \(D_m(T)=\sum_{j=1}^{p-1}T^j/j^m\) 全为零。原范围内的各偶指标已经全零。[奇权的二次整除](FIRST_CASE_FILTERED_SIDE_SQUARES.md#2-三点轨道的有序-bell-数) · [三点交叉乘积，第 3 节](FERMAT_FIRST_CASE_DIAGONAL_EVEN_MIRIMANOFF_WINDOW.md)

对于新增的
\[
 m=75,77,79,81,83,87,89,91,93,97,99,101,123,209,335,369
\]
逐行取 \(F_{m-1}\) 的完整因子，直接检验与独立递推原数的乘积等式。全部 52 个不同的大于 500000 的素因子均有 \(2^{q-1}\ne1\bmod q^2\)，最大因子 829 位。因此所有这些奇权对任意大反例指数均有上述二次整除。尤其 \(D_1,\ldots,D_{84}\) 在三点全为零，半区间乘积 \(\prod_{j=1}^{(p-1)/2}(1-X/j)^{-1}\) 模 \(X^{85}\) 等于一。若整个 5050 窗口有正则缺项 \(p-e\)，则 \(e\ge85\)，并须避开表中较大的下标。六点轨道的全部奇权已经连续核至 305，两点轨道已由经典小阶引理排除，故连续至 83 的二次整除对任意第一情形轨道都成立。这里尚未判定 \(e=85\) 是否可能。[新增权的因子证书](first_case_additional_diagonal_factors.csv) · [因子线索举例，\(F_{74}\)](https://factordb.com/index.php?id=1100000002529259002)

## 4. 复算

脚本默认验证新的 Bell 数分解。指定 \(\texttt{--joint}\) 检验 (2) 的全部十万个整数；\(\texttt{--cunningham DIRECTORY}\) 读取该目录中的两个固定版本 JSON，缺少文件时下载并核 SHA-256。它对每行检查整数乘积，并以 FLINT 的证明性素数测试复核不同因子。对任意大素数所声称的排除仅限以上乘法阶、指定因子或相应三点窗口。[复算脚本](verify_first_case_primitive_order_and_diagonal_sieves.py) · [FLINT 素性测试](https://flintlib.org/doc/fmpz/index.html#primality-testing)
