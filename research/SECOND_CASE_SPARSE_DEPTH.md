# 第二情形的稀疏深度核验与 Iwasawa 数据的适用范围

在 \(p\ge5\) 的圆分域中，令 \(t_k\) 为实圆分单位对数在非平凡偶字符 \(k\) 上的标量。沿用 [单位深度桥梁](BERNOULLI_DEPTH_BRIDGE.md) 和 [历史下降](HISTORICAL_DESCENT_CONDITIONAL.md)。在实子域类数与 \(p\) 互素的条件下，只需检查不规则对 \(k\) 的 \(t_k\bmod p^2\)。其余字符由 \(t_k\equiv B_k/k\bmod p\) 已知为单位。如果没有零残值，历史下降排除第二情形。

**有限结论。** 对每个素数 \(3\le p\le500000\)，两种情形均排除。第二情形使用已发表的不规则对表与实子域类数结果。本地复算表中 20,599 个深度残值，全部非零。第一情形沿用 [项目内逐素数核验](FIRST_CASE_FOURTH_TEICH_LIFT.md)，指数 3 和 4 沿用 [主稿](../KUMMER_PROOF_WORKING.md)。由指数约化，有一个不超过 500,000 的奇素因子或可被 4 整除的指数都已覆盖。

## 1. 一个模 \(p^2\) 的稀疏公式

令 \(4\le k\le p-3\) 为偶数，\(n=kp\)，\(g\in\{2,\ldots,p-1\}\) 是模 \(p\) 本原根。对 \(1\le a\le p-1\)，写 \(ga=b+pq\)，其中 \(1\le b<p\)。因为 \(a\mapsto b\) 是置换，

\[
(g^n-1)\sum_{a=1}^{p-1}a^n
\equiv np\sum_a q b^{n-1}+\binom n2p^2\sum_a q^2b^{n-2}
\pmod{p^4}.
\]

这里三次项的二项式系数被 \(p\) 整除，因 \(p\ge5\) 且 \(p\mid n\)。四次及以上的项自身带 \(p^4\)。由单位深度桥梁，左侧幂和 \(\sum a^n\equiv kp^2t_k\bmod p^4\)。其中 \(k=2\) 的额外 Faulhaber 项由范围排除。除去 \(np=kp^2\) 后得

\[
(g^{kp}-1)t_k\equiv
\sum_a q b^{kp-1}-\frac p2\sum_a q^2 b^{kp-2}\pmod{p^2}. \tag{1}
\]

分母 \(g^{kp}-1\) 为单位，因为 \(g^{kp}\equiv g^k\ne1\bmod p\)。公式同样适用于 \(2^k\equiv1\bmod p\) 的不规则对。

实际计算中，让 \(a\) 按 \(g^{j-1}\bmod p\) 遍历。记 \(r=g^j\bmod p^2=b+pc\)，则 \(b^{n-1}\equiv r^{n-1}+pc\,r^{n-2}\bmod p^2\)。所以式 (1) 的每项为

\[
q r^{n-1}+\frac p2 q(2c-q) r^{n-2}\pmod{p^2}.
\]

两幂分别按步长 \(g^{n-1}\bmod p^2\) 与 \(g^{n-2}\bmod p\) 递推。每个待检不规则对只需 \(O(p)\) 次字长运算和常数额外存储，逐项循环中不做模幂。式 (1) 的输入可以是任何经过核验的有限不规则对表。

同一公式还给出不需要候选表的批量计算。用 \(r_j,q_j,c_j\) 表示遍历的第 \(j\) 项，令

\[
w_j=q_jr_j^{-1}+\frac p2q_j(2c_j-q_j)r_j^{-2}\pmod{p^2}.
\]

只需从 \(g^{-1}\bmod p^2\) 递推全部 \(r_j^{-1}\)。式 (1) 的右侧等于 \(\sum_{j=1}^{p-1}w_j(g^p)^{jk}\)。设 \(h=(p-1)/2\)、\(\theta=g^{2p}\bmod p^2\)，把 \(j\equiv i\bmod h\) 的两个权重相加，对 \(k=2\ell\) 得到长度 \(h\)、根为 \(\theta\) 的字符变换。分母 \(g^{kp}-1=\theta^\ell-1\) 是单位。\(k=2\) 时先由同一变换求出 \(t_2+p/6\)，再减去 \(p/6\)，这是 [深度桥梁的边界项](BERNOULLI_DEPTH_BRIDGE.md)。因而一趟线性递推和一次卷积即可核验所有偶字符，无需逐底数求 Fermat 商。下述有限覆盖用稀疏公式逐对计算，批量公式另行交叉核验。

## 2. 半和核验与文献中的特殊值

对不规则 \(k\)，设 \(n_0=k,\ n_1=k+p-1\)。在 \(\mathbb Z_{(p)}\) 中，Faulhaber 给

\[
\sum_{a=1}^{(p-1)/2}a^{n_i-1}
=\frac{B_{n_i}(1/2+p/2)-B_{n_i}}{n_i}
\equiv 2(2^{-n_i}-1)\frac{B_{n_i}}{n_i}\pmod{p^2}.
\]

理由是常数项用 \(B_n(1/2)=(2^{1-n}-1)B_n\)。一次项 \(B_{n_i-1}(1/2)\) 为零。二次项的 \(B_{n_i-2}(1/2)\) 在 \(p\) 处整，因为 \(n_i-2\equiv k-2\not\equiv0\bmod p-1\)。剩余项的 Bernoulli 分母最多贡献一位 \(p\)，而 \(p\nmid n_i\)，故至少留下 \(p^2\)。因此当 \(2^k\not\equiv1\bmod p\)，置 \(C=2(2^{-k}-1)\bmod p\)，令 \(s,t\) 为两半和各除以 \(p\) 后模 \(p\) 的值。由 [低指标提升式](SECOND_ORDER_LIFT_DIGIT.md) 得

\[
t_k/p\equiv C^{-1}\big((1-k)s+kt\big)\pmod p. \tag{2}
\]

这正是 [Hart–Harvey–Ong，§7](https://arxiv.org/pdf/1605.02398) 中两个半和可以形成的另一个线性组合。其一般分支核验 \(s\ne0,\ s\ne t,\ (2-k)s+(k-1)t\ne0\bmod p\)，以及 \(2^k\ne1\bmod p\)。式 (2) 的组合与这些条件有逻辑区别。写 \(A=C^{-1}s,\ \delta=C^{-1}(t-s)\)，则文献的三个条件分别为 \(A\ne0,\ \delta\ne0,\ A+(k-1)\delta\ne0\)，本页所需的是 \(A+k\delta\ne0\)。形式上令 \(A=-k,\ \delta=1\)，前三个非零条件同时成立，第四个为零。这个形式例只证明不能从三条非零条件直接推第四条。原论文也没有报告式 (2) 的全表非零性，故其 Iwasawa 不变量结论在此不充当深度证书。

2026 年 8 月的 [Nada–Sasaki–Sumida-Takahashi 预印本](https://arxiv.org/abs/2608.05517) 在摘要中报告二次扭曲圆分域的 Iwasawa 分量与例外对计算。这里仅核对该原始摘要，其新增例外对与式 (2) 检验的是不同条件。

## 3. 有限输入、复算范围与下降

[Hart–Harvey–Ong 的期刊论文](https://doi.org/10.1090/mcom/3211) 在 \(p<2^{31}\) 核验实子域类数条件，且给出全部不规则对。复算程序从[作者公开的原始表](https://web.maths.unsw.edu.au/~davidharvey/index.php?page=research) 读取所需前缀。独立素数筛检验每个素数行都在且无重复。表中不规则对的完整性及实子域类数条件采用原论文的计算结果。

证书包括 41,537 个奇素数行与 16,194 个不规则素数。原来 \(10^4\) 内的 631 个残值全部一致。另以全区间模 \(p^4\) 幂和复算 13 个不规则对，包括 \(2^{52324}\equiv1\bmod130811\) 的情形，其余 12 个对还用式 (2) 独立核对。[批量公式核验](verify_second_case_depth_transform.py) 与原先的费马商公式比较了 30,147 个字符，包含 \(k=2\) 的边界项。

运行 `python research/verify_second_case_depth_sparse.py --bound 500000` 可生成 [证书](second_case_depth_sparse_checks.json)。程序比较原来 \(10^4\) 内的所有深度残值，并以全区间模 \(p^4\) 幂和及适用时的式 (2) 交叉核验选定的不规则对。表中零残值是需要额外处理的分支。只有整个范围没有零残值，才能将该范围的第二情形交由历史下降闭合。
