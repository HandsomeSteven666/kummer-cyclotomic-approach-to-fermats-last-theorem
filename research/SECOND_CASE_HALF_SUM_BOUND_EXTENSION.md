# 用两段伯努利半和延长有限指数范围

本页将项目已有的连续覆盖从 \(p<163577356\) 延长到 **\(p<163578017\)**。新区间含 47 个素数、27 个不规则对。第二情形使用 [Hart–Harvey–Ong 的实子域类数检验及不规则对表](https://doi.org/10.1090/mcom/3211) 作为有限算术输入，再独立复算这 27 项局部深度。第一情形沿用[原整数同余筛](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)，已经覆盖更大的范围。这里不引用已有费马定理证明。

## 1. 需要复算的恰是哪个数字

对不规则对 \((p,k)\)，令 \(n_0=k,\ n_1=k+p-1,\ h=(p-1)/2\)，置 \(S_i=\sum_{a=1}^h a^{n_i-1}\)。由[低指标提升公式](SECOND_ORDER_LIFT_DIGIT.md)和[半和同余](SECOND_CASE_SPARSE_DEPTH.md#2-半和核验与文献中的特殊值)，两半和都被 \(p\) 整除。若 \(2^k\not\equiv1\bmod p\)，则
\[
\frac{t_k}{p}\equiv
\frac{(1-k)(S_0/p)+k(S_1/p)}{2(2^{-k}-1)}
\pmod p .
\]
这个值非零，恰排除对应深层方向。新区间的每个不规则对均可使用这个公式。Hart–Harvey–Ong 的 §7 检查了另外几个半和组合，本页对上式重新计算。

为避免逐项模幂，用模 \(p\) 原根 \(g\) 枚举 \(g^j\)（\(0\le j<h\)）。其模 \(p\) 剩余在乘以适当符号后，恰好给出 \(1,\ldots,h\)。记相应带符号的提升为 \(b+pc\)（模 \(p^2\)），\(1\le b\le h\)。则
\[
b^{n_i-1}\equiv (b+pc)^{n_i-1}-pc(n_i-1)b^{n_i-2}\pmod{p^2}.
\]
前项用模 \(p^2\) 递推，换符号时取负，因为指数是奇数。修正项只需模 \(p\)，两指数 \(n_i-2\) 在模 \(p-1\) 下相等，故共享一次递推。这样每个不规则对只需 \(h\) 步和常数额外存储。

## 2. 数据与核验

- 从[作者的原始归档](https://web.maths.unsw.edu.au/~davidharvey/research/twobillion.tar.bz2)提取 \(163577356\le p\le163578000\) 的原始行。独立素数枚举核对全部 47 行以及两端相邻素数。右侧下一颗素数是 \(163578017\)。
- [半和程序](second_case_depth_half_sum_band.cpp)先在原有 \(10^4\) 内的 631 个不规则对上核对已保存的深度值，再计算新区间的 27 项。
- 新区间全部 27 项又由[原进位公式的独立入口](second_case_depth_band_crosscheck.cpp)重算。这个入口先核验原根、模数与机器整数乘积的适用范围，再执行旧公式。两份结果逐项一致，均无零值。

因此在已发表的实子域类数检验和不规则对完整性之下，新区间的深层单位空间为零。由[历史下降](HISTORICAL_DESCENT_CONDITIONAL.md)闭合第二情形，再与原连续覆盖相接。指数约化给出对应的合数指数覆盖。

在仓库根目录可运行以下命令复算。程序用作者归档的 HTTP 范围请求，流式解压到所需行。所提取行的 SHA-256、两端素数和每项残值均见[复算证书](second_case_depth_half_sum_band_checks.json)。本页只延长了这一段有限区间，未把数值结果推广到任意指数。

    python research/verify_second_case_depth_half_sum_band.py
