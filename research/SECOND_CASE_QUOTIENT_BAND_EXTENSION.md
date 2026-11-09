# 用费马商差分批量核验第二情形

本页接续[此前的连续覆盖](SECOND_CASE_HALF_SUM_BOUND_EXTENSION.md)，将两种情形的连续素数指数范围延至 **\(p<163600009\)**。新区间采用 [Hart–Harvey–Ong 的原始不规则对表及已发表的实子域类数检验](https://doi.org/10.1090/mcom/3211)作为有限算术输入。第一情形由[项目的原同余筛](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)覆盖。

## 1. 只需一个模 \(p^2\) 的幂通道

对不规则对 \((p,k)\)，令 \(h=(p-1)/2\)，
\[
S_0=\sum_{b=1}^h b^{k-1},\qquad
S_1=\sum_{b=1}^h b^{k+p-2}.
\]
由[原半和公式](SECOND_CASE_HALF_SUM_BOUND_EXTENSION.md)，当 \(2^k\not\equiv1\pmod p\) 时，
\[
\frac{t_k}{p}\equiv
\frac{S_0/p+k(S_1-S_0)/p}{2(2^{-k}-1)}\pmod p.
\tag{1}
\]
用原根 \(g\) 枚举 \(0\le j<h\)。令带符号的 \(g^j\) 模 \(p^2\) 的代表为 \(b_j+pc_j\)，其中 \(1\le b_j\le h\)。这恰遍历全部 \(b\)，记所用符号为 \(\epsilon_j\)。由费马商的乘法性与
\[
q_p(b_j+pc_j)\equiv q_p(b_j)-c_jb_j^{-1}\pmod p
\]
得 \(q_p(b_j)\equiv jq_p(g)+c_jb_j^{-1}\)。符号不改变费马商。故
\[
\frac{S_1-S_0}{p}
\equiv\sum_{j=0}^{h-1}b_j^{k-2}\big(b_jj q_p(g)+c_j\big)\pmod p.
\tag{2}
\]
另一方面，
\[
S_0\equiv\sum_{j=0}^{h-1}\left[
\epsilon_j(g^{k-1})^j-p(k-1)c_j(g^{k-2})^j\right]\pmod{p^2}.
\tag{3}
\]
式 (2) 与 (3) 共享同一个模 \(p\) 的偶次幂通道。对于同一素数的多个 \(k\)，枚举 \(b_j,c_j,jq_p(g)\) 也可共享。相比[原双半和实现](second_case_depth_half_sum_band.cpp)，每个指标在内层循环少做一次模 \(p^2\) 的幂更新。

[批量程序](second_case_depth_quotient_band.cpp)对保留的模 \(p^2\) 幂通道使用 [Montgomery 乘法](https://doi.org/10.1090/S0025-5718-1985-0777282-X)。模 \(p\) 的辅助幂也乘相同缩放因子，使半和校正项仍在同一坐标内。程序只接受 \(p<2^{31}\)，故模数 \(p^2<2^{62}\)，Montgomery 归约的双字加法不会溢出。原进位公式另以独立模式运行，先核验其未拓宽乘法的字长条件。

## 2. 新区间的证书

[复算程序](verify_second_case_depth_quotient_band.py)从作者原归档提取 \(163578017\le p\le163600000\) 的数据，独立枚举两端之间的素数。新区间有 1,134 个素数、620 个不规则对。批量内核首先复现 \(10^4\) 内的 631 项深度数字和前一区间的 27 项。新区间的 620 项与原进位公式的复算逐项一致，且均非零。

由已发表的实子域类数检验和不规则对完整性，新区间的深层单位空间为零，[历史下降](HISTORICAL_DESCENT_CONDITIONAL.md)遂排除第二情形。右侧下一颗素数为 \(163600009\)，故与原覆盖相接后得到上述严格上界。

    python research/verify_second_case_depth_quotient_band.py

该命令以 HTTP 范围请求流式提取所需行。也可用命令行的缓存参数复算同一原始切片。行哈希、素数边界、逐项残值与源码哈希见[复算证书](second_case_depth_quotient_band_checks.json)。
