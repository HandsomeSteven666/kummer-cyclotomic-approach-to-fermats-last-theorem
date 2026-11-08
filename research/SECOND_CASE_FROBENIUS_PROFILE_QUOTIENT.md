# 三组符号的 Frobenius 商与辅助素数搜索界

固定 \(p\ge7\)、有理素数 \(\ell\ne p\)，置 \(f=\operatorname{ord}_p(\ell)\)、\(k=\mathbb F_{\ell^f}\)，在 \(k\) 中固定 \(p\) 次本原单位根 \(\xi\)。沿用 [三组圆分因子](SECOND_CASE_THREE_PAIR_SPECTRA.md) 的 \(F_j,G_{x,j},G_{y,j}\) 和六条 Kummer 关系。以下结论使用其几何 Kummer 秩、好约化、有限域 Kummer 对偶与 Hasse–Weil 界。它们只涉及有限域上的费马曲线，无需假设存在整数反例。

## 1. 先确定能在有理点出现的符号空间

把三组符号写为 \(s=(a_j,b_j,c_j)_{1\le j\le p-1}\in\mathbb F_p^{3(p-1)}\)。在三组完整 Kummer 覆盖的几何 Galois 群 \(W\) 中，用根的乘子指数作坐标。六条 Kummer 关系说明 \(W\) 恰由下列六式刻画：

\[
 \sum_j a_j=\sum_j b_j=\sum_j c_j=0,\qquad
 \sum_j j(a_j+b_j)=\sum_j j(a_j-c_j)=0,\qquad
 \sum_j j^2(a_j+b_j+c_j)=0.
\]

对在 \(\mathbb F_\ell\) 上的非尖点 \(P\)，取三个函数组在 \(P\) 的 \(p\) 次剩余符号 \(s(P)\)（在 \(k\) 中计算）。常数 Frobenius 对函数下标作 \(j\mapsto\ell j\)，在根乘子上作 \(\xi\mapsto\xi^\ell\)，故每个符号向量都满足

\[
 s_{\ell j}=\ell s_j
\]

（对每一组分别成立）。设满足此式及六条关系的空间为 \(W_f\)。其维数精确为

\[
 d_f=3\frac{p-1}{f}
       -3\,\mathbf 1_{f=1}-2\,\mathbf 1_{f\mid2}-\mathbf 1_{f\mid3}.
 \tag{1}
\]

证明是用 \(j^a\)、\(0\le a\le p-2\) 作为函数基。每组只允许 \(a\equiv1\bmod f\)，共有 \((p-1)/f\) 个。六条关系分别在权重 \(a=0,-1,-2\bmod(p-1)\) 上给出三条、两条、一条独立约束。三种权重分别只在 \(f=1,f\mid2,f\mid3\) 时出现，故得 (1)。例如 \(f=45\) 时，不会出现前稿中只在权重 \(-2\) 上的三组耦合。

## 2. 只为筛选条件构造覆盖

设 \(S\subseteq W_f\) 为拟接受的线性符号空间，\(c=d_f-\dim S\)，\(M=p^c\)。三组联合辅助筛的 \(S\) 由各组可见的单位字符空间和六条关系求交。也可加入其他已证明的线性条件。下面对任意陪集 \(t+S\) 证明一个计数结论。

令 \(L/k(\mathcal F)\) 为三组完整覆盖的函数域。它在 \(\mathbb F_\ell(\mathcal F)\) 上的群可写成 \(W\rtimes\langle\tau\rangle\)，其中 \(\tau\) 阶为 \(f\)。这是 [前稿第 4 节](SECOND_CASE_THREE_PAIR_SPECTRA.md) 的常数 Frobenius 补群。其共轭作用在符号坐标上为

\[
 (\tau s)_j=\ell\,s_{\ell^{-1}j}.
\]

因此 \(W_f=W^\tau\)。由于 \(p\nmid f\)，平均投影 \(\pi=f^{-1}(1+\tau+\cdots+\tau^{f-1})\) 从 \(W\) 满射到 \(W_f\)。映射

\[
 W\rtimes\langle\tau\rangle\longrightarrow W_f/S,\qquad
 w\tau^i\longmapsto \pi(w)+S
\]

是群同态，且几何群 \(W\) 已满射。故它定义在 \(\mathbb F_\ell\) 上几何连通的无分歧覆盖 \(C_S\to\mathcal F\)，几何次数为 \(M\)，Galois 群是常值群 \(W_f/S\)。其亏格满足 \(2g(C_S)-2=M p(p-3)\)。

设 \(P\) 为基曲线的 \(\mathbb F_\ell\)-有理非尖点。它在完整算术覆盖中的 Frobenius 可写为 \(w\tau\)，而 \((w\tau)^f=f\pi(w)\)。在 \(k\) 上，\(P\) 的 Frobenius 用根乘子指数表示恰为 \(s(P)\)，这是有限域中的 \(p\) 次剩余符号公式。因此

\[
 \mathrm{Frob}_{C_S}(P)=f^{-1}s(P)+S. \tag{2}
\]

这里的归一化因子 \(f^{-1}\) 源于从 \(\mathbb F_{\ell^f}\) 回到 \(\mathbb F_\ell\)。它不影响零陪集的判断，却必须用于其他陪集。

## 3. 每个陪集的点数和统一截断

记 \(n_t\) 为非尖点中满足 \(s(P)\in t+S\) 的个数。可在 \(C_S\) 的常数扩张 \(\mathbb F_{\ell^p}\) 中取一个扭曲：令 \(\sigma\) 生成常数扩张群，固定 \((f^{-1}t+S,\sigma)\) 生成的阶 \(p\) 子群。所得曲线在代数闭域上与 \(C_S\) 相同。基曲线的一个有理点在该扭曲上恰有 \(M\) 个有理原像，或一个都没有，分别对应 (2) 的值等于或不等于 \(f^{-1}t+S\)。这是因为在常数扩张后的直积群中，Frobenius 要固定陪集，恰当它属于这个图子群。

三个尖点组至多给 \(3pM\) 个原像。Hasse–Weil 因此给

\[
\begin{aligned}
 n_t&\ge \frac{\ell+1}{M}
       -\left(p(p-3)+\frac2M\right)\sqrt\ell-3p,\\
 n_t&\le \frac{\ell+1}{M}
       +\left(p(p-3)+\frac2M\right)\sqrt\ell .
\end{aligned} \tag{3}
\]

尤其若

\[
 \sqrt\ell>p^c p(p-3)+3p+3, \tag{4}
\]

则每个兼容陪集都出现。取 \(t=0\) 时，联合筛一定留下局部候选。因此 (4) 是原联合种子搜索更小的截断，它随 \(f\) 及筛真正使用的线性条件而变。它没有保证较小素数中一定有检测行。

## 4. 圆分单位筛的精确秩

对第 \(i\) 组，令 \(I_i\) 是其允许且在 \(\mathfrak q\) 上实际可见的偶字符指标。它们均非零且满足 \(a\equiv1\bmod f\)。在单位字符筛中，常数和一次权重关系已经自动满足。于是允许空间维数为

\[
 \dim S=|I_0|+|I_x|+|I_y|-
          \mathbf 1_{p-3\in I_0\cup I_x\cup I_y}.
 \tag{5}
\]

最后一项正是二次权重耦合。只有至少一组允许 \(p-3\) 时，它才降低允许空间维数。若 \(f\) 为偶数，则三个集合都为空，因为所有可见权重都是奇数。此时实单位的符号检测行也为零，这类素理想不能用来分离深层方向。

以 [\(p=631,\ell=47\) 的实际证书](second_case_three_pair_spectra_checks.json) 为例，\(f=45\)。用 \(W_1\) 放宽三组条件时，每组唯一可见的浅层字符是 \(226\)，所以 \(d_f=42,\dim S=3,c=39\)。该分解类型及这一可见谱下，点数界使用 \(631^{39}\) 次覆盖。前稿对所有三组符号同时为零作计数时，覆盖次数为 \(631^{1884}\)。缩小后的界仍很大，不能替代针对实际小素数的算术核验。

六条关系及尖点覆盖的基础出处为 [Banerjee–Merel，定理 29](https://arxiv.org/pdf/2210.04439)。本页对这些关系保留前稿已校准的下标符号，并计算有限域 Frobenius 固定商及筛条件的秩。有限复算只检查维数、实际符号分布的必要约束与归一化，不充当 Hasse–Weil 估计的证明。

[复算程序](second_case_frobenius_profile_checks.py) 在 171 个 \((p,f)\) 组合中逐项比较矩阵秩和范数，另在四个有限域上枚举 15,171 个非尖点，检查 Frobenius 与六条关系。对 \(p=7,\ell=5003,f=6\)，共有 5,001 个非尖点，恰出现所有 343 个兼容符号向量，每个出现 6 至 22 次。这一例用于核验固定空间和归一化，\(f\) 为偶数，所以它不提供实单位检测行。[复算证书](second_case_frobenius_profile_checks.json) 记录了各例的计数及输入哈希。
