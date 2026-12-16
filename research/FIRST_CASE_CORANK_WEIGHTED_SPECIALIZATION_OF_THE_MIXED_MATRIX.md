# 按普通矩阵的余秩选择混合行，将坏素数证书降至三次对数界

**定理【本稿推导】。** 对每个 \(n\ge4\) 写 \(h=\varphi(n)\)。存在可由原矩阵构造的非零正整数 \(B_n\)，满足
\[
 \log B_n\ \le\ \frac{7n-6}{4}h^2\log h+
                  \frac32 n(n-2)h\log2 .                                  \tag{1}
\]
若在特征 \(p\) 的代数闭包中，普通行和整条轨道的混合行在 \(t\ne0,1,\ t^2-t+1\ne0\) 处有共同非零核，则 \(p\mid B_n\)。这里使用混合矩阵在特征零中的全参数定理。相较把每个极大子式的每一行都按二项式系数估计，这里只对实际需要补入的混合行付出该项。[特征零全参数定理及原来的四次界](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

## 1. 每个不可约因子只补足自己的缺秩

取普通归一矩阵 \(A'_n(T)\) 的尾方阵。它有整系数首一子式 \(F=F_n\)，常数项为单位，次数 \(d_0=3(n-2)h/2\)。普通元素都是次数不超过 \(2n\) 的单项式，在单位圆上绝对值为一，故 Hadamard 不等式及 Jensen 公式给 \(\log M(F)\le (h/2)\log h\)。其中 \(M(F)\) 表示 Mahler 测度。[普通尾子式的定义与次数](FIRST_CASE_POLLACZEK_MINORS_AND_THE_LEAST_NONWIEFERICH_BASE.md)

将 \(F=\prod_f f^{m_f}\) 分为整系数首一不可约因子，略去 \(T-1,\Phi_6\)。选一根 \(\alpha\) 属于 \(f\)，设 \(d_f=\deg f,\ r_f=h-\operatorname{rank} A'_n(\alpha)\)。有
\[
             r_f\le m_f,\qquad \sum_f d_f r_f\le d_0 .                     \tag{2}
\]
事实上，在离散赋值环 \(\mathbb Q[T]_{(f)}\) 内对尾方阵取 Smith 标准形。模 \(f\) 的尾方阵缺秩至少为 \(r_f\)，故至少 \(r_f\) 个不变因子被 \(f\) 整除，得到 \(f^{r_f}\mid F\)。第二式对全部保留的 \(f\) 求和即得。

在 \(\mathbb Q(\alpha)\) 上先选 \(h-r_f\) 条独立的普通行，再由特征零满秩恰补 \(r_f\) 条混合行。固定这些行标，在原来的整数多项式矩阵上取行列式 \(D_f(T)\)，则 \(D_f(\alpha)\ne0\)。混合行用分式 \(u=N(T)/D(T)\) 的整化形式 \(T^{\alpha_j}N(T)^{s_j}D(T)^{n-s_j}\)。各项次数至多 \(2n\)，系数绝对值之和至多 \(2^n\)，且 \(t\ne0,1\) 时行缩放是单位。由此取
\[
                       B_n=\prod_f|\operatorname{Res}(f,D_f)|.
\]
每一因子均为非零整数。若允许的 \(t\) 上整个矩阵在模 \(p\) 下降秩，则 \(F(t)=0\)。因 \(F\) 首一，至少一个保留因子满足 \(f(t)=0\)。特征零中预选的该组行在模 \(p\) 也须降秩，所以 \(D_f(t)=0\)。这给 \(p\mid B_n\)，包括原因子模 \(p\) 分歧、分裂或彼此碰撞的情形。

## 2. 逐个共轭的高度估计

在任一复数 \(z\) 处记 \(H_z=\max(1,|z|)\)。每条普通行的欧氏范数至多 \(\sqrt h\,H_z^{2n}\)，每条混合行至多 \(\sqrt h\,2^n H_z^{2n}\)。从而
\[
 |\operatorname{Res}(f,D_f)|
     \le h^{h d_f/2}\,2^{n r_f d_f}\,M(f)^{2nh}.
\]
使用 \(\sum d_f\le d_0\)、(2) 及 \(\sum\log M(f)\le\log M(F)\)，即得
\[
 \log B_n\le d_0(h\log h/2+n\log2)+2nh\log M(F),
\]
代入上述两项尾子式数据即为 (1)。若一个 \(f\) 只使尾子式消失，普通矩阵已有满秩，则该因子在这项证明中完全无需混合行。

更精确地，固定 \(p\)，令 \(c(t)\) 是模 \(p\) 的完整混合矩阵在 \(t\) 的余秩。对允许范围内全部坏点（各几何点取一次），有
\[
                         \sum_t c(t)\le v_p(B_n).                          \tag{3}
\]
按 Frobenius 轨道为每个轨道选一个命中的 \(f\)。模 \(p\) 的每个该因子对应 \(\mathbb Z[\alpha]\) 的一个极大理想，在整数环中选一颗其上的 \(\mathfrak p\)。所选 \(h\) 条行在该素处的剩余余秩至少为 \(c(t)\)，局部 Smith 标准形给 \(\operatorname{ord}_{\mathfrak p}D_f(\alpha)\ge c(t)\)。\(\mathfrak p\) 的剩余次数至少等于这个轨道的长度。对同一 \(f\) 的不同轨道选到不同的素，整数范数 \(|N D_f(\alpha)|=|\operatorname{Res}(f,D_f)|\) 因而足以支付 (3) 中全部权。

## 3. 第一情形的逐素及计数推论

设 \(\ell_p\) 为最小的非零费马商底数，\(d=\ell_p-1\)。在 Granville–Monagan 首败定理适用的范围，整条轨道短阶时已有非零结式给 \(\log p\le d^2\log3\)。否则原点给同一个 \(4\le n\le d/2\) 的混合核，且 \(t^2-t+1\ne0\)。由 (1) 与 \(h\le n\) 得
\[
 \log p\le\max\left\{d^2\log3,\ 
                \frac7{32}d^3\log(d/2)+\frac3{16}d^3\log2\right\}.
\]
特别是 \(\ell_p\gg(\log p/\log\log p)^{1/3}\)。在 \(\sqrt Y<p\le Y\) 取 \(L=\lceil(\log Y)^{59/35+\eta}\rceil\)，原有 BFKS 短区间估计允许至多 \(O_\eta(1)\) 颗 \(\ell_p>L\) 的素数。其他候选整除原短阶支证书（对数为 \(O(L^4)\)）或某个 \(B_n,\ n\le L/2\)。据 (1)，它们的乘积对数为 \(O(L^4\log(2L))\)。以 \(\log Y/2\) 除，再按 \(Y=\exp(2^j)\) 的各段求和，可定义一个包含全部第一情形反例指数的集合，其至 \(x\) 的大小为
\[
               O_\varepsilon\bigl((\log x)^{201/35+\varepsilon}\bigr)
                  \quad(\varepsilon>0).
\]
指数 \(201/35=4(59/35)-1\)。这一估计容许无限多素数；它给出坏约化支撑，对被略去的特征零根约化后的重数没有要求。[最小非零费马商与低阶结式的轨道量词，§4](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md) · [BFKS，定理 3](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf#page=3)

例如在 \(n=4,5,6,8\) 以固定行序作无除法消元，(2) 的实际加权和为 \(1,1,3,2\)，对应 \(d_0=6,18,12,36\)。在 \(n=8\) 有一个二十二次因子，其普通矩阵已经满秩，而另一个一次因子恰需补两条混合行。复算在这些分母构造实际整结式并检验小素下的原矩阵。[四个分母的准确选行、结式与余秩](verify_first_case_corank_weighted_mixed_specialization.py)
