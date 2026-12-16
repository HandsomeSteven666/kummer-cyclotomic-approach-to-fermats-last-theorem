# 秩五剩余谱的特征阶与实子域类数

设 \(p>2^{31}\)，且假设第二情形有本原反例，底层圆分类群的 \(p\) 秩为五。记 \(r_j=\dim\mathrm{Cl}(\mathbf Q(\zeta_p))^{(\omega^j)}/p\)。已知只允许三种谱。用 \(a_d=r_{1-d}, b_d=r_d\) 表示偶、奇权，第一种有 \(a_d=2,b_d=3\)，第二种有 \(a_d=2,b_d=2,b_{-d}=1\)，第三种有 \(a_d=a_{-d}=1,b_d=2,b_{-d}=1\)。表中未列的分量为零。[三种谱的枚举与 Bernoulli 分支条件，第 5 节](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

**命题【本稿推导】。** 令 \(f=\operatorname{ord}(\omega^d)\)，\(m=\operatorname{ord}(\omega^{1-d})\)。第一种谱要求 \(\varphi(f)\ge6\) 和 \(m\ge5\)。第二种谱要求 \(\varphi(f)\ge8\) 和 \(m\ge5\)。第三种谱要求 \(\varphi(f)\ge8\)。若 \(p\equiv1\bmod3\)，只剩第二种，此时 \(3\mid f\)，因而奇权精确阶至少为 \(24\)。

**负部。** 写 \(c_j=v_p|\mathrm{Cl}(K)\{p\}^{(\omega^j)}|\)，\(K=\mathbf Q(\zeta_p)\)。第一种谱有 \(c_d\ge3\)。第二、三种有 \(c_d+c_{-d}\ge4\)：前者至少为二，而后者的岩泽特征多项式每个不可约因子均至少二重，非平凡且底层 \(\gamma-1=0\) 专化有限，故其常数项被 \(p^2\) 整除。等价地，可使用两条分支的插值整除及连续性。\(d,-d\) 不同，因奇二次权的类群 \(p\) 部为零。[无杯积时的单奇权与底层专化](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

若 \(f<p-1\)，取阶 \(f\) 的复特征 \(\chi\)，考察 \(B_{1,\chi}=p^{-1}\sum_{a=1}^{p-1}a\chi(a)\) 的绝对范数。它在 \(p\) 的各个嵌入恰读全部同阶 \(c_j\)，每个复共轭的绝对值至多 \(\sqrt p\,H_{(p-1)/2}/2\)。这是离散 Fourier 变换与 Gauss 和的界，对两种费马情形共同适用。\(H_{(p-1)/2}<1+\log p<2p^{1/8}\)；末个不等式在 \(p=2^{31}\) 已严格成立，且 \(2x^{1/8}-1-\log x\) 在该点之后递增。故
\[
             \sum_{\operatorname{ord}(\omega^j)=f}c_j
                          <\tfrac58\varphi(f).
\]
分别代入 3 与 4 并用 \(\varphi(f)\) 对 \(f>2\) 为偶数，得到所称下界。若 \(f=p-1\)，由 \(\varphi(f)\ge\sqrt{f/2}\) 直接得到两界；该初等式逐素幂相乘即得，唯一可能小于一的因子 \(\varphi(\ell^a)^2/\ell^a\) 是 \(\ell^a=2\) 的 \(1/2\)。当 \(d\equiv1\bmod3,\ 3\mid(p-1)\)，\(f=(p-1)/\gcd(p-1,d)\) 是三的倍数，又因 \(\omega^d\) 是奇特征，\(f\) 为偶数。小于 24 的六的正倍数 \(6,12,18\) 均有 \(\varphi(f)<8\)。[逐精确阶的范数恒等式及界，第 1 节](FERMAT_FIRST_CASE_CHARACTER_ORDER_BOUNDS_AND_QUADRATIC_NORMS.md)

**实部。** 若 \(a_d=2\)，令 \(F=K^{\ker(\omega^{1-d})}\)，则 \(F\) 是 \(m\) 次实子域。扩张和范数的复合在不变类群上等于 \([K:F]\)，它素于 \(p\)，所以 \(p^2\mid h(F)\)。当 \(m\le4\) 可直接与此矛盾。次数一显然。其余次数中，非平凡导子均为 \(p\)，故 \(|\operatorname{disc}F|=p^{m-1}\)。Minkowski 定理给每个理想类一个整理想代表，其范数至多
\[
                         M=\frac{m!}{m^m}p^{(m-1)/2}.
\]
范数 \(n\) 的整理想数至多普通 \(m\) 重因子函数 \(\tau_m(n)\)，在每颗有理素分解其 Euler 因子即知。于是
\[
 h(F)\le\sum_{n\le M}\tau_m(n)\le M(1+\log M)^{m-1}.
\]
后一界来自固定前 \(m-1\) 个因子，对它们的倒数求和。对 \(2\le m\le4\)，粗取 \(M\le p^{3/2}\)，故 \(h(F)\le p^{3/2}(1+\tfrac32\log p)^3<p^2\)。最后严格不等式在 \(2^{31}\) 处成立，而 \(\sqrt x/(1+\tfrac32\log x)^3\) 此后递增。故 \(m\ge5\)。这些判据只对剩余特征的阶加以限制，更高阶的三种谱仍须独立处理。
