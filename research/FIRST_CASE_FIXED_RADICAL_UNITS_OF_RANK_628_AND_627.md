# 黄金与对角轨道强迫的 628 与 627 个固定单位方向

假设指数 \(p\) 有第一情形反例。黄金轨道取 \(\lambda=\phi=(1+\sqrt5)/2\)，对角轨道取 \(\lambda=2\)，都在指定的 \(p\) 进嵌入下给出原负坐标比。令 \(N=\operatorname{lcm}(1,\ldots,45)=9419588158802421600\)，在复数域选 \(r=\lambda^{1/N}>1\) 和 \(\zeta_N=e^{2\pi i/N}\)，置 \(E=\mathbf Q(\lambda,\mu_N,r)\)。对 \(1\le n\le45,\,0\le j<n\)，取固定整单位
\[
                b_{n,j}=1-\zeta_n^j\lambda^{1/n}.
\]
黄金、对角两支中，这些单位所生群的秩分别**恰为 628、627**。它们在 \(E\) 的每一颗 \(p\) 上素处都是局部 \(p\) 次幂。故对相应分支中所有充分大的指数，普通类群 \(\mathrm {Cl}(E(\mu_p))\) 分别有至少 628、627 维的初等 \(p\)-商，其类域在 \(p\) 上完全分裂。小得多的固定域 \(E_{43}=\mathbf Q(\lambda,\mu_{43},\lambda^{1/43})\) 已分别给出 43、42 维。

## 1. 对全部 45 个分母使用经典消失条件

Granville–Monagan 引理 7 将真实原三元组的全部负比纳入同一互补正交轨道；其定理 6(i) 给每个这样的 \(t\) 的 \((W_{46,t})\)。按该文定义，这表示实际分母 \(1\le n<46\)，即对 \(0\le j<n\) 全有
\[
 W_{j,n}(t)=\left[\frac{d^{p-2}}{dX^{p-2}}\frac{e^{jX}}{1-te^{nX}}\right]_{X=0}=0.
\]
同文定理 7 给此处 \(p>46\)，故 \(p\nmid N\)。对 \(y^n=t\) 使用有限几何分配
\[
 \frac1{1-ye^X}=\sum_{j=0}^{n-1}\frac{y^j e^{jX}}{1-te^{nX}} .
\]
左边的第 \(p-2\) 阶导数是 \(L_1(y)/(1-y^p)\)，可先按 \(p\) 项展开再作截断形式求导；此处 \(t\ne1\)，故 \(y^p\ne1\)。这样得到代数闭包中**每个** \(y^n=t\) 的 \(L_1(y)=0\)。[Granville–Monagan，印刷页 334、342、355，引理 7、\(W\) 的定义及定理 6–7](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=27)

黄金单位 \(\phi\) 在给定 \(p\) 进嵌入下模 \(p^2\) 是 Teichmüller 单位；其共轭 \(\phi'=-\phi^{-1}\) 同性质，且同样属于原轨道。对角的 2 由经典 Wieferich 条件给出。这里 \(E\) 在 \(p\) 不分歧，因为 \(p\nmid N\)、\(\lambda\) 为 \(p\) 单位，黄金基本域的判别式是 5。开阶数素于 \(p\) 的根后仍是模 \(p^2\) 的 Teichmüller 单位。由 \(L_1(y)=0\) 的两位提升公式，所有 \(b_{n,j}\) 在所有 \(p\) 处亦然。它们是整体整单位，因为均为代数整数且同层的乘积是 \(1-\lambda\)，它等于 \(-\phi^{-1}\) 或 \(-1\)。[黄金五位提升](FERMAT_SMALL_MULTIPLIERS_AND_THE_FOURTH_AND_FIFTH_ROOT_BOUNDS.md) · [任意不分歧剩余域中的两位展开，式 (7)](FIRST_CASE_MELLIN_INVERSION_AND_QUADRATIC_LUCAS_CONGRUENCES_FOR_THREE_ZERO_QUOTIENTS.md)

## 2. 复嵌入对数与精确关系

暂取顶层全部 \(b_j=1-r\zeta_N^j\)，不要求这些高分母单位有第一节的局部性质。置 \(g(j)=\log|1-r\zeta_N^j|\)。以 \(e^{-2\pi ikj/N}\) 作未归一化 Fourier 变换，则
\[
 \widehat g(0)=\log|1-\lambda|,\qquad
 \widehat g(k)=-\frac N2\sum_{m\ge1}\frac{r^{-m}}m
            \bigl(\mathbf1_{m\equiv k\ (N)}+\mathbf1_{m\equiv-k\ (N)}\bigr)<0
       \quad(0<k<N).                                                  \tag{1}
\]
这由 \(\log r+\Re\log(1-r^{-1}\zeta_N^{-j})\) 的绝对收敛级数得到。

**黄金支。** 令 \(F=\mathbf Q(\phi,\mu_N)\)，这是 \(\mathbf Q\) 的阿贝尔扩张。对每个素数 \(q\mid N\)，\(\phi\) 不在 \(\mathbf Q(\sqrt5)\) 中成为 \(q\) 次幂：若 \(1<u<\phi\) 是该实嵌入下的整单位，其迹在范数 \(+1\) 时严格介于 2 与 3，范数 \(-1\) 时严格介于 0 与 1，均不可能。\(X^q-\phi\) 因此在该二次域不可约；若一个根的次数 \(e<q\)，对其 \(q\) 次幂取范数并用 \((e,q)=1\) 即矛盾。对奇 \(q\)，正实根所生的实子域有非实共轭。对 \(q=2\)，\(\phi'<0\) 同样给非实共轭。因此这些根均不在阿贝尔扩张 \(F\)；由于 \(\mu_q\subset F\)，\(\phi\notin F^{\times q}\)。

所以 \(\phi\) 在 \(F^\times/F^{\times N}\) 中的阶恰为 \(N\)。若 \(\phi^{N/q}=z^N\)，则 \(\phi/z^q\in\mu_{N/q}\subset (\mu_N)^q\)，矛盾。Kummer 理论给 \(E/F\) 的群为全部平移 \(j\mapsto j+b\)。若 \(\prod b_j^{e_j}\) 为挠元，所有平移下取对数得 \(\sum e_jg(j+b)=0\)。由 (1)，连平凡频率也非零，故所有 \(e_j=0\)。

**对角支。** 此时 \(F=\mathbf Q(\mu_N)\) 内已经有 \(\sqrt2\)。每个 \(q\mid N/2\) 的正实根 \(2^{1/(2q)}\) 的整多项式 \(X^{2q}-2\) 是 Eisenstein 的，并有非实共轭，所以该根不属于 \(F\)。对 \(\sqrt2\) 应用同一阶数论证，得 \(E/F\) 的群恰为全部偶平移。取 \(\mathbf Q(\mu_N)\) 上把 \(\sqrt2\) 变号的自同构 \(\zeta_N\mapsto\zeta_N^a\)，它存在是因 \(\sqrt2=\zeta_8+\zeta_8^{-1}\) 且单位群可向模 8 满射。升到分裂域 \(E\) 后在指标上作用为 \(j\mapsto aj+b\)，其中 \(b\) 必奇；再合成偶平移，对同一 \(a\) 可得全部奇 \(b\)。

令 \(h=N/2\)。对偶平移的对数方程作长度 \(h\) 的 Fourier 变换；对于 \(0\le k<h\)，记 \(A=\widehat e(-k),B=\widehat e(-k-h)\)，得
\[
 A\widehat g(k)+B\widehat g(k+h)=0.
\]
对固定 \(a\) 的全部奇平移做同样变换，频率改编号为 \(l=a^{-1}k\bmod N\)，第二式约去公共非零相位后为
\[
 A\widehat g(l)-B\widehat g(l+h)=0.
\]
当 \(k\ne0\)，四个 \(\widehat g\) 都严格负，故两行独立。\(k=0\) 时 \(\widehat g(0)=\log|1-2|=0\)，而 \(\widehat g(h)<0\)，故仅留常向量。它确实是关系，因为 \(\prod b_j=-1\)。这样得到对角支顶层所有乘法关系模挠点的准确描述。

## 3. 只取实际有局部同余的单位

每个 \(b_{n,j}\) 恰为下标 \(i\equiv j\bmod n\) 的顶层 \(b_i\) 之积。对应指标向量的有理张成空间，在复数域分解为阶 \(d\mid n\) 的加法字符之和。于是把 \(n\le45\) 合并，出现的恰是全部阶 \(d\le45\) 的字符，每种频率只计一次。维数是 \(\sum_{d=1}^{45}\varphi(d)=628\)。第二节给出黄金支无关系，对角支恰扣除已包含的一维平凡频率。只取 \(n=43\) 时，此层的 43 个单位分别有秩 43、42，此结论也可由其在顶层的已有关系直接限制得到。[有限层指标秩与逐项复核](verify_fixed_radical_unit_spectrum.py)

这些子群在 \(\mathcal O_E^\times\) 的饱和商有界，因为单位群有限生成。因此除有限个 \(p\) 外，所给秩的独立元素也模 \(p\) 次幂独立。扩张到 \(E(\mu_p)\) 后仍独立，因为扩张次数素于 \(p\)，可用范数下推。第一节的模 \(p^2\) Teichmüller 性在不分歧整数环中使单位可开 \(p\) 次根：主单位部分的对数属于 \(p^2\mathcal O\)，可除以 \(p\) 再取指数。于是这些单位在 \(E(\mu_p)\) 上的 Kummer 扩张在 \(p\) 完全分裂，在其余有限处因是单位的驯次开根而不分歧。普通类域论给开头所述的初等商。\(\operatorname{Gal}(E(\mu_p)/E)\) 固定单位而按圆分特征作用于 \(\mu_p\)，故在该商上也按圆分特征作用。以上论证分别适用于 \(E\) 与 \(E_{43}\)，没有计算有限饱和例外素数表。

## 4. 最小非零费马商处的阶

置 \(R=628\) 或 627，取上述单位中固定的 \(R\) 个独立者。在任一 \(\mathfrak p\mid p\) 的剩余域，其约化生成的乘法群阶 \(\gg_E(\log p)^R\)。更具体地，令 \(D=[E:\mathbf Q]\)，\(f=f(\mathfrak p/p)\)。若 \(2^D3^{DRT}<p^{2f}\)，则指数各在 \([0,T]\) 的 \((T+1)^R\) 个乘积两两不同。否则比值 \(u\ne1\) 因两位 Teichmüller 性而使 \(p^{2f}\mid N_{E/\mathbf Q}(u-1)\)。各单位全部共轭的模至多为 3；作为单位时取倒数不改 Mahler 测度。逐嵌入估计给 \(|N(u-1)|\le2^D3^{DRT}\)，矛盾。

令 \(\ell_p\) 为最小非零有理费马商的底数。由于无条件上界 \(\ell_p\le (\log p)^{463/252+o(1)}\) 的指数严格小于 2，把刚才的论证单独用于任意两件独立单位，其共同的剩余群阶最终大于 \(\ell_p\)。有限域乘法群是循环群，故在所选 \(R\) 个独立单位中，至多一个满足 \(b^{\ell_p-1}=1\bmod\mathfrak p\)。这些 \(b\) 及 \(1-b\) 都具有两位 Teichmüller 性，给 \(L_1(b)=0\)。尚未证明它们具有原坐标比所满足的全部互补多对数配对，因此不能直接把它们代入需要该配对的最小费马商消元式。[Bourgain–Ford–Konyagin–Shparlinski，定理 1](https://ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf) · [最小费马商消元的假设](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md)
