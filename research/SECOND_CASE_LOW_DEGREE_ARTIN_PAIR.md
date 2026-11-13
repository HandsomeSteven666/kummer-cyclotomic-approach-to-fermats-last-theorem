# 用低次 Artin 表示检测偶不分歧根式

设 \(p\ge5\)，\(K=\mathbb Q(\zeta_p)\)。取一个非零偶不分歧根式特征向量 \([u]\)，令 \(L=K(\sqrt[p]{u})\)。记 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\)，\(N=\operatorname{Gal}(L/K)\simeq C_p\)，\(U\le\Delta\) 为 \(\Delta\) 在 \(N\) 上的作用核。\(U\) 的阶为奇数。此前的条件小检测界利用了 \(K^U\) 的次数 \(a=[\Delta:U]\)。本页在固定 \(a\) 时给出无条件的多项式检测界。域和判别式的构造沿用[作用核商域](SECOND_CASE_ACTION_KERNEL_DETECTION.md#1-取商判别式及准确的素数测试)。

## 1. 同时指定作用核的子群

固定 \(V\le U\)，写 \(b=[\Delta:V]\)。对任意 \(\varepsilon>0\)，存在有理素数 \(\ell\ne p\)，满足
\[
 \ell\bmod p\in V,\qquad \ell\ll_{b,\varepsilon} p^{(b-1)/2+\varepsilon}, \tag{1}
\]
且 \(\ell\) 上的素理想检测 \([u]\)。常数对同一 \(b\) 的所有 \(p\) 和特征线统一。特别地，取 \(V=U\) 就给出固定实际作用阶 \(a\) 的界。

证明。\(p\) 上的主素理想在 \(L/K\) 分裂，故绝对分解群给出 \(G_{L/\mathbb Q}=N\rtimes\Delta\) 的补群。以该补群中 \(V\) 的像取固定域 \(B_V\)，并令 \(E_V=K^V\)。因为 \(V\) 在 \(N\) 上平凡，\(B_V/\mathbb Q\) 的群为 \(G=N\rtimes H\)，\(H=\Delta/V\)。\(B_V/E_V\) 是不分歧循环 \(p\) 次扩张。\(E_V/\mathbb Q\) 只在 \(p\) 分歧，并在该处全驯分歧，因此绝对判别式为 \(p^{b-1}\)。

取 \(N\) 的一个非平凡复一维字符 \(\vartheta\)，构造两条维数均为 \(b\) 的表示
\[
 \Psi_+=\operatorname{Ind}_{N}^{G}\mathbf1,
 \qquad \Psi_-=\operatorname{Ind}_{N}^{G}\vartheta.
\]
由于 \(N\) 正规，两者在 \(G\setminus N\) 上都为零，在单位元上同为 \(b\)。其差只支撑在 \(N\setminus\{1\}\)，这个集合是一整个有理共轭类。每个非单位平移处，\(\Psi_-\) 的值是 \(b\) 个非平凡 \(p\) 次根的和，实部严格小于 \(b\)，所以这两条字符在每个这样的平移处确实不同。由 Artin 归纳，\(L(s,\Psi_+)=\zeta_{E_V}(s)\)，只有一个简单极点。\(L(s,\Psi_-)=L_{E_V}(s,\vartheta)\) 是非平凡不分歧 Hecke \(L\) 函数，全纯。两者的有限导子同为 \(p^{b-1}\)。因此可把这两个维数为 \(b\) 的表示代入循环型论文的定理 4.1。该定理的常数取决于表示维数而非 \(|G|=pb\)，这对变化的 \(p\) 是关键。见 [Cho–Lemke Oliver–Zaman，定理 4.1 及其证明](https://arxiv.org/html/2512.24963v1#S4)。

固定 \(b\) 时，Brauer–Siegel 给 \(\operatorname{Res}_{s=1}\zeta_{E_V}(s)\gg_{b,\eta}p^{-\eta}\) 对任意 \(\eta>0\) 成立。代入定理 4.1，再把其参数和 \(\eta\) 选得足够小，得到 (1) 的范数界。该证明筛去分歧素数时，在此族只需删去 \(p\) 一颗。所得有理素数的 Frobenius 是非平凡平移，故在 \(E_V\) 完全分裂。向 \(K\) 提升只把这个 Artin 元乘以剩余次数 \(f\mid|V|\)，而 \(p\nmid f\)，所以检测仍非零。

上述留数也可用近期的 Dirichlet 无零点结果换成对数下界。\(\zeta_{E_V}\) 除 \(\zeta\) 外的 \(b-1\) 个因子都是导子为 \(p\) 的 Dirichlet \(L\) 函数。对每个非主特征 \(\chi\)，在以 2 为中心、半径 \(17/16\) 的圆盘上取 \(\log L(s,\chi)\)，用 Euler 乘积固定 \(s=2\) 的值。周期和分部求和在该圆盘上给出 \(\log|L(s,\chi)|=O(\log p)\) 的上界。Borel–Carathéodory 和 Cauchy 估计给 \(|(\log L)'|\ll\log p\) 于实区间 \([1,1+1/\log p]\)。在区间右端，Euler 乘积给 \(|L(\sigma,\chi)|\ge\zeta(2\sigma)/\zeta(\sigma)\gg 1/\log p\)。沿区间积分即可得到同量级的 \(|L(1,\chi)|\) 下界。因此留数 \(\gg_b(\log p)^{-(b-1)}\)。此段只用 Dirichlet 无零点半平面，并不需要相对 Hecke 函数在该半平面无零点。见 [Dirichlet \(7/8\) 无零点定理及其形式化范围](https://github.com/openai/math/blob/main/lean/docs/003.md)。

当 \(V=U\) 时，[忠实作用子域的理想类论证](SECOND_CASE_SUBFIELD_RAY_AND_IDEAL.md#5-忠实作用子域中的显式检测上界)用 Minkowski 界得到带显式常数的 \(p^{(b-1)/2}\) 上界。这里的解析定理仍可用于一般的 \(V\le U\)。

## 2. 导子下界和下降窗口

对忠实作用的 \(C_p\rtimes C_a\)，在定理 4.1 的这类字符对中，有限导子 \(p^{a-1}\) 已经最小。事实上，任取差支撑在非平凡平移、且满足两个极点条件的字符对。将其差限制到补群 \(C_a\) 后为零。每个非线性不可约字符来自对 \(C_p\) 的非平凡字符作诱导，限制到补群都是正规表示。线性字符则分别限制为 \(C_a\) 的一次字符。设两表示中非线性不可约字符的总重数之差为 \(m\)。由补群的平凡字符重数以及极点条件得 \(m+1=0\)。再比较补群的其他一次字符，得到每条膨胀的一次字符在 \(\Psi_+\) 中都比 \(\Psi_-\) 多一次。因此正侧至少含完整的补群正规表示，其导子至少为 \(p^{a-1}\)。负侧也至少含一个非线性诱导字符。

取 \(V=1\) 会强制 \(\ell\equiv1\bmod p\)，但此时 (1) 的导子参数变成 \(b=p-1\)，而定理的常数也随 \(b\) 变动。取 \(V=U\) 可保持小维数，所得素数的剩余次数却只知整除 \(|U|\)。它仍需逐颗通过起点和保持判据。特别是三次剩余域目前的通用代数窗口低于 \(p\)，而固定作用阶为 4 时，(1) 给的是 \(p^{3/2+\varepsilon}\) 量级上界，也没有指定剩余次数为 3。去掉模 \(p^2\) 限制减少了一个选择条件，完全分裂与大小窗口仍须同时满足。见[奇次剩余域的压缩判据](SECOND_CASE_FROBENIUS_COMPRESSED_DESCENT.md#3-三次剩余域的范围)及[完全分裂的统一窗口](SECOND_CASE_SPLIT_WITHOUT_MOD_P_SQUARED.md#2-不加模-p2-排除的统一窗口)。
