# 野素理想类的增广深度与有理数 \(p\) 的逐层提升

**定理【本稿推导】。** 设 \(p\) 为奇素数，\(k=\mathbf F_p,\ K=\mathbf Q(\zeta_p)\)。令 \(N/K\) 为有限初等阿贝尔扩张，假定 \(N/\mathbf Q\) 正规，只在唯一的 \(p\) 上素分歧，且该素在 \(N/K\) 全分歧。置 \(H=\mathrm{Gal}(N/K),\ R=k[H]\)，\(I\) 为增广理想，\(\Delta\) 为 \(\mathrm{Gal}(N/\mathbf Q)\) 的驯补群。设
\[
 C=\mathrm{Cl}(N)/p,\qquad w=[\mathfrak P]\in C,\qquad
 B=\mathrm{Cl}(\mathcal O_N[1/p])/p=C/kw ,
\]
其中 \(\mathfrak P\) 为 \(N\) 的野素。对每个 \(m\ge1\)，下列条件等价。

1. \(w\in I^m C\)。
2. \(C/I^m C\to B/I^m B\) 是同构。
3. \([p]\in H^1_S(K,\mu_p)\) 属于增广诱导的像
   \[
        H^1_S(K,(R/I^m)(1))\longrightarrow H^1_S(K,\mu_p).
   \]

更一般地，取任意 \(\Delta\) 稳定理想 \(J\subseteq I\)。将第三条的 \(I^m\) 换成 \(J\)，它等价于第一、二条以 \(J^\#\) 代替 \(I^m\)，其中 \(\#\) 由 \(h\mapsto h^{-1}\) 诱导。特别地，\(I^m\) 在反演下稳定。上述提升允许在 \(p\) 分歧。严格的局部条件出现在对偶中。定理不需假定费马反例。

## 1. 有理数 \(p\) 与当地非分歧字符

令 \(S\) 恰由野素与无穷处组成，并取无穷处 Tate 修正。写 \(T=R/J,\ W=T^\vee\) 带反变作用，\(j:k\to W\) 是增广的对偶，\(j(1)=\mathrm{aug}\)。在唯一野素 \(v\) 处，取非分歧模 \(p\) 字符 \(\mathrm{ur}\)，规范为算术 Frobenius 取值一。由紧支撑局部化序列，其边界 \(z=\partial_c(\mathrm{ur})\in H_c^2(K,k)^\Delta\) 与 \([p]\) 的对偶配对为 \(\pm v(p)=\pm(p-1)\ne0\)。这是非分歧局部字符与当地赋值的互反律配对。另一方面限制与核限制给
\[
 H^1_S(K,\mu_p)^\Delta=H^1_S(\mathbf Q,\mu_p)=k[p],
\]
因为 \(|\Delta|=p-1\) 且 \(\mathbf Q\) 的 \(S\)-伪单位模 \(p\) 由 \([p]\) 生成。Poitou–Tate 对偶与驯平均遂给 \(H_c^2(K,k)^\Delta=kz\)。故 \([p]\) 可由 \(T(1)\) 提升，当且仅当 \(j_*z\ne0\)。这里在平凡特征上取对偶，所用的核只可能是零或整条直线。[全局算术对偶及局部化](https://www.jmilne.org/math/Books/adt.html)

## 2. 普通类域给出的反向推导

由局部化正合性，\(j_*z=0\) 等价于存在全局一次类 \(f\in H^1_S(K,W)\)，其在 \(v\) 的限制等于 \(\mathrm{ur}\cdot\mathrm{aug}\)。在 \(G_N\) 上 \(W\) 作用平凡，限制后的 \(f\) 是同态。在野素处它不分歧，在其余有限素也不分歧，故经普通类域理论给 \(R\)-同态 \(\varphi:C\to W\)。剩余次数为一，故 \(\varphi(w)=\mathrm{aug}\)，其中 Artin 符号与 \(\mathrm{ur}\) 取同一 Frobenius 约定。

反过来，取 \(N\) 的普通初等 Hilbert \(p\) 类域 \(P\)。在 \(\mathrm{Gal}(P/K)\) 中，选定野素的惯性同构投到 \(H\)，所以得到半直积 \(C\rtimes H\)。给定满足 \(\varphi(w)=\mathrm{aug}\) 的 \(R\)-同态，公式 \(ch\mapsto\varphi(c)\) 给全局余循环。其在所选惯性截面为零；当地分解群与 \(C\) 的交由未分歧 Frobenius \(w\) 生成。因 \(N/K\) 是剩余次数一的全分歧扩张，该余循环的当地类恰为 \(\mathrm{ur}\cdot\mathrm{aug}\)。此论证也适用于 \(w=0\)，此时所需同态不存在。

最后，\(\operatorname{Hom}_R(C,W)\) 对应于 \(C/J^\# C\) 上的线性泛函 \(\ell\)，公式是
\[
                  \varphi(c)(r)=\ell(r^\#c).
\]
取 \(r=1\) 即得逆映射。因为 \(H\) 固定 \(w\)，有 \(\varphi(w)=\ell(w)\,\mathrm{aug}\)。故 \(j_*z=0\) 当且仅当 \(w\notin J^\#C\)。与第 1 节合并，得第三条。商映射的核是 \(kw\) 在 \(C/J^\#C\) 的像，给第二条；首次提升失败时，两个截断商的维数恰差一。

## 3. 两个可直接使用的层数

* 在秩六第二情形的第三权域 \(L=K(\eta_3^{1/p})\)，取 \(m=3\)。若 \(x=\log\sigma\)，则 \(I^3 C=x^3 C\)。故首权 \(-6\) 的三重障碍 \(c\) 消失当且仅当 \([p]\) 可由这一循环域的 \((R/I^3)(1)\) 全局提升。这给出理想类、增广商与提升三种等价检验。[第三权的野素与三重障碍](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md)
* 在秩六谱 B、C、D 的全圆分单位根式域 \(F_*\) 中，野素全分歧。已证的 \(w_*\in I^2 C\) 给出两层提升。若能将同一提升延至 \(m=\lceil(p-1)/3\rceil\)，定理给 \(w_*\in I^m C\)，所有普通费马商的终端 Frobenius 随之消失，因为增广理想在每个 Jacobi 表示上至少把像推进三个 \(\lambda\) 层，且 \(\lambda^{p-1}\) 杀死模 \(p\) 挠点。进一步以 \(d_0\) 记六个类群首权的最小正代表，充分层数可缩短为 \(\lceil(p-d_0)/3\rceil\)。单个商也可精确检验 \(\ell_s\otimes w_*=0\)，其中 \(\ell_s\) 是在有理尖点线取值一的平凡驯权泛函，张量取在 \(J_s[p]^*\otimes_R C\) 中。[缩短的层数与逐商判据，第 9 节](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md#9-全族域的等变同态加权层数与类秩下界) A 型有多颗野素，需在增广归属的右端使用惯性上取零的导出模；其每颗野素的普通理想类也已证在增广平方中。[多野素情形，第 2–4 节](FERMAT_SEVERAL_WILD_PRIMES_AND_THE_INERTIA_NORMALIZED_MODULE.md)在 B、C、D 型，所需的深层归属仍待证明。[全族域的野素与 Jacobi 作用，第 4–5 节](FERMAT_WILD_PRIME_IN_THE_THIRD_UNIT_FIELD_AND_THE_GENUS_QUOTIENT.md)
