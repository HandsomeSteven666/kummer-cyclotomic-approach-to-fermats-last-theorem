# 高坐标非线性余因子上的二阶差分与完全分裂

设 \(p\ge7\) 为素数，\(K=\mathbf Q(\zeta_p)\)，\(F=K^+\)，\(g=(p-1)/2\)。假定有本原非零整数 \(A^p+B^p=C^p,\ p\mid C\)。记
\[
 \kappa_i=(1-\zeta_p^i)(1-\zeta_p^{-i}),\qquad
 n_i=\frac{(A+B\zeta_p^i)(A+B\zeta_p^{-i})}{\kappa_i},
 \qquad i\in\mathbf F_p^\times/\{\pm1\}.
\]
令 \(\mathcal I\) 是 \([n_1]\in F^\times/F^{\times p}\) 的非零特征分量的下标集合。定理只使用实际出现的权。写 \(\theta_j=e_j[1-\zeta_p]\)，其中 \(e_j\) 是 \(\mathbf F_p[\operatorname{Gal}(K/\mathbf Q)]\) 的幂等元，以 \(\sigma_a(\zeta_p)=\zeta_p^a\) 约定特征为 \(a^j\)。

**定理【本稿推导】。** 若 \(\mathcal I\subseteq\{4,6,\ldots,p-3\}\)，且每个 \(j\in\mathcal I\) 都有 \(\theta_j=0\)，则对每颗 \(q\mid C,\ q\nmid p(A+B)\)，以及每个 \(\mathfrak q\mid q\) 的 \(K\) 素，有下列结论。

1. 每个 \(n_i\) 在 \(K_\mathfrak q\) 有 \(p\) 次根，包括在 \(\mathfrak q\) 有正赋值的那个标签。所有实际 \(e_j[n_1]\) 在此也有根。
2. \(q\equiv1\bmod p^2\)，且每个普通实圆分单位在 \(K_\mathfrak q\) 有 \(p\) 次根。因而 \(q\) 在 \(K(\zeta_{p^2},\sqrt[p]{\mathcal C^+})/\mathbf Q\) 完全分裂，\(\mathcal C^+\) 为实圆分单位群。

这涵盖秩八四单权的全部第二情形整数起点，对可见方向数没有要求。更一般地，若普通类群的正、负部模 \(p\) 秩相等，逐权反射的等号给出同样的谱假设。证明及适用范围见第 3 节。

旧稿已经在不规则指标数不超过十七时证明三个非线性余因子上的分裂及根理想的 Artin 正交；在两条非野坐标的线性支撑上使用过三个因子的乘积。本稿分别处理这三组因子的线性支撑，并在上述谱条件下去除指标数上界。[原来的支撑结论，第 4 节](SECOND_CASE_COFACTOR_SPECTRA.md) · [十七个指标的推广，第 5–6 节](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

## 1. 用同一个标记素写出所有共轭的值

由互素圆分因子分解及 \(p\mid C\)，整数 \(p(A+B)\)、\(A-C\)、\(B-C\) 各为带符号的 \(p\) 次幂。后两式用 \(p\nmid(A-C)(B-C)\) 与对应因子和余因子的互素性。第一式用 \(v_p(A^p+B^p)=1+v_p(A+B)\)，以及 \(p\) 外线性因子与非线性余因子互素。又
\[
 N_{F/\mathbf Q}(n_1)=\frac{C^p}{p(A+B)}\in\mathbf Q^{\times p}.
\]
在 \(K\) 中各 \(n_i\) 在 \(p\) 外有 \(p\) 倍赋值。这由各互素非线性因子的理想乘积为 \(p\) 次幂得到。各 \([n_i/n_j]\) 是实不分歧根式；由于 \(p\nmid g\) 且上述范数为幂，\([n_1]\) 也是，且无平凡权。[规范态理想分解及野处开根](SECOND_CASE_INVOLUTION_DESCENT.md) · [整数起点实根式的权](FERMAT_ROOT_DIFFERENCES_AND_SPLIT_SUPPORT.md)

取 \(q\mid C,\ q\nmid p(A+B)\)。在 \(\mathbf F_q^\times\) 中 \(-A/B\) 有阶 \(p\)，故 \(q\) 在 \(K\) 分裂。对任一 \(\mathfrak q\mid q\) 记 \(\xi=\zeta_p\bmod\mathfrak q\)，取 \(s\in\mathbf F_p^\times\) 使 \(-A/B=\xi^s\)。又 \(A-C,B-C\) 为有理 \(p\) 次幂，使 \(A,B\) 在此剩余域均为 \(p\) 次幂。因此 \(\xi^s\) 也为幂，等价于 \(q\equiv1\bmod p^2\)。

取任一非零剩余同态 \(\lambda:\mathbf F_q^\times\to\mathbf F_p\)。对在 \(\mathfrak q\) 赋值为 \(p\) 的倍数的元素，先除去相应的 \(q\) 的幂，再取单位剩余类并施 \(\lambda\)。这样得到的 \(\lambda\) 在这些元素的局部幂类上有定义；它为零当且仅当该元素在 \(K_\mathfrak q\) 可开 \(p\) 次根。下述多项式在 \(\mathbf F_p[X]\)，标签 \(i\) 属于 \(\mathbf F_p\)，其函数值是上述对 \(\mathbf F_q\) 的读数。

对 \(i\ne0\)，用唯一的次数至多 \(p-3\) 的偶多项式 \(f,P\) 表示
\[
                    f(i)=\lambda(\kappa_i),\qquad P(i)=\lambda(n_i).
\]
这是 \(\mathbf F_p^\times/\{\pm1\}\) 的特征基。由于 \(n_i=\sigma_i n_1,\ \kappa_i=\sigma_i\kappa_1\)，其 \(X^j\) 系数分别是相应 \(e_j[\kappa_1], e_j[n_1]\) 的局部值（按 \(f,P\) 顺序）。特别地 \(\operatorname{supp}P\subseteq\mathcal I\)，而 \([X^j]f=0\) 对 \(j\in\mathcal I\) 成立，因为 \(e_j[\kappa_1]=2\theta_j\)。这里从同一处读取不同共轭，不曾假定一颗上素固定所有伽罗瓦自同构。

在 \(i\ne0,\pm s\) 时，分子和分母均为 \(\mathfrak q\) 单位。约化 \(n_i\) 得 \(B^2\xi^s(\kappa_i-\kappa_s)/\kappa_i\)，且 \((\kappa_i-\kappa_s)^2=\kappa_{i+s}\kappa_{i-s}\)。利用 \(\lambda(B)=\lambda(\xi)=0\)，得
\[
           2P(i)=f(i+s)+f(i-s)-2f(i) .                        \tag{1}
\]
还可从整数点补入 \(i=0\)。因 \(p(A+B)\) 及 \(B\) 当地均为幂，且 \(A+B\equiv B(1-\xi^s)\)，得 \(f(s)=-2\lambda(p)\)。又 \(\prod_{i/\pm}\kappa_i=p\)，对特征基求和给 \(\lambda(p)=g f(0)\)，而 \(-2g=1\) 在 \(\mathbf F_p\) 成立。因此 \(f(s)=f(0)\)，且 \(P(0)=0\)。式 (1) 已有 \(p-2\) 个不同取值，两端次数均至多 \(p-3\)，故它是多项式恒等式。缺失标签处的单位部分没有充作输入。

## 2. 差分怎样消去一串相邻的权

若 \(f\) 非常数，取其偶次数 \(n\ge2\)。二阶差分的次数恰是 \(n-2\)，因为其首项系数为 \(n(n-1)s^2[X^n]f\ne0\)。故 \(n-2\in\mathcal I\)，已经排除 \(n=2,4\)。从 \(n-2\) 起向下取步长二的最大连续段 \(n-2,n-4,\ldots,j\in\mathcal I\)。有 \(j\ge4,\ j-2\notin\mathcal I\)，而 \(f\) 在这整段上的系数都为零。比较 (1) 中 \(X^{j-2}\) 的系数。左边是零，右边只有 \(X^n\) 可以贡献，给
\[
                2\binom{n}{j-2}s^{\,n-j+2}[X^n]f\ne0,
\]
因 \(0\le j-2<n<p\)。矛盾。因此 \(f\) 恒定且 \(P=0\)。这同时处理没有相邻权、连续若干权及 \(\mathcal I\) 为空的情况。

由 \(P=0\) 的全部系数得到定理第一项。由 \(f(i)-f(1)=0\)，所有 \(\kappa_i/\kappa_1\) 的剩余符号为零。它们是标准实圆分单位 \(\zeta_p^{(1-i)/2}(1-\zeta_p^i)/(1-\zeta_p)\) 的平方。这些单位与 \(-1\) 生成普通实圆分单位群，因 \(p\) 奇，第二项得证。证明只给 \(f\) 为常数，允许 \(\lambda(\kappa_1)\ne0\)。有关第二情形圆分余因子处的经典剩余符号问题可比较 Quême 的手稿，其列出的圆分单位用 \(1+\zeta_p^i\) 定义。[Quême，所研究的符号及假设](https://arxiv.org/abs/1304.6179)

## 3. 普通类群实部饱和，及单线时所有坐标素的限制

设 \(r_j=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)^{(j)}\)。若普通类群的正、负部模 \(p\) 的总秩相等，则反射不等式 \(r_j\le r_{1-j}\) 在每个偶权上取等。实际非零不分歧实根式权 \(j\) 必有 \(r_{1-j}>0\)。故 \(r_j>0\)，逐字符圆分单位指数公式给 \(\theta_j=0\)。权 \(0,2\) 不出现，分别由范数幂性以及 Herbrand 定理和 \(B_2=1/6\) 得到。这里的插值也容许权 \(p-3\)。这证明本定理对正负秩相等的所有整数第二情形点有效。[逐字符单位指数](https://aif.centre-mersenne.org/articles/10.5802/aif.1299/) · [Kurihara，推论 3.8](https://www.numdam.org/item/CM_1992__81_2_223_0.pdf#page=9) · [实根式的反射与 Artin 对偶](SECOND_CASE_TWO_SIMPLE_RADICAL_WEIGHTS_AND_CIRCULAR_CUP_DETECTION.md)

在普通秩八四单权、实际整数比值已压到一条线 \(E=\mathbf F_p[\epsilon]\) 的情形，\([n_1]=c[\epsilon]\)。此处 \(c\) 和有理坐标方程中的 \(c\) 相同，因为 \(p(A+B)\) 是有理 \(p\) 次幂。若 \(c\ne0\)，定理使每颗 \(q\mid C,\ q\nmid p(A+B)\) 的全部上素在 \(K(\sqrt[p]{\epsilon})/K\) 分裂。其余坐标素也均如此：非野的 \(q\mid AB(A+B)\) 已由低阶坐标比判据处理，唯一野素在这个不分歧扩张中因主理想而分裂。合起来，**每颗 \(q\mid ABC\) 的所有 \(K\) 上素都分裂**。因此，只要原点的任一坐标素在该线有非零 Artin 值，就迫使 \(c=0\)，给整数初态的全部原域根及严格后继。未证明每个整数点都必有这样的素，且上述标记依赖原整数点。[低阶坐标比及固定小素](SECOND_CASE_SPLITTING_AT_THE_SMALL_ORDER_COORDINATE_RATIOS.md) · [整数单线方程与严格后继](SECOND_CASE_FIVE_VIRTUAL_UNIT_READINGS_ON_ONE_UNDETECTED_LINE.md)

## 4. 另外两条整数边与三组根式的共同分裂域

沿用定理的假设，只限制平衡边 \([n_1]\) 的实际谱。分别令 \(D=A,B\)，定义另外两组实根式
\[
 m_i(D)=\frac{(D-\zeta_p^i C)(D-\zeta_p^{-i}C)}{(D-C)^2}
       =1+\frac{DC}{(D-C)^2}\kappa_i .
\]
这些类在 \(p\) 外有 \(p\) 倍赋值。在野处，\(p\mid C\) 给 \(m_i(D)\in 1+\kappa_1^{g+1}\mathcal O_{F_\kappa}\)，该主单位群在实完成中可开 \(p\) 次根。故三组根式都给 \(K\) 的普通不分歧 Kummer 扩张。记它们的合成为
\[
 T=K\bigl(\sqrt[p]{n_i},\sqrt[p]{m_i(A)},\sqrt[p]{m_i(B)}:\ i\in\mathbf F_p^\times/\{\pm1\}\bigr).
\]
则**每颗 \(\ell\mid ABC\) 的全部 \(K\) 上素均在 \(T/K\) 完全分裂**。此外每颗 \(\ell\mid AB\) 的全部 \(K\) 上素在 \(K(\sqrt[p]{p},\sqrt[p]{\mathcal C^+})/K\) 分裂。若 \(\ell\mid A,\ \ell\nmid B-C\)，或 \(\ell\mid B,\ \ell\nmid A-C\)，还有 \(\ell\equiv1\bmod p^2\)。

先取 \(\ell\mid A\) 和任一 \(\mathfrak l\mid\ell\)。即使 \(\ell\) 在 \(K/\mathbf Q\) 未全裂，也可在其剩余域 \(\mathbf F_{\ell^f}\) 取非零 \(p\) 次剩余符号 \(\lambda\)，对 \(p\) 倍赋值先去除均匀元的相应次幂。仍写 \(f(i)=\lambda(\kappa_i),\,P(i)=\lambda(n_i)\)。此处 \(n_i\equiv B^2/\kappa_i\)，所以 \(P(i)=2\lambda(B)-f(i)\) 对全部非零标签恒成立。\(P\) 的支撑在 \(\mathcal I\)，\(f\) 在 \(\mathcal I\) 的系数为零，故 \(P=0\)，且 \(f=f_0=2\lambda(B)\) 为常数。此论证没有对 \(m_i(D)\) 的特征作任何假设。

这里 \(\lambda(C)=0\)，来自 \(A-C\) 为带符号的整数 \(p\) 次幂。又 \(p(A+B)\) 为幂，故 \(\lambda(p)=-\lambda(B)\)。若 \(\ell\mid B-C\)，则 \(B\equiv C\)，故 \(f_0=\lambda(p)=0\)。此时 \(m_i(B)\) 的分子模 \(\mathfrak l\) 为 \(C^2\kappa_i\)，分母本身是有理 \(p\) 次幂，虽有正赋值仍可在幂类中去掉，故 \(\lambda(m_i(B))=0\)。

若 \(\ell\nmid B-C\)，则 \(B/C=\xi^s\) 在剩余域中有阶 \(p\)，其中 \(\xi=\zeta_p\bmod\mathfrak l,\ s\ne0\)。于是 \(\lambda(B)=s\lambda(\xi)\)。由 \(B-C\) 与 \(C\) 均在当地为幂，\(\lambda(1-\xi^s)=0\)，而 \(\kappa_s=-(1-\xi^s)^2/\xi^s\) 给 \(f_0=-s\lambda(\xi)\)。和 \(f_0=2s\lambda(\xi)\) 合用，得到 \(\lambda(\xi)=\lambda(B)=\lambda(p)=f_0=0\)。该素数在 \(K\) 已全裂，故 \(\ell\equiv1\bmod p^2\)。这时除去 \(i=\pm s\) 表示的一个标签，有 \(m_i(B)\equiv1-\kappa_i/\kappa_s\)，从 \((\kappa_s-\kappa_i)^2=\kappa_{s+i}\kappa_{s-i}\) 得全部这些局部幂类为零。缺失的一个由
\[
                  \prod_i m_i(B)=-\left(\frac{A}{B-C}\right)^p
\]
也为零。在上述两个分支，另外一组 \(m_i(A)\equiv1\)；交换 \(A,B\) 处理全部 \(\ell\mid B\)。\(f_0=0\) 已给每个实圆分单位在所有这些素处有根。

再取非野 \(\ell\mid C\)。有 \(m_i(A),m_i(B)\equiv1\)。若 \(\ell\nmid A+B\)，第 1–2 节给 \(\lambda(n_i)=0\)；若 \(\ell\mid A+B\)，则 \(n_i=(A+B)^2/\kappa_i-AB\equiv-AB\)，而 \(A,B\) 由 \(A-C,B-C\) 在这里均为幂。在唯一野素，三组类在实完成本来均可开根。至此证明 \(T\) 在全部指定支撑上分裂。未要求各边生成独立的子扩张，也不要求任意局部根能拼成一个全局根。

特别地，单线情形中若其余单位测试全零且 \(c\ne0\)，则未检出线所定的 \(L\) 包含于 \(T\)。若某颗坐标素不在 \(L/K\) 分裂，即可推出 \(c=0\)，为平衡边的整数初态取得全部原域根。这个条件目前需要整数三元组以外的输入才能保证。若已知 \(c=0\)，本节及前两节的结论对任意指数适用，因为这时 \(\mathcal I\) 为空，证明不使用类秩。

## 5. 三组复圆分因子与根理想的 Artin 值

事实上，第 4 节的共同分裂还可提升至三个**完整的复因子轨道**
\[
 \beta_i=\frac{A+\zeta_p^i B}{1-\zeta_p^i},\qquad
 \alpha_i(D)=\frac{D-\zeta_p^i C}{D-C}\quad(D=A,B),
 \qquad i=1,\ldots,p-1 .
\]
令 \(W\subset K^\times/K^{\times p}\) 是三组全部幂类的线性张成，\(T_{\rm all}=K(\sqrt[p]{W})\)。在第 1 节的谱假设下，\(T_{\rm all}/K\) 为普通不分歧扩张，且 \(pABC\) 上所有素都完全分裂。

各复因子在 \(p\) 外为伪单位。先说明野处。单位 \(A-C\) 与 \(-(B-C)\) 都是有理整数的 \(p\) 次幂，模 \(p\) 相等，因此模 \(p^2\) 相等。又 \(v_p(A+B)=p v_p(C)-1\ge2\)，遂得 \(p^2\mid C\)。于是 \(\alpha_i(D)\) 在 \(K_\lambda\) 可开根，因为它与一的差至少在 \(\lambda^{2(p-1)+1}\)；在这个深度可用 Hensel 引理或主单位对数。又 \(-B\) 与带符号 \(p\) 次幂 \(-(B-C)\) 的商在 \(1+p^2\mathbf Z_p\)；\(\beta_i=-B+(A+B)/(1-\zeta_p^i)\) 也与 \(-B\) 相差足够深，所以每个 \(\beta_i\) 在野处有根。

对 \(\ell\mid A\) 的任一上素，已经知道 \(B,C,p,\kappa_i\) 的全部 \(\lambda\) 读数为零。补充证明 \(\lambda(\xi)=0\) 时可同时处理原始支与线性支：当地 \(\alpha_i(A)\) 的约化是 \(\xi^i\)，而全局不分歧根式空间的权一分量为零。确实，Kummer 对偶把它配到普通类群的平凡特征，后者由素于 \(p\) 的向 \(\mathbf Q\) 的范数消去。作用 \(e_1\) 后取当地值便得 \(\lambda(\xi)=0\)。故所有 \(1-\xi^i\) 均有零读数，因 \(\kappa_i=-(1-\xi^i)^2/\xi^i\)。这还给对每个 \(\ell\mid AB\) 的同余 \(p^2\mid \ell^{\operatorname{ord}_p(\ell)}-1\)，包括在 \(K/\mathbf Q\) 未全裂的素数。[三组复因子与全局权一消失](SECOND_CASE_SMALL_PRIME_EVEN_SEED.md)

于是 \(\beta_i,\alpha_i(A)\) 在各 \(\ell\mid A\) 上均可开根。若 \(\ell\mid B-C\)，\(\alpha_i(B)\) 的分子约为 \(C(1-\xi^i)\)，分母 \(B-C\) 是整幂。若 \(\ell\nmid B-C\)，取上节的 \(s\)，则 \(i\ne s\) 时 \(\alpha_i(B)\) 的分子约为 \(C\xi^s(1-\xi^{i-s})\)。唯一缺失项由 \(\prod_{i=1}^{p-1}\alpha_i(B)=-(A/(B-C))^p\) 也可开根。对 \(\ell\mid B\) 对称。

对非野 \(\ell\mid C\)，两组 \(\alpha_i\) 约为一。若 \(\ell\mid A+B\)，则 \(\beta_i\equiv-B\) 有根；若 \(\ell\nmid A+B\)，有 \(\lambda(\xi)=0,\ f(i)=f_0\)，故 \(\lambda(1-\xi^j)=f_0/2\) 对 \(j\ne0\) 为常数。用 \(\beta_i\equiv B(\xi^i-\xi^s)/(1-\xi^i)\) 得 \(i\ne s\) 时其读数为零；余项由 \(\prod_i\beta_i=C^p/(p(A+B))\in\mathbf Q^{\times p}\) 处理。这证明 \(T_{\rm all}\) 的断言。

这特别给出一个整体配对限制。对 \(v\in W\) 取其代表为这些因子的整幂乘积，写 \((v)=\mathfrak a_v^p\)。每个 \(\mathfrak a_v\) 仅支撑在 \(pABC\) 上，因 \(A+B,A-C,B-C\) 的素支撑也在此集合内。由上面的逐素分裂，对每个 \(w\in W\) 均有
\[
                      \chi_w([\mathfrak a_v])=0 .
\]
特别地，若某奇权 \(j\) 的类群分量阶恰为 \(p\)，则 \(W\) 不可能同时含有权 \(j\) 和 \(1-j\) 的非零类。非零奇根式给同权非零根理想类，因为奇单位模 \(p\) 只可能是权一的根单位，且全局不分歧根式没有权一；阶恰为 \(p\) 使其在模 \(p\) 类群仍非零。权 \(1-j\) 的一个非零根式本应在这个一维分量上给非零 Artin 评价，矛盾。对于阶被 \(p^2\) 整除的循环分量，此处的阶 \(p\) 理想类在模 \(p\) 后可以消失。

这里的 \(W\) 由三边的具体复因子生成。费马曲线商的六个独立方向另由有理雅可比点在逐层同源中的连接类产生，已证它们在良素不分歧。若要把对所有坐标素的分裂结论用于这六个方向，还须证明相应字符属于上述三个轨道的张成，或直接求各坐标素的 Frobenius 值。当前的 Artin 等式只把有指定因子来源的 \(v,w\) 配在一起。[六个几何方向的来源与普通类群分次，第 1、3 节](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)
