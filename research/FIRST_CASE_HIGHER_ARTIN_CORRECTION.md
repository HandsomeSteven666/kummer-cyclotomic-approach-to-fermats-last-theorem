# 第一情形的高阶 Artin 符号与圆分修正

令 \(p\) 为奇素数，\(K=\mathbb Q(\zeta_p)\)，\(A=\mathrm{Cl}(K)\{p\}\)，\(H/K\) 为 Hilbert \(p\) 类域。Artin 映射把 \(A\) 识别为 \(\operatorname{Gal}(H/K)\)。[支撑消元](FIRST_CASE_SUPPORT_PIVOT_COMPATIBILITY.md)能将指定根理想类送入 \(pA_m\)，但其中的 \(p\) 阶类仍可能非零。以下先证明底域元素的高次幂剩余检验对这部分的限制，再给出真正二阶 Artin 符号的修正公式。使用的标准基础为 [Kummer 对偶](https://www.jmilne.org/math/CourseNotes/ft.html)与 [Artin 互反、Chebotarev 定理](https://www.jmilne.org/math/CourseNotes/cft.html)。

## 1. 底域的高次幂检验

**命题。** 取任意 \(n\ge1\) 和有限集合 \(S\subset K^\times\)。令
\[
 L_n=\mathbb Q(\zeta_{p^n}),\qquad N=L_n(\sqrt[p^n]{a}:a\in S).
\]
则 \(H\cap N\) 的 Galois 群指数至多为 \(p\)，即
\[
 H\cap N\subseteq H^{pA}.
\]
若 \(S\) 含有生成 \(H^{pA}/K\) 的模 \(p\) Kummer 根式，等号成立。对任意 \(c\in pA\)，有正密度的 \(K\) 的一次素理想 \(\mathfrak q\) 同时满足：它在 \(N/K\) 中完全分裂，且它在 \(H/K\) 中的 Artin 元为 \(c\)。

**证明。** \(N/K\) 为 Galois 扩张，因为 \(a\in K\) 且 \(L_n\) 含全部所需单位根。写 \(G=\operatorname{Gal}(N/L_n)\)，用加法记号。若 \(n\ge2\)，取 \(\operatorname{Gal}(L_n/K)\) 中把 \(\zeta_{p^n}\) 送到其 \(1+p\) 次幂的生成元，并取它在 \(\operatorname{Gal}(N/K)\) 中的任一提升 \(\tau\)。每个根式的底数都在 \(K\) 中，Kummer 配对于是给
\[
 \tau g\tau^{-1}=(1+p)g\qquad(g\in G).
\]
例如写 \(g(a^{1/p^n})/a^{1/p^n}\in\mu_{p^n}\)，提升 \(\tau\) 对根的额外单位根因子在比值中抵消。因而交换子群包含 \(pG\)。商掉 \(pG\) 后，\(G/pG\) 在中心，整个商由它及 \(\tau\) 的像生成，故交换子群恰为 \(pG\)。

记 \(M=H\cap N\)。因 \(L_n/K\) 在 \(p\) 上完全分歧，而 \(M/K\) 不分歧，有 \(M\cap L_n=K\)。故限制映射 \(G\to\operatorname{Gal}(M/K)\) 满射。目标群交换，前述交换子关系使该映射杀掉 \(pG\)。\(n=1\) 时 \(G\) 本来就被 \(p\) 消去。因此 \(M\subseteq H^{pA}\)。若 \(S\) 包含所列根式，\(N\) 同时含其 \(p\) 次根，得反向包含。

给定 \(c\in pA\)，它在 \(M\) 上平凡，故 \((1,c)\) 来自 \(\operatorname{Gal}(NH/K)\) 的元素。此元素为中心元，因为它在 \(N\) 上平凡，而 \(H/K\) 交换。Chebotarev 定理给正密度素理想。舍去除掉底数分子、分母的有限例外，并舍去剩余次数至少二的素理想。后者中范数至多 \(X\) 的个数为 \(O_K(\sqrt X)\)，所以剩下一次素理想仍有相同正密度。证毕。

例如，可用 \(S\) 同时装入全部全局单位的有限生成系、指定圆分单位和任何有限组预先指定的底域伪单位。对命题中的 \(\mathfrak q\)，下方有理素数 \(\ell\) 满足 \(\ell\equiv1\bmod p^n\)，而每个底数在剩余域都是 \(p^n\) 次幂。即便取 \(0\ne c\in A[p]\cap pA\)，这些检验也全部消失。若还要求 \(\mathfrak q\) 的**完整**理想类恰为 \(c\)，在 Chebotarev 步骤中以完整 Hilbert 类域替换 \(H\)，指定 \(c\) 的素于 \(p\) 部分为零即可。因为 \(N/K\) 是 \(p\) 扩张，与 Hilbert 类域的交域仍为 \(M\)。

这些素理想没有被要求整除费马圆分因子。命题排除的是从底域幂剩余条件单独推出高阶 Artin 消失的普遍推理。费马支撑与生成元之间的额外等式仍可对高阶符号施加限制。

## 2. 不分歧二阶提升的充要条件

设 \(E_1=K(\sqrt[p]{\varepsilon})\) 为非平凡不分歧循环 \(p\) 次扩张。根式 \(\varepsilon\in K^\times\) 的各有限赋值均被 \(p\) 整除，实圆分单位是其中一种情形。令 \(L=L_2\)，取 \(\tau\in\operatorname{Gal}(L/K)\) 使 \(\tau(\zeta_{p^2})=\zeta_{p^2}^{1+p}\)。记 \(\lambda\) 为 \(K\) 的唯一 \(p\) 上素理想，\(\Lambda\) 为 \(L\) 的唯一 \(p\) 上素理想。由于 \(\lambda\) 主且 \(E_1/K\) 不分歧，它在 \(E_1\) 中完全分裂，故可固定 \(u\in K_\lambda^\times\) 使 \(u^p=\varepsilon\)。

**定理。** \(E_1\) 包含在 \(K\) 的某个不分歧循环 \(p^2\) 次扩张 \(E_2\) 中，当且仅当存在 \(\beta\in L^\times\) 满足
\[
 \begin{split}
 &v_{\mathfrak Q}(\beta)\equiv -v_{\mathfrak Q}(\varepsilon)/p\pmod p
 &&(\mathfrak Q\text{ 为 }L\text{ 的任意有限素理想}),\\
 &\tau(\beta)/\beta\equiv\varepsilon &&\pmod{L^{\times p}},\\
 &u\beta\in L_\Lambda^{\times p}. &&
 \end{split}\tag{1}
\]
此时可取 \(E_2L=L(\sqrt[p^2]{\varepsilon\beta^p})\)。更换 \(u\) 只乘以 \(\mu_p\subset L_\Lambda^{\times p}\)，所以第三条独立于选择。

**必要性。** \(E_2\cap L=K\)，且 \(E_2L/L\) 为循环 \(p^2\) 次扩张。Kummer 根式生成元 \(\alpha\) 可取为模 \(L^{\times p}\) 等于 \(\varepsilon\)，因为它生成的 \(p\) 次子扩张是 \(E_1L/L\)，调整生成元为与 \(p\) 互素的幂即可。写 \(\alpha=\varepsilon\beta^p\)。由于 \(E_2L/L\) 不分歧，根 \(\sqrt[p^2]{\alpha}\) 在每个局部扩张上的赋值是整数，故 \(v_{\mathfrak Q}(\alpha)\in p^2\mathbb Z\)，即第一条。

\(E_2L/K\) 交换，Kummer 配对在 \(\tau\) 下的值乘以 \(1+p\)，故 \(\tau(\alpha)\equiv\alpha^{1+p}\pmod{L^{\times p^2}}\)。将 \(\alpha=\varepsilon\beta^p\) 代入，得到 \((\tau\beta/\beta)^p\equiv\varepsilon^p\bmod L^{\times p^2}\)。取 \(p\) 次根的歧义为 \(\mu_p\)，它已在 \(L^{\times p}\) 中，故得到第二条。最后 \(\lambda\) 在 \(E_2/K\) 中完全分裂，故 \(\alpha=(u\beta)^p\) 在 \(L_\Lambda\) 中是 \(p^2\) 次幂。这等价于第三条，再次使用 \(\mu_p\subset L_\Lambda^{\times p}\)。

**充分性。** 设 \(\alpha=\varepsilon\beta^p\)，\(T=L(\sqrt[p^2]{\alpha})\)。因 \(E_1\cap L=K\)，\(\varepsilon\) 在 \(L\) 中仍非 \(p\) 次幂，所以 \(\alpha\) 的模 \(p^2\) 类恰有阶 \(p^2\)。第二条反推出 \(\tau\alpha\equiv\alpha^{1+p}\bmod L^{\times p^2}\)，因此 \(T/K\) 为 Galois 扩张，且对 \(\operatorname{Gal}(T/L)\) 的共轭作用平凡。这使 \(\operatorname{Gal}(T/K)\) 交换，因为它由中心子群和单个提升元生成。

第一条保证 \(\alpha\) 在各处的赋值为 \(p^2\) 的倍数，所以 \(T/L\) 在 \(p\) 以外不分歧：除去局部一致化参数的 \(p^2\) 次幂后，单位的 \(p^2\) 次根可在非分歧扩张中由剩余域及 Hensel 引理取得。第三条使 \(\Lambda\) 完全分裂。于是 \(T/K\) 在 \(\lambda\) 的分解群映到 \(\operatorname{Gal}(L/K)\) 上是同构。以该分解群的固定域为 \(E_2\)，限制 \(\operatorname{Gal}(T/L)\to\operatorname{Gal}(E_2/K)\) 为同构，且 \(E_2/K\) 处处不分歧。\(E_1\subset T\) 在 \(\lambda\) 完全分裂，所以该分解群固定 \(E_1\)，即 \(E_1\subset E_2\)。

**修正因子的自由度。** 若 \(\beta,\beta'\) 均满足 (1)，则 \(\gamma=\beta'/\beta\) 的模 \(p\) 类在 \(\tau\) 下不变、赋值均被 \(p\) 整除且在 \(\Lambda\) 处为局部 \(p\) 次幂。若它非平凡，\(L(\sqrt[p]{\gamma})/K\) 交换，且其 \(\lambda\) 分解群仍同构于 \(\operatorname{Gal}(L/K)\)。和充分性证明同样下降，得到 \(K\) 的不分歧循环 \(p\) 次扩张。因此 \([\gamma]\) 来自 \(K\) 的不分歧 Kummer 根式。反过来，将任何这样的根式乘进 \(\beta\) 都保持 (1)。在解存在时，这精确描述了其模 \(L^{\times p}\) 的自由度。

## 3. 实际支撑上的第二位

固定 \(\alpha=\varepsilon\beta^p\) 和 \(E_2\) 如上，本节取 \(\varepsilon\) 为实圆分单位。设 \(\mathfrak q\) 是假想第一情形的实际支撑素理想。既有 [支撑分裂条件](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md)给 \(\ell=N\mathfrak q\equiv1\bmod p^2\)，可取 \(\mathfrak Q\mid\mathfrak q\) 在 \(L\) 上。以固定的 \(\zeta_{p^2}\) 和 \(\zeta_p=\zeta_{p^2}^p\) 为坐标，定义 \(\operatorname{ind}_{p^r,\mathfrak Q}\) 为单位剩余的 \(p^r\) 次幂剩余符号的指数。对赋值为 \(p^r\) 倍数的根式先除去一致化参数的相应幂。此定义对局部 \(p^r\) 次幂类良定。

若 \(\operatorname{ind}_{p,\mathfrak q}(\varepsilon)=0\)，则第一位已消去。真正的二阶符号是
\[
 \frac{\operatorname{ind}_{p^2,\mathfrak Q}(\alpha)}{p}
 =
 \frac{\operatorname{ind}_{p^2,\mathfrak Q}(\varepsilon)}{p}
 +\operatorname{ind}_{p,\mathfrak Q}(\beta)\quad\text{于 }\mathbb F_p. \tag{2}
\]
两项商均指把 \(p\mathbb Z/p^2\mathbb Z\) 识别为 \(\mathbb F_p\)。等式来自 \(\alpha=\varepsilon\beta^p\)，且左边在所固定的生成元坐标下读出 \(\mathfrak q\) 在 \(E_2/K\) 中的第二位。左边与 \(\mathfrak Q\) 的选择无关，因为 \(E_2L/K\) 交换。右边第一项也无关，因为 \(\varepsilon\) 在底域，且 \(1+p\) 在 \(p\mathbb Z/p^2\mathbb Z\) 上作用平凡，故右边第二项同样无关。若第一级消去在整个支撑上成立，将 (2) 以根理想的素因子重数加权，得到根理想在 \(E_2\) 中的第二位。

第 1 节还给出对修正项的独立性检验。固定 \(E_2\) 及 \(\beta\)，把 \(\varepsilon\) 加入任意指定的有限底域测试集，取 \(n\ge2\)。因为 \(A\to\operatorname{Gal}(E_2/K)\) 满射，\(pA\) 的像遍历所有第二位。对每个第二位，有正密度的一次素理想通过全部底域测试，且 (2) 的右边第一项为零。因此右边修正项可以取任意值。这是对一般素理想的陈述。对实际费马支撑仍可尝试从因子恒等式导出抵消。

当相关分量 \(A_m\) 循环且恰为 \(p^2\) 阶，\(E_2\) 取该分量对应的类域。若根理想的 \(A_m[p]\) 投影已由局部累积量证实非零，则 (2) 的加权和也必须非零。故证明两项的加权和抵消就能排除**恰好二阶**的循环分量。若分量阶至少 \(p^3\)，其 \(p\) 阶元素已经在 \(p^2 A_m\) 内，需要更高阶检测。

式 (1) 的第二条也表明，\(\beta\) 的模 \(p\) 类不能由底域元素代表，因为 \(\varepsilon\) 在 \(L\) 中仍非 \(p\) 次幂。这与第 1 节的限制一致。当前缺口是利用实际费马支撑的等式控制式 (2) 中的修正项，或另行约束其加权和。这里未扩大已有两种情形的指数覆盖。

## 4. 三组支撑的交叉项

还可把公式接到[三组根理想的交叉配对](FIRST_CASE_SUPPORT_PIVOT_COMPATIBILITY.md)。沿用该处的 \(w_j,\mathfrak b_i\)，取偶字符 \(2\le k\le p-3\) 且 \(\Delta_k=1\)。设 \(w_j\) 在该字符上的不分歧根式类非零，并选具体代表
\[
 \varepsilon_j=\prod_{a\in\mathbb F_p^\times}\sigma_a(w_j)^{c_a},
 \qquad c_a\equiv (p-1)^{-1}a^{-k}\pmod p.
\]
其中 \(c_a\) 取整数，\(\sigma_a(\zeta_p)=\zeta_p^a\)。对 \(i\ne j\) 及 \(\mathfrak q\mid\mathfrak b_i\)，所有 \(\sigma_a(w_j)\) 都在该处为单位，并且要么统一约化为 \(1\)，要么分别约化为 \(\zeta_p^a\)。后者有 \(\sum_a a c_a=0\bmod p\)，因为 \(k\not\equiv1\bmod p-1\)。因此所选代表满足更强的 \(\varepsilon_j\equiv1\bmod\mathfrak q\)。

若此不分歧字符可提升至 \(p^2\)，取第 2 节的 \(\beta_j\)。因为在交叉支撑处 \(\varepsilon_j\) 为单位，(2) 的计算逐字适用，且底域项严格为零。故二阶交叉配对满足
\[
 \frac{\operatorname{ind}_{p^2,\mathfrak Q}(\varepsilon_j\beta_j^p)}{p}
 =\operatorname{ind}_{p,\mathfrak Q}(\beta_j),\qquad
 i\ne j,\ \mathfrak Q\mid\mathfrak q\mid\mathfrak b_i.
\]
这把上一轮的交叉消失精确地拆到二阶：底域部分仍消失，整个交叉项归结为圆分修正因子的模 \(p\) 符号。该公式没有假定 \(A_k=0\)。能否对这些修正符号证明逐支撑消失，或对它们的加权聚合证明正交，仍是开放环节。
