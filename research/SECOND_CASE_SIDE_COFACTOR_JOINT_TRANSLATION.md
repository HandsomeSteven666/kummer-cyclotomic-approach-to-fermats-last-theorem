# 第二情形侧余因子的联合平移与相邻不规则指标

[原侧反射判据](SECOND_CASE_COFACTOR_SPECTRA.md)使用非高 \(x,y\) 余因子支撑上的一条符号行。本页在同一素理想上同时使用两条符号行及确定的整数线性幂，得到更强的判据：若指数至多有 30 个不规则指标，则两个侧余因子的所有素理想都在三组根式扩张中分裂。没有使用 Vandiver，也没有把此结论推广到 \(z\) 余因子。

第二情形，\(p\ge2\,147\,483\,867,\ j=|J|,\ g=(p-1)/2\)。若 \(2j+1+j(j-1)/2\le0.97(g-1-j)\)，则两个侧余因子各有超过 \(0.967\log z\) 的对数重数在 \(K(\mu_{p^2},\sqrt[p]{C_F},\sqrt[p]{p})\) 完全分裂。[两个 Vandermonde 矩阵 (R65)–(R68)](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#two-vandermonde-blocks-for-triangles) · [有端点条件时的加强及中央线性和 (R69)–(R75)](FERMAT_REAL_NORM_ORBITS_AND_UNRESTRICTED_DESCENT.md#fewer-exceptional-weights-on-the-two-side-cofactors)。

## 1. 同一素理想上的两条符号行

设 \(p\ge5\) 为素数、\(x^p+y^p=z^p,\ p\mid z\) 为假想本原整数解。用 \(K=\mathbb Q(\zeta_p)\)、\(\beta_i=(x+\zeta_p^iy)/(1-\zeta_p^i)\)、\(\alpha_{A,i}=(A-\zeta_p^iz)/(A-z)\)（\(A=x,y\)）。沿用[原稿第 1 节](SECOND_CASE_COFACTOR_SPECTRA.md)的三组不分歧根式和谱限制。记 \(J=\{2\le k\le p-3:k\text{ 偶},\ p\mid\operatorname{num}(B_k)\}\)、\(S=J\cup(p-J)\)，三组模 \(p\) Artin 行在下标 \(0\) 补零后都属于 \(V_S=\operatorname{span}\{X^d:d\in S\}\)。基础为 Kummer 对偶、类域论及 [Herbrand 必要方向](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)；不假设各字符空间一维。

取 \(\ell\mid x,\ \ell\nmid y-z\)。则 \(\ell\ne p\)，\(\xi=y/z\bmod\ell\) 的阶恰为 \(p\)，故 \(\ell\) 在 \(K\) 完全分裂。选 \(\mathfrak q\) 使 \(\zeta_p\bmod\mathfrak q=\xi\)，记此处的符号为 \(\psi\)。在单位上，这是 \(\mathbb F_\ell^\times\) 的加法 \(p\) 次剩余符号；非单位用不分歧 Artin 符号，不在零剩余上取对数。

因 \(x-z\) 是带符号整数 \(p\) 次幂，\(\psi(z)=0\)。\(\beta_i/\bar\beta_i\) 约化为 \(-\xi^i\)，其权重一分量为零，故 \(\psi(\xi)=0\)，进而 \(\psi(y)=0\)。最后 \(y-z=(\xi-1)z\bmod\ell\) 也是非零 \(p\) 次幂，故 \(\psi(1-\xi)=0\)。这最后一步用到了同一三元组的第二个整数线性幂。

在非零下标令 \(E(i)=\psi(1-\xi^i)\)，补 \(E(0)=0\)。直接有 \(\psi(\beta_i)=-E(i)\)；又 \(\psi(-\xi^{-i})=0\)，故 \(E\) 为偶。取次数小于 \(p\) 的唯一插值，得到 \(E\in V_J\)、\(E(1)=0\)。对 \(i\ne0,1\)，\(\psi(\alpha_{y,i})=E(i-1)\)，因为分母是整数 \(p\) 次幂，分子的约化为 \(y(1-\xi^{i-1})\)。两条多项式次数至多 \(p-3\)，在 \(p-2\) 个点相等，因而恒等。这也确定特殊下标 \(1\) 的 Artin 值为 \(E(0)=0\)。第三组 \(\alpha_{x,i}\) 约化为 \(\xi^i\)，故其符号全零。合起来，
\[
 \boxed{(P_\beta,P_{\alpha_y},P_{\alpha_x})=(-E(X),E(X-1),0),
 \qquad E\in V_J,\quad E(X-1)\in V_S.} \tag{1}
\]
交换 \(x,y\) 得非高 \(y\) 余因子的同样结论，因为交换后 \(\beta_i\) 变成 \(-\beta_{-i}\)，不改变生成的根式扩张。其余共轭素理想由 Galois 协变处理。

## 2. 联合矩阵与相邻不规则指标

矩阵的列为 \(d\in J\)，行为 \(0\le j\le p-3,\ j\notin S\)，矩阵元 \(\binom dj\)（\(j>d\) 时为零）。因 \(d\) 偶，平移后的第 \(j\) 行只多一个公因子 \((-1)^j\)。第 0 行保留 \(E(1)=0\)。满列秩即迫使式 (1) 的三行全零，实圆分单位的符号也全零，因为其生成元的符号为 \(E(i)-E(1)\)。

若 \(E\ne0\)，最高次数为 \(m\)。平移后的 \(m-1\) 项为 \(-mE_m\ne0\)；\(m-2\) 项为 \(E_{m-2}+\binom m2 E_m\)。若 \(m-2\) 不在 \(J\)，则前一加项为零，后一加项非零，这与平移后同样不允许该偶次数矛盾。因此
\[
 \boxed{m,\ m-2,\ p+1-m\in J.} \tag{2}
\]
这比原侧反射只要求 \(m,p+1-m\in J\) 强。记 \(r=|J|\)。\(P(X)=E(X-1)\) 的项数 \(t\le2r\)，满足 \(P(2-X)=P(X)\)。用[原稿第 3 节](SECOND_CASE_COFACTOR_SPECTRA.md)的反射间隙界 \(m\le t(t+1)/2-1\)，得 \(m\le r(2r+1)-1\)。另有直接判据：若 \(1,\ldots,r-1\) 均不在 \(S\)，行 \(j=0,\ldots,r-1\) 的二项式多项式在互异的 \(d\) 处求值，构成可逆 Vandermonde 型矩阵。

形式谱 \(p=13,\ J=\{6,8,10\}\) 下，原侧反射空间维数为 1，联合核为零；\(p=29,\ J=\{6,8,\ldots,26\}\) 下，两者维数分别为 9、6。它们不是对应素数的实际不规则谱，只说明加强是严格的、又不能对任意形式谱推出满秩。

## 3. 至多 30 个不规则指标时侧支撑全部分裂

若 \(r\le30\)，式 (2) 中偶数 \(m\le1828\)。计算 \(\gcd(\operatorname{num}B_m,\operatorname{num}B_{m-2})\)，剔除小于 \(m+3\) 的素因子，只剩 \((p,m)=(587,92),(491,338)\)。互补指标为 \(496,154\)，其 Bernoulli 分子分别为 \(390\bmod587,\ 451\bmod491\)，均非零。随附程序按有理 Bernoulli 递推完整核对最大公因数，以模 \(p^2\) 有限幂和另外检验这两项 \(B_k\not\equiv0\bmod p\)。

所以对每个至多有 30 个不规则指标的素数，不限指数大小，任一非高侧余因子素理想都在三组根式和实圆分单位的合成 Kummer 扩张中分裂。有限算术只核验由统一首项界产生的固定 Bernoulli 清单，不是用有限指数扫描代替这条条件性全称命题。

## 4. 全局根理想上的后果

令 \(U_0,U_x,U_y\) 为 \(\beta,\alpha_x,\alpha_y\) 三个轨道生成的 Kummer 子空间，\(U=U_0+U_x+U_y\)，\(\partial[a]=[\mathfrak a]\) 为 \((a)=\mathfrak a^p\) 的根理想类。若联合矩阵满列秩，式 (1) 在真实支撑上给出
\[
 \langle\partial(U_x+U_y),U\rangle=0,\qquad
 \langle\partial U,U_x+U_y\rangle=0 .
\]
第一式使用 \(\alpha_y,\alpha_x\) 各自的根理想去掉有理主因子后仅由非高 \(x,y\) 余因子支持。第二式对侧支撑仍由式 (1) 得出；对 \(z\) 的余因子支撑，两组 \(\alpha\) 均约化为 1，符号本来就为零。不使用根理想 Artin 配对的抽象对称性。[Chung 等，第 3 节及推论 4.3](https://arxiv.org/pdf/1706.03336) 的相关对称性陈述以包含 \(\mu_{p^2}\) 为基础，不能直接用于 \(K\)。

这样，真实三组根式的相互 Artin 配对只可能剩下 \(U_0\) 对 \(U_0\)；该块仍受原 \(z\) 非高支撑的反射限制。即便整个配对为零，也只测试 \(U\) 生成的字符，并且只读出类群模 \(p\) 商，不能据此主化。下一步分别处理 \(z\) 支撑和高阶类群检测。完整证明尚未闭合，无新增已证明指数。

复算：python research/verify_second_case_side_translation.py。
