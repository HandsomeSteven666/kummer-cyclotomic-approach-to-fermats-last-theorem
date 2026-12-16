# 用固定圆分单位读取 \(c\) 支撑上的中心值

原 \(c\) 非高支撑的待证量可以改用只由 \(p\) 决定的圆分单位读取。对权重一的全局开根应用主元 \(c\) 的互反后，高余因子 \(n/p^h\) 的两个贡献精确相消。所得固定单位在原指定支撑逐素可开一次根，整个根理想上的二阶剩余值在 \(h=3\) 时非零。下文还将该理想保重数地转移到一个固定次数 \(p\) 的根域。

## 1. 权重一主元及其圆分余单位

沿用假想本原非零整数解 \(a^p+b^p+c^p=0\)，\(p\ge5\)，\(h=v_p(c)\ge3\)。令 \(K=\mathbb Q(\zeta)\)、\(\zeta=\zeta_p\)、\(\lambda_j=1-\zeta^j\)、\(\lambda=\lambda_1\)、\(e=p-1\)，并取
\[
  m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b),\qquad
  n_0=n/p^h,\qquad -c=nR .
\]
定义 \(\beta_j=(a+\zeta^j b)/\lambda_j\)，\(I_c^p=(\beta_1)\)。\(NI_c=R\)，\((n,R)=1\)。对每个 \(\ell\mid R\) 在 \(I_c\) 里取 \(\zeta\equiv-a/b\) 的指定素 \(\mathfrak q_1\)，原重数 \(w=v_\ell(c)\)，且 \(\ell\equiv1\bmod p^2\)。记 \(\Psi_{\mathfrak a}\) 为以 \(\zeta\) 为坐标、保留理想原重数的加法 \(p\) 次剩余符号。[整数输入与指定相位](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

令 \(d_j\) 为 \(\omega(j)^{-1}\bmod p^2\) 的整数代表，其中 \(d_1=1\)、\(d_{p-j}=-d_j\)，\(\omega\) 为 Teichmüller 字符。取唯一在 \(\lambda\) 处深于第一层的全局根 \(T\)，使
\[
              T^p=\prod_{j=1}^{p-1}\beta_j^{d_j}.
 \tag{1}
\]
这里各 \((\beta_j)\) 均为 \(p\) 次理想，且 \(\beta_j/a\) 在 \(\lambda\) 处有深度 \((ph-1)e-1\)。由于 \(\sum_j d_j=0\)，式 (1) 右侧在 \(\lambda\) 为 \(p\) 次幂。其 Kummer 类为权重一，故若非零就给处处不分歧的权重零扩张。权重零类群为零，因理想全共轭乘积是有理范数的延拓。于是 (1) 在 \(K\) 可开根，并唯一用 \(\mu_p\) 调至深于第一层。模 \(p^2\) 的投影还使 \([T]\) 有权重一。其有理 Artin 字符 \(\eta\) 等于上一稿的 \((e/2)\chi_c\)，因为 \(\rho_c=\beta_1/\overline{\beta_1}\)，而同一投影取在 \(\rho_c\) 比取在 \(\beta_1\) 多一倍。[开根与有理字符的归一化](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#1-任意层的权重一开根)

在 \(\ell\mid R\) 上，\(T\) 的赋值在相位 \(j\) 恰是 \(d_jw\)。因此在指定相位 \(T/c\) 是单位。在其它相位把 \(T\) 除以 \(c^{d_j}\)，对主元 \(c\) 用 \(\chi_T\) 的局部互反。交替 Hilbert 符号使 \(c^{d_j}\) 自身没有贡献。一个指定 \(\mathfrak q_1\) 的局部值为 \(w\Psi_{\mathfrak q_1}(T/c)\)，同一有理素的全部 \(e\) 个 \(K\) 素给同样的值，因为 \(\chi_T\) 来自 \(\mathbb Q\)。在 \(n_0\) 支撑的全部素上，贡献为 \(e\eta((n_0))\)，包含每个剩余次数和原赋值。\(p\) 处由 \(\eta(p)=0\) 消去。于是
\[
                  \Psi_{I_c}(T/c)=-\eta((n_0))=-\Psi_{I_c}(n).
 \tag{2}
\]
最后一步用有理互反 \(\eta((n_0))=\Psi_{I_c}(n_0)\) 与 \(\Psi_{I_c}(p)=0\)。[算术 Frobenius 及互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf) [有理 \(p\) 项的消去](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#5-公共-c-支撑上的另一二阶读值)

取只由 \(p\) 决定的圆分单位
\[
 U=\prod_{j=2}^{p-1}(\lambda_{j-1}/\lambda_j)^{d_j},\qquad
                   \varepsilon=\zeta^{-1/2}U\in K^+ .
 \tag{3}
\]
这里 \(U/\bar U=\zeta\) 来自 \(\sum_{j=2}^{p-1}d_j=-1\)，单位根指数取模 \(p\)。在原指定 \(\mathfrak q_1\mid I_c\) 上，\(\beta_j\equiv-\zeta b\lambda_{j-1}/\lambda_j\) 对 \(j\ne1\) 成立。再对 \(\prod_{j=0}^{p-1}(a+\zeta^j b)=-c^p\) 的非消失因子取积，得 \(\prod_{j\ne1}(a+\zeta^j b)\equiv p\zeta^{-1} b^{p-1}\)。这也可由 \(X^p+b^p\) 在 \(X=-\zeta b\) 的导数验算。所以
\[
 \frac{\beta_1}{c^p}\equiv-\frac{\zeta}{p\lambda b^{p-1}},\qquad
                     (T/c)^p\equiv \frac{U}{p\lambda b^p}
                     \pmod{\mathfrak q_1}.
 \tag{4}
\]
由于 \((n/v)^p\equiv p\lambda\)，\(U\) 在每颗指定素都有一个剩余 \(p\) 次根，可取
\[
                            W=\frac{b n T}{v c}=-\frac{bT}{vR}.
 \tag{5}
\]
将 (2) 与 (5) 用在实际理想，且 \(b\) 为剩余 \(p\) 次幂，消去 \(n\) 的项，得到
\[
 \boxed{\ \Psi_{I_c}(U^{1/p})
       =-\Psi_{I_c}(v)=\frac e2\,\kappa_3(m).\ }
 \tag{6}
\]
式中符号指在每个指定素的剩余域取根。因为 \(\ell\equiv1\bmod p^2\)，根相位选择无影响。换为 \(\varepsilon\) 时根相差 \(\xi^{-1/2}\)，\(\xi^p=\zeta\)。其全理想符号由 \(R\equiv1\bmod p^3\) 消去，因此 (6) 同样适用于 \(\varepsilon\)。在 \(h=3\) 时，\(\kappa_3(m)=(c/p^3)/a\bmod p\ne0\)，(6) 正是公共 \(c\) 根域的两个中心值。[整数根的高位](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md) [公共根域读值](SECOND_CASE_SIDE_COMPOSITUM_AND_C_ARTIN.md#3-c-非高根理想的两个中心值)

## 2. 固定非阿贝尔扩张与上层圆分符号

取相容的 \(\xi_s\)（阶 \(p^s\)，\(\xi_1=\zeta\)）、\(K_s=\mathbb Q(\xi_s)\)。把 (3) 的 \(\zeta\) 换为 \(\xi_s\)，得到实圆分单位列 \(\varepsilon_s\)。它们范数相容，因为每个指数 \(j,j-1\) 与 \(p\) 互素，且 \(\xi_s\) 的范数是 \(\xi_{s-1}\)。在 \(K_2\) 中令 \(Q_\varepsilon=\varepsilon_2^{-D_\tau}\)，\(D_\tau=\sum_{i=0}^{p-1}i\tau^i,\ \tau(\xi)=\zeta\xi\)。已证明的 \(\mathbb Z_p\) 范数塔给反共轭字符，在 \(I_c\) 上属于 \(p^{ph-3}\mathbb Z_p\)。其二阶 Kummer 根式是 \(\varepsilon Q_\varepsilon^p\)。两项读值公式因而给
\[
                      \Psi_{\widetilde I_c}(Q_\varepsilon)
                              =-\frac e2\,\kappa_3(m).
 \tag{7}
\]
这里 \(\widetilde I_c\) 在 \(K_2\) 可取任一次分支，包括 \(\xi\equiv -m/v\) 的指定分支。独立性也由 \(\tau(Q_\varepsilon)/Q_\varepsilon=\varepsilon/\varepsilon_2^p\) 与 \(\varepsilon\) 的逐素开根得出。[范数塔及 \(c\) 的深度](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

与旧式 (13) 对照，在同一指定提升上有 \(\Psi_{\widetilde I_c}(Q_\varepsilon/(Q_p Q))=\Psi_{I_c}(n)=\eta((n_0))\)。因此 \(n_0\) 的值与 (7) 的中心值已分离成两个固定上层测试。[旧二阶比较](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#5-公共-c-支撑上的另一二阶读值)

为辨认固定域的大小，设 \(\eta_j=\zeta^{(1-j)/2}\lambda_j/\lambda\)。展开得到
\[
        \eta_j/j\equiv1+\frac{j^2-1}{24}\lambda^2\bmod\lambda^3 .
\]
式 (3) 即 \(\varepsilon=\prod_{j=2}^{p-1}(\eta_{j-1}/\eta_j)^{d_j}\)。除去 Teichmüller 单位后，\(\varepsilon\) 的二次系数为
\[
 \frac1{24}\sum_{j=2}^{p-1}j^{-1}\big((j-1)^2-j^2\big)=\frac18\bmod p .
 \tag{8}
\]
其中有理单位的主单位部分深度至少为 \(e\)，不会改动二次系数。深度二的单位在 \(K_\lambda\) 可除去 Teichmüller 部分后仍非 \(p\) 次幂，因为单位的 \(p\) 次幂进入深度至少 \(p\)。也不能乘 \(\zeta\) 的非平凡幂后成为 \(p\) 次幂，后者将有首深度一。故 \([\varepsilon]\) 与 \([\zeta]\) 独立。由 Kummer 理论，\(H=K_2(\varepsilon^{1/p^2})\) 在 \(K\) 上的群为 \(C_{p^2}\rtimes C_p\)，作用指数为 \(1+p\)。为看清分裂，\(\varepsilon\) 在 \(K_2\) 非 \(p\) 次方，故 \(X^{p^2}-\varepsilon\) 在 \(K_2\) 不可约。可以取固定所选根的 \(\tau\) 提升。因而最大阿贝尔子域恰为 \(K_2(\varepsilon^{1/p})\)，交换子群是相对 \(K_2\) 循环群的 \(p\) 次幂子群。

对每个偶权重 \(2\le k\le p-3\)，还可写 \(e_k[\varepsilon]=(1+k)e_k[\lambda]\)。其系数为 \(\sum_{j=2}^{p-1}j^{-1}((j-1)^k-j^k)\)。补上 \(j=1\) 项 \(-1\) 后，按 \(j\) 的幂展开求和，只有常数项有贡献，给 \(k\)。这是整个固定单位的字符分解。式 (6) 读出的是该组合在指定相位的整体值。

每颗 \(I_c\) 的素已在这个最大阿贝尔子域分裂，所以其 Frobenius 在固定域 \(H\) 中落入阶 \(p\) 的中心。归一化的中心读值就是 \(\Psi_{\mathfrak q_1}(\varepsilon^{1/p})\)。式 (6) 在 \(h=3\) 时迫使至少一颗重数非 \(p\) 倍的原素在此固定中心取非零值。

## 3. 保重数的主理想转移

用原单位 \(U\) 取 \(E=K(\theta)\)、\(\theta^p=U\)。由 (8) 及 \(U=\zeta^{1/2}\varepsilon\)，此域的次数为 \(p\)。\(E(\theta^{1/p})/E\) 在 \(p\) 外不分歧，因为 \(\theta\) 是全局单位。由 (4)–(5)，每个指定素在 \(E\) 分裂。令 \(\mathfrak I_E\) 保留 \(I_c\) 的原重数，在各素选择 \(\theta\equiv W\) 的一次分支。

可直接证明这批重数来自一个主元。置 \(r=-a/b\)。从 \(n^p=p(a+b)\) 和全部线性因子的乘积，约去 \(a+b\) 后得到
\[
 W^p=\frac{b}{b+c}\,F(r),\qquad
 F(X)=-\frac p\lambda
      \prod_{j=2}^{p-1}(\zeta^j-X)^{d_j-1}\lambda_j^{-d_j},
 \qquad F(\zeta)=U,\quad F(1)=-1 .
 \tag{9}
\]
在原指定素，\(r-\zeta\) 赋值为 \(pw\)，而 \(F\) 的各分母均为单位。因此 \(v_{\mathfrak q_1}(W^p-U)=w\)，其最低项来自 \(b/(b+c)-1\)。各异相位之间相差单位，所以只有 \(\theta\equiv W\) 的分支赋值为 \(w\)。令 \(B_E\) 为其余支撑，允许极点。于是
\[
       (W-\theta)_{p'}=\mathfrak I_E B_E,\qquad
                          N_{E/K}\mathfrak I_E=I_c .
 \tag{10}
\]
在 \(p\) 处，\(W=-v^e\,b/(b+c)\cdot T/R\)，而 \(v^e\equiv1\bmod p^2,\ R\equiv1\bmod p^3\)，\(T-1\) 由 (1) 深于 \(p^2\)，故 \(v_p(W+1)\ge2\)。若 \(U\not\equiv -1\bmod\lambda\)，则 \(1+\theta\) 是单位。若 \(U\equiv-1\)，由 (8) 及 \(U/\varepsilon=\zeta^{1/2}\) 知 \(v_\lambda(U+1)=1\)。用 \((1+X)^p\) 的二项式赋值即得 \(v_p(1+\theta)=1/(pe)\)，这里取绝对赋值 \(v_p(p)=1\)。两种情形都使
\[
             \frac{W-\theta}{-1-\theta}
                  =1+\frac{W+1}{-1-\theta}
 \quad\text{在 \(E\) 的 \(p\) 上完备域为 \(p\) 次幂。}
\]
确实误差深于 \(1+1/e\)，可用对数除以 \(p\) 后取指数。对 \(\theta^{1/p}\) 的字符用该比值的全局互反，而 \(-1-\theta\) 的 \(p\) 外零点均有 \(\theta=-1\) 的剩余，故
\[
              \Psi_{B_E}(\theta)
                        =-\Psi_{\mathfrak I_E}(\theta)
                        =-\frac e2\,\kappa_3(m).
 \tag{11}
\]
在高余因子 \(n_0\) 上，\(r\equiv1\) 且 \(c\equiv0\)，式 (9) 给 \(W^p\equiv-1\)。因此这部分在 (10) 中的支撑只可能位于固定理想 \((U+1)\) 上。式 (10) 的其它余因子还需整体约束。

还可将所有原坐标素上的余项排出转移公式。置 \(L=p(a+b)ab\)，取
\[
     f=1+L^t\left(\sum_{i=1}^{p-1}\binom{1/p}{i}(c/b)^i
                                      +A(c/b)^p\right)\in\mathbb Q .
\]
其中 \(t\) 是充分大的正整数，使 \(L^t\equiv1\bmod R^{p+1}\)。这是可行的，因为 \(\gcd(L,R)=1\)。在 \(\ell\mid R\) 的指定素，二项式截断给 \(f^p\equiv1+c/b\bmod\mathfrak q_1^{pw}\)。由 (9)，\(W^pf^p\equiv U\) 到同一深度。再调 \(A\bmod\ell\) 使深度恰为 \(pw\)。改变 \(A\) 时，\((W^pf^p-U)/\ell^{pw}\) 的剩余随 \(A\) 作非恒定仿射变化，斜率为 \(pW^p(c/(b\ell^w))^p\) 在该素的非零剩余。因此每个 \(\ell\mid R\) 只须避开一个 \(A\bmod\ell\)，可同时满足。

在 \(\ell\mid R\) 的其它原相位 \(j\ne1\)，\(v_{\mathfrak q_j}(W)=(d_j-1)w\ne0\)，且 \(f\) 为单位，所以 \(W-\theta\) 与 \(Wf-\theta\) 的赋值相同。在 \(\ell\mid abn_0\) 的 \(p\) 外素上，\(L\) 有正赋值。充分大的 \(t\) 使 \((Wf-\theta)/(W-\theta)\) 成为单位，只要 \(W(f-1)\) 比 \(W-\theta\) 有更大赋值。该深度可对所有 \(A\in\mathbb Z\) 统一选取，因为括号内的分母固定。也令 \(v_p(f-1)\ge2\)。此时 \(Wf+1\) 仍深至 \(2\)，所以 \((W-\theta)/(Wf-\theta)\) 是 \(p\) 处的局部 \(p\) 次幂。对于原指定素的唯一分支，其赋值为 \(w-pw\)，其它分支均为零。于是有精确分解
\[
 \left(\frac{W-\theta}{Wf-\theta}\right)_{p'}
              =\mathfrak I_E^{\,1-p} C_E,\qquad
 (C_E,(abc))=1,\qquad
             \Psi_{C_E}(\theta)=-\frac e2\kappa_3(m).
 \tag{12}
\]
这里互素性表示分式理想的正负支撑都避开 \(abc\)。式 (12) 将待证消失集中在坐标支撑之外的余因子。

## 4. 有限阿贝尔检验的边界

设 \(M/K\) 是任意固定有限阿贝尔扩张，包含 \(K_2(\varepsilon^{1/p},(p\lambda)^{1/p})\)。可以再把任何有限组范数塔的有限层放入 \(M\)。有 \(H\cap M=K_2(\varepsilon^{1/p})\)。故配对限制 \((g,1)\) 定义 \(HM/K\) 的一个中心元，其中 \(g\ne1\) 属于 \(H/K_2(\varepsilon^{1/p})\)。Chebotarev 密度定理给正密度的一次素 \(\mathfrak q\) 在 \(M\) 完全分裂而在 \(H\) 取 \(g\)。剩余次数大于一的素在此计数中密度零，可舍去。[Chebotarev 密度定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

这些素允许同时实现局部指定相位及三条 Barlow 线性幂。记下方素为 \(\ell\)，固定 \(b=1,\ c=\ell\)。用 Hensel 引理在 \(a\equiv-\zeta\bmod\mathfrak q\) 的分支解 \(a^p+b^p+c^p=0\)。因 \(K_2\) 在此分裂，可分别从 \(m\equiv-\xi,\ v\equiv1\) 开出两侧根。第三根 \(n\) 由 \(p\lambda\) 的分裂取得。各导数在 \(\ell\) 上是单位。在这个局部模型上有原重数一、\(\varepsilon\) 逐素为 \(p\) 次幂，同时 \(\Psi_{\mathfrak q}(\varepsilon^{1/p})\ne0\)。所以任意预先固定的有限阿贝尔分裂条件，连同这些局部等式，仍允许所测中心坐标非零。

具体取 \(p=5,\ \ell=3289001,\ \xi=2366823,\ \zeta=1596132\)。用 \((d_1,d_2,d_3,d_4)=(1,-7,7,-1)\) 得 \(U=1314749,\ \varepsilon=271541\)。在该剩余域，\(\varepsilon^{(\ell-1)/25}=2481175=\zeta^4\)，而 \(n=54508\) 满足 \(n^5=5(1-\zeta)\)。把 \(1-\xi\)、有理 \(p\) 的范数列的 \(P_2\)、\(\varepsilon_2\) 分别取作上层元，三个二阶 Kummer 根式的剩余分别为 \(1963533,361918,1129426\)。其 \((\ell-1)/25\) 次幂都为 \(1\)。选择 \(a\equiv-\zeta,\ b\equiv1,\ c\equiv0,\ m\equiv-\xi,\ v\equiv1\)，即得到上述局部模型。提升 \(a,\xi\) 至模 \(\ell^8\) 后复算了 (10) 与 (12) 在五个相位分支上的赋值。另对 1,623 个尖点余数输入复算 (4) 的因子及 (9) 的两个端点，并对九个素指数验算 (8) 的系数和偶权重分解。全称结论来自正文互反及域的交域计算。[二阶根式的归一化](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

本页消去了原 \(n_0\) 字符项，并把最低深度的缺口固定为 (6)–(7) 或 (12) 中的一个带重数中心值。后续给出有效余因子的固定多项式，证明完整多项式值的零和，并核定指定余项相位的非尖点边界。全称排除仍缺实际整数上的独立全局关系。一般第一情形与更深第二情形仍未闭合。[余因子多项式及实际相位](SECOND_CASE_FIXED_COMPLEMENT_POLYNOMIAL.md)
