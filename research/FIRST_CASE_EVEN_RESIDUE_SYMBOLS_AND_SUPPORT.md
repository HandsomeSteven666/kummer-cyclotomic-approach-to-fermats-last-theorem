# 第一情形的正则偶权读值与实际素因子支撑

2026-11-24。接续[最小非零费马商的攻击](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md)、[双侧字符秩](FIRST_CASE_PAIRED_SPECTRUM.md)及[混合进位行](FIRST_CASE_MIXED_CARRIES_AND_HALF_SUMS.md)。可见的正则偶权把模 \(p\) 的原参数和同一对整数在辅助素数处的符号相联。该关系也能在较小的零费马商素数上生效。它逐素约束原整数及根理想的真实支撑，并在 \(3511\) 上给出一条只用辅助素数 \(2\) 的第一情形证明。这个指数已有覆盖。一般第一情形仍待证明。

## 1. 全局伪单位的偶权读值

设 \(p\ge5\) 为素数，\(p\nmid abc\)，\(a^p+b^p+c^p=0\)，三坐标为本原非零整数。令 \(K=\mathbb Q(\zeta)\)，\(\lambda=(1-\zeta)\)，\(e=p-1\)，\(\sigma_i\zeta=\zeta^i\)。在模 \(p\) 次幂的加法记号下，置
\[
 Y=\{[u]\in K^\times/K^{\times p}:\ p\mid v_{\mathfrak q}(u)\text{ 对所有有限素 }\mathfrak q\},
 \qquad e_k=e^{-1}\sum_{i=1}^{p-1}i^{-k}\sigma_i .
\]
以 \(\chi_k(\sigma_i)=i^k\) 记权重，令 \(Y_k=e_kY\)，\(r_k=\dim_{\mathbb F_p}(\mathrm{Cl}(K)/p)_{\chi_k}\)。分解三组圆分因子可知 \(a+b\zeta,b+c\zeta,c+a\zeta\) 为 \(Y\) 的实际代表元。不同的线性因子只有可能在 \(\lambda\) 公因，而模 \(p\) 的两两和均非零。完整精确幂式见[总稿第 3 节](../KUMMER_PROOF_WORKING.md#3-第一情形理想分解已证明)。

取有理素数 \(\ell\ne p\) 及 \(K\) 中其上方一个指定素理想 \(\mathfrak l\)。设 \(f=\operatorname{ord}_p(\ell)\)、\(\xi=\zeta\bmod\mathfrak l\)、\(E=(\ell^f-1)/p\)。定义 \(\mathcal D_\xi(y)\) 由 \(y^E=\xi^{\mathcal D_\xi(y)}\) 给出。若 \(u\) 在 \(\mathfrak l\) 的赋值为 \(p\) 的倍数，先除去一个局部 \(p\) 次幂使其为单位，再用 \(\mathcal D_\xi\) 读取其约化。所得 \(\Psi_{\mathfrak l}:Y\to\mathbb F_p\) 与所除的局部幂无关。对于 \(A,B\in\mathbb F_\ell\) 使下式各因子非零，写
\[
 G_{\mathfrak l,k}(A,B)=
 \frac1e\sum_{i=1}^{p-1}i^{-k}\mathcal D_\xi(A+B\xi^i),\qquad
 U_{\mathfrak l,k}=G_{\mathfrak l,k}(1,-1).
\]
若 \(A,B\) 是原有向对 \(a,b\) 的约化，则 \(G_{\mathfrak l,k}(A,B)=\Psi_{\mathfrak l}(e_k[a+b\zeta])\)。在 \(\ell<p\) 时，任意不同时为零的 \(A,B\) 均符合条件，因为 \(\xi^i\notin\mathbb F_\ell^\times\)。在任意 \(\ell\ne p\) 上，只要 \(A,B\) 恰有一个为零，各因子也非零。

**定理 1。** 对每个偶数 \(2\le k\le p-3\) 且 \(B_k\not\equiv0\bmod p\)，同时对三组实际有向对及上述每个可读的指定素理想，有
\[
 \boxed{\quad
 G_{\mathfrak l,k}(A,B)=
 \frac{k}{B_k}\,\kappa_k\!\left(\frac{b}{a+b}\bmod p\right) U_{\mathfrak l,k},
 \qquad
 \kappa_1(X)=X,\quad
 \kappa_{j+1}(X)=X(1-X)\kappa_j'(X).
 \quad}                                                     \tag{1}
\]
各读值可非零只在 \(k\equiv1\bmod f\)。式 (1) 不要求 \(E\not\equiv0\bmod p\)，也不要求 \(\ell\) 完全分裂。

**证明。** 赋值除以 \(p\) 得到等变正合列
\[
 0\longrightarrow \mathcal O_K^\times/\mathcal O_K^{\times p}
 \longrightarrow Y\longrightarrow\mathrm{Cl}(K)[p]\longrightarrow0.
\]
\(\lambda\) 是主素理想。由 Kummer 理论及 Hilbert 类域，\(Y\) 的局部化到 \(K_\lambda^\times/K_\lambda^{\times p}\) 的核是处处不分歧根式空间 \(R\)，并且
\[
 R\simeq\operatorname{Hom}(\mathrm{Cl}(K)/p,\mu_p).
                                                               \tag{2}
\]
这里，若根式在 \(\lambda\) 局部是 \(p\) 次方，则其余有限处为局部单位模 \(p\) 次方，故扩张不分歧。反向，由 \(\lambda\) 在 Hilbert 类域完全分裂得到局部可开根。式 (2) 把权重 \(k\) 和 \(1-k\) 对偶。Herbrand 的必要方向给 \(r_{1-k}=0\)，因为 \(B_k\not\equiv0\)。由 \(R_{1-k}\subset Y_{1-k}\) 得 \(r_k\le r_{1-k}\)。这里奇权 \(1-k\) 非权重一，单位部分为零，且有限类群的 \(A[p]\) 与 \(A/pA\) 在同权重有相同维数。故 \(r_k=0\)。Dirichlet 单位定理给 \(\dim Y_k=1\)，因为非平凡偶权在实单位自由部分恰出现一次。所用的类域对偶、反射方向、Bernoulli 指标约定可与 [Gras 定理 2.8–2.9](https://numdam.org/item/10.5802/pmb.a-128.pdf) 及 [Sharifi 第 4.5 节](https://math.ucla.edu/~sharifi/notes/iwasawa-ch04.html) 逐项对照。

取 \(C_k=e_k[1-\zeta]\in Y_k\)。非平凡权保证可改用 \((1-\zeta^i)/(1-\zeta)\) 的加权单位乘积。在
\(\mathcal O_{K_\lambda}/p\simeq\mathbb F_p[T]/(T^{p-1})\) 中写
\(T=\zeta-1\)，令 \(z=\log(1+T)\) 为截断的形式坐标。对单位先除去常数项再取形式对数，取其 \(z^k\) 系数。这个系数不受局部单位 \(p\) 次幂影响，且 \(\sigma_i(z)=iz\)；在权重 \(k\) 上投影不改变它。令 \(x=b/(a+b)\bmod p\)。两项系数分别为
\[
 [z^k]\log(1-x+xe^z)=\frac{\kappa_k(x)}{k!},\qquad
 [z^k]\log C_k=\frac{B_k}{k\,k!}.
\]
第一式可由 \(\partial_z\log(1-x+xe^z)=xe^z/(1-x+xe^z)\) 的导数递推得到。第二式用
\([z^k]\log((e^{iz}-1)/(i(e^z-1)))=(i^k-1)B_k/(k\,k!)\)，再按 \(e_k\) 求和。所有分母在 \(k\le p-3\) 的截断内合法。于是 \(C_k\ne0\)，在 \(Y_k\) 中
\(e_k[a+b\zeta]=(k\kappa_k(x)/B_k)C_k\)。约化得 (1)。
Frobenius 作用给 \(\mathcal D_\xi(A+B\xi^{\ell i})=\ell\,\mathcal D_\xi(A+B\xi^i)\)，加权换元即得可见条件。证毕。

这一推导把旧稿只在两条低正则线上用过的系数推广到全部正则偶权。若 \(\ell=\ell_p\)，先用权重一从共同三元组的至多 \(\ell_p-2\) 个剩余模型决定 \(t=-b/a\bmod p\)，再对三个实际有向对同时代入 (1)。若另选 \(q<p\) 且 \(q_p(q)=0\)，已有 \(t\) 仍可与该处共同三元组联立。后一做法不需要从 \(q\) 的权重一读出 \(t\)。若用某个可见 \(k\) 消去候选，须在实际读值上检查等式；可见性本身不保证 \(U_{\mathfrak l,k}\ne0\)。\(\xi\mapsto\xi^h\) 把等式两边都乘以 \(h^{k-1}\)。

## 2. 不规则权重的精确剩余空间

对任意偶数 \(2\le k\le p-3\)，设 \(d_k:Y_k\to\mathbb F_p\) 为上一节形式对数的 \(k\) 次系数乘 \(k!\)。这个读值在本地权重 \(k\) 上是坐标。事实上，记 \(U_m=1+\lambda^m\mathcal O_{K_\lambda}\)。\(U_1=\mu_p U_2\)，\(p\) 进对数在 \(U_2\) 上与 \(\lambda^2\mathcal O_{K_\lambda}\) 同构，故 \(U_2^p=U_{p+1}\)。相邻分次 \(U_m/U_{m+1}\) 有权重 \(m\bmod e\)。在 \(2\le m\le p\) 中，所问的偶权 \(k\) 出现恰一次。赋值线和根单位线分别处在权重 \(0,1\)。形式坐标在 \(e_k[1+T^k]\) 上非零，因此 \(\ker d_k=R_k\)。计算得
\(\dim d_k(Y_k)=1+r_k-r_{1-k}\in\{0,1\}\)。

**定理 2。** 固定有限个指定素理想 \(\mathfrak l_j\nmid p\)。在 \(Y_k\) 上固定一个允许的局部值 \(s\in d_k(Y_k)\)。若有像线，取 \(\beta_k\in Y_k\) 使 \(d_k(\beta_k)=1\)。若无像线，则只许 \(s=0\)，可取 \(\beta_k=0\)。所有可实现的全局剩余值向量 \((g_j)_j\) 恰由下式刻画：
\[
 \sum_j c_jg_j=s\sum_j c_j\Psi_{\mathfrak l_j}(\beta_k)
 \quad\text{对每个满足}\quad
 \sum_j c_j e_{1-k}[\mathfrak l_j]=0\text{ 于 }\mathrm{Cl}(K)/p
 \quad\text{的 }(c_j).                                         \tag{3}
\]
对实际费马对，\(s=\kappa_k(x)\)。当某组剩余因子为零时，用去掉真实 \(p\) 倍赋值后的 \(\Psi_{\mathfrak l_j}\)，而不是把零代入 \(G_{\mathfrak l_j,k}\)。

证明是把固定局部值的纤维写成 \(s\beta_k+R_k\)。在按全局 \(\zeta\) 识别 \(\mu_p\simeq\mathbb F_p\) 后，未分歧根式在 \(\mathfrak l_j\) 的读值是它对算术 Frobenius 的值，正是 (2) 对 \(e_{1-k}[\mathfrak l_j]\) 的求值。有限维对偶把该求值映射的像识别为输入类之间关系的湮灭空间。式 (3) 的右边在允许的关系上与 \(\beta_k\) 的选择无关。

这个充要条件只对全局伪单位的纤维成立。原三元组的三个读值向量都必须满足它，但取三个伪单位原像不能推出同一组原整数存在。还保留 \(R_k\) 中可能映到 \(A[p]\cap pA\) 的根理想类。用指定探测素在 \(\mathrm{Cl}(K)/p\) 中的 Artin 参数，不等于把原根理想商去 \(pA\)。尤其，若 \(r_{1-k}>0\)，并且固定的单个探测素在其反射类群中非零，则该素对 \(R_k\) 的读值满射。此时它单独不能区分具有同一 \(s\) 的伪单位。

同一 \(\ell<p\) 上，\(k\) 与反射权 \(1-k\) 不可能同时可见。两者可见要求 \(k\equiv1\) 及 \(k\equiv0\bmod f\)，而 \(f>1\)。若分别用剩余次数 \(f,f'\) 的两素读这两权，至少要有 \(\gcd(f,f')=1\)。这是可见权重的限制，尚未给对偶类或杯积的非零性。

## 3. 实际支撑的逐素约束

令 \(P_k(X)=\kappa_k(X)/(X(1-X))\in\mathbb Z[X]\)，
\[
 R_k^{\mathrm{int}}=
 \operatorname{Res}\big(P_k(X),X^{k-2}P_k(1/X)\big)
 \quad(k\ge4),
 \qquad R_2^{\mathrm{int}}=1.
\]

**定理 3。** 若 \(k\) 满足定理 1，且 \(p\nmid R_k^{\mathrm{int}}\)，则每个原坐标的每个有理素因子 \(\ell\) 上方的全部 \(\mathfrak l\) 都在
\(K(C_k^{1/p})/K\) 中完全分裂。这里 \(C_k\) 任选一个实际代表。该结论逐素适用于全部三个根理想的支撑。

若 \(\ell\mid a\)，两对 \((b,a),(c,a)\) 的 \(G_{\mathfrak l,k}\) 均为零，因为两对都只剩非零有理常数。设 \(x=a/(a+b)\bmod p\)，则 \(a/(a+c)=x/(x-1)\)。若 \(U_{\mathfrak l,k}\ne0\)，式 (1) 强迫
\(\kappa_k(x)=\kappa_k(x/(x-1))=0\)。对偶 \(k\) 有 \(\kappa_k(z)=\kappa_k(1-z)\)，由 \((1-z)+ze^w=e^w(z+(1-z)e^{-w})\) 的 \(k\) 次系数得到。令 \(y=1-x\)，便有
\[
                  P_k(y)=P_k(1/y)=0,\qquad y\notin\{0,1\}.       \tag{4}
\]
这与结式非零模 \(p\) 矛盾，因此 \(U_{\mathfrak l,k}=0\)。一个原坐标为零的约化不会让上述所用的两对出坏分支。三坐标循环即可。若 \(\mathfrak l\) 在 \(a+b\zeta\) 的根理想支撑，则 \(\ell\) 除其范数，乘回整数 \(a+b\) 得 \(\ell\mid c\)。故根理想支撑也在结论范围内。

非零整数 \(R_k^{\mathrm{int}}\) 的旧实根论证适用于此处偶 \(k\)。从 \(\kappa_2=X(1-X)\) 起，Rolle 定理给 \(\kappa_m\) 的 \(m\) 个不同实根全在 \([0,1]\)，两端为 \(0,1\)，首项绝对值 \((m-1)!\)。\(P_k\) 与其倒数多项式的根分别在 \((0,1)\) 与 \((1,\infty)\)。记前者根为 \(\rho_i\)，则结式绝对值为 \(((k-1)!)^{2(k-2)}\prod_{i,j}(1-\rho_i\rho_j)\)。因此 \(p>((k-1)!)^{2(k-2)}\) 是统一充分界。在较大 \(k\) 可直接用两多项式在 \(\mathbb F_p\) 的根或最大公因式检验。这里从旧实根论证得到的是所有原素的分裂限制，原支撑的理想类并未因此消失。[实根结式的既有论证](FIRST_CASE_CUMULANT_RESULTANTS.md)

## 4. 一个不依赖不规则谱的高偶权

令 \(p\equiv3\bmod4\)、\(p>3\)，\(d=(p-1)/2\)、\(k=d+1\)。则 \(k\) 偶且 \(2\le k\le p-3\)。令 \(\chi(a)=(a/p)\)，有
\[
 \frac{B_k}{k}\equiv
 \frac1p\sum_{a=1}^{p-1}a\chi(a)
 =-h\big(\mathbb Q(\sqrt{-p})\big)\not\equiv0 \pmod p .           \tag{5}
\]
验证首同余时，\(\chi(a)\equiv a^{pd}\bmod p^2\)，因为 \(a^p\) 是 \(a\) 的模 \(p^2\) Teichmüller 提升。取 \(M=pd+1\)，其为偶数、与 \(k\) 模 \(p-1\) 同余，且 \(M\equiv1\bmod p\)。Faulhaber 公式给 \(\sum_{a=1}^{p-1}a^M\equiv pB_M\bmod p^2\)；\(p^2 B_{M-1}\) 项为零，其余项由 von Staudt–Clausen 的分母界至少有两位。为得到所需的 Kummer 同余，可选 \(u^k\not\equiv1\bmod p\)，对模 \(p\) 余数的置换 \([ua]_p=ua-p\lfloor ua/p\rfloor\) 比较两次幂和。对 \(m=M,k\) 都得到
\[
 (u^m-1)B_m/m\equiv u^{m-1}\sum_{a=1}^{p-1}a^{m-1}\lfloor ua/p\rfloor
 \pmod p.
\]
所以 \(B_M\equiv B_k/k\bmod p\)。式 (5) 的等号为负基本判别式 \(-p\) 的 Dirichlet 类数公式。约化二次型满足 \(1\le a\le\sqrt{p/3}\)、\(|b|\le a\)，有了 \(a,b\) 即定第三系数，故 \(0<h(-p)\le\sum_{a\le\sqrt{p/3}}(2a+1)<p\)。[Garcia，§3 的类数和式与约化型计数](https://www.aimsciences.org/aimspress-data/era/2021/6/PDF/1935-9179_2021_6_3853.pdf)

该权在 \(\ell\ne p\) 可见的条件恰为 \((\ell/p)=1\)。特别在 \(p\equiv7\bmod8\) 时总能在 \(2\) 处尝试它。对 \(t=-x/(1-x)\)，有限几何级数的 \(d\) 次导数给
\[
 \kappa_k(x)=-\frac{1}{1-t}\sum_{i=1}^{p-1}\chi(i)t^i
 \quad (x\ne1).
                                                               \tag{6}
\]
因此可以用 Fekete 多项式计算定理 3 中所需的两次消失，无须先算全不规则谱。进一步，由 \(2\mid abc\) 以及本原性，若此 \(k\) 在 \(2\) 的指定素上 \(U_{\mathfrak l,k}\ne0\)，第一情形要求 (4) 有解。还可用两个奇坐标那一对的系数再筛，因为在特征 \(2\) 有 \(G_{\mathfrak l,k}(1,1)=U_{\mathfrak l,k}\)。此处的条件比只计算 \(q_p(2)\) 保留了另一条全局单位线。

## 5. 独立性与退化边界

**旧筛的有限域模型。** 取 \(p=191,\ell=67\)，\(f=95\)、\(E\equiv119\bmod p\)，且 \((A,B,C)=(1,1,36)\)。原费马方程模 \(\ell\) 成立，三组两两和都非零。它们也可在 \(\mathbb Z_{67}\) 同时满足原方程、线性根和完整商式，因为取 \(191\) 次幂在当地单位上双射。模型的模 \(p\) 参数来自 \((1,1,-2)\)。三组权重一读值为 \((155,47,72)\)，等于 \(E(1/2,2,-1)\)。\(f=95\) 时可见的权仅为 \(1,96\)，故原奇权筛已经全部通过。实际计算在一个指定剩余域上 \(U_{\mathfrak l,96}=129\)，而 \(G_{\mathfrak l,96}(1,36)=179\)。式 (1) 的系数为 \(86\)，预期值为 \(16\)。另一余域选择同时改变两个读值的符号，结论一致。此处 \(\ell\ne\ell_p\)，\(q_p(2)\ne0\)，所以这是检验新增方程独立于旧辅助处方程的局部模型。

**实际底数 \(2\) 的固定指数证明。** \(p=3511\)，\(f=1755\) 为奇数且 \(2f=p-1\)，\(E\equiv0\bmod p\)。由式 (5)，\(B_{1756}/1756\equiv-41\)。在 \(\mathbb F_2[X]/(\Phi_{3511})\) 中，
\((1-X)^E\) 的标准余式次数为 \(3507\)，故至少在一个实际剩余域非平凡。对 \(i\) 的两条 Frobenius 轨道取 \(1,-1\) 为代表。两者 \(1756\) 次权系数相同，且 \(1-\xi^{-1}=-\xi^{-1}(1-\xi)\) 与 \(E\equiv0\) 给相同读值。因此 \(U_{\mathfrak l,1756}\ne0\) 在上述指定素成立。由 (6) 核实 \(\kappa_{1756}\) 在 \(\mathbb F_{3511}\setminus\{0,1\}\) 的根恰为 \(922,2590\)，集合与其倒数集合不交。式 (4) 矛盾，排除该指数的第一情形。这里 \(q_{3511}(2)=0\)，同一素上的旧权重一等式对任意参数均为零，且无其它可见奇权。最小非零商筛可另用 \(q_{3511}(3)=7\)。本证明只需底数 \(2\) 的局部原三元组。两例均由[精确复算](verify_first_case_even_residue_symbols.py)验证。该程序对 \(3511\) 的非零读值分别用模多项式幂及二进制系数移位，另用递推与 Fekete 多项式核对根。

**辅助剩余域中的两点轨道。** 设 \(\ell<p\)，令 \(H_k(y)=G_{\mathfrak l,k}(1,-y)\)。对 \(m\mid\ell-1\)，把 \(\prod_{\epsilon^m=1}(1-\epsilon y\xi^i)=1-y^m\xi^{mi}\) 逐项取符号，得
\[
 \sum_{\epsilon^m=1}H_k(\epsilon y)=m^k H_k(y^m),\qquad
 H_k(y^{-1})=H_k(y)\quad(k\text{ 偶},\ 2\le k\le p-3).
                                                               \tag{7}
\]
后式利用倒数时出现的常数 \(-y^{-1}\) 及根单位 \(\xi^i\) 在该权的加权和为零。于是对阶为 \(2,3,4,6\) 的 \(y\)，\(H_k(y)/U_{\mathfrak l,k}\) 的乘数依次是
\(2^k-1,(3^k-1)/2,2^{k-1}(2^k-1),(2^k-1)(3^k-1)/2\)，写成乘法恒等式时也涵盖 \(U_{\mathfrak l,k}=0\)。例如阶 \(6\) 由 \(H_k(y)+H_k(-y)=2^kH_k(y^2)\) 与两个阶 \(3\) 值推出。

若辅助源和模 \(p\) 参数均为两点轨道，前者的三个坐标比给 \(y\) 为本原六次根；后者的 \(x\) 满足 \(x(1-x)=1\)。恒等式
\[
 (1-x+xe^z)(x+(1-x)e^z)=1-e^z+e^{2z}=(1+e^{3z})/(1+e^z)
\]
给偶权归一系数 \(k\kappa_k(x)/B_k=(2^k-1)(3^k-1)/2\)。这正是 (7) 的值。因此此类配对上的全部正则偶行已经由轨道决定，不能重复计为新增排除。这里讨论的是两边同时为两点的模型。

## 6. 与最小费马商目标行的接口

若 \(f\) 为偶数，则同一辅助素的偶权行全都不可见。即使 \(f\) 为奇数，最小底数处首个新偶权也至少是 \(f+1\)，其中 \(f\ge\log(p+1)/\log\ell_p\)。因此应使用高权重符号或补入其他素数，不能用第四、第五层在该素上的自动可除性替代 (1)。旧 \(p=61,\ell=7\) 的模型有 \(f=p-1\)，仍通过该处所有可见行。[原局部模型](FIRST_CASE_LEAST_FERMAT_QUOTIENT_ATTACK.md#5-检验局部方程能否独自排除三点分支)

上一稿的单个混合进位行匹配也可以精确重写。设 \(1<n<\ell=\ell_p\)，取 \(a=[p/\ell]_n\)，\(h=(p-a\ell)/n\)。旧式 (6) 的两个相位条件
\[
                  v=\tau^a u^n,\qquad u^\ell=\tau^h
\]
等价于 \(\tau=v^\ell,\ u=v^h\)。事实上对第一式取 \(\ell\) 次幂得 \(v^\ell=\tau^p=\tau\)，再由 \(u^n=v^{nh}\) 和 \(u^\ell=v^{\ell h}\)，用 \(\gcd(n,\ell)=1\) 确定 \(u\)。所以该相位匹配具有唯一的两底数。两者须实际在原轨道内，才可引用旧混合配对。针对 \(v^\ell\notin G\) 的目标，应转查多行组合或独立的全局必要条件。[混合进位式 (6)](FIRST_CASE_MIXED_CARRIES_AND_HALF_SUMS.md#3-对最小非零费马商的作用)

本稿的新增读值没有证明剩余候选全部消失。主要缺口分别是找出能排除实际候选的补充素数或反射关系，以及把真实支撑的逐素分裂转化为原整数矛盾。两条结论也未建立第二情形联合迹的整 \(p\) 幂后继保持性。全文所用全局输入是实际 \(p\) 次理想幂、圆分类域/Kummer 对偶、单位定理、Herbrand 的必要方向及虚二次类数公式。
