# 第一情形的逐特征阶类数上界与二次周期的原始素因子

设 \(p\ge7\) 为素数，\(K=\mathbf Q(\zeta_p)\)。给定假想的本原第一情形解 \(a^p+b^p+c^p=0,\ p\nmid abc\)，三条边各给 \(X_i=B+A\zeta_p\)、\(N_{K/\mathbf Q}X_i=W_i^p\) 及最大整数 \(d_i\ge0\) 使 \(W_i\) 是整数 \(p^{d_i}\) 次幂。以下上界按特征的**精确阶**逐项适用。二次特征还把约束落到由原整数确定的两个齐次式的素因子上。

## 1. 同阶的奇权共用一个上界

令 \(f\mid p-1\)，\(s=(p-1)/f\) 为奇数，\(D=\varphi(f)\)。则 \(f\) 为偶数。记 \(J_f=\{1\le m\le p-2:\operatorname{ord}(\omega^m)=f\}\)，它由 \(D\) 个奇权组成。令 \(J_f'=J_f\setminus\{1\}\)，\(\delta_f=[f=p-1]\)。写 \(h_m=v_p|\mathrm{Cl}(K)\{p\}_{\omega^m}|\)（\(m\in J_f'\)）。置
\[
 L_m(Y)=\sum_{u=1}^{p-1}u^{m-1}Y^u\quad\text{于 }\mathbf F_p[Y],
 \qquad y_i=-A/B\bmod p .
\]
对每个 \(m\) 令 \(e_m=\max(\{d_i+1:L_m(y_i)\ne0\}\cup\{0\})\)。对换一条边的端点将 \(y_i\) 替换为 \(y_i^{-1}\)，恒等式 \(y^p L_m(1/y)=L_m(y)\) 保留零点。三条边及其反向给出 \(y,1/y,1-y,1/(1-y),y/(y-1),(y-1)/y\)，允许重合。

**命题一（本稿推论）。** 设 \(H_n=\sum_{j=1}^n j^{-1}\)，则
\[
  \sum_{m\in J_f'} e_m
  \ \le\ \sum_{m\in J_f'} h_m
  \ \le\ \delta_f+D\log_p\!\left[
  \min\left\{\frac{(p-1)^2}{4p},
       \frac{\sqrt p}{2}H_{(p-1)/2}\right\}\right].                    \tag{1}
\]
因此对真因子 \(f<p-1\)，各条边在整个 \(J_f\) 上的活动权并集至多有 \(D-1\) 个。若至少有一条深度 \(\ge d\) 的边在 \(k\) 个不同权上活动（每个权可选不同边），则 \((d+1)k<D\)。调和数界还给每个真因子统一的比例上界 \(\sum h_m/D\le 1/2+O(\log\log p/\log p)\)。

证明。写 \((X_i)=\mathfrak a_i^p=\mathfrak b_i^{p^{d_i+1}}\)。当 \(L_m(y_i)\ne0\) 时，Gras 定理 3.7 的证明给出普通 \(p\) 类群中 \(E_m[\mathfrak a_i]\ne0\)：原伪单位的局部 \(m\) 分量非平凡，若该理想类为零，则它来自整体单位；奇权 \(m\ne1\) 的整体单位模 \(p\) 次幂分量为零。这里 \(E_m\) 为 Teichmüller 幂等元，而 \(1-y_i\ne0\) 由第一情形成立。因为 \(\mathfrak a_i=\mathfrak b_i^{p^{d_i}}\)，且 \(p^{d_i+1}[\mathfrak b_i]=0\)，可知 \(E_m[\mathfrak b_i]\) 的阶恰为 \(p^{d_i+1}\)。所以 \(e_m\le h_m\)。[根理想与普通类群字符，式 (2)–(4)](FERMAT_FIRST_CASE_GALOIS_ORBITS_OF_DEEPEST_IDEAL_CLASSES.md) · [Gras，定理 3.7 及其证明](https://www.numdam.org/article/PMB_2010____85_0.pdf#page=19)

选取模 \(p\) 的精确 \(f\) 阶复特征 \(\chi\)，令 \(E=\mathbf Q(\mu_f)\)，\(\beta=p^{-1}\sum_{u=1}^{p-1}u\chi(u)\in E\)。全部这样的特征正好是 \(\chi\) 的 \(D\) 个复共轭。由于 \(p\equiv1\bmod f\)，\(p\) 在 \(E\) 完全分裂，\(\beta\) 的 \(D\) 个 \(p\) 进像恰为 \(B_{1,\omega^{-m}}\ (m\in J_f)\)。非平凡奇特征的 \(B_{1,\chi}\ne0\)；这也由相对类数公式给出。对 \(m\ne1\)，分子模 \(p\) 为 \(\sum u^{1-m}=0\)，在该素处为整数，且圆分域主定理的有限层分量公式给 \(v_p(B_{1,\omega^{-m}})=h_m\)。对 \(m=1\) 分子模 \(p\) 等于 \(-1\)，此嵌入赋值恰为 \(-1\)。故
\[
   v_p(N_{E/\mathbf Q}\beta)=\sum_{m\in J_f'}h_m-\delta_f .
\]
范数在 \(p\) 外处处整，所以 \(p^{v_p(N\beta)}\le |N\beta|\)。真因子时还有一个直接的整性证明：\(\ker\chi\) 有 \(s>1\) 个元素，其每个乘法陪集的元素之和为 \(0\bmod p\)，逐陪集分组即可。 [Gras，定理 2.8(iii) 及 §3.2 中 \(b_\chi\) 的精确公式](https://www.numdam.org/article/PMB_2010____85_0.pdf#page=20)

配对 \(u,p-u\)，利用 \(\chi(-1)=-1\)，得 \(|\beta|\le p^{-1}\sum_{u=1}^{(p-1)/2}(p-2u)=(p-1)^2/(4p)\)。另一界来自离散傅里叶变换。非零频率 \(t\) 上 \(\sum_u\chi(u)\zeta_p^{tu}\) 的绝对值为 \(\sqrt p\)（绝对值平方展开后，以 \(u/v\) 分组得 \(p\)）；零频率为零。又 \(|\sum_{u=1}^{p-1} u\zeta_p^{tu}|=p/|1-\zeta_p^t|\)，故
\[
 |\beta|\le p^{-1/2}\sum_{t=1}^{p-1}\frac1{2\sin(\pi t/p)}
 \le\frac{\sqrt p}{2}H_{(p-1)/2}.
\]
末式将 \(t,p-t\) 配对，再用 \(1\le t\le(p-1)/2\) 时 \(\sin(\pi t/p)\ge2t/p\)。每个复共轭满足同一上界，乘起来得 (1)。

## 2. 小阶的同步消失与两个有限矛盾

若 \(p\equiv3\bmod4\)，唯一的二次权 \(m=(p-1)/2\) 满足 \(h_m=0\)，六个参数上 \(L_m\) 都必须消失。若 \(p\equiv5\bmod8,\ p>5\)，四次权 \(m=(p-1)/4,\ 3(p-1)/4\) 的两个 \(h_m\) 之和至多为一。若 \(p\equiv7\bmod12,\ p>7\)，六次权 \(m=(p-1)/6,\ 5(p-1)/6\) 也满足这一界。在后两种情况下，**至少有一个固定权**在三条边及其反向共同消失；深度 \(d_i\ge1\) 的每条边必须在两个权上同时消失。这几点只需 (1) 中较简单的配对估计。

下表直接取 \(L_m\) 在 \(\mathbf F_p\setminus\{0,1\}\) 上的所有根。质数 \(1093,3511\) 都满足 \(2^{p-1}\equiv1\bmod p^2\)。

| \(p\) | \(f\) | \(m\) | 根 |
|---:|---:|---:|---|
| 1093 | 4 | 273 | \(200,235,622,789,1092\) |
| 1093 | 4 | 819 | \(755,844,1092\) |
| 3511 | 2 | 1755 | \(3510\) |

三个根集各自都不包含任一完整六变换轨道。例如 \(3510=-1\) 的轨道还包含 \(2\)。若 \(p=1093\)，两个四次权都无法担当必须整轨道消失的权；若 \(p=3511\)，二次权即给矛盾。这给两指数的第一情形以同一判据的独立证明。这个判据有确切的局限：\(p=2069\) 的四次权 \(1551\) 在整个三点轨道 \(\{2,1035,2068\}\) 消失，故仅从“四次两权中有一个消失”不能否定这组剩余类。[全部剩余类的整数复核](verify_first_case_character_order_bounds.py)

也可直接核对上述类数块。按生成元 \(5\bmod1093,\ 7\bmod3511,\ 2\bmod2069\) 的指数模 \(f\) 对 \(u\) 分组，将各组的正代表之和除以 \(p\)，结果依次为 \((127,135,146,138)\)、\((857,898)\)、\((260,252,257,265)\)。在阶四处取 \(\chi(g)=\sqrt{-1}\)，在阶二处取 \(-1\)，得到 \(\beta=-19-3\sqrt{-1},\ -41,\ 3-13\sqrt{-1}\)。相应范数的绝对值为 \(370,41,178\)，全部与对应的 \(p\) 互素。因此 \(2069\) 的示例仅表明用粗的和界会留下该轨道；在这个指数可以用实际范数要求两权同时消失。

## 3. 二次半范数在原方程上的分解

设 \(p>3,\ p\equiv3\bmod4\)，并取一条原边，记 \(N=p^{d_i+1}\)。令 \(F=\mathbf Q(\sqrt{-p})\)，\(H=(\mathbf F_p^\times)^2\)；在 \(F\) 定义
\[
 P=P(A,B)=\prod_{h\in H}(B+A\zeta_p^h),\qquad
 S=P+\bar P,\qquad T=(P-\bar P)/\sqrt{-p}.
\]
这里 \(P\) 为整数，且 \(S,T\in\mathbf Z\)，因为 \(\mathcal O_F=\mathbf Z[(1+\sqrt{-p})/2]\)。二者作为 \(A,B\) 的多项式也有整系数，同样对每项系数取迹与虚部即可。改变 \(\sqrt{-p}\) 的选择只改变 \(T\) 的符号。总有 \(S^2+pT^2=4W_i^p\)。

此外在 \(\mathbf Z[A,B]\) 中有 \(AB(A-B)\mid T\) 及 \(A+B\mid S\)。事实上 \(\sum_{h\in H}h=0\bmod p\) 给 \(P(B,A)=\bar P(A,B)\)，所以 \(T\) 反对称而 \(S\) 对称；令 \(A=0\) 或 \(B=0\) 即得 \(AB\mid T\)。\(S\) 的齐次次数 \((p-1)/2\) 为奇数，所以 \(S(A,-A)=0\)。因此下面要求的原始素数可能分配到这些线性因子或其余因子。

**命题二（本稿推论）。** 存在 \(\gamma\in\mathcal O_F\) 使 \(P=\gamma^N\)，且 \((\gamma),(\bar\gamma)\) 互素，\(\gamma/\bar\gamma\) 不是单位根。于是 \(ST\ne0\)、\(p\nmid S\) 且 \(p^{d_i+1}\mid T\)。如果 \(p>30\)，对每个 \(1\le j\le d_i+1\) 存在两颗有理素数 \(q_j\mid T,\ r_j\mid S\)，满足
\[
\begin{aligned}
 p^j&\mid q_j-\left(\frac{q_j}{p}\right),\\
 2p^j&\mid r_j-\left(\frac{r_j}{p}\right).
\end{aligned}                                                       \tag{2}
\]
这些 \(2(d_i+1)\) 颗素数两两不同，并均与 \(pW_i\) 互素。特别在最浅的 \(d_i=0\) 层，每条边的迹与虚部已有两颗不同的素数，各在模 \(p\) 的 \(1,-1\) 两类之一。

证明。由扩张和范数合成是乘 \([K:F]\) 及 \([K:F]\) 与 \(p\) 互素，\(\mathrm{Cl}(F)\{p\}\hookrightarrow\mathrm{Cl}(K)\{p\}\)。复共轭在 \(F\) 的类群上取逆（理想乘共轭为主理想），\(\mathrm{Gal}(K/F)\) 固定扩张像，故像在二次权。命题一的这项 \(h_m=0\) 给 \(\mathrm{Cl}(F)\{p\}=0\)。对 \((X_i)=\mathfrak b_i^N\) 取相对范数，得 \((P)=(N_{K/F}\mathfrak b_i)^N\)。根理想类被 \(N\) 消去，因而为零。\(F\) 的单位是 \(\{\pm1\}\)，\(N\) 为奇数，两种单位都是 \(N\) 次幂，故 \(P=\gamma^N\)。

不同的 \((B+A\zeta_p^h)\) 两两互素：公素必除 \(A(\zeta_p^h-\zeta_p^k)\)，本原性排除 \(A\)，而 \(p\) 上素因 \(A+B\not\equiv0\bmod p\) 被排除。由于 \(-1\notin H\)，在 \(K\) 内比较 \((P),(\bar P)\) 可见二者互素，从而 \((\gamma),(\bar\gamma)\) 也互素。\(N_{F/\mathbf Q}P=W_i^p>1\)，所以 \(\gamma/\bar\gamma\) 不可能是单位根，特别 \(ST\ne0\)。在 \(F\) 的素元 \(\pi=\sqrt{-p}\) 处，\(\gamma\) 是单位且 \(\gamma\equiv\bar\gamma\bmod\pi\)。对 \(u\equiv1\bmod\pi,\ u\ne1\)，二项展开给 \(v_\pi(u^p-1)=2+v_\pi(u-1)\)，因为 \(v_\pi(p)=2<p-1\)，一次项唯一取得最小赋值。取 \(u=\gamma/\bar\gamma\)，迭代得
\[
 v_p(T)=d_i+1+v_p((\gamma-\bar\gamma)/\pi).
\]
又 \(S\equiv2P\not\equiv0\bmod\pi\)。

令 \(U_n=(\gamma^n-\bar\gamma^n)/(\gamma-\bar\gamma)\)。\(\gamma+\bar\gamma\) 与 \(\gamma\bar\gamma\) 是互素的非零有理整数：一颗素数若同时整除二者，在其上任一素理想处 \(\gamma,\bar\gamma\) 都是方程 \(x^2=0\) 的根，与理想互素矛盾。这使 \(\gamma,\bar\gamma\) 成为 Lucas 对。Bilu–Hanrot–Voutier 定理给每个 \(n>30\) 的 \(U_n\) 一颗原始有理素因子 \(\ell\)，即 \(\ell\nmid(\gamma-\bar\gamma)^2 U_1\cdots U_{n-1}\)。它与 \(\gamma\bar\gamma\) 互素（用 Lucas 递推模任一 \(\gamma\bar\gamma\) 的素因子），也不等于 \(p\)，因为 \(p\mid(\gamma-\bar\gamma)^2\)。所以 \(\gamma/\bar\gamma\bmod\ell\) 在 \((\mathcal O_F/\ell)^\times\) 中的阶恰为 \(n\)。事实上 \(U_k\) 是有理整数，且 \(\gamma-\bar\gamma,\bar\gamma\) 在该环均为单位；于是 \((\gamma/\bar\gamma)^k=1\) 等价于 \(\ell\mid U_k\)。[Bilu–Hanrot–Voutier，原始素因子定理](https://oskar-bordeaux.fr/handle/20.500.12278/166397)

若 \(\ell\) 分裂，范数一群阶为 \(\ell-1\)；若惰性，阶为 \(\ell+1\)。故 \(\ell\ne2\)（两个候选群阶至多为三），并由二次互反律得 \(n\mid\ell-(\frac{-p}{\ell})=\ell-(\frac{\ell}{p})\)。对 \(n=p^j\) 取 \(q_j\)，则比值的 \(N\) 次幂为一，给 \(q_j\mid T\)。对 \(n=2p^j\) 取 \(r_j\)，比值的 \(N\) 次幂有阶二。惰性时它为 \(-1\)；分裂时范数一群为 \(\{(v,v^{-1})\}\)，其唯一二阶元也为 \(-1\)，故 \(r_j\mid S\)。所有指标的阶不同，证明素数互异。

作为对 (2) 中两个符号和两个阶数的独立算例，取 \(p=31,\ \gamma=(1+\sqrt{-31})/2\)，其迹为一，范数为八。递推 \(U_{n+2}=U_{n+1}-8U_n,\ U_0=0,\ U_1=1\) 得 \(311\) 首次整除 \(U_{31}\)，\(61\) 首次整除 \(U_{62}\)，并有 \(61\mid \gamma^{31}+\bar\gamma^{31}\)。此时 \(31\mid311-1,\ 62\mid61+1\)。程序还核实 \(v_{31}(U_{31^j})=j\ (j=1,2)\)。该 Lucas 对由人工选取，无需假设实际费马点。[算例递推及首次整除复算](verify_first_case_character_order_bounds.py)

## 4. 三个原坐标中指定剩余类的素因子总量

仍设 \(p\equiv3\bmod4,\ p\ge7\)。对非零整数 \(n\)，以 \(b(n)\) 记所有 \(\ell\mid n,\ \ell\ne p,\ \ell\not\equiv\pm1\bmod p\) 的素幂 \(\ell^{v_\ell(n)}\) 的乘积，空积为一。对边 \((A,B)\)，\(C\) 表示其对面的原坐标。置 \(D=|A-B|\)，实际整数解中 \(D>0\)，因为 \(A=B\) 会使 \(2\) 为有理数的 \(p\) 次幂。

**定理三（本稿推论）。** 三条边各自满足
\[
 b(C)^{2p}+p\,\big[b(A)b(B)b(D)\big]^2
 \ \le\ 4 W_i^{1/p^{d_i}},\qquad
 b(C)^{\,2p^{d_i+1}+1}\ \le\ 4^{p^{d_i}}\,|C| .                    \tag{3}
\]
特别地，每个原坐标 \(n\) 都有 \(b(n)^{2p+1}\le4|n|\)。这里保留这些剩余类中**所有素数的全部重数**。从 \((A^p+B^p)/(A+B)=W_i^p\) 即可得到 \(W_i\) 的每颗素因子都为 \(1\bmod p\)，也可得到 \(b(C)\le |A+B|^{1/p}\)。式 (3) 进一步把 \(b(C)\) 约束在同一坐标的约 \(1/(2p)\) 次幂之内。

证明。记 \(g=\gamma+\bar\gamma,\ t=(\gamma-\bar\gamma)/\sqrt{-p}\)。对任一 \(\ell\ne p,\ \ell\not\equiv\pm1\bmod p\) 有
\[
                    v_\ell(S)=v_\ell(g),\qquad v_\ell(T)=v_\ell(t).   \tag{4}
\]
若 \(\ell\mid\gamma\bar\gamma\)，\((\gamma),(\bar\gamma)\) 互素，故 \(\ell\) 在 \(F\) 分裂且在每颗上方素中只有其中一个为非单位，两边的四个整数均为 \(\ell\) 进单位。否则在 \((\mathcal O_F/\ell)^\times\) 中，范数一群阶为 \(\ell\pm1\)，与 \(p\) 互素。对 \(z=\gamma/\bar\gamma\) 和 \(z=-\gamma/\bar\gamma\) 都有 \(z^N=1\) 当且仅当 \(z=1\)。若 \(z=1\bmod\ell\)，几何和 \(1+z+\cdots+z^{N-1}\equiv N\not\equiv0\bmod\ell\)，在 \(\ell\) 的每个局部环均为单位。若 \(z\ne1\)，只需注意范数一群在分裂时为 \(\{(v,v^{-1})\}\)，故 \(z-1,z^N-1\) 在每个分量同时可逆。代回和、差分解即得 (4)，包括 \(\ell=2\)。

从 \(AB(A-B)\mid T\) 得 \(b(A)b(B)b(D)\mid t\)。又因 \(p\nmid A+B\)，费马分解给带绝对值的等式 \(|C|=W_i|A+B|^{1/p}\)，\(|A+B|\) 是整数 \(p\) 次幂。若 \(\ell\mid W_i\)，则 \(-A/B\bmod\ell\) 有阶 \(p\)：可能的退化值 \(1\) 令边余因子同余 \(pB^{p-1}\bmod\ell\)，这将要求 \(\ell=p\)，而 \(p\nmid W_i\)。因此 \(b(W_i)=1,\ b(A+B)=b(C)^p\)。从 \(A+B\mid S\) 和 (4) 得 \(b(C)^p\mid g\)。结合
\[
       g^2+pt^2=4\gamma\bar\gamma=4W_i^{1/p^{d_i}}
\]
得 (3) 首式。因 \(W_i\le |C|/b(C)\)，舍去首式的第二项并取 \(p^{d_i}\) 次幂，即得次式。最后 \(b(C)^{2p}\le4W_i^{1/p^{d_i}}\le4W_i\le4|C|/b(C)\)，故最浅层的数值界也对每条边成立。

还有一个针对非费马余因子的结论。按通常正数排序 \(x^p+y^p=z^p,\ 0<x\le y<z\)。两边 \((x,-z),(y,-z)\) 中至少一条非对角，因为两者同时对角会给 \(x\equiv y\equiv-z\bmod p\)，进而 \(3z=0\bmod p\)。对其中任意一条非对角边，记 \(D=|A-B|=z+x\) 或 \(z+y\)。有
\[
        b(D)<\sqrt{x},\qquad
        \prod_{\substack{\ell\mid D\\ \ell\equiv\pm1\ (p^{d_i+2})}}
            \ell^{v_\ell(D)}
             >D/\sqrt{x}>\sqrt D .                                    \tag{5}
\]
事实上由 (3) 得 \(b(D)\le|t|\le 2W_i^{1/(2p^{d_i})}/\sqrt p\)。边余因子的展开含 \(p\) 项，每项绝对值不超过 \(z^{p-1}\)，故 \(W_i^p\le pz^{p-1}\)。又 \(2p^{1/(2p)}<\sqrt p\)（\(p\ge7\)）且 \(x^p=(z-y)(z^{p-1}+\cdots+y^{p-1})\ge z^{p-1}\)，这就给 \(b(D)<\sqrt{x}\)。非对角保证 \(p\nmid D\)。其他素因子 \(\ell\mid D\) 全为 \(\pm1\bmod p\)；原边权一的逐素同余 \(\ell^{p-1}\equiv1\bmod p^{d_i+2}\) 使同一个符号唯一提升成 \(\pm1\bmod p^{d_i+2}\)。于是 (5) 左侧乘积恰为 \(D/b(D)\)。[非对角边在 \(A-B\) 的逐素同余，式 (12)](FERMAT_FIRST_CASE_GALOIS_ORBITS_OF_DEEPEST_IDEAL_CLASSES.md)

式 (1) 在同一批特征权上给出独立上界，式 (3)–(5) 把必要条件转成实际整数的整批素因子界。它们允许原坐标和上述两个和具有足够大的 \(\pm1\) 剩余类部分。对一般指数排除这种分配仍需新的全局输入。

## 5. 任意奇素指数第一情形的线性根和与高度

本节适用于所有 \(p\ge7\)。仍取 \(0<x\le y<z,\ x^p+y^p=z^p\)，以 \(a_1=x,a_2=y,a_3=-z\) 为带符号原坐标。记 \(M_i^p=a_j+a_k,\ a_i=-M_i W_i\)，\(d_i\) 为 \(W_i\) 作为整数幂的深度。若 \(a_j\not\equiv a_k\bmod p\)，称边 \(i\) 非对角。设
\[
 d_-=\min_i d_i,\quad d_0=\operatorname{median}_i d_i,\quad d_+=\max_i d_i,
 \qquad
 R=\begin{cases}
 2+d_+,&\text{有一条深度 } d_+\text{ 的非对角边},\\
 2+d_0,&\text{其余情形},
 \end{cases}
 \qquad T_0=\max(R,d_-+3).
\]
记 \(S_0=M_1+M_2+M_3\)，\(D_i\) 为 \(S_0/M_i\) 的既约正分母，\(m_i=|M_i|/D_i\)。前稿已证明 \(D_i\) 收集 \(-M_j/M_k\bmod\ell\) 恰为 \(p\) 阶的线性根素因子的全部重数，三个 \(D_i\) 与三个 \(W_i\) 两两互素且均大于一。该稿给出的实数上界为 \(|S_0|<3\min_i|M_i|\)。[三个分母的精确分解](FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md)

**定理四（本稿推论）。** 在上述正负号选取下，
\[
 p^{T_0}m_1m_2m_3\ \le\ -S_0\ <\ (z-y)^{1/p}=\min_i|M_i|,
 \qquad
 D_i>p^{T_0}\prod_{j\ne i}m_j .
                                                                    \tag{6}
\]
进而
\[
 z>\frac p{\log2}\big(p^{T_0}m_1m_2m_3\big)^p
   \ \ge\ \frac p{\log2}\big(2p^{T_0}\big)^p.                       \tag{7}
\]
这里 \(\log\) 为自然对数。特别是三条边全浅时 \(T_0=3\)。

先证实数界。记 \(U=(z-y)^{1/p},\ V=(z-x)^{1/p},\ W=(x+y)^{1/p}\)，则 \(S_0=W-U-V\) 且 \(U\le V<W\)，最后一个不等式来自 \(x+y>z\)。只须证 \(W<U+V\)。把 \(x,y\) 除以 \(z\)，写 \(u=x/z,\ v=y/z\)，\(u^p+v^p=1,\ u\le v\)。当 \(u\le1/2\) 时，由中值定理，
\[
 (u+v)^{1/p}-(1-u)^{1/p}
 \le \frac{u+v-1+u}{p(1-u)^{1-1/p}}
 <\frac{4u}{p}\le\frac{u}{p^{1/p}}\le(1-v)^{1/p}.
\]
这里 \(p^{1-1/p}\ge7^{6/7}>4\)，以及 \(u^p=1-v^p\le p(1-v)\)。当 \(u>1/2\) 时，\(v\ge2^{-1/p}>9/10\)，于是 \(u+v>7/5\)。因 \((7/5)^6>7\)，由归纳有 \((7/5)^{p-1}>p\) 对所有 \(p\ge7\) 成立。再用 \(1-v\ge u^p/p,\ 1-u\ge v^p/p\)，得
\[
 (1-u)^{1/p}+(1-v)^{1/p}\ge (u+v)/p^{1/p}>(u+v)^{1/p}.
\]
所以 \(0<U+V-W<U\)，同时确定了符号和首式的严格上界。

现证共同的整除精度。每颗 \(\ell\mid a_i\) 在两个以 \(a_i\) 为端点的边 \(j\ne i\) 上均满足 \(\ell^{p-1}\equiv1\bmod p^{2+d_j}\)，这两项无需端点非对角。若边 \(i\) 非对角，还有每颗 \(\ell\mid M_i\) 因整除 \(a_j+a_k\)，满足同一同余至 \(2+d_i\)。因此每颗 \(\ell\mid M_i\) 均满足 \(\ell^{p-1}\equiv1\bmod p^R\)。若没有最深非对角边，用两个端点边的深度最大值至少为 \(d_0\) 即足够；若有一条最深非对角边，该边看见其两个坐标端点和对面坐标的线性根。[端点和、差上的高精度同余](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md)

三个 \(a_i\) 也都同余各自 Teichmüller 提升模 \(p^R\)。仅需另验最深非对角边 \(i\) 的对面坐标 \(a_i=-M_iW_i\)。写 \(W_i=V_i^{p^{d_i}}\)，其每颗素因子均为 \(1\bmod p^2\)，从而 \(V_i\equiv1\bmod p^2,\ W_i\equiv1\bmod p^{d_i+2}\)。此处不必把 \(W_i\) 的每颗素分别提升至 \(p^{d_i+2}\)。于是
\[
 S_0\equiv\sum_i M_i^p=2\sum_i a_i
 \equiv2\sum_i a_i^p=0\pmod {p^R}.
\]
另一方面，取共同深度 \(j=d_-+1\) 的互反式，三个 \(M_i\) 在 \(\mathbf Q_p\) 都可开 \(p^{j+1}\) 次根，故各自同余其 Teichmüller 提升模 \(p^{d_-+3}\)。又 \(\sum\omega(M_i)=-\sum\omega(a_i)\equiv0\bmod p^{d_-+5}\)，故 \(p^{T_0}\mid S_0\)。[互反等式 (4)、(5) 及线性根的开根精度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

由分母定义 \(m_i=\gcd(|S_0|,|M_i|)\)。三个 \(m_i\) 两两互素且与 \(p\) 互素，所以 \(p^{T_0}\prod_i m_i\mid S_0\)。唯一偶坐标对应的 \(M_i\) 与该坐标有相同的二进赋值；素数二不能给 \(p\) 阶，故 \(2\mid\prod_i m_i\)。合并实界得 (6)。最后 \(y\ge2^{-1/p}z\)，所以 \(z-y\le(1-2^{-1/p})z<(\log2)z/p\)，得 (7)。

另有一条在**唯一最深边为对角边**时仍直接使用 \(d_+\) 的界。置 \(P=p^{d_++2}\)，恒有
\[
  2z>(6P+1)^p .
\]
若有最深非对角边，右端提高为 \((8P+1)^p\)；再若 \(P\equiv1\bmod3\)，可用 \((10P+1)^p\)。事实上以任一最深边为端点的两个坐标，其线性根分母 \(D_j,D_k\) 各含不同的素数，阶条件给它们为 \(1\bmod p\)，在最深边的端点读值则给它们为 \(1\bmod P\)。若该边非对角，其对面坐标的 \(D_i\) 也给第三颗不同的这种素。每颗都满足 \(\ell^p\le |M_i|^p<2z\)。把候选写成 \(kP+1\)，\(k>0\) 必为偶数；\(2P+1,4P+1\) 中恰有一个为三的倍数，且都大于三，所以第二颗至少为 \(6P+1\)，第三颗至少为 \(8P+1\)。在 \(P\equiv1\bmod3\) 时 \(8P+1\) 同样被三整除。

## 6. 带符号小余因子的整数加法与二进剩余

沿用上节的 \(R,T_0\)。令 \(b_i=b(a_i)\) 为式 (3) 的素幂乘积，该定义也适用于 \(p\equiv1\bmod4\)。有 \(b_i=b(M_i)\mid m_i\)，因为 \(W_i,D_i\) 都只有 \(1\bmod p\) 的素因子。对每颗 \(\ell\mid M_i,\ \ell\equiv\pm1\bmod p\)，令 \(\eta_\ell\in\{1,-1\}\) 为该符号。定义整数
\[
 h_i=\prod_{\substack{\ell\mid M_i\\\ell\equiv\pm1\ (p)}}
       (\eta_\ell\ell)^{v_\ell(M_i)},\qquad u_i=M_i/h_i,\qquad |u_i|=b_i .
\]
上节的逐素同余给 \(h_i\equiv1\bmod p^R\)，且每个 \(h_i\) 为奇数。记 \(E_0=\sum_i u_i,\ B_0=\max_i b_i\)。则 \(E_0\equiv S_0\equiv0\bmod p^R\)，又因恰有一个 \(u_i\) 为偶数，\(2p^R\mid E_0\)。

**命题五（本稿推论）。** 若 \(E_0\ne0\)，则 \(B_0\ge2p^R/3\)。对于 \(p\equiv3\bmod4\)，式 (3) 随即给出
\[
                 z\ge \tfrac14(2p^R/3)^{2p+1}.                      \tag{8}
\]
对任意 \(p\ge7\)，还有 (7) 中的 \(\prod_i m_i\ge\prod_i b_i\ge B_0\)。若 \(E_0=0\)，三个 \(b_i\) 排序成两两互素的精确整数加法三元组 \(a+b=c\)，其中 \(a,b,c>0\)。它们的每颗素因子 \(\ell\) 均须满足 \(\ell^{p-1}\equiv1\bmod p^R\)，并且
\[
 \omega(a)+\omega(b)-\omega(c)\equiv0\bmod p^{d_-+5}.              \tag{9}
\]
事实上 \(u_i\equiv M_i\bmod p\)，三项 Teichmüller 提升总和是 \(-\sum\omega(a_i)\)，整体变号不影响消失。给定 \(p,d_i\) 及 \(B_0\) 上界时，可逐素构造允许的 \(a,b,c\)，并以 \(\omega(a)\equiv a^{p^{d_-+4}}\bmod p^{d_-+5}\) 直接核查 (9)。

在精确加法分支还有一项原线性根的约束。记唯一偶根为 \(M_e\)，\(w=v_2(M_e)\)，另外两根为 \(M_j,M_k\)。则
\[
           v_2(h_j-h_k)=w,\qquad
   \sum_i u_i\,\frac{h_i-1}{p^R}\equiv0\pmod {p^{T_0-R}}.         \tag{10}
\]
证明。 \(\sum u_i=0\) 给 \(v_2(u_j+u_k)=w\)。从
\[
 M_j^p+M_k^p=M_e^p+2a_e
\]
得 \(v_2(M_j+M_k)=w+1\)：\(v_2(a_e)=w,\ pw>w+1\)，且两奇数 \(p\) 次幂和除以其和为奇数。将 \(M_j+M_k\) 写成 \(h_k(u_j+u_k)+u_j(h_j-h_k)\)；前项赋值 \(w\)，而总和赋值 \(w+1\)，故后项赋值恰是 \(w\)。第二式直接用 \(\sum u_i=0,\ p^{T_0}\mid\sum M_i\)。

特别地，若 \(p\equiv3\bmod4,\ w=1\)，上述两个奇根的真实支撑还满足
\[
 \prod_{\substack{\ell\mid M_j M_k\\ \ell\equiv\pm1\ (p)}}
       \left(\frac p\ell\right)^{v_\ell(M_jM_k)}=-1 .                \tag{11}
\]
事实上 (10) 给 \(h_jh_k\equiv-1\bmod4\)。对各因子，\((\ell/p)=\eta_\ell\) 且二次互反律给 \((p/\ell)=(-1)^{(\ell-1)/2}\eta_\ell\)，这正是有符号整数 \(\eta_\ell\ell\) 的模四非平凡字符。相乘即证。因而至少一颗出现奇数重的素 \(\ell\) 在模 \(p^R\) 为上述符号，同时 \(p\) 在该素处为二次非剩余。若两奇根的这些素全为二次剩余，便排除精确加法分支，此时必须满足 (8)。

还能把这颗素定位到指定分母。设 \(p\equiv3\bmod4,\ w=1,\ P_0=p^R\)。若 \(z\le(P_0^2/4)^p\)，则两个奇线性根的分母 \(D_j,D_k\) 中至少一个含有奇数重的素 \(\ell\)，同时满足
\[
       \ell\equiv1\bmod P_0,\qquad \ell\equiv3\bmod4,
       \qquad \operatorname{ord}_{\ell}(-M_e/M_t)=p ,
\]
其中 \(t\) 为另一奇根的下标。确实，(8) 的右端严格大于该高度上限，所以 \(E_0=0\)。式 (11) 的见证素若落在 \(m_jm_k\)，则 \(m_1m_2m_3\ge\ell\ge2P_0-1\)，式 (7) 又超过该高度上限。因此可在 \(D_jD_k\) 取见证；其为奇数重且与 \(m_jm_k\) 互素，阶 \(p\) 的定义给 \(\ell\equiv1\bmod p\)，继而提升至 \(1\bmod P_0\)。此时 \((p/\ell)=-1\) 等价于 \(\ell\equiv3\bmod4\)。若直接知道 \(\max_i m_i<2P_0/3\)，同一结论无需高度假设，由 \(B_0\le\max_i m_i\) 及 \(\ell\ge2P_0-1\) 即得。

以 \(p=3511\) 核对有限检验。界 \(B_0\le1000\) 内的素数逐颗试算，满足 \(\ell^{p-1}\equiv1\bmod p^2\) 的仅有二，故唯一可能的互素加法三元组为 \(1+1=2\)。但 \((2-\omega(2))/p^2\equiv3409\bmod3511\)，已在第三位违反 (9)。这是对同一既有有限指数的另一项核查。一般 \(p\) 的精确加法分支尚容许满足 (9)、(10) 的原素因子分配。[整数复核](verify_first_case_character_order_bounds.py)
