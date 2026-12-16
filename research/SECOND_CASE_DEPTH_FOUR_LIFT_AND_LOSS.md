# 第二情形 \(v_p(c)=4\) 的提升与整除性损失

设 \(p\ge5\)。本轮排除了 \(v_p(c)=4\) 时三组非高余因子中任意两组同时为整数 \(p\) 次幂的分支。三组余因子的第四圆分位两两不同。对前稿的二次尖点互反，本文还给出从模 \(p\) 到模 \(p^2\) 的实际提升，指出要检测的两个类群坐标，并算出新一位的修正和。一般的 \(v_p(c)=4\) 仍待排除。

## 1. 借鉴的步骤

Alpöge 的公告第 8–17 项将重复 theta 提升的整除性、不同整格的比较，以及扭曲后仍留下的上同调类分开估计。Rubinstein 的解读第 I.7、III.9 节进一步写出上同调群的长度如何换算为分母代价，并区分解读中推导的步骤和引用自 Lean 的估计。Lean 与 Mathlib 社区的联合声明已核对黎曼猜想的正式命题、无额外数学假设的依赖以及独立的内核复核。本页借鉴的是逐段计算得失及投影到所需坐标的办法。以下费马推导使用圆分域、Kummer 理论与互反律。[Alpöge 公告](https://alpo.ge/remark.pdf) [Rubinstein 解读](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/zeta-paper.pdf) [Lean 与 Mathlib 核验声明](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/)

## 2. 原整数余因子的第四位

取假想本原非零整数解 \(a^p+b^p+c^p=0\)，设 \(h=v_p(c)\ge3\)，记 \(s=a+b\)、\(e=p-1\)、\(c_0=c/p^h\)。令 \(K=\mathbb Q(\zeta_p)\)、\(\lambda=1-\zeta_p\)，记 \(v_\lambda(\lambda)=1\)。两侧 \(D=a,b\) 以 \(F\) 表示另一 \(p\) 单位坐标，并置
\[
 M_D^p=D+c,\qquad -F=M_D W_D,\quad W_D>0,\qquad
 n^p=ps,\qquad -c=nR,\quad R>0.
\]
于是 \(v_p(s)=ph-1\)，\(R^p=(a^p+b^p)/(ps)\)。三组根理想为 \(J_D^p=(D+\zeta_p c)\) 及 \(I_c^p=((a+\zeta_p b)/\lambda)\)，其范数分别是 \(W_D,R\)。所有支撑素 \(\ell\) 都为 \(1\bmod p^2\)，在各指定素的重数为 \(w=v_\ell(W_D)\) 或 \(v_\ell R\)。两单位坐标的 \(e\) 次方均为 \(1\bmod p^4\)，且 \(R\equiv1\bmod p^3\)。[整数分解、支撑及第三位](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

用 \(F=s-D\) 展开 \(R^p\)，得 \(R^p/D^e\equiv1\bmod p^{ph-1}\)。事实上二项式展开除以 \(ps\) 后，线性项给 \(D^e\)，其余项都含至少一份 \(s\) 的赋值，末项 \(s^{p-1}/p\) 也满足此界。因此有
\[
 (W_D/R)^p
   =\frac{D}{D+c}\left(\frac{-F}{D}\right)^p\frac{D^e}{R^p}
   \equiv\frac{1}{1+c/D}\pmod{p^{ph-1}} .
 \tag{1}
\]
根比 \(W_D/R\equiv1\bmod p^2\)。取对数除以 \(p\)，精度从 \(ph-1\) 变为 \(ph-2\)。由 (1) 得到
\[
 \begin{aligned}
 \frac{W_D/R-1}{p^{h-1}}&\equiv-\frac{c_0}{D}\pmod p,\\
 \frac{W_a/W_b-1}{p^{h-1}}&\equiv-\frac{2c_0}{a}\pmod p,\\
 \frac{W_aW_b/R^2-1}{p^{2h-1}}&\equiv-\frac{c_0^2}{ab}\pmod p .
 \end{aligned}
 \tag{2}
\]
这些商都有定义且剩余非零。第二式使用 \(b\equiv-a\bmod p\)。第三式先乘两条 (1)，分母为 \(1+(s c+c^2)/(ab)\)。其中 \(sc\) 的赋值高于 \(2h\)，故乘积在取 \(p\) 次根前的精确深度为 \(2h\)。两条单侧线性项相消，使乘积增深 \(h\) 位，再在开根时损失一位。

在 \(h=4\) 时，式 (2) 表明 \(W_a,W_b,R\) 全为 \(1\bmod p^3\)，而三个 \((W-1)/p^3\bmod p\) 两两不同。特别地，至少两组具有非零第四位。任一组的检测只用原支撑上的加权和
\[
      (W-1)/p^2 \equiv
                  \sum_{\ell\mid W} w\,(\ell-1)/p^2\pmod{p^2}.
 \tag{3}
\]
低位为零，必须先模 \(p^2\) 求和再除以 \(p\)。若两组内每颗素都满足 \(v_p(\ell-1)+v_p(w)\ge4\)，这两组的第四位都会为零，与 (2) 矛盾。若某组的第四位非零，且该组内没有 \(v_p(\ell-1)=2,\ p\nmid w\) 的素，则必有 \(v_p(\ell-1)+v_p(w)=3\) 的素。若有前一类素，则至少有两颗，因 (3) 的低位之和为零。

**整数幂分支。** 当 \(W_D\) 为整数 \(p\) 次幂时，前稿的权重一开根取 \(j=2\)，在每个 \(\ell\mid D\) 上给出 \(\ell^e\equiv1\bmod p^3\)。若 \(W_a,W_b\) 都为整数 \(p\) 次幂，就交叉得到两个侧余因子都为 \(1\bmod p^4\)。若 \(R\) 为整数 \(p\) 次幂，旧有中央投影给出 \(R\equiv1\bmod p^4\)，且两单位坐标的每个素因子满足 \(\ell^e\equiv1\bmod p^3\)。此时只要一个侧余因子也为整数 \(p\) 次幂，该侧也为 \(1\bmod p^4\)。两种配置都与 (2) 矛盾。更一般地，若 \(W_a,W_b\) 分别是整数 \(p^{r_a},p^{r_b}\) 次幂，单组定理先给 \(h\ge r_D+3\)，允许对各侧使用 \(j=r_D+1\)。交叉后，\(W_a,W_b\) 均为 \(1\bmod p^{r_a+r_b+2}\)，所以 \(h\ge r_a+r_b+3\)。[侧投影的任意层，第 4 节](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) [中央余因子同余，式 (8)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 3. 第三阶 Artin 值的精度

对每个 \(j\) 令 \(L_j=\mathbb Q(\xi_j)\)，\(\xi_1=\zeta_p\)、\(\xi_{j+1}^p=\xi_j\)。取实范数相容列 \(P_j=\prod_{\delta\in\Delta_j}\delta(1-\xi_j)\)，其中 \(\Delta_j\) 为圆分群中阶 \(e\) 的子群。底层 \(P_1=p\)。记 \(F_P\) 为由这列构造的反共轭 \(\mathbb Z_p\) 值 Artin 字符，取算术 Frobenius。它在 \(p\) 外不分歧，模 \(p\) 为 \(p^{1/p}\) 的 Kummer 字符。因为 \(P_j\) 为 \(\Delta_j\) 所固定，\(F_P(\sigma_t g\sigma_t^{-1})=\omega(t)F_P(g)\)。可先在固定整个圆分塔的子群上逐层检查。剩余的差经过圆分商，在反共轭部分为零。[无挠范数塔与反共轭延拓](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

令 \(e_1\) 为权重一投影，\(\nu=e_1\zeta_p\) 按加法解释。由 \(\nu\equiv-\lambda\bmod\lambda^2\) 及 \(p/\lambda^e\equiv-1\bmod\lambda\)，得 \(\exp(p\nu)\equiv1+\lambda^p\bmod\lambda^{p+1}\)。置
\[
 \gamma=F_P(\operatorname{rec}_\lambda\exp(p\nu)),\qquad
 \mathcal L(X)=\sum_{\substack{k\ge1\\p\nmid k}}\frac{(-1)^{k+1}\omega(k)}{k}X^k .
\]
这里 \(\omega(k)\) 是模 \(p\) 剩余类的 Teichmüller 提升，\(k\) 在分母中是整数。由局部 Artin–Schreier 剩余式 \(Z^p-Z=1\) 与 Hilbert 符号换位，\(\gamma\equiv e\bmod p\)。记 \(G_D=(D+\zeta_p c)/(D+c)\)。由对数级数逐项投影，
\[
 e_1\log G_D=\nu\,\mathcal L(c/D).
\]
因 \(F_P\) 杀掉有理主理想，\(pF_P(J_D)=-F_P(\operatorname{rec}_\lambda G_D)\)。再利用局部对数格中 \(p\nu\) 为权重一生成元，得到精确公式
\[
                F_P(J_D)=-\gamma\,\mathcal L(c/D)/p^2 .
 \tag{4}
\]
两份 \(p\) 分别来自权重一局部格的首深度 \(p\) 和主理想关系 \(J_D^p=(D+\zeta_p c)\)。它们都在 \(\mathbb Z_p\) 中处理。若先模 \(p^3\) 取 \(pF_P(J_D)\)，在 \(h=4\) 时就会丢掉目标第三位。应至少保留模 \(p^4\)。

在 \(h=4\)，由 (4) 得
\[
        F_P(J_D)/p^2\equiv-e\,c_0/D\not\equiv0\bmod p .
 \tag{5}
\]
与 (1) 对照，底域的一个循环圆分坐标足以校准此值。对任意 \(h\ge3\)，
\[
 \gamma^{-1} F_P(J_D)-\frac{\log(W_D/R)}p
 \equiv
 \frac{\omega(2)-1}{2p^2}(c/D)^2
       \pmod{p^{2h-1}}.
 \tag{6}
\]
右式精确深度 \(2h-2\)。推导是在 (4) 和 (1) 中分别保留 \(\mathcal L(c/D)\) 与 \(\log(1+c/D)\) 的二次项。两者一次项相同，二次系数的差为 \(-(\omega(2)-1)/2\)。同理，\(F_P(J_aJ_b)\) 精确深度 \(2h-2\)，其首项除以 \(p^{2h-2}\) 后为 \(-2e\,c_0^2/(ab)\bmod p\)。因此 \(h=4\) 时单侧在模 \(p^3\) 层非零，两侧之和在模 \(p^7\) 层首次非零。

相比之下，实的范数相容**单位**列给出的反共轭字符 \(F_Y(J_D)\) 属于 \(p^3\mathbb Z_p\) 当 \(h=4\)。原因是从 \(G_D\) 的 \(\lambda\) 深度 \(4e+1\) 除去三个 \(p\) 后，首层是 \(\lambda^p\) 的不分歧根式，它与局部单位 \(Y_1\) 配对为零。仍须建立一条独立的全局互反关系，将 (5) 的非零坐标和这些零值相联系。[局部首层配对及单位多保留的一位](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#4-任意深度的反共轭分量)

### 第三圆分层的逐素读值

在 \(L_3\) 中记 \(\tau(\xi_3)=\xi_3^{1+p}\)，取整数系数 \(u_i\equiv(1+p)^{-i}\bmod p^3\)（\(i\bmod p^2\)），置 \(A=P_3^{\sum_i u_i\tau^i}\)。对原根理想的一次素 \(\mathfrak q\mid\ell\)，定义 \(s_\ell\) 满足 \((1+p)^{s_\ell}\equiv\ell\bmod p^3\)。令
\[
 E_\ell
 =P_3^{\sum_i(\ell u_i-u_{i-s_\ell})\tau^i/p^3}\in L_3^\times .
\]
指数逐项为整数。若 \(y^{p^3}=A\) 并取实根，则固定反共轭循环商的 \(\tau^{s_\ell}\) 提升把 \(y\) 送到 \(y^\ell/E_\ell\)。因为 \(p\) 在 \(K\) 的赋值为 \(e\)，其模 \(p\) 幂类不在 \([\zeta_p]\) 的直线上，在 \(L_3\) 仍非 \(p\) 次幂。故 \(F_P\bmod p^3\) 限制到固定 \(L_3\) 的子群仍满射，补群提升唯一。复共轭保持其核，且在圆分商上交换，故该提升与复共轭交换。现在可以用实根唯一性确定这个比值。在任一上方剩余域中读
\[
                   E_\ell\equiv
            \xi_3^{\,\ell F_P(\mathfrak q)} .
 \tag{7}
\]
这是底域算术 Frobenius 对 \(y\) 的作用，保留完整三位。若仅在 \(L_3\) 取通常上层 Frobenius，则在 \(\ell\equiv1\bmod p^2,\ \ell\not\equiv1\bmod p^3\) 的素上读到 \(p F_P(\mathfrak q)\)，丢一位。把所有上方素都计入范数，权重总乘 \(p^2\)。式 (7) 允许只读原来那颗素，原重数 \(w\) 直接乘上去。它是既有半线性公式对本轮反共轭第三阶字符的具体化。[原半线性公式](SECOND_CASE_BARLOW_CUBIC_RAY_AND_FROBENIUS.md#4-在非完全分裂素处读出底域普通-artin-值)

## 4. 上层开根所需的两个类群坐标

令 \(L=L_2\)，\(\Gamma=\langle\tau\rangle=\operatorname{Gal}(L/K)\)，阶 \(p\)。对 \(i\ne1\) 的奇权重，记 \(A_{M,i}=e_i\mathrm{Cl}(M)\{p\}\)（\(M=K,L\)）。考虑已在 \(K\) 构造的根 \(T=T_{i,D}\)。这里允许 \(D=c\)，此时用 \(I_D=I_c\)，在两侧用 \(I_D=J_D\)。系数取模 \(p^3\) 的 Teichmüller 代表，即在前稿基础上多一位，保持首系数 1、总和 0。于是 \(T\) 的模 \(p^2\) 类有权重 \(i\)。比较共轭的 \(p\) 次幂时，系数差为 \(p^3\) 倍，开一次根得到 \(p^2\) 倍，唯一可能的 \(\mu_p\) 相位由 \(T\equiv1\bmod\lambda^2\) 消去。在 \(h=4\) 时 \(T\) 在 \(p\) 处至少为局部 \(p^2\) 次幂。[旧稿第 2 节的开根机制](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md)

在 \(\operatorname{div}(T)\) 的每颗支撑素上指定 \(L/K\) 的一次分支，先在 \(I_D\) 的标签 \(1\) 上选，再按 \(\Delta\) 共轭选其余标签。记 \(\bar J\) 为按原赋值指定到这些分支的除子模 \(p\) 类。这样 \(\bar J\) 有权重 \(i\)，且范数为 \(\operatorname{div}(T)\bmod p\)。在标签 \(1\) 的指定一次分支，系数模 \(p\) 为原重数 \(w\)。

**提升判据。** 存在权重 \(i\) 的 \(x\in L^\times/L^{\times p}\) 满足
\[
                 \operatorname{div}(x)=\bar J\bmod p,
                 \qquad N_{L/K}x=[T]
 \tag{8}
\]
恰当以下两个坐标消失。

1. \(\bar J\) 在 \(A_{L,i}/pA_{L,i}\) 的像。
2. 选任一个满足第一式的 \(x_0\)，令 \(N x_0/[T]\) 对应于 \(a_0\in A_{K,i}[p]\)。所需坐标是 \(a_0\bmod N(A_{L,i}[p])\)。

证明是对 \(L^\times/L^{\times p}\) 取除子模 \(p\)，再取权重 \(i\)。像恰是类群模 \(p\) 映射的核。核由赋值全为 \(p\) 倍的伪单位给出。因 CM 域全局单位的奇部分只来自单位根，而该权重 \(i\ne1\)，伪单位经取根理想与 \(A_{M,i}[p]\) 同构，且这个同构与范数相容。因此 \(N x_0/[T]\) 正是这个核中的坐标；所有保持除子模 \(p\) 的改动恰经过 \(A_{L,i}[p]\) 的范数。第二个条件与 \(x_0\) 的选择无关。判据只需检验实际 \(\bar J\) 及 \(a_0\)。

在这些奇权重上，延拓 \(j:A_{K,i}\to A_{L,i}\) 单射。若一个底域理想延拓后由 \(g\) 生成，则 \(\tau g/g\) 给出全局单位的一阶上同调类。此类为零即能把生成元修成 \(\Gamma\) 固定，得到底域主理想。这给出延拓核到 \(H^1(\Gamma,\mathcal O_L^\times)\) 的单射；该群被 \(p\) 消去，所用权重没有单位成分，故核为零。于是第二个条件可直接写成
\[
                  j(a_0)\in(\tau-1)^{p-1} A_{L,i}[p].
 \tag{9}
\]
这里 \(jN=\sum_{\tau\in\Gamma}\tau=(\tau-1)^{p-1}\) 在 \(p\) 挠群上成立。在 \(\tau-1\) 的 Jordan 分解中，长度 \(p\) 的块在不变方向上已被范数覆盖。只需检查较短块中实际出现的坐标。[Kummer 的伪单位正合列与射线塔](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md)

例如取 \(i=3\)。前稿用 \(A_{K,p-3}=0\) 取得 \(T\)，适用于所有 \(p\ge5\)。若另有 \(p\nmid\operatorname{num}(B_{p-3})\)，则 Herbrand 给 \(A_{K,3}=0\)。唯一全分歧素的范数余不变量论证给 \(A_{L,3}=0\)，所以 (8) 对每个这样的选支自动可解。遇到 \(p\mid\operatorname{num}(B_{p-3})\) 时仍可使用 (8)–(9) 检验实际坐标。[权重三开根及 Kurihara 输入](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md#3-二次尖点函数在三行上的互反) [Herbrand](https://www.numdam.org/item/JMPA_1932_9_11__417_0/) [单个权重的范数余不变量](FIRST_CASE_RAMIFIED_LIFT_RECIPROCITY.md#1-实类群假设只需一个字符)

## 5. 二次尖点互反的下一位

设 (8) 已解，取代表 \(X\in L^\times\) 并记 \(D_\tau=\sum_{j=0}^{p-1} j\tau^j\)、\(B=X^{-D_\tau}\)、\(A_T=T B^p\)。由 \((\tau-1)D_\tau=p-\sum_j\tau^j\) 及 \(N X/T\in K^{\times p}\)，
\[
                    \tau A_T\equiv A_T^{1+p}\pmod{L^{\times p^2}} .
\]
故 \(L(A_T^{1/p^2})/K\) 交换，\(\tau\) 的根式作用与对 \(\mu_{p^2}\) 的作用相消。对 \(\Delta\) 而言，相对 \(L\) 的 Kummer 群有权重 \(1-i\ne0\)，而 \(\operatorname{Gal}(L/K)\) 有权重零。取 \(1-i\) 分量即可下降为 \(K\) 上的循环模 \(p^2\) 字符 \(\widetilde\chi_T\)。在 \(p\) 外，它只可能在 \(T\) 的支撑分歧，因为支撑以外 \(\operatorname{div}(X)\equiv0\bmod p\)。模 \(p\) 为 \(T\) 的原字符。此构造允许提升在 \(p\) 上分歧。

取 \(i=3\) 及平方尖点函数 \(f\)。在其定义中把 \(s_j\equiv\omega(j)^2\) 提升到模 \(p^3\)，保持对称、和为零、\(s_1=1\)，用 \(f(-1:1:0)=1\) 固定相位。前稿的主除子论证仍适用，且 \([f]\) 此时模 \(p^2\) 有权重 \(1-i=p-3\)。对于两侧线性因子统一采用 \(D+\zeta^j c\) 的标签。原有反向标签给出的乘积相同，因为 \(s_{p-j}=s_j\) 且 \(\sum_js_j=\sum_j j s_j=0\)。在 \(p\) 上，\(f^p\) 的定义归一化后深至 \(4e+1\)。取对数可在局部选择深根，任何另一根只相差 \(\mu_p\)。\(f\) 的权重不同于单位根权重 1，故相位也消失，\(f\) 是局部 \(p^2\) 次幂。因此即使 \(\widetilde\chi_T\) 在 \(p\) 分歧，主元 \(f\) 的该处互反项仍为零。

在三组原支撑的标签 \(1\) 选一个 \(L\) 上方素 \(\mathfrak Q\)，在 \(T\) 自身支撑上与 (8) 的选择一致。令 \([z]_{2,\mathfrak Q}\) 表示 \(z^{(\ell-1)/p^2}\) 相对于 \(\xi_2\) 的离散指数，\([z]_{1,\mathfrak Q}\) 为模 \(p\) 约化。每颗素下方 \(\ell\equiv1\bmod p^2\)，两者都可算。写 \(B_0=B/\ell^{v_{\mathfrak Q}(B)}\)。在所有这些指定素都有 \(v_{\mathfrak Q}(B)=0\bmod p\)。对自身支撑，这是因为 \(D_\tau\) 的恒等项系数为零，\(\operatorname{div}(X)\) 模 \(p\) 只在该选支有重数。其余两块由 \(\operatorname{div}(X)=0\bmod p\) 得到。

在 \(I_D\) 的标签 \(1\)，\(T,f\) 的赋值同为 \(w\)，\(T/f\) 的剩余是前稿 \(Q_{\rm quad}\) 的一次根，至多差一个无贡献的负号。在另两组上 \(T^p\equiv\pm1\)，所以 \([T]_{2,\mathfrak Q}\in p\mathbb Z/p^2\mathbb Z\)。对 \(f\) 用 \(\widetilde\chi_T\) 的互反。各有理素的 \(e\) 个原相位给同值，因为 \(f\) 的权重与提升字符匹配。除去公因子 \(e\)，得到
\[
 \begin{split}
 C_D &=
       \sum_{\mathfrak q\mid I_D} w[B_0]_{1,\mathfrak Q}
       +\sum_{E\ne D}\ \sum_{\mathfrak q\mid I_E}
             w\bigl([T]_{2,\mathfrak Q}/p+[B_0]_{1,\mathfrak Q}\bigr)
       \quad\text{于 }\mathbb F_p,\\
 \boxed{\ \sum_{\mathfrak q\mid I_D}w[T/f]_{2,\mathfrak Q}
           \equiv -p C_D \pmod{p^2}.\ }
 \end{split}
 \tag{10}
\]
逐素证明是驯 Hilbert 符号：在本行，值为 \(w[T/f]_2+p w[B_0]_1\)，因为底数 \(T B^p\) 的赋值与 \(w\) 模 \(p^2\) 相同。另两行的值为 \(w([T]_2+p[B_0]_1)\)。其它 \(p\) 外素同时避开两项支撑，贡献为零。这就把旧的加权模 \(p\) 消失提升到模 \(p^2\)。新的一位是明确的修正和 \(C_D\)。固定 \(T,f\) 和一次分支后，(10) 也说明这个和不随合法范数解 \(X\) 而变。

## 6. 本轮取得与待证的关系

[复算程序](verify_second_case_depth_four_lift.py) 用 504 个 \(h=3,4,5\) 的局部模型核对 (2) 及 (6) 的局部级数比较，用 18 个第三层实际有限域核对 (7) 与通常上层 Frobenius 的差别，其中九个剩余次数为 \(p\)。另在 543 个 Jordan 基向量上核对 (9) 的范数算子。局部模型及有限群计算检验公式，真实整数的原支撑和全局互反由正文推出。

原三组余因子满足 (2) 的精确深度限制，任意两组同时为整数 \(p\) 次幂的 \(h=4\) 分支已关闭。对二次尖点的互反，(8)–(9) 将上层开根缩到实际类群坐标，(10) 保留原重数并隔离了一位修正。**尚缺的全局关系**是从原整数方程控制这个修正和，并将提升后的圆分单位关系接到 (5) 的非零第三位。现有模 \(p\) 消失本身只能得到 (10) 左端被 \(p\) 整除。一般 \(h=4\) 与完整库默尔路线仍未闭合。
