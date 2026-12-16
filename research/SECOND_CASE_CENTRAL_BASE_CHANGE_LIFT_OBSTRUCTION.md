# 中央循环域消去驯限制后的第三层类群障碍

在 \(v_p(c)=4\) 时，中央权重一开根给出一个由假想整数解决定的循环扩张。扩张在 \(p\) 处分裂，所有原来阻断第三层提升的素在其中恰好增加一个剩余次数。指定原重数的三阶惯性因而可以同时写下，并满足全局单位关系。要把它们延成全局字符，只需检验一个类群泛函。该泛函消去固定类以及共轭差，所以只用到权重一类群中长度大于一的循环因子。

## 1. 由中央理想确定的底域变换

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(v_p(c)=4\)。写 \(e=p-1,\ K=\mathbb Q(\zeta_p),\ \lambda=1-\zeta_p\)，并沿用
\[
   m^p=a+c,\qquad v^p=b+c,\qquad U=m/v,\qquad
   (\beta_t)=(\sigma_t I_c)^p,\qquad
   \beta_t=(a+\zeta_p^t b)/(1-\zeta_p^t),\qquad NI_c=R .
\]
有 \(m\mid b,\ v\mid a\)，且 \(mv\) 的素支撑 \(S\) 与 \(pR\) 互素。对 \(\ell\ne p\) 记 \(f_\ell=\operatorname{ord}_p(\ell)\)、\(Q_\ell=\ell^{f_\ell}\)、\(r_\ell=v_p(Q_\ell-1)\)。在 \(S\) 及 \(R\) 的支撑上均有 \(r_\ell\ge2\)，而且 \(R\equiv1\bmod p^3\) 以及 \(\log(m^e),\log(v^e)\in p^3\mathbb Z_p\)。[原重数、支撑及对数](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#4-深度四必须付出的第三位)

取 \(d_t\equiv\omega(t)^{-1}\bmod p^3\)，\(d_{p-t}=-d_t,\ d_1=1\)，并取规范的 \(T_c^p=\prod_t\beta_t^{d_t}\)，其中 \(T_c\equiv1\bmod\lambda^2\)。\(T_c\) 的模 \(p\) 幂类为权重一，且在 \(K_\lambda\) 是 \(p\) 次幂。在 \(\ell\mid R\) 的指定素 \(\mathfrak q_{\ell,1}\) 上，它的赋值为 \(w^R_\ell=v_\ell(R)\)，其余标签为 \(d_t w^R_\ell\)。由中央整数幂分支的排除，至少一个 \(w^R_\ell\) 是 \(p\) 单位。因此 \(E=K(\theta)\)、\(\theta^p=T_c\) 在 \(K\) 上是次数 \(p\) 的循环扩张。[中央一次开根](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#1-原支撑与两项类群坐标) [中央整数幂分支](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md)

令 \(\Gamma=\langle\gamma\rangle=\operatorname{Gal}(E/K)\)，其中 \(\gamma\theta=\zeta_p\theta\)。因根式权重一且 \(\mu_p\) 也是权重一，\(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 在 \(\Gamma\) 上作用平凡。于是 \(E/\mathbb Q\) 阿贝尔，相对的 \(p\) 群和素于 \(p\) 的子群给唯一分解 \(E=KF\)，其中 \(F/\mathbb Q\) 为实循环 \(p\) 次域。\(p\) 在 \(F\) 中完全分裂。\(E/K\) 的分歧恰在
\[
         S_R=\{\ell\mid R:p\nmid w^R_\ell\}
\]
的全部上方素，均为驯全分歧。这里及下文对 \(\Delta\) 用 \(E/\mathbb Q\) 中阶 \(e\) 的子群。

在 \(\ell\mid ab\) 的任一 \(\mathfrak q\) 上，\(T_c\bmod\mathfrak q=\pm\xi_2^{\kappa_\ell}\)，其中 \(\xi_2^p=\zeta_p\)，\(\kappa_\ell=-e/2\) 对 \(\ell\mid b\)，\(\kappa_\ell=e/2\) 对 \(\ell\mid a\)。因此算术 Frobenius 为
\[
     \operatorname{Frob}_{\mathfrak q}(E/K)
        =\gamma^{\,\kappa_\ell(Q_\ell-1)/p^2},                 \tag{1}
\]
指数在模 \(p\) 取值。特别地，\(r_\ell=2\) 的素在 \(E/K\) 惰性，\(r_\ell\ge3\) 的素分裂。惰性时上层剩余域大小为 \(Q_\ell^p\)，故 \(v_p(Q_\ell^p-1)=3\)。因此 \(S\) 上每颗上层素的剩余域都含阶 \(p^3\) 的单位根，且 \(E/K\) 在 \(S\) 不分歧，原赋值不变。[两种中央剩余及其坐标](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#3-三个实际理想在共同驯部分的坐标)

## 2. 局部第三层数据与一个全局泛函

记 \(M\) 为 \(E\) 对模数 \(\prod_{\mathfrak Q\mid S}\mathfrak Q\) 的射线类群的 \(p\) 部分取第 \(1\) 权重，\(C=(\mathrm{Cl}(E)\{p\})_1\)。对 \(\ell\in S\) 写 \(w_\ell=v_\ell(U)\)，可为负数。在 \(E\) 的对应剩余域取阶 \(p^3\) 的 \(\xi_{3,\mathfrak Q}\)，使 \(\xi_{3,\mathfrak Q}^p=\xi_2\) 为 (1) 的底域分支。惰性时任选这个根，分裂时在同一底域素的全部上方素用同一个根。按 \(\Delta\) 共轭转移以保持 Teichmüller 权重。这可行，因为分解群中素于 \(p\) 的因子在剩余根上给出唯一的 Teichmüller 提升。写 \([u]_{j,\mathfrak Q}\) 为模 \(p^j\) 的加法剩余指数，读值为 \(u^{(\#k_{\mathfrak Q}-1)/p^j}\) 相对于 \(\xi_{3,\mathfrak Q}^{p^{3-j}}\) 的指数。

设 \(\Phi_{U,2}\) 为底域的规范二阶字符，在 \(p\) 处分裂。它在 \(E\) 上的限制记为 \(\chi_2=\Phi_{U,2}\circ N_{E/K}\)，可在 \(M\) 上读取。指定每颗 \(\mathfrak Q\mid\ell\) 的三阶惯性为
\[
              u\longmapsto-w_\ell[u]_{3,\mathfrak Q}.
                                                               \tag{2}
\]
惰性时 \([N u]_{2,\mathfrak q}=[u]_{3,\mathfrak Q}\bmod p^2\)，因为在剩余域取范数后用指数 \((Q_\ell-1)/p^2\)，等于上层直接用指数 \((Q_\ell^p-1)/p^2\)。分裂时相容性直接成立。故 (2) 约化为 \(\chi_2\) 的惯性。

\(E\) 是 CM 域且没有 \(\mu_{p^2}\)，因为 \(E/K\) 在 \(p\) 分裂而 \(K(\mu_{p^2})/K\) 不分裂。全局单位在第 \(1\) 权重的像正是 \(\mu_p\)，因为单位和复共轭之商是单位根。因此射线类群正合列给
\[
         0\longrightarrow T\longrightarrow M\longrightarrow C
                             \longrightarrow0,              \tag{3}
\]
其中 \(T\) 是模数上剩余单位乘积的权重一 \(p\) 部分商去全局 \(\mu_p\) 的像。为使 (2) 在 \(T\) 上良定，只须验证全局 \(\zeta_p\)。惰性素上 \((Q_\ell^p-1)/p\equiv Q_\ell-1\bmod p^3\)，分裂素的同一底域坐标出现 \(p\) 次。故 (2) 对 \(\zeta_p\) 的总和为
\[
       -p\sum_{\ell\in S}(e/f_\ell)w_\ell(Q_\ell-1)/p
            \equiv-\log(U^e)\equiv0\bmod p^3 .
                                                               \tag{4}
\]
由此得到 \(b_3:T\to\mathbb Z/p^3\)。模数避开 \(p\)，而 \(p\) 上的各个局部域都有 \(\Delta\) 的完整作用。其不分歧商为平凡权重，故 \(M\) 上的权重一字符在 \(p\) 的各素完全分裂。[射线类群正合列与局部范数相容](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=159)

对 \(x\in C[p]\) 取 \(Y\in M\) 映到 \(x\)，令
\[
       \mathcal B(x)=\frac{b_3(pY)-p\chi_2(Y)}{p^2}
                                            \quad\text{于 }\mathbb F_p .
                                                               \tag{5}
\]
\(pY\in T\)，分子由模 \(p^2\) 的相容性被 \(p^2\) 整除。更换 \(Y\) 只加上 \(T\) 的一项，两个增量因 \(b_3\bmod p^2=\chi_2|_T\) 而相同。故 (5) 是线性泛函。

存在同时延拓 \(b_3\) 及完整 \(\chi_2\) 的 \(\chi_3:M\to\mathbb Z/p^3\) 当且仅当 \(\mathcal B=0\)。必要性是将 \(\chi_3\) 应用于 \(pY\)。充分性可在 \(\mathbb Q_p/\mathbb Z_p\) 中验证。把 \(b_3/p^3\) 延拓为 \(M\) 上的字符 \(\alpha\)，这总是可行，因为可除群是内射群。则 \(p\alpha-\chi_2/p^2\) 来自 \(C\)。它在 \(C[p]\) 上的值由 (5) 给出。一个有限阿贝尔 \(p\) 群的字符为 \(p\) 倍，恰当它在阶整除 \(p\) 的子群上消失，此事实逐个循环因子可验。因此可用 \(C\) 上的字符减去该差。调整后 \(p\alpha=\chi_2/p^2\)，从而 \(\alpha\) 取值在阶整除 \(p^3\) 的部分，给所需提升。

## 3. 共轭差与固定类均不进入泛函

令
\[
      D_{\mathrm s}=\prod_{\ell\mid mv,\ r_\ell=2}\ell^{v_\ell(mv)} .
\]
从 \(\log((mv)^e)\) 中减去 \(r_\ell\ge3\) 的项可见 \(\log(D_{\mathrm s}^e)\in p^3\mathbb Z_p\)。因此 \(D_{\mathrm s}\) 的普通 Kummer 字符 \(\chi_{\mathrm s}\) 在 \(p\) 处分裂，在 \(S\) 外不分歧，在 \(E\) 上可视为 \(M\) 的模 \(p\) 字符。

在惰性的 \(\ell\mid S\)，设 \(k_\ell=(Q_\ell-1)/p^2\bmod p\)。按 (1)，\(\gamma\) 在上层 \(\mu_{p^3}\) 上的作用指数是
\[
      Q_\ell^{(\kappa_\ell k_\ell)^{-1}}
                   \equiv 1+p^2\kappa_\ell^{-1}\pmod{p^3}.
\]
所以 (2) 在 \(\gamma\) 下的改变是 \(-p^2w_\ell\kappa_\ell^{-1}[u]_{1,\mathfrak Q}\)。在 \(\ell\mid m\) 有 \(w_\ell=v_\ell(m)\)、\(\kappa_\ell=-e/2\)，在 \(\ell\mid v\) 有 \(w_\ell=-v_\ell(v)\)、\(\kappa_\ell=e/2\)。两者均满足 \(w_\ell\kappa_\ell^{-1}=-(2/e)v_\ell(mv)\bmod p\)。分裂素上的 (2) 按构造相同。故在 \(T\) 上，精确的共轭差为
\[
      b_3(\gamma t)-b_3(t)=-\frac{2p^2}{e}\chi_{\mathrm s}(t)
                                               \pmod{p^3}.
                                                               \tag{6}
\]
\(\chi_2\) 是范数拉回，因而 \(\Gamma\) 不变。对 (6) 取 \(t=pY\)，右侧为零，因为 \(\chi_{\mathrm s}\) 是 \(M\) 上的模 \(p\) 字符。由 (5) 得 \(\mathcal B((\gamma-1)C[p])=0\)。

选支还可由同样的论证处理。若逐个有理素更改第三层剩余根，并在分裂的全部上方素使用相同改动，则 (2) 的改变是 \(p^2\) 倍的普通有理 Kummer 字符。其底数支撑在 \(S\)，在 \(p\) 处为局部 \(p\) 次方。因此该改动在 \(pY\) 的读值为零，\(\mathcal B\) 与这些选支无关。

现在取 \(x\in C^\Gamma\)。群环范数 \(N_\Gamma=\sum_{i=0}^{p-1}\gamma^i\) 在 \(C\) 上为零，因为它经过 \(K\) 的权重一普通类群，而该分量为零。所以 \(p x=0\)。取代表 \(Y\) 的理想 \(I\)，避开 \(S\)。以下理想和元素可在 \(\mathbb Z_p\) 张量后取 \(\omega\) 投影。由 \((\gamma-1)x=0\) 及底域权重一主化，存在在 \(S\) 为单位的 \(z,\beta\)，满足
\[
   (\gamma-1)I=\operatorname{div}z,\qquad
   N_{E/K}I=\operatorname{div}\beta,\qquad
   N_{E/K}z=\zeta_p^j \quad (j\bmod p).
\]
最后一项成立，因为该范数是底域权重一全局单位。令 \(D_\Gamma=\sum_{i=0}^{p-1}i\gamma^i\)，则 \((\gamma-1)D_\Gamma=p-N_\Gamma\)，故
\[
                   pI=\operatorname{div}(\beta z^{D_\Gamma}).
                                                               \tag{7}
\]
在 \(S\) 上读这个主理想，局部单位与理想 Artin 有相反符号。\(\beta\) 的 (2) 贡献和 \(p\chi_2(Y)\) 相消。具体地，在惰性素令 \(S_\ell=(Q_\ell^p-1)/(Q_\ell-1)\)，有 \(S_\ell/p\equiv1\bmod p^2\)，故对底域单位 \([\beta]_{3,\mathfrak Q}=p[\beta]_{2,\mathfrak q}\bmod p^3\)。在分裂素，\(p\) 个上方贡献相加也得到同一个式子。于是只需检验 \(z^{D_\Gamma}\) 的局部和。

在惰性素，乘坐标的 \(\gamma^i\) 指数为 \(1+i p^2\kappa_\ell^{-1}\bmod p^3\)。所以
\[
  [z^{D_\Gamma}]_{3,\mathfrak Q}\equiv \frac{p(p-1)}2[z]_{3,\mathfrak Q}
                  \equiv \frac{p^2(p-1)}2\,j\,k_\ell
                                                      \pmod{p^3}.
\]
第一步使用 \(p\mid\sum_i i^2\)，第二步使用 \([z]_{3,\mathfrak Q}\equiv[Nz]_{2,\mathfrak q}=[\zeta_p^j]_{2,\mathfrak q}\)。在分裂素，上方 \(p\) 个指数的和是 \(\frac{p(p-1)}2[\zeta_p^j]_{3,\mathfrak q}\)，因 \(r_\ell\ge3\) 而为零。最后惰性素的加权和含因子
\[
         \sum_{\ell\in S,\ r_\ell=2}\frac e{f_\ell}w_\ell k_\ell
                     \equiv\frac{\log(U^e)}{p^2}\equiv0\bmod p .
\]
故 (7) 的剩余贡献为零，\(\mathcal B(C^\Gamma)=0\)。综上，真正要检查的是
\[
 \boxed{\quad
        \mathcal B\ \text{在}\quad
             C[p]\big/\big((\gamma-1)C[p]+C^\Gamma\big)
        \ \text{上的一个泛函}.
 \quad}                                                        \tag{8}
\]

## 4. 由实际中央重数确定坐标数

设 \(t=|S_R|\)。记 \(j\) 为理想延拓，\(\mathcal D,\mathcal P\) 分别为分式理想群与主理想群。取 \(\mathbb Z_p\) 张量及权重一后，\(\mathcal D_E^\Gamma/j\mathcal D_K\) 在每个 \(\ell\in S_R\) 给一维。理由是这些有理素在 \(K\) 全分裂，所有上方素全分歧，贡献为一份 \(\mathbb F_p[\Delta]\)，而不分歧素的固定理想均是底域延拓。另一方面，\(\mathcal P_E^\Gamma/j\mathcal P_K\) 给 \(H^1(\Gamma,\mathcal O_E^\times)_1\)，由 Hilbert 90 的正合列得到。此项是一维的 \(H^1(\Gamma,\mu_p)\)。它进到前一个商的映射是单射，因为底域权重一类群为零。其生成元可取 \(\operatorname{div}\theta\) 的权重投影，因为 \(\gamma\theta/\theta=\zeta_p\)。

于是由固定理想表示的权重一类群有维数 \(t-1\)。若 \(\mathfrak Q_{\ell,1}\) 是 \(\mathfrak q_{\ell,1}\) 的唯一上方素，它们的投影之间恰有一条关系，系数为 \(w_\ell^R\bmod p\)。这是 \(\theta\) 在各标签上的赋值 \(d_t w_\ell^R\) 给出的关系，投影后每个有理素的共同系数另乘可逆的 \(e\)。

固定类全体与由固定理想表示的类之商，等于
\(\bigl((\mathcal O_K^\times\cap N_{E/K}E^\times)/N_{E/K}\mathcal O_E^\times\bigr)_1\)。这是歧义类的范数单位正合列。这里 \(\zeta_p\) 是元素范数。在全分歧素，它在 \(K_\mathfrak q\) 已是 \(p\) 次方，因此是局部范数。在不分歧素它是单位范数，在 \(p\) 则由分裂得到。Hasse 范数定理给全局原像。全局单位的权重一只是 \(\mu_p\)，其范数为零。因此固定类另有一个阶 \(p\) 坐标，得到 \(|C^\Gamma|=p^t\)。[歧义类正合列，Lemmermeyer 命题 1](https://arxiv.org/pdf/1309.1071#page=2) [Hasse 范数定理，Milne 第 VIII 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

群环范数 \(N_\Gamma\) 消去 \(C\)，故 \(C\) 是 \(\mathcal O=\mathbb Z_p[X]/(\Phi_p(X))\) 上的有限挠模，\(X\) 通过 \(\gamma\) 作用。取 \(\varpi=X-1\)，由 \(\mathcal O\) 是离散赋值环及固定类个数，存在正整数 \(n_i\) 使
\[
          C\simeq\bigoplus_{i=1}^{t}\mathcal O/(\varpi^{n_i}).
                                                                \tag{9}
\]
第 \(i\) 个因子的 \(C[p]\) 部分长度为 \(\min(n_i,p-1)\)，其 \(\Gamma\) 余不变量为一维。固定类在这一维中有非零像恰当 \(n_i=1\)。所以 (8) 的维数恰为 \(\#\{i:n_i>1\}\)。若所有 \(n_i=1\)，即使底域原素阻断了提升，扩到 \(E\) 后仍存在按 (2) 保原重数且在 \(p\) 处分裂的三阶提升。若只有一颗中央素的重数非 \(p\) 倍，(8) 至多一维。

## 5. 提升的下降差及可计算的单位判据

若存在上述 \(\chi_3\)，定义
\[
        \delta(y)=\frac{\chi_3(\gamma y)-\chi_3(y)}{p^2}
                                       \quad\text{于 }\mathbb F_p .
\]
式 (6) 表明 \(\delta+(2/e)\chi_{\mathrm s}\) 是 \(E\) 的权重一普通类群字符。若有原 \(r_\ell=2\) 的素的重数非 \(p\) 倍，\(\delta\) 恰在这些素的上方有驯惯性。若没有这样的素，\(\delta\) 是普通类群字符，且必非零。

为证明最后一句，若 \(\delta=0\)，则 \(\chi_3\) 在 \(\Gamma\) 下不变。取 \(G_K\) 中提升 \(\gamma\) 的 \(g\)。因为 \(\chi_3(g^p)\bmod p^2=p\Phi_{U,2}(g)\)，可在 \(\mathbb Z/p^3\) 解 \(p z=\chi_3(g^p)\)，以 \(z\) 为 \(g\) 的值使 \(\chi_3\) 延拓到 \(K\)。取权重一投影后，约化仍是完整的 \(\Phi_{U,2}\)，因为任何约化差都经过平凡权重的 \(\Gamma\) 商。延拓在 \(p\) 完全分裂，其新增分歧只可能来自 \(E/K\) 的 \(S_R\)。而 \(S_R\) 的全部有理素都满足 \(r_\ell\ge2\)。这与底域已证明的单位根非零值矛盾。[底域的第三层单位根值](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#4-深度四必须付出的第三位)

若没有原驯惯性阻断，还可直接在固定类上算出下降差。对 \(x\in C^\Gamma\)，用第 3 节的 \(I,z\) 与 \(N z=\zeta_p^j\)。此时 \(b_3\) 是底域三阶规范惯性的范数拉回，在 \(S\) 上对 \(z\) 的局部和等于底域在 \(S\) 上对 \(\zeta_p^j\) 的局部和。由整体互反及 \((\gamma-1)I=\operatorname{div}z\)，理想 Artin 值取相反符号，得到
\[
         \delta(x)= j\,\frac{\log(U^e)}{p^3}\pmod p .
                                                               \tag{10}
\]
右侧的 \(\log(U^e)/p^3\) 是 \(p\) 单位。这里 \(j\) 恰是第 4 节中固定类到范数单位商的坐标。因此下降差在由固定理想表示的类上为零，在范数单位商上非零。

在没有原驯惯性阻断的分支，还可用 \(F\) 中一个显式有限向量判断 (5)。令
\[
 V_F=\{x\in F^\times:\ v_{\mathfrak l}(x)\equiv0\bmod p
                   \text{ 对所有有限素 }\mathfrak l\}/F^{\times p}.
\]
对每个 \(p\) 上素 \(\mathfrak p\) 用 \(F_\mathfrak p=\mathbb Q_p\) 取 \(x\) 的像 \(x_{\mathfrak p}\)，除去其 \(p\) 的赋值幂得 \(x_{\mathfrak p,0}\)。定义
\[
 L_F(x)=\left(\frac{\log(x_{\mathfrak p,0}^{\,e})}{p}\bmod p\right)_{\mathfrak p\mid p}
                      \in\mathbb F_p^{\,p}.
                                                               \tag{11}
\]
权重一的普通 Kummer 字符对应权重零根式，因此用 \(\Delta\) 范数可以取 \(F^\times\) 中的代表。\(p\) 外不分歧等价于该根式的赋值被 \(p\) 整除。在 \(p\) 上，若 \(v_p(x_{\mathfrak p})\) 非 \(p\) 倍，开根域全分歧，并可用 \(x_{\mathfrak p}^{b/p}\lambda^d\) 取均匀元，其中 \(b e v_p(x_{\mathfrak p})+dp=1\)。非平凡自同构将均匀元乘 \(\zeta_p^b\)，故唯一跳跃为 \(p\)，导子指数 \(p+1\)。因此若要求在 \(p\) 杀掉第二主单位层，根式必须在各处可取单位，即全局类属于 \(V_F\)。一个有理 \(p\) 单位的局部模 \(p\) 幂类由 (11) 确定，非平凡时导子指数恰为 \(2\)。所以 (11) 测量在 \(\zeta_p\) 的局部值，差一个所有 \(p\) 上素共同的非零常数。每个 \(p\) 上局部域的非分歧 Galois 商是平凡权重，故权重一局部字符若不分歧便平凡。因此 \(\ker L_F\simeq\operatorname{Hom}(C,\mathbb F_p)\)。[有理 \(p\) 单位的导子计算](SECOND_CASE_COMMON_TAME_RAY_AND_THIRD_LIFT.md#4-深度四必须付出的第三位)

在所述分支，底域的规范 \(\Phi_{U,3}\) 已存在，且按相同选支拉回 \(E\) 后满足 (2)。在原 \(r_\ell=2\) 的惰性素，这是因为 \(w_\ell\) 被 \(p\) 整除，使模 \(p^2\) 的范数相容性足够读取模 \(p^3\)。其在 \(p\) 上的每个完备化都恰有同一个非零的末位单位根读值，且在第二主单位层为零。保持完整二阶字符及三阶驯惯性，以 \(p^2\) 倍的普通字符修正，此字符的根式必须来自 \(V_F\)。它使 \(p\) 处分裂的充要条件是 (11) 的像含规定的非零常向量。因为 \(\Gamma\) 循环置换 \(p\) 上素，\(\mathbb F_p^p\) 的不变空间正是常向量，且 \((\gamma-1)^p=0\)。从任意非零像向量反复作用 \(\gamma-1\) 可得一个非零常向量。因此
\[
     \mathcal B=0
          \quad\Longleftrightarrow\quad
                          L_F(V_F)\ne0
       \qquad\text{在没有原驯惯性阻断的分支}.
                                                               \tag{12}
\]

当 \(t=1\)，设 \(\ell_0\) 是唯一一颗中央重数非 \(p\) 倍的素。因 \(R\equiv1\bmod p^3\)，得 \(\ell_0\equiv1\bmod p^3\)。\(F/\mathbb Q\) 只在 \(\ell_0\) 分歧，故由歧义类数公式，\(F\) 的 \(p\) 类群为零。具体地，固定类个数为一，因为底域类数为一，唯一分歧指数 \(p\) 与次数 \(p\) 抵消，\(\pm1\) 都是范数。有限 \(p\) 群受 \(p\) 群作用时若非零必有非零固定元。于是 \(V_F\) 由全局单位给出。由有理射线类群，\(F\) 是 \(\mathbb Q(\zeta_{\ell_0})\) 的唯一 \(p\) 次子域。取
\[
   \pi=N_{\mathbb Q(\zeta_{\ell_0})/F}(1-\zeta_{\ell_0}),\qquad
   u=\gamma(\pi)/\pi .
                                                               \tag{13}
\]
\(\pi\) 是唯一分歧素的生成元，故 \(u\) 是单位，并生成 \(\mathcal O_F^\times\otimes\mathbb Z_p\) 作为 \(\mathcal O\)-模。证明是这单位模由狄利克雷秩及范数消失，是秩一的自由 \(\mathcal O\)-格。若 \(u\) 在 \((\gamma-1)\) 倍子格中，则 \(\pi\) 除以相应单位后为有理不变量。它在分歧素的赋值为一，违背有理数的赋值为 \(p\) 倍。这个论证在张量后仍成立，因为固定子群是 \(\gamma-1\) 的核，张量保持该核。故 (12) 可通过 (13) 的一个单位读取，而 \(\dim_{\mathbb F_p}C/pC=(p-1)-\operatorname{rank}L_F\)。

还可用同一个圆分周期判断 \(C\) 的长度是否达到 \(p\)。记 \(P\) 为 (11) 的对数公式在 \(\pi\) 上的值。虽然 \(\pi\) 在 \(\ell_0\) 有赋值，它在 \(p\) 是单位，故该向量良定。由 (13)，单位像由 \(P\) 的共轭差生成。若 \(P\ne0\)，则 \(P\) 不在其共轭差张成的空间，因为算子 \(\gamma-1\) 在 \(\mathbb F_p^p\) 上幂零。

有理数 \(\ell_0\) 的普通 Kummer 字符拉回 \(E\) 后给一个非零、\(\Gamma\) 不变的普通类群字符。它在原唯一全分歧支撑上不分歧，因为 \(\ell_0\) 的赋值在 \(E\) 中变为 \(p\)，并且在 \(p\) 处分裂。它非零，因为底域由 \(\ell_0\) 开根的字符为权重一，而 \(E/K\) 是权重零。取底域二阶 \(\Phi_{\ell_0,2}\)，其在 \(p\) 分裂，因为 \(\ell_0\equiv1\bmod p^3\)。拉回 \(E\) 后，\(\ell_0\) 上的惯性乘 \(p\)，与 \(p\chi_\pi\) 的惯性相同，因为 \(\pi\) 在这些上方素的赋值为一。两者相减即得在全部 \(p\) 外不分歧的二阶字符。保持这个模 \(p\) 字符，可用模 \(p\) 单位字符乘 \(p\) 修正 \(p\) 处分歧。必要性仍是杀掉第二主单位层，因此第 5 节的局部导子论证说明，允许的根式恰来自 \(V_F\)，此处即单位。故取得普通类群上的二阶提升当且仅当 \(P\) 在单位像中，等价于 \(P=0\)。

在 (9) 的单因子 \(\mathcal O/(\varpi^{n_1})\) 中，这条非零不变字符模 \(p\) 经过 \(C/\varpi C\)。它能升至模 \(p^2\) 当且仅当 \(C[p]\subseteq\varpi C\)，等价于 \(n_1\ge p\)。于是周期向量给出如下判别。

- \(P=0\) 时，\(n_1\ge p\)。
- \(P\) 是非零常向量时，单位像为零。由 \(\dim C/pC=p-1\) 以及上一项提升判据得 \(n_1=p-1\)。
- \(P\) 非常时，\(n_1=p-1-\operatorname{rank}L_F\)。

## 6. 证据范围及尚缺的全局关系

[复算程序](verify_central_base_change_lift.py)检查 144 个惰性有限域中的范数与群环矩，以及 2,428 个循环射线群模型的提升判据。另对 \(p=5\) 的导子 \(251,\ 21001,\ 28001\) 计算 (13) 的圆分周期模 \(25\)，所得单位对数像秩分别为 \(3,2,3\)。因此这些辅助数域的权重一类群长度分别为 \(1,2,1\)。三域均满足 \(p\) 分裂及导子为 \(1\bmod p^3\)。在导子 \(28001\) 的例子中还检验了所有 \(1-\zeta_5^i\) 逐素为五次剩余。这些算例来自固定的辅助数域，用来核验坐标的可计算性及其长度变化。

上述底域变换使用原中央理想的重数。它将原驯惯性阻断换成 (8) 上的有限类群泛函，并精确确定了任何第三层构造的下降差。后续把该泛函进一步缩到长度至少 \(p-1\) 的因子的固定线，并取得逐中央素的属矩阵。仍需用费马整数关系约束实际下降差。一般深度四和完整证明仍未闭合。[范数单位与属矩阵](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#2-p-阶类的范数余项与原浅素)
