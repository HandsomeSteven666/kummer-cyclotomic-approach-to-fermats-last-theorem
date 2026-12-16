# 中央二阶循环提升与范数单位行

在 \(v_p(c)=4\) 时，把中央循环域 \(E/K\) 嵌入由原中央素决定的循环 \(p^2\) 次域，可以选出一个具体的范数单位类 \(x_*\)。属矩阵在 \(x_*\) 上的列，以及第三层提升障碍在 \(x_*\) 上的值，都可直接用原中央素上的二阶剩余指数计算。计算保留 \(R\) 中被 \(p\) 整除的原重数，并适用于 \(m,v,m/v\) 及其整数幂积。

## 1. 原中央字符的二阶提升

设 \(p\ge5\)、\(a^p+b^p+c^p=0\) 为假想本原解，\(v_p(c)=4\)。记 \(e=p-1\)、\(K=\mathbb Q(\zeta_p)\)、\(\zeta=\zeta_p\)。沿用 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b),\ -c=nR\) 及原中央理想 \(I_c\)，其中 \(NI_c=R\)。设 \(S=\{\ell:\ell\mid mv\}\)，\(R_0=\{\ell:\ell\mid R\}\)，二者互斥。对 \(\ell\in R_0\)，记 \(w_\ell^R=v_\ell(R)\)，并以 \(\zeta\equiv-a/b\) 选定 \(I_c\) 在其上的素 \(\mathfrak q_\ell\)。此处剩余域为 \(\mathbb F_\ell\)，用阶 \(p^2\) 的 \(\xi_{2,\ell}=-m/v\bmod\mathfrak q_\ell\) 定坐标。其 \(p\) 次幂为指定的 \(\zeta\) 剩余。记 \([u]_{j,\ell}^{R}\) 为 \(u^{(\ell-1)/p^j}\) 相对于 \(\xi_{2,\ell}^{p^{2-j}}\) 的指数，模 \(p^j\) 读取，\(j=1,2\)。

写 \(T=T_c\)，规范为 \(T\equiv1\bmod(1-\zeta)^2\) 且
\[
 T^p=\prod_{t=1}^{e}\beta_t^{d_t},\qquad
 \beta_t=(a+\zeta^t b)/(1-\zeta^t),\qquad
 d_t\equiv\omega(t)^{-1}\pmod{p^3},\qquad d_1=1 .
\]
已知 \([T]\) 在模 \(K^{\times p^2}\) 中属权重一，\(\operatorname{div}T=\sum_t d_t\sigma_t I_c\)，且 \(T\) 在 \(p\) 处是局部 \(p\) 次幂。置 \(E=K(\theta)\)，\(\theta^p=T\)，取 \(\gamma\theta=\zeta\theta\)。有效中央素为 \(S_R=\{\ell\in R_0:p\nmid w_\ell^R\}=\{\ell_1,\ldots,\ell_t\}\)，其中 \(t\ge1\)。\(E/K\) 在这些素上驯全分歧，在其余素不分歧，并在 \(p\) 处分裂。[中央选支及 \(T\) 的模 \(p^2\) 权重](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#1-原支撑与两项类群坐标) [中央循环域的分解](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#1-由中央理想确定的底域变换)

在 \(\mathbb Q\) 上定义模 \(p^2\) 的狄利克雷字符 \(\eta_2\)。约定算术 Frobenius，其在 \(\ell\in R_0\) 的局部单位 \(u\) 上取 \(-w_\ell^R[u]_{2,\ell}^{R}\)，在 \(R_0\) 外不分歧。因 \(p\) 为奇数，沿模 \(\prod_{\ell\in R_0}\ell\) 的乘法群给出的字符自动消去 \(-1\)。对素于 \(R\) 的正有理数 \(D\) 可写成
\[
             \eta_2(D)=\sum_{\ell\in R_0}w_\ell^R[D]_{2,\ell}^{R}
                                                 \pmod{p^2}.       \tag{1}
\]
左边按有理理想取字符。局部符号与此符号相反，由有理主元的整体互反得出。亦记 \(\eta_2\) 的范数拉回为 \(K\) 上的 \(\eta_2\)。在 \(\sigma_j\mathfrak q_\ell\) 的共轭坐标中，其惯性值为 \(-d_jw_\ell^R[u]_{2,\sigma_j\mathfrak q_\ell}\)。把该坐标的单位根拉回指定剩余域时得到 \(\xi_{2,\ell}^{d_j}\)，故这个值等于有理底域的局部值。约化模 \(p\) 后，这正是 \(\chi_T\) 的惯性。由于 \(E\) 是 \(K\) 与有理阿贝尔 \(p\) 次域的合成，两个字符的差降至 \(\mathbb Q\)，且在所有有限处不分歧，因而为零。

写 \(E_2/K\) 为 \(\eta_2\) 切出的扩张，令 \(\widetilde\gamma\) 由 \(\eta_2(\widetilde\gamma)=1\) 指定。有效中央素保证字符满射，故 \(E_2/K\) 循环 \(p^2\) 次，包含 \(E\)，且 \(\widetilde\gamma|_E=\gamma\)。取 \(\rho\in E_2^\times\) 使 \(\widetilde\gamma^p\rho=\zeta\rho\)，由循环扩张的 Kummer 理论可取。置
\[
 \alpha=\rho^p\in E,\qquad z=\widetilde\gamma(\rho)/\rho\in E,\qquad
 P=\prod_{j=0}^{p-1}\widetilde\gamma^j\rho .
\]
于是 \(\chi_\alpha=\eta_2|_{G_E}/p\)、\(N_{E/K}z=\zeta\)、\(\gamma\alpha/\alpha=z^p\)。同时 \(\widetilde\gamma P=\zeta P\) 表明 \(P\in E\) 且 \(P/\theta=\beta_*\in K\)。所以
\[
           N_{E/K}\alpha=T\beta_*^p,\qquad N_{E/K}\theta=T .
                                                                   \tag{2}
\]
第二个式子用 \(p\) 为奇数。

在 \(\mathfrak Q\mid\mathfrak q_\ell\) 的共轭标签 \(j\)，记 \(w=d_jw_\ell^R\)。若 \(p\nmid w\)，给局部单位作范数时，剩余单位取 \(p\) 次幂。故 \(\chi_\alpha\) 的惯性系数为 \(-w\) 模 \(p\)，即 \(v_{\mathfrak Q}(\alpha)\equiv w=v_{\mathfrak Q}(\theta)\bmod p\)。若 \(p\mid w\)，\(E/K\) 在此不分歧，剩余范数保持一阶剩余指数，故 \(\chi_\alpha\) 的惯性系数为 \(-w/p\)，而 \(v_{\mathfrak Q}(\theta)=w/p\)。在 \(R_0\) 外，因 \(E_2/E\) 不分歧，\(\alpha=\rho^p\) 的赋值均为 \(p\) 的倍数，\(\theta\) 的赋值为零。这证明两元素的除子模 \(p\) 相等。用弱逼近把 \(\rho\) 乘一个 \(E^\times\) 元素，使 \(\alpha/\theta\) 在 \(R_0\) 上为单位，且 \(\alpha\) 在 \(S\cup\{p\}\) 上为单位。于是有分式理想
\[
      I_*^\circ=\frac{\operatorname{div}\alpha-\operatorname{div}\theta}{p},
      \qquad NI_*^\circ=\operatorname{div}\beta_*,
      \qquad(\gamma-1)I_*^\circ=\operatorname{div}z .                 \tag{3}
\]
这里及下文对理想用加法记号。记 \(C=(\mathrm{Cl}(E)\{p\})_1\)，\(x_*=[I_*^\circ]_1\in C^\Gamma\)。式 (3) 表明范数单位坐标 \(\nu(x_*)=1\)。下文用的属字符、侧字符和惯性总和均具权重一，可直接作用于 (3) 再约化。对范数单位坐标而言，权重投影保持 \(N z=\zeta\)。[固定类与 \(\nu\) 的定义](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#1-范数单位坐标) [Artin 互反和范数相容，Milne 第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 属矩阵的范数单位列

对 \(\ell_i\in S_R\) 写 \(w_i^R=v_{\ell_i}(R)\)、\(\mathfrak q_i=\mathfrak q_{\ell_i}\)，令 \(t_i=T/\ell_i^{w_i^R}\)，在 \(\mathfrak q_i\) 为单位。取 \(g_i=\chi_{\ell_i}|_E\) 为原属字符，\(h_i=g_i(x_*)\)。则
\[
 \boxed{\displaystyle
      h_i=\frac e p\left(
            \sum_{\ell\in R_0,\ \ell\ne\ell_i}
                     w_\ell^R[\ell_i]_{2,\ell}^{R}
                        -[t_i]_{2,\ell_i}^{R}\right)\pmod p .}        \tag{4}
\]
除以 \(p\) 前括号在模 \(p^2\) 中计算，且属 \(p(\mathbb Z/p^2)\)。

证明时取 \(b_i,c_i\in\mathbb Z\) 满足 \(b_i w_i^R+pc_i=1\)。在唯一的 \(\mathfrak Q_i\) 上，\(\pi_i=\theta^{b_i}\ell_i^{c_i}\) 是均匀元，满足
\[
        N\pi_i=\ell_i t_i^{b_i},\qquad
                         \theta/\pi_i^{w_i^R}=t_i^{c_i}.
\]
式 (2) 给 \(N(\alpha/\theta)=\beta_*^p\)。因为这里驯全分歧，约化后 \(\alpha/\theta\) 与 \(\beta_*\) 的商是 \(p\) 次单位根。而 \(\ell_i\equiv1\bmod p^2\)，故两者有相同的一阶剩余指数。用 \(\pi_i\) 的局部 Artin 像读此指数时，\(\theta\) 的读值仅为 \(c_i[t_i]_{1,\ell_i}^{R}\)，因为驯符号在 \((\pi_i,\pi_i)\) 上为零。由范数相容，有
\[
 \begin{aligned}
 [\beta_*]_{1,\ell_i}^{R}
   &=\eta_2(\operatorname{rec}_{\mathfrak q_i}(\ell_i t_i^{b_i}))/p
                                  -c_i[t_i]_{1,\ell_i}^{R}\\
   &=\big(\eta_2(\operatorname{rec}_{\mathfrak q_i}\ell_i)
                       -[t_i]_{2,\ell_i}^{R}\big)/p\pmod p .
 \end{aligned}
\]
末式用 \(b_i w_i^R+pc_i=1\)。分子可除由 \(\eta_2\bmod p=\chi_T\) 在 \(\ell_i\) 的均匀元上给出。对有理数 \(\ell_i\) 用整体互反可知，式中 \(\eta_2(\operatorname{rec}_{\mathfrak q_i}\ell_i)\) 正是 (4) 的交叉和。

在 \(\sigma_j\mathfrak q_i\) 上，用 \(d_j w_i^R\) 代入同一均匀元计算。把该处单位 \(T/\ell_i^{d_j w_i^R}\) 拉回 \(\mathfrak q_i\) 后，其模 \(p^2\) 幂类为 \(t_i^{d_j}\)，因为 \([\sigma_j^{-1}T]=[T^{d_j}]\)，而两者的指定赋值恰好相等。此处共轭坐标的基亦是原坐标的 \(d_j\) 次幂，所以二阶指数仍为 \([t_i]_{2,\ell_i}^{R}\)。因此 \([\beta_*]_{1,\mathfrak q}\) 对 \(\mathfrak q\mid\ell_i\) 的全部 \(e\) 个标签给同值。对 \(\chi_{\ell_i}\) 和主元 \(\beta_*\) 用整体互反，\(\chi_{\ell_i}(\operatorname{div}\beta_*)\) 等于这 \(e\) 个指数之和。结合 (3) 即得 (4)。

式 (4) 中还可用 \(t_i=(T/R)\prod_{\ell\ne\ell_i}\ell^{w_\ell^R}\) 将括号写成
\[
       \sum_{\ell\in R_0,\ \ell\ne\ell_i}
           w_\ell^R\big([\ell_i]_{2,\ell}^{R}-[\ell]_{2,\ell_i}^{R}\big)
                           -[T/R]_{2,\ell_i}^{R}.                  \tag{5}
\]
特别地，若 \(R\) 只有一颗素因子 \(\ell_1\) 且 \(p\nmid w_1^R\)，则 \(h_1=-e[T/R]_{2,\ell_1}^{R}/p\)。此数非零恰当唯一类群因子长度为一。若 \(R\) 还含重数为 \(p\) 倍的素，则这些素对 (5) 的交叉和仍可能有贡献。[属矩阵与长度一判据](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#3-由原中央素计算属矩阵)

对于任何满足 \(\ell_i\equiv1\bmod p^3\) 的中央素，从 \(T^p\) 即可计算 \([t_i]_{2,\ell_i}^{R}\)：将单位 \(T^p/\ell_i^{p w_i^R}\) 约化后取 \((\ell_i-1)/p^3\) 次幂，以 \(\xi_{2,\ell_i}\) 取指数。若只有一颗有效中央素，该素必满足这个条件。确实，\(R\equiv1\bmod p^3\)，而其它中央素的 \(\ell^{w_\ell^R}\equiv1\bmod p^3\)，故 \(\ell_i^{w_i^R}\equiv1\bmod p^3\) 且 \(p\nmid w_i^R\)。

## 3. 第三层障碍的范数单位值

设 \(A=m^{k_1}v^{k_2}\)，其中 \(k_1,k_2\in\mathbb Z\)。对 \(\ell\in S\) 写
\[
 f_\ell=\operatorname{ord}_p(\ell),\quad Q_\ell=\ell^{f_\ell},
 \quad r_\ell=v_p(Q_\ell-1)\ge2,\quad w_\ell=v_\ell(A).
\]
记 \(m_{\rm s}\)、\(v_{\rm s}\) 为 \(m,v\) 的正浅部，即保留所有 \(r_\ell=2\) 的原素幂。置 \(A_{\rm s}=m_{\rm s}^{k_1}v_{\rm s}^{k_2}\)、\(B_{\rm s}=m_{\rm s}^{k_1}v_{\rm s}^{-k_2}\) 及 \(s_\ell=v_\ell(B_{\rm s})\)。沿用 \(S\) 上由 \(T\equiv\pm\xi_2^{\kappa_\ell}\) 指定的坐标，\(\kappa_\ell=-e/2\) 对 \(\ell\mid m\)，\(\kappa_\ell=e/2\) 对 \(\ell\mid v\)。在 \(r_\ell=2\) 处有 \(w_\ell=-2\kappa_\ell s_\ell/e\)。上方 \(\mathfrak Q\) 以 \(\xi_3^p=\xi_2\) 定坐标，记三阶惯性和
\[
 b_{3,A}(u)=-\sum_{\ell\in S}w_\ell\sum_{\mathfrak Q\mid\ell}[u]_{3,\mathfrak Q}
                                                       \pmod{p^3}.
\]
在 \(r_\ell\ge3\) 处，\(E/K\) 分裂，且同一底域素的 \(p\) 个上方用同一三阶坐标。在 \(r_\ell=2\) 处，\(E/K\) 惰性。前稿给出的障碍泛函为
\[
 \mathcal B_A(x)=-\Psi_A(\varpi^{p-2}x),\quad x\in C[p],\qquad
 \Psi_A(y)=-b_{3,A}(z_y)/p^2+(2/e)\chi_{B_{\rm s}}(NI_y)
                                             \quad (y\in C^\Gamma), \tag{6}
\]
其中 \(\varpi=\gamma-1\)，\((\gamma-1)I_y=\operatorname{div}z_y\)。本节计算
\[
 \boxed{\displaystyle
    \Psi_A(x_*)=
        \frac{\log(A^e)+\log(A_{\rm s}^e)}{p^3}
           +\frac2p\sum_{\ell\in R_0}w_\ell^R[B_{\rm s}]_{2,\ell}^{R}
                                                        \pmod p .}  \tag{7}
\]
两个对数在 \(p^3\mathbb Z_p\)，加权和在 \(p(\mathbb Z/p^2)\)。后者只需底域有理数在原中央素的剩余。[已有惰性判别和三阶坐标](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#2-局部第三层数据与一个全局泛函) [固定线泛函及其一般底数版本](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#2-p-阶类的范数余项与原浅素)

对 \(r_\ell=2\) 的 \(\mathfrak q\mid\ell\)，设 \(k_\ell=(Q_\ell-1)/p^2\)，\(a_{\mathfrak q}=\eta_2(\operatorname{Frob}_{\mathfrak q})\bmod p^2\)。由一阶的惰性公式，\(a_{\mathfrak q}\equiv\kappa_\ell k_\ell\bmod p\ne0\)。因此在 \(E_2/K\) 中此处亦惰性，且 \(\widetilde\gamma\) 在剩余域上是 \(Q_\ell^{a_{\mathfrak q}^{-1}}\) 次幂作用。用 (3) 的单位 \(z,\alpha\) 得
\[
   [\alpha]_{1,\mathfrak Q}=a_{\mathfrak q}\bmod p,\qquad
   [z]_{3,\mathfrak Q}
       \equiv p\,k_\ell a_{\mathfrak q}^{-1}[\alpha]_{2,\mathfrak Q}
                                                        \pmod{p^3} .\tag{8}
\]
第一式由 \(\operatorname{Frob}_{\mathfrak Q}(E_2/E)=\operatorname{Frob}_{\mathfrak q}(E_2/K)^p\) 作用于 \(\rho\)。为证第二式，取 \(d\) 为 \(a_{\mathfrak q}^{-1}\) 的非负整数代表，约化后 \(z=\rho^{Q_\ell^d-1}\)。若 \(L=(Q_\ell^p-1)/p^3\)，则 \(z^L=(\alpha^L)^{(Q_\ell^d-1)/p}\)，且 \((Q_\ell^d-1)/p\equiv p k_\ell d\bmod p^3\)。因该系数有一位 \(p\)，只需读 \([\alpha]_{2,\mathfrak Q}\) 即可保留模 \(p^3\)。在 \(r_\ell\ge3\) 的分裂处，\(\sum_{\mathfrak Q\mid\mathfrak q}[z]_{3,\mathfrak Q}=[Nz]_{3,\mathfrak q}=(Q_\ell-1)/p\bmod p^3\)。

用底域的规范二阶字符 \(\Phi_{B_{\rm s},2}\) 及其在 \(E\) 上的拉回，对 \(\operatorname{div}\alpha=pI_*^\circ+\operatorname{div}\theta\) 应用整体互反。该字符在 \(p\) 处分裂，分歧支撑包含在 \(r_\ell=2\) 的侧素中。惰性单位范数保持二阶指数，给局部惯性 \(-s_\ell[\alpha]_{2,\mathfrak Q}\)。又 \(N\operatorname{div}\theta=\operatorname{div}T\)，\(\Phi_{B_{\rm s},2}(\operatorname{div}T)=e\Phi_{B_{\rm s},2}(I_c)\)，因为 \(d_j\omega(j)=1\bmod p^2\)。所以
\[
  p\chi_{B_{\rm s}}(NI_*^\circ)+e\Phi_{B_{\rm s},2}(I_c)
          =\sum_{\ell\in S,\ r_\ell=2}s_\ell
                    \sum_{\mathfrak q\mid\ell}[\alpha]_{2,\mathfrak Q}
                                                       \pmod{p^2} . \tag{9}
\]
左边对 \(\operatorname{div}T\) 的应用是在避开侧模数的理想上取 Artin 值。

把 (8)、(9) 代入 \(p^2\Psi_A(x_*)\)。在每颗原惰性素 \(\mathfrak q\) 上，\([\alpha]_{2,\mathfrak Q}\) 的系数变成 \(p(w_\ell k_\ell a_{\mathfrak q}^{-1}+2s_\ell/e)\)。括号模 \(p\) 为零，故可将 \([\alpha]_{2,\mathfrak Q}\) 换成 \(a_{\mathfrak q}\)。此处取到的和为
\[
       p w_\ell k_\ell+(2p/e)s_\ell a_{\mathfrak q}\pmod{p^3}.
\]
首项与分裂素的范数单位项采用同一个 \((Q_\ell-1)/p\)。合并，利用
\[
  \sum_{\ell\in S}(e/f_\ell) w_\ell (Q_\ell-1)
                         \equiv\log(A^e)\pmod{p^4},\qquad
  \sum_{r_\ell=2} s_\ell\sum_{\mathfrak q\mid\ell}a_{\mathfrak q}
                         \equiv e\eta_2(B_{\rm s})\pmod{p^2},
\]
得
\[
 \Psi_A(x_*)=\frac{\log(A^e)}{p^3}
      +\frac2p\bigl(\eta_2(B_{\rm s})-\Phi_{B_{\rm s},2}(I_c)\bigr)
                                                        \pmod p .   \tag{10}
\]
第一条求和因 \(r_\ell\ge2\) 保留四位，第二条因 \(\eta_2\) 从有理底域拉回，每颗 \(\mathfrak q\) 读到 \(f_\ell\eta_2(\ell)\)。两个二阶字符的差可除以 \(p\)，因为两者模 \(p\) 同为 \(\sum_{\ell\in R_0}w_\ell^R[B_{\rm s}]_{1,\ell}^{R}\)。再对 \(T\) 用 \(\Phi_{B_{\rm s},2}\) 的主元互反，取 \(S\) 上的 \(\kappa_\ell\) 即得
\[
          \Phi_{B_{\rm s},2}(I_c)=-\frac{\log(A_{\rm s}^e)}{2p^2}
                                                          \pmod{p^2}.
\]
亦可对仅保留浅部的 \(m,v\) 分别用同一公式。删掉 \(r_\ell\ge3\) 的项保持每个 \(p\) 进对数在 \(p^3\mathbb Z_p\)。于是 \(\eta_2(B_{\rm s})\) 本身可除以 \(p\)，(10) 化为 (7)。[中央二阶互反的两个符号，式 (3)](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位)

强歧义生成元 \(x_j=[\mathfrak Q_j]_1\) 由固定素表示，可以取 \(z_{x_j}=1\)。所以
\[
          \Psi_A(x_j)=\frac2e[B_{\rm s}]_{1,\ell_j}^{R},\qquad
           \sum_j w_j^R\Psi_A(x_j)=0 .                              \tag{11}
\]
末式也从 \(\eta_2(B_{\rm s})\equiv0\bmod p\) 得出。对 \(U=m/v\)，(7) 中 \(A_{\rm s}=U_{\rm s}=m_{\rm s}/v_{\rm s}\)，\(B_{\rm s}=D_{\rm s}=m_{\rm s}v_{\rm s}\)。当惰性素的 \(w_\ell\) 均被 \(p\) 整除时，\(B_{\rm s}\) 是有理 \(p\) 次幂，两字符在 (10) 中的差为零，故恢复 \(\Psi_U(x_*)=\log(U^e)/p^3\ne0\bmod p\)。

## 4. 改变二阶提升与检验范围

按 \(\ell_j\in S_R\) 记有理模 \(p\) 字符 \(\eta_j\)，其唯一导子素是 \(\ell_j\)，局部单位值为 \(-[u]_{1,\ell_j}^{R}\)。选整数 \(a_j\)，将二阶中央提升改为
\[
                     \eta'_2=\eta_2+p\sum_{j=1}^t a_j\eta_j .
\]
则 (3) 构造的范数单位类变为 \(x_*'=x_*+e\sum_j a_j x_j\)。确实，\(K\) 上 \(\eta_j=\chi_{V_j}\) 有 Kummer 根式 \(V_j\)，其 \(\ell_j\) 各标签的赋值模 \(p\) 为 \(d_i\)，其它素的赋值被 \(p\) 整除。后一事实在 \(p\) 上亦成立，因为开根域在该处不分歧。由 \(\chi_{\alpha'}=\chi_\alpha+\sum_j a_j\chi_{V_j}|_E\) 可取 \(\alpha'=\alpha\prod_j V_j^{a_j}\) 模 \(E^{\times p}\)。全分歧后 \(\operatorname{div}_E V_j/p\) 的权重一类是 \(e x_j\)。底域理想扩张来的部分为零，因为底域类群的权重一为零。因 \(x_j\) 生成 \(C_{\rm st}=\ker\nu\)，这样得到全部 \(\nu=1\) 的固定类。具体而言，最后一列 \(h\) 改为 \(h+eG(a_j)_j\)，(7) 的值改为 \(\Psi_A(x_*)+2\sum_j a_j[B_{\rm s}]_{1,\ell_j}^{R}\)，与 (11) 相合。

令 \(\mathcal G=[G\mid h]\)，用 (4) 和原两两符号公式构造。令 \(\mathbf y_A=(\Psi_A(x_1),\dots,\Psi_A(x_t),\Psi_A(x_*))\)，用 (7)、(11) 构造。若 \(\mathbf y_A\) 在 \(\mathcal G\) 的行空间中，则 \(\Psi_A\) 在固定类上来自 \(C/\varpi C\) 的字符。于是它消去 \(\varpi^{p-2}C[p]\)，由 (6) 得第三层提升存在。此检验不需要求解范数方程或计算 \(E\) 的类群。

同一行空间条件还等价于可将下降差选成由有理根式给出的字符。这个等价适用于任意 \(pC\)。记 \(\chi_2=\Phi_{A,2}|_E\)。已有提升 \(\chi_3\) 时，在上层射线群 \(M\) 上写
\[
 \delta_A(Y)=\big(\chi_3(\gamma Y)-\chi_3(Y)\big)/p^2,\qquad
 \psi_A=\delta_A+(2/e)\chi_{B_{\rm s}}|_E .
\]
普通类群字符 \(\psi_A\) 的固定类限制为 \(\Psi_A\)。改变 \(\chi_3\) 的三阶末位会使 \(\psi_A\) 加上一个普通字符的共轭差。因此能否将 \(\psi_A\) 调成指定的属字符 \(g=\sum_i j_i g_i\)，等价于 \(\psi_A-g\) 消去 \((C/pC)^\Gamma\)。

令 \(D_\Gamma=\sum_{k=0}^{p-1}k\gamma^k\)、\(N_\Gamma=\sum_{k=0}^{p-1}\gamma^k\)。对权重一射线类 \(Y\)，取理想 \(I\) 代表，并取底域主元 \(\beta\) 使 \(NI=\operatorname{div}\beta\)。主化在张量取权重一后成立。\(N_\Gamma Y\) 由扩张到 \(E\) 的主理想 \((\beta)\) 表示。分裂处对 \(\beta\) 的三阶剩余指数相加是 \(p[\beta]_{2,\mathfrak q}\)。惰性处同式成立，因为 \((Q_\ell^p-1)/(p(Q_\ell-1))\equiv1\bmod p^2\)。故
\[
                 \chi_3(N_\Gamma Y)=-b_{3,A}(\beta)=p\chi_2(Y)
                                                               \pmod{p^3}.
\]
由 \((\gamma-1)D_\Gamma=p-N_\Gamma\) 及 \(\chi_3\bmod p^2=\chi_2\)，得 \(\delta_A(D_\Gamma Y)=0\)。又 \(\chi_{B_{\rm s}}|_E(D_\Gamma Y)=0\)，因其为范数拉回，且 \(\sum_{k=0}^{p-1}k\equiv0\bmod p\)。于是 \(\psi_A\) 消去 \(D_\Gamma C\)，所有属字符也消去此项。

逐个循环因子可见
\[
      (C/pC)^\Gamma=\operatorname{im}(C^\Gamma\to C/pC)+D_\Gamma(C/pC).
\]
长度 \(n_i\le p-1\) 时，原固定线在商中仍在。长度 \(n_i\ge p\) 时，商的长度是 \(p-1\)，其固定线由 \(D_\Gamma\equiv-\varpi^{p-2}\) 在该商中的像给出。由此只需检查 \(\psi_A\) 与 \(g\) 在 \(C^\Gamma\) 上相等，即 \(\mathbf j^{\mathsf T}\mathcal G=\mathbf y_A\)。若成立，调节提升后有
\[
                \delta_A=\chi_{B_{\rm s}^{-2/e}\prod_i\ell_i^{j_i}}^E
                              \quad\text{于模 }p .
                                                                   \tag{11a}
\]
指数按模 \(p\) 取值。反之，若 \(\delta_A\) 来自有理根式，则 \(\psi_A\) 是普通且在 \(\Gamma\) 下不变的字符，故由属字符张成，满足该行空间条件。这将原手稿的下降差判据延伸到含 \(n_i\ge p\) 的分支。[原固定线上的下降差](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#4-下降差的矩阵判据及原根理想)

当 \(\operatorname{rank}G=t-1\) 且 \(h\) 不在 \(G\) 的列空间时，所有因子长度为一，提升恒存在。当 \(\operatorname{rank}G=t-1\) 且 \(h=G b\) 时，\(x_*-\sum_j b_jx_j\) 生成固定类在属映射下的一维核，因而是唯一长度大于一的因子的固定线。对任一 \(A\) 只需读取
\[
                 \Psi_A(x_*)-\frac2e\sum_j b_j[B_{\rm s}]_{1,\ell_j}^{R}.
                                                                   \tag{11b}
\]
这个值与 \(b\) 的选择无关。它为零时提升存在；它非零时，只须判断该唯一因子的长度是否至多 \(p-2\)。

对于只有一颗有效中央素的分支，\(C_{\rm st}=0\)。若唯一因子长度 \(n_1\le p-2\)，则 (6) 给出提升；若 \(n_1\ge p-1\)，(6) 与 (7) 给出 \(U\) 的提升充要条件
\[
        \sum_{\ell\in R_0}w_\ell^R[D_{\rm s}]_{2,\ell}^{R}
          \equiv -\frac{\log(U^e)+\log(U_{\rm s}^e)}{2p^2}
                                                        \pmod{p^2}. \tag{12}
\]
这两个分支可以用实际导子 \(\ell_1\) 的圆分周期决定。设 \(F/\mathbb Q\) 是 \(\mathbb Q(\zeta_{\ell_1})\) 中的唯一 \(p\) 次域，取 \(\pi_F=N_{\mathbb Q(\zeta_{\ell_1})/F}(1-\zeta_{\ell_1})\)。令 \(P\in\mathbb F_p^p\) 为 \(\pi_F\) 在 \(p\) 上的全部 \(\log(\pi_F^e)/p\bmod p\) 值。这里 \(p\) 在 \(F\) 分裂，各值只需模 \(p^2\) 的周期。全局单位的对数像由 \(P\) 的共轭差生成，而 \(C/pC\) 的维数为 \(p-1\) 减去这个像的秩。单因子的维数为 \(\min(n_1,p-1)\)，故 \(n_1\ge p-1\) 恰当 \(P\) 为常向量。因此 **只有一颗有效中央素时，指定第三层提升存在恰当 \(P\) 非常，或 (12) 成立**。若 \(A\) 取其它幂积，则以 (7) 的零值条件替换 (12)。圆分周期的类群判别只依赖 \(E\)，所以这里也可用于原侧存在惰性阻断的分支。[单位对数像与圆分周期](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#5-提升的下降差及可计算的单位判据)

在此单有效素分支，有理型下降差存在恰当 \(h_1\ne0\) 或 \(\Psi_A(x_*)=0\)。若 \(\Psi_A(x_*)=0\)，可取 \(\delta_A=-(2/e)\chi_{B_{\rm s}}|_E\)。因此 \(n_1\ge p-1\) 时，只要有提升，就可选此下降差。若 \(2\le n_1\le p-2\) 且 \(\Psi_A(x_*)\ne0\)，提升仍存在，每个提升的下降差都无法由有理根式给出。

一般情形中，属矩阵的秩只给出长度一的因子数。若行空间检验未通过，只需进一步确定 \(\Psi_A\) 在长度至少 \(p-1\) 的固定线上是否为零。有提升时，下降差在固定线上的给定值仍须与原整数关系比较。式 (12) 本身是指定提升的条件，尚缺从费马整数关系推出独立矛盾的论证。[长度判别与提升后的下降差](SECOND_CASE_CENTRAL_GENUS_AND_TAME_NORM_DIGIT.md#4-下降差的矩阵判据及原根理想)

## 5. 与原圆分范数修正的关系

沿用 \(L_2=K(\xi_2)\) 及已有的范数修正 \(B_T,B_{B_{\rm s}}\)。后一个修正是用 \(B_{\rm s}\) 的侧支撑选支所构造的 \(Y_{B_{\rm s}}^{-D_\tau}\)，而 \(B_T\) 用原中央选支。两元素均在对方支撑处为单位。旧构造的 \(\eta_{T,2}\) 在 \(R_0\) 上的惯性与 \(\eta_2\) 相同，因为 \(\eta_{T,2}\) 在指定一次分支的根式为 \(T B_T^p\)，在那里 \(B_T\) 也是单位。二者模 \(p\) 同为 \(\chi_T\)。所以差是有理底域上只在 \(p\) 允许分歧的模 \(p\) 字符乘 \(p\)，其导子整除 \(p^2\)。在 \(\mathfrak q_i\) 上的有理均匀元 \(\ell_i\) 以及 \(S\) 上任一 \(\operatorname{Frob}_{\mathfrak q}\) 的范数都 \(1\bmod p^2\)，差字符在这些元素上为零。

在 (4) 的局部均匀元上改用根式 \(T B_T^p\)，在 (8) 的惰性素处用同一根式读 Frobenius，得到
\[
 \begin{split}
  h_i/e &=[B_T]_{1,\ell_i}^{R},\\
  \Psi_A(x_*)-\log(A^e)/p^3
       &=\frac2e\sum_{\ell\in S,\ r_\ell=2}s_\ell
                          \sum_{\mathfrak q\mid\ell}[B_T]_{1,\widetilde{\mathfrak q}} .
 \end{split}                                                       \tag{13}
\]
这里 \(\widetilde{\mathfrak q}\) 是 \(T\) 指定的侧一次分支。第二式使用 \([T]_{2,\widetilde{\mathfrak q}}=\kappa_\ell k_\ell\) 和 \(\Phi_{B_{\rm s},2}(I_c)=-\log(A_{\rm s}^e)/(2p^2)\)，于是 (10) 的二阶字符相减后只剩 \(B_T\) 的贡献。

在 \(R_0\) 上亦可直接用根式 \(B_{\rm s}(B_{B_{\rm s}})^p\) 读 \(\Phi_{B_{\rm s},2}(I_c)\)。结合 (1) 和 (10)，得到同一修正的中央读法
\[
  \Psi_A(x_*)-\log(A^e)/p^3
       =-2\sum_{\ell\in R_0}w_\ell^R[B_{B_{\rm s}}]_{1,\ell}^{R}\pmod p .
                                                                   \tag{14}
\]
因此 (7) 所用的二阶有理剩余和，同时给出已有圆分范数修正的指定整体值。式 (13) 和 (14) 通过同一二阶字符比较相等，不能作为两条独立约束。[旧二阶圆分范数构造](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#2-两种精确二阶范数)

## 6. 单导子的高斯和公式与复算

对一个导子为 \(\ell\equiv1\bmod p^3\)、在 \(p\) 分裂的 \(p\) 次有理循环域，可直接计算 (4) 的唯一范数单位列。固定 \(\zeta\bmod\ell=\xi_{2,\ell}^p\)，将一阶中央惯性定为 \(-[u]_{1,\ell}^{R}\)。取 \(\chi(a)=\zeta^{-[a]_{1,\ell}^{R}}\)，记 \(\tau(\chi)=\sum_{a=1}^{\ell-1}\chi(a)\zeta_\ell^a\)、\(T_0=\tau(\chi)^p\)。有理圆分自同构 \(\zeta_\ell\mapsto\zeta_\ell^b\) 把 \(\tau(\chi)\) 乘上 \(\chi(b)^{-1}\)，故给出 \(T_0\in K\) 及指定的 Kummer 字符。令 \(T'=\prod_{s=1}^{p-1}(\sigma_sT_0)^{c_s}\)，其中 \(c_s\equiv e^{-1}\omega(s)^{-1}\bmod p^2\)。这保持同一个模 \(p\) 根式，并使模 \(p^2\) 根式属权重一。

令 \(N=(\ell-1)/p\)。在指定底域素之上，\(\pi=\zeta_\ell-1\) 是均匀元，\(\pi^{\ell-1}/\ell\equiv-1\bmod\pi\)。将 \(\tau(\chi^{s})\) 按 \(\zeta_\ell=1+\pi\) 展开，\(\pi^j\) 的系数模 \(\ell\) 为 \(\sum_{a=1}^{\ell-1}a^{-sN}\binom aj\)。当 \(j<sN\) 时为零；当 \(j=sN\) 时为 \(-1/(sN)!\)。较低的系数被 \(\ell\) 整除，提升到 \(\pi\) 的赋值至少为 \(\ell-1>sN\)。故 \(\sigma_s T_0=\tau(\chi^s)^p\) 在指定底域素的赋值为 \(s\)，其单位部分的剩余为 \(((sN)!)^{-p}\)。因此 (4) 的交叉和为空，单位部分可用下式计算
\[
                     \prod_{s=1}^{p-1} ((sN)!)^{-p c_s}\pmod\ell .
                                                                   \tag{15}
\]
这里取 \(\eta_2\) 的唯一导子素为 \(\ell\)，其系数 \(\sum_s s c_s\equiv1\bmod p^2\)。在其它共轭素上，\(T'\) 的赋值与权重一的预期值相差 \(p^2\) 的倍数。剥去两端的实际赋值后，单位之比仍为 \(p^2\) 次幂，所以 (4) 的证明同样适用。

实际 \(R\) 若只有一颗有效素 \(\ell_1\)，但重数为 \(w_1^R\)，便可将用 (15) 算出的列乘 \(w_1^R\bmod p\)。因为实际中央生成元 \(\gamma\) 是单位重数生成元的 \((w_1^R)^{-1}\) 次幂，其范数单位坐标随之乘 \((w_1^R)^{-1}\)。在 \(C_{\rm st}=0\) 时，归一化的 \(x_*\) 因而乘 \(w_1^R\)。这给出 (4) 在单有效素情形下的另一种算法。若 \(R\) 中仍有 \(p\) 倍重数，此算法与 (5) 相等，(5) 仍保留了这些素在原二阶交叉和中的贡献。

[复算程序](verify_central_cyclic_lift_and_norm_row.py)对 \(p=5,7\) 构造剩余次数 \(1,2\) 的实际有限域及其 \(p^2\) 次扩张，检查 (8) 及其与 (9) 合并时的 360 个局部取值。另对 \(p=5,7,11,13\) 检查了 1,296 个均匀元读值及 72 个模 \(p\) 固定线算例。对 \(p=5\)、\(\ell=251,21001,28001\)，(15) 给出的属列分别为 \(4,0,4\)，同原独立圆分周期计算给出的类群长度 \(1,2,1\) 一致。这三个域是辅助算例，有限检查用于复核符号、精度及长度一判据。[独立的圆分周期复算](verify_central_base_change_lift.py)
