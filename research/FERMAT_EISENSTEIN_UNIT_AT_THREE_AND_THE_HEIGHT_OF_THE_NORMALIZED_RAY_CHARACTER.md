# 三上显式单位、Heisenberg 提升高度与有向素的二重范数判据

取素数 \(p\ge5\)，\(F=\mathbf Q(\rho)\)，其中 \(\rho^2+\rho+1=0\)，置 \(E=F(\zeta_p),\ r=\sqrt[p]3>0,\ D=F(r),\ L=E(r)\)。记 \(\Delta=\operatorname{Gal}(L/D)\)，\(\omega\) 为其 Teichmüller 字符，\(\iota\) 在 \(F\) 上是复共轭并固定 \(r,\zeta_p\)，\(\varepsilon(\iota)=-1\)，\(\kappa=\varepsilon\omega^{-1}\)。当 \(3\in\mathbf Q_p^{\times p}\) 时，上稿将候选素 \(q\) 的三上修正 \(R_3(q)\) 化为 \(D\) 上归一化的循环射线字符 \(J_{3,\alpha}\) 在一颗次数一素的读数。本文给出固定域上的三项结论。只增大 Heisenberg 中心而保持原来的两条 \(p\) 次方向时，第二层即有群论障碍。同步提升到上三角矩阵群时，三上惯性给出有限高度。只提升 \(D\) 上原有的单一惯性方向时，一个显式全局单位给出另一有限高度。该单位的模 \(p\) 读数可以准确换回既有的二次三分和。[三上修正、非线性素导子与定向次数一素，第 5 节](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

此外，在满剩余次数第一情形端点，三上修正及共轭素的自项分别等价于两个给定元素的二重范数问题。秩一迫使其中一个指定的次数 \(p^2\) 扩张有实际的局部范数而非全局范数。最后用费马曲线上的一个显式 \(F\) 点，证明定向坐标比不存在定义在整条曲线上的纯域有理函数范数公式。

## 1. 完整非阿贝尔扩张的两种提升

本节仅设 \(H/E\) 的群是 \(U_3(\mathbf F_p)\)，且其最大阿贝尔子域包含 \(L\)。此处 \(U_3\) 表示对角元均为一的三阶上三角矩阵群。对任一 \(\mathfrak l\mid3\) 的 \(E\) 素，令 \(f=\operatorname{ord}_p(3)\)。则
\[
 N\mathfrak l=3^f,\qquad
 e_3=v_p(3^f-1)=v_p(3^{p-1}-1).
\]
确实 \(F/\mathbf Q\) 在三上全分歧，\(\mathbf Q(\zeta_p)/\mathbf Q\) 在三上不分歧。最后一个等号因 \((p-1)/f\) 与 \(p\) 互素。

**同步提升的界。** 若 \(\widetilde H/E\) 的群是 \(U_3(\mathbf Z/p^n)\)，经矩阵系数模 \(p\) 约化得到 \(H/E\)，则
\[
                                  n\le e_3 .                              \tag{1}
\]
取 \(\mathfrak l\) 的驯 \(p\) 惯性生成元的像 \(t\)。其在 \(H/E\) 阿贝尔化中的像非零，因为 \(v_{\mathfrak l}(3)=2\)，故 \(L/E\) 在此全分歧。于是 \(t\) 在提升群的阿贝尔化 \((\mathbf Z/p^n)^2\) 有一个坐标是单位，其阶为 \(p^n\)。三上野惯性为 pro-\(3\)，在这个 \(p\) 群中像平凡。算术 Frobenius 提升满足 \(g t g^{-1}=t^{3^f}\)，故在阿贝尔化有 \(t^{3^f-1}=1\)，证 (1)。对所有 \(n\) 相容的 \(U_3(\mathbf Z_p)\) 提升因此不可能。任意扩大其他素的允许分歧都保留此界。若换底域使三上剩余次数增长，则须重新计算 \(e_3\)。

**只提升中央的障碍。** 更一般地，不存在二步幂零群 \(G\) 及中心子群 \(C\simeq\mathbf Z/p^n\)（\(n\ge2\)），使 \(G/C\simeq C_p^2\)，并有满射 \(G\to U_3(\mathbf F_p)\) 将 \(C\) 满射到中心。任取 \(x,y\in G\)，有 \(x^p\in C\)，故 \([x,y]^p=[x^p,y]=1\)。循环群 \(C\) 的所有 \(p\) 挠均落在 \(pC\)，向阶 \(p\) 的中心映射时消失，于是满射的像须交换，矛盾。这一证明也适用于任意群扩张 \(1\to C\to G\to C_p^2\to1\) 只要 \(C\) 中心，因为此时自动二步幂零。

## 2. 三上纯域的一枚显式单位

令 \(\delta=1-\rho,\ k=(1-p)/2\)，并在 \(\mu_6\) 中取唯一的 \(\eta\) 使 \(\eta^p=(-\rho)^{-(p-1)/2}\)。则
\[
 \theta=\eta\delta r^k,\quad \theta^p=\delta,\qquad
 u=\frac{1-\theta}{1-\iota\theta}\in\mathcal O_D^\times .               \tag{2}
\]
由 \(\delta^2=-3\rho\) 得第二式。因 \(3\) 在 \(F\) 的赋值为二，\(D/F\) 次数为 \(p\)；\(\delta\) 的三上赋值为一，故 \(\theta\) 亦生成 \(D/F\)。于是 \(N_{D/F}(1-\theta)=1-\delta=\rho\)，同理 \(1-\iota\theta\) 的范数为 \(\rho^2\)。两者都是代数整数单位，\(\iota u=u^{-1}\)。

取 \(\sigma\in\operatorname{Gal}(L/E)\) 满足 \(\sigma r=\zeta_p r\)。\(u_j=\sigma^j u,\ 0\le j<p\)，乘积属于 \(\mu_6\)。除该关系的有理倍数外，它们在 \(L^\times/\mu(L)\) 中无有理乘法关系。确实，有理置换模 \(\mathbf Q[C_p]\) 在常数线之外的增广表示不可约。常数线落在核中，而 \(u\) 非挠，因为在一个复嵌入下 \(\iota\theta=\bar\theta\) 且 \(\operatorname{Im}\theta\ne0\)，故
\[
           |1-\zeta_p^{kj}\theta|\ne |1-\zeta_p^{kj}\bar\theta|
                                    \quad (1\le j<p).
\]
这使某个共轭的绝对值异于一，证明不可约增广表示不在核内。

设以下 \(3\in\mathbf Q_p^{\times p}\)，取唯一 \(r_p\in\mathbf Q_p\) 使 \(r_p^p=3\)。各 \(v\mid p\) 的 \(F\) 素之上，\(D\) 的非线性完成用 \(r\mapsto r_p\zeta_p\) 与 \(E_v=F_v(\zeta_p)\) 识别。令
\[
 \Lambda=e_\kappa\prod_{v\mid p}(\mathcal O_{E_v}^{\times})^{\wedge p},
 \qquad P(x)=e_\kappa(x_{v,*})_{v\mid p}
             \quad(x\in\mathcal O_D^\times).
\]
此处 \(e_\kappa\) 在非线性完成的乘积中通过 \(\Delta,\iota\) 定义。局部正规基定理与单位对数给 \(\operatorname{rank}_{\mathbf Z_p}\Lambda=1\)，因为 \(\prod E_v=\mathbf Q_p\otimes_\mathbf Q E\) 为正则表示，而当地 \(p\) 次单位根的 \(\Delta\) 权为 \(\omega\)，与 \(\omega^{-1}\) 相异。故 \(\Lambda\simeq\mathbf Z_p\)。

**整投影非零。** 对式 (2) 的单位，\(P(u)\ne0\)。更一般地，在任意非线性完成，\(\log_p u_{v,*}\) 的每个 \(\Delta\) 字符投影均非零。为此先把 \(L\) 嵌入 \(\overline{\mathbf Q}_p\)，使 \(r\mapsto r_p\)。局部单位上 \(\log_p\) 的核是单位根。因此上一段说明 \(\log_p u_1,\ldots,\log_p u_{p-1}\) 在 \(\mathbf Q\) 上无关。Brumer 的 \(p\) 进对数定理使它们在代数数域 \(\overline{\mathbf Q}\) 上亦无关。非线性完成的 \(u\) 读作 \(u_1\)，其在任一 \(\Delta\) 字符 \(\psi\) 的对数投影为
\[
          \frac1{p-1}\sum_{a=1}^{p-1}\psi(a)^{-1}\log_p u_a .
\]
系数都是代数数且非零，故上式非零。半局部 \(\iota\) 对 \(u\) 取逆，取 \(\iota\) 负部保留该值。以上论证同时覆盖 \(p\) 在 \(F\) 分裂和惰性。此处只需要一个显式单位的对数线性无关性。[Brumer，On the units of algebraic number fields，1967](https://doi.org/10.1112/S0025579300003703)

## 3. 单一惯性方向的完整射线群

在 \(D\) 的最大阿贝尔 pro-\(p\) 扩张中，要求在非线性 \(p\) 素以外均不分歧，并在非线性各素的联合单位群上杀去 \(e_\kappa\) 的核。再取 \(\iota\) 负部，所得 Galois 群记 \(X_\kappa\)。线性 \(p\) 素允许不分歧 Frobenius。射线类正合列取极限、取此惯性商并取负部，给出
\[
  0\ \longrightarrow\ \Lambda/\overline{P(\mathcal O_D^\times)}
  \ \longrightarrow\ X_\kappa\
  \longrightarrow\ \Cl(D)\{p\}^{\iota=-1}\ \longrightarrow\ 0 .           \tag{3}
\]
有限层序列是在非线性素取模任意高幂、在其它素取模一的普通射线类群序列。故左端所除是全部普通单位的像，右端也是普通类群。取逆极限时有限群的像稳定，单位像取闭包。式 (2) 使
\[
 \overline{P(\mathcal O_D^\times)}=p^h\Lambda,\qquad
               0\le h\le h_u=\max\{m:P(u)\in p^m\Lambda\}<\infty .       \tag{4}
\]
在上稿 \(J_{3,\alpha}\) 的假设下，\(J_{3,\alpha}\) 是 \(X_\kappa\) 的商。该字符对非线性素联合惯性只读取 \(\kappa\) 分量，且读取非零，故此时 \(h\ge1\)。其所有保持上述完整局部条件的阿贝尔提升均位于一个有限扩张中，次数至多
\[
                         p^{h_u}\,|\Cl(D)\{p\}^{\iota=-1}|.
\]
具体到某一个满足这些条件的循环 \(p^n\) 提升，若模 \(p\) 是 \(J_{3,\alpha}\)，该原字符已经在惯性上满射，故提升群中的惯性也满射。于是更有 \(n\le h\le h_u\)，无需乘上类数。允许其它惯性字符在高于首层的位置出现时，式 (3) 所取的商会改变。式 (1) 和 (4) 分别管制固定 \(E\) 的同步矩阵提升与固定 \(D\) 的单一惯性提升。

## 4. 首位恰给已有的二次三分和

令 \(\xi\in\mu_3\) 满足 \(\xi^p=\rho\)，\(y=\xi^p\)，在 \(\mathcal O_F/p\) 中取运算。置 \(\ell_m(X)=\sum_{j=1}^{p-1}X^j/j^m\)，\(S=\sum_{1\le j\le\lfloor p/3\rfloor}1/j^2\)。则
\[
 \begin{aligned}
  C&=\frac{\ell_2(1-\xi)}{y}-y\,\ell_2(1-\xi^{-1}) \\
   &=\frac{y\ell_1(\xi)^2/2-2\ell_2(\xi)}{1-y},\qquad
   \ell_2(\xi)=-\xi^{-p}\, S/3.                                          \tag{5}
 \end{aligned}
\]
在 \(3\in\mathbf Q_p^{\times p}\) 下，有 \(\ell_1(\xi)=0\) 且
\[
                      P(u)\in p\Lambda\quad\Longleftrightarrow\quad
                                      C=0\quad\Longleftrightarrow\quad S=0 . \tag{6}
\]

先说明该 \(C\) 给出实际单位在模 \(p\) 层的系数。线性完成中 \(\theta_0^p=1-\rho\)，故 \(\theta_0\equiv1-\xi\bmod p\)。非线性完成取 \(\theta\mapsto\theta_0\zeta_p^k\)，把 \(\zeta_p\) 写成截断的 \(e^T\)，在 \((\mathcal O_F/p)[T]/T^{p-1}\) 求单位去常数后的形式对数。其 \(T^{p-2}\) 系数是 \(-k^{p-2}C/(p-2)!\)。事实上在 \(\mathbf F_p(X)\) 中
\[
    (X\partial_X)^{p-3}\frac{X}{1-X}=\frac{\ell_2(X)}{1-X^p}
\]
可由几何级数按下标模 \(p\) 分组证明。这恰给 \(\log(1-X e^{kT})\) 所需的 Taylor 系数。截断形式对数把 \(\Delta\) 作用线性化为 \(T\mapsto aT\)；在本权的局部单位过滤中，模 \(p\) 恰有 \(U_{p-2}/U_{p-1}\) 这一层，故此系数检测 \(\Lambda/p\Lambda\)。[当地互补权及截断系数的证明，第 5 节](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

为证明 (5)，使用多项式恒等式
\[
 \ell_1(X)=\ell_1(1-X),\qquad
 \ell_1(X)^2/2=-X^p\ell_2(X)-(1-X^p)\ell_2(1-X)
 \quad\text{于 }\mathbf F_p[X].
\]
第一式来自 \(\ell_1(X)\equiv(1-X^p-(1-X)^p)/p\bmod p\)，右侧先在整数多项式中除 \(p\)。第二式两边之差的导数由第一式直接为零，次数小于 \(2p\)，在 \(0,1\) 的值都为零，故该差为零。再用倒序的 \(\ell_m(X^{-1})=(-1)^m X^{-p}\ell_m(X)\) 以及 \(1+y^{-1}=-y\)，即得 (5) 第一等式。将 \(j^{-2}\) 按 \(j\bmod3\) 分组，第零组之和为 \(S/9\)，\(j\mapsto p-j\) 将它与第 \(p\bmod3\) 组配对。总和为零，计算即得 (5) 的最后一式。最后，\(1-\xi\) 和 \(1-\xi^p\) 的平方都是 3 乘一个六次单位根，故二者在所有 \(F_v\) 处可开 \(p\) 次根。在非分歧完成 \(F_v/\mathbf Q_p\) 中，可开 \(p\) 次根的单位模 \(p^2\) 等于其剩余的 Teichmüller 提升。故 \((1-\xi)^p\equiv1-\xi^p\bmod p^2\)，前述整数多项式给 \(\ell_1(\xi)=0\)。这完成 (6)。[有限恒等式的独立复算](verify_eisenstein_unit_at_three.py)

在满剩余次数秩一分支，\(p^2\) 整除权二的整三分和，因而 (6) 首位必为零。式 (4) 的有限性给出此显式单位必在某个更高精度上检出，同时并未给出 \(h=1\) 或候选有向素在首层的 Frobenius 值。要用这些高度界排除该分支，还需从费马坐标构造一个超出相应高度的提升，或直接证明两个有向 Frobenius 项相消。

## 5. 两个有向 Frobenius 各自等价于一次全局二重范数

本节恢复上稿的第一情形端点假设，包括唯一的非 \(p\) 倍重数素 \(q=\pi\bar\pi\)、三个公共零相位、\(\operatorname{ord}_p(q)=p-1\)、\(D^+=0\) 和在 \(p\) 处深度二的 \(\chi_2\) 伪单位线 \(\alpha\)。置 \(z=\pi/\bar\pi,\ V=3^u q^d w^p\)。对于 \(s=3,\pi,V\)，设
\[
  B_s=E(\sqrt[p]s,\sqrt[p]\alpha),\qquad H_s=H_{s,\alpha}.
\]
则下表中的元素全是 \(B_s/E\) 的处处局部范数。每一行最后一列为零，当且仅当中间的元素是 \(B_s/E\) 的全局元素范数。

| \(s\) | 检验元素 \(a_s\) | 中央读数，采用上稿取向，整体符号不影响零值 |
| --- | --- | --- |
| \(3\) | \(z\) | \(2R_3(q)\) |
| \(\pi\) | \(\bar\pi\) | \(R(\pi;\bar{\mathfrak q})\) |
| \(V\) | \(z\) | \(2R_V(q)\) |

**一个类域论判据。** 设 \(B/K\) 是 \(C_p^2\) 扩张，各处分解群循环，又设 \(H/K\) 为 Heisenberg 扩张，最大阿贝尔子域为 \(B\)，且 \(H/B\) 处处不分歧。若 \(a\in K^\times\cap N_{B/K}\mathbb A_B^\times\)，取 idèle \(y\) 使 \(Ny=a\)，则
\[
 [a]\longmapsto\operatorname{Art}_{H/B}(y)
 \quad \text{给出同构}\quad
 \frac{K^\times\cap N_{B/K}\mathbb A_B^\times}{N_{B/K}B^\times}
       \ \simeq\ \operatorname{Gal}(H/B).                               \tag{7}
\]
确实，同一 \(K\) 素之上的各颗 \(B\) 素有相同的 \(H/B\) Frobenius，因为该群在 \(\operatorname{Gal}(H/K)\) 中为中心。它们对 \(K\) 也有共同的剩余次数 \(f\)。局部范数为一的 idèle 在这些素上的赋值之和为零，因乘以 \(f\) 等于其范数赋值。因 \(H/B\) 不分歧，其局部 Artin 乘积为一。全局主 idèle 同样在 Artin 核中，故映射良定。这里应用于全虚数域，无实素条件。

Tate 的范数障碍定理给左群的对偶为 \(H^3(C_p^2,\mathbf Z)\to\prod_v H^3(D_v,\mathbf Z)\) 的核；各 \(D_v\) 循环，故左群阶为 \(p\)。若 (7) 为零，选 \(\operatorname{Gal}(H/B)\) 的一个忠实字符，所得 idèle 类群字符 \(\psi:C_B\to\mathbf Q/\mathbf Z\) 在 \(N:C_B\to C_K\) 的核上为零。事实上，对核中任一类取 idèle 代表 \(y\)，\(Ny\) 是 \(K\) 的主 idèle，恰可代入 (7)。于是 \(\psi\) 穿过开且有限指数的 \(N C_B\subset C_K\)。诱导字符连续，亦可由范数在 idèle 类群上向其像为开映射得到。由于 \(\mathbf Q/\mathbf Z\) 可除，该字符延拓至 \(C_K\)；其核仍开且有限指数，因为原字符的核在 \(N C_B\) 开且有限指数。由 Artin 互反的范数相容性，\(H/B\) 将来自一个 \(K\) 上阿贝尔扩张的基变换，导致 \(H/K\) 阿贝尔，矛盾。故 (7) 非零，必是同构。[Frei–Loughran–Newton，Tate 定理 6.1](https://pure.manchester.ac.uk/ws/portalfiles/portal/55657924/HNP.pdf#page=35)

现在验证表的局部条件。在三与 \(q\) 上 \(\alpha\) 均可开根；在 \(p\) 上所有 \(s\) 可开根；其余素均不分歧，故 \(B_s/E\) 的各处分解群循环。\(H_s/B_s\) 在非野素不分歧。在 \(p\) 上归一后的中央根式的各个局部幂类为 \(k_j=k_0-j[\alpha]_v\)，其中 \(k_0\) 定义不分歧扩张。过到 \(B_s\) 后各 \(j\) 只余 \(k_0\)，故中央扩张处处不分歧。三上各 \(a_s\) 是当地 \(p\) 次幂，\(p\) 上亦然，因当地次数至多 \(p\) 都是范数。在 \(q\) 上，第一行完全分裂；第二行于 \(\bar{\mathfrak q}\) 完全分裂，在另一颗素处 \(\bar\pi\) 当地为 \(p\) 次幂；第三行当地幂类 \([z]=\pm[q]\)、\([V]=d[q]\)，在唯一可能的非平凡完成开 \(\sqrt[p]V\) 后，\(V=N\sqrt[p]V\)。其余素均取不分歧单位范数。选择 \(y\) 时可在 \(q\) 以外逐处取单位，因为 \(a_s\) 本来是单位且当地为范数。\(a_s\) 在 \(\mathfrak q_\pm\) 的赋值给表中系数，相关完成在 \(q\) 的剩余次数均为一。第一、三行共轭素的中央读数反号，与 \(v_{\mathfrak q_-}(z)=-1\) 相乘后相加。第二行只有 \(\bar{\mathfrak q}\) 一处有非零赋值。[归一化、所有当地幂类及共轭素符号，第 1、5、7 节](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

还有直接在 \(F\) 上使用的二重范数形式。写 \(D_s=F(\sqrt[p]s)\)，取 \(\operatorname{Gal}(B_s/F)\) 中一个提升 \(\Delta\) 且固定所选 \(\sqrt[p]s\) 的 Hall 补，令 \(T_s\) 为其不动域。这样的补存在，因为可对 \(\operatorname{Gal}(B_s/D_s)\) 的阶 \(p\) 正规核取补。于是 \(D_s\subset T_s,\ [T_s:D_s]=[D_s:F]=p,\ T_sE=B_s\)。对任何 \(a\in F^\times\) 有
\[
  a\in N_{B_s/E}B_s^\times
   \iff a\in N_{T_s/F}T_s^\times
   \iff \exists x\in D_s^\times:\ 
         N_{D_s/F}x=a,\quad x\in N_{T_s/D_s}T_s^\times .               \tag{8}
\]
由基变换得一个方向。反向由两条合成范数得 \(a^{p-1}\in N_{T_s/F}T_s^\times\)，又有 \(a^{p^2}=N_{T_s/F}a\)，由互素性证毕。每个 \(F\) 完成也一样，把 \(p-1\) 换成对应 \(E\) 完成的次数，并对张量积的各因子取局部范数乘积。所选 Hall 补的共轭只给 \(F\)-同构域。

因此若满次数端点的正部秩为一，上稿的 \(2R_V(q)\ne0\) 给出一个具体的 Hasse 范数障碍：\(z\) 在 \(T_V/F\) 处处是范数而非全局范数。在 \(u=0\) 时，上稿 \(R_V(q)=-d\,R(\pi;\bar{\mathfrak q})\) 还使 \(\bar\pi\) 在 \(T_\pi/F\) 有同一性质。在 \(u=1\) 时，两项之差只能保证至少一个相应二重范数问题无全局解。式 (8) 只要求有一个具有二次范数原像的 \(x\)，无需在 \(D_s\) 内主化某个预先指定的素理想。

## 6. 实际坐标比的函数域范数障碍

令 \(\mathcal C/F\) 为光滑射影曲线 \(X^p+Y^p+Z^p=0\)。在 \(Y\ne0\) 写 \(x=X/Y,\ t=Z/Y\)，置
\[
                 W=x^p-\rho,\qquad W_-=W/(\iota W).
\]
对任意 \(p\nmid m\)、\(c\in F^\times\)、\(g\in F(\mathcal C)^\times\)，\(c\,g^p W^m\) 和 \(c\,g^p W_-^m\) 都不属于
\[
                      N_{D(\mathcal C)/F(\mathcal C)}
                            D(\mathcal C)^\times .                       \tag{9}
\]
取 \(\xi,\eta\in\mu_3\) 使 \(\xi^p=\rho,\ \eta^p=\rho^2\)，则 \(P=(\xi:1:\eta)\in\mathcal C(F)\)。因 \(\partial_t(x^p+1+t^p)=p\eta^{p-1}\ne0\)，\(x-\xi\) 为 \(P\) 处的均匀元，且 \(v_P(W)=1,\ v_P(\iota W)=0\)。在常数扩张 \(D(\mathcal C)/F(\mathcal C)\) 中，\(P\) 上唯一素的剩余域为 \(D\)，剩余次数 \(p\)。每个函数范数在 \(P\) 的赋值都是 \(p\) 的倍数，但 (9) 中待检函数的赋值同余 \(m\bmod p\)。这证明该阻碍涵盖任意次数的有理函数原像。若将底域改为 \(E\)、常数扩张改为 \(L/E\)，同一 \(P\) 仍给相同结论。

该测试直接对应候选有向 \(q\)。在实际点上，以 \(\pi\) 取向使 \(\pi\mid (a^p-\rho b^p)\)，则 \(W_-(a/b)=(a^p-\rho b^p)/(a^p-\rho^2 b^p)\) 在 \(F^\times/F^{\times p}\) 中等于 \([z]^d\)。确实，两因子的公素只可在三之上，其共轭比在此的赋值为零；在其它素用 \(V=3^uq^d w^p\) 及互素性，最后用 \(F\) 类数一和 \(\mu_6=\mu_6^p\)。实际 \(z\) 是 \(D/F\) 的全局范数，因为上稿首先得到 \(z\in N_{L/E}L^\times\)，同 (8) 的互素次数下降即得。因此 \(W_-(a/b)\) 在实际点也成为这一单层范数。式 (9) 刻画了由专门化丢失的几何信息。若把三组坐标循环，未除以 \(Y^p\) 的三个因子 \(X^p-\rho Y^p,\ Y^p-\rho Z^p,\ Z^p-\rho X^p\) 在曲线上依次相差 \(\rho\) 倍，给同一零除子。全曲线上的统一有理函数范数公式因此无法直接解出 §5 所需的定向二重范数。

## 7. 二十六个实际坐标权中只有权二能改变联合范数

仍用 §5 的端点。对 \(n=2,4,\ldots,52\)，取三条实际边之一的非零伪单位幂类 \(\alpha_n=e_{\varepsilon\omega^n}[A_i-\rho\zeta_p B_i]\)，其中 \(\alpha_2=\alpha\) 允许重选生成元。它们在不同权、各自的野读数非零，故线性独立。令 \(I=\{4,6,\ldots,52\}\)，定义
\[
  K_s=E(\sqrt[p]s,\sqrt[p]{\alpha_n}:n\in I),\qquad
  \widetilde K_s=K_s(\sqrt[p]{\alpha_2}).
\]
当 \(s=3,V\) 时，\(z\) 是 \(K_s/E\) 的全局元素范数，而
\[
        z\in N_{\widetilde K_s/E}\widetilde K_s^\times
               \quad\Longleftrightarrow\quad R_s(q)=0 .                 \tag{10}
\]
当 \(s=\pi\) 且 \(p\ge107\) 时，相同结论对元素 \(\bar\pi\) 成立，右侧改为 \(R(\pi;\bar{\mathfrak q})=0\)。两个域对 \(E\) 的次数分别为 \(p^{26},p^{27}\)，因 \(s\) 在三或 \(q\) 的赋值非 \(p\) 倍，与所有伪单位方向独立。上述范数均可如 (8) 降到 \(F\) 上同次数的 Hall 补不动域。[坐标根类逐权非零的证明，第 1–3 节](FERMAT_FIRST_CASE_TWISTED_COORDINATE_ROOTS_AND_SQUARED_THIRD_SUMS.md)

首先，所有 \(\alpha_n\) 在三及 \(q\) 上均能开根。其赋值被 \(p\) 整除，在三上用 \(\iota\) 属于惯性且作用于根类为负；在 \(q\) 用 \(\Delta\) 权 \(n\) 异于赋值的零权和单位的权一。其余非野素不分歧。在 \(p\) 上 \(z,\bar\pi\) 为当地 \(p\) 次幂，且各局部合成是阿贝尔指数 \(p\) 扩张；由局部互反，所有 \(p\) 次幂均在其范数群中，即使当地次数大于 \(p\) 也成立。因此 §5 的相应元素对两个合成域都是处处局部范数。

设 \(B/E\) 为这两个合成域之一。由 Tate 定理的对偶表述，范数障碍是 \(\bigwedge^2\operatorname{Gal}(B/E)\) 的等变商。开 \(s\) 根的群方向在 \(\Delta\) 上为 \(\omega\)；对有理 \(s\)，它在 \(\iota\) 上为正。开 \(\alpha_n\) 根的方向为 \(\varepsilon\omega^{1-n}\)。当 \(s\) 有理时，要读 \(z\) 须取 \(\varepsilon\) 分量。两个 \(\alpha\) 方向的外积在 \(\iota\) 上为正；\(s\) 与 \(\alpha_n\) 的外积为 \(\varepsilon\omega^{2-n}\)，仅 \(n=2\) 合格。故 \(K_s/E\) 的相应障碍为零，\(\widetilde K_s/E\) 的相应障碍维数至多一。当 \(s=\pi\) 时只取 \(\Delta\)，\(\bar\pi\) 有平凡权；两个不同 \(\alpha_n,\alpha_m\) 的外积权为 \(2-n-m\)，在 \(p\ge107\) 时均非零。相同维数结论成立。

最后令 \(\widetilde H=H_s\widetilde K_s\)。因为 \(\widetilde K_s/E\) 阿贝尔而 \(H_s/E\) 的最大阿贝尔子域是 \(B_s\)，两者交为 \(B_s\)。所以 \(\widetilde H/E\) 仍非阿贝尔，且 \(\widetilde H/\widetilde K_s\) 是处处不分歧的中央阶 \(p\) 扩张，其字符方向与 \(H_s/B_s\) 相同。第 5 节的 idèle 论证照样给大域范数障碍到该中心的非零映射：良定性只用中央不分歧，非零性只用合成域在 \(E\) 上非阿贝尔。这两步均允许 \(\widetilde K_s/E\) 的野处分解群非循环。该非零映射等变，故在上述至多一维的指定分量上是同构。按范数的 Artin 相容性，对一个局部范数原像 \(y\) 的读数，等于 \(H_s/B_s\) 在 \(N_{\widetilde K_s/B_s}y\) 上的读数，就是 §5 对应表项。这证明 (10)。特别地，满次数秩一时，实际 \(z\) 是 \(K_V\) 的一次联合范数，添加权二的单个实际坐标根类后便失去全局原像。
