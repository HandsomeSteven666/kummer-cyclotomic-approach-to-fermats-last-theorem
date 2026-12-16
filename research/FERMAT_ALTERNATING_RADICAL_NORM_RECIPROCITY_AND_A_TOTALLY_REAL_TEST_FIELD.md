# 根类作为范数目标的交替互反与一个全实检验域

在第一情形、满剩余次数、秩一的假想本原点，写 \(F=\mathbf Q(\rho)\)、\(E=F(\zeta_p)\)、\(V=3^u q^d w^p\)，其中 \(u=0,1,\ 1\le d<p,\ q=\pi\bar\pi\)，固定 \(z=\pi/\bar\pi\) 的取向。取三个整坐标投影中任一非零方向 \(\alpha\)，其幂类属于 \(\chi_2=\varepsilon\omega^2\)，整条线由 \(p\) 决定。设 \(p\ge59\)。本文给出一个次数 \(p^2\) 的全实数域 \(P\)，使 \(q\) 在 \(P/\mathbf Q\) 处处是局部范数，并且
\[
 q\in N_{P/\mathbf Q}P^\times
 \quad\Longleftrightarrow\quad u=1\ \text{且}\ D_2(x)=0,\qquad
 x=(a/b-\rho)/(\rho^2-\rho)\bmod p .
 \tag{1}
\]
当右侧成立，三在同一个域中处处是局部范数，且无全局原像。证明只需要一个交替三线性型。三条边和三种循环放置的范数目标给出的读数因而有严格的依赖关系。[三坐标的幂类与一次矩](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md) · [有理扭曲域与有限二重对数的前置判据，§§3–4](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

## 1. 局部分解群循环时的交替性【本稿推导】

设数域 \(k\) 含给定的本原 \(p\) 次根 \(\zeta\)，\(p\ge5\) 为素数。取有限维空间 \(W\subset k^\times/k^{\times p}\)，\(J=k(\sqrt[p]W)\)，假设 \(J/k\) 的各处分解群皆循环。固定 \(\zeta\) 将 Kummer 配对写为 \(\Gamma=\operatorname{Gal}(J/k)=W^\vee\)。定义幂类代表的全局范数均指元素范数，以下证明这种性质在 \(W\) 上与代表无关。

每个 \([a]\in W\) 的代表都是 \(J/k\) 的处处局部范数。每个局部因子的次数是一或 \(p\)。若 \([a]\) 当地非零，每个局部域因子均同构于 \(k_v(\sqrt[p]a)\)，根的当地范数是 \(a\)。若 \([a]=0\) 于当地，\(a\) 为底域的 \(p\) 次幂，同样是当地范数。多个局部因子时只在一个因子取指定原像。

令 \(\mathcal K(J/k)\) 为处处局部范数模全局范数。Tate 的类域论正合列在各分解群循环时给 \(\mathcal K(J/k)\simeq H_2(\Gamma,\mathbf Z)=\bigwedge^2\Gamma\)，因为循环分解群的二阶整数同调为零。到每个子扩张的自然映射对应商群所诱导的外平方映射。[Pollio，期刊版引理 11–12，第 555–556 页](https://intlpress.com/api/bgcloud-front/resource/pdf/volume/1806164380972691458-1806164380972691458-45a63bbcd641ce9a187e5e6e8eb8dfd8.pdf#page=7)

再用双循环一次矩判据。对独立 \(b,c\in W\)，置 \(B=k(\sqrt[p]b,\sqrt[p]c),\,L=k(\sqrt[p]b)\)，令 \(\sigma\sqrt[p]b=\zeta\sqrt[p]b\)。对处处是 \(B/k\) 范数的 \(a_0\)，取 \(N_{L/k}y=a_0\)，记 \(h_w\) 为 \(B/L\) 的局部 Artin 字符。则 \(a_0\) 是全局范数当且仅当
\[
      \sum_{v\ \mathrm{split\ in}\ L}\ \sum_{j=0}^{p-1}
                   j h_{\sigma^j w}(y)=0 .
 \tag{2}
\]
每个 \(v\) 选一个 \(w\mid v\)。此判据由循环 Hasse 范数定理、Hilbert 90 与 Brauer–Hasse–Noether 正合列证明，对分歧的局部字符也成立。[一次矩判据及其证明，§2](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

取 \(a_0=g^p,\ y=g\in k^\times\)，每行恒定，\(\sum j=0\bmod p\)。故全部底域 \(p\) 次幂是每个双循环子域的全局范数。双循环商共同检出 \(\bigwedge^2\Gamma\)，而底域 \(p\) 次幂也是 \(J/k\) 的处处局部范数，故 \(k^{\times p}\subset N_{J/k}J^\times\)；若 \(\dim W\le1\)，该包含直接成立。令 \(o_J:W\to\bigwedge^2W^\vee\) 为取实际代表的范数障碍，由上述包含知它是定义良好的线性映射。置
\[
                         R(a,b,c)=o_J(a)(b,c).                         \tag{3}
\]
它双线性交替于后两项，且在线性独立的 \(b,c\) 上，\(R(a,b,c)=0\) 等价于 \(a\) 是 \(k(\sqrt[p]b,\sqrt[p]c)/k\) 的全局范数。

**命题。** \(R\) 在三项上全交替。在 (2) 取 \(a_0=b,\ y=\sqrt[p]b\)。每个分裂位置的 \(p\) 个分量用底域完成识别后，\(y\) 的值依次为 \(t\zeta^{\pm j}\)。同一行的 Artin 字符是同一个 \(h_v\)，因 \(c\in k\) 且 \(\mu_p\subset k\)。故该行的加权和为
\[
          h_v(t)\sum_j j\ \pm h_v(\zeta)\sum_j j^2=0\pmod p .
\]
第二个和在 \(p\ge5\) 为零。故 \(b\) 确为 \(B/k\) 的全局范数，从而 \(R(b,b,c)=0\)。对前两项极化给交换反号，连同后两项交换反号即证。此处一般定义只采用局部循环性，允许各输入在不同位置分歧。

## 2. 四个实际方向的完整范数核【本稿推导】

现取 \(W=\langle[V],[3],[z],[\alpha]\rangle\)，\(J=E(\sqrt[p]W)\)。前三项在 \(3,q\) 的赋值给出独立性，\(\alpha\) 在野素给新方向，故 \([J:E]=p^4\)。在 \(p\) 处只有 \(\alpha\) 的局部幂类非零；在三上只有 \([3]\) 可能非零，\([V]=u[3]\)；在两个 \(q\) 上只有同一条赋值线 \([V]=d[q],\ [z]=\pm[q]\)，且 \([3]=[\alpha]=0\)。其它非野处四项赋值模 \(p\) 都为零，故全在同一条当地不分歧根式线上。这验证了上节的局部循环性。[三处局部根类的精确计算，§1](FERMAT_FIRST_CASE_RECIPROCITY_FOR_THE_ENDPOINT_AND_THE_PRIME_THREE.md)

令 \(v,g,z_0,h\) 分别表示这四个幂类，置
\[
    A=R(h,v,z_0),\qquad B=R(h,g,z_0).
\]
前稿证明 \(\alpha\) 不是 \(E(\sqrt[p]V,\sqrt[p]z)/E\) 的全局范数，故 \(A\ne0\)。同稿还给 \(A-B=0\Longleftrightarrow D_2(x)=0\)，这里 \(D_2(x)=\sum_{k=1}^{p-1}x^k/k^2\)。这两步只使用前稿已证的投影，不需把两种坐标归一化的非零标量相互识别。取 \(\iota(\rho)=\rho^2,\ \iota(\zeta_p)=\zeta_p\)。它固定 \(v,g\)，在 \(z_0,h\) 上取负。因固定了用于定标的 \(\zeta_p\)，(3) 在 \(\iota\) 下不变，故 \(R(v,g,z_0)=R(v,g,h)=0\)。由此得到整个三线性型
\[
            R=(A v^\vee+B g^\vee)\wedge z_0^\vee\wedge h^\vee .      \tag{4}
\]
这里以与上述有序基配对的四个坐标泛函记右端，三项循环置换取正号。

由 \(x_0\in W\) 为 \(J/E\) 全局范数等价于 \(R(x_0,W,W)=0\)，得到
\[
  W\cap (N_{J/E}J^\times/E^{\times p})
       =\langle Bv-Ag\rangle .
 \tag{5}
\]
因此非零范数根类恰为同一条有理有向斜率的非零倍数。特别地，\(V,3,z\) 各自在旧域 \(K=E(\sqrt[p]V,\sqrt[p]3,\sqrt[p]z)\) 均有全局元素范数原像，因为 (4) 在 \(\langle v,g,z_0\rangle^3\) 上为零。在 \(J\) 中，\(V,z,\alpha\) 各自均无全局范数原像。三条坐标投影的非零者在 \(W\) 中只相差一个非零倍数；把目标、第一根与第二根循环换位，给的仍是 (4) 的同一个值。

固定另一个具体域 \(C=E(\sqrt[p]z,\sqrt[p]\alpha)\)。这一次把有理数本身放在范数方程右端。对任意整数 \(i,j\)，全交替性给
\[
 \begin{aligned}
  V^i3^j\in N_{C/E}C^\times
   &\quad\Longleftrightarrow\quad Ai+Bj=0\bmod p\\
   &\quad\Longleftrightarrow\quad V^i3^j\in N_{J/E}J^\times .
 \end{aligned}                                                       \tag{6}
\]
于是 \(V\) 在 \(C/E\) 处处是局部范数但无全局原像；\(V/3\) 有全局原像恰当 \(D_2(x)=0\)，并且这个原像可从整个 \(J/E\) 取得。当 \(D_2(x)=0\) 时，(5) 恰为 \(\langle[V/3]\rangle\)。式 (6) 给出了与野处有限和直接对应的全局元素范数。

## 3. 两个全实域的合成与有理素判据【本稿推导】

令 \(E_z=E(\sqrt[p]z),\ E_h=E(\sqrt[p]\alpha)\)。两者在 \(\mathbf Q\) 上正规，因为两根式线都在外部群 \(G_0=\operatorname{Gal}(E/\mathbf Q)\) 下稳定。\(E_z/E\) 与 \(E_h/E\) 线性无交。两者的 \(\mathbf Q\)-Galois 群中各为正规 \(C_p\) 选一个 Hall 补，两个补经限制分别同构 \(G_0\)。它们在纤维积 \(\operatorname{Gal}(C/\mathbf Q)\) 中的对角补固定域为 \(P\)，并有
\[
             P=P_zP_\alpha,\qquad [P:\mathbf Q]=p^2,\qquad PE=C .
\]
这里 \(P_z,P_\alpha\) 分别是两个补的次数 \(p\) 固定域，两个域均包含在 \(P\) 中，且其合成与 \(E\) 合成给出次数 \(p^2\) 的 \(C/E\)，故所列次数与等式成立。\(P_\alpha\) 可按 \(p\) 的非零权二线一次选定，其余选取给出共轭域。两根方向的 Galois 字符分别为 \(\varepsilon\omega,\varepsilon\omega^{-1}\)，实际复共轭在二者上都为正。它在整个 Galois 群中为中心元：补交换，而实际复共轭是其在 \(G_0\) 中像的唯一阶二提升，因为它作用于正规 \(p\) 群平凡，且 \(p\) 为奇数。故 \(P\) 的所有嵌入均实。

可用显式实域作第一因子。取 \(\beta^p=z\)，它是模长一的复数。令
\[
  \theta=\beta+\beta^{-1},\quad P_z=\mathbf Q(\theta),\quad
  D_0(T)=2,\quad D_1(T)=T,\quad D_{n+1}(T)=T D_n(T)-D_{n-1}(T).
\]
则 \(D_p(\theta)=z+z^{-1}=(\pi^2+\bar\pi^2)/q\in\mathbf Q\)。\(E_z/E\) 给 \(\theta\) 的 \(p\) 个候选共轭全异，因为两项相等将使相应的 \(\zeta_p^i\beta,\zeta_p^j\beta\) 相同或互逆，而 \(\beta^2\) 不是单位根。因为 \(D_p(T)-(z+z^{-1})\) 是次数 \(p\) 的有理多项式，而上述轨道已经有 \(p\) 项，故 \([\mathbf Q(\theta):\mathbf Q]=p\)。将对应补与选定的 \(P_\alpha\) 配对即得上述 \(P\)。

任一有理数 \(r\) 的局部与全局范数问题，在 \(P/\mathbf Q\) 与 \(C/E\) 等价。一个方向由基变换得到；反向由传递性得 \(r^{[E:\mathbf Q]}\) 是 \(P/\mathbf Q\) 范数，而 \(r^{p^2}\) 是显然的范数。两指数互素，故 \(r\) 是范数。逐处对 \(\mathbf Q_\ell\) 的有限 étale 代数用同一证明，同时取遍全部 \(E\) 上素。因此 \(\mathbf Q^{\times p}\subset N_{P/\mathbf Q}P^\times\)。在有理数的范数商中用 \([V]=u[3]+d[q]\)，以 (6) 对 \(q\) 求值正比于 \(A-uB\)。若 \(u=0\) 此值非零；若 \(u=1\) 则恰在 \(D_2(x)=0\) 时为零。这证明 (1)。在 \(u=1,\ D_2(x)=0\) 时 \(B=A\ne0\)，故 3 不是同一个域的全局范数。两素各自的局部可解性由第 1、2 节和互素次数下降同时得到。即使不知 \(u\) 和有限和，也至少有一颗 \(3,q\) 在这个全实域上违反 Hasse 范数原理。

## 4. 完整障碍群与逐处的整原像

基变换把 \(\mathcal K(P/\mathbf Q)\) 注入 \(\mathcal K(C/E)\)，单射性即第 3 节的互素指数论证。后者为 \(C_p\)，而 \(V\) 在前者中已有非零类。因此
\[
                       \mathcal K(P/\mathbf Q)=\langle[V]\rangle\simeq C_p .
 \tag{7}
\]
此式对全部处处局部范数成立。实际的两个有理素 \(3,q\) 生成这个群，因为 \(V=3^u q^d w^p\)，而 \(w^p\) 已是全局范数。

对 \(3,q,V\)，每个有限位置更可取**整的**当地原像。为见此，将 \(C/\mathbf Q\) 的群写为 \(U\rtimes G_0,\ U=\operatorname{Gal}(C/E)\simeq\mathbf F_p^2\)，相对 \(P\) 的陪集集即 \(U\)，群按仿射变换作用。取任一分解群 \(D\)。由于 \(C/E\) 局部循环且 \(G_0\) 的阶素于 \(p\)，\(D\cap U\) 为阶一或 \(p\) 的正规 Sylow 子群。为它取一个 Hall 补，补对 \(U\) 的作用有不动点，因为可在 \(\mathbf F_p^2\) 中平均任一点的轨道。该点在 \(D\) 下的轨道大小为一或 \(p\)，所以 \(P\) 至少有一个相应次数的局部因子。

在三，\(C/E\) 当地完全分裂，故此论证给出 \(\mathbf Q_3\) 因子。在 \(q\)，\(D\cap U\) 的阶为 \(p\)，且完全来自 \(z\) 的驯惯性；\(E/\mathbf Q\) 在 \(q\) 不分歧。该平移群在所取轨道上传递，故所得 \(p\) 次局部因子全分歧、剩余次数一。当地均匀元的范数为 \(q\) 乘一个单位，且 \(p\nmid q-1\) 使所有 \(\mathbf Z_q^\times\) 单位均为当地 \(p\) 次幂，故 \(q\) 与一切整单位均有整范数原像。两者相乘也给出 \(V\) 的整原像。在 \(p\)，三个目标均为 \(\mathbf Q_p^\times\) 的 \(p\) 次幂，因为它们在 \(E_v\) 是 \(p\) 次幂而 \([E_v:\mathbf Q_p]\) 素于 \(p\)。其根都是单位，故取上述一次或 \(p\) 次局部因子即可。其余有限素均不分歧，单位范数满射；若该素整除 \(V\)，目标赋值为 \(p\) 的倍数，仍可在所取一次或 \(p\) 次因子以非负赋值取得。所有未指定因子取一。于是 (1) 的每个反向分支均给一个有理素，它在 \(P/\mathbf Q\) 的每个有限处都有整范数原像，却没有全局元素原像。

## 5. 普通理想类群上由绝对范数给出的商

在 \(p\) 处还有一项对所有有理数的结论。对 \(r\in\mathbf Q_p^\times\)，每个 \(v\mid p\) 的当地 Hilbert 符号 \((r,\alpha)_{E_v,p}\) 为一。确实 \(\operatorname{Gal}(E_v/F_{v\cap F})\) 包含完整的 \(\Delta\)，\(r\) 被它固定，\([\alpha]\) 以 \(\omega^2\) 变换，而符号值以 \(\omega\) 变换；选 \(\omega(\delta)\ne1\) 即得。\(C/E\) 的当地扩张仅由 \(\sqrt[p]\alpha\) 给出，所以所有 \(r\) 都是当地范数。用第 3 节的局部互素次数下降，得到 \(P/\mathbf Q\) 在 \(p\) 处的范数像为整个 \(\mathbf Q_p^\times\)。在三与 \(q\) 也有整个当地乘法群作为像，在其余有限位全部底域单位均为范数。

于是绝对理想范数给出满射
\[
 \mathrm{Cl}(P)\Big/
 \big(j_z\mathrm{Cl}(P_z)\,j_\alpha\mathrm{Cl}(P_\alpha)\big)
                 \ \longrightarrow\ \mathcal K(P/\mathbf Q)=C_p,        \tag{8}
\]
其中 \(j_z,j_\alpha\) 为普通理想类的延拓。事实上每个分式理想 \(\mathfrak a\) 的正有理范数 \(r=N\mathfrak a\) 处处是局部元素范数。先在当地各因子选具有 \(\mathfrak a\) 指定赋值的元素，其范数与 \(r\) 只差底域单位，上述单位范数满射使之可修正。无穷处在全实因子中可放入 \(r\)。主理想对应的绝对值不影响商，因为 \(-1\) 是奇次扩张的范数。反向，给任一正的处处局部范数取一组 idèle 原像，其除子的理想范数正是该有理数，故满射。两个子域的延拓理想的绝对范数均是有理 \(p\) 次幂，因而均为该字符所杀。这证明 (8)，特别给两子域延拓类以外的一个确定阶 \(p\) 商。

这个商可在实际有理素的每颗上素读出。若 \(q\) 在 (1) 中不是全局范数，则**每颗 \(q\) 上素**在 (8) 的像都非零。惯性在 \(U\) 上为 \(z\) 方向的平移，模掉此方向后，剩余 Frobenius 的仿射线性部是 \(q^{-1}\bmod p\)（另一方向字符为 \(\varepsilon\omega^{-1}\)，而 \(q\) 在 \(F\) 分裂）。它是本原元，故剩余轨道大小分别为一与 \(p-1\)。若 \(q\) 是全局范数，则**每颗三上素**在 (8) 的像都非零，因为此时三不是全局范数，且各个剩余次数都整除 \(G_0\) 的阶。两种情形中，指定素的理想类在上述商内和普通类群内的阶均被 \(p\) 整除。

在三条坐标差中选另一条非零边，\(E_h,P_\alpha\) 可取原来同一个，式 (1) 不变。完整证明尚需从假想整数点迫使 (1) 的某一侧取相反真值；仅把目标和两条根式交换位置已经由式 (4) 计入。

[有限域复算](verify_alternating_radical_norm_reciprocity.py) 核验了 4926 个仿射局部 Artin 行、180983 组四维目标向量和交替型参数、2104 个驯 Frobenius 的轨道分解。它们分别检查 (2) 的同根消失、(5) 与 (1) 的分支，以及 (8) 中两种剩余次数。
