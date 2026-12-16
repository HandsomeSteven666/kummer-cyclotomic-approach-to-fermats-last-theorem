# 六个费马点的有理饱和格与野素第一同余子群

设 \(p\ge37\) 为素数，\(a^p+b^p+c^p=0\) 是本原非零有符号整数解，\(H=v_p(c)\ge3\)。取普通非超椭圆费马商
\[
 C:y^p=t^u(1-t)^v,\qquad
 uvw\ne0,\quad u+v+w=0,\quad uv+vw+wu\ne0\quad\bmod p ,
\]
其中 \(u,v,w\) 模 \(p\) 两两不同。令 \(J=\mathrm{Jac}(C)\)，\(f\) 为 Fermat 曲线到该商的映射，\(P_0=(a:b:c), E=(1:-1:0)\)。对六个排列写 \(X_\sigma=f_*\sigma_*[P_0-E]\)。设 \(\mathcal P\) 为野素整正规曲线模型的零次相对 Picard 群，\(P=\mathcal P(\mathbf Z_p), P^j=\ker(P\to\mathcal P(\mathbf Z_p/p^j)), V_0=\mathrm{Lie}(\mathcal P)(\mathbf Z_p)\)。

**定理。** 六个 \(X_\sigma\) 在有理无挠群中线性独立。令 \(B\) 为其所张有理平面在 \(J(\mathbf Q)/\mathrm{tors}\) 中的饱和格。原六列在 \(B\) 中的六个 \(p\) 主 Smith 指数全部不超过 \(H-1\)。存在六个有理点 \(R_1,\ldots,R_6\)，其无挠像在 \(B/pB\) 构成基底，且六点在野素均落入 \(P^1\)。本定理适用于任意底域类秩，没有 Bernoulli 正则条件。

## 1. 同一个上界用于所有六维本原系数

有 \(X_\sigma\in P^H\subset p^{H-1}P\)。记 \(\Lambda_*\) 为六列的野素首行。对任意 \(c_\sigma\in\mathbf Z\) 及 \(D=\sum c_\sigma X_\sigma\)，有
\[
 D\in p^H J(\mathbf Q_p)\quad\Longleftrightarrow\quad
                 \Lambda_*((c_\sigma\bmod p)_\sigma)=0 .             \tag{1}
\]
这是 \(\log P\bmod p=\ker(ds/(s-s_0)^2)\) 及 \(\log P^H=p^H V_0\) 的整格判据。其在全 \(J(\mathbf Q_p)\) 与 \(P\) 中的 \(p^H\) 可除性对 \(D\in P\) 一致，因为 \(J(\mathbf Q_p)/P\) 被二消去而 \(p\) 为奇数。有理及当地 \(p\) 主挠群均是同一条阶 \(p\) 尖点线 \(T\)。[整模型、第一间隙及当地挠线，式 (4)–(5)](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

设 \(c=(c_\sigma\bmod p)\ne0\)。若 \(\Lambda_*(c)\ne0\)，(1) 已排除全局除 \(p^H\)。若 \(\Lambda_*(c)=0\)，用两颗实际侧素的四个读数 \(M_a,N_a,M_b,N_b\)。它们在 \(\ker\Lambda_*\) 上的共同核是一维全对称线 \(\langle Z\rangle\)。若有一行非零，该侧的标记素满足 \(v_\lambda(\rho-1)<H(p-1)\)，在 \(J\) 或首级 \(A_1\) 的非零读数排除全局除 \(p^H\)。若四行全零，\(c\) 是非零的全相等向量。于 \(C_aC_b\) 上无条件存在的一颗浅素，完全对称的二阶 \(A_2\) 读数是单位倍的
\[
  -d^2 (u-v)(u-w)(v-w)/(2uvw)\ne0 ,
\]
其中 \(d\ne0\) 为非中央标记；其全局整 \(p\) 深度甚至至多 \(H-2\)。[四行及两侧标记素](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md) · [对称线的二阶读数及强侧界，第 3–4 节](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

这里要允许 \(D\) 的六个整数系数任意提升 \(c\)，尤其允许添入 \(p\) 倍的核外方向。每个 \(X_\sigma\) 在 \(A_2(\mathbf Q)\) 恰有唯一提升。对所用侧素，\(X_\sigma\) 在 \(J\) 的化约都是 \(\lambda\) 核中的尖点倍数；故其 \(A_2\) 提升在含 \(\mu_p\) 的剩余域中落入 \(A_2[\lambda^3]\)。由 \(p-1\ge3\)，这些点全部被 \(p\) 湮灭。\(A_1,J\) 上亦然，故前段每一个读数都只依赖六个系数的模 \(p\) 值。即使 \(\mathbf Z\)-提升并非某一预先选定的五个整列的组合，结论照样适用。

## 2. 有理无挠饱和及六个实际代表

若 \(D\) 的有理无挠像可除 \(p^H\)，则 \(D=p^H Y+T'\)。素于 \(p\) 的挠分量可吸收入 \(Y\)；剩余 \(T'\in T\) 因 \(D\in p^{H-1}J(\mathbf Q_p)\) 而在当地可除 \(p\)。由 \(T\cap pJ(\mathbf Q_p)=0\)，得 \(T'=0\)，与第 1 节冲突。因此有
\[
    c\ne0\quad\Longrightarrow\quad
    \overline D\notin p^H(J(\mathbf Q)/\mathrm{tors}) .               \tag{2}
\]
若存在有理线性关系，将整数系数清至 \(p\) 本原，得到 \(\overline D=0\)，违反 (2)。六列秩六。作整 Smith 分解，令 \(D_i\) 为经幺模变换得到的原格基，\(\overline D_i=k_i e_i\)，其中 \(e_i\) 为 \(B\) 的基。每个 \(D_i\) 在原六列上的系数都是 \(p\) 本原，故 (2) 给 \(b_i=v_p(k_i)\le H-1\)。

取 \(e_i\) 的有理代表 \(S_i\)。有 \(D_i-k_iS_i\) 为有理挠点。由于 \(2J(\mathbf Q_p)\subset P\)，\(2S_i\in P\)，对等式取两倍后在 \(P\) 中作对数即可，挠项的对数为零。又 \(D_i\in P^H\)，故
\[
  \log(2S_i)=\frac{2}{k_i}\log D_i
        \in p^{H-b_i} V_0\subset p V_0=\log P^1 .
\]
取 \(U_i\in P^1\) 有相同对数。差 \(2S_i-U_i\) 在 \(P\) 的对数核内；\(P^1\) 无挠而 \(P/P^1\) 是有限 \(p\) 群，故该差属于 \(T\)，是一个实际有理尖点倍数。记此倍数为 \(T_i\)，取 \(R_i=2S_i-T_i\in J(\mathbf Q)\)。它在野素即 \(U_i\in P^1\)，在无挠群中的像是 \(2e_i\)。因 \(2\) 为 \(p\) 单位且 \(B\) 为饱和直和项，六点模 \(p\) 在整个有理无挠群中仍独立。这同时排除了在 \(P\) 外的有限分量和扣挠时改变模 \(p\) 独立性的疑问。

## 3. 既有五维核的代表可以保留所有有限素二阶值

此外，若五个野素首行零的原整列（允许作已有的 \(p^H X_\sigma\) 校准）在其五维有理无挠饱和格中的 \(p\) 主 Smith 指数全都不超过 \(H-2\)，则可取这个五维格模 \(p\) 的一组有理基点 \(W_i\)，既在 \(pJ(\mathbf Q_p)\)，又满足
\[
     \overline{p^{H-1}\widehat W_i^{(2)}}=0
      \quad\hbox{在各 }q\mid abc,\ q\ne p\hbox{ 的良约化中}.            \tag{3}
\]
这里帽号表示在 \(A_2(\mathbf Q)\) 的唯一有理提升。当 \(q\mid c\) 时，六原列在 \(J\) 的底部均为零；当 \(q\mid ab\) 时都在尖点线。两类都满足第 1 节的 \(A_2[\lambda^3]\) 界（可先延伸剩余域，再用点的单射）。

具体地写 \(D'_i=k'_i e'_i\) 于无挠群，\(k'_i=p^{b'_i}u_i,\ p\nmid u_i,\ b'_i\le H-2\)，\(D'_i\) 为上述五原列的整组合。取 \(e'_i\) 的有理代表 \(S'_i\)，取同一偶数 \(m\) 素于 \(p\) 且杀掉全局素于 \(p\) 的挠点和 \(J(\mathbf Q_p)/P\)。\(\overline{m u_i S'_i}\) 在当地自由群可除 \(p^{H-b'_i}\)（五原列当地可除 \(p^H\)）。扣一枚有理尖点 \(T'_i\) 得有理 \(W_i=m u_i S'_i-T'_i\) 真正在当地可除 \(p\)。则 \(p^{b'_i}W_i-mD'_i\) 为有理 \(p\) 主挠点。因为 \(H-1-b'_i\ge1\)，有真等式 \(p^{H-1}W_i=m p^{H-1-b'_i}D'_i\)。移到 \(A_2\) 后乘法、加法一致，且 \(\widehat{D'_i}^{(2)}\) 在每个坐标素的约化被 \(p\) 杀死，给出 (3)。每个 \(m u_i\) 在模 \(p\) 时都是单位，这些 \(W_i\) 仍独立。两侧均浅或适用既有低权判据时具有本节所用的 \(H-2\) 界；前两节完全不需此条件。[五维格的深代表与精确低权条件](FERMAT_FIVE_CLASSES_DIVISIBLE_BY_P_SQUARED.md)

## 4. 三循环商的五维分布

改取 \(p\equiv1\bmod3,\ S_2=uv+vw+wu=0,\ h=u/v\)，令 \(\rho\) 为几何三循环，采用 \((X,Y,Z)\mapsto(Y,Z,X)\) 的推前约定。六个系数按几何特征 \(h,h^{-1},1\) 分为各二维。在该商的野素 \(P^1\) 中有五个有理点，按这三个特征在有理无挠群模 \(p\) 中分别给至少 \(2,2,1\) 个独立类。这里 \(P^1\) 代表在 \(K_p\) 可除 \(\lambda^{p-2}\)；已有严格整 \(p\) 可除代表则在这三个特征分别至少 \(1,2,1\) 条。[原有整 \(p\) 可除代表及三种特征](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

三节点 \(t=u,v,w\) 有相同的立方，Lagrange 取值权 \(x_t=1/3\)，因为常数、一次、二次三个矩分别为 \(1,0,0\)。所以前两侧四行在全部系数上的共同核是平凡几何等型中的 \(V=\mathrm{sgn}/3,Z=\mathbf1\)。具体地，在交换 \(a,b\) 的对称部分，两独立行分别是 \((w-v,u-w,v-u)\)、\((1/w-1/v,1/u-1/w,1/v-1/u)\)；在反对称部分，另两行除以 \(M_-=(u,-v,-w)\) 后是常数及 \(-t/(uvw)\)，也独立。因此两个非平凡等型全都受检。每侧取 \(k=p-4\) 的实际标记素给 \(v_\lambda(\rho_s(q)-1)\le H(p-1)-3\)。四行有非零读数者全局不能除 \(p^H\)。再添一列 \(Z\)：在其系数线的本原组合由上述无条件强素的二阶非零值受检。故这个五维子空间的所有本原系数都全局不能除 \(p^H\)。[三循环商的标记素与等型，第 5 节](FERMAT_LIFTED_CUSPIDAL_PHASE_AND_THREE_UNCONDITIONAL_KERNEL_CLASSES.md)

分别在 \(\mathbf Z_p\) 完成的三个等型中取格并饱和；初等因子界与 §2 相同。纯特征的挠校准可在同一等型作，因为 \(T\) 是 \(h\) 等型，\(\rho\) 保持 \(\mathcal P\) 和 \(P^1\)。在模 \(p\) 上取通常的有理代表时，可用实际有理点逼近完成类；在足够深的 \(p^nJ(\mathbf Q_p)\) 陪集中，\(P^1\) 条件保持。此处的几何特征用于模 \(p\) 的点类，无需把 \(h\) 的 Teichmüller 提升解释成有理数。

对 \(\mathrm{Cl}(K)/p\) 写 \(n_j=\sum_{d\equiv j\bmod3}\dim A^{(d)}\)。在上述 \(P^1\) 类的逐层严格首字符单射与最后一级有理同源的对偶消元下，几何特征为 \(h^{d+1}\)，从而 \((n_0,n_1,n_2)\ge(2,2,1)\)。若总类秩为六，只余
\[
                 (3,2,1),\qquad(2,3,1),\qquad(2,2,2).
\]
同样的三项数值下界也可以从先前的严格四类与指数三子域的额外信息合并获得；这里五条来自同一商的同一个饱和空间。[几何权换算及子域转移](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

若三侧非线性素中有两颗不同的规范 Heisenberg 标签 \(\kappa_q\)，且各自满足 \(v_p(q-1)\le H\)，则三几何等型各可取两条 \(P^1\) 类，总类秩六时必须 \((n_0,n_1,n_2)=(2,2,2)\)。三循环情形 \(N_c(V)=-2S_2/(uvw)=0\)，另两侧首行亦零；三轴在共同核上的读数全为 \(E_i(V)=1,E_i(Z)=E_2\ne0\)，所以可在全部三侧使用同一个公式 \(\overline{V_2}/\overline{Z_2}=(4\kappa_q+1)/E_2\)。两不同标签在 \(\langle V,Z\rangle\) 上给满秩。选中素上 \(v_p(q-1)\le H\) 即已排除对非零二阶读数的 \(p^H\) 除法，再按 §2 作整个六维格的饱和。[规范根、单轴读数及首行，第 3–4 节](FERMAT_HEISENBERG_ROOT_FOR_THE_MISSING_SECOND_ISOGENY_PHASE.md)
