# 费马商在临界层的圆分除法与最后一步非分歧障碍

**本稿新推导。** 令 \(p\ge 37,\ e=p-1,\ K_p=\mathbf Q_p(\zeta_p),\ \pi=\zeta_p-1\)。对费马商 \(C:y^p=t^u(1-t)^v\)，假设 \(uv(u+v)\ne0\bmod p\)，取其光滑射影模型和 \(J=\operatorname{Jac}(C)\)。记 \(\tau(t,y)=(t,\zeta_p y)\)，用 \(\lambda=\tau-1\) 表示圆分乘法。取前稿的整模型 \(\mathcal C/\mathbf Z_p\) 及光滑相对群 \(\mathcal P=\operatorname{Pic}^0_{\mathcal C/\mathbf Z_p}\)。对局部整数环 \(R\) 记 \(\mathcal P_R^n=\ker(\mathcal P(R)\to\mathcal P(R/\mathfrak m_R^n))\)，特别 \(P^n=\mathcal P_{\mathbf Z_p}^n\)。记 \(L\) 为有理尖点线 \(J[\lambda]\) 的一个生成元。下列结论不依赖费马反例。[整模型、特殊广义 Jacobian、当地尖点线及一阶泛函](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md#1-一般商野素整对数格的唯一一阶条件) · [费马商的圆分乘法与尖点挠点](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/325B25DC9ED904CD9569381B2EFF0C84/S0010437X00000415a.pdf)

* 对所有 \(n\ge1\)，\(\lambda:\mathcal P_{\mathcal O_{K_p}}^n\to\mathcal P_{\mathcal O_{K_p}}^{n+1}\) 是群同构。因此每个 \(Y\in P^1\) 都在 \(K_p\) 上可除 \(\lambda^{e-1}\)，且有唯一的 \(A_{e-1}(\mathbf Q_p)\) 提升。
* 在下一步，每个 \(Y\in P^1\) 都在非分歧 \(p\) 次扩张上可除 \(p\)。若 \(Y\) 在 \(\mathbf Q_p\) 上不能除 \(p\)，其最后一个局部障碍是有理尖点线上的非零非分歧字符。其是否为零由前稿的一阶泛函精确判定。
* 若 \(Y\in J(\mathbf Q)\) 在 \(p\) 处属于 \(P^1\)，则 \(Y\) 能在 \(\mathbf Q\) 上提升到 \(A_{e-1}\) 当且仅当 \(Y\in pJ(\mathbf Q)\)。所以在全部 \(j<e\) 的全局提升过程中，原先对 \(Y\in pJ(\mathbf Q_p)\) 的要求均可放宽为 \(Y\in P^1\)。

## 1. 整模型上的一层圆分除法

在 \(\mathcal C\) 上做基变换到 \(\mathcal O_{K_p}\)。在去掉三个分歧点的方程上，\(\tau\) 保持 \(t\)，将 \(y\) 变为 \(\zeta_p y\)。三个分歧点的整光滑图有坐标 \(U=y^r t^m(1-t)^n\)，允许置换分歧点和乘以符号，局部正规方程为 \(U^p=t(1-t)^h\) 或其置换。在这些图 \(\tau\) 将 \(U\) 变为 \(\zeta_p^rU\)。各公式在交集一致，并有由 \(\zeta_p^{-1}\) 给出的逆。因此 \(\tau\) 是整个基变换模型的自同构，模 \(\pi\) 为恒等态射，包括特殊纤维的奇点。相对 \(\operatorname{Pic}^0\) 的基变换及函子性给 \(\mathcal P\) 上的整作用；若用拉回代替推前，两种 \(\lambda\) 相差一个圆分单位。下文始终使用这个基变换的相对 Picard 群的形式邻域。

在光滑恒等截面取 \(g=(p-1)/2\) 个整形式参数 \(T\)。特殊纤维的 \([\lambda]\) 为零态射，故
\[
                  [\lambda](T)=\pi F(T),\qquad
           F\in\mathcal O_{K_p}[[T_1,\ldots,T_g]]^g,\quad F(0)=0.
\]
在 \(J\) 上 \(1+\tau+\cdots+\tau^{p-1}=0\)，因为这等于向商曲线 \(\mathbf P^1_t\) 的迹再拉回。群作用给出 \(\mathbf Z[\zeta_p]\) 的整自同态作用；多项式恒等式由一般纤维延至光滑平坦且分离的群模型。在 \(\mathbf Z[\zeta_p]\) 中 \(\lambda^e=pu\)，其中 \(u\) 为单位，因 \((\pi)^e=(p)\)。令 \(B=d[\lambda]\) 作用在自由整 Lie 格上。则 \(B^e=p\,d[u]\)，\(d[u]\) 可逆，故
\[
                       v_\pi(\det B)=g,\qquad dF=B/\pi\in\operatorname{GL}_g(\mathcal O_{K_p}).
\]
于是 \(F\) 的形式复合逆系数全整，对每个 \(n\ge1\) 在 \((\pi^n\mathcal O_{K_p})^g\) 上给互逆映射。用 \(\pi\) 乘回即得
\[
                 [\lambda]\,\mathcal P_{\mathcal O_{K_p}}^n
                            =\mathcal P_{\mathcal O_{K_p}}^{n+1}
                        \quad(n\ge1),                                  \tag{1}
\]
且映射单射。此处的临界值 \(v_p(\pi)=1/(p-1)\) 也在定义域内。

在本模型上形式对数本身也整。特殊纤维的归一化是 \(\mathbf P^1\)，奇点完备环为 \(\overline{\mathbf F}_p[[z^2,z^p]]\)。广义 Jacobian 由归一化局部单位模此环的单位给出，取 \(p\) 次幂后属于该环。因此 \([p]\) 在特殊群所有几何点上为零，由光滑性，作为态射为零。在原来 \(\mathbf Z_p\) 的参数上遂有 \([p](T)=p\,B_0(T),\ dB_0=1\)。迭代得 \(L_m(T)=p^{-m}[p]^m(T)\) 系数全整，\(L_{m+1}-L_m\in p^m(T)^2\mathbf Z_p[[T]]^g\)。极限有单位线性项，且把群加法送到加法，这是因为群律中二次以上项在乘 \(p^{-m}\) 后差一因子 \(p^m\)。故该极限是整形式对数，复合逆也整。这同时证明任一有限扩张上的第一形式邻域无挠，且 \([p]\) 将第 \(n\) 层同构到第 \(n+v_R(p)\) 层。

## 2. 下降到有理局部同源

取 \(A_j=(J^\vee/J^\vee[\bar\lambda^j])^\vee,\ A_0=J\)，投影链记为 \(\phi_j:A_j\to J\)。它在 \(K_p\) 上识别为乘 \(\lambda^j\)，逐层核字符为 \(\mathbf F_p(j)\)。在 \(j=e\) 处，\(J^\vee[\bar\lambda^e]=J^\vee[p]\)，故有标准的有理同构 \(A_e\simeq J\)，其 \(\phi_e=[p]\)。相邻同源 \(A_e\to A_{e-1}\) 在该同构下的核为 \(J[\lambda]=\langle L\rangle\)。[核的逐层特征与合理性](FERMAT_STRICT_CLASS_GROUP_OBSTRUCTIONS_TO_HIGHER_CUSPIDAL_ISOGENIES.md)

若 \(Y\in P^1\)，基变换使 \(Y\in\mathcal P_{\mathcal O_{K_p}}^e\)，(1) 即给 \(Y\in\lambda^{e-1}J(K_p)\)。核被 \(p\) 消去且 \([K_p:\mathbf Q_p]=e\) 素于 \(p\)，故 \(H^1(\mathbf Q_p,\ker\phi_{e-1})\) 对 \(K_p\) 的限制单射（限制再余限制为乘 \(e\)）。于是 \(Y\) 在 \(A_{e-1}(\mathbf Q_p)\) 取得提升。滤过的各商在惯性上的特征是 \(\omega^j,\ 1\le j\le e-1\)，全无非零不变量；因此提升唯一，在任一有限非分歧扩张上也仍唯一。同理 \(P^n\) 的点在 \(K_p\) 上可除 \(\lambda^{en-1}\)，再由限制单射可在 \(\mathbf Q_p\) 上举至 \(A_{en-1}\)；这里对 \(n>1\) 只断言存在。

## 3. 特殊纤维的精确非分歧字符

写 \(G=\mathcal P_{\mathbf F_p},\ V_0=\operatorname{Lie}(\mathcal P)(\mathbf Z_p),\ V=V_0/p\)。存在特殊纤维代数群的正合列
\[
          0\longrightarrow\underline{\mathbf F}_p\,\bar L
           \longrightarrow G\xrightarrow{\ \beta\ }\mathbf G_a(V)
           \longrightarrow0.                                         \tag{2}
\]
构造可直接在目标的恒等截面附近取整光滑坐标 \(T\) 并将 \(dT\) 与 Lie 坐标认同。在包含整个特殊纤维的原像开集上 \(T\circ[p]\) 模 \(p\) 为零，将其除以 \(p\) 再约化，即给 \(\beta\)。改变坐标只改变目标的 Lie 基，因为在除以 \(p\) 后二次项仍被 \(p\) 整除。由群律的同一线性化，\(\beta\) 为群态射。第 1 节给 \(d\beta=1\)。在代数闭剩余域上，其像包含恒等元的一个开邻域，故等于整个连通目标，核是零维平展群。

现确定几何核。取其中一点，在某有限剩余扩张上有定义，以光滑性提升至相应非分歧局部域 \(F/\mathbf Q_p\) 的整点 \(T_0\)。由构造 \(pT_0\in\mathcal P_{\mathcal O_F}^2\)。第 1 节给 \(p\mathcal P_{\mathcal O_F}^1=\mathcal P_{\mathcal O_F}^2\)，故可将 \(T_0\) 减去同一形式邻域的一点，得到提升同一剩余点的真 \(p\) 挠点 \(T_1\)。在 \(F(\zeta_p)\) 基变换后的模型中，\(\lambda T_1\) 落在无挠的第一形式邻域，所以 \(\lambda T_1=0\)。这说明 \(T_1\in J[\lambda]=\langle L\rangle\)。反过来 \(L\) 由两条光滑截面的差给出，属于 \(\mathcal P(\mathbf Z_p)\)；其阶为 \(p\)，其约化不为零，因为第一形式邻域无挠。故几何核正好是 (2) 的常数线。

对非分歧 \(F/\mathbf Q_p\) 令 \(k=\mathbf F_{p^f}\)。若 \(Z\in\mathcal P_{\mathcal O_F}^1\)，记 \(\eta=(\log Z)/p\bmod p\in V(k)\)。则 \(Z\in p\mathcal P(\mathcal O_F)\) 当且仅当 \(\eta\in\beta(G(k))\)：先在特殊纤维求原像，再按上段调准二阶误差即可。由 (2)，该像在 \(V(k)\) 的余维为一（或者把 (2) 取有限域上同调并用 Lang 定理）。直接计数时，归一化单位商经截断到 \(z^{p-1}\) 的对数变为间隙 \(1,3,\ldots,p-2\) 张成的加法群，出现的分母全素于 \(p\)，故 \(|G(k)|=|k|^g\)。\(\beta\) 在 \(\mathbf F_p\) 上的像已由普通商整格稿式 (4) 识别为 \(\ker\omega_*\)，其中 \(\omega_*=ds/(s-s_0)^2\)。把一个点的 \(f\) 个 Frobenius 共轭在 \(G\) 中求和，施加 \(\beta\) 后等于其像在 \(V\) 的域迹，故 \(\beta(G(k))\) 被 \(\operatorname{Tr}_{k/\mathbf F_p}\langle\omega_*,\,\cdot\,\rangle\) 消去。后者非零，比较余维得
\[
 Z\in p\mathcal P(\mathcal O_F)
       \ \Longleftrightarrow\
       \operatorname{Tr}_{k/\mathbf F_p}\langle\omega_*,\eta\rangle=0 .        \tag{3}
\]
这里仅使用方案的光滑性提升有限剩余点，可逐级在 \(\mathcal O_F/p^n\) 上求解后用完备性。[光滑提升](https://stacks.math.columbia.edu/tag/0DYF)

给定 \(Y\in P^1\)，(3) 在 \(f=p\) 必成立。设 \(Y_{e-1}\) 为第 2 节的唯一提升。在这个非分歧 \(p\) 次域上，所获 \(p\) 次原像经 \(A_e\to A_{e-1}\) 必给 \(Y_{e-1}\)，由当地唯一性得知。因此最后一步的连接类
\[
        \partial(Y_{e-1})\in H^1_{\rm unr}(\mathbf Q_p,\langle L\rangle)
                               \simeq\mathbf F_p .                     \tag{4}
\]
其在 \(\mathbf Q_p\) 上为零恰当 \(Y\in pJ(\mathbf Q_p)\)。由 \(2J(\mathbf Q_p)\subset\mathcal P(\mathbf Z_p)\) 且 \(2\) 素于 \(p\)，对 \(Y\in P^1\) 这又等价于 \(Y\in p\mathcal P(\mathbf Z_p)\)。取 (3) 的 \(f=1\) 即得所称一阶判据。非零时，核的固定域恰是唯一的非分歧 \(p\) 次扩张。将 (4) 推入 \(H^1(\mathbf Q_p,J[p])\) 得 \([p]\) 的 Kummer 类，因而这一整族的 \(p\) 次除法在惯性上全都无障碍。

### 3.1 第一个间隙上的 Artin–Schreier 方程

还可在 (4) 中确定整个字符，含其符号。以 (2) 中的 \(\bar L\) 固定生成元，把特殊群 \(G\) 的一个点写作归一化局部单位 \(f(z)\) 的类。取 \(f(z)/f(0)\) 的一次系数，除以 \(\bar L\) 的同一次系数，所得记为 \(\ell(f)\)。分母非零，因为 \(\bar L\) 可用 \(s/s_0\) 的非零幂表示，\(z\) 与 \(s-s_0\) 都是归一化参数。一次系数在乘法下相加，在乘以原奇点的单位后不变，故这是定义在 \(\mathbf F_p\) 上的代数群满射 \(\ell:G\to\mathbf G_a\)，满足 \(\ell(\bar L)=1\)。由 \(d\beta=1\) 自然识别 \(\operatorname{Lie}(G)=V\)，记 \(d\ell:V\to\mathbf G_a\) 为相应线性泛函。

对任意几何点 \(x\in G\) 有
\[
                     d\ell(\beta(x))=\ell(x)-\ell(x)^p.                 \tag{6}
\]
证明中须先对所有剩余扩域确定高间隙的像。记 \(U=\ker\ell\)，由截断对数知 \(U\simeq\mathbf G_a^{g-1}\)。在代数闭域上，\(U\) 由 \(1+a z^j\) 的类生成，其中 \(j=3,5,\ldots,p-2\)，\(a\) 遍历该域；依次消去最低奇次项、以原局部环单位消去偶次项即可。将 \(a\) 提升为相应有限非分歧扩域的整数 \(\tilde a\)。前稿的模 \(p^2\) 粘合计算此时在分母中用 \(1+\tilde a^pY^j\)，其中 \(Y\) 为奇点方程 (3) 的局部参数，模 \(p\) 等于 \(z^p\)。二项式的中间项最低次数至少为 \(j\)；余项 \(\tilde a^p(z^{jp}-Y^j)/p\) 的模 \(p\) 阶至少 \(p(j-2)\)。分母为常数项一的单位，故所得加法上同调类的第一间隙系数为零。这证明 \(\beta(U)\subset\ker d\ell\)。微分是恒等，两个连通群同维，故等号成立。[奇点方程和间隙上的粘合计算](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md#1-一般商野素整对数格的唯一一阶条件)

因此 \(d\ell\circ\beta\) 经 \(\ell\) 给出 \(\mathbf G_a\) 的一个自同态。其微分为一。核恰为 \(\mathbf F_p\)：若 \(\beta(x)\in\beta(U)\)，则可减去某个 \(u\in U\) 使 \(x-u\in\ker\beta=\mathbf F_p\bar L\)。一元加性多项式的微分为一，故根均单；核有 \(p\) 个几何点，次数恰为 \(p\)。微分和核于是唯一确定该多项式为 \(X-X^p\)，得到 (6)。

对非分歧 \(F/\mathbf Q_p\) 与 \(Z\in\mathcal P_{\mathcal O_F}^1\)，记 \(Z_{e-1}\) 为其唯一中间提升，以 \(q=|k|\) 的算术 Frobenius 和余循环 \(\sigma Q-Q\) 定号。取 \(pQ=Z\) 的整非分歧原像，\(\beta(\bar Q)=\eta\)；这样的原像已由 (3) 在 \(F\) 的非分歧 \(p\) 次扩域上取得。于是 \(\operatorname{Frob}_q Q-Q\) 属于 \(\langle L\rangle\)。将 (6) 在剩余域取共轭和，得到
\[
       \partial(Z_{e-1})(\operatorname{Frob}_q)
          =-\operatorname{Tr}_{k/\mathbf F_p}(d\ell(\eta))\,L .          \tag{7}
\]
具体说，若 \(x=\ell(\bar Q)\)，则 \(x^q-x\) 等于 \(-\operatorname{Tr}_{k/\mathbf F_p}(d\ell(\eta))\)。此正规化同时固定了尖点生成元与粘合函数取逆时的符号。\(d\ell\) 和 \(\omega_*\) 均只在第一间隙上取值非零，所以 (7) 的零条件正是 (3)。

### 3.2 任意有限局部扩域上的整 Picard 群

令 \(F/\mathbf Q_p\) 为任意有限扩域，\(R=\mathcal O_F\)，剩余域为 \(k\)，并写 \(V_R=V_0\otimes_{\mathbf Z_p}R\)。在全部 \(\mathcal P(R)\) 上定义
\[
                       \operatorname{Log}(T)=p^{-1}\log(pT).
\]
这里 \(pT\) 的形式坐标均属于 \(pR\)：第 3 节构造 \(\beta\) 时，目标坐标拉回后已在 \(\mathbf Z_p\) 上被 \(p\) 整除，基变换保持此性质。形式对数整且线性项为恒等，故 \(\operatorname{Log}\) 取值于 \(V_R\)，并满足 \(\overline{\operatorname{Log}(T)}=\beta(\bar T)\)。第 1 节的形式对数在第一邻域上把它识别为 \(\mathfrak m_R V_R\)。由光滑提升以及 (6) 得下列正合列，任意分歧指数都适用：
\[
 0\longrightarrow\langle L\rangle\longrightarrow\mathcal P(R)
 \xrightarrow{\operatorname{Log}} V_R
 \xrightarrow{\,v\mapsto \operatorname{Tr}_{k/\mathbf F_p}d\ell(\bar v)\,}
 \mathbf F_p\longrightarrow 0.                                         \tag{8}
\]
确实，若 \(\operatorname{Log}(T)=0\)，则 \(\beta(\bar T)=0\)，由 (2) 减去一个 \(L\) 的倍数后点落入第一形式邻域，在该邻域上对数单射。求像时，先由 (3) 的有限域像条件求出 \(\bar T\)，任取提升，再用第一形式邻域补足误差即可。末箭头满射由有限域迹的可分性和 \(d\ell\ne0\) 得出。

给定 \(R\) 且 \(F\supset K_p\)，记 \(B=d[\lambda]\) 在 \(V_R\) 上的矩阵。对 \(n\ge1,\ W\in\mathcal P_R^1\)，有
\[
 \begin{split}
 W\in\lambda^n\mathcal P(R)\ \Longleftrightarrow\ &
        B^{-n}\log W\in V_R,\quad
        \operatorname{Tr}_{k/\mathbf F_p}
                   d\ell(\overline{B^{-n}\log W})=0 .                  \tag{9}
 \end{split}
\]
对 \(\lambda^n T\) 用微分和对数的相容性即得必要性。反过来由 (8) 求 \(T\) 使 \(\operatorname{Log}(T)=B^{-n}\log W\)，则 \(\lambda^nT\) 与 \(W\) 同在第一邻域且对数相同，故相等。因 \(B/\pi\) 可逆，在 \(\log^{-1}(\pi^n V_R)\) 中，(9) 描述的子群恰为指数 \(p\)。将 \(B\) 换成 \(p\,\mathrm{id}\) 同样给任意 \(F\) 上的整模型 \(p^n\) 除法公式。在非分歧 \(F\) 上，\(P^n_R\) 的每一点均在共同的非分歧 \(p\) 次扩域上可除 \(p^n\)，而 \(\mathcal P(R)\) 中在某非分歧扩域可除 \(p^n\) 的点必已属于 \(P^n_R\)。式 (8)–(9) 的群始终取原整模型的基变换。

更具体地，若 (9) 的整性条件成立，取 \(v=B^{-n}\log W\)。在 \(F\) 的非分歧 \(p\) 次扩域上，(8) 给出 \(\operatorname{Log}(T)=v\) 的整点，因而 \(\lambda^nT=W\)。共轭差 \(\sigma T-T\) 的对数为零，由 (8) 属于 \(\langle L\rangle\)；其算术 Frobenius 值是 \(-\operatorname{Tr}_{k/\mathbf F_p}d\ell(\bar v)L\)，证明与 (7) 相同。这给出所有 \(n\) 的一个取值于同一有理尖点线的除法余循环代表。

## 4. 全局提升的含义

设 \(Y\in J(\mathbf Q)\) 且 \(Y_p\in P^1\)。若已有 \(Y_{e-1}\in A_{e-1}(\mathbf Q)\)，其在 \(\mathbf Q_p\) 的值就是第 2 节的唯一提升。其全局最后一步障碍属于 \(H^1(\mathbf Q,\langle L\rangle)\)。在 \(\ell\ne p\) 处，良约化阿贝尔概形的这条同源次数为 \(p\)，以有理点拉回给非分歧纤维；在 \(p\) 处用 (4) 也非分歧。因为系数是平凡字符，这将给 \(\mathbf Q\) 的处处非分歧循环 \(p\) 扩张，而 \(\mathrm{Cl}(\mathbf Q)=0\)，故障碍为零。反向由 \(\phi_e=[p]\) 的分解立即得到
\[
  Y\in\phi_{e-1}(A_{e-1}(\mathbf Q))
                      \quad\Longleftrightarrow\quad Y\in pJ(\mathbf Q).
                                                                        \tag{5}
\]
另一条对偶同源证明确定了 \(A_{e-1}(\mathbf Q_p)\) 的全部局部像，并对全部 \(A_{e-1}(\mathbf Q)\) 点给出末层满射。上面式 (6)–(7) 给出 \(P^1\) 内这条局部直线的逐点读数。[末同源的局部对偶与全局满射](FERMAT_FINAL_CUSPIDAL_ISOGENY_AND_THE_UNRAMIFIED_LOCAL_LINE.md) · [六个有理方向的联合应用](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)
对于 \(j<e\)，若已有有理 \(Y_{j-1}\)，则其当地障碍在 \(p\) 处为零，由第 2 节的相容唯一性；其余素的障碍非分歧。这给前稿严格类群判据同样的障碍空间 \(\operatorname{Hom}_\Delta(\mathrm{Cl}(K)/p,\mathbf F_p(j))\)，其中 \(K=\mathbf Q(\zeta_p)\)。

在第二情形的六排列应用中，\(D\in P^H\) 有一枚 \(p^{H-1}\) 次原像 \(Y_0\in P^1\)。若还有有理原像 \(Y\)，其当地与 \(Y_0\) 相差 \(J(\mathbf Q_p)[p^\infty]=\langle L\rangle\)，此线本身有理，故可取 \(Y_p=Y_0\)。现在 (1)–(5) 都适用。若其野素首行非零，则 \(Y\) 的某一级**全局**提升必须在 \(j<e\) 失败，且失败权的基圆分域普通类群必非零。要排除一般反例，还须在相应实际算术分支上排除这些普通类群障碍或与另一个全局条件比较。
