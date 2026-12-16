# 第五层整挠点域必须容纳的分裂类群商

后续比较还给出第一圆分域本身的必要条件。通过两颗分属不同坐标的素，有理点的模 \(p\) 局部化核至少二维；圆分除法的每个分次嵌入底域普通类群对偶，并消去相应的三次杯积像。因此即使不计算本稿的第五层类群，也能对普通 \(p\) 类群循环的全部指数取得第二情形反证。[底域秩界与整幂饱和](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

取 \(p\ge37,\ e=p-1,\ K=\mathbf Q(\zeta_p),\ J=\operatorname{Jac}(t(1-t)=w^p)\)。对 \(k\ge1\) 置 \(F_k=K(J[p^k])\)，并置
\[
 B_k=\operatorname{Cl}(F_k)\{p\}\big/
    \langle[\mathfrak P]_p:\mathfrak P\mid p\rangle .
\]
这里 \([\mathfrak P]_p\) 是理想类在 \(p\) 初等部的投影。\(B_k\) 对应于在全部 \(p\) 上素完全分裂的普通不分歧阿贝尔 \(p\) 扩张。数域 \(F_5\) 只由指数确定。

**定理（本稿推导）。** 假设有本原第二情形反例，\(p\mid c,\ H=v_p(c)\ge3\)。则对 \(2\le k\le H+2\)，有
\[
 \begin{split}
   v_p(|B_k|)&\ge (k-1)e-3,\\
   B_k&\twoheadrightarrow(\mathbf Z/p^{k-1})^{\,e-4}.                \tag{1}
 \end{split}
\]
在 \(k\ge3\) 时还有 \(\dim_{\mathbf F_p}B_k/pB_k\ge e\)。特别在固定的 \(F_5\)，类数的 \(p\) 赋值至少为 \(4(p-1)-3\)，且分裂类群有商 \((\mathbf Z/p^4)^{p-5}\)。假设有本原第一情形反例且 \(a\equiv b\bmod p\)，则在固定 \(F_2\) 已有 (1) 的 \(k=2\) 界。成立的前提均为原费马反例，故上界若能与相应的群商发生冲突，即得反证。

## 1. 由原坐标取得有理本原类

从有理点的除法域构造不分歧类群商，是阿贝尔簇挠点域类数研究中已有的方法。这里为这一个费马商另行证明野素完全分裂、具体的第五层及 (1) 的常数。Garnek 的一般类数研究给出该方法的文献背景。[Garnek，On class numbers of division fields of abelian varieties](https://www.numdam.org/item/JTNB_2019__31_1_227_0/)

在第二情形用尖点校正 \(X_a=D_a+L,\ X_b=D_b-L\)。令
\[
   Y_\circ=a(X_a-X_b)+6cX_a .
\]
由商曲线的整对数格计算，\(Y_\circ\in p^{2H}J(\mathbf Q_p)\)；有理类的模 \(p^\infty\) 挠部分在 \(\mathbf Q_p\) 中等于有理尖点线 \(\langle L\rangle\)，且非零元不属于 \(pJ(\mathbf Q_p)\)。在原坐标的两颗侧素处 \(Y_\circ\) 均化约为 \(3aL\ne0\)。这两颗素各自检测到 \(Y_\circ\notin p^{H-1}J(\mathbf Q)\)。特别其自由商部分也不可除 \(p^{H-1}\)：一个整体原像若只差挠点，可先吸收素于 \(p\) 的部分，再在野素处消去剩余 \(\langle L\rangle\) 部分。[整对数格、原坐标公式及核元素的阶](FERMAT_EXACT_WILD_DEPTHS_AT_THE_THREE_CUSPS.md) · [原坐标素的两份检测](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

令 \(d\) 是 \(Y_\circ\) 在 \(J(\mathbf Q)\) 的最大整 \(p\) 可除指数，故 \(0\le d\le H-2\)。先取有理 \(p^d\) 原像。该原像与一个当地可除 \(p^{2H-d}\) 的原像之差在 \(J(\mathbf Q_p)[p^d]\)，全来自有理挠点。减去这个差，得到 \(T\in J(\mathbf Q)\)，满足
\[
 T\notin pJ(\mathbf Q),\qquad T\in p^{H+2}J(\mathbf Q_p).
                                                                     \tag{2}
\]
其自由商像也是 \(p\) 本原，因为 \(T\) 已在野素可除 \(p\)，那里非零有理 \(p\) 挠点不可除 \(p\)。对第一情形的对角分支，取 \(Y_\circ=D_c\)；其野素深度为 \(h=v_p(a-b)\)，而全局至多 \(h-2\)。同样得到一个在 \(\mathbf Q_p\) 可除 \(p^2\) 而自由商像本原的有理类。[对角分支，定理二](FERMAT_FIRST_CASE_DIAGONAL_LOCAL_LATTICE_AND_SIDE_PRIMES.md)

## 2. 全阶的分裂类群像

对 (2) 允许的各 \(k\)，取整乘法的 Kummer 类 \(\xi_k=\partial_{[p^k]}(T)\in H^1(\mathbf Q,J[p^k])\)。由自由商的本原性及 Kummer 单射，其阶恰为 \(p^k\)，且在 \(\mathbf Q_p\) 为零。既有整挠点域判据给出
\[
 c|_{\mathbf Q_p}=0,\quad c|_{F_k}=0,\quad c\in H^1(\mathbf Q,J[p^k])
       \quad\Longrightarrow\quad c=0 .
\]
这里调用的是[整幂判据，定理 1 及其 CM 余循环证明](FERMAT_INTEGRAL_DIVISIBILITY_AND_KUMMER_SOURCE.md)，并非某指数的 Mordell–Weil 饱和假设。将其用于 \(p^{k-1}\xi_k\)，可知 \(\xi_k|_{F_k}\) 仍有阶 \(p^k\)。此时系数恒定，限制是普通同态。在 \(p\) 外 \(J\) 有好约化，乘 \(p^k\) 的原像扭子延拓为有限平展扭子，所以该同态处处不分歧，并在所有 \(p\) 上素恒为零。全局类域论给满射 \(B_k\twoheadrightarrow I\)，其中 \(I\) 是同态在 \(J[p^k]\) 中的像。这个有限阿贝尔群的指数为 \(p^k\)。

## 3. 权三和权五的作用给出指数至多 \(p^4\) 的子群

在 \(\mathcal O=\mathbf Z_p[\zeta_p]\) 取一致化元 \(\lambda=1-\zeta_p\)，记 \(M_j=J[\lambda^j]\)。因 Tate 模在 \(\mathcal O\) 上秩一，取最小的 \(\ell\) 使 \(I\subset M_\ell\)，就有某个 \(z\in I\) 生成 \(M_\ell\) 为 \(\mathcal O\) 模，且
\[
            (k-1)e+1\le\ell\le ke.
\]
上述同态来自有理 Kummer 类，故 \(I\) 稳定于 \(\operatorname{Gal}(F_k/K)\) 的圆分标量作用。这一步直接来自余循环恒等式，在 \(G_{F_k}\) 上系数平凡。全局像有两个元素 \(g_3,g_5\)，其标量满足 \(v_\lambda(\rho(g_3)-1)=3,\ v_\lambda(\rho(g_5)-1)=5\)。这由 \(\lambda^6\) 表示的两个独立奇权及相应圆分单位非零得到；此处使用全局表示，无须两权在野素非零。[两个标量的全局证明及类群输入](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [Greenberg 的原论文](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf)

置 \(d_i=\rho(g_i)-1\)，则 \(d_3^u d_5^v z\in I\) 对一切非负 \(u,v\) 成立。当 \(s=3u+5v<\ell\) 时，它在 \(\lambda^s M_\ell/\lambda^{s+1}M_\ell\) 非零。该商只有 \(p\) 个元素。非负整数中恰有 \(1,2,4,7\) 不能表示成 \(3u+5v\)：\(8,9,10\) 均可表示，此后可连续加三。由分次计数及从最深层向上的归纳，
\[
    [M_\ell:I]\le p^4,\qquad
    \lambda^8 M_\ell\subseteq I,\qquad
    |I|\ge p^{(k-1)e-3}.                                              \tag{3}
\]
这里 \(I\) 只当作加法子群，无须假设它对整个 \(\mathcal O\) 稳定。因 \(\ell\ge(k-1)e\)，\(M_\ell/p^{k-1}M_\ell\cong(\mathbf Z/p^{k-1})^e\)。\(I\) 的投影指数至多 \(p^4\)，由 Smith 标准形，至少 \(e-4\) 个坐标的初等因子是单位。向这些坐标投影即得 (1)。若 \(k\ge3\)，则 \(\ell-8\ge e\)，故 \(\lambda^8 M_\ell\) 含有完整 \(M_e=J[p]\) 作为子群，给出满 \(p\) 秩下界。

## 4. 降到次数为 \(p\) 幂的子域

\(\operatorname{Gal}(F_k/K)\) 为 \(p\) 群，因为模 \(\lambda\) 的尖点线有理。由 Schur–Zassenhaus 可取 \(\Delta=\operatorname{Gal}(K/\mathbf Q)\) 的补群 \(\widetilde\Delta\subset\operatorname{Gal}(F_k/\mathbf Q)\)。不同选择的固定域共轭。对 \(d\mid e\)，取它的阶 \(d\) 子群 \(U\)，令 \(D=F_k^U\)，相应地记 \(B(D)=\operatorname{Cl}(\mathcal O_D[1/p])\{p\}\)。理想延拓与范数给
\[
    B(D)\simeq B_k^U \twoheadrightarrow I^U .
\]
事实上范数乘延拓是 \(d\)，延拓乘范数是群迹；去掉 \(p\) 上素后仍成立。\(d\) 是 \(p\) 进单位，取不变量也正合。对 \(M_j/M_{j-1}\) 的生成元，\(\lambda^{j-1}\) 将其送到有理的 \(M_1\)，而 \(\sigma\lambda/\lambda\equiv\omega(\sigma)\bmod\lambda\)，故该分次的权重是 \(\omega^{1-j}\)。由 (3) 的 \(M_{\ell-8}\subset I\)，对不变量逐级计数可得
\[
    v_p(|B(D)|)\ \ge\ 1+\left\lfloor\frac{(k-1)e-8}{d}\right\rfloor
        \qquad(k\ge2).                                                 \tag{4}
\]
特别取 \(d=e\)，所得固定域在 \(\mathbf Q\) 上次数为 \(p\) 的幂，\(B(D)\) 有阶为 \(p^{k-1}\) 的循环商。为具体看出阶，置 \(j=(k-2)e+1\le\ell-8\)。由于 \(M_j/M_{j-1}\) 的权重为零，其非零元有 \(\widetilde\Delta\) 不变提升。该提升的 \(\lambda\) 阶长为 \(j\)，从而加法阶为 \(p^{k-1}\)，属于 \(I^{\widetilde\Delta}\)。有限阿贝尔群的结构定理即给所述商。取 \(k=5\)，因此即使只在 \(F_5^{\widetilde\Delta}\) 排除野素全分裂的不分歧循环 \(p^4\) 次扩张，也足以排除该指数的第二情形。

若精确的 \(\ell\) 还满足 \(s=\ell-((k-1)e+1)\notin\{1,2,4,7\}\)，则 \(D=F_k^{\widetilde\Delta}\) 的上述循环商可提高至 \(p^k\)。此时 \(s=3u+5v\)，第 3 节的元 \(d_3^u d_5^v z\) 在 \(j=(k-1)e+1\) 的顶分次非零；该分次为平凡权。对 \(\widetilde\Delta\) 平均后，其顶分次及 \(p^k\) 阶均保留。只知道 (2) 时仍取无条件的 \(p^{k-1}\) 界。

第二情形可对同一条有理本原类同时使用 \(F_2,\ldots,F_{H+2}\)；每个层数的首个非零方向可随层数改变。(1)、(4) 尚未给出这些数域类群的上界，普通第一情形也未由本定理覆盖。
