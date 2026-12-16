# 第一情形普通三点的局部矩与 Mordell–Weil 权重

后续复核将本稿第二行在首行根上的消失逐项识别为经典 \(B_2\)-Mirimanoff 条件。下文对 \(1093\) 的十二个参数的排除可由这一条件解释。八层行列式在已经通过前五行的普通轨道上能否给出独立矛盾，现有具体的三次多项式余式与整除判据。[对称轨道及八层行列式的复核](FERMAT_FIRST_CASE_ORBIT_POLYNOMIAL_AND_MULTIPLE_LOGARITHMS_OF_THE_WILD_ROWS.md)

设 \(p\ge11\) 为素数，\(a^p+b^p+c^p=0\) 为假想的本原第一情形解。以下考虑 \(a,b,c\bmod p\) 两两不同的分支，并沿用已证的非平凡三次根比排除。令 \(g=(p-1)/2,\ K=\mathbf Q(\zeta_p),\ \Delta=\operatorname{Gal}(K/\mathbf Q)\)。取 \(J=\operatorname{Jac}(y^2=1-4w^p)\) 和 \(\lambda=1-\alpha,\ \alpha(w,y)=(\zeta_p w,y)\)。循环排列 \((i,j,l)\) 产生三个有理点
\[
 P_i=\left(jl/i^2,(j^p-l^p)/i^p\right),\quad D_i=[P_i-\infty],\quad
 y_i=(j-l)/i\in\mathbf F_p^\times .
\]
另记 \(L=[(0,1)-\infty]\)。下文用四层下降给出的 \(k_i\in\mathbf F_p\) 及 \(Z_i=D_i-k_iL\in\lambda^4J(K)\)。普通分支四个数 \(1,y_a^2,y_b^2,y_c^2\) 互异。本稿的有限和、权重窗口及八层行列式均为由下列已有输入推导的必要条件。[第四层下降](FERMAT_QUOTIENT_FOURTH_SELMER_ATTACK.md) · [普通点的半阶独立性，第 5 节](FERMAT_FIRST_CASE_CUSP_TRANSLATES_AT_NEGATIVE_PRIMES.md#5-野素处的整幂独立性与联合迹的半阶上界)

## 1. 各层都能计算的局部线性条件

对 \(1\le n\le g,\ y\in\mathbf F_p^\times\) 定义
\[
 S_n(y)=\frac1y\sum_{k=1}^{g}(-1)^{g-k}
 \binom{g-1}{k-1}\frac{(1-y^2)^k-1}{k^{n+1}}\in\mathbf F_p.             \tag{1}
\]
若几个单位纵坐标有理局部点的 Abel–Jacobi 类 \(D(P)\) 的整线性组合在 \(\lambda^n J(E)\) 内，设系数为 \(m_P\)，则
\[
 \sum_P m_P S_d(\overline{y(P)})=0,\qquad 1\le d\le n.                \tag{2}
\]
这里的局部点假设 \(w,y\) 都在 \(\mathbf Z_p\)，\(E=\mathbf Q_p(\sqrt{\zeta_p-1})\)。尖点 \(L\) 对应 \(y=1\)。

**证明。** 第一情形的 Wieferich 条件保证有 \(\kappa^p=4\) 于 \(\mathbf Q_p\)。令 \(x=\kappa w,\ \pi=\zeta_p-1,\ \delta^2=\pi,\ X=(x-1)/\pi,\ Y=y/\delta^p\)。良模型的特殊纤维为 \(Y^2=X-X^p\)，其 Jacobian 的几何 \(p\)-挠点为零。上述点都化约至无穷远。其类处于形式群 \(J_1\)，若在 \(J(E)\) 有 \(\lambda^n\) 原像，则其原像也属于 \(J_1\)，因为 \(n\le g<p-1\) 且 \(\ker\lambda^n\subset J[p]\)。使用参数 \(z=Y/X^{g+1}\)，有 \(X\sim-z^{-2}\) 及 \(\overline{z(P)/\delta}=(-1)^{g+1}/\bar y\)。对良模型上的整不变微分 \(\eta\)，记 \(\ell_\eta\) 为常数为零、截断在总次数 \(<p\) 的原函数。它给 \(J_1\to\delta\mathcal O_E/\delta^p\) 的加法同态，并与整自同态的回拉相容。所用每个齐次原函数的分母均小于 \(p\)。[良模型、参数与截断原函数的证明](FERMAT_FIRST_CASE_CUSP_TRANSLATES_AT_NEGATIVE_PRIMES.md)

置 \(U=\pi X\)。对 \(0\le s<g\)，用 \(\eta=U^s dX/Y\) 的截断原函数求值。由 \(X^sdX/Y\) 的首项 \(2(-1)^{s-g-1}z^{p-3-2s}dz\)，其值均被 \(\delta^{p-2}\) 整除，且
\[
 v_y(U^s):=\overline{\delta^{-(p-2)}\ell_{U^sdX/Y}(D(P))}
       =\frac{2(-1)^s y^{-(p-2-2s)}}{p-2-2s}
       =-\frac{y(-y^2)^s}{s+1}.
\]
所以 \(v_y(f)=y^{-1}\int_0^{-y^2} f(U)\,dU\)，其中多项式积分次数至多 \(g\)，分母在 \(\mathbf F_p\) 可逆。

在次数 \(<g\) 的整多项式上定义
\[
 A f=\frac{\zeta_p f(\pi+\zeta_p U)-f(U)}{\pi},\qquad
 H f=\bar A f=f+(1+U)f'.
\]
于是 \(\lambda^*\) 在 \(f(U)dX/Y\) 上作用为 \(-\pi A\)。\(H\) 在基 \((1+U)^j\) 上特征值为 \(j+1,\ 0\le j<g\)，故 \(A\) 对这整个整格可逆。若 \(Z=\lambda^nR\) 且 \(v=\sum m_P v_{\bar y(P)}\)，就在 \(Z\) 上用 \(A^{-n}U^s\,dX/Y\) 求值。右端为 \((-\pi)^n\ell_{U^sdX/Y}(R)\)，后者在 \(\delta^{2n+2s+1}\) 内。对 \(s\ge g-n\) 有 \(2n+2s+1\ge p\)，故
\[
            v(H^{-n} U^s)=0\qquad (g-n\le s<g).                      \tag{3}
\]
运算始终在模 \(\delta^p\) 内，只在最后取 \(\delta^{p-2}\) 的系数。

设 \(V_n=H^{-n}\langle U^{g-n},\ldots,U^{g-1}\rangle\)。它的维数为 \(n\)，且 \(V_{n-1}\subset V_n\)，因为 \(H U^s=(s+1)U^s+sU^{s-1}\)。新向量可选 \(H^{-n}U^{g-1}\)。若 \(U^{g-1}=Hf\) 且 \(f\) 支撑在 \([g-n+1,g-1]\)，从最低次系数递推即得 \(f=0\)，矛盾，\(n=1\) 时直接成立。于是 (3) 等价于 \(v(H^{-d}U^{g-1})=0\) 对所有 \(1\le d\le n\) 成立。用 \((1+U)^{k-1}\) 展开 \(U^{g-1}\)，再用 \(v_y((1+U)^{k-1})=((1-y^2)^k-1)/(yk)\)，便得 (1)–(2)。证毕。

## 2. 全局 Mordell–Weil 模的权重窗口

令 \(\mathcal O=\mathbf Z_p[\zeta_p]\)，\(M=J(K)\otimes\mathbf Z_p\)，\(F=M/M_{\rm tors}\)，以 \(\omega\) 表示 Teichmüller 特征。记
\[
 r_t=\dim_{\mathbf F_p}(F/\lambda F)^{(\omega^t)},\qquad
 a_t=\dim_{\mathbf F_p}\operatorname{Cl}(K)[p]^{(\omega^t)}.
\]
定义 \(B_n=(S_d(y_i)-k_iS_d(1))_{1\le d\le n,\ i=a,b,c}\)。则对 \(4\le n\le g\) 有
\[
 \boxed{\ \operatorname{rank} B_n
 \ \le\ \sum_{j=4}^{n-1}r_{-j}
 \ \le\ \sum_{j=4}^{n-1}\big(\mathbf1_{2\mid j}+a_{-j}\big).\ }       \tag{4}
\]
并有与 \(k_i\) 无关的三个窗口下界
\[
       \sum_{j=4}^{g-1-h}r_{-j}\ \ge\ 3-h
       \qquad(0\le h\le2,\ g-h\ge4).                                 \tag{5}
\]

**证明。** 因 \(n\le g\)，\(M/\lambda^n M\) 被 \(p\) 消去。三个有理 \(Z_i\) 的模 \(\lambda^n\) 像从第四层起，每次取有理分次的维数至多为 \(\dim(\lambda^jM/\lambda^{j+1}M)^\Delta\)。已知 \(M_{\rm tors}=J[\lambda^3]\)。对 \(j\ge3\)，投影 \(\lambda^jM\to\lambda^j F\) 是同构，因为 \(F\) 自由且被 \(\lambda^j\) 杀掉的挠点已经消去。乘以满足 \(\sigma\varpi=\omega(\sigma)\varpi\) 的一致化元 \(\varpi^j\)，说明该有理分次恰为 \(F/\lambda F\) 的 \(-j\) 权。由 (2)，在 \(M/\lambda^n M\) 变零的组合也落在 \(B_n\) 核内。这里从完备化返回实际可除性可用有限生成群的有限 \(p\) 商。

一次 \(\varpi\)-Kummer 把 \((M/\lambda M)^{(\omega^t)}\) 注入 \(p\) 外虚单位空间的同权分量。具体地，除以 \(\varpi\) 时 Galois 权减一，随后将有理核生成元 \(L\) 映到 \(\zeta_p\) 识别 \(\mu_p\) 时加一。好约化给 \(p\) 外不分歧。虚单位的类群商是 \(\operatorname{Cl}(K)[p]\)，因为 \(p\) 上唯一素理想是主理想。非平凡偶权的 \(S\)-单位维数一，奇权除 \(\omega\) 外为零。\(F/\lambda F\) 是 \(M/\lambda M\) 的商，而 \(|\Delta|=p-1\) 素于 \(p\)。这就给出 (4) 的上界。[一次下降的 Kummer 权重与 \(S\)-单位](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [McCallum–Tzermias，第 2 节](https://archive.math.arizona.edu/wmc/Research/McCallumTzermiasFinal.pdf) · [Kurihara，命题 4.1](https://www.numdam.org/item/CM_1992__81_2_223_0/)

最后 \(V_g\) 是全多项式空间，\(v_{y_a},v_{y_b},v_{y_c},v_1\) 在此独立。只取 \(U^s,\ 0\le s\le3\)，行列式即互异节点 \(-y_a^2,-y_b^2,-y_c^2,-1\) 的 Vandermonde 行列式乘若干单位。因此 \(\operatorname{rank}B_g=3\)，每去一行秩最多降一。令 \(n=g-h\) 代入 (4)，得 (5)。证毕。

## 3. 前八层的尖点和三个原剩余

以下取 \(p\ge17\)。记 \(h_n\) 为 \(1,1/2,\ldots,1/g\) 的 \(n\) 次完全齐次对称多项式。尖点的 (1) 化为
\[
                    S_n(1)=(-1)^g h_n/g .                             \tag{6}
\]
这是有理函数 \(\prod_{k=1}^g(1-T/k)^{-1}\) 的部分分式恒等式，因子 \((1-T/k)^{-1}\) 的系数为 \((-1)^{k-1}\binom gk\)。对幂和 \(H_d=\sum_{k=1}^g k^{-d}\)，\(H_1=-2q_p(2)\)，可从 \((2^p-2)/p\equiv\sum_{k=1}^{p-1}(-1)^{k-1}/k\) 导出。偶 \(2\le d<p-1\) 时两半相加给 \(H_d=0\)。奇 \(3\le d<p-1\) 时，Faulhaber 公式在 \(g+1=1/2\bmod p\) 及 \(B_{p-d}(1/2)=(2^{1-(p-d)}-1)B_{p-d}\) 给
\[
                  H_d=-\frac{2^d-2}{d} B_{p-d}\pmod p .
\]
第一情形已有 \(q_p(2)=0\) 及 \(p\mid\operatorname{num}(B_{p-d})\) 对 \(d=3,5,7\)。利用 \(nh_n=\sum_{j=1}^n H_jh_{n-j}\) 得 \(S_1(1)=\cdots=S_8(1)=0\)。因此这八行中可以直接使用三个 \(y_i\)。[第一情形在权三、五、七的原三坐标证明](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md) · [Ribenboim 对经典 Bernoulli 准则的出处说明](https://projecteuclid.org/journals/tokyo-journal-of-mathematics/volume-1/issue-1/Some-Criteria-for-the-First-Case-of-Fermats-Last-Theorem/10.3836/tjm/1270216598.full)

**低层比较。** 实际坐标满足 \(S_1(y_i)=\cdots=S_5(y_i)=0\)。前四行由 \(Z_i\in\lambda^4J(K)\) 得出。对第五行，取 \(\varpi^4 R_i=Z_i\)，将原像投影至 \(-4\) 权。\(R_i\) 的一次 Kummer 类在 \(K\) 上为圆分单位 \(\eta_{p-5}\) 的倍数，而第一情形的 \(p\mid B_{p-5}\) 使这条线在 \(K_p\) 处为零。因此 \(Z_i\in\lambda^5 J(K_p)\)，(2) 给第五行。局部的此步只用已证局部化，不要求该圆分单位在全局为 \(p\) 次幂。[第五层系数与局部化，第 2 节](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md) · [Greenberg，第 4–5 节](https://www.numdam.org/item/CM_1980__42_3_345_0/)

权 \(-4\) 的类群分量为零，由 \(K_8(\mathbf Z)=0\) 与 Kurihara 比较得到。权 \(-5\) 和 \(-7\) 由 Herbrand 定理分别用 \(B_6=1/42,\ B_8=-1/30\) 消去。故 \(r_{-4}\le1,\ r_{-5}=r_{-7}=0,\ r_{-6}\le1+a_{-6}\)。下列两条推论均保留了原三点的来源。[Dutour Sikirić、Elbaz-Vincent、Kupers、Martinet，推论 7.1](https://arxiv.org/abs/1910.11598) · [Kurihara，命题 3.7](https://www.numdam.org/item/CM_1992__81_2_223_0/)

1. 若向量 \((S_6(y_i))_i\ne0\)，则对任何整系数 \(m_i\)，
   \[
          \sum_i m_i Z_i\in\lambda^6J(K)
          \quad\Longleftrightarrow\quad \sum_i m_iS_6(y_i)=0.        \tag{7}
   \]
   实际上，三个校正点在 \(M/\lambda^6 M\) 中的像至多一维，由第六行非零可知恰为一维。其余五行已消失。第六行于是确定两个全局可除组合，也确定此前全局第五层系数 \(\gamma(Z_i)\) 的射影比，因为 \(-5\) 权空使有理 \(\lambda^5\) 可除性自动提升至 \(\lambda^6\)。单纯说前六行矩阵秩至多一，已由前五行消失推出。
2. 令
   \[
    \mathscr D_p(a,b,c)=
    \det\big(S_d(y_i)\big)_{\ d=6,7,8,\ i=a,b,c}.                    \tag{8}
   \]
   若 \(\mathscr D_p\ne0\)，由 (4) 可得 \(r_{-6}\ge2,\ a_{-6}\ge1\)。特别是 \(\operatorname{Cl}(K)[p]^{(\omega^{p-7})}=0\) 时，(8) 必为零。Soulé §3.2 定理 4 给出有效常数 \(v(7)\)，对 \(p>v(7)\) 该分量无条件为零。若指定分量为零且三行矩阵秩恰为二，则与 (7) 同理，矩阵核给出一条模 \(p\) 系数唯一至比例的全局 \(\lambda^8\) 可除组合。[Soulé，§3.2，定理 4](https://arxiv.org/pdf/math/9812171#page=11)

## 4. 局部原点的复算

在 \(p=1093\)，令 \(a=1,b=t,c=-1-t\bmod p\)。枚举 \(2\le t<p-1\)，要求三坐标互异，\(t^2+t+1\ne0\)，且 \(1+t^p+(-1-t)^p=0\bmod p^2\)。所得十二个余类及其三个相同的 \(S_2(y_i)\) 如下。

| \(S_2(y_i)\) | \(t\) |
|---:|---|
| 933 | 125, 373, 716 |
| 160 | 376, 719, 967 |
| 475 | 281, 562, 563 |
| 618 | 529, 530, 811 |

每个余类均有实际 \(\mathbf Q_p\) 费马点。固定 \(a=1,b=t\)，数 \((-1-t^p)/(-1-t)^p\) 在 \(1+p^2\mathbf Z_p\) 内，是 \(1+p\mathbf Z_p\) 中单位的 \(p\) 次幂。反之有理整点必须满足 \(D_i\in\lambda^2J(K)\)，因为 \(Z_i\in\lambda^4J(K)\) 且 \(L\in\lambda^2J(K)\)。故第二行单独排除表中全部十二个参数。此处无需 \(1093\) 的 Bernoulli 高频条件，\(q_{1093}(2)=0\) 已足以构造良模型。对 \(p=3511\) 同样枚举，普通进位根为空。

复算还在 \(p=11,13,17,31,37,47,53\) 对每个非零 \(y\) 及 \(1\le n\le g\) 比较了 (1) 与单项式基上逆算子的递推。对 \(p=1093,\ (a,b,c)=(1,125,-126)\)，\(y_i=(251,340,747)\)，得 (8) 为 \(250\bmod1093\)。该例已在第二行排除，所给八层数值只检验行列式的取向及其在进位根上确能非零。本文没有证明 (8) 必在同时通过前五行及其余第一情形条件的参数上非零。[独立复算](verify_first_case_wild_moment_matrix.py)
