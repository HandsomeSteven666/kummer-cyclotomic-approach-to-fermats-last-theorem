# 从实圆分子域的 \(K_2\) 排除移动的奇权

设 \(p\ge37\) 为素数，\(K=\mathbf Q(\zeta_p),\ e=p-1,\ g=e/2\)，\(\omega\) 为模 \(p\) 圆分特征。写 \(A=\mathrm{Cl}(K)/p,\ r_j=\dim_{\mathbf F_p} A^{(\omega^j)}\)，下标模 \(e\)。奇权 \(j\) 移一位得到偶特征 \(\omega^{j+1}\)，其阶控制一组类群分量的总秩。

**定理【本稿推导】。** 取 \(f>1\) 整除 \(e\)，使 \(s=e/f>2\) 为偶数。则
\[
  \sum_{\operatorname{ord}(\omega^{j+1})=f}r_j
  \ \le\ v_p\!\left(\left|N_{\mathbf Q(\zeta_f)/\mathbf Q}B_{2,\psi}\right|\right)
  \ \le\ \tfrac32\varphi(f)-\frac{\varphi(f)\log 6}{\log p}
  \ <\ \tfrac32\varphi(f).                                             \tag{1}
\]
这里 \(\psi\) 是导子 \(p\)、精确阶 \(f\) 的任一复 Dirichlet 特征，\(B_{2,\psi}\) 为广义 Bernoulli 数。定理对类群没有费马假设。

## 1. 从类群到有理整数

在 \(K\) 中唯一的 \(p\) 上素为主，\(\mathcal O_K[1/p]\) 的 Brauer 群无 \(p\) 挠：仅有一处有限素容许非零局部不变量，而不变量之和为零。Kummer 正合列与 \(K_2\) 的有限系数比较遂给自然的驯群同构
\[
                K_2(\mathcal O_K)/p \simeq A\otimes \mu_p .
\]
这里用的是 \(K_2(\mathcal O_K)/p\simeq H^2_{\rm et}(\mathcal O_K[1/p],\mu_p^{\otimes2})\)；识别一次 Kummer 系数后还留一个 \(\mu_p\) 扭，故移位的方向为 \(j+1\)。[Jordan–Klagsbrun–Poonen–Skinner–Zaytman，第 2 节](https://arxiv.org/html/1703.00108v3#S2)

对 \(b\mid f\)，记 \(F_b\) 为次数 \(b\) 的实圆分子域。令 \(L_b=v_p(|K_2(\mathcal O_{F_b})|)\)。在各整数环反转 \(p\) 后扩张有限平展，限制与转移识别素于 \(p\) 次子扩张的不变部分。返回整数环对 \(p\) 部分无影响，由局部化列中有限剩余域的 \(K_2=0,\ |K_1|=p-1\) 得出。因子群阶素于 \(p\)，这些识别也与模 \(p\) 商相容。按纯特征的阶分解，\(L_b=\sum_{a\mid b}l_a\)，其中 \(l_a\) 是精确阶 \(a\) 的整 \(p\) 群的长度。故 (1) 左端至多为 \(l_f\)。

对这些实阿贝尔域，Birch–Tate 公式的奇素部分给 \(L_b=v_p(w_2(F_b)|\zeta_{F_b}(-1)|)\)。每个 \(w_2(F_b)\) 均素于 \(p\)：若有 \(p\) 因子，则平方圆分特征在 \(\mathrm{Gal}(K/F_b)\) 上平凡，而其阶 \(e/b\ge s>2\)。将 \(\zeta_{F_b}\) 分解为次数整除 \(b\) 的特征的 \(L\) 函数，按除数 Möbius 反演，因 \(f>1\) 平凡特征的 \(\zeta_{\mathbf Q}(-1)\) 被消去。每个剩余原始特征 \(\chi\) 有 \(L(-1,\chi)=-B_{2,\chi}/2\)，而 \(2\) 在 \(p\) 处为单位。因此
\[
 l_f=v_p\!\left(\left|\prod_{\operatorname{ord}\chi=f} B_{2,\chi}\right|\right)
     =v_p\!\left(\left|N_{\mathbf Q(\zeta_f)/\mathbf Q} B_{2,\psi}\right|\right).
\]
此等式只涉及较低阶的 \(K_2\) 和实阿贝尔域的已证特殊值公式。[Belabas–Gangl，Birch–Tate 公式及其适用范围](https://www.math.u-bordeaux.fr/~kbelabas/research/K2.pdf#page=2)

## 2. 范数的上界

\(\psi\) 偶且非平凡，将 \(a,p-a\) 配对得 \(\sum_{a=1}^{p-1}\psi(a)a=0\)。因此
\[
                     B_{2,\psi}=p^{-1}\sum_{a=1}^{p-1}\psi(a)a^2.
\]
对 \(\ker\psi\) 的每个陪集，其元素的平方和在 \(\mathbf F_p\) 中为零，因为核的阶 \(s>2\)。分陪集求和证明 \(B_{2,\psi}\) 是代数整数。将 \(B_2(x)\) 的绝对收敛 Fourier 级数代入 \(p\sum_a\psi(a)B_2(a/p)\)，用原始 Gauss 和的绝对值 \(\sqrt p\)，得
\[
                 0<|B_{2,\psi}|=\frac{p^{3/2}}{\pi^2}|L(2,\bar\psi)|
                                      \le p^{3/2}/6.
\]
对全部共轭取积，所得非零有理整数若被 \(p^l\) 整除，其绝对值至少 \(p^l\)。这证明 (1)。

## 3. 排除中点两侧和四次特征对

* 若 \(p\equiv1\bmod4\)，则 \(g\) 为偶数。取 \(f=2\) 得 \(r_{g-1}\le1\)。另外 \(r_g=0\)：它下降到 \(\mathbf Q(\sqrt p)\)，实二次 Minkowski 界使每个类有范数至多 \(\sqrt p/2\) 的整理想代表；这种理想数至多 \(\sum_{n\le\sqrt p/2}d(n)\le (\sqrt p/2)(1+\log(\sqrt p/2))<p\)。在圆分单位向所有奇目标的实际杯积均为零的分支，任一 \(r_j=1\) 要求反侧实权 \(r_{1+j}>0\)。因此 \(r_{g-1}=0\)。反射依次给 \(r_{g+2}\le r_{g-1}=0\) 与 \(r_{g+1}\le1+r_g=1\)，再用 \(r_{g+2}=0\) 排除 \(r_{g+1}=1\)。故所有这类零杯积分支都有 \(r_{g-1}=r_{g+1}=0\)，涵盖秩六 A–D。这里要求 \(p\equiv1\bmod4\)，使所排的两个权确实为奇数。[单奇权杯积准则与反射](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)
* 若 \(f=3,4,6\) 且满足定理的整除与奇偶条件，则 (1) 给同阶的两个移位分量总秩至多二。因此秩六 A、C 型的三维奇权 \(d\) 不能有 \(\operatorname{ord}(\omega^{1+d})=2,3,4,6\)，对 \(p\ge37\) 这些阶若出现在偶特征中均满足 \(s>2\)；阶一对应 \(d=-1\)，已由 \(B_2=1/6\) 排除。B 型两条二重奇权也不能同时占据一个这样的共轭对。例若 \(p\equiv17\bmod24\)，原候选 B 型中的 \(d=e/4-1,\ t=3e/4-1\)（模 \(e\)）给两个四次特征，需总秩四，直接与 (1) 矛盾。此处排除指定权谱，不排除整个素数同余类。[秩六 A–D 的谱表](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

## 4. 一项只含整数的非零杯积检验

设 \(p\equiv1\bmod4,\ p\ge37\)。在 \(f=2\) 时，精确阶块只含一个特征，且其整长度至多一。置
\[
 T(p)=\sum_{\substack{1\le b<\sqrt p\\ b\ \mathrm{odd}}}
                   \sigma_1((p-b^2)/4).
\]
实二次域的 Siegel 公式给 \(\zeta_{\mathbf Q(\sqrt p)}(-1)=2T(p)/60\)。另一方面它等于 \(B_{2,\psi}/24\)，故 \(B_{2,\psi}=4T(p)/5\)。因此
\[
 p\mid T(p)\quad\Longleftrightarrow\quad r_{g-1}=1 .
\]
满足此整数整除的每个素数，在权 \(g-1\) 的圆分单位杯积必非零，由第 3 节的单奇权准则得出。它直接排除该指数的秩六第二情形。对 \(p=89209\) 的 149 项求和给 \(T(p)=5352540=60p\)。独立地用第 2 节的平方特征和得到 \(B_{2,\psi}=4282032=48p\)。于是其权 \(44603\) 的杯积确实非零。该例已在既有有限区间内，此处验证的是指定的杯积分量。[Zagier，Siegel 公式的推导](https://people.mpim-bonn.mpg.de/zagier/files/scanned/QuadraticToModularFunctions/fulltext.pdf#page=5)
