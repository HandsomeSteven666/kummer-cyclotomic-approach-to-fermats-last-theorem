# 剩余次数筛去实类群分量

沿用[偶不分歧根式下降](SECOND_CASE_EVEN_RADICAL_DESCENT.md)和[小素数的自动圆分单位检测](SECOND_CASE_AUTOMATIC_CIRCULAR_SYMBOL.md)。本页按辅助素数的剩余次数缩小实类域分裂条件，并给出一个无需实子域类数输入的实际下降例。

令 \(K=\mathbb Q(\zeta_p)\)，\(F=K^+\)，\(\Delta=\operatorname{Gal}(K/\mathbb Q)\)，\(A=\mathrm{Cl}(K)/p\mathrm{Cl}(K)\)，以 \(A_j\) 表示 \(\omega^j\) 分量，\(\omega\) 为模 \(p\) 圆分字符。\(A^+\) 由偶分量组成，与 \(\mathrm{Cl}(F)/p\mathrm{Cl}(F)\) 由范数及延拓识别。令 \(C_f\subseteq\Delta\) 是阶 \(f\) 的子群，置
\[
r_f=\dim(A^+)^{C_f}=\sum_{j\ {\rm even},\, f\mid j}\dim A_j .
\]

## 1. 自动分裂判据

若 \(\ell\ne p\) 在 \(K\) 中的剩余次数为 \(f\)，则每个 \(\mathfrak q\mid\ell\) 被 \(C_f\) 固定，故其类的正投影位于 \((A^+)^{C_f}\)。因此 \(r_f=0\) 时，上一轮所需的实类域分裂条件自动成立。若待测偶根式为 \(\omega^k\) 类，Kummer 配对使相对 Artin 线为 \(\omega^{1-k}\)，所以检测非零还要求 \(f\mid k-1\)。

可以只用伯努利数来证明 \(r_f=0\)。若非平凡偶分量 \(A_j\ne0\)，Kummer 对偶给一个 \(\omega^{1-j}\) 的奇不分歧根式。取根理想的 \(p\) 阶类，在奇根式空间上单射。因为核来自全局单位，而单位的奇部分模 \(p\) 次方仅由 \(\zeta_p\) 生成，其根扩张在 \(p\) 上分歧。故 \(A_{1-j}\ne0\)，再由 [Herbrand 定理](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html) 知 \(p\mid\operatorname{num}(B_j)\)。平凡分量 \(A_0\) 为零，因为向 \(\mathbb Q\) 取范数再延拓是 \(\Delta\) 的求和，而 \(|\Delta|\) 与 \(p\) 互素。于是
\[
\boxed{\quad
f\nmid j\ \text{对每个不规则指标 }j
\quad\Longrightarrow\quad r_f=0 .
\quad}
\tag{1}
\]
这里仅用经典反射的一侧及 Herbrand 的必要方向，参见 [Gras 的圆分反射分析](https://numdam.org/articles/10.5802/pmb.a-128/)。

## 2. 固定剩余次数的同步 GRH 界

固定奇 \(f\mid p-1\)，取一个非零 \(\omega^k\) 偶不分歧根式，且 \(f\mid k-1\)。设 \(V=(A^+)^{C_f}\oplus\mathbb F_p(\omega^{1-k})\)。取 \(A\) 的对应商，令 \(L/K\) 为其初等不分歧扩张。唯一的 \(p\) 上素理想为主，故该处的分解群给出 \(\operatorname{Gal}(L/\mathbb Q)=V\rtimes\Delta\) 的补群。\(C_f\) 在 \(V\) 上作用平凡，因而其补群中的提升是中心的。加上 \(K_2=\mathbb Q(\zeta_{p^2})\) 时，不分歧扩张和全分歧层在 \(K\) 上不相交。用 \(K_2/\mathbb Q\) 的驯部分选补群，\(C_f\) 仍为中心子群。

对 \(d\mid f\)，置 \(K_d=K^{C_d}\)，并对两条线（待测根式线与 \(K_2/K\) 的野线）的子集 \(S\)，令 \(M_{d,S}\) 是保留 \((A^+)^{C_f}\) 及 \(S\) 的扩张在 \(C_d\) 下的固定域。其次数为
\[
[M_{d,S}:\mathbb Q]=\frac{p-1}{d}\,p^{r_f+|S|}.
\]
对这些域用[平滑素理想和](SECOND_CASE_SMALL_PRIME_DETECTION.md)，除以各自绝对次数，再按 \((-1)^{|S|}\) 容斥两条非零线。对有理素数的一次项，这正保留 \(\ell\bmod p\in C_d\)、正投影为零且两条线非零的素数。因为 \(\ell\) 先在 \(K_d\) 完全分裂，在更大域中次数一恰等价于相关相对 Artin 元平凡。其相对 \(K\) 的 Artin 元只是再取与 \(p\) 互素的剩余次数幂。对 \(d\mid f\) 再按 \(\mu(f/d)\) 求和，就把 \(\ell\bmod p\in C_f\) 收紧为阶恰等于 \(f\)。

在这些域的 Dedekind \(\zeta\) 函数的 GRH 下，平滑主项为
\[
\frac{X\varphi(f)}{2(p-1)p^{r_f}}(1-1/p)^2,
\]
因为 \(\sum_{d\mid f}\mu(f/d)d=\varphi(f)\)。每个域的根判别式对数为 \(O(\log p)\)，由未取商的域在 \(K\) 上只有 \(K_2\) 一条分歧层及判别式塔公式推出。因而 [Grenié–Molteni 平滑公式](https://arxiv.org/abs/1312.4465)在归一化后的总误差为 \(O(\tau(f)\sqrt X\log p)\)。这里 \(\log X\ll\sqrt X\)。去掉 \(p\) 与总剩余幂次至少二的项另花 \(O(\tau(f)\sqrt X)\)，因为每个有理素数幂的对数系数除以绝对次数后至多为 \(\log\ell\)。比较得到
\[
\ell\ \ll\
\left(\frac{(p-1)\tau(f)}{\varphi(f)}\right)^2
p^{2r_f}(\log p)^2
\tag{2}
\]
的检测素数，其剩余次数恰为 \(f\)，并满足 \(p^2\nmid\ell^f-1\)。被删去的正分量在此剩余次数自动为零，故它确实在整个实类域上分裂。界 (2) 把 \(r_+\) 换成 \(r_f\)，但对固定 \(f=3\) 一般仍不足以落入原范数种子范围。

## 3. \(p=1327\) 的下降核验

取 \(p=1327,\ell=347,f=3\)。伯努利递推给唯一不规则指标 \(k=466\)，故 \(3\nmid k\) 且 \(3\mid k-1\)。由 (1)，该素数所需的实类域分裂无需知道 \(h_F\)。其范数种子参数 \(d=91\)，满足 \(1327>1+12(91-1)\)，故原种子及自动圆分单位判据适用。

为核验该行检测整个偶不分歧根式空间，用经典相对类数公式
\[
h^-=Qw\prod_{\chi\ {\rm odd}}(-B_{1,\chi}/2),\qquad Q\in\{1,2\},\quad w=2p .
\]
参见 [Sharifi 的圆分域讲义](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)。取 \(\omega\) 为 Teichmüller 提升，计算
\[
pB_{1,\omega^{-m}}=\sum_{a=1}^{p-1}a\omega(a)^{-m}\pmod{p^3}
\quad(m=1,3,\ldots,p-2).
\]
在 \(m=1\) 时和模 \(p\) 非零，恰消去 \(w\) 的一位 \(p\)。其余各和均被 \(p\) 整除，只有 \(m=861\) 的和被 \(p^2\) 整除，模 \(p^3\) 的值为 \(1241454945\ne0\)。故 \(v_p(h^-)=1\)，偶不分歧根式空间恰一维。

取 \(u=\prod_{j=2}^h\eta_j^{j^{-466}\bmod p}\)。由[圆分单位的局部对数公式](AUXILIARY_CHARACTER_COVERAGE.md#2-浅层对数核的字符恰为不规则指标)，它的局部对数模 \(p\) 为零。为免用全局单位指数，直接在实局部域看对数。主单位的对数同构到最大理想 \(\mathfrak p_F\)，局部 \(p\) 次方的对数在 \(p\mathfrak p_F\) 内。模 \(pO_F\) 为零留下的可能边界 \(pO_F/p\mathfrak p_F\) 是平凡字符，而 \([u]\) 属于非平凡字符 \(466\)。因此其局部类为零。原有限域检测值 \(1132\ne0\bmod1327\) 又保证它在全局非 \(p\) 次方，故这一行检测整个一维空间。于是偶根式下降排除该指数的第二情形，整个论证没有使用实子域类数与 \(1327\) 互素。这是已覆盖指数的一条替代证明。

[复算程序](second_case_residue_degree_class_filter_checks.py)保存广义伯努利残值、三次种子符号和剩余次数容斥的核验。[证书](second_case_residue_degree_class_filter_checks.json) 一般指数仍缺能进入种子范围的检测素数。
