# 偶根式的精确剩余次数检测

设 \(p\ge5\) 为素数，\(K=\mathbb Q(\zeta_p)\)，\(\Delta=\operatorname{Gal}(K/\mathbb Q)\)。给定一条非零偶不分歧根式特征线 \(\mathbb F_p[u]\)，令 \(L=K(\sqrt[p]{u})\)，记 \(U\le\Delta\) 为 \(\Delta\) 在 \(\operatorname{Gal}(L/K)\) 上的作用核。取任一 \(f\mid |U|\)，写 \(b=(p-1)/f\)；\(f\) 是奇数。下文在统一尺度内同时指定剩余次数恰为 \(f\)、目标根式符号非零和 \(p^2\nmid\ell^f-1\)。这个结论适用于由实伪单位表示的根式。

## 1. 归一化的完全分裂素数和

固定非零非负的 \(w\in C_c^\infty((1/2,1))\)，其 Mellin 变换为 \(W\)。若 \(J/\mathbb Q\) 是仅在 \(p\) 分歧的 Galois 域，根判别式 \(\operatorname{rd}(J)\le p^3\)，则
\[
 \Theta_J(Y):=\sum_{\substack{\ell\ne p\ {\rm prime}\\
                             \ell\ \mathrm{splits\ completely\ in}\ J}}
       w(\ell/Y)\log\ell
  =\frac{YW(1)}{[J:\mathbb Q]}+O_w(Y^{31/32}\log p)\qquad(Y\ge2).
 \tag{1}
\]
常数与域次数无关。将 \(-\zeta_J'/\zeta_J\) 的平滑显式公式除以 \(n_J=[J:\mathbb Q]\)。由 [Cureton–Thorner 的任意数域无零点定理](https://hexagonmath.org/2610.00200v2)，非平凡零点的实部至多 \(31/32\)。单位高度内零点数为 \(O(\log D_J+n_J\log(|t|+3))\)，而 \(W\) 在临界带上快速衰减。故归一化零点误差为 \(O_w(Y^{31/32}(1+\log\operatorname{rd}(J)))\)。零点计数和移线见[平滑显式公式](SECOND_CASE_FINITE_ZERO_WINDOW.md#2-平滑公式只需要有限高度)及[紧支撑权重的移线](SECOND_CASE_UNIFORM_SPLIT_WINDOW.md#1-单个素数模数的完全分裂主项)。

在有理素数幂 \(\ell^j\) 上，归一化的全部素理想对数权重至多 \(\log\ell\)。所以删去 \(j\ge2\) 的代价为 \(O_w(\sqrt Y\log^2Y)\)，删去 \(p\) 的一次项为 \(O_w(\log p)\)。其余有理素数的一次系数因 Galois 性恰为完全分裂指示函数。合并得到 (1)。若采用其他固定无零点边界 \(\theta>1/2\)，同一证明将 \(31/32\) 换成 \(\theta\)。

## 2. 同时控制剩余类、正投影和两条非零线

记 \(C_f\le\Delta\) 为阶 \(f\) 的子群。可选取 \(\mathrm{Cl}(K)/p\mathrm{Cl}(K)\) 的正部的任一 \(\Delta\) 稳定商 \(V_0\)，要求 \(C_f\) 在其上作用平凡，设 \(r=\dim_{\mathbb F_p}V_0\)。可以取 \(V_0=0\)；若想消去所有在次数 \(f\) 可见的正投影，就取整个 \(C_f\) 固定的正部作为商。目标要求 \(\ell\) 上的 Artin 元在 \(V_0\) 中为零、在 \(\mathbb F_p[u]\) 的对偶线上非零，且 \(p^2\nmid\ell^f-1\)。

以 \(H/K\) 表示保留 \(V_0\) 和目标 Artin 线 \(N\) 的不分歧扩张。两者独立，因为 \(N\) 是奇字符。唯一的 \(p\) 上素理想为主，故在 \(H/K\) 中完全分裂，\(p\) 上的绝对分解群提供 \(\Delta\) 的补群。补群内的 \(C_f\) 因作用平凡而居于中心。再令 \(T\) 是 \(\mathbb Q(\zeta_{p^2})/\mathbb Q\) 中唯一的次数 \(p\) 子域。\(KT/K\) 全分歧，因而 \(H\cap KT=K\)，\(HT/\mathbb Q\) 的群是 \(((V_0\oplus N)\rtimes\Delta)\times C_p\)。最后的 \(C_p\) 正是野分歧线。对任意 \(\ell\ne p\)，该线的 Frobenius 为零当且仅当 \(p^2\mid\ell^{p-1}-1\)。若 \(\ell\) 在 \(K\) 中的剩余次数为 \(f_\ell\)，由于 \(f_\ell\mid p-1\)，这也等价于 \(p^2\mid\ell^{f_\ell}-1\)。

对 \(d\mid f\) 和两条线 \(\{N,C_p\}\) 的任意子集 \(S\)，保留 \(V_0\) 及 \(S\) 对应的线，并取补群中 \(C_d\) 的固定域 \(J_{d,S}\)。这些域均为 Galois，且
\[
 [J_{d,S}:\mathbb Q]=\frac{p-1}{d}\,p^{r+|S|},
 \qquad \operatorname{rd}(J_{d,S})\le p^2.
\]
根判别式界来自 \(H/K\) 不分歧，以及 \(HT=H(\zeta_{p^2})\) 的相对判别式整除 \(X^p-\zeta_p\) 的多项式判别式，后者生成 \((p^p)\)。子域的根判别式不超过全域的根判别式。完全分裂要求 \(\ell\bmod p\in C_d\)，同时 \(V_0\) 和 \(S\) 中的投影为零。对于 \(\ell\bmod p\in C_d\)，投影到相对 \(K\) 的 Artin 元只需乘上 \(f_\ell\)，保持零与非零。这一群论构造也见[固定次数的容斥](SECOND_CASE_RESIDUE_DEGREE_CLASS_FILTER.md#2-固定剩余次数的同步-grh-界)。

记 \(A_m(Y)\) 为 \(\ell\bmod p\in C_{f/m}\)、\(V_0\) 上投影为零且两条线均非零的加权素数和，其中 \(m\mid f\)。在 (1) 中按两条线容斥，得到
\[
 A_m(Y)=\frac{\mathcal M}{m}+O_w(Y^{31/32}\log p),\qquad
 \mathcal M=\frac{YW(1)}{b p^r}(1-1/p)^2 .
 \tag{2}
\]
对 \(m\mid f\) 用 \(\mu(m)\) 容斥，便得到精确次数 \(f\) 的加权和
\[
 \frac{\varphi(f)}{f}\mathcal M
 +O_w\!\left(2^{\omega(f)}Y^{31/32}\log p\right).
 \tag{3}
\]
因此存在合格检测素数
\[
 \ell\ll
 \left(b p^r\,2^{\omega(f)}\frac f{\varphi(f)}\log p\right)^{32}.
 \tag{4}
\]
若只要求 \(f_\ell\mid f\)，直接用 \(m=1\)，上界为 \(O((bp^r\log p)^{32})\)。式 (2)–(4) 不要求 GRH 或实类数与 \(p\) 互素。

## 3. 将精确次数的容斥损失降为对数幂

对 (2) 中 \(m=1\) 的素数，每颗 \(\ell\) 赋整数标签 \(j_\ell\) 使 \(\ell\bmod p\) 为 \(C_f\) 的固定生成元的 \(j_\ell\) 次幂，取 \(0\le j_\ell<f\)。对 \(m\mid f\)，有 \(m\mid j_\ell\) 当且仅当 \(\ell\bmod p\in C_{f/m}\)。故 \(A_m\) 正是标签被 \(m\) 整除的加权和，而精确次数要求 \(\gcd(j_\ell,f)=1\)。标签可重复，权重非负即可用筛。

取 \(z=(\log p)^2\)，只筛去整除 \(f\) 且不超过 \(z\) 的素因子 \(q\)。此筛的密度函数为 \(g(q)=1/q\)，对其他素数置零，筛维数至多 1。Mertens 估计给 \(\prod_{w<q\le z}(1-g(q))^{-1}\ll\log z/\log w\)。取固定充分大的 \(s\)，用层次 \(\lfloor z^s\rfloor\) 的下界筛权，权重绝对值至多 1，得到小因子筛后的下界
\[
 \frac12\,\mathcal M\prod_{\substack{q\mid f\\q\le z}}(1-1/q)
  -O_w(z^sY^{31/32}\log p).
\]
这里只使用 [Ford 的筛法讲义，定理 3.6](https://ford126.web.illinois.edu/sieve2023.pdf#page=39) 的筛权基本引理，其点态不等式可对非负实权重求和。

对 \(q\mid f,\ q>z\) 的大因子，直接减去各 \(A_q(Y)\) 的和。因 \(\omega(f)\le\log p/\log 2\) 且 \(\sum_{q\mid f,\ q>z}1/q\le\log p/(z\log z)\)，其主项为 \(o(\mathcal M/\log z)\)，其误差已包含在 \(O_w(z^sY^{31/32}\log p)\) 内。又由 Mertens 估计，小因子筛的主项 \(\gg \mathcal M/\log z\)。所以存在绝对常数 \(C\)，使得对每个充分大的 \(p\)，存在满足全部条件的检测素数
\[
 \boxed{\ \ell\ll (b p^r)^{32}(\log p)^C,\qquad
         \operatorname{ord}_p(\ell)=f.\ } \tag{5}
\]
例如可取 \(C=32(2s+2)\)。若 \(f=|U|\)，\(b\) 就是作用阶。故作用阶固定时，取 \(V_0=0\) 可在对数幂窗口中要求最大允许剩余次数，同时排除野线为零。若 \(b=4\)，可见的正部也自动为零，因为次数四子域的实子域是实二次域，其类数小于 \(p\)；这是 Minkowski 界与 \(\sum_{n\le X}\tau(n)\le X(1+\log X)\) 的直接推论。

## 4. 每个奇次剩余次数都可再指定一个圆分单位符号

**正则权重。** 对每个奇数 \(f>1\) 且 \(f\mid p-1\)，至少有一个偶数 \(2\le k\le p-3\) 满足 \(k\equiv1\bmod f\) 且 \(p\nmid\operatorname{num}(B_k)\)。为证此事，置 \(E=K^{C_f}\)，其次数 \(b=(p-1)/f\) 为偶数，\(E\) 为 CM 域。这些候选权重恰有 \(b/2\) 个。它们配对的奇特征 \(\omega^{1-k}\) 正是 \(E\) 的奇特征。由 Herbrand–Ribet，每个不规则候选贡献一个非零负类群分量。因 \(p\nmid f\)，范数与理想延拓识别 \(K\) 的 \(C_f\) 固定 \(p\)-类群与 \(E\) 的 \(p\)-类群。故不规则候选的个数至多 \(v_p(h^-(E))\)。见 [Ribet 原文](https://math.berkeley.edu/~ribet/Articles/invent_34.pdf)。

由于 \(E\subsetneq K\)，其单位根只有 \(\pm1\)。对每个单位 \(\varepsilon\)，\(\varepsilon/\bar\varepsilon\) 的各共轭绝对值均为 1，故为单位根。若该比值是 \(-1\)，则 \(\varepsilon^2\) 是 \(E^+\) 的单位，\(E/E^+\) 在 \(p\) 处由一个单位开平方生成。奇剩余特征下这样的二次扩张至多不分歧，与 \(p\) 全分歧矛盾。因此 Hasse 单位指数为 1。判别式比为 \(D_E/D_{E^+}=p^{b/2}\)。对导子 \(p\) 的每个非主特征，周期性与分部求和给 \(|L(1,\chi)|\le\log p+2\)，其中前 \(p-1\) 项由调和和控制，余项至多 1。相对类数公式于是给出
\[
 \frac{h^-(E)}{p^{b/2}}
 \ \le\ 2\left(\frac{\log p+2}{2\pi p^{1/4}}\right)^{b/2}
 \ \le\ 2\left(\frac{2}{\pi\sqrt{\mathrm e}}\right)^{b/2}<1.
\]
中间的最大值在 \(\log p=2\) 取得，最后用 \(b\ge2\)。所以 \(b/2\) 个候选不可能全部不规则。类数公式见[圆分域讲义](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html)。

**检测和保持。** 对上述 \(k\)，取权重 \(k\) 的圆分单位 \(u_k\)。它在 \(p\) 上不可开 \(p\) 次根，因而给出独立的分歧偶根式线。此线的 Artin 权重是 \(1-k\)，在 \(C_f\) 上平凡。它与不分歧根式空间及野线直和，后一项用根式的奇偶特征区分。局部非开根判据见[圆分单位对数公式](AUXILIARY_CHARACTER_COVERAGE.md#2-浅层对数核的字符恰为不规则指标)。

在第 2 节再加入 \(K(\sqrt[p]{u_k})\)，相对群成为初等阿贝尔 \(p\)-群，由互素阶分裂定理取 \(\Delta\) 补群，\(C_f\) 仍居于中心。新的一层也由单位开 \(p\) 次根给出，故根判别式至多再乘 \(p\)，仍满足 (1) 的界。改为在三条线作容斥，把 (2) 的 \((1-1/p)^2\) 换成 \((1-1/p)^3\)，次数因子仍为 \(p^{r+|S|}\)，误差只增一个绝对常数。因此 (4) 和 (5) 可同时要求 \(u_k\) 的剩余符号非零。

若 \(V_0\) 取整个次数 \(f\) 可见的正部，这些素数满足[一般理想下降的支撑保持条件](SECOND_CASE_NORM_IDEAL_DESCENT.md#3-检测条件与最小状态的类障碍)。正投影为零使奇根式的符号平凡，非平凡圆分单位符号保证进入支撑的素理想留在高因子。此前针对每个剩余次数选择正则权重的条件，由本节的类数界统一解决。

当 \(b=6,8\) 时，整个可见正部也为零。由范数与理想延拓，该正部等同于 \(E^+\) 的类群模 \(p\)。\(b=6\) 时用素数导子的循环三次域类数小于 \(p\)。\(b=8\) 时用循环实四次域的类数及其二次子域类数之比，以及二次子域自身的类数，均小于 \(p\)。因此在 \(b=4,6,8\) 时，(5) 无需正类群假设就同时给出检测与保持，且上界仅是 \(p\) 的对数幂。见 [Moser–Payan 的三次域定理](https://www.jstage.jst.go.jp/article/jmath1948/33/4/33_4_701/_pdf)与 [Moser 的实四次域定理 B](https://www.numdam.org/item/STNG_1979-1980__8__A3_0/)。

起点仍需另证。特别是对固定 \(b\) 与 \(f=(p-1)/b\)，(5) 控制的是有理素数大小，\(\ell^f\) 一般超出已知范数纤维判据。[大剩余次数的逐比值判据](SECOND_CASE_LARGE_RESIDUE_SEEDS.md)可在这一尺度上复算实际起点，并有仅用大剩余次数辅助素数完成下降的实例。

## 5. 实际作用阶为八的下降

取 \(p=3664249\)。唯一的三个不规则指标为 \(39940,1374094,3441970\)。其中 \(1374094\) 的作用阶为八，作用核阶为 \(458031\)。可直接在 \(K\) 的八次子域 \(E\) 内核验这一低阶障碍确实存在。取模 \(p\) 原根 \(g=11\)，对 \(0\le j<8\) 令 \(S_j\) 为 \(g^j\langle g^8\rangle\) 的最小正整数代表之和。令 \(\chi(g)=\zeta_8\)，则
\[
 B_{1,\chi}=-433+975\zeta_8+191\zeta_8^2+381\zeta_8^3.
\]
这是 \(\sum_{j=0}^3 (2S_j/p-458031)\zeta_8^j\)，因为 \(S_{j+4}=458031p-S_j\)。由第 4 节的单位指数与相对类数公式，\(h^-(E)\) 是该广义 Bernoulli 数在 \(\mathbb Q(\zeta_8)\) 上的范数除以 \(8\)，算得 \(217718682833=59417p\)。

闭合这个指数使用完全分裂素数 \(\ell=102598973=28p+1\)。对三项奇权重用 \(N=66\) 个候选的子集和产生短关系，权重和不超过 \(2211\)。这两个上界足以核对[整数起点](SECOND_CASE_SPARSE_DILATION_SEED.md#2-不必事先搜索短关系)和[全共轭支撑保持](SECOND_CASE_CONJUGATE_PRIME_DESCENT.md#3-保持同一有理素数上方的全部支撑)的全部不等式。三个异常广义 Bernoulli 和模 \(p^3\) 都是 \(p^2\) 的非零倍数，故 \(v_p(h^-(K))=3\)。对应的三个圆分单位均给出偶不分歧根式，且在同一 \(\ell\) 上各有非零符号。于是它们张成全部偶不分歧根式空间，\(\ell\) 的共轭行共同检测该空间。严格支撑下降排除该指数的第二情形，无需实类数输入。此指数在既有连续覆盖内，这里给出独立的下降证书。[复算程序](verify_second_case_exact_order.py) · [证书](second_case_exact_order_checks.json)
