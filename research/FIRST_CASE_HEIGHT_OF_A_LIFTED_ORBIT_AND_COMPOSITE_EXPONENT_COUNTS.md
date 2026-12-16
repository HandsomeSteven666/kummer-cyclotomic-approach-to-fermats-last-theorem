# 第一情形原轨道的射影高度与整数指数计数

**定理【本稿推导】。** 假设实际第一情形参数轨道含有某个代数数 \(a/b\) 在 \(K\) 的一颗 \(p\) 上素处的约化，写 \(k=[K:\mathbf Q]\)。只要求其射影约化有定义且不在 \(0,1,\infty\)。令 \(d=\ell_p-1\)，其中 \(\ell_p\) 是最小非零费马商的底数。以第 1 节的轨道高度 \(H\) 表示六个参数共享的高度。除去已有有限验证的初始范围，必有以下至少一项成立。

* \(\log p\le k(\log 2+dH)\)。
* 存在 \(4\le n\le d/2\)，写 \(h=\varphi(n)\)，使
  \[
                       \log p\le k\bigl(\tfrac h2\log h+2nhH\bigr).       \tag{1}
  \]

这给任意一个固定的非退化代数轨道 \(\ell_p\gg_{a/b}\sqrt{\log p}\)，包括六个重排都是代数单位、无实共轭的轨道。先前的固定轨道论证要求找到模长至少二的共轭或非单位。若轨道含有一个阶为 \(D\) 的成员，(1) 中可直接取 \(k=\varphi(D),\,H\le\log 2\)，该成员可以与共同首败的承载成员不同。[此前固定轨道的判据，§6](FIRST_CASE_POLLACZEK_MINORS_AND_THE_LEAST_NONWIEFERICH_BASE.md) · [特征零的全参数及全分母秩定理](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

## 1. 同一轨道上的齐次行

取 \(a,b\in\mathcal O_K\) 且 \(ab(a-b)\ne0\)。置 \(\mathfrak a=(a,b)\)，在每个复嵌入 \(\sigma\) 处写
\[
 M_\sigma=\max\{|\sigma a|,|\sigma b|,|\sigma(a-b)|\},\qquad
 kH=\sum_{\sigma:K\hookrightarrow\mathbf C}\log M_\sigma-\log N\mathfrak a .
\]
共同缩放 \(a,b\) 不改变 \(H\)。每个重排都可写成 \(u/v\)，其中 \(u,v\) 是 \(a,b,a-b\) 中两项的带符号选择，且 \((u,v)=\mathfrak a\)。对应三项 \(u,v,u-v\) 的绝对值逐嵌入仍是原来的三项，所以各重排有相同的 \(H\)。实际 \(p\) 上素处归一化后，\(a,b,a-b\) 都是局部单位。

对首败的承载成员 \(u/v\)，普通行各列为 \((u/v)^{\alpha_j}\)，其中 \(0\le\alpha_j\le 2n\)。逐行乘 \(v^{2n}\)。对于指标 \(b'\in U_n,\ 1\le b'<n\) 的混合行，另取一个重排 \(u'/v'\)。其各列为 \((u/v)^{\alpha_j}(u'/v')^{s_j}\)，其中 \(0\le\alpha_j\le n,\ 0\le s_j\le n\)。逐行乘 \(v^n(v')^n\)。得到的每个元素都是 \(a,b,a-b\) 的带符号乘积，齐次次数恰为 \(2n\)，每个嵌入处的模不超过 \(M_\sigma^{2n}\)。一经局部射影归一化，这些行缩放在实际 \(p\) 上素处均可逆。[原始行和共同首败，Granville–Monagan 定理 4、引理 18](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf)

若原有限域轨道并非全部满足 \(t^d=1\)，存在上述范围内的共同首败 \(n\)。特征零全参数定理在对应的代数轨道、这一承载重排处给出满秩。若复数轨道是原始六次根，其允许约化也满足同一二次方程，已由经典引理 13 排除。选一个非零 \(h\) 阶子式 \(\Delta\)。则
\[
      \mathfrak b=(\Delta)\mathfrak a^{-2nh}
\]
是非零整理想。由于实际模 \(p\) 存在核，局部取 \(\mathfrak a\) 的生成元作齐次归一化后子式为零，故实际 \(p\) 上素整除 \(\mathfrak b\)。这不要求 \(\mathfrak a\) 是主理想，也不要求 \(p\) 在 \(K\) 不分歧。逐嵌入用 Hadamard 不等式得到 \(p\le N\mathfrak b\le h^{kh/2}\exp(2nhkH)\)，即 (1)。对于一个未指定哪一重排承载的有限证书，可为六个成员各固定一个非零子式，取六个理想范数的乘积；逐素不等式使用实际承载者对应的一项。

若所有实际轨道成员都满足 \(t^d=1\)，在复数中选一个重排 \(u/v\) 使 \(u^d\ne v^d\)。否则原轨道参数与其 \(1-t\) 都在单位圆上，直接解两圆的交点得到 \(t^2-t+1=0\)。因此 \((u^d-v^d)\mathfrak a^{-d}\) 是被该 \(p\) 上素整除的非零整理想。它的范数不超过 \(2^k\exp(dkH)\)，得到第一项。原始六次根及 \(0,1,\infty\) 的约化均已单独处理。

## 2. 允许原点随素数改变

对有限域轨道定义 \(w=\min_{t\in O}\varphi(\operatorname{ord}_p(t))\)。选取达到此最小值的成员，记其阶为 \(D\)。因为 \(D\mid p-1\)，其本原圆分提升 \(\zeta_D\) 可在 \(\mathbf Q(\zeta_D)\) 的某颗 \(p\) 上素处给出指定原点。用 \([a:b]=[\zeta_D:1]\) 便有
\[
 H_D=\frac1{\varphi(D)}\sum_{(j,D)=1}\log\max(1,|1-e^{2\pi i j/D}|)\le \log 2 .
\]
求和取 \(1\le j\le D\)。于是对任意固定 \(C>0,\ 0\le\beta<1\)，满足 \(w\le C\ell_p^\beta\) 的分支有
\[
                 \ell_p\gg_C(\log p)^{1/(2+\beta)}.                      \tag{2}
\]
因为两种情形的上界都不超过绝对常数乘 \(w\ell_p^2\)。当 \(\beta=1\) 时，该论证也给这个分支真正的三次根下界，不损失 \(\log\log p\)。经典小阶引理已经排除了六点轨道的 \(3,4,6\) 三种阶。式 (2) 同样覆盖 \(D=10,12\) 等不在该引理中的阶，且其他轨道成员可有任意阶。例如 \(H_{10}=\tfrac12\log((1+\sqrt5)/2)\)，\(H_{12}=\tfrac14\log(2+\sqrt3)\)。这两个轨道的全部共轭均是单位，模长严格小于二。[经典小阶结论，印刷页 340–341](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=12)

在 \(\mathbf Z[\zeta_{10}]\) 与 \(\mathbf Z[\zeta_{12}]\) 作逐项复算，每个分母 \(n=4,5,8\) 分别在六个承载者取普通和混合行的实际极大子式。36 项范数均非零。对 \(D=10\) 三个分母的最大范数依次为 \(55,6655,47265625\)，对 \(D=12\) 依次为 \(169,35152,592240896\)。另在 \(p=241\) 的分裂素处把每个齐次条目与有限域原行逐列对照。[精确子式与专化复算](verify_first_case_lifted_orbit_height.py)

**随阶变化的计数。** 对同一分支，存在包含其全部可能素指数的有效代数检验，至 \(x\) 的素数个数为
\[
 O_{C,\beta,\varepsilon}\left((\log x)^{(3+2\beta)59/35-1+\varepsilon}\right).
                                                                         \tag{3}
\]
在 \(\sqrt Y<p\le Y\) 取 \(L=\lceil(\log Y)^{59/35+\eta}\rceil\)。BFKS 定理 3 以有限个短区间覆盖该段，至多 \(O_\eta(1)\) 颗例外素数有 \(\ell_p>L\)。对每个 \(\varphi(D)\le CL^\beta\) 的非退化 \(D\)，及每个 \(n\le L/2\)，选取第 1 节至多六项非零范数。它们的对数总和为 \(O(\varphi(D)L^3)\)。另对 \(d\le L\) 取短阶支范数，对数总和为 \(O(\varphi(D)L^2)\)。所有选行、整理想范数和圆分域运算均是有限的。由 \(\varphi(D)\ge D/2^{\omega(D)}=D^{1-o(1)}\)，有 \(\sum_{\varphi(D)\le Z}\varphi(D)\ll_\eta (1+Z)^{2+\eta}\)。因此有关证书的乘积对数至多 \(O_{C,\eta}(L^{3+2\beta+\eta(1+\beta)})\)。每颗非例外素数至少贡献 \(\tfrac12\log Y\)。取 \(Y=\exp(2^j)\) 逐段求和，令 \(\eta\) 充分小，即得 (3)。\(\beta<1/2\) 时，指数比全体第一情形的 \(201/35\) 小。任意固定代数轨道都可直接用第 1 节得到指数 \(142/35+\varepsilon\)，无需先由圆分参数给出轨道。[BFKS 定理 3](https://www.ford126.web.illinois.edu/wwwpapers/FermatQuot.pdf#page=3) · [全体素指数的计数](FIRST_CASE_THE_SIX_MIXED_ROWS_AND_THE_INTEGER_ORBIT_INVARIANT.md)

## 3. 两个原坐标的短乘法关系

设 \(G\in\mathbf Z[T]\) 是次数 \(s\ge1\) 的本原多项式，且原轨道中某个成员满足 \(G(t)=0\bmod p\)。可以选取 \(G\) 的本原整不可约因子 \(g\) 和 \(g\) 的根 \(\tau\)，使之在某颗 \(p\) 上素处约化为 \(t\)。这也包括 \(p\mid\operatorname{lc}(G)\) 或根为模 \(p\) 重根的情形。事实上，先取一个命中的本原因子，在 \(\overline{\mathbf Q}_p\) 将其齐次化分成一次式，并使每个一次式的系数最大 \(p\)-进模为一。由 Gauss 范数的乘法性，剩余的标量是单位。故在 \([t:1]\) 处至少一个一次式的约化消失，其零点就给出所需的代数提升。因 \(t\notin\{0,1\}\) 且 \(t^2-t+1\ne0\)，命中的因子避开这三种退化分支。

记 \(k=\deg g\)，\(M(g)\) 为 Mahler 测度。以 \([\tau:1]\) 表示时，普通的绝对对数 Weil 高度等于 \(\log M(g)/k\)，这是各阿基米德根贡献再加原始首项在有限位贡献的高度公式。加入 \(|1-\tau|\) 使每个阿基米德局部最大值增加至多两倍，所以
\[
               kH\le\log M(g)+k\log2,\qquad k\le s .
\]
各不同原始整因子的 \(\log M(g)\) 非负且总和至多 \(\log M(G)\)。因此第 1 节不论在哪个重排首败，均给
\[
            \log p\ll \ell_p^2(s+\log M(G)) .                            \tag{4}
\]
对一个给定的 \(G\) 同时取各个非退化因子的证书，需支付的次数与高度之和也只用 \(s+\log M(G)\) 一次。

对实际原点定义
\[
 \lambda(t)=\min\{|a|+|b|:(a,b)\in\mathbf Z^2\setminus\{(0,0)\},
                              \ t^a(1-t)^b\in\{1,-1\}\pmod p\}.
\]
若存在这样一条长度 \(s\) 的关系，置 \(a_\pm=\max(\pm a,0)\)，\(b_\pm\) 同理。清分母的多项式为
\[
     G(T)=T^{a_+}(1-T)^{b_+}-\epsilon T^{a_-}(1-T)^{b_-},
                         \qquad \epsilon=\pm1 .
\]
它不恒为零，次数至多 \(s\)，且 \(\|G\|_1\le 2^{b_+}+2^{b_-}\le2^{s+1}\)。若 \(a\ne0\)，其常数项为单位，若 \(a=0\)，其最高项为单位。当该多项式退化为常数时，只有常数单位，不给允许的根。于是 (4) 给每个实际六点参数的限制
\[
                        \lambda(t)\gg\frac{\log p}{\ell_p^2}.            \tag{5}
\]
这项限制也覆盖 \(a,b\) 都非零而两个成员的乘法阶都很大的分支。若某一轨道成员满足 \(\lambda(t)\le C\ell_p^\beta\)，则式 (2) 对此分支亦成立。对所有长度不超过 \(CL^\beta\) 的整数对及两种符号，总的 \(s+\log M(G)\) 为 \(O_C(1+L^{3\beta})\)。用第 2 节的逐因子、逐分母证书计数，得到该分支的素数个数
\[
          O_{C,\beta,\varepsilon}
              ((\log x)^{(3+3\beta)59/35-1+\varepsilon}).
\]
对于 \(\beta<1/3\) 它改进全体第一情形的候选计数；关系只涉及一个坐标时，第 2 节的按圆分次数计数更紧。

更一般地，对任意 \((a,b)\ne(0,0)\)，记 \(s=|a|+|b|\) 以及 \(d'=\operatorname{ord}_p(t^a(1-t)^b)\)。在上述两项分子、分母之间对全部本原 \(d'\) 次根取乘积，即取齐次的 \(\Phi_{d'}\)。得到命中 \(t\) 的整数多项式，次数至多 \(s\varphi(d')\)，对数 Mahler 测度至多 \((s+1)\varphi(d')\log2\)。每个因子若 \(a\ne0\) 有单位常数项，若 \(a=0\) 有单位最高项，故该乘积仍本原。式 (4) 因而给出统一的逐素约束
\[
               s\,\varphi\!\left(\operatorname{ord}_p(t^a(1-t)^b)\right)
                          \gg \frac{\log p}{\ell_p^2}.                   \tag{6}
\]
选择使左侧不超过 \(Y\) 的任意一组单项式和阶。长度恰为 \(s\) 的整数对有 \(4s\) 个，相应可能多项式的总次数与对数测度都为 \(O_\eta(\sum_{s\le Y} s^2(Y/s)^{2+\eta})=O_\eta(Y^{3+\eta})\)。故在这一更广的分支给 \(Y=C\ell_p^\beta\) 时，上述 \((3+3\beta)59/35-1+\varepsilon\) 的计数依然成立。

## 4. 全体第一情形的整数指数

设 \(\mathcal P\) 是上一稿构造的全部第一情形候选素指数，再加入 \(2\) 和有限个初始素数。全局已有对每个 \(\eta>0\) 的界 \(\#\{q\in\mathcal P:q\le y\}\ll_\eta(\log y)^{201/35+\eta}\)。若正整数指数 \(m\) 有原始反例且 \((m,abc)=1\)，则对每颗奇素因子 \(q\mid m\)，取坐标的 \(m/q\) 次幂便得到 \(q\) 的第一情形反例。所以 \(m\) 必属于由 \(\mathcal P\) 生成的乘法半群。

写 \(A=201/35+\eta\)。对每个 \(s>0\)，分部积分给
\[
  \sum_{q\in\mathcal P}q^{-s}
   =s\int_0^\infty \#\{q\in\mathcal P:\log q\le t\} e^{-st}\,dt
   \ll_\eta \Gamma(A+1)s^{-A}.
\]
对 \(0\le t<\log2\) 计数为零，所以所用界对全部 \(s>0\) 一致。Euler 乘积的对数为 \(\sum_{r\ge1}\sum_{q\in\mathcal P}q^{-rs}/r\ll_\eta s^{-A}\)。若 \(M(x)\) 是该半群至 \(x\) 的元素数，则
\[
 \log M(x)\le s\log x+O_\eta(s^{-A}).
\]
取 \(s=(\log x)^{-1/(A+1)}\)，并把 \(\eta\) 任意缩小，便得一项无轨道阶限制的计数推论
\[
   \#\{m\le x:\text{通过上述第一情形必要检验}\}
       \le \exp\!\left(O_\varepsilon((\log x)^{201/236+\varepsilon})\right).
\]
这里限制的是整数指数的全部素因子，不额外假设同一整数指数降到不同素数时坐标轨道相同。上述计数与 (2) 的分支窗口都容许无限多候选指数。
