# 第一情形权一对数的唯一零点与三个原余因子的重数上界

本稿的单边同余 \(r_i=\omega(y_i)\bmod p^{d_i+2}\) 还决定最大根理想在普通类群权三、五中的实际值。非对角时，权三分量的群阶至少为 \(p^{d_i+2}\)；非退化的三条边有包含全部 \(d_i\) 的共同类数下界。[三个最大根理想的类及其阶](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md)

设 \(p\ge5,\ p\nmid abc,\ a^p+b^p+c^p=0\)，原整数本原且非零。对每条循环边 \((A,B)\) 取 \(r=-A/B,\ y=r\bmod p\)，则 \(y\ne0,1\)。令 \(W_i\) 为该边原非线性余因子的正 \(p\) 次根，\(d_i=\min_{q\mid W_i}v_p(v_q(W_i))\)。下文构造只依赖 \(p,y\) 的整数 \(c_y\)。对每一条非对角边，即 \(y\ne-1\)，证明
\[
                      d_i+2\ \le\ c_y<\infty.                         \tag{1}
\]
因此 \(c_y=1\) 就排除了该坐标比，毋须先假定某个坐标是有理 \(p\) 次幂。至少有一条非对角边，因为三个坐标均相等模 \(p\) 会给 \(3a=0\bmod p\)。六次单位根斜率同样有有限的上界，它在有限对数的检验中原本自动给零。

## 1. 一个剩余类中的唯一零点

取 \(K_p=\mathbf Q_p(\zeta),\ \operatorname{ord}\zeta=p,\ \lambda=\zeta-1,\ e=p-1,\ \tau=E_\omega\zeta=\lambda\bmod\lambda^2\)，其中 \(E_\omega=e^{-1}\sum_{u=1}^{p-1}\omega(u)^{-1}\delta_u,\ \delta_u\zeta=\zeta^u\)，\(\omega\) 为 Teichmüller 提升。在 \(r\equiv y\bmod p\) 上令
\[
 F(r)=\frac{E_\omega}{\tau}\log\frac{1-r\zeta}{1-r\zeta^{-1}}.
\]
这里先取投影，再除以 \(\tau\)，商是 \(\mathbf Q_p\) 中的数。以 \(\zeta^v\) 代替 \(\zeta\) 时分子、分母同乘 \(\omega(v)\)，因此商与本原根的选取无关。商内的单位属于 \(1+\lambda O_{K_p}\)。先乘一颗 \(p\) 次单位根可使其属于 \(1+\lambda^2 O_{K_p}\)，对数相同。权一投影后，首个可能的非零 \(\lambda\) 阶是 \(p\)，故 \(F(r)\in p\mathbf Z_p\)。

对任意 \(s\in p\mathbf Z_p\setminus\{0\}\) 有
\[
 \frac{F(r+s)-F(r)}s\equiv-\frac{2}{(1-y)^2}\pmod p.                 \tag{2}
\]
事实上导数是对
\(\big(\zeta^{-1}-\zeta\big)/\big((1-r\zeta)(1-r\zeta^{-1})\big)\)
取 \(E_\omega/\tau\)，投影保留一次项。展开差的第 \(n\ge2\) 项，其中共轭的两个单位的 \(n\) 次幂之差在 \(\lambda O_{K_p}\) 内，投影再除以 \(\tau\) 在 \(\mathbf Z_p\) 内。系数的唯一分母为 \(n\)。故除以 \(s\) 后这些项均在 \(p\mathbf Z_p\)。这证明 (2)。右边非零，在每次从模 \(p^k\) 提升到模 \(p^{k+1}\) 时，\(r\) 的下一位恰好遍历 \(F(r)\) 的所有下一位。故该剩余类内存在唯一 \(\beta_y\) 使 \(F(\beta_y)=0\)，且
\[
 v_p F(r)=v_p(r-\beta_y),\qquad c_y:=v_p F(\omega(y))
                                 =v_p(\omega(y)-\beta_y).             \tag{3}
\]
约定零的赋值为无穷。\(\beta_{-1}=-1\)，因为 \((1+\zeta)/(1+\zeta^{-1})=\zeta\)。

对实际边，记 \(\alpha_i,\nu_i,d_i\) 如三族指定理想稿。原规范根 \(y_i^p=\zeta^{-\ell_i}V(r)^E\) 给
\[
      \nu_i=v_p(r-\beta_y)-2,\qquad
      v_p(r-\beta_y)\ge d_i+2 .                                      \tag{4}
\]
确实 \(E\) 在权一的特征值 \(\sum c_u\omega(u)\) 为单位，且该稿的 \(E_\omega\log(1+\lambda^p)/\tau\) 的 \(p\) 赋值为一，再对原规范根除一次 \(p\) 即得 (4)。当 \(y=-1\)，它特别给出 \(\nu_i=v_p(A-B)-2\)。原式排除整数 \(A=B\)，否则有理数的 \(p\) 次幂将等于 \(2\)。[局部对数与真实根式的式 (3)](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md#2-一个对所有层同时成立的当地消失引理)

现只用本边的 \(W_i\)。取 \(t\ge\max(1,d_i)\)，则 \(h_{i,t}\) 在 \(K=\mathbf Q(\zeta)\) 中有 \(p^{d_i}\) 次根。在 \(q\mid A\) 或 \(q\mid B\) 的每个 \(K\) 上素，\(h_{i,t}^p\) 的剩余为 \(\bar\zeta^{-\ell_i}\) 或 \(\bar\zeta^{2-\ell_i}\)，均为本原 \(p\) 次单位根。因此该剩余域含一个阶 \(p^{d_i+2}\) 的元素，\(q^{p-1}=1\bmod p^{d_i+2}\)。对所有这些 \(q\) 相乘（负号为 Teichmüller 单位），得 \(r=\omega(y)\bmod p^{d_i+2}\)。与 (4) 比较，得 \(c_y\ge d_i+2\)。另设 \(d=\min_i d_i\)，用三组有理字符的加权互反可得更高的共同精度 \(r=\omega(y)\bmod p^{d+4}\)。所以当 \(c_y<d+4\) 时，该边 \(\nu_i=c_y-2\) 恰好确定。[原坐标素的逐素互反及共同精度，式 (2)、(5)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

还有一个完全显式的整数上界。非对角时 \(p\nmid A\pm B\)，且 \(\ell_i\ne1\bmod p\)。若 \(q\mid A+B\) 或 \(q\mid A-B\)，原共轭商的剩余分别为 \(-\bar\zeta,\bar\zeta\)。符号在投影中消掉，故此时 \(h_{i,t}^p\) 的剩余是 \(\bar\zeta^{1-\ell_i}\)。同理，\(A,B,A+B,A-B\) 的每个素因子均满足前述 \(q^{p-1}\) 同余。令 \(\eta=\omega(y),\ \theta_\pm=\omega(1\pm y)\)。于是
\[
        1\pm\eta-\theta_\pm=0\bmod p^{d_i+2},\qquad
        p^{d_i+2}\le 3^{\varphi(p-1)} .                              \tag{4a}
\]
确实两个代数整数不可能同时为零。任一复嵌入下 \(|1+\eta|^2+|1-\eta|^2=4\)，而两个单位根的绝对值平方之和为二。取其中非零的一项，在 \(\mathbf Q(\mu_{p-1})\) 求绝对范数。每个共轭绝对值至多三，所选 \(p\) 上素的剩余次数和分歧指数均为一，于是给出 (4a)。该式还迫使非对角边 \(Q_p(-y)=0\)，因为 \(1+\eta=\theta_+\bmod p^2\)。下一节证明 (1) 中特定的权一对数本身非零，从而确证 (3) 的有效计算逐位必停。

## 2. 非对角单位根上的对数不为零

设 \(\eta=\omega(y)\) 的阶 \(m>2\)，令 \(x_u=(1-\eta\zeta^u)/(1-\eta\zeta^{-u})\)。若 \(F(\eta)=0\)，则 \(\sum\omega(u)^{-1}\log_p x_u=0\)。任何有理系数的对数关系清分母后给一个代数数乘积为单位根，因为这些数是 \(p\) 进单位。故对每个复嵌入 \(\iota\)，规则 \(\log_p x_u\mapsto\log|\iota x_u|\) 在有理张成空间上良定。Brumer 定理保证此空间的有理基对于代数系数仍独立，于是可在所给关系中应用这些泛函，对系数固定取一个复嵌入。记 \(\theta\) 为所得忠实的模 \(p\) 奇特征。对每个 \(v\in(\mathbf Z/m)^\times\)，可取使 \(\eta\mapsto\eta^v\) 且固定所选复 \(\zeta\) 的嵌入。利用 \(\theta(-1)=-1\) 得
\[
       \sum_u\theta(u)^{-1}\log|1-\eta^v\zeta^u|=0
                            \qquad\text{对每个 }v.                    \tag{5}
\]
这里 \(\eta,\zeta\) 在绝对值符号内表示其复实现。可以对 (5) 选取一个模 \(m\) 的奇特征 \(\rho\)，使加权和非零，构成矛盾。[Brumer 原论文](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-units-of-algebraic-number-fields/8390DA0413F8229C2961A35604480784)

具体取原始奇特征 \(\rho_*\)，导子 \(f\mid m\)，使每个 \(l\mid m,\ l\nmid f\) 都满足 \(\rho_*(l)\ne\theta(l)\)。若 \(4\mid m\)，用模 \(4\) 的奇二次特征。若 \(m\) 含 \(3\bmod4\) 的素因子，可用该素的勒让德特征。两种选择都可行，因为额外的素 \(l\mid m\mid p-1\) 有 \(1<l<p-1\)，而忠实的 \(\theta(l)\notin\{1,-1\}\)。在其余情形，写 \(m=2^\epsilon m',\ \epsilon=0,1\)，其中 \(m'>1\) 的奇素因子均为 \(1\bmod4\)。在 \(m'\) 的一个素幂上取原始奇特征，其余素幂上取原始偶特征。它们都存在，因为对 \(l\ge5\) 的素幂，循环单位群的一个忠实特征及其平方分别给出所需的两种选择，平方在导子 \(l\) 时也非主特征。乘积是导子恰为 \(m'\) 的奇特征。若还须处理额外的 \(2\)，在它及其共轭中选一个，因为 \(\theta(2)\) 非实。这样得到所需的 \(\rho_*\)。

令 \(\chi_*=\theta^{-1}\rho_*\)，它是导子 \(pf\) 的非主原始偶特征。对 \(N=pf\) 有
\[
    \sum_{h\in(\mathbf Z/N)^\times}\chi_*(h)\log|1-e^{2\pi i h/N}|
                 =-\mathfrak g(\chi_*)L(1,\overline{\chi_*})\ne0.
\]
这可由 \(\log|1-z|=-\sum_{n\ge1}\operatorname{Re}(z^n)/n\) 先取 \(|z|<1\) 再取径向极限得到，使用偶性及原始高斯和公式。Dirichlet 非消失定理适用。将模数逐次乘素数至 \(pm\)。从 \(n\) 到 \(ln\) 时，若 \(l\mid n\)，每个可逆剩余类的全部 \(l\) 个提升之积仍给 \(1-e^{2\pi i h/n}\)。若 \(l\nmid n\)，还要除去唯一不可逆提升的因子，所以整个加权对数和乘 \(1-\chi_*(l)\)（此时 \(l\nmid pf\)）。由特征的选择，这些因子均非零。最后模 \(pm\) 的非零和，按中国剩余定理正是 (5) 再以 \(\rho_*(v)\) 对 \(v\) 加权，至多差一个由本原根选取带来的非零特征值。这否定 (5)，证明 \(F(\eta)\ne0\)，并完成 (1)。[GitHub 上 \(L(1,\chi)\) 非消失定理的固定版证明](https://github.com/leanprover-community/mathlib4/blob/cdb08df4ae069b7f33b0993a5042c7fb4d32b502/Mathlib/NumberTheory/LSeries/Nonvanishing.lean) · [同一手稿的定理陈述及高斯和](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/LSeries/Nonvanishing.html#DirichletCharacter.LFunction_apply_one_ne_zero)

## 3. 可直接排除坐标比的第一位

在 \(\mathbf F_p[X]\) 中定义
\[
 Q_p(X)=\sum_{k=1}^{p-1}X^k/k,\qquad
 M_p(X)=\sum_{k=1}^{p-1}(H_{k-1}-q_p(k))X^k,\qquad
 H_n=\sum_{j=1}^n1/j,\quad q_p(k)=(k^{p-1}-1)/p\bmod p .
\]
设 \(H_0=0\)。对 \(y\ne0,1,\ \eta=\omega(y)\)，
\[
        \frac{F(\eta)}{2p}=\frac{M_p(y)}{1-y}\bmod p.                \tag{6}
\]
因而实际三条边的 \(y,1/(1-y),1-1/y\) 都使 \(Q_p,M_p\) 同时为零。若对一个指数不存在这样的轨道，第一情形便得到反证。

为证 (6)，把 \(E_\omega/\tau\) 写成对多项式的线性泛函 \(J(\zeta^k)=\omega(k)\)（\(p\mid k\) 时置零）。其在 \(O_{K_p}\) 上取 \(\mathbf Z_p\) 值，因为 \(\sum_{k=1}^{p-1}\omega(k)=0\)。置
\[
  G=\frac1{1-\eta}\sum_{k=1}^{p-1}(-1)^k\frac{\binom pk}{p}\eta^k\zeta^k .
\]
由 \((1-\eta\zeta)^p=(1-\eta)(1+pG)\) 及共轭的奇性，
\(F(\eta)=2J(G)-pJ(G^2)\bmod p^2\)。对 \(G=P(\zeta)\) 有 \(J(G)\equiv P'(1)\bmod p\)，而 \((-1)^k\binom pk/p=-1/k\bmod p\)，故 \(P'(1)=-(1-y)^{-1}\sum y^k=0\bmod p\)。于是 \(J(G^2)=2P(1)P'(1)=0\bmod p\)。再用
\[
 (-1)^k\frac{\binom pk}{p}\,\omega(k)
       =-1+p(H_{k-1}-q_p(k))\bmod p^2,\qquad \sum_{k=1}^{p-1}\eta^k=0 ,
\]
即得 (6)。\(Q_p(y)=0\) 来自 \(1-r^p\) 本身是有理 \(p\) 次幂。举例说，\(p=59\) 的有限对数有十二个允许零点，但 \(M_{59}\) 在其中无一为零，故这个指数的第一情形已由 (6) 排除。\(p=13\) 的 \(y=4,10\) 同时通过两条件，显示还须追踪更高位或其他全局输入。[有限对数与原方程的推导](FERMAT_FIRST_CASE_FINITE_LOGARITHM_AND_THREE_DESCENTS.md#2-原费马边给出当地零值和全局公差)

## 4. 一个用整数及有限域运算完成的范围证明

对 \(5\le p\le10^8\) 的全部素数，本稿的条件给出第一情形的反证。还需一条可直接从上述下层根得到的必要条件。原三坐标恰有一个为偶数，取它为一条有序边的第一坐标 \(A\)。在 \(K\) 的任一 \(P\mid2\) 有 \(y_i^p=\bar\zeta^{-\ell_i}\bmod P\)，\(\ell_i\ne0\bmod p\)，因为 \(A=0\bmod P\) 使未校正的所有共轭商约化为一。故大小为 \(2^f,\ f=\operatorname{ord}_p(2)\) 的剩余域含阶 \(p^2\) 元素。因此
\[
                           2^{p-1}=1\bmod p^2.                       \tag{7}
\]

分段埃拉托斯特尼筛列出区间内全部 \(5\,761\,453\) 个素数。逐素以整数模幂检验 (7)，只剩 \(1093,3511\)。对这两个指数，有限域中都恰有
\[
    \gcd\bigl(X^p-X,Q_p(X),M_p(X)\bigr)=X(X+1).
\]
本原坐标比非零，故唯一可取的是 \(-1\)。其循环比值 \(1/(1-(-1))=1/2\) 与它不同，因为 \(p\ne3\)，矛盾。复算取 \(b_1=-1,\ b_{k+1}=-b_k(p-k)/(k+1)\bmod p^2\)，以 \((b_k k^p+1)/p\bmod p\) 作 \(M_p\) 的第 \(k\) 个系数，由 (6) 的末个恒等式即得。再用欧几里得算法取上述最大公因式。

另对 \(p\le20000\) 改换检验顺序，先不加 (7)。用 \(\omega(y)+\omega(1-y)=1\bmod p^2\) 计算 \(Q_p(y)=0\)，再由调和数和费马商直接计算 \(M_p\)。在 \(21\,166\,666\) 个允许比值中，前者留下 \(4390\) 个，两者共同留下八个，下表列出三个循环比值同时通过的六个剩余类。

| \(p\) | 通过的 \(y\) | \(q_p(2)\bmod p\) |
| ---: | --- | ---: |
| 13 | 4，10 | 3 |
| 181 | 49，133 | 148 |
| 2521 | 676，1846 | 1447 |

这三行均违反 (7)。还有同一范围内不需单选坐标素 \(2\) 的反证。六个剩余比值都是非对角的，按表中顺序，\(Q_p(-y)\) 分别为 \((6,8),\ (42,156),\ (1444,927)\bmod p\)，全部违反 (4a) 的加号条件。六个比值的 \(c_y\) 用整环对数算得都恰为二，故仅 (1) 已迫使每条这样的原余因子各有重数素于 \(p\) 的素。另在 \(338\) 个剩余类中直接用 \((1-r\zeta)^p/(1-r^p)\) 的对数计算 \(F(r)\bmod p^5\)，核对 (2)、(6) 及取倒数的符号。一般指数仍需排除同时满足 (7) 与三边零点条件的可能，或证明某条实际余因子的重数违背 (1)。[两种完整枚举与整环检验](verify_first_case_weight_one_zeros.py)
