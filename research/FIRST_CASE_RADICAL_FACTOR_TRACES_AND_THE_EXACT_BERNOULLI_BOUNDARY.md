# 原坐标比开根后的伪单位与总迹方程的准确范围

设 \(p\ge7\)，\(a^p+b^p+c^p=0\) 是本原第一情形整数解，令 \(t=-b/a\in\mathbf Q\)，其模 \(p\) 剩余记为 \(t_0\)。则 \(t_0\notin\{0,1\}\)。对每个 \(1\le n<p\)，将 \(X^n-t\) 的各个有理不可约因子分别开根。每个所得数域在加入 \(\zeta_p\) 后都有整族实际伪单位。把这些域全部野处的逐权 Hilbert 读数组成总迹，则**全体 \(n\) 和全体互补权恰好恢复单参数 Bernoulli 加权条件**
\[
                  B_k L_k(t_0)=0
           \quad(2\le k\le p-3,\ k\text{ 偶}),\qquad
                  L_k(T)=\sum_{a=1}^{p-1}T^a/a^k.                     \tag{1}
\]
其中仅用一对固定互补权 \((p-2,2)\)，遍历全部 \(n\) 就足以恢复 (1)。保留单个因子的算术则可能给更强的行。[经典单参数条件的形式](FIRST_CASE_CARRY_EQUIVALENCE.md)

## 1. 真实圆分因子在各个根域中的分割

令 \(y^n=t\)，\(F=\mathbf Q(y)\)，\(K=\mathbf Q(\zeta_p)\)。对非零 \(r,s\bmod p\) 定义
\[
                 U_{r,s}(y)=\frac{1-y\zeta_p^r}{1-y\zeta_p^s}.
\]
它在 \(FK\) 的所有有限素上的赋值都是 \(p\) 的倍数。证明可先在 \(S=K(\mu_n,y)\) 中作。这一扩张在 \(K\) 上的次数整除 \(n\varphi(n)\)，素于 \(p\)，故赋值可下推。

在 \(a\) 的素因子上，\(v(y)<0\)，两个因子的赋值都是 \(v(y)\)；在 \(b\) 的素因子上则都是单位。在其他素处使用
\[
                 \prod_{j=0}^{n-1}(1-\zeta_n^j y\zeta_p^r)
                    =1-t\zeta_p^{nr}=(a+b\zeta_p^{nr})/a .
\]
右边在该处的赋值是 \(p\) 的倍数，因原第一情形圆分因子的理想是 \(p\) 次幂。若剩余特征 \(q\nmid n\)，不同 \(n\) 次根之差为单位，故至多一个因子有正赋值。若 \(q\mid n\)，则 \(q<p\)，右端约化为零将使 \(\zeta_p^{nr}=-a/b\in\mathbf F_q\)，与其阶 \(p\) 矛盾。野素处 \(t_0\ne1\) 已使这些因子都是单位。这就证明所述伪单位性质，也适用于 \(X^n-t\) 可约时的每个根域。

## 2. 各个野处之和

\(F\) 在 \(p\) 不分歧，因为 \(Y^n-t\) 在 \(\mathbf Z_p\) 上整且约化可分。因此 \(F\cap K=\mathbf Q\)，可用 \(\zeta_p\mapsto\zeta_p^s\) 的字符投影。对 \(2\le m\le p-2\)，取 (全局) \(U_{r,1}\) 的 \(m\) 和 \(p-m\) 两个字符投影，以 \(r\) 为模 \(p\) 原根。二者仍为伪单位，在全部非野处的 Hilbert 符号平凡，故野处符号指数之和为零。

在剩余域 \(k\) 的野处，\(m\) 次的首系数是 \((r^m-1)\kappa_m(h)/m!\)，其中 \(h=\bar y/(\bar y-1)\)，\(\kappa_m\) 由 \(\log(1+h(e^Z-1))\) 定义。这由展开 \(U_{r,1}\) 得出，因 \(m<p-1\)，只用到 \(y\) 的剩余。互补权首项 \(A\pi^m,B\pi^{p-m}\) 的 Hilbert 指数是 \(-m\operatorname{Tr}_{k/\mathbf F_p}(AB)\)，取 \(\pi=\zeta_p-1\) 并沿用前稿符号。确实，Steinberg 化简将它归结为 \(\pi\) 与 \(1+AB\pi^p\) 的符号。第一参数在底域，用范数相容性下推第二参数，其 \(\pi^p\) 项为 \(\operatorname{Tr}(AB)\)；更深项配对消失。两阶的 \(r^j-1\) 均非零，故可约去与素处无关的共同标量。[底域的首项展开与 Steinberg 化简，式 (17) 后](FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md)

合计所有不可约因子、所有野素及其剩余域迹，\(X^n-t_0\) 的每个不同根恰出现一次。于是
\[
 \sum_{y^n=t_0}\kappa_m\!\left(\frac y{y-1}\right)
                      \kappa_{p-m}\!\left(\frac y{y-1}\right)=0 .
                                                                      \tag{2}
\]

## 3. 总迹全部频率的精确计算

设 \(u=m-1,v=p-m-1\)，二者均为正，\(u+v=p-2\)。由 Eulerian 生成式 \(\sum_{a\ge1}a^uY^a=YE_u(Y)/(1-Y)^{u+1}\)，(2) 的被加项是
\[
 \frac{Y^2 E_u(Y)E_v(Y)}{1-Y^p}
       =\frac{\sum_{j=1}^{p-1}c_jY^j}{1-Y^p},\qquad
 c_j=\sum_{a=1}^{j-1}a^u(j-a)^v \pmod p .
\]
确实 \(\kappa_m(Y/(Y-1))=-\sum_{a\ge1}a^{m-1}Y^a\)，两负号抵消；分子次数至多 \(p-2\)。对 \(y^n=t_0\)，把 \((1-y^p)^{-1}\) 换为 \((1-t_0^p)^{-1}\sum_{i=0}^{n-1}y^{pi}\)。求和后仅留下 \(j+pi=nb\) 的项；对 \(j\ne0\) 模 \(p\)，\(1\le b<p\) 恰给 \(j=[nb]_p\)。因而 (2) 精确等价于
\[
                        \sum_{b=1}^{p-1}c_{[nb]_p}t_0^b=0.             \tag{3}
\]

展开 \((j-a)^v\)，再用端点为 \(j-1\) 的 Faulhaber 公式，就有
\[
 c_j=h_0j^{p-1}+
      \sum_{\substack{2\le k\le p-3\\k\ \mathrm{even}}}
           h_k B_k j^{p-1-k},\quad
 h_k=\sum_{\substack{0\le r\le v\\k\le u+r}}
           (-1)^r\binom vr\frac{\binom{u+r+1}k}{u+r+1}.
\]
式中 \(h_0\) 同取 \(k=0\)。所有分母可逆。奇 \(k>1\) 的 Bernoulli 数为零，\(k=1\) 的系数为 \((1-1)^v=0\)。在 (3) 中常数项乘的是 \(\sum t_0^b=0\)；其余各项分别为 \(n^{-k}h_k B_kL_k(t_0)\)，所以 (1) 足以推出全部 (2)。

反之，取 \(v=1,u=p-3\)，二项式相减给每个上述偶数 \(k\) 都有
\[
                    h_k=-\binom{p-3}{k-2}/k\ne0\pmod p .
\]
让 \(n\) 遍历 \(1,\ldots,p-1\)，乘法字符正交逐个读出 \(h_kB_kL_k(t_0)=0\)，这就证明等价。证明并未把跨不同根域、或各个不可约因子分开时的额外配对包括在等价中。特别地，若 \(t=w^n\) 本来就是有理数的 \(n\) 次幂，第 1 节给单个有理根 \(w\) 的伪单位比，此时可在原 \(K\) 的唯一野素处把它与原轨道逐权配对，不必对全部 \(n\) 个根取总迹。[有限域纤维迹和全部 Bernoulli 系数的复算](verify_first_case_radical_trace_boundary.py)
