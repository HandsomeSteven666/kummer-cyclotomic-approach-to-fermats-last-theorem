# 黄金轨道的两条恒零差商与第三条边的 Fibonacci 次数条件

设素数 \(p\ge7\)，原非零本原整数解处于第一情形。记 \(G=\{-b/a\}\subset\mathbf F_p^\times\) 为三个坐标所有有序负比组成的集合，\(P_x\) 为正比 \(x=b/a\) 所在边的完整 Artin 多项式。黄金轨道指 \(G\) 含 \(\phi^2=\phi+1\) 的一个根 \(\phi\)。以下所有结论均不限制不规则指标、实际支撑素及坐标高度。

## 1. 正坐标比回到原负轨道

置 \(\Phi_m(T)=\sum_{a=1}^{p-1}a^{m-1}T^a\)。对 \(x\ne1\) 和 \(2\le m\le p-2\)，系数公式为
\[
          [Z^m]P_x=\frac{(-1)^m}{1-x}\Phi_m(1+x)\Phi_{p-m}(1/x).
                                                                  \tag{1}
\]
这是已有完整互反式 (17) 的改写。具体地，\(\Phi_m(t)=(t-1)\kappa_m(t/(t-1))\) 对 \(t\in\mathbf F_p\setminus\{0,1\}\) 成立，由几何级数及 Euler 导数得到。代入 \(t=1+x,1/x\)，两个分母之积为 \(1-x\)。常数与一次项已知为零。\(1+x\) 总是另一条原负比，因为三坐标之和模 \(p\) 为零。[原系数与两端零值](FIRST_CASE_ENDPOINT_JETS_AND_THE_LEADING_DEGREES_OF_THE_THREE_COORDINATE_QUOTIENTS.md) · [原局部像的互补权正交](FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md)

所以只要正坐标比 \(x\in G\)，便有 \(1/x\in G\)，原伪单位正交逐项给 (1) 为零，从而 \(P_x=0\)。这是完整标记理想的 Artin 乘积为平凡元。若有效支撑多于一颗，仍可能由各处非平凡读数互相抵消。

这个充分条件的轨道可以完全分类。若原负比 \(t\) 与 \(-t\) 都在 \(G\)，将 \(-t\) 逐一与
\[
            t,\ t^{-1},\ 1-t,\ (1-t)^{-1},\ 1-t^{-1},\ t/(t-1)
\]
比较，除去 \(t=0,1\)，只剩 \(t^2=-1\)、\(t^2-t-1=0\) 或 \(t^2+t-1=0\)。第一种由已证小阶排除，后两种属同一黄金轨道。反过来，黄金轨道为
\[
                 G=\{\pm\phi,\pm\phi^{-1},\phi^2,\phi^{-2}\}.
\]
因此正比为 \(\pm\phi^{\pm1}\) 的两条不同无向边的 \(P_x\) 均恒零。余下的一条是 \(x=-\phi^{\pm2}\)。两条零边的第三乘数判据、或者一条零边的第四乘数判据，只要其中一项对某个指数排除相应零边，便已排除该指数的黄金分支。[小阶判据](FIRST_CASE_CYCLIC_CUBIC_UNITS.md) · [第三乘数的必要条件](FIRST_CASE_THE_THIRD_MULTIPLIER_AND_A_GOLDEN_SEXTIC_UNIT.md) · [第四乘数的必要条件](FIRST_CASE_EVEN_MULTIPLIER_RESULTANTS_FOR_A_SINGLE_ZERO_EDGE.md)

## 2. 余下边的固定正整数序列

用 \(F_j,L_j\) 分别表示 Fibonacci 和 Lucas 数，\(F_0=0,F_1=1,L_0=2,L_1=1\)，两者都满足通常的二阶加法递推。令 \({d\brace j}\) 为第二类 Stirling 数。设
\[
   A_d=\sum_{j=1}^d(j-1)!{d\brace j}F_j,\qquad
   B_d=\sum_{j=1}^d(j-1)!{d\brace j}L_j .
\]
若第三条边的 \(P_x\ne0\)，其次数 \(d\) 必须满足
\[
               p\mid A_d,\qquad p\nmid B_d,\qquad p\le d!3^{d-1}.
                                                                  \tag{2}
\]
确实，取取向 \(x=-\phi^2\)。两端的最高 Hasse 系数相同且非零，原公式给出 \(\kappa_d(1+x)=\kappa_d(1+1/x)\ne0\)。两个参数分别是 \(-\phi,\phi^{-1}\)，在固定的二次整环中互为共轭。对 \(\log(1+T(e^z-1))\) 取第 \(d\) 阶导数得
\[
       \kappa_d(T)=\sum_{j=1}^d(-1)^{j-1}(j-1)!{d\brace j}T^j.
\]
用 \(\phi'= -\phi^{-1}\)，在特征零得两共轭值之差为 \(-\sqrt5 A_d\)，之和为 \(-B_d\)。在给定嵌入约化，因 \(p\ne2,5\) 即得两条整除条件。[同一边两端最高项，式 (2)](FIRST_CASE_ENDPOINT_JETS_AND_THE_LEADING_DEGREES_OF_THE_THREE_COORDINATE_QUOTIENTS.md)

\(A_d\) 是正整数。对有序分块，把各块内部排成递增次序，再记下块间的切口。这给 \(j!{d\brace j}\le d!\binom{d-1}{j-1}\)。使用 \(F_j\le2^{j-1}\) 后求和即得 (2) 的上界。故在任何非零分支上，\(p\to\infty\) 时
\[
                 d\ge(1-o(1))\frac{\log p}{\log\log p}.
\]
若用一般端点给出的 \(25\le d\le1+\max J\) 限定次数，只要整段中没有一个 \(d\) 同时满足 (2)，黄金三条边便全部为零。这里 \(J=\{j:\ 3\le j\le p-2,\ j\text{ 奇},\ p\mid\mathrm{num}(B_{p-j})\}\)，其中的 \(B_{p-j}\) 表示 Bernoulli 数。这个正整数条件也可直接用于任意给定最高权；一般情形仍有可能满足它。[逐项、轨道与系数核对](verify_first_case_golden_forced_zero_edges.py)
