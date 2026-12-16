# 同一整数坐标比在低阶剩余值处迫使未检出类域分裂

取第二情形本原整数点 \(A^p+B^p=C^p,\ p\mid C\)。沿用秩八单线方程的记号 \(K=\mathbf Q(\zeta_p),\ k=1-u\bmod(p-1),\ L=P_u=K(\sqrt[p]{\epsilon})\)。这里 \(k\) 为非平凡偶权，\(p>13\)。写 \(e_k\) 为相应幂类投影，幂类记号取加法。整数起点的 \(c\in\mathbf F_p\) 满足
\[
 e_k[n]=c[\epsilon],\qquad
 n=\frac{(A+B\zeta_p)(A+B\zeta_p^{-1})}{(1-\zeta_p)(1-\zeta_p^{-1})},\qquad
 e_k[1-\zeta_p]=0.                                               \tag{1}
\]
第一式来自 \(n=(A+B)^2(x-t)\) 与有理参数方程。第二个消失式来自同权的正类群非零及圆分单位指标。下文只需 (1)。[单线方程，第 2、5 节](SECOND_CASE_FIVE_VIRTUAL_UNIT_READINGS_ON_ONE_UNDETECTED_LINE.md) · [Sharifi，第 2 节的逐权圆分单位判据](https://www.math.ucla.edu/~sharifi/publ/conjecture.pdf#page=3)

## 1. 原坐标中一组必须分裂的有理素

**命题【本稿推导】。** 若 \(c\ne0\)，且 \(\ell\ne p\) 是下列整数的任一素因子，则 \(K\) 在 \(\ell\) 上的每颗素理想均在 \(L/K\) 完全分裂：
\[
 AB(A^2-B^2)(A^2+B^2)(A^2+AB+B^2)(A^2-AB+B^2).                 \tag{2}
\]
特别地，\(2,3,5,7\) 的所有上素均如此。这个结论允许 \(\ell\) 在 \(K/\mathbf Q\) 有任意剩余次数。

令 \(\mathcal L_\ell=\prod_{\mathfrak q\mid\ell}K_{\mathfrak q}^{\times}/K_{\mathfrak q}^{\times p}\)，记 \(\epsilon_\ell\) 为 \([\epsilon]\) 的像。局部化到整个乘积与 \(e_k\) 可交换。对 \(s\in\mathbf F_\ell^\times\)，若 \(1-s\zeta_p^{\pm1}\) 在所有上素的剩余都非零，定义
\[
       W_\ell(s)=e_k[(1-s\zeta_p)(1-s\zeta_p^{-1})]_\ell ,
\]
其中 \(s\) 在右边取任一有理整数提升。因 \(\ell\ne p\)，局部主单位都是 \(p\) 次幂，故值与提升无关。有理数的 \(e_k\) 投影为零，因此 \(W_\ell(s)=W_\ell(s^{-1})\)。若 \(\ell\mid AB\)，由本原性，\(n\) 的分子在各处约化成同一非零有理平方。分母的 \(e_k\) 投影由 (1) 为零，遂有 \(c\epsilon_\ell=0\)。若 \(\ell\nmid AB\)，令 \(r=A/B\bmod\ell\)。只要相应因子都为单位，(1) 即给
\[
                     c\epsilon_\ell=W_\ell(-r).                    \tag{3}
\]

若 \(d\mid\ell-1,\ p\nmid d\)，则阶为 \(d\) 的所有 \(s\) 都满足定义中的非零条件。对这些 \(s\) 求和，由 \(\prod_{\operatorname{ord}(s)=d}(1-sX)=\pm\Phi_d(X)\) 及圆分多项式的 Möbius 乘积分解，有
\[
 \sum_{\operatorname{ord}(s)=d} W_\ell(s)
  =e_k[\Phi_d(\zeta_p)\Phi_d(\zeta_p^{-1})]_\ell=0.               \tag{4}
\]
事实上，右边每个 \(1-\zeta_p^j\) 的因子都满足 \(p\nmid j\)，其同权幂类因 (1) 而为零。当 \(d=1,2,3,4,6\) 时全部本原元只有一个逆元对，故 \(W_\ell(s)=0\)。在 (2) 的每颗 \(\ell\nmid AB\) 处，\(r\) 与 \(-r\) 的阶均在这五种之内。于是仍有 \(c\epsilon_\ell=0\)，而 \(c\ne0\) 给 \(\epsilon_\ell=0\)。Kummer 次数 \(p\) 扩张在每个上素处分裂。对 \(\ell=2,3,5,7\)，乘法群的阶分别为 \(1,2,4,6\)，已穷尽全部非零坐标比。

## 2. 在 11 与 13 交叉限制同一个系数

取 \(\alpha\in\mathbf F_{11}^\times\) 的阶为五，\(\beta\in\mathbf F_{13}^\times\) 的阶为十二。令 \(H=W_{11}(\alpha),\ J=W_{13}(\beta)\)。则
\[
 \begin{split}
   c\epsilon_{11}&\in\{0,\ \pm H,\ \pm(1+2^k)H\},\\
   c\epsilon_{13}&\in\{0,\ \pm J\}.                               \tag{5}
 \end{split}
\]
这些乘积地方幂类用 \(K\)、\(k\) 和两颗有理素即可确定。若两处均检测 \(\epsilon\)，任选各自一项 \(\mathfrak q\) 的剩余符号，以 \(\epsilon\) 的非零符号归一化，分别记 \(h,j\) 为 \(H,J\) 的归一化值。非零 \(c\) 必满足
\[
     c\in\{\pm h,\ \pm(1+2^k)h\}\cap\{\pm j\}.                   \tag{6}
\]
任一处选取的上素均可，因每个被比较的向量都在同一 \(k\) 特征分量，Galois 搬运同时作用在分子和分母。若代表 \(\epsilon\) 不是当地单位，它的赋值是 \(p\) 的倍数，可先除去均匀元的相应 \(p\) 次幂再取剩余符号。

证明 (5) 只需再用乘积恒等式
\[
            W_\ell(s)+W_\ell(-s)=2^k W_\ell(s^2).
\]
两侧之和所代表的数为 \((1-s^2\zeta_p^2)(1-s^2\zeta_p^{-2})\)，即 \(\sigma_2\) 作用于定义 \(W_\ell(s^2)\) 的代表。在 \(\ell=11\)，五阶元有两个逆元对。(4) 给 \(W_{11}(\alpha^2)=-H\)。十阶元是五阶元的相反数，故其值只有 \(\pm(1+2^k)H\)。在 \(\ell=13\)，除第 1 节所得零值外只余十二阶元，也恰有两个逆元对，由 (4) 得 \(\pm J\)。这证明 (5)，(3) 保证两处取同一个 \(c\)。本节使用的分布乘积亦见[第二情形偶符号分布，第 1 节](SECOND_CASE_EVEN_DISTRIBUTION_SEEDS.md)，此处同权圆分单位在整体幂类中为零，归一化改用 \(\epsilon\)。

命题和 (6) 都在第二情形的整数起点使用。若 \(2,3,5,7\) 中有一处检测 \(\epsilon\)，或 (6) 没有非零公共值，则 \(c\ne0\) 的分支被排除，余下 \(c=0\) 的起点各范数比均可在原实域开根。一般后继的坐标并非有理数，仍须单独检验后继是否可以继续下降。
