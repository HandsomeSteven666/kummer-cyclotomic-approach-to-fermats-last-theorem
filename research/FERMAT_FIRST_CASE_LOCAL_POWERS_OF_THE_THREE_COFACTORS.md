# 第一情形三个非线性余因子根的共同开幂深度

设 \(p\ge5\) 为素数，\(a_1^p+a_2^p+a_3^p=0\)，整数 \(a_i\ne0\) 两两互素且 \(p\nmid a_1a_2a_3\)。带符号的线性根 \(M_i\) 和正的非线性余因子根 \(W_i\) 满足
\[
 M_i^p=a_j+a_k,\qquad a_i=-M_iW_i,\qquad (M_i,W_i)=1,\qquad
 W_i^p=\frac{a_j^p+a_k^p}{a_j+a_k}
      =\frac{a_i^{p-1}}{1-A/a_i},\qquad A=a_1+a_2+a_3.              \tag{1}
\]
由线性和与其差商的互素性即得。每颗 \(\ell\mid W_i\) 都满足 \(\ell\equiv1\bmod p^2\)。事实上 \(-a_j/a_k\bmod\ell\) 有阶 \(p\)，而 \((M_k/M_j)^p\equiv a_j/a_k\bmod\ell\)，故 \(-M_k/M_j\) 的阶恰为 \(p^2\)。三组 \(W_i\) 的素因子互不相同。[原线性根和六组互素因子的分解](FIRST_CASE_LINEAR_ROOT_SUM_AND_SPLIT_PRIMES.md)

**由本稿排除的分支。** 若三个 \(W_i\) 全为整数平方，则 \(p\equiv1\bmod8\) 且 \(8\mid a_1a_2a_3\)。若 \(p\equiv2,5\bmod9\)，三个 \(W_i\) 全为整数立方的分支在任意坐标高度均被排除，而且确有同一颗 \(\ell\mid W_i\) 同时满足
\[
        \ell\equiv1\bmod p^2,\qquad \ell\not\equiv\pm1\bmod9,
                   \qquad 3\nmid v_\ell(W_i).                       \tag{2}
\]
以下给出双向的局部判据。满足这些剩余检验时，整体开幂仍有其他条件。关于下面所用局部单位对数同构，参见 [Keith Conrad，第 33 页](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf#page=33)。

## 1. 每颗原线性根素上的两个商

设 \(q\mid M_i,\ w=v_q(M_i)=v_q(a_i)\)。则 \(q\nmid p a_j a_k W_i W_j W_k\)：不同坐标互素，且 \(M_i,W_i\) 互素。置 \(u=a_i/a_j\)；在 \(\mathbf Z_q\) 有 \(a_k\equiv-a_j,\ A\equiv a_i\bmod q^{pw}\)。将 \(a_k=M_i^p-a_j\) 直接代入差商的整系数多项式并取常数项，再用 (1)，得
\[
 \begin{aligned}
 W_i^p&\equiv p a_j^{p-1},\\
 W_j^p&\equiv a_j^{p-1}/(1-u),\\
 W_k^p&\equiv a_j^{p-1}/(1+u)\pmod {q^{pw}} .
 \end{aligned}                                                       \tag{3}
\]
分母是单位。因此
\[
 v_q(W_j^p-W_k^p)=w+v_q(2),\qquad
 v_q\!\left(p^2(W_j W_k)^p-W_i^{2p}\right)=2w.                     \tag{4}
\]
首式的主项是 \(2u a_j^{p-1}/(1-u^2)\)，次式用 \(W_i^{2p}/(W_jW_k)^p\equiv p^2(1-u^2)\)。误差均有赋值至少 \(pw>2w\)。特别是第二式在整个线性根上可以一次核对，
\[
    \gcd\!\left(\left|p^2(W_jW_k)^p-W_i^{2p}\right|,|M_i|^p\right)
                          =|M_i|^2 .
\]

还可直接从另外两个非线性余因子读出原线性分母。令 \(D_i\) 为 \((M_1+M_2+M_3)/M_i\) 的既约正分母，\(m_i=|M_i|/D_i\)。则
\[
 \gcd(|W_j-W_k|,|M_i|)=m_i,\qquad
 \prod_{q\mid m_i}q^{v_q(W_j-W_k)}
                =m_i\gcd(2,m_i).
\]
事实上 \(a_j/a_k\equiv-1\bmod q\)，所以 \(W_j/W_k\equiv-M_k/M_j\bmod q\)。右边的阶等于一或 \(p\)，而 \(q\mid D_i\) 恰是阶为 \(p\) 的情形，见前引线性分母公式。此时 \(q\nmid W_j-W_k\)。若阶为一，因 \(q\ne p\)，\(W_j^p-W_k^p\) 除以 \(W_j-W_k\) 得到的差商是 \(q\) 进单位，故 \(v_q(W_j-W_k)=w+v_q(2)\)。当 \(m_i=1\) 时乘积按空积计。特别地，每个真实分母均可用 \(D_i=|M_i|/\gcd(|M_i|,|W_j-W_k|)\) 独立恢复。

**命题一（本稿）。** 若 \(q\) 为奇素数且 \(q\mid M_i\)，则使三个 \(W\) 同时属于 \(\mathbf Q_q^{\times q^m}\) 的最大整数 \(m\ge0\) 等于
\[
 \min\!\left\{w,\ v_q(p^{q-1}-1),\
                  v_q(a_j^{(p-1)(q-1)}-1)\right\}-1.                 \tag{5}
\]
零的赋值取无穷。这个公式也适用于 \(q\equiv1\bmod p^2\) 的分母素。

证明。奇素 \(q\) 的单位分解为 \(\mu_{q-1}\times(1+q\mathbf Z_q)\)；第二因子上的对数给出单位 \(v\) 可开 \(q^m\) 次根当且仅当 \(v_q(v^{q-1}-1)\ge m+1\)。由 (3)，\(W_j^p/W_k^p\equiv(1+u)/(1-u)\) 且此商模 \(q\) 为一。故 \(v_q((W_j/W_k)^{p(q-1)}-1)=w\)，包括 \(W_j/W_k\) 自身在剩余域有非平凡 \(p\) 阶的情况。若三者均可开根，必有 \(w\ge m+1\)。此时 (3) 在模 \(q^{m+1}\) 下去掉 \(u\)，提升到 \(q-1\) 次方并使用 \(p\ne q\)，余下条件恰是 \(p^{q-1}\) 和 \(a_j^{(p-1)(q-1)}\) 都同余一。逆向代入相同三式即得充分性。

### 非线性根的圆分值恢复全部六组素因子

对整数 \(n\ne0\) 及 \(H>0\) 记 \([n]_H=\prod_{q\mid H}q^{v_q(n)}\)，保留 \(n\) 在指定素支撑上的完整重数。令 \(\Phi_{p^s}(X,Y)=(X^{p^s}-Y^{p^s})/(X^{p^{s-1}}-Y^{p^{s-1}})\) 为齐次圆分多项式。则
\[
 [W_j-W_k]_{|a_i|}=m_i\gcd(2,m_i),\qquad
 [\Phi_p(W_j,W_k)]_{|a_i|}=D_i,\qquad
 [\Phi_{p^2}(W_j,W_k)]_{|a_i|}=W_i.
 \tag{4a}
\]
这给出三个 \(W\) 与三个 \(D\) 的一组整系数检验。最高层的重数等式，以及下面 (4b) 中与 \(\Phi_p(p,1)\) 的交，已有对两种费马情形都适用的证明；这里补上同一对非线性根在低两层分别恢复 \(m_i,D_i\) 的完整重数。[对边余因子稿，式 (1)–(4)](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

证明。固定 \(q\mid a_i\)，设 \(w=v_q(a_i)\)，取单位 \(r=-a_j/a_k,\ t=-M_k/M_j,\ U=W_j/W_k=rt\)。由原方程和线性根恒等式，
\[
 r^p=1+(a_i/a_k)^p,\qquad t^p/r=(1+a_i/a_j)/(1+a_i/a_k).
\]
故 \(t^p\equiv r\bmod q^w\)，\(U\equiv t^{p+1}\bmod q^w\)。按前引原线性根分解，\(t\bmod q\) 在 \(q\mid m_i,D_i,W_i\) 的三种情形下阶依次为 \(1,p,p^2\)。因 \(p+1\) 与 \(p^2\) 互素，\(U\bmod q\) 亦取同样三种精确阶。若 \(q\) 为奇数，\(a_j,a_k\) 模 \(q\) 不等，否则 \(r=-1\bmod q\) 与 \(r^p=1\bmod q\) 冲突。因此
\[
 v_q(t^p/r-1)=w,\qquad
 U^{p^2}=(r^p)^{p+1}(t^p/r)^p,\qquad v_q(U^{p^2}-1)=w .
\]
末式用 \(q\ne p\) 与 \(pw>w\)。把 \(U^{p^2}-1\) 分成线性因子与两个圆分因子，在 \(q\ne p\) 的剩余域里恰有精确阶所选的一个因子消失，遂得到该因子的完整赋值 \(w\)。在 \(q=2\) 处只有线性差有赋值，并比 \(w\) 多一，已由 (4) 证明。又因 \(|M_i|>1\) 且 (4) 的首式有限，\(W_j-W_k\ne0\)。这证明 (4a)。

还有对原坐标以外素支撑的推论。对每个 \(i\) 均存在
\[
  \ell\mid\Phi_{p^2}(W_j,W_k),\qquad
  \ell\equiv1\bmod p^2,\qquad \ell\nmid a_iW_jW_k.
  \tag{4b}
\]
若这颗 \(\ell\) 仍整除其他原坐标，则必有
\(\ell\mid\Phi_p(p,1)\)。其中的三颗按 \(i\) 选取时可能重合。

为证存在，按 \(x^p+y^p=z^p,\ 0<x\le y<z\) 排序。任取两个余因子，其中至少一个对应 \(y\) 或 \(z\)；对该坐标有 \(|M|\le(2z)^{1/p}\) 且 \(y\ge2^{-1/p}z\)，因此 \(X=\max(W_j,W_k)\ge 4^{-1/p}z^{1-1/p}\)。差商多项式给 \(W_i\le p^{1/p}z^{1-1/p}\le(4p)^{1/p}X<2X\)。各 \(W>1\) 且素因子为 \(1\bmod p^2\)，故 \(X>p\)。圆分值为正且至少 \(X^{p(p-1)}>pW_i\)。因 \(W_j,W_k\equiv1\bmod p^2\)，其中 \(p\) 的赋值恰为一（各项模 \(p^2\) 均为一）。由 (4a) 去除 \(pW_i\) 后还有素因子，它与 \(a_iW_jW_k\) 互素，且 \(W_j/W_k\) 在该素处阶为 \(p^2\)。若 \(\ell\mid a_j\)，须有 \(\ell\mid M_j\)，改用 (3) 得 \((W_j/W_k)^p\equiv p\bmod\ell\)，故 \(p\bmod\ell\) 的阶恰为 \(p\)，即 \(\ell\mid\Phi_p(p,1)\)。若 \(\ell\mid a_k\) 则取倒数同理。特别地，只要 \(\Phi_p(p,1)\) 的所有素因子均非 \(1\bmod p^2\)，(4b) 在每个方向都给出原三坐标以外的素因子。

## 2. 唯一偶坐标上的完整平方检验

设 \(2^w\Vert a_i\)，\(w\ge1\)。因每个 \(W\) 均为奇数，\(2^w\Vert M_i\)，其余坐标为奇数。由 (3) 及奇数的平方恒同余一模八，得
\[
 W_i\equiv p\bmod8,\qquad
    \{W_j,W_k\}\bmod8=
   \begin{cases}
    \{3,7\},&w=1,\\
    \{5,5\},&w=2,\\
    \{1,1\},&w\ge3 .
   \end{cases}                                                       \tag{6}
\]
这里为带重数的无序对。

**推论（\(p\equiv3\bmod4\) 时原三坐标以外的素因子）。** 每个方向 \(i\) 都有一颗有理素数 \(\ell\nmid p a_1a_2a_3\)，满足
\[
 \ell\equiv1\bmod p^2,\qquad \ell\equiv3\bmod4,\qquad
 \operatorname{ord}_\ell(W_j/W_k)=p^2,\qquad
 v_\ell\!\big(\Phi_{p^2}(W_j,W_k)\big)\equiv1\bmod2 .
 \tag{6a}
\]
这个结论允许三个方向使用同一颗素数，对坐标高度与 \(w\) 均无限制。

对这些见证也能沿用原对边稿的两项限制。若 \(W_j,W_k\) 都是整数 \(p^u\) 次幂，取其正根 \(B_j,B_k\)，则 \(\operatorname{ord}_\ell(B_j/B_k)=p^{u+2}\)，故 \(\ell\equiv1\bmod p^{u+2}\)。此外 \(\ell\nmid a_j-a_k\)；若 \(\ell\mid(a_i-a_j)(a_i-a_k)\)，则 \(\ell\) 整除只依赖指数的整数 \(\left|N_{\mathbf Q(\zeta_p)^+/\mathbf Q}((1+\zeta_p)^p-2)\right|\)。[对边余因子与坐标差，式 (3a)、(4)](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

证明。设 \(N_i=\Phi_{p^2}(W_j,W_k)/(pW_i)\)。由 (4a) 和 (4b) 的证明，它是正整数，与 \(p a_iW_jW_k\) 互素，所有素因子均为 \(1\bmod p^2\)。对奇数 \(X,Y\)，若 \(X=Y\bmod4\)，有 \(\Phi_{p^2}(X,Y)\equiv p\bmod4\)；否则 \(X/Y=-1\bmod4\)，和式交替取符号，得 \(\Phi_{p^2}(X,Y)\equiv1\bmod4\)。当 \(p=-1\bmod4\)，两种情形合写为 \(\Phi_{p^2}(X,Y)/p\equiv XY\bmod4\)，这里的除法用 \(p\) 模四的逆。式 (6) 给 \(W_1W_2W_3\equiv p=-1\bmod4\)，故 \(N_i\equiv-1\bmod4\)。取其一颗奇重数的 \(3\bmod4\) 素因子 \(\ell\)。二次互反律与 \(\ell\equiv1\bmod p^2\) 给 \((p/\ell)=-(\ell/p)=-1\)。倘若 \(\ell\mid a_ja_k\)，(4b) 的证明给 \(p\bmod\ell\) 的阶为奇数 \(p\)，将迫使 \((p/\ell)=1\)。从而此素位于原三坐标以外，且仍在原圆分值中保有奇重数。

唯一偶坐标被 \(4\) 整除。第一情形在这里的 \(p\ge5\) 可直接用 (1) 的互素分解与不同 \(W_i\) 之间的二次互反来证。\(p\ge11\) 时同时二下降也给出该结论。[二次互反短证](ORIENTED_CYCLOTOMIC_LIFT_AND_OUTER_QUOTIENT.md#quadratic-parity-across-original-edges) · [同时二下降，第 3 节](FERMAT_SIMULTANEOUS_TWO_DESCENT_AND_PURE_CLASS_GROUP.md)

因此，对含此偶坐标所对应 \(W\) 的两个无序对 \((W_j,W_k)\) 及每个 \(s\ge3\)，都有素数 \(\ell\nmid p a_1a_2a_3\) 满足
\[
 \operatorname{ord}_{\ell}(W_j/W_k)=p^s,\qquad
 \ell\equiv3\bmod4,\qquad v_\ell(\Phi_{p^s}(W_j,W_k))\text{ 为奇数}.
\]
同一方向上不同 \(s\) 的见证素必两两不同。事实上 (6) 使这一对的模四乘积为负一，而 \(\Phi_{p^s}(W_j,W_k)/p\) 的模四计算与 \(s=2\) 相同，给出一颗奇重数的 \(3\bmod4\) 素。因 \(W_j,W_k\) 互素且 \(v_p(\Phi_{p^s})=1\)，它在该比例上有精确阶 \(p^s\)。由 (4a) 证明中三种精确阶可知 \(\ell\nmid a_i\)。若落在其余坐标，则只能在 \(M_j\) 或 \(M_k\) 上，(3) 将使 \(p\) 或 \(p^{-1}\) 的阶恰为奇数 \(p^{s-1}\)，仍与 \((p/\ell)=-1\) 冲突。

**命题二（本稿）。** 对任意 \(m\ge1\)，以下两条件等价：
\[
      W_1,W_2,W_3\in\mathbf Q_2^{\times 2^m}
       \quad\Longleftrightarrow\quad
                   2^{m+2}\mid\gcd(p-1,a_1a_2a_3).                  \tag{7}
\]
对奇单位，开 \(2^m\) 次根等价于模 \(2^{m+2}\) 为一；可用单位分解 \(\{\pm1\}\times(1+4\mathbf Z_2)\) 和对数核对。若左边成立，由 (4) 得 \(w+1\ge m+2\)。若 \(w=m+1\)，则 \(u\equiv2^{m+1}\bmod2^{m+2}\)，而 \(pw\ge m+2\)。从 (3) 得 \(a_j^{p-1}\equiv1-2^{m+1}\)，再得 \(p\equiv1+2^{m+1}\bmod2^{m+2}\)。但每个奇整数的 \(2^{m+1}\) 次幂都同余一模 \(2^{m+2}\)，与 \(a_j^{p-1}\) 的值矛盾。故 \(w\ge m+2\)。这时 (3) 先给 \(a_j^{p-1}\equiv1\)，再给 \(p\equiv1\bmod2^{m+2}\)。反向若两项整除均成立，则 \(u\equiv0,\ a_j^{p-1}\equiv1,\ p\equiv1\bmod2^{m+2}\)。式 (3) 给三项的 \(p\) 次方都同余一；奇数 \(p\) 在模 \(2^{m+2}\) 的单位群上作幂是自同构。

当 \(p\equiv3\bmod4,\ w=1\)，式 (6) 使**每个** \(W_i\) 都有一颗 \(\ell\equiv3\bmod4\) 的奇重数素，三颗素两两不同，且全为 \(1\bmod p^2\)。在先前的小余因子条件 \(\max_i m_i<2p^R/3\) 或 \(z\le(p^{2R}/4)^p\) 下，两个奇线性根的指定分母还有第四颗不同的同类素。这里 \(m_i=|M_i|/D_i\) 与 \(R\) 沿用前稿；前三颗来自非线性余因子，第四颗来自与它们互素的线性分母。[线性分母的二次非剩余，式 (11) 之后](FERMAT_FIRST_CASE_CHARACTER_ORDER_BOUNDS_AND_QUADRATIC_NORMS.md)

## 3. 三不整除原坐标时的共同三进深度

设 \(3\nmid a_1a_2a_3\)。三个原坐标模三都是同一符号 \(s=\pm1\)，因为三项都是单位且幂和为零。记
\[
 a_i=s(1+3t_i),\qquad h=v_3(p-1),\qquad c=(p-1)/3^h .
\]
原方程模九给 \(\sum_i t_i\equiv-p^{-1}\bmod3\)。对每个 \(i\)，按二项式或三进对数展开有 \(a_i^{p-1}\equiv1+3^{h+1}ct_i\bmod3^{h+2}\)。因此从 \(A=-\sum a_i(a_i^{p-1}-1)\) 得
\[
 A/3^{h+1}\equiv scp^{-1}\bmod3,\qquad
 \frac{W_i-1}{3^{h+1}}\equiv cp^{-1}(t_i+p^{-1})\bmod3 .           \tag{8}
\]
第二式用 (1)；先在模三取幂知 \(W_i\equiv1\)，在 \(1+3\mathbf Z_3\) 上取 \(p\) 次幂为自同构，所以分子确被 \(3^{h+1}\) 整除。和非零的三个 \(\mathbf F_3\) 元素恰有两个相等，因为全相等或全不等时和均为零。由此三个 \(W_i\) 在模 \(3^{h+2}\) **恰有两项相等**，且
\[
              \frac{W_1W_2W_3-1}{3^{h+1}}\equiv-c\bmod3 .          \tag{9}
\]
特别地，在 \(3\nmid a_1a_2a_3\) 情形三个 \(W_i\) 的共同本地开 \(3^m\) 次根的最大 \(m\) 恰为 \(h\)。

若 \(3^w\Vert a_i\)，则 \(3^w\Vert M_i\)，因为 \(W_i\) 的素因子均是 \(1\bmod p^2\)。式 (5) 取 \(q=3\) 给共同深度
\[
          \min\{w,\ v_3(p^2-1),\ v_3(a_j^{2(p-1)}-1)\}-1.           \tag{10}
\]
并且 \(v_3(W_j-W_k)=w\)。事实上 \(W_j^p/W_k^p\equiv1\bmod3\) 而 \(p\) 奇，所以 \(W_j/W_k\equiv1\bmod3\)，可从 (4) 去掉 \(p\) 次幂。

这样得到三 \(W_i\) **在 \(\mathbf Q_3\) 同时为立方的充要条件**：

| \(p\bmod9\) | 原坐标条件 |
| --- | --- |
| \(2,5\) | 无可行分支 |
| \(4,7\) | \(3\nmid a_1a_2a_3\) |
| \(1\) | \(3\nmid a_1a_2a_3\)，或 \(9\mid a_1a_2a_3\) |
| \(8\) | \(9\mid a_i\) 且两个单位坐标均为 \(\pm1\bmod9\) |

表的最后一行使用 \(\gcd(p-1,3)=1\)；在三进单位群上使 \(a_j^{2(p-1)}\equiv1\bmod9\) 恰要求 \(a_j\equiv\pm1\bmod9\)。若不能同时为局部立方，至少一个 \(W_i\) 在模九不是 \(\pm1\)。对该 \(W_i\) 实际分解：若每个 \(\ell^{v_\ell(W_i)}\) 都同余于 \(\pm1\bmod9\)，其积也有同一性质。故至少一个因子在 \((\mathbf Z/9)^\times/\{\pm1\}\) 的三阶群上仍非平凡，它的底素和重数同时满足 (2)。例如 \(p\equiv2,5\bmod9\) 时，这就排除了全部三立方分支，包含非正则指数，且不限制 \(W_i\) 的其他素因子数目。

下述局部例子说明表中的“可行”是有内容的。对 \(q=3\) 和 \(p\ne3\)，任取 \(q\)-进原坐标的两个单位使第三个 \(p\) 次幂为单位时，取 \(p\) 次根在 \(\mathbf Z_3^\times\) 上是自同构。若要求一个坐标有赋值 \(w\)，可先指定该坐标及一单位，然后解出另一个单位。相同方法适用于 \(q=2\) 的单位。这允许逐项复核 (5)–(10)，也解释了为何单靠这些局部条件无法排除通过各行检验的整数候选。[有限单位环上的独立核查](verify_first_case_cofactor_local_powers.py)
