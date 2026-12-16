# 三条二次边共用有理素数七时的定向分解

设 \(A=a^p,B=b^p,C=c^p\) 为本原非零费马整数点的三个带符号幂，\(A+B+C=0\)。令
\[
 Q_c=A^2-AB+B^2,\quad \delta_c=\mathbf1_{3\mid c},\quad G_c=Q_c/3^{\delta_c},
\]
另外两项循环定义。以下涉及模 \(p\) 秩的第一情形结论以三项 \(G_i\) 均非整数 \(p\) 次幂为前提。各局部计算对任一本原点成立。第二情形还给出任意深度的版本。

## 1. 定向后没有共同见证素理想

若 \(r\mid (G_c,G_a)\)，则 \(r\ne2,3,\ r\nmid ABC\)。从 \(Q_c-Q_a=2B(C-A)\) 得 \(A=C=u,\ B=-2u\bmod r\)，代回得 \(r\mid7u^2\)，故 \(r=7\)。在此处 \(Q_b=u^2\bmod7\)，所以至多一对共用七。写 \(d=A-C\)，这两项恰为
\[
              Q_c=7C^2+9Cd+3d^2,\qquad Q_a=7C^2+5Cd+d^2 .
\]
当 \(7\mid d,\ 7\nmid C\) 时，两商 \(Q_c/7,Q_a/7\) 的和模七为 \(2C^2\)，故两项的七进赋值较小者恰为一。如果 \(49\mid d\)，则两项都恰有一次赋值。

在 \(K=\mathbb Q(\omega),\ \omega^2+\omega+1=0,\ \lambda=1-\omega\) 中用同一个循环取向：
\[
 \xi_c=(A+\omega B)/\lambda^{\delta_c},\quad
 \xi_a=(B+\omega C)/\lambda^{\delta_a},\quad
 \xi_b=(C+\omega A)/\lambda^{\delta_b}.
\]
每项是代数整数，其范数为相应 \(G\)。事实上 \(3\mid Q_c\) 当且仅当 \(3\mid A+B\)，此时 \(Q_c=(A+B)^2-3AB\) 恰有一次三进赋值。每项与其共轭理想互素，因三外共同素须同时整除两项原坐标。因此每个进入某个 \(G\) 的有理素都分裂，且范数中的完整赋值出现在 \(\xi\) 的唯一一侧。若七共用于第一对，\(\xi_c\) 仅在 \(\omega=4\bmod7\) 一侧消失，\(\xi_a\) 仅在 \(\omega=2\bmod7\) 一侧消失。两理想在七处也互素。

**定向秩。** 如果每个 \(G_i\) 均非 \(p^m\) 次幂，则三项 \(\xi_i\) 在 \(K^\times/K^{\times p^m}\) 中生成的群满足 \(\dim_{\mathbb F_p} H/pH=3\)。取各自一个赋值不被 \(p^m\) 整除的上素，三个赋值在这三元上给非零对角项。其像是三个非平凡循环 \(p\) 群的直积，而 \(H\) 由三元生成。第一情形可在 \(m=1\) 应用，第二情形在已有非 \(p^p\) 次幂结论时可取 \(m=p\)。回到有理数取范数会将七上的两个方向合并。

## 2. 只在有理域也能无条件分出三条深层方向

每条边有整数因子
\[
 R_c=\Phi_{6p}(a,b)=\frac{a^{2p}-a^pb^p+b^{2p}}{a^2-ab+b^2}.
\]
假设 \(p>7\)。令 \(M=\max(|a|,|b|)\ge2\)，则 \(R_c\ge M^{2p-2}/4>1\)。\(2,3,7\) 都不整除 \(R_c\)。对 \(2,3\)，若该素不整除 \(ab\)，分子与分母都可能整除时仅有三处的一次赋值，由 \(6\) 次圆分式在模三的二重根 \(-1\) 或由 \(Q_c=(A+B)^2-3AB\) 的计算得到。对七，因 \(7\nmid6p\)，若整除则 \(a/b\) 的阶须为 \(6p>6\)。若 \(r\mid ab\)，则由互素性已知 \(r\nmid R_c\)。第一情形在 \(p\) 上由 Granville–Monagan 对原比的阶六排除得 \(p\nmid R_c\)；第二情形若 \(p\nmid ab\)，则 \(a/b=-1\bmod p\)，同样排除。于是每颗 \(r\mid R_c\) 都满足 \({\rm ord}_r(a/b)=6p\)，且是该边的私有有理素。[小阶经典引理与范围](FIRST_CASE_CYCLIC_CUBIC_UNITS.md)

取每条边任一这样的 \(r_i\)，写 \(t=\max_i v_p(v_{r_i}(G_i))\)。三项 \(G_i\) 在有理乘法群的 pro-\(p\) 完备化中生成的闭子群具有 \(\mathbb Z_p\)-秩三，在 \(\mathbb Q^\times/\mathbb Q^{\times p^{t+1}}\) 中其像已需三个生成元。证明仍用三个私有素给出的对角矩阵，只是这一矩阵的对角项在第一层可能全为零。若 \(H_0=\max(|a|,|b|,|c|)\)，则
\[
       t\le\log_p \frac{\log(3H_0^{2p})}{\log(6p+1)} .
\]
右侧依赖实际原点高度。

## 3. 三十个浅乘数恢复有理第一层

假设第一情形的三项 \(G_i\) 都非 \(p\) 次幂。因三外仅七可共有，若三项的有理模 \(p\) 类相关，必有那两条共边均形如 \(7^{m_i}W_i^p\)。第 1 节说明至少一条满足 \(m_i=1\)，于是
\[
                      Q_i=3^{\delta_i}7W_i^p,\qquad \delta_i\in\{0,1\}. \tag{1}
\]
取 \(k=6,12,\ldots,600\) 中任一项，使 \(q=kp+1\) 素且 \(p\nmid k\)。已证每个有向比 \(A/B\) 在 \(q\) 为本原三次根。因此 \(A^2+AB+B^2=0\bmod q\)，且 \(q\nmid abc\)。在 \(\mathbb F_q^\times/(\mathbb F_q^\times)^p\) 每个 \(Q_i\) 都具有类 \([2]\)，因为 \(Q_c=-2AB\bmod q\) 且 \(A,B,-1\) 均为 \(p\) 次幂。因这个群的单位类恰为 \(\mu_k\)，(1) 强迫对每一颗这样的 \(q\) 有
\[
               q\mid (3^{\delta_i}7)^k-2^k,                         \tag{2}
\]
且所有 \(q\) 共享同一个 \(\delta_i\)。[一百个乘数的精确本原三次根证书](FIRST_CASE_ODD_RATIONAL_ROOTS_AND_THE_COEFFICIENT_SUCCESSOR.md)

对所有 \(k=6,12,\ldots,180\)，(2) 的两种取值都与必要的二基 Wieferich 条件冲突。因此只要该范围中存在一颗这样的 \(q\)，三个 \(G_i\) 在 \(\mathbb Q^\times/\mathbb Q^{\times p}\) 线性无关。复算把 \(7^k-2^k\) 与 \(21^k-2^k\) 按 \(d\mid k\) 分为齐次 \(\Phi_d(7,2)\) 与 \(\Phi_d(21,2)\)，验证每个整数的完整素因子分解，只留 \(q=kp+1,\ p\ge7,\ p\nmid k,\ p,q\) 均素；逐颗计算 \(2^{p-1}\bmod p^2\)。[有理整数分解及七上两支的复算](verify_eisenstein_edge_overlap_at_seven.py)

## 4. 固定系数七的外部定理

若另用 Serre 的广义费马定理，则第一情形三项 \(G_i\) 非幂已足以推出三项有理类独立，对 \(q\) 没有附加要求。事实上，在上述两个例外边上，因三坐标互素，至少一个满足 \(\delta_i=0\)。若它是 \(c\) 边，则 \(Q_c=7^m W^p,\ p\nmid m\)，故原等式给
\[
             (a^3)^p+(b^3)^p+7^m(cW)^p=0.
\]
Serre 对系数素数七、每个 \(\alpha\ge0\) 和每个 \(p\ge11,\ p\ne7\) 已排除这样的非零整数解。这里 \(m\not\equiv0\bmod p\)，所用的确实是系数七的广义方程。该外部定理的证明使用椭圆曲线模性与降层。第 3 节中那些没有已知适用浅素的指数，尚缺同样强的纯库莫尔有理第一层论证。[定理出处及系数条件，§4](FIRST_CASE_ODD_RATIONAL_ROOTS_AND_THE_COEFFICIENT_SUCCESSOR.md) · [Serre 定理的陈述](https://math.berkeley.edu/~avizeff/Fermat/Hellegouarch-Schneps.pdf#page=347)
