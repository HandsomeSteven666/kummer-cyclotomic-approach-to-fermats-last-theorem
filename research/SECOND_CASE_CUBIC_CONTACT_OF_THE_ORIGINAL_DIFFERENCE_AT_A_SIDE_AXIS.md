# 原中央幂差在非分裂侧轴素处的三次接触

式 (6) 中的未知字符现已改写为 \(B,W\) 两组支撑的精确和，并得到两类浅辅助素上原中央余因子与补范数的非幂二择一。[后续证明，§§3–5](SECOND_CASE_CANCELLING_THE_HIGH_COORDINATE_IN_THREE_PHASES.md)

取本原第二情形点 \(a^p+b^p+c^p=0,\ p\mid c,\ p\ge7\)。记 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b),\ -c=nR\)，\(x=X/Y=-p(m+v)/(2n)>0\) 为既约分数。写 \(d=v_p(x-1)\)，
\[
 C=(p-1)(2p-1)/6,\quad M=2C,\quad
 D_0=p^{p-1}-2^p,\qquad E_*=\frac{|X-Y|}{p^d A^2J_C}.
\]
这里 \(A\) 是原高因子 \(n\) 的双零相位部分，\(J_C=\prod_{r\mid c,\,r\mid C}r^{v_r(C)}\)。已知 \(E_*\) 是正整数，与 \(2pnP\) 互素，\(P=\Phi_p(X,Y)/p\)。以下给出 \(E_*\) 和原两侧坐标共有素的一条精确赋值公式。它在所有幂深成立；第 3 节用于顶层字符所要求的原幂差素。[原差的高因子及已剔除部分，§7](SECOND_CASE_CENTRAL_ROOT_HEIGHT_FROM_THE_MARKED_HIGH_PRIMES.md)

## 1. 低剩余阶的原侧轴交点【本稿推导】

给定 \(s\mid ab,\ s\not\equiv1\bmod p,\ s\ne2,p\)。这时 \(s\nmid cn\)，且
\[
           s\mid E_*\quad\Longleftrightarrow\quad s\mid D_0.             \tag{1}
\]
满足 (1) 时 \(2\) 是模 \(s\) 的平方，故 \(s\equiv\pm1\bmod8\)，特别 \(s\ge7\)。每颗原侧坐标素还满足 \(s^{p-1}\equiv1\bmod p^2\)。[原侧圆分幂的端点条件，§1](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

取 \(s\mid a\)，置 \(\tau=a/c,\ w=v_s(a)>0,\ k=1/p\)。模 \(s\) 的 \(p\) 次幂为自同构，且 \(s\ne p\)，故 \(\mathbf Z_s^\times\) 上 \(p\) 次根唯一。令 \(\alpha^p=c,\ \nu^p=-p,\ x_0=-p/(2\nu)\)。则 \(x_0^p=p^{p-1}/2^p\)。为显式处理当处分支，令
\[
 z=(1+\tau^p)^k=-b/c,\qquad
 U=\left(\frac p{1+z+\cdots+z^{p-1}}\right)^k=1+O(\tau^p).
\]
由原方程和三条根方程，
\[
 m/\alpha=(1+\tau)^k,\qquad v/\alpha=\tau\nu^{-1}U,\qquad
 n/\alpha=\nu(z-\tau)^k,\qquad
 x=x_0\frac{(1+\tau)^k-2kx_0\tau U}{(z-\tau)^k}.                     \tag{2}
\]
第二式可取 \(p\) 次幂核对，因 \(1-z=-\tau^p/(1+\cdots+z^{p-1})\)；单位根的唯一性固定乘子。取模 \(s\) 得 \(x\equiv x_0\)，从而得 (1)；反向也用到模 \(s\) 无非平凡 \(p\) 次根。由 \(2^p=p^{p-1}\bmod s\) 和 \(p\) 奇得二次条件。交换 \(a,b\) 在另一侧得到同一结论。

## 2. 原重数的精确边界【本稿推导】

对 (1) 的共有素，记 \(e_0=v_s(D_0), e_1=3w+v_s(M)\)。有
\[
 e_0\ne e_1\quad\Longrightarrow\quad
                v_s(E_*)=\min(e_0,e_1).                               \tag{3}
\]
若 \(e_0=e_1\)，则 \(v_s(E_*)\ge e_0\)，而 \(v_s(E_*)>e_0\) 当且仅当
\[
    (\tau/s^w)^3\equiv
       -\frac{p^2 (D_0/s^{e_0})}{2^p (M/s^{v_s(M)})}\pmod s.          \tag{4}
\]
特别是 \(e_0=1,2\) 时，无论 \(w\) 多大，原整数 \(E_*\) 的重数恰好是 \(e_0\)。只有 \(s^3\mid D_0\)、\(w=(e_0-v_s(M))/3>0\) 且通过 (4) 的固定有限素数才可能超过此处的原 \(D_0\) 重数。

**证明。** 写 \(D=(z-\tau)^k\)，把 (2) 精确分成
\[
 x-1=(x_0-1)\frac{(1+\tau)^k-2k(x_0+1)\tau U}{D}
                  +\frac{(1+\tau)^k-2k\tau U-D}{D}.                  \tag{5}
\]
第一项中乘 \(x_0-1\) 的单位约化为一。第二项的分子是
\[
 (1+\tau)^k-(1-\tau)^k-2k\tau+O(\tau^p).
\]
系数 \(\binom{k}{j}\) 在 \(\mathbf Z_s\) 中，为整数值二项多项式的连续延拓。线性项抵消，偶次项也全部消去，三次项系数 \(2\binom{k}{3}=M/p^3\)。对奇数 \(j\ge5\)，分子连乘中含 \(k-1,k-2\)，所以 \(v_s(2\binom{k}{j})\ge v_s(M)-v_s(j!)\)。从 \(s\ge7\)、\(v_s(j!)\le(j-1)/6\) 得 \(jw-v_s(j!)>3w\)。另有 \(v_s(M)<p-3\)，因 \(M<p^2<7^{p-3}\) 对 \(p\ge7\) 成立。因此 \(O(\tau^p)\) 也严格深于三次项。综上，(5) 第二项的赋值恰 \(e_1\)，其除以 \(s^{e_1}\) 后的剩余为 \((M/s^{v_s(M)})(\tau/s^w)^3/p^3\)。由 \(x_0\equiv1\bmod s\)、\(x_0^p-1=D_0/2^p\)，第一项的赋值为 \(e_0\)，除后剩余为 \(D_0/(2^p p s^{e_0})\)。相加即得 (3)、(4)；此处 \(s\) 不整除 \(pAYJ_C\)，因为 \(s\mid a\) 且 \(s\nmid cn\)。

## 3. 在实际原幂差上剔除已知坐标贡献【本稿推导】

沿用原标记 \(\chi_Q\)，其中 \(P=Q^{p^t}\)，并设 \(t=d-1\)。写 \(H_p^{(+)},E_p^{(+)}\) 为既有的侧轴结果式与中央轴范数中，只保留 \(s\equiv1\bmod p^2\) 素因子的整数。记
\[
\begin{split}
 S_+&=\{s:s\mid H_p^{(+)}E_p^{(+)},\ s\mid E_*,\ s\mid abc,\
                   v_p(s^{p-1}-1)\le t\},\\
 S_-&=\{s:s\mid D_0,\ s\mid ab,\ s\not\equiv1\bmod p,\
                   2\le v_p(s^{p-1}-1)\le t\}.
\end{split}
\]
若
\[
 (1-d)\chi_Q(p)-\chi_Q(A^2J_C)
       -\sum_{s\in S_+\cup S_-}v_s(E_*)\chi_Q(s)\ne0,                  \tag{6}
\]
则有一颗原幂差素 \(r\mid X-Y\)，使
\[
 r\nmid 2pabcP,\quad p\nmid v_r(X-Y),\quad
          \chi_Q(r)\ne0,\qquad v_p(r^{p-1}-1)\le t .
\]
式 (6) 中 \(A^2J_C\) 可作为一个数取字符；两个集合只需用固定整数的素与原坐标求交。\(S_-\) 的重数由 (3) 给出，只有 (4) 的例外可能需要进一步取值。

为证，(11) 的幂差字符给 \(\chi_Q(E_*)=(1-d)\chi_Q(p)-\chi_Q(A^2J_C)\)。每颗 \(s\mid X-Y\) 若 \(v_p(s^{p-1}-1)>t\)，直接由对称端点式给 \(\chi_Q(s)=0\)。若 \(s\mid E_*,abc\)，则 \(s\nmid n\)。中央轴只可能有 \(s\mid R\)，先验 \(s\equiv1\bmod p^2\)；且 \(\gcd(R,X^p-Y^p)\) 已由 \(E_p^{(+)}\) 控制。对侧轴的 \(s\equiv1\bmod p^2\) 使用同一侧结果式的证明：只需 \(s\mid X^p-Y^p\) 及 \(s\nmid2pn\)，均在此成立。若 \(s\equiv1\bmod p\)，由原侧端点已知 \(s^{p-1}=1\bmod p^2\)，自动提升为 \(1\bmod p^2\)。其余侧素全由 (1) 落在 \(S_-\)。因此 (6) 是全部坐标外素的带重数总读数，非零即得所述素。[两个原坐标结果式，§4](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md) · [取尽幂后的原幂差，式 (11)](SECOND_CASE_PRIMITIVE_CYCLOTOMIC_LAYERS_SEPARATED_BY_THE_ORIGINAL_MARKS.md)

完整分解 \(D_0\) 并检验 \(s^{p-1}\bmod p^2\) 表明，\(p=11,13,17,23,29,31,37,41,43\) 时 \(S_-\) 必为空。\(p=7\) 的唯一候选为 \(31\)；\(p=19\) 的唯一候选为 \(104127350297911241008553\)。两颗都在各自 \(D_0\) 中重数一且 \(v_p(s^{p-1}-1)=2\)，故在相应实际侧轴出现时，其 \(E_*\) 重数必为一。这些是固定整数的计算，不需假定存在所列指数的费马点。[整素性证明、赋值及局部根式的复算](verify_second_case_cubic_contact_at_the_side_axis.py)
