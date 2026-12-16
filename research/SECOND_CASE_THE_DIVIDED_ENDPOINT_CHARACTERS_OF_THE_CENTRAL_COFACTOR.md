# 中央余因子取尽幂后的端点互反式

设 \(p\ge7\) 为素数，\(e=p-1\)。取互素非零整数 \(X,Y\)，令 \(x=X/Y,\ p\nmid XY,\ d=v_p(x-1)\ge1\) 有限，\(P=\Phi_p(X,Y)/p>1\)。写
\[
 t=\min_{q\mid P}v_p(v_q(P)),\qquad Q=P^{1/p^t},\qquad k_q=v_q(Q).
\]
有 \(t\le d-1\)，且在每颗 \(q\mid P\)，\(x\bmod q\) 的乘法阶恰为 \(p\)。若 \(p\nmid k_q\)，称 \(q\) 有效。对与有效素均互素的有理数 \(z\ne0\) 定义
\[
 \chi_Q(z)=\sum_{q\ {\rm 有效}}k_q\lambda_q(z),\qquad
 z^{(q-1)/p}=x^{\lambda_q(z)}\pmod q .
\]
所有字符值都在 \(\mathbf F_p\) 中。前稿已求出 \(\chi_Q(p)\)，另有端点定理给出 \(r\mid XY\) 时 \(r^e\equiv1\bmod p^{t+1}\)。以下求出每颗端点素下一位的带符号读数，并将它与原野素及原三坐标相联。[取尽幂后的带标记字符，§1](SECOND_CASE_MARKED_RECIPROCITY_AT_THE_PRIME_EXPONENT_AFTER_EXTRACTING_ALL_POWERS.md) · [四端点及其精度](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

## 1. 端点读数与野素的恒等式【本稿推导】

对每颗 \(r\mid XY\)，有
\[
  2\chi_Q(r)=
  \begin{cases}
   (r^e-1)/p^{t+1},&r\mid X,\\
   -(r^e-1)/p^{t+1},&r\mid Y.
  \end{cases}                                                          \tag{1}
\]
若 \(r\ne p,\ r\mid(X-Y)(X+Y)\)，则 \(v_p(r^e-1)>t\) 足以推出 \(\chi_Q(r)=0\)。这些素均与 \(P\) 互素。对非零有理数 \(z\) 满足 \(v_p(z^e-1)\ge t+1\)，令 \(D_t(z)=(z^e-1)/p^{t+1}\bmod p\)，容许 \(z^e=1\)。此函数在其定义的乘法群上可加。逐素相加给 \(2\chi_Q(X)=D_t(X),\ 2\chi_Q(Y)=-D_t(Y)\)，也给
\[
 \boxed{\quad \chi_Q(XY)=6\chi_Q(p)
 =\begin{cases}
    0,&t<d-1,\\
    -(x-1)/(2p^d),&t=d-1 .
   \end{cases}\quad}                                                   \tag{2}
\]
特别，\(\chi_Q(XY/p^6)=0\)。若只有一颗有效 \(q\)，则 \(XY/p^6\) 在这颗 \(q\) 是 \(p\) 次剩余。达到顶层时，\(XY\) 与 \(p\) 在同一颗 \(q\) 都是非幂剩余；有多颗有效素时 (2) 只按所示重数求和。

**证明。** 令 \(K=\mathbf Q(\zeta_p)\)，沿用前稿 §1 的权一投影 \(E_1=e^{-1}\sum_i\omega(i)^{-1}\sigma_i\) 及在唯一野处属于 \(U_2\) 的本原 \(S\) 单位 \(b\)。在 \(S\) 单位群的 \(p\) 进完备化内有 \(p^tb=E_1\alpha\)，其中 \(\alpha=(X-\zeta_pY)/(1-\zeta_p)\)，群用加法记号。根式扩张 \(K(b^{1/p})/K\) 在野处不分歧，\(\operatorname{Gal}(K/\mathbf Q)\) 在其一维 Galois 群上作用平凡。

对 \(r\nmid pP\) 置 \(f=\operatorname{ord}_p(r)\)，在 \(K\) 中选 \(r\) 的任一上素，记 \(\rho_r\) 为那里的算术 Frobenius 在 \(b^{1/p}\) 上乘子的 \(\zeta_p\) 指数。各上素的 \(\rho_r\) 相等，且
\[
                       \chi_Q(r)=(e/f)\rho_r .                           \tag{3}
\]
事实上对主元 \(r\) 用 Hilbert 互反，\(r\) 上的 \(e/f\) 处各贡献 \(\rho_r\)，野处因为 \(r\) 是单位而根式不分歧，贡献零。每颗 \(q\mid Q\) 的整组上素按前稿 §1 的驯符号合计贡献 \(-k_q\lambda_q(r)\)。有限剩余域内亦有 \(\zeta_p^{\rho_r}=\bar b^{(r^f-1)/p}\)。\(\bar b\) 指当地单位在剩余乘法群的 \(p\) 主部中的像，此投影对 \(p\) 进完备化有定义。

复共轭在权一上作用为负一，且
\[
              \alpha/\bar\alpha=(X-\zeta_pY)/(Y-\zeta_pX).
\]
在 \(r\mid X,Y,X-Y,X+Y\) 四种情况下，最后一式分别约化为 \(-\zeta_p,-\zeta_p^{-1},1,-1\)。这四个约化对所有 \(\sigma_i\) 分别以 \(\zeta_p^i\) 替换 \(\zeta_p\) 仍成立。因此 \(2p^t b=E_1(\alpha/\bar\alpha)\) 在剩余 \(p\) 主部依次为 \(\zeta_p,\zeta_p^{-1},1,1\)；\(E_1\) 固定 \(\mu_p\)，而 \(-1\) 的像为一。前两种情形强迫 \(p^{t+1}\mid r^f-1\)。将这一剩余式两侧提升到 \((r^f-1)/p^{t+1}\) 次幂，便得 \(2\rho_r=\pm(r^f-1)/p^{t+1}\)；后两种情形在同一整除条件下得零。因 \(e/f\) 与 \(p\) 互素，\(v_p(r^f-1)=v_p(r^e-1)\)，并且
\[
  \frac{r^e-1}{p^{t+1}}
    \equiv \frac{e}{f}\frac{r^f-1}{p^{t+1}}\pmod p
\]
只要两商为整。代入 (3) 得 (1) 及两个零读数。对 \(X,Y\) 相乘，
\[
        2\chi_Q(XY)=D_t(X)-D_t(Y)=D_t(x).
\]
若 \(d>t+1\) 则右端为零；若 \(d=t+1\)，则为 \(e(x-1)/p^d\equiv-(x-1)/p^d\)。与前稿 §1 的 \(\chi_Q(p)\) 对照即证 (2)。

此外，在每颗 \(q\mid Q\)，\(\lambda_q(x)=(q-1)/p\bmod p\)。因 \(Q=\prod q^{k_q}\)，有 \(\chi_Q(x)=(Q-1)/p\)。与 (2) 联立即得两端点的另一种全局读法
\[
     2\chi_Q(X/p^3)=(Q-1)/p,\qquad
     2\chi_Q(Y/p^3)=-(Q-1)/p .                                         \tag{4}
\]
当只有一颗有效 \(q\) 时，\(X/p^3,Y/p^3\) 在该处同时为 \(p\) 次剩余的充要条件是 \(q\equiv1\bmod p^2\)。确实 \((Q-1)/p=k_q(q-1)/p\bmod p\)，其他各颗的重数都被 \(p\) 整除。这个判据不需要知道 \(t\) 是否到顶。

## 2. 原分母与偶坐标的第二个剩余符号【本稿推导】

取原第二情形中央比 \(x=-p(m+v)/(2n)=X/Y\)，使 \(Y>0\)。有 \(d=2h-2,\ h=v_p(c)\ge3\)，\(P=B^2W,\ (B,W)=1\)，且 \(Y=\kappa D\)，\(c\) 偶时 \(\kappa=1\)，奇时 \(\kappa=2\)。每颗 \(r\mid D\) 是 \(1\bmod p\)。式 (1) 因而给
\[
 r\mid D\ \Longrightarrow\ r\equiv1\bmod p^{t+1},\qquad
 2\chi_Q(r)=(r-1)/p^{t+1},\qquad 2\chi_Q(D)=(D-1)/p^{t+1}.           \tag{5}
\]
式 (2) 的顶层读数在原点为 \(-\tfrac1{12}(c/(p^h a))^2\bmod p\)，由 \(x-1\equiv ((p-1)(2p-1)/6)(c/(pa))^2\bmod p^{2h-1}\) 得出。[原分母与奇偶](SECOND_CASE_THE_NUMERATOR_FIELD_AND_ITS_BERNOULLI_RAMIFICATION.md) · [中央比的野展开，§2](SECOND_CASE_TWO_CENTRAL_DESCENTS_AND_THE_HEIGHT_FREE_WILD_UNIT.md)

若 \(c\) 奇，置 \(\beta=v_p(2^e-1)\)。既有端点定理在原轴 \(2\mid ab\) 给 \(\beta\ge2\)，而 (1) 作用于 \(2\mid Y\) 给
\[
       t\le\beta-1,\qquad
       2\chi_Q(2)=-(2^e-1)/p^{t+1}.                                    \tag{6}
\]
特别，若 \(t=\beta-1<d-1\)，则 \(\chi_Q(p)=0\) 而 \(\chi_Q(2)\ne0\)。这给出每个有效支撑的约束。若仅有一颗有效 \(q\)，则
\[
       p^{(q-1)/p}=1,\qquad 2^{(q-1)/p}\ne1\pmod q.                   \tag{7}
\]
有多颗时，至少有一颗有效 \(q\) 检出 2；若恰有一颗检出 \(p\)，则其非零贡献无法抵消，这种分解也被排除。特别当 \(\beta=2\) 且 \(P\) 为 \(p\) 次幂时，自动 \(t=1<d-1\)。此时在取根前所有模 \(p\) 的标记总和都因重数而消失。素数 \(1093,3511\) 都有 \(\beta=2\)。

进一步，设 \(u\) 是 \(a,b\) 中的偶坐标，且 \(t=\beta-1<d-1\)，\(p\nmid v_2(u)\)。以下二者至少有一项成立。

* 真实 \(W\) 有一颗有效素 \(q\)，或者在三原坐标乘积以外，或者整除偶坐标 \(u\)。
* 奇数部分 \(u/2^{v_2(u)}\) 有一颗素因子 \(r\)，其在 \(u\) 中的重数不被 \(p\) 整除，且 \(\chi_Q(r)\ne0\)（这项仅在 \(r\) 与有效导子互素时断言）。

事实上，若第一项失败，全部有效素均与 \(u\) 互素。每颗 \(q\mid B\) 有 \(q\mid c\)，故 \(a,b\) 在该处均为 \(p\) 次幂单位，因为 \(m^p=a+c,\ v^p=b+c\)。在剩余的有效素处，若 \(q\mid c\) 仍作同样处理。若 \(q\) 整除另一侧坐标，则 \(q\mid \gcd(W,abc)\) 给 \(q\equiv1\bmod p^2\)，且 \(-u/c\) 在 \(\mu_p(\mathbf F_q)\)，而 \(c\) 是侧根的 \(p\) 次幂；所以 \(u\) 也为 \(p\) 次幂单位。这样 \(\chi_Q(u)=0\)。式 (6) 给 2 的非零贡献，必有一颗所述奇素抵消。特别，若 \(|u|=2^w z^p,\ p\nmid w\)，第一项必成立；若再有 \((u,W)=1\)，必有真正外部的有效素。这里有效是指 \(v_p(v_q(W))=t\)，故也能检出取尽幂以前重数已被 \(p\) 整除的见证。[原坐标共有素及其局部幂类，§§1、3](SECOND_CASE_AUXILIARY_FROBENIUS_TESTS_FOR_THE_TRUE_EXTERNAL_COFACTOR.md)

一般二元例 \(p=7,X=50,Y=1\) 给 \(P=2277696793\) 为素数，\(d=2,t=0\)。在唯一标记下 \(\lambda_P(7)=0,\lambda_P(2)=1\)。此例检验了端点读数可与野素读数不同。复算还用有限循环群单独检验正 \(t\) 层的除幂及其歧义。实际费马点的存在不作为数值检验输入。式 (2)、(6) 对各指定分支给严格必要条件，仍容许多个有效素以所示方式抵消。[端点标记与正取幂深度的精确复算](verify_second_case_divided_endpoint_characters.py)

## 3. 以原分母的三个位数检出真正外部的有效素【本稿推导】

定义
\[
 \delta_B=\frac{B-1}{p^{t+1}},\qquad
 \delta_D=\frac{D-1}{p^{t+1}},\qquad
 \delta_\kappa=\frac{\kappa^e-1}{p^{t+1}},\qquad
 \gamma=\frac{c}{p^h a}\bmod p\ne0 .
\]
三个商均整。对 \(D,\kappa\) 用 (5)、(6)。对于 \(B\)，由 \((B,W)=1\)、\(P=B^2W=Q^{p^t}\) 及 \(p\) 奇得 \(B=B_0^{p^t}\)、\(W=W_0^{p^t}\) 为正整数的相应幂。\(B_0,W_0\) 的所有素因子均为 \(1\bmod p\)，所以 \(B,W\equiv1\bmod p^{t+1}\)。原点满足
\[
 \boxed{\quad
 \frac{W_0-1}{p}\equiv\frac{W-1}{p^{t+1}}
 \equiv\delta_\kappa-\delta_D-2\delta_B-
 \begin{cases}0,&t<d-1,\\ \gamma^2/12,&t=d-1\end{cases}
 \pmod p .\quad}                                                       \tag{8}
\]
式 (8) 的右边非零时，必有一颗实际素数
\[
  q\mid W,\qquad q\nmid 2pabc,\qquad v_p(q-1)=1,\qquad
                        v_p(v_q(W))=t .                               \tag{9}
\]
这里允许 \(B,D,W\) 分别有任意多颗素因子。当 \(t=0\) 时原点的 \(d\ge4\)，(8) 退回未除幂的浅素检验；当 \(t>0\) 时，式 (9) 指定的是从 \(W\) 提取 \(p^t\) 次根后仍留下的重数。[未除幂时的素及三原坐标的排除，§2](SECOND_CASE_THE_EXTERNAL_COFACTOR_AT_THE_TRUE_HIGH_PHASE.md)

**证明。** 在 (4) 取分母一式，\(Q=B_0^2W_0\) 给
\[
  \frac{W_0-1}{p}\equiv-2\chi_Q(Y)+6\chi_Q(p)-2\,\frac{B_0-1}{p}
   =D_t(\kappa)+D_t(D)+6\chi_Q(p)-2\,\frac{B_0-1}{p}\pmod p .
\]
由 \(D=1+p^{t+1}\delta_D\)、\(e\equiv-1\bmod p\)，有 \(D_t(D)=-\delta_D\)。若 \(U=U_0^{p^t},\ U_0\equiv1\bmod p\)，逐次用 \((1+p^k z)^p\equiv1+p^{k+1}z\bmod p^{k+2}\ (k\ge1)\)，得 \((U-1)/p^{t+1}\equiv(U_0-1)/p\bmod p\)。代入 \(B,W\) 并用 (2) 即得 (8)。

也可独立从整数分解得到 (8)。令 \(s=x-1\)，则
\[
  W=Y^e B^{-2}\big(1+e s/2+O(p^{d+1})\big).
\]
展开 \(((1+s)^p-1)/(ps)\) 即见，最后一项 \(s^{p-1}/p\) 的赋值也超过 \(d\)。取模 \(p^{t+2}\)，在 \(d=t+1\) 才保留线性项，除以 \(p^{t+1}\) 后它给 \(-\gamma^2/12\)。最后
\[
      (W_0-1)/p\equiv
      \sum_{q\mid W}v_q(W_0)(q-1)/p\pmod p .
\]
和非零必有一项两个因子均非零。这样的 \(q\) 由 \(W\) 的定义避开 \(2pn\)，且凡 \(q\mid\gcd(W,abc)\) 已有 \(q\equiv1\bmod p^2\)，故 (9) 成立。

两个直接分支如下。

* 当 \(t=d-1\)，若 \(12(\delta_\kappa-\delta_D-2\delta_B)\bmod p\) 为零或二次非剩余，则 (9) 成立。特别地，\(c\) 偶且 \(B,D\equiv1\bmod p^{t+2}\) 即充分。
* 当 \(c\) 奇，若 \(t=\beta-1<d-1\) 且 \(B,D\equiv1\bmod p^{t+2}\)，则 (8) 给非零的 \(\delta_\kappa\)，故 (9) 成立。对于 \(p=1093,3511\)，只要 \(P\) 为 \(p\) 次幂就有 \(t=1\)，因而在 \(B,D\equiv1\bmod p^3\) 时，其 \((W-1)/p^2\) 的模 \(p\) 值分别为 \(487,51\)，并有 \(v_p(v_q(W))=1\) 的原坐标外浅素。

式 (8) 的读数为零时允许各颗浅素的贡献抵消；它没有逐点排除所有原点。[原齐次圆分值和分母各项的模幂复算](verify_second_case_divided_endpoint_characters.py)

## 4. 用原 \(P\) 的幂深直接排除首次下降【本稿推论】

若原点的 \(P\) 和 \(p(X-Y)\) 同时为带符号的整数 \(p\) 次幂，则必有
\[
 \boxed{\qquad t\ge1,\qquad h_1:=\frac{2h-1}{p}\in 2\mathbf Z+1,\qquad
             h_1\ge t+2,\qquad Q\equiv1\bmod p^3,\qquad
             X^e\equiv Y^e\equiv1\bmod p^{t+3}.\qquad}                \tag{10}
\]
而且 \(P\) 的每一颗素均为 \(1\bmod p^2\)。因此 (8) 的右端只要非零，或者已知 \(t\ge1\) 且 \(p(t+2)>2h-1\)，便可断定 \(p(X-Y)\) 和 \(P\) 至少有一件非幂。后一种情况下非幂者必为 \(p(X-Y)\)。这个条件只涉及第一次从原整数提取的 \(t\) 与原野深 \(h\)。

**证明。** 若同时成幂，写 \(n_1^p=p(X-Y),\ R_1^p=P\)，取 \(R_1>0\)。则 \((X,-Y,c_1)\) 是本原第二情形点，\(c_1=-n_1R_1\)，且 \(h_1=v_p(c_1)=(d+1)/p\)。其整数中央余因子为
\[
                   R_1=Q^{p^{t-1}} .
\]
对每颗 \(q\mid P\)，\(q\mid c_1\)。中间点的两枚整数侧根在模 \(q\) 下分别使 \(X,-Y\) 成为 \(p\) 次幂单位；因 \(p\) 奇，\(x=X/Y\) 也是 \(p\) 次幂，而其阶恰为 \(p\)，故 \(q\equiv1\bmod p^2\)。这已经排除了 (9)。进一步，取三位互反稿 §4 的一般参数 \(j=t,\ R=R_1,\ R_0=Q\)。该节在式 (6) 以前已证明 \(v_p(c_1)\ge j+2\)，式 (8) 给 \(R_0\equiv1\bmod p^3\) 及中间点的两侧坐标在 \(\mathbf Q_p^{\times p^{j+2}}\) 中。对单位取 \(e\) 次幂即得 (10)。\(h_1\) 为奇数因其为奇整数 \(2h-1\) 被奇素 \(p\) 整除的商。整个论证只将互反式用于第一次所得的一个已验证费马点。[三位互反的任意层 \(j\)，§4 及式 (8)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

例如在 \(t\) 为偶数时 (10) 还要求 \(2h-1\ge p(t+3)\)。若 \(\kappa=1\)，\(D\equiv1\bmod p^{t+3}\)；这是因为 \(Y=D\in1+p\mathbf Z_p\) 且 \(e\) 次幂保持该群中与一之差的赋值。另一方面，写 \(Q=B_0^2W_0\) 如 §3。每颗 \(P\) 素在模 \(p^2\) 为一给出 \(B_0,W_0\equiv1\bmod p^2\)，故 (10) 还要求
\[
        (W_0-1)/p^2\equiv-2(B_0-1)/p^2\pmod p .
\]
若此处两边非零，则原 \(B,W\) 各有一颗素 \(q\)，满足 \(v_p(q-1)=2,\ v_p(v_q(BW))=t\)，两颗素因互素性而不同。此时 \(W\) 的见证可能整除原坐标。
