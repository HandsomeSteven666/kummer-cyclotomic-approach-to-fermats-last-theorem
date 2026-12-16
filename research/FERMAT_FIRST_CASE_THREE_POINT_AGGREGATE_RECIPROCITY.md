# 第一情形三点轨道的带重数互反与底数三的第三位

设素数 \(p>500000\)，\(a^p+b^p+c^p=0\) 是本原第一情形整数解，参数的重排轨道有三点。重命名使 \(a=b=-c/2\bmod p\)。令 \(M_i^p\) 等于除 \(i\) 外另两个坐标之和，\(W_i=|i/M_i|>1\)，并写
\[
 d_i=\min_{q\mid W_i}v_p(v_qW_i),\qquad d=\min(d_a,d_b),\quad D=\max(d_a,d_b).
\]
在 \(K=\mathbf Q(\zeta_p)\) 中用 \(A_k\) 记普通 \(p\) 类群的 \(\omega^k\) 分量。本文证明
\[
 \begin{split}
 v_p(3^{p-1}-1)&\ge\max(D+2,d+3),\qquad v_p(2^{p-1}-1)\ge D+4,\\
 v_p F_1(\omega(2))&\ge d+3,\\
 v_p|A_m|&\ge\max(D+1,d+2)\quad
   (3\le m\le p-2,\ m\text{ 奇},\ \kappa_m(2)\ne0\bmod p).
 \end{split}                                                        \tag{1}
\]
其中 \(F_1\) 在第四节定义，\(\kappa_1(t)=t,\ \kappa_{m+1}=t(1-t)\kappa'_m\)。第三条取消了此前全权结论对正类群支撑的要求。即使两条非对角边的深度都为零，底数三也必须满足立方模数的同余。[三点轨道原有的固定窗口与正部条件](FIRST_CASE_FILTERED_SIDE_SQUARES.md)

## 1. 两个相同局部斜率的射线类

三条边的 \((A,B)\) 依次取 \((c,b),(c,a),(a,b)\)，标 \(a,b,c\)。写 \(X_i=A+B\zeta\)，\(y_i=-B/A\bmod p,\ \eta_i=\omega(y_i)\)。对 \(0\le s\le d_i\) 取
\[
 I_{i,s}=\prod_{q\mid W_i}\mathfrak q_{i,q}^{\,v_q(W_i)/p^s},
 \quad \zeta=-A/B\bmod\mathfrak q_{i,q},\qquad I_{i,s}^{p^{s+1}}=(X_i).
\]
非对角边有 \(y_a=y_b=1/2\)，对角边 \(y_c=-1\)。令 \(\mathfrak X\) 为 \(K\) 在 \(p\) 外非分歧的最大阿贝尔 pro-\(p\) 扩张群。在奇权 \(3\le m\le p-2\) 写 \(J_m(z)=E_mz/E_m\zeta\)。局部单位经 \(J_m\log\) 识别惯性格，取主理想射线符号为正的约定，则
\[
 0\longrightarrow\mathbf Z_p\xrightarrow{\iota_m}\mathfrak X_m
    \longrightarrow A_m\longrightarrow0,\qquad
 p^{s+1}x_{i,s}=\iota_m(L_i),\quad
 x_{i,s}=E_m\operatorname{Art}(I_{i,s}),\quad L_i=J_m\log X_i.          \tag{2}
\]
若镜像 \(A_{p-m}=0\)，则 \(\mathfrak X_m\) 无挠。其扭群在普通类群中恰对应于 \(\Lambda_m\) 的核，该核的 \(p\) 阶元给一个奇权伪单位，且在 \(p\) 处能开 \(p\) 次根。所生处处非分歧的 Kummer 域的群字符是 \(\omega^{p-m}\)，故该元为零。[射线正合列与核的识别](FERMAT_FIRST_CASE_ORDINARY_CLASS_TOWERS_AT_SHALLOW_DEPTH.md#1-普通类群同态的定义与核) · [一步 Kummer 对偶](FERMAT_FIRST_CASE_ORDINARY_CLASSES_OF_THE_DEEPEST_ROOT_IDEALS.md#1-在同一个普通类群上计算三条边)

对奇权置 \(F_m(z)=J_m\log((1-z\zeta)/(1-z\zeta^{-1}))\)。单边的坐标素条件给 \(-B/A=\eta_i\bmod p^{d_i+2}\)。因 \(1-y_i\ne0\bmod p\)，改变参数 \(p^h\) 只将对数改动 \(p^h\mathcal O_{K_p}\)，且 \(J_m(\mathcal O_{K_p})\subseteq\mathbf Z_p\)。于是 \(2L_i=F_m(\eta_i)\bmod p^{d_i+2}\)。两条非对角边满足 \(L_a=L_b\bmod p^{d+2}\)。又 \((1+\zeta)/(1+\zeta^{-1})=\zeta\)，因此 \(L_c=0\bmod p^{d_c+2}\)。由 (2)，在无挠时对每个 \(s\le d\) 可消去 \(p^{s+1}\)，得到
\[
 x_{a,s}-x_{b,s}\in\iota_m(p\mathbf Z_p),\qquad
 x_{c,d_c}\in\iota_m(p\mathbf Z_p).                                    \tag{3}
\]
每个从该射线模块到 \(\mathbf F_p\) 的字符均消去右端。[单边坐标素的精度](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md#1-一个剩余类中的唯一零点)

## 2. 三边标记空间的直和使聚合为零

令 \(D_{i,q}(T)\) 为在 \(\mathfrak q_{i,q}\) 的实圆分单位符号插值，\(\deg D_{i,q}\le p-3\)，为偶式且 \(D_{i,q}(1)=0\)。对每个正偶权 \(w\)，其 \(T^w\) 系数为 \(-\psi_{\mathfrak q_{i,q}}(U_w)\)，\(U_w\) 是该权的实圆分单位生成元。置
\[
 P_{i,s}=\sum_{q\mid W_i}(v_q(W_i)/p^s)D_{i,q}
                      \in H_i=\langle D_{i,q}:q\mid W_i\rangle .
\]
若 \(U_w=0\) 于 \(K^\times/K^{\times p}\)，其全部系数读数为零。若 \(U_w\ne0\)，实圆分单位的分量指数公式给 \(A_w=0\)；开 \(\sqrt[p]{U_w}\) 得 \(p\) 外非分歧的字符，读取 \(\mathfrak X_m\)，其中 \(m=p-w\)。无论 \(\lambda\) 上是否分歧，(3) 均适用。因此两个非对角聚合的所有正偶系数相同，对角聚合的这些系数全为零。取 \(T=1\) 确定常数项。由同一假想解的 \(H_a\oplus H_b\oplus H_c\) 直和得到
\[
             P_{a,s}=P_{b,s}=0\quad(0\le s\le d),
                    \qquad P_{c,d_c}=0 .                               \tag{4}
\]
若一条边在相应深度只有一颗重数非 \(p\) 倍的素，该素的标记多项式本身即为零。多颗素时 (4) 给加权和。[标记归一化与实分量指数](FIRST_CASE_CROSS_SIDE_KERNEL_REFINEMENT.md#1-同一最高权只能属于一条边) · [单个标记为零时的完全分裂域](FIRST_CASE_THREE_SIDE_LEADING_WEIGHT.md#2-指数本身给出的全分裂判据)

记 \(\Psi_{i,s}\) 为这些素的加权加法符号。各标记处 \(\zeta,1-\zeta,A,B\) 均可开 \(p\) 次根，因为 \(q\mid i\)，另外两线性幂使 \(A,B\) 都是剩余 \(p\) 次幂，而 \(1-\zeta=(A+B)/B\bmod\mathfrak q\)。由 (4)，实圆分单位均有零聚合值，故
\[
   \Psi_{i,s}(1-\zeta^h)=0\ (1\le h<p),\qquad
   \Psi_{i,s}(p)=\Psi_{i,s}(A-B)=0.                                    \tag{5}
\]
这里 \(p=\prod_h(1-\zeta^h)\)，\(A-B=-B(1+\zeta)\bmod\mathfrak q\)，\(1+\zeta=(1-\zeta^2)/(1-\zeta)\)。同理对每个正整数 \(h\) 且 \(p\nmid h\)，均有 \(\Psi_{i,s}((-A)^h-B^h)=0\)，因其剩余为 \(B^h(\zeta^h-1)\)。

## 3. 活动奇权上的普通类数

设 \(m\) 为 (1) 中的活动权。非对角边的 \(B/(A+B)=-1\bmod p\)，对 \(m\ge3\) 奇，\(\kappa_m(-1)=-\kappa_m(2)\)。实际 \(L_a,L_b\) 均为 \(p\) 进单位，因 \(L_i=\kappa_m(B/(A+B))\bmod p\)。对普通类同态 \(\Lambda_m\) 用 \(I_{i,d_i}^{p^{d_i+1}}=(X_i)\)，得 \(E_m[I_{i,d_i}]\) 确切阶 \(p^{d_i+1}\)。特别有 \(v_p|A_m|\ge D+1\)。[奇权局部正规化及确切阶](FERMAT_FIRST_CASE_GALOIS_ORBITS_OF_DEEPEST_IDEAL_CLASSES.md#1-局部矩阵选出有确切阶的普通理想类)

令 \(w=p-m\)。活动性给反射差 \(r_m-r_w=1\)。若 \(A_w\ne0\)，则 \(r_m\ge2\)，最大深度边的阶之外至少有一个额外因子 \(p\)。若 \(A_w=0\)，则 \(A_m\) 循环，且 \(w\) 不规则。\(U_w\) 给该循环群非平凡的不分歧模 \(p\) 字符，因圆分单位线非零并在 \(p\) 处开根。在一条最浅非对角边用 \(s=d_i=d\)，(4) 给其 \(E_m[I_{i,d}]\) 属于 \(pA_m\)。该元阶 \(p^{d+1}\)，故群阶至少为 \(p^{d+2}\)。这证明 (1) 的类群界。[活动权与实圆单位字符](FIRST_CASE_THREE_SIDE_LEADING_WEIGHT.md#2-指数本身给出的全分裂判据)

令 \(S=\{3\le m\le p-2:m\text{ 奇},\kappa_m(2)\ne0\}\)。其镜像 \(p-m\) 各是不规则偶指标。其余不规则权各再给一个因子 \(p\)，故
\[
 v_p(h^-)\ \ge\ i(p)+\max(D,d+1)|S|,\qquad
 |S|\ge\max\!\left(2523,\left\lfloor(\sqrt{4p-15}-1)/2\right\rfloor\right).
\]
后式分别来自有序 Bell 整数公因数证书和有理函数极点独立性。[活动奇权的两个下界](FIRST_CASE_FILTERED_SIDE_SQUARES.md)

## 4. 实际有理字符在差与在 \(p\) 的值

在满足 (4) 的边和深度上置 \(j=s+1,\ t=B/(A+B)\bmod p\)。用 \(\rho=\zeta^{-2t}X_i/\bar X_i\)，取 \(E\) 为权一幂等元模 \(p^{j+1}\) 的整数提升。权一互反构造 \(T^{p^j}=\rho^E,\ T\in U_2\)，且 \(K(\sqrt[p]T)/K\) 来自有理循环字符 \(\chi\)。该字符在 \(p\) 不分歧，且导子只支撑在 \(W_i\)。对与 \(pW_i\) 互素的整数 \(n\)，
\[
                     \chi((n))=(2/(p-1))\,\Psi_{i,s}(n).              \tag{6}
\]
这个等式也对 \(n=p\) 成立。导子中每个 \(q\ne p\) 的指数至多一，因为字符次数整除 \(p\)。选正整数 \(n\) 与 \(p\) 互素，且 \(n=p\bmod\prod_{q\mid W_i}q\)；两端按各自的有理导子与有限域剩余类取相同值。故 (5) 给 \(\chi((p))=0\)，在 \(K_\lambda\) 中 \(T\) 有 \(p\) 次根。[权一根与有理字符的两种读值](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#1-任意层的权重一开根)

定义 \(F_1(z)=J_1\log((1-z\zeta)/(1-z\zeta^{-1}))\) 且 \(J_1=E_1/(E_1\zeta)\)。单位的权一对数格在 \(p\mathbf Z_p\) 中，因为去除单位根后在 \(U_2\)，首个可能的权一 \(\lambda\) 次数为 \(p\)。既然 \(T\) 当地可开根，\(J_1\log(\rho^E)\in p^{j+2}\mathbf Z_p\)。\(E\) 在权一上的特征值为单位，遂得
\[
             F_1(-B/A)=0\bmod p^{s+3}.                                 \tag{7}
\]
对角边取 \(s=d_c\)，权一零点在 \(-1\) 且该盘上保距离，所以 \(v_p(a-b)\ge d_c+3\)。[权一零点与等距公式](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md#1-一个剩余类中的唯一零点)

对非对角边取 \(s=d\)。若 \(\ell\mid A-B\)，则 \(\ell\nmid pW_i\)，且 \(X_i/\bar X_i=\zeta\bmod\ell\) 在每个素位成立。权一相位为 \(1-2t=3\bmod p\)，非零。逐素互反给 \(\ell^{p-1}=1\bmod p^{d+2}\) 且
\[
 \chi((A-B))=(1-2t)\frac{(A-B)^{p-1}-1}{(p-1)p^{d+2}}\bmod p .
\]
各素的数字相加时使用其在整数差中的重数。由 (5)、(6)，两条差 \(c-a,c-b\) 均满足 \((A-B)^{p-1}=1\bmod p^{d+3}\)。[逐素相位公式](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#2-同一个字符的两种读值)

**任意轨道的单边传播。** 在任意本原第一情形解上选一条非对角边 \((A,B)\)，缺位坐标记 \(C\)，本边深度记 \(h\)。使用这条边自身的 \(j=h+1\) 权一根。整除 \(A,B,A+B\) 的素处，修正商的相位分别为 \(2(1-t),-2t,1-2t\)，由非对角性及第一情形均非零。故每颗这样的 \(\ell\) 有 \(\ell^{p-1}=1\bmod p^{h+2}\)。三条线性根满足 \(M_A\mid A,\ M_B\mid B,\ M_C^p=A+B\)，故**全部三个** \(M_i\) 的每个素因子都已涵盖。这给
\[
 M_i=\omega(M_i)\bmod p^{h+2},\qquad
 M_i^p=-\omega(i)\bmod p^{h+3}\quad(i=a,b,c).
\]
令 \(S_0=a+b+c,\ \Omega=\omega(a)+\omega(b)+\omega(c)\)。恒有 \(a=S_0+\omega(a)\bmod p^{h+3}\) 及其循环式，故 \(2S_0=-\Omega\bmod p^{h+3}\)。若 \(\Omega=0\bmod p^k\) 且 \(1\le k\le h+3\)，则 \(i=\omega(i)\bmod p^k\) 对全部三坐标成立。代回原 \(p\) 次幂和给 \(\Omega=0\bmod p^{k+1}\)。从 \(k=1\) 归纳，得到
\[
 a,b,c\equiv\omega(a),\omega(b),\omega(c)\pmod{p^{h+3}},\qquad
                  \Omega=0\bmod p^{h+4}.                              \tag{8}
\]
可令 \(h\) 等于所有非对角边的最大深度。在六点轨道，三条边均可取。独立地，即使一条边是对角边，其整个整数 \(A,B\) 在全部标记上也各有零符号，(6) 在 \(s=h\) 直接给 \(\chi((A))=\chi((B))=0\)，配合前两项非零相位，得这两个坐标各自同余其提升模 \(p^{h+3}\)。此处布置最深权一字符只要求本边余因子为 \(p^h\) 次幂。[单边的坐标素与线性和差素](FERMAT_FIRST_CASE_WEIGHT_ONE_ZEROS_AND_COFACTOR_BOUND.md#1-一个剩余类中的唯一零点)

(8) 还能确定缺位坐标的一位和一个实际素因子。定义 \(K_i=(M_i^{p-1}-1)/((p-1)p^{h+2})\bmod p\)，并置 \(L=h+3\)，\(i=\omega(i)+p^L u_i\bmod p^{L+1}\)。仅在所选边使用该边的最深权一字符，对有理数 \(-M_B/M_A\) 同时算标记乘积与坐标素 Frobenius，就有
\[
                     C K_C=A K_A+B K_B\pmod p .                        \tag{9}
\]
这里该根比值在各标记处的 \(p\) 次幂为 \(\zeta\) 或其逆，方向由边的定向确定。前稿式 (4) 的这一行只使用 \(W_C\) 是 \(p^h\) 次幂，以及全部 \(M_i\) 的 \(K_i\) 已有定义、\(\kappa_{h+3}(W_C)=-K_C\)；这些逐项由 \(W_C=|C/M_C|\) 及 (8) 满足。[原标记比值与有理字符的计算](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#3-第一情形的三个加权等式)

由 \(M_i^p=-\omega(i)(1+p^LK_i)\bmod p^{L+1}\) 和 \(\Omega=0\bmod p^{L+1}\)，有 \(u_j+u_k=-iK_i\)（下标为三个不同坐标）。置 \(U=u_a+u_b+u_c\)。相加得 \(2U=-\sum_i iK_i=-2C K_C\)，且 \(u_C=U+C K_C=0\)。把坐标的 \(p\) 次幂代回原式，得到 \(\Omega/p^{L+1}=-U\bmod p\)。从而
\[
 C=\omega(C)\bmod p^{h+4},\qquad
 \frac{\Omega}{p^{h+4}}= C K_C=-C\,\kappa_{h+3}(W_C)\pmod p .         \tag{10}
\]
若 \(v_p\Omega=h+4\)，则 \(W_C^{1/p^h}\not\equiv1\bmod p^3\)。这里用到其各素因子均为 \(1\bmod p^2\)。因此 \(W_C\) 至少有一颗 \(q\not\equiv1\bmod p^3\) 同时满足 \(v_p(v_qW_C)=h\)。在六点轨道，\(\Omega\ne0\)：三个复单位根之和为零仅可能是一组三次根的共同倍数，约化后落入二点轨道。因此 (8) 给每条边的有效上界 \(d_i\le v_p\Omega-4\)，(10) 则在取等时指定了相应原余因子的素因子和重数。

回到三点轨道，取 \(h=D\)，写 \(\alpha=\omega(a)=\omega(b)\)，则 \(\omega(c)=-\omega(2)\alpha\)。由 (8) 得 \(2=\omega(2)\bmod p^{D+4}\)，并且 \(c-a=c-b=-3\alpha\bmod p^{D+3}\)。两差已有 \(p^{d+3}\) 位的幂同余；在更深非对角边的差上，逐素相位 \(1-2t\ne0\) 还直接给 \(p^{D+2}\) 位。故 \(v_p(3^{p-1}-1)\ge\max(D+2,d+3)\)，得 (1) 的两底数公式。旧三边权一等式同时给底数二 \(5+\min(d_a,d_b,d_c)\) 位。最后 \(-B/A=\omega(1/2)\bmod p^{D+3}\)，由 (7) 及 \(F_1(z^{-1})=-F_1(z)\) 得 (1) 的权一界；此界可与单边旧界 \(D+2\) 取最大值。反演恒等式来自两个原商相乘等于 \(\zeta^2\)。[三边共同深度的更高精度](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#3-第一情形的三个加权等式)

## 5. 精确复算

程序在 \(p=7,11,17,31,37\) 的三个深度上比较两种整群环对数算法，共核对 132 个奇权与深度组合。另在 \(p=5,7,11,17,23\) 选了 34 颗实际驯素，最大为 \(163991\)。每颗的圆分单位符号行均非零，通过模 \(p\) 核构造取消该行的带重数组合，逐项核验 \(1-\zeta^h,\ p,\ A-B,\ (-A)^h-B^h\) 的零聚合。这里的整数 \(A\) 由中国剩余定理构造，用于检验符号等式。

另在六个素域重建线性根的下一位，穷举缺位互反式 (9) 与 (10) 中的消元关系。对 \(p=11,1006003\)，\((3^{p-1}-1)/p^2\bmod p\) 分别为 \(4,708560\)。对 \(p=59,149\)，\(F_1(\omega(2))/p^2\bmod p\) 分别为 \(23,88\)。这些数分别展示两种检验的新增数字；它们没有同时通过既有第一情形筛。上述证明给出三点轨道的排除判据，一般指数能否同时满足 (1) 仍待解决。[配套复算](verify_three_point_aggregate_reciprocity.py)
