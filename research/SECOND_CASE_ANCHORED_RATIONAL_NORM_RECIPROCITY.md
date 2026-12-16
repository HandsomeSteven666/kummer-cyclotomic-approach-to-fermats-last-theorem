# 由权重一根式指定分支的有理范数互反

将有理数的范数提升选在由权重一根式确定的分支，可以直接算出实际侧根理想上的整批 Artin 值。公式适用于 \(v_p(c)\ge3\)，并包含未在高圆分层分裂的素。对 \(v_p(c)=4\)，两条线性和 \(a+c,b+c\) 的三阶加权值相差一个确定的非零量。若中央余因子 \(R\) 是整数 \(p\) 次幂，单位坐标 \(a,b\) 的三阶 Artin 值逐侧消失，随后可以从 \(p\) 的第三位消去 Barlow 整数根项，留下一个复合上层修正值。

## 1. 底域权重一根式

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 为假想本原非零整数解，\(h=v_p(c)\ge3\)。记 \(e=p-1,\ K=\mathbb Q(\zeta_p),\ \lambda=1-\zeta_p\)，以 \(\omega\) 表示 Teichmüller 字符。选 \(D=a\) 或 \(b\)，另一单位坐标记 \(F\)。用带符号的整数根
\[
 M_D^p=D+c,\quad M_F^p=F+c,\quad n^p=p(a+b),\quad
 -F=M_D W_D,\quad -c=nR
\]
记两组非高余因子 \(W_D,R>0\)。有 \(M_F\mid D\)，并记
\[
 J_D^p=(D+\zeta_p c),\qquad NJ_D=W_D,\qquad
 I_c^p=((a+\zeta_p b)/\lambda),\quad NI_c=R.
\]
原支撑上所有 \(\ell\mid W_D R\) 均为 \(1\bmod p^2\)。\(J_D\) 在每颗 \(\ell\mid W_D\) 上有一个标签 \(1\) 的一次素，重数为 \(w=v_\ell W_D\)；其它 \(e-1\) 个线性因子给其 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 共轭。此前已证 \(a,b\in\mathbb Q_p^{\times p^3}\) 且 \(R\equiv1\bmod p^3\)。[整数分解与第三位](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

固定精度 \(2\le j\le h-1\)。取 \(d_t\equiv\omega(t)^{-1}\bmod p^{j+1}\) 的整数代表，使 \(d_1=1\)、\(d_{p-t}=-d_t\)。令
\[
 T^p=\prod_{t=1}^e(D+\zeta_p^t c)^{d_t},
 \qquad T\equiv1\bmod\lambda^2 \quad\text{于 }K_\lambda .
 \tag{1}
\]
右式的各有限赋值被 \(p\) 整除，在 \(p\) 处深至 \(he+1\)，且模 \(p\) 的 Kummer 权重为一。若根式非平凡，将得到权重零的不分歧 \(p\) 扩张，但 \(A_{K,0}=0\)，因为理想共轭的乘积是有理范数的延拓。因此 \(T\) 存在，且局部相位可唯一规范到 \(\lambda^2\) 内。比较 (1) 在 \(\sigma_t\) 下与其 \(\omega(t)\) 倍，系数差为 \(p^{j+1}\) 的倍数。开一次根后，修正项是由线性因子组成的 \(p^j\) 次幂。两侧同余 \(1\bmod\lambda^2\)，故额外 \(\mu_p\) 系数为 1。这同时给出 \(T\) 的模 \(p^j\) 权重。其在 \(\lambda\) 的深度至少为 \((h-1)e+1\)，因而它在 \(p\) 处是局部 \(p^{h-2}\) 次幂。[权重一开根及精确重数](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

## 2. 用 \(T\) 锚定有理数的范数提升

有理整数 \(X\ne0\) 的素因子可来自下列任意一组。

- \(X\) 的素因子全整除 \(D\)，包括 \(X=D\) 与 \(X=M_F\)。
- \(X\) 的素因子全整除 \(D+c\) 或全整除 \(D-c\)，包括 \(X=D+c\) 与 \(X=M_D\)。

这些支撑都与 \(J_D\) 互素。对 \(\mathfrak q\mid \ell\mid X\) 写 \(f_\ell=\operatorname{ord}_{\mathbb F_p^\times}(\ell)\)、\(Q=\ell^{f_\ell}\)、\(r=v_p(Q-1)\)、\(w_X=v_\ell(X)\)。在第一组，\((D+\zeta^t c)\) 约化为 \(c\zeta^t\)，故 \(T^p\equiv\zeta^e\)。在第二组，成对的线性因子之比约化为 \(\pm\zeta^t\)，故 \(T^p\equiv\pm\zeta^{e/2}\)。统一记 \(\kappa=e\) 或 \(e/2\)，在有限域中去掉负号后的 \(p\) 部分 \(t_{\mathfrak q}\) 满足 \(t_{\mathfrak q}^p=\zeta_p^\kappa\)。因此 \(r\ge2\)，并可在 \(L_2=K(\xi_2)\)、\(\xi_2^p=\zeta_p\) 选唯一分支满足
\[
                        \xi_2\bmod\mathfrak Q=t_{\mathfrak q}^{\,1/\kappa}.
 \tag{2}
\]
指数 \(1/\kappa\) 在模 \(p^2\) 取值。此选择与 \(\Delta\) 相容。在上述素处，(1) 的精确共轭比较中，修正项约化为 \(\mu_{2p}\) 的 \(p^j\) 次幂，故只可能留负号。去掉负号后，\(t_{\mathfrak q}\) 与 \(\xi_2\) 同权。对 \(D\) 素的修正项用系数和为零，对 \(D\pm c\) 素用修正系数对复共轭反号，仍给单位根。另外，\(f_\ell\mid e\) 且 \(r\ge2\) 给 \(\ell^e\equiv1\bmod p^2\)，所以所有这些 \(X\) 都是 \(\mathbb Q_p\) 中的 \(p\) 次幂。

在 \(L_m=\mathbb Q(\xi_m)\)、\(\xi_{m+1}^p=\xi_m\) 中，从 (2) 选择相容的上方素。可以先在一颗下方素选分支，再按 \(\Delta\) 共轭延拓：\(L_m/\mathbb Q\) 阿贝尔，\(\ell\) 在其中的分解群的素于 \(p\) 部分恰是底层分解群的 Teichmüller 提升。选支的剩余次数为 \(d=p^{\max(0,m-r)}\)。假设
\[
                      r+v_p(w_X)\ \ge j
                             \quad(\ell\mid X).                  \tag{3}
\]
则在 \(m\le j\) 的每层可把 \(w_X/d\) 放在选定素上，其余分支取零。这些除子属于权重零并在范数下相容。权重零类群从 \(K\) 沿圆分塔消失，故可对上述除子在 \(L_m^\times\otimes\mathbb Z_p\) 中逐层主化，并以单位修正使元素范数相容。用到的单位范数满射是这样的：一个低层单位在 \(p\) 外全为不分歧范数，由整体互反，在唯一的 \(p\) 素也为范数；Hasse 范数定理给全局原像。该原像的权重零除子位于 \((\rho-1)\) 的像（\(\rho\) 为相邻层生成元），逐素用分裂轨道零和即可证明。权重零类群的消失让该除子能用 \((\rho-1)\) 的主元去掉。由此得到具有精确指定除子的 \(Y_m\)，满足 \(Y_1=X\) 及 \(N_{L_m/L_{m-1}}Y_m=Y_{m-1}\)。[单位范数与单权重主化](SECOND_CASE_COMMON_CUSPIDAL_LIFT.md#2-同一偶权重内的单位范数) [Hasse 范数定理，Milne 第 VIII 章定理 3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

令 \(\tau(\xi_j)=\xi_j^{1+p}\)，设
\[
 \Theta_j=\sum_{t=0}^{p^{j-1}-1}u_t\tau^t,\quad
 u_t\equiv(1+p)^{-t}\bmod p^j,\quad u_0=1,
 \qquad A_j=Y_j^{\Theta_j}.
\]
用 \(\xi_j\) 坐标取 \(A_j\) 的模 \(p^j\) Kummer 字符。因 \(\tau\Theta_j\equiv(1+p)\Theta_j\bmod p^j\)，相对群在 \(K\) 上交换。该相对群的 \(\Delta\) 权重一与圆分商的权重零不同，所以给定 \(A_j\) 和 \(\xi_j\) 后，有唯一的底域权重一延拓 \(\Phi_{X,j}\)。相邻层由范数相容，模 \(p\) 是 \(X\) 的开根字符。在原 \(J_D\) 上它不分歧。[循环字符的范数相容构造](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

## 3. 非完全分裂素的无损读取

在 \(\mathfrak q\mid X\) 用 \(\Phi_{X,j}\) 的局部互反读主元 \(T\)。若 \(r\ge j\)，取选定的一次分支。\(T\) 的单位根部分由 (2) 为 \(\xi_2^\kappa\)，其模 \(p^j\) 剩余符号为 \(\kappa(Q-1)/p^2\)，因为 \(\xi_2=\xi_j^{p^{j-2}}\)。而 \(A_j\) 在该分支的赋值模 \(p^j\) 为 \(w_X\)。

若 \(r<j\)，令 \(d=p^{j-r}\)。\(A_j\) 在该选支的赋值为
\[
    \frac{w_X}{d}\sum_{u=0}^{d-1}(1+p)^{-p^{r-1}u}
                                       \equiv w_X\pmod{p^j}.
 \tag{4}
\]
这里稳定子由 \(\tau^{p^{r-1}}\) 生成。为验算，把等比和的公比写为 \(1+x\)、\(v_p(x)=r\)。除常数项 \(d\) 外，展开项为 \(\binom{d}{i+1}x^i\)（\(i\ge1\)）。其赋值至少 \(j-r-v_p(i+1)+ri\ge j\)，得 (4)。

取 \(S_d=(Q^d-1)/(Q-1)\)，令 \(v\equiv(S_d/d)^{-1}\bmod p^2\)。由 LTE，\(S_d/d\) 是整数 \(p\) 单位。域上单位根 \(\xi_j^{p^{r-2}\kappa v}\) 的剩余范数为 \(\xi_2^\kappa\)，可以用它读 \(T\) 的局部互反。高层剩余次数的符号指数为
\[
 p^{r-2}\kappa v\,\frac{Q^d-1}{p^j}
           =\kappa\,\frac{Q-1}{p^2}\,v\frac{S_d}{d}.
\]
最后的乘数同余 \(1\bmod p^2\)。由于 \(r+v_p(w_X)\ge j\)，乘上 \(w_X(Q-1)/p^2\) 后，误差已被 \(p^j\) 整除。于是分裂和非分裂两种情形都给
\[
       \Phi_{X,j}\bigl(\operatorname{rec}_{\mathfrak q}T\bigr)
              \equiv-\kappa\, w_X(Q-1)/p^2\pmod{p^j}.
 \tag{5}
\]
负号来自用单位 \(T\) 配对有赋值的 Kummer 根式 \(A_j\)，采用算术 Frobenius 约定。主单位部分在 \(p\) 外的 \(p\) 幂字符上平凡，因此剩余范数已经足够。式 (5) 通过单位范数原像保留底域值，特别是在剩余次数为 \(p\) 时仍保留第三位。[局部互反与范数相容](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 4. 侧根理想的整批值

对主元 \(T\) 应用 \(\Phi_{X,j}\) 的全局互反。在 \(p\) 处，\(T\) 是局部 \(p^{h-2}\) 次幂，且 \(\Phi_{X,j}\bmod p\) 在当地平凡，因为 \(X\in\mathbb Q_p^{\times p}\)。所以 \(j\le h-1\) 时该项为零。在 \(J_D\) 的支撑，\(T\) 在标签 \(t\) 赋值为 \(w d_t\)，而字符随共轭乘 \(\omega(t)\)，所以这些标签共给 \(e\,\Phi_{X,j}(J_D)\)。其余有贡献的恰是 (5) 中的 \(\mathfrak q\mid X\)。除以 \(e\) 得
\[
 \Phi_{X,j}(J_D)\equiv
     \frac{\kappa}{e}
     \sum_{\ell\mid X} \frac e{f_\ell}v_\ell(X)\frac{\ell^{f_\ell}-1}{p^2}
              \equiv
     \frac{\kappa}{e}\frac{\log(X^e)}{p^2}\pmod{p^j}.
 \tag{6}
\]
第二步中，对每个 \(Q=\ell^{f_\ell}\) 用 \(\log Q\) 替换 \(Q-1\)。因 \(v_p(Q-1)=r\ge2\)，差深至 \(2r\)。乘上 \(w_X\) 再除以 \(p^2\) 后，深度至少 \(j+r-2\ge j\)。这也适用于上层有剩余次数损失的素。最后 \(\prod_{\ell\mid X}Q^{(e/f_\ell)v_\ell(X)}=X^e\)。

式 (6) 的值与 \(Y_m\) 的主元和单位修正选择无关。在 \(X\) 的支撑只用到选定的第二层分支和指定的赋值。在 \(J_D\) 则由全局互反固定整批值。

例如取 \(X=D\)。由整数中央因式分解，\(R^p/D^e\equiv1\bmod p^{ph-1}\)，故 (6) 化为
\[
                   \Phi_{D,j}(J_D)\equiv\log R/p\pmod{p^j}.       \tag{7}
\]
在 \(j=2\)，(3) 自动满足，所以两侧这一值在模 \(p^2\) 消失。对 \(X=D+c=M_D^p\)，上层除子多出一个 \(p\) 因子，(3) 在 \(j=3\) 自动满足。因此 \(h\ge4\) 时，即使 \(D\) 本身的范数提升在某些素损失一位，仍有
\[
          \Phi_{D+c,3}(J_D)\equiv
                            \frac{\log((D+c)^e)}{2p^2}\pmod{p^3}.
\]
在 \(h=4\) 时，展开 \(\log((D+c)^e)=\log(D^e)+e\log(1+c/D)\)，得到
\[
 \Phi_{D+c,3}(J_D)\equiv \frac{\log R}{2p}+\frac{e}{2}p^2\frac{c/p^4}{D}
                                                     \pmod{p^3}.
\]
由 \(a+b\equiv0\bmod p\)，两侧之差为
\[
      \Phi_{a+c,3}(J_a)-\Phi_{b+c,3}(J_b)
                 \equiv e p^2\frac{c/p^4}{a}\not\equiv0\pmod{p^3}. \tag{8}
\]
这两个字符以不同整数为范数底值，式 (8) 保留完整的第三位，适用于一般深度四，无须 \(R\) 为整数 \(p\) 次幂。

式 (6) 的构造和求值只用 \(A_{K,0}\) 在圆分塔上的已证消失。

## 5. \(R\) 是整数 \(p\) 次幂时，\(p\) 的第三位只剩上层修正

现在取 \(h=4,\ R=R_0^p\)。中央权重一的第二次开根给 \(R\equiv1\bmod p^4\)，并使 \(ab\) 的每个素因子 \(\ell\) 满足 \(\ell^e\equiv1\bmod p^3\)。因此 \(X=D,j=3\) 满足 (3)，且 \(J_D\) 的每颗素都在 \(L_3\) 中分裂。由 (7)，\(\Phi_{D,3}(J_D)=0\)。

令 \(P_m\) 为 \(p\) 的圆分范数相容生成元，\(P_1=p\)。其反共轭 Artin 字符 \(F_P\) 在深度四满足
\[
                     F_P(J_D)/p^2\equiv-e(c/p^4)/D\bmod p .
\]
用 \(Y_m\) 表示本页给 \(D\) 构造的范数列。令 \(N_3=\sum_{t=0}^{p^2-1}\tau^t\)，在 \(L_3\) 置
\[
          B_{pD,3}=(P_3Y_3)^{(\Theta_3-N_3)/p}.
\]
从 \(pD\,B_{pD,3}^{p}\) 可读 \(F_P+\Phi_{D,3}\) 模 \(p^3\)。在 \(J_D\) 的指定素，\(F\equiv0\)，所以 \(pD\equiv n^p\)，因而该 Artin 值逐素为 \(p[nB_{pD,3}]_2\)。这里 \([u]_2\) 用 \(\xi_2\bmod\mathfrak Q\) 给出 \(p^2\) 次剩余指数，\(\mathfrak Q\) 为任一所选 \(L_3\) 一次分支，仍用原重数 \(w\)。[中央条件提升](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较) [反共轭深度值](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#3-第三阶-artin-值的精度)

可以把 \(n\) 从整体符号中消去。局部 \(nR=-c\equiv-M_F^p\)，故 \(n\equiv(-M_F/R_0)^p\)。由 \(M_F\mid D\) 及 (6) 的模 \(p\) 约化，\(M_F\) 的带重数符号为 \(\log(M_F^e)/p^2\bmod p=0\)，因为 \(h\ge4\) 给 \(M_F^e\equiv1\bmod p^3\)。对普通 \(p\) 次 Kummer 字符 \(R_0\) 用主元 \(T\) 的整体互反。\(R_0\) 支撑上 \(T^p\equiv1\)，又因 \(\ell\equiv1\bmod p^2\)，它的 \(\mu_p\) 剩余为 \(p\) 次幂；\(T\) 在 \(p\) 也为局部 \(p\) 次幂。于是 \(R_0\) 在 \(J_D\) 上的带重数符号为零。两式合用给 \(\sum_{\mathfrak Q\mid J_D} w[n]_2=0\bmod p^2\)。于是得
\[
 \boxed{\qquad
       \sum_{\mathfrak Q\mid J_D}w[B_{pD,3}]_2
                       \equiv -e\,p\,(c/p^4)/D \pmod{p^2}.
 \qquad}                                                        \tag{9}
\]
两侧的右侧模 \(p^2\) 首项互为相反数且非零。这里利用原整数 \(nR=-c\) 消去了整个 \(n\) 项。若要排除这一分支，需要独立证明两侧的复合 \(B_{pD,3}\) 加权值相等或分别达到更深层。共同尖点提升使用另一权重，尚未给出这样的比较。

## 6. 两侧共用的二阶有理比值

继续取 \(h=4,\ R=R_0^p\)。在 \(\ell\mid M_aM_b\) 上有 \(r\ge3\)。第二层提升可以任取相容的一次分支，同一列范数主元可以用于两侧。理由是对任何该一次分支均可写 \(T\equiv\pm\xi_2^{\kappa+pb}\)。在二阶驯符号里，改动产生的 \(p b(Q-1)/p^2\) 被 \(p^2\) 整除。若改读三阶，这项在 \(r=3\) 的素处可能进入最后一位，除非实际重数再含一个 \(p\)。

因此 \(\Phi_{M_a,2}\) 和 \(\Phi_{M_b,2}\) 可分别使用固定的范数列，在 \(J_a,J_b\) 同时求值。它们都与两侧支撑互素。对 \(M_D\mid D+c\) 用 (6) 的 \(\kappa=e/2\)，对 \(M_F\mid D\) 用 \(\kappa=e\)。由 \(\log R\equiv0\bmod p^4\) 及 \(M_D^p=D+c\)，有 \(\log(M_D^e)\equiv e p^3(c/p^4)/D\bmod p^4\)。四个值为
\[
  \begin{pmatrix}
    \Phi_{M_a,2}(J_a)&\Phi_{M_a,2}(J_b)\\
    \Phi_{M_b,2}(J_a)&\Phi_{M_b,2}(J_b)
  \end{pmatrix}
  \equiv e p\frac{c/p^4}{a}
  \begin{pmatrix} 1/2&1\\-1&-1/2\end{pmatrix}\pmod{p^2}.
  \tag{10}
\]
取两列范数主元的逐层比值，就得到同一个有理比值 \(M_a/M_b\) 的二阶字符。它在两侧带重数原支撑上的读值相同，均为 \(3e p(c/p^4)/(2a)\bmod p^2\)。这个等式控制了共同的有理比值。式 (9) 的两个三阶修正还需要独立比较。

## 7. 复算范围

[复核程序](verify_anchored_rational_norm.py)计算了式 (4) 的 60 个稳定子系数和、式 (5) 的 192 个实际有限域读值与式 (6) 的 120 个有理对数加权和。有限域包含底域剩余次数为 1 或 2，以及上层相对剩余次数为 1、\(p\) 或 \(p^2\) 的情形。192 个读值中，有 72 个直接把底域单位带到高层取符号会改变结果。程序校验局部恒等式及其精度，整体互反及范数修正的证明见上文。

本页的范数列和式 (6) 处理一般 \(h\ge3\)，式 (8) 适用于全部深度四候选，式 (9) 限于深度四且中央余因子为整数 \(p\) 次幂。完整库默尔路线的两种情形仍待闭合。
