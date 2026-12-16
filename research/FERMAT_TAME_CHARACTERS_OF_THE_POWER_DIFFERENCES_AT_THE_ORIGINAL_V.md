# 从幂差与中点幂和的原始素因子读出原 \(V\) 的 Frobenius

设 \(p\ge59\)，\(a_1^p+a_2^p+a_3^p=0\) 是本原第一情形非零整数点。写 \(A_i=a_i^p,\ V=A_j^2+A_jA_k+A_k^2,\ \Delta_i=A_j-A_k,\ W_i=A_i^2+A_jA_k\)，下标 \((i,j,k)\) 按循环次序。用 \(\Delta_i,W_i\) 的原始素因子构造六个有理 Dirichlet 特征。它们在每颗零相位 \(V\) 素上的值满足五条显式关系。消去其中的圆分特征后，在其余有效 \(V\) 素上得到整体 Artin 关系。所有结论均为假想点的必要条件。【本稿推导】

## 1. 一个定向的有理特征

对互素、非零、不同的整数 \(u,v\)，置 \(\Phi=\Phi_p(u,v)=(u^p-v^p)/(u-v)\)。若 \(q\mid\Phi,\ q\ne p\)，则 \(t_q=u/v\bmod q\) 的阶为 \(p\)。记 \(w_q=v_q(|\Phi|)\)，定义加法特征
\[
 \chi_{u,v}(n)=\sum_{q\mid\Phi,\ q\ne p}
   w_q\log_{t_q}\big(n^{(q-1)/p}\bmod q\big)\in\mathbf F_p.                 \tag{1}
\]
这里只需 \(n\) 与非零系数的素互素。实际导子恰是 \(p\nmid w_q\) 的这些 \(q\) 之积，每个非零局部特征在相应的素模乘法群上满射，再用中国剩余定理即可。因 \(p\) 为奇数，负号的特征值为零。

令 \(K=\mathbf Q(\zeta_p)\)，\(\zeta=\zeta_p\)，
\[
 Y=(u-\zeta v)/(u-\zeta^{-1}v),\qquad
 h=\begin{cases}-2v/(u-v)\bmod p,&p\nmid u-v,\\1,&p\mid u-v.\end{cases}
\]
取一符号使 \(Y_0=\pm\zeta^{-h}Y\equiv1\bmod(\zeta-1)^2\)。第一分支直接展至一次项。第二分支有 \(Y/(-\zeta)\equiv1\bmod(\zeta-1)^{p-2}\)，因 \(u/v\equiv1\bmod p\) 且 \(1-\zeta\) 是均匀化元，两线性因子各损失至多一阶。令 \(Q_p(n)=(n^{p-1}-1)/p\bmod p\)，这是模 \(p^2\) 的加法特征。

对 \(\ell\nmid p\Phi\) 及在其上可逆的 \(y\in K^\times\)，置
\[
 L_\ell(y)=\sum_{\mathfrak l\mid\ell}\log_{\bar\zeta_{\mathfrak l}}
       \big(\bar y_{\mathfrak l}^{(N\mathfrak l-1)/p}\big).
\]
有以下互反公式，包括 \(\ell\) 在 \(K\) 中剩余次数大于一的情形：
\[
             2\chi_{u,v}(\ell)=L_\ell(Y)-hQ_p(\ell).                       \tag{2}
\]
证明对 \((Y_0,\ell)_p\) 取 Hilbert 乘积，约定第二参数为均匀化元时，对第一参数单位给算术 Frobenius。每颗 \(q\ne p\) 的赋值只出现在 \(\zeta\) 约化为 \(t_q,t_q^{-1}\) 的两处，分别为 \(w_q,-w_q\)。由交错性，第一处贡献 \(-w_q\log_{t_q}(\ell^{(q-1)/p})\)，第二处的取向和赋值同时翻号，贡献相同。野处 \(Y_0\in U_2\)，有理单位 \(\ell\) 的 Teichmüller 因子为 \(p\) 次幂，其余在 \(U_{p-1}\)；两层正交，因为 \(2+(p-1)>p\)。其余单位对的驯符号为一。最后令 \(f=\operatorname{ord}_p(\ell),g=(p-1)/f\)，则 \(L_\ell(\zeta)=g(\ell^f-1)/p=Q_p(\ell)\bmod p\)，证毕。[Hilbert 互反与局部符号](https://www.jmilne.org/math/CourseNotes/CFT.pdf) · [Dalawat 的局部 Kummer 过滤](https://arxiv.org/abs/0909.2541)

若 \(b=2,3\) 且 \(Q_p(b)=0\)，则 \(\chi_{u,v}(b)=0\)。确实 \(b\) 不可能是原始素因子；模 \(b\) 的比值在 \(\{0,\infty,1,-1\}\)，故 \(Y\) 的约化是 \(1,\zeta^2,-\zeta,\zeta\) 之一。这些值均给 \(L_b(Y)=0\)，因为 \(p^2\mid b^f-1\)。第一情形的 Wieferich、Mirimanoff 同余分别给 \(Q_p(2)=Q_p(3)=0\)。原始幂差的 \(\chi(3)=0\) 亦已由三份完整差商的交叉互反得到；此处同一公式还用于中点的三个有符号输入。[第一情形的经典判据](https://arxiv.org/abs/1103.4692) · [完整幂差特征的先前结论，§4](FERMAT_CROSS_RECIPROCITY_OF_THREE_DIFFERENCE_QUOTIENTS.md)

## 2. 六个特征在全部零相位素上的五个关系

给 \(\Delta_i\) 取 \((u,v)=(a_j,a_k)\)，给 \(W_i\) 取 \((u,v)=(-a_i^2,a_ja_k)\)。每组的两个输入互素。相应的 \(\chi,h,Y\) 以下标 \(\Delta_i,W_i\) 区分。每个非平凡特征的支撑都与另外五个特征不交：同族整数除三的幂差公因子外两两互素，异族交叉只可能在五，而三和五均非 \(1\bmod p\)。所以若六组中有 \(d\) 个导子非一，六个特征的秩恰为 \(d\)。[整数支撑的证明，§1](FERMAT_THE_THREE_POWER_DIFFERENCES_AND_THE_THREE_MIDPOINT_SUMS_AT_V.md)

给定 \(\ell\mid V,\ \ell\nmid3p\)，若三个循环坐标比 \(a_j/a_k\bmod\ell\) 全等于同一个本原三次根 \(r\)，称为零相位。此时 \(-a_i^2/(a_ja_k)=-1\bmod\ell\)。因而三件 \(Y_{\Delta_i}\) 在每个 \(\mathfrak l\mid\ell\) 完全相同，三件 \(Y_{W_i}\) 则均等于 \(\bar\zeta_{\mathfrak l}\)。即使 \(\ell\) 在 \(K\) 惰性，式 (2) 也适用。定义以下五个有理加法特征：
\[
\begin{split}
  \Psi_i&=2\chi_{W_i}+(h_{W_i}-1)Q_p &&(i=1,2,3),\\
  \Psi_{3+i}&=2(\chi_{\Delta_i}-\chi_{\Delta_3})
                +(h_{\Delta_i}-h_{\Delta_3})Q_p &&(i=1,2).
\end{split}                                                                 \tag{3}
\]
**每一颗零相位素都同时满足 \(\Psi_j(\ell)=0\) 对 \(1\le j\le5\)。** 具体地，若又有 \(Q_p(\ell)=0\)，则三件中点特征全部为零、三个幂差特征取同一个值。通过 Dirichlet 特征在圆分域中的固定域，此即一批具体有理循环域的完全分裂条件。

写 \(d_W,d_\Delta\) 为两族中实际非一导子的数目。式 (3) 五个特征的张成空间至少有
\[
             d_W+\min(d_\Delta,2)                                         \tag{4}
\]
维。事实上只须依各处驯导子取投影，\(Q_p\) 在这些素处不分歧。三个中点投影各有自己的支撑；两个差行在三坐标的和零平面内，投影到任意两个坐标满射。特别若六个导子都非一，式 (3) 给出次数 \(p^5\) 的有理初等阿贝尔扩张，每一颗零相位素在其中完全分裂。无须假设这些素的剩余次数或数目。

## 3. 只由非零相位担负的整体关系

在 \(q\mid\Phi_p(a_j,a_k),q\ne p\) 处有 \(V\equiv3A_j^2\bmod q\)。在 \(q\mid\Phi_p(-a_i^2,a_ja_k),q\ne p\) 处有 \(V\equiv2A_i^2\bmod q\)。故逐项代入 (1) 得
\[
     \chi_{\Delta_i}(V)=\chi_{\Delta_i}(3)=0,\qquad
     \chi_{W_i}(V)=\chi_{W_i}(2)=0.                                      \tag{5}
\]
这些恒等式用了费马点的两个整数恒等式。\(V\) 是奇数且 \(p\nmid V\)；第一情形后一个性质由六次小阶排除保证。若 \(3\mid V\)，式 (3) 中各特征在三处取零。令 \(S\) 为 \(V\) 的全部非零相位素中满足 \(p\nmid w_\ell=v_\ell V\) 的素集，并令
\[
 B=(h_{W_1}-1,h_{W_2}-1,h_{W_3}-1,
             h_{\Delta_1}-h_{\Delta_3},h_{\Delta_2}-h_{\Delta_3}).
\]
因 Dirichlet 特征对乘积可加，由 (3)–(5) 有
\[
             \boxed{\displaystyle\sum_{\ell\in S} w_\ell\Psi(\ell)
                     =B Q_p(V).}                                         \tag{6}
\]
其中 \(B\ne0\)。事实上 \(h_{W_i}=1\) 要求 \(a_i^2=\pm a_ja_k\bmod p\)，包括野处分子分母同时消失的一支。正号将由 \(a_i\equiv-a_j-a_k\bmod p\) 推出 \(p\mid V\)，三个负号同时成立则相乘推出 \(1=-1\bmod p\)。[小阶排除](FIRST_CASE_CYCLIC_CUBIC_UNITS.md#1-六次单位根例外的范围)

取 \(B^\perp\) 的全部系数向量作式 (3) 的线性组合，可以同时消掉圆分特征。所得有理初等阿贝尔扩张 \(T/\mathbf Q\) 的导子只涉及六组原始素，秩至少为 \(\max(0,d_W+\min(d_\Delta,2)-1)\)。所有零相位素逐颗分裂，且
\[
                   \prod_{\ell\in S}\operatorname{Frob}_\ell(T/\mathbf Q)^{w_\ell}=1 .
\]
特别若 \(S\) 只有一颗素，该素也在 \(T\) 完全分裂；在六个驯导子都非一时，\([T:\mathbf Q]=p^4\)。若另已知 \(Q_p(V)=0\)，同一结论对全部五个修正特征成立。若 \(S\) 有两颗素，它们的 Frobenius 则以两个实际重数给定的比例相反。式 (6) 没有要求 \(3\nmid a_1a_2a_3\)。

## 4. 普通差因子上的扩大范数障碍与共同的分裂域

设 \(q\mid a_j-a_k,\ q\nmid 30p\)。该素在六个特征处都不分歧：它不整除本指标的原始差因子，两个其它幂差在该处化为 \(\pm3A_j\)，与中点支撑的唯一可能交叉已排除。置 \(x=a_i/a_j\bmod q\)，于是 \(x^p=-2\bmod q\)。三个幂差的比值参数依次为 \(1,x^{-1},x\)，而 \(W_j,W_k\) 的参数相同。写 \(Y(t)=(t-\zeta)/(t-\zeta^{-1})\)，由
\[
                 Y(1)=-\zeta,\qquad Y(x)Y(1/x)=\zeta^2
\]
可知以下两个特征同时在 \(q\) 消失：
\[
\begin{split}
 \Lambda_i&=2(\chi_{\Delta_j}+\chi_{\Delta_k}-2\chi_{\Delta_i})
          +(h_{\Delta_j}+h_{\Delta_k}-2h_{\Delta_i})Q_p,\\
 \Gamma_i&=2(\chi_{W_j}-\chi_{W_k})+(h_{W_j}-h_{W_k})Q_p .
\end{split}                                                                 \tag{7}
\]
它们也都在每颗零相位 \(V\) 素上消失，这是 (3) 的两个线性组合。若至少一件幂差及 \(W_j,W_k\) 中至少一件有非一驯导子，则二者因驯支撑分离而独立。消掉二者的圆分特征，至少留有一个非零的、在 \(p\) 不分歧的有理 \(p\) 次循环域。**同一个域**中，所有零相位 \(V\) 素和所有 \(q\mid a_j-a_k,\ q\nmid30p\) 均完全分裂。若 \(S\) 仅有一颗，该素由 §3 也在同一域分裂。

这给扩大范数失败的普通差因子一项逐素可检验的必要条件。在 \(q\mid\Phi_p(a_j,a_k),\,q\ne p\) 的原始部分，\(\chi_{\Delta_i}(3)=0\) 只允许三的非零带权剩余成组抵消；若有一颗便至少有两颗。普通差因子处则用 (7)。这些分裂域均在 \(\mathbf Q\) 上阿贝尔；\(K(3^{1/p})/\mathbf Q\) 的最大阿贝尔子域是 \(K\)，因为其群是忠实作用的 \(C_p\rtimes\mathbf F_p^\times\)，交换子群恰为 \(C_p\)。因此任何固定的一批上述阿贝尔分裂条件，即使加上 \(q\equiv1\bmod p^n\)，仍与三为非剩余的 Frobenius 相容。此论断在固定数域中由 Chebotarev 给出，不能将任意挑出的素当作真费马点的因子。[扩大范数的逐素判据与局部点，§§7–8](FERMAT_THE_THREE_POWER_DIFFERENCES_AND_THE_THREE_MIDPOINT_SUMS_AT_V.md)

## 5. 单个纯 \(p\) 次域中的普通类群满商

令 \(m=\prod_{i=1}^3 W_i\Delta_i,\ D=\mathbf Q(\sqrt[p]m)\)，取有符号实根。设 \(C/\mathbf Q\) 为六个 \(\chi\) 所定义的阿贝尔域之合成。若 \(d=d_W+d_\Delta>0\)，则
\[
  [D:\mathbf Q]=p,\qquad
  DC/D\ \text{处处不分歧},\qquad
  \operatorname{Cl}(D)\twoheadrightarrow
       \operatorname{Gal}(DC/D)\simeq\mathbf F_p^{\,d}.                    \tag{8}
\]
每颗在 \(C/\mathbf Q\) 分歧的 \(q\) 恰整除六项中的一项，与该项的普通因子也互素，故 \(p\nmid v_q(m)\)。这已给出 \([D:\mathbf Q]=p\)，且 \(q\) 在 \(D\) 全分歧。在 \(C/\mathbf Q\)，其惯性为阶 \(p\) 的驯循环群。固定 \(\mathbf Q_q\) 的最大不分歧扩张以后，有限驯全分歧扩张在指定次数下唯一；从而 \(C\) 在 \(D\) 上没有剩余惯性。未分歧处的基变换仍不分歧，奇数阶的 \(C\) 为全实域，故无限位亦满足普通类域条件。\(D/\mathbf Q\) 是素数次非正规扩张，因为 \(D\subset\mathbf R\)，而 \(X^p-m\) 有非实根。因此 \(D\cap C=\mathbf Q\)。§2 的支撑独立性给 (8)。当 \(d=0\)，只保留平凡商。

在此商中，所有二、三上素均完全分裂。再指定 \(D\) 的全部 \(p\) 上素分裂至多损失一维，因为这些素的 Frobenius 都是同一个有理 \(\operatorname{Frob}_p(C/\mathbf Q)\) 的剩余次数倍。§3 的 \(T\) 和 §4 消去圆分特征所得的共同分裂域都在 \(C\) 内，相应的子商遂保留各自的逐素分裂结论。

还有来自费马坐标的同时分裂。若 \(q\mid a_1a_2a_3\)，Furtwängler 第一定理给 \(Q_p(q)=0\)。每一中点的比值 \(-a_i^2/(a_ja_k)\) 在该处均为零或无穷，因而 \(Y_{W_i}\) 约化为 \(\zeta^2\) 或 \(1\)。由 (2)，\(\chi_{W_i}(q)=0\) 对三个指标同时成立。由此，要求**所有坐标素、二和三**在 \(D\) 的普通类域中完全分裂，仍有秩 \(d_W\) 的确定商；再指定全部野素分裂，仍有秩至少 \(\max(0,d_W-1)\) 的商。若只取 \(\prod W_i\) 作为 \(m\)，同样的证明就已给出这两项中点结论。[Furtwängler 第一定理的准确范围，注 3(i)](https://arxiv.org/pdf/1103.4692#page=17)

同时再指定全部零相位 \(V\) 素分裂，在三个中点特征上只多施加一条系数方程 \(\sum c_i(h_{W_i}-1)=0\)。所以与上述全部坐标素、二、三一起分裂的商仍有秩至少 \(\max(0,d_W-1)\)，若再加野素则至少为 \(\max(0,d_W-2)\)。当 \(S\) 是单点，由 (6)，该点也在这两个商中完全分裂。这里没有要求不同 \(V\) 素的 Frobenius 独立。

[有限域复算，含不完全分裂的素和野处分母消失的输入](verify_tame_characters_at_the_original_v.py)
