# 从坐标根理想消去圆分单位，并按外部素的乘法阶计算剩余符号

后续用实迹将局部整除加倍，式 (11) 加强本稿的偶坐标高度界，且适用于 p 整除偶坐标本身的情形。式 (12) 已将 2、3 和多颗奇素的完整重数并入同一范数界。[最大坐标的线性因子、分解群及 Jacobi 和高度界](FERMAT_LINEAR_FACTOR_DECOMPOSITION_GROUPS.md)

设 \(a^p+b^p+c^p=0\) 为非零本原整数点，\(p\ge5\) 为奇素数。前四节取第二情形 \(p\mid c\)，\(A,B\) 为 \(a,b\) 的一种排列。记 \(F=\mathbf Q(\xi),\ \xi=\zeta_p,\ \pi=\xi-1,\ \sigma_i\xi=\xi^i,\ e=p-1\)。采用算术 Frobenius 及以 \(\xi\) 为底的加法剩余符号 \(\Psi_I(u)=\log_\xi(u/I)_p\)。两项已证的整数输入是 \(h=v_p(c)\ge3\)，以及 \(A,B\in\mathbf Q_p^{\times p^2}\)。令 \(I_A^p=(c+\xi A)\)；每颗有理支撑素 \(\ell\mid B,\ \ell\nmid c+A\) 只出现一个标记 \(\xi=-c/A\bmod\mathfrak l\)，其重数是 \(v_\ell(B)\)。在这些素上 \(\ell\equiv1\bmod p^2\)。在线性支撑和 \(A\) 的全部素因子上有 \(\ell^{p-1}=1\bmod p^2\)。[整数及权一字符推导](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

## 1. 对一整个根理想消去实圆分单位

对每个实圆分单位 \(u\) 均有 \(\Psi_{I_A}(u)=0\)。本结论使用项目已有的 Thaine 湮灭定理；这里给出直接作用在 \(I_A\) 上的证明，因为在单个支撑素上的符号一般不能据此删掉。[原稿的挠群证明](CIRCULAR_UNIT_BLINDNESS_AND_FACTOR_ORTHOGONALITY.md) · [Thaine，定理 3](https://annals.math.princeton.edu/1988/128-1/p01)

置 \(\rho=\xi^{-2}(c+\xi A)/(c+\xi^{-1}A)\)。则 \((\rho)=(I_A/\bar I_A)^p\)，且 \(\rho=(1+(c/A)\xi^{-1})/(1+(c/A)\xi)\)。由于 \(h\ge3\)，在 \(F_\pi\) 有 \(\rho\in F_\pi^{\times p^2}\)：对数深度至少 \(h(p-1)+1\)，除以 \(p^2\) 后仍在指数收敛域。对偶数 \(2\le j\le p-3\)，取 \(t=1-j\bmod e\)，\(P\) 为群环中模 \(p\) 的 \(t\) 权投影的整数代表。若实类群 \(p\) 部在 \(j\) 权非零，Thaine 定理的逆否命题说明该权实圆分单位格在全单位格中有 \(p\) 指数因子。全单位的这个格秩一，故每个圆分单位的第 \(j\) 个模 \(p\) 分量都是全局 \(p\) 次幂。

若该类群分量为零，\(\rho^P\) 是全局 \(p\) 次幂。事实上其 Kummer 类权为 \(t\)，各理想赋值被 \(p\) 整除且在 \(\pi\) 可开根，因此相应的处处不分歧循环扩张若非平凡，就给出普通类群模 \(p\) 的 \(1-t=j\) 权非零商。偶部与实子域的类群按延拓及范数识别，因为相对次数为二。写 \(g^p=\rho^P\)，则 \((g)=(I_A/\bar I_A)^P\)，且在 \(\pi\) 有 \(g\in\mu_p F_\pi^{\times p}\)。给定代表第 \(j\) 分量的全局单位 \(u_j\)，在 \(\pi\) 有 \((u_j,\xi)_\pi=1\)：两项均为全局单位，其余各处的 Hilbert 符号为一，全局乘积公式适用。故 \(\Psi_{(g)}(u_j)=0\)。另一方面，Galois 协变给 \(\Psi_{\sigma_i I}(u_j)=i^{1-j}\Psi_I(u_j)\)，从而 \(\Psi_{(g)}(u_j)=2\Psi_{I_A}(u_j)\)。两种情形合并，遍历所有非平凡偶权即可；实单位没有模 \(p\) 的平凡权。另有 \(\Psi_{I_A}(\xi)=0\)，因为每颗支撑素均在第二圆分层分裂。

写 \(D_q(X)=1+X+\cdots+X^{q-1}\)。对任意素数 \(q\ne p,\ q\nmid N I_A\)，令
\[
 U_{p,q}=\prod_{d=1}^{p-1}D_q(\xi^{d-1})^{[d^{-1}]_p}.
\]
\(d=1\) 的因子为 \(q\)。其余各项等于 \((1-\xi^{q(d-1)})/(1-\xi^{d-1})\)，乘适当单位根即为实圆分单位。因此
\[
                 (U_{p,q}/I_A)_p=(q/I_A)_p .                         \tag{1}
\]
特别地，[上稿式 (7)](FERMAT_JACOBI_COMPARISON_AND_SMOOTH_DISK.md) 中的 \(U_p=U_{p,2}\) 已在任意非正则指数下降到底数 2。

## 2. 一个有理底数对应一个确定的外部乘法阶

定义整理想
\[
 M_{q,A}=(P),\quad
 P=\sum_{j=0}^{q-1}c^{q-1-j}(-\xi A)^j,\qquad
 N M_{q,A}=|\Phi_{pq}^{\rm h}(-c,A)|. 
\]
范数恒等式来自乘遍 \(\xi\) 的所有共轭：根 \(-c/A\) 正好是本原 \(p\) 次根与本原 \(q\) 次根的乘积，次数为 \((p-1)(q-1)\)，首系数为一。\(M_{q,A}\) 的支撑避开 \(p q a b c\)。在 \(p,A,c\) 的素上可直接由首项或末项判定（在 \(p\) 用 \(p\mid c\)）。在 \(q\) 处，模 \(q\) 后 \(P=(c+\xi A)^{q-1}\)，由 \(q\nmid NI_A\) 排除。其余支撑素 \(\lambda\) 上 \(-c/A\) 有阶 \(pq\)，所以 \(\lambda\equiv1\bmod pq\) 且 \(\lambda\nmid B\)。上方标记唯一，由 \(-c/A\) 的 \(p\) 部分确定 \(\xi\) 的像。记该素为 \(\mathfrak m_\lambda\)，其重数为 \(e_\lambda=v_\lambda(N M_{q,A})\)，置 \(\eta_\lambda=(-c/A)^p\bmod\lambda\)，它有阶 \(q\)。

**互反公式。**
\[
 \boxed{\quad(q/I_A)_p=
 \prod_{\lambda\mid N M_{q,A}}
       ((B/A)/\mathfrak m_\lambda)_p^{e_\lambda},\qquad
       (B/A)^p=\eta_\lambda-1\bmod\lambda.\quad}                    \tag{2}
\]
因 \(p\) 为奇数，\(q=2\) 时改变 \(B/A\) 的符号就是对 2 取指定根。若左端非平凡，右侧至少有一个 \(p\nmid e_\lambda\) 的外部素，且在该素上所给的根不能再开 \(p\) 次根。对固定 \(A\)，不同 \(q\) 得到的外部素支撑两两不交，因同一个剩余类的阶唯一。

证明。对 \(P\) 与有理数 \(x=B/A\) 用 Hilbert 乘积公式。在 \(\pi\) 处 \(x\) 是 \(p\) 次幂。其余处的温和符号给出 \((x/M_{q,A})_p\) 等于在 \(\ell\mid AB\) 的上方素对 \((P/\mathfrak l)_p\) 相乘，再取 \(v_\ell(x)\) 次幂。为核对惯性次数，固定 \(\mathfrak l\mid\ell,\ f=\operatorname{ord}_p(\ell)\)，置 \(E=\sum_d[d^{-1}]_p\sigma_d\)。在 \(\mathfrak l\) 不整除 \(p P\) 时有
\[
          (P^E/\mathfrak l)_p
              =\left(\prod_{\mathfrak l'\mid\ell}(P/\mathfrak l')_p\right)^f .
\]
在每个分解群陪集内，先把符号搬至 \(\mathfrak l\)，再取 \(d^{-1}\) 次幂，恰好重复同一值 \(f\) 次；\(f\) 在模 \(p\) 下可逆。

若 \(\ell\mid A\)，所有共轭约化为 \(c^{q-1}\)，而 \(E\) 的系数和被 \(p\) 整除。若 \(\ell\mid B,\ \ell\mid c+A\)，去掉有理因子后各共轭约化为 \(D_q(\xi^d)\)。\(D_q(\xi)\) 是实单位乘单位根，权一投影消去实部分，且 \(\ell^f=1\bmod p^2\) 杀去单位根的符号。若 \(\ell\mid B,\ \ell\nmid c+A\)，用 \(I_A\) 的标记 \(\xi=-c/A\) 即得 \(f=1\)，并有 \(\sigma_d P\equiv c^{q-1}D_q(\xi^{d-1})\)。保留重数后右端恰为 \((U_{p,q}/I_A)_p\)。用 (1) 和原费马方程即得 (2)。

**最低深度 \(h=3\)。** 此时每个 \(I_A\) 都有重数素于 \(p\) 的支撑素。这由[侧余因子第三位公式 (9)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)直接得到。故 \(q\mapsto(q/I_a)_p,(q/I_b)_p\) 是两个独立的有理 Dirichlet 字符：各标记素的符号在其剩余域上满射，两个整数导子的素支撑互素，用中国剩余定理即可独立指定。由等差数列的素数定理，比例 \((1-1/p)^2\) 的素数 \(q\) 使两符号同时非平凡；更精确地，每个指定值对密度 \(1/p^2\)。于是对这些 \(q\)，(2) 在两个取向均强迫实际低重数外部素。此处改变 \(q\) 也改变被分解的整数，不能从无限多个 \(q\) 推出单一整数有无限多个素因子。

**由原坐标选出四个底数。** 仍设 \(h=3\)，固定 \(A\)，写 \(m^p=B+c,\ W_B=|A/m|\)。存在两颗不同的有理素 \(q_1\mid m,\ q_2\mid W_B\)，各自同时满足
\[
 p\nmid v_{q_i}(A),\qquad v_p(q_i^{p-1}-1)=2,\qquad
 \Psi_{I_A}(q_i)=-\frac{q_i^{p-1}-1}{p^2}\ne0\bmod p .             \tag{2a}
\]
因此对每个 \(q_i\)，另一坐标 \(B\) 的非线性部分有一颗素 \(\ell_i\)，在其剩余域中 \(q_i\) 不能开 \(p\) 次根，且 \(p\nmid v_{\ell_i}(B)\)。同时 \(\Phi_{p q_i}^{\rm h}(-c,A)\) 含一颗实际素 \(\lambda_i>p q_i\)，其重数素于 \(p\)，而 \(B/A\) 在 \(\lambda_i\) 处不能开 \(p\) 次根。固定 \(A\) 的两颗 \(\lambda_i\) 必不同。对 \(A=a,b\) 各做一次，四个底数均不同。来自不同取向的外部素若重合，其减一须同时被 \(p\) 与对应的两个不同底数整除。

证明。\(m,W_B\) 的有理素支撑互素，因为在 \(p\) 外线性因子与非线性因子互素，\(p\nmid A\)。[侧余因子第三位公式](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)给 \(v_p(m^e-1)=v_p(W_B^e-1)=2\)。每个整除 \(A\) 的素均满足 \(q^e=1\bmod p^2\)。展开两个乘积模 \(p^3\)，在两个支撑上分别必须有一颗 \(q\) 使 \(v_q(A)(q^e-1)/p^2\ne0\bmod p\)。在 \(q\mid A\) 处 \(\rho\equiv\xi^{-2}\)，把下一节式 (3) 的证明中有理底数 2 换成 \(q\)，相位为 \(-2\)，即得 (2a)。\(q\) 与 \(I_A\) 的导子互素。式 (2a) 与 (2) 分别迫使所称的 \(\ell_i,\lambda_i\)。其中 \(q_2\equiv1\bmod p^2\)，故对应外部素已大于 \(2p^3\)。

## 3. 底数 2 的下一位，以及两个情形中的实际素

对任一对有序坐标 \(x,y\) 使得 \((x+\xi y)=I^p,\ p\nmid xy\) 或其中一项被 \(p\) 整除、另一项为单位，以下统一要求 \(p\nmid x+y\)，并取 \(I\) 与二互素。定义 \(r=y/(x+y)\bmod p\)，以及
\[
 b_2=(2^{p-1}-1)/p^2\bmod p\quad\text{当 }2^{p-1}=1\bmod p^2 .
\]
在本节的坐标根理想（第一情形所有非高理想、第二情形 \(I_A\)）上有
\[
 \Psi_I(2)=d\, b_2/2,\quad
 d=
 \begin{cases}
 2(1-r),&2\mid x,\\
 -2r,&2\mid y,\\
 1-2r,&2\nmid xy .
 \end{cases}                                                        \tag{3}
\]
证明。令 \(\rho=\xi^{-2r}(x+\xi y)/(x+\xi^{-1}y)\)，则 \(\rho\equiv1\bmod\pi^2\)。由[权一互反稿第 1、2 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)，可取权一投影 \(E_1\bmod p^2\) 的整数代表，并在 \(F\) 中取归一化的 \(T^p=\rho^{E_1},\ T\equiv1\bmod\pi^2\)，使有理循环字符 \(\chi\) 满足 \(\chi(2)=2\Psi_I(2)/e\)。在二上三种奇偶分支分别给 \(\sigma_i\rho\equiv\xi^{di}\)，故 \(T^p\equiv\xi^d\)。令 \(f=\operatorname{ord}_p(2)\)。因为 \(p^2\mid 2^f-1\)，现在无需选择剩余域中的根，就有 \(f\chi(2)=d(2^f-1)/p^2\bmod p\)。又 \(e/f\) 素于 \(p\)，按二项展开换为 \(b_2\) 即得 (3)，对 \(d=0\) 也成立。\(I\) 的支撑素完全分裂且不可能是 2。

在第二情形取 \(x=c,\ y=A,\ r=1\)。若 \(2\mid c\) 且 \(p^2\mid 2^{p-1}-1\)，两个 \(I_A\) 的符号均为一。若 \(2\nmid c\)，偶坐标属于 \(a,b\)，Furtwängler 迫使 \(p^2\mid 2^{p-1}-1\)。对偶 \(A\) 得 \(\Psi_{I_A}(2)=-b_2\)，对奇 \(A\) 得 \(-b_2/2\)。特别地，当 \(v_p(2^{p-1}-1)=2\) 且 \(c\) 为奇数，至少有四颗不同的有理素：

- \(I_a,I_b\) 的支撑中各有一颗重数素于 \(p\)、在其剩余域中 2 不能开 \(p\) 次根的素；
- \(M_{2,a},M_{2,b}\) 的支撑中各有一颗重数素于 \(p\)、在其剩余域中 2 能开 \(p\) 次根而指定根 \(-B/A\) 不能再开根的素。

前两支撑来自不同坐标，后两支撑避开 \(abc\)；若两后者相交，模公共素有 \(a^p=b^p=c^p\)，故该素为 3，与 \(\lambda\equiv1\bmod p\) 矛盾。

在第一情形，若 \(v_p(2^{p-1}-1)=2\)，设 \(x\) 为偶坐标。分别以两个奇坐标作 \(y\)，则 \(1-r=x/(x+y)\ne0\bmod p\)。式 (3) 强迫两个奇坐标各有一颗 \(\ell\equiv1\bmod p^2\) 的非线性支撑素，其实际重数素于 \(p\)，且 \(2\) 在 \(\mathbf F_\ell\) 中不能开 \(p\) 次根。这是对原坐标素分解的限制；它还未与已知第一情形条件给出矛盾。

## 4. 对其余指数从原整数确定符号，无需分解坐标

上面的下一位公式在 \(p^2\nmid2^{p-1}-1\) 时无定义；这时第二情形必有 \(2\mid c\)。下面的精确公式适用于全部第二情形。令 \(j_i=[i^{-1}]_p,\ 1\le i\le(p-1)/2,\ R=2\sum_i j_i\)，置
\[
 W=\prod_i(c+\xi^{j_i}A),\qquad D=\xi^{-R}W^2,\qquad N=NI_A .
\]
有唯一 \(Z\in\mathbb Z[\xi]\) 满足 \(Z^p=D,\ Z\equiv1\bmod\pi^2\)，每个复嵌入的 \(|Z|=N\)。且
\[
   Z\equiv(2/I_A)_p^{-4}\pmod {2\mathcal O_F}.                      \tag{4}
\]
证明。沿用[上稿第 1、2 节的 Jacobi 和标记](FERMAT_JACOBI_COMPARISON_AND_SMOOTH_DISK.md)。若 \(\psi\) 是 \(\mathfrak l\mid I_A\) 的剩余特征，在 \(J_1(\mathfrak l)=\sum_{t\ne0,1}\psi(t)\psi(1-t)\) 中用对合 \(t\leftrightarrow1-t\) 模二配对，唯一不动点 \(1/2\) 贡献 \(\psi(1/4)=(2/\mathfrak l)_p^{-2}\)。这在整个 \(\mathcal O_F/2\) 成立。乘上所有重数即得 \(J_1(I_A)\) 的约化。由理想分解、所有复嵌入的绝对值及模 \(\pi^2\) 相位，\(W/J_1(I_A)^p\) 为单位根，其平方为 \(\xi^R\)；又 \(J_1(I_A)^2\equiv1\bmod\pi^2\)。所以 \(Z=J_1(I_A)^2\)，由 \(\mu_p\) 在模 \(\pi^2\) 下注入可知唯一。此证也给出 (4)。

可以只用整数运算自 \(c,A,B\) 提取 (4)。设 \(m^p=c+A\)，则 \(N=|B/m|\)。取 \(p^s>2(p-1)N\)。因 \(D\equiv A^{p-1}\equiv1\bmod p^2\)，上述根 \(Z\equiv1\bmod p\)：对 \(Z\in1+\pi^2\mathcal O_{F_\pi}\) 取对数除以 \(p\) 即见。由 \(Z_1=1\) 起，在整基中逐系数取余，
\[
 Z_{n+1}=Z_n+p^n\left((D-Z_n^p)/p^{n+1}\bmod p\right).
\]
这给 \(Z\bmod p^s\)，因为 \(Z_n^{p-1}=1\bmod p\) 且二次以上校正均在模 \(p^{n+2}\) 下消失。每个整数迹 \(\operatorname{Tr}(\xi^{-t}Z)\) 绝对值至多 \((p-1)N\)，故由其模 \(p^s\) 中心代表精确恢复。在 \(t=0,\ldots,p-1\) 中恰有一个迹为偶数：若 \(Z\equiv\xi^j\bmod2\)，则该迹在 \(t=j\) 时为 \(p-1\bmod2\)，其余为 \(-1\bmod2\)。因此 \(\Psi_{I_A}(2)=-j/4\bmod p\)。这给具体输入的有限判定；对未知反例，还需证明所得 \(j\) 必须取某一特定值。

**局部数据为何留下此位。** 若 \(q_p(2)\ne0\)，任给正整数 \(H,L\)，取整数 \(u\equiv0\bmod p^{\max(2,H)},\ u\equiv1\bmod2^L\)。在 \(F\) 中取 \(g_j=1+u(\xi^j-1)\)。所有 \(g_j^p\) 同时满足 \(g_j^p\equiv1\bmod p^H\) 及 \(g_j^p\equiv1\bmod2^L\)，但
\[
              \Psi_{(g_j)}(2)=j\,q_p(2)\pmod p .                     \tag{5}
\]
在 \(p\) 处 \(g_j\) 为当地 \(p\) 次幂；在二上 \(g_j\equiv\xi^j\)，对 2 与 \(g_j\) 用 Hilbert 乘积公式，所有二进素相乘即得 \(j(e/f)(2^f-1)/p=j q_p(2)\)。所以在保持任意指定的这两处精度时，普通主理想的根可以给出全部 \(p\) 个值。要用高度或更多整数等式约束 (4)，必须用到 \(c+\xi A\) 的线性形状或它与另一坐标的关系。

**由实际线性因子得到的高度限制。** 若 \(2\mid c\)，写 \(d=v_2(c)\)，则在两个取向分别有
\[
               p^h\,2^d\le 2(p-1)\,NI_A .                            \tag{6}
\]
证明。令 \(t_p=(A^{p-1})^{1/p}\in1+p\mathbf Z_p\)。由 \(D/A^{p-1}\equiv1\bmod p^h\) 及归一化知 \(Z\equiv t_p\bmod p^{h-1}\)。在二处 \(D\equiv A^{p-1}\bmod2^d\)，取唯一有理二进单位 \(t_2\) 使 \(t_2^p=A^{p-1}\)（奇次幂在 \(\mathbf Z_2^\times\) 上可逆）。由 (4) 选 \(j\) 使 \(Z\equiv\xi^j\bmod2\)。\(Z\) 与 \(t_2\xi^j\) 的 \(p\) 次幂相等模 \(2^d\)，在每个二进剩余域的相同非零剩余类上 Hensel 唯一性给 \(Z\equiv t_2\xi^j\bmod2^d\)。

记 \(L_t=\operatorname{Tr}(\xi^{-t}Z)\)，则对 \(t,u\notin\{0,j\}\)，有 \(2^d p^h\mid L_t-L_u\)。二部由两相等的单位根迹给出；\(p\) 部多出的一位来自 \(\operatorname{Tr}((\xi^{-t}-\xi^{-u})\mathcal O_F)\subset p\mathbf Z\)，在整基上两迹之差总是 0 或 \(\pm p\)。若这些 \(L_t\) 全相等，由 \(pZ=\sum_{t=0}^{p-1}L_t\xi^t\) 得 \(Z=x+y\xi^j,\ x,y\in\mathbf Q\)。由于 \(Z\bar Z=N^2\)，在 \(j\ne0\) 时 \(\xi^j+\xi^{-j}\notin\mathbf Q\)，故 \(xy=0\)。当 \(j=0\) 时也直接只剩一个有理项。因此 \((Z)\) 是有理数生成的理想。但 \((Z)=I_A^{2\Theta_1}\) 在每个支撑素上只取一半共轭。确有支撑素，因为 \(N^p=\prod_{i=1}^{p-1}|c+\xi^iA|\ge (|c|/2)^{p-1}p>1\)（对实 \(A\)，每因子至少为 \(|c\sin(2\pi i/p)|\)）。矛盾。取一个非零迹差，用 \(|L_t-L_u|\le2(p-1)N\) 即得 (6)。这条不等式同时用了整数点的 \(p\) 进深度、二进深度和原坐标的复绝对值。

对其余小素底数也可作同一读数。设 \(2\le q<p\) 为素数，记
\[
 n_i=q-1-\lfloor qi/p\rfloor,\quad
 W_q=\prod_{i=1}^{p-1}(c+\xi^{j_i} A)^{n_i},\quad R_q=2\sum_i n_i j_i,\quad j_i=[i^{-1}]_p .
\]
则 \(Z_q^p=\xi^{-R_q}W_q^2\) 的模 \(\pi^2\) 为一的根是代数整数，所有复嵌入下 \(|Z_q|=N^{q-1}\)，且
\[
                      Z_q\equiv(q/I_A)_p^{-2q}\pmod q .              \tag{7}
\]
事实上，在每颗 \(\mathfrak l\mid I_A\) 的剩余域内，对 \(x_1+\cdots+x_q=1\) 的非零组求 \(\prod_s\psi(x_s)\) 之和。Gauss 和乘法公式将它写成 \(G(\psi)^q/G(\psi^q)=\prod_{k=1}^{q-1}J_k(\mathfrak l)\)。所以其在取向 \(i\) 上的赋值为 \(\#\{1\le k<q:i+[ki]_p<p\}=n_i\)（累加整数进位即得），绝对值为 \(\ell^{(q-1)/2}\)。循环置换 \(q\) 个坐标，模 \(q\) 只有全部等于 \(1/q\) 的组有贡献。由于 \(q<p\) 不可能整除 \(NI_A\)，这给剩余值 \((q/\mathfrak l)_p^{-q}\)。对所有重数相乘再平方，由 \(n_i+n_{p-i}=q-1\) 及同一单位根相位证明即得 (7)。迹模 \(q\) 在唯一 \(t=j\) 处等于 \(p-1\)，其余均为 \(-1\)，由此恢复 \(\Psi_{I_A}(q)=-j/(2q)\)。精确恢复迹所需的整数模数界相应改为 \(2(p-1)N^{q-1}\)。

若这样的 \(q\mid c\)，还得到 \(p^h q^{v_q(c)}\le2(p-1)N^{q-1}\)。式 (6) 的证明逐步适用：有理部分改为 \(A^{(p-1)(q-1)}\)，其在 \(q\) 处有剩余为一的有理 \(p\) 次根；在 \(p\) 处取主单位根。若所有相应迹差为零，便迫使 \((Z_q)\) 为有理理想，这与 \(n_1=q-1,\ n_{p-1}=0\) 矛盾。

## 5. 开平方后的高度界与偶坐标的奇数部分

记 \(m_0=(p-1)/2,\ S=\sum_{i=1}^{m_0}j_i,\ \epsilon=(A/p)\) 为 Legendre 符号。令 \(Y\) 为 \(J_1(I_A)\) 与其相反数中模 \(\pi^2\) 为一的那个。单位根相位及模 \(\pi\) 的有理符号唯一确定
\[
       Y^p=\epsilon\,\xi^{-S}W,\qquad Y^2=Z,\qquad Y\bar Y=N .
\]
事实上 \(W/J_1(I_A)^p\) 的平方为 \(\xi^{2S}\)，且 \(A^{m_0}\equiv\epsilon\bmod p\)。在二上 \(Y\equiv(2/I_A)_p^{-2}\)，在 \(p\) 处 \(Y\) 模 \(p^{h-1}\) 同余于有理主单位 \((\epsilon A^{m_0})^{1/p}\)。因而式 (6) 的证明可以直接使用 \(Y\)，每个迹的绝对值至多 \((p-1)\sqrt N\)。由此得
\[
       p^h 2^{v_2(c)}\le 2(p-1)\sqrt N\quad(2\mid c).                \tag{8}
\]
若 \(2\mid A\)，同理有 \(p^h 2^{v_2(A)}\le2(p-1)\sqrt N\)。此时 \(Y^p\equiv\epsilon\xi^{-S}c^{m_0}\bmod 2^{v_2(A)}\)，而 \(Y\bmod2\) 为 \(p\) 次单位根。取模二得 \(\xi^{-S}=1\)，因为 \(\mu_p\) 在模二约化下注入。故上述右端在所需精度是有理单位，同一迹差论证适用。

**当 \(2\mid B,\ p\ge7\) 时**，设 \(d=v_2(B)\)。此时得到更深的限制
\[
       p^h\,2^{p d}\le 2(p-1)\sqrt N,\qquad
       \frac{|B|}{2^d}\ \ge\
            \frac{p^{2h}2^{2pd}}{4(p-1)^2}.                          \tag{9}
\]
证明。\(c,A\) 都为奇数，且 \(c+A=m^p,\ |B|=|m|N\)，其中 \(N\) 为奇数，所以 \(v_2(c+A)=p d\)。置
\[
 H_0=\xi^{-S}\prod_{i=1}^{m_0}(\xi^{j_i}-1),\qquad
 G=\sum_{t=1}^{p-1}(t/p)\xi^t,\qquad p^*=(-1)^{m_0}p .
\]
有 \(H_0^2=p^*\xi^{-S}\)，来自 \(\prod(1-\xi^i)=p\) 及半数共轭间的逐项比。又 \(Y^p\equiv\epsilon A^{m_0}H_0\bmod2^{p d}\)；模二时左端为一，故 \(H_0\equiv1\bmod2\)，再平方得 \(\xi^{-S}=1\)。二次 Gauss 和满足 \(G^2=p^*\)：\(\bar G=(-1/p)G\)，且由非平凡乘法特征的 Gauss 和绝对值公式得 \(G\bar G=p\)。于是 \(H_0=\pm G\)，且 \(G\equiv1\bmod2\)。由于 \(G^p=(p^*)^{m_0}G\)，可在 \(\mathbf Z_2^\times\) 中给有理因子开唯一 \(p\) 次根，从而找到有理二进单位 \(u\) 及单个 \(j\bmod p\) 使
\[
                         Y\equiv uG\xi^j\bmod 2^{p d}.
\]
具体地先令 \(u^p=\pm\epsilon A^{m_0}/(p^*)^{m_0}\)，再由 \(Y\bmod2\) 确定 \(\xi^j\)，最后用奇次幂的 Hensel 唯一性。这一步在二上全部素理想使用同一 \(j\)。

令 \(L_t=\operatorname{Tr}(\xi^{-t}Y)\)，将 Legendre 符号在零延拓为零。则 \(L_t\equiv up((t-j)/p)\bmod2^{p d}\)；在 \(p\) 处，所有 \(t\ne0\) 的 \(L_t\) 模 \(p^h\) 相同。若 (9) 第一式失败，迹差的绝对值界迫使 \(L_t\) 在各集合 \(\{t\ne0,j:((t-j)/p)=\pm1\}\) 内分别恒定。由逆 Fourier 公式
\[
                 Y=x+\xi^j(y+zG),\qquad x,y,z\in\mathbf Q .
\]
理由是全部迹是常值行、平移的 Legendre 符号行及 \(t=0,j\) 两个点质量的线性组合。常值行对应 \(\sum\xi^t=0\)。若 \(j=0\)，这已使 \(Y\in\mathbf Q(G)\)。若 \(j\ne0\)，写 \(V=y+zG\)。当 \(xV\ne0\)，由 \(Y\bar Y=N\) 得 \(\xi^j\) 在 \(\mathbf Q(G)\) 上满足首项系数 \(xV\ne0\) 的二次方程，但其次数为 \((p-1)/2>2\)。余下两种可能都使 \((Y)\) 在 \(\operatorname{Gal}(F/\mathbf Q(G))\) 下不变。

事实上 \((Y)=I_A^{\Theta_1}\) 不具备这种不变性。在 \(I_A\) 的任一有理支撑上，入选的半数取向标签（至固定平移、求逆）为 \(1,\ldots,m_0\)。若在平方子群下不变，这个含 1 的半数集合必为平方子群。但前者的元素和为 \(m_0(m_0+1)/2=-1/8\bmod p\)，后者的元素和为零。故必有一对迹不同，证明第一式。因 \(N\mid |B|/2^d\)，第二式随即成立。

**第一情形的偶坐标也有二进高度界。** 令 \(B\) 是偶坐标，另外两个坐标记为 \(x,A\)，\(d=v_2(B),\ m^p=x+A,\ I^p=(x+\xi A)\)。则对所有 \(p\ge5\) 有
\[
      2^{pd}\le2(p-1)\sqrt{N I},\qquad
      |B|/2^d\ge 2^{2pd}/[4(p-1)^2].                                \tag{10}
\]
这里只使用二进迹差。取归一化的 \(Y=\pm J_1(I)\)；半数共轭乘积 \(W=\prod_i(x+\xi^{j_i}A)\) 与 \(Y^p\) 相差单位根，其平方相位为 \(\xi^{2rS}\)，其中 \(r=A/(x+A)\bmod p\)，由模 \(\pi^2\) 展开得到。第一情形给 \(2^{p-1}=1\bmod p^2\)，于是 \(S=0\bmod p\)：展开 \((2^p-2)/p\) 得 \(\sum_{k=1}^{p-1}(-1)^{k-1}/k=-S\bmod p\)。因此 \(Y^p=\pm W\)。仍有 \(x+A=0\bmod 2^{pd}\) 和 \(Y\equiv uG\xi^j\bmod2^{pd}\)。若 (10) 第一式失败，全部迹在 \(t-j\) 的二次特征相同的指标上恒等。此处无需删去 \(t=0\)，故逆变换直接得 \(Y\in\xi^j\mathbf Q(G)\)，其理想的不变性与半数取向矛盾。\(I\) 的范数大于一：若 \(\max(|x|,|A|)\ge3\)，可用式 (6) 证明中的正弦乘积下界；若两者均为 \(\pm1\)，原方程不可能给非零整数 \(B\)。最后 \(NI\mid |B|/2^d\)，即得第二式。

式 (8)–(10) 将局部比较转为对原整数大小的下界。一般坐标仍可有足够大的奇数部分，当前还缺少相反方向的上界或能重复使用的严格下降。

[圆分单位消去、外部乘法阶、Jacobi 和及整数迹复算](verify_fermat_circular_cancellation.py)
