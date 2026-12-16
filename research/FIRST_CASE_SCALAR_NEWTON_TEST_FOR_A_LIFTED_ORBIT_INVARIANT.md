# 六元轨道不变量的单整数幂和检验

取素数 \(p\ge5\)、\(t\in\mathbf F_p\setminus\{0,1\}\)，以 \([u]\) 记 Teichmüller 提升，约定 \([0]=0\)。在原第一情形可取负坐标比 \(t\)。写
\[
 v=t(1-t),\qquad j_0=(1-v)^3/v^2,\qquad j\in\mathbf Z,\quad j\equiv j_0\bmod p .
\]
对 \(T\ge1,\ N=p^{T-1}\)，以下第一个标量恰好判定原线性和至 \(T\) 位。再加一个标量即可在指定的较低或相同精度判定第二个和。两项都允许取 \(j\) 的任意整数提升。

原稿已将**同时**的两个和化为 \(U^3-[j_0](U+1)\mid U^{p-1}-1\) 的三次余式，所用系数为指定精度的 Teichmüller 提升。此前也曾在三坐标的和为零时将对称齐次式按权 \(2a+3b\) 压缩。本稿给出单独线性和的整数值、任取不变量提升的证明，以及分开保留两个原精度的递推。[既有三次余式与原精度，§§1–3](FERMAT_THE_THIRD_DIGIT_OF_THE_TWO_ORIGINAL_POWER_SUMS.md) · [对称齐次式的次数压缩](FERMAT_ONE_DEEP_CLASS_AND_HIGH_CUP_DETERMINANTS.md)

## 1. 只需一个整数的线性检验【本稿推导】

在 \(\mathbf Z[J]\) 中定义
\[
 A_0=3,\quad A_1=0,\quad A_2=2J,\qquad
 A_{n+3}=J(A_{n+1}-A_n).
\]
对于以上所有 \(t,j,T\) 均有
\[
 \boxed{\quad [t]+[1-t]\equiv1\bmod p^T
              \quad\Longleftrightarrow\quad p^T\mid A_N(j).\quad}       \tag{1}
\]
因此对固定有理不变量 \(j=-1,1,2\) 可直接用所列有符号整数，不必求出哪一颗 \(p\) 上素对应哪一个坐标比。任意轨道亦可取 \(0\le j<p\) 的代表。此处已经预设实际 \(t\) 的存在，单独的整数整除并不检验给定 \(j\) 是否有 \(\mathbf F_p\) 原像。

**证明。** 先设 \(j_0\ne0\)，任选 \(z\in\mathbf Z_p,\ z\equiv t\bmod p\)。取
\[
 V=z(1-z),\qquad J=(1-V)^3/V^2,\qquad \lambda=(1-V)/V .
\]
三者均为单位。三数 \((r_1,r_2,r_3)=\lambda(z,1-z,-1)\) 的两两积之和为 \(-J\)，乘积为 \(-J\)，故为 \(U^3-JU+J\) 的全部根。Newton 和给 \(A_N(J)=\sum_i r_i^N\)。\(N\) 为奇数，因而
\[
        A_N(J)=\lambda^N(z^N+(1-z)^N-1).                              \tag{2}
\]
对任何单位 \(w\in\mathbf Z_p^\times\)，从 \(w/[w\bmod p]\in1+p\mathbf Z_p\) 及升指数得 \(w^N\equiv[w\bmod p]\bmod p^T\)。这里 \(N\equiv1\bmod p-1\)。于是 (2) 给 (1) 在这个 \(J\) 上的等价。

还需证明可以把 \(J\) 换为 \(j\)。一般地，若 \(H,H'\in1+u\mathbf Z_p[[u]]\)，且全部系数模 \(p\) 相等，则
\[
              -N[u^N]\log(H'/H)\in p^T\mathbf Z_p .                   \tag{3}
\]
将 \(H'/H=1+pE,\ E\in u\mathbf Z_p[[u]]\) 代入形式对数即可，因为每个 \(p^k/k\) 都在 \(p\mathbf Z_p\)，取系数只涉及有限项。现在 \(\prod_i(1-r_i u)=1-Ju^2+Ju^3\)，其负对数的 \(u^N\) 系数乘 \(N\) 即为 \(A_N(J)\)。代入 (3) 证得 \(A_N(j)\equiv A_N(J)\bmod p^T\)。证明容许不同 \(r_i\) 的剩余相同。若 \(j_0=0\)，则 \(t^2-t+1=0\bmod p\)，故 \(t\) 为本原六次根。其 Teichmüller 提升满足 \([t]+[t]^{-1}=1\)，而 \(1-t=t^{-1}\bmod p\)。同时 (3) 给 \(A_N(j)\equiv A_N(0)=0\bmod p^T\)。这也证明 (1) 的该分支。

## 2. 显式 Newton 多项式与三次环中的 Lucas 和【本稿推导】

设 \(N\ge3\) 奇。取 \(a_0\in\{0,1,2\},\ 2a_0\equiv N\bmod3\)，\(B=(N-2a_0)/3\)。则 \(B\ge1\) 为奇数。置
\[
 C_N(J)=\sum_{k=0}^{(B-1)/2}
       \frac{N}{a+b}\binom{a+b}{a} J^k,\qquad
                a=a_0+3k,\quad b=B-2k .                              \tag{4}
\]
其各项系数均为正整数，且
\[
                   A_N(J)=-J^{a_0+B}C_N(J).                           \tag{5}
\]
事实上 (4) 正好遍历 \(2a+3b=N,\ a,b\ge0\) 的全部解，\(b\) 为奇数，故 \(b\ge1\)，末项恰 \(b=1\)。由 \(-N[u^N]\log(1-Ju^2+Ju^3)\) 展开，得到每项 \((-1)^b N\binom{a+b}{a}J^{a+b}/(a+b)\)。其正系数等于 \(2\binom{a+b-1}{b}+3\binom{a+b-1}{a}\)，上标小于下标时取零，故 \(a=0\) 的端项也成立。由于 \(a+b=a_0+B+k\)，得到 (5)。当 \(N=1\) 单独取 \(A_1=C_1=0\)，对应 \(T=1\) 的模 \(p\) 恒等式。

令 \(L_0(1,V)=2,\ L_1(1,V)=1,\ L_{n+2}(1,V)=L_{n+1}(1,V)-V L_n(1,V)\)。在
\[
  \mathbf Z[J,V]\big/\big(V^3+(J-3)V^2+3V-1\big)
\]
中还有精确恒等式
\[
       L_N(1,V)-1=-(1-V)^{a_0}V^B C_N(J)\qquad(N\ge3\ {\rm 奇}).     \tag{6}
\]
取二次方程 \(z^2-z+V=0\) 的两根 \(z,1-z\)，对 \(z,1-z,-1\) 直接展开同一个对数，此时二、三次系数分别给 \(1-V,-V\)。再用 \((1-V)^3=JV^2\) 即得 (6)，全程无需除以 \(1-V\)。\(V\) 在商环中可逆，因其满足常数项为 \(-1\) 的首一式。若 \(p\nmid j\)，专化 \(J=j\) 后 \(1-V\) 在模 \(p^T\) 的商环中也可逆。因此 (1) 与 \(L_N(1,V)\equiv1\) 在这个三次环内完全等价，且均等价于 \(p^T\mid C_N(j)\)。在 \(T=2\)、\(N=p\) 时，(4) 中 \(a+b<p\)，故每个系数被 \(p\) 整除；此时可先除以 \(p\) 再作模 \(p\) 检验。

## 3. 以第二个整数保留原二次和【本稿推导】

定义
\[
 M_0=3,\quad M_1=-J,\quad M_2=J^2,\qquad
 M_{n+3}=-J M_{n+2}+J^2M_n .
\]
对 \(1\le R\le T,\ N_T=p^{T-1},\ N_R=p^{R-1}\)，有
\[
 \begin{split}
 &[t]+[1-t]\equiv1\bmod p^T,\qquad
        1-[t]+[t]^2\equiv[1-t+t^2]\bmod p^R\\
 &\hspace{10mm}\Longleftrightarrow\
 A_{N_T}(j)\equiv0\bmod p^T,\qquad
 M_{N_R}(j)+j^{N_R}\equiv0\bmod p^R .                               \tag{7}
 \end{split}
\]
用原坐标精度时可取 \(T=\max(5,2D+2),\ R=D+2\)，\(D\) 与原稿一样满足非零相位重数的整除假设。旧稿以正坐标比 \(u=-t\) 记作 \(1+[u]+[u]^2\)。上述递推可用伴随矩阵的二进位幂计算，模数始终为相应的 \(p^T,p^R\)。[原始线性、二次和的精度及假设，式 (1a)–(1d)](FERMAT_THE_THIRD_DIGIT_OF_THE_TWO_ORIGINAL_POWER_SUMS.md)

为证 (7)，仍用 §1 的 \(r_i\)。其两两乘积为 \(Z^3+JZ^2-J^2\) 的三根，故 \(M_n(J)\) 为这三根的 \(n\) 次幂和。因 \(r_1r_2r_3=-J\)，对奇数 \(n\) 有 \(M_n(J)=-J^n\sum_i r_i^{-n}\)。设 \(U=[t], W=[1-t], D_0=[1-t(1-t)]\)，先设 \(j_0\ne0\)，则对 \(n=N_R\)
\[
           \sum_i r_i^{-n}\equiv (U+W-UW)/D_0\bmod p^R .
\]
这是因为 \(\lambda^n\equiv D_0/(UW)\)。式 (1) 的线性条件已给 \(U+W\equiv1\bmod p^R\)。故 \(M_n(J)+J^n\) 消失等价于 \(1-UW\equiv D_0\)，即 \(1-U+U^2\equiv[1-t+t^2]\bmod p^R\)。现在对 \(1+Ju-J^2u^3\) 用 (3)（取 \(n=N_R\)）；单位 \(J,j\) 的 \(n\) 次幂模 \(p^R\) 亦相同，故 \(J\) 可以换成任一整数提升 \(j\)。若 \(j_0=0\)，六次根关系使二次式在两边都是零。\(M_n(j)\equiv M_n(0)=0\bmod p^R\)，而 \(j^n\) 亦被 \(p^R\) 整除，因为 \(p^{R-1}\ge R\)。

因此 (1) 与 (7) 分别保留了一项和两项原坐标必要条件。即使某个固定轨道通过这两项，它仍须满足该轨道的完整矩阵条件。下方复算分别比较逐剩余 Teichmüller 和、两条整数递推及 (4) 的正整数系数。[整数复算](verify_first_case_scalar_newton_invariant.py)
