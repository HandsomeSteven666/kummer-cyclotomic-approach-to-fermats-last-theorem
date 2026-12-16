# 线性尖点根与三组原相位的相容性

权重 \(j=p-2\) 的三个原主元，在每组原支撑上有一个精确的单位根关系。它来自费马曲线上显式高斯二项式根的首项。在浅素上，三种关系分别约束两条异组奇主元的二阶相位。将同一个根在本组支撑按原余因子归一，还能把 \(m,v,n\) 的实际剩余与相应奇主元直接联系。

## 1. 原主元与线性尖点根

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(v_p(c)\ge4\)。记 \(K=\mathbb Q(\zeta)\)、\(e=p-1\)、\(d=e/2\)、\(\lambda_t=1-\zeta^t\)。沿用 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)，以及 \(-b=mW_a,\ -a=vW_b,\ -c=nR\)。底域三个根理想 \(\mathfrak A_a=J_a,\mathfrak A_b=J_b,\mathfrak A_c=I_c\) 的主因子分别是 \(a+\zeta c,\ b+\zeta c,\ (a+\zeta b)/\lambda_1\)，其范数 \(P_a,P_b,P_c\) 分别为 \(W_a,W_b,R\)。每个有理素只有一个原指定标签，原重数记 \(w_\ell=v_\ell(P_X)\)。各 \(P_X\equiv1\bmod p^3\)，各原素 \(\ell\equiv1\bmod p^2\)。[原整数分解与范数深度](SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md#1-原整数关系与三个局部-p2-次幂)

在 \(K^\times\otimes\mathbb Z_p\) 取 \(j=p-2\)，其投影系数 \(d_t=\omega(t)^{-j}=\omega(t)\)。\(T_{xz}\) 指 \(x+\zeta z\) 的 \(e e_j\) 投影的唯一 \(p\) 次根，其中 \((x,y,z)\) 是 \((a,b,c)\) 的任一置换。中央对除以 \(\lambda_1\) 的规范与这个投影相同，因为 \((\lambda_1/\overline{\lambda_1})^{e e_j}=(-\zeta)^{e e_j}=1\)，而 \(j\) 为奇数。不分歧类的开根由 \(B_2=1/6\) 和 Herbrand 的必要方向保证。记 \(T_a=T_{ac},\,T_b=T_{bc},\,T_c=T_{ab}\)。反向 \(T_{zx}=T_{xz}^{-1}\)，因为 \(z+\zeta^t x=\zeta^t(x+\zeta^{-t}z)\)、\(d_{p-t}=-d_t\)，且 \(\sum_t t d_t\equiv0\bmod p\)。所有这些等式均在 \(p\) 进张量中解释，单位剩余使用其 \(p\) 部分。[指定 \(2,p-2\) 权重开根](SECOND_CASE_GAUSS_TRANSPOSE_AT_SHALLOW_PRIMES.md#1-规范主元与逐素转置公式)

定义
\[
 \begin{split}
 f(u)&=\prod_{t=1}^e(1-\zeta^t u)^t,\qquad
 L=(-1)^{dp-d(d+1)/2}\prod_{t=1}^d\lambda_t,\\
 b_p(u,v)&=\sum_{k=0}^e(-1)^k\zeta^{-k(k+1)/2}
                         u^k\prod_{t=1}^{e-k}(v-\zeta^t).
 \end{split}
\]
在 \(u^p+v^p=1\) 上有 \(((L/p)b_p)^p=f(u)f(v)\)。此为旧高斯二项式根的精确恒等式，其证明比较两个坐标轴上的尖点阶数及 \((0,1)\) 的值。这里使用这个显式根的首项，而无需尖点子群的完整分类。将它齐次化，令
\[
         \mathcal B(x,y,z)=z^e b_p(-x/z,-y/z)\in O_K[x,y,z].
\]
再记
\[
    C_{xz}=\prod_{t=1}^e(x+\zeta^t z)=\frac{-y^p}{x+z},
    \qquad q_t=(t-\omega(t))/p,\qquad
    U_{xz}=\prod_{t=1}^e(x+\zeta^t z)^{q_t}.
\]
\(q_1=0,\ \sum_tq_t=d\)。把 \(t\) 换成 \(p-t\)，用 \(\sum t^2=0\bmod p\)，有 \(f(-x/z)=z^{-pd} C_{xz}^p/\prod_t(x+\zeta^t z)^t\)。\(y\) 一项相同。将两项代入显式根恒等式，并取一次 \(p\) 根，在 \(K^\times\otimes\mathbb Z_p\) 得
\[
 T_{xz}T_{yz}
    =\eta\,\frac{C_{xz} C_{yz}}{(L/p)\mathcal B(x,y,z)\,U_{xz}U_{yz}},
              \qquad \eta\in\mu_p .                               \tag{1}
\]
其中 \(\eta\) 是一个全局单位根。它可由原标签上的共轭律确定。[高斯二项式根的证明](SYMMETRIC_HEISENBERG_QUOTIENT.md#1-一个显式对称多项式给出交换坐标的根)

## 2. 在异组原素上锁定两条相位

在任一 \(p\) 外素上设 \(z=0,\ x=-\zeta^r y\) 于剩余域，且 \(x,y\) 为单位。两个 \(C\) 的积约化为 \((xy)^e\)，两个 \(U\) 的积约化为 \((xy)^d\)。多项式在此的值是 \(y^e S_r\)，其中
\[
      S_r=\sum_{k=0}^{p-1}\zeta^{rk-k(k+1)/2}
          =\zeta^{r(r-1)/2}S_0 .
\]
求和中将 \(k\) 平移 \(r\) 即得最后一式。\(S_0\overline S_0=p\)，可按两个下标之差分组求和，所以 \(S_0\) 在 \(p\) 外为单位。齐次根恒等式在 \((-1,1,0)\) 给 \((L S_0/p)^p=(-1)^d\)。由 (1) 得
\[
        T_{xz}T_{yz}\equiv \zeta^{u-r^2/2},
               \qquad \zeta^u=\eta\,(-1)^d p/(L S_0).             \tag{2}
\]
右式中的 \(u\) 只取决于全局的 \(\eta\)。把原素移到其 \(\sigma_t\) 共轭，标签指数 \(r\) 变为 \(tr\)。左边纯权重 \(j=p-2\)，所以在新的 \(\zeta\) 坐标中相位乘以 \(t^{1-j}=t^2\)。与 (2) 比较得 \(u=t^2 u\) 对所有 \(t\)。由于 \(p\ge5\)，有 \(u=0\)。此处只需一个共轭轨道，其中的 \(z=0\) 素可取在 \(z\) 的原非高支撑。三组原非高范数都大于一：两侧的商 \((D^p+c^p)/(D+c)\) 由 \(|c|\ge p^4\) 得该结论，中央可由 \(\max(|a|,|b|)\ge |a+b|/2\ge p^{pv_p(c)-1}/2\) 及 \((a^p+b^p)/(a+b)\ge \max(|a|,|b|)^{p-1}/2\) 得出。

在三个指定标签上取 \(r=1\) 并使用反向规则，得到
\[
  \boxed{\qquad
 \begin{array}{c|c}
  \text{原支撑} & \text{两条异组主元的关系}\\ \hline
  I_c & T_a T_b\equiv\zeta^{-1/2}\\
  J_a & T_c/T_b\equiv\zeta^{-1/2}\\
  J_b & T_c T_a\equiv\zeta^{1/2}
 \end{array}
 \qquad}                                                         \tag{3}
\]
比如 \(J_a\) 上令 \((x,y,z)=(a,c,b)\)，原 \(a+\zeta c=0\)，两条异组主元是 \(T_{ab}=T_c\) 和 \(T_{cb}=T_b^{-1}\)。

## 3. 任意浅素配置的联合二阶行

将原理想分成 \(\mathfrak A_X=\mathfrak Q_X\mathfrak C_X^p\)，\(P_X=E_X Z_X^p\)，其中 \(\mathfrak Q_X\) 保留原有效素及重数，\(p\mid w_\ell\) 的素由 \(\mathfrak C_X\) 按 \(w_\ell/p\) 承载。记 \(T_X=A_X S_X^p\)，\(A_X=A_{X,j}\) 是有效奇规范主元的乘积。令
\[
 D_{X,Y}=\sum_{\nu\mid E_Y}w_\nu[A_X]_{2,\mathfrak q_\nu}\quad(X\ne Y),
\]
二阶坐标用任何相容的 \(\xi_2^p=\zeta\)。因 \(T_X^p\equiv1\) 在异组原素，\([A_X]_1=0\) 逐素成立。故 \(D_{X,Y}/p\) 与 \(\xi_2\) 换支无关，且可用底域 Jacobi 和求出。

\(\sum_{\nu\mid E_Y} w_\nu(\nu-1)/p^2=0\bmod p\) 由 \(E_Y\equiv1\bmod p^3\) 得出，所以 (3) 的三个二阶加权值都为零。在侧目标，\(D_{X,Y}\) 本身就是相应 \(T_X\) 的二阶加权值，因为 \(S_X\) 的普通加权和由互补偶主元的互反消去。于是有
\[
   \boxed{D_{c,a}-D_{b,a}=0,\qquad D_{c,b}+D_{a,b}=0\pmod{p^2}.}    \tag{4}
\]
两式都允许三组同时含浅有效素。对每项，反向偶行又消去源重数的高一位，因此只需源、目标的有效重数模 \(p\)。[异组二阶读取及对重数的精度](SECOND_CASE_GAUSS_TRANSPOSE_AT_SHALLOW_PRIMES.md#5-浅侧奇主元的第二位只需一层重数)

中央目标的互补偶主元不逐素平凡。记 \(V_2=\lambda_1^{e e_2}\)，在侧原素上 \(T_{c,2}^p=V_2^{-1}\)。对 \(S_X\) 与有效偶 \(A_{c,2}\) 用同一互反，得
\[
 \sum_{\nu\mid E_c}w_\nu[T_X]_{2,\mathfrak q_\nu}
    =D_{X,c}-p\,\Psi_{\mathfrak C_X}(V_2^{1/p})\quad(X=a,b).
\]
这里 \(\Psi_{\mathfrak B}\) 是指定素的普通加权符号，\(V_2^{1/p}\) 按每颗素的实际剩余根读，其 \(\mu_p\) 歧义已是普通剩余。两侧相加用 (3)，得到
\[
  \boxed{\quad
   \Psi_{\mathfrak C_a}(V_2^{1/p})+\Psi_{\mathfrak C_b}(V_2^{1/p})
                     =(D_{a,c}+D_{b,c})/p\pmod p .
   \quad}                                                        \tag{5}
\]
所以中央即使全含浅有效素，也能算出两侧非有效部分的这一个和。上一轮深中央假设下的两个单独读取，在浅中央时可用这个和替代。结合固定圆分单位的 \(F_{V_2}(J_X)\equiv0\bmod p^3\)，还得其第二圆分层修正的联合值
\[
 \Psi_{\widetilde{\mathfrak C_a}}(Q_{V_2})
       +\Psi_{\widetilde{\mathfrak C_b}}(Q_{V_2})
 =-\frac{F_{V_2}(\mathfrak Q_a)+F_{V_2}(\mathfrak Q_b)}{p^2}
                          -\frac{D_{a,c}+D_{b,c}}p \pmod p .
                                                                  \tag{6}
\]
这里 \(V_2 Q_{V_2}^{p}\) 是其二阶圆分根式，\(F_{V_2}(\mathfrak Q_X)\) 被 \(p^2\) 整除。由于 \(V_2\) 在原侧支撑逐素为普通剩余，每颗素上的 \(Q_{V_2}\) 普通读值与上方一次分支选择无关。若 (5) 非零，则至少一侧有一颗原重数恰被一层 \(p\) 整除的非有效素，其 \(V_2\) 只能开一次剩余根。中央方向的 \(D_{X,c}\) 一般需输入源重数模 \(p^2\)。由转置式，给源重数 \(w_\mu\) 增加 \(p u_\mu\)，对 \(D_{X,c}/p\) 产生的改变量恰为 \(-u_\mu[V_2^{1/p}]_{1,\mathfrak q_\mu}\)。[固定圆分塔与分开的深中央读法](SECOND_CASE_EFFECTIVE_CROSS_GAUSS_RECIPROCITY.md#4-侧组的固定圆分塔条件)

同一个固定塔还给出联合 Artin 值的精确首位。写 \(h=v_p(c)\)，在 \(p\) 处置 \(\nu_j=e_j\zeta\)，这里取加法投影。展开 \(\zeta^t=(1-\lambda_1)^t\) 表明 \(\nu_j\) 的首深度为 \(j\)，首系数模 \(p\) 为 \((-1)^j/j!\)。同权重元素相除为有理局部数，故它生成该权重的局部对数格。记 \(\gamma=F_{V_2}(\operatorname{rec}_\lambda\exp\nu_j)\)。用 \(\lambda_t/(t\lambda_1)\) 展开对数，二次系数为 \((t-1)(t-5)/24\)。作用 \(e e_2\) 后 \(\log V_2\) 的 \(\lambda_1^2\) 系数模 \(p\) 为 \(e/24\)，可见 \(V_2\) 在局部不是 \(p\) 次幂。局部 Hilbert 非退化性及权重配对表明 \(\gamma\) 是 \(p\) 单位。

若 \(\mathcal L_j(u)=\sum_{k\ge1,\,p\nmid k}(-1)^{k+1}\omega(k)^j u^k/k\)，对 \(J_D^p=(D+\zeta c)\) 用整体互反与 \(e_j\log\)，在 \(\mathbb Z_p\) 中有 \(F_{V_2}(J_D)=-\gamma\mathcal L_j(c/D)/p\)。两侧相加，一次项含 \(c(a+b)/(ab)\)，其深度大于 \(2h\)。二次项除以 \(p\) 后给
\[
    \frac{F_{V_2}(J_aJ_b)}{p^{2h-1}}
            \equiv \gamma\,2^{\,j}\frac{(c/p^h)^2}{a^2}
                                                   \not\equiv0\pmod p .
\]
这确定了 (6) 所用的同一联合塔值的精确深度。在深度四，联合值在模 \(p^8\) 首次检测到，逐侧只需保留到模 \(p^4\) 才见首位。[固定范数列](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#4-任意深度的反共轭分量) [局部 Hilbert 符号](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 4. 归一到本组支撑后出现实际整数根

令 \(S_0\) 同第 2 节，并记固定 \(p\) 单位
\[
    \Omega_p=S_0\,\zeta^{-d-\sum_t t q_t}
                            \prod_{t=2}^e\lambda_{t-1}^{-q_t}.
 \tag{7}
\]
这次在 \(x=0,\ y=-\zeta z\) 的原标签取值，即自组根理想来自 \(y+\zeta z\)。设 \(P\) 为这一组的范数，\(M=-x/P\) 是实际整数根，\(\delta=1\) 若自组为 \(a,b\) 对，其他为零，故 \(C_{yz}=p^\delta P^p\)。此处 \(z,y\) 为单位。用另一坐标 \(u=-x/z\) 作局部参数，\(v=-y/z=\zeta+O(u^p)\) 由 \(v^p=1-u^p\) 及简单根得到。在 \(b_p\) 中每项 \(k<e\) 含 \(v-\zeta\)，最后一项为 \(u^e\)。所以 \(\mathcal B/x^e\equiv1\)。由于 \(q_1=0\)，两 \(U\) 在该处是单位，分别约化为
\[
        U_{xz}=\zeta^{\sum t q_t} z^d,\qquad
        U_{yz}=(-\zeta z)^d \prod_{t=2}^e\lambda_{t-1}^{q_t}.
\]
第 2 节给 \(\eta=(-1)^d L S_0/p\)。再用 \(C_{xz}\equiv z^e\) 与 \(x^e P=M^e P^p\)，由 (1) 得
\[
         \frac{T_{xz}T_{yz}}P\equiv p^\delta\Omega_p M^{-e}.
\]
在三个原指定组上即为
\[
  \boxed{\qquad
    \frac{T_aT_b}{W_a}\equiv\Omega_p m^{-e},\qquad
    \frac{T_aT_b}{W_b}\equiv\Omega_p v^{-e},\qquad
    \frac{T_c/T_b}{R}\equiv p\Omega_p n^{-e}.
  \qquad}                                                        \tag{8}
\]
最后一式使用 \((x,y,z)=(c,a,b)\)。各整数根都以其实际剩余出现。式 (8) 保留原赋值的正整数重数，且从首项只消去完全匹配的 \(P^p\)。

特别地在侧组 \(D=a,b\)，令 \(F\) 为另一侧、\(M_D=m\) 或 \(v\)。定义
\[
 H'_D=\Psi_{\mathfrak Q_D}(S_D/Z_D)
              =\Psi_{\mathfrak C_D}(A_{D,2}/A_{D,1}).
\]
最后两项分别是有效偶权重二和权重一主元。等号用 \(A_{D,2},S_D\) 的互补互反，以及 p 局部可开根的 \(A_{D,1}\) 对 \(Z_D\) 的互反。把 (8) 乘有效重数求和，得到实际整数根的二阶读值
\[
   e\sum_{\nu\mid E_D} w_\nu[M_D]_{2,\mathfrak q_\nu}
       =\sum_{\nu\mid E_D} w_\nu[\Omega_p E_D/A_D]_{2,\mathfrak q_\nu}
          -D_{F,D}-p H'_D\pmod{p^2}.                              \tag{9}
\]
它把 \(M_D\) 的末位接到奇主元和一个指定的非有效普通符号上。右边的首项逐素计算时先将 \(E_D/A_D\) 的赋值去净，\(q_t\bmod p^2\) 只需 \(\omega(t)\bmod p^3\)。

同样的逐素转置还给 \(H'_D\) 一个直接复算入口。对 \(\mu\mid Z_D\) 用 \(\mathfrak q_\mu\) 的原标签构造普通奇矩阵 \(G_j(\mu,\nu)\)，则
\[
 H'_D=\sum_{\substack{\mu\mid Z_D\\ v_p(w_\mu)=1}}\frac{w_\mu}{p}
           \sum_{\nu\mid E_D}w_\nu
                        \bigl(G_j(\mu,\nu)-G_1(\nu,\mu)\bigr)
                              \quad\bmod p .
\]
这是 \(A_{D,2}\) 的逐素转置减去 \(A_{D,1}\) 的正向普通值。只有原重数恰含一层 \(p\) 的非有效素进入这一式。于是 (9) 所需的是有效数据的二阶剩余，以及这批非有效素的普通符号与除 \(p\) 后的一层重数。[逐素转置公式](SECOND_CASE_GAUSS_TRANSPOSE_AT_SHALLOW_PRIMES.md#1-规范主元与逐素转置公式)

中央方向令 \(H'_c=\Psi_{\mathfrak C_c}(A_{c,2}/A_{c,1})\)。同样的余项互反给 \(\Psi_{\mathfrak Q_c}(S_c/Z_c)=H'_c\)。用 (8) 的中央式，以及中央目标的异组行，得
\[
 e\sum_{\nu\mid E_c}w_\nu[n]_{2,\mathfrak q_\nu}
   =\sum_{\nu\mid E_c}w_\nu[p\Omega_p E_c/A_c]_{2,\mathfrak q_\nu}
      +D_{b,c}-p\bigl(H'_c+\Psi_{\mathfrak C_b}(V_2^{1/p})\bigr)
                                                   \pmod{p^2}.
\]
中央一般应保留等式的完整二阶值。这里的 \(\Psi_{\mathfrak C_b}(V_2^{1/p})\) 单侧未知值与另一侧的和已由 (5) 确定。

## 5. 核验及余下缺口

程序核对 600 项异组尖点相位及 64 项同组整数根归一化，包含中央额外的 \(p\) 因子。联合塔首位另用 144 组 \(p\) 进输入复算。取 \(p=5\)，侧 \(a\) 的有效素恰为 \(15901,38851\)，中央、另一侧各只有一颗有效素，分别为 \(1080251,47251\)。在有理原根给出的第一标签下，两个源向侧 \(a\) 的普通符号均为零，二阶符号除以 \(5\) 后分别为 \((0,1),(0,0)\)。改变底域标签时，此处已除以 \(p\) 的符号只乘一个非零系数，这由源的权重 \(j\) 及目标的剩余单位根坐标给出。程序另核对了全部 64 项标签变化。因此 \(D_{c,a}/p\) 对所有有效重数都是非零，而 \(D_{b,a}/p=0\)，(4) 排除了这组有效素，允许任意非有效支撑。[复算程序](verify_linear_cusp_phase_coupling.py)

式 (4) 已将两条奇主元的实际浅相位联合消去。式 (8)–(9) 接到了 \(m,v,n\) 的实际整数剩余。一般浅组还需要控制 \(H'_D\) 及 \(-n/M_F\)、\(-m/v\) 的加权选支，或由原全局商方程排除允许的有效、非有效配置。完整证明待完成。

后续式 (11) 已用固定圆分单位读取 \(H'_D\)。同稿的式 (9)–(10) 合并线性与二次尖点的真实首项，消去三组二阶式中的实际整数根。余下待证的是少数非有效普通根符号同原全局商等式的相容性。[二次尖点首项与固定单位修正](SECOND_CASE_QUADRATIC_CUSP_FIXED_CORRECTION.md)
