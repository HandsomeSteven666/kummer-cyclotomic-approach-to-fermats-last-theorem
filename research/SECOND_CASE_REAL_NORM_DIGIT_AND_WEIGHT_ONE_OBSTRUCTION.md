# 三组真实根的圆分读值与权重一缺口

在第二情形，二次尖点函数将两侧的 \(-n/M_D\) 与中央的 \(n^2/(mv)\) 归一到同一个有效主元。由此可以在中央有效素全深时读取第四圆分位，两侧有效素可同时含浅素。第一非有效层上的侧第三位需要超出底域开根及无权重一分量的圆分检验的信息。固定底层单位的高阶字符还取决于范数列的选择，误差的整除性可以逐层算出。

## 1. 从同一个尖点函数得到三条真实根式

设 \(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(p\ge5,\ h=v_p(c)\ge4\)。记 \(e=p-1\)、\(K=\mathbb Q(\zeta)\)、\(\lambda=1-\zeta\)，\(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)。令 \(M_a=m,M_b=v\)。沿用原根理想 \(\mathfrak A_a=J_a,\mathfrak A_b=J_b,\mathfrak A_c=I_c\) 和范数 \(P_a=W_a,P_b=W_b,P_c=R\)。有 \(-b=mW_a,-a=vW_b,-c=nR\)。把 \(P_X=E_X Z_X^p\)、\(\mathfrak A_X=\mathfrak Q_X\mathfrak C_X^p\) 按原赋值 \(w_\ell\) 分解，其中 \(\mathfrak Q_X\) 保留 \(p\nmid w_\ell\) 的素，\(\mathfrak C_X\) 承载其余素上的 \(w_\ell/p\)。原素 \(\ell\equiv1\bmod p^2\)。写
\[
 L_X=\log E_X/p^3,\qquad t_X=\log Z_X/p^2,\qquad g=(c/p^4)/a\pmod p .
\]
前稿由实际整数商式得到 \(r_a=r_c-g,\ r_b=r_c+g\)，其中 \(r_X=L_X+t_X\bmod p\)，且 \(g\ne0\) 当且仅当 \(h=4\)。[整数分解和第四位](SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md#1-原整数关系与三个局部-p2-次幂)

在 \(K^\times\otimes\mathbb Z_p\) 记 \(k=p-3\)，取二次尖点主元 \(f=A_f S_f^p\)，其有效除子和非有效除子分别由 \(e e_k\sum_X\mathfrak Q_X,\ e e_k\sum_X\mathfrak C_X\) 主化。由 Kurihara 的已证结论 \(\mathrm{Cl}(K)\{p\}_k=0\) 可取 \(S_f\)，无需更强的类群消失。定义 \(G_X=f/P_X,\ B_X^{\rm eff}=A_f/E_X\)。在指定素上读单位剩余时，\(f\) 可换成真实函数值 \(f_0\) 以取模 \(p^2\) 幂类，因为两者之商为 \(p^2\) 次幂且在标签一赋值相同。设 \(\delta\) 为已确定的首项常数。随后的剩余等式用 \(f_0\) 表示。[二次尖点首项及主化，式 (1)–(5)](SECOND_CASE_QUADRATIC_CUSP_FIXED_CORRECTION.md) [Kurihara，推论 3.8](https://www.numdam.org/article/CM_1992__81_2_223_0.pdf#page=9)

在侧 \(D=a,b\) 设 \(F\) 为另一侧。于 \(J_D\) 指定素，\(D=-\zeta c,\ F=0,\ M_F^p=c,\ W_F=\zeta M_F^{e}\)。故
\[
 \frac{f_0 W_F}{W_D}=-\zeta\delta\,\frac{M_D}{M_F},\qquad
 \frac{W_F}{R}=-\zeta\frac{n}{M_F},\qquad
 -\frac{n}{M_D}=-\frac{\delta W_D}{R f_0}.
\]
前两式分别来自 \(f_0/W_D=-\delta M_D/c\) 和 \(-c=nR\)，第三式由相除得到。这里 \((-n/M_D)^p=p\zeta/\lambda\)。在中央指定素，\(b=v^p,\ a=m^p=-\zeta b\)，故 \(W_b=\zeta v^e,\ W_a=-v^p/m\)。使用 \(f_0/R=-\delta n/b\) 得
\[
 \frac n v=-\frac{f_0 W_b}{\zeta\delta R},\qquad
 \frac n m=\frac{f_0 W_a}{\delta R},\qquad
 \frac{n^2}{mv}=-\frac{f_0^2 W_aW_b}{\zeta\delta^2 R^2}.
\]
又因 \(n^p=p(a+b)\)，前两项的 \(p\) 次方分别为 \(p\lambda,p\bar\lambda\)。令 \(\Pi=\lambda\bar\lambda=-\zeta^{-1}\lambda^2\)，并在各原素选参照 \(\xi_2^p=\zeta\)。得到统一的实底数
\[
 \boxed{\qquad
 \rho_D=-\xi_2^{-1}(-n/M_D)^2,\quad \rho_D^p=p^2/\Pi=:Y_-;\qquad
 \rho_c=n^2/(mv),\quad \rho_c^p=p^2\Pi=:Y_+ . \qquad}                 \tag{1}
\]
侧根的单位根修正用同一个读取坐标 \(\xi_2\)。改变它只改变该处选到的 \(\mu_p\) 相位和相应坐标。

## 2. 保留原重数的二阶公式

记 \(\langle V\rangle_{X,2}=\sum_{\ell\mid E_X}w_\ell[V]_{2,\mathfrak q_\ell}\)，二阶剩余坐标使用第 1 节的参照。\(\Psi\) 为普通剩余符号的加权和。定义
\[
 B_X=\Psi_{\mathfrak C_X}(T_{X,3}/T_{X,1}) .
\]
这是固定底数 \(V_X^{(3,1)}\) 的局部一次根符号，底数等于尖点稿式 (7) 的同组比值将权重二、三改作三、一。它只读取 \(v_p(w_\ell)=1\) 的非有效素。确切地，
\[
 \Psi_{\mathfrak Q_X}(S_f/Z_X)=B_X.                                  \tag{2}
\]
上一稿式 (5) 给 \(\Psi_{\mathfrak Q_X}(S_f)=\Psi_{\mathfrak C_X}(E_X T_{X,3}/P_X)\)。对有效权重一主元 \(A_{X,1}\) 与有理整数 \(Z_X\) 作普通 Hilbert 互反。两项在 \(p\) 处可开 \(p\) 次根，有限素上只余两类互素支撑。\(Z_X\) 的赋值在每个共轭标签相同，故两边都除去 \(e\)，得到 \(\Psi_{\mathfrak Q_X}(Z_X)=\Psi_{\mathfrak C_X}(A_{X,1})\)。在 \(\mathfrak C_X\) 上，\(A_{X,1}\) 与 \(E_X T_{X,1}/P_X\) 的普通符号相同，因为二者之商是当地单位的 \(p\) 次幂。两式相减得 (2)。这个转移使用 \(T_{X,3}\) 的开根条件 \(A_{K,p-3}=0\)，没有主化 \(\mathfrak C_X\) 的权重三分量。[一次互反及原范数归一](SECOND_CASE_QUADRATIC_CUSP_FIXED_CORRECTION.md#2-一次互反消去下层主元)

把 (1) 按 \(A_f,S_f,E_X,Z_X\) 分开。侧面用 \(\Psi_{\mathfrak Q_D}(Z_c)=0\)，中央用 \(\Psi_{\mathfrak Q_c}(Z_a Z_b)=(e/2)(t_b-t_a)\)。这两式是底域权重一互反，允许任意浅素。再用 \(\sum_{\ell\mid E_X} w_\ell[\xi_2]_2\equiv\log E_X/p^2=p L_X\bmod p^2\)，其对数展开误差逐素在除以 \(p^2\) 后仍可被 \(p^2\) 消去。置
\[
 A_D^-=\left\langle\left(\frac{\delta E_D}{A_f E_c}\right)^2\right\rangle_{D,2},
 \qquad
 A_c^+=\left\langle-\frac{A_f^2 E_a E_b}{\zeta\delta^2 E_c^2}\right\rangle_{c,2} .
\]
逐素取二阶剩余并加权，得
\[
 \boxed{\begin{aligned}
    \langle\rho_D\rangle_{D,2}
       &\equiv A_D^- -2pB_D-p L_D &&(D=a,b),\\
    \langle\rho_c\rangle_{c,2}
       &\equiv A_c^+ +2pB_c+(e/2)p(2g-L_b+L_a)
                                            &&\pmod{p^2}.
 \end{aligned}}                                                     \tag{3}
\]
这些式中的分母先按原标签消去赋值。比如侧式的被取符号量由 (1) 写成 \(-\xi_2^{-1}(\delta E_D/(A_f E_c))^2 ((S_f/Z_D) Z_c)^{-2p}\)。中央式相应多出 \(((S_f/Z_c)^2 Z_a Z_b)^p\)。因此侧二阶读值不需要另一侧的非有效有理对数，中央仅剩一个差 \(t_b-t_a\)。[三个非有效整数的普通读值](SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md#2-两组足够确定三个有理对数位)

**中央有效素全深。** 若每颗 \(\ell\mid E_c\) 都满足 \(\ell\equiv1\bmod p^3\)，用 \(\xi_3^p=\xi_2\) 读取
\[
 R_c^{+}=\sum_{\ell\mid E_c}w_\ell \frac{[Y_+]_{3,\mathfrak q_\ell}}p
                                                \quad\bmod p^2 .
\]
因 \(Y_+=\rho_c^p\)，逐素分子均可除以 \(p\)。一次根相差的 \(\zeta^s\) 在此处都是 \(p^2\) 次剩余，故 \(R_c^+=\langle\rho_c\rangle_{c,2}\)，不需要知道实际整数的根分支。由 (3) 有
\[
 \boxed{\quad
 e g=\frac{R_c^+-A_c^+}{p}-2B_c+\frac e2 (L_b-L_a)\quad\bmod p .
 \quad}                                                           \tag{4}
\]
这里及 (3) 要求 \(A_f\) 取实际主元的单位规范。若 \(B_{p-3}\not\equiv0\bmod p\)，可以用上一稿中 \(p\) 局部值为一的有效主元 \(A_f=\prod_X A_{X,p-3}\)。若权重 \(p-3\) 不规则，则用任取主元 \(A^0\) 时，式 (4) 右侧须加上 \(-2u\Xi_c\)，其中 \(A_f=A^0 U^u\) 且 \(\Xi_c=\sum_{\ell\mid E_c}w_\ell[U]_2/p\)。当 \(\Xi_c=0\) 时无需确定 \(u\)。\(u\bmod p\) 也可由任何一颗 \([U]_1\ne0\) 的原素求出。第 1 节的两条 \(f_0 W_F/W_D\) 与 \(f_0 W_b/R\) 公式给出逐素同余
\[
 [A^0/E_X]_1+u[U]_1 =
 \begin{cases}
 [\delta]_1+[\lambda]_2/p-[E_F]_1 & X=D,\\
 [\delta]_1+[p\lambda]_2/p-[E_b]_1 & X=c .
 \end{cases}
\]
这里 \([A^0/E_X]_1\) 在各组原标签上读角分量。除以 \(p\) 所需的当地开根由原整数根比给出。若全部原素的 \([U]_1\) 均零且 \(\Xi_c\ne0\)，这条读法仍留下一个待确定的标量。

若用已知圆分读值来替换 \(B_c\)，须核对该替换是否本身含 \(t_b\)。例如在 \(B_{p-3}\not\equiv0\bmod p\) 时，互补互反给 \(B_c=\Psi_{\mathfrak Q_c}(S_{c,p-3}/Z_c)\)。同组规范式所确定的 \(H_{\rm eff}\) 是 \((S_{c,p-3}/Z_c)(m/Z_b)^e\) 的普通加权符号。因 \(\Psi_{\mathfrak Q_c}(m)=0\) 及 \(\Psi_{\mathfrak Q_c}(Z_b)=(e/2)t_b\)，故 \(B_c=H_{\rm eff}+(e^2/2)t_b\)。代入 (3)，其 \(t_b\) 项与差合成 \(t_a+t_b\)，因此读取差还需要 \(B_c\) 的独立输入。[中央同组规范式，式 (5)–(7)](SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md#3-计算中央非有效块的二阶修正)

在有效数据外，(4) 所需的直接非有效输入只在中央。若中央非有效重数都至少含两层 \(p\)，或 \(V_c^{(3,1)}\) 在中央第一非有效层处全为 \(p^2\) 次剩余，则 \(B_c=0\)。既有中央深素公式仍可读出 \(t_a+t_b\)。于是，在 \(A_f\) 的规范已确定时，合并 (4) 和原第四位关系可恢复三组 \(t_X\)，允许两侧同时含浅素。此配置若算出 \(g=0\) 即排除其 \(h=4\) 分支。[中央深素的和式](SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md#2-两组足够确定三个有理对数位)

若中央也有浅素，任选 \(r_\ell^p=Y_+\) 并令 \(\rho_c=r_\ell\zeta^{s_\ell}\)。若以 \(\sum w_\ell[r_\ell]_2\) 代替 \(R_c^+\)，(4) 右侧要再加 \(\sum_{v_p(\ell-1)=2}w_\ell s_\ell(\ell-1)/p^2\bmod p\)。这一项是剩下的实际分支和。侧面 (3) 可用同样的方法从已给 \(A_f,B_D\) 直接确定 \(\rho_D\) 的加权浅分支。这里的 \(\rho_D\) 取 \(n/M_D\)，与先前用 \(n/M_F\) 的有理余因子比式不同。

## 3. 准确区分底层单位与所选范数列

令 \(K_j=\mathbb Q(\xi_j)\)、\(\xi_{j+1}^p=\xi_j\)，\(\Delta\) 用 Teichmüller 提升作用，\(\tau(\xi_j)=\xi_j^{1+p}\)。置
\[
 \Pi_j=(1-\xi_j)(1-\xi_j^{-1}),\qquad
 P_j=\prod_{\sigma\in\Delta}\sigma(1-\xi_j),\qquad
 U_j^\circ=\Pi_j^{e}/P_j^2 .
\]
三列实且范数相容，底层分别为 \(\Pi,p,U^\circ=\Pi^e/p^2\)。\(U_j^\circ\) 是各处单位，因为两项均只在 \(p\) 处有赋值且深度相同。其 \(\Delta\) 范数恒为 \(1\)，因为 \(N_\Delta\Pi_j=P_j^2\)。沿用范数列 \(\Theta_j=\sum_{t=0}^{p^{j-1}-1}(1+p)^{-t}\tau^t\) 给出的反共轭 \(\mathbb Z_p\) 字符 \(F_Y\)。此延拓对于给定范数列唯一，因为两个延拓之差经过圆分商，共轭在该商上平凡。对指定层有 \(\tau\Theta_j=(1+p)\Theta_j\bmod p^j\)。因此在反共轭字符上，给列施以 \(\tau^r\) 等于乘 \((1+p)^r\)。在线性组合中用精度匹配的指数做 \(\Delta\) 投影。对乘法根式的权重 \(i\)，字符在 Galois 群的相应检测分量是权重 \(1-i\)，源于 Kummer 配对中的 \(\mu_{p^j}\) 作用。[范数列构造与反共轭延拓](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md) [Soulé 范数列，Kodani–Morishita–Terashima 第 7.3 节](https://ems.press/content/serial-article-files/41306)

取与 (1) 对应的两列 \(Y_{\pm,j}=P_j^2\Pi_j^{\pm1}\)。前述定义给出严格的 \(\mathbb Z_p\) 字符等式
\[
 F_-=\frac2e(e-1)F_P-\frac1e F_{U^\circ},\qquad
 F_+=\frac{2p}{e} F_P+\frac1e F_{U^\circ}.                            \tag{5}
\]
\(F_{U^\circ}\) 的所有 \(\Delta\) 共轭生成的 Galois 商没有权重一，因为列的 \(\Delta\) 范数为一。式 (5) 表明中央的实底数在权重一上损失一位，两侧则保留该位。对 \(J_D^p=(D+\zeta c)\) 用全局互反，实 \(p\) 单位列的首位是
\[
 F_Y(J_D)\equiv
      -v_\lambda(Y_1)p^{h-2}(c/p^h)/D\pmod{p^{h-1}} .
\]
这是把 \((D+\zeta c)/(D+c)\) 在局部开 \(p^{h-1}\) 次根后读 \(\lambda^p\) 首项。局部 Hilbert 符号交换两项，故只取 \(v_\lambda(Y_1)\)。对中央 \(F_Y(I_c)\in p^{ph-3}\mathbb Z_p\)，来自 \(I_c^p=((a+\zeta b)/\lambda)\) 与中央有理项的消去。于是 \(h=4\) 时
\[
 F_-(J_D)/p^2\equiv -2(e-1)(c/p^4)/D,\qquad F_+(I_c)/p^2\equiv0
                                                \quad\bmod p .     \tag{6}
\]
首式逐侧非零。[局部首项与全局公式](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#4-任意深度的反共轭分量) [第三位的逐素算法](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#第三圆分层的逐素读值)

同一底值的不同范数列也能造成恰好一位的差。对整数 \(t\) 与 \(p\) 互素，定义固定整数标签的单位列 \(Y_{t,j}=\Pi_j^{\sigma_t-1}\)，其中 \(\sigma_t(\xi_j)=\xi_j^t\)。另定义 Teichmüller 标签的单位列 \(Y^0_{t,j}=\Pi_j^{\sigma_{\omega(t)}-1}\)，二者底层相同，后一列的 \(\Delta\) 范数恰为一。写 \(\langle t\rangle=t/\omega(t)\in1+p\mathbb Z_p\)。将 \(\sigma_t\) 分为 Teichmüller 作用和圆分作用，逐层作用于 \(\Theta_j\)，得
\[
 \boxed{\quad F_{Y_t}=\langle t\rangle F_{Y_t^0}
                         +(\langle t\rangle-1)F_\Pi .\quad}        \tag{7}
\]
这两种规范的差在侧原理想上至少含 \(p^{h-1}\)。取 \(t=p-1\) 时，\(Y^0_{t,j}=1\) 对每层成立，而 \(F_{Y_t}=-p F_\Pi\)。故 \(F_{Y_t}(J_D)/p^{h-1}\equiv 2(c/p^h)/D\ne0\bmod p\)，即便底层单位等于 1。在深度四，模 \(p^3\) 的单位消失不够推出模 \(p^4\) 消失。固定 \(V_2\) 的既有精确首位使用的是按 Teichmüller \(\Delta\) 投影的列，本处的不同规范不改变该结论。

## 4. 第一非有效层的精确检测条件

在 \(K_2\) 令 \(D_\tau=\sum_{t=0}^{p-1}t\tau^t\)，\(Q_Y=Y_2^{-D_\tau}\)。第二层根式为 \(Y_1Q_Y^p\bmod K_2^{\times p^2}\)。在原侧支撑 \(Y_-\) 以及在中央 \(Y_+\) 逐素为 \(p\) 次剩余，由 (1) 给出。其在第一非有效层的贡献满足
\[
 \frac{F_Y(\mathfrak A_X)}{p^2}
  \equiv\frac{F_Y(\mathfrak Q_X)}{p^2}
          +\Psi_{\mathfrak C_X}(Y_1^{1/p})
          +\Psi_{\widetilde{\mathfrak C}_X}(Q_Y)\pmod p .             \tag{8}
\]
这里侧取 \(Y_-\)，中央取 \(Y_+\)。理由是 \(F_Y(\mathfrak C_X)\in p\mathbb Z_p\)，上面两组完整值均被 \(p^2\) 整除，故 \(F_Y(\mathfrak Q_X)\) 也可除 \(p^2\)。在 \(\mathfrak C_X\) 每颗素上直接读 \([Y_1Q_Y^p]_2/p\)。当地 \(Y_1\) 已可开根，换上方分支给 \(Q_Y\) 引入的 \(Y_1\) 普通符号为零。由 (5) 对根式本身的分解得
\[
 [Q_{Y_-}]=4[Q_P]-e^{-1}[Q_{U^\circ}],\qquad
 [Q_{Y_+}]=e^{-1}[Q_{U^\circ}]
                                     \quad\text{于 }K_2^\times/K_2^{\times p}.   \tag{9}
\]
因此第三位的侧式还要检测 \(Q_P\)，中央对称根式的同层修正只读取 \(Q_{U^\circ}\)。

**检测引理。** 在 \(K_2^\times/K_2^{\times p}\) 的 \(\Delta\) 权重零分量中，满足 \((\tau-1)z=[p]\) 的全部类恰为 \([Q_P]+[q]\)，\(q\in\mathbb Q^\times\)。首先，群环恒等式 \((\tau-1)D_\tau=p-\sum\tau^t\) 给 \((\tau-1)[Q_P]=[p]\)。其次，取一个被 \(\tau\) 固定的权重零类，由对 \(\Delta\) 取范数再除以 \(e\) 可取代表 \(x\in K_2^\Delta\)。若 \(\tau x/x\) 在 \(K_2\) 是 \(p\) 次幂，则在 \(K_2^\Delta\) 也是 \(p\) 次幂，因为此处扩张次数 \(e\) 与 \(p\) 互素。写 \(\tau x/x=y^p\) 于 \(K_2^\Delta\)。取范数得 \(N y=1\)，因为 \(\mathbb Q\) 没有非平凡 \(p\) 次单位根。Hilbert 90 给 \(y=\tau b/b\)，故 \(x/b^p\in\mathbb Q^\times\)。这也明确了用另一个上层根式替代 \(Q_P\) 所须核对的边界。[Hilbert 90 与 Kummer 理论](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

**分离定理。** 任取有限 \(S\subset K^\times\) 和任意有限的 \(p\) 幂开根次数，任取有限个在 \(K\) 上阿贝尔且在 \(\mathbb Q\) 上 Galois 的 \(p\) 扩张，其 Galois 群在 \(\Delta\) 作用下均无权重一分量。另可指定一个任意的有限有理阿贝尔扩张。则有无限多颗绝对一次的 \(\mathfrak q\) 同时满足以下条件。

- 在上述有限扩张和 \(S\) 的指定底域开根中分裂，并可要求 \(\ell=N\mathfrak q\equiv1\bmod p^s\) 达到任意预定深度。可将 \(p\) 加入 \(S\)，要求它逐素为 \(p^2\) 次剩余。
- \(F_P(\mathfrak q)/p\bmod p\) 等于任一预定值。因而这些分裂条件可与 \(Q_P\) 的任意普通剩余符号并存。

证明如下。扩充 \(S\) 使其包含全部 \(\Delta\) 共轭，取 \(s\) 覆盖开根次数的 \(p\) 指数、额外阿贝尔扩张的指数及要求的分裂深度。令 \(L=K_s\)。在 \(L\) 合成各有限扩张，记为 \(B\)，其中底域开根的根式可统一放入模 \(L^{\times p^s}\) 的空间。将 \(B/L\) 的素于 \(p\) 部分分出，它不会含次数 \(p\) 的新交域。由 Kummer 配对，指定的无权重一扩张不给权重零根式，有理阿贝尔扩张也不给权重零根式，因为其 Galois 作用是权重零、相配根式是权重一。各子扩张均在 \(\Delta\) 作用下稳定，模 \(p^s\) 的投影可用，故 \(B/L\) 的全部权重零根式由底域 \(K^\times\) 贡献。

若 \(Q_P\) 在 \(B\) 可开 \(p\) 次根，则 \([Q_P^{p^{s-1}}]\) 属于上述权重零空间。因此存在 \(b\in K^\times\) 和 \(x\in L^\times\)，使 \(b=x^{p^{s-1}}\) 且 \([x]=[Q_P]\) 模 \(L^{\times p}\)。取 \(\tau\) 得 \(\tau x/x\in\mu_{p^{s-1}}\)。写为 \(\xi_s^{p r}\)，因而 \(x/\xi_s^r\in K\)。这使 \([x]\) 在 \(\tau\) 下不变，与 \((\tau-1)[Q_P]=[p]\ne0\) 矛盾。由 Eisenstein 判据，\(X^p-p\) 是 \(p^{1/p}\) 的最小多项式。此实数生成的域有非实共轭，故非 Galois，与 \(K_s/\mathbb Q\) 阿贝尔矛盾。这证明所用的 \([p]\ne0\)。

由此 \(L(Q_P^{1/p})\) 与 \(B\) 在 \(L\) 上相离。对合成域用 Chebotarev，取在 \(B\) 上恒等、在 \(Q_P^{1/p}\) 上按指定 \(\zeta\) 相位作用的 Frobenius。相对扩张阿贝尔，故所得素集有正密度。绝对剩余次数大于一的素密度为零，可保留绝对一次素。这样 \(\ell\) 在 \(L\) 全分裂，并满足指定的有理阿贝尔分裂。第二层读取 \([p Q_P^p]_2=p[Q_P]_1\)，因为已要求 \(p\) 是 \(p^2\) 次剩余。这给出结论。[Chebotarev 密度定理，Milne 第 V 章定理 3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173)

在 (8) 的非有效侧块上，可取 \(\ell\equiv1\bmod p^4\) 且赋原重数 \(w_\ell=p\)。把有限组底域固定单位、有效主元和有理余因子列入 \(S\)，并取有理圆分附加模数以保留有效素处的有理剩余。可同时保持二次尖点修正 (2) 及既有固定单位的普通根符号的零贡献，以及 \(t_D\) 的首位。新素仍能向 \(F_P(J_D)/p^2\) 贡献任一值，从 (9) 向 \(F_-(J_D)/p^2\) 贡献其四倍。将 \(F_{U^\circ}\bmod p^2\) 的各共轭扩张作为上述无权重一的检验，并令 \(U^\circ\) 逐素为 \(p^2\) 次剩余，再用第二层根式即可使 \(Q_{U^\circ}\) 的普通读值为零。对固定整数标签的单位列，(7) 说明若其非权重一部分已分裂，则在这个原重数下模 \(p^3\) 仍无贡献，模 \(p^4\) 才能读到同一 \(F_P\) 位。

上述素也容许局部第二情形形状，并精确保留这一层重数。取 \(c=1,F=\ell^p\)，在 \(\mathbb Q_\ell\) 解 \(D^p=-1-F^p\) 且 \(D\equiv-\zeta\)。由于其它线性因子是单位，\(v_\ell(D+\zeta)=p^2\)。把 \(p,\lambda\) 的所需部分列入 \(S\)，三条高根等式在此处均可用 Hensel 开根，因为剩余底数分别为 \(\lambda,1,-p\zeta\)。于是该原标签上 \(w_\ell=p\)，取到的 \(Q_P\) 值仍是指定值。这是一颗素上的可实现性，完整整数的三条商方程及全局互反仍会把不同素数联系在一起。尤其不能把这种局部置换当成原费马点的全局变化。

## 5. 实际整数商式给出的线性余因子

第 4 节指出应当寻找使用实际整体支撑的关系。式 (1) 的侧根比给出一条精确保重数的转移。令 \(s_0=a+b\)、\(B_D=D+\zeta c\)，并令
\[
 L_D^{\rm lin}=B_D+\lambda F=\zeta(D+c)+\lambda s_0,\qquad
 \mathfrak L_D=(L_D^{\rm lin})/J_D .
\]
在 \(J_D\) 的指定素，\(v_{\mathfrak q}(B_D)=p w_\ell\)、\(v_{\mathfrak q}(\lambda F)=w_\ell\)，所以 \(v_{\mathfrak q}(L_D^{\rm lin})=w_\ell\)。在同一有理素的其他标签，\(B_D\) 是单位。因此 \(\mathfrak L_D\) 是与 \(F\) 互素的整理想。令 \(\eta^p=p\zeta/\lambda\)。该扩张次数为 \(p\)，因为 \(v_\lambda(p\zeta/\lambda)=p-2\)。计算得
\[
 N_{K(\eta)/K}(n+\eta M_D)=\frac{p}{\lambda} L_D^{\rm lin}.            \tag{10}
\]
在 \(J_D\) 上取 \(\eta=-n/M_D\) 的一次分支。其他分支的 \(n+\eta M_D\) 为单位，故该指定分支恰保留 \(w_\ell\)。这个保重数的转移使用了真实 \(n^p=p s_0\) 及 \(M_D^p=D+c\)。

在 \(p\) 处，\(G=L_D^{\rm lin}/(\zeta(D+c))=1+\lambda s_0/(\zeta(D+c))\) 的首项深度是 \((ph-1)e+1\)。除以 \(p^{ph-2}\) 后仍能用局部对数开根，首项为 \(-((s_0/p^{ph-1})/D)\lambda^p\)。\(\zeta(D+c)\) 对 \(F_P\) 的局部值为零，因为单位根是挠而有理项被反共轭性消去。按同一算术 Frobenius 约定，整体互反给
\[
 \frac{F_P((L_D^{\rm lin}))}{p^{ph-2}}
     \equiv e\,\frac{s_0/p^{ph-1}}{D}\ne0\pmod p,\qquad
 \boxed{\quad \frac{F_P(\mathfrak L_D)}{p^2}
             \equiv e\,\frac{c/p^4}{D}\pmod p\quad(h=4).\quad}        \tag{11}
\]
第一式在无挠字符中先保留足够精度再除幂。第二式用 \(\mathfrak L_D J_D=(L_D^{\rm lin})\) 与原 \(F_P(J_D)\) 首位，逐侧得到符号相反的非零量。[原侧首位，式 (4)–(6)](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#3-第三阶-artin-值的精度)

两个余因子可在互素支撑上比较。若 \(\mathfrak q\mid D c\) 且 \(\mathfrak q\mid L_D^{\rm lin}\)，把 \(L_D^{\rm lin}=0\) 的一个非零坐标比代入原费马式，得到 \(\lambda^p=1\bmod\mathfrak q\)。若某颗素同时整除 \(L_a^{\rm lin},L_b^{\rm lin}\)，其差为 \(\zeta(a-b)\)，故 \(a=b\) 于剩余域。原始性给 \(a\ne0\)，于是 \(c/a=1-2/\zeta\) 且 \((1-2/\zeta)^p=-2\bmod\mathfrak q\)。两项 \(\lambda^p-1\) 与 \((1-2/\zeta)^p+2\) 在 \(K\) 中均非零，可在 \(\zeta\) 实部小于零的复嵌入下比较绝对值。故除这两个固定整数范数的素因子外，两侧线性余因子相互素，且都与 \(abc\) 互素。式 (11) 现将需排除的两个非零第三位转移到由同一 \(s_0\) 决定的两个真实余因子上。

## 6. 核验与范围

[复算程序](verify_real_norm_digit.py)核对了 1,104 组侧根、中央根及浅素换相位，2,916 组有理对数恢复，36 组线性范数赋值及 144 组局部首项。取 \(p=5\)，在 \(\ell=827501,10697501\) 上，\(p,\Pi,U^\circ\) 都是 \(p^2\) 次剩余，\(Q_{U^\circ}\) 普通符号为零，而第一标签的 \(Q_P\) 分别取 \(3,0\)。第三层直接指数计算也核对了式 (7) 对 \(t=p-1\) 的损失。全称分离定理依赖上述 Kummer 空间论证和 Chebotarev，具体素数只复算公式。

式 (4) 给出由中央深有效素、已规范的有效二次主元及一个中央非有效固定单位符号读取第四位的办法。存在浅中央素时，保留所列的加权相位。式 (7)–(9) 与分离定理共同指出，闭合深度四需要用原全局整数商式控制实际第一非有效层上的 \(Q_P\) 加权和，或从其他全局性质推出矛盾。式 (10)–(11) 给出可直接与这项非零要求比较的两组实际线性余因子。一般深度四、更深第二情形和一般第一情形尚未排除。

后续已给出两组线性余因子的非尖点多项式和保重数的分支互反。其式 (9b) 把同标签两侧的差与有理范数比较，首个未消去项来自原商式中的三次项。两侧分支域上的固定开根检验与同一组整数线性幂仍可同时匹配不同的逐素第三位。[分支互反与第三位](SECOND_CASE_SIDE_LINEAR_BRANCH_RECIPROCITY.md)
