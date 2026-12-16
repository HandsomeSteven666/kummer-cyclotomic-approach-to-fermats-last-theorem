# 二次尖点首项与浅素的固定单位修正

将费马曲线的二次尖点函数与线性尖点根的首项合并，三组原支撑上的实际整数根 \(m,v,n\) 可从二阶式中消去。两侧的非有效部分只需读取一个固定圆分单位的普通根符号，中央另需一条权重二的普通根符号。构造二次主元只用类群的 \(p-3\) 分量消失；任意主化的单位误差在三行中共用一个模 \(p\) 参数。以下关系允许三组同时含有浅素。

## 1. 记号与两条尖点首项

设 \(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(p\ge5\)，\(h=v_p(c)\ge4\)。记 \(K=\mathbb Q(\zeta)\)、\(e=p-1\)、\(\lambda_t=1-\zeta^t\)、\(\lambda=\lambda_1\)，及 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b)\)。原根理想 \(\mathfrak A_a,\mathfrak A_b,\mathfrak A_c\) 的 \(p\) 次幂分别由 \(B_a=a+\zeta c, B_b=b+\zeta c, B_c=(a+\zeta b)/\lambda\) 生成。以 \(P_a=W_a,P_b=W_b,P_c=R\) 表示它们的范数，故 \(-b=mW_a,-a=vW_b,-c=nR\)。记 \(P_X=E_X Z_X^p,\ \mathfrak A_X=\mathfrak Q_X\mathfrak C_X^p\)，\(E_X,\mathfrak Q_X\) 保留原赋值 \(w_\ell\) 不被 \(p\) 整除的素，\(\mathfrak C_X\) 在其余原素承载 \(w_\ell/p\)。各原素 \(\ell\equiv1\bmod p^2\)，在其原指定标签读取 \(\zeta\)。[原整数分解与有效部分](SECOND_CASE_EFFECTIVE_NORM_DIGITS_AND_SHALLOW_PHASE.md#1-原整数关系与三个局部-p2-次幂)

取 \(k=p-3\)，令 \(s_t\equiv\omega(t)^2\bmod p^3\)，并取 \(s_1=s_e=1,\ s_{p-t}=s_t,\ \sum_ts_t=0\)。这里 \(\omega\) 为 Teichmüller 提升，\(e_i\) 为权重 \(i\) 的投影。取二次尖点函数 \(f_0\)，满足
\[
 f_0^p=V_s^{-1}\prod_{t=1}^{e}
                   ((a+\zeta^t b)(a+\zeta^t c)(b+\zeta^t c))^{s_t},
 \qquad V_s=\prod_{t=1}^{e}\lambda_t^{s_t},\qquad f_0(-1:1:0)=1.
\]
其存在来自 Rohrlich 的平方权重主除子关系。反向一对线性式时，\(s_{p-t}=s_t\) 和 \(\sum ts_t=0\) 使 \(p\) 次方不变。交换坐标对根函数最多乘一个 \(\mu_p\) 常数，所得 \(S_3\to\mu_p\) 同态平凡。复共轭也保留 \(p\) 次方，再在实尖点比较值得 \(\bar f_0=f_0\)。在 \(K^\times\otimes\mathbb Z_p\) 采用纯权重主元 \(f\)，满足 \(f^p=\prod_X B_X^{e e_k}\)。确切地，\(f_0^p\) 与这个右端之比是一个实 \(p^3\) 次幂，来自系数 \(s_t-\omega(t)^2\)。消去该幂的根即可取 \(f\)，其余相位由实性消去。于是 \(f/f_0\) 是 \(p^2\) 次幂。在每颗标签一的原素，二者赋值都是 \(w_\ell\)，故可用 \(f_0\) 读取 \(f\) 归一后单位的二阶符号。[尖点函数与主除子](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md#3-二次尖点函数在三行上的互反) [Rohrlich 关系，定理 29](https://arxiv.org/pdf/2210.04439#page=18)

将坐标重排为 \(x,y,z\)，在尖点 \(x=0,y/z=-\zeta\) 取参数 \(u=x/z\)。令 \(\delta=\lim f_0/u\)。由 \(y/z=-\zeta(1+u^p)^{1/p}\)，\((y+\zeta z)/z\) 的首项为 \(-\zeta u^p/p\)，其余同组因子首项为 \(-\zeta\lambda_{t-1}\)。另两组的贡献为一，得
\[
 \delta^p=\frac{\prod_{t=2}^e\lambda_{t-1}^{s_t}}{pV_s},\qquad
 \frac{f_0}{W_a}\equiv-\delta m/c,\quad
 \frac{f_0}{W_b}\equiv-\delta v/c,\quad
 \frac{f_0}{R}\equiv-\delta n/b                                      \tag{1}
\]
分别在三组原指定素成立。为核对约化的相位，在任意原素上，费马曲线的仿射整模型在尖点光滑，因为 \(p,y/z\) 均为单位。该点的局部环正规。\((f_0/u)^p\) 在环内为单位：唯一消失的线性式可由费马方程除以 \(u^p\)，其余式为单位。因此 \(f_0/u\) 及其逆均在局部环内，剩余由同一 \(K\) 有理尖点上的首项 \(\delta\) 给出。再用 \(x=-P_X M_X\) 得 (1)。

常数可直接用圆分单位算出。交换 \(y,z\) 将尖点变为其共轭，参数首项乘 \(-\zeta^{-1}\)，故 \(\bar\delta=-\zeta\delta\)，\(\lambda\delta\) 是实单位。令 \(s_p=0\)，\(r_t=p\mathbf1_{t=1}-1-s_t+s_{t+1}\)，并令 \(\eta_t=\zeta^{(1-t)/2}\lambda_t/\lambda\)。有 \(\sum r_t=0\)、\(r_t\equiv2t\bmod p\)，所以
\[
 \lambda\delta=\prod_{t=1}^{e/2}\eta_t^{(r_t+r_{p-t})/p}
                      \quad\text{在 }K^\times\otimes\mathbb Z_p\text{ 中}.       \tag{2}
\]
双方的 \(p\) 次幂相同，因为按正负标签合并指数时只产生一个符号，改用实生成元产生的 \(\mu_p\) 相位由实性消去。实部分没有 \(p\) 挠，故可直接消去 \(p\) 次方。式 (2) 保留二阶符号所需的相位。

设 \(j=p-2\)，沿用奇根 \(T_{X,j}^p=B_X^{e e_j}\) 和固定 \(p\) 单位 \(\Omega_p\)。线性尖点式给出 \(T_{a,j}T_{b,j}/P_D=\Omega_p M_D^{-e}\) 于侧 \(D\)，以及 \((T_{c,j}/T_{b,j})/R=p\Omega_p n^{-e}\) 于中央。乘上 (1) 的 \(e\) 次幂。侧 \(D\) 上 \(c=M_F^p, W_F=\zeta M_F^e\)，其中 \(F\) 是另一侧。中央有 \(b=v^p, W_b=\zeta v^e\)。因此在相应剩余域，或取其单位二阶符号时，得到
\[
 \boxed{\begin{aligned}
   T_{a,j}T_{b,j} f_0^{e}(W_F/W_D)^p&=\Omega_p\delta^{e} &&(D=a,b),\\
   (T_{c,j}/T_{b,j}) f_0^{e}(W_b/R)^p&=p\Omega_p\delta^{e} &&(X=c).
 \end{aligned}}                                                        \tag{3}
\]
每一式都先在原标签除去匹配的局部赋值才取剩余。应用二阶符号时可将 \(f_0\) 换成 \(f\)。[线性尖点首项，式 (7)–(8)](SECOND_CASE_LINEAR_CUSP_PHASE_COUPLING.md#4-归一到本组支撑后出现实际整数根)

## 2. 一次互反消去下层主元

记 \([z]_{r,\mathfrak q}\) 为在原素的加法 \(p^r\) 次剩余符号，二阶选任意 \(\xi_2^p=\zeta\)，普通层用 \(\zeta\)。\(\Psi_{\mathfrak B}\) 表示在指定标签上按 \(\mathfrak B\) 的重数求普通和。记 \(T_{X,j}=A_{X,j}S_{X,j}^p\)，偶权重二的主元同样记 \(A_{X,2}\)。Kurihara 的 \(\mathrm{Cl}(K)\{p\}_k=0\) 允许在同一个偶权重 \(k\) 取
\[
 f=A_f S_f^p,\qquad
 \operatorname{div}(S_f)=e e_k\sum_Y\mathfrak C_Y,\qquad
 \operatorname{div}(A_f)=e e_k\sum_Y\mathfrak Q_Y .                     \tag{4}
\]
这里除子群按加法记号。仍由 \(\mathrm{Cl}(K)\{p\}_k=0\)，权重三的根 \(T_{X,3}^p=B_X^{e e_3}\) 存在。其根式各有限赋值都是 \(p\) 的倍数，且 \(p\) 上为局部 \(p^2\) 次幂。侧可将 \(B_D\) 除以 \(D\)，进入 \(v_\lambda\ge he\) 的单位层；中央除以 \(a\) 后更深。投影消去有理项，开一次根后权重三无根单位，故 \(T_{X,3}\) 仍是 \(p\) 局部 \(p\) 次幂。在异组原素上 \(T_{X,3}^p=1\) 于剩余域，因为线性式只给公共单位、\(\zeta^t\) 或中央的 \(\lambda_t^{-1}\)，这三类在权重三上都被消去。于是该处 \(T_{X,3}\) 的普通符号为零。[Kurihara，推论 3.8](https://www.numdam.org/article/CM_1992__81_2_223_0.pdf#page=9) [权重互补开根](SECOND_CASE_CUSPIDAL_RECIPROCITY_AND_DEPTH_THREE.md#2-互补权重的开根与互反)

配对 \(T_{X,3},S_f\) 作普通 Hilbert 互反。权重和为 \(1\bmod e\)，所以除去 \(e\) 后，只读原标签。\(\mathfrak Q_X\) 贡献 \(\Psi_{\mathfrak Q_X}(S_f)\)。在 \(\mathfrak C_X\) 上，\(v_{\mathfrak q}(T_{X,3})=w_\ell\equiv0\bmod p\)，另一项留下 \(-(w_\ell/p)[T_{X,3}/\ell^{w_\ell}]_1\)。由于 \((P_X/\ell^{w_\ell})/E_X\) 是当地单位的 \(p\) 次幂，故实际得到
\[
       \Psi_{\mathfrak Q_X}(S_f)=\Psi_{\mathfrak C_X}(E_X T_{X,3}/P_X).
                                                                    \tag{5}
\]
其他 \(\mathfrak C_Y\) 项由异组剩余消去，\(p\) 项由局部开根消去。分母中的 \(E_X\) 来自从单素统一化参数改为原有理范数。再用互补权重 \(2,j\) 得 \(\Psi_{\mathfrak Q_X}(S_{X,j})=\Psi_{\mathfrak C_X}(A_{X,2})\)。在 \(\mathfrak C_X\) 上，\(A_{X,2}\) 与 \(E_X T_{X,2}/P_X\) 的普通符号相同。因此 \(e+1=p\) 使两项中的 \(E_X\) 消去：
\[
 \boxed{\quad \Psi_{\mathfrak Q_X}(S_{X,j}S_f^e)
       =\Psi_{\mathfrak C_X}(T_{X,2}/T_{X,3})=:\mathcal B_X .\quad}     \tag{6}
\]
右端只读固定单位。令 \(d_{i,t}=\omega(t)^{-i}\)，
\[
 V_X^{(2,3)}=\begin{cases}
 \displaystyle\prod_{t=2}^e\lambda_{t-1}^{d_{2,t}-d_{3,t}}&X=a,b,\\
 \displaystyle\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{d_{2,t}-d_{3,t}}&X=c.
 \end{cases}
\]
同组线性式相除给 \((T_{X,2}/T_{X,3})^p\equiv V_X^{(2,3)}\)。故
\[
 \mathcal B_X=\sum_{\ell\mid Z_X,\ v_p(w_\ell)=1}
       (w_\ell/p)\,\frac{[V_X^{(2,3)}]_{2,\mathfrak q_\ell}}p\pmod p . \tag{7}
\]
符号分子逐素被 \(p\) 整除。式 (7) 无须知道上方一次分支。它也给出一个支撑限制：若 \(\mathcal B_X\ne0\)，则某颗原赋值恰含一层 \(p\) 的素上，\(V_X^{(2,3)}\) 恰只能开一次剩余根。[同组根式，式 (3) 前](SECOND_CASE_GAUSS_TRANSPOSE_AT_SHALLOW_PRIMES.md#2-三组对角的共同二阶条件) [Hilbert 符号与全局互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 三行的二阶公式与共同单位误差

设 \(Y_a=b, Y_b=a, Y_c=b\)，\(\kappa_a=\kappa_b=\Omega_p\delta^e\)，\(\kappa_c=p\Omega_p\delta^e\)，并置
\[
 K_X(A)=\frac1p\sum_{\ell\mid E_X}w_\ell
       \left[\frac{\kappa_X E_X^p}{A_{X,j} A^e E_{Y_X}^p}\right]_{2,\mathfrak q_\ell}.
                                                                    \tag{8}
\]
当 \(A=A_f\) 时，分子在每颗原有效素是 \(p\) 的倍数。确切地，(3) 把括号内化为一条异组奇主元或其倒数，乘 \((S_{X,j}S_f^e)^p\) 和有理 \(p^2\) 次幂。异组奇主元的普通符号逐素为零。由 (6) 及异组相位公式得
\[
 \boxed{\begin{aligned}
 K_a(A_f)&=\mathcal B_a+D_{b,a}/p,\\
 K_b(A_f)&=\mathcal B_b+D_{a,b}/p,\\
 K_c(A_f)&=\mathcal B_c-D_{b,c}/p+\Psi_{\mathfrak C_b}(V_2^{1/p})
 \end{aligned}}                                                     \tag{9}
\]
于 \(\mathbb F_p\)。这里 \(D_{Y,X}=\sum_{\ell\mid E_X}w_\ell[A_{Y,j}]_{2,\mathfrak q_\ell}\)，\(V_2=\lambda^{e e_2}\)。最后一项也直接用 \([V_2]_2/p\) 在原赋值恰含一层 \(p\) 的非有效侧素读取。中央的加号来自原线性根的 \(T_{c,j}/T_{b,j}\)。[异组有效 Gauss 行及中央修正](SECOND_CASE_LINEAR_CUSP_PHASE_COUPLING.md#3-任意浅素配置的联合二阶行)

若另一侧的非有效符号较易求，可在中央用 \(T_{c,j}T_{a,j}\)。因为 \(T_{a,j}T_{b,j}=\zeta^{-1/2}\)，\(\kappa_c\) 同乘 \(\zeta^{-1/2}\)。这对 \(K_c\) 的改变量为 \(-\frac12\sum_{\ell\mid E_c} w_\ell(\ell-1)/p^2=0\bmod p\)。于是中央右端也可写成 \(\mathcal B_c+D_{a,c}/p-\Psi_{\mathfrak C_a}(V_2^{1/p})\)，两种写法的相容性就是原线性稿的式 (5)。

实际 \(A_f\) 可换为任选的 \(k\) 权重主元 \(A^0\)，满足 (4) 的有效除子。用 \(U\) 表示全局单位张量群在 \(k\) 权重上的生成元；由单位定理，这一分量是秩一无挠 \(\mathbb Z_p\) 模。写 \(A_f=A^0U^u\)。对 \(T_{X,3},U\) 用普通互反，\(p\) 处由 \(T_{X,3}\) 开根消失，余下正好是 \(\Psi_{\mathfrak A_X}(U)=0\)。因此
\[
     \Xi_X=\frac1p\sum_{\ell\mid E_X}w_\ell[U]_{2,\mathfrak q_\ell}
\]
有定义，须先求和再除 \(p\)。任选的 \(A^0\) 也使 (8) 的分子总和可除以 \(p\)。二阶单位根的参照须在 (8) 和 \(\Xi_X\) 使用同一组。令 \(L_X\) 是 (9) 各行右端，则有
\[
 \bigl(K_X(A^0)-L_X\bigr)_{X=a,b,c}
                =e u\,(\Xi_X)_{X=a,b,c}\quad\text{于 }\mathbb F_p^3 .  \tag{10}
\]
式 (10) 可直接消去 \(u\)。若 \(\Xi\ne0\)，两向量的所有二阶子式须为零；若 \(\Xi=0\)，须逐行相等。浅素上的参照换支改变 (8) 与 \(e u\Xi_X\) 同一个量，故存在同一 \(u\) 的条件与参照无关。对于 \(B_{p-3}\not\equiv0\bmod p\)，也可用 \(p\) 局部值为一的规范有效主元，直接取 \(A_f=\prod_Y A_{Y,k}\)。这时 \(f=\prod_Y T_{Y,k}\)，且无须引入 \(u\)。

## 4. 线性式中的另一个固定单位

同一个归一化也直接读取线性尖点稿的 \(H'_X=\Psi_{\mathfrak C_X}(A_{X,2}/A_{X,1})\)。在每颗非有效素，\(A_{X,2}/A_{X,1}\) 与 \(T_{X,2}/T_{X,1}\) 之商是单位的 \(p\) 次幂。以 \(V_X^{(2,1)}\) 表示 (7) 中把权重三换为一后使用的固定单位，则
\[
       H'_X=\sum_{\ell\mid Z_X,\ v_p(w_\ell)=1}
             (w_\ell/p)\, [V_X^{(2,1)}]_{2,\mathfrak q_\ell}/p\pmod p.    \tag{11}
\]
这避免在非有效层计算 Gauss 和。两侧的线性整数根二阶行可由式 (11) 与原式 (9) 读取。上方坐标可采用任一事先选定且在各项中相同的参照。[线性式及 \(H'_X\) 的定义](SECOND_CASE_LINEAR_CUSP_PHASE_COUPLING.md#4-归一到本组支撑后出现实际整数根)

## 5. 核验与剩余命题

[复算程序](verify_quadratic_cusp_fixed_correction.py)核验固定首项的圆分单位公式及有限域相位、\(p=5\) 的实际二次根多项式在原尖点的完整首项，以及带重数互反的归一化计算。全称部分由 (1)–(10) 的尖点、开根和互反推导给出。

式 (9)–(10) 将所需非有效数据压缩到固定单位的少数普通符号，避开原整数根在第二圆分层的选择相位。若某组的 (9) 确定非零 \(\mathcal B_X\)，则原支撑必须含 (7) 指定的一层重数素。一般深度四仍须证明三行约束与原全局整数商式不相容。第一情形及更深第二情形的全称证明待完成。
