# 第二情形 Barlow 互补范数的整体约束

从[中点的 Barlow 根域转移](SECOND_CASE_MIDPOINT_BARLOW_TRANSFER.md)得到的三个互补理想，可用三个明确的整数范数统一表示。本页证明两组 Barlow 比值在特征零的单位根相位刚性，进而控制不同互补范数的公共素因子。再比较三个实际带重数的圆分 Artin 和，得到至少两块在一个指定的有限圆分层上非零。这里的非零结论作用在圆分方向，普通奇类还需其他检测。

## 1. 两个 Barlow 比值的单位根相位

设 \(p\ge5\)、\(E=\mathbb Q(\zeta_{3p})=\mathbb Q(\zeta,\omega)\)，其中 \(\zeta\) 为本原 \(p\) 次单位根，\(\omega\) 为本原三次单位根。定义
\[
 F_p(M,N)=(M+N-1)^p+(1+N-M)^p+(1+M-N)^p .
\]
这是将三坐标用三条两两之和表示后所得的费马式。若 \(S_a=b+c,\ S_b=a+c,\ S_c=a+b\) 且 \(S_a\ne0\)，则
\[
 F_p(S_b/S_a,S_c/S_a)=\frac{2^p(a^p+b^p+c^p)}{S_a^p}.
 \tag{1}
\]
**单位根结论。** 对 \(M,N\in\mu_{3p}\)，\(F_p(M,N)=0\) 恰当 \(\{M,N\}=\{\omega,\omega^2\}\)。

证明。选 \(E\) 的一个 \(p\) 上完备化，令 \(\lambda=1-\zeta\)，\(v_\lambda(\lambda)=1\)。若 \(F_p=0\)，初次约化给 \((1+\bar M+\bar N)^p=0\)。因为 \(\bar M,\bar N\) 都是三次单位根且 \(p\ne2,3\)，这迫使它们是两个不同的本原三次根。必要时交换 \(\omega,\omega^2\)，写 \(M=\omega\zeta^i,\ N=\omega^2\zeta^j\)。把式 (1) 的三个有理线性表达除以 2，则对应坐标为 \((-1,-\omega,-\omega^2)\) 加上
\[
 \frac12(\delta+\epsilon,\ -\delta+\epsilon,\ \delta-\epsilon),
 \qquad \delta=\omega(\zeta^i-1),\quad\epsilon=\omega^2(\zeta^j-1).
 \tag{2}
\]
若 \(p\equiv2\bmod3\)，展开到 \(\lambda^p\)。只需保留 \(p\) 倍的线性项和三个增量的 \(p\) 次幂。前者除去 \(\lambda^p\) 后用 \(p/\lambda^{p-1}\equiv-1\)，得到 \(-(\bar\omega^2 i+\bar\omega j)\)。后者给 \(-(\bar\omega^2 i+\bar\omega j)/2\)，因为 Frobenius 交换两个三次根。故
\[
        \frac{2^{-p}F_p(M,N)}{\lambda^p}
          \equiv-\frac32(\bar\omega^2 i+\bar\omega j)\pmod\lambda .
 \tag{3}
\]
两根在 \(\mathbb F_p\) 上线性无关，故若 \(i,j\) 不全为零，\(v_\lambda(F_p)=p\)。

若 \(p\equiv1\bmod3\)，令 \(s=-\lambda-\lambda^2/2-\lambda^3/3-\lambda^4/4\)，取到所需精度的形式参数。记
\[
 d(s)=\omega(e^{is}-1),\quad e(s)=\omega^2(e^{js}-1),\quad
 P=d(s)+e(s),\quad Q=d(s)-e(s).
\]
这里 \(i,j\) 是整数相位，指数与对数均只作四阶形式展开。对 (2) 的三个坐标除以各自常数项再取对数，按常数的 \(p\) 次幂加权，得到
\[
 \begin{aligned}
 J(s)&=-\log(1-P/2)-\omega\log(1+\omega^2 Q/2)
                       -\omega^2\log(1-\omega Q/2)\\
 &\equiv P/2+(P^2-Q^2)/8+
          \bigl(P^3+(\omega^2-\omega)Q^3\bigr)/24+
          (P^4+2Q^4)/64\pmod{s^5}.
 \end{aligned}                                                    \tag{4}
\]
由 \((1-\lambda)^p=1\) 得 \(p/\lambda^{p-1}\equiv\lambda/s\bmod\lambda^4\)。在 \(2^{-p}F_p\) 中，1 至 4 次的增量项模 \(\lambda^{p+4}\) 恰给 \(pJ(s)\)，中间更高次项进入模数。三个纯 \(p\) 次增量项除去 \(\lambda^p\) 后只保留各自线性项系数的 \(p\) 次幂。其和同余于 \(-J'(0)\bmod\lambda^4\)：这些系数在 \(\mathbb Q(\omega)\) 的 \(p\) 上完备化中，一次 Frobenius 同余已有 \(v_\lambda\ge p-1\)，而 \(p\ge7\)。代入得到
\[
       \frac{2^{-p}F_p(M,N)}{\lambda^p}
             \equiv \frac{J(s)}{s}-J'(0)\pmod{\lambda^4}.
 \tag{5}
\]

由 (4)，\(J\) 的二次项系数为 \(\omega(i+\omega^2j)^2/4\)，三次项系数恒为零。若二次项在剩余域非零，(5) 给 \(v_\lambda(F_p)=p+1\)。若它为零，则 \(i=-\bar\omega^2j\) 于 \(\mathbb F_p\)。沿该方向，(4) 的四个加数对四次项的系数依次是
\[
 -\bar\omega j^4/48,\qquad
 5\bar\omega j^4/24,\qquad
 -3\bar\omega j^4/8,\qquad
 11\bar\omega j^4/64.
\]
它们的和是 \(-\bar\omega j^4/64\)。一次约化为零的二次项系数实际含 \(p\)，因其属于底域 \(\mathbb Q(\omega)\)。因此非零相位在此方向满足 \(v_\lambda(F_p)=p+3\)。这排除了所有非零相位。零相位给三个立方单位根成比例，直接满足费马式。

## 2. 三个完整互补范数及其交叠

沿用[中点范数的记号](SECOND_CASE_MIDPOINT_PHASE_RAY.md#2-整条线的范数及实际重数)，令 \(A_a=a^2-bc,\ A_b=b^2-ac,\ A_c=c^2-ab\)，\(D=\gcd(a+b+c,b^2+bc+c^2)\)，\(N_C=A_C/D\)。按 \(a,b,c\) 中点分别取整数对
\[
          (U_C,V_C)=(S_c,S_b),\ (S_c,S_a),\ (S_b,S_a) .
\]
定义正整数
\[
 C_C=\Phi_{3p}^{\rm h}(U_C,V_C),\qquad W_C=C_C/N_C .
 \tag{6}
\]
由该稿的重数结论，\(N_C\) 是 \(C_C\) 的整除因子且与商 \(W_C\) 互素。事实上 \(H'_C=\Phi_3^{\rm h}(U_C,V_C) C_C\)，每颗 \(N_C\) 素数的选中比例在模 \(\ell\) 下恰有阶 \(3p\)，所以整个赋值都落在 \(C_C\)。对 \(c\) 中点，若 \(u^p=a+c,\ v^p=b+c\)，则 \(C_c=\Phi_{3p^2}^{\rm h}(u,v)\)。

\(W_C\) 正是[互补理想 \(\mathfrak V_*\)](SECOND_CASE_MIDPOINT_BARLOW_TRANSFER.md#3-从整数线性根提升中点保留全部重数)取绝对范数所得的整数。因为其中 (5) 的生成元取全圆分范数给 \(C_C\)，而剥去的中点理想绝对范数为 \(N_C\)。\(C_C\) 是 \(p\) 单位。对 \(a,b\) 中点，\(U_C/V_C\equiv0\bmod p\)，对 \(c\) 中点则同余于 \(-1\)。模 \(p\) 的 \(\Phi_{3p}(X)\) 是 \((X^2+X+1)^{p-1}\)，两个值均非零。\(C_C\) 也避开 3，因为模 3 的 \(\Phi_{3p}\) 是 \(\Phi_p^2\)，其齐次式在非零模 3 的坐标对上不消失。所有素因子 \(\ell\) 都满足 \(\ell\equiv1\bmod3p\)。\(C_c\) 的素因子另满足 \(\ell\equiv1\bmod3p^2\)。

令 \(M'_p\) 为所有以下非零整数的最小公倍数。对 \((M,N)\in\mu_{3p}^2\setminus\mu_3^2\)，取 \(\lvert N_{E/\mathbb Q}F_p(M,N)\rvert\) 的去 \(p\) 部分。则对任意两个不同中点
\[
                            \gcd(C_C,C_{C'})\mid M'_p .           \tag{7}
\]
所以同一界也适用于两个互补范数 \(W_C,W_{C'}\) 的公因子。证明是若 \(\ell^e\) 整除两个 \(C_C\)，三个 \(S\) 都是 \(\ell\) 单位，因为各对 \(S\) 在 \(p\) 外互素。两条比例属于 \(\mu_{3p}\) 模 \(\ell^e\)，由其乘法关系，\(S_b/S_a,S_c/S_a\) 也属于这个集合。至少一个 \(p\) 相位非零，否则三条比例都只能有阶整除 3。选择 \(\ell\) 上的一个 \(E\) 素处后，模 \(\ell^e\) 的比例分别唯一提升到 \(M,N\in\mu_{3p}\)。由 (1)，该素处分支整除 \(F_p(M,N)\) 到深度至少 \(e\)。第 1 节证明后者非零，故可取范数，得到 (7)。还可逐个限制 \(\ell^e\le(3^{p+1})^{2(p-1)}\)，因为每个嵌入下三条线性表达的模都至多 3。

## 3. 与整个原低次数余项的重叠

对每个中点重排原坐标为 \((A,B,C)\)，其中 \(C\) 是中点。令 \(R_0\) 为[原零纤维的低次数根多项式](SECOND_CASE_ZERO_FIBER_PHASE_ARRAY.md#1-两点比较给出精确的相位)，\(R_0^{[p]}(X)=\prod_{\theta:R_0(\theta)=0}(X-\theta^p)\)。设
\[
 P_p(X)=R_0^{[p],{\rm h}}((1-X)^p,X^p),\qquad
 H_{0,C}=R_0^{[p],{\rm h}}(B^p,C^p).
\]
此处 \(H_{0,C}\) 保留整个原低次数项的真实重数。令 \(R_* \in \mu_{3p}\setminus\mu_p\)。多项式 \(f_{R_*}(X)=(R_*-X)^p+(1-X)^p+X^p\) 与 \(P_p\) 没有公共根。事实上，公共根 \(T\) 不能为零，因为 \(f_{R_*}(0)=R_*^p+1\) 为单位。设某低次数根为 \(\theta\)。由 \(P_p(T)=f_{R_*}(T)=0\)，用 \(B/C=(1-T)/T,\ A/C=(R_*-T)/T\) 表示两比例，则
\[
    B/C=\theta\zeta^j,\qquad A/C=-(1+\theta)\zeta^i
\]
对某些 \(i,j\) 成立。因此比例条件 \((A+C)/(B+C)=R_*\) 给
\[
                    \theta=\frac{1-\zeta^i-R_*}{\zeta^i+R_*\zeta^j}.
 \tag{8}
\]
分母非零，因为 \(R_*\) 具有奇数阶。式 (8) 会给 \(\theta\in E\)，而[低次数根的三次子域](SECOND_CASE_ZERO_FIBER_ORIENTED_RESOLVENTS.md#1-单个纤维的群恰为-s_3)表明 \([K(\theta):K]\) 被 3 整除。这与 \([E:K]=2\) 矛盾。

令 \(M''_p\) 为所有 \(\lvert N_{E/\mathbb Q}\operatorname{Res}(P_p,f_{R_*})\rvert\) 的去 \(p\) 部分的最小公倍数。则
\[
                           \gcd(C_C,H_{0,C})\mid M''_p.           \tag{9}
\]
确切地说，若 \(\ell^e\) 整除左侧，取 \(V=B+C,\ R=(A+C)/V,\ T=C/V\)。\(V\) 是 \(\ell\) 单位。选取 \(R_* \in \mu_{3p}\setminus\mu_p\) 使 \(R\equiv R_*\bmod\mathfrak q^e\)，从而两个多项式在 \(T\) 的值都被 \(\mathfrak q^e\) 整除。整系数 Bézout 结果式恒等式给出保重数的整除。这个推导也覆盖多根模 \(\ell\) 重合的情况。

这里的结果式还能按低次数根写成乘积
\[
 \operatorname{Res}(P_p,f_{R_*})
    =\prod_{\theta}\prod_{i,j\in\mathbb F_p}
             \big((R_*\zeta^j+\zeta^i)\theta+R_*-1+\zeta^i\big).
 \tag{10}
\]
证明是把 \(P_p\) 分为 \(1-X-\theta\zeta^j X\)，在其根 \(X=(1+\theta\zeta^j)^{-1}\) 处求 \(f_{R_*}\)，并用 \((1+\theta)^p=1+\theta^p\)。首项系数正好清除分母，总符号为 \(+1\)，因为 \(\deg R_0\) 是偶数。

式 (10) 在 \(p\) 上其实总为单位。令 \(f(T)=(T^p-(1+T)^p+1)/p\)。模 \(p\) 的导数为 \(T^{p-1}-(1+T)^{p-1}\)。在本原三次根处，若 \(p\equiv2\bmod3\)，导数非零。若 \(p\equiv1\bmod3\)，导数为零而二阶导数非零。因此模 \(p\) 的两个三次根的重数与 \(R_0\) 定义时剥去的次数相同，\(R_0\) 在这两个根处均非零。模 \(\lambda\) 考察 (10) 的任一因子，可能使之为零的唯一 \(\bar\theta\) 是 \(-\overline R_* /(1+\overline R_*)=\overline R_*^2\)，而这是本原三次根，已被排除。

## 4. 真实互补支撑的加权圆分 Artin 和

取 \(r=v_p(c)\ge2,\ t=c/a,\ s_0=a+b\)，于是 \(v_p(t)=r,\ v_p(s_0)=pr-1\)。用 \(\log_p\) 表示杀去 Teichmüller 部分的 \(p\) 进对数。模 \(p^{r+1}\)，三个完整互补范数满足
\[
 \begin{aligned}
 \log_p W_a&\equiv L-3t,\\
 \log_p W_b&\equiv L+3t,\\
 \log_p W_c&\equiv L,\qquad L=2(p-2)\log_p a+\log_p D .
 \end{aligned}                                                     \tag{11}
\]
证明。写 \(\Phi_{3p}^{\rm h}(U,V)=V^{2(p-1)}\Omega((U/V)^p,1)/\Omega(U/V,1)\)。在 \(a,b\) 两个中点 \(U=s_0\)，故对数分别等于 \(2(p-1)\log_p(a+c)\) 和 \(2(p-1)\log_p(b+c)\) 模 \(p^{r+1}\)，即 \(2(p-1)\log_p a\mp2t\)。在 \(c\) 中点，令 \(\varepsilon=1+(a+c)/(b+c)\)，则 \(\varepsilon\equiv-2t\)。\(\Omega(-1+\varepsilon,1)=1-\varepsilon+\varepsilon^2\)，其对数为 \(-\varepsilon\)，而 \(1+(-1+\varepsilon)^p\) 已进入 \(p^{r+1}\)。所以 \(\log_p C_c\equiv2(p-1)\log_p a\)。另一方面 \(A_a,A_b,A_c\) 的对数分别为 \(2\log_p a+t,\ 2\log_p a-t,\ 2\log_p a\)。代入 \(W_C=C_CD/A_C\) 得 (11)。

由 (11)，三个 \(\log_p W_C\) 的两两差都恰有 \(p\) 赋值 \(r\)。所以至少两个完整互补范数各含一个真实素因子 \(\ell\) 满足
\[
                v_p\big(v_\ell(W_C)\big)+v_p(\ell-1)\ \le\ r .
 \tag{12}
\]
理由是对应的 \(\log_p W_C=\sum_\ell v_\ell(W_C)\log_p\ell\) 在模 \(p^{r+1}\) 非零，而每颗素数 \(\ell\equiv1\bmod p\)。这也是两个互补理想在 \(\mathbb Q(\zeta_{p^{r+1}})/\mathbb Q(\zeta_p)\) 中的完整、保重数的圆分 Artin 和非零。这里的 \(W_C\) 是固定一条非零相位的绝对范数。

式 (7)、(9)、(11) 一起约束了真实互补支撑的交叠和加权圆分值。仍需确定奇权重的普通 Artin 比较量。第二情形的严格下降和第一情形的一般论证仍未闭合。

## 5. 有限复算

对 \(5\le p<98\) 的 23 个素数，在 \(\mathbb Z[\zeta,\omega]\) 中直接求 \(F_p(\omega\zeta^i,\omega^2\zeta^j)\)，再换到 \(\lambda\) 基读出赋值。对非零相位，核对了 31824 个深度 \(p\)、66840 个深度 \(p+1\) 与 1032 个深度 \(p+3\) 的位置。零相位的两个立方根之比由精确整系数运算代入。另在 \(p=11,13,17,19,23\) 的有限域共比较了 396 个直接结果式与 (10) 的相位乘积。在 \(p=5,7,11,13,17,19,23,31,37\) 和 \(r=2,3,4\) 的 \(p\) 进模型中直接计算齐次圆分多项式，核对了 (11) 的 8100 个两两深度。

固定例外可以在有限域中出现。取 \(p=5,\ell=811,\zeta\mapsto212,\omega\mapsto680\)，选择 \(M=\zeta^2\mapsto339,\ N=\omega\zeta^4\mapsto753\)。由 (1) 的三个线性表达得到一个模 \(811\) 的费马点，\(a,b\) 两块的 \(C_C\) 都为零而相应 \(A_C\) 是单位。\(F_5(M,N)\) 的绝对范数为 \(405087479384671\)，可被 \(811\) 整除。这是用于核对固定例外的局部模型。

第三个 Barlow 因子可用于按根转移真实互补支撑。逐分支的双根范数、局部重数和 Hilbert 类域交域见[分支双根稿](SECOND_CASE_BARLOW_BRANCH_KUMMER.md)。

式 (12) 给出的两个取向与其他三个圆分因子的取向必有交。在 5≤p≤71，这将四种阶的素同时定位到避开整个 V 的同一整数。[固定取向的四素定理](FERMAT_SIDE_ROOT_LAYERS_AND_EXTERNAL_PRIMES.md)
