# 第二情形中指定外部素的两次开根与第一情形的 Bernoulli 升位

把本稿 (4) 的所有局部系数放进同一个多项式，所得微分方程将幂类秩的下界提高到所有 \(p\ge5\) 上的 \((p+1)/2\)，且在 Hilbert 类域上仍成立。[统一下界，第 5 节](FERMAT_DIFFERENCE_PRIME_REAL_CLASSES_AND_SPLITTING.md)

后续用三组实际 Jacobi 恒等式限制本稿每颗指定素上的全部共轭单位。两个根式通过以后还须满足反射关系；新稿给出 \(p=37\) 的具体剩余域反例、域次数下界和两组全局范数。[外部因子的逐素反射关系](FERMAT_THREE_REFLECTIONS_AT_DIFFERENCE_PRIMES.md)

后续由坐标根理想与外部理想比较得到全局互反公式 (7) 及权一精确赋值 (8)。[外部素的指定二次开根与第一情形圆盘计数](FERMAT_JACOBI_COMPARISON_AND_SMOOTH_DISK.md)

## 1. 原整数点给同一颗素的两个新开根条件

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(p\mid c,\ h=v_p(c)\)。记
\[
 F=\mathbb Q(\xi),\quad \xi=\zeta_p,\quad \beta=\sqrt[p]{2}>0,\quad
 K=F(\beta),\qquad H(D,A)=\Phi_p^{\rm h}(D,A).
\]
在 \((D,A)=(c,a),(c,b)\) 中至少有一对，其 \(H\) 含实际素幂 \(\ell^e\Vert H\)，且
\[
  \ell\nmid abcV,\quad \operatorname{ord}_\ell(D/A)=p,\quad
                     v_p(e)+v_p(\ell-1)\le h,\qquad
  V=(a^{2p}+b^{2p}+c^{2p})/2 .                                      \tag{1}
\]
两对的 **每颗** \(H\) 素因子都满足下面的开根条件。取 \(B\) 为余下坐标，则 \((B/A)^p=-2\bmod\ell\)，故 \(\ell\) 完全分裂于 \(K\)。在 \(K\) 中指定 \(\xi\mapsto D/A,\ \beta\mapsto-B/A\bmod\ell\) 的一次素 \(\mathfrak l\)。定义
\[
  R=\frac{\xi-\beta}{1+\xi},\quad S=\frac{p(1-\beta)}{1+\xi},\qquad
  L=K(\sqrt[p]{R},\sqrt[p]{S}).
\]
**定理 1.** \(\mathfrak l\) 完全分裂于 \(L/K\)，且 \([L:K]=p^2\)。对任何包含 \(K\) 的有限阿贝尔扩张 \(T/F\)，均有 \(L\cap T=K\)。因此，在这两组坐标中，至少一颗满足原重数上界的外部素还须通过这两个新条件。

证 (1)。\(H\) 的素因子均有阶 \(p\)：与 \(DA\) 互素，仅可能的非本原素 \(p\) 由 \(D/A=0\bmod p\) 排除。另外两坐标不可能消失，因为 \(B^p/A^p=-2\)，\(\ell=2\) 也无阶 \(p\)。在 \(D^p/A^p=1\) 处 \(V/A^{2p}=3\)，故与 \(V\) 分开。又 \(v_p(a+b)=ph-1\)，\(H(c,a)=a^{p-1}(1+c/a+O(p^{2h}))\)。对 \(b\) 同样展开，\(\log_p H(c,a)-\log_p H(c,b)\equiv2c/a\bmod p^{h+1}\)。故至少一项对数的赋值至多 \(h\)。将其按实际素重数展开得到 (1)。[原坐标的八颗外部素](FERMAT_REAL_CYCLOTOMIC_UNITS_AND_ORIGINAL_FACTORS.md)

指定剩余映射的存在由 \([K:F]=p\) 和两根满足定义方程得到，次数可在二上用 \(v(2)=1\) 检验。在 \(\mathfrak l\) 的剩余域里有 \(R=(D+B)/(A+D)\) 和 \(S=p(A+B)/(A+D)\)。这三个坐标和 \(D+B,\ A+D,\ p(A+B)\) 在原整数解上都是整数 \(p\) 次幂，且在此处均为单位。因此两个开根同时成立。\(1-\beta,\ \xi-\beta,\ 1+\xi\) 均为代数单位，前两者对 \(F\) 的范数为 \(-1\)，后者对 \(\mathbb Q\) 的范数为一，故没有分母例外。次数及交域见下节。[三个整数根的分解](FURTWANGLER_COFACTOR_CONGRUENCES.md)

还可在同一理想上保留 (1) 的全部重数。设
\[
       \mathfrak J=(D-\xi A,\ B+\beta A)\,\mathcal O_K .
\]
则 \(N_{K/F}\mathfrak J=(D-\xi A)\)，其绝对范数为 \(H(D,A)\)。事实上，\(D-\xi A\) 在 \(\ell\) 上选定唯一的 \(F\) 素，重数恰为 \(e\)；它在 \(K\) 上方的 \(p\) 颗素中，只有指定的 \(\mathfrak l\) 能整除 \(B+\beta A\)。而 \(N_{K/F}(B+\beta A)=A^p-D^p\) 在该 \(F\) 素的赋值也为 \(e\)，因为 \(D/A\) 的阶恰为 \(p\)。故 \(\mathfrak l\) 在 \(\mathfrak J\) 中也恰出现 \(e\) 次。特别地 \(\mathfrak J\) 的 Artin 符号在 \(L/K\) 中平凡。

## 2. 两个根式对圆分底域上所有阿贝尔扩张均独立

记 \(\sigma(\beta)=\xi\beta,\ \sigma|_F=1,\ \delta=\sigma-1\)。在 \(K^\times/K^{\times p}\) 中用加法记号，置 \(t=[1-\beta]\)。我们先证明
\[
                              \delta^2t\ne0.                           \tag{2}
\]
写 \(q=(2^{p-1}-1)/p\bmod p\)。若 \(q=0\)，则 \(2\) 在 \(\mathbb Q_p\) 是 \(p\) 次幂。选使 \(\beta=b\in\mathbb Q_p,\ b\equiv2\bmod p\) 的嵌入，令 \(\pi=\xi-1\)。计算 \((1-b\xi^2)(1-b)/(1-b\xi)^2\)，得 \(1-2\pi^2\bmod\pi^3\)。在 \(\mathbb Q_p(\xi)\) 中，剩余一的 \(p\) 次幂必为 \(1\bmod\pi^p\)，故 (2) 成立。

若 \(q\ne0\)，在 \(K\) 的 \(p\) 处取 \(\gamma=\beta-2\)。平移后二项式为 Eisenstein 多项式，\(\mathbb Q_p(\beta)\) 次数 \(p\) 全分歧，与次数 \(p-1\) 的圆分域合成后全分歧次数为 \(p(p-1)\)（分歧指数同时被二者整除）。归一化为 \(v(\gamma)=p-1,\ v(\pi)=p\)，则 \(s=\pi/\gamma\) 为均匀化元。写
\[
   \gamma^p=p C(\gamma),\quad \pi^{p-1}=-p J(\pi),\qquad
   \pi=-s^p C(\gamma)/J(\pi),
\]
其中 \(c_0=C(0)=(2-2^p)/p,\ c_1=C'(0)=-2^{p-1},\ J(0)=1\)。模 \(p\) 有 \(c_0=-2q,\ c_1=-1\)。置 \(C_k(X)=(X\,d/dX)^k\log(1-X)\)，\(k\ge1\) 时是有理函数。用 \(Y_k\) 表示 \(\delta^kt\) 的乘积代表元
\[
    Y_k=\prod_{j=0}^k(1-\beta\xi^j)^{(-1)^{k-j}\binom{k}{j}} .
\]
当 \(2\le k\le p-2\)，关于 \(\pi\) 的首项为 \(Y_k=1+C_k(\beta)\pi^k+O(\pi^{k+1})\)。可在形式参数 \(Z=\log(1+\pi)\) 中先对 \(\log(1-\beta e^{jZ})-\log(1-\beta)\) 作第 \(k\) 次差分，再取指数。次数至 \(k\) 的分母均素于 \(p\)，且 \(1-\beta\) 在当地是单位。令 \(d_k=C_k(2)\)。代入 \(\pi=-s^p C(\gamma)/J(\pi)\) 及 \(\gamma=\pi/s\)，便有
\[
 \begin{split}
 Y_k\equiv 1&+(-c_0)^k d_k s^{kp}\\
 &+(-c_0)^{k+1}\left(C_k'(2)+k(c_1/c_0)d_k\right)s^{(k+1)p-1}
                       \pmod {s^{(k+1)p}}.                            \tag{3}
 \end{split}
\]
项的顺序来自 \(v(\gamma)=p-1<v(\pi)=p\)，所以在 \(kp\) 以上只需保留 \(\gamma\) 的一次项。因 \((k+1)p\le p(p-1)\)，这个截断环同构于 \(\mathbb F_p[s]/(s^{(k+1)p})\)。其中的 \(p\) 次幂只有 \(p\) 的倍数次项。因此只要
\[
                         q d_{k+1}+k d_k\ne0\bmod p,                  \tag{4}
\]
就有 \(\delta^k t\ne0\)，这里用到 \(2C_k'(2)=d_{k+1}\)。具体地 \(d_2=-2,d_3=6,d_4=-26\)。若 \(k=2,3\) 的 (4) 同时失败，就有 \(6q=4,\ 26q=18\bmod p\)；消去 \(q\) 给 \(p\mid4\)。故至少一阶非零，\(\delta^3t\ne0\) 也蕴含 (2)。\(p=53\) 时确实有 \(6q=4\)，必须保留第三阶。

现在 \([R]=\sigma^{-1}t+[\xi]-[1+\xi]\)，\([S]=t+[p]-[1+\xi]\)。若 \(r[R]+u[S]\) 被 \(\sigma\) 固定，其差为 \(\delta(r\sigma^{-1}+u)t=0\)。因 \(\delta^p=0\)，若 \(r+u\ne0\) 括号是可逆群环元，与 (2) 矛盾；若 \(r+u=0,\ r\ne0\)，得到 \(-r\sigma^{-1}\delta^2t=0\)，也矛盾。故这两个类的张成空间没有非零的不变元，特别是它们线性独立。若某条对应的 \(p\) 次子扩张包含在阿贝尔 \(T/F\) 中，则它在 \(F\) 上 Galois，对应的 Kummer 直线在阶为 \(p\) 的 \(\sigma\) 作用下不变，从而逐点固定。由此得定理 1 的交域结论。[Kummer 配对及其 Galois 作用](https://www.math.ucla.edu/~sharifi/notes/algnum-ch09.html)

## 3. 共轭单位的独立数随指数增长

对每个 \(k\ge2\) 置
\[
        D_k=((k+1)d_{k+1}^2-k d_kd_{k+2})/4 .
\]
**定理 2.** \(D_k\) 是非零奇整数。若 \(k+3\le p,\ p\nmid D_k\)，则 \(\delta^kt\ne0\)，且任意 \(k\) 个不同的 \([1-\beta\xi^j]\) 在每个有限阿贝尔 \(T/F,\ K\subset T\) 中模 \(p\) 次幂仍独立。

证明。令 \(A_n=\sum_{j=0}^n j!\,{n\brace j}\) 为有序 Bell 数。\(n\ge1\) 时 \(j=1\) 贡献一，其余正项为偶数。由 \(\log(1-2e^z)=\mathrm{const}+z+\log(1-e^{-z}/2)\) 的复解析局部展开，
\[
   d_k=(-1)^{k+1}\sum_{r\ge1}r^{k-1}/2^r=(-1)^{k+1}2A_{k-1}
                  \qquad (k\ge2).
\]
末式由将 \(r^{k-1}\) 化成下降阶乘并对几何级数求导得到。因此 \(D_k=(k+1)A_k^2-k A_{k-1}A_{k+1}\) 为奇数。若 \(q\ne0\)，(4) 在 \(k,k+1\) 两阶同时失败会迫使 \(p\mid D_k\)。若 \(q=0\)，在上节的分裂局部嵌入中 \(Y_i=1+d_i\pi^i\bmod\pi^{i+1}\)，至少一个 \(i=k,k+1\) 有 \(d_i\ne0\bmod p\)。这同样给 \(\delta^k t\ne0\)。

非零组合 \(P(\sigma)t=\sum_{j\in I}u_j\sigma^jt\) 若 \(|I|\le k\)，则 \(P(1+X)\) 的消失阶至多 \(|I|-1\)，因为矩阵 \(\binom ji,\ 0\le i<|I|,\ j\in I\) 是非零标量乘 Vandermonde 行列式。故 \(\delta P(\sigma)t\ne0\)。上一节的 Kummer 直线论证再次说明该类不能在 \(T\) 中成为 \(p\) 次幂。此证也说明，定理 1 的正规闭包在 \(K\) 上的次数至少为 \(p^{k+1}\)，因为 \([S],\delta[S],\ldots,\delta^k[S]\) 独立。

对固定 \(k\) 只有有限个例外指数。还有粗显式界：\(A_n\le\sum_{j=1}^n j^n\le n^{n+1}\)，故 \(|D_k|\le (2k+1)(k+1)^{2k+2}\)。当 \(p\) 大于此界，所有上述结论自动适用。特别地，对充分大的 \(p\)，可取 \(k=\lfloor\log p/(4\log\log p)\rfloor\)。

## 4. 对有理素数的强制条件及其局部极限

即使只给定 \(\ell\) 在 \(K\) 完全分裂，定理 1 的两次开根仍是额外限制。取 \(L/\mathbb Q\) 的正规闭包，对完全分裂于 \(K\) 的有理素数使用 Chebotarev 密度定理。每个指定嵌入要求 Frobenius 在指数 \(p^2\) 的子群中，共至多 \([K:\mathbb Q]=p(p-1)\) 个共轭选择。并集的相对密度至多 \((p-1)/p\)。这个上界适用于第 1 节实际 \(H(c,a),H(c,b)\) 所需的取向。[Chebotarev 定理，Milne《Class Field Theory》](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

取更具体的底域
\[
 T_p=K\bigl(\zeta_{p^2},p^{1/p},(1+\xi^i)^{1/p}:1\le i<p\bigr).
\]
它在 \(F\) 上阿贝尔，在 \(\mathbb Q\) 上正规。令 \(\ell\) 完全分裂于 \(T_p\)，任选 \(\xi,\beta\) 的一个剩余嵌入，记 \(N_\ell\) 为使 \(1-\beta\xi^j\) 成为模 \(\ell\) 的 \(p\) 次幂的 \(j\in\mathbb F_p\) 的个数。更换嵌入只会仿射重排指标。写 \(D/A=\xi^i,\ B/A=-\beta\xi^j,\ i\ne0\)。因为底域已使 \(p,\xi,1+\xi^i\) 都在剩余域可开根，\(R,S\) 的条件等价于 \(j-i,j\) 两个不同指标都被计入。因此此类有理素数存在容许取向当且仅当 \(N_\ell\ge2\)。

**定理 3.** 对每个 \(p\) 先取有理素的条件自然密度，再令 \(p\) 遍历素数趋于无穷，则容许取向的相对密度趋于 \(1-2/e_{\rm nat}\)，其中 \(e_{\rm nat}=\exp(1)\)。

证明。取 \(M=T_p((1-\beta\xi^j)^{1/p}:j\in\mathbb F_p)\)。条件于在 \(T_p\) 全分裂，Chebotarev 在 \(\operatorname{Gal}(M/T_p)\) 上给均匀计数，对有理素数读出其共轭不变量 \(N_\ell\)。由定理 2，对任意固定 \(r\) 及所有充分大的 \(p\)，任取 \(r\) 个指定指标同时命中的比例为 \(p^{-r}\)。故 \(\mathbb E\binom{N_\ell}{r}=\binom pr p^{-r}\)。对零次命中用截断容斥，对一次命中先指定一个命中的指标、对其余各指标用截断容斥再求和。两者的上下界随截断阶增大各趋于 \(\sum_{r\ge0}(-1)^r/r!=e_{\rm nat}^{-1}\)。于是所求密度为 \(1-2/e_{\rm nat}\)。这里不要求对随 \(p\) 变化的域使用一致有效的素数定理。

容许取向还可实现**任意指定的正重数**。在 \(\mathbb Z_\ell\) 提升 \(\xi,\beta\)，置 \(A=1,\ D=\xi^i(1+\ell^e)\)，对 \(B^p=-1-D^p\) 选择模 \(\ell\) 余数为 \(-\beta\xi^j\) 的根。Hensel 引理给出 \(B\)，三个带相应 \(p\) 因子的坐标和也都可在当地开根。此时 \(v_\ell(\Phi_p(D))=e\)，因为仅匹配的本原单位根因子有正赋值。这是 \(\ell\) 处的模型；第二情形在有理素 \(p\) 的条件以及全局整数性还需由原点提供。对 \(p=5\)，素数 178501、185951 均在 \(T_p\) 完全分裂，前者只有一个指标命中，后者五个全中。因而相同的底域分裂条件确实给出两种结果。定理 3 不能推出原整数的素因子必落在被排除的部分。

## 5. 第一情形的第二位化为两个普通指标

沿用[区间和与类群字符稿式 (7)、(8)](FIRST_CASE_LERCH_EXTENSIONS_AND_CLASS_CHARACTERS.md)。令 \(f>2,\ p\nmid f\varphi(f),\ p\ge5\)，取导子 \(f\) 的非平凡偶特征 \(\psi\)，\(\omega\) 是 \(p\) 进 Teichmüller 特征，\(\chi=\psi\omega^{-1}\)。以下恒等式无需假定费马解。定义
\[
 B_* =B_{1,\chi},\qquad
 A_j=\big(1-\psi(p)p^{k-1}\big)B_{k,\psi}/k,\quad k=j(p-1),\quad j\ge1 .
\]
这些值在 \(p\) 整。对 \(\Delta A_j=A_{j+1}-A_j,\ x=1/(p-1)\)，有
\[
 \Delta^i A_j\in p^i\mathcal O,\qquad
 B_*=\sum_{i\ge0}\binom{x-1}{i}\Delta^i A_1.                         \tag{5}
\]
特别地
\[
       (p-1)B_*\equiv3B_{p-1,\psi}-B_{2p-2,\psi}\pmod {p^2}.          \tag{6}
\]
因此在上一稿第一情形强迫 \(B_*=0\bmod p\) 的每条本原偶字符上，要读第二位，只需这两个指标。若能从原点证明第二位也消失，就须有 \(B_{2p-2,\psi}=3B_{p-1,\psi}\bmod p^2\)。

证明。给定精度 \(p^r\)，选 \(c>0\) 同时满足 \(c\equiv1\bmod p^r,\ (c,f)=1,\ \psi(c)\ne1\)。因为特征阶素于 \(p\)，\(1-\psi(c)^{-1}\) 为单位。取 \(M=fp^n\)，在 \(1\le a<M,(a,fp)=1\) 上以 \(b=ca-M\lfloor ca/M\rfloor\) 作置换。对固定 \(k=j(p-1)\) 展开 \(b^k\)，得到
\[
 (c^k-\psi(c)^{-1})\frac{\sum_a\psi(a)a^k}{kM}
  =c^{k-1}\sum_a\psi(a)\lfloor ca/M\rfloor a^{k-1}+o(1)
 \quad(n\to\infty)
\]
其中趋零按 \(p\) 进赋值；二次及以上项含 \(M\)，\(k,c\) 固定。左侧的分数趋于 \(A_j\)。具体地，先含入 \(p\mid a\) 的项，按模 \(f\) 分组，把每组的幂和写为 \(\big(B_{k+1}(p^n+a_0/f)-B_{k+1}(a_0/f)\big)/(k+1)\) 乘 \(f^k\)，除以 \(M\) 后常数项正是 \(B_{k,\psi}\)；删去 \(p\) 的倍数便给 Euler 因子。对 \(k=1\) 改用 \(\chi\)，同一置换的分数恰为 \(B_*\)，因为每个全周期的字符和为零。

故模 \(p^r\)，对任何固定有限组 \(j\) 取足够大的同一个 \(n\)，\(A_j\) 及 \(B_*\) 都由同一组整数权 \(\lfloor ca/M\rfloor\psi(a)/(1-\psi(c)^{-1})\) 分别配 \(a^{-1}y^j\) 及 \(\omega(a)^{-1}=a^{-1}y^x\) 得到，这里 \(y=a^{p-1}\in1+p\mathbb Z_p\)。第 \(i\) 个差分给乘子 \((y-1)^i\)，而 \(y^x=y\sum_i\binom{x-1}{i}(y-1)^i\)。截断到 \(i<r\) 即得 (5)，并证明了整性。模 \(p^2\)，\(x-1\equiv-2\bmod p\)，故 \(B_*=3A_1-2A_2\bmod p^2\)。去掉已为零的 Euler 修正即得 (6)。

个别字符在第一位消失仍可保留第二位。表中 \(\psi(a)=(f/a)\) 为 Kronecker 特征，各值按模 \(p^2\) 取最小非负代表。

| \(f\) | \(p\) | \(B_{p-1,\psi}\) | \(B_{2p-2,\psi}\) | \(B_*\) |
|---:|---:|---:|---:|---:|
|8|13|0|91|91|
|8|31|620|434|496|
|24|7|28|7|21|

第一行甚至在低指标已经被 \(p^2\) 整除时仍有 \(v_p(B_*)=1\)。这些是对单条字符推理的检验。第二情形的原整数素支撑还需跨素关系或严格下降，第一情形的高一位还需原费马方程的额外输入。

## 6. 两组实际素重数在权一射线塔中的精确消去

定理 1 的新根式在指定素上分裂。原坐标还在另一座固定的阿贝尔塔中给出非零值，而且两个不同支撑的加权和在更深一位可以精确比较。记 \(\Delta_F=\operatorname{Gal}(F/\mathbb Q)\)，\(e_\omega=(p-1)^{-1}\sum_{d=1}^{p-1}\omega(d)^{-1}\sigma_d\in\mathbb Z_p[\Delta_F]\)，令 \(g=e_\omega(\xi^{-1})\)。取理想的 Artin 映射符号和一个 \(\mathbb Z_p\) 坐标，使对主理想的归一化为
\[
             \Lambda((w))=-\,e_\omega\log_p w/(p g),\qquad v_p(w)=0 . \tag{7}
\]
这是 \(F\) 上仅在 \(p\) 分歧的最大阿贝尔 pro-\(p\) 扩张的权一商，该商同构于 \(\mathbb Z_p\)。

核实 (7)。普通类群的 \(p\) 部在 \(\omega\) 权为零：整 Stickelberger 消去子 \(2p\theta_p=2\sum_{d=1}^{p-1}d\,\sigma_d^{-1}\) 属于 Stickelberger 理想，在此权的标量为 \(-2\bmod p\)。沿 \(\pi=\xi-1\) 的各次幂取射线类群逆极限，由射线正合列，所需的商即当地主单位的权一分量除以全局单位闭包的这一分量。任一全局单位与其复共轭之比为单位根（各复嵌入绝对值一），故其奇部只贡献扭结。当地 \(U_1=\mu_p U_2\)，因为 \(\xi\) 生成 \(U_1/U_2\)；对数在 \(U_2=1+\pi^2\mathcal O\) 上同构到 \(\pi^2\mathcal O\)。\(\mu_p\) 全来自全局。作为 \(\mathbb Q_p[\Delta_F]\) 模，当地加法域为正则表示（正规基定理），所以 \(\omega\) 权是 \(\mathbb Q_p g\) 的一条线。展开 \(\sigma_d(\xi^{-1})\equiv1-d\pi\bmod\pi^2\)，得 \(v_\pi(g)=1\)。与 \(\pi^2\mathcal O\) 相交恰为 \(pg\mathbb Z_p\)。这证明 (7) 的整性、满射性及 \(\mathbb Z_p\) 坐标的规范化。该塔第一层为 \(F(\sqrt[p]{p})\)：此非平凡循环扩张仅在 \(p\) 分歧，Galois 群属 \(\omega\) 权，故必为此商唯一的 \(p\) 次层。[Stickelberger 理想](https://annals.math.princeton.edu/1978/108-1/p05) · [射线类域及局部互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

写 \(\mathfrak a_A=(c-\xi A),\ A=a,b,\ z_A=c/A\)。由 \(e_\omega(\xi^{-n})=\omega(n)g\)（\(p\nmid n\)）以及 \(e_\omega(1)=0\)，得到精确收敛式
\[
    \Lambda(\mathfrak a_A)
     =\frac1p\sum_{\substack{n\ge1\\p\nmid n}}
                         \frac{\omega(n)}{n}\,z_A^n.                  \tag{8}
\]
这里 \(c-\xi A=-\xi A(1-z_A\xi^{-1})\) 中的根单位及有理因子均被投影对数杀去。首项给 \(v_p(\Lambda(\mathfrak a_A))=h-1\)。更强地，由 \(v_p(z_a+z_b)=h+ph-1\) 和 \(h\ge3\) 得
\[
 \begin{aligned}
   \Lambda(\mathfrak a_a)-\Lambda(\mathfrak a_b)&\equiv2z_a/p
                                             \pmod {p^h},\\
   \Lambda(\mathfrak a_a)+\Lambda(\mathfrak a_b)&\equiv
                         \omega(2) z_a^2/p \pmod {p^{2h}}.             \tag{9}
 \end{aligned}
\]
故差、和的赋值分别**恰为 \(h-1,\,2h-1\)**。这两组理想的有理素支撑互不相交。若有共同素 \(\ell\)，则 \(a^p=b^p=c^p\ne0\bmod\ell\)，只能有 \(\ell=3\)，与阶 \(p\) 矛盾。

具体地，对每个 \(A=a,b\)，记 \(\mathfrak q_{\ell,A}\) 为 \(\xi\mapsto c/A\bmod\ell\) 选定的 \(F\) 素。每项 \(\Lambda(\mathfrak a_A)\) 都是
\[
       \sum_{\ell\mid H(c,A)}
              v_\ell(H(c,A))\,\Lambda(\mathfrak q_{\ell,A}).
\]
因此**两个互素支撑各有一颗实际素**满足
\[
 v_p(v_\ell(H(c,A)))+v_p(\Lambda(\mathfrak q_{\ell,A}))\le h-1.      \tag{10}
\]
该素在权一塔第 \(h\) 层不完全分裂，同时其指定 \(K\) 素在定理 1 的两个根式上完全分裂。定理 1 与本节的正合列保证两个条件可在不同扩张上同时检验。(1) 的圆分剩余次数界与 (10) 可能由不同的素实现。(9) 把所有实际重数组合到同一坐标中；是否能从较小整数根进一步迫使该和在第 \(2h\) 层消失，仍是一个具体的全局缺口。

在首个非正则指数 \(p=37\)，素数 11471、13099 都使 \(2\) 成为 37 次幂，且均不在权一塔第一层分裂。分别以 \((\xi,\beta)=(1305,43),(3584,142)\) 标记剩余嵌入。遍取 \((i,j)\in\mathbb F_{37}^\times\times\mathbb F_{37}\)，要求 \(R,S\) 在取向 \((\xi^i,\beta\xi^j)\) 上同时为 37 次幂，前者恰有一组 \((31,14)\)，后者一组也没有。这两个有理素用于检验取向判据，未假定它们来自整数反例。

**有限层相容性。** 对固定 \(p\) 和任意 \(s\ge1,\ t\ge2\)，给定权一塔第 \(s\) 层的任意值 \(u\in\mathbb Z/p^s\)，以及任意 \(v\in1+p\mathbb Z/p^t\)，有无穷多不同的有理素 \(\ell\) 允许一个指定的剩余嵌入，使两根式在该嵌入同时分裂、\(\Lambda(\mathfrak q)=u\bmod p^s\)、\(\ell=v\bmod p^t\)。

事实上，记权一塔第 \(s\) 层为 \(F_s\)。它与 \(F(\mu_{p^t})\) 在 \(F\) 以上交平凡，因为两者的任一共同 \(p\) 次子域须兼具 \(\omega\) 与平凡字符。其合成仅在 \(p\) 分歧，故与在二上分歧的 \(K/F\) 也交平凡。记三个域的合成为 \(T\)。则 \(T/F\) 阿贝尔，\(\operatorname{Gal}(T/K)\) 容许独立指定 \(u,v\)。由定理 1，\(L\cap T=K\)，所以在 \(LT/K\) 可同时取对 \(L\) 恒等而对 \(T\) 为指定值的自同构。延拓到对 \(\mathbb Q\) 的正规闭包，由 Chebotarev 可取一颗上方素的 Frobenius 恰为该延拓，给出断言。

这些素数还能承载任意有限组彼此相容的**当地坐标**。固定 \(\ell\) 并取与所选嵌入匹配的 \(p\) 次单位根 \(\xi\) 和二的根 \(\beta\)。给定 \(e\ge1\)，取 \(d=\xi(1+\ell^e)\)，提升 \(b^p=-1-d^p,\ b\equiv-\beta\bmod\ell\)，置 \(A=1/(1+d),\ D=dA,\ B=bA\)。此时 \(D+A=1\)，另两个带扭因子的和 \(D+B,\ p(A+B)\) 的剩余恰为 \(R,S\)，由 Hensel 引理可开根。并有 \(D^p+A^p+B^p=0,\ v_\ell H(D,A)=e\)。可为两组取向指定不同素，各自从 (8) 的右侧指定其 \(u\) 至任意有限层，例如取 \(e=1,\ v=1+p\)。这同时实现 (9) 的两个读数作为局部 Frobenius 的和与差。还可给定 \(p\) 处的一组实际局部坐标：取 \(a=1,\ c=p^h,\ b=-(1+c^p)^{1/p}\)，以二项级数取主根。\(a+c,\ b+c\) 在 \(\mathbb Q_p\) 是 \(p\) 次幂，因为分别是 \(1,-1\bmod p^h\)，而 \(p(a+b)=-c^p(1+O(p^{ph-1}))\) 也可开根。对这些有限处的坐标和小根同时用中国剩余定理，可达任意指定的有限精度。这里复现的是选定素和选定字符值，所得整数的 \(H\) 可能还有其他素因子。若要从 (9) 导出反证，仍须使用**全部**素幂确实出自同一主理想的条件。

[复算程序](verify_fermat_second_radical_and_bernoulli_digits.py) 从截断环中的乘积直接复算 (3)，检查两种底域分裂素的剩余条件，以有理 Bernoulli 多项式与模 \(p^4\) 的字符分子分别计算 (5) 的前三位，并用圆分商环中主单位的整数次幂核验 (8)、(9)。
