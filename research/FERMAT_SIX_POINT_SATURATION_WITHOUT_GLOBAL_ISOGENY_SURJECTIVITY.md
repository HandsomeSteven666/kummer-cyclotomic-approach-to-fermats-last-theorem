# 六点饱和的余同源证明与两个尖点行列式

设 \(p\ge37,\ e=p-1,\ H=v_p(c)\ge3\)，且本原非零整数满足 \(a^p+b^p+c^p=0\)。取分支权 \(u,v,w\in\mathbf F_p^\times\)，\(u+v+w=0\)，写
\[
 R=uvw,\quad S=uv+vw+wu,\quad \Delta=(u-v)(u-w)(v-w).
\]
以下固定 \(S\Delta\ne0\) 的一个商 \(J=\operatorname{Jac}(y^p=t^u(1-t)^v)\)。写 \(X_\sigma=f_*\sigma_*[(a:b:c)-(1:-1:0)]\)，共六列。**本稿独立复核。** 其有理无挠饱和格的六个 \(p\) 主初等因子的指数都至多 \(H-1\)；饱和格在野素有六个第一形式邻域 \(P^1\) 中的本原代表。证明中两次用余同源替代逐点的全局除法，故得界时无须计算第二核的全局上同调。这里的界为 \(H-1\)；先前在五维子空间中取得的更小条件上界另有输入。[被复核的六点饱和定理](FERMAT_SATURATED_SIX_POINTS_IN_THE_FIRST_WILD_PICARD_GROUP.md)

## 1. 野素首行与当地挠点

令 \(F=\mathbf Q_p,\ K_p=F(\zeta_p),\ \lambda=\zeta_p-1\)。有
\[
                J(F)[p^\infty]=J(\mathbf Q)[p^\infty]=J[\lambda]=\langle L\rangle .
                                                               \tag{1}
\]
这里可独立排除高阶挠点。\(J[p]\) 的 \(\lambda\) 滤过在惯性上的商特征是 \(1,\omega^{-1},\ldots,\omega^{1-e}\)。其平凡特征只出现一次，而有理分歧尖点差 \(L\) 已实现这一维。若 \(J(F)\) 有阶 \(p^2\) 的点，在 \(K_p\) 上它的 \(\lambda\) 阶至少 \(e+1\)。圆分 Tate 模是秩一 \(\mathbf Z_p[\zeta_p]\)-模，故每个 \(\sigma\in G_{K_p}\) 的标量 \(\rho(\sigma)\) 都模 \(\lambda^{e+1}\) 等于一。极化的 Weil 配对给 \(\kappa(\sigma)=\rho(\sigma)\overline{\rho(\sigma)}\)，而 \((\lambda^{e+1})\cap\mathbf Z_p=p^2\mathbf Z_p\)。这将迫使 \(\mu_{p^2}\subset K_p\)，与分歧次数矛盾。于是 \(\langle L\rangle\cap pJ(F)=0\)。[Greenberg，第 349–350 页的 Weil 配对及高阶挠点推论](https://www.numdam.org/article/CM_1980__42_3_345_0.pdf#page=6)

令 \(\mathcal P\) 为野素模型的零次相对 Picard 群，\(P=\mathcal P(\mathbf Z_p)\)，\(P^i\) 为第 \(i\) 个同余子群。在特殊纤维归一化上用 \(x\) 使 \(t=x^p\)，置 \(x_0=u/(u+v)\)。原稿的唯一首行是 \(\omega_*=dx/(x-x_0)^2\)。其识别的要点可由局部式 \(Y^2=B^p+p h(B)\) 检查：令 \(g=e/2,z=Y/B^g\)，则 \(z^2=B+p h(B)/B^{p-1}\)。特殊纤维环为 \(\mathbf F_p[[z^2,z^p]]\)。第 \(j\) 个奇间隙 \(3\le j\le p-2\) 的单位 \(1+z^j\) 经乘 \(p\)，除去尖点邻域的单位 \(1+Y^j\)，再除以 \(p\)，得到加法粘合类的首项 \(z^j\)。其中容易混入低阶的项为
\[
       (z^{jp}-Y^j)/p\equiv jg\,z^{p(j-2)}h(z^2)\pmod p .
\]
它的阶至少为 \(p\)，所以这些列给 \(g-1\) 个不同的高间隙主元。尖点 \(L\) 在特殊广义 Jacobian 中非零且乘 \(p\) 为零，故像秩恰为 \(g-1\)。高间隙张成的超平面由 \(\omega_*\) 消去，而 \(\omega_*\) 对第一间隙非零。整模型满足 \(2J(F)\subset P\)：唯一可能非正则的完备局部环在临界可开根时是正则二重覆盖关于符号对合的不变环，除子范数使其类群被二杀死。因此对 \(D\in P^H\)，在整个 \(J(F)\) 的 \(p^H\) 可除性等价于 \(p^{-H}\log D\bmod p\) 被 \(\omega_*\) 消去。[整正规模型、二重覆盖及粘合计算，第 1 节](FERMAT_TWO_LOCALIZATION_KERNEL_CLASSES_ON_GENERAL_QUOTIENTS.md)

六点均在 \(P^H=p^{H-1}P^1\)。按 \((c,b,a),(b,c,a),(a,b,c)\) 取代表，各自与交换原输入 \(a,b\) 的点配对。分别在分歧点 \(0,1,\infty\) 处用 \(x,1-x,1/x\) 的首项读数，野素首行在三个代表上与 \((-w^2/u^2,w^2/v^2,1)\) 成比例，伙伴的读数反号。第三个符号来自 \(\omega_*=-d(1/x)/(1-x_0/x)^2\)。记这个野素泛函为 \(\Lambda_*\)。

## 2. 有限素的相位和行列式

记 \(A_j\to J\) 为第 \(j\) 层尖点同源 \(\phi_j\)，在 \(K=\mathbf Q(\zeta_p)\) 上按兼容同构识别为 \(\lambda^j\)。在第一层，全部 \(X_\sigma\) 有几何提升 \(X_{\sigma,1}\)，由 Abel 映射和带基点的费马覆盖给出。两侧实际素 \(q_i\mid C_i\ (i=a,b)\) 都完全分裂，且约化在一个非中央尖点。以几何甲板元 \((v,-u,0)\) 为基，原标记的非零指数为 \(j_i\) 时，一阶核读数是 \(-\operatorname{sgn}(\sigma)j_i/d_{\sigma,i}\)，其中 \(d_{\sigma,i}\) 是缺失轴权。中央有理尖点的几何提升给底行，其非零化约映到 \(J\) 的非零尖点，故与核行独立。扣除各侧公共单位，四行在配对和、配对差上的独立条件分别由
\[
\begin{aligned}
 M_+&=(w-v,u-w,v-u),&
 N_+&=(1/w-1/v,1/u-1/w,1/v-1/u),\\
 M_-&=(u,-v,-w),&
 N_-&=(1/w+1/v,-1/w-1/u,-1/u-1/v)
\end{aligned}
\]
给出。这里 \(C_a,C_b\) 是分别由 \(b+c=M_a^p,\ a+c=M_b^p,\ C_i=-i/M_i\) 确定的正整数。[逐轴的有向标记](FERMAT_FOUR_LOCAL_KERNEL_CLASSES_FROM_THE_TWO_MARKED_PHASES.md)

直接有两个行列式恒等式：
\[
   \det(M_+,N_+,\mathbf 1)=-3\Delta/R,\qquad
   \det(M_-,N_-,(-w^2/u^2,w^2/v^2,1))=-w^2\Delta S^2/R^3 .       \tag{2}
\]
括号内向量均为矩阵的行。前式中前两行的坐标和皆零；其首两列的子式为 \(-\Delta/R\)，其余两个循环子式相等。后式提取 \(M_-\) 的三个坐标后，留下的三行是 \(1,-t/R,-w^2/t^3\) 在 \(t=u,v,w\) 上的取值。在三个节点上 \(t^3=R-St\)。按此三次关系约去高项，\(t^{-3}\) 的二次插值多项式首系数为 \(S^2/R^3\)；三节点的 Vandermonde 行列式为 \(-\Delta\)，即得后式。因此四条有限行和野素首行，在六维空间的共同核恰是全对称向量 \(Z=(1,\ldots,1)\) 的线。

记 \(Z_2\) 为六项和的几何二次提升。该提升的构造只用整同调：Otsubo 的路径生成元 \((1-x)(1-y)\gamma\) 在交换输入坐标时变号，配对和的同调像除过一次 \(\lambda\) 后仍有一次增广理想因子。于是可再除 \(\lambda\)。二次提升作为群同态唯一，因此下降到 \(\mathbf Q\)。在任一侧非中央标记 \(C_j\ (j\ne0)\) 上，令 \(F(j)=Z_2([C_j-C_0])\)。单项的对角作用对应 \(m_\sigma=d_{\sigma,b}\)，其第一次核上的系数 \(n_\sigma=-\operatorname{sgn}(\sigma)/d_{\sigma,a}\)，先按 \(a\) 侧取向。准线性差分为
\[
 F(j+1)-F(j)-F(1)=jE_2 T_2,\qquad
 E_2=\sum_\sigma m_\sigma n_\sigma=-\Delta/R .
\]
第二核的 Galois 权为二，\(F(-j)=F(j)\)，故 \(F(j)=j^2E_2T_2/2\)。中央与原基点之差在六和的二次提升中为零，因为是有理核点，而 \(\ker\phi_2\) 的分次 \(\mathbf F_p(1),\mathbf F_p(2)\) 均无非零有理点。交换 \(a,b\) 保持六和。由此 \(Z_2\) 在任一实际非中央侧素的化约均非零。[Otsubo，路径生成元与整同调](https://doi.org/10.4153/CMB-2016-012-0) · [二次差分及 Galois 取向](FERMAT_SECOND_LIFT_OF_THE_SYMMETRIC_TRACE_AND_THE_FIFTH_CLASS.md)

## 3. 标记素上界的所需系数

为得到两侧的一次标记素，只需一个 CM 型系数。写 \(s=v/u\) 并取 \(1\le s\le p-2\) 的代表，\(T_s=\sum_{a+[sa]_p<p}\sigma_a^{-1}\)，其中 \(1\le a\le p-1\)。在权 \(k=p-2\) 上，\(T_s\) 的标量模 \(p\) 为
\[
       \sum_{a+[sa]_p<p}a
                 \equiv-\frac{s^2+s+1}{12s(s+1)}\pmod p .           \tag{3}
\]
直接核对：由 \(\sum[da]_p^2=\sum a^2\) 模 \(p^2\)，得 \(\sum a\lfloor da/p\rfloor=(d-d^{-1})/12\bmod p\)。再用 \(\lfloor(s+1)a/p\rfloor-\lfloor sa/p\rfloor\) 表示进位，得 (3)。归一化的 \(s\) 满足 \(s^2+s+1\ne0\)，所以该标量是单位。

对 \(i=a,b\) 和另一坐标 \(i'\)，\(\beta=i'+c\zeta_p\) 的理想为 \(\prod_{q\mid C_i}\mathfrak q^{p v_q(C_i)}\)，每个 \(\mathfrak q\) 依 \(\zeta_p\equiv-i'/c\) 指定。Greenberg 给 CM 型的理想指数为 \(\sum_{\delta\in K_s}\delta^{-1}\)，与上面的逆指标一致。从 Jacobi 和理想公式和复绝对值得主理想对应值与 \(\beta^{T_s}\) 至多差单位根。取对数并投向权 \(k=p-2\)，右侧赋值为 \(eH+k\)，因为 \(\log(1+(c/i')\zeta_p)\) 的线性项给此赋值，而权投影 \(E_k\zeta_p\) 的 \(\lambda^k\) 系数模 \(p\) 为 \(1/k!\)。高次单位根的同一权投影是该投影的单位倍数或零，故对数高次项均严格更深。于是每一侧有一颗 \(q_i\mid C_i\) 使
\[
               v_\lambda(\rho_s(\mathfrak q_i)-1)\le He-1.           \tag{4}
\]
另有至少一侧能取 \(q_*\mid C_aC_b\) 满足 \(v_p(q_*-1)\le H-1\)：对 \(T(x)=\log(x^e)\) 比较 \(pT(M_a),pT(M_b)\)，两者模 \(p^{2H}\) 分别为 \(T(a)-ec/a,T(a)+ec/a\)，而 \(T(b)\equiv T(a)\)。至少一侧的 \(T(C_i)=T(i)-T(M_i)\) 赋值至多 \(H-1\)，分解整数 \(C_i\) 即得这颗素。该素无须与 (4) 所选素相同。[Greenberg，CM 型和主理想公式，第 352–353 页](https://www.numdam.org/article/CM_1980__42_3_345_0.pdf#page=9) · [对数投影与标记重数](FERMAT_MARKED_COFACTOR_FROBENIUS_AND_THE_WEAK_SIDE.md)

## 4. 用余同源排除每条本原组合的 \(p^H\) 除法

对 \(j=1,2\)，\(\ker\phi_j\subset A_j[p]\)，故有有理余同源 \(\eta_j:J\to A_j\)，满足 \(\phi_j\eta_j=[p]\)。在相同的 \(K\) 识别下，\(\eta_j\) 等于 \(p/\lambda^j\)，其 \(\lambda\) 赋值为 \(e-j\)。\(\phi_j\) 在有理点单射，由上述分次无不变量即得。

取六个系数不全为 \(p\) 倍的整组合 \(D\)。若其自由商可除 \(p^H\)，利用 (1) 和 \(D\in p^{H-1}P^1\) 消去挠差，写为 \(D=p^H Y\)，\(Y\in J(\mathbf Q)\)。于是 \(\Lambda_*(D)=0\)。它的几何一次提升为
\[
             D_1=\sum c_\sigma X_{\sigma,1}=p^{H-1}\eta_1(Y)
\]
，等号只用有理点单射。若任何一个有限读数非零，则 \(D_1\) 在相应 (4) 所选素化约为非零点。另一方面，这一化约在圆分模中可除 \(\lambda^{He-1}\)。因当地 \(p\) 主剩余群同构于 \(\mathbf Z_p[\zeta_p]/(\rho_s-1)\)，(4) 使它为零，矛盾。

现在 (2) 迫使 \(D=kZ+pV\)，其中 \(p\nmid k,\ V\) 是原六列的整组合，此处 \(Z\) 亦表示六个点之和。相同有理点有两种二次提升：
\[
                   kZ_2+\eta_2(V)=p^{H-1}\eta_2(Y).
\]
其像均是 \(D\)，有理单射保证相等。在 \(q_*\) 处，\(V\) 的化约在尖点线 \(J[\lambda]\) 中，\(\eta_2\) 被 \(\lambda^{e-2}\) 整除，故左端化为非零的 \(k\bar Z_2\)。右端可除 \(p^{H-1}\)。秩一圆分剩余群中，非零 \(\lambda\) 核点可除 \(p^{H-1}\) 使 \(v_\lambda(\rho_s-1)\ge e(H-1)+1\)。再由 \(\rho_s\bar\rho_s=q_*\) 得 \(v_p(q_*-1)\ge H\)，与选素矛盾。这个比较同时控制任意模 \(p\) 代表，无须把 \(V\) 或 \(Y\) 先提升到 \(A_2(\mathbf Q)\)。

任一本原组合的有理自由深度于是至多 \(H-1\)，也排除有理线性关系；Smith 标准形给六个指数的共同上界。为把结论落到实际有理点，取原格幺模基 \(D_i\) 和饱和基 \(e_i\)，写 \(\bar D_i=p^{b_i}m_i e_i\)，其中 \(b_i\le H-1,\ p\nmid m_i\)。取 \(m_i e_i\) 的有理代表 \(R_i\)；可将素于 \(p\) 的挠差吸入 \(R_i\)。若 \(b_i>0\)，\(D_i\) 和 \(p^{b_i}R_i\) 在当地均可除 \(p\)，故由 (1) 余下的有理挠差为零。若 \(b_i=0\) 直接取 \(R_i=D_i\)。又 \(D_i\in p^{b_i}P^1\)，所以当 \(b_i>0\) 时，\(R_i\) 与一个 \(P^1\) 原像只差 (1) 中的有理尖点，扣去它即可。六个 \(m_i e_i\bmod p\) 独立，证明所称结论。

式 (2) 的两个行列式另以 \(w=-u-v\) 代入进行整系数有理函数化简；式 (3) 亦直接逐项求和核对了 \(37\le p\le317\) 的全部 9,253 个合法参数。两项均与以上恒等式一致。
