# 最大坐标的线性因子上，素因子分解群的共同部分有多大

后续式 (14) 已把本稿的例外素幂乘积收紧到各素的实际非零相位，并将范数的极限指数由 7/9 降至 2/3。[全部 Jacobi 和的相位与三个坐标的局部指数](FERMAT_SPLIT_JACOBI_PHASES_AND_THREE_COORDINATES.md)

设 \(x^p+y^p=Z^p\) 是本原正整数解，\(p\ge5\) 为素数。令 \(s=x+y\)，则 \(s>Z\)。在 \(p\nmid Z\) 时写 \(s=n^p\)；在 \(p\mid Z\) 时写 \(ps=n^p,\ h=v_p(Z)\ge3\)。两种情况下 \(n\mid Z\)。以下对一般非正则指数均适用，不要求实类数与 \(p\) 互素。[整数分解及第二情形的深度](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

**结论。** \(s\) 必有一颗不等于 \(p\) 的奇素因子。对这样的素 \(\ell\) 令 \(f_\ell=\operatorname{ord}_p(\ell)\)，并令
\[
 H=\bigcap_{\ell\mid s,\ \ell\ne 2,p}\langle\ell\bmod p\rangle,\qquad
 g=|H|=\gcd_{\ell\mid s,\ \ell\ne2,p} f_\ell .
\]
若 \(u,v,w,t\in H,\ u+v=w+t\ne0\bmod p\)，则必有 \(\{u,v\}=\{w,t\}\)（允许重数）。特别地，
\[
  g(g-1)\le p-1\quad(g\text{ 为奇数}),\qquad
  g^2/2\le p-1\quad(g\text{ 为偶数}).                                 \tag{1}
\]
在 \(p\ge11\) 时，至少一颗这样的 \(\ell\) 满足 \(f_\ell\le(p-1)/3\)。这是最大坐标的**线性因子**上的素；最大坐标的非线性余因子中的素本来就完全分裂，未用于达成这个断言。

式 (12) 在同一颗线性素上同时排除 ±2、±3。式 (14) 还给这些素幂的乘积一个显式下界，其中范数项的指数随 p 增大趋于 7/9。对任意偶坐标，式 (11) 给出其奇数部分的独立下界。

## 1. 将一个加法等式变成非零代数整数

令 \(F=\mathbf Q(\xi),\ \pi=\xi-1,\ e=p-1,\ M=e/2\)，\(j_i=[i^{-1}]_p,\ 1\le i\le M,\ S=\sum_i j_i\)。分别取
\[
 \alpha=x+\xi y\quad (p\nmid Z),\qquad
 \alpha=(x+\xi y)/(1-\xi)\quad(p\mid Z).
\]
有 \((\alpha)=I^p,\ N=NI=Z/n\)。前一情形 \(p\nmid s\)，后一情形 \(\alpha=-y+s/(1-\xi)\) 在 \(\pi\) 为单位。各支撑素 \(\lambda\) 均完全分裂，在 \(I\) 中只出现一个取向。\(N>1\)：由 \(s<2Z,\ Z\ge3\)，得 \(N^p\ge Z^p/(ps)>1\)。取[前稿归一化的 Jacobi 和](FERMAT_CIRCULAR_UNIT_CANCELLATION_AND_EXTERNAL_ORDERS.md) \(Y=\pm J_1(I)\equiv1\bmod\pi^2\)。写 \(\sigma_d\xi=\xi^d\)。其每个复嵌入的绝对值为 \(\sqrt N\)，并有
\[
 (Y)=I^{\sum_i\sigma_{j_i}},\qquad
 Y^p=\epsilon\,\xi^{-rS}\prod_{i=1}^M\sigma_{j_i}\alpha,\qquad
 r=\begin{cases}y/s\bmod p,&p\nmid Z,\\0,&p\mid Z.\end{cases}        \tag{2}
\]
这里 \(\epsilon=\pm1\) 由模 \(\pi\) 的剩余决定。第二情形取了分母的分支时，\(\alpha\equiv-y\bmod\pi^2\)，故没有一阶相位。其余理由与前稿相同：半数共轭乘积和 \(J_1(I)^p\) 的理想相等，各嵌入绝对值相等，单位商为单位根，其模 \(\pi^2\) 展开确定 \(\mu_p\) 部分。

固定一组不同多重集 \(\{u,v\}\ne\{w,t\}\)，使四个指标非零且 \(u+v=w+t\ne0\bmod p\)。对任意单位根 \(\varepsilon\in\mu_{2p}\)，有
\[
             D=\sigma_uY\,\sigma_vY-\varepsilon\,\sigma_wY\,\sigma_tY
                      \ne0,\qquad |\sigma_iD|\le 2N .                 \tag{3}
\]
证明。选一颗支撑素 \(\lambda\)。若两边的积生成同一理想，则在其各个共轭位置，半区间指示函数（允许取逆及固定乘法平移）与带符号的四点函数 \(1_u+1_v-1_w-1_t\) 的群卷积为零。半区间在每个奇乘法特征处的傅里叶系数均非零，这是素导子本原奇特征的半区间和非零定理。因此四点函数必须是偶函数。两个不同的等和二元多重集没有公共项；正部若为偶函数，就得 \(u=-v\)，与和非零矛盾。[Pomerance–Ulmer，引理 2.2](https://math.dartmouth.edu/~carlp/b290412.pdf)

三项等差数列 \(u+v=2w,\ u\ne v\) 可完全初等地处理。若两个指示函数的和等于第三个指示函数的两倍，则三个集合相同。但乘法作用下半区间的稳定子平凡，因为 \(\sum_{i=1}^M i=-1/8\bmod p\) 非零。故以下用 \(1,2,3\) 及 \(1,25,49\) 的推论都无需引用特征和非零定理。

## 2. 为什么同一个 \(D\) 能同时取到多颗素的全部重数

记 \(Q=\mathbf Q(\xi_{p^2}),\ \xi_{p^2}^p=\xi\)。设 \(\nu=1\) 若 \(p\nmid Z\)，否则 \(\nu=0\)。若 \(\ell\ne p\) 整除 \(s\)，令 \(k=v_\ell(s)\)。写 \(G=\sum_{b=1}^{p-1}(b/p)\xi^b,\ G^2=(-1)^M p\)。在全部 \(\ell\) 上方同时有
\[
               Y^p\equiv C\,G^\nu\,\xi^\kappa\bmod\ell^k,\qquad
 \kappa=\begin{cases}(1/2-r)S\bmod p,&\nu=1,\\0,&\nu=0,\end{cases}   \tag{4}
\]
其中 \(C\in\mathbf Q^\times\) 为 \(\ell\) 单位。确实，\(\nu=1\) 时 \(x\equiv-y\bmod\ell^k\)，而
\(\prod_i(\xi^{j_i}-1)=\pm G\,\xi^{S/2}\)，由与复共轭相乘并平方得到。\(\nu=0\) 时各分母 \(1-\xi^{j_i}\) 在 \(\ell\) 可逆，故各因子都约化为 \(-y\)。

若 \(\langle\ell\bmod p\rangle\) 包含 \(u,v,w,t\)，则 \(f_\ell>1\)，因而 \(p\nmid\ell-1\)。在 \(\mathbf Z_\ell^\times\) 中可取 \(b_\ell^p=C\,G^{\nu(1-p)}\)，右端是有理数。对任一 \(\mathfrak L\mid\ell\) 于 \(Q\)，用 Hensel 唯一性得
\[
 Y\equiv b_\ell G^\nu\,\xi_{p^2}^{\kappa}\xi^{j_{\mathfrak L}}
                \pmod{\mathfrak L^k}.
\]
同一有理素的不同上方素也可有不同的 \(j_{\mathfrak L}\)。对 \(d=u,v,w,t\)，以 \(\widehat d=d^p\bmod p^2\) 表示其 Teichmüller 提升。由于 \(\widehat d\in\langle\ell\bmod p^2\rangle\)，在当前完备域中可以直接作用 \(\sigma_{\widehat d}\)：模 \(p^2\) 的循环分解群包含其降模 \(p\) 的像的全部素于 \(p\) 的提升。取
\[
 K=(\widehat u+\widehat v-\widehat w-\widehat t)/p\bmod p,\qquad
 \varepsilon=\left(\frac{uv/(wt)}p\right)^\nu\xi^{\kappa K}.          \tag{5}
\]
这里 Legendre 符号的自变量在 \(\mathbf F_p^\times\) 中取值。于是 \(b_\ell\) 在两边相同，二次 Gauss 相位由前一因子补掉；未知 \(j_{\mathfrak L}\) 的总系数为零。剩余的 \(\mu_{p^2}\) 相位恰由后一因子补掉。因此 \(\ell^k\mid D\) 在 \(\mathcal O_F\) 中成立。式 (5) 与 \(\ell,\mathfrak L\) 均无关。

若 \(2\mid s\)，无论其分解群如何，\(2^{v_2(s)}\) 都可并入同一个 \(D\)。在普通分支，因 \(2\mid Z,\ p\nmid Z\)，Furtwängler 同余给 \(2^{p-1}=1\bmod p^2\)，且 \(S=-2q_p(2)=0\bmod p\)，所以 \(\kappa=0\)。另一分支本来就有 \(\kappa=0\)。此前的二进对合已给 \(Y\bmod2\in\mu_p\bmod2,\ G\equiv1\bmod2\)。于是对单个全局指标 \(j\) 有 \(Y\equiv b_2G^\nu\xi^j\bmod2^{v_2(s)}\)，各共轭都可使用，所得乘子仍是 (5)。[二进对合及整数相位](FERMAT_CIRCULAR_UNIT_CANCELLATION_AND_EXTERNAL_ORDERS.md)

## 3. 当最大坐标被 \(p\) 整除，测定损失的精确位数

取 \(p\mid Z,\ k=v_p(s)=ph-1\)。此时 \(\varepsilon=1\)。在 \(F_\pi\) 中取主单位 \(b\) 使 \(b^p=\epsilon(-y)^M\)；它存在，因为 \(y\in\mathbf Q_p^{\times p^2}\) 且右端剩余为一。取 \(v_\pi(p)=e\)。由 (2) 在 \(p\) 处展开一次得
\[
 \frac{D}{b^2}\equiv
 \frac{s}{p y\pi}\left(\sum_{i=1}^M j_i^{-1}\right)
                 (u^{-1}+v^{-1}-w^{-1}-t^{-1})
                 \pmod{p^{k-1}\mathcal O_{F_\pi}}.                   \tag{6}
\]
求和及括号中的逆元只须模 \(p\) 取值。具体地，\(\sigma_d\alpha=-y+s/(1-\xi^d)\)，且 \((1-\xi^d)^{-1}\equiv-d^{-1}\pi^{-1}\bmod\mathcal O\)；取对数、除以 \(p\)、取指数。各扰动的初始深度为 \(ek-1\)；因 \(k\ge3\)，对数的二次及以后项在除以 \(p\) 后，和指数中的二次及以后项，都在 \(p^{k-1}\mathcal O\) 内。\(Y\equiv1\bmod\pi^2\) 排除了开根时的额外单位根。因此 \(v_\pi(D)=e(k-1)-1\)：前一和等于 \(-1/8\bmod p\)，后一括号若为零，则由非零等和还得 \(uv=wt\)，从而两个多重集相同。这里局部的一阶损失不能在同一个比较式中直接去掉。

## 4. 对实际整数支撑的定量结论

令 \(s_{\rm exc}\) 为 \(s\) 中所有满足
\[
       \ell\ne 2,p,\qquad
       \{u,v,w,t\}\not\subset\langle\ell\bmod p\rangle
\]
的有理素的完整素幂之积。对 (3) 的 \(D\) 取绝对范数。已合并的每个有理素幂 \(\ell^k\) 贡献 \(\ell^{ke}\)；在 \(p\mid Z\) 时，(6) 额外贡献 \(p^{e(v_p(s)-1)-1}\)。由 \(N=Z/n\) 和 \(s>Z\) 得
\[
 s_{\rm exc}\ \ge\
 \begin{cases}
       sn/(2Z)>n/2,& p\nmid Z,\\
       sn/(2Zp^{1+1/e})>n/(2p^{1+1/e}),& p\mid Z .
 \end{cases}                                                         \tag{7}
\]
普通分支 \(n\ge2\)；另一分支 \(p^h\mid n,\ h\ge3\)。所以两个下界都严格大于一或由严格不等式给出 \(s_{\rm exc}>1\)。由于这些例外素都不等于 \(p\)，\(s_{\rm exc}\) 本身还是一个整数 \(p\) 次幂。

取 \(1+3=2+2\)。因此在两个情形中，最大坐标的线性因子里均有一颗奇素 \(\ell\ne p\)，使 2 或 3 不在 \(\langle\ell\bmod p\rangle\) 中。对 \(p\ge11\)，取 \(1+49=25+25\)，四项全为非零平方且两个多重集不同。于是使 (7) 成立的那些例外素均满足 \(f_\ell\notin\{p-1,(p-1)/2\}\)，因而 \(f_\ell\le(p-1)/3\)。并非断言某一颗素的阶一定等于所有阶的最大公因数。

若共同子群 \(H\) 有非平凡非零等和，则该组指标给 \(s_{\rm exc}=1\)，直接与 (7) 矛盾。对奇 \(g\)，非零有向差 \(a-b\)（\(a,b\in H,\ a\ne b\)）两两不同：若 \(a-b=c-d\)，则 \(a+d=b+c\)，且 \(-1\notin H\) 保证公共和非零。对偶 \(g\)，无序带重二元组中恰 \(g/2\) 个和为零，故剩下 \(g^2/2\) 个非零和两两不同。这证明了 (1)。

## 5. 第一情形中把三个坐标的相同素幂合并

仍取 \(p\ge11\)，以 \(1,49;25,25\) 为比较指标。定义 \([d]_{\mathcal P}\) 为正整数 \(d\) 在 2 及所有 \(\ell\ne p\) 满足 \(25,49\in\langle\ell\bmod p\rangle\) 处的完整素幂之积。第一情形中，对于任一对带符号坐标 \(a,b\) 和余下坐标 \(c\)，写 \(|a+b|=m_c^p,\ |c|=m_c N_c\)。则
\[
             [\,|ab(a+b)|\,]_{\mathcal P}\le 2N_c,\qquad
       \left(\prod_{c} [m_c]_{\mathcal P}\right)^{p+2}
                  \le8\prod_c N_c,                                   \tag{8}
\]
其中末式遍历三个坐标。证明。第一情形总有 \(S=0\bmod p\)，而四个标签均为平方。因此决定 \(D\) 的乘子为一。在 \(\ell\mid a+b\) 处沿用 (4)。在 \(\ell\mid a\) 或 \(\ell\mid b\) 时，\(Y^p\) 分别模 \(\ell^{v_\ell(a)}\)、\(\ell^{v_\ell(b)}\) 为有理单位，因为半数因子的相位是 \(\xi^S\) 或一。上述同一 \(D\) 在三处都有要求的整除。二处使用统一二进相位；符号坐标可负，不影响绝对值及复范数。三种有理支撑互素，得第一式。循环相乘，注意每个 \(N_c\) 的素因子都 \(=1\bmod p^2\)，不属于 \(\mathcal P\)，故 \([|c|]_{\mathcal P}=[m_c]_{\mathcal P}\)。这给出第二式。

本页在原整数的线性部分强迫了带剩余次数限制的素，并对这些素幂的乘积给出下界。完全分裂素 \(f_\ell=1\) 仍能进入线性部分，此时同一有理素的不同上方素允许不同的开根相位；单靠 (7) 还不能排除它们承担全部例外质量。

## 6. 利用复绝对值恒定将整除深度加倍

前面只在同一个分解群内比较指标。令 \(D_\ell^\pm=\langle\ell,-1\bmod p\rangle\)。对任意固定的三项 \(u,v,w\ne0,\ u+v+w=0\bmod p\)，定义 \(s_0\) 为 \(s\) 中所有奇素 \(\ell\ne p\) 满足 \(\{u,v,w\}\not\subset D_\ell^\pm\) 的完整素幂之积。当 \(p\ge11\) 时，
\[
 s_0\ \ge\ \frac{s}{2N^{3/4}\,p^{(1+1/e)\mathbf1_{p\mid Z}}}
   \ >\ \frac{Z^{1/4}n^{3/4}}{2p^{(1+1/e)\mathbf1_{p\mid Z}}}.        \tag{9}
\]
对 \((1,1,-2)\) 此式对所有 \(p\ge5\) 成立。特别地，至少有一颗奇素 \(\ell\mid s,\ \ell\ne p\)，使 \(2,-2\) 均不在 \(\langle\ell\bmod p\rangle\) 中。若 \(p\ge11\)，则所有 \(D_\ell^\pm\) 的交集不含任何三项和为零的多重集；因它包含负号，这也等价于交集与自身的二元和集合无交。

证明。先核对负号的使用。若一颗待纳入的奇素的 \(f_\ell=1\)，其带符号分解群只有 \(\{\pm1\}\)，其中没有这样的三项，故可设 \(f_\ell>1\)。在式 (4) 的局部模型中
\[
                         N\equiv b_\ell^2 p^\nu\bmod\ell^k .
\]
两边取 \(p\) 次幂的同余由 (4) 及其复共轭给出，两边均为有理当地单位，\(p\nmid\ell-1\) 允许消去 \(p\) 次幂。若 \(-d\) 在分解群而 \(d\) 不在，用 \(\sigma_dY=N/\sigma_{-d}Y\) 即把局部公式延至 \(d\)。因为 \(G\bar G=p,\ \widehat{-d}=-\widehat d\)，延拓后的相位与分解群内的公式相同，包括同一个未知 \(j_{\mathfrak L}\)。此论证也可直接把第 2 节的四点等和判据改进为使用 \(D_\ell^\pm\)；其共同部分阶数为偶，故 (1) 的偶数界也适用于 \(|\bigcap D_\ell^\pm|\)。

取整元
\[
 W=\xi^{-\kappa(\widehat u+\widehat v+\widehat w)/p}
       \sigma_uY\,\sigma_vY\,\sigma_wY .
\]
因三个指标之和为零，对每颗纳入的素均有 \(W\equiv c_\ell G^\nu\bmod\ell^k\)，其中 \(c_\ell\in\mathbf Z_\ell^\times\) 为有理当地单位，与上方素无关。二处由统一二进相位得同式。令 \(T=W/G^\nu\)，则 \(T\bar T=L=N^3/p^\nu\)。两个共轭 \(T_1,T_2\) 的实迹差可写为
\[
 (T_1+\bar T_1)-(T_2+\bar T_2)
             =(T_1-T_2)\left(1-\frac{L}{T_1T_2}\right).               \tag{10}
\]
在上述各素，\(T_1,T_2,\bar T_1,\bar T_2\) 都同余于 \(c_\ell\)。因此右端有两份 \(\ell^k\)。乘 \(G^\nu\) 后得到整元，其各共轭绝对值至多 \(4N^{3/2}\)，因为 \(|G|=\sqrt p\) 与分母完全抵消。\(p\mid Z\) 时 \(T=W\)，其全部共轭由第 3 节的展开同余于 \(b^3\bmod\pi^{e(v_p(s)-1)-1}\)，故野分歧素也取得两份该精度。

至少有一个这样的迹差非零。否则 \(T+\bar T\in\mathbf Q\)，而 \(T\bar T\in\mathbf Q\)，故 \(T\) 位于至多二次的子域；在 \(I\) 的支撑处，\((W)\) 的赋值行应在全部平方指标下不变。对 \((1,1,-2)\)，赋值行除去原重数后形如 \(2\,1_C+1_{C'}\)。取值至少二的位置恰是半区间的乘法平移或求逆，其稳定子平凡。一般情形取忠实复特征 \(\chi\)；它为奇特征，其半区间系数非零。若 \(\chi(u)+\chi(v)+\chi(w)\ne0\)，赋值行有忠实特征分量。若为零，三个复单位根必成正三角形，所以三个指标组成三阶子群的一个陪集（\(\chi\) 忠实）。改用 \(\chi^3\)，其系数为同一非零数的三倍，也为奇特征；其阶为 \((p-1)/3>2\)。两者均与平方指标不变矛盾。由非零迹差的绝对范数界得 (9)。普通分支有 \(Z\ge n\) 且 \(s>Z\)，使 \(s_0>1\)；分歧分支同理再用 \(n\ge p^3\)。

**偶坐标的直接加强。** 设 \(2\mid Z,\ d=v_2(Z)\)。仅在二处，用此前统一的指标 \(j\) 取 \(W=\xi^{-j}Y\)，则 \(W/G^\nu\) 在所有二上素处同余于同一个有理单位模 \(2^{pd}\)，因为 \(v_2(s)=pd\)。现在 (10) 中整元的复绝对值上界为 \(4\sqrt N\)。非零性仍由 \((Y)\) 的半区间稳定子平凡保证。因此
\[
                2^{2pd}\le 4\sqrt N,\qquad
                \frac{Z}{2^d}\ge N\ge 2^{4pd-4}.                     \tag{11}
\]
这个证明不使用 \(s>Z\)，所以对任意带符号原始解中的偶坐标（用 \(|Z|\) 取绝对值）都成立。若 \(p\mid Z\) 且其他两项之和很小，\(N>1\) 仍可直接验证：令 \(A=\max(|x|,|y|)\ge3\)，用 \(\prod_i|x+\xi^iy|\ge p(A/2)^{p-1}\) 再除以 \(p\)；若 \(A\le2\)，原方程可直接排除。若 \(p\nmid Z\)，同一估计无需除以 \(p\)。

式 (9) 允许在多颗素之间独立选择局部单位根，而 (11) 用的是二上的统一相位。两者给出的仍是整数因子的下界，未建立向更小整数解的迭代。

## 7. 在同一颗线性素上同时排除 2 和 3

二元及三元 Jacobi 和之间还有一个恒等式。它排除了在第 6 节分别选择不同见证素的需要。令
\[
 s_*=\prod_{\substack{\ell^k\Vert s,\ \ell\notin\{2,3,p\}\\
                      2\notin D_\ell^\pm,\;3\notin D_\ell^\pm}}\ell^k .
\]
则对全部 \(p\ge5\)，
\[
         s_*\ge\frac{sn}{2Zp^{(1+1/e)\mathbf1_{p\mid Z}}}>1.         \tag{12}
\]
所以 \(s\) 必有一颗 \(\ell\ge5,\ \ell\ne p\)，使 \(2,-2,3,-3\) **全部不在** \(\langle\ell\bmod p\rangle\) 中。该素整除 \(n\)，式 (12) 也给出这类素幂在 \(s\) 中的最小总量。若 \((p-1)/2\) 为素数，它必须满足 \(\ell=\pm1\bmod p\)：商群 \(\Delta/\{\pm1\}\) 的任一非平凡子群已经是全群。在 \(p\nmid Z\) 的分支还有 \(\ell^{p-1}=1\bmod p^2\)，故 \(\ell=\pm1\bmod p^2\)，特别地 \(\ell\ge2p^2-1\)。

证明。令 \(J^{[2]}=J_1(I),\ J^{[3]}=J_1(I)J_2(I)\) 为不改符号的二元、三元 Jacobi 和乘积。每个理想素因子上，\(J^{[q]}=g(\psi)^q/g(\psi^q)\)，其中 \(g\) 为 Gauss 和；自同构在此公式中取固定加法特征的提升。因此严格有
\[
 W=N\frac{(J^{[2]})^3}{\sigma_3J^{[2]}}
   =N\frac{(J^{[3]})^2}{\sigma_2J^{[3]}}.                           \tag{13}
\]
两种展开的 Gauss 和部分都为 \(g(\psi)^6g(\psi^6)/(g(\psi^2)^3g(\psi^3)^2)\)，可逐素相乘。\(W=(J^{[2]})^3\overline{\sigma_3J^{[2]}}\) 是代数整数，所有复绝对值为 \(N^2\)。

核对两写法在各素所需的相位。记 \(n_i(q)=q-1-\lfloor qi/p\rfloor,\ S_q=\sum_{i=1}^{p-1}n_i(q)[i^{-1}]_p\)。由[多元 Jacobi 和的理想分解](FERMAT_CIRCULAR_UNIT_CANCELLATION_AND_EXTERNAL_ORDERS.md)及半数互补式 \(n_i(q)+n_{p-i}(q)=q-1\)，在 \(\ell^k\Vert s,\ell\ne p\) 有
\[
 (J^{[q]})^p\equiv C_q\,G^{(q-1)\nu}\xi^{\kappa_q}\bmod\ell^k,\qquad
 \kappa_q=\nu(1/2-r) S_q\bmod p .
\]
\(C_q\) 为有理当地单位。证明与 (4) 相同，对 \(q=3\) 乘遍的 \(\xi^{j_i}-1\) 因子现有绝对值 \(p\)，平方后为有理数乘 \(\xi^{S_q}\)。比较 \(\prod_{i=1}^{p-1}[qi]_p=(p-1)!\) 两边模 \(p^2\)，得 \(S_q=-q\,q_p(q)\bmod p\)，其中 \(q_p(q)=(q^{p-1}-1)/p\bmod p\)。于是
\[
  L=\kappa_2(3-\widehat3)/p
    =\kappa_3(2-\widehat2)/p\pmod p .
\]
这给出**同一个**整元 \(W_0=\xi^{-L}W\)。

若 \(3\in D_\ell^\pm\)，对 (13) 第一式用第 6 节的局部开根及负号延拓。立方与 \(\sigma_3\) 的商杀去未知的 \(\mu_p\) 相位，只余 \(\xi^L\)。二次 Gauss 和在此商中剩余平方，故 \(W_0\) 同余于有理当地单位模 \(\ell^k\)。若 \(2\in D_\ell^\pm\)，对第二式用同样计算，这次 \(J^{[3]}\) 的二次 Gauss 因子本身就是有理数。负号延拓对 \(J^{[3]}\) 使用 \(J^{[3]}\overline{J^{[3]}}=N^2\)。两种情况下都不要求指定素的各共轭上出现相同的未知相位。

在二处直接用 \(J^{[2]}\equiv(2/I)_p^{-2}\bmod2\)，在三处直接用 \(J^{[3]}\equiv(3/I)_p^{-3}\bmod3\)（循环置换三个求和变量）。若该有理素 \(q\mid s\)，在普通分支它整除 \(p\) 单位 \(Z\)，所以 \(q_p(q)=0\)，在分歧分支本来就有 \(\nu=0\)。因此 \(\kappa_q=L=0\)。再用 \(G\equiv1\bmod2,\ G^2\in\mathbf Q\) 及 \(p\) 次幂在 \(\mathbf Z_q^\times\) 上可逆（\(q=2,3,\ p\ge5\)），得到一个有理单位乘 \(G^{(q-1)\nu}\) 和单个 \(\xi^j\) 的同时提升；有理单位模 \(q\) 的选择由等式的 \(p\) 次幂唯一确定。分别代入 (13)，未知 \(j\) 在同一有理素的所有上方都消去。这就把 2 和 3 的全部重数计入。

对 \(W_0\) 用 (10)，可取非零整迹差，各复绝对值至多 \(4N^2\)。确实，在 \(I\) 的任一支撑素，其理想赋值行除以原重数后为 \(1+3\,1_C-1_{C'}\)，取值至少二的位置仍恰为半区间 \(C\)，故 \(W_0\) 不可能在二次子域中。每个已经纳入的 \(\ell^k\) 贡献两份深度。在 \(p\mid Z\) 时 \(L=0\)，(13) 第一式中的全部共轭同余于同一有理单位模 \(\pi^{e(v_p(s)-1)-1}\)，再用 (10)。取绝对范数并开平方即得 (12)。

第一情形还能在 (8) 中用另一组素：令 \(\mathcal P_{23}\) 包含 2、3 及全部 \(\ell\ne p\) 使 \(2\in D_\ell^\pm\) 或 \(3\in D_\ell^\pm\)。则 \([|ab(a+b)|]_{\mathcal P_{23}}\le2N_c\)，从而 \((\prod_c[m_c]_{\mathcal P_{23}})^{p+2}\le8\prod_c N_c\)。因为第一情形有 \(q_p(2)=q_p(3)=0\)，在 \(a,b,a+b\) 三处的有理单位根修正都消失。在 \(a\) 或 \(b\) 的素上 \(J^{[2]},J^{[3]}\) 的 \(p\) 次幂约化为有理单位，用 (13) 的适当一侧得到 \(W\) 同余于有理单位，再用 (10) 合并平方重数。对于 2 或 3 本身，以相应元数的求和对称性处理。三个整数互素，而 \(N_c\) 没有 \(\mathcal P_{23}\) 中的素因子。

**完全分裂分支的检验。** 对任意 \(j\ge1\) 有无穷多例外素可以承载 \(v_\ell(x+y)=pj\) 的当地坐标，并同时满足原方程和三个线性和的当地开根。取在 \(\mathbf Q(\mu_{p^2},\sqrt[p]{p})\) 完全分裂的 \(\ell>3\)（Chebotarev）。令 \(x=1,\ Z=\ell^j,\ y=-(1-Z^p)^{1/p}\) 在 \(\mathbf Z_\ell\) 中取剩余为 \(-1\) 的分支。于是 \(x^p+y^p=Z^p\)，且 \((x+y)/Z^p=1/p\bmod\ell\)。由于 \(p\) 是 \(\ell\) 处单位的 \(p\) 次幂，\(x+y\) 及 \(p(x+y)\) 当地均可开根，另两个线性和 \(x-Z,y-Z\) 分别约化为 \(1,-1\)，也可开根。该素必有 \(D_\ell^\pm=\{\pm1\}\)。因此单素检验无法把 (12) 中的例外重数一概排除；这些模型未给出全局整数点。

## 8. 只计实际分母，进一步提高例外因子的下界

式 (12) 为得到整元对 (13) 乘了 \(N\)。实际上分母只出现在少数共轭位置。令
\[
 m'=2(\lfloor p/3\rfloor-\lfloor p/6\rfloor),\quad
 b_p=2\left\lfloor\frac{2m'-m'(m'-2)/(e-2)}{2}\right\rfloor,\qquad
 \alpha_p=\frac{1+b_p/e}{2}.
\]
则同一份例外素幂之积满足
\[
         s_*\ge \frac{s}{2p^{(1+1/e)\mathbf1_{p\mid Z}}\,N^{\alpha_p}} .
                                                                         \tag{14}
\]
有 \(\alpha_p\le1\)，且 \(\alpha_p\to7/9\)。例如 \(p=37\) 时 \(m'=12,\ b_p=20,\ \alpha_p=7/9\)。第一情形式 (8) 的 \(\mathcal P_{23}\) 版本也可把右端 \(2N_c\) 换成 \(2N_c^{\alpha_p}\)。

证明。置 \(V=W_0/N,\ U=V+\bar V\)，故 \(V\bar V=N^2\)。在 \(\lambda^a\Vert N\) 的上方，\(V\) 的赋值除以 \(a\) 后为 \(3\,1_C-1_{C'}\)，取值为 \(-1,0,2,3\)。\(C,C'\) 分别为半区间及其以 3 乘法平移得到的集合，允许统一的标签求逆与平移。任一 \(\sigma_dU-U\) 在每个上方素的分母次数至多为 \(a\)。对 \(U\) 自身，允许出现分母的标签集 \(E\) 恰是 \(1_C\ne1_{C'}\) 的位置：一项为 \(-1\) 时其共轭项为 3，不会抵消。在标准标签中，低半区间内满足 \([3i]_p>p/2\) 的指标正是 \(p/6<i<p/3\)；高半区间的情形由取负得到。故 \(|E|=m'\)，并有 \(-E=E\)。

对每个 \(d\ne\pm1\)，\(\sigma_d U-U\ne0\)。若相等，由 \(V\bar V=N^2\) 可知 \(\sigma_dV\) 只能是 \(V\) 或 \(\bar V\)，而 \(v(V)/a\ge2\) 的标签恢复半区间，稳定子平凡。对该差，分母标签包含在 \(E\cup dE\) 中；标签若用逆序，其大小相同。遍取 \(d\) 时，\(\sum_d|E\cap dE|=m'^2\)，其中 \(d=\pm1\) 均贡献 \(m'\)。所以存在 \(d\ne\pm1\)，使 \(|E\cup dE|\le b_p\)，用到了这个基数一定为偶数。不同 \(\lambda\) 的标记只相差整体平移，故同一 \(d\) 对全部 \(\lambda\mid N\) 有效。因为 \(N\) 与 \(s\) 互素（在 \(p\) 外线性及非线性因子互素，\(p\nmid N\)），第 7 节对 \(s/s_*\) 的双倍局部精度仍然成立。差的绝对范数分母至多 \(N^{b_p}\)，而所有复绝对值至多 \(4N\)。合并分子、分母估值与复绝对值，开平方即得 (14)。\(m'/e\to1/3\) 给所述极限。

[有限环中的相位、理想支撑和子群等和复算](verify_fermat_linear_decomposition_groups.py)
