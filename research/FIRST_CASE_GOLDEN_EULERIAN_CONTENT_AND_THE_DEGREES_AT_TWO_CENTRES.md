# 黄金六点的 Eulerian 整数内容与三条边的次数上界

设 \(p\ge7\) 为素数，使用第一情形的原负坐标比轨道 \(G\)，令 \(\Phi_m(T)=\sum_{a=1}^{p-1} a^{m-1}T^a\)。权 \(m\) 称为活动，若 \(\Phi_m\) 在 \(G\) 至少有一个非零值。完整差商 \(P_x\) 的两个取向由 \(P_{1/x}(Z)=-P_x(-1-Z)\) 联系。对首一 Eulerian 多项式 \(E_n\) 取通常的编号 \(E_1=1,\ E_2=1+X\)。

本稿证明以下两个次数限制。固定 \(\beta>2/3,\ \gamma>1/2\)。在一个素数相对自然密度一的集合上，若有假想黄金第一情形解，两条已知零边以外的第三条边或者也为零，或者其次数 \(d\) 满足
\[
 \frac{\sqrt p}{(\log p)^\gamma}<d
 \ \le\ p-(1-o(1))\frac{p^{2/3}}{(\log p)^\beta}.                    \tag{1}
\]
对于任意轨道、任意一条实际非零边，另在一个密度一的素数集合上有
\[
 d\le p-(1-o(1))\frac{p^{2/5}}{(\log p)^\delta}
                       \qquad(\delta>2/5\ \text{固定}).               \tag{2}
\]
有限个密度一集合可以取交。逐个给定指数的有效判据见 (3)、(6)，不以密度估计代替实际计算。【本稿推导】

## 1. 判断黄金六点整权失活的一个正整数

令 \(\phi=(1+\sqrt5)/2\)，将 \(E_n(\phi)=u_n+v_n\phi\) 写于整数基 \(1,\phi\)，并置 \(g_n=\gcd(u_n,v_n)>0\)。若 \(G\) 为黄金轨道，则对 \(2\le m\le p-2\) 有精确等价
\[
              \Phi_m|_G=0 \quad\Longleftrightarrow\quad p\mid g_{m-1}.
                                                                         \tag{3}
\]
此处同时使用了分裂素 \(p\) 上的两个嵌入。事实上，有限几何级数给 \(\Phi_m(T)=T(1-T)^{p-m}E_{m-1}(T)\)。若 \(t\) 为 \(\phi\) 的一个剩余，另一个剩余是 \(-t^{-1}\)。在这两点的消失等价于 \(p\mid g_{m-1}\)，因为二次式有不同的两根。由于 \(E_{m-1}\) 倒数对称，便得到 \(\pm t^{\pm1}\) 四点同时消失。对于剩下的 \(t^{\pm2}\)，按 \(b=[2a]_p\) 的奇偶分开得到
\[
 \Phi_m(t^2)=2^{-m}\{(1+t)\Phi_m(t)+(1-t)\Phi_m(-t)\}.
\]
用倒数对称性补上 \(t^{-2}\) 即可；反向只需取 \(t,-t^{-1}\)。黄金轨道及有限几何级数的公式分别见[黄金六点及两条零边](FIRST_CASE_TWO_FORCED_ZERO_GOLDEN_EDGES_AND_THE_FIBONACCI_DEGREE.md)与[六点轨道的 Eulerian 多项式](FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md)。

所有 \(E_n\) 系数非负，且 \(E_n(1)=n!\)，故 \(0<E_n(\phi)\le n!\phi^{n-1}\)。将 \(\phi^2\) 换成 \(1+\phi\) 保持两项系数非负，因而
\[
                  1\le g_n\le n!\phi^{n-1}.
\]
特别地，第一情形全局伪单位的互补权正交在黄金支强迫
\[
      p\mid g_{m-1}g_{p-m-1}\qquad(2\le m\le p-2).                  \tag{4}
\]
任意一项乘积不被 \(p\) 整除即可排除该指数的黄金分支。对活动奇权 \(m\)，同一局部像及 Herbrand 定理还给 \(p\mid\operatorname{num}(B_{p-m})\)。[互补局部像与奇权反射](FERMAT_FIRST_CASE_CONSECUTIVE_MIRIMANOFF_WINDOW.md)

特别对每个 \(p\equiv11,19\bmod20\)，一个独立于第三边取值的单权排除是
\[
                p\nmid g_{(p-3)/2}\quad\Longrightarrow\quad
                    \text{该指数不能有黄金第一情形解}.
\]
事实上此时 \(p\equiv3\bmod4\)，权 \(m=(p-1)/2\) 是奇数，而 Cauchy 的虚二次类数同余给 \(p\nmid\operatorname{num}(B_{(p+1)/2})\)。因此该权必须失活，再用 (3)。这一条件也可以在二次整环模 \(p\) 中直接取 \(\sum_{a=1}^{p-1}(\frac ap)\phi^a/a\) 的两个系数来检验，因为 \(a^{m-1}=(\frac ap)/a\bmod p\)。[Carlitz，式 (5.2)](https://www.e-periodica.ch/cntmng?pid=com-001%3A1953%3A27%3A%3A20) · [2024 年论文对该非消失的明确表述，注 3](https://math.colgate.edu/~integers/y22/y22.pdf#page=11)

## 2. 同一组准许阶数在两个中心留下的次数

设 \(Q\in\mathbf F_p[X]\) 非零，次数 \(D<p\)。若 \(Q\) 在 \(0,-1\) 的非零 Hasse 系数阶数都包含在同一组 \(\{u_1<\cdots<u_s=D\}\) 内，置 \(u_0=-1\)，则
\[
    u_i-u_{i-1}\le s-i+1\quad(1\le i\le s),\qquad
                        D+1\le s(s+1)/2.                              \tag{5}
\]
为证，先考虑至多 \(r\) 项的非零多项式，其次数小于 \(p\)。它在任一非零点的重数都小于 \(r\)，因为对互异的幂指数 \(b_j<p\)，矩阵 \((\binom{b_j}{k})_{0\le k<r,j}\) 在恰有 \(r\) 项时有非零行列式，等于 Vandermonde 行列式除以 \(\prod_{k<r} k!\)。更少项用实际项数。现在取 \(j=u_{i-1}+1\)，则 \(Q^{[j]}\ne0\)，在 0 的幂展开至多有 \(s-i+1\) 项，在 \(-1\) 的消失重数至少是 \(u_i-j\)。这里用 \((Q^{[j]})^{[k]}=\binom{j+k}{j}Q^{[j+k]}\)。这给第一组不等式，求和得末式。

固定 \(2\le M\le p-2\)，令 \(s_p(M)\) 为区间 \([2,M]\) 内的失活权数。对**每一条实际非零边**均有
\[
            \deg P_x \le p-M-1+s_p(M)(s_p(M)+1)/2.                   \tag{6}
\]
事实上，若在某个中心的阶 \(j\ge p-M\) 的系数非零，完整互反公式使 \(\Phi_j(1+x)\ne0\)，其中 \(1+x\in G\)；另一中心交换取向。故 \(j\) 活动，互补权 \(p-j\) 失活。此处 \(\deg P_x\le p-3\)，非零边也必有 \(x\ne1\)。取 \(N=p-M\)。若 \(d=\deg P_x\ge N\)，则 \(Q=P_x^{[N]}\) 的次数为 \(d-N\)。它在两个中心的准许阶数均包含在同一组 \(j-N\) 内，这里 \(N\le j\le d\) 且 \(p-j\) 失活。这就可用 (5)，得到 (6)。当 \(d<N\) 时 (6) 直接成立。知道各个失活权时，还可在每个候选 \(d\) 上逐一检查 (5) 的每个空档。[完整互反公式及取向](FIRST_CASE_TWO_FORCED_ZERO_GOLDEN_EDGES_AND_THE_FIBONACCI_DEGREE.md)

## 3. 异常素数的计数

令 \(X<p\le2X,\ 2\le M\le X-2\)。在黄金支，将 (3) 的整数整除数定义为 \(s_p^*(M)=\#\{2\le m\le M:p\mid g_{m-1}\}\)，对每个素数均可先计算。交换对 \(p,m\) 的求和，使用 \(p>X\)，得
\[
   \sum_{X<p\le2X} s_p^*(M)\le
        \frac{\sum_{n<M}\log g_n}{\log X}
        \ll \frac{M^2\log(2M)}{\log X}.                               \tag{7}
\]
于是令 \(M(p)=\lfloor p^{2/3}/(\log p)^\beta\rfloor\)。用区间内 \(M(p)\) 的最大值代入 (7)，再除以 \((\pi(2X)-\pi(X))\min\sqrt{M(p)}\)，所获平均为 \(O((\log X)^{1-3\beta/2})=o(1)\)。取此上界平方根为阈值，Markov 不等式给出除 \(o(X/\log X)\) 个素数外 \(s_p^*(M(p))=o(\sqrt{M(p)})\)。对二进区间求和得相对自然密度一。将 (3) 及 (6) 合用即得 (1) 的上界。

第三边非零时，已有 Fibonacci 正整数 \(A_d\) 满足 \(p\mid A_d,\ A_d\le d!3^{d-1}\)。将 (7) 改对 \(A_d\) 计算，并取 \(M(p)=\lfloor\sqrt p/(\log p)^\gamma\rfloor\)。每素的平均整除数是 \(O((\log X)^{1-2\gamma})=o(1)\)。所以在密度一集合上，这段内连一项都不被 \(p\) 整除，从而得 (1) 的下界。[第三边最高项的 Fibonacci 整除命题](FIRST_CASE_TWO_FORCED_ZERO_GOLDEN_EDGES_AND_THE_FIBONACCI_DEGREE.md)

对一般坐标轨道，整轨道权 \(m\) 失活时，已有非零整数结式 \(R_m\) 必被 \(p\) 整除，且 \(\log|R_m|=O(m^2\log(2m))\)。以 \(|R_m|\) 替代 \(g_{m-1}\) 后，(7) 的分子为 \(O(M^3\log(2M))\)。取 \(M(p)=\lfloor p^{2/5}/(\log p)^\delta\rfloor\)，除以素数个数及 \(\min\sqrt{M(p)}\) 后的平均为 \(O((\log X)^{1-5\delta/2})=o(1)\)。该例外集合只依赖指数，(6) 因此同时给出原三条边的 (2)。[一般轨道结式及其高度](FIRST_CASE_CUMULANT_INCIDENCE.md)

黄金支还有下列高端 Bernoulli 必要条件。固定 \(\alpha>1\)，取 \(M(p)=\lfloor p/(\log p)^\alpha\rfloor\)。将 (7) 除以素数个数及 \(\min M(p)\)，得平均为 \(O((\log X)^{1-\alpha})=o(1)\)。所以在密度一集合上，区间 \([2,M(p)]\) 内除 \(o(M(p))\) 个权外均活动。于是任何假想黄金解的指数必须有至少 \((1/2-o(1))M(p)\) 个不规则指标，就出现在 \(p-M(p)\le k\le p-3\)。同理取 \(M(p)=\lfloor\sqrt p/(\log p)^\gamma\rfloor,\ \gamma>1/2\)，平均失活权数为 \(o(1)\)，该段的所有奇权均强迫互补指标不规则。这些结论允许 \(\phi\bmod p\) 的阶随 \(p\) 任意增长。一般指数上仍须同时排除 (4)、第三边为零或 (1) 中间的次数。

对单个指数也可用无例外但较短的整段。若 \((M-1)!\phi^{M-2}<p,\ 2\le M\le p-2\)，则该段 \(2\le m\le M\) 的权全都活动，黄金支所有奇权 \(3\le m\le M\) 的互补指标全都不规则。故对任意固定 \(c<1,\ c>0\)，每个充分大的黄金候选指数都需要至少 \((c/2-o(1))\log p/\log\log p\) 个连续高端不规则指标，这里直接用 (3) 的高度界及 Stirling 公式即可。

逐项复算在 \(p\le199\) 的分裂素上比较六点原始有限和与 (3)，共 1960 个权，失活的 \((p,m)\) 仅有 \((59,12),(139,10)\)。另对 19700 个小特征首一多项式独立展开两个中心，逐一核对 (5) 每个空档。[六点与两个中心的复算](verify_first_case_golden_eulerian_content.py)

所需权三、五已有一项可证明的实际排除。对 Matsusaka 有限多重调和和行列式逐素保留误差，可知 \(B_{p-3},B_{p-5}\) 至少一项正则的指数在全体素数中的下相对密度大于 \(0.000013\)。这个密度不指定模五分裂型。[两个高端指标的正下密度证明](FIRST_CASE_POSITIVE_LOWER_DENSITY_FROM_TWO_HIGH_BERNOULLI_INDICES.md)
