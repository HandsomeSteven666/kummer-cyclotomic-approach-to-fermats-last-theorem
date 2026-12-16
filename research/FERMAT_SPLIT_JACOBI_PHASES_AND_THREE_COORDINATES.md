# 线性因子素上全部 Jacobi 和的相位与三个坐标的局部指数

后续式 (5)、(6) 已在原坐标的同一颗素、同一个奇权上合并本稿的两组剩余条件。在线性因子上，后续式 (11) 给一般指数的不同合格权数下界，式 (12) 将同一根理想的计数扩展到三个互素整数。[共同字符权与整数格点计数](FERMAT_JOINT_JACOBI_WEIGHTS_ON_COORDINATES.md)

设 \(x^p+y^p=Z^p\) 为本原正整数解，\(p\ge5\) 为素数，\(s=x+y\)。上一稿在 \(s\) 上找到了避开指定剩余类的素。此处计算当 \(\ell\mid s\) 在圆分域完全分裂时，各个上方素的相位之间究竟有什么关系。另一个可直接由原方程计算的量是三个取向的 Jacobi 和在主单位群里生成的格。二者分别记录模 \(\ell\) 的有限阶部分和更深位的变化。[上一稿的分解群及高度界](FERMAT_LINEAR_FACTOR_DECOMPOSITION_GROUPS.md)

**主要结果在式 (14)、(15)。** 式 (14) 只按实际非零相位的嵌入比例计入每颗素的重数，且范数的极限指数从 \(7/9\) 降至 \(2/3\)。式 (15) 进一步迫使第一情形及 \(p\mid Z\) 的分支偏离倒数相位；它所需的素可以与 (14) 的见证素不同。式 (7)、(8) 给同一素上三个线性因子的精确局部指数。

## 1. 去掉符号和一次单位根

令 \(F=\mathbf Q(\xi),\ \xi=\zeta_p,\ \pi=\xi-1,\ \Delta=\{\sigma_d:\xi\mapsto\xi^d\},\ R=\mathbf Z[\Delta],\ m=(p-1)/2\)。方括号 \([i]\) 表示模 \(p\) 的最小正代表。记
\[
 T_b=\{1\le i<p:i+[bi]<p\},\qquad
 \Theta_b=\sum_{i\in T_b}\sigma_{i^{-1}},\qquad 1\le b\le p-2.
\]
取 \(\nu=1\) 当 \(p\nmid Z\)，否则取 \(\nu=0\)。置
\[
 \alpha=(x+\xi y)/(1-\xi)^{1-\nu},\quad
 r=y/s\bmod p\quad(\nu=1),\qquad r=0\quad(\nu=0).
\]
沿用 \((\alpha)=I^p\)。对 \(I\) 的有向素因子按重数相乘，得 \(J_b=J(\psi,\psi^b)(I)\)。写
\[
 L_b=J_b/\bar J_b,\qquad D=\xi^{-2r}\alpha/\bar\alpha.
\]
则对任意 \(V_b\in R\)，有
\[
 L_b^p=D^{\Theta_b},\qquad
 \prod_b L_b^{V_b}=D^Q\quad\text{若 }\ \sum_b\Theta_bV_b=pQ,\quad Q\in R.        \tag{1}
\]
这里 \(a^{\sum n_d\sigma_d}=\prod_d(\sigma_da)^{n_d}\)。由 Jacobi 和的素理想分解，第一式两端有相同的理想，且各复绝对值均为一。单位商由 Kronecker 定理为单位根。\(J_b\equiv\pm1\bmod\pi^2\)，因为在每个剩余域中，去掉 \(0,1\) 后 \(t\) 和 \(1-t\) 的乘积均为 \(-1\)，其 \(p\) 次剩余特征为一，故求和的一次项为零。每颗支撑素的大小为 \(1\bmod p\)。又 \(\alpha/\bar\alpha\equiv\xi^{2r}\bmod\pi^2\)，所以两端都为 \(1\bmod\pi^2\)。\(F\) 中只有单位根一满足此式。第二式取 \(p\) 次幂后由第一式得到，再作相同的单位根检验。此步允许 \(I\) 非主。[Jacobi 和的取向及理想分解](FERMAT_CIRCULAR_UNIT_CANCELLATION_AND_EXTERNAL_ORDERS.md)

## 2. 分裂素上只有一组共同的未知量

设奇素 \(\ell\ne p,\ \ell^k\Vert s,\ \ell\equiv1\bmod p\)。在 \(\nu=1\) 时先取 \(\ell\equiv1\bmod p^2\)，第 6 节给出从原方程推出的分解条件。记 \(U=\mathbf Z/\ell^k\)，选取嵌入 \(\xi\mapsto z\in U^\times\)，用下标 \(d\) 表示在 \(\xi\mapsto z^d\) 处取值。置 \(a=\nu-2r\)，则 \(D_d=(-1)^\nu z^{ad}\) 于 \(U\)。选取互为倒数的参考根 \(H(-d)=H(d)^{-1}\)，使 \(H(d)^p=D_d\)。例如在普通取向可取 \(H(d)=-w^{a\widehat d}\)，其中 \(w^p=z,\ w^{p^2}=1,\ \widehat d=d^p\bmod p^2\)。分母取向可取 \(H=1\)。以下等式定义 \(j_b(d)\in\mathbf F_p\)。
\[
 (L_b)_d=z^{j_b(d)}\prod_{i\in T_b}H(di^{-1}).
\]
则存在同一个奇函数 \(v:\Delta\to\mathbf F_p\)，使得
\[
                 j_b(d)=\sum_{i\in T_b}v(di^{-1})\qquad(1\le b\le p-2).       \tag{2}
\]
证明。对任意 \(\sum_b\Theta_bV_b=0\bmod p\) 取整系数提升，由 (1) 在指定嵌入求值。\(D^Q\) 的值恰是各个参考根按 \(pQ\) 取幂后的积，消去后得到 \(\sum_{b,d}(V_b)_d j_b(d)=0\bmod p\)。换言之，该线性泛函在映射 \((V_b)\mapsto\sum_b\Theta_bV_b\) 的核上为零，故由像上的一个泛函给出。延拓到整个 \(\mathbf F_p[\Delta]\)，写成对各系数的加权和，权重即为 \(v(d)\)。每个 \(j_b\) 皆为奇函数，以 \((v(d)-v(-d))/2\) 替换原权重仍给出全部 \(j_b\)。

在奇函数基 \(d^t,\ t=1,3,\ldots,p-2\) 上，(2) 的第 \(b\) 行乘数为 \(C_b(t)=\sum_{i\in T_b}i^{-t}\)。全部行的共同像维数恰为
\[
          m-\#\{2\le u\le p-3:\ u\ \text{偶},\ p\mid{\rm num}(B_u)\}.       \tag{3}
\]
这里说的是线性映射的秩。每一个坐标点给出其中的一个向量。普通第一情形的已知必要条件 \(p\mid{\rm num}(B_{p-3})\) 特别迫使每个 \(j_b\) 的 \(d^3\) 系数为零。\(p=37\) 时共同遗漏权为 \(5\)。二元和单独还可能漏掉其他权，例如 \(p=31\) 的 \(11,21\)。模 \(p\) Stickelberger 理想的秩已有经典结果，以下直接计算以固定相位的指标方向。[第一情形 Bernoulli 条件的项目推导](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md) · [关于非正则指标与 Stickelberger 理想的原论文](https://www.sciencedirect.com/science/article/pii/0022314X86900648)

写 \(\omega\) 为 Teichmüller 特征，\(A_t=\sum_i i\,\omega(i)^{-t}\)。用 \(p\,1_{i\notin T_b}=i+[bi]-[(b+1)i]\) 得奇权的精确 \(p\) 进乘数
\[
 \sum_{i\in T_b}\omega(i)^{-t}
  =(\omega(b+1)^t-1-\omega(b)^t) A_t/p.                                  \tag{4}
\]
若 \(t>1\)，则 \(p\mid A_t\)。置 \(u=p-t\)，取 \(a_0^u\ne1\bmod p\)，令 \(c_i=\lfloor a_0 i/p\rfloor\)。置换最小代表给
\[
 \sum_i c_i i^{-t}=(a_0-a_0^t)A_t/p\bmod p,\quad
 (a_0^u-1)\sum_i i^u/p=u a_0^{u-1}\sum_i c_i i^{u-1}\bmod p .
\]
由 \(i^{u-1}=i^{-t}\bmod p\) 及幂和公式 \(\sum_{i=1}^{p-1}i^u/p\equiv B_u\bmod p\)，得 \(A_t/p\equiv B_u/u\bmod p\)。这里 \(2\le u\le p-3\)，幂和中的分母在 \(p\) 可逆。若所有 \(b\) 均满足 \((b+1)^t=1+b^t\bmod p\)，从 \(b=1\) 递推就有 \(d^t=d\) 对所有 \(d\) 成立，只有权一满足。权一时 \(A_1\equiv-1\bmod p\)，若每行皆零，(4) 使 \(\omega(d)\equiv d\bmod p^2\) 对 \(1\le d\le p-1\) 成立，与 \(\omega(p-1)=-1\) 矛盾。这证明 (3)。

## 3. 能同时避开全部等和比较的一组相位

在 \(\nu=0\) 的参考根 \(H=1\) 下，对任意有限多颗完全分裂素、各自任意正精度和各自任意奇函数 \(v\)，(2) 可以由同一颗全局主素理想的真实 Jacobi 和同时实现，且 \(\alpha=g^p\equiv1\bmod\ell^k\) 于每处。具体取 \(g\equiv1\bmod\pi^2\)，在对应嵌入取 \(g_d\equiv z^{v(d)/2}\bmod\ell^k\)。中国剩余定理给出互素于模数的代表 \(g_0\)。射线类 \([(g_0)]\) 含无穷多个一次素理想，因为该类由 Chebotarev 定理有正密度，而次数大于一的素在 \(F\) 中密度为零。它们的生成元可取 \(g\equiv g_0\) 于整个模数。于是 \(I=(g)\) 在完全分裂有理素上，\(L_b=(g/\bar g)^{\Theta_b}\) 由理想、绝对值和一次归一化决定。普通取向也可模拟任意预定的**比值** \(D_d=H(d)^p\) 模这些素幂。对每对 \(d,-d\) 选单位使 \(g_d/g_{-d}=H(d)z^{v(d)}\)，并取 \(\alpha=\xi^r g^p\)。这些模型没有要求一个全局 \(\alpha\) 具有原线性坐标表达式。[Milne，射线类域及 Chebotarev 定理](https://webusers.imj-prg.fr/~christophe.cornut/M2/Ref/Milne_CFT.pdf)

特别取 \(v(d)=d^{-1}\)。二元和的系数 \(\sum_{i=1}^m i=-1/8\bmod p\) 恒非零。若 \(u+v'=w+t\ne0\)，则 \(u^{-1}+v'^{-1}=w^{-1}+t^{-1}\) 会强迫 \(uv'=wt\)，从而两个无序对相同。因此分母取向的上述模型在每个嵌入同时避开全部非平凡等和二元比较。即便允许比较式整体乘 \(\xi^c\)，要在一个有理素的全部嵌入成立，仍需非零倍的 \(d^{-1}\) 等于 \(cd\) 对所有 \(d\) 成立，\(p\ge5\) 时不可能。由于 \(L_1=J_1^2/(NI)\)，这也检验了上一稿直接比较 \(J_1\) 的方法。

一个可直接求和的例子是 \(p=5,\ell=11,\ z=3,\ g=-3-2\xi^2+3\xi^3\)。其范数为素数 \(691\)，取 \(\xi\mapsto320\bmod691\) 得 \(g=0\)。模 11 的四个 \(g_d\) 为 \(5,9,3,3\)，五次幂均为一，且 \(g/\bar g\equiv1\bmod\pi^2\)。模 11 的 \(L_1,L_2,L_3\) 的相位依次为 \((1,3,2,4),(3,4,1,2),(1,3,2,4)\)。

另有一个次数限制。若一组比较的正系数总和、负系数绝对值总和都小于 \(p\)，则 \(W=\sum_b\Theta_bV_b\) 的各个整数系数绝对值均小于 \(p\)。因此 \(W\equiv0\bmod p\) 强迫 \(W=0\)，(1) 给出的比较已是全局恒等式。即便只要求在所有奇相位上为零，同样对 \(W_d-W_{-d}\) 可用界 \(\sum_{b,d}|(V_b)_d|\)；此总数小于 \(p\) 就迫使 \(W\) 为偶，因 \(D\bar D=1\)，原乘积亦恒为一。

## 4. 原整数坐标的精确比值与相对类数

取奇素 \(\ell\mid s,\ \ell\ne p\)，本节起允许任意分解型。令 \(\mathcal O_\ell=\mathbf Z_\ell[\xi]\)，上标 \(-\) 表示共轭反号部分，其一组基为 \(u_j=\xi^j-\xi^{-j},\ 1\le j\le m\)。设
\[
 B_d=\frac{\sigma_dD}{(-1)^\nu\xi^{(\nu-2r)d}},\qquad
 c_d=\frac{\xi^d+1}{\xi^d-1},\qquad T=\frac{x+y}{y-x}.
\]
因为 \(x,y\) 互素且 \(\ell\) 为奇素，\(v_\ell(T)=k\)。化简同一对整数坐标的分子、分母给出精确等式
\[
 \frac{B_d-1}{B_d+1}=T c_d,\qquad
 c_d=\frac1p\sum_{j=1}^m (2[jd^{-1}]-p)u_j .                              \tag{5}
\]
第一式由 \(B_d=(1+(s/y)/(\xi^d-1))/(1+(s/y)/(\xi^{-d}-1))\) 及两个倒数之和为 \(-1\) 得到。第二式用 \((\xi-1)\sum_{j=1}^{p-1}j\xi^j=p\) 及 \(1=-\sum_{j=1}^{p-1}\xi^j\) 得到。

令 \(C=(2[jd^{-1}]-p)_{j,d=1}^m,\ h^-=h(F)/h(F^+)\)。则
\[
                   |\det C|=(2p)^{m-1}h^- .                                 \tag{6}
\]
将每个奇乘法特征限制到 \(1,\ldots,m\)，得一组特征向量。相应特征值为 \(\sum_{a=1}^{p-1}a\chi(a)\)（特征集在取逆下不变），因为合并 \(a,-a\) 的项正好给 \(2a-p\)。对全部奇特征相乘，用素导子相对类数公式即得 (6)。故 (5) 左边各列生成的格，在 \(\ell^k\mathcal O_\ell^-\) 中的指数恰为 \(\ell^{v_\ell(h^-)}\)。[Agoh，素导子相对类数公式 (1.2)](https://mathsapplication.com/wp-content/uploads/2023/07/10.13164-ma-2012-01.pdf)

## 5. 三个坐标上由全部 Jacobi 和生成的格

对 \(\mathcal O_\ell\) 的单位 \(z\)，将各不分歧局部分量的剩余域单位取 Teichmüller 提升后从 \(z\) 除去，再取 \(\ell\) 进对数，记为 \(\log_\ell z\)。取三个分子 \(x+\xi y,\ y-\xi Z,\ x-\xi Z\)，各按其遗漏坐标是否被 \(p\) 整除选择 (1) 的分母；若遗漏坐标带负号，只影响原等式写法。三者的 Jacobi 比值依次记作 \(L_{0,b},L_{y,b},L_{x,b}\)。在 \(\ell\) 上它们都是单位。每种取向的所有 \(b\) 和所有共轭的对数的 \(\mathbf Z_\ell\) 张成格记为 \(\Lambda_0,\Lambda_y,\Lambda_x\)。用对应 \(b,d\) 的两侧积 \(L_{y,b}L_{x,b}\) 同法定义 \(\Lambda_{xy}\)。

写 \(h=v_\ell(Z)\)，则 \(k=ph\)，因为 \((x^p+y^p)/(x+y)\equiv p y^{p-1}\bmod\ell\)。令 \(A=\sum_{i=1}^{p-1}i\sigma_{i^{-1}}\) 作用于 \(\mathcal O_\ell^-\)。有
\[
    \Lambda_y=\Lambda_x=\ell^h A\mathcal O_\ell^- ,
    \qquad \Lambda_{xy}=\ell^{2h} A\mathcal O_\ell^- .                       \tag{7}
\]
若 \(k>v_\ell(h^-)\)，则
\[
    \Lambda_0=\ell^k A C\mathcal O_\ell^- ,
    \qquad
    [\,\Lambda_y:\Lambda_0\,]=\ell^{(k-h)m+v_\ell(h^-)} .                    \tag{8}
\]
矩阵 \(C\) 在 \(u_j\) 基中作用。\(\Lambda_y\) 在 \(\ell^h\mathcal O_\ell^-\) 中的指数为 \(\ell^{v_\ell(h^-)}\)，\(\Lambda_0\) 在 \(\ell^k\mathcal O_\ell^-\) 中的指数为 \(\ell^{2v_\ell(h^-)}\)。**每颗完全分裂的线性素都满足 (8) 的条件**。例如指数 37 有 \(h^-=37\)，所有奇素 \(\ell\ne37\) 的两个归一化指数均为一。类数素因子与分裂条件也可能重合，例如 \(p=241\) 的 \(h^-\) 含素因子 \(2359873\equiv1\bmod241\)；这里只是类数运算。

证明分三步。首先，(1) 给出 \(p\log_\ell L_b=\Theta_b\log_\ell(\alpha/\bar\alpha)\)。在反号空间有整群环等式
\[
 p\Theta_b=(\sigma_{b+1}-1-\sigma_b)A,\qquad
 \sum_{b=1}^{p-2}\Theta_b=-A .                                              \tag{9}
\]
第一式为进位恒等式，常数系数的整组范数算子在反号空间为零。第二式由望远镜求和及 \(\sigma_{-1}=-1\) 得到。故所有 Jacobi 行在任一共轭稳定的对数格上生成的恰为 \(A\) 的像。\(A\) 在基 \(u_d\) 上的矩阵为 \(C^{\mathsf T}\)，由 \(i\) 和 \(p-i\) 合并可验，因而可单射约去。

其次，令 \(q=Z/y,\ q'=Z/x,\ P_d(t)=(1-\xi^dt)/(1-\xi^{-d}t)\)。两个侧面原比值去掉有限阶因子后分别给 \(P_d(q),P_d(q')\)。在 \(\ell\) 处 \(x/y=-(1-q^p)^{1/p}\)，根选取模 \(\ell\) 为一的分支。故 \(q'=-q+O(\ell^{(p+1)h})\)。由
\[
 \log P_d(q)=-\sum_{n\ge1}u_{dn}q^n/n,\qquad
 P_d(q)P_d(-q)=P_{2d}(q^2)
\]
可知两个单侧的首项分别是 \(-q u_d,q u_d\)，积的首项为 \(-q^2 u_{2d}\)。替换 \(q'\) 与 \(-q\) 的误差在 \(\ell^{(p+1)h}\) 内，因为两个相应单位的商在该层。对任意奇 \(\ell\)，级数在除去首项后均比首项至少深一层。两处的基 \(u_d\) 和 \(u_{2d}\) 只差符号与排列，故三个原比值格分别为 \(\ell^h\mathcal O_\ell^-,\ell^h\mathcal O_\ell^-,\ell^{2h}\mathcal O_\ell^-\)。这证明 (7)。

最后，由 (5)，\(\log_\ell B_d/(2T)=c_d+\sum_{j\ge1}T^{2j}c_d^{2j+1}/(2j+1)\)。当 \(k=ph\ge5\) 时，余项落在 \(\ell^k\mathcal O_\ell\)，因为 \(2jk-v_\ell(2j+1)\ge k\)。在上述基中，除以 \(2T\) 后的矩阵为 \(M+E,\ M=C/p,\ E\equiv0\bmod\ell^k\)。若 \(k>v_\ell(h^-)\)，(6) 给 \(M^{-1}E\equiv0\bmod\ell\)，故 \(M+E=M(1+M^{-1}E)\) 与 \(M\) 的列格相等。用 (9) 得 (8)。Hadamard 不等式给 \(h^-\le 2p(\sqrt m/2)^m<p^p\)；完全分裂时 \(\ell>p\)，所以 \(v_\ell(h^-)<p\le k\)。

在 \(p=241,\ell=2359873\) 的例子中，\(v_\ell(h^-)=1\)，矩阵 \(C,C^{\mathsf T}C\) 模 \(\ell\) 的秩分别为 119、118。因此 (8) 中的指数平方在这个类数例子里对应两个独立的剩余方向。

## 6. 全部线性素上的实际非零相位及其最小总量

令 \(f=\operatorname{ord}_p(\ell)\)。在 \(\nu=1\) 时有 \(\ell^f=1\bmod p^2\)。这里也可从 (1) 导出这一原坐标的同余。因 \(p\nmid Z\)，\(x,y\) 中至少一个是 \(p\) 单位，把它选作遗漏的坐标。另一坐标记作 \(c\)，取普通分子 \(c-\xi Z\)。它在 \(\ell\mid Z\) 处给 \(D\equiv\xi^{-2r'}\)，其中 \(r'=-Z/(c-Z)\ne0\bmod p\)，分母模 \(p\) 是遗漏坐标的负数。由 (4) 的权一结论，有一个 \(b\) 使 \(C_b(1)\ne0\)。故在 \(\mathbf F_{\ell^f}\) 中一个本原 \(p\) 次单位根具有 \(p\) 次根，所得同余即证。

对任意奇 \(\ell\mid s,\ell\ne p\)，于含 \(z\) 的 \(f\) 次不分歧环模 \(\ell^k\) 使用 (2)。在 \(\nu=1\) 时该环也含 \(w\)，且 \(\ell\equiv\widehat\ell\bmod p^2\)，因为 \(\ell\bmod p^2\) 的阶素于 \(p\)。在 \(\nu=0\) 时 \(H=1\)。因此上述标准参考根与 Frobenius 相容，\(j_b(\ell d)=\ell j_b(d)\)。对 (2) 的 \(v\) 用 \(f^{-1}\sum_{n=0}^{f-1}\ell^{-n}v(\ell^n d)\) 代替，得到相同的各行。这样 \(v(d)=\sum_t v_t d^t\) 的权均为奇数且满足 \(f\mid t-1\)。

设 \(J=J_1,\ N=NI=Z/n\)，其中 \(n^p=s\) 或 \(ps\)，分别对应 \(\nu=1,0\)。置 \(S=\sum_{i=1}^m[i^{-1}],\ \kappa=aS/2\bmod p,\ L=\kappa(3-\widehat3)/p\bmod p\)，并取
\[
 W_0=\xi^{-L}N J^3/\sigma_3 J,\qquad V=W_0/N,\qquad
 \varepsilon=\left(\frac{-3}{p}\right)^\nu .
\]
有 \(V\bar V=N^2\)。在上述剩余环内，
\[
 (\sigma_d(W_0/\bar W_0))=z^{P_\ell(d)},\qquad
 P_\ell(d)=3j_1(d)-j_1(3d)
 =\sum_{\substack{t=3,5,\ldots,p-2\\f\mid t-1}}
       (3-3^t)(2^t-2)\frac{B_{p-t}}{p-t}\,v_t\,d^t.                         \tag{10}
\]
确实，\(W_0/\bar W_0=\xi^{-2L}L_1^3/\sigma_3L_1\)。第 2 节标准参考根乘积在立方与 \(\sigma_3\) 的商中给 \(z^{aS d(3-\widehat3)/p}=z^{2Ld}\)，常数符号消去。余下的系数由 (4) 给出。(10) 的非零性由实际 Jacobi 和唯一确定。

再令
\[
 s_{\rm ph}=\prod_{\substack{\ell^k\Vert s,\ \ell\notin\{2,3,p\}\\P_\ell\ne0}}\ell^k,
 \qquad m'=2\#\{i\in\mathbf Z:p/6<i<p/3\},\qquad
 \beta_p=\tfrac12(1+m'/(p-1)).
\]
则
\[
 \boxed{\quad s_{\rm ph}\ \ge\
 \frac{s}{2p^{(1+1/(p-1))(1-\nu)}\,N^{\beta_p}}>1,\qquad
 \beta_p\longrightarrow\tfrac23 .\quad}                                     \tag{11}
\]
特别地，必有一颗实际的 \(\ell\ge5,\ \ell\ne p\) 和一个奇权 \(t\ge3\)，在该素的相位中 \(v_t\ne0\)，且
\[
 \ell^{t-1}=1,\qquad 2^{t-1}\ne1,\qquad 3^{t-1}\ne1\pmod p,\qquad
 p\nmid{\rm num}(B_{p-t}).                                                    \tag{12}
\]
这一对 \(\ell,t\) 也满足上一稿对 \(\pm2,\pm3\) 的分解群限制。

还可在 (11) 的左边只按**真正出现非零相位的嵌入比例**计入重数。令 \(a_\ell=\#\{d\in\Delta:P_\ell(d)\ne0\}/(p-1)\)，则
\[
 \prod_{\substack{\ell^k\Vert s\\ \ell\notin\{2,3,p\}}}\ell^{k a_\ell}
       \ \ge\ \frac{s}{2p^{(1+1/(p-1))(1-\nu)}N^{\beta_p}}.                 \tag{14}
\]
例如，仅知道某一颗很大的分裂素具有一个非零标签，仍须按其非零标签的比例核算它能贡献多少。

**高度估计。** 在每颗 \(\ell^k\Vert s,\ell\ne p\) 上有同一个符号
\[
                    W_0^p\equiv\varepsilon N^{2p}\pmod{\ell^k}.               \tag{13}
\]
由[上一稿式 (4)](FERMAT_LINEAR_FACTOR_DECOMPOSITION_GROUPS.md) 写 \(J^p=C_0G^\nu\xi^\kappa\bmod\ell^k\)，其中 \(C_0\) 有理，\(G\bar G=p,\ G^2=(-1)^m p,\ \sigma_3G=(3/p)G\)。与复共轭相乘给 \(C_0^2p^\nu=N^p\bmod\ell^k\)，代入 \(W_0^p\) 即得 (13)。归一化 \(J\) 的正负不影响此计算。于奇素处，若 \(P_\ell=0\)，则 \(W_0^2\equiv N^4\)，解在每个局部分量上皆为 \(\pm N^2\)，而 (13) 将其全部定为 \(\varepsilon N^2\)。对 2、3 用上一稿第 7 节求和变量置换所得的有理性，因 \(p\) 次幂在有理 \(2\) 进和 \(3\) 进单位模这些素幂上均为双射，(13) 给出同一个符号。

因此有理比较常数可固定为 \(2\varepsilon N\)。取
\[
                   U=V+\bar V-2\varepsilon N=(V-\varepsilon N)^2/V .
\]
上述每颗相位为零的线性素都使 \(U\) 获得 \(2k\) 层。若 \(p\mid Z\)，置 \(k_p=v_p(s),\ e=p-1\)；\(D\equiv1\bmod\pi^{e k_p-1}\)，由 (1) 及 \(L_1\equiv1\bmod\pi^2\) 得 \(L_1\equiv1\bmod\pi^{e(k_p-1)-1}\)（对深度至少二的主单位取 \(p\) 次幂，深度恰增 \(e\)，恒等于一时单独成立）。此时 \(L=0,\varepsilon=1\)，且 \(W_0/N^2\equiv1\bmod\pi\)，其平方为 \(W_0/\bar W_0\)。故 \(U\) 至少获得 \(2(e(k_p-1)-1)\) 层。

在每颗 \(\lambda^j\Vert N\) 上方，\(v(V)/j=3\,1_C-1_{C'}\) 为 \(-1,0,2,3\) 之一，其中 \(C\) 是半区间的取逆标记，\(C'\) 为其乘法平移，来自 \(\sigma_3 C\)。恰有 \(m'\) 个标记使 \(V,\bar V\) 之一的赋值为 \(-j\)。这个计数由 \(p/6<i<p/3\) 及其负数给出。故 \(|N_{F/\mathbf Q}U|\) 的分母至多 \(N^{m'}\)。\(m'>0,\ N>1\) 还保证 \(V\ne\varepsilon N\)，因为 \(V\) 确有负赋值。所有复嵌入有 \(|U|\le4N\)。合并这些估计并开 \(2e\) 次根即得 (11) 的下界。它严格大于一：\(\beta_p\le1,\ s>Z\)。若 \(p\nmid Z\)，还有 \(n\ge2\)；若 \(p\mid Z\)，则 \(n\ge p^3\)，由原坐标的第二情形深度给出。\(m'/e\to1/3\) 给出极限。以 \(p=37\) 为例，\(m'=12,\ \beta_p=2/3\)。上一稿比较两个共轭迹时，分母的支撑包括两个平移，此处只需一次。

对 (14)，在 (10) 相位为零的每个嵌入分别用 (13)，就有 \(V\equiv\varepsilon N\bmod\ell^k\)。因此 \(\ell\) 对 \(U\) 的范数分子贡献至少 \(2k(p-1)(1-a_\ell)\) 层；每个剩余次数为 \(f\) 的局部分量恰计 \(f\) 次。其余估计与 (11) 相同。

## 7. 原整数点还必须偏离倒数相位

第 3 节的倒数函数在 (14) 可以使每个标签都非零。换用 \(J_2=J(\psi,\psi^2)(I)\)，可以给偏离这个函数的部分单独估计。此节的条件是
\[
                a\,C_2(1)=0\bmod p .
\]
当 \(p\mid Z\) 时 \(a=0\)。整个第一情形也满足条件：已有 \(q_p(2)=q_p(3)=0\)，故 \(\omega(2)\equiv2,\ \omega(3)\equiv3\bmod p^2\)，代入 (4) 即得 \(C_2(1)=0\)。[第一情形的两个费马商](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

写 \(b_0=[1/2]\bmod p\)（即 \(2b_0=1\bmod p\)），令
\[
 Q_\ell(d)=2j_2(d)-j_2(b_0d),\quad
 b_\ell=\#\{d:Q_\ell(d)\ne0\}/(p-1),\quad
 m''=2\#\{i\in\mathbf Z:p/6<i<p/4\}.
\]
这里对 \(\ell=2\) 也取第 6 节的定义，(1)、(2) 及 Frobenius 协变性在该剩余环照样成立，因为 \(\mu_p\) 的约化仍单射。则
\[
 \prod_{\substack{\ell^k\Vert s\\\ell\ne p}}\ell^{k b_\ell}
 \ \ge\ \frac{s}{2p^{(1+1/(p-1))(1-\nu)}N^{\gamma_p}}>1,\qquad
 \gamma_p=\tfrac12+\frac{m''}{p-1}\ \longrightarrow\ \tfrac23 .              \tag{15}
\]
因为 \(2-b_0^{\,p-2}=0\bmod p\)，这里的全部贡献都来自倒数权 \(p-2\) 以外。在第一情形，权一的乘数亦为零，权三由 \(p\mid{\rm num}(B_{p-3})\) 消去。因此存在一颗 \(\ell\mid s\) 和一个实际出现的奇权 \(5\le t<p-2\)，满足
\[
 \ell^{t-1}=1,\quad 2^{t+1}\ne1,\quad 3^t\ne 1+2^t\bmod p,\qquad
 p\nmid{\rm num}(B_{p-t}).
\]
这里 (15) 和 (14) 所需的素可以不同。

证明。对 \(\nu=0\) 取 \(a=0\)，对 \(\nu=1\) 固定其整数代表。令 \(S'=\sum_{i\in T_2}\widehat{i^{-1}}\bmod p^2,\ c=(a S'(2-\widehat b_0)/p)/2\bmod p\)；条件保证可以先除以 \(p\)。置
\[
 V'=\xi^{-c}J_2^2/\sigma_{b_0}J_2,\qquad \eta=(-1)^{m\nu},\qquad U'=V'-\eta\bar V'.
\]
由标准参考根的乘积及 (2)，在第 \(d\) 个嵌入上 \(V'/\bar V'\equiv\eta z^{Q_\ell(d)}\bmod\ell^k\)。故每个 \(Q_\ell(d)=0\) 的嵌入给 \(U'\) 至少 \(k\) 层。在 \(p\mid Z\) 时 \(c=0,\eta=1\)，由 (1) 对 \(L_2\) 作第 6 节相同的 \(p\) 进计算，得 \(U'\) 至少 \(e(k_p-1)-1\) 层。

所有复绝对值 \(|U'|\le2\sqrt N\)。于 \(\lambda^j\Vert N\) 的各上方素，\(v(V')/j=2\,1_C-1_{C'}\)，\(C,C'\) 是 \(T_2\) 取逆后及其 \(b_0\) 平移的集合，且 \(V'\bar V'=N\)。两共轭的赋值不可能相等，因其差除以 \(j\) 为奇数。分母只在 \(C\triangle C'\) 上出现，各处恰一份 \(j\)。为计算基数，在 \(0<u<1\) 内 \(T_2\) 的区间为 \((0,1/3)\cup(1/2,2/3)\)；与 \(\{2u\}\) 的指示值相异的区间为 \((1/6,1/4)\cup(3/4,5/6)\)，所以分母至多 \(N^{m''}\)。取范数即得 (15)。长度为 \(p/12\) 的开区间含整数个数至多 \(p/12+1\)，故 \(p\ge 11\) 时 \(m''\le(p-1)/2\)，\(p=5,7\) 的值为 \(2,0\)。于是 \(\gamma_p\le1\)，严格性与 (11) 相同。

式 (14)、(15) 给两个不同权重乘子的非零总量，式 (7)、(8) 给原整数三个取向在同一素处的更深层数据。仍须将这些要求转化成彼此不相容的全局界，或给出能反复使用的严格下降。

[相位、有限域 Jacobi 和、三个坐标的高精度对数及类数行列式复算](verify_fermat_split_jacobi_phases.py)
