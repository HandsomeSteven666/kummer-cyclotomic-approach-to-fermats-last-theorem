# 第一情形六点轨道的精确深度与进位多项式的初等因子

设 \(p\ge11\) 为素数，\(\omega:\mathbf F_p^\times\to\mathbf Z_p^\times\) 为 Teichmüller 提升。在 \(t\ne0,1\) 上，用 \(t\mapsto1-t,1/t\) 生成坐标置换。普通轨道有六个点，其余轨道为 \(\{-1,2,1/2\}\) 与 \(t^2-t+1=0\) 的两个点（若存在）。定义
\[
 h(t)=v_p(\omega(t)+\omega(1-t)-1),\qquad n=(p-3)/2,\qquad d=\lfloor n/3\rfloor.
\]
该深度在轨道上恒定。交换两个提升不改其和，倒置 \(t\) 将括号中的数乘以 \(-1/\omega(t)\)。下式保留[进位多项式](FERMAT_FIRST_CASE_TRILOGARITHM_ON_THE_SIX_POINT_QUOTIENT.md#2-以多项式重根精确选出所有普通费马进位轨道)的有理系数，而非仅取其模 \(p\) 约化：
\[
 A(Z)=\sum_{j=0}^{d}\frac1{2j+1}\binom{n-j}{2j}Z^j\quad\in\mathbf Z_{(p)}[Z].
 \tag{1}
\]
其首项与 \(d\) 都是 \(p\) 进单位。令 \(C_p=\mathbf Z_p[Z]/(A,A')\)，其中导数对 \(Z\) 取。

## 1. 进位深度的逐轨道分解

**定理（本稿推导）。** 模 \(p\) 点的普通六点轨道记为 \(O\)。则
\[
 C_p\simeq\bigoplus_{O:\,h(O)\ge2}\mathbf Z_p/p^{h(O)-1}\mathbf Z_p,
 \qquad
 v_p(\operatorname{disc} A)=\sum_{O\ {\rm 普通}}(h(O)-1).
 \tag{2}
\]
故对任意 \(k\ge2\)，深度至少 \(k\) 的普通轨道数为 \(\dim_{\mathbf F_p}(p^{k-2}C_p/p^{k-1}C_p)\)。有限模可用首一化的 \(A\) 的商代数中乘 \(A'\) 的矩阵计算。其 Smith 对角元中每个正 \(p\) 赋值对应一条轨道。

**证明。** 写 \(u=x(1-x),\ Q=1-u,\ Z=u^2/Q^3\)。整数多项式
\[
 f(x)=\frac{1-x^p-(1-x)^p}{p}=g(x)A(Z(x)),\qquad g(x)=uQ^n
 \tag{3}
\]
给出所需的特征零提升。取三个数 \(x,1-x,-1\)，对 \(-\log(1-QY^2+uY^3)\) 比较 \(Y^p\) 系数：写 \(p=2(n-3j)+3(2j+1)\)，所得系数恰为 (1)。

先定位公共剩余根。\(\bar f'(x)=\big(1-x^{p-1}\big)/(1-x)\)。它的每个零点都在 \(\mathbf F_p\setminus\{0,1\}\)，且 \(\bar f''(t)=1/[t(1-t)]\ne0\)。普通纤维上的 \(g,Z'\) 都是单位，故 \(\bar A,\bar A'\) 的普通公共根正好来自 \(\bar f(t)=\bar f'(t)=0\)，每个 \(\bar A\) 的重根恰二重。反之 \(\bar A(0)=1\)，\(Q=0\) 对应无穷，而在 \(Z=4/27\) 的三个对角点分歧指数为二。因此只要 \(\bar A\) 在该分歧值为零，\(\bar f\) 的二重性就使 \(\bar A\) 只有单零。由此公共根全是普通轨道给出的 \(\mathbf F_p\) 单点，且 \(\bar A'\) 在这些点均为单零。轨道间靠 \(Z\) 区分，因为这个次数六的函数受六个变换保持。

固定一条普通轨道，取 \(T=\omega(t),\ U=\omega(1-t),\ W=T+U\)。它有一个特征零临界点
\[
 s=T/W,\qquad
 f'(s)=0,\qquad f(s)=\frac{1-W^{1-p}}p.                              \tag{4}
\]
这里 \(W\equiv1\bmod p\)，所以 \(v_p(f(s))=h(t)-1\)。普通轨道上 \(W\ne1\)，否则在复嵌入中两个单位根之和为一，二者只能是共轭本原六次根，约化即给 \(t^2-t+1=0\)。因而普通深度都是有限的。(4) 同时证明 \(\bar f(t)=0\) 等价于 \(h(t)\ge2\)。

设 \(m=h(t)-1\ge1\)，取 \(z=Z(s)\)。由 (3) 得 \(v_p(A(z))=m\)。在 \(s\) 处求导得 \(A'(z)=-g'(s)A(z)/(g(s)Z'(s))\)，故 \(v_p(A'(z))\ge m\)，包括 \(g'(s)=0\) 的情形。由上段的单零性，存在唯一 \(\beta\equiv z\bmod p\) 使 \(A'(\beta)=0\)，并有 \(\beta-z\in p^m\mathbf Z_p\)。Taylor 展开给
\[
 A(\beta)-A(z)\in p^{2m}\mathbf Z_p,\qquad v_p(A(\beta))=m.          \tag{5}
\]
把 \(A'\) 首一化并作 Hensel 分解，每个公共根给一个线性因子 \(Z-\beta\)。其余因子的约化与 \(\bar A\) 互素，因而它们在 \(C_p\) 中贡献零。每个线性因子的贡献由 (5) 恰为 \(\mathbf Z_p/p^m\)。这些因子两两互素，中国剩余定理给出第一式。首项为单位且结果式的赋值为余核的长度，得到第二式。若 \(d=1\)，\(A'\) 为单位，判别式按常规定为一，结论仍成立。

判断最大深度还可省去矩阵。用有理多项式的扩展欧几里得算法取唯一的 \(V\in\mathbf Q[Z]\)，使 \(\deg V<d,\ V A'\equiv1\pmod A\)；(2) 已保证逆元存在。以 \(b_p\) 为 \(V\) 的全部系数既约分母的最小公倍数，则
\[
       v_p(b_p)=\max\bigl(\{0\}\cup\{h(O)-1:O\ {\rm 普通}\}\bigr).
       \tag{2a}
\]
的确，\(p^r\) 消去整个商环 \(C_p\) 当且仅当 \(p^r\cdot1=0\) 于该环，亦即 \(p^r V\) 属于 \(\mathbf Z_p[Z]/(A)\)。\(A\) 首项是单位，次数小于 \(d\) 的代表唯一，故这等价于 \(p^r V\) 的系数均整。结合 (2) 即证。

## 2. 保留全部重排条件及两个特殊轨道

可只对一组指定的普通轨道 \(\mathcal S\) 计算 (2)。将每个 \(B_jD_j(X)\) 对六次纤维多项式取余，用余式的六个系数与 \(\gcd(\bar A,\bar A')\) 取首一最大公因式，得到只留所选全部 Mirimanoff 条件的 \(E_{\mathcal S}\)。由于公共根在 \(\bar A'\) 中都是单根，\(E_{\mathcal S}\) 与 \(\bar A'/E_{\mathcal S}\) 互素。取其在首一化 \(A'\) 中的首一 Hensel 因子 \(H_{\mathcal S}\)，令 \(C_{p,\mathcal S}=\mathbf Z_p[Z]/(H_{\mathcal S},A)\)。则 (2) 的同一分解只取 \(O\in\mathcal S\)。判断 \(h\ge5\) 时所有计算均可在模 \(p^4\) 下进行。取 \(\mathcal S\) 为所有普通进位轨道即恢复 \(C_p\)。[六次数式与全重排余式](FERMAT_FIRST_CASE_TRILOGARITHM_ON_THE_SIX_POINT_QUOTIENT.md#2-以多项式重根精确选出所有普通费马进位轨道)

对三点轨道，取 \(t=2\)，则 \(h=v_p(\omega(2)-2)=v_p(2^{p-1}-1)\)，因为 \(2/\omega(2)\equiv1\bmod p\) 且 \(p\nmid p-1\)。两点轨道的深度为无穷，它已由 Granville–Monagan 引理 13 对实际第一情形的坐标比排除，文中的小指数由其有限定理覆盖。[引理 13，第 341 页](https://dms.umontreal.ca/~andrew/PDF/FLTIformany.pdf#page=13)

因此若 \(\mathcal S\) 采用实际第一情形的全部经典偶指标条件，则一切第一情形反例的指数必满足
\[
       p^5\mid 2^{p-1}-1\quad\text{或}\quad
          p^3 C_{p,\mathcal S}\ne0 .                                  \tag{6}
\]
这来自原整数三元组给出的第五位提升 \(h\ge5\)。普通分支必须由**同一条**通过全部指定重排条件的轨道贡献至少四位初等因子。(6) 并未证明两个选项对所有指数同时失败。[原整数三元组的第五位提升，式 (5)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#3-第一情形的三个加权等式)

还可用一个有理逆元合并全部有限深度轨道。置
\[
 J(Z)=(27Z-4)A'(Z),\qquad V^*J\equiv1\pmod A,\qquad \deg V^*<d,
\]
以 \(b_p^*\) 为 \(V^*\) 的全部系数既约分母的最小公倍数。则有单个整数上的必要条件
\[
 v_p(b_p^*)=\max_{O\,\text{普通或三点}}(h(O)-1),\qquad
 \boxed{\quad\text{第一情形反例}\ \Longrightarrow\ p^4\mid b_p^*.\quad}   \tag{7}
\]
事实上在 \(x=1/2\) 处由 (3) 得出
\[
 A(4/27)=\frac{1-2^{1-p}}{p(1/4)(3/4)^n}\ne0.
\]
其赋值恰为三点轨道的 \(h-1\)。若正，则 \(\bar A'(4/27)\ne0\)，故 \(27Z-4\) 为 \(J\) 在该剩余类的唯一因子且根为 \(4/27\) 自身，贡献一个阶 \(p^{h-1}\) 的循环群。若赋值为零，该处商环为零。其他公共剩余根上的 \(27Z-4\) 是单位，证明 (2)、(2a) 的分解与分母论证原样成立。(7) 的左端仅依赖二项式系数与有理多项式逆。若须同时纳入全部 Mirimanoff 条件，同样在首一化 \(J\) 中保留通过测试的公共根对应的 Hensel 因子；对角根直接使用三个参数检验。

在 \(p=59\) 的未加 Mirimanoff 的商上，\(\gcd(\bar A,\bar A')=Z^2-21Z-9\)，给两条普通轨道，可分别取 \(t=4,5\)。\((W-1)/59^2\) 的两个剩余依次为 \(8,35\)。故判别式被 \(59^2\) 整除，而 \(C_{59}\simeq(\mathbf Z/59)^2\)，这里没有任何深度三的普通轨道。在 \(p=1093\) 处，乘 \(A'\) 的矩阵有两个正 Smith 赋值 \(1,1\)，改乘 \(J\) 后得到 \(1,1,1\)，第三项来自真实出现的对角进位。独立程序逐一复核 \(11\le p<360\) 的 68 个素数的局部 Smith 指数、整数判别式赋值和 Teichmüller 深度，并在 \(p<100\) 时另算有理逆元的实际系数分母。[复算脚本](verify_first_case_smith_factors_of_the_carry_polynomial.py)
