# 非主根理想状态的全局杯积与奇部修正

日期：2026-11-13。本页回到整数起点的全局问题，把[旧杯积约束](GLOBAL_CUP_CONSTRAINT_FROM_FERMAT_STATE.md)从实子域主化假设 (P+) 推广到一般根理想状态。得到的精确关系多了一个奇不分歧根式的二次修正。若实际不规则集满足一个加法条件，该修正由字符理论消失，旧的线性关系遂无需 (P+)；真实杯积的注入性仍是额外算术输入。

这不是完整 FLT，也未扩大已有连续指数范围。没有调用已有完整 FLT 证明。不作优先权声明。伪单位的全局杯积使用下文明确列出的理想公式；未将“各处 Hilbert 符号为零”当成全局杯积为零。

## 1. 一般状态与主结论

令 \(p\ge7\)、\(K=\mathbb Q(\zeta_p)\)、\(F=K^+\)、\(\lambda=1-\zeta_p\)、\(\kappa=\lambda\bar\lambda\)、\(h=(p-1)/2\)，并令 \(S\) 只含 \(\lambda\)。采用[一般根理想状态](SECOND_CASE_CONJUGATE_PRIME_DESCENT.md#1-一般状态的两类根式)：
\[
(A^p+B^p)=(\kappa)^{Mp}D^pX^p,\quad M\ge2,\quad A,B\in F.
\]
\(D\) 可为非主分式理想，\(X\) 为整理想；相对互素及 \(p\)-单位条件如前文。设
\[
\beta_i=\frac{A+\zeta_p^iB}{1-\zeta_p^i},\qquad n_i=\beta_i\bar\beta_i.
\]
所有 \(\beta_i/\beta_j\) 都是不分歧 Kummer 根式，且
\[
(\beta_i)_S=D_S I_i^p,\qquad
(A+B)_S=D_S(J_0O_K)^p.
\tag{1}
\]
因此不需要给 \(D\) 选生成元就有
\[
\beta_i/\beta_j,\quad (A+B)/\beta_j\in\mathcal D_S,
\]
其中
\[
\mathcal D_S=\{a\in K^\times:v_{\mathfrak q}(a)\in p\mathbb Z
 \text{ 对全部 }\mathfrak q\notin S\}.
\]
\(H^1(G_{K,S},\mu_p)=\mathcal D_S/K^{\times p}\)。以下以加法写 Kummer 类及杯积 \(\smile\)。

固定一个非零参考下标 \(a\)，定义合法的不分歧类
\[
e_i=\frac12\left[\frac{n_i}{n_a}\right]\in R^+,\qquad
o_i=\frac12\left[\frac{\beta_i}{\bar\beta_i}\right]\in R^-.
\tag{2}
\]
有 \(e_{-i}=e_i\)、\(o_{-i}=-o_i\)。这里 \(\frac12\) 表示 \(\mathbb F_p\) 中二的逆元，不要求选择实际平方根。

**定理 1（一般根理想的精确全局关系）。** 对任意 \(i\ne\pm j\)，
\[
(e_i-e_j)\smile
 \left[\frac{\eta_{j-i}}{\eta_{j+i}}\right]
=2\,o_i\smile o_j,
\qquad
\eta_t=\zeta_p^{(1-t)/2}\frac{1-\zeta_p^t}{1-\zeta_p}.
\tag{3}
\]
等式在 \(H^2(G_{K,S},\mu_p^{\otimes2})^+\) 中成立，保留全部非主根理想，无 (P+) 或 Vandiver 输入。

**推论 1（用字符消去奇部修正）。** 若
\[
(J_p+J_p)\cap J_p=\varnothing\pmod{p-1},
\tag{4}
\]
其中加法允许重复指标，则 \(R^-\smile R^-=0\)。因此 (3) 的右边恒为零。这不要求奇不分歧根式本身消失。更一般地，任何独立证明的 \(R^-\smile R^-=0\) 都足够，例如 \(\dim R^-\le1\)。

**条件定理 2（无需主化、无需辅助整数起点的下降）。** 若 \(R^-\smile R^-=0\)，且对某个固定 \(i\ne\pm j\)，实际全局映射
\[
R^+\longrightarrow H^2(G_{K,S},\mu_p^{\otimes2})^+,\qquad
v\longmapsto v\smile[\eta_{j-i}/\eta_{j+i}]
\tag{5}
\]
为单射，则该指数的第二情形被严格下降排除。

(5) 不是从字符形式关系自动取得的结论。第 7 节证明，若 \(\dim R^+\) 为非零奇数，整空间上的 (5) 必失败。不能把本页的条件定理宣称为一般整数起点已经解决。

## 2. 伪单位 Steinberg 引理：理想修正必须保留

采用 McCallum–Sharifi 的[全局理想公式，定理 2.4](https://arxiv.org/pdf/math/0202161#page=8)：对 \(a,b\in\mathcal D_S\)，若 \(L=K(\alpha)\)、\([L:K]=p\)、\(\alpha^p=a\)、\(\sigma\alpha=\zeta_p\alpha\)、\(N\gamma=b\)，写
\[
(b)_S=\mathfrak b^p,\qquad
(\gamma)_S=\mathfrak c^{1-\sigma}\mathfrak b O_{L,S}.
\]
则在局部 Hilbert 符号全零时，
\[
[a]\smile[b]=[N_{L/K}\mathfrak c]\otimes\zeta_p.
\tag{6}
\]
奇 \(p\) 的附加项为零。下述应用有显式范数，不依赖猜测范数方程可解。

**引理。** 若 \(a,1-a\in\mathcal D_S\)，则
\[
[a]\smile[1-a]=0
\quad\text{于 }H^2(G_{K,S},\mu_p^{\otimes2}).
\tag{7}
\]
若 \(a\) 全局为 \(p\) 次方，显然成立。否则令 \(\alpha^p=a\)，取 \(\gamma=1-\alpha\)，有 \(N\gamma=1-a\)，故所有局部 Hilbert 符号为零。现在逐个处理 \(S\) 外的理想修正。

- 若 \(v_{\mathfrak q}(a)<0\)，写为 \(pm\)，则 \(v_{\mathfrak q}(1-a)=pm\)。\(L/K\) 在这里不分歧，每个上方素理想处 \(v(1-\alpha)=m\)，恰等于 \(\mathfrak bO_L\) 的赋值，修正为零。这包含伪单位的分母素理想，不能按全局单位处理。
- 若 \(v_{\mathfrak q}(a)>0\)，则 \(1-a\) 为单位，修正为零。
- 若 \(v_{\mathfrak q}(a)=0\) 且 \(v_{\mathfrak q}(1-a)=pw>0\)，Hensel 引理使 \(a\) 在 \(K_{\mathfrak q}\) 中有 \(p\) 次根，故该素理想完全分裂。将上方素理想写为 \(\mathfrak Q_t=\sigma^t\mathfrak Q_0\)。只有一个分支的 \(1-\alpha\) 有正赋值，恰为 \(pw\)。因此修正指数为
  \[
  n_t=pw\,\mathbf1_{t=t_0}-w.
  \]
  取整数 \(m_t\) 解 \(m_t-m_{t-1}=n_t\)，则
  \[
  \sum_t m_t\equiv-\sum_t t n_t
  \equiv wp(p-1)/2\equiv0\pmod p.
  \]
  故该轨道对 \(N\mathfrak c\) 的指数为 \(p\) 的倍数。
- 其余素理想处修正为零。

所以 \(N\mathfrak c\) 本身是基域 \(S\)-理想的 \(p\) 次幂，(6) 给 (7)。这个证明比只在域的 Brauer 群中写 Steinberg 关系多了必需的理想核查，也未主化 \(\mathfrak c,D,I_i\)。

## 3. 消除共同非主理想而不定义非法的单个类

一般 \(\beta_i\) 的理想含共同 \(D\)，所以不能直接把每个 \([\beta_i]\) 都放进 \(H^1(G_{K,S},\mu_p)\)。正确的类是
\[
u_i=[\beta_i/\beta_a],\qquad
c=[\bar\beta_a/\beta_a],\qquad
w=[(A+B)/\beta_a].
\]
由 (1)，它们均合法；\(u_i,c\) 不分歧。复共轭给
\[
\bar c=-c,\qquad u_{-i}=\bar u_i+c,\qquad \bar w=w-c.
\]
置
\[
v_i=u_i-c/2,\qquad
\omega=w-c/2+h[\kappa].
\tag{8}
\]
于是 \(v_{-i}=\bar v_i\)，\(\omega\) 为偶类，且 \(v_i=e_i+o_i\)，其中 \(e_i,o_i\) 正是 (2)。\(\omega\) 无需有实单位代表，也无需不分歧。

定义实际实圆分单位
\[
d'_{ij}=\lambda^p\kappa^{-h}
 \frac{\zeta_p^j-\zeta_p^i}{(1-\zeta_p^i)(1-\zeta_p^j)}
=(-1)^{h+1}\frac{\eta_{j-i}}{\eta_i\eta_j}.
\tag{9}
\]
它在所有素处赋值为零，且共轭固定；等式可在圆分整环中直接消相位核查。

线性差的精确恒等式为
\[
1-\frac{\beta_i}{\beta_j}
=\frac{A+B}{\beta_j}\,
 \frac{\zeta_p^j-\zeta_p^i}{(1-\zeta_p^i)(1-\zeta_p^j)}.
\tag{10}
\]
(1) 使左边也在 \(\mathcal D_S\)。由 (8)、(9)，它的 Kummer 类为
\[
[1-\beta_i/\beta_j]=\omega+[d'_{ij}]-v_j.
\]
用伪单位 Steinberg 引理得到
\[
(v_i-v_j)\smile(\omega+[d'_{ij}]-v_j)=0.
\tag{11}
\]
这是旧单位关系在非主根理想下的正确替代，没有选择任何共同理想生成元。

## 4. 偶投影留下的奇部二次项

在 (11) 取复共轭偶部分，得到
\[
(e_i-e_j)\smile(\omega+[d'_{ij}])
=e_i\smile e_j+o_i\smile o_j.
\tag{12}
\]
再对 \((i,-j)\) 使用同一关系，利用 \(e_{-j}=e_j,o_{-j}=-o_j\)，有
\[
(e_i-e_j)\smile(\omega+[d'_{i,-j}])
=e_i\smile e_j-o_i\smile o_j.
\]
两式相减，公共类 \(\omega\) 和偶部自配对均消掉，而
\[
d'_{ij}/d'_{i,-j}=\eta_{j-i}/\eta_{j+i}.
\]
这给出 (3)。去掉 (P+) 后，不能沿用旧稿中 \(\varepsilon_{-j}=\varepsilon_j\) 的单位准备来删除 \(o_i\smile o_j\)。

一个形式边界说明该项可能有作用。取特征 37 的抽象交替配对，偶向量 \(e,c\)、奇向量 \(o,q\)，令
\[
e\smile c=o\smile q=1,
\]
其余基配对为零。取 \(v_i=e+o,v_j=q,v_{-j}=-q\)，以及 \(\omega=0,d'_{ij}=c,d'_{i,-j}=-c\)。两条 (11) 均为零，但
\[
e\smile(2c)=2o\smile q=2\ne0.
\]
可用合成标签 \(J=\{6,10,16\}\) 赋权，使两项输出均为字符 22；这是合成模型，真实 \(J_{37}=\{32\}\)，并非实际全局杯积或费马状态。

## 5. 无主化的字符消去

只用此前的 Herbrand 必要方向和奇根式到负根理想类的单射：
\[
\operatorname{wt}(R^+)\subset J_p,\qquad
\operatorname{wt}(R^-)\subset1-J_p.
\tag{13}
\]
另一方面，\(S\) 只有一个主素理想，且 \(K\) 全虚，故
\[
H^2(G_{K,S},\mu_p^{\otimes2})
\simeq(\mathrm{Cl}(K)/p)\otimes\mu_p.
\]
偶部分来自负类群，Herbrand 将其权重限制在 \(2-J_p\)。因此
\[
\operatorname{wt}(R^-\smile R^-)\subset2-(J_p+J_p).
\]
条件 (4) 恰使这个集合与 \(2-J_p\) 不交，故整个奇部杯积为零。证明不要求任一字符分量只有一维，也不采用 Herbrand 的逆命题、Vandiver 或圆分单位构成全部根式的假设。

对全部素数 \(7\le p\le10000\) 重新计算完整 Bernoulli 逆级数，共 1,226 个素数。其中 497 个不规则素数全部满足 (4)，包括 118 个多指标谱。此处的有限结论是：在这些实际谱上，修正项由字符理论消失；不是重新证明一段 FLT，也不是任意指数上 (4) 的证明。

## 6. 条件杯积检测怎样直接给严格下降

若 \(R^-\smile R^-=0\)，(3) 左边为零。若 (5) 对某个固定 \(i\ne\pm j\) 单射，则 \(e_i=e_j\)，从而
\[
[n_i/n_j]=0.
\]
因为 \(n_i/n_j\in F^\times\)、\([K:F]=2\) 与 \(p\) 互素，存在 \(r\in F^\times\) 使 \(n_i/n_j=r^p\)。这一步也可对 \(K\) 中的根取二次范数后显式开根。

采用一般状态的根理想分解，得到
\[
(r)=J_i/J_j,\qquad
(r^p-1)=(\kappa)^{(2M-1)p}(J_0^2/J_j)^p.
\]
令
\[
A'=r,\quad B'=-1,\quad D'=J_j^{-1},\quad
X'=J_0^2,\quad M'=2M-1.
\]
新状态仍满足全部相对互素和 \(p\)-单位条件，且由于各 \(J_i\ne O_F\)、互相互素，右端支撑严格缩小。整数反例使一般状态集合非空，选支撑最小的状态便矛盾。

因此实际杯积检测若成立，可以完全取代辅助素数进入初始支撑的要求。这是一条条件路线；(5) 的真实非退化并未由本页证明。不能把不同下标对各自的一条关系，当作同一个差对所有圆分单位都正交。若要把 (5) 的定义域缩到较小子空间，必须另行证明该子空间包含所有相关状态差。

## 7. 无主化版本的秩障碍与实际一维例子

对实单位 \(c\)，令 \(\Omega(u,c)\) 是 \(u\smile c\) 的类群坐标，其中 \(u\in R^+\)。理想范数公式表明它是 \(K(\sqrt[p]{u})/K\) 中某理想的范数，所以其在该扩张上的 Artin 像为零。用 Kummer–Artin 完美对偶定义
\[
T_c(u,v)=\langle\Omega(u,c),v\rangle.
\]
则 \(T_c(u,u)=0\)，极化后 \(T_c\) 为反对称双线性型。这里 \(u,v\) 可由伪单位表示，无 (P+)。

偶根式与负类群的对偶是完美的，所以若 \(\dim R^+\) 为非零奇数，整个 \(R^+\) 上的杯积检测必有核；维数为一时 \(R^+\smile O_F^\times=0\)。这一障碍说明不能从“正则圆分符号可以检测 Frobenius”推断“同一单位的杯积可以检测根式”。

实际例子取 \(p=37,\ell=149,\xi=16\)。独立重算 \(J_{37}=\{32\}\)，两种圆分乘积公式给
\[
D_{34}(149)=20,\qquad D_{32}(149)=13.
\]
权重 32 的圆分单位局部可开根，其非零剩余符号证明全局类非零。异常 Teichmüller 和为
\[
31487=23\cdot37^2\pmod{37^3}.
\]
直接计算全部 18 个奇字符和：一个赋值零、16 个赋值一、一个赋值二，故 \(v_{37}(h^-)=1\)。因此 \(\dim R^+=1\)，上述全局杯积对任意实单位都为零；同时 Frobenius 检测确实非零。

杯积消失由已写出的范数像和完美对偶推出，程序没有假称在 37 次不分歧扩张中直接求出了全部范数或杯积值。这里也无需把实类数消失作为输入或结论。这是实际圆分域中的检测方式边界，不是新的费马反例或新增覆盖。

## 8. 本轮外部成果核查

读取 Sharifi 作者当前稿 [Through the lens of the Eisenstein ideal](https://www.math.ucla.edu/~sharifi/publ/program.pdf) 的定理 1、猜想 2 及相邻说明。定理 1 给模符号映射的 Eisenstein 性；同构性仍单列为猜想 2。因此不能用该定理填入本页 (5) 所需的实际注入性。本页的 (5) 还限制在指定根式子空间及特定单位上，不能把整个杯积像的满射性等同于这个限制映射的单射性。本页未导入其主定理作为下降输入。

另核查 [McCallum 的 Brauer points 原稿，定理 A](https://archive.math.arizona.edu/wmc/Research/BrauerFermat.pdf)：其类群秩条件下给的是 \(\mathbb Q_p\) 上的 Brauer 点数量界，不是所有 \(\mathbb Q_p(\zeta_p)\) 点或仅有尖点的结论，不能利用 \(\mu_p^2\) 的轨道直接补成矛盾。[Ellenberg–Hast 的原稿](https://arxiv.org/pdf/1706.00525)给适用曲线的非阿贝尔 Chabauty 有限性，并未在该文解决点集的有效确定。这些成果没有自动完成本项目的整数起点。

## 9. 材料及仍缺的算术输入

运行：

    python research/verify_general_root_ideal_cup_correction.py

[程序](verify_general_root_ideal_cup_correction.py)和[证书](general_root_ideal_cup_correction_checks.json)保存四个精确范数、3,477 个分裂除子轨道的修正（含共同非主理想赋值的消去）、232 对实际圆分单位等式、类的居中及偶投影恒等式、不可删项的合成边界、全范围 Bernoulli 谱和 37 的实际检测边界。没有计算未知的普遍全局杯积系数。

本轮完成的是：去掉旧全局关系中的主化前提，明确补入并在一项可检验字符条件下消去奇部修正，再接上一般根理想严格下降。没有证明一般 (4)、实际杯积注入性、一般整数起点或一般第一情形。完整 FLT 目标继续保持；本轮只保存本地材料，没有上传或提交。
