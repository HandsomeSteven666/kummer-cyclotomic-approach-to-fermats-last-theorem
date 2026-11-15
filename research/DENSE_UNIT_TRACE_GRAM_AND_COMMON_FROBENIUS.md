# 稠密单位迹的完整相关核与共同 Frobenius 项

日期：2026-11-15。接续[单位分组检测](UNIT_BLOCK_DETECTION_AND_SUPPRESSED_AXES.md)。本页处理仍有常权重的两个单位块 A、B，独立求出其完整有限相关核、全部非零轨道上的谱，以及包含零坐标时的精确投影结构和尖锐有限大筛界。另在实际圆分域中核验共同 Euler 因子，明确它不会因字符系数稠密而消失。未证明完整 Hecke 正对数质量界，完整 FLT 未完成。

## 1. 两个不同的“非零”

令 \(p\) 为奇素数，\(n=p-1\)，\(\zeta=\exp(2\pi i/p)\)。取互素正整数 \(r,s\)，定义
\[
T_{\alpha,\beta}(x,y)
=\sum_{t\in\mathbb F_p^\times}
 \zeta^{\alpha x t^r+\beta y t^s},
\qquad \alpha,\beta\ne0.
\tag{1}
\]
实际块 A 对应 \((r,s)=(1,3)\)、\(x=D_2,y=D_4\)；块 B 对应 \((5,7)\)、\(x=D_6,y=D_8\)。这是从 Artin 指数 \(1-k\) 将求和参数取逆所得，不能改用根式权重 \(k\) 本身。

\(\alpha,\beta\ne0\) 表示字符同时使用两条单位线，即前稿的稠密字符子族。它不要求某颗素数的 Frobenius 坐标 \(x,y\) 非零。完整相关必须同时处理这两类变量。

取整数 \(u,v\) 使
\[
su-rv=1.
\]
在 \(xy\ne0\) 时，作用 \(t:(x,y)\mapsto(xt^r,yt^s)\) 的完整轨道不变量为
\[
I=x^s/y^r\in\mathbb F_p^\times.
\tag{2}
\]
其规范代表是 \((I^u,I^v)\)。事实上以 \(t=x^{-v}y^u\) 可恢复任意 \((x,y)\)，所以这些轨道恰有 \(n\) 个，长度均为 \(n\)。对 B 可取 \(u=3,v=4\)。下文用 \(T_{\alpha,\beta}(I)\) 表示规范代表处的迹。

## 2. 非零坐标轨道的完整 Gram 矩阵

令
\[
d_r=\gcd(r,n),\quad d_s=\gcd(s,n),\qquad
H_r=(\mathbb F_p^\times)^r,\quad H_s=(\mathbb F_p^\times)^s.
\]
因为 \(\gcd(r,s)=1\)，\(d_r,d_s\) 互素。定义
\[
K(I,J)=\frac1{n^2}\sum_{\alpha,\beta\ne0}
T_{\alpha,\beta}(I)\overline{T_{\alpha,\beta}(J)}.
\]

**定理 1。** 对 \(I,J\in\mathbb F_p^\times\)，
\[
\boxed{
K(I,J)=\frac{p^2}{n}\mathbf1_{I=J}
-\frac{pd_r}{n}\mathbf1_{I/J\in H_r}
-\frac{pd_s}{n}\mathbf1_{I/J\in H_s}+1.}
\tag{3}
\]
它的全部特征值为
\[
\frac1n\ (1\text{ 重}),\qquad
\frac pn\ (d_r+d_s-2\text{ 重}),\qquad
\frac{p^2}{n}\ (n-d_r-d_s+1\text{ 重}).
\tag{4}
\]
零重数的项直接省去。

**证明公式。** 记 \(S(z)=p\mathbf1_{z=0}-1\)。展开两迹并对 \(\alpha,\beta\) 求和，得到
\[
n^2K=\sum_{t,w\ne0}
S(xt^r-x'w^r)S(yt^s-y'w^s).
\]
两个单独方程分别有 \(nd_r\mathbf1_{x'/x\in H_r}\)、\(nd_s\mathbf1_{y'/y\in H_s}\) 个解；共同方程有 \(n\mathbf1_{I=J}\) 个解。规范代表中的 \(x'/x=(J/I)^u,y'/y=(J/I)^v\)，而 \(\gcd(u,d_r)=\gcd(v,d_s)=1\)，故两个单方程的条件分别等价于 (3) 的陪集条件。展开乘积即得 (3)。

**证明谱。** 在 \(n\) 个非零不变量坐标上，令
\[
E_0=\frac1n{\bf1}{\bf1}^*,\quad
E_r=\frac{d_r}{n}(\mathbf1_{I/J\in H_r})_{I,J},\quad
E_s=\frac{d_s}{n}(\mathbf1_{I/J\in H_s})_{I,J}.
\]
它们是正交投影，\(E_rE_s=E_0\)，因为两个子群指数互素。因此
\[
P_{\rm low}=E_r+E_s-2E_0,\qquad
P_{\rm high}=1-E_r-E_s+E_0
\]
是互相正交的投影，秩分别为 \(d_r+d_s-2\)、\(n-d_r-d_s+1\)。由 (3)，
\[
K=\frac1nE_0+\frac pnP_{\rm low}
                    +\frac{p^2}{n}P_{\rm high},
\]
从而得到 (4)。证毕。

对 A，低维修正至多有 2 维；对 B，至多有 \(5+7-2=10\) 维。若 \(5\nmid n,7\nmid n\)，B 的低维修正完全消失。

## 3. 均值、中心化和有限素数矩

对全部非零轨道，有
\[
\sum_{I\ne0}T_{\alpha,\beta}(I)=1,\qquad
\frac1{n^2}\sum_{\alpha,\beta\ne0}T_{\alpha,\beta}(I)=\frac1n.
\tag{5}
\]
第一式来自 \((I,t)\mapsto(x,y)\) 是两个乘法群的双射；第二式直接用两次非零加性字符求和。

所以 \(T^\circ_{\alpha,\beta}(I)=T_{\alpha,\beta}(I)-1/n\) 的 Gram 核为
\[
K^\circ=K-\frac1{n^2}{\bf1}{\bf1}^*
       =\frac pnP_{\rm low}+\frac{p^2}{n}P_{\rm high}.
\tag{6}
\]
若 \(d_r=d_s=1\)，它恰是
\[
K^\circ=\frac{p^2}{n}(1-E_0).
\tag{7}
\]
因此消去已知均值后，该情形没有其他隐蔽的相关方向。

对任意有限素数组 \({\cal P}\)，若其两个 Frobenius 坐标都非零，令
\[
C_I=\sum_{\ell\in{\cal P}:I_\ell=I}a_\ell,\quad
\bar C=n^{-1}\sum_I C_I,\quad
M_*=\max_I\#\{\ell:I_\ell=I\}.
\]
由 (6)，精确有限矩及上界为
\[
\begin{aligned}
\frac1{n^2}\sum_{\alpha,\beta\ne0}
\left|\sum_{\ell\in{\cal P}}a_\ell
                  (T_{\alpha,\beta}(I_\ell)-1/n)\right|^2
&=C^*K^\circ C\\
&\le\frac{p^2}{n}\sum_I|C_I-\bar C|^2\\
&\le\frac{p^2}{n}M_*\sum_\ell|a_\ell|^2.
\end{aligned}
\tag{8}
\]
矩阵算子常数是尖锐的；族中有 \(n\) 个不同诱导轨道，不产生额外的免费 \(1/p\) 抵消。式 (8) 对实际数值未知的 \(I_\ell\) 也成立，但若要用于固定窗口，仍须控制真实重复数或利用范数、频率结构。

## 4. 包含零坐标的全部轨道

完整 Frobenius 空间 \(\mathbb F_p^2\) 有：

* 一个零轨道，长度 1；
* \(d_r\) 个第一坐标轴轨道，各长 \(n/d_r\)；
* \(d_s\) 个第二坐标轴轨道，各长 \(n/d_s\)；
* \(n\) 个双非零轨道，各长 \(n\)。

总共有 \(n+d_r+d_s+1\) 个轨道。取其代表 \(z_O\)，轨道长记为 \(w_O\)，令 \(W=\operatorname{diag}(w_O)\)。完整 Gram 核仍以 (1) 的稠密字符取平均，记作 \(K_{\rm all}\)。

**定理 2（完整加权投影）。**
\[
\boxed{
K_{\rm all}WK_{\rm all}=p^2K_{\rm all},\qquad
\operatorname{rank}K_{\rm all}=n.}
\tag{9}
\]
等价地，\(W^{1/2}K_{\rm all}W^{1/2}\) 的非零特征值全部是 \(p^2\)，重数 \(n\)，其余为零。

**证明。** 稠密系数 \((\alpha,\beta)\) 也有 \(n\) 个自由 \(\Delta\) 轨道，取其代表 \(\chi\)。设 \(H_{\chi,O}=T_\chi(z_O)\)。在整个 \(\mathbb F_p^2\) 上用完整加性 Fourier 正交性，
\[
HW H^*=p^2n\,1_n.
\]
确实，两个诱导迹的内积只有在两个系数轨道相同才非零；相同时 \(n\) 对相等字符各贡献 \(p^2\)。而全部非零系数平均给
\[
K_{\rm all}=H^*H/n.
\]
两式立即推出 (9)、秩和非零谱。证毕。

如需逐项计算，令 \(N_1,N_2,N_{12}\) 分别为两个单方程及共同方程在 \(t,w\ne0\) 上的解数，则对任意代表
\[
K_{\rm all}(z,z')=
\frac{p^2N_{12}-pN_1-pN_2+n^2}{n^2}.
\tag{10}
\]
同一轨道的共同解数为 \(n^2/w_O\)，不同轨道为零。单方程在两坐标都为零时有 \(n^2\) 个解，恰一个为零时无解，两者非零时回到第 2 节的陪集计数。这完整保留所有零坐标分支。

**推论（任意 Frobenius 点的尖锐占用界）。** 设 \(C_O=\sum_{\ell:z_\ell\in O}a_\ell\)，\(M_O\) 为落在该轨道的项数，则
\[
\begin{aligned}
\frac1{n^2}\sum_{\alpha,\beta\ne0}
\left|\sum_\ell a_\ell T_{\alpha,\beta}(z_\ell)\right|^2
&=C^*K_{\rm all}C\\
&\le p^2\sum_O\frac{|C_O|^2}{w_O}\\
&\le p^2\max_O\frac{M_O}{w_O}\sum_\ell|a_\ell|^2.
\end{aligned}
\tag{11}
\]
第一不等式的加权算子常数 \(p^2\) 可取到。双非零轨道长为 \(n\)，故 (11) 恢复 (8) 的 \(p^2/n\) 尺度；不能把这个较小尺度用于所有轨道。这里是有限迹和的界，不是完整 Hecke 函数的大筛定理。

## 5. 共同均值及真实的 ζ 商

在完整空间中，字符族的逐点均值为
\[
\mu(x,y)=\frac1{n^2}\sum_{\alpha,\beta\ne0}T_{\alpha,\beta}(x,y)
=\begin{cases}
n,&x=y=0,\\
-1,&\text{恰一个坐标为零},\\
1/n,&xy\ne0.
\end{cases}
\tag{12}
\]
因此对任何有限系数有精确的均值—方差分解
\[
\mathbb E_\chi\left|\sum a_\ell T_\chi(z_\ell)\right|^2
=\left|\sum a_\ell\mu(z_\ell)\right|^2+
\mathbb E_\chi\left|\sum a_\ell(T_\chi(z_\ell)-\mu(z_\ell))\right|^2.
\tag{13}
\]
特别地，零 Frobenius 列在方差中为零，它的完整贡献进入共同均值，并没有从原和中消失。

**定理 3（共同项剥出后的完整波动界）。** 令
\[
K_{\rm all}^\circ=K_{\rm all}-\mu\mu^*.
\]
则
\[
K_{\rm all}^\circ W K_{\rm all}^\circ=p^2K_{\rm all}^\circ,\qquad
\operatorname{rank}K_{\rm all}^\circ=n-1,
\tag{13a}
\]
且零轨道的行和列全为零。对任意有限素数系数，(13) 中的方差至多
\[
p^2\sum_{O\ne0}\frac{|C_O|^2}{w_O}
\le \frac{p^2}{n}\max(d_r,d_s)\sum_{O\ne0}|C_O|^2.
\tag{13b}
\]
所以大的 \(p^2\) 零列已经从波动中精确剥出；一般波动算子上界为常数乘 \(p\)，占用数仍须保留。

**证明。** 第 4 节的迹矩阵给 \(\mu=H^*{\bf1}/n\)，从而
\[
\mu^*W\mu=p^2,\qquad K_{\rm all}W\mu=p^2\mu.
\]
代入 (9) 即得 (13a)，并把一个一维投影从原秩 \(n\) 中删除。零列的每个迹都等于 \(n\)，故中心化后为零。用 (13a) 的加权算子界，再注意全部非零轨道长至少 \(n/\max(d_r,d_s)\)，得到 (13b)。证毕。

若 \(d_r=d_s=1\)，两个坐标轴的每个迹都恒为 \(-1\)，其波动也为零。因此此时对任意 Frobenius 点集有更强的精确公式
\[
\operatorname{Var}_\chi\!\left(\sum_\ell a_\ell T_\chi(z_\ell)\right)
=\frac{p^2}{n}\sum_{I\ne0}|C_I-\bar C|^2,
\tag{13c}
\]
其中只对双非零轨道累计 \(C_I\)。共同均值另按 (12) 计入。块 B 在 \(5,7\nmid p-1\) 时适用这一公式。

实际取两条正则单位线 \(u_k,u_l\)，令
\[
M=K(\sqrt[p]{u_k},\sqrt[p]{u_l}),\quad
M_k=K(\sqrt[p]{u_k}),\quad M_l=K(\sqrt[p]{u_l}).
\]
阿贝尔 ζ 分解给包括分歧处的精确恒等式
\[
\boxed{\quad
\prod_{\alpha,\beta\ne0}L_K(s,\chi_k^\alpha\chi_l^\beta)
=\frac{\zeta_M(s)\zeta_K(s)}{\zeta_{M_k}(s)\zeta_{M_l}(s)}.
\quad}
\tag{14}
\]
右边的表面极点全部由左边的整 Hecke 因子乘积消去。不取多值的分数次根。

式 (14) 给的是带符号对数及对数导数的均值，不能替代正对数均值。该乘积归一化后仍保留单个次数 \(n\) 因子的导子规模：A 的每个混合因子有限导子为 \(p^{2p-3}\)，B 为 \(p^{2p-7}\)，乘积共有 \(n^2\) 个因子。

特别地，只有
\[
\frac1{n^2}\log^+\left|\prod_{\alpha,\beta\ne0}L_{\alpha,\beta}\right|
\le\frac1{n^2}\sum_{\alpha,\beta\ne0}\log^+|L_{\alpha,\beta}|,
\]
这个方向不能用来给所需正对数质量作上界。全体乘积有较小均值，并不保证每个函数的正、负对数部分都小。

## 6. 一个实际共同 Euler 因子不会被本原剥离删除

重算
\[
p=37,\quad\ell=21017,\quad\xi=2389,
\]
得到
\[
(D_2,D_4,D_6,D_8,D_{32})=(0,0,14,7,3).
\tag{15}
\]
在块 A 的全部稠密字符上，
\[
T_{\alpha,\beta}(0,0)=36,
\qquad
L_{K,\ell}(s,\chi_2^\alpha\chi_4^\beta)
=(1-\ell^{-s})^{-36}.
\tag{16}
\]
所以该处的完整 Gram 对角为 \(36^2=1296\)，确实大于双非零轨道算子尺度 \(p^2/n=1369/36\)。这是一个实际列，不是虚构的 Frobenius 分布。

此前剥离的共同 \(\zeta_{K^+}(2s)\) 只有平方范数项，无法改变这里范数为有理素数 \(\ell\) 的一阶系数。该共同列在本原系数中仍存在。

这不反驳所需的 Hecke 正对数界：单个 Euler 因子的贡献还带 \(\ell^{-3/5}\)，而本页没有计算完整函数。它排除的是“平均许多稠密轨道就自动正交”或“本原剥离删除全部零 Artin 坐标”的推断。该素数也不作为本页的局部下降辅助素数。

同时重新核对 \(2887,3257\) 的块 B 不变量分别为 17、30；定理 1 对它们的迹相关给精确值，而不是把不同素数直接视作正交。

## 7. 有限域平方根界与尚缺的数论

对实际 \(p\ge13\) 的两块，在 \((x,y)\ne(0,0)\) 时，已证明的 Weil 多项式加性字符界给
\[
|T_{\alpha,\beta}(x,y)|\le
\begin{cases}2\sqrt p+1,&\text{块 A},\\
6\sqrt p+1,&\text{块 B}.
\end{cases}
\tag{17}
\]
采用的部分基础可核对 [Lai–Marino–Robinson–Wan 原稿定理 4](https://escholarship.org/content/qt3qb1v3vw/qt3qb1v3vw.pdf)：多项式实际非零最高次数不超过 3 或 7，且小于 \(p\)，故与特征互素；删去 \(t=0\) 只增加 1。线性情形还直接等于 \(-1\)。

这是有限域指数和界，不是对不同有理素数的分布、复合理想或解析延拓的 Hecke 函数矩界。本页的有限素数扫描用 (10)–(13) 精确比较共同均值、方差及占用常数，没有据小截断推出完整函数估计。

还需控制真实 Frobenius 轨道随素数及理想范数的占用和频率结构，或在检测商中有效保留零点的带符号抵消。目标轴也仍独立保留。第 2 节的有限维谱消除了相关核未知这一环，但没有解决这些算术输入。

## 8. 可复算材料

[程序](verify_dense_unit_trace_gram.py)直接在 \(\mathbb Z[X]/(\Phi_p)\) 中核对完整迹积，再以精确整数矩阵验证所有投影及秩；分别覆盖 \(5\mid p-1\)、\(7\mid p-1\)、两者同时整除及均不整除的分支。另重新扫描 \(p=37\) 的有界完全分裂素数并计算实际单位符号。[证书](dense_unit_trace_gram_checks.json)记录范围、轨道占用、共同项及方差。

本轮共核对 4805 个精确圆分迹积。实际扫描覆盖 \(\ell\le100000\) 的全部 264 颗完全分裂素数；以下均取有限素数和的系数为 1：

| 块 | 双非零坐标素数数 | 零 Frobenius 素数数 | 非零不变量最大重复数 | 共同均值 | 剥出共同均值后的方差 |
| --- | --- | --- | --- | --- | --- |
| A | 253 | 1 | 14 | \(1189/36\) | \(12344939/1296\) |
| B | 248 | 0 | 13 | \(-82/9\) | \(824138/81\) |

B 在此处 \(d_5=d_7=1\)，其方差与 (13c) 的中心化轨道计数精确相等。表格只检验有限算式和真实分布，不是渐近分布或完整函数估计。

所有数值只涉及有限迹与有限素数和。完整 Hecke 正对数质量界、一般奇部控制、全指数检测与全部第一情形仍未闭合。完整 FLT 保持未完成；本轮材料仅本地保存，不上传、不提交。
