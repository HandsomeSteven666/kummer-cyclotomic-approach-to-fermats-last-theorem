# 几何矩的检测改进、轨道权重与不能平均消失的单位因子

日期：2026-11-14。本页加强[高斯矩检测桥梁](GAUSSIAN_MOMENT_ZERO_COUNT_AND_CUBIC_DETECTION.md)：把“先平均再取对数”替换为“先逐因子取对数再平均”，得到严格更弱的充分条件。另确定其中不能被平均稀释的因子，给出它的次数 \(p\) 数域模型，以及有限截断的完整 Gaussian 相关核。改进的零点计数定理无条件；实际矩增长条件仍未证明，完整 FLT 未完成。

## 1. 旧条件实际上要求逐因子控制

沿用前页的带重数字符族、概率权重 \(\nu_\chi\)、总权重 \(W\le7\)。对每个实际、未截断的函数
\(F_\chi=L_K^{(p)}(s,\chi)\)，记
\[
M_\chi(U)=\frac1U\int_{\mathbb R}e^{-(v/U)^2}
|F_\chi(3/5+iv)|^2\,dv,
\]
\[
\mathcal M_p(U)=\sum_\chi\nu_\chi M_\chi(U),\qquad
\mathcal G_p(U)=\sum_\chi\nu_\chi\log(1+M_\chi(U)).
\tag{1}
\]
这里 \(\mathcal G_p\) 是对数的平均，等价于 \(1+M_\chi\) 的加权几何平均的对数。它不是平方平均本身。

因每个原始权重至少为 \(1/(W(p-1)^t)\)，有
\[
\mathcal M_p\le\max_\chi M_\chi
\le W(p-1)^t\mathcal M_p.
\tag{2}
\]
所以
\[
0\le
\max_\chi\log(1+M_\chi)-\log(1+\mathcal M_p)
\le\log W+t\log(p-1).
\tag{3}
\]
对于 \(p^\kappa\)、\(\kappa>0\) 量级的对数预算，旧条件与逐因子上界仅差 \(O(\log p)\)。因此不能把旧条件描述成单靠有限族平均便容易取得的估计。

另一方面，由对数凹性
\[
\mathcal G_p(U)\le\log(1+\mathcal M_p(U)).
\tag{4}
\]
这个差距可以很大。取 \(q=p-1\) 个等权抽象项，其中一个满足
\(1+M=2^p\)，其余均为 2。几何对数平均恰为 \(2\log2\)，而算术平均的对数为
\[
\log\frac{2^p+2(p-2)}{p-1},
\]
随 \(p\) 线性增长。此例只证明两类条件的逻辑差距，不被冒称为实际 Hecke 值。

## 2. 更强的无条件零点计数归约

**定理 1。** 对前页的加权非平凡 Hecke 族，
\[
\boxed{\quad
\mathcal N_H(5/8,T)\ll
(T+1)\left[1+\mathcal R_p+
\mathcal G_p(T+3/2)\right].
\quad}
\tag{5}
\]
常数绝对，\(\mathcal R_p\ll\log p/\log\log p\) 与前页相同。对一般总权重 \(W\) 的族，右边须再乘 \(W\)。

证明：对**每个** \(\chi\) 分别进行前页的 Gaussian 条带插值及 Jensen 圆盘覆盖。它们给
\[
N_\chi(5/8,T)\ll(T+1)
\left[1+\mathcal R_p+\log(1+M_\chi(T+3/2))\right].
\tag{6}
\]
这里尚未跨字符使用对数凹性；右侧边界值的 Euler 界和圆心下界对所有字符一致。现在将 (6) 乘 \(\lambda_\chi=W\nu_\chi\) 后求和，恰得 (5)。证毕。

因而，前页立方检测定理中的矩输入可以严格弱化为
\[
\boxed{\quad
\mathcal G_p(U)\ll p^\kappa(1+U)^B,\qquad
\kappa<3(1-\theta).
\quad}
\tag{7}
\]
其余输入、证明及误差预算保留。特别是若
\(\theta\le7/8,\ A_D=7/3,\ \mathcal G_p(U)\ll p^{1/3}(1+U)\)，
仍可取 \(\tau=1/100,\eta=1/50\)。矩条件只需在
\(U=p^\tau+3/2\) 上对目标一致成立，不需要先构造短零点检测器。
本页没有证明 (7)。

## 3. 准确聚合 Galois 轨道

对权重 \(j,2,4\) 的根式，令对应 Artin 作用的绝对指数为
\[
r_1=j-1,\qquad r_2=1,\qquad r_3=3,\qquad n=p-1.
\]
非零系数向量的固定支持为 \(S\)。其稳定子大小为
\[
d_S=\gcd(n,\{r_i:i\in S\}),
\]
因为稳定条件正是 \(b^{r_i}=1\) 对所有 \(i\in S\) 成立。每个轨道长度都为 \(n/d_S\)，故轨道数和每轨道在该支持组内的权重为
\[
q_S=d_Sn^{|S|-1},\qquad \text{权重}=1/q_S.
\tag{8}
\]
同轨道的 \(L_K\) 函数相等：Galois 自同构置换全部理想并保持范数。于是，连同 Gaussian 矩也相等，(1) 的几何输入准确写成
\[
\mathcal G_p(U)=\frac1W
\sum_{\varnothing\ne S}\frac1{q_S}
\sum_{\text{支持 }S\text{ 的轨道 }O}\log(1+M_O(U)).
\tag{9}
\]
不同轨道的函数是否偶然相等不影响 (9)；这里不假定它们独立。

三坐标的准确表为：

| 支持 | 轨道数 \(q_S\) |
| --- | --- |
| 目标 \(j\) | \(\gcd(j-1,n)\) |
| 单位 2 | \(1\) |
| 单位 4 | \(\gcd(3,n)\) |
| \(j,2\) | \(n\) |
| \(j,4\) | \(n\gcd(j-1,3,n)\) |
| \(2,4\) | \(n\) |
| \(j,2,4\) | \(n^2\) |

因此，几何输入确实可以容许少数混合轨道很大，却不能依靠对幂字符重复求和来稀释单位 2 的单个函数。

更定量地，若每组的普通轨道满足
\(\log(1+M_O)\ll\log(pU)\)，另有 \(E_S\) 个轨道只采用通常凸性上界
\(\log(1+M_O)\ll p\log(pU)\)，则
\[
\mathcal G_p(U)\ll
\log(pU)\left[1+p\sum_S\frac{E_S}{q_S}\right].
\tag{10}
\]
这是条件预算，不是已证明普通轨道数足够多。
例如当 \(q_S\asymp p\) 时，少于 \(p^{1/3-\epsilon}\) 个例外仍可吸收进
\(p^{1/3}\) 的预算；在 \(q_S\asymp p^2\) 时可放宽到
\(p^{4/3-\epsilon}\) 个。对 \(q_S=1\) 的单位因子则没有这种稀释。

## 4. 不能平均消失的单位 2：一个规范次数 \(p\) 数域

设 \(u_2\) 是正则实圆分单位线，\(M_u=K(\sqrt[p]{u_2})\)。
其非零性及相对导子 \(\lambda^{p-1}\) 已在[导子计算](KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md#2-所有非线性因子的解析导子)证明。
Artin 作用 \(\omega^{-1}\) 忠实，所以
\[
\operatorname{Gal}(M_u/\mathbb Q)=C_p\rtimes\mathbb F_p^\times.
\]
取补群的固定域 \(T_p=M_u^\Delta\)，则 \([T_p:\mathbb Q]=p\)，不同补群共轭，所定义的数域同构类型不变。

**命题 2。** 有包括分歧处的解析恒等式
\[
\boxed{\quad
L_K(s,\chi_{u_2})=\frac{\zeta_{T_p}(s)}{\zeta(s)},\qquad
|D_{T_p}|=p^{2p-3}.
\quad}
\tag{11}
\]
\(T_p\) 有一个实嵌入和 \((p-1)/2\) 对复嵌入。

证明：仿射群在 \(p\) 个点上的置换表示分解为平凡表示与一个
\(p-1\) 维表示 \(\rho\)。非零 \(N\) 字符恰为一个自由轨道，故
\(\rho=\operatorname{Ind}_N^G\chi_{u_2}\)。置换 Artin 函数为
\(\zeta_{T_p}\)，归纳恒等式给第一式，不需要 Artin 全纯猜想。
导子归纳公式给
\[
\mathfrak q(\rho)=D_K\,N_{K/\mathbb Q}(\lambda^{p-1})
=p^{p-2}p^{p-1}=p^{2p-3}.
\]
置换表示的 Artin 导子等于数域判别式，且平凡分量无贡献，得到第二式。复共轭在仿射点集上作用为 \(x\mapsto-x\)，有一个不动点和 \((p-1)/2\) 对交换点，得到签名。证毕。

两边 Dedekind 完成函数的函数方程还给
\[
\Lambda_{u_2}(s)=p^{(2p-3)s/2}\Gamma_{\mathbb C}(s)^{(p-1)/2}
L_K(s,\chi_{u_2})
=\Lambda_{u_2}(1-s),
\tag{12}
\]
其中 \(\Gamma_{\mathbb C}(s)=2(2\pi)^{-s}\Gamma(s)\)。因而该因子的函数方程符号为 \(+1\)。其所有非零幂本来就是同一个函数，不能再把它们的根数当成可以随机抵消的量。

特别地，(9) 中单位 2 的整组贡献是单个
\(\log(1+M_{u_2}(U))/W\)，必须实际控制。式 (11) 的商为整函数；若在 \(\zeta\) 零点上计算，须按解析延拓取值，不能分别粗界分子和分母而忽略零点抵消。
这个规范数域族将该不可稀释输入准确定位，但 (11) 本身不提供临界带矩界。

## 5. 有限截断的精确 Gaussian 相关核

以下取两坐标、\(W=3\)，仅研究**有限截断**，不将其等同于实际 Hecke 函数。
设 \(C_d(x,y)\) 是范数为 \(d\)、两个 Artin 坐标为 \((x,y)\) 的理想数。
记 \(r_d(x)=\sum_yC_d(x,y)\)、\(c_d(y)=\sum_xC_d(x,y)\)、
\(I_d=\sum_{x,y}C_d(x,y)\)。保留 \(n=p-1\)，以 \(d,e\) 仅作范数下标。族平均的系数相关为
\[
Q_{de}=\frac{
p^2\langle C_d,C_e\rangle+
p(n-1)(\langle r_d,r_e\rangle+\langle c_d,c_e\rangle)
-(2n-1)I_dI_e}{3n^2}.
\tag{13}
\]
证明分别对两组轴字符和混合字符使用
\(\sum_{\alpha\ne0}\zeta_p^{\alpha z}=p\mathbf1_{z=0}-1\)，合并三个支持组即可。
这个核可以有负的非对角项；作为全部字符系数向量的 Gram 矩阵，它整体半正定。

对尖截断
\[
S_{\chi,X}(s)=\sum_{N\mathfrak a\le X}\chi(\mathfrak a)(N\mathfrak a)^{-s},
\]
直接积分 Gaussian Fourier 变换得
\[
\boxed{\quad
\frac1U\sum_\chi\nu_\chi
\int_{\mathbb R}e^{-(v/U)^2}|S_{\chi,X}(a+iv)|^2\,dv
=\sqrt\pi\sum_{d,e\le X}
\frac{Q_{de}}{(de)^a}
\exp\!\left[-\frac{U^2}{4}\log^2(d/e)\right].
\quad}
\tag{14}
\]
非对角贡献不能据范数互异直接删去。

更关键的是，**每一个固定多项式长度的截断都自动通过很宽松的矩预算**。
由前轮 Rankin 界，对 \(X\le p^D\)，
\[
|S_{\chi,X}(3/5+iv)|
\le2^D X^{2/5}e^{2\mathcal R_p}.
\]
所以 (14) 左边至多
\[
\sqrt\pi\,4^D X^{4/5}e^{4\mathcal R_p},
\qquad \log(1+\text{该截断矩})=O_D(\log p).
\tag{15}
\]
这个结论没有利用任何字符振荡。因此，有限截断矩表现很小，不是完整函数满足 (7) 的证据；必须另证截断尾项在目标线上足够小，或直接研究完整函数。

## 6. 实际系数复核及当前结论

在 \(p=37,j=32\) 上重新计算全部实际圆分符号，并穷尽范数至 \(100000\) 的 13447 个理想，形成完整 \(C_d\)。
逐范数验证两条轴方向的非零幂系数完全相同；以精确圆分域迹积独立核对 (13) 的选定条目。
用 Arb 区间算术计算 (14) 的完整有限相关和，将对角、非对角贡献分开记录。
这个过程只得到截断矩，不计算实际 Hecke 值或其零点。

共有 270 个不同范数块。完整对角项约为 \(1.978906\)；总截断矩在
\(U=2,5,10\) 时分别约为 \(1.974323,1.972411,1.980011\)。
相应非对角贡献的符号依次为负、负、正。
这也说明该截断 Gaussian 矩不随 \(U\) 单调，不能假定不同范数的系数自动正交。

程序：[verify_geometric_hecke_moments.py](verify_geometric_hecke_moments.py)；
结果：[geometric_hecke_moments_checks.json](geometric_hecke_moments_checks.json)。

本轮取得严格更弱的检测输入，以及准确的轨道平均和规范单位因子模型。
尚须证明实际几何矩 (7)，特别是不可稀释的单位因子和任意目标轴因子的控制。
一般奇不分歧部分、第一情形与有限阈值仍未闭合，没有新增无条件指数范围。
完整 FLT 保持未完成，全部仅本地保存。
