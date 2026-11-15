# 正 Euler 商、混合迹的精确 Gram 矩阵与实际重复

日期：2026-11-14。本页推进[上轮解析桥梁](KUMMER_TWIST_DENSITY_AND_CUBIC_DETECTOR_BRIDGE.md)所缺的混合 Hecke 平均。所得恒等式和二阶矩均无条件；加权零点密度估计仍未证明。这里的有限核验检验公式和实际符号，不计算 Hecke 零点，也不提供完整 FLT。

## 1. 设置及全部素数幂的支撑

设 \(p\ge13,\ n=p-1,\ K=\mathbb Q(\zeta_p)\)。取一条权重为偶数 \(j\) 的非零不分歧 Kummer 特征线 \(v\)，以及正则字符 2 的圆分单位线 \(u\)。设
\[
M_v=K(\sqrt[p]v),\quad M_u=K(\sqrt[p]u),\quad M=M_vM_u.
\]
两条线独立：前者在有限处不分歧，后者在 \(\lambda=1-\zeta_p\) 处非平凡。由前文的局部计算，后者相对导子为 \(\lambda^{p-1}\)。记
\[
N=\operatorname{Gal}(M/K)=\mathbb F_p^2,\qquad
G=N\rtimes\Delta,\quad \Delta=\mathbb F_p^\times.
\]
\(\Delta\) 对两个 Artin 坐标的作用为 \(\omega^{1-j},\omega^{-1}\)。第二个作用忠实；第一个不作此要求。令
\[
f(A,B,d)=\mathbf1_{d=1}\mathbf1_{A\ne0,\ B\ne0},
\qquad \delta=\frac{n}{p^2}.
\tag{1}
\]
称完全分裂于 \(K\) 且两个坐标非零的有理素数为合格素数。

**命题 1（幂次支撑）。** 非完全分裂的有理素数的每一个幂次，在 (1) 的检测和中都为零。完全分裂的素数只有在本身合格、且幂次不被 \(p\) 整除时才有贡献。

证明：设 Frobenius 为 \((x,d)\)，\(d\ne1\) 的阶为 \(h\)。若 \(h\nmid m\)，则其 \(m\) 次幂不属于 \(N\)。若 \(h\mid m\)，第二坐标的几何级数含
\[
1+\omega(d)^{-1}+\cdots+\omega(d)^{-(h-1)}=0,
\]
所以第二坐标为零。若 \(d=1\)，则 \(m\) 次幂的两个坐标为 \(mA,mB\)，结论立即成立。证毕。

因此对上轮的非负平滑权重 \(w\)，有精确式
\[
\Pi(Y)=\sum_{\ell\ {\rm 合格}}\log\ell
       \sum_{\substack{m\ge1\\p\nmid m}}w(\ell^m/Y).
\tag{2}
\]
这也适用于同时加入字符 4 的三坐标检测，因为字符 2 已排除所有非完全分裂幂次。合格素数至少为 \(2p+1\)。在 \(Y\le p^3/108\) 时，(2) 中的高次项只能是平方；对任何 \(Y\)，可出现的完全分裂素数不超过 \(\sqrt Y/p\) 个。故在这个范围内
\[
0\le\Pi(Y)-\mathcal A(Y)
\ll_w\frac{\sqrt Y}{p}\log Y.
\tag{3}
\]
若 \(\sqrt Y<2p+1\)，该差实际为零。这比上轮不使用完全分裂支撑的通用界节省一个 \(p\)，但不控制非线性因子的零点。

## 2. 有整数非负系数的 Euler 商

记两个 \(N\) 坐标的阶 \(p\) 字符为 \(\chi_v,\chi_u\)。对 \(\alpha,\beta\ne0\)，混合字符 \(\chi_v^\alpha\chi_u^\beta\) 的 \(\Delta\) 轨道长度均为 \(n\)，故恰有 \(n\) 个轨道。每个轨道取一个代表，定义
\[
\begin{split}
V(s)&=\prod_{\alpha=1}^n L_K(s,\chi_v^\alpha),\\
U(s)&=L_K(s,\chi_u),\\
P(s)&=\prod_{\text{混合轨道 }O}L_K(s,\chi_v^{\alpha_O}\chi_u^{\beta_O}),\\
\mathcal F(s)&=\frac{\zeta_K(s)^nP(s)}{V(s)U(s)^n}.
\end{split}
\tag{4}
\]
同轨道的 Hecke \(L\) 函数相等，且全部非零 \(\chi_u^\beta\) 在同一轨道。这里均为整数幂，不涉及分数幂的解析选支。

**定理 2。** 在 \(\Re s>1\) 上，
\[
\boxed{\quad
\mathcal F(s)=
\prod_{\ell\ {\rm 合格}}
\frac{(1-\ell^{-ps})^p}{(1-\ell^{-s})^{p^2}}.
\quad}
\tag{5}
\]
其 Dirichlet 系数为非负整数，满足
\[
\mathcal F(s)=\sum_{a\ge1}c(a)a^{-s},
\qquad 0\le c(a)\le d_{p^2}(a).
\tag{6}
\]
若 \(1<a\le X\) 且没有合格素数不超过 \(X\)，则 \(c(a)=0\)。

证明：将上轮投影恒等式乘以 \(p^2\)，并按混合轨道合并：
\[
p^2f=n\operatorname{Reg}_\Delta
-\sum_{\alpha=1}^n\operatorname{Ind}_N^G\chi_v^\alpha
-n\operatorname{Ind}_N^G\chi_u
+\sum_O\operatorname{Ind}_N^G(\chi_v^{\alpha_O}\chi_u^{\beta_O}).
\tag{7}
\]
故 (4) 的负对数导数在 \(\ell^m\) 的系数为 \(p^2f(\operatorname{Frob}_\ell^m)\)。在 \(p\) 处，\(\zeta_K^n\) 与 \(V\) 的 Euler 因子相消：不分歧扩张 \(M_v/K\) 在主素 \((\lambda)\) 上完全分裂；含 \(u\) 的字符均分歧。命题 1 后逐项积分给 (5)，归一化常数由 \(s\to+\infty\) 固定为 1。

令 \(T=\ell^{-s}\)。合格局部因子具有分解
\[
\frac{(1-T^p)^p}{(1-T)^{p^2}}
=(1+T+\cdots+T^{p-1})^p(1-T)^{-p(p-1)}.
\tag{8}
\]
系数显然为非负整数。因为
\(1+T+\cdots+T^{p-1}\preceq(1-T)^{-1}\)，逐系数得到
局部上界 \((1-T)^{-p^2}\)，从而得 (6)。其余结论由乘积支撑得到。证毕。

## 3. 次数与导子全部抵消，但保留了亚纯极点

标准相对阿贝尔分解将 (4) 改写为
\[
\boxed{\quad
\mathcal F(s)^n=
\frac{\zeta_K(s)^{p^2}\zeta_M(s)}
     {\zeta_{M_v}(s)^p\zeta_{M_u}(s)^p}.
\quad}
\tag{9}
\]
确实，\(\zeta_{M_v}=\zeta_K V\)、\(\zeta_{M_u}=\zeta_K U^n\)，以及
\(\zeta_M=\zeta_KVU^nP^n\)。逐项代入即得 (9)。

\(M_v/K\) 处处不分歧，且其基变换 \(M/M_u\) 不分歧。因此对绝对判别式
\[
D_{M_v}=D_K^p,\qquad D_M=D_{M_u}^p.
\tag{10}
\]
所有域均包含 \(K\)，故完全虚。其次数为 \(n,pn,pn,p^2n\)，所以 (9) 中 Gamma 因子的总指数为零；(10) 又使判别式因子为 1。由各 Dedekind 函数方程得到**亚纯恒等式**
\[
\mathcal F(s)^n=\mathcal F(1-s)^n.
\tag{11}
\]
这里不对 \(n\) 次根指定函数方程的符号。非平凡有限阶 Hecke \(L(1,\chi)\ne0\)，故 \(\mathcal F\) 在 1 处有恰好 \(n\) 阶极点。

**不可省去的解析限制。** (7) 是虚表示而非实际表示。其在单位元的值为零，却非零；更明确地，\(\rho_u=\operatorname{Ind}_N^G\chi_u\) 因忠实作用而不可约，并且
\[
\langle p^2f,\rho_u\rangle_G=-n.
\tag{12}
\]
右边可由 (7) 的不同 \(N\)-轨道正交性得到，也可直接在 \(A,B\ne0\) 上求和得到。因此 (4) 的分母零点可能给出亚纯极点。(8) 的正性与 (11) 的导子抵消，**并未证明这些极点消失**，不允许把 \(\mathcal F\) 当成次数零的整 \(L\) 函数或 Dedekind ζ 函数，从而直接套用素数定理。

## 4. 所有混合迹只依赖一个轨道不变量

令
\[
r=j-1,\quad d=\gcd(r,n),\quad H=(\mathbb F_p^\times)^r.
\]
对完全分裂的素数，其诱导混合迹为
\[
T_{\alpha,\beta}(A,B)
=\sum_{b\in\mathbb F_p^\times}
 \zeta_p^{\alpha A b^r+\beta B b}.
\tag{13}
\]
这是从 \(\omega^{1-j},\omega^{-1}\) 的 Artin 作用将参数取逆所得，指数是 \(j-1\)，不是 \(j\)。当 \(B\ne0\) 时，置
\[
I=A/B^r\in\mathbb F_p.
\tag{14}
\]
令 \(c=Bb\) 后，(13) 变为
\[
T_{\alpha,\beta}(I)=
\sum_{c\ne0}\zeta_p^{\alpha I c^r+\beta c}.
\tag{15}
\]
所以 \(I\) 完全决定在全部混合因子上的一次素数系数。

对于实际单位符号 \(A=D_j(\ell,\xi),B=D_2(\ell,\xi)\)，把剩余域本原单位根由 \(\xi\) 换为 \(\xi^b\)，圆分特征单位值乘上 \(b^j,b^2\) 的指数，而记录离散对数的底也改变一次，故
\[
A\longmapsto b^{j-1}A,\qquad B\longmapsto bB.
\tag{16}
\]
因此 (14) 不依赖这个选择。对一般特征根式，选择共轭素理想同样按相应作用缩放两坐标，仍保持 \(I\)。

## 5. 精确 Gram 矩阵及其全部特征值

定义归一化 Gram 核
\[
\mathcal K(I,J)=
\frac1{n^2}\sum_{\alpha,\beta\ne0}
T_{\alpha,\beta}(I)\overline{T_{\alpha,\beta}(J)}.
\]
**定理 3。** 有
\[
\begin{split}
\mathcal K(0,0)&=1,\\
\mathcal K(0,J)=\mathcal K(J,0)&=-1/n\quad(J\ne0),\\
\mathcal K(I,J)&=\frac{p^2}{n}\mathbf1_{I=J}
-\frac{pd}{n}\mathbf1_{I/J\in H}-\frac1n
\quad(I,J\ne0).
\end{split}
\tag{17}
\]
其全部特征值为
\[
0\ (1\text{ 重}),\qquad p/n\ (d\text{ 重}),\qquad
p^2/n\ (n-d\text{ 重}).
\tag{18}
\]

证明：记 \(s(x)=p\mathbf1_{x=0}-1\)。展开 (15)，对 \(\alpha,\beta\) 求和：
\[
n^2\mathcal K(I,J)
=\sum_{b,c\ne0}s(Ib^r-Jc^r)s(b-c).
\tag{19}
\]
当 \(I,J\ne0\)，两个方程 \(Ib^r=Jc^r\)、\(b=c\) 的解数分别为
\(nd\mathbf1_{I/J\in H}\)、\(n\)，共同解数为 \(n\mathbf1_{I=J}\)。
展开乘积即得 (17)。零坐标的两式也直接由 (19) 得到。

常数向量为核。在每个 \(H\) 陪集上总和为零、且零坐标为零的向量组成 \(n-d\) 维空间，由 (17) 特征值为 \(p^2/n\)。余下空间由各陪集的常值向量和零坐标组成；去掉常数向量后有 \(d\) 维。陪集间总和为零的差向量，以及向量 \((-n,1,\ldots,1)\)，在此处的特征值均为 \(p/n\)。这些空间维数之和为 \(p\)，证明完毕。

作为单点二阶矩的核对，任意 \(A,B\) 的 (13) 给
\[
\frac1{n^2}\sum_{\alpha,\beta\ne0}|T_{\alpha,\beta}(A,B)|^2
=\begin{cases}
n^2,& A=B=0,\\
1,& A=0,\ B\ne0,\\
p(d-1)+1,& A\ne0,\ B=0,\\
p+1-pd/n,& AB\ne0.
\end{cases}
\tag{20}
\]
混合系数的通常大小为 \(\sqrt p\)，不能仅因平均了约 \(p\) 个不同诱导因子，就假定获得另一个免费的 \(p\) 倍抵消。

## 6. 可无条件使用的重复控制界

令 \(\mathcal P\) 为任意有限组完全分裂的素数，均满足 \(B_\ell\ne0\)。对任意复系数 \(a_\ell\)，置
\[
C_I=\sum_{\ell\in\mathcal P,\ I_\ell=I}a_\ell,\quad
\bar C=\frac1p\sum_I C_I,\quad
M_*=\max_I\#\{\ell\in\mathcal P:I_\ell=I\}.
\]
由 (17)–(18)，得到**精确二阶矩及其上界**
\[
\begin{split}
\frac1{n^2}\sum_{\alpha,\beta\ne0}
\left|\sum_{\ell\in\mathcal P}a_\ell T_{\alpha,\beta}(I_\ell)\right|^2
&=C^*\mathcal K C\\
&\le\frac{p^2}{n}\sum_I|C_I-\bar C|^2\\
&\le\frac{p^2}{n}M_*\sum_{\ell\in\mathcal P}|a_\ell|^2.
\end{split}
\tag{21}
\]
另有下界 \( (p/n)\sum_I|C_I-\bar C|^2\)。谱上、下界均能取到。混合轨道各有 \(n\) 个字符，故左边也是对 \(n\) 个不同诱导混合因子的平均。

式 (21) 不需要任何素数等分布假设，但必须保留 \(M_*\)。这只是一阶素数系数的有限矩阵界，不是对任意复合理想系数的完整 Hecke 大筛，更不是上轮的零点密度结论。

还可准确确定系数列的秩：若实际出现 \(s\) 个不同的 \(I\)，全部混合系数列的复秩就是 \(\min\{s,p-1\}\)。因为 (18) 的唯一零空间是全体 \(p\) 个坐标的常数向量；任一真子集上的主子矩阵均正定。相同 \(I\) 的列相等；不同 \(I\) 的列在尚未集齐所有 \(p\) 个值之前线性无关。集齐后恰有唯一关系 \(\sum_{I\in\mathbb F_p}T_{\alpha,\beta}(I)=0\)，这也可直接对 (15) 的 \(I\) 求和验证。因此重复不只是某种估计中偶然出现的损失，而是这一整组一次系数的精确线性结构。

**实际重复。** 在 \(p=37,j=32,r=31\) 时，独立有限域运算得到

| \(\ell\) | \(\xi\) | \(D_{32}\) | \(D_2\) | \(I=D_{32}/D_2^{31}\bmod37\) |
| --- | --- | --- | --- | --- |
| 2887 | 1136 | 36 | 28 | 34 |
| 3257 | 765 | 2 | 5 | 34 |

两素数不同，两个符号均非零；各自更换 \(\xi\) 为任意 \(\xi^b\) 后 \(I\) 不变。由 (15)，它们在每一个混合诱导因子上的一次系数完全相同。因此在包含这两者的素数集合里 \(M_*\ge2\)。这证明不能把不同素数对应的列直接作为正交列；它不反驳带正确常数的上界，也不构造费马反例。

## 7. 与原证明目标的接点

本页补全了三个无条件输入：检测素数幂的精确支撑；整数正 Euler 商及其完整次数、导子相消；混合素数系数的精确二阶矩和重复控制界。

若要从这里证明上轮的统一加权零点密度，还需控制实际 \(I_\ell\) 的重复及复合理想系数，或者直接处理 (4) 分母零点的带符号贡献。仅用 \(\ell\equiv1\bmod p\) 的个数作 \(M_*\) 上界，不给出所需的混合分布结论。若使用字符 2 的单符号下降，还要满足已证的谱分离条件；三坐标下降则另含字符 4。一般非零 \(R^-\) 和全部第一情形也未由本页解决。

复核程序 [verify_positive_euler_trace_gram.py](verify_positive_euler_trace_gram.py) 使用精确整数或有理数：独立在 \(\mathbb Q(\zeta_p)\) 展开迹积，核对整个 Gram 矩阵及其显式特征基、半直积的实际幂运算、Euler 局部系数和虚表示负重数；另直接重算表中实际单位符号和全部 36 次底变换。形式群模型与实际单位计算分别记录于 [结果文件](positive_euler_trace_gram_checks.json)。这些有限核验不代替上面的全称证明。完整 FLT 保持未完成。材料仅在本地保存。
