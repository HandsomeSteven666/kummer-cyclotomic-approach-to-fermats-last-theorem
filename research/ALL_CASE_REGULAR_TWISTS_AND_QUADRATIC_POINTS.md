# 第一情形的显式扭曲与两种情形的共同覆盖框架

日期：2026-11-13。本文把[上一轮正则字符覆盖](THREE_PENCIL_REGULAR_CHARACTER_COVERS.md)接到第一情形，仍保留原始费马曲线。先得到至多 \(p-1\) 个带明确下降数据的覆盖，再按有理变量重排压缩；所有第一、第二情形反例在合法重排后均唯一提升到其中之一。没有求出这些覆盖的全局有理点，也未完成 FLT。不采用实子域主化或任何已有完整 FLT 结论。

## 1. 正则字符二的全部伪单位空间只有一维

令 \(p\ge7\)、\(K=\mathbb Q(\zeta_p)\)、\(h=(p-1)/2\)，并令 \(\mathcal V\) 为各有限素赋值均被 \(p\) 整除的 Kummer 类空间。局部化的核恰为全部不分歧根式空间 \(R\)，因为唯一 \(p\) 素理想为主、在不分歧阿贝尔扩张中分裂。

Herbrand 的必要方向及 \(B_2=1/6\) 给 \(R_2=0\)。局部 Kummer 空间的字符二分量一维，故
\[
\dim\mathcal V_2\le1.
\]
定义实际实圆分单位
\[
U_2=\prod_{a=1}^{h}\eta_a^{c_a},\quad
c_a=\langle a^{-2}\rangle_p,\qquad \Xi=U_2^{-2}.
\tag{1}
\]
\([\Xi]=e_2[1-\zeta_p]\)，因为 \([U_2]=h e_2[1-\zeta_p]\)、\(-2h=1\bmod p\)。用[已有的截断对数坐标](AUXILIARY_CHARACTER_COVERAGE.md)，探测量 \(L(v)=\log(v^{p-1})\bmod p\) 满足
\[
L(\Xi)=-S^2/24\ne0.
\tag{2}
\]
所以
\[
\boxed{\mathcal V_2=\mathbb F_p[\Xi],\qquad
\operatorname{loc}_p|_{\mathcal V_2}\text{ 单射}.}
\tag{3}
\]
这不是把所有伪单位主化：它只确定一个正则字符分量。

## 2. 第一情形的三个系数

保持上一轮三组函数
\[
F_j=\frac{X+\zeta_p^jY}{p(1-\zeta_p^j)(X+Y)},\quad
G_j=\frac{X-\zeta_p^jZ}{X-Z},\quad
H_j=\frac{Y-\zeta_p^jZ}{Y-Z}.
\]
取 \(w_j=\langle-j^{-2}\rangle_p\)，令 \(A_0,A_x,A_y\) 为对应函数的加权乘积。

设 \(P=(x:y:z)\) 为假想本原第一情形整数点。三组值均为全局伪单位。在 \(p\) 外由线性因子的互素分解取得赋值 \(p\) 倍数；在 \(\lambda\) 处，\(F_j\) 的赋值为 \(-p\)，\(G_j,H_j\) 为零。这里使用 \(x+y,x-z,y-z\) 各自为带符号整数 \(p\) 次方的原始费马分解。

因此三个投影 \([A_t(P)]\) 都在 (3) 中。令
\[
t=y/z\bmod p\in\mathbb F_p\setminus\{0,1\}.
\]
\(x+y\equiv z\bmod p\)。对一般变量对，局部对数的二阶系数是 \(-\kappa_2(v)/2\)，其中 \(\kappa_2(v)=v(1-v)\)。\(F\) 还须减去 \(e_2[1-\zeta_p]\)，而有理因子在非平凡字符上为零。除以 (2) 给
\[
\boxed{\begin{aligned}
[A_0(P)]&=\theta_0(t)[\Xi],&\theta_0(t)&=12t(1-t)-1,\\
[A_x(P)]&=\theta_x(t)[\Xi],&\theta_x(t)&=12(t-1)t^{-2},\\
[A_y(P)]&=\theta_y(t)[\Xi],&\theta_y(t)&=-12t(1-t)^{-2}.
\end{aligned}}
\tag{4}
\]
此处先在同一实际元素上求局部系数，再用 (3) 的单射确定全局类；没有将一个局部同余直接当成全局开根。

第一情形在 \(\mathbb Q_p\) 中还有精确的剩余参数条件
\[
\mathcal T_p=\left\{t\in\{2,\ldots,p-1\}:
t^p+(1-t)^p\equiv1\pmod{p^2}\right\}.
\tag{5}
\]
必要性来自 \((y/z)^p+(x/z)^p=1\)，且单位的 \(p\) 次幂模 \(p^2\) 只依赖模 \(p\) 值。充分的局部构造也成立：固定 \(X/Z=1-t\)，(5) 使 \(1-(1-t)^p\) 在 \(\mathbb Q_p\) 中有余数为 \(t\) 的 \(p\) 次根。这只构造局部点。

## 3. 将扭曲显式降到有理数域

对 \(\boldsymbol\delta=(\delta_0,\delta_x,\delta_y)\in\mathbb F_p^3\)，取整数代表，定义
\[
T_0^p=A_0/\Xi^{\delta_0},\qquad
T_x^p=A_x/\Xi^{\delta_x},\qquad
T_y^p=A_y/\Xi^{\delta_y}.
\tag{6}
\]
基曲线仍是 \(X^p+Y^p=Z^p\)。字符二在 \(p\ge7\) 时不等于 \(p-3\)，故上一轮的三方向几何秩为三；每个扭曲的几何次数为 \(p^3\)，且几何无分歧。

令 \(g\) 生成 \(\mathbb F_p^\times\)、\(q=\langle g^2\rangle_p\)。上一轮已给 \(\sigma_gA_t=D_t^pA_t^q\)。由于 \([\Xi]\) 有字符二，有一个可显式计算的实单位 \(E\) 满足
\[
\sigma_g\Xi=E^p\Xi^q.
\tag{7}
\]
计算方法是对 (1) 的 \(\eta_a\) 指数使用 \(\sigma_g\eta_a=\eta_{ga}/\eta_g\)，将负下标归为 \(\eta_{-a}=-\eta_a\)；所有指数是偶数，符号消失，差指数被 \(p\) 整除后就是 \(E\) 的整数指数。

于是 (6) 上有显式提升
\[
\widetilde\sigma_g(T_t)=D_t E^{-\delta_t}T_t^q.
\tag{8}
\]
覆盖群上的共轭作用为 \(g^{1-2}=g^{-1}\)，无不动方向；同上一轮证明，(8) 的阶恰为 \(p-1\)。其固定域定义一条 \(\mathbb Q\) 曲线 \(\mathcal C_{p,\boldsymbol\delta}\)，亏格
\[
1+p^4(p-3)/2.
\tag{9}
\]
若有理基点在 (6) 中可于 \(K\) 开根，仿射平均给它唯一的 \(\mathbb Q\)-有理提升。保存的是精确的 \(K\) 上根方程及下降数据，未展开巨大平面方程。

**定理 1（两种情形的有限覆盖族）。** 合法重排使第二情形的 \(p\) 因子位于 \(z\)。令
\[
\mathfrak D_p=\{(0,0,0)\}\ \cup
\{\boldsymbol\theta(t):t\in\mathcal T_p\}.
\tag{10}
\]
任意假想非平凡有理费马点，在上述重排后，都唯一提升到某个 \(\mathcal C_{p,\boldsymbol\delta}(\mathbb Q)\)、\(\boldsymbol\delta\in\mathfrak D_p\)。族中曲线数至多为 \(p-1\)。

证明：第一情形用 (3)、(4) 及 (5)，三个函数除以相应单位幂后全局开根。第二情形所有投影不分歧，正则字符二使它们为零，故使用零扭曲。两者均由 (8) 的有理下降唯一提升。反向，覆盖上的非尖点有理点直接投影为非平凡有理费马点，所以没有丢失原始方程。定理不声称族中非尖点集为空。

## 4. 模板重复与 p 处的完整局部分类

**定理 2。** 映射 \(t\mapsto\boldsymbol\theta(t)\) 在 \(\mathbb F_p\setminus\{0,1\}\) 上，除 \(t^2-t+1=0\) 的两个根外没有重复。那两个根给相同模板
\[
\boldsymbol\delta_{\rm cub}=(11,12,12)\bmod p.
\tag{11}
\]
它们在存在时都属于 \(\mathcal T_p\)。因此
\[
|\mathfrak D_p|=1+|\mathcal T_p|-\mathbf1_{p\equiv1\bmod3}.
\tag{12}
\]

证明：第一坐标相同使 \(t'=t\) 或 \(1-t\)。后者的另两坐标交换；相等恰要求
\(t^3=(1-t)^3\)，即 \((2t-1)(t^2-t+1)=0\)。\(t=1/2\) 并非两个不同参数。对二次式的根，\(t(1-t)=1\) 给 (11)。根存在时 \(p\equiv1\bmod3\)，可在 \(\mathbb Q_p\) 中提升为六次单位根 \(u\)，\(u^p+(1-u)^p=1\)，故 (5) 成立。零模板不会与第一情形模板重合，因为 \(\theta_x=0\) 会迫使 \(t=1\)。

为核查遗漏的局部分支，原曲线任意 \(\mathbb Q_p\)-点按本原坐标约化分成全部坐标单位，或恰有一个坐标为 \(p\) 的倍数。字符二的模板分别为
\[
\begin{array}{c|c}
\text{剩余分支}&(\delta_0,\delta_x,\delta_y)\\\hline
xyz\not\equiv0&\boldsymbol\theta(t),\ t\in\mathcal T_p\\
z\equiv0&(0,0,0)\\
x\equiv0&(-1,0,1)\\
y\equiv0&(-1,1,0).
\end{array}
\tag{13}
\]
这里给出整个剩余盘的核查，而不只读尖点值。若 \(p\mid z\)，归一化 \(Y=1\) 后 \(v_p(x+1)=p v_p(z)-1\)，故 \(\beta_j\) 的扰动深度大于 \(p+1\)，\(F\) 的字符二为零。另有
\[
G_j\bar G_j=1+t_jxz/(x-z)^2,
\]
以及 \(H\) 的同类等式，其扰动深度至少 \(2+(p-1)v_p(z)\ge p+1\)。所以即使 \(v_p(z)=1\)、奇部可能非零，两个偶字符二仍为零。

若 \(p\mid x\)，归一化 \(Z=1\)。\(G\) 的共轭乘积同样是深度至少 \(p+1\) 的主单位。\(F\) 的共轭乘积可写成
\[
\frac{1-t_jxy/(x+y)^2}{p^2t_j},
\]
其分子局部可开根，故 \(F\) 的字符二为 \(-e_2[1-\zeta_p]\)。又 \(v_p(y-1)=pv_p(x)-1\)，所以
\[
H_j\bar H_j=\frac{t_j y}{(y-1)^2}
\left(1+\frac{(y-1)^2}{t_j y}\right)
\]
的括号局部可开根，其余有理因子不贡献字符二，得到正号 \(e_2[1-\zeta_p]\)。\(p\mid y\) 的情形对称。尖点本身以函数首项作同样解释。以上证明了 (13) 的全部分支。

任意 \(t\in\mathcal T_p\) 对应的 (6) 在 \(\mathbb Q_p\) 上有第一情形局部点：上节的局部源点在字符二上由同一个二阶系数确定，故除以 \(\Xi^{\theta_t}\) 后全部可开根，仿射下降给唯一有理局部提升。

## 5. 一个全称的二次域点检验

取 \(u^2-u+1=0\)，\(L=\mathbb Q(u)=\mathbb Q(\sqrt{-3})\)。对每个 \(p\ge7\)，
\[
P_u=(u:u^{-1}:1)\in\mathcal F_p(L),
\tag{14}
\]
因为 \(u\) 的阶为六，\(p\equiv\pm1\bmod6\)。这是二次域点，不是有理或整数反例。

**定理 3。** (14) 唯一提升到 \(\mathcal C_{p,\boldsymbol\delta_{\rm cub}}(L)\)。得到的两个共轭点次数恰为二。

以下给出全局开根证明，未从 \(p\) 进系数推断全局根。令
\[
\Lambda=\prod_{j=1}^{p-1}(1-\zeta_p^j)^{w_j},\quad
S=\sum_jw_j,\quad B=\sum_{a=1}^{h}w_a.
\]
\(S\equiv0\bmod p\)、\(\sum_jjw_j\equiv0\bmod p\)、\(w_{-j}=w_j\)，且
\[
\Lambda/\Xi=R^p,\qquad
R=(-1)^B\lambda^{S/p}\prod_{a=1}^{h}\eta_a^2.
\tag{15}
\]
这是代入 \(w_a=p-c_a\) 后的实际乘积恒等式。

记 \(D_j=1-\zeta_p^j+\zeta_p^{2j}\)。在 (14) 直接计算得
\[
G_jH_j=D_j,\qquad
F_j\tau(F_j)=D_j/(p^2(1-\zeta_p^j)^2),
\]
其中 \(\tau(u)=u^{-1}\)。按 \(j,-j\) 配对可显式写成
\[
A_0(P_u)=\prod_{j=1}^{h}
\left(\frac{-D_j}{p^2(1-\zeta_p^j)^2}\right)^{w_j},\quad
A_x(P_u)=A_y(P_u)=\prod_{j=1}^{h}(\zeta_p^{-j}D_j)^{w_j}.
\]
所以这些值确实都在 \(K\) 中。

对 \(a=2,3,6\)，定义
\[
E_a=\prod_{j=1}^{p-1}(1-\zeta_p^j)^{(w_{a^{-1}j}-a^2w_j)/p}.
\]
因 \(p\ge7\)，下标都可逆，指数为整数。用
\(D_j=(1+\zeta_p^{3j})/(1+\zeta_p^j)\)，得到精确式
\[
\prod_jD_j^{w_j}=\Lambda^{24}D^p,
\quad D=E_6/(E_3E_2).
\tag{16}
\]
于是
\[
(A_x/\Xi^{12})^2=(R^{24}D)^p,\qquad
(A_0/\Xi^{11})^2=(R^{22}D\,p^{-2S/p})^p.
\tag{17}
\]
奇 \(p\) 使平方可消去：若 \(V^2=W^p\)，则 \((W^{(p+1)/2}/V)^p=V\)。故 (6) 的三个值确实在 \(K\) 中开根。\(K\cap L=\mathbb Q\)，仍可用同一 \(\Delta\) 仿射下降，给唯一的 \(L\)-提升。基点 (14) 不在 \(\mathbb Q\)，所以提升次数也恰为二。

**推论。**
\[
\mathcal C_{p,\boldsymbol\delta_{\rm cub}}(\mathbb Q_p)\ne\varnothing
\quad\Longleftrightarrow\quad p\equiv1\pmod3.
\tag{18}
\]
若 \(p\equiv1\bmod3\)，将上述二次点嵌入 \(\mathbb Q_p\) 即可。反之，(11) 不等于任何边界模板，且第一坐标迫使 \(t(1-t)=1\)，无根时 (13) 排除全部剩余分支。此局部检验不能被误报为排除了所有 \(p\equiv1\bmod3\) 的第一情形点。

## 6. 变量重排给出的有理对称压缩

在基曲线上取两个有理自同构
\[
\mathscr S(X:Y:Z)=(Y:X:Z),\qquad
\mathscr R(X:Y:Z)=(-X:Z:Y).
\tag{19}
\]
它们在模 \(p\) 的剩余参数 \(t\) 上分别给 \(1-t\)、\(t^{-1}\)，在射影意义下生成 \(S_3\)。这里没有断言有理函数 \(x/z\) 在原曲线上恒等于 \(1-y/z\)。记 \(J=p^{S/p}R\)，其中 \(R\) 为 (15)，则 \(p^S\Lambda=\Xi J^p\)。实际函数恒等式为
\[
\begin{aligned}
(A_0,A_x,A_y)\circ\mathscr S&=(A_0,A_y,A_x),\\
(A_0,A_x,A_y)\circ\mathscr R
&=(A_x/(\Xi J^p),\ \Xi J^pA_0,\ A_y).
\end{aligned}
\tag{20}
\]
例如 \(F_j\circ\mathscr S=-F_{-j}\)，而 \(\sum w_j\) 偶；\(H_j\circ\mathscr R=\zeta_p^jH_{-j}\)，而 \(\sum jw_j\equiv0\bmod p\)。因此 (20) 保留了全部常数。

由此得到扭曲参数的仿射作用
\[
\mathscr S:\boldsymbol\delta\mapsto(\delta_0,\delta_y,\delta_x),\quad
\mathscr R:\boldsymbol\delta\mapsto(\delta_x-1,\delta_0+1,\delta_y).
\tag{21}
\]
第二式在 \(K\) 上可直接用根变量 \((T_x/J,JT_0,T_y)\) 实现；参数约化模 \(p\) 时另作显然的 \(\Xi\) 幂缩放。两个覆盖之间、覆盖给定基自同构的同构集合是覆盖群的仿射空间。其 \(\Delta\) 作用无不动方向，仿射平均给唯一的 \(\mathbb Q\)-同构。因此这是真实的有理覆盖对称性，不只是模 \(p\) 参数表的巧合。群关系也成立，因为盖在基恒等映射上的 \(\mathbb Q\)-自同构群为零。

\(\mathcal T_p\) 在该 \(S_3\) 作用下稳定。一般轨道大小为六；特殊轨道是 \(\{-1,1/2,2\}\) 的三点轨道，以及 \(t^2-t+1=0\) 的二点轨道。三点轨道属于 \(\mathcal T_p\) 当且仅当 \(2^{p-1}\equiv1\bmod p^2\)；二点轨道存在时始终属于 \(\mathcal T_p\)。令两者的示性数分别为 \(\epsilon_h,\epsilon_c\)，则按这些已证对称性取代表，只需
\[
N_p=1+\frac{|\mathcal T_p|+3\epsilon_h+4\epsilon_c}{6}
\tag{22}
\]
个覆盖，首项 1 是第二情形。此处不是声称已找出所有覆盖间同构或证明绝对最小数目，而是给出可核验的代表选择。三条边界模板也由 (21) 互相转换，正好对应第二情形的合法重排。

## 7. 实际族与当前缺口

独立枚举 \(\mathcal T_{59}\) 得
\[
\{4,5,12,15,16,21,39,44,45,48,55,56\}.
\]
其 12 个模板两两不同，但分成两个 \(S_3\) 轨道：
\[
\{4,15,21,39,45,56\},\qquad
\{5,12,16,44,48,55\}.
\]
因此只需代表 \(t=4,5\)，对应
\[
\boldsymbol\delta(4)=(32,17,34),\qquad
\boldsymbol\delta(5)=(54,9,11)\pmod{59}.
\]
再加零扭曲，共 **三个有理覆盖**。还可将第二情形的零扭曲替换为上一轮字符 56 的 3,481 次覆盖，得到 **两个第一情形覆盖加一个第二情形覆盖**；前两者次数为 \(59^3\)、亏格为 339,286,109。这一替换只针对源点提升，不宣称不同字符的覆盖同构。

例如 \(p=7,13,37\) 的 \(\mathcal T_p\) 各仅有两个六次单位根剩余值，故各只需一个第一情形扭曲及一个第二情形覆盖。这里是覆盖族大小，没有重新宣称这些指数获得新的证明。

本轮还只读核查 [isomorphic-ai/fermat 的 README](https://github.com/isomorphic-ai/fermat/blob/master/README.md)，SHA 为 `47f0b226de04b88f63c77a89a2304804db3a4c9c`。其说明以经典工具逐指数形式化，列出 37、59、67、157 等结果；这比现代全定理形式化更贴近当前路线。本轮未构建 Lean 工程，也未把 README 的完成声明或其费马结论导入本证明。

当前已将两种情形接入同一类保留原始方程的有理覆盖，补上上一轮未处理第一情形的接口。仍须证明对应覆盖没有非尖点有理点，或建立足以给出这一结论的全局下降。二次点和局部点均不是这一步的替代；完整 FLT 及新的连续指数区间均未取得。

## 8. 本轮核验范围

暂停前本页只是待核验草稿；本轮补齐程序后才将上述结果纳入阶段材料。检查了 44 个素数的参数族及 \(S_3\) 轨道，其中 1093 的 17 个参数同时包含三点与二点特殊轨道，得到四个第一情形代表；它只核查 (22)，未计算该指数的全局点。

另外核对七个圆分单位扭曲的完整整数指数上同调、215 个局部系数、六条实际函数重排恒等式、24 个第一情形局部源点和 392 个边界盘赋值。对 \(p=7,13\) 还在实际圆分域中直接展开源函数、去掉赋值上的 \(p\) 次幂后，独立读出 12 个字符二系数，核对除去扭曲后的局部类确为零。

在 \(p=7,11,13\) 的实际圆分域里，程序直接构造 (17) 后的全局根并验证其 \(p\) 次方；这些是 (14) 上的二次域点验证，没有伪造整数或有理费马点。全称结论来自正文论证；有限核验不代替 Herbrand、Kummer 对偶及上一轮明确列出的尖点子群基础。

复算：`python research/verify_all_case_regular_twists.py`。
[程序](verify_all_case_regular_twists.py)、[核验证书](all_case_regular_twist_checks.json)、[59 的模板与下降数据](all_case_regular_twists_59.json)。仅本地保存，没有上传或提交。
