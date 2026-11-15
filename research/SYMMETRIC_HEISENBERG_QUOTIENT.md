# Heisenberg 覆盖的有理对称商、二面体下降与有限算术

日期：2026-11-14。接续[正则奇字符的统一提升](ODD_REGULAR_HEISENBERG_LIFT.md)。本页给出交换两个坐标所需的显式高斯二项式根，规范化变量置换的有理作用，构造单个 \(p\) 次对称商。它同时接收两种情形，且不需扭曲枚举。另建立一个更小基曲线上的不分歧二面体下降，并对指数 5 的亏格 2 商完成有限域点数及有理挠阶上界计算。

没有求出一般商曲线的有理点集，没有完成 FLT，也没有扩大连续指数覆盖。Heisenberg 覆盖及其几何自同构群已有文献；本页独立给出所用换元和算术下降，不作数学史优先权声明。

## 1. 一个显式对称多项式给出交换坐标的根

设 \(p\ge5,\ K=\mathbb Q(\zeta_p),\ h=(p-1)/2,\ n=p-1\)。采用上一页等价模型
\[
u^p+v^p=1,\qquad V^p=f(u),\qquad
f(u)=\prod_{i=1}^{p-1}(1-\zeta^iu)^i.
\tag{1}
\]
记
\[
L=(-1)^{hp-h(h+1)/2}\prod_{j=1}^h(1-\zeta^j),\qquad
\Lambda=\prod_{j=1}^{p-1}(1-\zeta^j)^j=L^p.
\tag{2}
\]
这里最后一式由 \(j,p-j\) 配对及 \(\sum_{j=1}^h j^2\equiv0\bmod p\) 直接得到。

定义总次数至多 \(n\) 的实际多项式
\[
b(u,v)=\sum_{a=0}^{n}
(-1)^a\zeta^{-a(a+1)/2}u^a
\prod_{j=1}^{n-a}(v-\zeta^j).
\tag{3}
\]
空乘积为一。由于所有次数小于 \(p\)，高斯二项式在 \(\zeta\) 处的分母不为零，并有
\[
{n\brack a}_\zeta=(-1)^a\zeta^{-a(a+1)/2}.
\]
若 \(k=n-a-c\ge0\)，(3) 的 \(u^av^c\) 系数是
\[
(-1)^k\zeta^{k(k+1)/2}
\frac{[n]_\zeta!}{[a]_\zeta![c]_\zeta![k]_\zeta!}.
\tag{4}
\]
它关于 \(a,c\) 对称，所以 \(b(u,v)=b(v,u)\)。

在 \(A_i=(0,\zeta^{-i})\) 以 \(u\) 为参数，\(v=\zeta^{-i}+O(u^p)\)。对于 \(a<i\)，(3) 中第 \(a\) 个系数的乘积包含因子 \(v-\zeta^{-i}\)，故 \(b\) 在 \(A_i\) 至少有阶 \(i\) 的零点。对称性给 \(B_i=(\zeta^{-i},0)\) 的相同结论。两组零点总阶至少为
\[
2\sum_{i=1}^{p-1}i=p(p-1).
\]
总次数界使它在 \(p\) 个无穷远点的总极阶至多 \(p(p-1)\)。又 \(u^n\) 系数为一，所以 \(b\ne0\)。次数零除子迫使以上界处处取等号。因此 \(b^p\) 与 \(f(u)f(v)\) 的除子相同。于 \((u,v)=(0,1)\) 比较值，\(b(0,1)=p\)，得到
\[
\boxed{F_S(u,v):=\frac Lp b(u,v),\qquad
F_S(u,v)^p=f(u)f(v).}
\tag{5}
\]
这个证明不需要完整尖点子群秩定理。

另置
\[
F_R(u)=(-1)^h\frac{\Phi_p(u)}{u^h},\qquad
\Phi_p(u)=\frac{u^p-1}{u-1}.
\]
重标下标直接给
\[
F_R(u)^p=f(u)f(1/u),\qquad F_R(1/u)=F_R(u).
\tag{6}
\]
故交换及倒数两种基变换都有 \(K\) 上的实际提升：
\[
S:(u,v,V)\mapsto(v,u,F_S/V),\quad
R:(u,v,V)\mapsto(1/u,-v/u,F_R/V).
\tag{7}
\]
这里的三元组写坐标函数的像；讨论点变换复合时采用相应反向次序。此时两个平方已等于一；乘积的三次关系及有理定义域仍须经下一节的规范化证明，不能仅凭 (7) 就宣称已有有理 \(S_3\) 作用。

## 2. 与既定有理模型相容的唯一规范化

沿用上一页模 \(p\) 原根 \(g\)、整数 \(q=\langle g^{-1}\rangle_p\)、指数
\[
d_j=(\langle g^{-1}j\rangle_p-qj)/p,\qquad
D(u)=\prod_{j=1}^{p-1}\left(\frac{u-\zeta^j}{u-1}\right)^{d_j}.
\]
置
\[
R_0(u)=(-1)^h\frac{\Phi_p(u)}{(u-1)^h},\quad
E(u)=R_0(u)^{1-q}/D(u).
\]
因上一页 \(V=R_0/W\)，其有理下降的生成元为
\[
\widetilde\sigma(\zeta)=\zeta^g,\quad
\widetilde\sigma(V)=E(u)V^q,\quad
\widetilde\sigma(u)=u,\ \widetilde\sigma(v)=v.
\tag{8}
\]
它的阶为 \(p-1\)，中心甲板的共轭乘子为 \(g^2\ne1\)。

比较 \(\widetilde\sigma S\) 与 \(S\widetilde\sigma\) 的根坐标，二者的比是
\[
H_S=\frac{\sigma_g(F_S)}{E(u)E(v)F_S^q}\in\mu_p.
\tag{9}
\]
它属于 \(\mu_p\)，因为两变换在基曲线及常数域上的作用相同，根坐标的 \(p\) 次方也相同。这说明该比是常数，而非仅在少数点碰巧取根单位值。

为完整指定其常数，令
\[
C=\sum_{j=1}^{p-1}j d_j\pmod p,\quad
M=\prod_j(1-\zeta^j)^{d_j},\quad
E_1=\frac{((-1)^h p)^{1-q}}M .
\]
在 \(A_0=(0,1)\) 取值及极限，\(E(0)=\zeta^{-C}\)、\(E(1)=E_1\)，故
\[
H_S=\frac{\sigma_g(L)}{\zeta^{-C}E_1L^q}=\zeta^{c_S}.
\tag{10}
\]
对于倒数变换，用 \(d_j+d_{p-j}=1-q\) 可直接化简相应比，得到 \(H_R=\zeta^C\)。定义
\[
a_S=-c_S/(g-q),\qquad a_R=-C/(g-q)\pmod p.
\tag{11}
\]
分母非零，因为 \(g^2\ne1\)。将 (7) 的根坐标分别改成
\[
S_{\mathbb Q}(V)=\zeta^{a_S}F_S/V,\qquad
R_{\mathbb Q}(V)=\zeta^{a_R}F_R/V.
\tag{12}
\]
则它们与 (8) 交换，因而定义在既定的 \(\mathbb Q\) 曲线 \(\mathcal H_p\) 上。

两个平方仍为一。基变换的乘积有阶三，所以 \((S_{\mathbb Q}R_{\mathbb Q})^3\) 是甲板变换；它又定义在 \(\mathbb Q\) 上。而中心 \(C_p\) 在算术乘子 \(g^2\) 下没有非零不动元，故该甲板变换只能为恒等。因此 (12) 给出一个真实的有理 \(S_3\) 作用。

例如 \(p=59,g=2,q=30\) 时，精确圆分域计算给
\[
c_S=13,\quad C=37,\qquad a_S=11,\quad a_R=54.
\]
所以 (1)、(3)、(8)、(12) 完整指定这一实例的有理曲线及商映射。无需先展开巨大的有理系数平面方程。

## 3. 对称商及两个中间曲线的精确亏格

记
\[
\mathcal D_p=\mathcal F_p/S_3,\quad
\mathcal B_p=\mathcal F_p/A_3,\quad
\mathcal U_p=\mathcal H_p/A_3,\quad
\mathcal Z_p=\mathcal H_p/S_3.
\]
其中 \(A_3\) 为三循环子群，所有商均取光滑射影模型，并采用上述有理作用。

**定理 1。** 有交换图
\[
\begin{array}{ccc}
\mathcal U_p&\longrightarrow&\mathcal B_p\\
\downarrow&&\downarrow\\
\mathcal Z_p&\longrightarrow&\mathcal D_p
\end{array}
\]
横向次数均为 \(p\)，纵向次数均为二。上方为处处无分歧覆盖，在 \(K\) 上为循环覆盖；图的几何 Galois 群为二面体群 \(D_p\)。

证明及亏格：每个基曲线换位在费马曲线上固定 \(p+1\) 点。其在中心上的作用是取逆，所以在每个固定基点的 \(p\) 点纤维上恰固定一个点；在 \(\mathcal H_p\) 上也恰有 \(p+1\) 个不动点。

三循环在费马曲线上固定两个点。它在中心上作用平凡，所以在每个这样的纤维上是平移；阶三且 \(p\ne3\)，平移只能为零，故在 \(\mathcal H_p\) 上固定 \(2p\) 点。这同时说明取 \(A_3\) 商后，上方覆盖没有新增分歧。换位对子群中心取逆，得到二面体群。

逐一用 Riemann–Hurwitz 得
\[
\begin{aligned}
g_D&=(p-1)(p-5)/12,&
g_B&=(p-1)(p-2)/6,\\
g_U&=1+\{p^2(p-3)-4p\}/6,&
\boxed{g_Z}&=\boxed{(p-1)(p^2-2p-9)/12}.
\end{aligned}
\tag{13}
\]
下方 \(p\) 次映射在 \(p+1\) 个换位分支值处分歧，每个纤维的几何分歧型为
\[
1,\underbrace{2,\ldots,2}_{(p-1)/2}.
\tag{14}
\]
三循环分支值没有额外分歧。这也独立核对
\(2g_Z-2=p(2g_D-2)+(p^2-1)/2\)。

对 59，\(g_D=261,\ g_B=551,\ g_U=32451,\ g_Z=16211\)。对 5，分别为 \(0,2,6,2\)。这是一个同时容纳两种情形的单个商，未证明其非尖点有理点为空。

## 4. 全局下降获得什么，恢复费马点还需什么

上一页的唯一有理提升与 (12) 的唯一有理作用相容。因此两种情形的每个假想费马点都给出 \(\mathcal Z_p(\mathbb Q)\) 中的点，不必分别枚举第一情形扭曲。

写带符号坐标 \((a:b:c)=(X:Y:-Z)\)，并沿用[对称商坐标](SYMMETRIC_PRODUCT_CHARACTER_COVER.md#1-对称商及其坐标)
\[
r=(ab+ac+bc)/(a+b+c)^2,\qquad
s=abc/(a+b+c)^3,\qquad P_p(r,s)=0.
\]
非平凡实费马点有 \(a+b+c\ne0\)。其归一化坐标恰为
\[
T^3-T^2+rT-s
\tag{15}
\]
的三个根。

**精确恢复条件。** 在 \(s\ne0\)、判别式非零的上述仿射图中，一个有理商点投影对应非平凡有理费马点，当且仅当 (15) 在 \(\mathbb Q\) 上完全分裂。完全分裂立即给回三个有理坐标；反方向显然。重根的有理恢复只会要求 2 为有理 \(p\) 次方，素数 2 的赋值已排除这种情况。因此本条件没有遗漏真正反例。

判别式为平方仅保证 Galois 群包含在 \(A_3\)，还允许不可约循环三次多项式，不能替代完全分裂。这一步不会因增加 Heisenberg 根而自动消失。

一般点处 \(\mathcal H_p\) 是 \(\mathcal F_p\times_{\mathcal D_p}\mathcal Z_p\) 的正规化：两子域的次数互素，合成域为全部函数域。因此在无分歧图内，完全分裂的基纤维也精确恢复商点的提升。尚未证明所有满足恢复条件的商点都不存在。

还可将上方不分歧循环覆盖用于 Prym 分解。在 **\(K\) 上**，二面体群的置换特征恒等式
\[
\mathrm{Reg}+2\mathbf1
=\operatorname{Ind}_{C_p}^{D_p}\mathbf1+
2\operatorname{Ind}_{C_2}^{D_p}\mathbf1
\]
经群代数投影、拉回和范数对应，给出同源
\[
\operatorname{Jac}(\mathcal U_p)\times\operatorname{Jac}(\mathcal D_p)^2
\ \sim_K\
\operatorname{Jac}(\mathcal B_p)\times\operatorname{Jac}(\mathcal Z_p)^2.
\tag{16}
\]
平凡、符号及每个非平凡二维表示的重数都一致，故不是只比较总维数。若 \(\mathcal P_p\) 为上方范数的连通核，则
\(\mathcal P_p\times\operatorname{Jac}(\mathcal D_p)^2\sim_K
\operatorname{Jac}(\mathcal Z_p)^2\)。
对 5，\(\mathcal P_5\sim_K\operatorname{Jac}(\mathcal Z_5)^2\)。旋转甲板通常只在 \(K\) 上定义；本页没有把 (16) 当成 \(\mathbb Q\) 上的同源或有理秩等式，也没有计算未知的 Mordell–Weil 秩。

## 5. 有理尖点与不能省略的额外商点

三个有理费马尖点形成一个 \(S_3\) 轨道，其在 \(\mathcal D_p\) 上的像是一个有理点。以上一页的唯一有理提升标记中心纤维的零点，则相应换位作用为 \(t\mapsto-t\)，算术 Galois 作用为 \(t\mapsto g^2t\)。所以此纤维在 \(\mathcal Z_p\) 上含：

* 一个不分歧有理点；
* 若 \(p\equiv1\bmod4\)，两个分歧闭点，各自次数 \((p-1)/4\)，剩余域为 \(K\) 的四阶子群不变域；
* 若 \(p\equiv3\bmod4\)，一个分歧闭点，次数 \((p-1)/2\)，剩余域为 \(K^+\)。

这是对 \(\mathbb F_p^\times/\{\pm1\}\) 的平方乘法轨道计算，不是将几何点数当成有理点数。

其他费马尖点在 \(\mathcal D_p\) 上的坐标为 \(s=0,r=1/t_j\)，其中 \(t_j=(1-\zeta^j)(1-\zeta^{-j})\)、\(j\ne0\)。这 \(h\) 个不同的值组成一个次数 \(h\) 的闭点，剩余域为 \(K^+\)，所以没有新的有理基尖点。每个对应的几何纤维有 \(p\) 个不分歧点。因此
\[
\#\{\mathcal Z_p\text{ 的几何尖点}\}=(p^2+1)/2,
\quad
\#\{\mathcal Z_p\text{ 的有理尖点}\}=
\begin{cases}3,&p=5,\\1,&p\ge7.\end{cases}
\]
特别 \(\mathcal Z_5\) 的 13 个几何尖点中有三个有理点；\(\mathcal Z_{59}\) 的 1,741 个几何尖点中恰有一个有理点。不能对所有指数假设仅有一个有理尖点，更不能据尖点数量排除其他有理点。

所有几何 Heisenberg 尖点在 \(K\) 上分裂：上一页已证明三个有理基尖点的分裂，\(K\) 上的 Heisenberg 甲板变换把它们分别移到同类的全部基尖点。此事实也用于下一节有限域尖点的首项计数。

## 6. 指数 5：精确点数及 Jacobian 有理挠阶上界

这里给出实际有限算术，不把有界搜索称为全局点集。由
\[
P_5=1-5r+5r^2+5s-5rs=0
\]
得到 \(s=(5r-5r^2-1)/(5(1-r))\)。三次式 (15) 的判别式为
\(\Delta=r^2-4r^3-4s-27s^2+18rs\)，故 \(\mathcal B_5\) 的模型为
\[
Y^2=-100r^5+200r^3-180r^2+60r-7.
\tag{17}
\]
右边判别式为 \(2^8 5^9\)，无重根。这是 \(\mathcal B_5\)，不能误标成新的 \(\mathcal Z_5\)。

可直接从已证五次二面体纤维计算 \(\mathcal Z_5(\mathbb F_q)\)。取 \(\ell\equiv1\bmod5,\ \ell>5,\ q=\ell\) 或 \(\ell^2\)，常数 \(\zeta_5\) 在基域内。在 \(r\ne1,\ s\ne0,\ \Delta\ne0\) 处：

| (15) 的分解型 | 商纤维的有理点数 |
| --- | --- |
| 一个一次、一个二次因子 | 1 |
| 三个一次因子 | \(f(-a/c)\) 为 \(\mathbb F_q\) 的五次方时为 5，否则为 0 |
| 不可约三次 | 在 \(\mathbb F_{q^3}\) 中取三个 Frobenius 共轭根 \(a,b,c\)，\(f(-a/c)\) 为五次方时为 5，否则为 0 |

证明：Frobenius 在五点纤维的线性部分为基置换的符号。奇置换给斜率 \(-1\)，总有唯一不动点；偶置换给平移。在三次扩域中，平移变成原来的三倍，而 3 与 5 互素，故是否为零等价于表中的五次剩余测试。

特殊纤维分别处理：\(\Delta=0\) 时有 3 点；有限的 \(s=0\) 费马尖点纤维有 5 点，必须使用首项而非对 \(f=0\) 作单位测试；\(r=\infty\) 的有理尖点纤维有 3 点。\(r=1\) 对应两条三循环特征线，位于上述仿射图外；当 \(q\equiv2\bmod3\) 时有 1 点，当 \(q\equiv1\bmod3\) 时取 \(u=-\omega,\ \omega^3=1,\omega\ne1\)，仍按 \(f(u)\) 的五次剩余性给 5 或 0 点。

程序在实际有限域及不可约三次商域中执行上述运算，不在不存在根时伪造坐标。所得：

| \(\ell\) | \(\#\mathcal Z_5(\mathbb F_\ell)\) | \(\#\mathcal Z_5(\mathbb F_{\ell^2})\) | \(\#\operatorname{Jac}(\mathcal Z_5)(\mathbb F_\ell)\) |
| ---: | ---: | ---: | ---: |
| 11 | 18 | 148 | 225 |
| 31 | 33 | 1023 | 1025 |
| 41 | 48 | 1828 | 2025 |
| 61 | 63 | 3903 | 3875 |
| 71 | 78 | 5308 | 5625 |
| 151 | 183 | 22863 | 28025 |

最后一列使用亏格二的恒等式
\(\#J(\mathbb F_\ell)=(N_1^2+N_2)/2-\ell\)。
另直接计数 (17)，并逐域核对
\[
\#\mathcal U_5(\mathbb F_q)+2(q+1)
=\#\mathcal B_5(\mathbb F_q)+2\#\mathcal Z_5(\mathbb F_q).
\]
151 的计算实际包含五个有限重根分支值，补充了其他表行没有出现的分歧情形。

这些是良约化素数：Heisenberg 模型在 5 外光滑，有理下降不增加这些素处的分歧，且取阶六的商在 \(\ell>5\) 时是驯的。良约化处素于剩余特征的挠点注入，结合前三个群阶，给
\[
\boxed{\left|\operatorname{Jac}(\mathcal Z_5)(\mathbb Q)_{\rm tors}\right|
\text{ 整除 }25.}
\tag{18}
\]
剩余特征 11、31、41 的主部也分别被另一个群阶排除，因此此结论不依赖将剩余特征主部无条件注入的错误推断。(18) 不是挠群恰有 25 个元素的证明，更不是秩为零或有理点集已求完的证明。

## 7. 新近成果及下一项真实缺口

实际读取 [Noulas，2606.07315v1，2026-06-05，定理 1、§2、§6](https://arxiv.org/pdf/2606.07315) 以及作者的[原始海报](https://emiliano-ambrosi.perso.math.cnrs.fr/Cavaret2page/Posters/Noulas.pdf)。该预印本研究 Heisenberg 曲线的微分、周期及 Jacobian 分解，并陈述奇素数幂层除 3 外不为 CM 型。本文不把该陈述自动用于每个商，也不由它推断有理秩；全部换元、亏格、定义域和有限点数另行推导。尤其不能因为费马 Jacobian 有 CM，就将新增覆盖或 Prym 当成同样具有 CM 的对象。

还读取 [Davis–Pries，1806.08352v3，§1—2](https://arxiv.org/pdf/1806.08352)。其主要 Heisenberg 子商计算保留 Vandiver 前提，讨论的是受限 Galois 上同调及进一步障碍计算，不是本页全局有理点分类。没有导入它的完整 FLT 结论，因为该文没有给出这样的结论。

当前已把统一目标压到一个明确的有理对称商，并保留精确恢复条件，另获得一个较小基上的无分歧循环下降。仍需证明一般 \(\mathcal Z_p(\mathbb Q)\) 中没有通过 (15) 完全分裂检验的非尖点，或给出可迭代的高度下降。对 5，秩、饱和 Mordell–Weil 群及全局点集均未在本页计算，不能用 (18) 填补这些工作。完整目标保持进行中。

[复算程序](verify_symmetric_heisenberg_quotient.py)、[核验证书](symmetric_heisenberg_quotient_checks.json)、[59 的对称商数据模型](symmetric_heisenberg_quotient_59.json)。材料仅本地保存，没有上传或提交。
