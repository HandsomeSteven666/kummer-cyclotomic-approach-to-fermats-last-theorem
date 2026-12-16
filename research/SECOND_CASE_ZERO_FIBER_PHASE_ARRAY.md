# 第二情形零纤维的二维相位理想及六种主理想乘积

将[成对类群转移](SECOND_CASE_ZERO_FIBER_CLASS_TRANSFER.md)中的三条轴放入同一张二维理想表。对同一个整数三元组，表中每一项都有保重数的整式定义，且每条固定行、列、对角线和三种斜线的完整乘积都是主理想。关系对二次型及低次数多项式分别成立，并保留判别式坏素处的重数。最后计算这些关系能在普通类群中确定哪些轴上坐标。

## 1. 两点比较给出精确的相位

设 \(p\ge5\)，\(K=\mathbb Q(\zeta_p)\)，\((a,b,c)=(x,y,-z)\) 是假想本原整数解，故 \(a^p+b^p+c^p=0\)，三个坐标非零且两两互素。下文在 \(K\) 和其扩张的理想上用 \((\,\cdot\,)_{p'}\) 表示去掉 \(p\) 上的全部素因子。

记 \(F(T)=T^p-(T+1)^p+1\)，\(\Omega(T)=T^2+T+1\)，并置
\[
 R_0(T)=-\frac{F(T)}{pT(T+1)\Omega(T)^\epsilon},
 \qquad
 \epsilon=\begin{cases}
 2,&p\equiv1\pmod6,\\
 1,&p\equiv5\pmod6 .
 \end{cases}
\]
由[对称分解](SECOND_CASE_ZERO_FIBER_CLASS_TRANSFER.md#2-对称分解使余项次数降至约六分之一)，\(R_0\) 是首一整系数多项式，次数 \(6\lfloor(p-3)/6\rfloor\)。每个根 \(\theta\) 对应
\[
 (\alpha,\beta,\gamma)=(-1-\theta,\theta,1),
 \qquad \alpha+\beta+\gamma=\alpha^p+\beta^p+\gamma^p=0 .
\]
三个常数都是代数整数单位：\(R_0(0)=R_0(-1)=1\)，二次型根和它的一次平移也都是单位。三个坐标的任一有序商都不在 \(K\)：低次数部分由[纤维的三次子域](SECOND_CASE_ZERO_FIBER_ORIENTED_RESOLVENTS.md)得出，二次型部分由 \(\mathbb Q(\sqrt{-3})\not\subset K\) 得出。这里的根是非尖点的 Cauchy–Mirimanoff 根，背景见 [Tzermias，第 1 节](https://doi.org/10.4153/CMB-2007-030-7)。

以下可取 \(R=\Omega\)、\(R=R_0\)，或从它们的根中取有理 Galois 稳定、且对三坐标置换封闭的根集 \(\mathcal S\)，取 \(R(T)=\prod_{\theta\in\mathcal S}(T-\theta)\)。例如可以取 \(J_p\) 的一个有理不可约因子对应的全部六元纤维。\(R_0=1\) 时用空乘积。令 \(E/K\) 分裂这些多项式。对 \(\theta\in\mathcal S\)，设
\[
 A=a/\alpha,\qquad B=b/\beta,\qquad C=c/\gamma=c .
\]
下列三个元素的理想相同，因为它们两两只差单位：
\[
 A^p-C^p,\qquad B^p-C^p,\qquad A^p-B^p.
 \tag{1}
\]
例如 \(\alpha^p(A^p-C^p)=-\beta^p(B^p-C^p)\)，且 \(A^p-B^p=-\gamma^p(A^p-C^p)/\beta^p\)。它们都非零，否则相应的代数坐标比就是一个有理数乘 \(p\) 次单位根。

在 (1) 的任一 \(p'\) 支撑素理想 \(\mathfrak Q\) 上，\(A,B,C\) 都为单位。若其中一项非单位，(1) 迫使三个都非单位，与整数坐标的本原性矛盾。由于 \(\ell\ne p\)，存在唯一的相位 \((i,j)\in\mathbb F_p^2\) 使 \(A/C\equiv\zeta_p^i\)、\(B/C\equiv\zeta_p^j\bmod\mathfrak Q\)，且
\[
 e_{\theta,\mathfrak Q}
 =v_{\mathfrak Q}(A^p-C^p)
 =v_{\mathfrak Q}(A-\zeta_p^i C)
 =v_{\mathfrak Q}(B-\zeta_p^j C)
 =v_{\mathfrak Q}(A-\zeta_p^{i-j}B).
 \tag{2}
\]
每个等式来自唯一消失的圆分因子。定义 \(\mathfrak I^\theta_{i,j}\) 为取此相位且保留重数 \(e_{\theta,\mathfrak Q}\) 的整理想。

## 2. 每个相位的理想在 \(K\) 上精确给出

令
\[
 L_{i,j}=a\zeta_p^{-i}+b\zeta_p^{-j}+c,\qquad
 R^{\rm h}(U,V)=V^{\deg R}R(U/V).
\]
\(L_{i,j}\ne0\)，否则 \(s=b\zeta_p^{-j}/c\) 是位于 \(K\) 的非尖点根。定义 \(\mathfrak U_{i,j}(R)\) 为 \((L_{i,j})\) 与 \((R^{\rm h}(b\zeta_p^{-j},c))\) 的理想最大公因子中避开 \(pabc\) 的部分。则
\[
 \boxed{\quad
 \mathfrak U_{i,j}(R)\mathcal O_E=\prod_{\theta\in\mathcal S}\mathfrak I^\theta_{i,j}.
 \quad}
 \tag{3}
\]
证明。在 \(\mathfrak Q\nmid pabc\) 处，若 \(L_{i,j}\) 消失，\(D=b\zeta_p^{-j}+c\) 是单位，且 \(\prod_h(a\zeta_p^{-i}+\zeta_p^h D)=-c^pF(s)\) 中只有 \(h=0\) 项消失。因此 \(v_{\mathfrak Q}(L_{i,j})=v_{\mathfrak Q}(F(s))\)。这里 \(s,s+1\) 都是单位。对每个模 \(\mathfrak Q\) 与 \(s\) 重合的 \(\theta\)，\(L_{i,j}\equiv0\) 给出另一相位 \(A/C\equiv\zeta_p^i\)，而 \(v_{\mathfrak Q}(s-\theta)=e_{\theta,\mathfrak Q}\)。反过来，有此相位就有 \(L_{i,j}\equiv0\)。所有选中根的重数和等于 \(v_{\mathfrak Q}(R(s))\)，不超过 \(v_{\mathfrak Q}(L_{i,j})\)。这用的是分裂域中的乘积，根在剩余域碰撞时仍逐个计重。由整式齐次化和赋值的分歧指数公式得到 (3)。

令 \(I_a(j)^p=(b+\zeta_p^j c)_{p'}\)，\(I_b(i)^p=(a+\zeta_p^i c)_{p'}\)，\(I_c(k)^p=(a+\zeta_p^k b)_{p'}\)。三组圆分因式分解给出这些根理想，各组内部在相应坐标支撑上互素。若 \(\mathfrak q\mid a\)、\(v_{\mathfrak q}(a)=e>0\)，则 \(L_{i,j}=\zeta_p^{-i}a+\zeta_p^{-j}(b+\zeta_p^j c)\)。第二项若消失，赋值是 \(pe>e\)，所以 \(L_{i,j}\) 在这个位置恰有重数 \(e\)。若第二项是单位，\(L_{i,j}\) 也是单位。另两坐标同理。将此和 (3) 合并，得到没有固定例外素类损失的等式
\[
 (L_{i,j})_{p'}=I_a(j) I_b(i) I_c(i-j)\,
                   \mathfrak U_{i,j}(\Omega)^\epsilon\mathfrak U_{i,j}(R_0).
 \tag{4}
\]
三条轴 \((k,0),(0,k),(-k,-k)\) 正对应三种反射的线性式 \(a+\zeta_p^k(b+c), b+\zeta_p^k(a+c), c+\zeta_p^k(a+b)\)，差一个单位根。去除原变量的支撑后即为原转移中的真实余项。任一分量 \(R\) 也保留这些轴位置上的实际重数。

## 3. 六个方向上的显式主理想

记
\[
 Q_R(U)=\prod_{\{\theta,-1-\theta\}\subset\mathcal S}
                  (U+\theta(\theta+1)).
\]
该乘积每个换位对只取一次，且 \(Q_R\) 为首一整系数多项式。换位没有固定点，因为 \(-1/2\) 不是根。将 \(Q_R\) 也齐次化。对每个 \(s\in\mathbb F_p\)，下表某行表示取相应直线上的全部 \(\mathfrak U_{i,j}(R)\) 相乘，等于右列元素的 \(p'\) 主理想。

| 相位条件 | 生成元 |
| --- | --- |
| \(i=s\) | \(R^{\rm h}(a,\zeta_p^s c)\) |
| \(j=s\) | \(R^{\rm h}(b,\zeta_p^s c)\) |
| \(i-j=s\) | \(R^{\rm h}(a,\zeta_p^s b)\) |
| \(i+j=s\) | \(Q_R^{\rm h}(ab,\zeta_p^s c^2)\) |
| \(i-2j=s\) | \(Q_R^{\rm h}(ac,\zeta_p^s b^2)\) |
| \(j-2i=s\) | \(Q_R^{\rm h}(bc,\zeta_p^s a^2)\) |

前三行按 (2) 对 \(\theta\) 逐个相乘。以第一行为例，固定 \(i=s\) 时乘遍 \(j\) 得 \((A-\zeta_p^s C)_{p'}\)。乘遍 \(\theta\) 后用 \(\alpha\) 遍历与 \(\theta\) 相同的根集。分母只是单位。

对第四行，令 \(\theta'\) 为交换 \(\alpha,\beta\) 后的根，即 \(-1-\theta\)。令 \(A'=a/\beta,\ B'=b/\alpha\)。确切分解为
\[
 (AB)^p-C^{2p}=-(A^p-C^p)((A')^p-C^p), \qquad AB=A'B'.
 \tag{5}
\]
它来自 \(b^p=-a^p-c^p\) 和 \(\alpha^p+\beta^p=-1\)。在 \(p'\) 支撑上三坐标为单位，唯一消失的因子 \(AB-\zeta_p^s C^2\) 对应 \(i+j=s\)。因而它的理想等于 \(\theta\) 和 \(\theta'\) 各自沿该直线的理想乘积，即使同一素理想同时出现在两者中，赋值也是 (5) 的两个加数之和。乘遍根集，左边成为 \((Q_R^{\rm h}(ab,\zeta_p^s c^2))_{p'}^2\)，右边成为整条直线乘积的平方。理想群无挠，故可在 \(E\) 去平方，再由理想延拓的单射得到 \(K\) 中的等式。换用 \(a,b\) 为归一化支点导出最后两行。

这些主理想关系对每个 \(R\) 单独成立。在普通类群或任意普通 Artin 层中，沿直线带实际重数求和为零。整个表的积同样可以直接求出。令
\[
 R^{[p]}(U)=\operatorname{Res}_T(R(T),U-T^p)=\prod_{\theta\in\mathcal S}(U-\theta^p).
\]
由 (1)–(3) 得 \(\prod_{i,j}\mathfrak U_{i,j}(R)=(R^{[p],{\rm h}}(b^p,c^p))_{p'}\)。

## 4. 好素数只能落在一个相位方向

所有非尖点根 \(\theta\)（含两个二次型根）的 \(\theta^p\) 互异。若 \(\theta_2^p=\theta_1^p\)，则 \(\theta_2=\zeta_p^j\theta_1\)，\(-1-\theta_2=\zeta_p^i(-1-\theta_1)\)。若 \(i=j\) 便只能得到同一根；否则两线性式给出 \(\theta_1\in K\)，矛盾。因此
\[
 D_p=\operatorname{disc}\big((\Omega R_0)^{[p]}\big)\ne 0.
\]
对 \(\ell\nmid pD_p\)，若 \(\ell\) 处某 \(\mathfrak q\) 属于表的支撑，\(b^p/c^p\) 模 \(\ell\) 选中唯一的 \(\theta^p\) 剩余根。Frobenius 固定该剩余值，并置换全部 \(\theta\)；由于幂值互异，同样固定选中的 \(\theta\) 剩余根。故 \(\theta\) 在 \(\mathbb F_\ell\)。若至少一个相位非零，由 \(\zeta_p^j=(b/c)/\theta\) 或 \(\zeta_p^i=(a/c)/(-1-\theta)\) 可知 \(\ell\equiv1\bmod p\)。

此时从 \(K\) 的一个素理想换到它的圆分共轭只会对相位作共同非零数乘。因此，一个好有理素数参与的非零相位都在 \(\mathbb P^1(\mathbb F_p)\) 的同一个方向上，且只属于一个 \(R\) 分量。每颗上方素理想的重数就是相应有理齐次式 \(R^{[p],{\rm h}}(b^p,c^p)\) 的 \(\ell\) 赋值。坏素处仍适用 (3)–(5)，只是可以参与多个方向。例如 \(p=11\) 时 \(67\) 整除幂值判别式，有多个互异简单根在模 \(67\) 下给出同一 \(11\) 次幂。

## 5. 沿直线求和对原类群坐标的约束

设 \(A_t\) 为 \(\mathrm{Cl}(K)\{p\}\) 的第 \(t\) 个 Teichmüller 分量，\(t\ne0\)。固定一个 \(R\)，写 \(C(i,j)=e_t[\mathfrak U_{i,j}(R)]\)。圆分协变给出 \(C(ui,uj)=\omega(u)^t C(i,j)\)。记三条轴的值为 \(U=C(1,0),V=C(0,1),W=C(1,1)\)，在每个方向 \(L\) 上以 \(S_L\) 表示 \(L(i,j)=1\) 上剔去三轴后的和。第 3 节给出
\[
 \begin{aligned}
 U+W&=-S_i, & V+W&=-S_j,\\
 U+(-1)^tV&=-S_{i-j}, &
 U+V+\omega(2)^{-t}W&=-S_{i+j}.
 \end{aligned}                                                    \tag{6}
\]
故在偶权重，\(2W=S_{i-j}-S_i-S_j\)，进而确定两个侧轴。在奇权重，\((\omega(2)^{-t}-2)W=S_i+S_j-S_{i+j}\)。当 \(2^{t+1}\ne1\bmod p\) 时这同样确定三轴。若 \(2^{t+1}=1\bmod p\)，该系数的精确 \(p\) 赋值为 \(v_p(2^{p-1}-1)\)，由 \(X^{p-1}-1\) 在 \(\omega(2)^{-t}\) 处的单位导数得出。即使斜线和已知，仍要保留相应的有限挠方向。

式 (6) 的右侧使用实际的非轴支撑，可以在两个 \(R\) 分量上分别检验。单独把所有直线和为零当成抽象类群等式，无法消去原根理想类。确切地说，取任意 \(u_a,u_b,u_c\in A_t[p]\)，令 \(g_D(h)=\omega(h)^t u_D\)（\(h\ne0\)）且 \(g_D(0)=0\)。形式表
\[
 C(i,j)=-g_a(j)-g_b(i)-g_c(i-j)
\]
符合 (4) 投影的形状，并且在 \(\mathbb F_p^2\) 的任意仿射直线上求和都为零：三个下标各自或为常数，给 \(p g_D(h)=0\)，或遍历全域，给 \(\sum_h g_D(h)=0\)。把该形式表放在一个多项式分量、其余分量置零，仍满足所有这些线性关系。这只说明需要使用分量的实际算术支撑、斜线和或其他整体约束。它不声称这些抽象赋值来自任何整数解。

完整二维表也给出一个可检测原奇类的非轴位置。令 \(D(i,j)\) 为二次型和低次数分量在 (4) 中的合计类，令 \(u_a,u_b,u_c\) 为三个 \(I_D(1)\) 的第 \(t\) 权重。零下标根理想为主，且非零下标给 \(\omega(h)^t u_D\)。令 \(P=D(1,0)\)、\(Q=D(0,1)\)，则
\[
 D(s,1)-Q-\omega(s)^tP
     =\bigl((-1)^t+\omega(s)^t-\omega(s-1)^t\bigr)u_c,             \tag{7}
\]
其中 \(\omega(0)^t=0\)。对偶权重取 \(s=1\)，系数为 2。对每个奇权重 \(3\le t\le p-2\)，存在 \(2\le s\le t-1\) 使系数为单位：模 \(p\) 的多项式 \(X^t-(X-1)^t-1\) 次数为 \(t-1\)，已有根 \(0,1\)，因而不可能在 \(2,\ldots,t-1\) 上也全为零。故两个已知侧轴和这一个明确的非轴位置便确定三个原奇类。特别地，若 \(2^{t-1}\not\equiv1\bmod p\)，可直接用 \((i,j)=(2,1)\)。此处不要求 (6) 中的 \(2^{t+1}\not\equiv1\)。

因此偶类的缺口可写成 (6) 的实际非轴加权和能否被全局比较控制；要确定原奇类，(7) 补出了两侧轴以外的具体检测位置。还须证明这些指定位置或相应比较量的普通 Artin 值消失。一般严格下降和第一情形仍未闭合。

[中点相位的素数重数与奇射线类](SECOND_CASE_MIDPOINT_PHASE_RAY.md)进一步给出三个中点方向的真实范数重数，并将 (7) 提升到有显式惯性修正的有限射线商。

## 6. 重数复算

对 \(p=5,7,11,13,17,19,23\)，取 \(\ell=2pv+1\) 为素数、\(1\le v\le250\)，保留具有非尖点简单根且所取两个多项式的所有线性根均简单的 276 处。在 \(\mathbb Z/\ell^7\) 中用 Hensel 提升 \(\zeta_p,\theta\)，置 \(c=1,\ b=\zeta_p^j\theta+\ell^e\)，再提升 \(a\) 使 \(a^p+b^p+1=0\bmod\ell^7\)。在 7312 个局部配置中，独立核对了 1202976 项六种直线乘积的截断赋值、1540336 项 \(L_{i,j}\) 的截断赋值及每个分量的总重数。2692 个配置所在的 \(\ell\) 有幂值碰撞。另在 \(5\le p<310\) 的素指数上核对了 8394 组非平凡权重的 (7)。

例如 \(p=11\) 时 \(D_{11}=3\cdot31^3\cdot67^{24}\cdot197^6\)。在模 \(67^7\) 取 \(\zeta_{11}=114457309347\)、\(a=5181509540552\)、\(b=4002129373665\)、\(c=1\)。幂值 \(b^{11}\bmod67\) 选中四个根，按 \(\theta\bmod67=37,6,10,19\) 顺序，所选相位为 \((5,5),(3,2),(8,6),(4,7)\)，重数分别为 \(1,4,1,1\)。第一项来自二次型，后三项来自 \(R_0\)。这是 (3) 与 (5) 在幂值重合处仍保留各项重数的有限核验。
