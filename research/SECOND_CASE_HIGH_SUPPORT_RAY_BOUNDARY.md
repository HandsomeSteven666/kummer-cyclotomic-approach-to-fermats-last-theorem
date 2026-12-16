# 真实高支撑的射线边界与任意阶 Artin 公式

这是从全局商方程取得的聚合约束，不是对新余因子再加一道逐素筛。用三个整数线性幂的实际高支撑作射线模数，三组根理想的奇类分别落在同一个可计算的边界核中。若边界在目标方向单射，就能消去该方向的全部高阶普通 Artin 值。尚未证明真实高支撑总能提供足够检测。

## 1. 模数与可见的全局根式

设 \(p\ge5\)、\(K=\mathbb Q(\zeta_p)\)，\(x^p+y^p=z^p,\ p\mid z\) 为假想本原整数解。记
\[
 x-z=c^p,\quad y-z=d^p,\quad p(x+y)=u^p,\quad z=p^rab,\quad
 r=v_p(z)\ge2,\quad p\nmid ab .
\]
采用此前的规范化因子 \(\beta_i=(x+\zeta_p^i y)/(1-\zeta_p^i)\)、\(\alpha_{D,i}=(D-\zeta_p^i z)/(D-z)\)（\(D=x,y\)），并用整数分解与[三组不分歧根式](SECOND_CASE_COFACTOR_SPECTRA.md)得到各因子的分式理想为 \(p\) 次方。\(p\) 外的三类高素数分别整除 \(a,c,d\)，两两不交：否则相应的两条线性形式同时为零，再用原方程和本原性即矛盾。例如 \(c,d\) 同时为零会给 \(x=y=z\) 且 \(2z^p=z^p\)；若 \(a,c\) 同时为零，则 \(x=z=-y\) 并迫使 \(z=0\)。写 \(\mathfrak m\) 为全部这些有理素数上方的素理想之积，不含 \(p\)。

将 \(\alpha\) 换成同类的整数分子，在这批素处不能漏掉分母：在高 \(x\) 或高 \(y\) 处，其中一个原归一化分母为零。为使用射线群，定义真正的单位于 \(\mathfrak m\) 的乘积
\[
 W_i=\beta_i(x-\zeta_p^i z)(y-\zeta_p^i z),\qquad
 R_i=W_i/W_{-i},\qquad (R_i)=C_i^p .
\]
在高 \(z\) 处 \(x=-y,z=0\)，在高 \(x\) 处 \(x=0,y=z\)，在高 \(y\) 处 \(y=0,x=z\)，均为剩余等式。直接代入得到
\[
 \begin{array}{c|ccc}
  & a\text{ 上方} & d\text{ 上方} & c\text{ 上方}\\ \hline
 W_i \bmod \mathfrak q & x^2y & -\zeta_p^{2i} y z^2 & -\zeta_p^i x^2z\\
 R_i \bmod\mathfrak q & 1 & \zeta_p^{4i} & \zeta_p^{2i}.
 \end{array}
\]
这里 \(1-\zeta_p^i\) 在所有 \(\mathfrak m\) 素处为单位。故 \(C_i\) 与 \(\mathfrak m\) 互素，且 \(R_i\) 在每个高素数的全体上方素处的剩余，作为 Galois 模元素，属权重 \(1\)（它是在该块上对角嵌入的全局单位根）。这个判断不要求高素数完全分裂。

实际上三个单独的共轭商也可以使用同一个模数。记 \(b_{0,i}=\beta_i,\ b_{x,i}=x-\zeta_p^iz,\ b_{y,i}=y-\zeta_p^iz\)，并记 \(\xi=\zeta_p^i\bmod\mathfrak q\)。三个 \(b_{D,i}/b_{D,-i}\) 的剩余分别为
\[
 \begin{array}{c|ccc}
 & a\text{ 上方}&d\text{ 上方}&c\text{ 上方}\\\hline
 b_{0,i}/b_{0,-i}&1&-\xi&-\xi^{-1}\\
 b_{x,i}/b_{x,-i}&1&\xi^2&-\xi\\
 b_{y,i}/b_{y,-i}&1&-\xi&\xi^2
 \end{array}
\]
每个负号在取 \(p\) 主部分时被消去，每个余下的单位根都是权重 1。这比仅有乘积关系强，也不要求 \(\xi\) 在每一个剩余域中是 \(p\) 次幂。

## 2. 驯射线边界精确检测 \(p\) 阶普通类

写 \(A=\mathrm{Cl}(K)\{p\}\)、\(B=\mathrm{Cl}_{\mathfrak m}(K)\{p\}\)，取奇 Teichmüller 权重 \(3\le j\le p-2\)。由[有限射线正合列](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=159)，
\[
 0\longrightarrow D_j\longrightarrow B_j\longrightarrow A_j\longrightarrow0,\qquad
 D_j=e_j\Big(\prod_{\mathfrak q\mid\mathfrak m} k_{\mathfrak q}^{\times}\Big)\{p\}.
\]
因为每个圆分域全局单位与其共轭之比为单位根，奇单位的 \(p\) 部分只在权重 1，故此处没有额外全局单位商。对有理素数 \(\ell\) 的整个剩余块，设 \(f=\operatorname{ord}_p(\ell)\)；其 \(j\) 分量可非零仅当 \(f\mid j-1\)。事实上对分解群生成元 \(\sigma_\ell\) 的作用是剩余 Frobenius，即升 \(\ell\) 次幂；在 \(p\)-主部分上这个作用的阶整除 \(f\)，故它等于 Teichmüller 提升 \(\omega(\ell)\)，不是任意的整数升幂近似。作分解群诱导即得到上述条件；满足时此块给一个循环直和项，其阶为 \(p^{v_p(\ell^f-1)}\)。

定义边界
\[
 \delta_{\mathfrak m,j}: A_j[p]\longrightarrow D_j/pD_j,\qquad
 \delta(a)=p\widetilde a\bmod pD_j .
\]
改换提升只改变 \(pD_j\)，且其核恰为 \(B_j[p]\) 在 \(A_j\) 的像。若 \(J^p=(\gamma)\) 且 \(J\) 与模数互素，\(\delta([J]_j)\) 就是 \(\gamma\) 在高素处的剩余 \(p\) 次方类的 \(j\) 投影（取“单位剩余映到其主理想射线类”的符号约定）。这给出有限可验证的检测方式，**无需把 \(A_j[p]\) 嵌入 \(A_j/pA_j\)**。

由第 1 节各组的精确剩余，每一个共轭商的根理想奇投影都在 \(B_j[p]\)，于是
\[
 \boxed{\delta_{\mathfrak m,j}(e_j[I_i])
 =\delta_{\mathfrak m,j}(e_j[\mathfrak a_{x,i}])
 =\delta_{\mathfrak m,j}(e_j[\mathfrak a_{y,i}])=0.}\tag{1}
\]
其中 \(I_i^p=(\beta_i)\)、\(\mathfrak a_{D,i}^p=(D-\zeta_p^iz)\)，用奇投影消去反共轭造成的可逆因子 2。若 \(\delta_{\mathfrak m,j}\) 在 \(A_j[p]\) 上单射，三个类的第 \(j\) 个分量都为零，包括任何落在 \(pA_j\) 的部分。

可以只用 \(\mathfrak m\) 的任意 Galois 稳定子模数；三个共轭商仍分别满足 (1)。边界的秩至多为满足 \(\operatorname{ord}_p(\ell)\mid j-1\) 的所选有理素数个数，由上述剩余块分解得到。若某个真实高素数检测到一个给定的非零 \(p\) 阶类，这条类就不能是相应根理想的投影。对所有 \(j\) 的单射仍没有统一取得，尤其不能用外加的 Chebotarev 素数替代来自反例的真实高支撑。

## 3. 用辅助处分歧的提升读出普通高阶坐标

设 \(\chi:A_j\to\mathbb Z/p^s\) 为任一普通不分歧坐标。问是否存在 \(\widehat\chi:B_j\to\mathbb Z/p^{s+1}\)，满足 \(\widehat\chi\bmod p^s=\chi\)（右侧沿 \(B_j\to A_j\) 拉回）。若存在，令 \(\eta:D_j\to\mathbb F_p\) 为 \(\widehat\chi|_{D_j}/p^s\)，则对任意被 \(p\) 消去的普通类 \(a\) 有
\[
 \chi(a) = p^{s-1}\eta(\delta_{\mathfrak m,j}(a))
 \quad\text{于 } \mathbb Z/p^s .
\]
由 \(p\widehat\chi(\widetilde a)=\widehat\chi(p\widetilde a)\) 直接得到。特别是式 (1) 使每个这样提升的 **普通** 坐标在三组根理想上分别消失。即使普通类域内不存在下一阶，也允许这一阶只在真实高素处驯分歧，避免把普通字符存在性直接等同于不分歧长塔的存在性。

不过不是每个坐标都有这种提升。将 \(A_j\) 分为各阶 \(p^{s_k}\) 的循环因子，选生成元 \(a_k\)、射线提升 \(b_k\)，记 \(d_k=p^{s_k}b_k\in D_j\)。固定 \(\eta:D_j\to\mathbb F_p\)，存在所需提升当且仅当对每个 \(k\) 有一个 \(t_k\in\mathbb Z/p^{s+1}\) 满足
\[
 t_k\bmod p^s=\chi(a_k),\qquad p^{s_k}t_k=p^s\eta(d_k).
\]
必要性是代入；充分性是 \(B_j\) 由 \(D_j\) 和这些 \(b_k\) 生成，除 \(D_j\) 自身关系外，只有上述循环关系：商到 \(A_j\) 后，每个指数必须独立被 \(p^{s_k}\) 整除。特别当 \(A_j\) 恰为阶 \(p^s\) 的循环群且 \(\chi\) 忠实，提升存在等价于边界在 \(A_j[p]\) 非零。这说明该接口能看到最高一位，但不能把“有驯惯性”当成“所有普通字符都可提升”。

## 4. 镜像偶类群给出精确的联合检测条件

令 \(k=1-j\bmod p-1\)，即 \(k\) 是对应的非平凡偶权重。用模 \(\lambda^{j+1}\) 的首层野射线边界 \(\delta_{\lambda,j}\)，定义 \(V_j=\ker\delta_{\lambda,j}\)；它是[持续射线挠群](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md)在 \(A_j[p]\) 中的像。该手稿已证明不分歧根式的根理想映射 \(\partial:\mathcal R_j\longrightarrow V_j\) 为同构。简言之，奇 \(j\ne1\) 的全局单位模 \(p\) 类为零，故 \(p\) 阶普通类有唯一的本权重伪单位类；野边界为零恰是其 \(p\) 处可开根，亦即处处不分歧。三组根式本来都不分歧，因此式 (1) 中的类不仅在驯边界核，也在 \(V_j\) 中。

对 \(a\in V_j\) 取其不分歧根式 \(v=\partial^{-1}(a)\)。可先选与 \(\mathfrak m\) 互素的根理想代表，从而在该处使用单位剩余；改换代表只乘以局部 \(p\) 次方，不改变剩余符号。于是
\[
  \delta_{\mathfrak m,j}(a)=0
 \quad\Longleftrightarrow\quad
 \operatorname{Art}_{\mathfrak q}(v)=0\quad(\mathfrak q\mid\mathfrak m).
\]
这里用 \(D_j/pD_j\) 的全部剩余坐标，未把 \(\mathfrak q\) 的相对范数误当作某个选定上方素理想。Kummer 对偶把 \(\mathcal R_j\) 与 \(A_k/pA_k\) 完美配对。令 \(V_{\mathfrak m,k}\) 为所有 \(\mathfrak q\mid\mathfrak m\) 的类在 \(A_k/pA_k\) 的投影张成，则
\[
 \dim_{\mathbb F_p}\ker(\delta_{\mathfrak m,j}|_{V_j})
   =\dim_{\mathbb F_p}(A_k/pA_k)-\dim_{\mathbb F_p} V_{\mathfrak m,k}.
\]
也就是说，**在镜像偶类群的模 \(p\) 商中生成**，足以排除原奇类群中全部持续 \(p\) 阶候选，包括不可被任何原奇类群模 \(p\) 字符检测的类。由于每个高有理素数的共轭轨道在一个权重上只贡献一维，且 \(f\nmid k\) 时投影自动为零，此公式给出所需的精确有效秩，而非仅仅计算高支撑大小。这一转移也说明，若 \(A_k=0\)，原奇类早已由野边界消去，不能将它算作驯边界的新覆盖。

## 5. 有限控制与下一步

一个实际射线控制复用[指数 67 的 Jacobi 和证书](IRREGULAR_RAY_TORSION_AND_FINITE_STABILIZATION.md)。沿用其中反共轭分式理想 \(C\) 及 \(C^{67}=(\Gamma)\)，\([C]_9\ne0\) 且 \(\#A_9=67\)。取高素数的**对照模数** \(269O_K\)（不声称它来自任何费马状态）。在 \((269,\zeta_{67}-16)\) 处，将证书的 Jacobi 多项式及整数反共轭算子直接代入，得到 \(\Gamma\equiv67\bmod269\)，\(67^4\equiv62=16^{65}\not\equiv1\bmod269\)。证书中的算子模 \(67^2\) 已是权重 9 的投影乘 22，所以 \([\Gamma]\) 的剩余 \(67\) 次方类也在权重 9。于是该实际驯边界非零，且在阶 67 的普通分量上单射。此例只是对“边界可能检测非零类”的实域核验，不是合格高素数存在性的证明。

驯边界也能检测一个**野边界已为零**的真实类。复用[双二次对照](CIRCULAR_UNIT_BLINDNESS_AND_FACTOR_ORTHOGONALITY.md)第 5 节中 \(L_0=\mathbb Q(\sqrt{-643})\) 的阶三非主反共轭理想 \(C\)，其立方生成元为 \(\Gamma=(27+\sqrt{-643})/(27-\sqrt{-643})\)。该稿已核定 \(C\) 的普通类来自持续射线挠群。取模数 \(31O_{L_0}\)，在 \(\sqrt{-643}\equiv15\bmod31\) 的素处有 \(\Gamma=19\)、\(19^{10}=25\ne1\)；在共轭素处取逆。该虚二次域的单位没有 3 主部分，因此此剩余给出非零反共轭驯边界，确实消去野边界未排除的方向。这个对照不在素数圆分底域，不声称给出 Vandiver 反例或实际费马输入。

下一步不是寻找任意能检测的素数，而是证明真实高整数因子的素数检测到候选根理想的持续非零类，或直接证明在三组生成的子空间上边界具有足够秩。即使消去全部奇类，也还须处理偶根式及严格下降。一般第一情形和全指数第二情形仍未闭合。
