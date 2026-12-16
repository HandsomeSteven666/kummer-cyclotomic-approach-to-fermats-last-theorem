# 第二情形截线块的逐分量范数关系

[完整截线的全部分支类](SECOND_CASE_ALL_SECANT_BRANCH_CLASSES.md)表明，同一块的线性分支全乘积只重现原根理想轨道的零和。这里在截线根代数的**每个域分量**中得到一个不同的主理想等式。它把 \(z,y\) 两块的对应分支合并，剩余理想由次数 \((p-3)/2\) 的多项式分配。所有重数在一个只依赖 \(p\) 的有限例外集外精确保持。

## 1. 反射使两个分支进入同一等式

设 \(p\ge5\)，\(K=\mathbb Q(\zeta_p)\)，\(\lambda=1-\zeta_p\)。假设有本原整数解 \(x^p+y^p=z^p,\ p\mid z\)。记
\[
 B=y-z=d^p,\qquad v=x/B,\qquad t=z/B,\qquad t^\dagger=-y/B=-1-t,\qquad
 w=t(t+1)=yz/B^2 .
\]
由整数分解，\(x/d\) 是整数且与 \(d\) 互素，\(p\nmid d\)。\(t,t^\dagger\) 分别是[共同截线](SECOND_CASE_COMMON_SECANT_IDEAL_TRANSFER.md#1-三块对应同一条截线)的 \(z,y\) 参数。两者共用同一个规范化坐标 \(v\)。

置 \(H(T)=T^p-(T+1)^p\)。反射 \(T\mapsto-1-T\) 固定 \(H\)，而 \((H(T)+1)/p\) 是整系数多项式。整系数反射不变式是 \(T(T+1)\) 的整系数多项式：最高非零次数必为偶数，逐项减去相应次数的 \(T(T+1)\) 幂即可。因此存在唯一的
\[
 P_p(W)\in\mathbb Z[W],\qquad H(T)=-1+pP_p(T(T+1)).
\]
记 \(h=(p-1)/2\)。\(P_p\) 的次数为 \(h\)，首系数为 \(-1\)，且 \(P_p(0)=0,\ P_p'(0)=-1\)。最后一个等式来自在 \(T=0\) 求导。

固定 \(\xi=\zeta_p^i\ne1\)，令 \(L/K\) 为 \(g_\xi\) 的任一个不可约因子给出的根域，\(\theta\in O_L\) 为该因子的根。置
\[
 a=\theta(\theta+1),\qquad R_\theta(W)=\frac{P_p(W)-P_p(a)}{W-a},\qquad
 H_\theta(U,V)=V^{h-1}R_\theta(U/V).
\]
\(R_\theta\in O_L[W]\) 的次数为 \(h-1\)，首系数为 \(-1\)；\(H_\theta\) 是其齐次化。原费马式给 \(v^p=H(t)\)，而截线根给 \((\theta-\xi)^p=H(\theta)\)。故乘遍 \(j\) 有
\[
 \prod_{j\in\mathbb F_p}(\zeta_p^j v-(\theta-\xi))
   =H(t)-H(\theta)
   =p(w-a)R_\theta(w)
   =-p(t-\theta)(t^\dagger-\theta)R_\theta(w).
\]
为消去分母，定义以下整元：
\[
 A_{\theta,j}=\frac{\zeta_p^j x-B(\theta-\xi)}{d},\qquad
 Z_\theta=z-B\theta,\quad Y_\theta=-y-B\theta,\quad
 R_\theta^*=H_\theta(yz,B^2).
\]
分母 \(d\) 精确消去 \(B=d^p\) 在整组乘积中的多余一份。得到
\[
               \boxed{\prod_{j\in\mathbb F_p} A_{\theta,j}
                             =-p\,Z_\theta Y_\theta R_\theta^*.}             \tag{1}
\]
在原整数坐标 \(y,z\) 中，\(R_\theta^*\) 的齐次次数是 \(p-3\)。\(A_{\theta,j}\) 在 \(K\) 的 \(p\) 上素处的延拓赋值恰为 \(1\)（归一化 \(v_\lambda(\lambda)=1\)）。事实上，\(\theta/(1-\xi)\) 在剩余域中的像 \(u\) 满足 \(u^{p-1}=2\)，故 \(u\notin\mathbb F_p\)。这来自[截线的局部缩放](SECOND_CASE_Z_SUPPORT_SECANT_FIELD.md#2-截线分裂域的结构)。\(v\equiv-1\bmod p^r\)、\(r=v_p(z)\ge2\)，所以
\[
                  A_{\theta,j}/\lambda\equiv j-i(u+1)\pmod{\lambda}.
\]
这里 \(d^{p-1}\) 约化为 \(1\)。该式非零，因而 (1) 的各个因子都非零。\(R_\theta(0)\equiv R_\theta(a)\equiv-1\bmod\lambda\)，故 \(R_\theta^*\) 在 \(p\) 上为单位。

## 2. 在固定有限例外外精确分割每个主理想

取只依赖 \(p\) 的有理素数集 \(\Sigma_p\)，包含 \(p\)、各 \(g_\xi\) 判别式的范数素因子和[旧变量交叠常数](SECOND_CASE_SIDE_SUPPORT_CANONICAL_LIFT.md#3-公共因子受固定整数控制) \(D_p\) 的素因子。对各个 \(i\) 和域分量再加入以下元的绝对范数素因子：
\[
 \theta,\ \theta+1,\ \theta-\xi,\ 2\theta+1,\ R_\theta(0),\ R_\theta(a).
\]
这些元都非零。除 \(\theta\) 外均由上一节的约化可见是 \(p\) 单位。下标 \(\Sigma'\) 表示保留 \(\Sigma_p\) 外的理想部分。

先核对旧变量上的素处。在 \(\ell\notin\Sigma_p\)、\(\ell\mid x\) 时，若 \(\ell\mid d\)，则 \(x/d\) 是单位且 \(A_{\theta,j}=\zeta_p^j(x/d)-d^{p-1}(\theta-\xi)\) 是单位。若 \(\ell\nmid d\)，第二项是单位，第一项有正赋值，结论相同。若 \(\ell\mid y\) 或 \(\ell\mid z\)，则 \(B\) 是单位，\(yz/B^2\equiv0\)，而 \(t,t^\dagger\) 的剩余分别是 \(0,-1\) 或 \(-1,0\)。于是 \(Z_\theta,Y_\theta,R_\theta^*\) 都是单位，由 (1) 得各 \(A_{\theta,j}\) 亦为单位。因而 \(\Sigma_p\) 外的分支分割不需要去掉任何依赖三元组的额外素数。

其余素处 \(x,y,z,B,d\) 均为单位。如果某个 \(A_{\theta,j}\) 消失，因 \(\zeta_p\) 的剩余阶为 \(p\)，该 \(j\) 唯一。同时 \(Z_\theta,Y_\theta\) 不会在同一素处消失，因为其和是 \(-B(2\theta+1)\)。其中任一个消失时都有 \(w\equiv a\)，而 \(R_\theta(a)\) 是单位，故 \(R_\theta^*\) 不消失。由 (1)，三类理想因子各自以完整重数分配给唯一的下标 \(j\)。记分配后的理想为 \(\mathcal Z_{\theta,j},\mathcal Y_{\theta,j},\mathcal R_{\theta,j}\)，则
\[
 (A_{\theta,j})_{\Sigma'}=\mathcal Z_{\theta,j}\mathcal Y_{\theta,j}\mathcal R_{\theta,j}.
                                                                        \tag{2}
\]
这给出**每个域分量、每个线下标**的主理想等式。余项也可按 \(R_\theta\) 的不可约因子继续区分。这里的分配使用实际素理想，不以等分重数代替分支识别。

## 3. 两块的类和转移到剩余理想

设 \(C_{z,i,j},C_{y,i,j}\) 为[全部截线分支](SECOND_CASE_ALL_SECANT_BRANCH_CLASSES.md#1-每个分支的完整理想恒等式)定义的新理想。两者在 \(\Sigma_p\) 外都避开 \(xyz\)。事实上同块的 \(Z_D\) 早已剔除；若 \(\ell\mid X_D\) 或 \(\ell\mid Y_D\)，将其代入 \(\zeta_p^jX_D+\xi Y_D=(1+\xi)Z_D\bmod\mathfrak q\)，再取 \(p\) 次幂并用原方程，就得 \((1+\xi)^p\equiv1\)。于是 \(\ell\mid D_p\)。这一论证适用于任意辅助下标 \(j\)。

若 \(\mathfrak q\mid (C_{z,i,j})_{\Sigma'}\)，则 \(g_\xi(t)\equiv0\)，唯一匹配的根分量带有 \(T-t\) 的简单一次剩余因子。在该域分量的相应一次素处，\(v_{\mathfrak Q}(Z_\theta)=v_{\mathfrak q}(C_{z,i,j})\)，因为[实际截线的分解式](SECOND_CASE_COMMON_SECANT_IDEAL_TRANSFER.md#1-三块对应同一条截线)有且只有这个下标的线性因子消失。并且 \(\zeta_p^j v\equiv\theta-\xi\)，所以确实分配到同一 \(j\)。用 \(t^\dagger\) 同理得到 \(y\) 块。反向从这些一次素约化也恢复对应的 \(C_{D,i,j}\) 支撑。于是
\[
 \prod_{L}N_{L/K}\mathcal Z_{\theta,j}=(C_{z,i,j})_{\Sigma'},\qquad
 \prod_{L}N_{L/K}\mathcal Y_{\theta,j}=(C_{y,i,j})_{\Sigma'}.
\]
乘积遍及 \(g_\xi\) 所有不可约因子给出的域分量。对 (2) 取范数，在除去 \(\Sigma_p\) 的理想类群中便有
\[
 \boxed{[I_{z,i-j}]+[I_{y,i-j}]
        =\sum_L [N_{L/K}\mathcal R_{\theta,j}]
        \quad\text{于 }\mathrm{Cl}(K)/\langle[\mathfrak q]:\mathfrak q\mid\Sigma_p\rangle .}     \tag{3}
\]
这里使用[理想范数与 Artin 映射的相容性](https://www.jmilne.org/math/CourseNotes/CFT.pdf)，所以 (3) 适用于在例外素理想上平凡的任意高阶普通 Artin 字符。交换 \(x,y\) 可转移 \(z,x\) 的对应类和，须同时交换 \(z\) 组的圆分下标：\((y+\zeta_p^k x)_{p'}\) 与 \((x+\zeta_p^{-k}y)_{p'}\) 相同。

余项与完整截线的交叠也有固定控制。对于任意相位 \(\nu\ne1\) 及 \(g_\nu\) 的任一根 \(\beta\)，\(\beta(\beta+1)\) 在 \(p\) 上有正赋值，所以 \(R_\theta(\beta(\beta+1))\equiv-1\bmod\lambda\)。把这些值在共同分裂域中的范数加入 \(\Sigma_p\) 后，余项在 \(\Sigma_p\) 外避开 \(g_\nu(t)\) 和 \(g_\nu(t^\dagger)\) 的全部正赋值支撑。理由是同时消失会让 \(t\) 或 \(t^\dagger\) 约化为某个 \(\beta\)，并使 \(R_\theta(\beta(\beta+1))\) 在相应上方素处也消失。

## 4. 三对余项一起确定各个偶类

剩下一对 \(x,y\) 也可作同样的反射。改取 \((X,Y,Z)=(-z,y,-x)\)、\((X,Y^\dagger,Z^\dagger)=(-z,x,-y)\)，共用 \(B=x+y=p^{pr-1}a_0^p\)，其中 \(a_0\) 是原整数分解中 \(B\) 的去 \(p\) 次根。用 \((\zeta_p^jX-B(\theta-\xi))/a_0\) 代替 \(A_{\theta,j}\)。它是整元，因为 \(a_0\mid z\)。同样的乘积式右侧为
\[
                 -p^{pr}(Z-B\theta)(-Y-B\theta)H_\theta(YZ,B^2).
\]
多出的只是一份 \(p\) 的幂。若 \(\ell\notin\Sigma_p\) 整除 \(z\) 而不整除 \(a_0\)，则 \(B\) 为单位，\(\theta-\xi\) 也是单位，所以各线性因子都是单位。若 \(\ell\mid a_0\)，则 \(z/a_0\) 为单位，\(B/a_0\) 有正赋值，结论相同。在其余素处沿用第 2 节的分配。由此得到第三对的类和转移，所对应的原类是 \([I_{x,-k}]+[I_{y,-k}]\)，其中 \(k=i-j\)。下标反号来自交换两组 \(X_D,Y_D\)。

记 \(\rho_{zy},\rho_{zx},\rho_{xy}\) 为三对的余项范数类和，第二对使用第 3 节的交换 \(x,y\)，第三对使用本节。把它们投影到某个偶权重并记三个原类为 \(c_z,c_x,c_y\)，则
\[
  \rho_{zy}=c_z+c_y,\qquad \rho_{zx}=c_z+c_x,\qquad \rho_{xy}=c_x+c_y .
\]
这里及下文都在除去固定例外素类后的类群中。因此偶 \(p\) 类的三个原坐标可以逐个恢复，例如 \(2c_z=\rho_{zy}+\rho_{zx}-\rho_{xy}\)。若三个余项的偶分量消失，就得到三个偶类分别消失。奇权重上同一运算的矩阵只有秩二：三项依次为 \(c_z+c_y,-c_z+c_x,-c_x-c_y\)。所以即使三对的奇余项都消失，这三条式子仍允许 \((c_z,c_x,c_y)=(c,c,-c)\)。

## 5. 余项在 \(p\) 上至多二次驯分歧

在特征 \(p\) 下对 \(P_p\) 的恒等式求导，得到
\[
   (2T+1)P_p'(T(T+1))=T^{p-1}-(T+1)^{p-1}.
\]
右侧的次数为 \(p-2\)，恰好在 \(\mathbb F_p\setminus\{0,-1\}\) 的 \(p-2\) 个点为零，全部简单。去掉 \(T=-1/2\) 并按 \(T\mapsto-1-T\) 配对后，可见 \(P_p'(W)\) 的 \(h-1\) 个根都在 \(\mathbb F_p^\times\)，且全部简单。因此 \(R_\theta\bmod\lambda=P_p(W)/W\bmod p\) 的重根至多二重，并且都在 \(\mathbb F_p^\times\)。

对这样的二重根 \(\bar b\)，取整数提升 \(b\)。在 \(L\) 的任一个 \(p\) 上完备化中，\(P_p(b)\) 可被 \(p\) 整除，\(P_p(a)\) 的 \(\lambda\) 赋值恰为 1。因此 \(P_p(W)-P_p(a)\) 在 \(b\) 的值有赋值 1。将二重因子与其余约化因子用 Hensel 分解分开，得到一个平移到 \(b\) 后的二次 Eisenstein 因子：其首一化模 \(\lambda\) 为 \(W^2\)，常数项赋值 1。它不包含被除去的 \(W-a\)。其余简单约化因子在不分歧扩张中分裂。因此 \(R_\theta\) 的局部分裂域在不分歧层之上的分歧指数是 1 或 2，恰由 \(P_p(W)/W\bmod p\) 是否有重根决定。这里二次因子的判别式赋值为 1，至多作一次共同的二次驯分歧扩张即可分裂全部此类因子。

例如 \(p\equiv1\bmod3\) 时，\(W=-1\) 是这样的二重根。取 \(T^2+T+1=0\) 可直接验证 \(P_p(-1)=0,\ P_p'(-1)=0\)，再用上述 \(P'_p\bmod p\) 的简单性得精确重数。余项的分裂域还具有与 \(p\) 互素的全局次数（在原共同分裂域上合并所有次数 \(h-1<p\) 的余项分裂域）。这些域结构提供了后续的检测限制。

(3) 提供了新的逐分量、逐下标转移，待控量是低次数余项在各下标内的实际加权 Artin 值。代数次数降低尚未给出这些理想的范数下降，也尚未控制例外素处全部类或余项的一阶以上 Artin 值。一般严格下降及第一情形仍未闭合，无新增指数覆盖。

有限复算在 \(p=5,7,11,13\) 的局部模型中核对了 432 组整乘积及分支的精确赋值，并对 \(5\le p<151\) 的 33 个素数核对 \(P_p'\bmod p\) 的全部根和简单性。复算输入未被用来判断任何普通类群。
