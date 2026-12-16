# 第二情形两侧支撑的指定提升与公共因子界

[非高 \(z\) 支撑的指定提升](SECOND_CASE_Z_SUPPORT_CANONICAL_LIFT.md)使用两条线性幂 \(x-z,y-z\)。这里把 \(p(x+y)\) 分别与这两条幂配对，在同一个次数 \(p\) 扩张中提升两侧根理想。结果给出含真实重数的类群转移，还用原费马方程给新支撑的公共因子一个只依赖 \(p\) 的界。

## 1. 指定提升保持原重数

设 \(p\ge5\)、\(x^p+y^p=z^p,\ p\mid z\) 是假想本原整数解。在 \(K=\mathbb Q(\zeta_p)\) 中，记
\[
 s=x+y,\quad p s=u^p,\quad x-z=c^p,\quad y-z=d^p,\quad
 r=v_p(z)\ge2,\quad v_p(s)=pr-1.
\]
这些整数幂来自[原始整数分解](FURTWANGLER_COFACTOR_CONGRUENCES.md)，且 \(c,d\) 是 \(p\) 单位。对 \(1\le i<p\)，用 \(\mathfrak A_{x,i}^p=(y-\zeta_p^i z)\) 表示非高 \(x\) 块的分子根理想，用 \(\mathfrak A_{y,i}^p=(x-\zeta_p^i z)\) 表示非高 \(y\) 块的分子根理想。整数侧余因子为
\[
 b_x=|x/d|,\qquad b_y=|y/c|.
\]
这是因为 \(x^p=(z-y)(z^p-y^p)/(z-y)\)，而 \(z-y=(-d)^p\) 且两整数因子互素；\(y\) 侧同理。因此 \(N_{K/\mathbb Q}\mathfrak A_{D,i}=b_D\)。

取 \(L_i=K(\rho_i)\)，\(\rho_i^p=p\zeta_p^i\)。在 \(K\) 的 \(p\) 上素理想处 \(v_\lambda(p\zeta_p^i)=p-1\)，故 \(L_i/K\) 是次数 \(p\) 的循环扩张且在该处全分歧。定义
\[
 T_{x,i}=\frac{u+\rho_i c}{\rho_i},\qquad
 T_{y,i}=\frac{u+\rho_i d}{\rho_i}.
\]
由于 \(v_p(u)=r\) 而 \(v_p(\rho_i)=1/p\)，两个 \(T\) 在 \(p\) 上均为单位。在其他素处 \(\rho_i\) 为单位，所以两个 \(T\) 是代数整数。

取 \(\mathfrak q\mid\mathfrak A_{x,i}\)，其下方有理素数 \(\ell\mid x\) 且 \(\ell\nmid p(y-z)\)。在该处 \(\zeta_p^i=y/z\)，\(u,c\) 都是单位，且
\[
 (-u/c)^p=-p(x+y)/(x-z)\equiv p\zeta_p^i\pmod{\mathfrak q}.
\]
于是 \(\mathfrak q\) 在 \(L_i/K\) 完全分裂，并在 \(p\) 个上方素理想中唯一选出 \(\mathfrak Q\) 满足 \(\rho_i\equiv-u/c\)。精确范数是
\[
 N_{L_i/K}(u+\rho_i c)
     =p\bigl[(y-\zeta_p^i z)+(1+\zeta_p^i)x\bigr].
\]
设 \(e=v_\ell(x)\)。括号第一项赋值 \(pe\)，第二项赋值 \(e\)，因为 \(1+\zeta_p^i\) 在 \(\ell\) 处为单位。因此范数赋值恰为 \(e\)，只有指定的 \(\mathfrak Q\) 能整除 \(u+\rho_i c\)，故 \(v_{\mathfrak Q}(T_{x,i})=e\)。进一步把其余 \(p-1\) 个共轭因子在 \(\mathfrak Q\) 上约化，其乘积是 \(p u^{p-1}\)。得局部单位首项
\[
          \frac{T_{x,i}}x\equiv
          \frac{1+\zeta_p^i}{\rho_i u^{p-1}}\pmod{\mathfrak Q}.
\]
\(y\) 侧交换 \(x,y\)、\(c,d\) 即得。这样的提升对每个原支撑素都由原始线性幂唯一决定。

## 2. 原类等于新余因子理想的负范数

令 \(J_{D,i}\) 为指定素理想按原重数形成的乘积，定义 \(H_{D,i}=(T_{D,i})/J_{D,i}\)。则
\[
 N_{L_i/K}J_{D,i}=\mathfrak A_{D,i},\qquad
 [\mathfrak A_{D,i}]=-[N_{L_i/K}H_{D,i}]\quad\text{于 }\mathrm{Cl}(K).
\]
\(H_{D,i}\) 是整理想，且其支撑与 \(pD\) 互素：在非高 \(D\) 支撑上全部赋值已由 \(J_{D,i}\) 取走；在高 \(x\) 支撑上 \(x=0,y=z\bmod\ell\)，故 \(s+\zeta_p^i(x-z)=z(1-\zeta_p^i)\) 是单位；高 \(y\) 同理。新 \(x\) 侧还避开高 \(z\) 和高 \(y\) 支撑，因为 \(s,x-z\) 互素，在任一项为零处另一项是单位。新 \(y\) 侧同理避开全部三类高支撑。

用
\[
 Q(A,B)=\frac{A^p+B^p}{A+B}
\]
记齐次多项式，分母可能为零时按多项式延拓。由 \(N_{L_i/K}T_{x,i}=(x-z)+s/\zeta_p^i\) 得
\[
 B_x'=N_{L_i/\mathbb Q}H_{x,i}=\frac{Q(s,x-z)}{b_x},\qquad
 B_y'=N_{L_i/\mathbb Q}H_{y,i}=\frac{Q(s,y-z)}{b_y}.
\]
对任一不分歧 Artin 字符 \(\chi\)，\(\chi(\mathfrak A_{D,i})=-\chi(N_{L_i/K}H_{D,i})\)。这也适用于高阶字符。因为 \(L_i/K\) 在 \(p\) 全分歧，它与相应不分歧类域线性无交，提升到 \(L_i\) 后可在指定素处理解为同一个 Frobenius 坐标。这里使用 [Artin 与理想范数的相容性](https://www.jmilne.org/math/CourseNotes/CFT.pdf)。

## 3. 公共因子受固定整数控制

定义两个仅依赖 \(p\) 的非零整数
\[
 D_p=\left|N_{K/\mathbb Q}((1+\zeta_p)^p-1)\right|,\qquad
 R_p=\prod_{\xi,\eta\in\mu_p\setminus\{1\}}
 \left|N_{K/\mathbb Q}\bigl(F(\xi,\eta)\bigr)\right|,
\]
其中 \(F(X,Y)=(1-X+Y)^p+(1+X-Y)^p-(1+X+Y)^p\)。模 \(\lambda\) 时，定义 \(D_p\) 的元素约化为 \(1\)，各 \(F(\xi,\eta)\) 约化为 \(-1\)。故 \(p\nmid D_p R_p\)。有
\[
 \boxed{\gcd(B_x',xyz)\mid D_p,\qquad
        \gcd(B_y',xyz)\mid D_p,\qquad
        \gcd(B_x',B_y')\mid R_p .}
\]

证明。\(s\) 分别与 \(x-z,y-z\) 互素。例如若某素数整除 \(x+y,x-z\)，则 \(y=-x,z=x\) 在剩余域成立，代回费马式便与本原性矛盾。因而 \(\ell\mid Q(s,x-z)\) 时，\(\ell\ne p\)，在 \(\mathbb F_\ell\) 中 \(-s/(x-z)\) 是非平凡 \(p\) 次单位根，特别地 \(\ell\equiv1\bmod p\)。在任意一颗 \(\mathfrak q\mid\ell\) 可取 \(\xi\in\mu_p\setminus\{1\}\) 使 \(s+\xi(x-z)\) 消失；该因子的赋值等于 \(v_\ell(Q(s,x-z))\)，因为在该 \(\mathfrak q\) 处乘积中恰有一个因子消失。\(y\) 侧同理。

若 \(\ell\mid B_x'\) 且 \(\ell\mid y\)，令 \(m=\min(v_\ell(B_x'),v_\ell(y))\)。在模 \(\mathfrak q^m\) 上 \(s\equiv x\)，且 \(x+\xi(x-z)\equiv0\)，故 \(z/x\equiv1+\xi^{-1}\)。原方程给 \((1+\xi^{-1})^p\equiv1\)。因此 \(\ell^m\mid D_p\)。若 \(\ell\mid z\)，同理用 \(y/x\equiv-(1+\xi)\) 得 \((1+\xi)^p\equiv1\)。来自 \(x\) 的素数已排除，且 \(x,y,z\) 两两互素，故得第一条整除。第二条由对称性得到。

若 \(\ell\) 整除两个新余因子，令 \(m=\min(v_\ell(B_x'),v_\ell(B_y'))\)。在同一个 \(\mathfrak q\) 中选单位根 \(\xi,\eta\) 使 \(s+\xi(x-z)\) 与 \(s+\eta(y-z)\) 都被 \(\mathfrak q^m\) 整除。于是模 \(\mathfrak q^m\) 有
\[
 (2x/s,2y/s,2z/s)
    \equiv (1-\xi^{-1}+\eta^{-1},\,1+\xi^{-1}-\eta^{-1},\,
                         1+\xi^{-1}+\eta^{-1}).
\]
代回同一个费马式即给 \(\mathfrak q^m\mid F(\xi^{-1},\eta^{-1})\)，所以 \(\ell^m\mid R_p\)。这一限制使用了原方程，且覆盖公共素数的实际重数。

## 4. 范数增长及两侧的精确进位

**增长。** 令 \(M=\max(|s|,|x-z|)\)。有 \(M\ge|x|/(2p)\)：否则 \(y\) 与 \(x\) 异号，\(z\) 与 \(x\) 同号，且 \(|y|,|z|>(1-1/(2p))|x|\)，与 \(|x|^p=|y|^p+|z|^p\) 及 Bernoulli 不等式矛盾。又 \(M\ge p^{pr-1}\ge p^{2p-1}>2(2p)^{p-2}\)。任意实数 \(A,B\) 有 \(Q(A,B)\ge\max(|A|,|B|)^{p-1}/2\)：同号时直接比较分子分母，异号时用等比和。因此
\[
 Q(s,x-z)>(2pM)^{p-2}\ge |x|^{p-2}\ge b_x^{p-2},
 \qquad B_x'>b_x^{p-3}.
\]
\(y\) 侧同理，故该提升的两个新范数都更大。

与更大的基准 \(b_x^{p-1}\) 比较时，符号可以精确确定。\(Q(s,x-z)\) 由 \(Q(y,-z)\) 的两个参数同时加 \(x\) 得到。固定参数差后，\(Q\) 是参数和的平方的严格增函数：令 \(A=m+h,B=m-h\)，展开为 \(\sum_j\binom p{2j}m^{p-1-2j}h^{2j}\)。两个参数和平方之差是 \((2x+y-z)^2-(y-z)^2=4x(s-z)\)。因此 \(B_x'-b_x^{p-1}\) 的符号为 \(x(s-z)\) 的符号，且 \(y\) 侧对应 \(y(s-z)\)。

**单侧进位。** 由 \(b_x^p=Q(y,-z)\)、\(b_y^p=Q(x,-z)\) 得
\[
 \frac{B_x'}{b_x^{p-1}}
  =\frac{Q(s,x-z)}{Q(y,-z)}
  \equiv1+(p-2)z/y\pmod{p^{r+1}},
\]
因为 \(s\) 的赋值大于 \(r\)，分子在该精度下为 \(y^{p-1}(1+z/y)^{p-1}\)，分母为 \(y^{p-1}(1+z/y)\)。故 \(v_p(B_x'-b_x^{p-1})=r\)，\(y\) 侧也相同。

**合并进位。** 两个有理单位的比值相乘时可以进一步消去。由于 \(pr-1\ge2r+2\)，在模 \(p^{2r+2}\) 下两个分子可各以 \((x-z)^{p-1},(y-z)^{p-1}\) 代替。用
\[
 Q(y,-z)=y^{p-1}\frac{1-(z/y)^p}{1-z/y}
\]
及对称等式处理分母，两项 \((z/y)^p,(z/x)^p\) 在该精度下都是零。于是
\[
 \frac{B_x' B_y'}{(b_x b_y)^{p-1}}
     \equiv \left(\frac{(x-z)(y-z)}{xy}\right)^p
     \equiv 1+\frac{p z^2}{xy}\pmod{p^{2r+2}}.
\]
故 \(v_p(B_x'B_y'-(b_xb_y)^{p-1})=2r+1\)。此加权范数限制与公共因子界都保留了真实整数状态，尚未证明新支撑的高阶 Artin 加权和消失。一般严格下降仍未建立，无新增指数覆盖。

有限复算核对了 108 组范数比的进位和 15 组保留三条线性幂的局部模型中的指定素、重数及剥去 \(x\) 后的首项。另有 \(18503\mid D_{29}\) 且 \(18503\equiv1\bmod29^2\)，说明仅凭第二层圆分分裂不能删去公共因子界的例外。复算中的模型只用于核对局部公式；公共因子界从原始全局等式推出。
