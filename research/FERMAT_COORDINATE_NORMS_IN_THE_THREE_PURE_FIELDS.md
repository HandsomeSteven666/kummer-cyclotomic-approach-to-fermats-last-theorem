# 三个原坐标比在纯根式域中的范数阶

最终齐次范数核可仅用重数不被 \(p\) 整除的非零方向计算。若这些方向至多五个，其他非零方向在每一层都不能造成局部障碍。这是对下文式 (3b) 的进一步结论。[六个加权乘积与五次插值，式 (1)–(3)](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

本文所引的非幂轴素，还给出三个原因子之积的精确共轭差阶、普通类群下界及无限塔。[三因子与二次相位](FERMAT_SECOND_DIFFERENCE_OF_THE_THREE_ORIGINAL_FACTORS.md) · [不分歧类](FERMAT_UNRAMIFIED_CLASSES_FROM_THE_ROOTS_OF_V.md)

若还要求范数原像在 \(V\) 的上方为单位，则可在每层确定全部允许的齐次指数；对普通元素范数，最小 \(V\) 分母亦逐素确定。另将 \(jl/i^2\) 的坐标根添入对应纯域后，已能把它的首个普通非范数层界为不超过 \(v_p(c)\)。[单根域的分母定理 (5)–(7)](FERMAT_UNIT_NORMS_AND_DENOMINATORS_IN_THE_THREE_FIELDS.md) · [添根后范数阶 (2)](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

设有本原整数解 \(a^p+b^p+c^p=0\)，\(p\ge11\)，\(H=v_p(c)\ge3\)。对 \((i,j,l)=(a,b,c),(b,c,a),(c,a,b)\)，置
\[
 V=a^{2p}+a^pb^p+b^{2p}=i^{2p}-(jl)^p,\qquad
 d_i=V/i^{2p}=1-(jl/i^2)^p,\quad
 K_{i,n}=\mathbf Q(\sqrt[p^n]{d_i}),\quad x_i=j/l .
\]
取正实根。每颗 \(\ell\mid V\) 都素于 \(pabc\)。本文用到两中心定理的逐素结论 \(\ell^{\operatorname{ord}_p(\ell)}=1\bmod p^2\)。在 \(\ell\ne3\) 处三条比的 \(p\) 次方都是同一个本原三次根；三比的阶各为 \(3\) 或 \(3p\)，有非零相位时 \(\ell\equiv1\bmod 3p^2\)。在 \(3\) 处剩余群的阶素于 \(p\)。[两中心定理 (3)](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md#2-第二情形的全部素因子) · [三条比的相位公式 (3)](FERMAT_SIMULTANEOUS_PRIMITIVE_MULTIPLICITIES.md)

## 1. 由 \(V\) 的实际素幂确定三条整体范数的首个失败层

若 \(V\) 非有理 \(p\) 次幂，对 \(\ell^w\Vert V\) 定义
\[
 s_\ell=v_p(w),\qquad \nu_\ell=v_p(\ell-1),\qquad
 \mathcal S=\{\ell^w\Vert V:\ p\nmid w\ \text{或}\
                      V/\ell^w\notin(\mathbf F_\ell^\times)^p\}.
\]
在集合中将 \(\ell^w\Vert V\) 记作其底素 \(\ell\)。取空集的最小值为无穷，并定义
\[
 k_i=\min_{\substack{\ell\in\mathcal S\\
                  \operatorname{ord}_\ell(j/l)=3p}}
                      (s_\ell+\nu_\ell).
\]
则对**每个** \(n\ge1\) 有
\[
 \boxed{\quad
 \operatorname{ord}_{\mathbf Q^\times/N_{K_{i,n}/\mathbf Q}K_{i,n}^\times}
                 (x_i)=
 \begin{cases}1& n<k_i,\\p& n\ge k_i.\end{cases}
 \quad}                                                               \tag{1}
\]
这三个阈值只用 \(V\) 的完整重数与去掉相应素幂的余因子。若当层有一条边失败，则至少两条边同时失败。事实上，有一条比的相位非零时，三相位之和为零迫使至少另一条也非零；同一颗素在所有激活边带同一 \(s_\ell,\nu_\ell\) 与余因子。特别，有障碍的第一层必有至少两条边同时达到该层。

对二层可不检验余因子，因为激活素均有 \(\nu_\ell\ge2\)。此时 (1) 的障碍恰为
\[
 \exists\,\ell^w\Vert V:\quad
     \operatorname{ord}_\ell(j/l)=3p,\quad
               p^2\Vert\ell-1,\quad p\nmid w .                       \tag{2}
\]
无需假设不规则指标的数目。对第一层，\(K_{a,1}=K_{b,1}=K_{c,1}=\mathbf Q(\sqrt[p]{V})\)，三个原坐标比全部是这个域的整体元素范数。若 \(V\) 已是有理 \(p\) 次幂，第一层就是 \(\mathbf Q\)，结论仍然成立。

**局部证明。** 当 \(V\) 非有理 \(p\) 次幂时，某颗 \(\ell\mid V\) 的 \(w\) 素于 \(p\)，故 \(X^{p^n}-d_i\) 在加入 \(\mu_{p^n}\) 后仍不可约，正规闭包群为 \(C_{p^n}\rtimes(\mathbf Z/p^n)^\times\)。此类群的 Schur 乘子为零，Hoshi–Yamasaki 定理 1.2 因而将局部范数判据整体化。若 \(q\ne p\) 及 \(v=v_q(d_i)\ne0\)，写
\[
 u=\min(n,v_p(v)),\qquad m=n-u,\quad \nu=v_p(q-1),\quad
 \epsilon=d_i/q^v,\quad
 t=\max\{0\le t'\le\min(u,\nu):\bar\epsilon\in
                                      (\mathbf F_q^\times)^{p^{t'}}\}.
\]
在单位上，所有当地完成的合范数群恰以剩余 \(p^{\min(m,\nu-t)}\) 次幂为像，并包含全部主单位。这里已经计入不同分支间等量反向的赋值。[局部二项式证明及式 (9)](FERMAT_PURE_GENUS_FIELDS_AND_EXPLICIT_NORM_IDEALS.md#4-有理素数-p-何时是纯域元素的整体范数) · [Hoshi–Yamasaki，定理 1.2](https://arxiv.org/pdf/2503.14365#page=2)

* \(q\ne p,\ q\mid jl\) 时 \(d_i\equiv1\bmod q\)，其 \(p^n\) 次根由 Hensel 引理在 \(\mathbf Q_q\) 存在，全部有理数均是当地合范数。
* \(q\ne p,\ q\mid i\) 时 \(v=-2p\,v_q(i)\)，且
  \[
        \bar\epsilon=(j/(i/q^{v_q(i)}))^{2p}\pmod q .
  \]
  因此若 \(\nu>0\)，有 \(u,t\ge1\)，验幂指数至多 \(p^{\nu-1}\)。而 \(x_i^p\equiv-1\bmod q\)，故 \(x_i\) 的剩余阶的 \(p\) 部分至多为 \(p\)，它通过这个检验。对 \(\nu=0\) 没有单位障碍。
* \(q=\ell\mid V\) 时，\(v=w\)，且 \(\bar\epsilon=(V/\ell^w)/i^{2p}\)。零相位与 \(\ell=3\) 均无贡献。若 \(\operatorname{ord}_\ell(x_i)=3p\)，则当地失败恰好是 \(\min(m,\nu-t)=\nu\)，即 \(n\ge s_\ell+\nu_\ell\) 且 \(t=0\)。此时 \(u=s_\ell\)，\(t=0\) 又恰为 \(s_\ell=0\) 或 \(V/\ell^w\) 不是模 \(\ell\) 的 \(p\) 次幂。商中 \(x_i\) 的阶恰为 \(p\)。
* 在其余非野素全部完成不分歧，且 \(x_i\) 为单位。在 \(p\) 若 \(i=a,b\)，由 \(v_p(d_i-1)=pH\)，\(n\le pH-1\) 时有当地有理 \(p^n\) 次根；若 \(i=c\)，由 \(v_p(1+a/b)=pH-1\)，\(n\le pH-2\) 时 \(a/b\) 本身是 \(\mathbf Q_p\) 的 \(p^n\) 次幂。实位亦无障碍。

此外，若 \(V\) 非有理 \(p\) 次幂，在每个 \(n\ge1\) 均有
\[
                        x_i^p\in N_{K_{i,n}/\mathbf Q}K_{i,n}^\times.    \tag{3}
\]
在 \(q\mid iV,\ q\ne p\) 处 \(x_i^p\) 的剩余阶素于 \(p\)，因而在 \(\mathbf Q_q\) 本身就可开任意 \(p\) 幂次根。在 \(q\mid jl,\ q\ne p\) 处，\(d_i\) 在 \(\mathbf Q_q\) 中有 \(p^n\) 次根。在 \(p\) 处，低层可直接使用上一段的当地根；任意高层由下一节的当地范数引理覆盖。第 3 节处理 \(V\) 为有理 \(p\) 次幂的情况，并使第一、二层的判据完全无条件。

### 全部整数层上的同一组范数

**本稿推论。** 设 \(V\notin\mathbf Q^{\times p}\)。对每颗非零方向素取原坐标比的标记
\((a/b,b/c,c/a)=(\rho z^{X_\ell},\rho z^{Y_\ell},\rho z^{-X_\ell-Y_\ell})\bmod\ell\)，其中 \(\rho\) 是三次根、\(z\) 是 \(p\) 次本原根。令
\[
 B_n=\left\langle(X_\ell,Y_\ell):\ell\in\mathcal S
           \text{ 有非零相位},\ s_\ell+\nu_\ell\le n\right\rangle_{\mathbf F_p}.
\]
其张成空间与各素的根 \(z\) 选择无关。置 \(\Gamma=\langle a/b,b/c\rangle\subset\mathbf Q^\times\)。对所有 \(n\ge1\) 及 \(i=a,b,c\)，有
\[
 (a/b)^u(b/c)^v\in N_{K_{i,n}/\mathbf Q}K_{i,n}^\times
 \quad\Longleftrightarrow\quad (u,v)\bmod p\in B_n^\perp,\qquad
 \Gamma/(\Gamma\cap N_{K_{i,n}/\mathbf Q}K_{i,n}^\times)
          \simeq C_p^{\,\dim B_n}.                                     \tag{3b}
\]
因此在原齐次坐标比上，三座纯域每一层的范数核相同。所有这些比的 \(p\) 次幂均为三塔每一层的整体元素范数。这里允许每层各取原像。达到有限集合中最后一个阈值后，范数核恒定。若集合为空，则各层始终满射到 \(\Gamma\)。

**野素引理。** 对任意 \(d\in\mathbf Q_p^\times,\ n\ge1\)，可分代数
\(\mathbf Q_p[T]/(T^{p^n}-d)\) 的合范数群是 \(\mathbf Q_p^\times\)（\(p\) 奇）。取最大 \(r\le n\) 使 \(b^{p^r}=d\) 在 \(\mathbf Q_p\) 有解。若 \(r=n\) 已有一次因子。否则令 \(h=n-r,\ b\notin\mathbf Q_p^{\times p}\)。\(T^p-b\) 不可约（素数次二项式判据），其单根所生次数 \(p\) 的域不正规：若正规则含所有根，进而含 \(\mu_p\)，而 \(p-1\nmid p\)。因此阿贝尔域 \(C=\mathbf Q_p(\mu_{p^h})\) 也不能含 \(b\) 的 \(p\) 次根。由 Kummer 理论，\(T^{p^h}-b\) 在 \(C\) 上仍不可约。它在 \(\mathbf Q_p\) 上给一份当地分支 \(L=\mathbf Q_p(b^{1/p^h})\)，其正规闭包为 \(CL\)，\([CL:C]=[L:\mathbf Q_p]=p^h\)。在 \(\operatorname{Gal}(CL/\mathbf Q_p)\)，根移位群 \(C_{p^h}\) 与固定所取根的圆分群构成半直积。圆分反演将移位共轭至其逆，因 \(p\) 奇，全部移位都属于交换子群。正规闭包的最大阿贝尔子域遂为 \(C\)，而 \(L\cap C=\mathbf Q_p\)。当地范数限制定理给 \(N_{L/\mathbf Q_p}L^\times=\mathbf Q_p^\times\)。其他分支取一即证。[Kedlaya，当地范数限制定理 4.1.7](https://kskedlaya.org/cft/sec_localrecip.html)

**(3b) 的证明。** 在 \(\ell\mid V\)，(1) 的局部单位计算适用于任意齐次坐标比，包括三比相乘所得的数。只有 \(\ell\in\mathcal S,\ s_\ell+\nu_\ell\le n\) 的地方可能有障碍，且恰在 \(uX_\ell+vY_\ell\ne0\) 时出现。换分母 \(i^{2p}\) 不改是否为 \(p\) 次剩余。以下核对 \(V\) 以外的全部支撑。

在 \(q\ne p,\ q\mid i\) 处，还要检验带非零赋值的坐标比。置 \(t_i=jl/i^2\)。因 \(v_q(t_i)<0\)，有
\[
 d_i=(-t_i)^p(1-t_i^{-p}),\qquad 1-t_i^{-p}\in(\mathbf Q_q^\times)^{p^n}.
\]
将自变量除去末因子的当地 \(p^n\) 次根，得到多项式 \(T^{p^n}-(-t_i)^p\)。其因子 \(T^{p^{n-1}}+t_i\) 对应的可分子积代数中，自变量的范数是 \(-t_i\)。其余因子取一，\(-1\) 是奇次总范数，故 \(t_i\) 总是当地范数。(1) 的局部证明已给 \(x_i=j/l\) 是这个地方的范数。二者的积与商为 \((j/i)^2,(l/i)^2\)，故 \(j/i,l/i\) 均为范数：当地合范数商被 \(p^n\) 消去，而 \(p\) 奇。在 \(q\ne p,\ q\mid jl\) 有 \(\mathbf Q_q\) 分支；其余 \(q\nmid pV\) 处所验量是单位，扩张不分歧。野素用刚证引理，实位有实根。Hoshi–Yamasaki 的整体范数原理遂给 (3b)。取各整指数对便得到右侧维数。该计算还给三座域间的反向移用：在一座域构造的任一齐次坐标范数，在另两座域也都有整体原像。

### 两颗中点素的首个非零数位

令 \(A_i=i^2-jl\)，并将三个 \(A_i\) 的共同因子剥去，得两两互素的三个中点余因子。至少两个不同中点各有一颗非零相位素 \(\ell\) 满足 \(s_\ell+\nu_\ell\le H\)，而且三条坐标比的阶在这两颗素都恰为 \(3p\)。前者由中点定理 (6) 得到，其原重数等于 \(v_\ell V\)，因为 \(\Phi_p(i^2,jl)\equiv p(jl)^{p-1}\ne0\bmod\ell\)；后者因中点的三相位在循环顺序下为 \((k,k,-2k)\) 的排列，\(k\ne0\)。[两个互素中点的实素见证，式 (6)](SECOND_CASE_MIDPOINT_PHASE_RAY.md#2-整条中点线的范数与真实重数)

若其中任何一颗属于 \(\mathcal S\)，则在 \(n=s_\ell+\nu_\ell\le H\) 时三条比**同时**为非范数，且各自的范数商阶为 \(p\)。反过来，若在层 \(H\) 有任何一条比仍是范数，则至少这两颗中点素均须满足
\[
       1\le s_\ell\le H-\nu_\ell,\qquad
       2\le \nu_\ell\le H-1,\qquad
       \left(p\,\frac{i^2-jl}{\ell^w jl}\right)^{(\ell-1)/p}
                                      \equiv1\bmod\ell .                 \tag{3a}
\]
最后一式直接检验原中点差比的首个非零 \(\ell\) 进数位。事实上模 \(\ell\) 有
\[
            V/\ell^w\equiv
                    (jl)^p\cdot p\,\frac{i^2-jl}{\ell^w jl}.
\]
在 \(i=a,b\) 的中点 \(p\) 本身是 \(\ell\) 处的 \(p\) 次剩余，因此至少一颗见证素上，不乘 \(p\) 的首个数位也必须是 \(p\) 次剩余。当 \(H=3\)，两处均只能有 \(p\Vert w\)、\(p^2\Vert\ell-1\)。这里的二择结论只需一条实际范数，三条范数全成立时当然也适用。[两个侧中点的 \(p\) 次剩余，式 (2)–(3)](SECOND_CASE_MIDPOINT_PHASE_RAY.md#1-三条中点线的逐素分裂)

对其余三个轴方向也可检验首个数位。置 \(F(X,Y)=X^2+XY+Y^2\)。在 \(i\) 轴有 \(j/l\equiv\rho\bmod\ell\)，其中 \(\rho\) 的阶为 3，且 \(F(j,l)\) 与 \(V=F(j^p,l^p)\) 在 \(\ell\) 的重数均为 \(w\)。有
\[
 \frac{V}{\ell^w}\equiv
       \varepsilon_p p\,(jl)^{p-1}\,\frac{F(j,l)}{\ell^w}\pmod\ell ,
 \qquad \varepsilon_p=\begin{cases}1&p\equiv1\bmod3,\\-1&p\equiv2\bmod3.\end{cases}  \tag{3c}
\]
确实 \(F(j^p,l^p)/F(j,l)=\Phi_{3p}(j,l)\)。令 \(t=j/l\)。\(\Phi_{3p}(t,1)=(t^{3p}-1)(t-1)/((t^p-1)(t^3-1))\)。在 \(t=\rho\) 处其值是 \(p(\rho-1)/(\rho^p-1)\)。还原齐次次数得到 \(p\,l^{2(p-1)}(\rho-1)/(\rho^p-1)\)。当 \(p\equiv1\bmod3\) 时分式为一；当 \(p\equiv2\bmod3\) 时分式为 \(-\rho\)，即得 (3c)。符号在 \(p\) 次剩余检验中恒为一类。

结合六个特殊方向的整数差分，\(p\ge37\) 时有四个不同方向各有见证素 \(s_\ell+\nu_\ell\le H\)，有五个不同方向各有见证素 \(s_\ell+\nu_\ell\le2H\)。若某一个齐次坐标比 \((a/b)^u(b/c)^v\) 在层 \(H\) 是任一座域的范数，且 \((u,v)\ne(0,0)\bmod p\)，则这四颗中至多一颗合格，因为其余方向不在 \((u,v)^\perp\)。至少三颗须同时满足 \(s_\ell\ge1\) 及 \(V/\ell^w\) 为模 \(\ell\) 的 \(p\) 次幂。若有两个模 \(p\) 独立的齐次范数（可以分别属于两座域），则四颗均须满足这些条件。在 \(H=3\) 时，每一颗不合格的见证都满足 \(p\Vert w,\ p^2\Vert\ell-1\)。在 \(2H\) 层，以上四颗分别可换为五颗，从而一个非平凡齐次范数至少给四颗不合格见证。[六个特殊方向的整数差分](FERMAT_SIXTH_DIRECTION_FROM_CONJUGATE_ODD_CHARACTERS.md)

### 逐层范数的整幂判据及最低野深度的矛盾

置 \(g=\gcd(a+b+c,ab+bc+ca)>0\)。逐方向的整数分解给出 \(V=g\prod_L V_L\)，且 \(g,V_L\) 两两互素，\(g\) 包含全部零相位素幂。设 \((u,v)\ne0\bmod p\)，取唯一方向 \(L_0\) 满足 \(uX+vY=0\)。则 \(Y=(a/b)^u(b/c)^v\) 在三塔中每层均为范数，当且仅当
\[
   V/(gV_{L_0})=T^p,\qquad
   gV_{L_0}\in(\mathbf F_\ell^\times)^p\quad\text{对每个 }\ell\mid T. \tag{3d}
\]
确实，(3b) 说明条件相当于 \(L_0\) 外的所有非零方向素均不合格。它们的每个重数都必须被 \(p\) 整除，这给第一式。写 \(V=gV_{L_0}T^p\) 后，在任一 \(\ell^w\Vert V,\ \ell\mid T\) 有 \(V/\ell^w=gV_{L_0}(T/\ell^{w/p})^p\)，这就给出第二项的充要性。取 \(n=\lfloor\log_p V\rfloor\) 已能检出所有障碍，因为 \(p^{s_\ell+\nu_\ell}\le w(\ell-1)<\ell^w\le V\)。所有坐标比都是逐层范数，当且仅当 \(V/g=T^p\)，且每个 \(\ell\mid T\) 上 \(g\) 是 \(p\) 次剩余。[原整数的互素因子分配，式 (2)](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

令 \(U_i=F(j,l)/g\) 为三条轴的整数。当三者都是 \(p^t\) 次幂时，艾森斯坦整数中的两个迹同余强迫 \(H\ge2t+2\)。所以若 \(V\) 是正整数的 \(p^t\) 次幂，也有此界，因每个 \(U_i\) 都是 \(V\) 的酉因子。特别是 \(H=3\) 时 \(V\notin\mathbf Q^{\times p}\)，且至少一个 \(U_i\) 有素 \(\ell^w\Vert U_i,\ p\nmid w\)。于是该轴方向在 \(n=\nu_\ell\) 就进入 \(B_n\)，且 \(\nu_\ell<\log_p(\max U_i)\)。在三条轴上 \(t_k=jl/k^2\)（\(j,l\) 为 \(k\) 以外的两个坐标）的相位都非零。因此在该层，三个 \(t_k\) 在三座域中**全部不是范数**，它们的 \(p\) 次幂却在全部层都是范数。对同指标的域更有显式相容原像
\[
 N_{K_{k,n}/\mathbf Q}(1-d_k^{1/p^n})=t_k^p,\qquad
 N_{K_{k,n+1}/K_{k,n}}(1-d_k^{1/p^{n+1}})=1-d_k^{1/p^n}.            \tag{3e}
\]
这些恒等式直接取二项式的根之积。故 \(H=3\) 时，一个非平凡模 \(p\) 的齐次坐标比若在三塔各层都是范数，其指数向量必与这条轴正交，即只能是该轴对应坐标比的模 \(p\) 倍数。若两条轴都有非幂 \(U_i\)，则此逐层范数核在 \(\Gamma/\Gamma^p\) 中为零。这给出真实原元素的反证条件；一般原解尚未给出 (3e) 中任何一个 \(t_k\) 自身在每层的原像。[迹同余证明，第 8 节式 (12)](FERMAT_EISENSTEIN_SUCCESSOR_AND_INERT_PRIMES.md#8-两个独立的迹同余排除第二情形的最低深度全幂分支)

## 2. 支撑在原坐标上的三个 \(p\) 扭理想

仍设 \(V\) 非有理 \(p\) 次幂，置 \(\theta=\sqrt[p]{V}\)，\(L=\mathbf Q(\theta)\)。有三份唯一整理想满足
\[
 I_a^p=(p(a^2-\theta)),\quad I_b^p=(p(b^2-\theta)),\quad
 I_c^p=(c^2-\theta),\qquad
 (N I_a,N I_b,N I_c)=(|pbc|,|pac|,|ab|).                          \tag{4}
\]
在 \(q\ne p,\ q\mid jl\) 处，\(X^p-V\bmod q\) 可分，模 \(q\) 的简单根 \(i^2\) 给唯一一颗 \(i^2-\theta\) 的素，剩余次数一。由 \(N(i^2-\theta)=(jl)^p\)，该处赋值恰为 \(p\,v_q(jl)\)，其他非野素均无贡献。在 \(p\)，\(v_p(V/a^{2p}-1)=pH\)，故 \(L\) 有两个完成 \(\mathbf Q_p,\mathbf Q_p(\zeta_p)\)，对应 \(\mathfrak p_0,\mathfrak p_1\)。实选根在 \(\mathbf Q_p\) 可以取靠近 \(a^2\) 的 \(p\) 次根。对 \(i=a,b\)，在第二支 \(i^2-\theta\) 的整数赋值为一：当地相差根单位的项给赋值 \(1/(p-1)\)，且两者的有理中心差 \(a^2-b^2\) 有赋值 \(pH-1\)。第一支的赋值随即由有理范数得到 \(pH-1\)。乘以 \(p\) 后两支赋值变成 \(pH,p\)。对 \(i=c\)，两支皆为单位。这证明 (4)。特别地，对 \(q\mid i,\ q\ne p\)，另外两份根理想在 \(q\) 上方选中同一颗素恰当 \(q\mid j+l\)：需且只需 \(j^2=l^2\bmod q\)，并且 \(j^p+l^p=0\bmod q\)。

对 \(\ell^w\Vert V,\ p\nmid w,\ p\mid\ell-1\)，取 \(\mathbf Q(\mu_\ell)\) 中次数 \(p\) 的子域。其合成在 \(L\) 上处处不分歧并给直积属商。记 \(\chi(t)\) 是 \(t\) 在各个 \(\mathbf F_\ell^\times/\mathbf F_\ell^{\times p}\) 中的坐标向量，采用加法。由于全部比 \(a/b,b/c\) 在这些剩余域均是 \(p\) 次幂，\(\chi(a)=\chi(b)=\chi(c)\)。由理想范数与 Artin 的相容性，(4) 的三个 \(p\) 扭类在属商坐标中分别为
\[
                  \chi(p)+2\chi(c),\quad
                  \chi(p)+2\chi(c),\quad 2\chi(c).                    \tag{5}
\]
在 \(p\) 为奇数时，有理范数中的绝对值不改坐标。于是 \(\mathrm{Cl}(L)\) 的 \(p\) 部分中**阶恰为 \(p\) 的循环直和因子数**至少为 \(\dim_{\mathbf F_p}\langle\chi(p),\chi(c)\rangle\)。这是因为阶至少 \(p^2\) 的循环直和因子中的 \(p\) 扭元，在任何初等阿贝尔商中都为零。若指数至多有三个不规则指标，三中心定理还使 \(a,b,c,p\) 在 \(\ell\mid V\) 的全部标记上为 \(p\) 次幂；在 \(\ell\not\equiv1\bmod p\) 时剩余域的 \(p\) 次幂映射本来就是双射。在 \(q\mid abc\) 有 \(V\) 的有理当地 \(p\) 次根，其他非野素不分歧，故四个数都是真正的 \(N_{L/\mathbf Q}\) 值。[属扩张与野素](FERMAT_PURE_GENUS_FIELDS_AND_EXPLICIT_NORM_IDEALS.md) · [三中心定理 (15) 及零方向](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md#7-中央中点及固定指标数)

## 3. 若 \(V\) 为整数 \(p\) 次幂

写 \(D^p=V,\ D>0\)。原等式立即给三个新的本原第二情形三元组
\[
                (i^2,-D,-jl),\qquad i=a,b,c.                          \tag{6}
\]
它们两两坐标互素，因为 \(\gcd(D,abc)=1\)。对 \(i=a,b\)，野坐标为 \(-jl\)；对 \(i=c\)，野坐标为 \(c^2\)。在任一本原第二情形解 \((A,B,C)\) 中，若 \(p\mid C\)，则 \(A+C,B+C\) 均为有符号整数 \(p\) 次幂，且 \(p(A+B)\) 也是整数 \(p\) 次幂。这由差幂的线性因子和圆分余因子的互素性以及 \(p\) 处的提升赋值直接得到。[原整数线性因子的证明](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md#1-整数输入与第一层投影)

设 \(q\mid a,\ q\ne p\)。对 (6) 取 \(i=b\)，两个侧和在 \(q\) 的剩余分别为 \(b^2,-D\)，所以 \(b,D\) 均为 \(p\) 次剩余。由原来的 \(a+c\)、\(p(a+b)\) 均为整数 \(p\) 次幂，又得 \(c,p\) 皆为 \(p\) 次剩余。交换 \(a,b\) 得到 \(q\mid b\) 的对应结论。若 \(q\mid c,\ q\ne p\)，原侧和给 \(a,b\) 为 \(p\) 次剩余，而 (6) 取 \(i=a\) 给 \(D\) 为 \(p\) 次剩余。于是有两个原整数排除条件：

* 若某个 \(q\mid ab\) 使 \(p\) 不是 \(\mathbf F_q^\times\) 的 \(p\) 次幂，则 \(V\) 不是有理 \(p\) 次幂。
* 若 \(q\mid a,\ q\nmid b+c\) 或 \(q\mid b,\ q\nmid a+c\)，且 \(q\not\equiv1\bmod p^2\)，则 \(V\) 不是有理 \(p\) 次幂。因为若 \(V=D^p\)，相应比 \(-b/c\) 或 \(-a/c\) 既有精确阶 \(p\)，又是模 \(q\) 的 \(p\) 次幂。

在 \(V=D^p\) 的分支，\(K_{i,2}=\mathbf Q(\sqrt[p]{D/i^2})\)。若其次数为 \(p\)，在 \(q\ne p,\ q\mid jl\) 处，\(D,i\) 均为 \(p\) 次剩余，故有 \(\mathbf Q_q\) 分支；在 \(q\mid i,\ q\ne p\) 处比 \(j/l\) 是当地有理 \(p\) 次幂。在 \(\ell\mid V\) 处，三比的 \(p\) 部分至多为 \(p\)，而非零相位给 \(\nu_\ell\ge2\)，故三比也是当地有理 \(p\) 次幂。在 \(p\) 处 \(i=a,b\) 时 \(D/i^2\) 的有理 \(p\) 次根由对数得到，因 \(v_p(D/i^2-1)=pH-1\)；\(i=c\) 时 \(a/b\) 本身可开 \(p\) 次根。其余地方照旧。该素数次纯域满足上述范数原理：若非平凡，正规闭包为 \(C_p\rtimes(\mathbf Z/p)^\times\)，因为 \([\,\mathbf Q(\mu_p):\mathbf Q\,]=p-1\)。若根域为 \(\mathbf Q\)，结论自动成立。故三条比在二层**都是整体范数**，这也正好与 (2) 中所有 \(w\) 已被 \(p\) 整除吻合。

更高层若根式在有理数中降次，还可计算新增的原坐标检验。取最大 \(r\le n\) 使 \(d_i=D_i^{p^r}\) 有正有理根，置 \(h=n-r\)。在 \(h>0,\ q\ne p,\ q\mid jl\) 有 \(\bar D_i^{p^r}=1\)。设其阶为 \(p^t\)，\(\nu=v_p(q-1)\)。若 \(t=0\)，当地有有理根。若 \(t>0\)，\(T^{p^h}-\bar D_i\) 的每个根都有阶 \(p^{h+t}\)，故全部不分歧因子的剩余次数均为 \(p^{\max(0,h+t-\nu)}\)。因此 \(x_i^k\) 在该处为范数恰当
\[
                       p^{\max(0,h+t-\nu)}\mid k\,v_q(jl).            \tag{7}
\]
单位范数在不分歧扩张中满射。对 \(q\mid iV,\ q\ne p\)，将第 1 节的局部公式应用于实际的 \(D_i,h\) 即可。在 \(p\) 处直接对 \(D_i,h\) 用野素引理，所有层均无障碍。整体化仍成立：对非 \(p\) 次幂的有理数 \(D_i\)，其正实 \(p\) 次根所生成的次数 \(p\) 纯域非正规，故不能包含在阿贝尔圆分域中；于是 \(D_i\) 在 \(\mathbf Q(\mu_{p^h})\) 上不是 \(p\) 次幂，正规闭包群与第 1 节相同。式 (7) 指明降次时需在原坐标素上补哪一项。

[有限域与数位复算](verify_coordinate_norms_in_three_pure_fields.py)独立分解剩余二项式，核对阈值、降次与中点数位。全部排除条件仍容许原方程在其他分解型下成立。
