# 三座纯根式域中范数原像的分母

设 \(a^p+b^p+c^p=0\) 是本原非零整数解，\(p\ge37\)，\(H=v_p(c)\ge3\)。记
\[
 V=i^{2p}-(jl)^p,\quad t_i=jl/i^2,\quad d_i=V/i^{2p}=1-t_i^p,\quad
 K_{i,n}=\mathbf Q(d_i^{1/p^n}),\quad Y=(a/b)^u(b/c)^v ,
\]
其中 \((i,j,l)\) 循环取三组坐标，取实根，并假定 \((u,v)\ne(0,0)\bmod p\)。每个 \(\ell\mid V\) 都与 \(pabc\) 互素。写 \(w=v_\ell(V),\ s=v_p(w),\ \nu=v_p(\ell-1)\)，记 \(r_\ell(Y)\) 为 \(Y\bmod\ell\) 的 \(p\) 部分相对于选定的 \(\zeta\in\mu_p(\mathbf F_\ell)\) 的指数。零相位处记为零。取
\[
 W_n(Y)=\{\ell\mid V:r_\ell(Y)\ne0,\quad s+\nu\le n\}.
 \tag{1}
\]
这里不检验 \(V/\ell^w\) 是否为剩余幂。四个不同方向各有一颗 \(s+\nu\le H\) 的素，五个方向各有一颗 \(s+\nu\le2H\) 的素。非零线性泛函 \(uX+vY'\) 在射影直线上只消去一个方向，故 \(|W_H(Y)|\ge3,\ |W_{2H}(Y)|\ge4\)。这两个下界也可直接从六个二次式的整数差分读出。[方向与差分，第 5 节](FERMAT_SIXTH_DIRECTION_FROM_CONJUGATE_ODD_CHARACTERS.md)

## 1. 每个原像的支撑和单位范数的确切阶

**定理（本稿推导）。** 对任意 \(i,n\) 及 \(\ell\in W_n(Y)\)，若 \(N_{K_{i,n}/\mathbf Q}\beta=Y\)，则在 \(\ell\) 上方 \(\beta\) 同时有正赋值和负赋值。因此在 \(n=H\) 时，每个原像至少在三个不同有理素上有极点，在 \(n=2H\) 时至少四个。这部分允许 \(V\) 是 \(p\) 次幂。

事实上，对 \(K=K_{i,n}\) 的每个完成 \(K_P/\mathbf Q_\ell\)，将赋值正规化为 \(v_P(K_P^\times)=\mathbf Z\)。从 \(p^n v_P(d_i^{1/p^n})=e_P w\) 得 \(p^{n-s}\mid e_P\)（\(n>s\)）。对当地单位 \(b_P\)，其范数的剩余为 \(N_{k_P/\mathbf F_\ell}(\bar b_P)^{e_P}\)，可由乘法作用在整数环模 \(\ell\) 的逐层剩余空间上取行列式得到。在 (1) 的素上这些范数的 \(p\) 部分均为一，乘积不能为 \(Y\bmod\ell\)。又 \(\sum_{P\mid\ell}f_Pv_P(\beta)=v_\ell(Y)=0\)，故两种符号都出现。

令 \(S\) 是 \(abc\) 的有理素支撑，\(\mathcal O_{K,S}^{\times}\) 表示所有 \(S\) 外赋值均零的数。若 \(V\notin\mathbf Q^{\times p}\)，则对每个 \(i\) 和每个 \(n\ge H\)，有
\[
 \operatorname{ord}_{\,\mathbf Q^\times/N_{K_{i,n}/\mathbf Q}\mathcal O_{K_{i,n},S}^{\times}}(t_i)=p .
 \tag{2}
\]
三个 \(t_i\) 的指数向量分别为 \((-2,-1),(1,-1),(1,2)\)，均非零模 \(p\)。下界来自 (1)。为证上界，某个 \(\ell\mid V\) 有 \(p\nmid w\)，故当地分歧指数以及全局次数均为 \(p^n\)。于是 \(N(1-d_i^{1/p^n})=1-d_i=t_i^p\)。对 \(q\notin S\)，实根是 \(q\) 进整的，且所取范数是 \(q\) 单位，所以每个上素处 \(1-d_i^{1/p^n}\) 都是单位。这些原像还逐层范数相容。在 \(H=3\) 时三轴迹定理直接保证 \(V\) 非幂，一般深度则可取非幂最小反例。[三轴迹定理，第 8 节](FERMAT_EISENSTEIN_SUCCESSOR_AND_INERT_PRIMES.md) · [最小反例](FERMAT_SQUARE_TRANSFORM_AND_NONPOWER_REDUCTION.md)

## 2. 第三层两处分支的精确位置

**定理（本稿推导）。** 假定 \(V\notin\mathbf Q^{\times p}\)，且 \(Y\) 确为 \(K_{i,3}\) 的整体元素范数。对每一颗 \(\ell\in W_3(Y)\)，均有 \(s=1,\ \nu=2,\ d_i=e^p\) 于 \(\mathbf Q_\ell\)。写 \(e=\ell^m E,\ m=w/p,\ E\in\mathbf Z_\ell^\times\)。在 \(\mathbf Q_\ell\) 取与相位标记相同的 \(p\) 次单位根 \(\zeta\)。当地的 \(p\) 个上素按
\[
       X^{p^2}-e\zeta^j,\qquad 0\le j<p
\]
编号。任何范数原像的赋值 \(h_j\) 都满足
\[
       \sum_j h_j=0,\qquad \sum_j j h_j\equiv m\,r_\ell(Y)\pmod p .
 \tag{3}
\]
反过来，每组满足 (3) 的整数赋值都可以在当地实现；在所有 \(\ell\in W_3(Y)\) 上的选择还可以同时用同一个整体原像实现。

**证明。** 非零相位素满足 \(\nu\ge2\)。若 \(s=0,\ \nu\le3\)，三个纯塔的第三层均在此完全分歧，单位范数的剩余是 \(p^3\) 次幂，故 \(Y\) 不能是范数。于是 \(s=1,\nu=2\)。若剥去 \(\ell^w\) 的 \(d_i\) 单位部分模 \(\ell\) 非 \(p\) 次幂，前稿当地范数判据也排除 \(Y\)。故可取上述 \(e\)，且 \(p\nmid m\)。这一步只用前稿的局部计算。[三座纯域的当地判据，第 1 节](FERMAT_COORDINATE_NORMS_IN_THE_THREE_PURE_FIELDS.md)

各因子的根 \(\alpha_j\) 具有赋值 \(m/p^2\)，故各自生成完全分歧的 \(p^2\) 次域，且给出全部完成。取整数 \(k,b\) 使 \(km+p^2b=1\)。则 \(\pi_j=\alpha_j^k\ell^b\) 为素元且 \(N(\pi_j)=\ell E^k\zeta^{jk}\)。范数为 \(\ell\) 单位等价于 \(\sum h_j=0\)，此时素元部分的合范数恰为 \(\zeta^{k\sum jh_j}\)。其余单位范数模 \(\ell\) 是 \(p^2\) 次幂。反之，任何剩余为 \(p^2\) 次幂的当地单位都是 \(\mathbf Q_\ell\) 本身的 \(p^2\) 次幂，由 Hensel 引理即得，因而是任一分支的单位范数。因 \(\nu=2\)，此单位子群恰消去剩余的全部 \(p\) 部分。这给出 (3) 和当地充分性。改变 \(e\) 的选择只平移下标，不改变一阶矩，因为零阶和为零。

整体同时实现使用范数一环面的弱逼近。这里正规闭包群是 \(C_{p^3}\rtimes(\mathbf Z/p^3)^\times\)：有一颗 \(p\nmid w\) 的非野素在加入圆分根后仍给完全次数。补群固定所取实根。此群的 Schur 乘子为零（循环核的二阶同调为零，循环商的二阶同调为零，商在核上的作用含有 \(-1\)，故混合的一阶同调也为零）。补群的字符可沿商映射延拓，因此 Hoshi–Yamasaki 命题 3.1 给出范数一环面的弱逼近。取任一整体原像，逐地除入已选当地原像便得到范数一环面的当地元素。弱逼近使修正后的整体原像具有同一组离散赋值。[Hoshi–Yamasaki，命题 3.1 与其后推论](https://arxiv.org/pdf/2503.14365#page=5)

## 3. 只计 \(V\) 支撑时的最小分母

仍在第 2 节假设下。对 \(\beta\in K_{i,3}^\times\)，令 \(D_V(\beta)\) 为仅用 \(V\) 的素因子构成、使 \(D_V(\beta)\beta\) 在 \(V\) 上方处处整的最小正整数。则
\[
       \min_{N\beta=Y}D_V(\beta)=\prod_{\ell\in W_3(Y)}\ell .
 \tag{4}
\]
在 \(\ell\in W_3(Y)\) 上，可只取 \(h_0=-1,\ h_{m r_\ell(Y)\bmod p}=1\)，其余为零，从而只需一个简单极点和一个简单零点。对 \(\ell\mid V\) 且 \(\ell\notin W_3(Y)\)，总可在所有分支取单位原像。为见此，在最大不分歧扩张中单位部分有 \(p^3\) 次根，故各分支的分歧指数恰为 \(e_P=p^{\max(3-s,0)}\)（分母给下界，去掉单位后开素元根给上界）。当地单位范数的剩余像为 \((\mathbf F_\ell^\times)^{e_P}\)，因为有限域范数满射；主单位也在像中，因为各个分支次数的素因子可能含有 \(\ell\) 时仍可先用不分歧部分的单位范数满射，再用温和全分歧部分的 \(e_P\) 次幂。具体地，\(K_P\) 含有剩余次数为 \(f_P\) 的最大不分歧子域，\(1+\mathfrak m\) 上升 \(e_P\) 次幂为自同构。因而若相位为零或 \(3<s+\nu\)，单位像含 \(Y\)。再用第 2 节的弱逼近同时指定所有 \(\ell\mid V\) 的赋值。第 1 节迫使任何分母包含 (4) 的每个素，故等式成立。式 (4) 不控制 \(V\) 外的分母。

特别地，\(H=3\) 时任一非平凡 \(Y\) 若为第三层范数，其最小 \(V\) 分母至少为 \(\prod_{j=1}^3(6jp^2+1)\)，因为其中有三个不同奇素均为 \(1\bmod 3p^2\)。原方程给出的 \(t_i^p\) 有 \(S\) 单位原像。要由 (2) 导出全局矛盾，还须对 \(t_i\) 本身取得一个 \(S\) 单位原像，或对一个已知整体原像证明小于 (4) 的 \(V\) 分母。

## 4. 任意层的精确分母与可取单位原像的全部指数

**定理（本稿推导）。** 设 \(V\notin\mathbf Q^{\times p}\)。对任意 \(n\ge1\)，只要 \(Y\) 是 \(K_{i,n}\) 的整体元素范数，就有
\[
 \min_{N\beta=Y}D_V(\beta)=\prod_{\ell\in W_n(Y)}\ell .
 \tag{5}
\]
即使层数和原素重数任意大，每个必出现的有理素都只需一个简单极点和一个简单零点。这里也允许 \((u,v)=(0,0)\bmod p\)，此时右侧是空积。

**证明。** 固定 \(\ell\in W_n(Y)\)，置 \(k=\mathbf Q_\ell,\ w=p^s m,\ e=p^{n-s}\)，并把 \(d_i=\ell^w\epsilon\) 的单位部分记为 \(\epsilon\)。由整体范数的当地必要判据，\(s\ge1\)，且 \(\bar\epsilon\) 在 \(\mathbf F_\ell^\times\) 是 \(p\) 次幂。记 \(\bar\epsilon\) 的 \(p\) 部分的阶为 \(p^b\)，所以 \(0\le b\le\nu-1\)。以下构造同一不分歧域 \(U/k\) 中的两个 \(p^s\) 次根 \(A_0,A_1\) 使
\[
 k(A_0)=k(A_1)=U,\qquad A_0^{p^s}=A_1^{p^s}=\epsilon,\qquad
 N_{U/k}(A_1/A_0)=\zeta^{m r_\ell(Y)} .
 \tag{6}
\]
若 \(b=0\)，取 \(U=k\)，因 \(\epsilon\) 的剩余阶素于 \(p\)，在 \(k\) 中有 \(p^s\) 次根。将此根乘以 \(\zeta^{m r_\ell(Y)}\) 即得另一个。若 \(b>0\)，令 \(d=\max(s+b-\nu,0)\)，\(U/k\) 为次数 \(p^d\) 的不分歧扩张。每个所需根的 \(p\) 部分都有精确阶 \(p^{s+b}\)，其余部分可在 \(k\) 开根，故任取一根均生成 \(U\)。\(U\) 包含 \(\mu_{p^s}\)，而 \(N_{U/k}\) 在这些单位根上的指数为 \((\ell^{p^d}-1)/(\ell-1)\)，其 \(p\) 赋值为 \(d\)。由于 \(s-d=\min(s,\nu-b)\ge1\)，该范数像包含 \(\mu_p\)。选择 \(\eta\in\mu_{p^s}\) 具有所需范数，再取 \(A_1=A_0\eta\)，即得 (6)。两根的 \(k\)-范数不同，故它们分属不同 Frobenius 轨道。

在这两个分支取 \(\alpha_j^e=\ell^m A_j\)，则 \(\alpha_j^{p^n}=d_i\)，且 \(k(\alpha_j)/U\) 完全分歧、次数为 \(e\)，因为 \(p\nmid m\)。\(A_j=\ell^{-m}\alpha_j^e\) 还保证两分支是 \(K_{i,n}\) 的不同完成。取 \(h m+e v=1\)，两处分支素元 \(\pi_j=\alpha_j^h\ell^v\) 的相对范数为 \(\ell A_j^h\)。由 (6)，一个简单零点与一个简单极点的合范数正是
\[
       N_{k(\alpha_1)/k}(\pi_1)/N_{k(\alpha_0)/k}(\pi_0)
       =\zeta^{m h r_\ell(Y)}=\zeta^{r_\ell(Y)} .
\]
去掉这个单位根后，目标剩余的阶素于 \(p\)，而主单位在 \(k\) 亦可任意次开 \(p\) 幂根。这些因子可用当地单位原像补回，例如取 \(k\) 中的 \([k(\alpha_0):k]\) 次根，该次数为 \(e[U:k]\)，是 \(p\) 的幂。

对 \(\ell\mid V,\ \ell\notin W_n(Y)\)，第 3 节的单位范数证明逐字适用于分歧指数 \(p^{\max(n-s,0)}\)，可令所有分支的赋值为零。最后在所有 \(\ell\mid V\) 上同时使用范数一环面的弱逼近，得到一组整体原像实现这些赋值。第 1 节的下界便给出 (5)。[各层弱逼近的证明，第 1 节](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

写 \(U_V(K)=\{\beta\in K^\times:v_P(\beta)=0\ \text{对所有 }P\mid V\}\)，并置 \(C_n\) 为所有 \(s_\ell+\nu_\ell\le n\) 的非零相位方向的 \(\mathbf F_p\) 张成空间。则
\[
  Y\in N_{K_{i,n}/\mathbf Q}U_V(K_{i,n})
       \quad\Longleftrightarrow\quad (u,v)\bmod p\ \in C_n^\perp .
 \tag{7}
\]
右侧等价于 \(W_n(Y)=\varnothing\)。若成立，各个 \(V\) 素均有单位原像；原三塔范数判据保证其余各处的元素范数条件，总范数原理及 (5) 给出整体结论。反向蕴含直接由第 1 节得到。故在每个 \(n\ge H\)，\(\Gamma\) 模这些范数之商都恰为 \((\mathbf Z/p)^2\)，三座原域给同一商。若以 \(B_n\subset C_n\) 记还需检验去素余因子的原元素范数方向空间，则齐次坐标比中「是元素范数」模「在 \(V\) 的全部上素可取单位原像」的群恰有阶 \(p^{\dim C_n-\dim B_n}\)。这量化了去掉分母限制究竟能多得到哪些范数。[元素范数的全部齐次指数，式 (3b)](FERMAT_COORDINATE_NORMS_IN_THE_THREE_PURE_FIELDS.md) · [有限群与分支公式复算](verify_unit_norm_branch_moments.py)
