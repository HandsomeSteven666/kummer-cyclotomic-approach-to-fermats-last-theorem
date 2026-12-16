# 同一对归一化根域中的两个范数阶

设 \(p\ge5\) 为素数，\(i,j,l\) 是同一本原非零费马整数点的三个坐标，\(i^p+j^p+l^p=0\)。写
\[
 R=j/i,\quad r=R^p,\quad
 V=i^{2p}+i^pj^p+j^{2p},\quad d_i=V/i^{2p}=1+r+r^2,\quad d_j=V/j^{2p}.
\]
假设有 \(q_0\ne p\) 整除 \(V\) 且 \(p\nmid v_{q_0}(V)\)。第二情形及经已有小阶排除后的第一情形，都可以在各自情形内选取 \(V\) 非幂的点，满足这项假设。若另有相位或重数要求，须在同一个点上验证。[非幂点的下降及其适用范围](FERMAT_SQUARE_TRANSFORM_AND_NONPOWER_REDUCTION.md)

令 \(m=p^n,\ D_{i,n}=\mathbf Q(d_i^{1/m})\)，实根一律取有符号根。将两种归一化合成，置
\[
 E_n=D_{i,n}D_{j,n},\qquad F_n=\mathbf Q(R^{1/p^{n-1}}).
\]
由 \(d_i/d_j=R^{2p}\) 以及二与 \(p\) 互素得 \(E_n=F_n(d_i^{1/m})=F_n(d_j^{1/m})\)。\(q_0\) 与全部坐标互素，在 \(F_n\) 不分歧，故指定根的赋值分母给 \([E_n:F_n]=m\)。每个 \(D\) 都与 \(F_n\) 线性无交，在指定的当地分支上仍可使用整个二项式。[三种归一化的实根之比，§5](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

## 1. 两个实际有理数的全部整体范数关系【本稿推导】

写 \(R=S^{p^e}\)，其中 \(S\in\mathbf Q^\times,\ e\) 最大。因为 \(R\ne\pm1\)，\(e\) 存在。在每个 \(q\mid V,\ q\ne p\)，定义
\[
 k_q=v_p(v_q V),\qquad h_q=v_p(q-1),\qquad
 \delta_q=v_p(\operatorname{ord}_q S).
\]
此处 \(R^p\) 在 \(q\ne3\) 的剩余阶为三，在 \(q=3\) 为一，故 \(0\le\delta_q\le e+1\)。定义两个整数
\[
 K=\min_{\delta_q=e+1}(k_q+h_q),\qquad
 J=\min_{\delta_q>0}(k_q+h_q+e+1-\delta_q).
                                                               \tag{1}
\]
其指标均取上列 \(q\)。两个最小值均有限，且 \(J\le K\)。对于全部整数 \(s,u\) 有
\[
 d_i^s R^u\in N_{E_n/\mathbf Q}E_n^\times
 \quad\Longleftrightarrow\quad
 p^{(n-J)_+}\mid s,\qquad
 \big(n<K\ \text{或}\ p\mid u\big).                                \tag{2}
\]
所以同一范数商中的两类独立生成 \(C_{p^{(n-J)_+}}\times C_{p^{\mathbf1_{n\ge K}}}\)，其中 \(C_1\) 为平凡群。\(d_j\) 代 \(d_i\) 也成立，因为 \(d_i/d_j=R^{2p}\) 在每层都是范数。若 \(R\) 非有理 \(p\) 次幂，则 \(e=0,\ J=K\)。此时在第 \(K\) 层，\(d_i,d_j\) 都仍有范数原像，\(R\) 的类已恰有阶 \(p\)；到 \(K+1\) 层，\(d_i\) 和 \(R\) 的类各有阶 \(p\) 且独立。

**有限性。** \(\Phi_{3p}(j,i)=V/(j^2+ij+i^2)>p\)，因为以 \(H=\max(|i|,|j|)\ge2\) 计，\(V\ge3H^{2p}/4,\ j^2+ij+i^2\le3H^2\)。三不整除这个圆分值：三进单位模三只可能为 \(\pm1\)，在特征三 \(\Phi_{3p}\) 的根为本原 \(p\) 次根；若一个坐标被三整除，则由互素性直接排除。素数 \(p\) 的贡献至多一次；若 \(p\mid\Phi_{3p}(j,i)\)，比值模 \(p\) 的阶恰为三，提升指数给 \(v_p(j^{3p}-i^{3p})-v_p(j^3-i^3)=1\)，而分子分母之比为 \(\Phi_p(j,i)\Phi_{3p}(j,i)\)。故有 \(q\nmid3p\) 使 \(R\bmod q\) 恰有阶 \(3p\)，即 \(\delta_q=e+1\)。

**归一化的 \(V\)。** 对所有整数 \(s\) 有
\[
 d_i^s\in N_{E_n/\mathbf Q}E_n^\times
            \quad\Longleftrightarrow\quad d_i^s\in N_{F_n/\mathbf Q}F_n^\times
            \quad\Longleftrightarrow\quad p^{(n-J)_+}\mid s .         \tag{3}
\]
在 \(q\mid V,\ q\ne p\)，\(F_n\) 在该处不分歧。若 \(\delta_q=0\)，\(S\) 有有理当地的任意 \(p\) 幂次根，故有一次分支。若 \(\delta_q>0\)，取 \(D=(n-1-e)_+\)；\(F_n=\mathbf Q(S^{1/p^D})\)（\(D=0\) 时为 \(\mathbf Q\)）。各当地根的剩余阶的 \(p\) 部分为 \(p^{D+\delta_q}\)。它们生成同一不分歧域，次数为 \(f=p^{(D+\delta_q-h_q)_+}\)，来自 \(v_p(q^f-1)=h_q+v_p(f)\)。有一次分支时以下取 \(f=1\)。因此 \(F_n\) 对 \(d_i^s\) 的当地要求是 \(f\mid s\,v_q(V)\)，合并即给 (3) 的整除条件。这里 \(\delta_q\le h_q\)，所以 \(n\le e+1\) 时该处无约束。

在该素另选 \(D_{i,n}\) 的一支 \(B\)，使 \(d_i\) 是 \(B/\mathbf Q_q\) 的元素范数。具体地，先剥去 \(d_i\) 在 \(\mathbf Q_q^\times\) 中最多的 \(p^t\) 次幂，截断于 \(t=n\)，再取剩余不可约二项式的一根；根的范数的 \(p^t\) 次幂正是 \(d_i\)。对选定的非分歧 \(F_n\) 分支 \(U\)，局部范数限制定理给
\(N_{BU}=N_B\cap N_U\)。这是因为在共同 Galois 覆盖中 \(U\) 的固定子群包含交换子群。全局线性无交保证所选 \(BU\) 是 \(E_n\) 的真实分支。因此通过 \(f\) 的整除条件已经足以在 \(E_n\) 取到 \(d_i^s\) 的一个当地原像。[局部交公式的证明，§3](FERMAT_REVERSING_THE_NORM_TARGET_AND_TWO_PRIMES_CERTIFYING_ALL_CONSTANT_DIRECTIONS.md) · [局部范数限制定理](https://kskedlaya.org/cft/sec_localrecip.html)

若 \(q\mid i,\ q\ne p\)，则 \(d_j=1-(il/j^2)^p\equiv1\bmod q\)，可在 \(F_n\) 的任意当地支上对 \(d_j\) 取一次分支。此处 \(d_i=d_jR^{2p}\)，\(R\) 是 \(F_n\) 的整体范数（取 \(S^{1/p^D}\) 的范数的 \(p^e\) 次幂），主单位也可在每个此处的 \(p\) 幂次数合成代数中取合范数，例如从底域取所需次数的根。若 \(q\mid j\)，改用 \(d_i\equiv1\bmod q\)；若 \(q\mid l\)，同一同余成立。其余 \(q\nmid pVijl\) 上各域不分歧，目标是单位。在 \(p\) 处任意有理实根式合成域的合范数满射，实位有实嵌入。由实根式合成域的 Hasse 范数原理整体化，得到 (3)。这一步用到真正的第三个坐标，因为坐标素上的 \(d_j=1-(il/j^2)^p\) 同时选择了另一种归一化。[有理实根式域的局部满射与整体判据，§1](FERMAT_NORMS_AFTER_ADJOINING_A_COORDINATE_ROOT.md)

**坐标比。** 在 \(q\mid V\) 且 \(\delta_q=e+1\) 时，\(R\) 的剩余阶含恰好一个 \(p\)。每个 \(F_n\) 完成都含 \(\mu_m\)：若 \(n\le e+1\) 这已在底域中成立，否则 \(S\) 的根具有剩余阶的 \(p\) 部分 \(p^n\)。所以 \(E_n\) 的各当地分支都给相同的 Galois 完成。其驯分歧指数是 \(p^{(n-k_q)_+}\)，这可在最大不分歧扩张上除去单位，只算素元幂的分母。单位范数的剩余像为 \((\mathbf F_q^\times)^{p^{(n-k_q)_+}}\)。故 \(R\) 恰在 \(n\ge k_q+h_q\) 时失败，而 \(R^p\) 始终通过。若 \(\delta_q<e+1\)，\(R\) 在底域已可开任意 \(p\) 幂次根。其余素与 (3) 同理，尤其 \(q\mid ij\) 可使用另一归一化或 \(d_i\) 的当地一次分支。于是 \(R\) 的阶如 (2)。若 \(d_i^sR^u\) 为范数，先范到 \(F_n\)，由于 \(R\in N_{F_n}\)，(3) 迫使 \(d_i^s\in N_{E_n}\)；除去它再用 \(R\) 的阶。反向用范数的乘法性。

第二情形 \(H=v_p(c)\ge3,\ p\ge59\) 时，四个不同相位方向上已有 \(k_q+h_q\le H\) 的素。对每个指定的 \(j/i\)，其中至多一个方向消去它的相位，所以 (1) 给全部三对的 \(J\le K\le H\)。若 \(p\nmid H\)，每个涉及 \(c\) 的比值都不是有理 \(p\) 次幂；尤其 \(H=3\) 时两对都满足 \(J=K\)。[四个有界的不同方向，式 (7)](FERMAT_SIXTH_DIRECTION_FROM_CONJUGATE_ODD_CHARACTERS.md)

## 2. 不添任何常数根的两素检验【本稿推导】

设 \(\ell_1,\ell_2\mid V,\ \ell_i\nmid6p\)，均为非零相位素，即三种坐标比在该素至少一种剩余阶含 \(p\)。对每颗素，三个无序坐标对中至多一对的剩余阶素于 \(p\)：三个循环比的相位之和为零，两个为零会迫使第三个也为零。故存在同一对 \(i,j\)，使 \(R\) 在两处的剩余阶都含 \(p\)。若两处对二、三的 \(p\) 次剩余字符独立且 \(k_{\ell_1}=k_{\ell_2}=D\)，则对全部 \(n>D\)，有
\[
 2^u3^v\in N_{E_n/\mathbf Q}E_n^\times
       \ \Longrightarrow\ p^{\min(n-D,h_{\ell_1},h_{\ell_2})}\mid u,v.
                                                                    \tag{4}
\]
对所选的两对当地分支，§1 的单位范数公式给剩余幂条件，其两行离散对数矩阵模 \(p\) 可逆，在 \(\mathbf Z_p\) 上仍可逆。这就证明 (4)，不论两颗 \(\ell_i-1\) 的 \(p\) 赋值是否大于 \(D\)。上一稿中单根域允许用不同分支的分母抵消；本式在一对由原坐标给定的归一化根域的合成中，连分式原像都能排除。相位与二、三字符的独立性都必须来自同一个点。[实际两见证的第一情形配置](FERMAT_INDEPENDENT_FROBENIUS_READINGS_AT_THE_CRITICAL_PRIMES_OF_V.md) · [两种情形中二与三整除不同坐标的配置，§4](FERMAT_THE_THREE_POWER_DIFFERENCES_AND_THE_THREE_MIDPOINT_SUMS_AT_V.md)

## 3. 同时使用 \(V\) 与中点 \(W_i\) 的实根域【本稿推导】

置 \(t=jl/i^2,\ W_i=i^{2p}+(jl)^p,\ X=V/W_i=(1-t^p)/(1+t^p)\)。仍假设 \(V\) 有上述 \(q_0\)，并设 \(t\notin\mathbf Q^{\times p}\)。后一假设例如在第二情形 \(p\nmid v_p(c)\) 时对三个轴同时成立。对
\[
 B_n=\mathbf Q(\theta_n),\quad \theta_n^m=X,\qquad
 U_n=B_n(t^{1/p^{n-1}})
\]
定义 \(K'=\min_q(v_p(|v_q X|)+v_p(q-1))\)，其中 \(q\ne p\) 遍历 \(V W_i\) 的素因子，且 \(t\bmod q\) 的阶被 \(p\) 整除。分子、分母互素，故 \(|v_q X|\) 是相应的实际重数。该集合非空，因为 \(\Phi_p(i^2,jl)\) 及 \(\Phi_p(i^2,-jl)\) 均大于 \(p\)，其中的非野素分别给 \(t\) 的阶 \(p,2p\)。则
\[
   \langle[X],[t]\rangle
     \simeq C_{p^{(n-K')_+}}\times C_{p^{\mathbf1_{n\ge K'}}}
       \quad\text{于 }\mathbf Q^\times/N_{U_n/\mathbf Q}U_n^\times .    \tag{5}
\]
这里同构所指的是左侧生成的子群，两因子按所列顺序对应 \(X,t\)。证明可在 §1 的逐素论证中以 \(X,t\) 代 \(d_i,R\)。在 \(VW_i\) 的素处 \(t^p\) 为 \(1\) 或 \(-1\)，非零相位的剩余阶中都只有一个 \(p\) 因子。\(q_0\) 与 \(t\) 无关且 \(V,W_i\) 互素，所以相对次数仍为 \(m\)。在 \(t\) 的零、极点 \(X\equiv1\) 或 \(-1\) 模 \(q\)，有当地一次分支；这也包含二。其它无分歧处及野素与 §1 相同，给 (5)。

在单根域 \(B_n\) 中，下列原像由归一化直接给出，沿各层的相对范数相容：
\[
 N_{B_n/\mathbf Q}(1+\theta_n)=\frac{2i^{2p}}{W_i},\qquad
 N_{B_n/\mathbf Q}\!\left(\frac{1-\theta_n}{1+\theta_n}\right)=t^p.
\]
所以在这个单根域，\(V/i^{2p},W_i/i^{2p},2\) 三个有理数在范数商中为同一个类。由 (5)，\(t^p\) 在加入坐标根的 \(U_n\) 中也仍为范数，而 \(t\) 在确切的 \(K'\) 层失败。对[由二的非剩余迫出的外部原始素，式 (1)](FERMAT_TRANSFER_OF_TWO_TO_PRIMITIVE_PRIMES_OF_THE_OPPOSITE_SIGN.md)，每个这样的 \(r_2\) 都给 \(K'\le v_p(r_2-1)\)。特别 \(p\Vert r_2-1\) 时连首层 \(B_1\) 已排除 \(t\)。这项首层条件取决于真实的外部素，不假定它总有最小分裂深度。

[两个范数阶的局部独立复算](verify_two_normalizations_and_opposite_primitive_primes.py)
