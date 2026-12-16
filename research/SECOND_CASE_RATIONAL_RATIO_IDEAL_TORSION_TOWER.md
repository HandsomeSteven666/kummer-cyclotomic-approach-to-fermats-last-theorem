# 第二情形有理比值根域中的指定理想与挠类

后续[权重一的循环字符](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)利用经典素因子同余无条件排除 \(v_p(c)=2\)。本页的范数相容指定提升、余因子公式与循环商仍适用于各自所列前提。

对原非高根理想 \(I_q\)，次数为 \(p\) 的域 \(K(\sqrt[p]{\zeta_p^q b/a})\) 给出保重数的指定提升。提升类的阶整除 \(p^2\)，更高根域中的同一公式与范数相容。余因子的显式普通 Artin 值和不分歧 Heisenberg 扩张共同给出一个底域限制。若 \(v_p(c)=2\)，全部原非高根理想的类在 \(K\) 的类群中均不可被 \(p\) 整除，且 \(p\) 必整除实子域类数。

## 1. 整数输入与局部幂

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 是假想本原整数解，\(p\mid c\)，\(h=v_p(c)\ge2\)。记
\[
 s=a+b,\qquad A=a+c=m^p,\quad B=b+c=v^p,\quad ps=n^p,\quad R=|c/n|.
\]
在 \(K=\mathbb Q(\zeta_p)\) 中置 \(z_q=\zeta_p^q,\ \lambda_q=1-z_q,\ \beta_q=(a+z_qb)/\lambda_q\)。有 \((\beta_q)=I_q^p\)，\(N_{K/\mathbb Q}I_q=R\)。在 \(I_q\) 的每颗素上，\(a,b,c\) 的相位满足 \(-a/b\equiv z_q\)，原重数为 \(w=v_{\mathfrak q}(c)\)。利用 \(a\equiv m^p,\ b\equiv v^p\)，得到 \((-m/v)^p\equiv z_q\)，且下方有理素数 \(\ell\equiv1\bmod p^2\)。这些输入的核对见[共同提升与整数幂](SECOND_CASE_BARLOW_BICYCLIC_REAL_TRANSFER.md)和[非高根理想的准确重数](SECOND_CASE_BARLOW_CENTRAL_UNRAMIFIED_LIFT.md#1-输入与记号)。

还需 \(a,b\in\mathbb Q_p^{\times p^2}\) 及 \(mv\in\mathbb Q_p^{\times p}\)。由上面的分裂性，\(R\equiv1\bmod p^2\)。因为 \(v_p(s)=ph-1\)，在 \(b=s-a\) 展开得 \(R^p=(a^p+b^p)/(ps)\equiv a^{p-1}\bmod p^3\)。交换 \(a,b\) 同理。故 \(a,b\) 的主单位部分均在 \(1+p^3\mathbb Z_p\)，是 \(p^2\) 次幂。又 \((mv)^p=ab+c(s+c)\)，附加项的 \(p\) 深度至少 \(2h\)，从而 \((mv)^p\) 本身为 \(p^2\) 次幂。因 \(\mathbb Q_p\) 中无非平凡 \(p\) 次单位根，\(mv\) 为 \(p\) 次幂。

## 2. 所有层的指定提升和阶界

对 \(q\ne0\bmod p\) 和 \(j\ge1\) 置
\[
 Z_{q,j}^{p^j}=z_q\,b/a,\qquad L_{q,j}=K(Z_{q,j}),\qquad Z_{q,j+1}^p=Z_{q,j}.
\]
由 \(\beta_q\) 在 \(p\) 处为单位，
\[
               1+z_q b/a=\lambda_q\beta_q/a
\]
在 \(K\) 的 \(p\) 上赋值恰为一。对 \(1+Z_{q,j}\) 的多项式 \((X-1)^{p^j}-z_q b/a\) 应用 Eisenstein 判据，所以 \([L_{q,j}:K]=p^j\)，\(p\) 上唯一素 \(\mathfrak P_{q,j}\) 全分歧，\(1+Z_{q,j}\) 是该处均匀化元。

记 \(\mathfrak A_{q,j}\) 为满足 \(\mathfrak A_{q,j}^{p^j}=(a)O_{L_{q,j}}\) 的整理想。它存在，因为在 \(a\) 的支撑上 \(b\) 为单位，而 \(p^j v_{\mathfrak P}(Z_{q,j})=-v_{\mathfrak P}(a)\)。在这些素处 \(1+Z_{q,j}\) 具有同样的极点。\(b\) 的支撑上 \(1+Z_{q,j}\) 是单位。

在 \(I_q\) 的每颗素上，用 \(Z_{q,j}\equiv-1\) 指定唯一的 \(L_{q,j}\) 上方素。即使底域素未在整层完全分裂，\(-1\) 也是方程的简单剩余根，故这颗素的相对剩余次数和分歧指数均为一。用 \(I_q\) 的原重数得到 \(\mathfrak I_{q,j}\)。范数 \(N_{L_{q,j}/K}(1+Z_{q,j})=\lambda_q\beta_q/a\) 给出该指定素上的赋值 \(p w\)。全局理想式为
\[
 \begin{split}
      (1+Z_{q,j})&=\mathfrak P_{q,j}\,\mathfrak I_{q,j}^{\,p}\,\mathfrak A_{q,j}^{-1},\\
      N_{L_{q,j}/K}\mathfrak I_{q,j}&=I_q,\\
      p[\mathfrak I_{q,j}]&=[\mathfrak A_{q,j}]-[\mathfrak P_{q,j}],
      \qquad p^{j+1}[\mathfrak I_{q,j}]=0 .
 \end{split}
 \tag{1}
\]
最后一式使用 \(\mathfrak P_{q,j}^{p^j}=(\lambda_q)O_{L_{q,j}}\)。三个理想 \(\mathfrak I_{q,j},\mathfrak A_{q,j},\mathfrak P_{q,j}\) 都按范数下推到前一层的对应理想。对 \(\mathfrak I\) 继续用 \(Z=-1\) 的简单根，对 \(\mathfrak A\) 取范数后比较 \(p^{j+1}\) 次幂，对 \(\mathfrak P\) 用全分歧。

在第一层 \(L_{q,1}/K\) 是循环 \(p\) 次。记 \(\tau(Z_{q,1})=\zeta_pZ_{q,1}\)。式 (1) 右侧的两类均不变，所以 \(p(\tau-1)[\mathfrak I_{q,1}]=0\)。对 \(\mathfrak I_{q,1}\)，全部分支之和是 \(I_q\) 的完整延拓。将 \(\sum_{i=0}^{p-1}\tau^i\) 在 \(\tau-1\) 展开，得到
\[
 (\tau-1)^{p-1}[\mathfrak I_{q,1}]
 =\operatorname{ext}_{L_{q,1}/K}[I_q]-[\mathfrak A_{q,1}]+[\mathfrak P_{q,1}].
 \tag{2}
\]
式 (2) 将最高群环差值写成原类的延拓与两个显式不变类之差。

## 3. 同一小域中其他标签的理想等式

固定目标标签 \(r\ne0\bmod p\)，简写 \(L=L_{r,1}\)、\(Z=Z_{r,1}\)、\(\mathfrak I=\mathfrak I_{r,1}\)，记 \(u=-m/v\)。取 \(2\le k\le p-1\) 并置 \(q=r/k\bmod p\)。另外允许 \(k=1+p^2\)，对应 \(q=r\)。定义
\[
 F_k=v^{k-1}Z+(-m)^{k-1},\qquad G_k=F_k/(1+Z).
\]
在 \(I_q\) 上取 \(Z\equiv-u^{k-1}\) 的唯一分支，以实际重数得 \(\mathfrak J_k\)。该分支有相对次数一，因为它来自一个简单有理剩余根。其余 \(c\) 上的标签与 \(F_k\) 互素。核对如下。记 \(x=-a/b\) 及 \(T=-A/B=u^p\)。在 \(c\) 的 \(p\) 外支撑上 \(T\equiv x\)。有
\[
 N_{L/K}(Z+u^{k-1})=T^{k-1}-z_r/x .
\]
约化为零当且仅当 \(x^k=z_r\)，即 \(x=z_q\)。在 \(I_q\) 上 \(v_{\mathfrak q}(x-z_q)=p w\)。另一方面，\(T-x=c(a-b)/(bB)\) 的赋值是 \(w\)，而 \(k-1\) 是当地单位。对普通 \(k\) 使用 \(\ell\equiv1\bmod p^2\)，对 \(k=1+p^2\) 直接用 \(\ell\ne p\)。因此 \(T^{k-1}-x^{k-1}\) 恰有阶 \(w\)，范数也恰有阶 \(w\)，给出原重数。

记 \(\mathfrak H\) 为满足 \(\mathfrak H^p=(mv)O_L\) 的整理想。它存在，因为 \(v\mid a,\ m\mid b\)，且在相应支撑上 \(v_\ell(v)=v_\ell(a),\ v_\ell(m)=v_\ell(b)\)。后一等式由费马分解及线性和的 \(p\) 外互素得到。例如 \(\ell\mid v\) 时 \(v_\ell(b+c)=p v_\ell(a)\)，从 \(v^p=b+c\) 即得。

在 \(a\) 上的素处，\(Z\) 具有极点，而 \(m\) 为单位。若 \(v\) 是单位，\(F_k\) 和 \(1+Z\) 有同阶极点。若 \(\ell\mid v\)，则 \(v^{k-1}Z\) 为正赋值，\(F_k\) 为单位，商 \(G_k\) 贡献 \((v)\) 的 \(p\) 次根理想。在 \(b\) 上方，\(1+Z\) 为单位，只有当 \(\ell\mid m\) 时 \(F_k\) 才贡献 \((m)\) 的 \(p\) 次根理想。其赋值来自 \(Z\)，因为 \(m^{k-1}\) 的赋值严格更高。在 \(p\) 处 \(u\in1+p\mathbb Z_p\)，故 \(F_k\) 和 \(1+Z\) 都有赋值一。

综上有唯一的余因子整理想 \(\mathfrak C_k\)，与 \(pabc\) 互素，满足
\[
 \begin{gathered}
 (G_k)=\mathfrak H\,\mathfrak J_k\,\mathfrak C_k\,\mathfrak I^{-p},
 \qquad N_{L/K}\mathfrak J_k=I_q,\qquad N_{L/K}\mathfrak H=(mv),\\
 [\mathfrak J_k]+[\mathfrak C_k]=p[\mathfrak I]-[\mathfrak H].
 \tag{3}
 \end{gathered}
\]
右侧独立于 \(k\)，在普通类群中被 \(p\) 消去。对 \(k=1+p^2\)，\(u^{k-1}=1\) 在 \(I_r\) 的剩余域成立，所以 \(\mathfrak J_k=\mathfrak I\)。此时 \([\mathfrak C_k]=(p-1)[\mathfrak I]-[\mathfrak H]\)，尤其 \(p^2[\mathfrak C_k]=0\)。式 (3) 给出任意阶普通 Artin 字符的比较。两条 \(k\) 的等式相减时，两个公共挠类都相消。

扩张 \(L(\sqrt[p]{mv})/L\) 处处不分歧，在 \(p\) 处分裂，并使 \(\mathfrak H\) 主化。在 \(p\) 处用第 1 节，在其他有限素处用 \(\mathfrak H^p=(mv)O_L\)。这还给一个普通 Artin 字符。此域中的主化只用于高支撑修正项 \(\mathfrak H\)。

### 余因子之间的固定公因子

对 \(2\le k<l\le p-1\) 置
\[
 R_{r,k,l}=\operatorname{Res}_{T}\big(
 T^{l-k}-1,\ (z_r-T^k)^p-(1+T)^p(1-T^{p(k-1)})\big).
 \tag{4}
\]
\(R_{r,k,l}\in O_K\setminus\{0\}\)，且 \(\gcd(\mathfrak C_k,\mathfrak C_l)\mid R_{r,k,l}O_L\)。证明是在共同素处令 \(w\) 为两个重数的较小值。由于该处 \(abc m v\) 都是单位，\(F_k,F_l\equiv0\bmod\mathfrak P^w\) 给 \(u^{l-k}=1,\ Z=-u^{k-1}\) 模 \(\mathfrak P^w\)。取 \(T=u^p\)，得 \(T^{l-k}=1,\ x=z_r/T^{k-1}\) 模 \(\mathfrak P^w\)。费马式及 \(T=-A/B\) 给特征零恒等式 \((x-T)^p=(1+T)^p(x^p-1)\)。代回即得到 (4) 的第二个多项式同样模 \(\mathfrak P^w\) 消失。结式的 Bézout 恒等式保留 \(w\)。

若 (4) 的两个多项式在特征零有共同根 \(\theta\)，则 \(\theta\) 为阶整除 \(l-k<p\) 的单位根，\((z_r-\theta^k)^p\) 属于 \(\mathbb Q(\theta)\)。因圆分导子互素，可固定 \(\theta\) 而遍历 \(z_r\) 的所有 \(p-1\) 个共轭。这样从 \(\theta^k\) 到这至少四个不同单位圆点的距离都相等。两个不同圆至多交于两点，且 \(\theta^k\ne0\)，矛盾。这就给出只依赖标签与 \(p\) 的有理整数界 \(\lvert N_{K/\mathbb Q}R_{r,k,l}\rvert\)，无需从理想中先删除例外重数。

## 4. 同一小域上的不分歧 Heisenberg 扩张

沿用 \(L=L_{r,1},Z=Z_{r,1}\)，写 \(z=z_r\)。取 \(\xi^p=z\)，\(M=L(\xi)\)，设 \(f=\beta_{-r}/a\)。\(M/L\) 在 \(p\) 外不分歧，且在 \(p\) 完全分裂，因为 \(L\) 在 \(p\) 处的完备化已经含 \(\xi\)，这用 \(a,b\) 的局部开根。\(L(\sqrt[p]{f})/L\) 也处处不分歧并在 \(p\) 处分裂，因为 \((f)\) 在 \(L\) 是 \(p\) 次幂理想，且 \(f=1+z^{-1}s/(a(1-z^{-1}))\) 在底域的 \(p\) 上是深于 \(\lambda=1-\zeta_p\) 的第 \(p\) 层的主单位。

假设 \(b/a\notin\mathbb Q^{\times p}\)，则 \([M:L]=p\)。取 \(\sigma(\xi)=\zeta_p\xi\)，固定 \(Z\)。对 \(\sigma,\tau\) 各置 \(D_\sigma=\sum_{i=0}^{p-1}i\sigma^i,\ D_\tau=\sum_{i=0}^{p-1}i\tau^i\)，其中 \(\tau\) 是上一节作用于 \(L\) 的生成元。定义
\[
 Y=\frac{1+Z\xi^{-2}}{1-\xi^{-1}},\qquad
 N_{M/L}Y=\frac{1+Z^p z^{-2}}{1-z^{-1}}=f,\qquad
 V=Y^{D_\sigma},\qquad
 \Gamma=(1+Z)^{D_\tau}\,V^2 .
 \tag{5}
\]
在 \(p\) 外，\(V\) 及 \((1+Z)^{D_\tau}\) 的赋值都被 \(p\) 整除。对极点，每个相位同阶，\(\sum_i i\equiv0\bmod p\)。对 \(1+Z\) 的零点，已知正赋值 \(p w\)。对 \(Y\) 的零点，\(\xi^2\equiv-Z\) 与 \(\xi^p=z\) 在 \(M/L\) 下方剩余域确定一个简单根，因 \(2,p\) 互素；其余相位不消失。正赋值等于 \(N_{M/L}Y=f\) 的赋值，被 \(p\) 整除。

在 \(p\) 上，取 \(w_0=(-b/a)^{1/p}\in1+p^{ph-2}\mathbb Z_p\)。对某个 \(j\bmod p\)，局部有 \(Z=-\zeta_p^j\xi w_0\)。写 \(B_\pm=1-\xi^{\pm1}\)，这里 \(B_\pm\) 仅在此段表示圆分因子。取模局部 \(p\) 次幂，可以将 \(w_0\) 换成 \(1\)，因为除去深度一的圆分因子后，误差仍深于局部 \(p\) 次幂门槛 \(p^2\)。将权重中的相位依次换为 \(i+j,\ 2i-j\)，即得
\[
 \begin{split}
 [(1+Z)^{D_\tau}]&=[B_+^{D_\sigma}]-j[1-z],\\
 2[V]&=-[B_-^{D_\sigma}]+j[1-z^{-1}].
 \end{split}
 \tag{6}
\]
这里例如 \(Y\) 的分子 \(1-\xi^{-1}\zeta_p^{j-2i}\) 对应 \(B_-\) 的第 \(2i-j\) 相位。\(B_-/B_+=-\xi^{-1}\)，带权乘积是 \(p\) 次幂。又 \((1-z^{-1})/(1-z)=-z^{-1}\) 是 \(M\) 中的 \(p\) 次幂，所以 \(\Gamma\) 在 \(p\) 的每个完备化都可开根。因此 \(M(\sqrt[p]{\Gamma})/M\) 处处不分歧且在 \(p\) 分裂。

取 \(\eta^p=f,\ E=M(\eta),\ W=E(\sqrt[p]{\Gamma})\)。由群环公式，
\[
             \sigma(\Gamma)/\Gamma=(Y^2/\eta^2)^p .
 \tag{7}
\]
故 \(W/L\) 正规，且处处不分歧并在 \(p\) 分裂。若 \([z],[f]\) 在 \(L^\times/L^{\times p}\) 独立，\(\operatorname{Gal}(W/L)\) 是阶 \(p^3\) 的 Heisenberg 群。为核对，选一个自同构在 \(E\) 固定 \(\eta\) 而在 \(M\) 为 \(\sigma\)，另一个固定 \(M\) 并发送 \(\eta\) 到 \(\zeta_p\eta\)。由 (7)，两者的提升在 \(\sqrt[p]{\Gamma}\) 上的交换子是 \(\zeta_p^2\)（采用前者在左的交换子约定）。这同时证明 \([W:E]=p\)。利用 \(N_{M/L}Y=\eta^p\)，第一种提升的 \(p\) 次迭代为恒等，第二种亦然，相对核居中。

独立性的条件可在 \(K\) 核对。当 \(a,b\) 都不是有理 \(p\) 次幂时，必独立。若恰有一个是有理 \(p\) 次幂，则当且仅当 \(\beta_{-r}\notin K^{\times p}\) 时独立。事实上，限制到 \(L\) 的 Kummer 核由 \([z b/a]\) 张成。若 \([f]\) 到 \(L\) 后是 \([z]\) 的倍数，则因为 \(f,a,b\) 在 \(p\) 处可开根而 \(z\) 不可，有 \([\beta_{-r}]=(1-t)[a]+t[b]\) 于 \(K^\times/K^{\times p}\)。若 \(a,b\) 各有一个非 \(p\) 倍赋值，\((\beta_{-r})=I_{-r}^p\) 分别强迫 \(t=1,0\)，矛盾。恰有一个 \(p\) 次幂时，另一方的非 \(p\) 倍赋值消去其系数，条件化为 \([\beta_{-r}]=0\)。反向由关系 \([z]+[b]-[a]=0\) 在 \(L\) 直接验证。

在 \(\mathfrak I\) 的指定 \(Z=-1\) 支撑上，进一步选 \(\xi=-m/v\) 的 \(M\) 分支，保留全部原重数。零相位权数为零，并有
\[
             \Gamma\equiv_p \prod_{i=1}^{p-1}(1+\xi\zeta_p^i)^{2i}
             \quad\text{于该分支的剩余域}.
 \tag{8}
\]
因为 \(Y_i=1+\xi^{-1}\zeta_p^{-i}\)，而 \(\prod_{i=1}^{p-1}(1-\zeta_p^i)^i\) 在该处为 \(p\) 次幂，配对 \(i,-i\) 即得 (8)。因此这组上层圆分值可在 \(M\) 的普通类群中读取，无需为 (8) 再合入 \(\eta\) 的开根域。含 \(\eta\) 的域用于 (7) 的正规扩张及群结构。

## 5. 实际余因子的普通 Artin 值

用 \(\chi_u\) 表示 \(L(\sqrt[p]{u})/L\) 的加法 Artin 字符，取 \(\zeta_p\) 为值的坐标。对式 (3) 的全部 \(k\)，包括 \(1+p^2\)，有
\[
 \begin{gathered}
 \chi_z(\mathfrak J_k)=\chi_f(\mathfrak J_k)=0,\qquad
 \chi_z(\mathfrak C_k)=0,\\
 \chi_f(\mathfrak C_k)= -\chi_f(\mathfrak H)
       =\frac{r(v^{p-1}-1)}{p}\bmod p .
 \end{gathered}
 \tag{9}
\]
这两个字符在 \(L\) 已经不分歧，因而式 (9) 可直接在普通类群中应用，无需选取 \(E\) 的分支。

对 \(\mathfrak J_k\)，其范数正是 \(I_q\)。\(z\) 在 \(I_q\) 的每个素处可开根，\(a\) 也可开根，因为 \(a\equiv m^p\)。\(\beta_{-r}\) 在整个 \(I_q\) 上的加权值为零，这是三组根理想的整体 Artin 正交，包括 \(-r=q\) 时的对角值。由范数相容得 \(\chi_f(\mathfrak J_k)=0\)。对 \(\mathfrak H\)，\(\beta_{-r}\) 的底域字符在主范数 \((mv)\) 上为零，且 \(\chi_z(\mathfrak H)=0\) 由 \(mv\in\mathbb Q_p^{\times p}\) 及圆分 Frobenius 得出。[三组 Artin 正交，式 (2)](SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md)

分解 \(\mathfrak H=\mathfrak H_v\mathfrak H_m\)，其中 \(\mathfrak H_v^p=(v)O_L,\ \mathfrak H_m^p=(m)O_L\)，各自范数是 \((v),(m)\)。在 \(\mathfrak H_v\) 支撑上，用 \(a=zb/Z^p\) 把 \(a\) 的根式换为单位 \(zb\)。在 \(\mathfrak H_m\) 支撑上，\(a\) 已是单位。于是 \(a\) 的字符在 \(\mathfrak H\) 上等于底域三个剩余值之和，分别是 \(z,b\) 在 \((v)\) 上及 \(a\) 在 \((m)\) 上的值。后两个值都为零，因为有理根式及其互素的有理理想均为 \(\operatorname{Gal}(K/\mathbb Q)\) 不变，而值随 \(\mu_p\) 的非平凡作用变换。故只留下 \(z\) 在 \((v)\) 上的值。圆分 Frobenius 把 \(\xi\) 送到 \(\xi^{v^{p-1}}\)，得到 (9) 最右端。最后在 (3) 应用两个阶 \(p\) 字符即得余因子的值。[Artin 映射的范数相容](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

若 \(h=2\)，由 \(v^p=b+c\) 与 \(b^{p-1}\equiv1\bmod p^3\) 得 \(v_p(v^{p-1}-1)=1\)。故 (9) 对每个 \(\mathfrak C_k\) 都非零，\([\mathfrak H]\) 恰有阶 \(p\)。因而 \(L(\sqrt[p]{f})/L\) 不能嵌入 \(L\) 上任一不分歧循环 \(p^2\) 扩张。否则相应的 \(\mathbb Z/p^2\) 字符模 \(p\) 后会消去所有阶 \(p\) 的类，与 \(\chi_f(\mathfrak H)\ne0\) 矛盾。若 \(h\ge3\)，\(b+c\) 在 \(\mathbb Q_p\) 仍为 \(p^2\) 次幂，所以 (9) 中该余因子值为零。

## 6. 最小 \(p\) 深度下的底域类群限制

**定理。** 若 \(h=2\)，则每个 \(r\ne0\bmod p\) 均有
\[
          [I_r]\notin p\,\mathrm{Cl}(K) .
 \tag{10}
\]
因此 \(p\mid h(K^+)\) 是这个深度的必要条件。

先加强第 5 节的提升障碍。允许阶 \(p^2\) 的循环扩张在 \(p\) 处分歧，仍不能将 \(\chi_f\) 提升为这种字符，前提是扩张在 \(p\) 外不分歧。事实上，若有 \(\psi\) 取值于 \(\mathbb Z/p^2\)，且模 \(p\) 为 \(\chi_f\)，则因 \(\chi_f\) 在 \(p\) 分裂，\(\psi\) 在 \(p\) 的本地值落在 \(p\mathbb Z/p^2\)。又 \(mv\) 在该完备化是 \(p\) 次幂，故其本地值为零。对主元 \(mv\) 用全局互反，得到 \(p\psi(\mathfrak H)=0\)，与 \(\chi_f(\mathfrak H)\ne0\) 矛盾。

反设 \([I_{-r}]\in p\,\mathrm{Cl}(K)\)，沿用 \(L=L_{r,1}\)。记 \(\mathfrak I_f^p=(f)O_L\)，即 \(\mathfrak I_f=(I_{-r}O_L)\mathfrak A_{r,1}^{-1}\)。由 (1)，在反演 \(p\) 的理想类群中，\([\mathfrak A_{r,1}]=p[\mathfrak I]\)。因此 \([\mathfrak I_f]\) 在该类群中是 \(p\) 的倍数。可选 \(\alpha\in L^\times\)，使 \(g=f/\alpha^p\) 在 \(p\) 外所有素处的赋值都被 \(p^2\) 整除。具体地，写 \(\mathfrak I_f=(\alpha)\mathfrak D^p\) 于去掉 \(p\) 的理想群，再取 \(p\) 次幂即可。

在 \(h=2\) 时，\(m,v\) 都没有有理 \(p\) 次根。这由第 5 节的 \(p\) 进赋值及其交换 \(a,b\) 的版本得到。因 \(v\) 的每个有理素重数等于 \(a\) 在该素的重数，若 \(a\) 是有理 \(p\) 次幂，则 \(v\) 也是；对 \(b,m\) 同理。因此第 4 节的 \(W/L\) 确有阶 \(p^3\)，\(E=M(\eta)\) 且 \(\eta^p=f\)。选 \(\theta^{p^2}=g\)，使 \(\eta=\alpha\theta^p\)。域 \(U_0=M(\theta)\) 包含 \(E\)，在 \(M\) 上循环 \(p^2\) 次，因为 \(\theta^p\notin M\) 而 \(M\) 含 \(\mu_{p^2}\)。该域在 \(L\) 上正规，且在 \(p\) 外不分歧。\(W/M\) 的群为 \(C_p^2\)，故 \(W\cap U_0=E\)。

在 \(U=WU_0\) 中取 \(X^p=\Gamma\)。选 \(e\in\{1,\ldots,p-1\}\) 满足 \(r e\equiv1\bmod p\)，则 \(\pi=\xi^e\) 满足 \(\pi^p=\zeta_p\)。令 \(S\) 提升 \(\sigma\) 并固定 \(\theta\)，令 \(T\) 固定 \(M,X\) 并发送 \(\theta\) 到 \(\pi\theta\)，令 \(J\) 固定 \(U_0\) 并发送 \(X\) 到 \(\zeta_p X\)。这些选择在交域 \(E\) 相容。\(S\) 在 \(U_0\) 上固定 \(\theta\) 的提升存在，因为 \(X^{p^2}-g\) 在 \(M\) 仍不可约。由 (7)，\(S(X)/X\) 与 \(Y^2/\eta^2\) 只差一个 \(\mu_p\) 因子。

直接比较 \(ST\) 与 \(TS\) 在 \(\theta,X\) 上的作用，得到
\[
 S^p=J^p=1,\quad T^{p^2}=1,\quad
 [S,T]=T^{p e}J^2,\quad [S,J]=[T,J]=1.
 \tag{11}
\]
在 \(\theta\) 上的交换子是 \(\sigma(\pi)/\pi=\zeta_p^e\)，在 \(X\) 上是 \(\zeta_p^2\)。\(S^p(X)=X\) 使用 \(N_{M/L}Y=\eta^p\)。这组关系给出全部群结构，因为它们将任一乘积化为 \(S^i T^j J^k\)，其中 \(0\le i,k<p,\ 0\le j<p^2\)，而实际群阶是 \(p^4\)。

取 \(b_0\in\mathbb F_p\) 满足 \(2b_0=-e\)。由 (11)，\(S\mapsto0,\ T\mapsto1,\ J\mapsto p b_0\) 定出满射到 \(\mathbb Z/p^2\)，模 \(p\) 为 \(\chi_f\)。这就构造了 \(p\) 外不分歧的循环 \(p^2\) 提升，与本节首段矛盾。这证明每个 \([I_{-r}]\) 都不可被 \(p\) 整除，遍历 \(r\) 即得 (10)。

最后若 \(p\nmid h(K^+)\)，则 \(\mathrm{Cl}(K)\{p\}\) 的偶部为零，由次数二的范数及延拓得到。处处不分歧的阶 \(p\) Artin 字符都在奇部，所以其 Kummer 根式因 \(\mu_p\) 的扭曲而位于偶部。对应的 \(p\) 次根理想类也在偶部，故主化，因而这些根式都可用实单位表示。素导子的圆分单位指数为 \(h(K^+)\)，所以实圆分单位张成这些根式的模 \(p\) 幂类。已有整体 Artin 正交使原 \(I_r\) 消去每个此类字符，这意味着 \([I_r]\in p\,\mathrm{Cl}(K)\)，与 (10) 矛盾。[实圆分单位指数](https://www.math.ucla.edu/~sharifi/notes/iwasawa-ch04.html) [圆分单位的整体消失](SECOND_CASE_WEIGHTED_THREE_ORBIT_ORTHOGONALITY.md)

## 7. 核验及剩余问题

正文使用理想范数、局部 Eisenstein 判据、简单根提升、Kummer 对偶和 Artin 互反。第 4 节和第 6 节的群分别由 (7)、(11) 验证。式 (9) 中 \(\beta_{-r}\) 的整体消失沿用三组根理想的结论，其外部部分定理为 Thaine 湮灭定理。关于 \(h(K^+)\) 的推论还使用实圆分单位指数公式。[Milne 的局部域命题 7.55](https://www.jmilne.org/math/CourseNotes/ANT.pdf) [Artin 互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf) [Thaine](https://annals.math.princeton.edu/1988/128-1/p01)

对 \(p=5,7,11,13,17\) 的分裂素局部模型，复算 90 项三层指定提升和 3,600 项余因子相位赋值，另核对 30 项式 (8) 及 2,772 项固定结式的模素非零性。用 \(h=2,3,4,5\) 的 112 组 \(p\) 进输入复核式 (9) 的圆分数字。对 (11) 的显式群乘法和循环商复算 26,400 组。全称范围由正文的理想分解、相位公式和生成元关系给出。

例如在 \(p=5,\ \ell=1151\) 的[原局部模型](SECOND_CASE_BARLOW_SPLIT_SUPPORT_CENTRAL_LIFT.md#6-复算及剩余缺口)中，取 \(\xi=968,z=224,Z=-1\) 模 \(\ell\)。\(f=(1+z)/z\) 在剩余域是五次幂，而式 (8) 右侧等于 \(462\bmod1151\)，其 \(230\) 次幂为 \(224\ne1\)。因此即使 \(E\) 在指定素处完全分裂，中心值仍可非零。这个例子核对的是一个局部重数一的分支。

式 (10) 是关于 \(h=2\) 的条件推导。后续经典同余已经排除这个深度。一般第二情形自 \(h\ge3\) 起仍未闭合，一般第一情形也未闭合。[精确的余因子重数限制与剩余字符](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)
