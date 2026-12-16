# 二次尖点互反与第二情形的最低深度

设 \(p\ge5\)。若 \(p\) 的不规则指标至多三个，则第二情形的假想整数解必有 \(v_p(c)\ge4\)，其中 \(c\) 是被 \(p\) 整除的坐标。这个结论来自实际侧根理想上的三个二阶剩余符号关系，分别对应 \(l,\binom l2,\binom l3\)。对任意不规则谱，第 6 节给出一个可逐素数检验的行空间判据。第 7 节给出同一个固定圆分单位在第一情形的消失公式。

## 1. 支撑、重数与剩余根

取假想本原非零整数解 \(a^p+b^p+c^p=0\)、\(p\mid c\)。记 \(h=v_p(c)\ge3\)、\(K=\mathbb Q(\zeta_p)\)、\(\lambda_j=1-\zeta_p^j\)、\(\lambda=\lambda_1\)、\(e=p-1\)，以及
\[
 m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b).
\]
三组有向线性因子取
\[
 \alpha_{a,j}=b+\zeta_p^jc,\qquad
 \alpha_{b,j}=c+\zeta_p^ja,\qquad
 \alpha_{c,j}=a+\zeta_p^jb,\qquad
 \beta_{D,j}=\alpha_{D,j}/\lambda_j^{\delta_{D,c}}
 \quad (1\le j\le e).
\]
写 \((\beta_{D,j})=I_{D,j}^p\)、\(I_D=I_{D,1}\)、\(W_D=NI_D\)。三个 \(W_D\) 分别是 \(|a/v|,|b/m|,|c/n|\)。它们与对应的高根 \(v,m,n\) 互素。对 \(\ell\mid W_D\)，其在 \(K\) 中的各素恰由 \(\alpha_{D,j}\equiv0\) 标记，每个 \(I_{D,j}\) 在其指定素的重数为 \(w=v_\ell W_D=v_\ell D\)。所有这些 \(\ell\) 均为 \(1\bmod p^2\)。记
\[
 \kappa_3(x)=\frac{x^e-1}{ep^2}\bmod p
 \qquad (x\in\mathbb Q_p^\times,\ x^e\equiv1\bmod p^2).
\]
已有 \(a^e,b^e\equiv1\bmod p^4\)，\(\kappa_3(m)+\kappa_3(v)=0\)，\(\kappa_3(v)=(c/p^3)/b\bmod p\)。特别地，\(\kappa_3(W_a)=-\kappa_3(v)\)，而 \(\kappa_3(v)=0\) 等价于 \(h\ge4\)。[分解与支撑](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) [整数根的精度，第 4 节](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

对 \(p\) 外单位 \(G\)，令 \(\Psi_{\mathfrak q}(G)\) 为以 \(\zeta_p\) 为坐标的加法 \(p\) 次剩余符号，\(\Psi_{I_D}\) 按原重数求和。若 \(G\) 在 \(I_D\) 的每颗素上都是剩余 \(p\) 次幂，记
\[
 S_D(G)=\sum_{\mathfrak q\mid I_D}v_{\mathfrak q}(I_D)
                   \Psi_{\mathfrak q}\bigl((G\bmod\mathfrak q)^{1/p}\bigr).
 \tag{1}
\]
根的选择无关，因为 \(\zeta_p\) 在这些剩余域为 \(p\) 次幂。对于可以开根的两个 \(G\)，这个读值对乘积可加。

记 \(C\) 为由 \(-1\) 和实单位 \(\eta_j=\zeta_p^{(1-j)/2}\lambda_j/\lambda\) 生成的圆分单位群，单位根指数在 \(\mathbb F_p\) 中解释。每个 \(\eta_j\) 都有实的范数相容列，将公式中的 \(\zeta_p\) 换成相容的 \(\zeta_{p^r}\) 即得。对应的反共轭 \(\mathbb Z_p\) 字符 \(F\) 模 \(p\) 为该单位的 Kummer 字符。对 \((\beta_{D,1})=I_D^p\) 应用全局互反。底域 \(\beta_{D,1}\) 在 \(p\) 处除以一个有理数和一个单位根后，属于 \(1+\lambda^{he+1}O_{K_\lambda}\) 或更深。这个深度给局部 \(p^2\) 次幂，有理数和单位根对反共轭 \(\mathbb Z_p\) 字符均无贡献。故 \(pF(I_D)\in p^2\mathbb Z_p\)，即
\[
                              \Psi_{I_D}(C)=0 .
 \tag{2}
\]
因此 (1) 在 \(C\) 上通过 \(C/C^p\) 的逐素可开根子空间。若两个圆分单位之比为 \(G^p\) 且 \(G\in C\)，其剩余根之差的符号由 (2) 消去。这个步骤用于后面的行空间计算。[范数塔与反共轭延拓，第 1、4 节](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

## 2. 互补权重的开根与互反

写 \(\omega(j)\) 为 Teichmüller 提升。对非平凡权重 \(i\in\{1,\ldots,p-2\}\)，取整数系数 \(d_{i,j}\equiv\omega(j)^{-i}\bmod p^2\)，使
\[
 d_{i,1}=1,\qquad d_{i,p-j}=(-1)^i d_{i,j},\qquad \sum_jd_{i,j}=0 .
\]
奇权重按对取反。偶权重的半区间和是 \(0\bmod p^2\)，可在 \(j=2,p-2\) 同时调整 \(p^2\) 的倍数。置
\[
 F_{i,D}=\prod_j\beta_{D,j}^{d_{i,j}},\qquad
 V_i=\prod_j\lambda_j^{d_{i,j}} .
\]
\(F_{i,D}\) 的模 \(p\) 幂类有权重 \(i\)，即 \(\sigma_t(\zeta_p)=\zeta_p^t\) 在该类上作用为 \(t^i\)。各有限赋值均为 \(p\) 的倍数。对于 \(i\ne1\)，有 \(\sum_jj d_{i,j}=0\bmod p\)。在 \(p\) 处，\(\beta_{c,j}/a\) 深至 \((ph-1)e-1\)，侧因子则可分别除以 \(b+c,\zeta_p^j(a+c)\) 进入深度 \(he+1\)，其中 \(v_\lambda(\lambda)=1\)。有理因子的贡献由系数零和消去。故对 \(i\ne1\)，\(F_{i,D}\) 在 \(p\) 处为局部 \(p^2\) 次幂。对 \(i=1,D=a\) 同样如此，因为 \(\beta_{a,j}\) 的归一化不含单位根。

设 \(A_i\) 是 \(\mathrm{Cl}(K)\{p\}\) 的第 \(i\) 分量。若 \(A_{1-i}=0\)，则 \(F_{i,D}\) 在 \(K\) 中可开 \(p\) 次根。其 Kummer 扩张处处不分歧，且 \(\mu_p\) 扭曲使相对 Galois 群有权重 \(1-i\)。另外，若 \(i\) 为奇数且 \(i\ne1\)，仅 \(A_i=0\) 也足够。因为根理想类落在 \(A_i[p]\)，而全局单位模 \(p\) 幂在这些奇权重上为零。后者来自 CM 域中单位与其共轭之商为单位根。

以 \(T_{i,D}\) 表示全局根，唯一选在 \(p\) 处同余 \(1\bmod\lambda^2\)。它仍有模 \(p\) 权重 \(i\)。具体地，将投影 \(\sum_jd_{i,j}\sigma_j\) 在 \(\sigma_t\) 下与其 \(\omega(t)^i\) 倍比较，系数差为 \(p^2\) 的倍数，且总和为零。取一次根后，比较式的修正是一个局部单位的 \(p\) 次幂乘一个 \(\mu_p\) 元素。因为两侧都同余 \(1\bmod\lambda^2\)，该 \(\mu_p\) 元素为 1，所以两者的模 \(p\) 权重相同。局部深度也使 \(T_{i,D}\) 在 \(p\) 处是 \(p\) 次幂。[开根与 Kummer 权重的处理](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#1-任意层的权重一开根)

设 \(k\) 是偶数 \(2\le k\le p-3\)，且 \(p\nmid\operatorname{num}(B_k)\)。令 \(i=p-k\equiv 1-k\bmod e\)。Herbrand 的必要方向给 \(A_i=0\)，故 \(T_{k,D},T_{i,D}\) 均存在。\(V_k\) 为实圆分单位，奇权重 \(V_i=\pm1\)，因为将 \(j,p-j\) 配对后单位根指数为 \(\sum_{j=1}^{e/2}j d_{i,j}\equiv0\bmod p\)。

两个根式的权重和若为 \(1\bmod e\)，则它们的局部 Hilbert 符号在同一有理素的 \(e\) 个分裂相位上同值。Kummer 双线性和 \(\sigma_j(\zeta_p)=\zeta_p^j\) 使相位因子 \(j^{1-i-k}\) 为 1。以下采用驯符号的次序：两项 \(X,Y\) 的贡献为
\[
 v_{\mathfrak q}(X)\Psi_{\mathfrak q}(Y/\ell^{v_{\mathfrak q}(Y)})-
 v_{\mathfrak q}(Y)\Psi_{\mathfrak q}(X/\ell^{v_{\mathfrak q}(X)})
\]
于 \(\ell\ne p\) 的一次素，取 \(\ell\) 为局部统一化参数。负号的符号平凡。全局总和为零，因而同类支撑可除去公因子 \(e\)，只在 \(I_D\) 的指定素保留实际权重 \(w\)。[Hilbert 符号与全局互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf) [Herbrand](https://www.numdam.org/item/JMPA_1932_9_11__417_0/)

**交叉。** 在侧 \(I_D\) 上，\(D=a,b\)，\(T_{k,c}^p\equiv V_k^{-1}\)。这是因为组成它的 \(\alpha_{c,j}\) 在该侧均约化为同一个单位或该单位乘 \(\zeta_p^j\)。在 \(I_c\) 上，\(T_{i,D}^p\equiv1\)，故 \(T_{i,D}\) 的剩余是 \(\mu_p\) 元素，符号为零。对 \((T_{i,D},T_{k,c})\) 用全局互反。其余 \(p\) 外素处这两项均是单位，\(p\) 处两项均可开根。得到两侧分别满足
\[
                          S_D(V_k)=0\qquad(D=a,b).
 \tag{3}
\]

**同侧。** 令
\[
 Q_k=\prod_{j=2}^e(\lambda_{j-1}/\lambda_j)^{d_{k,j}-d_{i,j}} .
 \tag{4}
\]
两组系数在 \(j=1\) 都是 1，且各自和为零，故 \(Q_k\) 为实圆分单位。在 \(I_D\) 的指定素，\(T_{k,D},T_{i,D}\) 的赋值均为 \(w\)。以该行的两个坐标记作 \((x,y)\)，则 \(x\equiv-\zeta_p y\)，对 \(j\ne1\) 有 \(\alpha_{D,j}\equiv-\zeta_p y\lambda_{j-1}\)。消去 \(j=1\) 的因子，得到
\[
            (T_{k,D}/T_{i,D})^p
                       \equiv \pm V_k^{1-\delta_{D,c}}Q_k .
\]
互反只保留 \(D\) 行，读出右侧的二阶值为零。用 (3) 分离侧因子后得
\[
                              S_D(Q_k)=0\qquad(D=a,b,c).
 \tag{5}
\]
式 (3) 与 (5) 还分别证明其中各单位逐素可开一次根。

## 3. 二次尖点函数在三行上的互反

取 \(s_j=d_{p-3,j}\)，故 \(s_j\equiv j^2\bmod p\)。在射影费马曲线 \(\mathcal F_p:A^p+B^p+C^p=0\) 上仍写 \(\alpha_{D,j}\) 表示这三组线性式。存在函数 \(f\in K(\mathcal F_p)\)，满足
\[
        f^p=V_{p-3}^{-1}\prod_{D=a,b,c}\prod_{j=1}^e\alpha_{D,j}^{s_j},
               \qquad f(-1:1:0)=1 .
 \tag{6}
\]
具体理由是每条线性式作为超平面截面只在对应尖点 \(C_{D,j}\) 消失 \(p\) 次。因每行 \(\sum_js_j=0\)，右式的除子除以 \(p\) 后是 \(\sum_{D,j}s_j C_{D,j}\)。模 \(p\) 这是 Rohrlich 的平方权重尖点关系，调整 \(p\) 倍的尖点差仍为主除子。三行标签与文献可差一个固定平移或反向。反向保持平方，平移可由与共轭关系平均消去线性项，常数项属于尖点组和减去 \(p\) 倍基尖点的主关系。所得函数线用在有理尖点 \((-1:1:0)\) 的值 1 下降到 \(K\)。在该尖点，三行线性式分别给 \(-\lambda_j,1,-\zeta_p^j\)（依 \(c,a,b\) 排列），因此归一化常数恰为 \(V_{p-3}^{-1}\)。[Rohrlich 的关系及标号，定理 29](https://arxiv.org/pdf/2210.04439#page=18) [同一关系的显式根函数](THIRD_COVER_SYMMETRY_AND_QUADRATIC_ROOT.md#1-把第三组根真正写回前两组)

\([f]\) 有权重 \(p-3\)。用 \(s_j\) 的模 \(p^2\) 关系比较 \(\sigma_t f^p\) 与 \((f^p)^{\omega(t)^{-2}}\)，这里权重指数取整数代表。商为 (6) 右侧相应线性式之比的 \(p^2\) 次幂。开一次根后可能多一个常数 \(\mu_p\)，在规范化尖点代值即为 1。将 \(f\) 代入实际点后，这一权重仍成立。其所有 \(p\) 外赋值集中在三组非高支撑，分别为 \(s_jw\)，因为式 (6) 保留了每组原线性因子的赋值。

Kurihara 的推论 3.8 给 \(A_{p-3}=0\) 对每个 \(p\ge5\) 成立。由第 2 节，三组 \(T_{3,D}\) 都存在且在 \(p\) 处为局部 \(p\) 次幂，因为 \(1-3\equiv p-3\bmod e\)。其 \(V_3=\pm1\)。对每个 \(D\) 分别应用 \((f,T_{3,D})\) 的互反，两个权重之和为 \(1\bmod e\)。另外两行上 \(T_{3,D}^p\equiv\pm1\)，于是其根的模 \(p\) 巡回符号为零。实际 \(D\) 行的指定素上 \(v(f)=v(T_{3,D})=w\)，而 \(T_{3,D}/f\) 的 \(p\) 次方约化为 \(\pm Q_{\rm quad}\)，其中
\[
 Q_{\rm quad}=\prod_{j=2}^e(\lambda_{j-1}/\lambda_j)^{d_{3,j}-s_j}.
 \tag{7}
\]
此处 (6) 的 \(V_{p-3}^{-1}\) 抵消 \(s_j\) 的 \(\lambda_j\) 因子，只剩 \(V_3^{1-\delta_{D,c}}\)。与 (5) 相同，\(\sum_{j\ne1}(d_{3,j}-s_j)=0\) 使 \(Q_{\rm quad}\) 为实圆分单位。因而得到一条无需 Bernoulli 正则性假设的关系
\[
                      S_D(Q_{\rm quad})=0\qquad(D=a,b,c).
 \tag{8}
\]
[Kurihara，推论 3.8](https://www.numdam.org/article/CM_1992__81_2_223_0.pdf) [Rognes，\(K_4(\mathbb Z)=0\)](https://doi.org/10.1016/S0040-9383(99)00007-5)

## 4. 同一侧上的消失值和深度检测值

取侧 \(I_a\)，即 \(b+\zeta_p c=0\) 的相位。定义两个固定的实圆分单位
\[
 U_1=\prod_{j=2}^e(\lambda_{j-1}/\lambda_j)^{d_{1,j}},
 \qquad H^+=\zeta_p^{-e/2}\lambda^e/p,\qquad E=U_1\lambda^e/p .
 \tag{9}
\]
这里 \(U_1/\overline{U_1}=\zeta_p\)，而 \((\lambda^e/p)/\overline{\lambda^e/p}=\zeta_p^e\)，所以 \(E,H^+\) 都在 \(C\) 中。

先读 \(E\)。第 2 节的 \(T=T_{1,a}\) 存在，因为 \(A_0=0\)。其权重一使 \(K(\sqrt[p]T)\) 的字符下降到 \(\mathbb Q\)，记为 \(\eta\)。在 \(\ell\mid v\) 的高相位上，\(T^p\equiv V_1=\pm\zeta_p^{e/2}\)，故 \(\eta((v))=(e/2)\kappa_3(v)\)。此处对任意剩余次数 \(f_\ell\mid e\)，从 \(T^{(\ell^{f_\ell}-1)/p}=(T^p)^{(\ell^{f_\ell}-1)/p^2}\) 换算读值。因 \(T^p\) 的单位根相位非零，\(\ell^{f_\ell}\equiv1\bmod p^2\)。对有理主元 \(a\) 用全局互反，\(\ell\mid W_a\) 的指定素 \(v_{\mathfrak q}(T)=v_{\mathfrak q}(a)=w\)，高素贡献为 \(e\eta((v))\)，在 \(p\) 处分裂。故
\[
                      \Psi_{I_a}(T/a)=-(e/2)\kappa_3(v).
\]
在线性因子 \(b+\zeta_p c\) 的指定素，
\((b+\zeta_p c)/a^p\equiv-\zeta_p/(p c^{p-1})\)，由 \(\prod_{j=0}^{p-1}(b+\zeta_p^j c)=-a^p\) 消去非零因子得到。应用 \(d_{1,1}=1\) 及零和，给
\[
                      (\lambda c T/a)^p\equiv V_1 E .
\]
在这些素上，\(c\equiv m^p,\ \lambda\equiv(v/m)^p\)，且 \(S_a(V_1)=(e/2)\kappa_3(W_a)\)。故 \(E\) 逐素可开根，且
\[
                      S_a(E)=-(e/2)\bigl(\kappa_3(v)+\kappa_3(W_a)\bigr)=0.
 \tag{10}
\]

再读 \(H^+\)。在同一支撑上 \(p,\lambda,\zeta_p\) 都可开一次剩余根。由两侧整数根的互反，\(S_a(\lambda)=(e/2)(\kappa_3(v)-2\kappa_3(m))=-(3/2)\kappa_3(v)\)。而 \((n/(-m))^p\equiv p\zeta_p\) 给 \(S_a(p)=0\)，因为 \(\Psi_{I_a}(n)=0,\ \Psi_{I_a}(m)=e\kappa_3(m)\) 及 \(S_a(\zeta_p)=\kappa_3(W_a)\)。代入 (9) 得
\[
                              S_a(H^+)=\kappa_3(v).
 \tag{11}
\]
只要 (11) 能由独立的互反关系消去，便排除 \(h=3\)。[侧 \(\lambda\) 根的读值，式 (13)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) [侧 \(p\) 根的消去，式 (10)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 5. 实圆分单位的形式坐标

在 \(\mathbb F_p\) 上取以 \(\{j,-j\}\subset\mathbb F_p^\times\) 为基的向量空间，使用系数和为零的子空间。它映到 \(C/C^p\)，基差 \([\{j,-j\}]-[\{1,-1\}]\) 对应 \([\eta_j]\)。因为 \(\eta_{-j}=-\eta_j\)，而 \(-1\) 是 \(p\) 次方，映射良定。各非平凡偶权重 \(l\) 可用坐标 \(r\mapsto\sum_j r_j j^l\) 读取，其中 \(r_j\) 表示实际 \(\lambda_j\) 的指数并按正负对合并。这个写法直接在圆分单位群的模 \(p\) 商上比较，式 (2) 保证可以随后应用 \(S_a\)。

按此归一化，\(V_k\) 的坐标为 \(e\) 倍的第 \(k\) 个基向量。\(H^+\) 的各坐标均为 \(e\)，因为 \(p=\prod_j\lambda_j\)。\(E\) 的坐标是 \(l\)。最后两类 \(Q\) 的坐标分别为
\[
 \begin{split}
  Q_k:\quad &-\mathbf1_{l>k}\binom lk-\mathbf1_{l>p-k}\binom l{p-k},\\
  Q_{\rm quad}:\quad &\binom l3 .
 \end{split}
 \tag{12}
\]
约定 \(\binom lt=0\) 当 \(l<t\)。严格不等号来自 \((j-1)^l-j^l\) 的最高项抵消。更具体地，在 \(1\le i,l\le p-2\) 且 \(l\) 为偶数时，
\[
 \sum_{j=1}^e j^{-i}\bigl((j-1)^l-j^l\bigr)
   =
 \begin{cases}
  -(-1)^{l-i}\binom li,&i<l,\\
  0,&i\ge l .
 \end{cases}
\]
对 (4) 与 (7)，可补上 \(j=1\) 项，因两组系数在此相等。对 \(U_1\)，少掉 \(j=1\) 项 \(-1\)，故其形式坐标为 \(l+1\)。在 \(E\) 中加上 \(\lambda^e/p\) 的坐标 \(e=-1\bmod p\)，即得 \(l\)。

## 6. 排除 \(h=3\) 的行空间判据

令 \(J=\{l:2\le l\le p-3,\ l\text{ 偶},\ p\mid\operatorname{num}(B_l)\}\)。在 \(\mathbb F_p^J\) 中，取下列行：

- \((l)_{l\in J}\) 和 \((\binom l3)_{l\in J}\)。
- 对每个正则偶权重 \(k\)，取 \((\mathbf1_{l>k}\binom lk+\mathbf1_{l>p-k}\binom l{p-k})_{l\in J}\)。

**判据。** 若全一向量在这些行的张成空间中，则 \(h\ge4\)。先用上述关系在 \(J\) 上匹配 \(H^+\) 的坐标 \(e\)。再用正则 \(V_k\) 补齐其余偶权重。这样在 \(C/C^p\) 中写出 \(H^+\) 与若干已有零值单位的乘积关系，式 (2)–(5)、(8)、(10) 给 \(S_a(H^+)=0\)。由 (11) 得 \(\kappa_3(v)=0\)。整个推理只对已知可逐素开根的单位应用 \(S_a\)。

**至多三个不规则指标。** \(k=2\) 正则，其行在 \(J\) 上为 \((\binom l2)\)。将三行 \(l,\binom l2,\binom l3\) 的第 \(l\) 列除以非零的 \(l\)，三行成为次数 \(0,1,2\) 的多项式求值，首系数都非零。Vandermonde 行列式遂给列满秩。这证明了开头的结论。

**四个不规则指标。** 此时 \(p\ge11\)，且 \(B_4=-1/30\) 给正则行 \(k=4\)。若 \(p-3\notin J\)，该行是 \((\binom l4)\)，同理满秩。若 \(p-3\in J\)，第 \(p-3\) 列除以 \(p-3\) 后，第四行比三次多项式 \(\binom l4/l\) 多 1。前三行的二次插值消去另外三列，留下 \(1-\prod_{l\in J\setminus\{p-3\}}(l+3)/24\)。故只要这个值非零，仍有 \(h\ge4\)。

更一般地，若 \(r=|J|\ge4\)、\(\min J>r\)、\(\max J<p-r\)，可以补出次数 \(4\) 至 \(r\) 的纯组合数行。对偶数 \(t\in[4,r]\) 用正则 \(k=t\)，对奇数 \(t\) 用正则 \(k=p-t\)。其互补下标高于 \(J\)，只留 \((\binom lt)\)。归一化后仍是 Vandermonde 满秩。

判据取决于实际 Bernoulli 谱。若形式上取 \(p=23\)、\(J=\{8,10,12,14,16,18\}\)，向量 \((18,4,20,6,16,1)\) 与判据各行正交，而其和为 \(19\bmod23\)。这组人工下标只检验行空间的边界。实际的 \(23\) 为正则素数。

## 7. 第一情形上的同一个固定单位

若 \(p\nmid abc\)，用 \(M_x^p=y+z,\ M_y^p=x+z,\ M_z^p=x+y\) 记一组循环排列的带符号整数根，\(W_z=|z/M_z|\)、\((x+\zeta_p y)=I_z^p\)。先用 \(r\equiv y/(x+y)\bmod p\) 消去局部一次相位，再按权重一投影开根，使
\[
      T^p=\zeta_p^{-er}\prod_{j=1}^e(x+\zeta_p^j y)^{d_{1,j}},
                        \qquad T\equiv1\bmod\lambda^2 .
\]
此处 \(\sum_j j d_{1,j}\equiv e\bmod p\)，归一化的根式在 \(\lambda\) 处属于 \(U_2\)，可用任意层开根引理。对应的有理循环字符在 \(p\) 不分歧。在高根 \(M_z\) 支撑上 \(T^p\equiv\zeta_p^{-er}V_1\)，其理想读值为 \((e/2-er)\kappa_3(M_z)\)，包括相位恰为零的情况。这里所有坐标素均满足 \(\ell^{\operatorname{ord}_p(\ell)}\equiv1\bmod p^2\)。第 3 节的旧整数互反已经给 \(\kappa_3(M_z)=\kappa_3(W_z)=0\)。

对主元 \(z\) 应用与第 4 节同样的互反，得 \(\Psi_{I_z}(T/z)=0\)。在指定支撑 \(y\equiv M_x^p,\ \lambda\equiv(M_z/M_x)^p\)，且 \((\lambda y T/z)^p\equiv\zeta_p^{-er}V_1 E\)。相位的全理想符号由 \(\kappa_3(W_z)=0\) 消去。因此 (9) 的 \(E\) 在第一情形三组原余因子上均逐素可开根，且
\[
                                 S_z(E)=0 .
\]
[第三位互反及权重一开根](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#3-第一情形的三个加权等式)

\(E\) 在固定根域中确实给出二阶检验。展开 \(\eta_j/j\equiv1+(j^2-1)\lambda^2/24\bmod\lambda^3\)。用第 5 节中 \(E\) 的权重二坐标 \(2\)，消去 Teichmüller 单位后，\(E\) 的 \(\lambda^2\) 系数为 \(1/12\)。因此 \([E]\) 与 \([\zeta_p]\) 独立，因为单位的 \(p\) 次幂进入更深层，而乘非平凡 \(\zeta_p\) 相位会产生一次项。令 \(K_2=\mathbb Q(\zeta_{p^2})\)。Kummer 扩张 \(K_2(E^{1/p^2})/K\) 的群为 \(C_{p^2}\rtimes C_p\)，后因子作用指数 \(1+p\)，可取固定 \(E^{1/p^2}\) 的提升。实际支撑在最大阿贝尔子域 \(K_2(E^{1/p})\) 分裂，\(S_z(E)=0\) 正是其原重数的中心 Frobenius 和消失。第 4 节的侧根理想 \(I_a\) 也满足这个消失。[二阶固定根域的群与 Frobenius](SECOND_CASE_FIXED_CIRCULAR_CENTRAL_TEST.md#2-固定非阿贝尔扩张与上层圆分符号)

## 8. 复算与证明范围

[复算程序](verify_cuspidal_depth_three.py) 检查了 7,326 个 Fourier 坐标、1,278 组尖点剩余和 17,007 个有限行列式。再用 Hart–Harvey–Ong 不规则对表的既有前缀，在 \(p\le500000\) 的 16,194 个不规则素数上验算列满秩。其中 79 个有至少四个不规则指标，均满足第 6 节的区间充分条件。表的完整性沿用原论文及既有核验，有限计算只检验代数公式和这些已列出的谱。[论文及数据接入](SECOND_CASE_SPARSE_DEPTH.md) [本地表](second_case_depth_sparse_checks.json) [Hart–Harvey–Ong](https://doi.org/10.1090/mcom/3211)

全称推导的外部部分输入为 Kummer 对偶、局部对数与全局互反、Herbrand 的必要方向、Rohrlich 的尖点除子关系，以及 Kurihara 的 \(A_{p-3}=0\)。范数塔、整数线性分解和式 (11) 的两条局部根值分别在前引工作区手稿中证明。第 6 节的谱条件是充分条件，证明无需 Vandiver 假设。

本页把部分不规则谱下的第二情形深度从 \(3\) 提高到 \(4\)。对于一般不规则谱，尚须证明行空间判据成立，或找到可代替它的互反关系。\(h\ge4\) 时 (11) 的模 \(p\) 值已自动为零，排除更深的整数解需要能保留实际重数的更高阶关系。第一情形仍需将固定单位条件与独立的全局矛盾连接。本页未新增完整指数覆盖。
