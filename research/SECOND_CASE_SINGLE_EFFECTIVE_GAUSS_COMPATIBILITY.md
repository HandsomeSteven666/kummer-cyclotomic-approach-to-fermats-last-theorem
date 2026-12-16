# 单有效中央素的高斯和相容性与非有效重数

在第二情形 \(v_p(c)\ge4\) 中，若中央余因子只有一颗重数不被 \(p\) 整除的素 \(\ell_0\)，可把中央根式分成 \(\ell_0\) 上的规范因子和由其余支撑产生的 \(p\) 次幂。奇权重的规范因子由同一个 Gauss 和给出。比较不同权重，在 \(\ell_0\) 上得到只依赖导子、原相位和原重数的一组同余。再用互补权重的互反，可把非有效中央块上的两侧乘积符号转到同一颗 \(\ell_0\) 上。

## 1. 实际中央相位与所需权重

设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 为假想本原解，\(h=v_p(c)\ge4\)。沿用 \(e=p-1,\ K=\mathbb Q(\zeta_p),\ \lambda_t=1-\zeta_p^t\) 及
\[
 m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b),\qquad -c=nR,
 \qquad \beta_t=(a+\zeta_p^t b)/\lambda_t .
\]
写 \((\beta_1)=I_c^p\)，\(N I_c=R\)。记 \(\mathfrak q_\ell\) 为 \(I_c\) 在 \(\ell\) 上的指定素，故 \(\zeta_p\equiv-a/b\) 于 \(\mathfrak q_\ell\)。令 \(w=w_{\ell_0}=v_{\ell_0}(R)\)，取 \(\mathfrak q_0=\mathfrak q_{\ell_0}\)，写
\[
      I_c=\mathfrak q_0^{\,w}\mathfrak C^p,\qquad
      R=\ell_0^w R_1^p,\qquad R_1=N\mathfrak C,\qquad p\nmid w .
\]
每个 \(\ell\mid R\) 均满足 \(\ell\equiv1\bmod p^2\)，在指定素上 \((-m/v)^p=\zeta_p\) 于剩余域。已有 \(R\equiv1\bmod p^3\)。由于 \(R_1\equiv1\bmod p^2\)，且 \(w\) 是 \(p\) 单位，\(\ell_0\equiv1\bmod p^3\)。原互反给 \(\Psi_{I_c}(\lambda_t)=0\bmod p\) 对全部 \(t\ne0\)，也可用 \(\lambda_t\bar\lambda_t\) 的圆分范数列升到模 \(p^2\)，再对 \((\beta_1)=I_c^p\) 用整体互反。在单有效素下因此有
\[
                      [\lambda_t]_{1,\mathfrak q_0}=0\quad(1\le t\le e).
                                                               \tag{1}
\]
特别地 \(p=\prod_t\lambda_t\) 是模 \(\mathfrak q_0\) 的 \(p\) 次方。[整数分解和圆分单位的整体消失](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md#4-普通圆分单位符号在同一理想上为零) [\(R\) 的第三位](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位)

以下在 \(\mathcal K=K^\times\otimes_{\mathbb Z}\mathbb Z_p\) 中用乘法记号，有限素的赋值及单位剩余均按 \(p\) 部分延拓。记 \(e_i=e^{-1}\sum_{t=1}^{p-1}\omega(t)^{-i}\sigma_t\) 及 \(d_{i,t}=\omega(t)^{-i}\)，其中 \(\omega\) 是 Teichmüller 字符，\(\sigma_t\zeta_p=\zeta_p^t\)。置
\[
  \mathcal I=\{2\le i\le p-3:\ i\text{ 偶},\ B_i\not\equiv0\bmod p\},
       \qquad \mathcal J=\{1\}\cup\{p-i:i\in\mathcal I\}.
\]
对每个 \(i\in\mathcal I\cup\mathcal J\)，取 \(T_i\) 属权重 \(i\)，满足 \(T_i^p=\beta_1^{e e_i}\)，其 \(p\) 上局部值取深单位根。若 \(i=1\)，额外的 \(\mu_p\) 用去掉首位相位来固定。确实，各有限赋值是 \(p\) 倍且在 \(p\) 可开根。对正则偶权重，非平凡根式将给出相应的权重 \(1-i\) 不分歧类域，Herbrand 消去该类群分量。对 \(i=1\) 同理用权重零类群消失。对 \(i\in\mathcal J\setminus\{1\}\)，Herbrand 消去 \(A_i=(\operatorname{Cl}(K)\{p\})_i\)，而该奇权重没有全局单位，故可由除子开根。这些论证可在张量后的主理想正合列和模 \(p\) 幂类中直接应用。局部深度来自
\[
\beta_t/a\in U_{(ph-1)e-1},\qquad
         T_i\in U_{(ph-2)e-1}\quad\text{于 }K_\lambda .
\]
这里 \(\sum_t d_{i,t}=0\)，开一次根的对数只少一层 \(p\)。定义 \(T_0=R\)。[Herbrand 必要方向](https://www.numdam.org/item/JMPA_1932_9_11__417_0/) [同一圆分开根规范](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md#2-只在所需的类群坐标开根)

## 2. 从有效素分出一个整除层

令 \(\ell=\ell_0\)、\(N=(\ell-1)/p\)。由实际 \(\zeta_p\) 的剩余定义 \(\chi(x)\in\mu_p\)，使其在 \(\mathfrak q_0\) 约化为 \(x^{-N}\)。取
\[
       G=\sum_{x=1}^{\ell-1}\chi(x)\xi_\ell^x,\qquad D_G=G^p\in K^\times,
       \qquad c_j=\frac1e\sum_{t=1}^{p-1} t\,\omega(t)^{-j}.
\]
所有 \(D_G\) 的有限赋值均集中在 \(\ell\) 上。固定 \(\mathfrak q_0\) 时，\(\sigma_t D_G\) 的赋值为 \(t\)，单位部分的剩余为
\[
       \frac{\sigma_t D_G}{\ell^t}
                  \equiv (-1)^{t+1}((tN)!)^{-p}\pmod{\mathfrak q_0}. \tag{2}
\]
将 \(\xi_\ell=1+\pi\) 展开。Gauss 和的首个非零系数在 \(\pi^{tN}\)，剩余为 \(-1/(tN)!\)，因为系数是 \(\sum_x x^{-tN}\binom{x}{r}\)，首个非零幂和来自 \(r=tN\) 的最高次。低阶系数被 \(\ell\) 整除，在 \(\pi\) 的深度至少为 \(\ell-1\)。再用 \(\pi^{\ell-1}/\ell\equiv-1\bmod\pi\) 即得 (2)。在其它素上用 \(G\bar G=\ell\)。[同一 Gauss 首项的先前应用](SECOND_CASE_CYCLIC_LIFT_AND_EXPLICIT_NORM_ROW.md#6-单导子的高斯和公式与复算)

对 \(j\in\mathcal J\)，令 \(\alpha_j\) 属权重 \(j\)、除子在全体 \(\sigma_t\mathfrak q_0\) 上为 \(d_{j,t}\) 的规范元素。在 \(j=1\) 取 \(\alpha_1=(D_G^{e_1})^{1/c_1}\)，因为 \(c_1\) 是单位。于是 \(\alpha_1\) 在 \(K_\lambda\) 为 \(p\) 次幂，因为 \(p\) 在 \(\ell\) 的实 \(p\) 次循环子域分裂，由 (1)。在 \(j\ne1\) 这些权重没有全局单位，且 \(A_j=0\)，故存在唯一的 \(\alpha_j\in\mathcal K\)，并满足 \(\alpha_j^{c_j}=D_G^{e_j}\)。这里 \(c_j/p\) 是单位。可用 \(\omega(t)\equiv t^p\bmod p^2\) 将 \(e c_j\) 写成 \(\sum_t t^M\)，取 \(M=1+(p-1-j)p\)。Faulhaber 给 \(ec_j/p\equiv B_M\bmod p\)，普通 Kummer 同余给 \(B_M\equiv B_{p-j}/(p-j)\bmod p\)，因为 \(M\equiv1\bmod p\)。这些都在 \(j\ne1\) 且 \(p-j\in\mathcal I\) 的范围内。[广义 Bernoulli 数的同一模 \(p\) 核验](FIRST_CASE_SUPPORT_TRANSLATION_AND_CLASS_ORDERS.md#5-广义-bernoulli-的有限复核)

用 \(\xi_r\) 表示 \(\mathfrak q_0\) 剩余域的相容 \(p^r\) 次单位根，\(\xi_1=\zeta_p\)。令 \([x]_r\) 由 \(x^{(\ell-1)/p^r}=\xi_r^{[x]_r}\) 定义。只需 \(r\le3\)。从 (2) 逐个用 \(\sigma_t\) 权重，可不构造 \(\alpha_j\) 本身，直接读出
\[
 \boxed{\quad
       [\alpha_j/\ell]_r
          =-\frac{p}{e c_j}
              \sum_{t=1}^{p-1}\omega(t)^{-j}[(tN)!]_r
                             \pmod{p^r},\qquad r=1,2 .
 \quad}                                                           \tag{3}
\]
为核对解析除法，先把 \((\alpha_j/\ell)^{c_j}\) 的单位剩余同 (2) 比较，两边均使用 \(r+v_p(c_j)\) 阶指数，再除去 \(p^{v_p(c_j)}\)。右侧的指数显式有因子 \(p\)，故最后只需阶数 \(r\) 的阶乘符号。无须假设预先知道 Gauss 和的 \(p\) 次根相位。特别地 \([\alpha_1/\ell]_1=0\)。

对 \(i\in\mathcal I\) 也取除子为同一个 \(e e_i\mathfrak q_0\) 的 \(\alpha_i\)，并令其 \(p\) 上局部值为一。这里 \(A_i=0\) 可直接由互补奇权重 \(A_{1-i}=0\) 推出。若有非零 \(A_i/p\)，其对应的不分歧根式权重 \(1-i\) 的除子可以主化，且该奇权重没有单位，矛盾。调节主元时，实单位的权重 \(i\) 是秩一。其局部像模 \(p\) 非零，否则给出权重 \(1-i\) 的不分歧根式。因此在张量中该单位线映到整个秩一局部线，能精确消去对数。普通、局部的一次 Kummer 条件与除子一起给出
\[
           T_i=\alpha_i^w S_i^p,\qquad
       \operatorname{div} S_i=e e_i\mathfrak C,\qquad
                    i\in\mathcal I\cup\mathcal J .                \tag{4}
\]
对于正则偶 \(i\)，剥去 \(\alpha_i^w\) 后若有不开根障碍便是不分歧权重 \(1-i\) 类。对于奇 \(i\ne1\) 直接用 \(A_i=0\) 与单位消失。对于 \(i=1\) 则再次用 \(p\) 上局部可开根以及 \(A_0=0\)。取 \(\alpha_0=\ell,\ S_0=R_1\)，此时 (4) 的元素等式仍成立，除子是 \(R_1\) 的有理主理想。所有 \(S_i\) 在 \(\mathfrak q_0\) 为单位。

## 3. 只在有效素计算的联合限制

设 \(U_j=\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{d_{j,t}}\) 对非零所用权重 \(j\)。在任一 \(\mathfrak q_\ell\mid I_c\)，\(T_j/R\) 为单位，且利用相位 \(t=1\) 的因子相消有
\[
 (T_j/R)^p\equiv-b^{-e}U_j .
\]
确实，其余 \(\beta_t\) 约化为 \(-\zeta_p b\,\lambda_{t-1}/\lambda_t\)，其指数和为 \(-e\)。同时 \(\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{-1}=-\zeta_p^{-1}\)，给出上述公因子。以 \(j=1\) 参照，在 \(\mathfrak q_0\) 对 (4) 求比，
\[
(S_j/S_1)^{p^2}
         \equiv (U_j/U_1)(\alpha_1/\alpha_j)^{pw}.
\]
取二阶剩余指数，左边消失。由 (1)，\([U_j/U_1]_2\) 被 \(p\) 整除，得
\[
 \boxed{\quad
       \frac{[U_j/U_1]_2}{p}
            =w\, [\alpha_j/\alpha_1]_1\pmod p,\qquad
                     j\in\mathcal J\setminus\{1\}.
 \quad}                                                           \tag{5}
\]
式 (5) 对每个权重要求同一个 \(w\bmod p\ne0\)。左右都可用固定导子、\(\zeta_p\) 的原相位、整数模幂和 (3) 的阶乘求出。不需要确定 \(\mathfrak C\) 的素分解，无须计算中央扩域的任何类群。\(\xi_2\) 的选择不影响已经除去 \(p\) 的值。若遍历全部 \(p-1\) 个原 \(\zeta_p\) 相位仍无 \(w\)，该 \(\ell\) 不能成为唯一有效中央素。

原 \(\chi_v\) 在 \(I_c\) 上的值为 \(\log(v^e)/(2p^2)\bmod p=0\)，因为 \(h\ge4\) 时 \(\log(v^e)\in p^3\mathbb Z_p\)。故在 \(\mathfrak q_0\) 单独有 \([v]_1=0\)。这也给出一个绝对条件。在 \(\mathfrak q_0\) 使用
\((S_1/R_1)^{p^2}\equiv-v^{-pe}U_1(\ell_0/\alpha_1)^{pw}\)，由 \([\alpha_1/\ell_0]_1=0\) 得
\[
               [U_1]_2=0 .
\]
它与 (5) 合并后，等价于对所有 \(j\in\mathcal J\) 直接要求 \([U_j]_2/p=w[\alpha_j/\ell_0]_1\)。[原有理根的底域读值](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位)

正则偶权重也给出不必主化计算的行。对 \(i\in\mathcal I,\ j=p-i\)，用 \(\alpha_j\) 对 \(\chi_{\alpha_i}\) 作互反。在 \(p\) 处 \(\alpha_i\) 局部平凡，在非 \(\ell_0\) 素处两者均为单位。只剩 \(\ell_0\) 的驯项。\(\mathfrak q_0\) 处两者赋值都是一，局部符号为 \([\alpha_i/\ell_0]_1-[\alpha_j/\ell_0]_1\)。在全部共轭素上符号分别乘 \(t^{1-i-j}=1\)，故这一差恰为零。再将 (4) 在偶权重用同一方式取二阶符号，且 \([v]_1=0\)，得到
\[
 \frac{[U_i]_2}{p}=w[\alpha_{p-i}/\ell_0]_1,\qquad
             [U_i/U_{p-i}]_2=0 \quad(i\in\mathcal I).             \tag{5a}
\]
因此在可算的奇行之外，只要比较互补两圆分单位的二阶指数就能加入全部正则偶行。

当 (5) 满足，定义
\[
       L_j=\frac{[U_j/U_1]_3-pw[\alpha_j/\alpha_1]_2}{p^2}
                                                     \quad\bmod p. \tag{6}
\]
分子在模 \(p^3\) 中被 \(p^2\) 整除，由 (5)。因此 \(L_j=[S_j/S_1]_1\)。它取决于 \(w\bmod p^2\) 以及固定导子和相位，仍可由 (3) 计算。若用比较权重 \(p-2\) 代替 \(1\)，两组行通过减去同一行互换，所允许的 \(w\) 相同。

## 4. 用互补权重读取非有效中央块

对 \(i\in\mathcal I\) 令 \(j=p-i\)。用 \(S_j\) 的整体互反读 \(\chi_{\alpha_i}\)。\(\alpha_i\) 在 \(p\) 局部平凡；在 \(\mathfrak C\) 的支撑，它为单位，\(S_j\) 的赋值就是该支撑在除去一层 \(p\) 后的重数，乘以 \(d_{j,t}\)。这些共轭素上 \(\chi_{\alpha_i}\) 的值乘 \(\omega(t)^{1-i}=\omega(t)^j\)，所以贡献为 \(e\Psi_{\mathfrak C}(\alpha_i)\)。在 \(\ell_0\)，\(S_j\) 为单位、\(\alpha_i\) 的赋值为 \(d_{i,t}\)，局部惯性贡献为 \(-e[S_j]_1\)。其余素上两者都为单位。故 \(\Psi_{\mathfrak C}(\alpha_i)=[S_j]_1\)。

同一计算允许两种端点。以 \(\alpha_1\) 对 \(S_0=R_1\) 互反，因 \(\alpha_1\) 在 \(p\) 可开根，得到 \(\Psi_{\mathfrak C}(\alpha_1)=[R_1]_1\)。以 \(\ell_0=\alpha_0\) 对 \(S_1\) 互反，因 \(\ell_0\equiv1\bmod p^3\)，同样得到 \(\Psi_{\mathfrak C}(\ell_0)=[S_1]_1\)。所以
\[
 \boxed{\quad
    \Psi_{\mathfrak C}(\alpha_i/\ell_0)=L_{p-i}
            \quad(i\in\mathcal I),\qquad
    H_0:=\Psi_{\mathfrak C}(\ell_0/\alpha_1)=[S_1/R_1]_1 .
 \quad}                                                           \tag{7}
\]
这里 \(\Psi_{\mathfrak C}\) 一律为实际重数 \(w_\ell/p\) 的模 \(p\) Artin 和。两个端点的 \(p\) 局部项自动消失。最后一个值用原整数 \(b=v^p\bmod\mathfrak q_0\) 即可计算，
\[
        H_0=\frac{[U_1]_3-pe[v]_2-pw[\alpha_1/\ell_0]_2}{p^2}
                                                            \bmod p .
\]
各式的除法由实际根式等式保证，改变 \(\xi_3\) 的选支只乘一个模 \(p\) 等于一的系数。

## 5. 两侧乘积在非有效中央块上的读值

令 \(\varepsilon_i=\zeta_p^{-1/2} U_i\) 为实圆分单位，\(Q_i=\varepsilon_i/\varepsilon_1\)。由伯努利递推，
\[
            [\varepsilon_1]=\sum_{i\in\mathcal I}B_i[Q_i]
                               \quad\text{于圆分单位格模 }p .
\]
为核对，偶矩 \(l\) 上 \(\varepsilon_i\) 的坐标为 \(1-(-1)^i\mathbf1_{l>i}\binom li\)。原以 \(p-2\) 为参照的系数是 \(3/2,B_i\)。又 \(\sum_{i\in\mathcal I}B_i=-3/2\bmod p\)，从 \(l=p-1\) 的伯努利递推以及 \(\binom{p-1}{i}\equiv(-1)^i\) 得出。因而系数总和为零，可改以 \(\varepsilon_1\) 为参照。取整数 \(b_i\equiv B_i\bmod p\)，令 \(D\) 为实圆分单位格张量中的修正，使
\(\varepsilon_1=D^p\prod_{i\in\mathcal I}Q_i^{b_i}\)。[矩公式及伯努利恒等式](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md#5-伯努利关系给出矛盾)

在 \(\mathfrak C\) 的实际支撑，\((T_i/T_1)^p\equiv Q_i\)，而
\[
          Z=(-1)^{1+e/2}(T_1/R)(mv)^{e/2}
                     \quad\text{有 }Z^p\equiv\varepsilon_1 .
\]
第二式由 \((mv)^p\equiv ab=-\zeta_p b^2\) 得到。因 \(\zeta_p\) 是当地 \(p\) 次剩余，比较 \(p\) 次根时无额外普通相位。用 (4) 和 (7) 比较两次计算，
\[
 \tfrac e2\Psi_{\mathfrak C}(mv)
             =-\tfrac w2 H_0+w\sum_{i\in\mathcal I}b_i L_{p-i}
                           +\Psi_{\mathfrak C}(D).
\]
对 \(D\) 用实圆分范数列的模 \(p^3\) 反共轭字符，再取其模 \(p^2\) 约化 \(F_{D,2}\)。对 \(\beta_1\) 互反时，底域有理的 \(a\) 被反共轭消去、\(\beta_1/a\) 在 \(p\) 是 \(p^3\) 次幂，所以 \(F_{D,2}(I_c)=0\)。因此 \(F_{D,2}(\mathfrak q_0)\in p\mathbb Z/p^2\)，并有 \(\Psi_{\mathfrak C}(D)=-w F_{D,2}(\mathfrak q_0)/p\)。最终得到
\[
 \boxed{\quad
   \frac{e}{2w}\Psi_{\mathfrak C}(mv)
    =-\frac{H_0}{2}+\sum_{i\in\mathcal I}b_iL_{p-i}
                                  -\frac{F_{D,2}(\mathfrak q_0)}p
       \quad\bmod p .
 \quad}                                                           \tag{8}
\]
由式 (3)、(6)–(7)，右端读取的是 \(\ell_0\) 上的圆分和 Gauss 值、实际 \(w\) 和 \(v\bmod\ell_0\)。它把原两侧整数根在非有效中央支撑上的符号和转成一处计算。修正 \(D\) 的选取与 \(b_i\) 一起固定。改变整数代表会同时改变两项，由同一根比较可知联合结果不变。[反共轭圆分范数列及保阶](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#4-第三圆分层上的底域读值)

可在实圆分单位的形式格中直接取得 \(D\) 的指数。用 \(\eta_t=\zeta_p^{(1-t)/2}\lambda_t/\lambda_1\)，忽略被奇数幂吸收的符号，\(\varepsilon_i=\prod_{t=2}^e(\eta_{t-1}/\eta_t)^{d_{i,t}}\)。把 \(t\) 与 \(-t\) 合并、去掉 \(\eta_1=1\)，将 \(\varepsilon_1/\prod Q_i^{b_i}\) 的指数向量逐项除以 \(p\)，得 \(D\) 的向量。将这些生成元提升到第二圆分层，写提升为 \(D_2\)。因 \(\ell_0\equiv1\bmod p^3\)，可在原素的第二层完全分裂分支直接取 \(F_{D,2}(\mathfrak q_0)=[D_2^{\Theta_2}]_2\)，其中 \(\Theta_2=\sum_{u=0}^{p-1}(1+p)^{-u}\tau^u\)，\(\tau\xi_2=\xi_2^{1+p}\)。这是一个有限剩余域计算，指数向量只需模 \(p^2\)。[圆分范数列的群环公式](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#1-任意层的范数相容开根)

在 \(h=4\) 时可把 (8) 接到此前的 \((\Phi_{m,2}+\Phi_{v,2})(I_c)=p(c/p^4)/a\bmod p^2\)。该字符在 \(\mathfrak q_0\) 的值被 \(p\) 整除，因为 \(w\) 可逆且其余中央素的重数被 \(p\) 整除。将 \(I_c\) 分成有效和非有效部分并把 (8) 代入后，剩下一颗实际 \(\mathfrak q_0\) 上的二阶侧字符 \((\Phi_{m,2}+\Phi_{v,2})(\mathfrak q_0)/p\)。它是原侧完整支撑决定的另一个量，尚缺独立约束。

## 6. 多个有效中央素的共同重数系统

取所有有效素 \(\ell_\nu\) 和各自原相位 \(\mathfrak q_\nu\)，令 \(w_\nu=v_{\ell_\nu}(R)\)，写 \(I_c=(\prod_\nu\mathfrak q_\nu^{w_\nu})\mathfrak C^p\)。对每个 \(\nu\) 用第 2 节的方式构造奇权重 \(\alpha_{j,\nu}\)，其赋值只在 \(\ell_\nu\) 上。构造这些元素本身只用 \(\ell_\nu\equiv1\bmod p\) 和相应奇分量消失，单个 \(p\) 在实循环域中可以惰性。令 \(A_j=\prod_\nu\alpha_{j,\nu}^{w_\nu}\)，则 \(T_j/A_j\) 的除子被 \(p\) 整除。对 \(j\ne1\) 时 \(A_j\) 所属奇权重无全局单位且根理想类消失，故该商是 \(p\) 次幂。对 \(j=1\)，权重一类群消失，权重一单位只余 \(\mu_p\)，故乘一个公共单位根便可令该商为 \(p\) 次幂。这个修正在各 \(\ell_\nu\equiv1\bmod p^2\) 的一阶剩余上平凡。

因此在每个 \(\mathfrak q_\nu\) 都有 \((S_j/S_1)^{p^2}\equiv(U_j/U_1)(A_1/A_j)^p\)，此处 \(A_1\) 含刚才的单位根修正。得到同一组未知原重数必须满足的线性系统
\[
 \boxed{\quad
   [U_j/U_1]_{2,\mathfrak q_\nu}/p
        =\sum_\mu w_\mu
          [\alpha_{j,\mu}/\alpha_{1,\mu}]_{1,\mathfrak q_\nu}
                     \pmod p,\qquad j\in\mathcal J\setminus\{1\} .
       \quad}                                                     \tag{9}
\]
左端的除法由 \(T_j/T_1\) 的一次开根保证。对角系数由阶乘公式 (3) 的 \(r=1\) 情形给出。对 \(\mu\ne\nu\)，Gauss 和在 \(\ell_\nu\) 为单位，可在含 \(\ell_\mu\) 次单位根的有限剩余扩张中计算 \(D_{G_\mu}\)。其 \(p\) 次幂定义已使结果回到底域 \(K\) 的剩余域。对这个值取相应权重后，利用 \(\alpha_{j,\mu}^{c_j}=D_{G_\mu}^{e_j}\)，可从二阶符号读取一阶，因为 \(v_p(c_j)\le1\) 且 \(\ell_\nu\equiv1\bmod p^2\)。这给出不需要中央扩域类群的多素必要系统。各有效素的权重均须非零。将 (7)–(8) 推到多有效素时还需控制跨素项。

## 7. 有限复算及范围

下表各素数都满足 \(\ell_0\equiv1\bmod p^3\)，所有 \(\lambda_t\) 都是模 \(\ell_0\) 的 \(p\) 次剩余。相位按最小本原根 \(g\) 编号，编号 \(s\) 取 \(\zeta_p\bmod\ell_0=g^{s(\ell_0-1)/p}\)。

| \(p\) | \(\ell_0\) | \([U_1]_2=0\) 的相位 | 只检查 (5) 的 \((s,w\bmod p)\) | 联合允许值 |
|---:|---:|---|---|---|
| 5 | 225751 | \(1,2,3,4\) | 空 | 空 |
| 5 | 989251 | 空 | \((1,1),(2,4),(3,4),(4,1)\) | 空 |
| 7 | 4240853 | \(3,4\) | 空 | 空 |
| 7 | 4376681 | \(2,5\) | \((1,3),(6,3)\) | 空 |

因此表中四颗素均不能成为唯一有效中央素，独立于非有效素如何分解。导子 \(989251\) 是此前核定普通类群有长度四因子的辅助域，本式把它排除出实际单有效素配置。此前长度二的辅助导子 \(21001,26501\) 已因 (1) 被排除。每个表中相位仍能用 \(b=1,c=\ell_0^w\)、\(a\equiv-\zeta_p\bmod\ell_0\) 作精确局部 Fermat 与三条 Barlow 幂的 Hensel 提升。程序在四颗素的全部相位上核对重数 \(1,2\)，合计 40 个局部状态。另直接复算 262 个 Gauss 首项系数与 20 个圆分修正读值。有限核验不延伸到全部可能导子。[复算程序](verify_single_effective_gauss_compatibility.py) [旧长因子算例](SECOND_CASE_CENTRAL_REFLECTION_AND_LONG_FACTOR.md#6-证据范围与仍需的整数约束) [长度二辅助域](SECOND_CASE_CENTRAL_WILD_RAY_GROWTH.md#5-从导子求首矩与有限复算)

单有效素条件已进一步限制到 (5)–(5a)，并把 (8) 中涉及非有效素的侧乘积符号转到有效素。对于通过联合限制的导子，尚需消去最后一颗素上的二阶侧字符或给出其他矛盾。一般两种情形仍未闭合。
