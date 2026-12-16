# 中央互补理想的底域范数与分支矩

设 \(p\ge5\)，并反设第二情形有本原非零整数解 \(a^p+b^p+c^p=0\)，\(h=v_p(c)\ge3\)。固定圆分多项式构造的互补理想 \(\mathfrak C\)，在深度四有一个指定的非零二阶 Artin 值。本稿给出该值的底域范数公式，精确分离每个分裂素上的第一分支矩。分子的不同分支，以及分子与分母的公共赋值，都受只依赖指数及预先选定系数的结式控制。

## 1. 底域读值及有理根式

沿用 \(e=p-1\)、\(K=\mathbb Q(\zeta)\)、\(L_2=K(\xi_2)\)、\(\xi_2^p=\zeta\)、\(\tau(\xi_2)=\xi_2^{1+p}\)。记 \(m^p=a+c,\ v^p=b+c,\ n^p=p(a+b),\ -c=nR\)，并令
\[
 \beta_t=(a+\zeta^t b)/(1-\zeta^t),\qquad
 T^p=\prod_{t=1}^e\beta_t^{d_t},\qquad
 Z_0=(mv)^{e/2},\quad X=Z_0/R,\quad G=(-1)^{1+e/2}XT.
\]
系数 \(d_t\equiv\omega(t)^{-1}\bmod p^3\)，\(d_1=1\)，\(d_{p-t}=-d_t\)，根 \(T\) 规范到 \(1\bmod(1-\zeta)^2\)。令 \(\varepsilon=\zeta^{-1/2}\prod_{t=2}^e((1-\zeta^{t-1})/(1-\zeta^t))^{d_t}\)。在每个 \(\ell\mid R\) 选底域 \(\mathfrak q_\ell\) 上的 \(\zeta\equiv-a/b\)，再取 \(L_2\) 上的 \(\mathfrak Q_\ell\) 使 \(\xi_2\equiv-m/v\)。原重数 \(w_\ell=v_\ell R\) 给 \(\widetilde I_c=\prod_\ell\mathfrak Q_\ell^{w_\ell}\)。

记 \(S\) 为 \(pmvR\) 上方诸素，并用下标 \(S'\) 表示删掉这些素的分式理想。定义
\[
 y=-m/(v\xi_2),\qquad H(y)=\frac1p\sum_{i=-e/2}^{e/2}y^i,\qquad
 F=\frac{G^p-\varepsilon H(y)^{p^3}}{G^p+\varepsilon},\qquad
 \mathfrak C=(F)_{S'},\quad J=N_{L_2/K}\mathfrak C .
\]
上一稿的式 (13) 给出 \(\chi_{A_XT}(\mathfrak C)\equiv p(c/p^4)/(2a)\bmod p^2\) 于 \(h=4\)，其中 \(\chi\) 为以 \(\xi_2\) 定坐标的二阶 Kummer 字符。取 \(Z_0,R,T\) 的指定范数提升 \(Y_{Z_0},Y_R,Y_T\)，并可取 \(Y_X=Y_{Z_0}/Y_R\)。有理数的提升用 \(A_{L_2,0}=0\)，\(T\) 的提升用 \(A_{L_2,1}=0\)。记 \(D_\tau=\sum_{i=0}^{p-1}i\tau^i\)，\(B_L=Y_L^{-D_\tau}\bmod L_2^{\times p}\)、\(A_L=L B_L^p\bmod L_2^{\times p^2}\)。字符 \(\chi_{A_{Z_0}}\) 与 \(\chi_{A_T}\) 分别由底域 \(\Phi_{Z_0,2}\) 与 \(\eta_{T,2}\) 经范数得到。[单有理提升和固定分支](SECOND_CASE_RATIONAL_CENTRAL_CORRECTION_AND_DUAL_PHASE.md#1-一个有理范数修正) [二阶底域字符的构造](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#2-两种精确二阶范数)

设 \(B_\ast=B_TB_R\)。上一稿由两个中央公式的比较得到 \(\Psi_{\widetilde I_c}(B_\ast)=0\bmod p\)，其中 \(\Psi\) 是普通 \(p\) 次剩余指数。这个消失也传到 \(\mathfrak C\)。在 \(S'\) 中 \(B_\ast\) 的除子模 \(p\) 为零。在 \(m,v\) 的素因子及 \(R\) 上非指定底域相位处，\(F\) 为局部 \(p^2\) 次幂。在 \(\tau^i\mathfrak Q_\ell\)（\(1\le i<p\)），\(F\equiv1/2\)，而 \(v_{\tau^i\mathfrak Q_\ell}(B_\ast)\equiv-2iw_\ell\bmod p\)。这些位置的互反项合计为零，因为普通符号的 \(\zeta\) 坐标固定，且 \(\sum_{i=1}^{p-1}i\equiv0\bmod p\)。

在 \(p\) 处，\(F\bmod L_{2,p}^{\times p}\) 由 \(K_\lambda\) 中的 \(-\varepsilon/(\varepsilon-1)\) 代表。\(TR\) 是底域局部 \(p\) 次幂。将 \(Y_TY_R\) 除以其范数 \(TR\) 的底域局部 \(p\) 次根，再用 Hilbert 90，可写为 \(U^{\tau-1}\)。因 \((\tau-1)D_\tau=p-N_{L_2/K}\)，\(B_\ast\) 的局部类也由 \(K_\lambda\) 中的 \(N_{L_{2,p}/K_\lambda}U\) 代表。两底域类的普通 Hilbert 符号延拓时乘局部次数 \(p\)，故此项消失。在 \(\mathfrak Q_\ell\) 上 \(B_\ast\) 是单位，\(F\) 有原赋值 \(w_\ell\)。整体互反于是给
\[
                     \Psi_{\mathfrak C}(B_\ast)
                         =-\Psi_{\widetilde I_c}(B_\ast)=0\bmod p .
 \tag{1}
\]
这里 \(Y_T\) 的单位修正取范数精确为 \(T\) 的权重一投影，模 \(p^2\) 等于 \(T\)，局部 \(p\) 次根和上述 Hilbert 90 推导仍成立。[互补主元的精确局部值](SECOND_CASE_RATIONAL_CENTRAL_CORRECTION_AND_DUAL_PHASE.md#7-固定多项式把比较降到第二圆分层) [Hilbert 90 与整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

因为 \(B_{Z_0}=B_XB_R\)，式 (1) 给出所需分解
\[
 \boxed{\quad \chi_{A_XT}(\mathfrak C)
          =(\Phi_{Z_0,2}+\eta_{T,2})(J)-\chi_R(\mathfrak C)
                                                       \pmod{p^2}.\quad}
 \tag{2}
\]
第一项是完整的二阶底域读值。保留在第二层的项是有理根式 \(R\) 的一个字符，和构造 \(Y_X\) 时的主元选择无关。范数 \(J\) 也可直接在 \(K\) 求出。令 \(A=G^p/\varepsilon\)、\(U_0=y^p=-(m/v)^p/\zeta\)，及
\[
   E(U_0)=\big((1-U_0)/p\big)^{p^3} U_0^{-p^2e/2}.
\]
由 \(H(y)^{p^3}=E(U_0)/(1-y)^{p^3}\) 和 \(N_{L_2/K}(1-y)=1-U_0\) 得
\[
 N_{L_2/K}F=
 \frac{\operatorname{Res}_Y\big(Y^p-U_0,\,
                      A(1-Y)^{p^3}-E(U_0)\big)}
      {(A+1)^p(1-U_0)^{p^3}},\qquad
 J=(N_{L_2/K}F)_{S'} .
 \tag{3}
\]
这里 \(U_0\ne1\)，因为 \((m/v)^p\) 为有理数而 \(-\zeta\) 非有理。

## 2. 范数丢掉的精确分支矩

对 \(S'\) 中的底域素 \(\mathfrak q\)，用 \(Q=N\mathfrak q\) 表示剩余域大小。若它在 \(L_2\) 惰性，则 \(v_p(Q-1)=1\)，上方素 \(\mathfrak Q\) 的 \(R\) 二阶符号为 \(p[R]_{1,\mathfrak q}\)。确实，\((Q^p-1)/(Q-1)\equiv p\bmod p^2\)，把底域剩余公式代入即可。故其对 \(\chi_R(\mathfrak C)\) 的贡献等于 \(v_\mathfrak q(J)[R]_{1,\mathfrak q}\bmod p^2\)，后者由范数确定。

若 \(\mathfrak q\) 分裂，先任选一个分支 \(\mathfrak Q_0\)，令 \(c_i=v_{\tau^i\mathfrak Q_0}(F)\)。坐标 \(\xi_2\) 的共轭作用给 \([R]_{2,\tau^i\mathfrak Q_0}=(1+p)^i[R]_{2,\mathfrak Q_0}\)。所以整轨道贡献为
\[
     v_\mathfrak q(J)[R]_{2,\mathfrak Q_0}
            +p[R]_{1,\mathfrak q}\sum_{i=0}^{p-1}i c_i
                                                          \pmod{p^2}.
 \tag{4}
\]
改参考分支时两项同步改变，总值相同。分母 \(G^p+\varepsilon\) 的赋值在各分支完全相同，故它对 (4) 的第一分支矩贡献零。下面证明任意两个分子分支的公共赋值都有固定上界，因而在固定有限集之外，第二项只需读取分子唯一非零分支的标签和重数。

## 3. 两个分子分支的固定结式

这个结论对把 \(H(y)^{p^3}\) 改为 \(H(y)^{p^r}\) 的所有整数 \(r\ge1\) 成立。固定一个 \(S'\) 中的素，暂用绝对赋值 \(\nu_\ell(\ell)=1\)。假设两个不同相位的分子都有赋值至少 \(b>0\)。重新选第一个相位为 \(w=y\zeta^i\)，第二个为 \(w\zeta^t\)（\(1\le t<p\)）。\(G,\varepsilon,w\) 是单位，两处 \(H\) 都是单位。如果 \(w^p\equiv1\)，只有一个相位的 \(H\) 剩余为一，其余为零。因此同一素上的两个零要求 \(w^p-1\) 为单位。由
\[
 \frac{H(w)^{p^r}}{H(w\zeta^t)^{p^r}}
    =\left(\frac{1-w\zeta^t}{1-w}\right)^{p^r}
\]
知右侧同余一，精度至少 \(b\)。所有 \(p^r\) 次单位根在 \(\ell\ne p\) 处两两相差一个单位，故存在 \(\eta\in\mu_{p^r}\) 使 \((1-w\zeta^t)/(1-w)\equiv\eta\) 达到同一精度。因为 \(w\) 为单位且 \(\zeta^t\ne1\) 于剩余域，排除 \(\eta=1,\zeta^t\)。于是
\[
       \nu_\ell(w-w_0)\ge b,\qquad
               w_0=\frac{1-\eta}{\zeta^t-\eta}.
 \tag{5}
\]
分子及分母的单位根差在所有 \(p\) 外素上是单位。

令 \(s_0=-\zeta w_0^p\)，\(s=(m/v)^p=-\zeta w^p\)，\(z=c/v^p\)。原费马式与 \(G^p\) 写为
\[
 Q_s(z)=(s-z)^p+(1-z)^p+z^p=0,\qquad
 G^p=\mathcal G(s,z)=(-1)^{1+e/2}s^{e/2}
             \prod_{j=2}^e
             \left(\frac{s+\zeta^j-(1+\zeta^j)z}{1-\zeta^j}\right)^{d_j-1}.
 \tag{6}
\]
后式来自 \(\prod\beta_j=R^p\) 及 \(\sum_jd_j=0\)。\(j=1\) 的指数为零。用 \(v^p\) 按齐次次数除掉各因子的尺度后，式 (6) 在 \(z=0\) 也有效。各括号在 \(\ell\not\mid pmvR\) 为单位。

下面核对在特征零中 \(Q_{s_0}(z)=0\) 与 \(\mathcal G(s_0,z)=\varepsilon H(w_0)^{p^r}\) 无公共根。用 \(\nu_p(p)=1\)。

- 若 \(\eta=\zeta^j\) 的阶为 \(p\)，\(w_0\) 的剩余为 \(j/(j-t)\in\mathbb F_p^\times\setminus\{1\}\)，且 \(\nu_p(H(w_0))=-1\)。对 \(Q_{s_0}\) 模剩余域求根，得 \(\bar z=\bar s_0+1=1-\bar w_0\ne0\)，各括号的分子在剩余域为 \(-\bar z\ne0\)。因此各括号赋值 \(-1/e\)，由 \(\sum_{j=2}^e(d_j-1)=-e\) 得 \(\nu_p(\mathcal G(s_0,z))=1\)，而 \(\nu_p(\varepsilon H(w_0)^{p^r})=-p^r\)。
- 若 \(\eta\) 的阶是 \(p^k\)（\(k\ge2\)），则
  \[
  \nu_p(w_0-1)=\frac1e-\frac1{p^{k-1}e},\quad
  \nu_p(w_0^p-1)=p\nu_p(w_0-1)\ge1,\quad
  \nu_p(H(w_0))=-1/p^{k-1}.
  \]
  第一式从 \(w_0-1=(1-\zeta^t)/(\zeta^t-\eta)\) 得出，第二式用二项式的唯一最低项。写 \(\lambda=1-\zeta\)。多项式 \(Q_{s_0}(\lambda W)/\lambda^p\) 整且模最大理想为 \(2W-W^p\)。常数项 \(1-w_0^{p^2}\) 的赋值至少二；一次项用 \(p/\lambda^e\equiv-1\)；其余非最高次项赋值严格大于 \(p/e\)。因此每个根可写 \(z=\lambda W\)，其剩余或者 \(W=0\)，或者 \(W^e=2\)。后一种剩余 \(W\) 不在 \(\mathbb F_p\) 中。式 (6) 的括号剩余为 \((1-j-2W)/j\)，在 \(2\le j\le e\) 均非零。故 \(\mathcal G(s_0,z)\) 为单位，而 \(\varepsilon H(w_0)^{p^r}\) 有负赋值。

因此将两个方程清分母后在系数域的结式非零，清分母所需的固定系数只在 \(p\) 处有分母。由 (5)，实际 \(z\) 代入清分母的两多项式时，两值皆有赋值至少 \(b\)。其中负幂的分母在实际点及 \(s_0\) 的替换点都是单位。结式 Bézout 恒等式给 \(b\le\nu_\ell(\mathcal D)\)，\(\mathcal D\) 是相应非零结式。遍历有限的 \(t,\eta\) 后，所有公共赋值均受固定乘积结式控制。

## 4. 分子与分母的固定交叠

取 \(f=\operatorname{ord}_p(2)\)。可令 \(d_j\equiv0\bmod(p^f-1)\) 对 \(2\le j\le p-2\) 成立，同时保持原模 \(p^3\) 权重及反对称性。这使 \(\varepsilon\equiv1/2\bmod\lambda\)。若分子分母都有赋值至少 \(b>0\)，则 \(H(w)^{p^r}\equiv-1\) 至精度 \(b\)。选 \(\eta\in\mu_{p^r}\) 得 \(H(w)\equiv-\eta\) 至同一精度。用 \(w_0\) 表示下列固定整系数多项式的任一根
\[
                   \sum_{j=0}^{e}Y^j+p\eta Y^{e/2}=0 .
 \tag{7}
\]
该多项式的首项和常数项系数均为一，且在 \(\ell\ne p\) 处取值于 \(w\) 有赋值至少 \(b\)。把它分解成线性因子，可选一个 \(w_0\) 使 \(\nu_\ell(w-w_0)\ge b/e\)。

对 (7) 在 \(p\) 处约化，根均为单位且 \(w_0\equiv1\)。又 \(H(w_0)=-\eta\) 是单位且剩余为 \(-1\)。若 \(\nu_p(w_0-1)<1/e\)，二项式给 \(H(w_0)\) 负赋值；若 \(\nu_p(w_0-1)>1/e\)，则 \(H(w_0)\equiv1\)。因此 \(\nu_p(w_0-1)=1/e\)，由 \(H(w_0)\) 的公式得到 \(\nu_p(w_0^p-1)=p/e\)。对 \(s_0=-\zeta w_0^p\)，第 3 节的 \(Q_{s_0}(\lambda W)/\lambda^p\) 约化仍为 \(2W-W^p\)。当 \(W=0\)，式 (6) 给 \(\mathcal G(s_0,z)/\varepsilon\equiv1\)。当 \(W^e=2\)，有 \(W^p=2W\)，故 \(W\in\mathbb F_{p^f}\)。在此剩余域，
\[
 \prod_{j=2}^e\frac{1-j-2W}{j}=\frac1{2W-1},\qquad
 \mathcal G(s_0,z)/\varepsilon\equiv\frac{2W-1}{1-W}.
\]
第一式由 \(\prod_{j\in\mathbb F_p^\times}(x-j)=x^e-1\) 在 \(x=1-2W\) 求值，第二式使用 \(d_e=-1\) 及其余的附加同余。右侧等于 \(-1\) 会强制 \(W=0\)，矛盾。因此 \(Q_{s_0}(z)\) 与清分母后的 \(\mathcal G(s_0,z)+\varepsilon\) 的固定结式非零。由结式 Bézout 恒等式有 \(b/e\le\nu_\ell(\mathcal D')\)，其中 \(\mathcal D'\) 遍历有限的 \(\eta,w_0\)。

把两类结式的绝对范数相乘得到一个非零整数，可以从它的素因子中取固定例外集 \(\mathcal S_p\)（原 \(F\) 用 \(r=3\)）。在其外，每个 \(S'\) 的分裂素的分子最多有一个上方分支带正重数，且分母只在分子全为单位时有正重数。若该分子素的 \(U_0\not\equiv1\)，其相位可从以下剩余域最大公因子直接恢复
\[
                  \gcd\big(Y^p-U_0,\ A(1-Y)^{p^3}-E(U_0)\big).
 \tag{8}
\]
有分子支撑时这个公因子为一次，因为 \(Y^p-U_0\) 可分且相位唯一。\(U_0\equiv1\) 的分子相位由 \(Y=1,\ A=1\) 判定。式 (4) 在这些素的分支矩等于唯一相位的下标乘以 \(v_\mathfrak q(J)\)，分母则给零。也可以直接用一次公因子的根 \(y_*\) 在底域剩余域读指数，以 \(-m/(v y_*)\) 为 \(p^2\) 次单位根坐标。

## 5. 原整数坐标上的例外素

还可以扩大固定例外集，使 \(\mathfrak C\) 在其外的正负支撑都避开 \(abc\)。只需处理 \(\ell\mid abc\) 而 \(\ell\nmid pmvR\) 的素。使用 (6) 的变量 \(s=(m/v)^p,\ z=c/v^p\)。在这类素上，\((s,z)\) 可保精度地换为以下三个固定端点之一。

| 零坐标 | \(s_0\) | \(z_0\) |
| --- | --- | --- |
| \(a\) | \(-\zeta^t/(1-\zeta^t)\) | \(-\zeta^t/(1-\zeta^t)\) |
| \(b\) | \(1-\zeta^t\) | \(1\) |
| \(c\) | \(-1\) | \(0\) |

第一行由 \((c/b)^p\equiv-1\bmod\ell^{p v_\ell(a)}\) 得 \(c/b\equiv-\zeta^t\) 至同一精度。因为 \(b+c=v^p\) 是单位，\(t\ne0\)，且 \((s,z)\equiv(s_0,z_0)\) 至少保留 \(v_\ell(a)\)。第二行同理用 \(a/c\equiv-\zeta^t\) 和 \(m^p=a+c\) 为单位。第三行由 \(\ell\mid n\) 及 \(a+b=n^p/p\) 得 \((s,z)\equiv(-1,0)\) 至少保留 \(v_\ell(c)\)。在任一行，都可取 \(w_0^p=-s_0/\zeta\) 使实际 \(y\) 与 \(w_0\) 达到该行的精度，因为 \(p\) 个根在 \(\ell\ne p\) 处两两相差一个单位。

在前两行，\(\nu_p(s_0)\) 分别为 \(-1/e,\ 1/e\)，式 (6) 的括号赋值分别全为 \(-2/e,\ -1/e\)。因此两行的 \(\nu_p(\mathcal G(s_0,z_0))\) 同为 \(3/2\)。\(w_0\) 的绝对赋值为 \(\mp 1/(pe)\)，\(H(w_0)\) 的 Laurent 和有唯一最低项，故 \(\nu_p(H(w_0))=-1-1/(2p)\)。在第三行，\(\mathcal G(-1,0)=-1\)，\(w_0\) 是原始 \(p^2\) 次单位根，且 \(\nu_p(H(w_0))=1/p-1\)。三行都给出两个非零固定值
\[
            \mathcal G(s_0,z_0)-\varepsilon H(w_0)^{p^r},
                  \qquad \mathcal G(s_0,z_0)+\varepsilon .
\]
第三行的分母值由 \(\varepsilon\ne1\) 保证，其余非零性直接来自不同赋值。实际分子或分母和相应固定值之间的差，赋值至少为该行零坐标的 \(\ell\) 进赋值。因而两者与该坐标的公共赋值均受固定值约束。取这些有限固定值的绝对范数的分子，加入 \(\mathcal S_p\) 即得所述支撑及重数界。

## 6. 分母贡献消失，惰性分子有界

令 \(\mathfrak C^+=(G^p-\varepsilon H(y)^{p^3})_{S'}\) 为整的分子理想，\(\mathfrak d=(G^p+\varepsilon)_{S'}\) 在 \(K\) 中。则 \(\mathfrak C=\mathfrak C^+/\operatorname{ext}(\mathfrak d)\)，其中 \(\operatorname{ext}\) 是理想延拓。对任一 \(S'\) 上的底域理想 \(\mathfrak a\)，有
\[
     \chi_{A_XT}(\operatorname{ext}\mathfrak a)
                    =p\,\Psi_{\mathfrak a}(G)\bmod p^2 .
 \tag{9}
\]
确实，对 \(A_X\)，范数给 \(p\Phi_{X,2}(\mathfrak a)\)，其模 \(p\) 底数是 \(X\)。对 \(T\)，分裂轨道的乘数和 \(\sum_{i=0}^{p-1}(1+p)^i\equiv p\bmod p^2\)，惰性位置由第 2 节的同一有限域计算给 \(p[T]_{1,\mathfrak q}\)。符号 \((-1)^{1+e/2}\) 是 \(p\) 次幂，所以两项相加为 (9)。

对 \(G,G^p+\varepsilon\) 在 \(K\) 用普通互反。在 \(p\) 处 \(G\) 为局部 \(p\) 次幂。在 \(\ell\mid mv\) 上 \(G\) 的赋值来自有理数，\(G^p+\varepsilon\equiv\varepsilon\)。\(\varepsilon\) 为实单位，其加法符号在复共轭的两素上相反，故此类贡献相消。对 \(\ell\mid R\)，在指定 \(\mathfrak q_\ell\) 上双方是单位。在其余底域相位，若 \(d_t<1\)，则 \(G\) 有极点且 \((G^p+\varepsilon)/G^p\equiv1\)，局部项为零。若 \(d_t>1\)，局部项为 \(-(d_t-1)w_\ell[\varepsilon]_{1,\sigma_t\mathfrak q_\ell}\)。

对各固定 \(t\) 有 \(\Psi_{\sigma_t I_c}(\varepsilon)=0\bmod p\)。可用实圆分单位的二阶范数列形成的底域反共轭字符来验证此式。它在 \(p\) 外不分歧，模 \(p\) 是 \(\varepsilon\) 的字符。对 \(\sigma_t\beta_1\) 用互反，\(p\) 处的有理因子 \(a\) 由反共轭性消去，\(\sigma_t\beta_1/a\) 是局部 \(p^2\) 次幂。由于 \((\beta_1)=I_c^p\)，除以 \(p\) 后即得所述普通符号消失。因此 (9) 在 \(\mathfrak d\) 上为零。又 \(N B_\ast\equiv1\bmod K^{\times p}\)，因为 \(\sum_i i\equiv0\bmod p\)，故 \(\Psi_{\operatorname{ext}\mathfrak d}(B_\ast)=0\)。因此 (1)–(2) 可同时用 \(\mathfrak C^+\) 与 \(J^+=N\mathfrak C^+\) 代替 \(\mathfrak C,J\)。在深度四有
\[
 \boxed{\quad (\Phi_{Z_0,2}+\eta_{T,2})(J^+)-\chi_R(\mathfrak C^+)
                        \equiv p\,\frac{c/p^4}{2a}\pmod{p^2}.\quad}
 \tag{10}
\]
其中 \(J^+\) 由式 (3) 去掉分母因子 \((A+1)^p\) 后的主元取 \(S'\) 部分得到，因为 \(\varepsilon\) 是单位。[实圆分字符的相容性与消失](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#4-第三圆分层上的底域读值)

若 \(\mathfrak q\) 在 \(L_2/K\) 惰性，其唯一上方素被 \(\tau\) 固定。因而在它上面所有分子相位的赋值完全相同。第 3 节的公共赋值界说明，\(\mathfrak C^+\) 的整个惰性部分只由固定结式的素支持，且其重数也受固定界控制。在分裂素上，除去一个同样有界的理想，可以留下至多一个分子相位。具体地，每轨道保留重数最大的分支，其余各支的重数均不超过第 3 节的公共赋值界。一般深度四仍须用实际整数等式联系式 (10) 的底域项与式 (4) 的分支加权和。

## 7. 只取一次 \(p\) 次幂即保留两位

可把构造中的 \(p^3\) 次幂降为 \(p\) 次幂。令
\[
 F_r=\frac{G^p-\varepsilon H(y)^{p^r}}{G^p+\varepsilon},\qquad r\ge1.
\]
在指定 \(\mathfrak Q_\ell\) 上 \(H(y)=1+O(\mathfrak Q_\ell^{2w_\ell})\)，而 \(G^p/\varepsilon-1\) 恰有原赋值 \(w_\ell\)。所以对每个 \(r\ge1\)，\(F_r\) 保留同一中央除子。在同一底域素的其他分支上 \(F_r\equiv1/2\)。在 \(G\) 的极点附近 \(F_r\equiv1\)。在 \(m,v\) 的素因子或 \(R\) 的其他相位上，若 \(G\) 有正赋值，则 \(F_r/(-H(y)^{p^r})\equiv1\)。

对 \(r\ge2\)，上述最后一项在二阶互反中逐素消失。对 \(r=1\)，它在 \(G,F_1\) 的二阶互反中是 \(p\) 倍的普通 Hilbert 符号 \(\{G,H(y)\}_p\)。在每个底域素上合并全部上方素，由范数相容化为 \(G,N_{L_2/K} H(y)\) 的普通符号。通用范数式为
\[
                  N_{L_2/K} H(y)=
                  \frac{(1-U_0)^e}{p^p U_0^{e/2}} .
 \tag{11}
\]
它由 \(H(y)=(1-U_0)/(p(1-y)y^{e/2})\) 及 \(\prod_i y\zeta^i=U_0\) 得出。所讨论的底域素都在 \(L_2\) 分裂，\(U_0\) 是局部 \(p\) 次幂。若 \(\ell\mid m\)，\(1-U_0\) 是主单位，若 \(\ell\mid v\)，其与 \(-U_0\) 之比为主单位，两种情形都给局部 \(p\) 次幂。若 \(\ell\mid R\) 且在 \(\sigma_t\mathfrak q_\ell\)（\(t\ne1\)），则 \(U_0\equiv\zeta^{t-1}\)。所以合并所有这样的 \(\ell\) 后，贡献正比于 \(\Psi_{\sigma_t I_c}(1-\zeta^{t-1})\)，该值为零。证明同第 6 节，用实圆分范数列的底值 \((1-\zeta^{t-1})(1-\zeta^{1-t})\)。它与 \((1-\zeta^{t-1})^2\) 相差一个在这些素上为 \(p\) 次幂的单位根，普通符号相差因子二。因此 \(r=1\) 多出来的驯项之和为零。

在 \(p\) 处 \(G\) 是局部 \(p^2\) 次幂。又 \(v_p(H(y))=1/p-1\)，所以 \(F_r\bmod L_{2,p}^{\times p}\) 仍由底域 \(-\varepsilon/(\varepsilon-1)\) 代表。因为 \(H(y)^{p^r}\) 的绝对极点阶至少 \(p-1\)，代入 \(G^p\equiv-1\) 后的相对误差足以用对数开一个 \(p\) 次根。对 \(B_X,B_\ast\) 用普通互反，第 1 节的局部计算因而也照常成立。由此式 (10) 保持完整的模 \(p^2\) 精度，允许用较低次数的积分分子
\[
                \mathfrak C^+_1=(G^p-\varepsilon H(y)^p)_{S'} .
 \tag{12}
\]
此时 (8) 用 \((1-Y)^p\) 及 \(E_1(U_0)=((1-U_0)/p)^p U_0^{-e/2}\)，第 3 节的双分支例外只需枚举 \(\eta\in\mu_p\)。

## 8. 同一底域范数可以丢掉最后一位

设 \(R\) 不是整数 \(p\) 次幂。在 \(L_2^\times/L_2^{\times p}\) 中，\(R,TR,\varepsilon\) 独立。在一颗 \(p\nmid w_\ell\) 的中央素上，\(R\) 与 \(T\) 在两条不同底域相位的赋值向量模 \(p\) 独立，因为分别为常数与 \(t^{-1}\) 倍的 \(w_\ell\)。\(\varepsilon\) 是单位，在 \(L_2\) 中非 \(p\) 次幂，因为它与 \(\zeta\) 在底域的 Kummer 类独立。又 \((\tau-1)B_\ast\equiv TR\bmod L_2^{\times p}\)，所以 \(B_\ast\) 独立于这三个 \(\tau\) 不变的类。

据此可对 \(L_2\) 的有限阿贝尔 Kummer 合成域用 Chebotarev，取 \(S'\) 中绝对剩余次数一的素 \(\mathfrak Q\)，使
\[
               [R]_{1,\mathfrak Q}=1,\qquad
               [TR]_{1,\mathfrak Q}=[\varepsilon]_{1,\mathfrak Q}
                                    =[B_\ast]_{1,\mathfrak Q}=0 .
\]
可以同时避开任意给定的有限异常素。令 \(\mathfrak Q'=\tau\mathfrak Q\)，则两素范数到 \(K\) 恰相同，且都在 \(M=L_2(\varepsilon^{1/p})\) 分裂，因而各为一个 \(M\) 素的范数。由 \(\tau^{-1}B_\ast/B_\ast\equiv(TR)^{-1}\)，\([B_\ast]_{1,\mathfrak Q'}\) 仍为零。但是
\[
 \chi_R(\mathfrak Q')-\chi_R(\mathfrak Q)=p,\qquad
 \chi_{A_XT}(\mathfrak Q')-\chi_{A_XT}(\mathfrak Q)=-p \pmod{p^2}.
 \tag{13}
\]
后一式也可直接用 \(\chi_{A_X}\) 的范数相容及 \([T]_{1,\mathfrak Q}=-1\) 推出。两种取向满足 (1) 和同一底域范数数据，最后一位不同。这里构造的是具体扩张中的素理想比较。实际分子的取向由式 (8) 选定。一般深度四仍缺利用真实分子等式对式 (10) 的值建立独立约束。[Chebotarev 与范数相容](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 9. 复算范围

[复算程序](verify_complement_norm_phase_moment.py)对 \(H^p,H^{p^3}\) 共检查 1,703 组范数结式、18,879 个分支剩余根、240 组分裂轨道与 130 个惰性符号，以及 408 个准确圆分多项式系数与七个素指数的分母判据。有限模型核对公式。第 3 至第 7 节的一般结式界、分母消失与一次 \(p\) 次幂的精度由赋值、结式和整体互反证明。深度四、其余深度及第一情形的全称排除仍未闭合。
