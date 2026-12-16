# 伯努利恒等式排除中央余因子的最大整数幂

**定理。** 设 \(p\ge5\) 是素数，\(a^p+b^p+c^p=0\) 是假想本原非零整数解，\(h=v_p(c)\ge4\)。令 \(R>0\) 由
\[
             R^p=\frac{a^p+b^p}{p(a+b)}
\]
定义，则 \(R\) 不能是整数 \(p^{h-3}\) 次幂。特别地，\(v_p(c)=4\) 且 \(R\) 是整数 \(p\) 次幂的整个分支被排除，适用于每个 \(p\ge5\)，无需假设 Vandiver，也无需限制不规则指标的数量或位置。

证明在同一个除去 \(p^{h-3}\) 重数的中央理想上计算固定单位 \(\varepsilon_1\) 的剩余根符号。一边由整数分解给出非零值。另一边，比较在指定素具有相同赋值的两次圆分开根，得到若干可逐素开两次根的单位。伯努利递推将 \(\varepsilon_1\) 的单位类写成这些单位的组合，给出矛盾。

## 1. 整数分解与中央理想

记 \(K=\mathbb Q(\zeta_p)\)，\(\zeta=\zeta_p\)，\(e=p-1\)，\(\lambda_t=1-\zeta^t\)，\(\lambda=\lambda_1\)。本原性与费马式给坐标两两互素，且 \(p\nmid ab\)。两侧因式 \((D+c)\) 与 \((D^p+c^p)/(D+c)\) 的公因子只可能来自 \(p\)，而 \(p\nmid D+c\)。因此存在带符号的整数 \(m,v\)，满足 \(m^p=a+c,\ v^p=b+c,\ m\mid b,\ v\mid a\)。令 \(s=a+b\)，则提升指数公式给 \(v_p(s)=ph-1\)。分解 \(a^p+b^p\) 时剥去共用的 \(p\)，得到上述整数 \(R\) 与整数 \(n\)，满足
\[
       -c=nR,\qquad n^p=p(a+b),\qquad \gcd(n,R)=1 .
       \tag{1}
\]
确实，\(\ell\ne p\) 若同时整除 \(s\) 和 \((a^p+b^p)/s\)，将后一式在 \(b=-a\) 约化会给 \(p a^{p-1}\)，与 \(\ell\nmid pa\) 矛盾。在 \(p\) 处，\((a^p+b^p)/s\) 的赋值恰为一。这证明除去 \(p\) 后的非高余因子是整数 \(p\) 次幂，也给出 (1)。

置
\[
       \beta_t=\frac{a+\zeta^t b}{\lambda_t},\qquad
       (\beta_1)=I_c^p,\qquad N I_c=R .
\]
在 \(p\) 处，\(\beta_t/a-1=s\zeta^t/(a\lambda_t)\) 的 \(\lambda\) 赋值为
\[
                         L=(ph-1)e-1 .
                         \tag{2}
\]
在 \(p\) 外，\((a+\zeta^t b)\) 的不同相位在各素处互素，故每个非零赋值都是 \(p\) 的倍数。对每个 \(\ell\mid R\)，\(-a/b\) 在 \(\mathbb F_\ell^\times\) 中具有阶 \(p\)，所以 \(\ell\) 在 \(K/\mathbb Q\) 完全分裂。\(I_c\) 在该有理素上只包含满足 \(\zeta\equiv-a/b\) 的指定素 \(\mathfrak q_\ell\)，重数 \(v_\ell R\)。在此有
\[
            (-m/v)^p\equiv\zeta,\qquad \ell\equiv1\bmod p^2 .
            \tag{3}
\]
最后一个同余来自剩余域中的阶 \(p^2\) 元素 \(-m/v\)。范数式 \(\prod_{t=1}^e\beta_t=R^p\) 也直接给出 \(N I_c=R\)。

反设 \(R=R_0^{p^{h-3}}\)。定义整理想 \(\mathfrak C\) 满足 \(\mathfrak C^{p^{h-3}}=I_c\)，它在每个指定素的重数为 \(w_0=v_\ell R_0\)。因而
\[
                    (\beta_1)=\mathfrak C^{p^{h-2}} .
                    \tag{4}
\]
以 \(\Psi_{\mathfrak C}\) 记在这些指定素上按 \(w_0\) 求和的加法 \(p\) 次剩余符号，用 \(\zeta\) 定坐标。若参数是一族逐素 \(p\) 次根，(3) 使根之间的 \(\mu_p\) 差异在此符号上平凡。

## 2. 只在所需的类群坐标开根

令 \(\omega\) 是模 \(p\) 乘法群的 Teichmüller 字符，\(A_i\) 表示 \(K\) 类群的 \(p\) 部分中 \(\omega^i\) 分量。选 \(d_{i,t}\equiv\omega(t)^{-i}\bmod p^{h-1}\)，保持 \(d_{i,1}=1,\ \sum_t d_{i,t}=0\)。所用 \(i\) 为 \(1\)、\(p-2\)，以及满足 \(p\nmid\operatorname{num}(B_i)\) 的偶数 \(2\le i\le p-3\)。令
\[
     F_i=\prod_{t=1}^e\beta_t^{d_{i,t}},\qquad
     U_i=\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{d_{i,t}},\qquad
     \varepsilon_i=\zeta^{-1/2}U_i .
     \tag{5}
\]
半指数在模 \(p\) 取值。因为 \(U_i/\overline U_i=\zeta\)，\(\varepsilon_i\) 是实圆分单位。

对所有这些 \(i\)，可以取 \(S_i\in K^\times\) 使
\[
        S_i^{p^{h-2}}=F_i,\qquad S_i\equiv1\bmod\lambda^2 .
        \tag{6}
\]
下面说明每一步开根所用的坐标。由 (2) 与系数和零，\(F_i\) 在 \(p\) 处深至 \(L\)。取出 \(j\) 个 \(p\) 次根后，局部深度至少 \(L-je\)。在 \(j<h-2\) 时，下一次局部开根仍可在 \(K_\lambda\) 内用对数完成。在其他素处，(4) 给出被 \(p\) 整除的赋值。已取得的根仍有模 \(p\) Kummer 权重 \(i\)，因为比较共轭时系数差是 \(p^{h-1}\) 的倍数，开了 \(j\) 层后的差仍是 \(p\) 次幂。余下的 \(\beta_t\) 乘积也有系数和零。比较的两边都在 \(1+\lambda^2O_{K_\lambda}\)，消去额外的 \(\mu_p\) 相位。

- \(i=1\) 时，若根式不是全局 \(p\) 次幂，会得到处处不分歧的权重零扩张。\(A_0=0\)，因为对理想取全共轭乘积是有理范数的延拓。
- 对正则偶权重 \(i\)，同一个不分歧 Kummer 障碍落在 \(A_{1-i}=A_{p-i}=0\)。这里用 Herbrand 定理的必要方向。
- \(i=p-2\) 时，用 Herbrand 的 \(B_2=1/6\) 情形得到 \(A_i=0\)。根式的 \(p\) 次根理想类是 \(A_i[p]\) 中的元素，故可主化。取掉主理想的 \(p\) 次幂后，根式类来自单位的权重 \(i\) 分量。CM 域中的单位与其共轭之商是单位根，故单位模 \(p\) 的奇部分只有权重一。\(i=p-2\ne1\bmod e\)，所余单位类为零。

这些步骤每次给出全局开根，再用局部相位规范继续迭代。引理只用相应的一项类群消失。[Herbrand 原文](https://www.numdam.org/item/JMPA_1932_9_11__417_0/) [Kummer 对偶与非分歧类域](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 3. 固定圆分单位的非零符号

先用 \(S_1\) 计算有理数的符号。对 \(\ell\mid a\)，将 \(\beta_t/\beta_{p-t}\) 约化得 \(-\zeta^t\)。对 \(\ell\mid b\)，得 \(-\zeta^{-t}\)。由于 \(d_{1,p-t}\) 可取为 \(-d_{1,t}\)，
\[
      S_1^{p^{h-2}}\equiv
            \begin{cases}
               \pm\zeta^{e/2},&\ell\mid a,\\
               \pm\zeta^{-e/2},&\ell\mid b .
            \end{cases}
      \tag{7}
\]
记 \(f_\ell\) 为 \(\ell\) 在 \(K\) 的剩余次数，\(Q_\ell=\ell^{f_\ell}\)。式 (7) 迫使 \(Q_\ell\equiv1\bmod p^{h-1}\)，并使 \(S_1\) 在这些素上的普通 \(p\) 次剩余指数分别为 \(\pm(e/2)(Q_\ell-1)/p^{h-1}\)，正负与 (7) 的指数相同。

对 \(S_1\) 应用有理整数 \(v\) 或有理比值 \(m/v\) 的普通 Kummer 字符互反。在 \(\ell\mid a b\) 的底域素上，单位主元 \(S_1\) 的局部项是它的剩余指数乘整数底数的负赋值。每个 \(\ell\) 有 \(e/f_\ell\) 个底域素。在中央，\(S_1\) 的赋值为 \(d_{1,t}w_0\)，字符随共轭 \(\sigma_t\) 乘 \(t\)，所以全部标签给 \(e\) 倍的指定理想读值。在 \(p\) 处 \(S_1\) 是局部 \(p\) 次幂。合并各处后，利用 \(\log(\ell^{f_\ell})\equiv\ell^{f_\ell}-1\bmod p^h\)，得到
\[
 \Psi_{\mathfrak C}(v)
             =\frac12\,\frac{\log(v^e)}{p^{h-1}},\qquad
 \Psi_{\mathfrak C}(m/v)
             =-\frac12\,\frac{\log((mv)^e)}{p^{h-1}}
                                 \quad\text{于 }\mathbb F_p .
 \tag{8}
\]
这里 \(v\mid a,\ m\mid b\)，所以计算比值时两个对数项同号。上述有理 \(p\) 进对数只用 \(1+p\mathbb Z_p\) 上的级数。[局部与整体互反及算术 Frobenius](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

把 \(b=s-a\) 代入整数商 \(R^p=(a^p+b^p)/(ps)\)，二项式展开给 \(R^p\equiv a^e\equiv b^e\bmod p^{ph-1}\)。又 \((mv)^p=ab+cs+c^2\)，故
\[
           \log((mv)^e)\equiv2\log R\bmod p^{2h-1}.
           \tag{9}
\]
由 (3)，\(\Psi_{\mathfrak C}(m/v)\equiv(R_0-1)/p^2\bmod p\)。式 (8)–(9) 给同一个量的相反数，因为 \(\log R=p^{h-3}\log R_0\)。于是 \(R_0\equiv1\bmod p^3\)，\(R\equiv1\bmod p^h\)。现在用 \(v^p=b+c\) 及 \(b^e\equiv R^p\) 得
\[
                \log(v^e)\equiv e p^{h-1}\frac{c/p^h}{b}
                                                    \pmod{p^h}.
                \tag{10}
\]

令 \(T_1=S_1^{p^{h-3}}\)。对 \(\mathfrak C\) 的指定素，\(\beta_t\equiv-\zeta b\,\lambda_{t-1}/\lambda_t\)（\(t\ne1\)）。从 \(\prod_t\beta_t=R^p\) 及 \(\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{-1}=-\zeta^{-1}\) 得
\[
   (T_1/R)^p=\prod_{t=2}^e\beta_t^{d_{1,t}-1}\equiv -b^{-e}U_1 .
\]
因此 \(-v^e T_1/R\) 给 \(U_1\) 的剩余 \(p\) 次根。\(T_1/R=(S_1/R_0)^{p^{h-3}}\) 本身是 \(p\) 次幂，所以根的符号为 \(e\,\Psi_{\mathfrak C}(v)=-\Psi_{\mathfrak C}(v)\)。换成 \(\varepsilon_1^{1/p}\) 时多出的 \((-m/v)^{-1/2}\) 相位，其符号由 \(R_0\equiv1\bmod p^3\) 消失。结合 (8)、(10) 及 \(b\equiv-a\bmod p\)，得到
\[
           \boxed{\ \Psi_{\mathfrak C}(\varepsilon_1^{1/p})
                  =\frac{e}{2a}\frac{c}{p^h}\ne0
                        \quad\text{于 }\mathbb F_p.\ }
           \tag{11}
\]

## 4. 普通圆分单位符号在同一理想上为零

这个步骤保证在圆分单位群模 \(p\) 次幂上比较剩余根符号时，可以使用真正的 \(p\) 次幂关系。对每个 \(1\le t\le e\)，取 \(L_j=\mathbb Q(\xi_j)\)，其中 \(\xi_1=\zeta,\ \xi_j^p=\xi_{j-1}\)。取实范数列 \(Y_j=(1-\xi_j^t)(1-\xi_j^{-t})\)，它在 \(p\) 外是单位，底值 \(Y_1=\lambda_t\overline{\lambda_t}\)。范数相容由 \(N_{L_j/L_{j-1}}(1-\xi_j^{\pm t})=1-\xi_{j-1}^{\pm t}\) 给出。

取 \(j=h-1\)、\(\tau:\xi_j\mapsto\xi_j^{1+p}\)，置
\[
        A=Y_j^{\sum_{u=0}^{p^{j-1}-1}(1+p)^{-u}\tau^u}
                 \quad\bmod L_j^{\times p^j}.
\]
因 \(\tau A\equiv A^{1+p}\)，Kummer 字符在 \(\tau\) 共轭下不变。\(L_j(A^{1/p^j})/K\) 阿贝尔，因为相对 Kummer 群居中心且圆分商循环。复共轭在相对群上反转，在圆分商上平凡，故可将相对字符唯一反共轭延拓成底域字符 \(F\) 模 \(p^j\)，在 \(p\) 外不分歧。其模 \(p\) 根式为 \(Y_1\)，因为群环系数模 \(p\) 全为 1，范数给 \(A\equiv Y_1\bmod L_j^{\times p}\)。底域两字符之差若经过圆分商，又反共轭，则为零。[同一有限圆分投影](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md)

对 \(\beta_1\) 作整体互反。由 (2)，\(\beta_1/a\) 在 \(K_\lambda\) 是 \(p^j\) 次幂，\(a\) 是有理数，其局部反共轭字符为零。由 (4)，得 \(p^{h-2}F(\mathfrak C)=0\bmod p^{h-1}\)，于是 \(\Psi_{\mathfrak C}(Y_1)=0\)。在所有指定素，\(\lambda_t\overline{\lambda_t}=-\zeta^{-t}\lambda_t^2\)，且 \(\zeta\) 是剩余 \(p\) 次幂。因此 \(\Psi_{\mathfrak C}(\lambda_t)=0\)。特别地，实圆分单位群 \(C\)（由 \(-1\) 与 \(\eta_t=\zeta^{(1-t)/2}\lambda_t/\lambda\) 生成）满足
\[
                        \Psi_{\mathfrak C}(C)=0.
                        \tag{12}
\]

## 5. 伯努利关系给出矛盾

以 \(i_*=p-2\) 为比较坐标，置 \(Q_i=\varepsilon_i/\varepsilon_{i_*}\)。对每个 \(\mathfrak q_\ell\mid\mathfrak C\)，\(S_i/S_{i_*}\) 是单位，因为两个根在该处的赋值都是 \(w_0\)。在其 \(p^{h-2}\) 次幂中，乘积的 \(t=1\) 因子抵消。其余因子以 \(\beta_t\equiv-\zeta b\,\lambda_{t-1}/\lambda_t\) 约化，公因子 \(-\zeta b\) 也由系数和零抵消。因此
\[
          (S_i/S_{i_*})^{p^{h-2}}\equiv Q_i
                                  \pmod{\mathfrak q_\ell}.
          \tag{13}
\]
因为 \(h-2\ge2\)，每个 \(Q_i\) 在这些素上都是 \(p^2\) 次幂。其任一剩余 \(p\) 次根的普通符号为零。

为比较实际单位，取形式格中由 \(\{t,-t\}\) 标号的系数和零子空间，模 \(p\) 后以偶指标 \(2\le l\le p-3\) 的矩 \(\sum x_t t^l\) 作为坐标。乘法群模 \(\{\pm1\}\) 的字符正交给出这些矩的可逆性。系数和零的基差映到 \(\eta_t\)，因此矩相等给实际实圆分单位模 \(C^p\) 的相等。

按 (5)，\(\varepsilon_i\) 的 \(l\) 坐标为
\[
 \sum_{t=2}^e t^{-i}\big((t-1)^l-t^l\big)
     =1-(-1)^i\mathbf 1_{l>i}\binom li\quad\text{于 }\mathbb F_p .
     \tag{14}
\]
展开二项式后，完整的 \(t\) 求和只留下次数 \(i<l\) 的项。去掉 \(t=1\) 项再加 1。故 \(\varepsilon_{i_*}\) 的各坐标均为 1，\(Q_1\) 的坐标为 \(l\)，\(Q_i\) 的偶权重坐标为 \(-\mathbf 1_{l>i}\binom li\)。

伯努利递推给每个偶 \(l\ge2\)
\[
       \sum_{i=0}^{l-1}\binom li B_i=0,\qquad
       l+1=\frac32 l-
              \sum_{\substack{2\le i<l\\ i\ {\rm even}}}\binom li B_i .
       \tag{15}
\]
这里 \(B_1=-1/2,\ B_i=0\) 对奇 \(i>1\)。所用 \(B_i\) 都在 \(\mathbb Z_{(p)}\)，因为递推只除以 \(i+1<p\)。不规则指标的 \(B_i\) 在模 \(p\) 为零，故 (14)–(15) 只用已有两次开根的坐标，给出
\[
        [\varepsilon_1]=\frac32[Q_1]
              +\sum_{\substack{2\le i\le p-3,\ i\ {\rm even}\\
                               p\nmid\operatorname{num}(B_i)}}
                        B_i[Q_i]\qquad\text{在 }C/C^p .
        \tag{16}
\]
因此可在每个指定素上把 \(\varepsilon_1\) 的一个 \(p\) 次根取作这些 \(Q_i\) 的根的乘积，再乘一个共同的圆分单位。式 (13) 消去各根的符号，式 (12) 消去这个共同单位的加权符号。于是 \(\Psi_{\mathfrak C}(\varepsilon_1^{1/p})=0\)，与 (11) 矛盾。证毕。

## 6. 侧余因子对中央素数的限制

**定理。** 在同样的第二情形中，令 \(-F=M_D W_D\)，其中 \(D=a\) 或 \(b\)，\(F\) 为另一单位坐标，\(M_D^p=D+c\)。若 \(h\ge4\) 且 \(W_D\) 是整数 \(p^{h-3}\) 次幂，则存在 \(\ell\mid R\) 满足
\[
                   p\nmid v_\ell R,\qquad v_p(\ell-1)<h-1 .
                   \tag{17}
\]
由 (3)，在深度四时这颗素的 \(v_p(\ell-1)\) 恰为 2。

写 \(W=W_D=W_0^{p^{h-3}}\)，\(\alpha_t=D+\zeta^t c\)。设 \(\mathfrak B^{p^{h-2}}=(\alpha_1)\)。它存在是因为 \(p\) 外的侧线性因子两两互素，且 \(\prod_{t=1}^e\alpha_t=W^p\)。每个 \(\ell\mid W\) 的指定素满足 \(D\equiv-\zeta c\)，重数为 \(v_\ell W_0\)。这些素满足 \(\ell\equiv1\bmod p^2\)，因为中央权重一的一次开根在 \(\ell\mid ab\) 处给出式 (7) 的 \(p\) 次根。这一步只用 \((\beta_t)\) 已是 \(p\) 次理想。记 \(\Psi=\Psi_{\mathfrak B}\)，并在每颗指定素选 \(\xi_2^p=\zeta\)。有
\[
     (M_D/M_F)^p=\lambda,\qquad
     \left(-\frac n{M_F\xi_2}\right)^p=p,\qquad
     \Xi:=\Psi(\xi_2)=\frac{\log W}{p^{h-1}}\quad\text{于 }\mathbb F_p .
     \tag{18}
\]
前两式在剩余域成立，分别由 \(M_D^p=D+c,\ M_F^p=F+c\) 及 \(n^p=p(D+F)\) 给出。末式来自 \(\ell\equiv1\bmod p^2\) 和 \(N\mathfrak B=W_0\)。

将第 2 节的开根法用于 \(\alpha_t\)，得到 \(S_i^{p^{h-2}}=\prod_t\alpha_t^{d_{i,t}}\)。在 \(p\) 处用 \(\alpha_t/(D+c)\) 的深度 \(he+1\)，足够开到所需次数。同样可为任意正则偶权重 \(k\) 取得互补奇权重 \(p-k\) 的根，因为 \(A_{p-k}=0\) 且该奇权重的全局单位为零。第 4 节的有限反共轭提升对 \((\alpha_1)=\mathfrak B^{p^{h-2}}\) 适用，\(\alpha_1/(D+c)\) 在 \(p\) 处是局部 \(p^{h-1}\) 次幂。因此 \(\Psi(C)=0\)，其中 \(C\) 是同一实圆分单位群。

对 \(S_1\) 用有理底数的普通互反。在 \(\ell\mid D\)，其 \(p^{h-2}\) 次幂约化为 \(\zeta^e\)。在 \(\ell\mid M_D\)，因 \(D\equiv-c\)，约化为 \(\pm\zeta^{e/2}\)。与 (8) 同样保重数，得到
\[
      \Psi(D)=\frac{\log(D^e)}{p^{h-1}},\qquad
      \Psi(M_F)=\frac{\log(M_F^e)}{p^{h-1}},\qquad
      \Psi(M_D)=\frac12\frac{\log(M_D^e)}{p^{h-1}}
                              \quad\text{于 }\mathbb F_p.
      \tag{19}
\]
在 \(\mathfrak B\) 的指定素，\(D\equiv-\zeta M_F^p\) 是 \(p\) 次剩余，故 \(\log(D^e)\equiv0\bmod p^h\)。因为 \(\log(F^e)\equiv\log(D^e)\bmod p^{ph-1}\) 且 \(F^e=M_D^e W^e\)，式 (19) 给 \(\Psi(M_D)=-e\Xi/2=\Xi/2\)。

定义侧单位
\[
   \widetilde U_i=\lambda\prod_{t=2}^e\lambda_{t-1}^{d_{i,t}},\qquad
   U_i^+=\zeta^{-(1+\sum_t t d_{i,t})/2}\widetilde U_i,\qquad
   Q_i^+=U_i^+/U_{i_*}^+,\quad i_*=p-2 .
\]
\(U_i^+\) 是实圆分单位。\(U_1^+=\widetilde U_1\)，而 \(U_i^+=\zeta^{-1/2}\widetilde U_i\) 对本页其余所用权重成立。在指定素上 \((S_i/S_{i_*})^{p^{h-2}}\equiv\widetilde U_i/\widetilde U_{i_*}\)。因此正则偶 \(k\) 的 \(Q_k^+\) 逐素是 \(p^2\) 次幂，而 \(\zeta^{-1/2}Q_1^+\) 逐素是 \(p^2\) 次幂。特别地
\[
             \Psi((Q_k^+)^{1/p})=0,\qquad
             \Psi((Q_1^+)^{1/p})=\Xi/2 .
             \tag{20}
\]

令 \(H^+=\zeta^{-e/2}\lambda^e/p\)。形式坐标为 \(U_i^+\) 的 \(1-(-1)^i\mathbf1_{l\ge i}\binom li\) 与 \(H^+\) 的 \(e\)，所以 \([U_1^+H^+]=[Q_1^+]\) 在 \(C/C^p\)。另一方面，置 \(T=S_1^{p^{h-3}}\)，在指定素按 \(W^p=\prod\alpha_t\) 计算，
\[
          (T/W)^p\equiv -c^{-e}U_1^+/p.
\]
用 (18) 中两个剩余根，\(U_1^+H^+\) 的一个剩余 \(p\) 次根为 \(-M_D^e(T/W)\xi_2^{-e/2}\)。\(T/W=(S_1/W_0)^{p^{h-3}}\) 是 \(p\) 次幂，因此其加权符号为 \(e\Psi(M_D)-(e/2)\Xi=0\)。由 \(\Psi(C)=0\) 和 (20)，得到 \(\Xi=0\)。现在 \(\log(M_D^e)\equiv0\bmod p^h\)。展开 \(p\log(M_D^e)=\log(D^e)+e\log(1+c/D)\)，并用 \(\log(D^e)\equiv p\log R\)，得 \(\log R/p^{h-1}\equiv (c/p^h)/D\bmod p\)。再展开 \(p\log(M_F^e)\)，因为 \(F\equiv-D\bmod p\)，(19) 给
\[
                   \Psi(M_F)=2(c/p^h)/D\quad\text{于 }\mathbb F_p .
                   \tag{21}
\]

假设 (17) 失败。对 \(\ell\mid R\)，\(S_i^{p^{h-2}}\equiv1\)，因此只要 \(p\nmid v_\ell R\)，当地的 \(r_\ell\ge h-1\) 使 \(S_i\) 的剩余为 \(p\) 次幂。对 \(S_1\) 和有理底数 \(R\) 互反，便得 \(\Psi(R)=0\)。由于 \(c\equiv M_F^p\) 于指定素，(1) 给 \(\Psi(n)=0\)。用 \((T/W)^p\equiv-c^{-e}U_1^+/p\) 和 (18)、(21) 得
\[
                  \Psi((U_1^+)^{1/p})=-4(c/p^h)/D\ne0 .
                  \tag{22}
\]

对于正则偶 \(k\)，记 \(V_k=\prod_t\lambda_t^{d_{k,t}}\)。中央权重 \(k\) 的一次根 \(T_{k,c}\) 在 \(\mathfrak B\) 指定素的 \(p\) 次幂约化为 \(V_k^{-1}\)。用 \(S_{p-k}\) 与 \(T_{k,c}\) 的 \(p\) 次 Hilbert 互反。两权重之和为 \(1\bmod e\)，同一有理素的标签等值。在 \(I_c\) 上，\(v_\ell R\) 与 \(S_{p-k}\) 的剩余符号至少有一项为零模 \(p\)，因为假设 (17) 失败。于 \(p\) 项也为零。因此 \(\Psi(V_k^{1/p})=0\)。

现在 \(V_k\) 的形式坐标为 \(e\,\delta_{lk}\)。在侧单位的二项式坐标中保留 \(l=k\) 的项后，(15) 给
\[
       [U_1^+]=\frac32[Q_1^+]
         +\sum_{k\ {\rm regular\ even}} B_k
                  \left([Q_k^+]+\frac1e[V_k]\right)
                               \quad\text{在 }C/C^p .
       \tag{23}
\]
式 (20)、\(\Xi=0\)、\(\Psi(V_k^{1/p})=0\) 及 \(\Psi(C)=0\) 使 (23) 的剩余根符号为零，与 (22) 矛盾。于是 (17) 成立。特别地，更深层也不能同时有 \(W_D\) 为整数 \(p^{h-3}\) 次幂、\(R\) 为整数 \(p\) 次幂。

## 7. 适用范围与复核

中央定理排除了第二情形在每个 \(h\ge4\) 的 \(R=R_0^{p^{h-3}}\) 分支。等价地，在这个深度的任何假想解中，至少有一颗中央非高素的重数不能被 \(p^{h-3}\) 整除。特别地，深度四的其余候选必须有一个中央重数非 \(p\) 倍的素。如果同一候选还有一个侧余因子为整数 \(p\) 次幂，则这个中央素可以取成 \(v_p(\ell-1)=2\)。一般深度四仍需排除，第一情形及第二情形的其余整数幂分支也仍待闭合。

外部部分定理是 Herbrand 的必要方向，以及标准局部和整体类域论与 Kummer 对偶。证明其余步骤由整数分解、圆分范数、形式矩与伯努利递推给出。上一稿中央非零值的推导在第 3 节以普通符号重新证明。[此前的高层中央符号](SECOND_CASE_SHARED_RATIO_THIRD_PHASES.md#6-固定圆分单位在原重数及除-p-重数上的读值)

[复算程序](verify_maximal_central_power_exclusion.py)直接比较式 (16) 对实单位生成元的 818 项指数及 803 个形式矩，覆盖 11 个不规则伯努利零系数。另在有限域复核 654 个中央剩余表达式，并复算 60 个深度 \(4,5,8\) 的局部对数首项。侧式 (23) 的 818 项单位指数与 720 个侧剩余及复共轭式也通过复核。有限计算校验公式，分支排除来自正文的全称论证。
