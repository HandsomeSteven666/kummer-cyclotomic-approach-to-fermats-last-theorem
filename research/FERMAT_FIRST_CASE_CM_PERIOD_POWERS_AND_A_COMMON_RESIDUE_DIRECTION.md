# 第一情形在四次、六次圆分子域中的同时开根

设 \(a^p+b^p+c^p=0,\ p\nmid abc\) 为本原非零整数解。下列命题涉及原整数坐标的三条边，适用于三点和六点两种剩余类轨道。取下列两种情形之一：

| 素指数 | \(f\) | \(\Phi_f(Z)\) | 系数环 |
|---|---:|---|---|
| \(p>5,\ p\equiv5\bmod8\) | 4 | \(Z^2+1\) | \(\mathbf Z[i]\) |
| \(p>7,\ p\equiv7\bmod12\) | 6 | \(Z^2-Z+1\) | \(\mathbf Z[\zeta_6]\) |

令 \(K=\mathbf Q(\zeta_p)\)，\(F\subset K\) 为 \(f\) 次子域，\(s=(p-1)/f\) 为奇数且大于一。取 \(g\) 生成 \(\mathbf F_p^\times\)，记 \(\sigma\) 为 \(\zeta_p\mapsto\zeta_p^g\) 在 \(F\) 上的限制。复共轭在 \(F\) 上是 \(\sigma^{f/2}\)。每条边取其两端 \(B,A\)，令 \(X_i=B+A\zeta_p\)，\((X_i)=\mathfrak b_i^{N_i}\)，其中 \(N_i=p^{d_i+1}\) 为该理想的最高 \(p\) 幂深度。置
\[
   \eta_i=N_{K/F}X_i,\qquad Q_i=\eta_i/\bar\eta_i .
\]

## 1. 同一个二项群环算子给三条边开根【本稿推导】

存在只取决于 \(p,g\) 的两个整数 \(u,v\)，使三条边同时满足
\[
                   Q_i^u\,\sigma(Q_i)^v=Y_i^{N_i},
         \qquad Y_i\in F^\times,\quad Y_i\bar Y_i=1 .                 \tag{1}
\]
四次情形满足 \(u^2+v^2=p,\ |u|+|v|\le\sqrt{2p}\)；六次情形可取 \(u,v\ge0,\ u^2+uv+v^2=p,\ u+v\le2\sqrt{p/3}\)。两种情形都有 \(p\nmid uv\)。

**证明。** \(F\) 的负 \(p\) 类群仅能有两个互逆的精确 \(f\) 阶特征，六次时另有二次特征。二次奇特征的类群为零。对两个精确 \(f\) 阶特征，普通类群的长度之和至多一，故负 \(p\) 部至多一条 \(\mathbf F_p\) 线。这些结论来自一阶广义 Bernoulli 数的共轭范数界，且 \(F\) 的类群延拓到 \(K\) 在 \(p\) 部单射。[逐特征阶长度与小阶的证明，第 1、2 节](FERMAT_FIRST_CASE_CHARACTER_ORDER_BOUNDS_AND_QUADRATIC_NORMS.md)

若有这条线，令 \(\lambda\in\mathbf F_p\) 为 \(\sigma\) 在其上的特征值；否则任选 \(\Phi_f\) 的一个模 \(p\) 根作 \(\lambda\)。在表中系数环，代入 \(\zeta_f\mapsto\lambda\bmod p\) 的核为范数 \(p\) 的素理想。两环均为范数欧几里得环（最近方格点或三角格点到任意复数的距离小于一），故该理想有生成元 \(u+v\zeta_f\)，其复范数为 \(p\)。六次时用单位旋转至 \(0\le\arg\le\pi/3\) 得非负系数；两条系数界随即由二次型得到。因 \(p\) 不是平方，且系数绝对值小于 \(p\)，两系数均模 \(p\) 非零。于是 \(u+v\sigma\) 在整个负 \(p\) 类群上为零。

令 \(\mathfrak e_i=N_{K/F}\mathfrak b_i\)，则 \(C_i=\mathfrak e_i/\bar{\mathfrak e_i}\) 的类属于负 \(p\) 部，且 \(C_i^{N_i}=(Q_i)\)。因此 \(C_i^{u+v\sigma}\) 为主理想，写 \(Q_i^{u+v\sigma}=\epsilon z^{N_i}\)，其中 \(\epsilon\) 为单位。除以复共轭得 \((Q_i^{u+v\sigma})^2=(\epsilon/\bar\epsilon)(z/\bar z)^{N_i}\)。单位比的所有复绝对值均为一，所以是单位根。域 \(F\subsetneq K\) 的单位根只有 \(\pm1\)，二者均为 \(N_i\) 次幂。因 \(2,N_i\) 互素，\(Q_i^{u+v\sigma}\) 本身为 \(N_i\) 次幂。取相对范数给 \((Y_i\bar Y_i)^{N_i}=1\)，又 \(Y_i\bar Y_i\) 全正，得 (1)。

四次时，群环中的 \((u+v\sigma)(u+v\sigma^{-1})\) 在范数一元素上作用为 \(p\)，因为 \(\sigma^2(Q)=Q^{-1}\)。将 (1) 再作用 \(u+v\sigma^{-1}\) 并在 \(F^\times\) 消去 \(p\)，得
\[
                    Q_i=\big(Y_i^{\,u+v\sigma^{-1}}\big)^{p^{d_i}} .
\]
六次时同一结论对 \(W_i=Q_i^{1+\sigma}\)、\(Z_i=Y_i^{1+\sigma}\) 成立，把右侧的 \(Y_i\) 换为 \(Z_i\)。这是因为 \(\Phi_6(\sigma)(1+\sigma)=1+\sigma^3\) 杀去范数一元素，而 \((u+v\zeta_6)(u+v\zeta_6^{-1})=p\)。

## 2. 任意多个辅助素只能选择同一方向

取素数 \(\ell=1+kp,\ p\nmid k\)。第一情形的 Furtwängler 同余保证 \(\ell\nmid abc\)：若整除某坐标，必有 \(\ell^{p-1}\equiv1\bmod p^2\)，与 \(\ell=1+kp\) 冲突。若在某边有 \(A/B\) 的 \(p\) 次幂模 \(\ell\) 等于 \(-1\)，原方程将迫使对面坐标为零，故这种情况也被排除。[原边素因子的模 \(p^2\) 条件](FIRST_CASE_FOURTH_TEICH_LIFT.md)

在 \(\mathbf F_\ell\) 中选取 \(p\) 次本原根 \(\xi\)，记 \(H=\langle g^f\rangle\subset\mathbf F_p^\times\)。对满足 \(t^p\ne-1\) 的非零 \(t\) 定义
\[
    P_j(t)=\prod_{h\in H}(1+t\xi^{g^jh}),\qquad
    \xi^{s_j(t)}=\left(\frac{P_j(t)}{P_{j+f/2}(t)}\right)^k
        \quad(j\bmod f),\quad s_j(t)\in\mathbf F_p .
\]
按 \(\zeta_p\mapsto\xi\) 约化时，这是 \(\sigma^j Q_i\) 在 \(t=A/B\) 的 \(p\) 次剩余符号指数。\(B\) 在分子、分母中相消。由 (1)，所有三边、所有上述 \(\ell\) 和每个 \(j\) 均满足
\[
                  s_{j+1}(t)=\lambda s_j(t),\qquad
                  \lambda=-u/v\bmod p,\quad \Phi_f(\lambda)=0.        \tag{2}
\]
变换 \(\xi\) 只会循环移位并同时缩放各项，保留斜率。给定 \(p\) 时有两个可能的斜率，必须跨辅助素共用其中一个。

为作有限检验，令 \(S_\lambda(\ell)\) 包含满足 (2) 的全部合法 \(t\)。将坐标归一到 \((1,x,y)\)，则反例给
\[
             1+x^p+y^p=0,\qquad
             x,y,y/x\in S_\lambda(\ell) .                              \tag{3}
\]
因而若对选定的若干 \(\ell\)，每个可能的 \(\lambda\) 至少被其中一颗排除，则此素指数的整个第一情形无解。该论证允许不同 \(\ell\) 下的 \(x,y\) 不同。

**整数复核【本稿计算】。** 下表中 \(g\) 一律选模 \(p\) 最小正原根，\(\xi\) 取模 \(\ell\) 最小正原根的 \(k\) 次幂。按从小到大排列斜率。总数为全部非零归一化解数；“可分选”容许三边各自从两个斜率择一，最后两列才固定同一斜率。

| \(p\) | \(f\) | \(\ell\) | 两斜率 | 总数 | 可分选 | 固定第一根 | 固定第二根 |
|---:|---:|---:|---|---:|---:|---:|---:|
| 37 | 4 | 223 | 6, 31 | 2738 | 12 | 0 | 0 |
| 13 | 4 | 79 | 5, 8 | 338 | 14 | 2 | 0 |
| 13 | 4 | 2341 | 5, 8 | 3380 | 6 | 0 | 6 |
| 19 | 6 | 1597 | 8, 12 | 722 | 2 | 2 | 0 |
| 19 | 6 | 3079 | 8, 12 | 2888 | 2 | 0 | 2 |

不规则素数 \(37\) 给出三边共用方向的实例。素数 \(13,19\) 的两对辅助素各自保留归一化解，但保留的全局方向互异，故分别导出矛盾。这些固定指数均在已知范围内。[全部比值、全部归一化解与逐方向复算](verify_first_case_cm_period_orientation.py)

## 3. 任意精确奇特征阶的共同支撑【本稿推导】

现在允许任意 \(f\mid p-1\)，要求 \(s=(p-1)/f\) 为奇数，因此 \(f\) 是偶数且精确 \(f\) 阶的字符均为奇。保留同样的 \(F,\sigma,Q_i\) 与 \(s_j(t)\)。对 \(\lambda\in\mathbf F_p^\times\) 的每个精确 \(f\) 阶根，若 \(f=p-1\) 则只略去 \(\lambda=g\)，定义
\[
      \widehat s_\lambda(t)=\sum_{j=0}^{f-1}\lambda^{-j}s_j(t).
\]
存在一个只依赖于 \(p,g,f\) 的集合 \(J\)，使所有辅助素及所有原边的非零 \(\widehat s_\lambda(t)\) 均只出现在 \(J\)。可以取 \(J\) 为对应普通类群的实际非零权。因此表外 \(p>2^{31}\) 总有 \(|J|<5\varphi(f)/8\)。该上界对三个边和所有辅助素的支撑**并集**成立。不同辅助素上余数不同，傅里叶下标却由同一个 \(g\bmod p\) 标识。[奇特征精确阶的类数范数](FERMAT_FIRST_CASE_CHARACTER_ORDER_BOUNDS_AND_QUADRATIC_NORMS.md) · [覆盖满阶的 \(5/8\) 严格界，第 5 节](FERMAT_REAL_CLASS_NUMBER_BOUND_FOR_EVERY_EXACT_CHARACTER_ORDER.md)

为证，取 \(F^\times/F^{\times p}\) 中所有赋值均被 \(p\) 整除的幂类。送到其根理想类，核即全局单位模 \(p\) 次幂。在奇权上此单位核只可能来自 \(\mu_p\)，故除上述已删的一权外，所有这些奇权都注入普通类群的 \(p\) 挠。每个 \(Q_i\) 属于此群。若 \(\lambda\) 的普通类群为零，则 \(\sum_{j=0}^{f-1}\lambda^{-j}\sigma^j[Q_i]=0\) 于该幂类群；以整数代表指数即可。将对应的 \(p\) 次方等式在任一指定的 \(\ell\) 上约化并施剩余符号，就得 \(\widehat s_\lambda(t)=0\)。

例如对不规则素数 \(p=233\)，取 \(f=8,\ell=1399\)。一阶 Bernoulli 范数的配对界给这四个精确八阶权的类群长度之和至多二：由 \((232^2/(4\cdot233))^4<233^3\) 即得。遍历四条原根对应的 Fourier 系数，在每个比值上记录其非零集合。模 \(1399\) 有 \(108578\) 个非零归一化费马解；其中竟无一组三条边分别都只有至多两处非零。因而这一辅助素即排除 \(p=233\) 的第一情形。它不满足“模 \(\ell\) 不存在非零费马解”的经典辅助素条件。[八阶例与全部有限域运算](verify_first_case_cm_period_orientation.py)

## 4. 三点轨道的正整数迹【本稿推导】

返回表中的四次、六次情形。假设第一情形的三个负坐标比组成 \(\{-1,2,1/2\}\)。两条非对角边的开根深度为 \(d_a,d_b\)，令
\[
 T=\max\{\min(d_a,d_b)+2,\ \max(d_a,d_b)+1\}.
\]
用完全由指数 \(p\) 确定的圆分整数和相对比值
\[
    \eta=N_{K/F}(2-\zeta_p),\quad v_0=\eta/\bar\eta,\quad M=2^p-1,
    \qquad S_f=M\operatorname{Tr}_{F/\mathbf Q}(2-v_0-v_0^{-1}).
\]
则
\[
                   0<S_f\le4fM,\qquad p^{2T}\mid S_f .               \tag{4}
\]
若两个精确 \(f\) 阶分量均为零，结论加强为 \(p^{2T+1}\mid S_f\)。

\(M\) 是 \(\eta\) 的绝对范数，所以 \(Mv_0,Mv_0^{-1}\) 均为代数整数。由于 \(|v_0|=1\) 于每个复嵌入，每个 \(2-v_0-v_0^{-1}\) 在零和四之间。取 \(2^p-1\) 的任一素因子，二在其剩余域中有精确阶 \(p\)。两个不同因子 \(2-\zeta_p^a,2-\zeta_p^b\) 没有公素，因为其差的素因子只能在 \(p\) 上，而原因子均为野素处的单位。故 \((\eta),(\bar\eta)\) 互素且不平凡，\(v_0\ne1\)，得到严格正性。

写 \(w=\log v_0\)，取 \(F\) 的唯一 \(p\) 上素理想 \(\mathfrak P\) 的赋值使 \(v_{\mathfrak P}(p)=f\)。在奇特征 \(\sigma\mapsto g^{m}\)（\(m=js,\ j=1,3,\ldots,f-1\)）上，记 \(w_j=E_m w\) 与 \(h_m=v_p|A_m|\)。在 \(K_p\) 中 \(E_m\zeta_p\) 的 \((\zeta_p-1)\) 赋值恰为 \(m\)：把 \(\zeta_p^a=(1+(\zeta_p-1))^a\) 展开，对 \(a\) 加权求和。次数 \(t<m\) 的 \(\binom at\bmod p\) 不含 \(a^m\) 项，故其系数是 \(p\) 的倍数，而 \(t=m\) 的权和模 \(p\) 非零。又有
\[
 w_j=2s(E_m\zeta_p)J_m\log(1-\zeta_p/2),\qquad
 v_{\mathfrak P}(w_j)\ge f(T-h_m)+j ,
\]
第二式即三点逐权 Bell 定理。这里 \(E_m\zeta_p\in F_{\mathfrak P}\)，即属于 \(F\) 在 \(\mathfrak P\) 的完备化。两个精确 \(f\) 阶权的 \(h_m\) 合计至多一，六次时自反二次奇权的 \(h_m=0\)，故 \(v_{\mathfrak P}(w)\ge f(T-1)+1\)。[逐权整对数定理，第 1 节](FERMAT_FIRST_CASE_BELL_DIGITS_BY_CHARACTER_ORDER.md)

在 \(\operatorname{Tr}w^2\) 中，仅 \(w_j w_{f-j}\) 留下；其两赋值下界之和为 \(f(2T-h_{js}-h_{(f-j)s}+1)\)。互逆两权的两个 \(h\) 合计至多一，自反项的 \(h\) 为零。因此 \(p^{2T}\mid\operatorname{Tr} w^2\) 于 \(\mathbf Z_p\)，若两权均为零则另加一位。因 \(s>1\) 为奇，\(f<(p-1)\)，指数函数在整个 \(\mathfrak P\) 收敛并逆于对数。于是 \(2-v_0-v_0^{-1}=-w^2-2\sum_{n\ge4,\ n\ {\rm even}}w^n/n!\)。当 \(p\ge13,\ f\le6,\ T\ge2\) 时，其尾项的迹全被 \(p^{2T+1}\) 整除：\(n=4\) 时的 \(\mathfrak P\) 赋值至少为 \(4f(T-1)+4>2Tf\)，\(n\ge6\) 时用 \(v_p(n!)\le n/(p-1)\) 也严格超过 \(2Tf\)。\(\mathfrak P\) 赋值超过 \(2Tf\) 的元素，其迹在 \(\mathbf Q_p\) 内赋值为整数且超过 \(2T\)。乘上 \(p\) 进单位 \(M\) 即证 (4)。

直接计算可完全避开 \(p\) 进对数。在 \(\mathbf Z[X]/(X^p-1)\) 中，以 \(2-X^a\) 的乘积表示 \(M v_0\)：\(a\in H\) 出现两次，\(a\in-H\) 不出现，其余各一次。设次数小于 \(p\) 的代表元的常数项为 \(n_0\)，其系数和为一。用 \(\operatorname{Tr}_{K/\mathbf Q}\zeta_p^j=p-1\) 或 \(-1\)，再用迹在共轭下不变，即得 \(S_f=2fM-2(pn_0-1)/s\)。在 \(p=61,f=4\)，有 \(S_4\bmod61^4=11077417\)，恰被 \(61^2\) 整除而不被 \(61^3\) 整除。因此只检验平方整除将留下这一例，(4) 将它排除。[整数周期乘积复算](verify_first_case_cm_period_orientation.py)

## 5. 一般阶的共同整系数消去式【本稿推导】

取第 3 节的任一 \(f\)，令 \(r=\varphi(f)\)、\(H_f=\sum_{\operatorname{ord}(\omega^m)=f}h_m\) 及 \(D_f(Z)=\prod_{q\mid f,\ q\ {\rm prime}}(Z^{f/q}-1)\)。若 \(f<p-1\)，写 \(Q_i^*=Q_i\)。若 \(f=p-1\)，取 \(c_i=2A/(A+B)\bmod p\)，写 \(Q_i^*=\zeta_p^{-c_i}Q_i\)。存在仅取决于 \(p,g,f\) 的非零整系数多项式 \(P\)，满足
\[
 \deg P<r,\quad \max_j|[Z^j]P|\le\lfloor p^{H_f/r}\rfloor,\qquad
 (Q_i^*)^{D_f(\sigma)P(\sigma)}\in F^{\times N_i}\quad\text{对每条边 }i .
\]
当 \(p>2^{31}\) 时，每个系数的绝对值均严格小于 \(p^{5/8}\)。由于 \(P\ne0,\deg P<r\)，且 \(D_f\) 在本原 \(f\) 次根上非零，这个算子在特征零时保留所有精确 \(f\) 阶根。

事实上 \(D_f\) 在所有非精确 \(f\) 阶的 \(p\) 进特征上为零。对每一本原 \(f\) 次模 \(p\) 根 \(\lambda\)，记其 Teichmüller 提升为 \(\tilde\lambda\)，对应长度为 \(h(\lambda)\)。从次数小于 \(r\) 的整系数多项式到 \(\prod_{h(\lambda)>0}\mathbf Z/p^{h(\lambda)}\mathbf Z\) 取各 \(P(\tilde\lambda)\) 的剩余值，值域至多 \(p^{H_f}\) 个元素。系数各取从零至 \(\lfloor p^{H_f/r}\rfloor\) 的整数，共有严格多于 \(p^{H_f}\) 个多项式，取同值两式之差得到所求界。每个分量的指数至多为其阶，故 \(D_f(\sigma)P(\sigma)\) 杀去整个负 \(p\) 类群。上面的 \(5/8\) 长度界包括满阶，此时权一类群为零。

对 \(f<p-1\) 沿用第 1 节消去单位的证明。满阶时 \(\pi=\zeta_p-1\)，将 \((B+A\zeta_p)/(B+A\bar\zeta_p)\) 展到一次给 \(1+c_i\pi\bmod\pi^2\)。因此 \(Q_i^*\equiv1\bmod\pi^2\)，其理想与 \(Q_i\) 相同，任意共轭也服从该同余。置 \(V=(Q_i^*)^{D_f(\sigma)P(\sigma)}\)。其根理想已主化，故 \(V^2=\epsilon (z/\bar z)^{N_i}\)，其中 \(\epsilon\) 是单位根，\(z\) 在 \(\pi\) 为单位。因 \(z/\bar z\equiv1\bmod\pi\) 且 \(p\mid N_i\)，其 \(N_i\) 次方模 \(\pi^2\) 为一。于是 \(\epsilon\equiv1\bmod\pi^2\)。在 \(\mu_{2p}\) 中只有一满足该同余，故 \(\epsilon=1\)；再由 \(N_i\) 为奇数即证。

满阶归一化还给出先前略去的权一值。对 \(t=A/B\bmod\ell\)，令 \(\log_\xi\) 表示 \(\mu_p(\mathbf F_\ell)\) 上以 \(\xi\) 为底的离散对数。那么
\[
 \frac{\sum_{a=1}^{p-1} a^{-1}\log_\xi((1+t\xi^a)^k)}
 {(p-1)k}=\frac{A}{A+B}\quad\text{于 }\mathbf F_p .
\]
证明是对 \(Q_i^*\) 取权一模 \(p\) 投影。该权的普通类群为零，第 5 节消去单位根的同一论证给该投影为全局 \(p\) 次幂。对 \(\xi\) 取模 \(\ell\) 的剩余符号，\(\zeta_p^{c_i}\) 项的贡献为 \((p-1)kc_i\)，原比值的分母在 \(a\mapsto-a\) 时将分子的加权和加倍，除以二即得公式。更换 \(\xi\mapsto\xi^b\) 使离散对数缩放 \(b^{-1}\)，换元 \(a\mapsto ba\) 时权系数多出 \(b\)，二者抵消。于是各辅助素读回的三个有向坐标比必须对应于同一个模 \(p\) 的费马点。

上面的有限矛盾验证了共同方向和迹条件确有区分力。目前仍须对每个剩余素数找到能使 (3) 的共同支撑为空的辅助素，或给出另一项普遍违反的条件。
