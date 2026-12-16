# 中央射线群的野分歧升阶与原重数约束

在 \(v_p(c)=4\) 的单有效中央素分支，沿 \(p\) 上更深的射线层可以精确核算普通字符的升阶。第一个新增局部单位层仍只容许升到模 \(p^2\)。对读取侧角差的字符，此后或者永远停在两位，或者从下一层起每增加一个自由局部单位层便能多保留一位。二者的判据只用一个实 \(p\) 单位对数矩。将它与原中央开根作互反，还能以 \(R\) 的实际完整支撑和重数算出这个矩。

## 1. 带全部 \(p\) 进单位的射线群

取 \(p\ge5,\ e=p-1\)，设 \(a^p+b^p+c^p=0\) 为假想本原解，\(v_p(c)=4\)。沿用 \(-c=nR\)、\(K=\mathbb Q(\zeta)\)、\(\lambda=1-\zeta\)、中央根式 \(T_c\) 及 \(E=K(\theta)=KF\)，其中 \(\theta^p=T_c\)、\(F/\mathbb Q\) 是实循环 \(p\) 次域。记 \(\Gamma=\langle\gamma\rangle\)，\(\gamma\theta=\zeta\theta\)，\(\varpi=\gamma-1\)，\(N_\Gamma=\sum_s\gamma^s\)，\(\mathcal O=\mathbb Z_p[X]/(\Phi_p(X))\)，其中 \(X\) 作用为 \(\gamma\)。\(p\) 在 \(E/K\) 完全分裂，记 \(\mathfrak p_s=\gamma^s\mathfrak p_0\)。

若只有一颗有效中央素 \(\ell_0\)（\(p\nmid v_{\ell_0}(R)\)），则 \(A_F=\operatorname{Cl}(F)\{p\}=0\)。设
\[
 C=(\operatorname{Cl}(E)\{p\})_1\simeq\mathcal O/(\varpi^k),\qquad
                                1\le k\le e .
\]
下标表示 \(\Delta=\operatorname{Gal}(E/F)\) 的 Teichmüller 权重一。令 \(M_r\) 为仅准许模数 \(\prod_s\mathfrak p_s^{\,2+re}\) 的射线 \(p\) 类群的权重一部分（\(r\ge0\)），\(M_\infty=\varprojlim_r M_r\)。已有 \(M_0\simeq\mathcal O/(\varpi^{e+k})\)。[实际中央域](SECOND_CASE_CENTRAL_BASE_CHANGE_LIFT_OBSTRUCTION.md#1-由中央理想确定的底域变换) [低导子射线群与侧角差](SECOND_CASE_SIDE_ANGULAR_RAY_AND_BRANCH_TRANSFER.md#1-一个仅在-p-处分歧的射线群)

在每个 \(p\) 上完备化中，主单位的权重一部分为 \(\mu_p\oplus (U_2)_1\)，后者经局部对数为 \(\mathbb Z_p\) 的自由线，第一层在 \(U_p/U_{p+1}\)。确实 \(\lambda^j\) 的分次权重为 \(j\) 模 \(e\)，而对数和指数在 \(U_2\) 与 \(\lambda^2\mathcal O_{K_\lambda}\) 互逆。因而模 \(2+re\) 正好保留此自由方向的模 \(p^r\) 商。取算术 Artin，\(z_s\) 表示 \(\mathfrak p_s\) 处 \(\zeta\) 的像。用射线正合列得到
\[
 0\longrightarrow W\oplus V\longrightarrow M_\infty\longrightarrow C
      \longrightarrow0,\qquad
 W=\bigoplus_s\mathbb F_p z_s/\mathbb F_p\sum_s z_s,\quad
 V\simeq\mathbb Z_p[\Gamma],\qquad M_r=M_\infty/p^r V .              \tag{1}
\]
这里全局权重一单位只有 \(\mu_p\)，恰消去对角根单位。底域 \(K\) 的对应全射线群就是单个自由局部方向，因为其普通权重一类群为零。群环范数先取底域范数再延拓，故 \(N_\Gamma M_\infty=N_\Gamma V\)，后者是 \(V\) 中的对角自由线。[射线正合列与范数相容，Milne](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

记 \(P=\ker(N_\Gamma:M_\infty\to M_\infty)\)。则 \(P\) 是 \(\mathcal O\)-模，\(P\cap V=\varpi V=\mathcal O y\)，其中 \(y=\varpi y_0\)、\(y_0\) 是 \(\mathfrak p_0\) 处的自由局部生成元。\(P\) 满射到 \(M_0\)，因为可从任一提升中减去一个 \(V\) 元素以消去范数。选择 \(x\in P\) 提升 \(M_0\) 的一个循环生成元，使 \(\varpi^k x\bmod V=z_0\)。可以这样规范，因为 \(\varpi^k M_0=W\)，而 \(z_0\) 生成 \(W\)。于是对唯一的 \(A\in\mathcal O\) 有
\[
      \varpi^k x=z_0+A y,\qquad
 P=\frac{\mathcal O x\oplus\mathcal O y}
          {(\varpi^{e+k}x-A\varpi^e y)}.                           \tag{2}
\]
关系来自 \(\varpi^e z_0=0\)。沿 \(y\) 所生成的自由子模取商后只剩 \(M_0\)，故 (2) 已给出全部关系。改变所取的 \(x\) 时，保持 \(\varpi^k x\bmod V=z_0\)，下面用到的 \(A\) 的 \(\varpi\) 阶截至 \(k\) 后良定。第 3 节还给出 \(A\bmod\varpi^k\) 的固定归一化。

## 2. 延拓阶数与实际读取方向

令 \(m_*=\min(k,v_\varpi(A))\)，取 \(v_\varpi(0)=+\infty\)，记 \(T\) 为 \(M_\infty\) 的有限挠部分。由 \(N_\Gamma y_0\) 生成范数像，\(M_\infty=\mathbb Z_p y_0\oplus P\) 作为 \(\mathbb Z_p\)-模，且 \(V=\mathbb Z_p y_0\oplus\mathcal O y\)。所以 \(T=P_{\rm tors}\)。对 (2) 消元给
\[
           T\simeq \mathcal O/(\varpi^{e+m_*}),\qquad
             \operatorname{im}(T\longrightarrow C)
                          =\varpi^{k-m_*}C.                       \tag{3}
\]
若 \(m_*<k\)，写 \(A=u\varpi^{m_*}\) 且 \(u\) 是单位，用 \(\varpi^{k-m_*}x-u y\) 为挠生成元、\(x\) 为自由生成元。若 \(m_*=k\)，用 \(x-(A/\varpi^k)y\) 为挠生成元、\(y\) 为自由生成元。这同时给出有限层的结构
\[
 \begin{array}{c|c}
 r & P/(p^r\mathcal O y) \\ \hline
 0 & \mathcal O/(\varpi^{e+k})\\
 1 & \mathcal O/(\varpi^{e+k})\oplus\mathcal O/(\varpi^e)\\
 r\ge2 & \mathcal O/(\varpi^{e+m_*})
                  \oplus\mathcal O/(\varpi^{re+k-m_*}) .
 \end{array}                                                       \tag{4}
\]
在 \(r=1\)，因为 \(p\) 与 \(\varpi^e\) 相伴，\(A\varpi^e y\) 已为零，故关系与 \(A\) 无关。在 \(r\ge2\)，\(p^r\) 消去全部 \(T\)，留下对自由生成元的一个关系。每层另有 \(\mathbb Z/p^r\) 的 \(y_0\) 商。

给定非零普通模 \(p\) 字符 \(\chi:C\to\mathbb F_p\)，把它拉回 \(M_r\)。它可升到模 \(p^2\)，因为在 \(M_0\) 中 \(\chi\) 消去全部 \(p\)-扭结 \(W\)。最高可升至模 \(p^j\) 的精确阶数是
\[
  j_{\max}=
  \begin{cases}
        2,&r=0,1,\\
        2,&r\ge2,\quad\chi(\varpi^{k-m_*}C)\ne0,\\
        r+1,&r\ge2,\quad\chi(\varpi^{k-m_*}C)=0 .
  \end{cases}                                                       \tag{5}
\]
在第二种情形中，\(T\) 的阶指数至多 \(p^2\)，任何模 \(p^3\) 字符的模 \(p\) 约化均消去 \(T\)。最后一行中令 \(d=k-m_*>0\)，在 (4) 的自由生成元的有限商中，\(p^r\)-扭结恰为 \(\varpi^d\) 的倍数，其在 \(C\) 的像已被 \(\chi\) 消去。用有限阿贝尔群判据，一个模 \(p\) 字符能升至模 \(p^j\) 恰当它消去 \(p^{j-1}\)-扭结。指数上界由 (4) 直接得出。等价地，\(\chi\) 有连续 \(\mathbb Z_p\)-值提升恰当它消去 \(\varpi^{k-m_*}C\)，因为 \(M_\infty/T\) 是自由 \(\mathbb Z_p\)-模。

若 \(\chi\) 在固定线 \(C^\Gamma\) 非零，例如读取长度二分支的角差所需的普通字符，那么它能升过两位恰当 \(m_*=0\)。可升时，第三位首次需要 \(r=2\)，模数指数为 \(2p\)。如果只检测属商 \(C/\varpi C\)，则临界条件为 \(m_*<k\)。这两个检测方向的升阶可以不同。[原侧角差及范数单位坐标](SECOND_CASE_SIDE_ANGULAR_RAY_AND_BRANCH_TRANSFER.md#2-原侧理想的角分量差)

## 3. 一个实 \(p\) 单位给出全部截断参数

取 \(b_0\in F^\times\otimes\mathbb Z_p\) 使其除子在 \(\mathfrak p_0^F\) 为一，在其余素上为零。因 \(A_F=0\)，可取 \(\mathfrak p_0^F\) 的一个素于 \(p\) 的幂的主元，再除指数。于是 \(N_{F/\mathbb Q}b_0=p\)（有理符号在张量中消失）。设
\[
 L_s(b_0)=\chi_{b_0}(\operatorname{rec}_{\mathfrak p_s}\zeta),
 \qquad B(X)=\sum_{s=0}^{p-1} L_s(b_0)X^{-s}
               \quad\text{于 }\mathbb F_p[X]/(X^p-1),
\]
其中 \(\chi_b\) 是以 \(\zeta\) 为目标坐标的 \(p\) 次 Kummer 字符。\(b_0\) 来自 \(F\)，故在 \(p\) 上其局部根式来自 \(\mathbb Q_p^\times\)，且全局字符是权重一。规范 \(y_0\) 使它在局部 \(\chi_p\) 上取一。该规范存在，因为 \(\chi_p\) 的导子为 \(\lambda^{p+1}\)。可用 \(K_\lambda(p^{1/p})\) 中的统一化参数 \(\lambda/p^{1/p}\) 计算唯一跳跃 \(p\)。另一方面有理单位的 \(p\) 次 Kummer 导子至多 \(\lambda^2\)。\(\chi_p(\operatorname{rec}_\lambda\zeta)=0\)，可将 \(p=\prod_{i=1}^{p-1}(1-\zeta^i)\) 代入 Steinberg 关系验证。于是 \(\sum_s L_s(b_0)=0\)，并且各 \(\chi_{\gamma^j b_0}(y_0)\) 等于 \(j=0\) 的指示值。[局部 Artin 与导子，Sharifi](https://www.math.ucla.edu/~sharifi/notes/algnum-ch09.html)

定义 \(f(u)=\sum_j\chi_{\gamma^j b_0}(u)X^j\)，其目标仍为 \(\mathbb F_p[X]/(X^p-1)\)。由于 Kummer 符号与 \(\gamma\) 相容，\(f(\gamma u)=Xf(u)\)。在 \(P\) 上 \(N_\Gamma f(u)=0\)，故 \(f(u)\) 的增广为零。又 \(f(y)=X-1\)、\(f(z_0)=B(X)\)。把 \(f\) 施于 (2) 的第一式，左端被 \((X-1)^{k+1}\) 整除，所以
\[
 \boxed{\quad A\equiv-\frac{B(X)}{X-1}\pmod{(X-1)^k},
 \qquad
 A\bmod\varpi=\sum_{s=0}^{p-1}sL_s(b_0).\quad}                        \tag{6}
\]
除法在 \(\mathbb F_p[X]/(X-1)^{p-1}\) 中良定，再用 \(k\le e\) 识别为 \(\mathcal O/(\varpi^k)\)。公式给出 \(m_*\) 的全部所需精度。换 \(b_0\) 时相差一个实单位。其局部对数向量的循环模在全长 \(p\) 的模中具有长度 \(e-k\)，由低导子射线上实单位的反射核得到。因此变化项被 \((X-1)^{k+1}\) 整除，(6) 不变。也可直接用同一个 \(f\) 论证，因为任何实单位的 \(f(y)\) 为零。[最浅射线的对偶](SECOND_CASE_SIDE_ANGULAR_RAY_AND_BRANCH_TRANSFER.md#1-一个仅在-p-处分歧的射线群)

## 4. 原商方程给出首矩的精确加权和

记 \(w_\ell=v_\ell(R)\)，\(\mathfrak q_{\ell,1}\) 为 \(I_c\) 在 \(\ell\mid R\) 上的指定素，标签 \(\mathfrak q_{\ell,t}=\sigma_t\mathfrak q_{\ell,1}\)。每个 \(\ell\) 都满足 \(\ell\equiv1\bmod p^2\)。定义
\[
      p^{(\ell_0-1)/p^2}\equiv\zeta^{\rho_{\ell_0}}\bmod\mathfrak q_{\ell_0,1},
 \qquad
      p^{(\ell-1)/p}\equiv\zeta^{\rho_\ell^{(1)}}\bmod\mathfrak q_{\ell,1}
                                      \quad(\ell\ne\ell_0).
\]
第一式可定义，因为 \(p\) 在单导子域 \(F\) 分裂，故 \(p\) 是模 \(\ell_0\) 的 \(p\) 次幂。原中央权重一投影用 \(d_t\equiv t^{-1}\bmod p\)，使 \(v_{\mathfrak q_{\ell,t}}(T_c)=d_t w_\ell\)。对 \(\theta\) 应用 \(\chi_{b_0}\) 的整体互反得
\[
 \boxed{\quad
 A\bmod\varpi=e\left(w_{\ell_0}\rho_{\ell_0}
         +\sum_{\substack{\ell\mid R\\ \ell\ne\ell_0}}
                    \frac{w_\ell}{p}\rho_\ell^{(1)}\right)\pmod p .
 \quad}                                                            \tag{7}
\]

证明如下。在 \(p\) 用 \(\theta_0\) 表示一个很深的开根局部值。由原 \(\beta_t=(a+\zeta^t b)/(1-\zeta^t)\)，有 \(\beta_t/a\in U_{(4p-1)e-1}\)，且 \(\sum_t d_t=0\)。故 \(T_c^p\in U_{(4p-1)e-1}\)。用对数除以 \(p^2\) 取 \(\theta_0\)，这个局部值本身仍为 \(p\) 次幂。按此起点，\(\mathfrak p_s\) 上的局部值为 \(\zeta^{-s}\theta_0\)。于是 \(p\) 上互反贡献是 \(-\sum_s s L_s(b_0)\)。

在 \(\ell_0\) 上恰有一个相对全分歧素覆盖每个底域标签，且 \(\theta\) 的规范赋值为 \(d_t w_{\ell_0}\)。实 \(b_0\) 的 \(p\)-部分剩余满足 \(\bar b_0^p=p\)，来自 \(N_{F/\mathbb Q} b_0=p\) 与相对全分歧。因此它的普通剩余符号在指定标签是 \(\rho_{\ell_0}\)，在 \(\sigma_t\) 标签乘 \(t\)。在其余 \(\ell\) 上 \(E/K\) 不分歧，\(\theta\) 在每个上方素的赋值保留 \(d_t w_\ell/p\)。所有上方素的 \(\chi_{b_0}\) 剩余符号相加给底域 \(\chi_p\)，由剩余域范数及 \(N_{E/K}b_0=p\)。这里同时涵盖分裂与惰性。每个 \(\ell\) 再跨 \(t\) 求和都乘 \(\sum_t t d_t=e\bmod p\)。所有其它有限素两项均为单位，互反贡献为零，所得公式是 (7)。

实际中央素还满足 \(p\lambda=(n/v)^p\bmod\mathfrak q_{\ell,1}\)，因为该处 \(a+\zeta b=0\)、\(c=0\)、\(b=v^p\)。因而式 (7) 的每个 \(\rho_\ell^{(1)}\) 也可由 \(1-\zeta\) 的负剩余符号给出。式 (7) 的非有效素重数已除以 \(p\)，它们在这一位仍可能贡献。若 \(A\bmod\varpi=0\) 而 \(\rho_{\ell_0}\ne0\)，则 \(R\) 必须有非有效素使该加权和非零。特别地，这个条件排除了 \(R\) 只含 \(\ell_0\) 的分支。

## 5. 从导子求首矩与有限复算

对任一满足上述导子条件的辅助 \(F\)，可独立计算式 (6) 的首矩。令 \(g\) 是模 \(\ell_0\) 本原根，\(\eta(g)=1\)，取 \(\gamma=\sigma_g|_F\) 及
\[
         G=\sum_{a=1}^{\ell_0-1}\zeta^{-\eta(a)}\xi_{\ell_0}^{\,a}
                     \in E,\qquad \gamma G=\zeta G .
\]
选 \(\zeta\bmod\ell_0=g^{(\ell_0-1)/p}\) 的标签。\(G\) 在该上方素的赋值为一，在其 \(\sigma_t\) 标签的赋值模 \(p\) 为 \(t^{-1}\)。为核定，把 \(\xi_{\ell_0}=1+\pi\) 展开，在 \(\ell_0\) 剩余域的权重为 \(a^{-(\ell_0-1)/p}\)。\(\pi^j\) 的系数在 \(j<(\ell_0-1)/p\) 被 \(\ell_0\) 整除，在 \(j=(\ell_0-1)/p\) 由最高次 \(a^j/j!\) 得非零。其它标签把权重换为 \(-t^{-1}(\ell_0-1)/p\)，从而得到对应的赋值模 \(p\)。Gauss 乘积式 \(G\overline G=\ell_0\) 可按 \(a/b\) 重排求和，保证 \(G\) 在 \(\ell_0\) 外为单位。重复第 4 节的互反，保留 \(G_0\) 的底域 \(\chi_p\) 值，得到
\[
       A\bmod\varpi=\chi_p(\operatorname{rec}_{\lambda}G_0)
                                     +e\rho_{\ell_0}.             \tag{8}
\]
在 \(p\) 处 \(G_0=\sum_i \zeta^{-i}\sum_{\eta(a)=i}\xi_{\ell_0}^a\)，各内和在 \(\mathbb Q_p\)，算至模 \(p^2\) 已足够。对单位取权重一并去掉 \(\zeta\) 角分量后，若代表为 \(1+d\lambda^p\bmod\lambda^{p+1}\)，局部读值为 \(-d\)。可由 \( (1+\lambda U)^p\equiv1+\lambda^p(U^p-U)\bmod\lambda^{p+1}\) 求得反向符号 \(\chi_{1+d\lambda^p}(\operatorname{rec}_\lambda p)=d\)，再用 Hilbert 符号反对称性。这里 \(p/\lambda^{p-1}\equiv-1\bmod\lambda\)，而算术 Frobenius 在 Artin–Schreier 根上加 \(d\)。

取与实际 \(\theta\) 同一 \(\gamma\) 方向的 \(G\)，于是 \(\theta/G\in K\)。在实际 \(\mathfrak q_{\ell_0,1}\) 上，\(G\) 的上层赋值模 \(p\) 等于 \(w_{\ell_0}\)，因为 \(\theta/G\) 的上层赋值被 \(p\) 整除。故把 (7) 与同方向的 (8) 相减，或直接对 \(K\) 中的 \(\theta/G\) 使用 \(\chi_p\) 的互反，得到
\[
        e\sum_{\ell\mid R,\,\ell\ne\ell_0}\frac{w_\ell}{p}\rho_\ell^{(1)}
                =\chi_p(\operatorname{rec}_\lambda G_0)\pmod p .    \tag{9}
\]
直接证明中，\(\ell_0\) 上的赋值贡献消失，因为 \(p\) 在模 \(\ell_0\) 为 \(p\) 次剩余。在 \(p\) 上，\(\theta_0\) 可开 \(p\) 次根，故只留负的 \(G_0\) 项。更换 \(\gamma\) 按单位比例改变 \(G_0\) 的符号值，非零性不变。确实，不同特征的 Gauss 和与相应的 \(G\) 幂之商在 \(K\)，且只在 \(\ell_0\) 有可能的非零赋值，故其 \(p\) 处 \(\chi_p\) 也为零。于是，只要该局部 Gauss 值非零，原 \(R\) 必有至少一颗非有效素满足 \(v_p(w_\ell)=1\) 且 \(\rho_\ell^{(1)}\ne0\)。这项限制不需要 \(k\le e\) 或 \(A\bmod\varpi=0\)。

底域的全射线群在权重一是 \(\mathbb Z_p\)，故可取连续全局字符 \(\Xi_p\) 提升 \(\chi_p\)，规范为在 \(y_0\) 上取一。对同一个 \(\theta/G\) 使用它，精确保留较高位
\[
 \sum_{\ell\mid R}\sum_{t=1}^{p-1}
        \frac{w_\ell d_t-u_{\ell,t}}p\,\Xi_p(\mathfrak q_{\ell,t})
   \equiv \Xi_p(\operatorname{rec}_\lambda G_0)
                                           \pmod{p^{4p-4}},       \tag{10}
\]
其中 \(u_{\ell,t}=0\) 在非有效素，\(u_{\ell_0,t}=v_{\mathfrak Q_{\ell_0,t}}(G)\)。每个系数均是 \(\theta/G\) 的实际底域赋值。第 4 节的局部深度给 \(\theta_0\in U_{(4p-3)e-1}\)，其权重一自由坐标被 \(p^{4p-4}\) 整除。于是全局主元互反在该精度下只保留 \(G_0\) 的局部项。式 (9) 是这个等式的模 \(p\) 约化。

| \(p\) | \(\ell_0\) | \(k\) | \(\chi_p(\operatorname{rec}_\lambda G_0)\) | \(\rho_{\ell_0}\) | \(A\bmod\varpi\) |
|---:|---:|---:|---:|---:|---:|
| 5 | 251 | 1 | 4 | 1 | 3 |
| 5 | 21001 | 2 | 1 | 1 | 0 |
| 5 | 26501 | 2 | 1 | 4 | 2 |
| 5 | 28001 | 1 | 1 | 4 | 2 |

导子 \(21001\) 与 \(26501\) 均为长度二，前者的角差字符停在模 \(p^2\)，后者可继续升阶。四个导子各自的 Gauss 值均非零，式 (9) 要求若这些域来自原费马解，实际 \(R\) 必带有上述非有效素。程序从有限剩余扩张提升加法及乘法圆分周期，并核对 530 个整数 Smith 形式。计算用于辅助域和模模型，升阶判据和原重数式由正文推导。[复算程序](verify_central_wild_ray_growth.py) [周期与普通类群长度](SECOND_CASE_CENTRAL_REFLECTION_AND_LONG_FACTOR.md#5-导子的有限调和和及圆分周期)

## 6. 多个有效素时可无限升阶的商

局部正合列 (1)、范数像 \(N_\Gamma V\) 及 \(P\cap V=\mathcal O y\) 对多个有效中央素仍然成立。此时只知 \(M_0=\bigoplus_{i=1}^b\mathcal O/(\varpi^{d_i})\)。任意提升各循环生成元为 \(x_i\in P\)，写 \(\varpi^{d_i}x_i=A_i y\)。全部关系由这些式子给出，因为沿 \(y\) 取商即得所选的直和分解。

将 \(y\) 送到 \(1\)、\(x_i\) 送到 \(A_i/\varpi^{d_i}\)，得到 \(P\to\operatorname{Frac}(\mathcal O)\) 的映射。其核恰为挠子模 \(T\)，因为 \(P\) 的 \(\mathcal O\)-秩为一，且映射在 \(\mathcal O y\) 单射。像为 \(\varpi^{-d}\mathcal O\)，其中
\[
                  d=\max\bigl(0,\ \max_i(d_i-v_\varpi(A_i))\bigr).
\]
沿 \(y\) 取商得到 \(M_0\to\mathcal O/(\varpi^d)\)。该满射消去 \(W\)，因为 \(W\subset T\)。所以有一个循环商 \(C\twoheadrightarrow\mathcal O/(\varpi^d)\)，其核恰是 \(T\) 在 \(C\) 中的像。确实，若元素在分式域的像在 \(\mathcal O\) 中，就可减去 \(y\) 的一个倍数，使其属于 \(T\)。由此，一切可升至 \(\mathbb Z_p\)-值的普通模 \(p\) 字符，都经这个**同一个循环商**给出，即使 \(C\) 有多个因子。它仍需要实际扩张系数 \(A_i\)，单有效素的式 (6)–(7) 只计算了其中一个情形。

## 7. 第一情形的对应升阶

第一情形在底域 \(K\) 也可直接核算野射线升阶。取奇权重 \(3\le j\le p-4\)，记 \(A_i=(\operatorname{Cl}(K)\{p\})_i\)，设实对偶分量 \(A_{p-j}=0\)。记 \(X_j\) 为 \(K\) 上仅准许 \(p\) 处分歧的全射线 \(p\) 群的权重 \(j\) 分量，\(U_j\) 为其局部惯性。全局奇单位只在权重一出现，故有
\[
                 0\longrightarrow U_j\simeq\mathbb Z_p
                       \longrightarrow X_j
                       \longrightarrow A_j\longrightarrow0 .
\]
对 \(X_j/pX_j\) 用 Kummer 对偶，根式权重为 \(1-j\equiv p-j\bmod e\)。其各 \(p\) 外赋值被 \(p\) 整除，唯一 \(p\) 上素的赋值在非平凡权重也为零。该根式所给的根理想类在 \(A_{p-j}[p]\) 中消失，所以根式可由实单位表示。该单位分量的秩为一，且无根单位扭结，故 \(\dim_{\mathbb F_p}(X_j/pX_j)=1\)。合并 \(X_j\) 的秩一，得 \(X_j\simeq\mathbb Z_p\)。若 \(|A_j|=p^s\)，规范生成元 \(u\) 使一个局部惯性生成元等于 \(p^s u\)。这说明保留 \(r\) 个局部层时，整群为 \(\mathbb Z/p^{s+r}\)。第 \(r\ge1\) 个局部层在模数指数 \(j+(r-1)e+1\) 首次出现。[伪单位正合列与权重](FIRST_CASE_LOCAL_GLOBAL_PAIRING.md#2-归一化以及反共轭根式的精确类群解释)

对原第一情形根理想 \(\mathfrak a\)、\(\mathfrak a^p=(x+\zeta y)\)，以这个局部生成元读出 \(\alpha=x+\zeta y\) 的权重 \(j\) 局部单位坐标 \(L_j(\alpha)\in\mathbb Z_p\)。主元 Artin 关系给 \(p[\mathfrak a]_j=-p^s L_j(\alpha)u\) 于 \(X_j\)。若 \(s\ge1\)，故 \([\mathfrak a]_j=-p^{s-1}L_j(\alpha)u\) 于这条射线塔的每一层，其首个单位系数就是已有截断对数给出的局部检测。第一情形的实际难点依然是用其它原因子及精确加法等式约束这个值，或排除所需的 \(s\) 和对偶类群配置。该计算适用于指定对偶分量消失，未使用整个实类群消失。[原局部检测与互补条件](FIRST_CASE_LOCAL_GLOBAL_PAIRING.md#3-哪些局部类被有限对数看见)

式 (7) 为深度四的原商方程增加了一个与射线升阶相接的整体限制。对允许满足加权抵消的中央支撑，仍须用原整数等式约束两侧角差。多有效中央素及一般第一、第二情形仍未闭合。
