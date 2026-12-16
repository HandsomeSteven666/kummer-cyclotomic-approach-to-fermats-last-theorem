# 中央二阶修正的有理范数与双分支转移

反设 \(p\ge5\)，\(a^p+b^p+c^p=0\) 为本原非零整数解，\(h=v_p(c)\ge3\)。在 \(h=4\) 时，中央深度式的两个范数修正可以合为一个有理范数修正。另有一条保留 \(R\) 的全部素因子重数的主理想恒等式，可以把中央固定单位的读值转移到与 \(R\) 互素的除子。两者给出一般深度四所需的一条整体比较。

## 1. 一个有理范数修正

记 \(e=p-1\)、\(\zeta=\zeta_p\)、\(\lambda_t=1-\zeta^t\)、\(K=\mathbb Q(\zeta)\)、\(L_2=K(\xi_2)\)，其中 \(\xi_2^p=\zeta\)。沿用
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad -c=nR,\qquad
 \beta_t=(a+\zeta^t b)/\lambda_t,\qquad (\beta_1)=I_c^p,\quad NI_c=R.
\]
在 \(\ell\mid R\) 的底域指定 \(\zeta\equiv-a/b\) 的素 \(\mathfrak q_\ell\)，在 \(L_2\) 指定 \(\xi_2\equiv-m/v\) 的分支 \(\mathfrak Q_\ell\)。记 \(w_\ell=v_\ell(R)\) 及 \(\widetilde I_c=\prod_\ell\mathfrak Q_\ell^{w_\ell}\)。在 \(L_2\) 中取 \(p^j\) 次加法剩余指数 \([Z]_{j,\ell}\)，其中 \(j=1,2\)，用 \(\xi_2^{p^{2-j}}\) 定坐标。记 \(\Psi_{\widetilde I_c}(Z)=\sum_\ell w_\ell[Z]_{1,\ell}\)。

取 \(d_t\equiv\omega(t)^{-1}\bmod p^3\)、\(d_1=1\)、\(d_{p-t}=-d_t\)，并取
\[
 T^p=\prod_t\beta_t^{d_t},\quad T\equiv1\bmod\lambda_1^2,\qquad
 \varepsilon=\zeta^{-1/2}\prod_{t=2}^e(\lambda_{t-1}/\lambda_t)^{d_t},
 \qquad X=\frac{(mv)^{e/2}}R,\quad G=(-1)^{1+e/2}XT.
\]
先前已证 \(T\) 模 \(K^{\times p^2}\) 属权重一，且在 \(p\) 是局部 \(p^2\) 次幂。各 \(\ell\mid R\) 满足 \(\ell\equiv1\bmod p^2\)，在指定 \(\mathfrak q_\ell\) 上 \(G\) 为单位且 \(G^p\equiv\varepsilon\)。对 \(\ell\mid m\) 或 \(v\)，令 \(Q_\ell=\ell^{f_\ell}\) 为底域剩余域大小。每个底域素在 \(L_2/K\) 分裂，取与 \(T\equiv\pm \xi_2^{-e/2}\) 或 \(T\equiv\pm\xi_2^{e/2}\) 相合的唯一一次分支。这两个指定分支系统随 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 共轭相容。三个整数 \(m,v,R\) 两两互素。[先前的选支与二阶公式](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#1-原支撑与两项类群坐标) [\(T\) 的选支与深度](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md)

在 \(L_2^\times\otimes\mathbb Z_p\) 取一个权重零主元 \(Y_X\)。其除子把 \(X\) 的各赋值放到相应选支上。中央素用 \(\mathfrak Q_\ell\) 及其 \(\Delta\) 共轭，赋值 \(-w_\ell\)；两侧用 \(T\) 指定的分支，赋值 \((e/2)v_\ell(mv)\)。主化只需 \(A_{L_2,0}=0\)。这个消失来自 \(\mathbb Q\) 的类群为零，以及 \(L_2/K\) 唯一分歧素全分歧所给的类群余不变量同构。权重零单位在张量后为零，故 \(N_{L_2/K}Y_X=X\) 在张量中精确成立。用 \(\tau(\xi_2)=\xi_2^{1+p}\) 定义
\[
 D_\tau=\sum_{j=0}^{p-1}j\tau^j,\qquad B_X=Y_X^{-D_\tau}\bmod L_2^{\times p},
 \qquad A_X=X B_X^p\bmod L_2^{\times p^2}.
\]
群环算子 \(\Theta_2=\sum_j(1+p)^{-j}\tau^j\) 在模 \(p^2\) 上给 \(A_X=Y_X^{\Theta_2}\) 及 \(\tau\Theta_2=(1+p)\Theta_2\)。因此 \(A_X\) 的相对根式字符是 \(L_2/K\) 不变的，在 \(\Delta\) 下属权重一。其中心扩张为阿贝尔群。经 \(\Delta\) 取权重一分量，圆分商的权重零部分消失，得到唯一的 \(K\) 上权重一延拓 \(\Phi_{X,2}\)。[单分歧素的类群传播](FIRST_CASE_RAMIFIED_LIFT_RECIPROCITY.md) [群环范数投影](SECOND_CASE_ANCHORED_RATIONAL_NORM_RECIPROCITY.md#2-用-t-锚定有理数的范数提升)

对 \(\Phi_{X,2}\) 及主元 \(T\) 用整体互反，取算术 Frobenius。\(p\) 处贡献为零。对中央 \(\mathfrak q_\ell\)，\(v_{\mathfrak q_\ell}(T)=w_\ell\)、\(v_{\mathfrak Q_\ell}(A_X)=-w_\ell\bmod p^2\)。因 \(D_\tau\) 的恒等项系数为零，\(B_X\) 在选支可取单位代表。驯符号贡献为
\[
                 w_\ell[G]_{2,\ell}+p w_\ell[B_X]_{1,\ell}.
\]
字符和 \(T\) 同属权重一，转到下一底域共轭素时，字符的共轭乘数和 \(T\) 的逆共轭乘数相消。因此中央支撑除去公因子 \(e\) 后，得到上述贡献对 \(\ell\mid R\) 的和。

在 \(\ell\mid m\) 或 \(\ell\mid v\)，\(T\) 是单位，驯符号为 \(-v_{\mathfrak Q}(A_X)[T]_2\)。两个符号分别给 \(+(e/2)^2 v_\ell(m)(Q_\ell-1)/p^2\) 及 \(-(e/2)^2 v_\ell(v)(Q_\ell-1)/p^2\)。每个这样的 \(\ell\) 在 \(K\) 有 \(e/f_\ell\) 个素。因为 \(v_p(Q_\ell-1)\ge2\)，换成 \(\log Q_\ell\) 后除以 \(p^2\) 仍保留模 \(p^2\) 的精度。合并各处给出
\[
 S_{\varepsilon,2}+p\Psi_{\widetilde I_c}(B_X)
       \equiv\frac{e}{4p^2}\log\!\left(\frac{v^e}{m^e}\right)\pmod{p^2},
 \qquad S_{\varepsilon,2}=\sum_{\ell\mid R}w_\ell[G]_{2,\ell}.
 \tag{1}
\]
若分别构造 \(Y_m,Y_v,Y_R\)，可以取 \(Y_X=(Y_mY_v)^{e/2}/Y_R\)。对照旧式 (6) 得 \(\Psi_{\widetilde I_c}(B_T)=-\Psi_{\widetilde I_c}(B_R)\)。式 (1) 本身只调用权重零类群，以及用同一权重零坐标构造的 \(T\)。当 \(h=4\) 时，式 (1) 右侧为 \(-p(c/p^4)/(2a)\bmod p^2\)。[旧式 (6) 与深度四有理对数](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位) [局部与整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 2. 同时指定两种根的主元

设 \(M=L_2(\theta)\)，\(\theta^p=\varepsilon\)。在 \(K_{\lambda_1}\) 中，\(\varepsilon\) 除去 Teichmüller 单位后首深度为二，二次系数为 \(1/8\bmod p\)。而 \(\zeta\) 的首深度为一。任一 \(p\) 次幂主单位的深度至少是 \(p\)，故两种根式模 \(K^{\times p}\) 独立，\([M:K]=p^2\)。在指定 \(\mathfrak q_\ell\) 上两种多项式都分裂。定义 \(\Omega_\ell\) 为 \(M\) 中同时满足 \(\xi_2\equiv-m/v\)、\(\theta\equiv G\) 的一次素。[固定圆分单位的二次系数](SECOND_CASE_FIXED_CIRCULAR_CENTRAL_TEST.md#2-固定非阿贝尔扩张与上层圆分符号)

记 \(r=-a/b\)、\(x=c/b\)、\(u=m/v\)，及 \(J=G/\theta-1,\ V=1+u/\xi_2\)。有 \(u^p=(x-r)/(1+x)\)。由 \(\prod_t\beta_t=R^p\) 得
\[
 G^p=(-1)^{1+e/2}\big((x-r)(1+x)\big)^{e/2}
            \prod_{t=2}^e\left(\frac{\zeta^t-r}{\lambda_t}\right)^{d_t-1}.
 \tag{2}
\]
在 \(\Omega_\ell\) 上 \(v_\ell(x)=w_\ell\)、\(v_\ell(r-\zeta)=p w_\ell\)。式 (2) 在 \(x=0,r=\zeta\) 的值为 \(\varepsilon\)。略去 \(r-\zeta\) 及 \(x^2\) 后，两个开根的一阶项是
\[
 \frac{J}{x}\equiv\frac{e}{2p}(1-\zeta^{-1}),\qquad
 \frac{V}{x}\equiv\frac{1+\zeta}{p\zeta}\pmod{\Omega_\ell}.
 \tag{3}
\]
具体地，\((1+J)^p=G^p/\varepsilon\)，\((1-V)^p=-u^p/\zeta\)，而两条开根方程的导数均为 \(\ell\) 单位。这也给出 \(v_{\Omega_\ell}(J)=v_{\Omega_\ell}(V)=w_\ell\)。

取有理整数 \(k\)，令
\[
                      P_k=\frac{J+kV}{1+G/\theta}.
 \tag{4}
\]
可同时选 \(k\equiv0\bmod p^{2h}\)，以及在每个 \(\ell\mid R\) 上满足以下限制。

- 在 \(\mathfrak q_\ell\) 的 \(p^2\) 个上方相位，\(J,V\) 的剩余分别遍历 \(\zeta^{-j}-1,1-\zeta^{-i}\)。当二者非零时，每个相位至多禁止一个 \(k\bmod\ell\)，共至多 \((p-1)^2\) 个。另避开 \(k=0\) 及 (3) 给出的首项相消值。于是只有 \(\Omega_\ell\) 仍有零，且其赋值正好为 \(w_\ell\)。分母在所有这些素上为单位，因为 \(1+\zeta^{-j}\ne0\)。
- 在其余底域素上，\(G\) 的赋值为 \((d_t-1)w_\ell\)，其中 \(\beta_t\) 是该素的非单位，故 \(t\ne1\) 且 \(d_t\ne1\)。若赋值为负，分子、分母的主项都是 \(G/\theta\)，商为单位。若赋值为正，分子剩余为 \(-1+kV\)，分母剩余为 \(1\)。这里 \(V\ne0\)，因为 \(-u^p\equiv-a/b\ne\zeta\)。对每个底域素，\(\xi_2\) 的 \(p\) 种剩余至多另禁止 \(p\) 个 \(k\bmod\ell\)。

总共禁止至多 \((p-1)^2+2+(p-2)p=2p^2-4p+3\) 个剩余类。素数 \(\ell\equiv1\bmod p^2\) 是奇数，故 \(\ell\ge2p^2+1\)。中国剩余定理给出上述 \(k\)，并可同时令 \(k\) 在每个 \(\ell\mid mv\) 上被 \(\ell^{1+v_\ell(v)}\) 整除。此时 \(G\) 与 \(kV\) 在这些素上都有正赋值，\(P_k\equiv-1\)。令 \(\mathfrak B_k\) 是除去所有 \(p\) 上方素及所有 \(\ell\mid R\) 上方素后的 \(P_k\) 的分式理想。则 \(P_k\) 的 \(p\) 外除子恰为 \(\mathfrak B_k\prod_\ell\Omega_\ell^{w_\ell}\)，其中 \(\mathfrak B_k\) 的正负支撑均避开 \(pmvR\)。

## 3. 在互补除子上保留模 \(p^2\)

考虑 \(M(\theta^{1/p^2})/M\) 的加法 Kummer 字符 \(\chi_\theta\)，用 \(\xi_2\) 定坐标。因为 \(\theta\) 是全局单位，字符在 \(p\) 外不分歧。由 \(\log((mv)^e)\equiv2\log R\bmod p^{2h-1}\) 及 \((mv)^{e/2}\equiv(-1)^{e/2}\bmod p\)，有
\[
 v_p\big((-1)^{1+e/2}X+1\big)\ge 2h-1.
\]
这里用 \(X^2\equiv1\bmod p^{2h-1}\) 及其模 \(p\) 符号确定唯一平方根分支。又 \(v_p(T-1)\ge ph-2-1/e\)，故 \(v_p(G+1)\ge 2h-1\)。在 \(p\) 上方每处，\(u,\xi_2,\theta\) 都是单位，且 \(v_p(1\pm\theta)\le 2/(pe)\)。若 \(1\pm\theta\) 不是单位，则相应的 \(1\pm\varepsilon\) 的 \(\lambda_1\) 赋值为二。将 \(\theta\) 写成相应的 \(\pm1\) 加一个正赋值量 \(y\)，二项式的各非首项赋值至少是 \(1+v_p(y)\)，故 \(v_p(y)=2/(pe)\)。

将 (4) 在 \(p\) 处同固定数 \(\gamma=-(1+\theta)/(\theta-1)\) 比较。分子与 \(-1/\theta-1\)、分母与 \(1-1/\theta\) 的差都具有赋值至少 \(2h-1\)，利用 \(v_p(k)\ge2h\)。所以
\[
                v_p(P_k/\gamma-1)\ge 2h-1-\frac2{pe}
                                         > 2+\frac1{p-1}.
\]
对数再除去 \(p^2\) 后仍在指数函数收敛域，故 \(P_k/\gamma\) 在各 \(p\) 处都是 \(p^2\) 次幂。另一方面，\(\gamma\) 的 \(p\) 外除子只可能在 \(\theta\equiv1\) 或 \(\theta\equiv-1\) 的素上，\(\chi_\theta\) 在这些素上的 Frobenius 值为零。由 \(\gamma\) 的主元互反，它在 \(p\) 上方各处的总贡献为零，故 \(P_k\) 同样如此。[\(T\) 及有理对数的深度](SECOND_CASE_CENTRAL_BERNOULLI_NEXT_DIGIT.md#3-消去中央余因子的第四位)

在 \(\Omega_\ell\) 上 \(\chi_\theta(\Omega_\ell)=[G]_{2,\ell}\)，因为这里剩余次数为一，且 \(\theta\) 及 \(\xi_2\) 都取指定剩余。对 \(P_k\) 用互反，给出
\[
                        \chi_\theta(\mathfrak B_k)=-S_{\varepsilon,2}
                                                         \pmod{p^2}.
 \tag{5}
\]
该转移对 \(v_p(\ell-1)=2\) 的素仍保留模 \(p^2\)；亦可直接用于 \(p\nmid w_\ell\)。与 (1) 合并，在深度四得到
\[
              \chi_\theta(\mathfrak B_k)-p\Psi_{\widetilde I_c}(B_X)
                           \equiv p\,\frac{c/p^4}{2a}\pmod{p^2}.
 \tag{6}
\]
式 (6) 左侧的第一项在固定域 \(M\) 中由实际分式理想给出，第二项在 \(L_2\) 中由有理 \(X\) 的指定范数提升给出。一般深度四仍须从整数条件推出两个值的独立约束。例如，证明两项相等即可排除此分支。

## 4. 两种原开根的固定公因子界

可以进一步控制 \(G-\theta\) 与 \(m+\xi_2v\) 在 \(\ell\nmid pR\) 的同时零点。令 \(f=\operatorname{ord}_p(2)\)。取上述 \(d_t\) 时，另令 \(d_t\equiv0\bmod(p^f-1)\) 对 \(2\le t\le p-2\) 成立。此条件与原模 \(p^3\) 条件互素，且可保持 \(d_{p-t}=-d_t\)。在此选择下 \(\varepsilon\equiv1/2\bmod\lambda_1\)。

若 \(\mathfrak P\mid\ell\nmid pR\) 是两者的公共零点，由 \(m,v\) 互素知 \(v\) 是单位。令 \(z=c/v^p\)；其剩余非零，因为 \(z\equiv0\) 联同 \((m/v)^p\equiv-\zeta\) 会令 \(\beta_1\equiv0\)，从而 \(\ell\mid R\)。于是 \(z\) 是两个固定有理函数方程在剩余域的公共根。一条是
\[
                  F_\zeta(z)=-(\zeta+z)^p+(1-z)^p+z^p=0.
\]
另一条将 \(s=-\zeta\) 代入
\[
 \mathcal G(s,z)=(-1)^{1+e/2}
       \frac{-p(s+1-2z)s^{e/2}}{z^p}
       \prod_{t=1}^e
       \left(\frac{s-z+\zeta^t(1-z)}{\lambda_t}\right)^{d_t},
                 \qquad \mathcal G(-\zeta,z)=\varepsilon .
 \tag{7}
\]
式 (7) 来自 \(s=(m/v)^p\)、\(1/R^p=-p(a+b)/c^p\) 及 \(\sum_t d_t=0\)；此处所有分母在 \(\mathfrak P\) 为单位。因 \(z\ne0\)，第一条可用 \(F_\zeta(z)/z=0\)。

在特征零，令 \(z\) 为 \(F_\zeta(z)/z\) 的根。在 \(\lambda=\lambda_1\) 上将 \(z\) 写为 \(\lambda Z\)。多项式 \(F_\zeta(\lambda Z)/(\lambda^{e+1}Z)\) 系数整、最高项为 \(-Z^e\)，模 \(\lambda\) 为 \(2-Z^e\)。这是因为 \(p/\lambda^e\equiv-1\)，一次项的系数为 \(-p(1+\zeta^{-1})\)，而中间各项系数被 \(p\) 整除。因此 \(Z\) 为单位，剩余满足 \(Z^e=2\)、\(Z^p=2Z\)。它不在 \(\mathbb F_p\) 中，并由迭代 Frobenius 知它在 \(\mathbb F_{p^f}\) 中。

式 (7) 里每个括号的剩余为 \((1-t-2Z)/t\)，均非零。根据 \(d_t\) 的附加模数，除 \(t=1,e\) 外，其余括号幂均等于 \(1\)。这两个括号的比为 \(Z/(1-Z)\)。式 (7) 的前因子在此处剩余为 \((2Z-1)/(2Z)\)，故
\[
                  \mathcal G(-\zeta,\lambda Z)/\varepsilon
                             \equiv \frac{2Z-1}{1-Z}.
 \tag{8}
\]
若等于 \(1\)，则 \(3Z=2\)，与 \(Z\notin\mathbb F_p\) 矛盾。故 \(F_\zeta(z)/z\) 与 \(\mathcal G(-\zeta,z)-\varepsilon\) 的清分母分子在 \(K[z]\) 中互素。令 \(\mathcal D\ne0\) 为清分母后的两个整系数多项式的结式。若两个原开根的公共赋值为 \(j>0\)，则 \(s+\zeta\) 与 \(G^p-\varepsilon\) 均在 \(\mathfrak P^j\) 内。把 \(s\) 改为 \(-\zeta\) 后，两个整系数多项式的取值仍在 \(\mathfrak P^j\) 内，因为代入的分母为单位。结式的 Bézout 恒等式给 \(j\le v_{\mathfrak P}(\mathcal D)\)。这个固定界控制两个原开根除子的交叠。要利用它排除深度四，仍需控制 (6) 中的互补 Artin 值。

## 5. 最后一位与阿贝尔检验

式 (5) 的第二位还有一个局部独立性。取 \(L_3=K(\xi_3)\)，\(\xi_3^p=\xi_2\)，以及 \(N=L_3(\alpha)\)，\(\alpha^{p^3}=\varepsilon,\ \alpha^{p^2}=\theta\)。由于 \(\varepsilon\) 与 \(\zeta\) 独立，\(K(\varepsilon^{1/p})\ne L_2\)，而 \(L_3/K\) 的唯一次数 \(p\) 子域是 \(L_2\)。故 \(\varepsilon\) 在 \(L_3\) 中也非 \(p\) 次幂，\([N:L_3]=p^3\)。在 \(L_2\) 上，Galois 群由 \(\rho(\alpha)=\xi_3\alpha\) 及固定 \(\alpha\) 的圆分生成元 \(\nu(\xi_3)=\xi_3^{1+p^2}\) 生成。关系 \(\nu\rho\nu^{-1}=\rho^{1+p^2}\) 给出交换子群 \(\langle\rho^{p^2}\rangle\)，在该群中居中。固定域即 \(L_3(\alpha^p)\)。对 \(M\) 上的字符 \(\chi_\theta\)，\(\rho^{p^2}\) 的值为 \(p\bmod p^2\)，因为 \(\rho^{p^2}(\alpha)/\alpha=\xi_2^p\)。

因此，给定任意固定的有限阿贝尔扩张 \(E/L_2\)，可先把 \(L_3(\alpha^p)\) 与 \(L_2((p\lambda)^{1/p})\) 放入 \(E\)。在 \(NE/L_2\) 中，\((\rho^{p^2},1)\) 相容并居中。Chebotarev 密度定理给正密度的素在 \(E\) 完全分裂而在 \(N\) 取此 Frobenius；剩余次数大于一的素密度为零。取其中的一次素，底层有理素 \(\ell\equiv1\bmod p^3\)，在 \(M\) 完全分裂，且 \([\theta]_{2,\Omega}=p\bmod p^2\)。这个值不随 \(\theta\) 的 \(p\) 个开根相位变化，因为 \([\zeta]_{2,\Omega}=0\)。

同一 \(\ell\) 可实现局部原重数一及三条整数根的局部方程。取 \(b=1,c=\ell\)，从 \(a\equiv-\zeta\) 的分支解 \(a^p+b^p+c^p=0\)。在指定圆分相位可开出 \(m^p=a+c,\ v^p=b+c\)，第三根 \(n^p=p(a+b)\) 由 \(p\lambda\) 的分裂取得。各导数均为单位。令 \(R=-c/n\)；式 (2) 的右侧有局部 \(p\) 次根，因它是单位且剩余为 \(\varepsilon\)，从 \(\theta\) 的剩余开根即可。由式 (2) 的恒等式复原 \(T\) 的局部根。于是 \([G]_{2,\ell}=p\bmod p^2\)，同时其模 \(p\) 读值为零。这证明在每颗中央素上，只加预先固定的有限组 \(L_2\) 上阿贝尔分裂条件，仍不能确定式 (5) 的最后一位。它不约束跨素的全局关系，也未构造全局候选整数。[Chebotarev 与整体互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf) [前一阶的底域检验](SECOND_CASE_FIXED_CIRCULAR_CENTRAL_TEST.md#4-有限阿贝尔检验的边界)

## 6. 两位的精确局部导子

在 \(p\) 处，记 \(F_0=K_{\lambda_1}\)，\(F_j=F_0(\varepsilon^{1/p^j})\)（\(j=1,2,3\)），以及 \(M_j=F_j L_{2,p}\)，其中 \(L_{2,p}=\mathbb Q_p(\xi_2)\)，\(M_1=M_p\)。开根时，逐层除去 Teichmüller 单位，可设 \(x_0=\varepsilon/\omega(\bar\varepsilon)\)、\(x_j^p=x_{j-1}\)。\(v_{F_0}(x_0-1)=2\)。以下离散赋值把各域的均匀元赋值定为一。

若基域 \(F\) 含 \(\mu_p\) 且 \(v_F(b-1)=d\in\{1,2\}\)，对于 \(y^p=b\)，二项式给 \(v_F(y-1)=d/p\)。所以 \(F(y)/F\) 是全分歧循环 \(p\) 次扩张。令 \(\delta=y-1\)，取整数 \(a_0,b_0\) 使 \(a_0d+b_0p=1\)。均匀元为 \(\pi'=\delta^{a_0}\pi_F^{b_0}\)。任一非恒等元 \(\sigma(y)=\zeta^i y\) 满足
\[
 v_{F(y)}\big(\sigma(\delta)/\delta-1\big)
                 =\frac{p\,v_F(p)}{p-1}-d.
\]
因 \(p\nmid a_0\)，这个值也是 \(v_{F(y)}(\sigma(\pi')/\pi'-1)\)。故唯一分歧跳跃为 \(p\,v_F(p)/(p-1)-d\)。循环 \(p\) 次扩张的上下编号在首跳相同。依次得到 \(F_j/F_{j-1}\) 全分歧，每层 \(v_{F_j}(x_j-1)=2\)，三个跳跃为 \(p^j-2\)。用 \(d=1\) 同理得到 \(L_{2,p}/F_0\) 的跳跃 \(p-1\)。

分别有跳跃 \(s<t\) 的两个循环 \(p\) 次扩张 \(A/F,B/F\)，其合成群为 \(C_p^2\)。字符中有 \(p-1\) 个导子 \(s+1\)，其余 \(p^2-p\) 个非平凡字符导子为 \(t+1\)，因为在更高的精确单位层上只有后一组仍非平凡。故合成域全分歧。由导子判别式公式及判别式传递，合成域在 \(A\) 上的跳跃为 \(s+p(t-s)\)，在 \(B\) 上的跳跃仍为 \(s\)。例如，合成域在 \(A\) 上的相对判别式赋值为
\[
 (p-1)(s+1)+(p^2-p)(t+1)-p(p-1)(s+1)
                  =(p-1)\big(s+p(t-s)+1\big).
\]
第一次应用给 \(M_1/F_1\) 跳跃 \(2p-2\)。随后分别与 \(F_2/F_1\) 及 \(F_3/F_2\) 合成，得
\[
 \begin{array}{c|c}
 \text{扩张} & \text{相对跳跃} \\
 \hline
 M_2/F_2 & 2p-2\\
 M_2/M_1 & b_1=p^3-2p^2+2p-2\\
 M_3/M_2 & b_2'=p^4-2p^2+2p-2 .
 \end{array}
\]
其中 \(M_3/M_1\) 为循环 \(p^2\) 次扩张，因为 \(M_1\) 含 \(\mu_{p^2}\)，且两步都为全分歧 \(p\) 次扩张。模 \(p\) 的字符导子 \(f_1=b_1+1\)。设完整二阶字符的导子为 \(f_2\)。其 \(p^2-p\) 个忠实字符有同一导子，导子判别式公式再给
\[
 (p-1)f_1+(p^2-p)f_2=p(p-1)f_1+(p-1)(b_2'+1),
 \qquad
 \boxed{\quad f_j=j\,p^2(p-1)-(p-1)^2,\quad j=1,2.\quad}
 \tag{9}
\]
所以各保留一位及两位时的精确单位过滤阈值，在 \(v_p(p)=1\) 的坐标分别为 \(1-e/p^2\) 及 \(2-e/p^2\)。多保留一位，门槛增加 \(v_p=1\)。特别地，第 3 节为消去完整二阶字符的 \(p\) 处贡献，只需 \(k\equiv0\bmod p^2\)。此时 \(P_k/\gamma-1\) 的绝对赋值至少 \(2-2/(pe)>2-e/p^2\)，其余素的 CRT 条件照常满足。[局部互反的单位过滤与导子判别式公式](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 7. 固定多项式把比较降到第二圆分层

还可用一个固定 Laurent 多项式选择 \(\xi_2\) 分支。定义
\[
 y=-\frac{m}{v\xi_2},\qquad H(y)=\frac1p\sum_{i=-e/2}^{e/2}y^i,\qquad
 P=\frac{G/\theta-H(y)^{p^2}}{1+G/\theta}.
 \tag{10}
\]
因为 \(H(1)=1,\ H'(1)=0\)，在指定中央分支 \(H(y)^{p^2}\equiv1\bmod\Omega_\ell^{2w_\ell}\)。在同一底域素的其他 \(\xi_2\) 分支，\(y\) 剩余为非平凡 \(p\) 次单位根，\(H(y)\equiv0\)。故 (10) 仍只在 \(\Omega_\ell\) 上有赋值 \(w_\ell\)，由式 (3) 的 \(J\) 首项保证精确重数。在其他底域相位上，\(y^p\ne1\) 于剩余域，\(H(y)=(y^p-1)/(p(y-1)y^{e/2})\) 为单位。于是 \(G\) 有零时，(10) 的分子分母均为单位；\(G\) 有极点时，分子分母同阶。各 \(\ell\mid mv\) 的每个上方素上，\(H(y)\) 有极点而 \(G\) 有零，故 (10) 的赋值被 \(p^2\) 整除，在二阶字符上为零。

由 \(m/v\equiv-1\bmod p^{h-1}\)，在 \(p\) 上方 \(v_p(y-1)=1/(pe),\ v_p(y^p-1)=1/e\)。所以 \(v_p(H(y))=1/p-1\)。取 \(\gamma_*=-\theta/(\theta-1)\)。直接比较 (10) 的分母及分子主项给
\[
 v_p\left(\frac{P}{H(y)^{p^2}\gamma_*}-1\right)
   \ \ge\ \min\left(p(p-1),\,2h-1-\frac2{pe}\right)>2+\frac1e .
\]
\(H(y)^{p^2}\) 为 \(p^2\) 次幂。和第 3 节一样，\(\gamma_*\) 的 \(p\) 外除子只在 \(\theta\equiv1\) 的素上有贡献的可能，且这些素的 \(\chi_\theta\) 值为零。整体互反因而给出与 (5) 相同的中央转移。

令 \(\mathfrak C\) 为下式元素在 \(L_2\) 中除去 \(pmvR\) 上方素后的分式理想。
\[
 F=N_{M/L_2}P=\frac{G^p-\varepsilon H(y)^{p^3}}{G^p+\varepsilon}.
 \tag{11}
\]
范数式由 \(\theta\) 的 \(p\) 个开根相位相乘得到。在 \(M\) 的每个 \(pmvR\) 外的素上，若 (10) 分子有零，则 \(\theta\equiv G/H(y)^{p^2}\)，且 \(H(y)\) 为单位；若分母有零，则 \(\theta\equiv-G\)。两种情形都给出 \([\theta]_2=[G]_2\)，也涵盖分子、分母同时有零。令 \(\chi_G\) 是 \(L_2(G^{1/p^2})/L_2\) 上以 \(\xi_2\) 定坐标的字符。由 Frobenius 的范数相容，\(P\) 在 \(pmvR\) 外的 \(\chi_\theta\) 值之和精确等于 \(\chi_G(\mathfrak C)\)。所以深度四的式 (6) 可以完全在第二圆分层读取
\[
              \boxed{\quad
              \chi_G(\mathfrak C)-p\Psi_{\widetilde I_c}(B_X)
                       \equiv p\,\frac{c/p^4}{2a}\pmod{p^2}.
              \quad}
 \tag{12}
\]
式 (11) 给出固定求值公式，省去中国剩余定理中的参数选择和在 \(M\) 内分解理想的步骤。这里的 \(\chi_G\) 随实际整数而变，第 5 节的边界针对预先固定的字符。

也可直接在 \(L_2\) 中对 \(G,F\) 互反。在 \(\ell\mid mv\) 上 \(F/(-H(y)^{p^3})\equiv1\)，故 \(F\) 是局部 \(p^2\) 次幂。在 \(\ell\mid R\) 的其他底域相位上，\(G\) 有极点时 \(F\equiv1\)，有零点时 \(F/(-H(y)^{p^3})\equiv1\)。在原底域素的 \(p-1\) 个其他圆分分支上，\(G,F\) 都是单位，并且 \(F\equiv1/2\)。在指定 \(\mathfrak Q_\ell\) 上 \(F\) 恰有赋值 \(w_\ell\)。又 \(G\) 在 \(p\) 处是局部 \(p^2\) 次幂，互反给 \(\chi_G(\mathfrak C)=-S_{\varepsilon,2}\)。

式 (12) 还可合为一个字符。在 \(L_2\) 中对 \(B_X,F\) 用模 \(p\) 互反。在 \(\ell\mid mv\) 及 \(\ell\mid R\) 的非指定底域相位上，\(F\) 的局部 \(p^2\) 次幂结论消去贡献。在原底域素的其他圆分分支 \(\tau^i\mathfrak Q_\ell\) 上，\(v_{\tau^i\mathfrak Q_\ell}(B_X)=i w_\ell\bmod p\)，而 \(F\) 的剩余恒为 \(1/2\)。模 \(p\) 的剩余指数用 \(\zeta\) 定坐标，\(\tau\) 固定 \(\zeta\)。故这些分支的驯符号合计为零，因为 \(\sum_{i=1}^{p-1}i\equiv0\bmod p\)。

在 \(p\) 处，\(F\) 模局部 \(p\) 次幂可用底域 \(-\varepsilon/(\varepsilon-1)\) 代表。这由 \(v_p(H(y))=1/p-1\)、\(v_p(G^p+1)\ge2h\)、\(v_p(\varepsilon-1)\le2/e\) 及 (11) 得到。又 \(X\) 在 \(K_{\lambda_1}\) 中是 \(p\) 次幂。取该处的 \(p\) 次根 \(X_0\)，则 \(Y_X/X_0\) 范数为一。Hilbert 90 给 \(Y_X/X_0=Z^{\tau-1}\)，可以在局部乘法群的 \(\mathbb Z_p\) 张量中应用。由 \((\tau-1)D_\tau=p-N_{L_2/K}\) 得 \(B_X\equiv N_{L_2/K}Z\bmod (L_{2,p}^\times)^p\)。所以 \(B_X,F\) 的两个局部类都从 \(K_{\lambda_1}\) 来，底域 Hilbert 符号延拓时乘上 \([L_{2,p}:K_{\lambda_1}]=p\)，该处的贡献为零。

余下贡献给 \(\Psi_{\mathfrak C}(B_X)=-\Psi_{\widetilde I_c}(B_X)\bmod p\)。因 \(A_X T=G B_X^p\bmod L_2^{\times p^2}\)，式 (12) 等价于
\[
                \boxed{\quad
                \chi_{A_X T}(\mathfrak C)
                       \equiv p\,\frac{c/p^4}{2a}\pmod{p^2}.
                \quad}
 \tag{13}
\]
对一般 \(h\ge3\)，同一推导给 \(-e\log(v^e/m^e)/(4p^2)\bmod p^2\)。其 \(p\) 进赋值恰为 \(h-3\)。因为 \(b/a\equiv-1\bmod p^{ph-1}\)，对数首项是 \(e(c/p)(1/b-1/a)\)，赋值为 \(h-1\)，其余项赋值更高。故这一二阶字符保留深度三和深度四的非零项。一般深度四沿此路线只需对显式 \(F\) 的互补除子，独立约束这一个二阶字符。例如，若能证明它在 \(\mathfrak C\) 上消失，即得到矛盾。[Hilbert 90 与局部互反](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 8. 有限复算与证明范围

[复算程序](verify_rational_central_dual_phase.py)检查整数参数法的 4,644 个相位余数和固定多项式法的 6,192 个相位余数，并对两种构造各核验 54 个赋值为一至三的指定分支。另复算九个素指数上的式 (8) 与十二个素指数上的导子算术。在 \(p=5,7,11\) 各找到一个满足第三圆分层分裂、\(p\lambda\) 为 \(p\) 次剩余且 \([\theta]_2\) 恰落在非零末位的有理素。全称恒等式、局部导子与阿贝尔检验边界分别来自正文的互反、分歧计算及 Chebotarev 推导。\(h\ge4\) 且 \(R\) 为整数 \(p^{h-3}\) 次幂的分支已有独立排除，一般 \(h=4\) 的式 (13) 仍缺独立的整体约束。[已排除的中央整数幂分支](SECOND_CASE_MAXIMAL_CENTRAL_POWER_EXCLUSION.md)
