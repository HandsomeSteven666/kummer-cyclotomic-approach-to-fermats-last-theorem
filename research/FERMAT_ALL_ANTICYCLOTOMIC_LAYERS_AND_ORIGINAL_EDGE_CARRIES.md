# 艾森斯坦反圆分塔的逐层单位与原坐标素的进位公式

令 \(p\ge5\) 为素数，\(F=\mathbf Q(\rho)\)，\(\rho^2+\rho+1=0\)，\(\epsilon=(\frac{-3}{p})\)，\(\delta=\rho-\rho^2\)。取相容的本原根 \(\zeta_n\)（阶 \(p^n\)，\(\zeta_{n+1}^p=\zeta_n\)），写 \(E_n=F(\zeta_n)\)，\(\mathcal A_n/F\) 是反圆分 \(\mathbf Z_p\) 塔的第 \(n\) 层。以下在第一节到第三节只用 \(F\) 的射线类群及初等 Kummer 理论。前稿已从单位的局部首项和互反律识别了 \(\mathcal A_1\) 及其字符的符号。[首层及取向归一](FERMAT_ANTICYCLOTOMIC_ENDPOINT_AND_SMALL_COORDINATE_FACTORS.md) · [Bröker–Hubbard–Washington 对虚二次域在 \(p=3\) 的相关逐层构造](https://arxiv.org/abs/1806.10473)

## 1. 相容的原始 \(p^n\) 次根式【本稿推导】

置 \(m=p^n,\ t=p^{n-1},\ \phi=m-t,\ \eta_n=\rho^{p^{n-1}}\)。于是 \(\eta_{n+1}^p=\eta_n\)。对模 \(m\) 可逆的 \(i\)，记 \(w_i\) 为 \(i^{-1}\bmod m\) 在 \([1,m-1]\) 的代表，置
\[
 u_i=1+\eta_n\zeta_n^i,\qquad
 C_n=\prod_{i\in(\mathbf Z/m)^\times}u_i^{w_i},\qquad
 J_n=\zeta_n^{-\phi} C_n^2 .
\]
则
\[
                     E_n(J_n^{1/p^n})=E_n\mathcal A_n .                 \tag{1}
\]
各 \(u_i\) 为单位，因为 \(-\eta_n\zeta_n^i\) 的阶为 \(6p^n\) 且 \(\Phi_{6p^n}(1)=1\)。对 \(\sigma_b\zeta_n=\zeta_n^b,\ \sigma_b|_F=1\)，有 \(\sigma_b[J_n]=b[J_n]\) 于 \(E_n^\times/E_n^{\times m}\)。令 \(\tau\) 只交换 \(\rho,\rho^2\)，固定 \(\zeta_n\)。有更强的**元素等式** \(\tau J_n=J_n^{-1}\)。确实 \(\tau u_i=\eta_n^{-1}\zeta_n^iu_{-i}\)，且
\[
 w_{-i}+w_i=m,\quad \sum_i w_i=m\phi/2,\quad
 \sum_i i w_i\equiv\phi\bmod m,\quad
 \prod_i u_i=\frac{1+\eta_n^m}{1+\eta_n^t}=\eta_n^{-\phi}.
\]
故 \(C_n\tau C_n=\zeta_n^\phi\eta_n^{-3m\phi/2}=\zeta_n^\phi\)。

将第 \(n+1\) 层的 \(i\) 按模 \(p^n\) 合并，每个陪集的单位乘积为 \(1+\eta_{n+1}^p\zeta_n^i=u_i\)，且每个指数同余 \(w_i\bmod p^n\)。根单位的修正也相等，得 \(J_{n+1}/J_n\in E_{n+1}^{\times p^n}\)。\(J_1\) 在每个 \(E_n\) 中都不是 \(p\) 次幂，因为 \(\mathcal A_1\) 与 \(E_n\) 在 \(F\) 上线性无交；在两个 \(p\) 部分上 \(\tau\) 的作用分别是负号和正号。故 \(J_n\) 取 \(p^n\) 次根给出次数恰为 \(p^n\) 的循环扩张。其在 \(F\) 上正规，且 \(\mathrm{Gal}(E_n/F)\) 在该循环核上作用平凡，因为根式的字符与根单位字符相同。由于商群循环，整个群阿贝尔。在 \(p\) 主部按 \(\tau\) 分解，负部恰为上述核，正部映同构到圆分商。负部对应的 \(F\) 上扩张仅在 \(p\) 分歧。\(F\) 类数一、单位群阶六，\(p\) 不分歧，局部主单位负部由对数同构于 \(p\delta\mathbf Z_p\)，故这一次数 \(p^n\) 的负向扩张正是 \(\mathcal A_n\)。这证明 (1)。

## 2. 在原有向素上完整读出 Frobenius【本稿推导】

设 \(q\ne p\) 为 \(1\bmod3\) 的有理素数，\(\mathfrak q\) 为其在 \(F\) 的一颗一次素。依 \(\mathfrak q\) 约化 \(\eta_n\)，在剩余域扩张中取任一本原 \(m\) 次根 \(\xi\)。用算术 Frobenius 约定。定义 \(s_n(\mathfrak q)\in\mathbf Z/m\)，使其在 \(\mathcal A_n\) 上的 Frobenius 延拓为固定 \(E_n\) 的自同构后，把 \(y_n=J_n^{1/m}\) 送到 \(\zeta_n^{s_n(\mathfrak q)}y_n\)。则有
\[
 \boxed{\quad \xi^{\,2q\,s_n(\mathfrak q)}
 =\prod_{i\in(\mathbf Z/m)^\times}
     \left(\frac{1+\eta_n\xi^i}{1+\eta_n^{-1}\xi^i}\right)^{
                                     2\lfloor qw_i/m\rfloor}.\quad}      \tag{2}
\]
右边位于 \(\mu_m\)，\(2q\) 可逆，故式 (2) 确定完整的 \(s_n\)。普通的做法只取 \(E_n\) 上一颗素的 \(m\) 次幂剩余符号，得到 \(f_n s_n\)，其中 \(f_n=\operatorname{ord}_m(q)\)；当 \(p\mid f_n\) 时可能丢失非零读数。(2) 没有这一损失。

**证明。** 置 \(B=\prod_i u_i^{-2\lfloor q w_i/m\rfloor}\)。由 \(w_{q^{-1}i}\) 恰为 \(qw_i\) 除以 \(m\) 的非零余数，逐因子得到
\[
              \sigma_q(J_n)=B^mJ_n^q,\qquad B\,\tau B\in\mu_m .
\]
取 \(\lambda\in\mu_m\) 为 \(B\,\tau B\) 的唯一平方根，令 \(U=B/\lambda\)，则 \(\tau U=U^{-1}\)。将 \(\tau\) 延至根式域使 \(\tau(y_n)=y_n^{-1}\)；这是元素等式 \(\tau J_n=J_n^{-1}\) 给出的二阶提升。将 \(\sigma_q\) 延至 \(y_n\mapsto U y_n^q\)。此提升与 \(\tau\) 交换，所以在 (1) 的 \(\mathcal A_n\) 分量平凡。真正的算术 Frobenius 则在剩余域送 \(y_n\mapsto y_n^q\)。将两者相比较，并注意固定 \(E_n\) 的自同构作用在 \(y_n^q\) 上时带有因子 \(q\)，得 \(\xi^{qs_n}=\bar U^{-1}\)。平方给 \(\xi^{2qs_n}=\overline{\tau B/B}\)，即为 (2)。在这个证明中横线表示约化。各层相容性由第一节的 \(J_{n+1}/J_n\in E_{n+1}^{\times p^n}\) 给出，改变上素或本原根只更换同一等式的剩余域实现。

作为算例，\(p=11,n=2,q=61,\rho\bmod\mathfrak q=47\) 时，(2) 得 \(s_2=66\bmod121\)。\(\operatorname{ord}_{121}(61)=110\)，故通常的上域剩余符号读数恰为零，而该素在反圆分第二层不分裂。取共轭朝向得 \(55=-66\bmod121\)。

## 3. 两种独立算法及费马坐标的首个非零数字

取 \(\mathfrak q=(\pi)\)，定义
\[
 \Lambda(\pi)=\frac{p-\epsilon}{p\delta}\log_p(\pi/\bar\pi)
                 \ \in\mathbf Z_p .
\]
对数在 \(F\) 的 \(p\) 进完备代数中计算，忽略素于 \(p\) 的根单位。负部除以 \(\delta\) 为有理标量。因 \(F\) 类数一、主单位负部秩一且无挠，两种相容读数之间有一个与 \(\pi,n\) 无关的 \(\kappa_p\in\mathbf Z_p^\times\)，使
\[
            s_n((\pi))\equiv\kappa_p\Lambda(\pi)\pmod{p^n},
        \qquad \kappa_p\equiv-3\epsilon\pmod p .                       \tag{3}
\]
后一同余由已经标定算术 Frobenius 的首层互反公式得到。各有限层也能单独标定。取 \(\gamma=1+p\rho\)，\(\Lambda(\gamma)\equiv p-\epsilon\bmod p\) 是单位。分解其范数 \(p^2-p+1\)，对每颗非三素按 \(\rho\equiv-1/p\bmod q\) 取向，用 (2) 求和并保留范数中的重数，即得 \(s_n((\gamma))\)。三上素的负部 Artin 值为零。故 \(s_n((\gamma))/\Lambda(\gamma)\) 给出独立于下节闭式的有限层标定。

若第二情形有本原解 \(a^p+b^p+c^p=0,\ p\mid c\)，置 \(h=v_p(c),\ \alpha=a^p-\rho^p c^p,\ V=N_{F/\mathbf Q}\alpha\)，按 \(\mathfrak q\mid(\alpha)\) 标记每颗非三素 \(q\mid V\)。由于 \((a,b,c)\) 两两互素且 \(p\nmid V\)，三以外每一颗只出现于一个朝向，\(v_{\mathfrak q}(\alpha)=v_q(V)\)。令 \(d_q=s_{ph}(\mathfrak q)\)，用 (2) 计算。则不论普通类群的秩都满足
\[
 \boxed{\quad\sum_{q\mid V,\ q\ne3} v_q(V)d_q
       \ \equiv\ -3\epsilon\,\frac{c/p^h}{a}\,p^{ph-1}
                          \pmod {p^{ph}}.\quad}                       \tag{4}
\]
事实上 \(\alpha/\bar\alpha=(1-\rho^p(c/a)^p)/(1-\rho^{-p}(c/a)^p)\)，
\(\rho^p-\rho^{-p}=\epsilon\delta\)。以 \((c/a)^p\) 的一次项取对数，得
\(\Lambda(\alpha)/p^{ph-1}\equiv(c/p^h)/a\bmod p\)，这里用 \(p-\epsilon\equiv-\epsilon\bmod p\) 和费马小定理。乘 (3) 的首位并对理想约数求和即得 (4)。\(q=3\) 时其理想被共轭固定，对负字符的贡献恒为零。

式 (4) 左边可完全写成两条原边的线性因子。在 \(\mathfrak q\) 的剩余域选 \(\xi_p=\xi^{p^{n-1}}\)，写 \(a/c=\rho\xi_p^u,\ b/c=\rho^2\xi_p^v\)，这里用了 \((a/c)^p=\rho^p\) 及费马方程。若 \(\eta_n=\rho\)，(2) 的分式可逐项换为
\[
       \frac{c+a\xi^{\,i-p^{n-1}u}}{c+b\xi^{\,i-p^{n-1}v}} .
\]
若 \(\eta_n=\rho^2\)，则上述分式取倒数。式 (4) 把第 \(ph\) 层的缺口写成明确的、保留每一颗实际素原重数的同余。产生矛盾仍须从费马等式或全局幂类证明同一个左边取另一值。

## 4. 全层常数的闭式与各上素的一次求和【本稿推导，使用显式互反律】

在上述算术 Frobenius 取向下，对于 \(F\) 的每一个素于 \(p\) 的主分式理想都有
\[
       s_n((\pi))=-3\epsilon\,\Lambda(\pi)\pmod{p^n}.                 \tag{5}
\]
尤其 \(\kappa_p=-3\epsilon\) 在 \(\mathbf Z_p\) 中精确成立。一种计算 (5) 的方法只需要简单单位
\[
           b_n=\frac{1+\eta_n\zeta_n}{1+\eta_n^{-1}\zeta_n}.
\]
第一节的元素等式给 \(\prod_i(\sigma_i b_n)^{w_i}=C_n/\tau C_n=J_n\)。以下先把各上素的剩余符号相加，再算 \(p\) 进处的同一个和。

在 \(E_n\) 上，令 \(\chi_b\) 为 \(b_n\) 的 Kummer 字符，以 \(\zeta_n\) 为基写成 \(\mathbf Z/m\) 值。按**平凡系数** \(\mathbf Z/m\) 取群上同调的余限制 \(t=\operatorname{Cor}_{E_n/F}\chi_b\)。若 \(g\in G_{E_n}\)，将各陪集的代表对 \(g\) 共轭，则
\[
 t(g)=\sum_i i^{-1}\chi_{\sigma_i b_n}(g)=\chi_{J_n}(g).
\]
第一处的系数来自 \(\sigma_i(\zeta_n)=\zeta_n^i\)。故 \(t-s_n\) 经 \(\mathrm{Gal}(E_n/F)\) 分解。由于 \(\tau b_n=b_n^{-1}\)、\(\tau\zeta_n=\zeta_n\)，两个字符对 \(\tau\) 均反变，而 \(\tau\) 在这个圆分商上的作用平凡。\(m\) 为奇数，推出 \(t=s_n\)。

对 \(\mathfrak q\) 如第二节，置 \(f=\operatorname{ord}_m(q)\)。余限制在 Frobenius 上的转移公式给
\[
 s_n(\mathfrak q)=
 \sum_{\mathfrak Q\mid\mathfrak q}
 \operatorname{ind}_{\zeta_n\bmod\mathfrak Q}
 \left(b_n^{(q^f-1)/m}\bmod\mathfrak Q\right)\pmod m .               \tag{6}
\]
这里 \(\operatorname{ind}_\xi(\xi^k)=k\bmod m\)。每个 \(\langle q\rangle\) 陪集对应一颗上素，对转移只贡献一次，因而 (6) 在 \(p\mid f\) 时仍成立。

现在对 \(p\) 单位 \(\pi\in F^\times\) 在 \(E_n\) 使用 Hilbert 互反律。对任一有限素 \(\mathfrak q\nmid p\)，简单单位 \(b_n\) 的局部 Kummer 扩张不分歧，故其局部符号指数是 \(v_{\mathfrak q}(\pi)\) 乘以上述单项符号。转移按上素求和的证明同样适用于任意 \(\mathfrak q\) 的剩余域大小。所有无穷处为复处。于是 \(s_n((\pi))\) 由各 \(p\) 进处的局部符号总和给出，符号的次序和局部 Artin 约定至多引入一个统一的正负号。

在每个无分歧完备域 \(F_v/\mathbf Q_p\) 中，记算术 Frobenius 为 \(\sigma\)，令 \(\eta=\rho^p\)。取
\[
  g(T)=\eta^{-1}\frac{1+\eta(1+T)}{1+\eta^{-1}(1+T)},\qquad
  e_n=\eta_n^{-1}b_n=(\sigma^{-n}g)(\zeta_n-1).
\]
分母在 \(T=0\) 为单位，且 \(g(0)=1\)。在分裂处 \(\sigma=1\)，在惰性处 \(\sigma\) 交换 \(\rho,\rho^2\)。故上述插值在两种情形都给 \(\eta_n=\sigma^{-n}\eta\)。由 \(\prod_{\xi^p=1}(1+X\xi)=1+X^p\) 得 \(e_n\) 是范数相容主单位，\(g\) 为其 Coleman 幂级数。去掉的 \(\eta_n\) 在每一层都是 \(p^n\) 次幂。令 \(D=(1+T)d/dT\)，则
\[
     D\log g(0)=\frac{\eta}{1+\eta}
                 -\frac{\eta^{-1}}{1+\eta^{-1}}
               =\eta-\eta^{-1}=\epsilon\delta,\qquad
     \sigma^{-1}(\epsilon\delta)=\delta .
\]
对 \(\pi\in\mathcal O_{F_v}^\times\)，Nakamura、Sakugawa 与 Wojtkowiak 的命题 5.1 将局部指数写成
\(\operatorname{Tr}_{F_v/\mathbf Q_p}(\log_p\pi\,(1-\sigma^{-1}/p)D\log g(0))\bmod p^n\)，这里把原式中的 \(\sigma\) 经迹移到另一因子。将所有 \(v\mid p\) 相加，得到
\[
 (\epsilon-1/p)\delta\log_p(\pi/\bar\pi)
                =-3\epsilon\,\Lambda(\pi).
\]
这一步用 \(\delta^2=-3\)。两种互反约定留下的统一正负号由 (3) 固定，因为 \(\Lambda(1+p\rho)\) 模 \(p\) 可逆且 \(p\ge5\)。这就证明了 (5)。[显式互反律，命题 5.1、式 (5.2)–(5.3) 及引理 5.2](https://arxiv.org/pdf/1410.1045#page=16) · [原坐标进位与射线对数的独立复算](verify_all_anticyclotomic_carry_layers.py)

## 5. 固定圆分层的根式能测到多深【本稿推导】

令 \(E_\infty=\bigcup_n E_n\)，\(\mathcal A_\infty=\bigcup_n\mathcal A_n\)。对 \(j\ge1\)，令
\[
 T_j=E_\infty\bigl(\sqrt[p^r]{x}:x\in E_j^\times,\ r\ge1\bigr).
\]
则交域恰为
\[
          T_j\cap(E_\infty\mathcal A_\infty)=E_\infty\mathcal A_j.     \tag{7}
\]
由 (1) 即得右边包含在左边。反向取 \(H=\mathrm{Gal}(T_j/E_\infty)\)，此群是阿贝尔 pro-\(p\) 群。圆分自同构 \(1+p^j\) 固定 \(E_j\)，取其在 \(T_j\) 上的任一延拓。对每个 \(x\in E_j^\times\)，该自同构固定 \(x\) 并按 \(1+p^j\) 作用在根单位上。由 Kummer 配对，延拓在整个 \(H\) 上的共轭作用正是乘 \(1+p^j\)。左端交域在 \(F\) 上阿贝尔，此作用在相应商上平凡，所以商的指数整除 \(p^j\)。而 \(\mathrm{Gal}(E_\infty\mathcal A_\infty/E_\infty)=\mathbf Z_p\)，其指数整除 \(p^j\) 的最大商恰对应右端。这证明 (7)。

**可实现的局部数据。** 任给 \(r>j\)、有限多个 \(E_j\) 中的元素及其任意给定的 \(p\) 幂次根检验，再给 \(N\ge r\)。存在无穷多一次素 \(\mathfrak q\) 使所有这些检验平凡、\(q=N\mathfrak q\equiv1\bmod 3p^N\)，同时 \(\mathfrak q\) 在 \(\mathcal A_{r-1}\) 分裂，在 \(\mathcal A_r\) 不分裂。事实上，把这些有限根式、其共轭、所需根单位及 \(E_N\) 合成有限正规域 \(L\subset T_j\)。由 (7)，\(L\cap\mathcal A_r\subset\mathcal A_j\)，故可令 Frobenius 在 \(L\) 上平凡、在 \(\mathcal A_r\) 上是最后阶 \(p\) 子群的指定非平凡元。切博塔廖夫定理给正密度的 \(F\) 素理想，其中除去剩余次数大于一的理想仍有无穷多颗。

这些素可以具备费马坐标在一颗标记素处的全部 \(q\) 进条件。固定 \(\rho,\xi_p\in\mathbf Q_q\) 的原根与任意 \(u,v\bmod p,\ d\ge1\)，取 \(c=1,\ a=\rho\xi_p^u+q^d\)。于是 \(v_q(a^p-\rho^p)=d\)。在 \(b=\rho^2\xi_p^v\bmod q\) 处，\(b^p+1+a^p\equiv0\bmod q\)，导数为单位，Hensel 引理给精确的 \(q\) 进解。再把三个局部坐标同除以 \(a\) 可令首坐标为一，仍保留两个相位和重数 \(d\)。独立地在 \(\mathbf Q_p\) 令 \(a=1,\ c=p^h,\ b=-\exp(p^{-1}\log(1+c^p))\)，亦为精确局部解。对任意有限多颗上述 \(q\) 及任意指定的有限精度，中国剩余定理同时逼近这些局部坐标；精度超过 \(d,h\) 即保留相应的赋值。所得整数三元组满足这些有限同余。全局整数等式以及 \(V\) 的整份素因子分解另有要求。故若要由原坐标在单颗素的相位和固定层根式检验推出高层分裂，(7) 及这些局部解给出了明确的反例。

## 6. 从第 \(n\) 层到第 \(n+1\) 层实际须开的根【本稿推导】

令 \(w_{n,i}=[i^{-1}]_{p^n}\)。在 \(i\) 遍历模 \(p^{n+1}\) 的单位时，置
\[
 T_{n}^{*}=\prod_i(1+\eta_{n+1}\zeta_{n+1}^i)^{
                 2(w_{n+1,i}-w_{n,i\bmod p^n})/p^n}.
\]
第一节的分组给元素等式 \(J_{n+1}=J_n (T_n^*)^{p^n}\)。可以相容选取 \(y_n^{p^n}=J_n\)，使
\[
 E_{n+1}\mathcal A_{n+1}
       =(E_{n+1}\mathcal A_n)\bigl(\sqrt[p]{T_n^*y_n}\bigr).
\]
确实先任选 \(y_{n+1}\)，再取 \(y_n=y_{n+1}^p/T_n^*\) 即可；改变 \(y_n\) 只乘 \(\mu_{p^n}\)，这些因子在 \(E_{n+1}\) 已有 \(p\) 次根。扩张相对次数恰为 \(p\)。因此在 \(q\equiv1\bmod 3p^{n+1}\) 且已在 \(\mathcal A_n\) 分裂时，第 \(n+1\) 层分裂的充分必要条件就是 \((T_n^*y_n)^{(q-1)/p}=1\) 于标记剩余域。对于不满足上述圆分同余的实际素，(2) 和 (6) 仍适用。要使该检验对费马坐标因子给出与 (4) 冲突的值，仍缺一个来自整体坐标的恒等式。
