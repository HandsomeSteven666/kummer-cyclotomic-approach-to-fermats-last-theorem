# 固定有理根式塔的范数与纯根式复合域的所有野素

设 \(a^p+b^p+c^p=0\) 是第二情形的本原非零整数式，\(p\ge11,\ H=v_p(c)\ge3\)。本文仅用原边 \(a,b\) 的一个有理数
\[
 n=2(p-1),\qquad d=\Phi_{3p}(a,b)/b^n=\Phi_{3p}(a/b)>0.
\]
令 \(F_t=\mathbf Q(\xi_t)\)，\(\xi_t\) 是相容的本原 \(p^t\) 次根，\(\pi_t=1-\xi_t,\ E_t=F_t(\sqrt[p^t]{d})\)。写 \(F(X,Y)=X^2+XY+Y^2,\ \zeta=\xi_1,\ u=c/(ap^H)\bmod p\)。所用原坐标交比为
\[
 G=\frac{F(a,c)F(b\zeta,c)}{F(a\zeta,c)F(b,c)}\ \in F_1^\times .
\]
交比稿给出三项输入。在 \(t\ge H\) 时的 \(p\) 上素，\(\sqrt[p^H]{G}\) 给不分歧次数 \(p\) 的扩张，算术 Frobenius 的乘子为 \(\zeta^{-2u}\)。\(G\) 的所有非 \(p\) 素因子位于 \(\operatorname{ord}_{\ell}(a/b)=3p\) 的素数上，在每颗这样的上素 \(Q\)，\(v_Q(G)\) 是 \(v_\ell(d)\) 的整数倍。最后，至少有一颗这样的 \(\ell\) 满足 \(v_p(v_\ell(d))<H\)。[交比的野符号及其全部素支撑，式 (7)–(9)](FERMAT_TRIANGLE_WILD_DIFFERENCES_AND_UNRAMIFIED_CLASS_FIELD.md#6-在固定的原整数上导出一个幂深度反证)

## 1. 圆分塔中同一均匀元的确切范数阶

令 \(S=\{q:v_q(d)\ne0\}\)，这是不含 \(p\) 的有限集，可以同时包括分子和分母的素。置
\[
 n_q=v_p(q^{\operatorname{ord}_{p}(q)}-1),\qquad
 T=\max(\{H\}\cup\{n_q:q\in S\}).
\]
对 \(P\mid q\) 于 \(F_t\)，令 \(\chi_{P,t}(z)\in\mu_{p^t}\) 约化为 \(\bar z^{(NP-1)/p^t}\)。对 \(t=T\) 在所有 \(P\) 上计算一次即可定义整数
\[
 \kappa=\min_{q\in S,\ P\mid q}
       v_p\!\left(v_q(d)\operatorname{ind}_{\xi_T}\chi_{P,T}(\pi_T)\right),
                                                                         \tag{1}
\]
在模 \(p^T\) 为零的分支赋值暂取 \(T\)。有 \(0\le\kappa\le H-1\)，且对每个 \(t\ge T\)
\[
     \boxed{\quad
     \operatorname{ord}_{\,F_t^\times/N_{E_t/F_t}E_t^\times}(\pi_t)
                           =p^{\,t-\kappa}.\quad}                       \tag{2}
\]
实现 (1) 的任何一颗 \(P\) 在以后所有层只有唯一延拓，且都在该延拓实现 (2)。若只在 \(v_P(G)\ne0\) 的素上计算 (1)，同样得到一个不超过 \(H-1\) 的整数；这个值给出了仅靠真正 \(3p\) 阶素即可检测的确切最大阶，其与计入全部 \(S\) 后的 \(\kappa\) 可以分别计算。

先核对野处。倒数多项式 \(P(X)=\Phi_{3p}(X)\) 满足 \(P(-1)=1\) 和 \(P'(-1)=-n/2\)。后一式由 \(P(X)=X^nP(1/X)\) 求导即得。因 \(n/2=p-1\) 素于 \(p\)，又 \(v_p(a/b+1)=pH-1\)，有
\[
 v_p(d-1)=pH-1,\qquad
 \operatorname{ord}(\pi_t,d)_{p^t}=p^{(t-pH+2)_+}.                   \tag{3}
\]
为证第二式，复共轭固定 \(d\)，将 \(\pi_t\) 变为 \(-\xi_t^{-1}\pi_t\)，并在符号值上取逆。因此符号的平方为 \((-\xi_t,d)_{p^t}\)。它与 \((d,\xi_t)_{p^t}\) 的阶相同。从 \(F_{t,p}\) 取 \(d\) 的范数到 \(\mathbf Q_p\)，得到 \(d^{(p-1)p^{t-1}}\)。该 \(p\) 进单位的 Artin 通过其逆在 \(\xi_{2t}\) 上作用。由第一式和提升指数公式，所得乘子的阶为 (3)。[圆分互反的归一化](https://kskedlaya.org/cft/sec_localrecip.html)

在 \(q\in S\) 上，\(\pi_t\) 是单位，故 \((\pi_t,d)_{P,p^t}\) 的阶就是 \(\chi_{P,t}(\pi_t)^{v_q(d)}\) 的阶。其他非 \(p\) 素两项皆为单位。在 \(p\) 处 \((\pi_t,G)_{p^t}\) 的 \(p^{t-H}\) 次幂是 \(\zeta^{-2u}\)，故其阶为 \(p^{t-H+1}\)。对 \((\pi_t,G)_{p^t}\) 用乘积公式，且在所有原支撑用 \(v_q(d)\mid v_P(G)\)，便知其中至少一处 \((\pi_t,d)\) 的阶也达到 \(p^{t-H+1}\) 或更大。这证明 \(\kappa\le H-1\)，在每个 \(t\ge H\) 都已有此驯部下界。

当 \(t\ge n_q\)，\(F_{t+1}/F_t\) 在 \(q\) 的每颗 \(P\) 均惰性。由 \(q\) 的模 \(p^t\) 乘法阶逐层乘 \(p\) 可知。对唯一上素 \(P'\) 有 \(N_{\kappa(P')/\kappa(P)}\bar\pi_{t+1}=\bar\pi_t\)，因为其全部共轭正是 \(1-\bar\xi_{t+1}\bar\zeta^i\)。直接代入剩余字符得
\[
                \chi_{P',t+1}(\pi_{t+1})^p=\chi_{P,t}(\pi_t).
\]
于是初次的最小深度在全部后层保持。原在模 \(p^T\) 为零的读数即使在更高层非零，深度仍至少 \(T\)。野阶 (3) 严格小于已经取得的驯阶；循环扩张的 Hasse 范数定理给出 (2)。[Hasse 范数定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

## 2. 允许乘上底域单位后的限制

在每个 \(t\ge H\) 还有
\[
    \varepsilon\pi_t^k\in N_{E_t/F_t} E_t^\times,\quad
    \varepsilon\in\mathcal O_{F_t}^\times
                      \ \Longrightarrow\quad p\mid k .                \tag{4}
\]
确实在 \(Q\mid\operatorname{div}(G)\) 处令 \(x=\varepsilon\pi_t^k\)，则 \(x\) 是单位，假设的当地范数条件给 \(\chi_{Q,t}(x)^{v_Q(d)}=1\)。由 \(v_Q(d)\mid v_Q(G)\) 得 \((x,G)_{Q,p^H}=1\)。在其余非 \(p\) 素，\(x,G\) 均为单位，符号仍为一。在野素，\(G\) 的 \(p^H\) 次根式在 \(F_t\) 上不分歧，所有单位在当地 Artin 下为一，故野符号是 \(\zeta^{-2uk}\)。乘积公式证 (4)。这也排除了主理想 \((\pi_t)^k\) 在 \(p\nmid k\) 时是 \(E_t\) 中某个主分式理想的理想范数。在 \(t=H\)，改取全体分式理想时，\((\pi_H)\) 确是分裂野素的理想范数。

## 3. 纯根式复合域中野素的分解与 \(p\) 单位

令 \(r=\min_{q\in S}v_p(v_q(d))\)，有 \(0\le r\le H-1\)。写 \(d=d_0^{p^r}\)，其中 \(d_0\) 为正有理数；置 \(h=H-r\)。在 \(\mathbf Q_p\) 中取 \(s^{p^H}=d\) 的唯一根，它由 (3) 和 \(p\) 进对数存在。令 \(F^\circ\subset F_H\) 为次数 \(p^{H-1}\) 的子域，\(E^\circ=F^\circ(s)\)。则
\[
 \begin{array}{c|c|c}
 \text{\(E^\circ\) 中 \(p\) 上素的个数}&\text{完成}&
                                 \text{对 \(\mathbf Q_p\) 的剩余次数}\\ \hline
 1&F^\circ_p&1\\
 (p^h-1)/(p-1)&\mathbf Q_p(\xi_H)&1 .
 \end{array}                                                         \tag{5}
\]
确实 \(s^{p^h}=d_0\)，因为在 \(\mathbf Q_p\) 没有非平凡的 \(p\) 幂次单位根。\(d_0\) 在某个非 \(p\) 素的赋值素于 \(p\)，而 \(F_H/\mathbf Q\) 在此不分歧。因此 \(X^{p^h}-d_0\) 在 \(F_H\) 及 \(F^\circ\) 上均不可约，取根所需的当地分歧指数至少为 \(p^h\)。在 \(F^\circ_p\)，多项式的根为 \(s\mu_{p^h}\)。\(\operatorname{Gal}(\mathbf Q_p(\xi_H)/F^\circ_p)\) 是阶 \(p-1\) 的 Teichmüller 群，固定根 \(s\)，作用在每个非平凡 \(p\) 幂次单位根上的稳定子均平凡。按轨道分解得 (5)。

记 \(S_p\) 为 (5) 的全部素。\(E_H=E^\circ(\xi_H)\) 对 \(E^\circ\) 次数 \(p-1\)，这可以直接由两处的不可约次数比较。每颗 \(E_H\) 的 \(p\) 上素在处处不分歧的循环扩张 \(E_H(\sqrt[p^H]{G})/E_H\) 中有相同的 Frobenius \(z\)，其阶为 \(p\)。事实上该扩张从 \(F_H(\sqrt[p^H]{G})/F_H\) 底变换得到，且 \(E_H/F_H\) 在 \(p\) 完全分裂。对任一 \(\mathfrak q\in S_p\)，把 \(\mathfrak q\mathcal O_{E_H}\) 代入此扩张的 Artin 映射。在 (5) 第一行，延拓只有一颗素、分歧指数 \(p-1\)；第二行则完全分裂为 \(p-1\) 颗素。两者给出的像都是 \(z^{p-1}\)。因此延拓与 Artin 的复合在 \(S_p\) 生成的普通理想类子群上的像为 \(C_p\)，每个生成元有相同的非零像。特别
\[
 \begin{split}
   &\mathfrak a=\prod_{\mathfrak q\in S_p}\mathfrak q^{n_\mathfrak q}
           \text{ 为主分式理想}\quad\Longrightarrow\quad
                      \sum_{\mathfrak q\in S_p}n_\mathfrak q=0\bmod p,\\
   &x\in\mathcal O_{E^\circ}[1/p]^\times
            \quad\Longrightarrow\quad p\mid v_p(N_{E^\circ/\mathbf Q}x).
 \end{split}                                                         \tag{6}
\]
第二式用每个剩余次数为一；因此不存在绝对范数为 \(p\) 的代数整数。若 \(h_{S_p}\) 是 \(\mathcal O_{E^\circ}[1/p]\) 的类数，标准的理想类群满射以这些野素类生成的子群为核，故 \(p\mid h(E^\circ)/h_{S_p}\)。这将类数的一个因子落实在指定素生成的子群。式 (4)、(6) 若要产生一般第二情形的矛盾，仍须构造同一主理想或 \(p\) 单位，使相应的赋值和素于 \(p\)。

在这条有理根式塔中，还能判定为获得上述普通类域，所用 \(s\) 是否可以在某个真中间域被替换。设 \(E_{H,k}=F_H(\sqrt[p^k]{d})\)，\(0\le k\le H\)。对 \(Q\nmid p\) 及其下方有理素 \(q\)，令 \(c_Q=v_p(v_Q(G)),\ b_q=v_p(v_q(d))\)，零赋值取 \(+\infty\)。则在 \(E_{H,k}\) 的 \(Q\) 上素继续给 \(G\) 开 \(p^H\) 次根时，其驯分歧指数为
\[
                      p^{(H-c_Q-(k-b_q)_+)_+}.                       \tag{6a}
\]
这是因为第一步的驯分歧指数为 \(p^{(k-b_q)_+}\)，而原来的 \(G\) 赋值被乘以该数。对 \(b_q=+\infty\) 取 \((k-b_q)_+=0\)。在 \(G\) 的非零支撑上，原六次点只有一个或两个二次分支，单个交比的重数系数为 \(0,\pm1,\pm2\)；故 \(v_Q(G)/v_q(d)\) 是绝对值至多四的非零整数，素于 \(p\)。因而 \(c_Q=b_q\)。置 \(b_*=\min_{v_Q(G)\ne0,\ Q\nmid p}b_q\)，则 \(b_*\le H-1\)，否则 (8) 的非零驯符号无法出现。式 (6a) 给全部非 \(p\) 处的最大分歧指数恰为 \(p^{(H-\max(k,b_*))_+}\)。所以 \(F_H(s)\) 是这座循环根式塔中使固定根 \(\sqrt[p^H]{G}\) 处处不分歧的最小子域；每一真子域仍在实际的 \(3p\) 阶素上分歧。

## 4. 在固定纯域的圆分塔中保留野素类

保持 \(K=\mathbf Q(s)\) 和同一个 \(s\)，对每个 \(t\ge H\) 取 \(F_t^\circ\subset F_t\) 的次数 \(p^{t-1}\) 子域，置 \(L_t=KF_t^\circ\)。这时 (5) 的两种完备化分别变为 \(F_{t,p}^\circ\) 和 \(F_{t,p}\)，素的数目不变。前述证明只需保持 \(s^{p^h}=d_0\)，其余原样适用。固定次数的交比根式 \(F_H(s,\sqrt[p^H]{G})/F_H(s)\) 本来处处不分歧，底变换到 \(F_t(s)\) 仍处处不分歧，其在 \(p\) 处的非平凡 Frobenius 也保持，因为当地底变换全分歧。故 (6) 和类数比的结论在所有 \(L_t\) 同时成立。

在 \(L_{t+1}/L_t\)，每颗野素从一层到下一层都完全分歧，故其上素的理想范数为原素。将每层的一个相容野素类取 \(p\) 主分量，得到
\[
  0\ne (\,[\mathfrak q_t]_{(p)}\,)_{t\ge H}
   \ \in\
   \left(\varprojlim_{t\ge H}\mathrm{Cl}(L_t)_{(p)}\right)^{
                       \operatorname{Gal}(\bigcup_{t\ge H} L_t/L_H)}. \tag{7}
\]
所选的、或任一其他的野素链都满足该式；在每一个有限层已有非零的 \(p\) 阶像。

也能准确看出 (6) 对纯域 \(K\) 本身给出的值。因 \([F_t(s):F_t]=[K:\mathbf Q]=p^h\)，有 \([L_t:K]=p^{t-1}\)。\(K\) 在 \(p\) 有 \(h+1\) 颗素，完成依次是 \(\mathbf Q_p,\mathbf Q_p(\mu_p),\ldots,\mathbf Q_p(\mu_{p^h})\)，由 \(X^{p^h}-d_0\) 在 \(\mathbf Q_p\) 上的根单位轨道即得。每颗纯域野素延拓到 \(L_t\) 后，各重数的和都是 \(p^{t-1}\)，因为剩余次数全为一。因此 (6) 所构造的字符在从 \(K\) 延拓来的整个野素理想子群上恰为零。野素在 \(L_t\) 各自的非主性已由 (7) 保留，单用这个字符下降到 \(K\) 会消掉它们的共同 \(p\) 阶读数。

[复算](verify_pure_radical_norms_and_primes.py)分别检验了 72 组互反多项式和圆分作用、189 个驯字符相容关系（其中 161 个下层非零），以及含 50 744 个根的 4926 个当地轨道。原整数条件施加的非零下界来自交比的乘积公式。
