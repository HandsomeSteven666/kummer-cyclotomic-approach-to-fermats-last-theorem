# 两侧线性因子之比在三个原根式中的全局范数阶

设 \(a^p+b^p+c^p=0\) 是第二情形的本原非零整数解，\(p\ge11,\ H=v_p(c)\ge3\)。写 \(F=\mathbf Q(\eta),\ \eta=\xi^p,\ \xi=\zeta_{p^j},\ \alpha^p=\eta-1,\ \delta=\alpha/\xi,\ L=F(\xi,\alpha)\)。令 \(B_a=F(\alpha),\ B_b=F(\delta),\ x_a=a\alpha-c,\ x_b=b\delta+c,\ x_0=a\xi+b\)。本稿考察由同一对原线性因子得到的两个元素
\[
                 z=x_a/x_b,\qquad u=-z/\xi .
\]
恒等式 \(x_a+x_b=\delta x_0\) 保留了三条边。分别对 \(\alpha,\delta\) 的共轭取乘积可得
\[
 N_{L/F(\xi)}x_a=D,\qquad N_{L/F(\xi)}x_b=-D/\eta,\qquad
 N_{L/F(\xi)}u=1,\qquad D=a^p\eta+b^p.                              \tag{1}
\]
以下逐颗考察同一 \(u\) 在原三条权一根式的范数群中的像。

## 1. 两个域元素的范数商

取 \(t\ge1,\ j\ge t+2\)。对 \(s=a,b,0\) 取原边权一元 \(h_s=h_{s,t}\)，\(W_s\) 是相应原余因子的正整根，分别支撑在 \(b,a,c\) 的非 \(p\) 素上。记 \(d(q)=v_p(v_q W_s)\) 对 \(q\mid W_s\)，\(d_s=\min_{q\mid W_s}d(q)\)。定义
\[
 \mathcal P=L(\sqrt[p^t]{h_a},\sqrt[p^t]{h_b},\sqrt[p^t]{h_0}),
 \quad h=\prod_s h_s^{v_s},\quad M=L(\sqrt[p^t]{h}),\quad
 n=\max_s(t-d_s-v_p(v_s))_+ .
\]
其中 \((r)_+=\max(r,0)\)，零的赋值为无穷。三组根的除子支撑互不相交，在每个 \(q\mid W_s\) 的每颗上素，\(h_s\) 的赋值为 \(v_q W_s\) 乘一个 \(p\) 进单位。此外 \(h_s\) 在第一层圆分域已有 \(p^{\min(t,d_s)}\) 次根。于是 \([M:L]=p^n\)，而 \(\operatorname{Gal}(\mathcal P/L)=\prod_s C_{p^{(t-d_s)_+}}\)。[原理想的重数、幂根和标记](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md#2-一个对所有层同时成立的当地消失引理)

令 \(m=j-1\)，假定 \(m\ge\max_{q\mid W_aW_bW_0} n_q,\ n_q=v_p(q-1)\)。对 \(q\mid W_aW_b\) 作如下仅依赖于该有理素的检验。在 \(\mathbf F_q^\times\) 中是否有一颗本原 \(p^{n_q}\) 次单位根 \(\theta\)，使 \(1-\theta\) 为 \(p\) 次幂？将通过的素组成集合 \(\mathcal S\)。置
\[
 s_*=\max_{q\in\mathcal S,\ q\mid W_s}(t-d(q)-v_p(v_s))_+ .
\]
空集取零。对 \(\ell\mid C_j=\Phi_{p^j}(a,-b)/p\) 取 \(w_\ell=v_\ell C_j\)，在 \(\xi=-b/a\bmod\ell\) 的指定素上令
\[
 e_*=\max_{\ell\mid C_j}\log_p\operatorname{ord}
       \bigl((\bar h^{\,(\ell-1)/p^t})^{w_\ell}\bigr),\qquad r=\max(e_*,s_*).
\]
这些数均不超过 \(n\)。对任意整数 \(A,B\)，成立
\[
 \boxed{\quad z^A\xi^B\in N_{M/L}(M^\times)
    \quad\Longleftrightarrow\quad
         A+B=0\bmod p^n,\qquad A=0\bmod p^r .\quad}                   \tag{2}
\]
相应范数商中，\(\xi,u\) 生成 \(C_{p^n}\oplus C_{p^r}\)，分别是两因子的生成元。特别 \(z\) 在**每一座**原混合循环域的范数商中恰有其扩张次数那么大的阶。于是 \(\mathcal P/L\) 的每个非平凡子域都排除 \(z\) 作全局范数。式 (1) 所给的相对范数一元 \(u\) 则精确检测第二个因子。

## 2. 原导子、外素和野处的计算

对 \(Q\mid q\mid W_aW_bW_0\) 于 \(F\)，有 \(|\kappa(Q)|=q^f,\ f=p^{m-n_q}\)。其乘法群阶的 \(p\) 赋值恰为 \(m\)。\(\bar\eta\) 有阶 \(p^m\)，故 \(F(\xi)/F\) 在 \(Q\) 惰性。\(L/F\) 在这里不分歧，群指数为 \(p\)，故 \(L/F\) 在 \(Q\) 的剩余次数恰为 \(p\)，\(\bar\xi\) 在上层剩余域模 \(p^t\) 次幂具有满阶。

若 \(q\mid W_a\)，取 \(B=B_a\)，若 \(q\mid W_b\)，取 \(B=B_b\)。\(B/F\) 在 \(Q,\bar Q\) 至少一颗惰性，因为两处被开根的剩余在共轭识别后相差因子 \(-\bar\eta^{\pm1}\)，它不是 \(p\) 次幂。在惰性分支，原比值 \(z\) 的剩余域范数为 \(-\bar\eta\)。事实上 \(q\mid W_a\) 时 \(x_b=c\bmod q,\ (a/c)^p=-1\bmod q\)，由 \(N\bar x_a=a^p\bar\eta\) 即得。\(q\mid W_b\) 时 \(x_a=-c\bmod q,\ (c/b)^p=-1\bmod q,\ N\bar x_b=-b^p/\bar\eta\)，给出同一答案。由于 \(N\bar\xi=\bar\eta\)，\(\bar u\) 落在范数一群中。该群的阶 \((q^{pf}-1)/(q^f-1)\) 的 \(p\) 赋值恰为一，而上层剩余域乘法群阶的 \(p\) 赋值为 \(j\)。故 \(\bar u\) 在这里是 \(p^{j-1}\) 次幂。于是任何给定的侧导子 \(q\) 都有一个分支使 \(z^A\xi^B\) 与 \(\xi^{A+B}\) 给出同一 \(p^t\) 次剩余类。[单侧惰性分支的范数](FERMAT_LINEAR_NORMS_AFTER_ADJOINING_THE_ORIGINAL_ROOT.md#4-两侧商根式在原余因子上有满阶障碍)

若 \(B/F\) 在一颗 \(Q\mid q\) 分裂，\(z\bmod Q'\) 对每个 \(L\) 上素 \(Q'\mid Q\) 都来自 \(\kappa(Q)\)，因为在 \(q\mid W_a\) 时只剩 \(\alpha\) 变量，而在 \(q\mid W_b\) 时只剩 \(\delta\)。这些剩余在 \(p\) 次剩余商中为零，\(\bar\xi\) 仍非零。是否有这种 \(Q\) 完全由 \(\mathcal S\) 判定。在 \(\kappa(Q)/\mathbf F_q\) 取范数，\(\bar\eta\) 的 Frobenius 轨道是 \(\bar\eta\mu_f\)，故 \(N(1-\bar\eta)=1-\bar\eta^f\)，而 \(N(1-\bar\eta^{-1})=1-\bar\eta^{-f}\)。有限域范数在模 \(p\) 次幂的两个循环商间是同构；所有 \(Q\) 对应的 \(\bar\eta^f\) 遍历本原 \(p^{n_q}\) 次单位根。负号为 \(p\) 次幂，于是得到所称判据。

对于有分裂分支的侧导子，取一惰性分支和一分裂分支。两处上层剩余群均以 \(\bar\xi\) 为模 \(p^t\) 次幂的基。\(z,\xi\) 的两个指数行模 \(p\) 分别为 \((1,1),(0,1)\)。所以同一有理导子上两个指数行的行列式为 \(p\) 进单位。在 \(q\notin\mathcal S\) 的侧导子只有第一种行，先前的范数一证明给出精确到 \(p^t\) 的 \((1,1)\)。对于 \(q\mid W_0\)，\(c=0\bmod q\) 使 \(z=(a/b)\xi\bmod q\)，而 \(a/b\in\mu_{2p}\) 在此已可开 \(p^t\) 次根。故中央导子亦只给 \((1,1)\)。乘上 \(v_{Q'}(h)\) 后，驯符号逐一为一的条件正好是 \(p^n\mid A+B,\ p^{s_*}\mid A\)；这是上述行列式与每颗素的真实赋值之积。

在新素 \(\ell\mid C_j\) 所指定的 \(F\) 上素，\(L/F\) 完全分裂。以 \(i,k\in\mathbf F_p\) 标记 \(\alpha=(c/a)\zeta^i,\ \xi=(-b/a)\zeta^k\)。\(x_a,x_b\) 分别在 \(i=0,\ i=k\) 的分支有赋值 \(w_\ell\)。故 \(z\) 在两条线各自除去交点后分别有赋值 \(w_\ell,-w_\ell\)，其他分支为单位。\(h\) 来自第一层圆分域，在这一整个纤维取相同剩余，\(\xi\) 为单位。因此新素逐一为范数的条件是 \(p^{e_*}\mid A\)。在唯一的 \(p\) 上素，用 (1) 及 Hilbert 投影公式，\(u\) 对来自 \(F(\xi)\) 的 \(h\) 符号为一。在 \(F(\xi)\) 中，\(\xi,h\) 均由复共轭变成逆元。配对值因双线性而被共轭固定，因其属于奇阶单位根群而等于一。限制到 \(L\) 后仍然如此。其他素处无需条件。最后用循环 Hasse 范数定理得 (2)。[三线分支的完整重数](FERMAT_THREE_LINEAR_FACTORS_IN_THE_COMMON_FIELD.md) · [Milne，循环扩张的 Hasse 范数定理](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243)

例如，在 \(h=h_a,h_b,h_ah_b\) 的三种情况下，有 \(e_*\ge(t-\nu)_+\)，其中 \(\nu\) 依次是 \(H-2,H-2,2H-2\)。这是对中央标记上的带重数 Frobenius 求和所得，和的阶不能超过各加数的最大阶。因此 (1) 给出的显式范数一元 \(u\) 在 \(t>\nu\) 时仍不可能是相应原循环域的范数。[中央列的三项非零阶，式 (8)](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md#3-在每个整数自己的最高层计算)

## 3. 三根合成域的局部到全局障碍及一个可精确计算的元素

设 \(G=\operatorname{Gal}(\mathcal P/L)\)。对任一子扩张 \(M'/L\) 写 \(G'=\operatorname{Gal}(M'/L)\)。其处处为当地范数的元素模全局范数的群，与 \(\bigwedge^2G'\) 同构。因此它满足 Hasse 范数原理当且仅当 \(G'\) 循环。此陈述只需 \(j\ge t+2\)，不需原导子剩余次数的稳定条件。

确实，在 \(q\mid W_s\)，其他两条 \(h_l^p\) 的剩余属于 \(\mu_p\)。原式 \(y_l^p=\zeta^{-\ell_l}V(r_l)^E\) 中，此时 \(r_l\) 约化为零或无穷，\(V(r_l)\) 分别为一或 \(\zeta^2\)，再作 \(E_t\) 投影不改所属根单位群。故 \(\bar h_l\in\mu_{p^2}\)。\(L\) 含 \(\mu_{p^{t+2}}\)，所以这两条根式在该素完全分裂。当地只剩至多一个循环方向。在 \(p\) 处三条 \(h_s\) 在模 \(p^t\) 次幂的局部群中同属当地权一对数格的一条循环线。在其余素本扩张不分歧。所有分解群因而循环，这对商 \(G'\) 亦成立。Tate 定理将所求群的对偶写为 \(H^3(G',\mathbf Z)\) 在各分解群上限制为零的核。循环群的这个上同调为零，而对有限阿贝尔群，\(H^3(G',\mathbf Z)=\mathrm{Hom}(\bigwedge^2G',\mathbf Q/\mathbf Z)\)，由可除系数的交错交换子配对得到。特别在 \(G\) 本身，总障碍群的三个循环因子各有阶 \(p^{\min((t-d_s)_+,(t-d_l)_+)}\)，其中 \(s<l\)。[当地权一对数格，式 (3)](FERMAT_THREE_FAMILIES_OF_MARKED_ARTIN_SYMBOLS.md#2-一个对所有层同时成立的当地消失引理) · [Frei、Loughran、Newton，定理 6.1](https://arxiv.org/pdf/1508.02518#page=34)

取 \(L\) 上的复共轭 \(c_*\)，可取 \(c_*\xi=\xi^{-1},\ c_*\alpha=-\delta\)，由 \(c_*\delta=-\alpha\) 验证其平方为一。这种嵌入可通过调整 \(\alpha\) 的根单位因子得到。\(c_* h_s=h_s^{-1}\)，它在 \(\mu_{p^t}\) 上也取逆。因此在 \(G\) 上的共轭作用平凡，且保持所有中间域。Tate 判据对域自同构自然，故 \(c_*\) 在上述障碍群上作用平凡。对满足 \(c_*v=v^{-1}\) 的域元素，若它处处为当地范数，其障碍类同时等于自己的逆。群阶为奇数，故该类为零。于是这类元素从任意 \(M'/L\) 都遵守局部到全局的范数判据，即使 \(G'\) 非循环。

具体令 \(v=u/c_*u\)，对三条单根域 \(h=h_s\) 算第 1 节的 \(r\)，记作 \(r_s\)，则
\[
      \operatorname{ord}_{L^\times/N_{\mathcal P/L}(\mathcal P^\times)}v
                         =p^{\max_s r_s}.                             \tag{3}
\]
在 \(p\) 对 \(u,c_*u\) 的三个符号都为一。在中央导子与两边均惰性的共轭对，\(u,c_*u\) 都是剩余 \(p^t\) 次幂。若某侧导子有分裂分支，则其共轭惰性；此处 \(\bar u=-\bar z/\bar\xi\) 在分裂分支不为 \(p\) 次幂，而 \(c_*u\) 约化为 \(p^t\) 次幂。于是这一素给足 \(s_*\) 项。在每颗 \(\ell\mid C_j\)，\(u\) 和 \(c_*u\) 的非零赋值分列两颗不同 \(F\) 上素，因为 \(\bar\eta=(-b/a)^p\) 与其逆的阶均为 \(p^{j-1}>2\)。故在每一个原字符上也给足 \(e_*\) 项。对所有原字符同时取当地阶，再用上一段对反单位的结论，证明 (3)。这给的是整座三根合成域中单个域元素的全局范数阶。

## 4. 一般有理素的分裂检验确实有两种结果

固定任意奇素数 \(p\) 与 \(n\ge2\)，令 \(K_n=\mathbf Q(\theta),\ \theta=\zeta_{p^n}\)。分别有无穷多颗 \(v_p(q-1)=n\) 的有理素通过或未通过第 1 节的检验。为构造未通过者，给全部实数 \((1-\theta^i)(1-\theta^{-i})\)，\(i\in(\mathbf Z/p^n)^\times\)，在 \(K_n\) 中开 \(p\) 次根。它们的模 \(p\) 幂类在复共轭正部，\([\theta]\ne0\) 则在负部。故该根式域与 \(K_{n+1}\) 在 \(K_n\) 上线性无交。可同时指定前者的平凡 Frobenius 和后者的一个非平凡 Frobenius。两域的合成在有理数上正规，切博塔廖夫定理给对应有理素 \(q\)。它们完全分裂于 \(K_n\) 且 \(v_p(q-1)=n\)。在 \(\mathbf F_q^\times/\mathbf F_q^{\times p}\) 用加法记号，对每个本原指数 \(i\) 有 \(2[1-\bar\theta^i]=[\bar\theta^i]\ne0\)，因为实乘积可开根而两因子之比为 \(-\bar\theta^i\)。这些 \(q\) 还满足 \(p\) 可开 \(p\) 次根，由全部实乘积相乘等于 \(p^2\) 可见。为构造通过者，可在 \(K_n\) 取 \([\theta],[1-\theta]\) 两个独立幂类（后者在 \(p\) 上赋值一）。在包含所有共轭的正规闭包上，选一 Frobenius 对第一类非平凡而在第二类为零；存在性来自对这两个独立向量的线性泛函可延拓。所得有理素仍有 \(v_p(q-1)=n\)，且至少有一个通过的本原根。此处构造的是有理素，不保证整除指定的 \(W_s\)。要由 (2) 或 (3) 取得反证，须从原点对同一域再建立独立的范数等式。

## 5. 来自两个方向的显式 Hilbert 90 元

记 \(\sigma(\alpha,\xi)=(\zeta\alpha,\xi),\ \tau(\alpha,\xi)=(\alpha,\zeta\xi)\)，\(Z=x_0/(1-\xi)\)。下式同时解出两个自同构的乘法差分
\[
 Y=\frac{Z}{\xi}\sum_{k=0}^{p-1}\left(\frac{\alpha}{c}\right)^k
        \prod_{l=1}^{k}\frac{a+b\zeta^{l-1}}{1-\xi\zeta^l},
 \quad
 \frac{\sigma Y}{Y}=u,\qquad
 \frac{\tau Y}{Y}=\frac{b\zeta^{-1}\alpha+c\xi}{\alpha Z}.           \tag{4}
\]
各分母非零。和式是 \(\alpha\) 的次数小于 \(p\) 且常数为一的多项式，所以其在 \(L\) 中非零。令该和式为 \(Y_0=\sum y_k\alpha^k\)。逐项比较 \((b\alpha+c\xi)\sigma Y_0=(c-a\alpha)Y_0\)，对 \(1\le k<p\) 恰给出 (4) 的系数递推。常数项的循环闭合用 \(\prod_{l=1}^p(a+b\zeta^{l-1})=-c^p,\ \prod_{l=1}^p(1-\xi\zeta^l)=-\alpha^p\)。再令 \(g=(b\zeta^{-1}\alpha+c\xi)/\alpha\)。有 \(\tau u/u=\sigma g/g\)，于是 \(\tau Y_0/(gY_0)\in F(\xi)\)。分子的常数系数为一，分母的常数系数为 \(b\zeta^{-1}+c\xi y_1=\zeta^{-1}\tau Z\)。所以该商恰为 \(\zeta/\tau Z\)。乘回 \(Z/\xi\) 得第二式。

特别地，定义 \(D_\gamma(w)=\prod_{i=0}^{p-1}(\gamma^iw)^i\)，\(\rho=D/(1-\eta)\)，\(S=p(p-1)/2\)。有
\[
 R=(N_\sigma Y)D_\tau(Z)\in F^\times,\quad
 T=(N_\tau Y)/D_\sigma(x_a)\in F^\times,\quad
               (R/T)^p=(\rho D)^S .                                  \tag{5}
\]
这里 \(N_\gamma\) 表示沿该阶 \(p\) 自同构的范数。确实 \(\tau N_\sigma Y/N_\sigma Y=\rho/Z^p,\ \sigma N_\tau Y/N_\tau Y=x_a^p/D\)，皆由 (4) 的两个原分式取范数所得。应用 \((\gamma-1)D_\gamma(w)=w^p/N_\gamma(w)\)（群环指数记法）得前两项固定，再比较 \(Y\) 的两种全范数即得末式。这给两个不同子域内的范数原像一个相同的底域标量，模 \(\mu_p\) 相差已知幂 \((\rho D)^{(p-1)/2}\)。两个范数分别存在这一事实并不能给出这个比较式。

同一 \(Y\) 直接给出三角形主理想的生成元 \(R_j\)，并使 \(\sigma R_j/R_j=u^{-1}\)。在 1132 个导子剩余分支上独立检验了第 2 节的惰性和分裂计算，在 301 个有限域费马点特化上逐项核验了这里的两个差分、标量比较及 \(R_j\) 的幂和全范数。[三角形主元的闭式，式 (10)–(12)](FERMAT_TRIANGULAR_DIVISOR_OF_THE_THREE_LINEAR_FORMS.md#6-三角形主元的显式公式) · [逐项有限域核算](verify_side_ratio_original_radicals.py)
