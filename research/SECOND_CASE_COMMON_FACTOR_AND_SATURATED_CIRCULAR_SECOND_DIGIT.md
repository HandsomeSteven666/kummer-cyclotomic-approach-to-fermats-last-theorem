# 第二情形唯一低重数素的第二位、公因子及饱和圆分单位

设 \(K=\mathbf Q(\zeta_p), F=\mathbf Q(\rho), E=FK\)，其中 \(\rho^2+\rho+1=0\)。取本原非零第二情形整数费马点，例外坐标的 \(p\) 赋值为三。记 \(s=a+b+c,\ g=\gcd(s,ab+bc+ca)>0\)。沿用三循环、普通类秩六、各奇权杯积为零的 A、D 两型，\(r_j=\dim(\mathrm{Cl}(K)/p)^{\omega^j}\)，奇支撑为 \(d,-d\)，\(r_{-d}=1,\ p\equiv d\equiv1\bmod3\)，\(t\in[2,p-3]\) 为 \(1+d\bmod(p-1)\) 的偶代表。两型均有 \(\mathrm{Cl}(K)\{p\}^{\omega^{-d}}\) 循环且阶至少 \(p^2\)，记对应的次数 \(p^2\) 普通类域为 \(H_2\)，其次数 \(p\) 子域为 \(H_1\)。[谱与阶数界，第 1、3 节](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

设三条互素轴 \((b^2+bc+c^2)/g\) 及其轮换中，只有第一轴的一颗有理素 \(q\) 的重数 \(n\) 素于 \(p\)。取 \(F\) 中的公因子 \(\gamma\)，\(N\gamma=g\)，使另外两条有向轴约去公因子后为 \(x^p,y^p\)。记 \(D_1=(x^p+y^p)/(x+y),\ A=Nx,\ C=Ny\)。在所取谱，先前的权一射线判据已证 \(q\mid ND_1\)，且 \(x+y\in F^{\times p}\)。对每颗 \(\ell\mid ND_1\)，记 \(n_\ell=v_\ell(ND_1)\)，分别用 \(b/c=\rho\bmod\ell,\ \xi=\zeta_p\bmod\ell=-x/y\) 选定 \(F\) 和 \(E\) 的一次素。以 \(\mathfrak l_\ell\) 记其下的 \(K\) 素，\(\psi_\ell(z)=\log_\xi(z^{(\ell-1)/p})\)。还存在唯一 \(j_\ell\in\mathbf F_p^\times\) 使 \(a/c=\rho^2\eta,\ \eta=\xi^{j_\ell}\)。这些轴素满足 \(\ell=1\bmod p^2,\ \psi_\ell(p)=0\)，并且在全部 \(1+\rho\xi^v\) 上的 \(p\) 次幂剩余读数为零。[真实标记与权一非零位](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md) · [非零方向的完整判据，第 5–7 节](FERMAT_RESIDUAL_IDEALS_AND_ORIGINAL_LINEAR_CHARACTERS.md)

记 \(\theta:\mathrm{Cl}(K)\to\mathbf Z/p^2\) 为 \(H_2\) 对应的加法特征。此前对 \(N_{E/K}((x+\zeta_p y)/(\alpha+\zeta_p))\) 的主理想应用互反，得
\[
 n\,\theta(\mathfrak l_q)/p
   =-\sum_{\substack{\ell\mid ND_1\\v_p(n_\ell)=1}}
             (n_\ell/p)\bar\theta(\mathfrak l_\ell)\quad\bmod p.       \tag{1}
\]
这里 \(\alpha\in\mu_3\) 为 \(x/y\) 在 \(p\) 处的射影 Teichmüller 部分，\(\bar\theta=\theta\bmod p\)；原 \(q\) 在整个普通初等 Hilbert \(p\) 类域分裂。下文在 A 型消去右边的未知类群字符，在 D 型给出逐特征的判定及二层剩余公式。[理想分解与二阶读数，第 1 节](SECOND_CASE_SINGLE_PRIME_FROBENIUS_IN_THE_UNRAMIFIED_GENUS_FIELD.md)

## 1. A 型的二阶非零要求公因子中也出现低重数素【本稿推导】

对 \(v\in\mathbf F_p^\times\) 写 \(F_\ell(v)=\psi_\ell(1-\xi^v)\)。在 A 型存在 \(a_\ell\in\mathbf F_p\) 使
\[
 F_\ell(v)=a_\ell v^t,\qquad
 \psi_\ell(x)=\psi_\ell(y)=-a_\ell,\qquad
 \psi_\ell(s)=\psi_\ell(\gamma)=a_\ell j_\ell^t,\qquad
 2\psi_\ell(\bar\gamma)=(3^t-1)a_\ell j_\ell^t .                     \tag{2}
\]
D 型同样满足 (2)，且每颗 \(\ell\mid ND_1\) 都有 \(a_\ell=0\)。涉及 \(x,y\) 时按导言选定 \(F\) 素。涉及两个共轭 \(\gamma,\bar\gamma\) 同时为零的结论则适用于两个取向。

首先，\(\xi\) 与 \(-1\) 均是 \(p\) 次剩余，故 \(F_\ell(-v)=F_\ell(v)\)。常数系数由 \(\sum_{v\ne0}F_\ell(v)=\psi_\ell(p)=0\) 消去。对正偶权 \(k\)，其系数是 \(e_k[1-\zeta_p]\) 的剩余符号。若 \(k\) 正则，第二情形的中央边在此权恰为该圆分单位（或在实范数的归一化下乘二）；整条中央边的原符号函数在非零相位是常数，故系数为零。若 \(r_k>0\)，逐特征 Gras 指标使该圆分单位在秩一真单位格中是全局 \(p\) 次幂。两型的不规则指标只有 \(1-d,1+d\bmod(p-1)\)，且 \(r_{1-d}>0\)；D 型还有 \(r_t>0\)。这给出首式。A 型 \(r_t=0\)，非零圆分单位 \(e_t[1-\zeta_p]\) 正好张成 \(H_1\) 的 Kummer 根式线，故可统一定标 \(\bar\theta(\mathfrak l_\ell)=a_\ell\)。[正则权的原坐标系数](FERMAT_REGULAR_UNIT_COEFFICIENTS_ON_INTEGER_EDGES.md) · [原边的相位函数](FERMAT_BERNOULLI_IDENTITY_AT_TWO_CENTRES.md) · [圆分单位、类群与 \(H_1\)](SECOND_CASE_SINGLE_PRIME_FROBENIUS_IN_THE_UNRAMIFIED_GENUS_FIELD.md)

\(x+y=y(1-\xi)\) 是 \(p\) 次幂，所以 \(\psi_\ell(y)=-a_\ell\)，而 \(-x/y=\xi\)。原整数两坐标和仅差一个可能的 \(p\) 因子即为 \(p\) 次幂，因此 \(b+c=c(1+\rho)\) 及 \(\psi_\ell(p)=0\) 给出 \(\psi_\ell(c)=0\)。\(s=c\rho^2(\eta-1)\) 给 \(\psi_\ell(s)=F_\ell(j_\ell)\)。再取 \(\epsilon\in\mu_3,\ \epsilon^p=\rho^2\)。两幂行的实际恒等式 \((\epsilon x)^p-y^p=(s/g)\bar\gamma=s/\gamma\) 在该处约化为 \(-(\rho^2+1)y^p=\rho y^p\)，故 \(\psi_\ell(\gamma)=\psi_\ell(s)\)。

最后使用 \((A/C)^p=(\eta-\rho^2)/(\eta-\rho)\) 及 \(A^p-C^p=(s/g)(c-b)\)。前式使 \(\psi_\ell(\eta-\rho^2)=\psi_\ell(\eta-\rho)\)。将这两个数相乘得到 \(\eta^2+\eta+1=(1-\eta^3)/(1-\eta)\)，其读数为 \((3^t-1)a_\ell j_\ell^t\)。又 \(A^p-C^p=C^p(\rho-\rho^2)/(\eta-\rho)\)，而 \(c-b=c(1-\rho)\)。两式取符号后，分子中的 \(\psi_\ell(1-\rho)\) 恰好消去，得到 \(\psi_\ell(s/g)=-\psi_\ell(\eta-\rho)\)。由 \(s/g=(s/\gamma)/\bar\gamma\)，得 (2) 的末式。

**直接推论。** 在 A 型，式 (1) 的每项可用 \(-\psi_\ell(y)\) 或 \(j_\ell^{-t}\psi_\ell(s)\) 代替 \(\bar\theta(\mathfrak l_\ell)\)。若 \(s\) 为有理 \(p\) 次幂，或 \(g\) 为整数 \(p\) 次幂，则 \(q\) 在 \(H_2/K\) 完全分裂，包含 \(g=1\)。后一项因为 \(\gamma\) 在三外只取每个有理素的一侧，三处赋值至多一；\(g\) 为 \(p\) 次幂便使 \(\gamma\) 为全局 \(p\) 次幂。上述结论允许 \(2^t=1\) 或 \(3^t=1\bmod p\)。

更一般，若 \(H_2\) 的二阶读数非零，必有实际 \(\ell\mid ND_1\) 重数恰被 \(p\) 整除一次，且 \(a_\ell\ne0\)。若 \(3^d\ne1\bmod p\)，式 (2) 给 \(\psi_\ell(\gamma/\bar\gamma)\ne0\)。由于 \(F\) 类数一、单位阶六，\(\gamma/\bar\gamma\) 的除子必有一项重数素于 \(p\)。唯一三上素在共轭比里消去，故另有**三外有理素 \(u\mid g,\ p\nmid v_u(g)\)**；它属于公共相位，与 \(q,\ell\) 均不同。更确切地，在 \(g\) 的三外各分裂素取 \(\pi_u\mid\gamma,\ N\pi_u=u\)，至少一颗这样的 \(u\) 满足 \(\psi_\ell(\pi_u/\bar\pi_u)\ne0\)。若 \(g\) 的三外重数全是 \(p\) 倍，唯一仍允许 \(q\) 二阶非零的情形必须同时有
\[
                  3\mid g,\quad 3^d=1,\quad 2^{\,1+d}=1\bmod p .
\]
这里 \(3^d=1\) 给 \(3^t=3\ne1\)，而此前普通单位分布要求 \(2^t=1\) 或 \(3^t=1\)。这还使模 \(p\) 的 \(2,3\) 的乘法阶互素，两者均为三次剩余，因为这两阶分别整除 \(d+1,d\)，且 \(3\nmid d(d+1)\)。

在 D 型，每颗所述标记素都使 \(x,y,s,g,\gamma,\bar\gamma\) 及全部普通圆分 \(p\)-单位可开 \(p\) 次根，后一项含 \(\zeta_p,p,1-\zeta_p^v\)。故即使 (1) 中有普通首层不分裂的 \(\ell\)，这些一次剩余测试仍全部为零。下面确定何时能改用圆分单位的下一位。

## 2. D 型的真单位何时生成首层，及可计算的二阶读数【本稿推导，使用经典指标公式】

记 \(\lambda=\zeta_p-1,\ \Delta=\mathrm{Gal}(K/\mathbf Q)\)，并置
\[
 b=v_p\bigl(|\mathrm{Cl}(K^+)\{p\}^{\omega^t}|\bigr),\qquad
 e=v_p\bigl(L_p(1,\omega^t)\bigr).
\]
则 \(e\ge b\) 且 \(e\ge2\)。当 \(e>b\) 时，\(H_1\) 的根式线由该权的一个**饱和真单位**生成，即通常的圆分单位权投影在真单位格中除以 \(p^b\) 后取模 \(p\)。特别地，当 D 型的实分量取最小允许阶 \(p\) 时始终如此。当 \(e=b\) 时，\(b\ge2\) 且真单位不生成 \(H_1\)；此时镜像实分量也有一个循环 \(p^2\) 普通类域。

证明取整幂等元 \(e_t=(p-1)^{-1}\sum_{a\in\mathbf F_p^\times}\omega^{-t}(a)\sigma_a\)，在 \(p\) 完备幂类格以加法记 \(C_t=e_t[1-\zeta_p]\)。因 \(\sum\omega^{-t}(a)=0\)，可用各 \((1-\zeta_p^a)/(1-\zeta_p)\) 代表。Gras 定理表明 \(C_t\) 张成的子格在同权真单位格的指数为 \(p^b\)。写 \(C_t=p^b u_t\)，则 \(u_t\) 是该秩一格的生成元。

Leopoldt 对导子 \(p\) 的偶本原特征的显式公式给
\[
 \log_p(C_t)=-(p-1)^{-1}\tau(\omega^{-t})L_p(1,\omega^t),
 \qquad \tau(\omega^{-t})=\sum_a\omega^{-t}(a)\zeta_p^a .
\]
这里用偶特征的 \(\tau(\omega^t)\tau(\omega^{-t})=p\)；取 \(\log_p(p)=0\)。Gauss 和有精确 \(\lambda\) 赋值 \(t\)：展开 \((1+\lambda)^a\)，小于 \(t\) 次的系数均为零模 \(p\)，而 \(t\) 次系数是 \(-1/t!\bmod p\)。在非平凡偶权 \(2\le t\le p-3\)，局部耗尽全部 \(p\) 次开根信息的单位格位于 \(1+\lambda^2\mathcal O_{K_\lambda}\)，\(p\) 进对数同构到对应加法格。该权秩一，非零局部格元的最低可能赋值为 \(t\)，由惯性对逐次商乘以 \(\omega^j\) 得到，Gauss 和恰达到此赋值。故 \(C_t\) 的当地指数为 \(p^e\)，除以整体指数 \(p^b\) 后，\(u_t\) 可在野素开 \(p\) 次根恰当 \(e>b\)。两个格的包含还给 \(e\ge b\)。若它当地可开根，其外部赋值为零，根式处处不分歧；\(r_{-d}=1\) 遂识别出 \(H_1\)。反之这一维真单位若不在当地核，\(H_1\) 的虚单位根式必须给 \(\mathrm{Cl}(K)[p]^{\omega^t}\) 非零类。[Leopoldt 显式公式及证明](https://www.jstage.jst.go.jp/article/kyushumfs/28/1/28_1_59/_pdf#page=1) · [Washington，非正则圆分域单位与野处格](https://doi.org/10.1215/ijm/1256047937) · [Greither，逐字符的 Gras 定理](https://aif.centre-mersenne.org/articles/10.5802/aif.1299/)

两型中 \(-d\) 奇权的杯积为零、底层秩一。其岩泽特征多项式每个因子至少二重，前稿的插值论证给 \(v_p(B_k/k)\ge2\) 对全部 \(k\ge2,\ k\equiv t\bmod(p-1)\) 成立。取 \(k\) 同时趋于 \(0\) 于 \(\mathbf Z_p\)，由 \(L_p(1-k,\omega^t)=-(1-p^{k-1})B_k/k\) 的连续性得到 \(e\ge2\)。[重复因子的 Bernoulli 整除与权约定](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md) · [A、D 的实际谱前提](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

**最小 D 型的有限域公式。** 设 \(b=1\)。取整数 \(c_a\equiv(p-1)^{-1}\omega^{-t}(a)\bmod p^2\)，置
\[
 \mathcal C_{t,2}=\prod_{a=1}^{p-1}
        \left(\frac{1-\zeta_p^a}{1-\zeta_p}\right)^{c_a}.
\]
它在整体单位模 \(p^2\) 次幂的商中恰等于 \(u^p\)，其中 \(u\) 代表 \(u_t\bmod p\)。因此对每颗 \(\ell\mid ND_1\)，因 \(p^2\mid\ell-1\)，可统一定标为
\[
       \bar\theta(\mathfrak l_\ell)=
       \log_{\xi}\left(\mathcal C_{t,2}^{\,(\ell-1)/p^2}
                              \bmod\mathfrak l_\ell\right).              \tag{3}
\]
括号中属于 \(\mu_p\)，指数与方向都用同一 \(\mathfrak l_\ell\)。不同整数提升相差全局 \(p^2\) 次幂，不改变 (3)。将 (3) 代入 (1) 给 \(q\) 的完整第二位，不需选择未知理想类代表。若该位非零，至少一颗精确 \(p\) 倍重数的实际 \(\ell\) 同时满足：所有上述一次圆分单位读数为零，\(\mathcal C_{t,2}\) 在该处是 \(p\) 次剩余，却不能开 \(p^2\) 次根。若 \(e>b>1\)，同一论证以 \(p^{b+1}\) 替换 \(p^2\)；直接用幂剩余公式还需 \(\ell\equiv1\bmod p^{b+1}\)，以 \(u_t\) 的真实单位代表计算则无此额外同余。

## 3. 精确 \(p\) 倍重数阻止从原标记根式保留更高的无惯性层【本稿推导】

令 \(m=(x+\zeta_p y)/(\alpha+\zeta_p)\)，用 \(\sigma\in\mathrm{Gal}(E/\mathbf Q)\) 标记其全部共轭。对 \(r\ge1\) 取 \(E_r=E(\mu_{p^r})\)。若 \(\ell_0\ne q\) 是 \(ND_1\) 的素因子，记 \(c=v_p(n_{\ell_0})\)。对 \(E_r\) 的任意有限扩张 \(J\)，只要它在所有 \(\ell_0\) 上素均不分歧，则
\[
 \begin{split}
  L &= J((\sigma m)^{1/p^r}:\sigma),\\
  L^{\,\langle I_v\,:\,v\mid\ell_0\rangle}
      &= J((\sigma m)^{1/p^{\min(r,c)}}:\sigma).                       \tag{4}
 \end{split}
\]
惯性群取于 \(L/J\)，另一侧的 \(\ell_0\) 剩余次数可任意。每个有理共轭在该素的不同 \(E\) 上素取足 \(n_{\ell_0}\) 阶，其余共轭在同处为单位。因 \(J/E\) 在 \(\ell_0\) 不分歧，这个对角赋值矩阵保留。若根式 \(\prod_\sigma(\sigma m)^{a_\sigma}\) 的 \(p^r\) 次根所给子扩张在每个 \(\ell_0\) 上素不分歧，则 \(p^r\mid n_{\ell_0}a_\sigma\) 对每个 \(\sigma\) 都成立；反向，赋值满足整除即可约去当地 \(p^r\) 次幂，单位的开根在剩余特征异于 \(p\) 时不分歧。Kummer 对偶说明全部此类子扩张的合成就是左侧。所得阶数条件与在 \(J\) 中可能已有的幂类关系相容，证明 (4)。

因此只要任一普通二阶特征在 \(q\) 上有非零第二位，(1) 给一颗 \(c=1\) 的 \(\ell_0\)。在该颗素的所有上素要求不分歧，便把任意 \(r\) 的共轭根式域一次压回 \(r=1\) 的层，先作任意普通不分歧基变也如此。相反，若每颗 \(\ell\ne q\) 的原重数都被 \(p^2\) 整除，在 \((m)\) 或 \(N_{E/K}(m)\) 的主理想分解直接模 \(p^2\) 即得 \(q\) 在 \(E\) 和 \(K\) 的**全部**普通指数 \(p^2\) 阿贝尔类域完全分裂。若要对任意 A、D 单例都得同一结论，还需控制 (1) 所有定位的精确 \(p\) 倍素的剩余和；(2)、(3) 给出可由原坐标与模素乘幂核对的两个情形。

## 4. 标记素的生成元是两幂轴同时开根所得域的全局元素范数【本稿推导】

在 \(q\) 的标记 \(F\) 素取生成元 \(\pi_q\)，\(N\pi_q=q\)。则
\[
      \pi_q\in N_{F(\sqrt[p]x,\sqrt[p]y)/F}
                  \big(F(\sqrt[p]x,\sqrt[p]y)^\times\big).
                                                                    \tag{5}
\]
这使用两条**实际费马幂轴的根** \(x,y\)。只需此前单例的 \(q\mid ND_1\) 及相应逐素、野素分裂输入。任取 \(\pi_q\) 的同伴均给同一结论，因为六次单位根是 \(p^2\) 次幂。

令 \(L=E(\sqrt[p]x,\sqrt[p]y)\)。两轴重数类型为 \((0,1,1)\)，从 \(p\) 次幂轴取一次根后，\(x,y\) 的互不相交支撑中各有一颗素的赋值素于 \(p\)，故 \(G=\mathrm{Gal}(L/E)\simeq C_p^2\)。在 \(q\) 的标记 \(F\) 素，前稿已证 \(x,y\) 均为 \(p\) 次剩余，故其上全部 \(E\) 素均在 \(L\) 分裂。在 \(q\) 的另一 \(F\) 素，\(\pi_q\) 为单位、\(L/E\) 不分歧，故仍为局部范数。在野素处，\(x,y\) 都是当地 \(p\) 次幂。若 \(\mathfrak v\mid x\)，则 \(x+y\) 为整体 \(p\) 次幂给 \(y\) 在该处可开根，而 \(D_1\bmod\mathfrak v=y^{p-1}\) 亦可开根；在 \(\mathfrak v\mid y\) 同理。因 \(F\) 类数一、\(D_1=\pi_q^n w^p\) 对某个 \(w\in F^\times\) 成立，且 \(p\nmid n\)，所有这些地方的 \(\pi_q\) 都是当地 \(p\) 次幂；当地阿贝尔扩张的指数至多 \(p\)，故为局部范数。在其余地方 \(L/E\) 不分歧，\(\pi_q\) 为单位。于是 \(\pi_q\) 处处为局部范数。[两幂轴的精确原重数、野处及标记处开根](SECOND_CASE_SINGLE_MARKED_PRIME_RECIPROCITY_AND_NORM_DIFFERENCE.md)

Tate 的范数障碍定理使局部范数模全局元素范数的群成为 \(H_2(G,\mathbf Z)=\bigwedge^2 G\) 的自然商。因 \(x,y\in F\)，\(\Delta=\mathrm{Gal}(E/F)\) 在 \(G\) 上以 \(\omega\) 作用，在障碍群上遂以 \(\omega^2\) 作用。另一方面 \(\pi_q\in F\) 的障碍类由 \(\Delta\) 固定。\(p>3\) 保证 \(\omega^2\ne1\)，故障碍为零，\(\pi_q=N_{L/E}(z)\)。记 \(F'=F(\sqrt[p]x,\sqrt[p]y)\)，\([F':F]=p^2\)，因合成 \(E\) 后次数为 \(p^2\)，且逐次开根给出同一上界。范数传递给 \(\pi_q^{p-1}=N_{F'/F}(N_{L/F'}z)\)，另有 \(\pi_q^{p^2}=N_{F'/F}\pi_q\)。两指数互素即得 (5)。以上给元素范数，所取原像可以是分式。[Tate 范数障碍，Macedo–Newton](https://doi.org/10.1017/S0305004121000268) · [同调自然性及降至非正规子域的既有论证，第 8 节](FERMAT_SIX_REFLECTED_CENTRES_AND_THE_FULL_EISENSTEIN_UNIT_RANGE.md)

**保留 \(-d\) 标记的全局元素范数。** 令 \(H_{\rm el}/K\) 为整个普通初等 Hilbert \(p\) 类域，\(P=LH_{\rm el}\)。取整数 \(b_a\equiv a^d/(p-1)\bmod p\)。则
\[
       m_{-d}=\prod_{a\in\mathbf F_p^\times}(\sigma_a m)^{b_a}
                          \in N_{P/E}(P^\times),\qquad
       N_{E/K}m_{-d}\in N_{H_{\rm el}/K}(H_{\rm el}^{\times}).         \tag{6}
\]
在 \(q\) 的标记 \(F\) 素上方，各相应 \(E\) 素的赋值为 \(n b_a\)（按共轭重新排列），均非 \(p\) 倍。故此处在循环权中保留了原标记的素，而有理范数会将该非平凡权消去。

先证 \(m\) 在 \(P/E\) 处处为局部范数。\(p\) 上素在 \(L/E\) 分裂，且 \(K\) 的野素主，故在 \(EH_{\rm el}/E\) 也分裂。\(\mathfrak L_q\) 在整个 \(P/E\) 分裂。在 \(x\) 的支撑处，\(m\bmod\mathfrak v=\zeta_p y/(\alpha+\zeta_p)\)；在 \(y\) 的支撑处，则为 \(x/(\alpha+\zeta_p)\)。分子在相应处可开根，由 \(x+y\in F^{\times p}\) 及 \(\ell=1\bmod p^2\) 得到；分母可开根，因为两条轴上的非零原相位在 A、D 型都给 \(1+\rho^{\pm1}\xi^v\) 全部为 \(p\) 次剩余。因此 \(m\) 在这些地方局部为 \(p\) 次幂。其余各处扩张不分歧，且 \(m\) 的赋值均是 \(p\) 倍，所以仍为范数。由 \(P/F\) 正规，各 \(\sigma_a m\) 都有同一性质。

\(\mathrm{Gal}(P/E)\) 为初等阿贝尔群，其 \(\Delta\) 权来自两条 \(\omega\) 线与 \(\mathrm{Cl}(K)/p\) 的谱。其外平方没有权 \(-d\)：一个奇权只能由一奇一偶相加产生。可用奇权为 \(1,d,-d\)，均非零模三；实权 \(1+d\)（仅 D 型）已与 \(-d\) 同为二模三，因而不能用于该和。余下实权 \(1-d\) 为零模三，唯一可配的是 \(-d\) 自身，而 \(1-2d=-d\bmod(p-1)\) 将给 \(d=1\bmod(p-1)\)，与普通权一类群为零冲突。Tate 障碍为该外平方的商，故对 \(m\) 的障碍类取 \(e_{-d}\) 后得到零。取整提升就是 (6) 的第一式，第二式由范数传递。对于二阶非零的分支，这证明了实际带标记元素已经是**整个普通初等类域**的元素范数。是否继续成为 \(H_2\) 的范数，仍须在原 \(q\) 以及 (1) 的精确 \(p\) 倍重数素处检验。

[局部标记、共轭范数恒等式与幂系数复算](verify_second_case_common_factor_and_marked_residues.py)。复算覆盖 184 组实际有限域标记范数等式、2040 组有限域特征行及 15 个模 \(p^2\) 精度下可开一次根的剩余样本，同时逐项核对了整幂等元的特征及 Gauss 和的最低次系数；未假定存在整数反例。
