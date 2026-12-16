# 保留原相位素的艾森斯坦除法与外部素见证

固定素数 \(p\ge5\)。假设有本原非零整数解 \(a^p+b^p+c^p=0\)，在同一指数的**所有**此类解中选取
\[
       A=a^p,\quad B=b^p,\quad C=c^p,\qquad V=A^2+AB+B^2
\]
最小者。该二次型在置换和整体变号下不变。取 \(\rho^2+\rho+1=0,\ F=\mathbf Q(\rho),\ \delta=A-\rho B\)，其绝对范数为 \(V\)。第一情形涉及原相位记号时沿用已证明的 \(p\nmid V\)；第二情形重排使 \(p\mid c\)，有 \(p\nmid V\)。以下为【本稿推导】。已有整体开根下降是从 \(\delta/(1-\rho)^{v_3(V)}=\gamma^{p^k}\) 提出完整的根；本节研究从 \(\delta\) 的部分定向素因子作除法。[第一情形的整体开根下降](FERMAT_EISENSTEIN_ROOT_DESCENT_PRESERVING_BOTH_FIRST_CASE_BRANCHES.md) · [第二情形开根后的三条整数，第 1 节](SECOND_CASE_COORDINATE_MULTIPLICITIES_AND_RADICAL_CLASS_TOWERS.md)

## 1. 原方向上的精确剩余类

给定 \(\alpha\mid\delta\)，写 \(\alpha=E-\rho F_1,\ \beta=\delta/\alpha=X-\rho Y,\ Z=-X-Y,\ n=N\alpha\)。直接相乘有
\[
       nX=(E+F_1)A+F_1B,\qquad
       nY=-F_1A+EB,\qquad nZ=EC-F_1B.                               \tag{1}
\]
\(X,Y,Z\) 两两互素。若有理素同时除 \(X,Y\)，它在 \(\mathbf Z[\rho]\) 中整除 \(\beta\)，故整除 \(\delta\)，从而整除 \(A,B\)，矛盾。任一坐标为零会使 \(\beta\) 是有理整数乘六次单位根，由本原性必为单位。因此若 \(\alpha,\beta\) 都非单位，三坐标全非零且
\[
                 X^2+XY+Y^2=V/N\alpha<V .
\]
三者中必有一个不是带符号的整数 \(p\) 次幂，否则得到更小的同指数反例。这里最小值跨两种情形选取，无须预设任意除法都能保持第一或第二情形。若只在某支取最小值，只有证明所构造的全幂后继留在该支后才可使用此步。

对 \(\ell\mid V,\ \ell\ne3\)，原三坐标均为 \(\ell\) 单位。\(A/B\bmod\ell\) 为本原三次根，故 \(\ell\) 在 \(F\) 分裂。\(\delta\) 与 \(\bar\delta\) 在 \(\ell\) 上没有共同素，否则由 \(\delta-\bar\delta=-(\rho-\bar\rho)B\) 得 \(\ell\mid AB\)，与本原性矛盾。记唯一出现于 \(\delta\) 的素为 \(\mathfrak l\)。如果 \(\ell\) 仍整除 \(N\beta\)，则在 \(\mathfrak l\) 上 \(\delta,\beta\) 皆为零，\(\bar\alpha\) 为单位。由 \(\bar\delta=\bar\alpha\bar\beta\) 得
\[
             \frac XA=\frac YB=\frac ZC=\bar\alpha^{-1}
                           \quad\hbox{于 }\mathbf F_\ell^\times.       \tag{2}
\]
例如 \(\bar\delta=(\rho-\bar\rho)B\) 与 \(\bar\beta=(\rho-\bar\rho)Y\) 于此剩余域。即使 \(\mathfrak l\) 同时整除 \(\alpha,\beta\)，(2) 依然成立。因此在每颗保留的 \(\ell\ne3,p\)，三个新坐标的模 \(p\) 次幂类全等于 \(-[\bar\alpha]\)。有非零读数的充要条件正是该共轭因子在此素不能开 \(p\) 次根。最小性只给整体非幂，(2) 单独不能保证这个局部条件。

## 2. 保留全部原素并在这些素处开根

由 \(\mathbf Z[\rho]\) 的范数欧几里得性，对每颗 \(\ell\mid V,\ \ell\nmid3p\) 选择上节标记素的主生成元 \(\pi_\ell\)，写 \(w_\ell=v_\ell V\)。取整数
\[
      0\le m_\ell\le\left\lfloor\frac{w_\ell-1}{p}\right\rfloor,
      \qquad \sum_\ell m_\ell>0,\qquad
      \gamma=u\prod_\ell\pi_\ell^{m_\ell},\quad
      \alpha=\gamma^p,\quad u\in\mu_6 .
\]
每颗选中素在 \(\beta=\delta/\alpha\) 中至少还出现一次，因此 \(\alpha,\beta\) 都非单位，且 \(\operatorname{rad}(N\beta)=\operatorname{rad}(V)\)。这种选取允许同时处理零相位和非零相位；如仅希望使用某一指定相位集合，将其它 \(m_\ell\) 置零。

在每颗保留的 \(\ell\ne3,p\)，(2) 给三个单位的剩余均为 \(p\) 次幂，由 Hensel 得 \(X,Y,Z\in\mathbf Q_\ell^{\times p}\)。若 \(3\mid V\)，模三有 \(A\equiv B\ne0\)，而 \(V=(A-B)^2+3AB\) 给 \(v_3(V)=1\)。\(\gamma\) 是三单位，故 \(3\mid N\beta\)。再由本原性和 \(X^2+XY+Y^2\equiv(X-Y)^2\bmod3\)，得 \(X\equiv Y\ne0\bmod3\)，\(Z=-X-Y\) 亦为单位。所有有理三进单位在 \(p\ge5\) 时都可开 \(p\) 次根。

于是至少一个新坐标有一颗 \(V\) 外素因子，其重数不被 \(p\) 整除。证明是由最小性所得的非幂坐标，不可能全部素赋值为 \(p\) 倍，因为 \(p\) 为奇数且正负号都可开根。在此初步结论中，野素仍可能充当见证。

## 3. 使新坐标在野处同时开根

记 \(\epsilon=(\frac{-3}{p})\)，给定 \(L\ge1\)。若
\[
    \sum_{\ell\mid V,\ \ell\nmid3p}\left\lfloor\frac{w_\ell-1}{p}\right\rfloor
                            \ \ge\ \frac{(p-\epsilon)p^{L-1}}3,       \tag{3}
\]
可以选取上节的非空乘积，并调整单位 \(u\)，使 \(\gamma\equiv t\bmod p^L\mathbf Z[\rho]\)，其中 \(t\) 是有理整数且 \(p\nmid t\)。同一结论适用于仅对指定相位集合求和的 (3)。

事实上考虑有限群
\[
        G_L=(\mathbf Z[\rho]/p^L)^\times\big/
                  \big((\mathbf Z/p^L)^\times\,\mu_6\big).
\]
分裂时分子是两个同阶有理单位群的直积；惰性时其阶是 \((p^2-1)p^{2L-2}\)。除去有理标量后得阶 \((p-\epsilon)p^{L-1}\)。六个单位中恰有 \(\pm1\) 是模 \(p\) 的有理标量，因为 \(p\ne3\) 且 \(\rho-\bar\rho\) 为单位。因此 \(|G_L|=(p-\epsilon)p^{L-1}/3\)。把每颗 \(\pi_\ell\) 的类按左侧许可重数排成一列；从空积起的前缀积多于群的阶，两个相同的前缀积之间给所需非空子列。这个论证不要求群有指定的生成元。二项展开随即给
\[
                     \gamma^p\equiv t^p\bmod p^{L+1}\mathbf Z[\rho].
\]
故 \((X,Y,Z)\equiv t^{-p}(A,B,C)\bmod p^{L+1}\) 于 \(\mathbf Z_p\)。

在第一情形取 \(L=1\)。三个原坐标都是 \(p\) 次幂单位，模 \(p^2\) 的相对误差可开 \(p\) 次根，因为 \((1+p\mathbf Z_p)^p=1+p^2\mathbf Z_p\)。在第二情形写 \(h=v_p(c)\)，取 \(L=ph+1\)。即使除以赋值为 \(ph\) 的 \(C\)，相对误差仍在 \(1+p^2\mathbf Z_p\)。两种情形均得
\[
 \left.
 \begin{gathered}
       X,Y,Z\in\mathbf Q_v^{\times p}\quad(v\mid pV),\\
       \exists\,M\in\{X,Y,Z\},\quad
       \exists\,r\nmid pV\ \hbox{有理素},\quad p\nmid v_r(M).
 \end{gathered}\right\}                                               \tag{4}
\]
前一行的 \(v\) 遍历有关有理素。于是 \([M]\ne0\) 于 \(\mathbf Q^\times/\mathbf Q^{\times p}\)；在 \(K=\mathbf Q(\zeta_p)\) 上，\(K(\sqrt[p]M)/K\) 次数为 \(p\)，在每颗 \(pV\) 上素分裂，且在 \(r\) 上驯分歧。第二情形若三个数都是整 \(p\) 次幂，所得点还会保有同一 \(h\)。因此这里的最小性也可以分别在第一情形、或固定 \(h\) 的第二情形内使用。

见证素还可取在一个只使用原素支撑的区间内。对全部 \(\ell\mid V,\ell\ne3\) 使用 (3)，令 \(R=\prod_{\ell\mid V,\ \ell\ne3}\ell,\ Q=\max_{\ell\mid R}\ell,\ m=|G_L|\)。选取含因子数最多的子列，使其乘积在 \(G_L\) 为一。未选的因子少于 \(m\) 个，否则其中还有可添加的非空子列。对每颗素写 \(w_\ell=p\lfloor(w_\ell-1)/p\rfloor+t_\ell,\ 1\le t_\ell\le p\)，由此
\[
       N\beta\le3^{v_3(V)}R^p Q^{p(m-1)},\qquad
       r\le |M|\le\frac2{\sqrt3}\sqrt{N\beta}.
\]
最后一个不等式由 \(N\beta=X^2+XY+Y^2\ge3X^2/4\) 及置换对称性得到。即使某个 \(w_\ell\) 很大，这个上界只需原来出现的素数和 \(p,L\)。

## 4. 第二情形的野坐标可以逐位确定

取满足 \(L=1\) 的 \(\gamma\)，单位调整后令 \(k=v_p((\gamma-\bar\gamma)/(\rho-\bar\rho))\ge1\)。该数有限，因为非空定向素乘积不可能是有理数。写 \(\gamma^p=E-\rho F_1\)。\(E\) 为 \(p\) 单位，且
\[
                         v_p(F_1)=k+1 .
\]
这是在 \(p\) 的任一不分歧完备化中对 \(\gamma,\bar\gamma\) 使用提升指数；两者都是单位，差的赋值为 \(k\)。由 (1) 以及 \(n,B\) 都是 \(p\) 单位，只要 \(k+1\ne ph\)，便有 \(v_p(Z)=\min(k+1,ph)\)。因此：

* 若 \(k+1<ph\) 且 \(p\nmid k+1\)，野处的 \([Z]\) 确实非零。
* 若 \(k+1<ph\) 且 \(p\mid k+1\)，或 \(k+1>ph\)，则三坐标的野素赋值均为 \(p\) 倍，而 (2) 已使它们在所有 \(V\) 上素开根。跨情形的最小性遂强迫一颗 \(r\nmid pV\) 的非 \(p\) 倍赋值素。
* \(k+1=ph\) 时两项同阶，精确值由 (1) 的差决定。要同时得到野处分裂，可直接使用第 3 节的 \(k\ge ph+1\)。

当 \(3\nmid abc\) 而只取 \(\alpha=1-\rho\) 时，(1) 还给出三个原坐标差除以三的排列（差一个整体符号）。因此只要剩余范数 \(V/3>1\)，最小性便排除这三数同时为整 \(p\) 次幂。一颗或多颗原定向素的 \(p\) 次幂除法则保留所有 \(V\) 上素，在 (4) 的精度下，非幂见证必然来自这些原素之外。
