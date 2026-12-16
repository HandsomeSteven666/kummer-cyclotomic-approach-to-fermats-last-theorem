# 权负一的分歧行与全部非零相位素上的分裂

设 \(p\ge59\)，\(a_1^p+a_2^p+a_3^p=0\) 为假想本原第一情形点，\(V=a_1^{2p}+a_1^p a_2^p+a_2^{2p}\)。假设每颗非零相位素 \(\ell\mid V\) 的重数 \(v_\ell(V)\) 都被 \(p\) 整除。则在每一颗这样的 \(\ell\) 上，
\[
                 V,\ 3 \ \in\ \mathbf Q_\ell^{\times p}.                \tag{1}
\]
第 6 节证明 (1) 同样适用于相同重数假设下的第二情形，并按 \(3,p\) 整除坐标的位置给出底数三的高位同余。第一情形的满剩余次数秩一端点满足此假设。在该端点写 \(V=3^u q^e w^p,\ p\nmid e\)，则 \(q\in\mathbf Q_\ell^{\times p}\) 也在全部这些 \(\ell\) 上成立。下文关于 \(V\) 的证明只用三个真恒等式 \(V=(a_i^2)^p-(a_j a_k)^p\) 及普通圆分类群的权负一消失。关于 3 再用先前独立算得的 \(V/3\) 分裂。[三条边的最高偶权及 \(V/3\) 判据，§4](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

## 1. 由分歧素完整确定的顶层幂类【本稿推导】

设 \(p\ge5\)，\(N>0\) 非有理 \(p\) 次幂，\(K=\mathbf Q(\zeta_p)\)，\(r^p=N\) 取实根，\(M=K(r)\)，\(\sigma r=\zeta_p r\)，\(T=\sigma-1\)，\(\Delta=\operatorname{Gal}(M/\mathbf Q(r))\)，其模 \(p\) 圆分字符记作 \(\omega\)。设有一组等式
\[
    N=A_i^p-B_i^p,\qquad
    A_i,B_i\in\mathbf Z\setminus\{0\},\quad (A_i,B_i)=1 .
\]
本节允许 \(B_i\) 为负。置 \(f_i=A_i-r\)，\(N_{M/K}f_i=B_i^p\)。在 \(M^\times/M^{\times p}\) 用群环的加法记号，定义顶层幂类 \(\tau_i=-T^{p-2}[f_i]\)。对 \(\ell\ne p,\ \ell\mid N\)，每个 \(A_i,B_i\) 都是 \(\ell\)-单位，且 \(A_i/B_i\bmod\ell\) 属于 \(\mu_p\)。在 \(\mathfrak l\mid\ell\) 的 \(K\) 剩余域用 \(\bar\zeta_p\) 定标，记
\[
          m_{\mathfrak l,i}=\log_{\bar\zeta_p}(\overline{A_i/B_i}).
\]
若 \(\ell\not\equiv1\bmod p\)，整行自动为零。换一个上素只将行乘同一个非零标量。

**定理。** 下列三种矩阵或映射在列指标空间 \(\mathbf F_p^{\#\{i\}}\) 上的核相同。

1. 以系数线性组合顶层幂类 \(\tau_i\)。
2. 对所有 \(\ell\ne p\) 且 \(p\nmid v_\ell N\) 取行 \(m_{\mathfrak l,i}\)。
3. 对所有 \(\ell\ne p,\ \ell\mid N\) 且 \(M/K\) 在 \(\mathfrak l\) 不完全分裂者取同一行。

第一步是逐素确定底域代表。各 \(f_i\) 的非野素赋值均为 \(p\) 的倍数。在 \(\ell\mid B_i,\ \ell\ne p\) 因 \(\ell\nmid A_iN\)，不同共轭 \(A_i-\zeta_p^j r\) 在任一上素至多一项有正赋值，乘积 \(B_i^p\) 给该项的赋值为 \(p\) 倍。在不整除 \(B_i\) 的素上，诸项都是整数且乘积为单位，故均为单位。若 \(p\nmid B_i\)，这也证明整个主理想为整理想的 \(p\) 次幂。若 \(p\mid B_i\)，野素留待下面对底域唯一野素的字符投影。

置 \(D_i=\prod_{j=0}^{p-1}(\sigma^j f_i)^j\)。在模 \(p\) 群环中 \(\sum j\sigma^j=-T^{p-2}\) 模范数算子，后者杀 \([f_i]\)，故 \([D_i]=\tau_i\)。且
\[
       \sigma D_i/D_i=(f_i/B_i)^p,\qquad
       \sigma Y_i/Y_i=f_i/B_i,\qquad d_i=D_i/Y_i^p\in K^\times ,      \tag{2}
\]
其中 \(Y_i\in M^\times\) 由 Hilbert 90 取得。设 \(e_\ell=v_\ell N\) 非 \(p\) 倍且 \(\ell\ne p\)，则 \(M/K\) 在该处驯全分歧。以 \(v_M\) 为上层整数归一赋值，\(v_M(r)=e_\ell\)，而 \(v_M(D_i)=0\)。对当地均匀元 \(\varpi\)，\(\overline{\sigma\varpi/\varpi}=\bar\zeta_p^{1/e_\ell}\)：写 \(r\) 为 \(\varpi^{e_\ell}\) 乘单位，惯性在剩余单位上平凡。对 \(Y_i\) 同算 (2)，得到
\[
      v_{\mathfrak l}(d_i)=-v_M(Y_i)
                  \equiv-e_\ell m_{\mathfrak l,i}\pmod p .             \tag{3}
\]
在其余非野素，\(M/K\) 不分歧，因为 \(v_\ell N\) 被 \(p\) 整除且剩余特征异于 \(p\)。由 \(D_i\) 在这些素的上方赋值均被 \(p\) 整除知 \(v_{\mathfrak l}(d_i)\in p\mathbf Z\)。

投影 \(d_i\) 到底域幂类的 \(\omega^{-1}\) 分量。它升入 \(M\) 后仍代表 \(\tau_i\)，因 \(\Delta\) 固定 \(f_i\)，且 \(\delta T\delta^{-1}\equiv\omega(\delta)T\bmod T^2,\ T^{p-1}[f_i]=0\)。底域到 \(M\) 的幂类核仅为 \(\langle[N]\rangle\)，这是平凡权，故该权上的提升为单射。在 \(K\) 唯一野素的除子模上，\(\Delta\) 作用平凡，投影消掉任何野赋值。式 (3) 的驯除子已经具有权 \(\omega^{-1}\)：若 \(\delta\zeta_p=\zeta_p^h\)，则 \(m_{\delta\mathfrak l,i}=h m_{\mathfrak l,i}\)，这是把分量按素理想置换后取得字符 \(h^{-1}\)。

最后，\(K\) 的 \(\omega^{-1}\) 权伪单位模 \(p\) 次幂为零。由伪单位与 \(\mathrm{Cl}(K)[p]\) 的根理想正合列，只须核对普通单位和普通类群。CM 单位在奇权只可能来自 \(p\) 次单位根，其权为 \(\omega\)。Herbrand 定理的必要方向取 \(k=2\)，\(\mathrm{Cl}(K)\{p\}^{\omega^{1-2}}\ne0\) 将要求 \(p\mid\operatorname{num}(B_2)\)，而 \(B_2=1/6\)。因此该权上，一个底域幂类为零恰当其全部赋值模 \(p\) 为零。结合 (3) 得第一、二项的核相等。[Ribet，A modular construction of unramified \(p\)-extensions of \(\mathbf Q(\mu_p)\)，引言中的 Herbrand 必要方向](https://doi.org/10.1007/BF01403065)

## 2. 不分裂但未分歧的素只能重复已有的行【本稿推导】

第二项取用的素均在第三项中。反过来，对第一项核的任一整数系数代表 \(c_i\)，令 \(f=\prod_i f_i^{c_i},\ B=\prod_i B_i^{c_i},\ A=\prod_i A_i^{c_i},\ D=\prod_j(\sigma^j f)^j\)。按核的定义有 \(D=y^p\) 于 \(M\)。式 (2) 给
\[
                        \sigma y/y=\zeta_p^t f/B .
\]
实共轭 \(J\) 固定 \(f,B\) 并反转 \(\sigma\)。而 \(D\,JD=(B^p/f)^p\)，所以 \(y\,Jy=B^p/f\)，这里两边均实且 \(p\) 奇。以此式计算 \(\sigma^{-1}Jy/Jy\) 得 \(\zeta_p^t f/B\)，直接对前式作实共轭得 \(\zeta_p^{-t} f/B\)。故 \(t=0\)。

若 \(\ell\ne p,\ \ell\mid N\) 在 \(M/K\) 不分裂，则在选定的 \(K\) 上素上只有一颗 \(M\) 素，\(\sigma\) 保持此素。所有 \(\sigma^j f\) 都是单位且约化为同一 \(\bar A\)，从而
\[
       \bar y^p=\bar A^{p(p-1)/2},\qquad
       \bar y\in \bar A^{(p-1)/2}\mu_p\ \subset k_{\mathfrak l}.
\]
此结论也覆盖 \(M/K\) 在该处不分歧、剩余次数为 \(p\) 的情形。因为 \(\bar y\) 已在底剩余域，约化 \(\sigma y/y=f/B\) 后左边为一。故 \(\bar A/\bar B=1\)，即第三项的所有行消去 \((c_i)\)。至此三核相等。[实共轭消去根单位的先前单素论证](FERMAT_UNRAMIFIED_CLASSES_FROM_THE_ROOTS_OF_V.md) · [不分歧惰性处约化到底剩余域的论证](FERMAT_COMMON_AND_EXTERNAL_PRIMES_OF_THE_SIX_ROOTS.md#5-从六条差幂恒等式在固定数域构造不分歧根式)

惰性行本身可以非零。例如 \(p=5,\ A=431,\ B=204\) 时有 \(A^5-B^5=11^5\cdot227\cdot397151\)，三个底数均为素数。在 11 处 \(A/B=4\bmod 11\)，单位余因子为 \(5\bmod 11\)，其平方为三，所以该处不分歧惰性且行非零。全分歧素 \(397151\equiv1\bmod5\) 同样给非零行，因为 \(A-B=227\) 不被它整除。若另取 \((A',B')=(-B,-A)\) 作第二列，两行都在该列取相反数，故仍只有一维。

## 3. 费马点上三个轴比的同时分裂【本稿推导】

应用于 \(N=V,\ A_i=a_i^2,\ B_i=a_j a_k\)，本原性给 \((A_i,B_i)=1\)，第一情形给 \(p\nmid B_i\)。假如 \(V\) 本是有理 \(p\) 次幂，(1) 中第一项立刻成立；以下设其非幂。对 \(\ell\mid V,\ \ell>3\)，三个 \(a_i\) 在当地为单位，且 \(\{a_i^p\}\) 模 \(\ell\) 是同一标量乘三个互异三次单位根。写 \(\bar a_i=c\epsilon_i\zeta_p^{h_i}\)，其中 \(h_i\) 同时加常数不改相位，\(\epsilon_i\) 遍历 \(\mu_3\)。于是
\[
          \overline{A_i/B_i}
                  =\bar\zeta_p^{\,2h_i-h_j-h_k}.                      \tag{4}
\]
三项全为一等价于全部 \(h_i\) 相等：记 \(s_h=\sum h_i\)，式中各指数为 \(3h_i-s_h\)，且 \(p\ne3\)。若 \(3\mid V\)，各 \(\bar a_i\) 是相同非零模三剩余，三轴比仍全为一。二不整除 \(V\)，第一情形的小阶排除给 \(p\nmid V\)。[各相位的取向与三上重数](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md) · [小阶排除及野单位的检查](FERMAT_SIX_QUADRATIC_FACTORS_AND_EQUAL_SUMS_OF_POWERS.md#1-六个正整数所含的全部素幂)

假设非零相位素的重数全为 \(p\) 倍。每颗给出 (3) 的有效素便是公共零相位或三上素，其整行由 (4) 为零。因此 \(\tau_1=\tau_2=\tau_3=0\)。若某颗非零相位素不在 \(M/K\) 分裂，第 2 节迫使它的三轴比也全为一，违反 (4)。故所有非零相位素在 \(K(\sqrt[p]V)/K\) 完全分裂。它们满足 \(\ell\equiv1\bmod3p\)，故 \(K\) 在其上的完成就是 \(\mathbf Q_\ell\)，并得到 \(V\in\mathbf Q_\ell^{\times p}\)。这里的推理允许任意多个重数非 \(p\) 倍的公共零相位素。

另一方面，最高偶权的既有结论在当前相同重数假设下给 \(V/3\in\mathbf Q_\ell^{\times p}\)，所以 \(3\in\mathbf Q_\ell^{\times p}\)，证 (1)。特别在满剩余次数秩一端点，\(q^e=V/(3^u w^p)\)，故 \(q\) 亦可当地开根。先前的定向公式 \(e[z]_{\ell}=\pm[V/3]_{\ell}\) 同时给 \(z=\pi/\bar\pi\) 可开根。因此全部非零相位素在 \(E(\sqrt[p]V,\sqrt[p]3,\sqrt[p]z)\) 完全分裂，其中 \(E=K(\rho)\)。[定向公式，§1](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

## 4. 在底圆分域对 \(V\) 的独立检验

取 \(t=a_i^2/(a_j a_k)\)。在 \(K^\times/K^{\times p}\) 置 \(L(t)=\sum_{h\in\mathbf F_p}h[t-\zeta_p^h]\)。这是 \(\omega^{-1}\) 权。设仍有第 3 节的重数假设。在 \(t\) 的极点，所有项赋值相同，其系数和被 \(p\) 整除。在其它非野素处，有正赋值的下标至多一个，乘积 \(t^p-1=V/(a_j a_k)^p\) 给其重数；零相位与三上只能是下标零。野赋值由非平凡权消去。故 \(L(t)\) 是这一权的伪单位，第 1 节给 \(L(t)=0\)。

若 \(\ell\) 的相位非零，选 \(i\) 使 \(t\equiv\zeta_p^j\bmod\mathfrak l,\ j\ne0\)。在当地展开 \(h=(h-j)+j\)，常权乘积为 \(j[V]\)。对余项只保留下标 \(h\ne j\)，将单位直接约化并平移下标；\(\zeta_p^j\) 的贡献由系数和消掉。遂得
\[
          0=L(t)_{\mathfrak l}
            =j[V]_{\mathfrak l}+\sum_{s\ne0}s[1-\zeta_p^s]_{\mathfrak l}.
\]
末和在 \(s\mapsto-s\) 下等于自己的负数，因为
\(1-\zeta_p^{-s}=-\zeta_p^{-s}(1-\zeta_p^s)\) 且 \(\sum s^2=0\bmod p\)。故 \([V]_{\mathfrak l}=0\)。这是先前第二情形手稿中一次平移在第一情形的直接证明，完全避开上层的 Hilbert 90。该手稿 §§1–3 更以三、五次平移分离至多五条有效非零方向。其相关计算在第一情形同样适用：非野素用上述简单根与原坐标两两互素，野素的赋值在所有非平凡权为零，奇权类群只用 \(B_2,B_4,B_6\)。该五方向结论约束 \(V\) 的局部类；(1) 对 3 的断言仍使用全部非零相位重数为 \(p\) 倍。[底域平移、五次插值及原定理，§§1–3](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

## 5. 底数三的检验及其局部边界

给定实际点，若一颗非零相位素 \(\ell\mid V\) 满足 \(3^{(\ell-1)/p}\not\equiv1\bmod\ell\)，则至少有一颗非零相位素的重数不被 \(p\) 整除。这是 (1) 的逆否命题，可直接用于排除候选秩一端点。满剩余次数端点还有一个正向的范数结论。令 \(H=E(\sqrt[p]V,\sqrt[p]3,\sqrt[p]z)\)。任一正有理整数 \(b\) 若只支撑在 \(V\) 的非零相位素，则它是 \(H/E\) 的全局元素范数。确实其支撑处完全分裂；在 \(p\) 处分裂；在三与 \(q\) 处，\(b\) 是来自 \(\mathbf Q_3,\mathbf Q_q\) 的单位，均可当地开 \(p\) 次根，且 \(H/E\) 的当地次数至多为 \(p\)；其余处为不分歧单位范数。已知 Tate 障碍为 \(\bigwedge^2\operatorname{Gal}(H/E)\)，它在 \(\Delta\) 上只有 \(\omega^2\) 权，而有理 \(b\) 被 \(\Delta\) 固定，故其障碍为零。这也适用于任一非零相位素 \(\ell\) 本身。[三根式合成域的分解群与自然范数障碍，§3](FERMAT_THE_UNIQUE_TWIST_FOR_SIMULTANEOUS_COORDINATE_NORMS.md)

单独规定任意有限组相位方向没有强迫 3 为非剩余的局部结论。具体地，固定 \(V_0=3^u q^e\)、任意 \(d\ge1\)。在 \(\mathbf Q(\rho,\zeta_{p^d},\sqrt[p]3,\sqrt[p]q)\) 的正规闭包中选完全分裂且避开 \(3pq\) 的素 \(\ell\)，有无穷多选择。任取 \(h_1,h_2\in\mathbf F_p\) 及 \(k\ge1\)。在 \(\mathbf Q_\ell\) 令 \(a_3=1\)，先在 \(a_1\equiv\rho\zeta_p^{h_1}\) 附近解
\[
             a_1^{2p}+a_1^p+1=V_0\ell^{pk},
\]
再在 \(a_2\equiv\rho^2\zeta_p^{h_2}\) 附近解 \(a_2^p=-1-a_1^p\)。两个多项式的目标剩余根都简单：第一式导数 \(p a_1^{p-1}(2a_1^p+1)\) 非零，第二式因 \(\ell\nmid p a_2\) 同样成立。由此得到指定非零相位、精确重数 \(pk\) 且 \(3,V,q\) 均为当地 \(p\) 次幂的费马局部点。可在不同的素上同时为整组方向作此构造。这没有给出同一有理整数点。要从 (1) 推出一般矛盾，还需在真正的非零相位支撑上产生非剩余素，或在该支撑上的整体范数之外取得新的独立条件。

## 6. 第二情形也有 \(V\) 与 \(3\) 同时分裂【本稿推导】

现在取本原第二情形，设 \(p\ge59\) 且 \(p\mid a_1a_2a_3\)，另一个条件仍是所有非零相位素在 \(V\) 的重数均被 \(p\) 整除。则 (1) 同样成立。因为恰有一个坐标被 \(p\) 整除，用其对应轴的 \(V=(a_i^2)^p-(a_j a_k)^p\) 可见 \(p\nmid V\)。第 4 节底圆分域证明不要求 \(p\nmid a_ja_k\)：\(L(t)\) 处在非平凡权，而 \(K\) 的唯一野素的赋值在平凡权，故该赋值总为零模 \(p\)。于是每颗非零相位素已有 \([V]_\ell=0\)。

**六次单位根的一次矩。** 下面的验证对两种情形均适用。设 \(\ell\mid V,\ \ell\nmid3p\)，在 \(E=K(\rho)\) 中固定上素，选定 \(\rho\) 的共同取向，使三条循环比 \(t=x/y\) 的约化分别为 \(\rho\zeta_p^{h}\)，三相位 \(h\) 之和为零。普通费马边在 \(K^\times/K^{\times p}\) 给
\[
                     P(t)=\sum_j j[t+\zeta_p^j]=0 .                    \tag{5}
\]
此类属于 \(\omega^{-1}\)。非野素若 \(t\) 有极点，其赋值乘以 \(\sum j=0\bmod p\)；否则正赋值至多出现一项，乘积 \(t^p+1=-(a_k/y)^p\) 给出 \(p\) 倍重数。唯一野素上的赋值由权消去。第 1 节的 Herbrand 论证给 (5)。在选定 \(\ell\) 处全部 \(t+\zeta_p^j\) 为单位，因为本原三次根不属于 \(-\mu_p\)。把 \(j=h+s\) 代入 (5)，常权项为 \(h[t^p+1]=0\)，而 \(\sum s[\zeta_p^h]=0\)。剩下
\[
       \sum_{s\ne0}s[1+\rho^{-1}\zeta_p^s]=0 .
\]
这里先从 \(\rho+\zeta_p^s\) 中提出 \(\rho\)。用 \(s\mapsto-s\) 及 \(\sum s^2=0\)，另一取向的 \(\sum s[1+\rho\zeta_p^s]\) 亦为零。令 \(A=\sum s[1-\rho\zeta_p^s]\)，倒数恒等式同样给 \(\sum s[1-\rho^2\zeta_p^s]=-A\)。倍角分解 \(1-\rho^2\zeta_p^{2s}=(1-\rho\zeta_p^s)(1+\rho\zeta_p^s)\) 给 \(-A/2=A\)，故 \(A=0\)。又 \(\sum s[1-\zeta_p^s]=0\) 已由第 4 节的倒数计算。因此
\[
    M_1=\sum_{s\ne0}s\left[(1-\rho\zeta_p^s)/(1-\zeta_p^s)\right]=0 . \tag{6}
\]
这证明了所用的局部六次单位根分裂，可直接从普通边取得。这里没有借用只在第一情形成立的野处六次根单位不分歧结论。[普通坐标边平移的另一表述，§§1–2](FERMAT_NORM_DIRECTIONS_FROM_VISIBLE_PRIME_MULTIPLICITIES.md)

**最高偶权。** 对三条有向边 \(x,y\) 取 \(W_j=x-\rho\zeta_p^j y,\ j\ne0\)。在 \(p\) 处每个 \(W_j\) 都是单位：若恰有一个输入在 \(p\) 可除，立即可见；若两者都是单位，剩下的第三坐标被 \(p\) 整除，故 \(x/y\equiv-1\bmod p\)，而 \(\rho\not\equiv-1\)。在三上，\(\rho\) 约化为一，\(\bar\zeta_p^j\) 有阶 \(p\)，不可能等于两个有理单位坐标模三的比。其它非野素若整除 \(W_j\)，亦不整除 \(xy\)；因 \(j\ne0\)，它是 \(V\) 的非零相位素。此时 \(W_j\) 是 \(V\) 线性因子分解中唯一在该处消失的一项，因为 \(\ell\nmid3p\) 且两种三次根在剩余域不同。故赋值恰为 \(v_\ell V\)。由假设，三个 \(W_1\) 及各自全部共轭均为伪单位。

在 \(\chi=\varepsilon\omega^{p-3}\) 上，由三等分字符公式和 Stickelberger 湮灭得 \(\mathrm{Cl}(E)\{p\}^\chi=0\)：判定和 \(\sum_{j=1}^{\lfloor p/3\rfloor}j^2\equiv\pm1/81\bmod p\) 为单位。该奇权也没有单位幂类，因其异于根单位权。故上述三个伪单位的 \(\chi\) 投影全为零。对各边用局部导数式，置 \(C_s=(1-\rho\zeta_p^s)/(1-\zeta_p^s)\ (s\ne0)\)、\(C_0=\pm3p\rho^{p-1}\)，其符号作与所选取向相符的选择。得到
\[
   0=h^2[V]-\sum_s(s+h)^2[C_s]
    =h^2([V]-[3])-M_2,\qquad M_2=\sum_s s^2[C_s].                    \tag{7}
\]
第二等号用 (6) 及 \(\sum_s[C_s]=[3]\)，后者来自两个无权乘积。导数式只在 \(\ell\ne3,p\) 计算，并在消失的 \(j=h\) 因子先提出 \(V\)，所以不依赖野处坐标。非零相位时三个 \(h^2\) 不全相同：否则三个 \(h\) 为同一非零数的正负号，三项之和不能为零；全零也不合相位假设。两式相减给 \([V]=[3]\)，与本节开头的 \([V]=0\) 合用即得 (1)。[局部导数及 \(C_0\) 的取向，§1](FERMAT_THREE_DIFFERENCES_AND_LOCAL_SPLITTING_OF_THE_WEIGHT_TWO_RADICAL.md) · [最高偶权的 Stickelberger 标量与平方和，§4](FERMAT_COORDINATE_NORMS_AND_FIRST_MOMENTS_OF_SPLIT_PRIME_VALUATIONS.md)

**两处整除坐标的位置。** 这还可用于底数三的高位同余。对第 \(i\) 轴写 \(A=a_i^2,\ B=a_j a_k\)，若其所有非零线性因子支撑的 \(v_\ell V\) 均被 \(p^{D_i}\) 整除，取 \(D_i\ge1\)。按权一根单位公式 \(Z=\zeta_p^{h_p}y^{p^{D_i}}\)，\(h_p=-2B/(A-B)\bmod p\)。该公式在第二情形仍成立：总有 \(p\nmid A-B\)，所以 \(E_t=A-\zeta_p^t B\) 在野素均为单位，一次展开仍合法。记 \(i_p\) 为被 \(p\) 整除的坐标下标，便有 \(h_p=2\) 当 \(i=i_p\)，另两轴取零。若 \(3\mid abc\)，相应 \(h_3=2\) 当 \(i=i_3\)，另两轴取零。若 \(3\nmid abc\)，三坐标模三相同，三轴一律 \(h_3=1\)。因此 \(i_3=i_p\) 时三轴指数逐个相同；若 \(i_3\ne i_p\)，恰有 \(i_3,i_p\) 两轴不同；若 \(3\nmid abc\)，则三轴均不同。

在每个 \(h_3\ne h_p\) 的轴，\(K\) 的每个三上素都有 \(\bar y^{p^{D_i}}=\bar\zeta_p^{h_3-h_p}\)，先得 \(p^{D_i+1}\mid3^{\operatorname{ord}_p(3)}-1\)。因 \(D_i\ge1\)，三由此已可在 \(\mathbf Q_p\) 开 \(p\) 次根。本节的 (1) 又使三在 \(y\) 的全部非零赋值支撑可开根，故对 \((y,3)\) 使用全局 Hilbert 乘积公式得到额外一位：
\[
                   h_3\ne h_p
                  \quad\Longrightarrow\quad
                   v_p(3^{p-1}-1)\ge D_i+2 .                          \tag{8}
\]
三处的驯指数按同一个 \(\zeta_p\) 计算，每颗的值相同且上素数目 \((p-1)/\operatorname{ord}_p(3)\) 与 \(p\) 互素。故在 \(3\nmid abc\) 时可用三轴最大深度，在 \(i_3\ne i_p\) 时可用这两个轴的最大深度。同一坐标被 \(3,p\) 同时整除时，这个非零指数差判据没有可用的轴。[权一根单位公式及驯指数的精确计算，§§1–2](FERMAT_THE_THIRD_DIGIT_FOR_THREE_AND_THE_COMMON_PRIME.md)
