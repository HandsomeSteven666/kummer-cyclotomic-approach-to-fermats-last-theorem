# 第二情形 z 支撑的指定圆分提升与高阶 Artin 分解

在整数第二情形的 \(z\) 非高支撑上，两条精确线性幂不仅强制素数分裂于第二层圆分域，还从分裂上方的素理想中**唯一选出一个**。本页给出精确理想恒等式，并以此把模 \(p^2\) 的基域 Artin 值拆为可计算的圆分高阶值与剩余修正。不假设 Vandiver；不预设所有阶 \(p\) 字符都能不分歧提升。结果尚不排除第二情形。

## 1. 每个支撑素理想只有一个合法选择

设 \(p\ge5\)、\(x^p+y^p=z^p,\ p\mid z\) 为假想本原整数解。沿用[非高余因子的整数分解](FURTWANGLER_COFACTOR_CONGRUENCES.md)：
\[
 x-z=c^p,\qquad y-z=d^p,\qquad x+y=p^{pr-1}a^p,\qquad
 z=p^rab,\qquad r=v_p(z),\quad \gcd(a,b)=1,\quad p\nmid ab .
\]
这里 \(K=\mathbb Q(\zeta)\)、\(L=\mathbb Q(\rho)\)、\(\rho^p=\zeta\) 为相容的本原 \(p^2,p\) 次单位根。对 \(1\le i<p\)，置
\[
 \beta_i=\frac{x+\zeta^iy}{1-\zeta^i},\qquad
 (\beta_i)=I_i^p,\qquad
 T_i=\frac{c+\rho^i d}{1-\rho^i}\in L.
\]
\(I_i\) 仅支持在有理素数 \(\ell\mid b\) 上，每个这样的 \(\ell\equiv1\bmod p^2\)，所以在 \(L\) 完全分裂。取 \(\mathfrak q\mid I_i\)；在其剩余域中，\((-c/d)^p=\zeta^i\)，所以 \(-c/d\) 是本原 \(p^2\) 次单位根。对 \(\rho\) 在 \(\mathfrak q\) 上方的 \(p\) 种剩余值，\(\rho^i\) 遍历 \(\zeta^i\) 的全部 \(p\) 次根。故存在唯一 \(\mathfrak Q_i(\mathfrak q)\mid\mathfrak q\) 使
\[
 \rho^i\bmod\mathfrak Q_i(\mathfrak q)=-c/d\bmod\mathfrak q .
\]
这不是任意选用一个分裂嵌入，而由同一整数三元组的线性根 \(c,d\) 固定。记
\[
 J_i=\prod_{\mathfrak q\mid I_i}\mathfrak Q_i(\mathfrak q)^{v_{\mathfrak q}(I_i)}.
\]
则 \(N_{L/K}J_i=I_i\)，且 \((T_i)\) 在 \(b\) 上的全部素理想因子恰为 \(J_i\)。

证明：若 \(\ell\) 在 \(\mathfrak q\) 下方，\(\prod_i I_i=(b)\) 且在固定 \(\mathfrak q\) 上仅有一个 \(\beta_i\) 的分子消失，故 \(e=v_{\mathfrak q}(I_i)=v_\ell(b)=v_\ell(z)\)。在 \(L\) 有
\[
 x+\zeta^iy=(c^p+\zeta^id^p)+z(1+\zeta^i),\qquad
 c^p+\zeta^id^p=\prod_{j=0}^{p-1}(c+\rho^i\zeta^j d).
\]
由于 \(1+\zeta^i\) 在 \(\ell\) 处为单位，前一等式的左侧赋值为 \(pe>e\)，第二项赋值为 \(e\)；因此 \(c^p+\zeta^id^p\) 的赋值为 \(e\)，**不是 \(pe\)**。在 \(\mathfrak Q_i(\mathfrak q)\) 处乘积仅 \(j=0\) 项消失，故实际有
\[
 \boxed{(T_i)_{\mid b}=J_i,\qquad N_{L/K}J_i=I_i .} \tag{1}
\]
在不满足指定剩余值的上方素处，\(T_i\) 为单位。此处 \((T_i)_{\mid b}\) 表示从 \((T_i)\) 取所有 \(b\) 上的素因子。式 (1) 的重数正取自 \(z\)，来源是精确的线性幂；若把原式错误地当成 \(x=c^p,y=d^p\) 的整数等式，就会读到错误的 \(p\) 倍重数。

指定素处还能求出剥去整个公共赋值后的首项：
\[
 \boxed{\frac{T_i}{z}\equiv
 -\frac{1+\zeta^i}{p c^{p-1}(1-\rho^i)}
 \pmod{\mathfrak Q_i(\mathfrak q)}.} \tag{1a}
\]
因为 \((c^p+\zeta^i d^p)/z\equiv-(1+\zeta^i)\)，而 \((c^p+\zeta^i d^p)/(c+\rho^i d)\) 的剩余是 \(p c^{p-1}\)（等比式，或在简单零点处求导）。两侧都是局部单位；该等式不是把 \(T_i\) 当作单位直接取剩余。

## 2. 原根理想的普通类是新支撑的负范数

令 \(\tau(\rho)=\rho^{1+p}\) 生成 \(\operatorname{Gal}(L/K)\)。范数分解给
\[
 N_{L/K}T_i=\frac{x+\zeta^iy-z(1+\zeta^i)}{1-\zeta^i}
             =\beta_i-z\frac{1+\zeta^i}{1-\zeta^i}.
\]
在 \(p\) 处，\(v_p(c^p+d^p)=v_p(x+y-2z)=r\)，因 \(pr-1>r\)。由于 \(p\nmid cd\)，先有 \(p\mid c+d\)，再由二项展开得 \(v_p(c+d)=r-1\)。原始整数第二情形有 \(r\ge2\)，见[局部幂次过滤第 8 节](LOCAL_POWER_FILTRATION.md)。因此 \(T_i=c+\rho^i(c+d)/(1-\rho^i)\) 在唯一 \(p\) 上素处是单位。令 \(H_i=(T_i)J_i^{-1}\)；它是整理想，既不支持在 \(p\) 上，也不支持在 \(b\) 上。任何支撑素理想 \(\mathfrak Q\mid H_i\) 的下方有理素数 \(\ell\) 都满足 \(\ell\equiv1\bmod p^2\)：从 \(c+\rho^id\equiv0\) 与 \(\gcd(c,d)=1\) 得 \(-c/d\) 在 \(\mathbb F_\ell^\times\) 中的阶为 \(p^2\)。此外 \(\ell\nmid a\)：若 \(\ell\mid a\) 则 \(z\equiv x+y\equiv0\bmod\ell\)，进而 \((-c/d)^p=-x/y=1\)，与阶 \(p^2\) 矛盾。因此
\[
 [J_i]=-[H_i]\quad\text{于 }\mathrm{Cl}(L),\qquad
 [I_i]=-[N_{L/K}H_i]\quad\text{于 }\mathrm{Cl}(K). \tag{2}
\]
精确地，令
\[
 b'=\frac{c^{p^2}+d^{p^2}}{p(c^p+d^p)b}.
\]
则对每个 \(i\) 都有 \(N_{L/\mathbb Q}H_i=b'\in\mathbb Z_{>0}\)。这是因为 \(\rho^i\) 为本原 \(p^2\) 次根，分子范数是 \((c^{p^2}+d^{p^2})/(c^p+d^p)\)、分母范数为 \(p\)，而 \(N_{K/\mathbb Q}I_i=b\)。上面的支撑结论给出 \(\gcd(b',pab)=1\)。[范数增长定理](SECOND_CASE_Z_SUPPORT_NORM_AND_ARTIN_BARRIER.md)进一步证明 \(b'>b^{p-2}\)，所以 (2) 不是范数下降。新素因子的个数仍未与原支撑比较。

## 3. 模 p² 字符的准确余项

设 \(\chi:\mathrm{Cl}(K)\to\mathbb Z/p^2\) 是任一实际不分歧字符。对应循环域与 \(L\) 线性无交，因为 \(L/K\) 在 \(p\) 处完全分歧。令 \(L(\sqrt[p^2]{\theta})\) 为合成域（字符不满射时允许根式降阶），用固定 \(\rho\) 对齐 Artin 坐标。若 \(\mathfrak Q\mid I_i O_L\)，其剩余次数 \(f(\mathfrak Q/\mathfrak q)=1\)，因此 \(\chi(\mathfrak q)\) 由 \(\theta\) 在指定的 \(\mathfrak Q_i(\mathfrak q)\) 处的 \(p^2\) 次剩余符号**完整读出**。对赋值为 \(p^2\) 倍数的元素按通常方式剥去均匀元幂。等价地，以 \(\operatorname{ind}_{p^2,\mathfrak Q}\) 表示该符号指数，则
\[
 \chi(I_i)=\sum_{\mathfrak q\mid I_i}v_{\mathfrak q}(I_i)
                   \operatorname{ind}_{p^2,\mathfrak Q_i(\mathfrak q)}(\theta)
           =-\chi(N_{L/K} H_i) . \tag{3}
\]
这里使用 [Artin 与理想范数的相容性](https://www.jmilne.org/math/CourseNotes/CFT.pdf)，而非把 \(I_iO_L\) 代入：后者范数是 \(I_i^p\)，会直接抹掉待测位。

对一条已知可提升的阶 \(p\) 字符，若其模 \(p\) 根式 \(\epsilon\in O_K^\times\) 可取为单位，则写 \(\theta=\epsilon\gamma^p\)（在模 \(p^2\) 的商中）。相加得到
\[
 \chi(I_i)=
 \sum_{\mathfrak q\mid I_i}v_{\mathfrak q}(I_i)
 \operatorname{ind}_{p^2,\mathfrak Q_i(\mathfrak q)}(\epsilon)
 +p\sum_{\mathfrak q\mid I_i}v_{\mathfrak q}(I_i)
 \operatorname{ind}_{p,\mathfrak Q_i(\mathfrak q)}(\gamma).
\]
单个底域符号未必模 \(p\) 为零；一定能除 \(p\) 的是第一个**加权和**，因为 \([I_i]\) 被 \(p\) 消去且 \(\chi\) 取值于 \(\mathbb Z/p^2\)。改变 \(\mathfrak Q\) 为 \(\tau^s\mathfrak Q\) 时，底域 \(\epsilon\) 的模 \(p^2\) 指数乘以 \((1+p)^{-s}\)：将剩余等式沿 \(\tau^{-s}\) 拉回，\(\epsilon\) 不变而 \(\rho\) 变为 \(\rho^{(1+p)^{-s}}\)。修正项的模 \(p\) 指数相应增加 \(s\operatorname{ind}_{p,\mathfrak Q}(\epsilon)\)，因为两项的合式是同一个 \(\chi(\mathfrak q)\)。若底域符号第一位已逐素消失，这两个分项分别独立于提升。式 (1) 的作用是以精确整数等式选择能使用 (1a) 的嵌入，不是为高阶 Artin 坐标增加一个任意可调参数。

## 4. 真实局部控制与下一步

局部不能推出 \(p\mid e\)。取任意 \(\ell\equiv1\bmod p^2\)、\(z\in\mathbb Q_\ell\) 赋值 \(e\ge1\)，置 \(y=1\)。以 \(-\zeta^i\) 为初值，Hensel 给出 \(x^p=z^p-1\) 的唯一同余根；直接分解 \(x^p-(-\zeta^i)^p\) 得 \(v_\ell(x+\zeta^i)=pe\)。由于 \(x-z\equiv-\zeta^i\)、\(y-z\equiv1\)，两条线性幂均可精确开根，且 \(x-z\) 的局部根的每个允许相位都可通过选择模 \(\ell\) 初值实现。这个局部模型没有假定第三条线性幂自动成立，也没有声称某个全局高阶 Artin 值非零。

复核：对 \(p=5,7,11,13,17,19,37\) 各选两颗完全分裂素数，计算本原单位根到模 \(\ell^3\)，核验 1,224 个赋值及唯一提升模型。全局式 (1)–(3) 由分解与互反给出，模型不代替费马整数条件。下一步需要利用 \(H_i\) 的全局支持或显式修正因子 \(\gamma\) 证明额外消去；仍未排除 \(A[p]\cap pA\)，也没有新增已证明指数。
