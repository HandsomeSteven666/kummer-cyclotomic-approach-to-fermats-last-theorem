# 用两个 Bernoulli 特殊值检出圆分杯积

设 \(p\ge37\) 为素数，\(e=p-1,\ K=\mathbf Q(\zeta_p)\)。记 \(r_j=\dim_{\mathbf F_p}(\mathrm{Cl}(K)/p)^{(\omega^j)}\)，\(P_j\) 为圆分 \(p\)-单位的杯积在这个空间的一次 Tate 扭中的像。对非特殊奇权 \(j\ne\pm1\bmod e\)，以 \(k\in[2,p-3]\) 表示 \(1-j\bmod e\)。对正偶数 \(m\equiv k\bmod e\) 置
\[
 C(m)=-(1-p^{m-1})B_m/m,\qquad v=v_p,\quad v(p)=1 .
\]
这些数在 \(\mathbf Z_p\) 中，且非零。两项即使各自都被很高的 \(p\) 次幂整除，它们相减时的第一位仍可能检出非零杯积。

## 1. 同一奇权的差值

**命题【本稿推导】。** 若 \(r_j>0,\ P_j=0\)，对上述同一分支内任何两个不同指标 \(m,n\)，令 \(a=\min(v(C(m)),v(C(n)))\)、\(b=1+v(m-n)\)，则
\[
 v(C(m)-C(n))\ \ge\ \max\{a,\ b+\lceil a/2\rceil\}.                 \tag{1}
\]
若两值的赋值不同，则 \(a\ge2b\)。所以只要发现 \(a<2b\) 且两赋值不同，或更一般地直接违反 (1)，该奇权的杯积就非零。底层秩六时，六方向定理随即排除该指数的第二情形。[六方向及一列的次数矛盾](FERMAT_SIX_STRICT_DIRECTIONS_BEFORE_THE_LAST_ISOGENY.md)

取 \(u=1+p,\ t_m=u^{1-m}-1\)。Mazur–Wiles 主定理把未扭的奇权特征理想识别为 \((F_j)\)，可规范为 \(F_j(t_m)=C(m)\)。这里 \(t_m-t_n\) 的赋值为 \(b\)。Ferrero–Washington 的 \(\mu=0\) 与魏尔斯特拉斯预备定理给
\[
 F_j(T)=U(T)\prod_i h_i(T)^{a_i},\qquad U\in\mathbf Z_p[[T]]^\times,
\]
其中 \(h_i\) 是不同的首一不可约预备多项式。已有逐因子命题给出 \(P_j=0\Rightarrow a_i\ge2\) 对每个 \(i\) 成立。其输入是 Fukaya–Kato 的导数恒等式及模符号在底层的杯积相容性。若 \(r_j=0\)，特征幂级数为单位，两值均为单位且 (1) 由整幂级数的差值整除性直接满足。因此违反 (1) 本身已保证 \(r_j>0\)。[Mazur–Wiles 原论文](https://doi.org/10.1007/BF01388599) · [作用变量及定理 2.5.1](https://www.math.ucla.edu/~sharifi/misc/aws-iwasawa.pdf#page=22) · [Fukaya–Kato，定理 7.2.3](https://www.math.ucla.edu/~sharifi/sharificonj.pdf#page=88) · [单因子与非零底层杯积，第 5 节](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md)

记 \(x=t_m,y=t_n\)，选 \(v(F_j(x))=a\) 的一端。若 \(b\le\lfloor a/2\rfloor\)，(1) 来自两值同被 \(p^a\) 整除。否则置 \(v_i=v(h_i(x))\)，有 \(\max v_i\le\lfloor a/2\rfloor<b\)。因为 \(h_i(y)-h_i(x)\in p^b\mathbf Z_p\)，比值 \(h_i(y)/h_i(x)\) 属于 \(1+p^{b-v_i}\mathbf Z_p\)。单位的比值同样属于 \(1+p^b\mathbf Z_p\)。全部相乘得到 \(v(F_j(y)-F_j(x))\ge a+b-\max v_i\)，即 (1)。若两端赋值不同，则差的赋值等于较小者，立即得 \(a\ge2b\)。

## 2. 相反奇权的检验

**命题【本稿推导】。** 在秩六第二情形 A、D 两种剩余谱中，取 \(j=-d\) 为单维奇权。对它的同一分支任取不同正偶数 \(m,n\)，以 \(b\) 如上，记
\[
 V=v(C(m)),\quad D=v(C(m)-C(n)),\quad
 L=\min\{b,\max\{0,b+V-D\}\}.
\]
两值相等时约定 \(L=0\)。若 \(L>0\)，则相反奇权的每个正偶指标 \(n'\) 满足
\[
 n'\equiv1+j\pmod e,\qquad n'\equiv2-m\pmod {p^{2L-1}}
 \quad\Longrightarrow\quad v(C(n'))\ge2L .                         \tag{2}
\]
这两条同余总有正偶解。若 \(C(m),C(n)\) 的赋值不同，交换两端后分别应用，两个反射位置均可取 \(L=b\)。

在未扭变量下，记 \(\iota(T)=(1+T)^{-1}-1\)。实塔的局部化及岩泽伴随给 \(\prod_{i}h_i(T)^2\mid F_{-j}(\iota(T))\) 于 \(\mathbf Z_p[[T]]\)，乘积遍历 \(F_j\) 的不同因子。此处需要 A、D 中 \(r_j=1\) 及消失的全部实际杯积投影。[反射后的平方整除，式 (1)](FERMAT_RANK_SIX_ZERO_CUP_SPECTRA.md)

仍令 \(x=t_m,y=t_n\)，现在无需按赋值排序。若某 \(v_i\ge b\)，即已有 \(v_i\ge L\)。否则上节的比值计算给 \(D\ge V+b-\max v_i\)，同样得到 \(\max v_i\ge L\)。平方整除使 \(v(F_{-j}(\iota(x)))\ge2L\)。另一方面 \(\iota(x)=u^{m-1}-1\)，由 \(n'\equiv2-m\bmod p^{2L-1}\) 得 \(t_{n'}-\iota(x)\in p^{2L}\mathbf Z_p\)。整系数幂级数保持此同余，证明 (2)。两值赋值不等时，在赋值较小的一端 \(D=V\)，在较大的一端 \(D<V\)，故两端均有 \(L=b\)。

## 3. 复算与表外素数

在 \(p=37,\ j=1-32\bmod36\) 上，归一化值 \(C(m)\bmod37^4\) 为

| \(m\) | \(C(m)\bmod37^4\) | \(v_{37}(C(m))\) |
|---:|---:|---:|
| 284 | 399748 | 2 |
| 1616 | 1384059 | 2 |
| 37580 | 1722202 | 3 |

前两项都有 \(a=2\)，差的赋值恰为二，(1) 要求至少三。第一与第三项有 \(b=2\) 而较小赋值二，违反 \(a\ge2b\)。这在同一例子中检验了等赋值与不等赋值两种用法。高阶不规则对的唯一提升在一阶差非零时已有 Kellner 定理；此处使用任意距离上从杯积消失导出的必要条件。[Kellner 原论文](https://arxiv.org/abs/math/0409223) · [整数复算](verify_bernoulli_cup_differences.py)

另有 212 个表外指数可直接确定一个非零杯积分量。取偶数 \(4\le k\le206\) 的 Bernoulli 分子所有大于 \(2^{31}\) 的素因子 \(p\)。逐行复核完全分解后，得到 212 个不同的素数，每个在其分子中恰出现一次。于是 \(v(C(k))=1\)。因 \(t_k\in p\mathbf Z_p\)，每个不可约预备因子在 \(t_k\) 处至少贡献一位；这里只可能恰有一个因子，重数一。故 \(P_{1-k}\ne0\)。同样由底层最小表示矩阵给 \(F_{1-k}\in(p,T)^{r_{1-k}}\)，知该目标恰为一维。这把该权的实际杯积定到整条线。最小指数 \(4877261843\) 由 \(B_{166}\) 给出，最大指数是 \(B_{204}\) 的一个 207 位素因子。对这 212 个指数，第一情形已由既有的底数二检验排除；第二情形若有反例，普通圆分类群的 \(p\)-秩至少为七。该计算没有给出它们全部类群的上界。[原始因子及第一情形核验](FIRST_CASE_CLASS_SQUARE_BLOCK.md) · [完全因子输入](bernoulli_numerator_factors_to_206.json) · [素性、重数与差值复算](verify_bernoulli_cup_differences.py)
## 4. 一个一阶特殊值决定的整岩泽模

**命题【本稿推导】。** 只要有一个正偶指标 \(k\) 满足 \(v(C(k))=1\)，整个 \(X_j\) 作为 \(\Lambda\)-模，可识别为某个全分歧扩张 \(D/\mathbf Q_p\) 的整数环 \(\mathcal O_D\) 上的秩一自由模。令 \(\lambda=[D:\mathbf Q_p]\)，\(T=\gamma-1\) 作用为 \(\alpha\in\mathcal O_D\)。每个有限层 \(A_{n,j}=\mathrm{Cl}(\mathbf Q(\zeta_{p^{n+1}}))\{p\}^{(\omega^j)}\) 作为有限阿贝尔 \(p\) 群都有
\[
 A_{n,j}\simeq(\mathbf Z/p^{q+1})^r\oplus(\mathbf Z/p^q)^{\lambda-r},
 \qquad q\lambda+r=v_D((1+\alpha)^{p^n}-1),\quad 0\le r<\lambda .
                                                                    \tag{3}
\]
这里 \(v_D\) 取整数归一化，指数为零的因子略去。尤其每层的非平凡循环因子最多只差一个 \(p\) 次方。若底层这个分量的阶至少为 \(p^2\)，必有 \(\lambda=1\)；设底层阶为 \(p^c\)，则每层恰是阶 \(p^{c+n}\) 的循环群。这些结论特别适用于第 3 节的 212 个指定分量。

确实，\(r_j=1\) 且 \(X_j\) 是有限自由 \(\mathbf Z_p\)-格。若 \(S\) 表示 \(T\) 在这个格上的矩阵，\(TI-S\) 给出平方表示；在局部环 \(\Lambda=\mathbf Z_p[[T]]\) 上用单位主元消元，只余一行一列。于是 \(X_j\simeq\Lambda/(f)\)，其中 \(f\) 是前述唯一的首一预备因子。平移后的 \(f(Y+t_k)\) 首一，非常数系数除首项外均属于 \(p\mathbf Z_p\)，常数项赋值恰一，故是 Eisenstein 多项式。令 \(\alpha\) 为 \(f\) 的一根，\(\alpha-t_k\) 为一致化元。其幂基各元素的赋值模 \(\lambda\) 互异，故 \(\mathbf Z_p[\alpha]=\mathcal O_D\)。控制同构给 \(A_{n,j}=\mathcal O_D/((1+\alpha)^{p^n}-1)\)。用一致化元的幂基分解这个理想商，得到 (3)。若 \(\lambda>1\)，则 \(v_D(t_k)\ge\lambda>1\)，故 \(v_D(\alpha)=1\)，(3) 的底层阶恰是 \(p\)。若 \(\lambda=1\)，则 \(\alpha\in p\mathbf Z_p\) 且非零，提升指数公式给 \(v_p((1+\alpha)^{p^n}-1)=v_p(\alpha)+n\)。[整矩阵及底层生成元数](FERMAT_DOUBLE_ODD_WEIGHT_AND_REAL_TOWER_GROWTH.md) · [各层的精确控制](FERMAT_RANK_TWO_CONTRADICTION_FROM_CYCLOTOMIC_CUP_GENERATION.md)
