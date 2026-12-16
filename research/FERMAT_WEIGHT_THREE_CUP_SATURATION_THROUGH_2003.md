# 权三圆分杯积与费马商 Jacobian 的整幂饱和至指数 2003

**定理。** 对每个素数 \(37\le p\le2003\) 以及 \(p=3617\)，取 \(K=\mathbf Q(\zeta_p)\)，\(J=\operatorname{Jac}(t(1-t)=w^p)\)。设 \(S\) 的有限部分仅由唯一的 \(p\) 上素组成，并含全部无穷处。令 \(A=\mathrm{Cl}(K)/p\)，\(\alpha=\chi_3\) 为该商的第三个圆分 Tate 系数，\(C_3=\alpha\cup H^1_S(K,\mu_p)\subset A\)。则 \(C_3=A\)。特别对所有 \(n\ge1\)，
\[
 J(\mathbf Q)\cap p^nJ(\mathbf Q_p)=p^nJ(\mathbf Q).
\]
\(37\le p<1000\) 的 157 颗素数由既有的实际配对证书给出。本稿对其后连续的 136 颗素数和区间外的 \(3617\) 逐权认证。饱和的推论使用 \(\dim W\le\dim(A/C_3)\) 以及有理和当地的 \(p\) 主挠点相等。[局部化核定理及原有区间](FERMAT_BASE_CLASS_RANK_TWO_AND_CUP_SATURATION.md)

## 1. 指定哪个实际杯积

记 \(e=p-1\)，\(\eta_i=e_{1-i}[1-\zeta_p]\) 为 McCallum–Sharifi 下标的圆分 \(p\) 单位。对每个不规则指标 \(r\)，需要证实
\[
 x_3=\langle\eta_3,\eta_{r-3}\rangle_r\ne0
 \quad\text{于}\quad A^{(1-r)}\otimes\mu_p.
\]
选定 \(1\mapsto\zeta_p\) 的系数识别后，\(\alpha\) 成为 \(\eta_3\) 的非零倍，消去张量中的这一个 Tate 扭曲即得 \(C_3^{(1-r)}\ne0\)。Hart–Harvey–Ong 的有限认证给实类数素于 \(p\)，又给 \(|A|=p^{i_p}\)。Herbrand–Ribet 给每个不规则指标的 \(A^{(1-r)}\ne0\)，所以这些不同的分量恰好各占一维，穷尽 \(A\)。正则素的结论随 \(A=0\) 得到。[Hart–Harvey–Ong，引言 (1)–(3)](https://arxiv.org/pdf/1605.02398) · [Ribet，不规则指标的类群分量](https://doi.org/10.1007/BF01403065) · [第三个 Tate 系数的根式](FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)

取 \(N=1,\vartheta=\omega^r\)。计算
\[
 b_\pm=B_{1,\omega^{\pm(r-1)}}\equiv
 \frac1p\sum_{a=1}^{p-1}a\,\omega(a)^{\pm(r-1)}
 \pmod{p^2}.
\]
分子先以 \(\omega(a)\equiv a^{p^2}\bmod p^3\) 计算，再除以 \(p\)。各行均有 \(b_+\equiv0\bmod p,\ b_-\not\equiv0\bmod p\) 及 \(2(r-1)\not\equiv0\bmod e\)，覆盖 Sharifi 的假设 1、2。其式 (5.3) 给 \(I/\mathfrak mI\) 与上述一维靶的非典范同构，其中 \(I\) 是普通尖点 Hecke 代数的 Eisenstein 理想。若 \(U_p-1\) 在此商非零，Nakayama 引理及定理 5.6 给与有理 \(S\) 单位 \(p\) 的配对满射。实类数素于 \(p\)，因此圆分 \(S\) 单位在模 \(p\) 后张成全部偶权 \(S\) 单位，相应的 \(2-r\) 权由 \(\eta_{r-1}\) 张成。又 \(\eta_1=e^{-1}[p]\)，所以满射给出真正的 \(x_1=\langle\eta_1,\eta_{r-1}\rangle_r\ne0\)。此后可用 \(x_1\) 作为靶的基。[Sharifi，假设 1–2、式 (5.3) 及定理 5.6](https://arxiv.org/pdf/math/0501236) · [McCallum–Sharifi，第 5 节及推论 5.2 的证明](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf)

## 2. 从级一尖点形式检验 \(U_p-1\)

在偶权 \(k=r\) 置 \(d=\lfloor k/12\rfloor-\mathbf 1_{k\equiv2\bmod12}\)，\(X=\Delta_{\mathrm{mod}}/E_4^3\)。取
\[
 F_0=
 \begin{cases}
   E_4^{k/4},&4\mid k,\\
   E_6E_4^{(k-6)/4},&k\equiv2\bmod4 .
 \end{cases}
\]
级一维数公式和各 \(F_j=F_0X^j\ (1\le j\le d)\) 的首项 \(q^j\)，给出 \(S_k(\mathbf Z_p)\) 的整基。事实上这些表达式中 \(E_4\) 的幂指数非负，且前 \(d\) 个 Fourier 系数矩阵列阶梯为一。加上 \(F_0\) 同理给全部模形式的整基。由于 \(p\mid B_k\)，取常数项 \(-B_k/(2k)\) 的 Eisenstein 级数模 \(p\) 给这组尖点基中的归一特征向量。

对 \(\ell\ne p\) 写 \(T_\ell f-u f=0\)，固定 \(f\) 的首系数为一。变量为其余 \(d-1\) 个基系数和 \(u\)。使用
\[
 [q^n]T_\ell f=a_{\ell n}+\mathbf1_{\ell\mid n}\ell^{k-1}a_{n/\ell}
\]
取前 \(d\) 个方程。选用的 \(\ell\) 在模 \(p\) Eisenstein 向量处给可逆的 \(d\times d\) 雅可比矩阵。多变量 Hensel 给归一的 \(\mathbf Z_p\) 本征向量。首系数零的同特征模 \(p\) 本征向量必为零，否则给导数矩阵的非零核；反复除以 \(p\) 得相应的 \(\mathbf Z_p\) 结论。因此各 \(T_n\) 与 \(T_\ell\) 的交换性使提升成为同时本征形式。

此形式的 \(a_p\equiv1\bmod p\)，普通 \(p\) 稳定化的单位根满足 \(u_p\equiv a_p\bmod p^2\)。算术权 \(k\) 的级一形式、平凡有限 nebentypus 给普通尖点代数的 \(\mathbf Z_p\) 特化。其 \([a]\) 算子特化为 \(a^k\)，故余类处于 \(\vartheta=\omega^k\) 的 Eisenstein 极大理想。特别地 \(\mathfrak m,I\) 的像都在 \(p\mathbf Z_p\)。一旦 \(a_p-1\not\equiv0\bmod p^2\)，即得 \(U_p-1\notin\mathfrak m I\)。上述推理只要求一级的归一提升和式 (5.3)，无需假定完整局部 Hecke 代数等于 \(\mathbf Z_p\)。[Hida，普通特化及式 (1.12)](https://www.numdam.org/item/10.24033/asens.1507.pdf) · [现有 \(16843\) 证书的同一特化](FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)

最后用 McCallum–Sharifi 式 (21) 及反对称性对全部 \(x_i/x_1\) 解线性方程。每个指标的核维数、首坐标、第三坐标均实际计算。核维数一保证第三坐标的比值唯一，第 1–2 节保证正规化实际可行。[McCallum–Sharifi，式 (21)、定理 5.1](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf)

## 3. 完整区间与秩二实例

\(1000\le p\le2003\) 的 136 颗素数中，不规则度为 \(0,1,2,3\) 的分别为 \(78,44,10,4\) 颗。共有 76 个指标，\(r\equiv0,2\bmod4\) 分别有 35、41 个。全部 76 行使用 \(T_2\) 即得可逆导数，均有 \((a_p-1)/p\not\equiv0\bmod p\)，关系核均一维且 \(x_3/x_1\ne0\)。秩三的四颗素数为 \(1151,1217,1811,1847\)，每颗的三个类群权均已覆盖。[逐行整值](cup_saturation_1000_to_2003.csv) · [复算程序](verify_cup_saturation_1000_to_2003.py)

另用 Sharifi 公开数表核对了全部正规化坐标。逐项比较的范围是连续区间的 157 个不规则对和 3617 的两个不规则对，159 个第三坐标比值全部一致。表中归一向量与实际配对之间的非零倍数由上两节确定。[Sharifi 的配对原表及计算说明](https://www.math.ucla.edu/~sharifi/cup.html)

对于秩二的 \(2003,3617\)，还分别从 \(T_2,T_3\) 的线性化重算同一 \(a_p\bmod p^2\)。表中 \(D_\ell\) 是相应雅可比行列式模 \(p\)，\(s=(a_p-1)/p\bmod p\)。例如 \(p=3617,r=16\) 的尖点空间仅有归一形式 \(E_4\Delta_{\mathrm{mod}}\)。

| \(p\) | \(r\) | \(b_+\bmod p^2\) | \(b_-\bmod p^2\) | \(d\) | \(D_2,D_3\) | \(a_p\bmod p^2\) | \(s\) | \(x_3/x_1\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2003 | 60 | 1620427 | 630044 | 5 | 801, 77 | 1414119 | 706 | 829 |
| 2003 | 600 | 234351 | 3917675 | 50 | 209, 1435 | 1560338 | 779 | 1897 |
| 3617 | 16 | 9310158 | 7688288 | 1 | 3616, 3616 | 415956 | 115 | 1787 |
| 3617 | 2856 | 206169 | 6749759 | 238 | 1911, 2464 | 12460566 | 3445 | 374 |

因此只需上述任一指数的一条非零权即可用 \(\dim (A/C_3)\le1\) 排除第二情形，两条同时成立进一步给出开头的全部有理点饱和。历史上 Selfridge、Nicol、Vandiver 已于 1955 年证明 \(p<4002\) 的费马命题。本稿在这些指数上认证的是固定 Jacobian 的局部到整体结论。[Selfridge–Nicol–Vandiver 原文](https://doi.org/10.1073/pnas.41.11.970)

在项目根目录运行下列两个命令。第一个模式独立枚举全部素数、以伯努利生成级数计算全部指标，再逐行与所附 CSV 对照。CSV 去掉表头后按 ASCII 和 LF 取 SHA-256，值为 **765f4badea003aa11eb2bbf3bc79985d48eb25e19465352addd4d4b4290f04e9**。第二个模式对表中的四行使用两颗 Hecke 素，得到的证书摘要为 **42b9737d0f4f79b2e1e451009aa6d299c18dcab1cbe897c14586837c1c9ca4b9**。

~~~text
python research/verify_cup_saturation_1000_to_2003.py range
python research/verify_cup_saturation_1000_to_2003.py examples
~~~

## 4. 三个更大秩二指数的实际配对

对下列三颗素数，\(\langle p,1-\zeta_p\rangle\) 的 \(2-r\) 权投影非零。每行重新计算全部不规则指标，因此由 Hart–Harvey–Ong 得底类群的 \(p\) 秩恰为二。表中 \(r\) 是所检验的指标，\(r'\) 是另一指标。两颗 Hecke 算子分别给可逆归一化导数并提升出相同的 Fourier 系数。由第 1 节的 Bernoulli 条件、式 (5.3) 及 Sharifi 定理 5.6，得 \(\langle p,\eta_{r-1}\rangle\ne0\)，这就是所述投影。这里只需要实际 \(x_1\)，故无需计算 Steinberg 矩阵和 \(x_3/x_1\)。这种有限认证可用于任何迫使 \(\langle p,1-\zeta_p\rangle=0\) 的秩二判据。[Sharifi，定理 5.6](https://arxiv.org/pdf/math/0501236)

| \(p\) | \(r,r'\) | \(b_+\bmod p^2\) | \(b_-\bmod p^2\) | \(d\) | \(D_2,D_3\bmod p\) | \(a_p\bmod p^2\) | \((a_p-1)/p\bmod p\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8089 | 44, 3906 | 28562259 | 23187719 | 3 | 2244, 2364 | 61710982 | 7629 |
| 43867 | 18, 26158 | 676780076 | 1224745625 | 1 | 43866, 43866 | 1251744846 | 28535 |
| 58741 | 52, 37480 | 1065561740 | 3269991698 | 4 | 54559, 9315 | 397147902 | 6761 |

~~~text
python research/verify_cup_saturation_1000_to_2003.py hecke-witnesses
~~~

## 5. 五个秩三指数与第一个秩四指数

对 \(37\le p\le12613\) 的素数逐一计算完整不规则谱。在 \(2003<p<5000\) 中，普通 \(p\) 类秩至少三的指数恰有五个，均为三。\(12613\) 是所扫范围内唯一一个秩至少四的指数，秩恰为四；\(p<37\) 的素数均正则。其不同分量的维数仍由第 1 节的已发表类群结果给出。

| \(p\) | 全部不规则指标 \(r\)，升序 | 按该顺序的 \(x_3/x_1\) |
|---:|---|---|
| 2939 | 332, 1102, 2748 | 2145, 2646, 1442 |
| 3833 | 1840, 1998, 3286 | 1625, 592, 1536 |
| 4003 | 82, 142, 2610 | 1945, 1231, 1635 |
| 4657 | 1578, 2416, 4110 | 954, 2329, 282 |
| 4951 | 1914, 2468, 3890 | 1922, 1844, 1187 |
| 12613 | 308, 502, 9400, 10536 | 5855, 5023, 8304, 10606 |

全部 19 行各自满足两个广义 Bernoulli 数条件。分别从 \(T_2,T_3\) 的可逆导数提升，得到同一个 \(a_p\bmod p^2\)，且 \(a_p-1\) 的赋值恰为一。随后独立求解各 Steinberg 矩阵，核维数全为一，表列坐标均非零。特别是 \(12613\) 超过 McCallum–Sharifi 定理 5.1 发表的一万界，此处实际重建了它的四个矩阵。六颗指数均有 \(C_3=A\)，故 \(J(\mathbf Q)\) 在 \(J(\mathbf Q_p)\) 中对所有 \(p^n\) 饱和。该结论已经由单一权三杯积的上界得到。这些指数的费马命题也在 Buhler、Crandall、Ernvall、Metsänkylä 的旧有四百万验证范围内。[逐行证书](cup_saturation_rank_three_and_four.csv) · [McCallum–Sharifi，定理 5.1](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf) · [Buhler 等，原文](https://doi.org/10.1090/S0025-5718-1993-1197511-5)

逐行证书的正文摘要为 **9888bb033b97be380e47b133854029bc802cf1ec61144cce6d257cab4fc9ce93**，行编码同第 3 节。

~~~text
python research/verify_cup_saturation_1000_to_2003.py higher-ranks
~~~
