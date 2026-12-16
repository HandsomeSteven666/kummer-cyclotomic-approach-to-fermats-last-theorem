# 同一费马商除子在野素与原坐标素处的相反深度

设 \(p\ge37\) 为素数，\(a^p+b^p+c^p=0\) 为本原非零整数解，\(H=v_p(c)\ge3\)。取商曲线 \(C:t(1-t)=w^p\) 及 \(J=\operatorname{Jac}(C)\)，记 \(Q_0=(0,0),Q_1=(0,1)\)（坐标次序为 \(w,t\)），无穷点为 \(O\)，\(L=[Q_0-O]\)。有 \([Q_1-O]=-L\)，且 \(L\) 阶为 \(p\)。按 \((i,j,k)=(a,b,c),(b,c,a),(c,a,b)\) 定义
\[
  P_i=(jk/i^2,-j^p/i^p),\quad X_a=[P_a-Q_1],\quad
  X_b=[P_b-Q_0],\quad X_c=[P_c-O],\quad Z=X_a-X_b .
\]
本文给出一条对所有这些素数指数均成立的限制，并在一个已核验的非正则谱上得到反证。

对整数反例，前文已由权一素因子同余证明 \(p^3\mid c\)，故 \(H\ge3\) 覆盖全部第二情形。这里的局部除法也可用于单纯的 \(p\) 进点，而强迫两颗有理素要使用原整数分解。[最低深度的证明，第 1 节](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md)

**定理（本稿推导）。** 在假定的第二情形解上，令 \(d_{\mathbf Q}(Y)=\sup\{r\ge0:Y\in p^r J(\mathbf Q)\}\)。则
\[
         Z\in p^{2H-1}J(\mathbf Q_p),\qquad
         0\le d_{\mathbf Q}(Z)\le H-2.                              \tag{1}
\]
三个 \(X_i\) 也分别有 \(d_{\mathbf Q}(X_i)\le H-2\)。更一般地，令 \(Y=uX_a+vX_b+wX_c\)，其中 \(u,v,w\) 为整数。若
\[
              u-2v+w\ne0,\qquad 2u-v-w\ne0\quad\bmod p,              \tag{2}
\]
则 \(Y\notin p^{H-1}J(\mathbf Q)\)。有两颗不同的有理素各自检出 (1) 的全局失败；一颗来自两侧线性因子，另一颗来自两侧非线性余因子。这里的整数 \(H-2\) 是由原坐标推出的上界，个别点的实际深度可以更小。

## 1. 有限域上可除的尖点与有理剩余同余

令 \(e=p-1,\ \lambda=1-\zeta_p,\ \mathcal O=\mathbf Z_p[\zeta_p]\)。作用 \((w,t)\mapsto(\zeta_pw,t)\) 给 \(J\) 上的圆分乘法，\(\lambda\) 同时表示相应的同源。\(T_pJ\) 是 \(\mathcal O\) 上秩一自由模：阶 \(p\) 自同构的商由 \(t\) 参数化，故有理 Tate 模没有不动部分，维数 \(2g=p-1\) 恰为 \(\mathbf Q_p(\zeta_p)\) 的次数；整格自由性由 \(\mathcal O\) 为离散赋值环得出。因此 \(J[\lambda^m]\) 是 \(\mathcal O/(\lambda^m)\) 上秩一自由模，\(L\) 生成 \(J[\lambda]\)。自然极化下 Rosati 对合将 \(\zeta_p\) 送为其逆，因为曲线自同构保极化。该曲线在 \(q\ne p\) 有好约化，包括 \(q=2\)，此处使用 \(t(1-t)=w^p\) 模型。[Greenberg 的费马商与圆分 Tate 模](https://www.numdam.org/item/CM_1980__42_3_345_0.pdf) · [该模型的挠点与极化核查](FERMAT_FIFTH_LAYER_AND_TRACE_SATURATION_ATTACK.md)

**引理。** 若在 \(J(\mathbf F_q)\) 有 \(p^r D=kL\ne0\)，则
\[
                          p^{r+1}\mid q^{p-1}-1 .                     \tag{3}
\]
若 \(q\equiv1\bmod p\)，则 \(p^{r+1}\mid q-1\)。

为证，取 \(f=\operatorname{ord}_p(q)\) 及算术 Frobenius \(F\)。在 \(\mathbf F_{q^f}\) 的全部圆分自同构有定义，因此 \(F^f\) 在 Tate 模上为一个 \(\mathcal O^\times\) 标量 \(\rho\)。与极化的 Weil 配对相容给 \(\rho\bar\rho=q^f\)。因 \(p^r D=kL\)，\(D\) 是 \(p\) 主点（其 \(p^{r+1}\) 倍为零），且 \((\lambda^e)=(p)\) 给 \(\lambda^{er}D\ne0,\ \lambda^{er+1}D=0\)。它在秩一模中生成 \(J[\lambda^{er+1}]\)。\(F^f\) 固定 \(D\) 故 \(\rho\equiv1\bmod\lambda^{er+1}\)。共轭保持 \((\lambda)\)，所以 \(q^f\equiv1\bmod\lambda^{er+1}\)。一个有理整数满足这个同余，必已满足模 \(p^{r+1}\) 的同余；因 \(p\nmid(p-1)/f\)，换为 \(q^{p-1}\) 给同一 \(p\) 赋值。非零 \(kL\) 在好约化后仍非零，因为 \(q\ne p\)。

若要计算尖点在这一有限域的实际可除深度，也有精确式
\[
       \sup\{r:kL\in p^rJ(\mathbf F_q)\}
          =\left\lfloor\frac{v_\lambda(\rho-1)-1}{e}\right\rfloor ,
                \qquad k\not\equiv0\bmod p .                         \tag{4}
\]
必要性在上段。反向若 \(\rho\equiv1\bmod\lambda^{er+1}\)，则全部 \(p^r\) 原像中的一个可取于 \(J[\lambda^{er+1}](\mathbf F_{q^f})\)。到 \(\mathbf F_q\) 作迹后其 \(p^r\) 倍为 \(f kL\)，再乘以 \(f\) 模 \(p\) 的逆即得。良约化使模 \(q\) 的形式群在乘 \(p\) 下可逆，故同一个局部除子类的整幂深度由其约化决定。

## 2. 两类互不相交的见证素

令 \(M_a^p=b+c,\ M_b^p=a+c,\ C_a=-a/M_a,\ C_b=-b/M_b\)，取带符号线性根和正整数余因子。各 \(C_i\) 与各自的 \(M_i\) 互素，四者的跨坐标准素支撑也不交；\(\gcd(a,b)=1\) 保证后者。每颗 \(q\mid C_i\) 均有 \(q=1\bmod p\)：它在另一对坐标之负比上给本原 \(p\) 次单位根。这些分解可直接由线性项与 \(\Phi_p\) 的互素性和费马方程取得。[原线性根与非线性余因子的定义](FERMAT_CYCLOTOMIC_VALUES_ON_OPPOSITE_COFACTORS.md)

LTE 给 \(v_p(a+b)=pH-1\)，故 \(b\equiv-a\bmod p^{pH-1}\)。直接计算得
\[
 \left(\frac{C_a}{C_b}\right)^p
 =\left(\frac ab\right)^{p+1}\frac{1+c/a}{1+c/b},\qquad
                v_p(C_a/C_b-1)=H-1.                                 \tag{5}
\]
确实第一因子是 \(1\bmod p^{pH-1}\)，第二因子减一的赋值恰为 \(H\)，因为 \(b-a\) 是 \(p\) 进单位。\(C_a/C_b\equiv1\bmod p\)，再用 LTE 除去一次 \(p\)。另一方面
\[
          v_p\!\left((M_a/M_b)^{p-1}-1\right)=H-1 .                  \tag{6}
\]
因为 \(((M_a/M_b)^p+1)=(a+b+2c)/(a+c)\) 有精确赋值 \(H\)，且 \((M_a/M_b)^p\equiv-1\bmod p\)。先取素于 \(p\) 的偶幂 \(p-1\)，再用 LTE 除去一次 \(p\) 即得。

由 (5) 必有一颗 \(q_N\mid C_a C_b\)，由 (6) 必有另一颗 \(q_M\mid M_aM_b\)，二者都满足
\[
      v_p(q^{p-1}-1)+v_p(v_q(ab))\ \le\ H-1.                         \tag{7}
\]
实际上若某一组的每颗素都违反 (7)，则分别以其原重数取幂全部等于 \(1\bmod p^H\)（线性组先取 \(p-1\) 次幂），有理比的乘积也如此，与 (5) 或 (6) 冲突。这里 \(|v_q(C_a/C_b)|\) 或 \(|v_q(M_a/M_b)|\) 正是 \(v_q(ab)\)。

取任一 \(q\mid ab\)，按 \(w,t\) 两个坐标作约化得到
\[
\begin{array}{c|ccc|ccc}
 &\bar P_a&\bar P_b&\bar P_c&\bar X_a&\bar X_b&\bar X_c\\\hline
 q\mid a &O&Q_1&Q_0& L&-2L& L\\
 q\mid b &Q_0&O&Q_1& 2L&-L&-L
\end{array} .                                                        \tag{8}
\]
当分母为单位，直接代入 \(t=-j^p/i^p\)；当 \(q\mid i\)，\(w_i\) 有极点，只能约化到 \(O\)。所以 \(\bar Z=3L\) 在两行都成立。若 \(Y\) 满足 (2)，其约化在两行均为非零尖点挠类。由 (3)、(7)，\(Y\) 在 \(q_M,q_N\) 两处均不可除 \(p^{H-1}\)。更精确，(4) 给其在这两处各自可除的最高层数，因而 \(d_{\mathbf Q}(Y)\) 受两者的较小值所限。对 \(X_a,X_b,X_c,Z\)，系数逐个通过 (2)。若 \(u,v,w\) 只有一行非零，结论适用于该行对应坐标的素，(7) 本身不指定是哪一行。

## 3. 野素的深度损失与一个实际非正则指数的反证

在 \(p\) 上两处有限尖点的局部参数分别为 \(w_a=bc/a^2,\ w_b=ca/b^2\)，各有赋值 \(H\)。超椭圆对合将一个尖点图送到另一个，且在 \(J\) 上为 \(-1\)。两参数之和为 \(c(a+b)(a^2-ab+b^2)/(a^2b^2)\)，赋值 \((p+1)H-1\)。所以在光滑尖点图的整形式群坐标中，\(Z\) 的一次项达到此深度，其他项均至少有深度 \(2H\)。第一级形式对数给 \(Z\in p^{2H-1}J(\mathbf Q_p)\)。结合第 2 节即证 (1)。[野素的 Néron 模型及形式群展开，式 (7)](FERMAT_INDIVIDUAL_QUOTIENT_DIVISION_AND_FORCED_NEGATIVE_RESIDUE_PRIMES.md)

因此在假想解上，这个特定点的局部可除深度比其全局深度至少多 \(H+1\)。特别，若对这个 Jacobian 及此 \(H\) 有
\[
           J(\mathbf Q)\cap p^{2H-1}J(\mathbf Q_p)
                                 \ \subseteq\ p^{H-1}J(\mathbf Q),      \tag{9}
\]
第二情形即告矛盾。更弱地，只要能把 (9) 应用于 \(Z\) 即可。若某指数有一个统一整数 \(d\)，使 \(J(\mathbf Q)\cap p^{j+d}J(\mathbf Q_p)\subset p^jJ(\mathbf Q)\) 对 \(j\ge1\) 成立，便排除所有 \(H\ge d\) 且 \(H\ge3\) 的反例。此处不假定一般指数确有这样小的 \(d\)。

对 \(p=16843\)，此前验证的唯一不规则指标为 \(16840\)。指定圆分杯积非零，连同该单指标谱，给 \(J(\mathbf Q)\cap p^jJ(\mathbf Q_p)=p^jJ(\mathbf Q)\) 对所有 \(j\ge1\) 成立。其具体输入为 \(B_{1,\omega^{-3}}\equiv243078176,\ B_{1,\omega^3}\equiv221629598\bmod p^2\)，分别满足所需的可除与不可除条件；Sharifi 定理 5.6 与式 (5.3) 将 Eisenstein 理想的生成元条件转为非零杯积。实际 Hecke 计算给 \((a_p-1)/p\equiv11873\bmod p\)，使 \(U_p-1\) 生成该理想；McCallum–Sharifi 的 Steinberg 线性关系在此谱有一维核，并给指定坐标为 \(15204\) 倍的非零标量。由此第 4 节的证书确实适用于该指数，代入 (9) 得第二情形反证。这里使用普通 Hecke 代数认证圆分杯积。这条推导给项目中原已排除的固定指数一条新的矛盾链；一般非正则指数仍缺 (9) 或另一项能够与 (7) 冲突的整体可除性。[原杯积定理及假设](https://arxiv.org/pdf/math/0501236) · [McCallum–Sharifi，第 5 节](https://www.math.ucla.edu/~sharifi/publ/pairing.pdf) · [项目的全局可除性证明、有限证书和适用范围](FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)
