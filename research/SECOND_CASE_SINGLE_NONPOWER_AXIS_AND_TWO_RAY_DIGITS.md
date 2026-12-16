# 两条临界幂轴与一条非幂轴的逐素二择

设 \(p\ge11\)，\(a^p+b^p+c^p=0\) 为非零本原整数解，\(p\mid c\)，\(h=v_p(c)\ge3\)。令 \(F=\mathbf Q(\rho),\ \rho^2+\rho+1=0\)，\(\delta=\rho-\rho^2\)，\(R=\mathcal O_F\otimes\mathbf Z_p\)。对 \(p\) 单位取忽略 Teichmüller 因子的 \(\log_p\)。以
\[
              \mathcal R(x)=p^{-1}\big(\operatorname{Tr}\log_p x,
                                  (\log_p x-\log_p\bar x)/\delta\big)
\]
读圆分、反圆分两座塔。\(p\ge5\) 时这两个坐标给 \(p^{-1}\log_p x\) 的整基变换。在 \(F\) 的射线类群中，两坐标模 \(p^n\) 对应这两座塔的第 \(n\) 层，因为 \(F\) 类数一、整体单位阶六，而主单位对数给出 \(pR\)。[射线类群的正合列及互反律，Milne，第 V 章](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=158)

取 \(\gamma=\gcd_F(a-\rho c,b-\rho^2c)\)，三条定向轴写为
\[
 (A_X,A_Y,A_Z)=\gamma^{-1}\big(\rho(a-\rho c),\ b-\rho a,\ -(b-\rho^2 c)\big).
\]
\(Y\) 轴为中央轴。三数之和为零，理想两两互素；令 \(U_i=NA_i\)，其每颗素 \(q\) 有唯一方向 \(\pi_q\) 且取足重数 \(n_q=v_q(U_i)\)。所有这些素均满足 \(q\equiv1\bmod 3p^2\) 和 \(\mathcal R(\pi_q)\in p\mathbf Z_p^2\)，无需类群谱条件。令 \(e_i=\min_{q\mid U_i}v_p(n_q)\)，空轴取 \(+\infty\)。已有三轴结论给最小的两个指数之和至多 \(h-2\)。[原轴的逐素分裂](FERMAT_ANTICYCLOTOMIC_ENDPOINT_AND_SMALL_COORDINATE_FACTORS.md#4-零相位的逐素分裂及第二情形的精确精度) · [三个幂指数的界，式 (7)](SECOND_CASE_EISENSTEIN_AXES_AND_PRIMITIVE_QUOTIENT_RAY_DEPTHS.md)

## 1. 临界两幂轴上的两个互素因子【本稿推导】

假设有两轴 \(I,J\) 满足 \(e_I,e_J\ge t=h-2\)，余轴为 \(K\)；于是 \(e_K=0\)、\(\min(e_I,e_J)=t\)。由主理想性和六次单位可唯一开 \(p\) 次根，取 \(x^{p^t}=A_I,y^{p^t}=A_J\)。置
\[
 B_k=x^{p^{t-k}}+y^{p^{t-k}}\quad(0\le k\le t),\qquad
 D_0=B_t,\quad D_j=B_{t-j}/B_{t-j+1}\quad (1\le j\le t).
\]
则 \(-A_K=\prod_{j=0}^tD_j\)。各因子理想互素；在 \(D_j\) 上 \(-x/y\) 的剩余阶恰为 \(p^j\)。每一项收进相应素的全部 \(n_q\)。这是因为 \(p\nmid U_K\)，温和剩余特征下 \(p^t\) 次单位根可分，且 \(x,y\) 互素。这个分层及在 \(\mathbf Q(\zeta_p)\) 上另一个字符的正层读数已见两幂行稿。[两幂行的分解、权一字符及式 (17)](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

**定理。** 以下两种情况恰有一种成立。

1. \(\mathcal R(D_0)/p\) 模 \(p\) 非零。此时 \(\mathcal R(D_1)/p\) 为其相反数。\(ND_0,ND_1\) 各含一颗原重数与 \(p\) 互素的真素，且所取的两颗都在两座塔的第二层中至少有一座不分裂。
2. \(\mathcal R(D_0),\mathcal R(D_1)\) 都属于 \(p^2\mathbf Z_p^2\)。此时 \(e_I=e_J=t\)，而且可在 \(U_I,U_J\) 各取一颗真素，使其 \(v_p(n_q)=t\)，两颗素的 \(\mathcal R(\pi_q)/p\) 在 \(\mathbf F_p^2\) 中线性无关。

若 \(\max(e_I,e_J)>t\)，只能出现第一种情况，且可在其两颗素上同时指定 \(v_p(q-1)=2\)。

**证明。** 写 \(c_0=c/(ap^h)\in\mathbf Z_p^\times\)，
\[
     (\kappa_X,\kappa_Y,\kappa_Z)=(\rho,\rho^2,1),\qquad
     (d_X,d_Y,d_Z)=(-\rho,0,\rho^2).
\]
逐素的首层分裂及 \(e_I,e_J\ge t\) 给 \(\log_p A_I,\log_p A_J\in p^{t+2}R=p^hR\)。设 \(l_i=p^{-h}\log_p A_i\bmod pR\)。由 \(v_p(a+b)=ph-1\) 有
\[
 A_i\equiv(a/\gamma)\kappa_i(1+p^h c_0d_i)\pmod {p^{h+1}R}.
\]
故第三轴的 \(l_K\) 也有定义，且 \(l_I-l_J=c_0(d_I-d_J)\) 为 \(R/pR\) 的单位。对 \(0\le k\le t\) 取 \(\alpha_k\in\mu_3\) 满足 \(\alpha_k^{p^k}=\kappa_I/\kappa_J\)，置
\[
                         L_k=\frac{\alpha_k l_I+l_J}{1+\alpha_k}\in R/pR .
\]
两根的 Teichmüller 部分之比恰为 \(\alpha_k\)，其和仍是一个 Teichmüller 单位，因为 \(1+\alpha_k=-\alpha_k^2\)。将其提出，对余下主单位取对数得
\[
                    p^{-(h-k)}\log_p B_k\equiv L_k\pmod {pR}.          \tag{1}
\]
这里 \(h-k\ge2\)，所以线性展开足够。因此 \(\log_p D_0/p^2\equiv L_t\)，而 \(\log_p D_1/p^2\equiv-L_t\)。若 \(L_t\ne0\)，由每颗轴素首层分裂，两个带原重数乘积中必各有一项重数非零模 \(p\)，且其第二层向量非零。

若 \(L_t=0\)，则 \(l_J=-\alpha_t l_I\)，而 \(l_I-l_J\) 为单位，故 \(l_I\) 是单位。乘以该单位将 \(1,-\alpha_t\) 的 \(\mathbf F_p\) 基送到 \(l_I,l_J\)，两者线性无关。这也适用于 \(p\) 分裂时的乘积环。现在 \(p^{-1}\mathcal R(x),p^{-1}\mathcal R(y)\) 模 \(p\) 是这两向量在迹及反共轭坐标下的像。按两轴上各颗素展开两者的行列式，某一对素的行列式模 \(p\) 非零，且 \(n_q/p^t\) 在各自素处非零模 \(p\)。得第二种情况。

若 \(e_I>t\)，则 \(l_I=0\)，且 \(l_J=c_0(d_J-d_I)\)。因此 \(L_t=-\alpha_t c_0(d_J-d_I)\) 是 \(c_0\) 乘一个六次单位根。它的迹为 \(\pm c_0\) 或 \(\pm2c_0\)，在模 \(p\) 非零。\(e_J>t\) 时用同理或交换轴。这时前两个因子的圆分坐标均在第二层首次非零；因 \(q\equiv1\bmod p^2\)，各自可选 \(v_p(q-1)=2\) 且 \(p\nmid n_q\) 的素。

## 2. 最小深度与唯一低重数素【本稿推导】

若 \(h=3\)，无论哪一条轴发生第二情形，只要三个 \(U_i\) 中总共恰有一颗素 \(q_*\) 的 \(n_{q_*}\) 与 \(p\) 互素，就必须有
\[
       (e_K,e_I,e_J)=(0,1,1),\qquad
       q_*\equiv1\pmod {3p^3},\qquad
       \mathcal R(\pi_{q_*})\in p^2\mathbf Z_p^2 .                     \tag{2}
\]
而两条幂轴另有第一节定理第 2 项的两颗素。这实际上适用于 \(t=h-2\) 的临界两幂轴，将 \((0,1,1)\) 换作 \((0,t,t)\) 即可。确实 \(\log_p A_K\in p^hR\)，同一轴上除 \(q_*\) 外的全部重数为 \(p\) 倍数且各素已分裂于首层。将它们从 \(\mathcal R(A_K)\) 减掉，便得 \(\mathcal R(\pi_{q_*})\equiv0\bmod p^2\)。第一种情况需要两颗不同的低重数素，故必在第二种情况。式 (2) 将唯一例外限制为至少 \(6p^3+1\) 的有理素。

两条幂轴又**各自**含一颗 \(v_p(n_q)=t,\ v_p(q-1)=2\) 的素。因为在 \(L_t=0\) 时，\(l_I=(l_I-l_J)/(1+\alpha_t)\) 与 \(l_J=-\alpha_t l_I\) 都是 \(c_0\) 乘一个六次单位根，两条迹均为单位。在每条轴对正坐标求和即得。这一逐轴选择与第一节行列式的选择分别成立。

还可以直接检验共同有理整数 \(G=N\gamma\) 的一位。令
\[
 D=\frac{\alpha_t d_I+d_J}{1+\alpha_t},\quad T=\operatorname{Tr}D,\quad
 B=(D-\bar D)/\delta .
\]
单例分支的必要条件为
\[
    (G/a^2)^{p-1}\equiv1+(p-1)T(c/a)\pmod {p^{h+1}},\qquad
    (\gamma/\bar\gamma)^{p-\epsilon}\equiv
        1+(p-\epsilon)B\delta(c/a)\pmod {p^{h+1}R},                 \tag{2a}
\]
其中 \(\epsilon=(\frac{-3}{p})\)。事实上由 \(L_t=0\) 得
\(\log_p(\gamma/a)\equiv D(c/a)\bmod p^{h+1}R\)；正、负两个幂消掉各自的 Teichmüller 部分。下面两列按 \(p^t\bmod3\) 给出 \((T,B)\)。

| 两条幂轴 | \(1\) | \(-1\) |
|---|---|---|
| \(X,Y\) | \((-1,-1)\) | \((2,0)\) |
| \(Y,Z\) | \((1,-1)\) | \((-2,0)\) |
| \(X,Z\) | \((0,0)\) | \((0,-2)\) |

若 (2a) 任一项失败，则 \(L_t\ne0\)，已经可在 \(D_0,D_1\) 各取一颗低重数素。

若另有两幂行稿式 (17) 的谱假设，或有至多十七个不规则指标时已证的对应逐素结论，则 \(q_*\) 必属于 \(ND_1\)，并在原 \(\mathbf Q(\zeta_p)\) 的权一塔第二层不分裂。这与它在 \(F\) 两座阿贝尔塔的第二层均分裂兼容；前述权一塔在不同的底域上。若不规则指标至多十七个，原权一提升稿还给一颗位于普通方向的低重数素。[原谱假设与式 (17)](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md) · [至多十七个指标的两素结论](FERMAT_WEIGHT_ONE_LIFTS_AT_RESIDUAL_AND_SIDE_PRIMES.md)

## 3. 惰性指数的偶数剩余阶【本稿推导】

若 \(p\equiv1\bmod3\)，所有 \(\alpha_k\) 相同，式 (1) 在各根层给相同首位。若 \(p\equiv2\bmod3\)，则相邻 \(\alpha_k\) 互为共轭。设第一节第二种情况成立。在所有偶数 \(2\le j\le t\)，有
\[
   p^{-(j+1)}\log_p D_j\equiv \pm\delta(l_I-l_J)\ne0\pmod {pR}.      \tag{3}
\]
事实上 \(D_j=B_{t-j}/B_{t-j+1}\)，后一项独自决定此位。系数 \(\alpha/(1+\alpha)=-\alpha^2\) 变成其共轭时相差 \(\pm\delta\)，而该层的奇偶与 \(k=t\) 相反。若余下的非幂轴是侧轴，则 \(d_I-d_J\in\{\pm\rho,\pm\rho^2\}\)；\(\operatorname{Tr}(\delta(d_I-d_J))=\pm3\)，故在每个这样的 \(j\) 都有真素满足
\[
          v_p(n_q)+v_p(q-1)\le j+1,\qquad q\mid ND_j .
\]
这些素原已满足 \(v_p(q-1)\ge j\)，于是每个偶数层都含 \(v_p(n_q)\le1\) 的不同素。若唯一的 \(p\nmid n_q\) 素在 \(D_1\) 上，则这些偶数层分别给 \(v_p(n_q)=1\) 且 \(v_p(q-1)=j\)。若非幂轴为中央轴，\(d_I-d_J=\pm1\)，(3) 为纯反共轭首位，仍能在每个偶数层取一颗 \(v_p(n_q)\le j-1\) 的素。这里两类取向的差异来自同一原坐标在 \(p\) 处的展开。

对 \(p=5,7,11,13,17,19\)、\(t=1,2,3,4\) 及三个不同轴对，将共同的 \(p^{-h}\log_p(a/\gamma)\) 最低位跑遍整个 \(R/pR\)，由实际局部开根独立计算各 \(D_j\) 的两个首位。共 12168 组，其中 72 组 \(L_t=0\)，与每一组 \((p,t,I,J)\) 恰有一个消去值相符。[两座塔及惰性偶层复核](verify_two_power_axis_ray_digits.py)

## 4. 两条底域塔均分裂与原权一塔第二层非分裂的交域【本稿推导】

设 \(K=\mathbf Q(\zeta_p),\ E=FK,\ \Delta=\operatorname{Gal}(E/F)\)。记 \(W_1\subset W_2\) 为原权一塔在 \(K\) 上的前两层，则 \(W_1=K(\sqrt[p]p)\)，\(W_2/K\) 为 \(p^2\) 次循环扩张，\(\Delta\) 在其群上作用为 Teichmüller 字符 \(\omega\)。这里的权取在 Galois 群上。\(E/K\) 次数为二，与塔的 \(p\) 次数互素。[权一塔的构造](FERMAT_SECOND_RADICAL_AND_BERNOULLI_DIGITS.md) · [坐标轴上使用的归一化](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

取 \(F\) 的圆分、反圆分塔各任意有限层，并取 \(E\) 中任意有限组元素的 \(p\) 次根，包括 \(\sqrt[p]p\)。把该组元素的全部有理共轭也加入，使它们在 \(E\) 上的 Kummer 域 \(P\) 对 \(\mathbf Q\) 正规。记 \(L\) 为以上所取各域与 \(E\) 的合成。则
\[
                        L\cap EW_2=EW_1 .                              \tag{4}
\]
实际上 \(L/E\) 的群嵌入两部分群的直积，第一部分来自 \(F\) 上的阿贝尔塔，\(\Delta\) 在它上面作用平凡；第二部分 \(\mathrm{Gal}(P/E)\) 的指数至多 \(p\)。这些群在 \(E\) 上都阿贝尔，故共轭作用与 \(\Delta\) 元素的提升无关。\(p-1\) 在 \(\mathbf Z_p\) 中可逆，在该嵌入上取 \(\omega\) 幂等投影，可知 \(\mathrm{Gal}(L/E)\) 的 \(\omega\) 分量指数至多 \(p\)。因此它不能有 \(EW_2/E\) 的 \(p^2\) 次 \(\omega\) 商；唯一中间域 \(EW_1\) 确已包含在 \(L\)。证毕。

依 (4)，在 \(L\) 完全分裂的有理素中，恰有比例 \((p-1)/p\) 在 \(W_2\) 不分裂。这是因为 \(LEW_2/L\) 的 \(p-1\) 个非单位元构成在整个有理 Galois 群中共轭稳定的集合。可同时指定 \(q\) 在 \(F\) 两座塔任意固定深度分裂，并满足全部首层单位开根条件，其中包括 \(1+\rho^{\pm1}\zeta_p^i\)。[Chebotarev 密度定理，Milne，定理 8.31](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=149)

在最低深度的单非幂轴分支，这些素还能实现所用的原方程的 \(q\) 进限制。以非幂轴按两幂行稿的取向 \(b-\rho c\) 为例，预先在 \(P\) 加入三条有权坐标和之比对应的两个根与 \(((\zeta_p-\rho^2)/(\zeta_p-\rho))^{1/p}\) 及其共轭，即该稿式 (3) 的三个根。对 \(q\) 处选一个本原 \(p\) 次根 \(\eta\)，令 \(b/c=\rho+q^n\)，其中 \(n\) 是任一与 \(p\) 互素的正整数。\(a/c\) 在 \(\rho^2\eta\) 处 Hensel 提升以满足原费马方程，因导数为单位。选共同标量 \(c\) 使第一条有权坐标和为一；其余两个和的比由选入的单位根式保证为 \(p\) 次幂。于是在标记处 \(v_q(V)=n\)，两条幂轴的负比在标记和共轭处依次约化为 \(1\) 及 \((\eta-\rho^2)/(\eta-\rho)\)，两处均可开 \(p\) 次根。[三条比值的精确取向与局部提升](FERMAT_TWO_POWER_ROWS_AND_MARKED_PRIME_FACTORS.md)

在标记分量选择 \(-x/y\) 的剩余为一个本原 \(p\) 次根，使该素位于 \(D_1\)；在共轭分量，负比的剩余异于一，故 \(x+y\) 同样是单位。当地两个分量的公因子生成元均可乘一个当地单位的 \(p\) 次幂，从而把 \(x+y\) 同时归一为一，保持两条轴的幂以及第三轴的赋值。这样还实现单低重数素分支所要求的 \(D_0\) 当地开根。此处允许自由选择真正局部的公因子生成元；对一个整数解，两个位置的选择还必须来自同一个全局公因子。式 (4) 及这些局部点说明，仅从上述根式、当地原等式及任意固定的底域射线层，推不出权一第二层分裂。将该约束传给同一个全局 \(\gamma\) 仍是缺口。
