# 第二情形三个尖点差的精确整幂深度

设 \(p\ge5\) 为素数，\(g=(p-1)/2\)，\(C:y^2=1-4w^p,\ J=\operatorname{Jac}(C)\)。取满足 \(a^p+b^p+c^p=0\) 的本原 \(p\) 进坐标，\(a,b\in\mathbf Z_p^\times,\ 0\ne c\in p\mathbf Z_p\)，写 \(H=v_p(c)\)。定义 \(Q_0=(0,1), Q_1=(0,-1), O=\infty\)。对 \((i,j,l)=(a,b,c),(b,c,a),(c,a,b)\) 置 \(P_i=(jl/i^2,(j^p-l^p)/i^p)\)，记
\[
  X_a=[P_a-Q_1],\quad X_b=[P_b-Q_0],\quad X_c=[P_c-O],\quad Z=X_a-X_b .
\]
\(\operatorname{dep}(D)=\sup\{n\ge0:D\in p^nJ(\mathbf Q_p)\}\) 取整 \(p\) 幂。

**定理 1（本稿推导）。** 全部素数 \(p\ge5\) 及 \(H\ge1\) 都有
\[
 \begin{split}
 \operatorname{dep}(X_a)=\operatorname{dep}(X_b)=\operatorname{dep}(X_c)&=H-1,\\
 \operatorname{dep}(X_a-4X_c)=\operatorname{dep}(X_b-4X_c)&=H,\\
 \operatorname{dep}(Z)&=2H-1.
 \end{split}                                                            \tag{1}
\]
令 \(u=(w_a/p^H)\bmod p\)，则对每个 \(k\in\mathbf Z\)，
\[
 \operatorname{dep}(Z+k p^H X_a)=
 \begin{cases} 2H,& k\equiv-6u\pmod p,\\ 2H-1,& k\not\equiv-6u\pmod p.\end{cases} \tag{2}
\]
对原坐标为整数的情形，最深方向可直接取为
\[
              Y_\circ=aZ+6cX_a=(a+6c)X_a-aX_b,\qquad
                          \operatorname{dep}(Y_\circ)=2H.                \tag{2a}
\]
这是因为 \(6c/(ap^H)\equiv-6u\bmod p\)，而 \(a\) 为 \(p\) 进单位；取任一满足 (2) 的整数 \(k\)，则 \(Y_\circ-a(Z+kp^HX_a)\) 是 \(p^{H+1}X_a\) 的整数倍。上界也由 \(w\,dw/y\) 的非零首项直接给出。
这给出旧下界的精确性和两个更深的线性组合。证明同时处理 \(4\in\mathbf Q_p^{\times p}\) 与 \(4\notin\mathbf Q_p^{\times p}\)。[此前的形式群下界](FERMAT_INDIVIDUAL_QUOTIENT_DIVISION_AND_FORCED_NEGATIVE_RESIDUE_PRIMES.md)

## 1. 在同一整模型上取局部对数

取 \(A=4\) 若 \(4\notin\mathbf Q_p^{\times p}\)；否则取 \(A\in\mathbf Z_p^\times\) 使 \(A^p=4\)。两者均有 \(A\equiv4\bmod p\)。置 \(s=1-Aw\)，写曲线方程为
\[
                        y^2=s^p+p\,h(s),\qquad h(s)\in\mathbf Z_p[s].
\]
取有限 \(w\) 图及通常的奇次超椭圆无穷远图所成的适当平坦模型 \(\mathcal C\)。特殊纤维 \(C_0\) 几何整，归一化为 \(\mathbf P^1_z\)，其中 \(s=z^2,y=z^p\)。唯一奇点在 \(z=0\)。无穷远图用 \(W=1/w,\ t=y/w^{g+1}\)，方程 \(t^2=W^{p+1}-4W\)，故无穷远的截面光滑。

记 \(\mathcal P=\operatorname{Pic}^0_{\mathcal C/\mathbf Z_p}\)，\(P=\mathcal P(\mathbf Z_p)\)，\(P^1\) 为约化核。曲线有光滑截面，各纤维几何整，故相对零次 Picard 群光滑分离，Lie 代数为 \(H^1(\mathcal C,\mathcal O)\)。这些事实也可由线丛提升的障碍 \(H^2(C_0,\mathcal O)=0\)、无穷远截面的刚化及 \(H^0(C_0,\mathcal O)=\mathbf F_p\) 得到。模型是正规曲面：它是局部完全交，余维一处正则，故 Serre 判据适用。平凡于一般纤维的线丛来自垂直 Cartier 除子，而整的约化特殊纤维是 \(p\) 的主除子，所以 \(P\hookrightarrow J(\mathbf Q_p)\)。其 Lie 格的对偶由
\[
                \omega_i=w^i\,dw/y,\qquad 0\le i\le g-1
\]
给出一组基。这可在双覆盖的两张图上用相对对偶化层生成元 \(dw/(2y)\) 与无穷远坐标验证，因 \(p\) 为奇数，因子 2 为单位。[McCallum，费马商的整模型，第 6 节](https://doi.org/10.1007/BF01459799) · [Stoll，命题 7.4 的正则模型计算](https://doi.org/10.1007/978-3-319-70566-8_28)

**引理。** \(2J(\mathbf Q_p)\subset P\)。若 \(4\notin\mathbf Q_p^{\times p}\)，已有 \(J(\mathbf Q_p)=P\)。

在后一情形 \(h(0)=(1-4^{1-p})/p\) 为单位，因为 \(\mathbf Z_p^\times=\mu_{p-1}(1+p\mathbf Z_p)\)，其中 \(p\) 次幂判别为 \(4^{p-1}\equiv1\bmod p^2\)。尖点处可由方程消去极大理想生成元 \(p\)，故曲面正则，其他点已光滑。任意有理零次类可写成有理除子，因为有截面 \(O\)；取闭包即为 Cartier 除子，纤维次数恒为零。

若 \(A^p=4\)，有 \(y^2=1-(1-s)^p=s(s^{p-1}+p\,b(s))\)，\(b(0)=1\)。在唯一可能非正则的局部环上取有限二重覆盖
\[
           s=x^2,\qquad y=xv,\qquad v^2=x^{2p-2}+p\,b(x^2).
\]
它由整元 \(x,v\) 生成，函数域次数为二，因为变号 \((x,v)\mapsto(-x,-v)\) 固定底域而非平凡，且一般处 \(v=y/x\)。底尖点的唯一上点为 \((p,x,v)\)。其二维局部环中 \(p\in(x,v)^2\)，故为正则局部环，特别是唯一分解整环。底局部环上的任一 Weil 除子拉上去是主除子；有限正规扩张中对主除子取范数、对各素除子用分歧与剩余次数公式，说明底除子的两倍为主。因此任意有理除子的闭包乘二是全模型上的 Cartier 除子，其特殊次数仍等于一般次数。引理得证。

## 2. 对数格的一条模 \(p\) 方程

令 \(V=\operatorname{Lie}(\mathcal P)(\mathbf Z_p)\)，\(\log\) 为局部阿贝尔群的对数。形式对数给 \(\log(P^1)=pV\)，且在 \(P^1\) 上单射。事实上整不变微分的总次数 \(j-1\) 齐次项积分后分母至多为 \(j\)；在 \(pV\) 上高阶项收缩。置
\[
                          \omega_*=(1-Aw)^{g-1}dw/y .
\]
**定理 2（本稿推导）。**
\[
        \log J(\mathbf Q_p)=\log P=
         \{v\in V:\langle\omega_*,v\rangle\equiv0\bmod p\}.             \tag{3}
\]

在特殊尖点处，归一化的局部参数是 \(z=y/s^g\)，完备局部环为 \(\mathbf F_p[[z^2,z^p]]\)。归一化的单位模此子环的单位给出 \(C_0\) 的广义 Jacobian；每个元素被 \(p\) 杀死。其有理群阶 \(p^g\)，因截断的 \(z\) 进滤过仅在间隙 \(1,3,\ldots,p-2\) 各留一个加法商。这也给出 \(H^1(C_0,\mathcal O)\) 的基 \(z,z^3,\ldots,z^{p-2}\)：取局部归一化环模尖点环，利用归一化 \(\mathbf P^1\) 的 \(H^1\) 消失即可。于是 \(pP\subset P^1\)，\(\log P\subset V\)。定义线性映射
\[
 \beta:\mathcal P(\mathbf F_p)\longrightarrow V/pV,\qquad
            D\bmod P^1\longmapsto \log(pD)/p\bmod p.
\]
约化满射来自光滑性。右边也就是 \(pD\) 在 \(P^1/P^2\) 的像。阶 \(p\) 的尖点类 \(L=[Q_0-O]\) 延伸到 \(P\)，因为两截面均光滑，且 \(\operatorname{div}((1-y)/2)=p(Q_0-O)\)，而亏格为正排除了阶一。因 \(P^1\) 无挠，其约化给 \(\ker\beta\) 中的非零元；所以 \(\operatorname{rank}\beta\le g-1\)。

为计算其像，在模 \(p^2\) 的模型上由 \(1+z^j\) 粘合线丛，\(j=3,5,\ldots,p-2\)。可取开集为尖点补集及去掉无穷远和 \(1+z^j\) 各特殊零点的有限图；在交上 \(s\) 可逆，故 \(z=y/s^g\) 有定义且粘合函数可逆。在归一化上 \(1+z^j\) 延伸为尖点邻域的单位，故该类有次数零。其 \(p\) 倍的模 \(p\) 粘合函数是 \(1+y^j\)，它在第二张开集上可逆。取掉这个平凡化后，\(p\) 倍的一级加法粘合类由
\[
                \frac{(1+z^j)^p-(1+y^j)}{p(1+y^j)}\pmod p             \tag{4}
\]
给出，符号取决于交上的统一粘合约定，并不改变所张空间。由于 \(z^2=s+p h(s)s^{-(p-1)}\)，交上有
\[
        \frac{z^{jp}-y^j}{p}\equiv
                    jg\,z^{p(j-2)}h(z^2)\pmod p .
\]
这由 \(z^p=z(z^2)^g,\ y=z s^g\) 展开至一阶得到。对 \(j\ge3\)，此项次数至少 \(p\)；分母 \(1+y^j\) 的常数为一，其余次数也至少 \(p\)。二项展开的其余部分最低项是 \(z^j\)，系数为一。因此 (4) 在 \(H^1(C_0,\mathcal O)\) 的间隙基中从第 \(j\) 阶起步，首项非零。各列三角，恰张成 \(z^3,\ldots,z^{p-2}\) 所在的余维一空间。这里 (4) 在尖点归一化的局部环中正则，故其在尖点环以外的间隙项就给出归一化正合列的上同调类。

在归一化上，\(\omega_*=s^{g-1}dw/y=-(2/A)z^{-2}dz\)。特殊纤维的 Serre 对偶是正规化处的留数配对，故这空间的唯一消失泛函由 \(\omega_*\) 生成。结合 \(pV\subset\log P\)，即得 (3) 在 \(P\) 上的断言。第 1 节引理说明 \(2\log J(\mathbf Q_p)\subset\log P\)，且 \(\log P\) 是 \(\mathbf Z_p\) 格；2 为单位，故两者相等。

还可直接核对没有用来构造三角矩阵的 \(j=1\) 列。在 (4) 的 Laurent 展开中，\(z^1\) 的系数为 \(1+g[s^{g+1}]h(s)\)：极部由 \(gz^{-p}h(z^2)\) 给出，乘 \((1+z^p)^{-1}\) 后的第二项仅含偶次，之后最低次数大于一。由 \(y^2=1-4A^{-p}(1-s)^p\)，对 \(1\le i<p\) 有 \([s^i]h\equiv1/i\bmod p\)。因此该系数等于 \(1+g/(g+1)=0\bmod p\)，与留数条件一致。

具体地，若 \(D\in P^1\)，\(\log D\in p^nV,\ n\ge1\)，则
\[
      D\in p^nJ(\mathbf Q_p)
       \quad\Longleftrightarrow\quad
      \langle\omega_*,\log D\rangle\equiv0\bmod p^{n+1}.                \tag{5}
\]
正向用 (3)。反向由 (3) 在 \(P\) 中取 \(\log D/p^n\) 的原像 \(D'\)。\(p^nD'\) 与 \(D\) 均在 \(P^1\)，该处对数单射，故相等。

## 3. 三个尖点的首项

写 \(I(D)=\langle\omega_*,\log D\rangle\)。在 \(Q_0\) 附近以 \(w\) 为参数，令 \(B(w)=[P(w)-Q_0]\)，\(y(P(w))\equiv1\bmod p\)。积分给
\[
       I(B(w))=w-\frac{A(g-1)}2w^2+
                   \sum_{d\ge3}b_d\,w^d/d,\qquad b_d\in\mathbf Z_p .
\]
对合给 \(X_a=-B(w_a),X_b=B(w_b)\)。由 \(p\) 次幂提升指数公式，
\[
 v_p(a+b)=pH-1,\quad v_p(w_a+w_b)=(p+1)H-1,\quad
          w_a\equiv-c/a,\quad w_b\equiv c/a\pmod {p^{H+1}} .
\]
因 \(dH-v_p(d)>2H\) 对 \(d\ge3\) 成立，得到
\[
 I(X_a)\equiv I(X_b)\equiv c/a\bmod p^{H+1},\qquad
 I(Z)\equiv A(g-1)w_a^2\bmod p^{2H+1}.                                \tag{6}
\]
对全部 \(\omega_i\) 同样积分均知 \(\log X_a,\log X_b\in p^HV\)，\(\log Z\in p^{2H}V\)，后者使用同一线性项的抵消。

在 \(O\) 的参数 \(t\) 下，\(W=-t^2/4+O(t^{2p+2})\)，\(\omega_*=-(W-A)^{g-1}dW/t\) 的常数微分系数为 \((-A)^{g-1}/2\)。又
\[
                  t(P_c)=\frac{(a^p-b^p)c}{(ab)^{g+1}}
                    \equiv 2(-1)^{g+1}c/a\bmod p^{H+1}.
\]
全部 \(\omega_i\) 在此有整展开，给出 \(\log X_c\in p^HV\)，且
\[
                  I(X_c)\equiv 4^{g-1}c/a
                         \equiv c/(4a)\bmod p^{H+1}.                    \tag{7}
\]
所有四个原类均属于 \(P^1\)，因为原点与所减截面在同一光滑剩余圆盘。每个具有 \(p^n V\) 中对数的此类至少可除 \(p^{n-1}\)，因对数在 \(P^1\) 上给出 \(pV\)。由 (5)–(7) 得三单点及差点的精确深度。

对 \(X_a-4X_c\) 与 \(X_b-4X_c\)，(6)–(7) 及 (5) 说明它们可除 \(p^H\)。用另一整微分 \(dw/y\) 检测上界：它在 \(Q_0\) 的一次积分系数为一，在无穷远的消失阶为 \(2g-2>0\)，故两个组合的此项对数赋值恰为 \(H\)。由 (3) 排除 \(p^{H+1}\) 可除，证得 (1)。

对 \(Z+kp^HX_a\)，用 (6) 并除以 \(p^{2H}\)，模 \(p\) 的结果为 \(A(g-1)u^2-ku\)，其中 \(A(g-1)\equiv-6\bmod p\)。由 (5) 得 (2) 的升层分支。在升层分支，以 \(w\,dw/y\) 检测：其 \(Q_0\) 积分首项为 \(w^2/2\)，所以在 \(Z\) 上首项为 \(-w_a^2\bmod p^{2H+1}\)，在 \(kp^HX_a\) 上已属 \(p^{3H}\)。由 (3) 排除再升一层，(2) 得证。

## 4. 三个坐标生成的局部格

进一步取 \(p\ge7\)，使 \(g\ge3\)。令 \(k\) 满足 (2) 中的同余，置 \(Y_1=X_a,\ Y_2=X_a-4X_c,\ Y_3=Z+kp^HX_a\)。对 \(\alpha_i\in\mathbf Z\)（令 \(v_p(0)=+\infty\)），有完整的等式
\[
 \operatorname{dep}\Big(\sum_{i=1}^3\alpha_iY_i\Big)
  =\min\{H-1+v_p(\alpha_1),\ H+v_p(\alpha_2),\ 2H+v_p(\alpha_3)\}.       \tag{8}
\]
三行换基的行列式绝对值为 4，是 \(p\) 进单位。因而 (8) 也决定原三元组全部整系数线性组合的深度。

具体地，以 \(e_i\) 表示 \(V/pV\) 中 \(\omega_i\) 的对偶坐标，记 \(\Lambda=\log J(\mathbf Q_p)\)。由 (3)，\(pV/p\Lambda\) 为一维，是 \(\Lambda/p\Lambda\to V/pV\) 的核。\(p^{1-H}\log Y_1\) 的像生成该核，因为 \(p^{-H}\log X_a\bmod pV\) 是 \(e_0\) 的非零倍数，且其在 \(\omega_*\) 下非零。\(p^{-H}\log Y_2\) 投入 \(V/pV\) 后属于 \(\langle e_0,e_{g-1}\rangle\)，且 \(e_{g-1}\) 系数非零；这是有限尖点和无穷远点的一阶积分给出的。\(p^{-2H}\log Y_3\) 在同一空间只可能有 \(e_0,e_1\) 分量，且 \(e_1\) 系数非零；这来自 \(B(w_a)+B(w_b)\) 的二阶积分，其余各 \(\omega_i,\ i\ge2\) 的次数都至少为三。因 \(0,1,g-1\) 两两不同，三个归一向量模 \(p\Lambda\) 独立。于是生成子格在 \(\Lambda\) 中相对于其饱和格的初等因子是 \(p^{H-1},p^H,p^{2H}\)。对数上的最小赋值判据转回群时，正深度用 (5)，深度零直接用 (3)。这就证明 (8)，也说明任何给出这三个有理点的假想反例都要求 \(\operatorname{rank}J(\mathbf Q)\ge3\)。

## 5. 真实侧素与局部核元素的阶

式 (1)–(2) 的不可除上界对任何有理类都自动给出整体上界。若已证 \(J(\mathbf Q)\cap p^nJ(\mathbf Q_p)=p^nJ(\mathbf Q)\)，相应深度的可除下界也转入 \(J(\mathbf Q)\)。特别是 \(p=16843\) 的已有饱和定理遇到假想第二情形坐标时，给出 \(X_a-4X_c,X_b-4X_c\in p^HJ(\mathbf Q)\) 和指定的 \(Z+kp^HX_a\in p^{2H}J(\mathbf Q)\)。一般 \(p\) 的全局饱和仍须独立证明；这些当地上界与整系数线性组合本身没有给出全指数矛盾。[项目内的有理群饱和判据和 \(16843\) 的证书](FERMAT_RESTRICTED_CUP_AND_RATIONAL_SATURATION.md)

现在设 \(p\ge37,\ H\ge3\)，且坐标来自本原非零整数解。侧素定理为这组整数给出两颗不同的素 \(q_M,q_N\mid ab\)，分别来自原方程中的侧线性根和非线性余因子。若一有理类在这两处都约化为某个非零的 \(L\) 倍数，则其在两处各自均不可除 \(p^{H-1}\)。这里两颗见证素均依赖原坐标。[两类侧素的存在与约化表，式 (3)、(7)、(8)](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

对 \(Y_3=Z+kp^HX_a\)，在任一 \(q\mid a\) 或 \(q\mid b\) 处，\(Z\) 的约化均为 \(3L\)，\(X_a\) 的约化为 \(L\) 或 \(2L\)。由于 \(pL=0\)，有 \(\bar Y_3=3L\ne0\) 于全部这些素数。\(Y_2=X_a-4X_c\) 在两类处的约化依次为 \(-3L,6L\)，也均非零。若 \(d_{\mathbf Q}\) 代表有理群的整幂深度，得到
\[
 \operatorname{dep}(Y_2)-d_{\mathbf Q}(Y_2)\ge2,\qquad
 \operatorname{dep}(Y_3)-d_{\mathbf Q}(Y_3)\ge H+2.                    \tag{9}
\]
用 (2a) 的 \(Y_\circ\) 时，两类侧素上均有 \(\bar Y_\circ=3aL\ne0\)，故第二个不等式以及下述核元素阶界都适用于这个由原坐标唯一写出的有理类。
故任何能把这一 \(Y_3\) 的野素整除转到有理群的定理，只须确保有理深度达到 \(H-1\)，便会同这两颗实际侧素冲突。

还有一个保留元素阶的表述。第 2 节已证 \(\ker\beta\) 恰一维。第 1 节告诉我们 \(J(\mathbf Q_p)\) 的全部 \(p\) 主挠点在 \(P\) 中；它们的约化单射入 \(\ker\beta\)，因为 \(pP\subset P^1\) 且 \(P^1\) 无挠。故当地 \(p\) 主挠群恰为 \(\langle L\rangle\)，其中非零元都不能在当地再除 \(p\)。若 \(Y_3=p^{H-1}D+T\) 于有理群，\(T\) 为有理挠点，则可将素于 \(p\) 的挠部分吸收到 \(D\)。因为 \(Y_3\) 已在当地可除 \(p\)，余下 \(T\in\langle L\rangle\cap pJ(\mathbf Q_p)=0\)，与侧素界矛盾。因此 \(Y_3\) 在有限生成自由群 \(J(\mathbf Q)/J(\mathbf Q)_{\rm tors}\) 中的深度也至多为 \(H-2\)。特别地，
\[
 \ker\!\left(J(\mathbf Q)/p^{2H}J(\mathbf Q)\longrightarrow
             J(\mathbf Q_p)/p^{2H}J(\mathbf Q_p)\right)
       \quad\hbox{有一个阶至少为 }p^{H+2}\hbox{ 的元素}.                 \tag{10}
\]
取 \(Y_3\) 的类即可，其在自由商模 \(p^{2H}\) 中已有所述秩一循环子群的阶。这条必要条件保留了局部至整体失败的大小。固定第五层挠点域的分裂类群因而须有商 \((\mathbf Z/p^4)^{p-5}\)。[从核元素到分裂类群的证明](FERMAT_SPLIT_CLASS_GROUP_OF_THE_FIFTH_TORSION_FIELD.md)

另对 \(p=5,7,11,37,1093,3511\)，各取 \(H=1,2,3,4\) 和两组单位，通过开 \(p\) 次根取得 48 个局部费马点。以 \((1-4w^p)^{-1/2}\) 的二项级数直接积分，两支微分独立检出 (2a) 的升层和停止层。此计算覆盖两种约化分支，定理的一般证明见第 1–4 节。[逐点坐标与积分复核](verify_fermat_diagonal_and_cusp_depths.py)
