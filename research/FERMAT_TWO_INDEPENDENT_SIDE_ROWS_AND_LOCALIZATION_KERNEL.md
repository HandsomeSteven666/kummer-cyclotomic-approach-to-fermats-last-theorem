# 两个坐标各自的见证素与二维局部化核

设 \(p\ge37\) 为素数，\(a^p+b^p+c^p=0\) 是假定的本原非零整数解，\(H=v_p(c)\ge3\)。令 \(e=p-1\)，对素 \(q\mid i,\ i=a,b\)，定义
\[
             \sigma_i(q)=v_p(q^e-1)+v_p(v_q(i)).
\]
使用商 \(C:t(1-t)=w^p\)、\(J=\operatorname{Jac}(C)\)，有理尖点差 \(L\) 的阶为 \(p\)。令 \(X_a,X_b,X_c\) 为相对于 \(Q_1,Q_0,O\) 校正的商点类；\(Z=X_a-X_b,\ Y=X_a-4X_c,\ V=aZ+6cX_a\)。由三个尖点上的精确局部格，
\[
 \operatorname{dep}_{\mathbf Q_p}(Y)=H,\qquad
 \operatorname{dep}_{\mathbf Q_p}(V)=2H.
\]
\(Y,V\) 的局部对数线性无关。当地的 \(p\) 主挠群与有理的 \(p\) 主挠群都是 \(\langle L\rangle\)。[精确深度和三维格，式 (2a) 与第 4–5 节](FERMAT_EXACT_WILD_DEPTHS_AT_THE_THREE_CUSPS.md)

**定理（本稿推导）。** 存在不同的素数 \(q_a\mid a,\ q_b\mid b\)，各自满足 \(\sigma_i(q_i)\le H\)，且至少一侧可取 \(\sigma_i(q_i)\le H-1\)。因此
\[
 \dim_{\mathbf F_p}\ker\!\left(J(\mathbf Q)/pJ(\mathbf Q)
               \longrightarrow J(\mathbf Q_p)/pJ(\mathbf Q_p)\right)\ \ge 2.  \tag{1}
\]
在模 \(p^{2H}\) 的同一局部化核中，有子群
\[
                              \mathbf Z/p^{H+2}\ \oplus\ \mathbf Z/p.    \tag{2}
\]
若两侧都可取 \(\sigma_i(q_i)\le H-1\)，第二因子可提高为 \(\mathbf Z/p^2\)。两颗素必须分别整除不同坐标，才能给出下面行列式非零的两行。

## 1. 在每一个坐标上分别选素

由第二情形的整数分解，取带符号整数 \(M_a^p=b+c,\ M_b^p=a+c\) 与正整数 \(C_a=-a/M_a,\ C_b=-b/M_b\)。每个 \(M_i\) 与相应 \(C_i\) 互素，且 \(\gcd(a,b)=1\)。于是四个因子的素支撑两两不交，各自的素重数等于在原坐标中的重数。[侧根、余因子及原有两类见证，式 (5)–(7)](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

先固定 \(i=a\)，令 \(j=b\)。若所有 \(q\mid i\) 均有 \(\sigma_i(q)>H\)，将 \(q^{e v_q(i)}\) 相乘，由提升指数公式得
\[
                       i^e\equiv M_i^e\equiv1\pmod {p^{H+1}}.
\]
于是 \((j+c)^e=(M_i^e)^p\equiv1\bmod p^{H+2}\)。原方程给 \(v_p(a+b)=pH-1\)，从而 \(j^e\equiv i^e\equiv1\bmod p^{H+1}\)。相除迫使 \((1+c/j)^e\equiv1\bmod p^{H+1}\)，但其减一的赋值恰为 \(H\)。这就证明存在 \(q_a\mid a\) 满足所需界；互换 \(a,b\) 同样给 \(q_b\)。这两颗素必不同。下面还确定哪一侧可能损失一层。

对 \(p\) 进单位 \(x\) 写 \(T(x)=\log(x^e)\)，于是 \(v_pT(x)=v_p(x^e-1)\)。若一个非零整数因子 \(D\) 是 \(M_i\) 或 \(C_i\) 且 \(T(D)\ne0\)，从 \(T(D)=\sum_{q\mid D}v_q(D)T(q)\) 可选 \(q\mid D\) 使 \(\sigma_i(q)\le v_pT(D)\)。设 \(\tau=T(a),\ t_0=v_p(\tau),\ \eta=c/a\)。由 \(v_p(a+b)=pH-1\) 有 \(T(b)\equiv\tau\bmod p^{2H}\)。直接代入两条线性根的等式得
\[
        pT(M_a)\equiv\tau-e\eta,\qquad
        pT(M_b)\equiv\tau+e\eta \pmod {p^{2H}}.                        \tag{3}
\]
这里 \(c/b\equiv-\eta\bmod p^{2H}\)，且对 \(v_p(x)=H\) 的 \(x\)，有 \(\log(1+x)\equiv x\bmod p^{2H}\)。再用 \(T(C_i)=T(i)-T(M_i)\)。

- 若 \(t_0<H\)，四个因子的 \(T\) 值均有赋值 \(t_0-1\)。因此有四颗各属不同因子的素，其 \(\sigma_i\le t_0-1\)。由于这些因子是 \(p\) 进单位整数，必有 \(t_0\ge2\)。
- 若 \(t_0\ge H\)，在 \(\mathbf F_p\) 中写 \(r=\tau/p^H,\ d=e\eta/p^H\ne0\)。若 \(r\notin\{d,-d\}\)，四个因子的 \(T\) 值均有赋值 \(H-1\)，故各有一颗 \(\sigma_i\le H-1\) 的素。
- 若 \(r=\pm d\)，恰有一侧在 (3) 中抵消到更深层。另一侧的两个因子均有一颗 \(\sigma_i\le H-1\) 的素。在抵消侧，\(T(i)\) 的赋值恰为 \(H\)，而 \(T(M_i)\) 及 \(T(C_i)\) 已有赋值至少 \(H\)。两者相加为 \(T(i)\)，故至少一个因子的赋值恰为 \(H\)，其中有一颗 \(\sigma_i\le H\) 的素。

由此每个假想解至少有三颗互异的实际见证素，前两种情形有四颗。后文只需要在不同坐标中各取一颗。

已知整数互反还给 \(a,b\in\mathbf Q_p^{\times p^3}\)，遂有 \(t_0\ge4\)。特别当 \(H=3\) 时必在四颗见证的分支，每颗均满足 \(\sigma_i\le2\)；式 (7) 的两个核因子可同时取阶 \(p^5,p^2\)。[原坐标的三个整幂层](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

抵消侧的精度损失可以在当地费马方程上实际出现。取 \(H\ge4,\ c=p^H,\ a=1+c,\ b=-a(1+(c/a)^p)^{1/p}\)，括号的主单位根存在。此时 \(v_p(b+a)=pH-1\)，\(b+c=-1+(a+b)\)，故 \(v_pT(M_a)=pH-2\) 而 \(v_pT(C_a)=H\)。另一侧的两个赋值均为 \(H-1\)。这里取的是 \(\mathbf Q_p\) 中的侧根，说明仅靠 (3) 及原方程的当地开根，可以保留恰有一侧不提供 \(H-1\) 阈值的情形；没有据此指定全局素因子。

## 2. 侧素的两行以及所有 \(p\) 本原组合

令 \(B_i=\sigma_i(q_i)-1\)，记 \(B_-=\min(B_a,B_b), B_+=\max(B_a,B_b)\)。第 1 节给 \(B_-\le H-2,\ B_+\le H-1\)。对 \(q\ne p\)，设 \(f=\operatorname{ord}_p(q)\)，\(\rho\) 是 \(F_q^f\) 在秩一圆分 Tate 模上的标量。每个非零 \(kL\) 在剩余群中的精确整幂深度都是 \(\lfloor(v_\lambda(\rho-1)-1)/e\rfloor\)，由 \(\rho\bar\rho=q^f\)，又至多为 \(v_p(q^e-1)-1\)。良约化的形式核在乘 \(p\) 下可逆，包括 \(q=2\) 时的 \(t(1-t)=w^p\) 模型。故只要约化为非零 \(L\) 倍数，\(q_i\) 处深度便至多为 \(B_i\)；若已知实际标量，可以用该精确深度代替 \(B_i\)。[剩余 Frobenius 的精确式 (4)](FERMAT_CUSPIDAL_DIVISIBILITY_AND_THE_TWO_SIDE_COFACTORS.md)

在 \(q_a\mid a\) 时，\((X_a,X_b,X_c)\) 化约为 \((L,-2L,L)\)，在 \(q_b\mid b\) 时为 \((2L,-L,-L)\)。因 \(p\mid c\)，\(V\) 在两处都化约为 \(3aL\)。于是以 \(L\) 为单位，列取 \((Y,V)\) 得到
\[
                     \begin{pmatrix}-3&3a\\6&3a\end{pmatrix},
                      \qquad \det=-27a\not\equiv0\bmod p .              \tag{4}
\]
每对不同时被 \(p\) 整除的整数 \(u,v\)，其组合 \(uY+vV\) 必在至少一行有非零尖点约化，所以有理整幂深度至多 \(B_+\)。\(V\) 在两行均非零，深度至多 \(B_-\)。

这些上界对自由商 \(\Gamma=J(\mathbf Q)/J(\mathbf Q)_{\rm tors}\) 仍成立。若某组合等于 \(p^mD+T\)，其中 \(m\ge1\) 且 \(T\) 为有理挠点，把素于 \(p\) 的部分吸收到 \(D\)。该组合在 \(\mathbf Q_p\) 已属于 \(pJ(\mathbf Q_p)\)，因此 \(T\in\langle L\rangle\cap pJ(\mathbf Q_p)=0\)，而这交集为零是因为当地没有阶 \(p^2\) 的点。故将挠点删去不能掩盖 (4) 的任何一行检测。

## 3. 饱和子格与核中两个独立方向

令 \(\Lambda=\log J(\mathbf Q_p)\)，取 \(\Gamma_{(p)}=\Gamma\otimes\mathbf Z_{(p)}\) 中由 \(Y,V\) 生成的子模 \(U\)，并置 \(S=(U\otimes\mathbf Q)\cap\Gamma_{(p)}\)。两点的局部对数独立，故 \(S\) 是秩二饱和直和项。设 \(U\subset S\) 的初等因子为 \(p^{b_1},p^{b_2}\)，其中 \(b_1\le b_2\)。由 (4)，
\[
                            b_2\le B_+,\qquad b_1\le B_-.                \tag{5}
\]
事实上，Smith 标准形中代表较大指数的基向量是原 \(U\) 的 \(p\) 本原组合。清除素于 \(p\) 的分母即可应用第 2 节的界。较小指数给 \(U\) 全部元素的公共深度，故单取 \(V\) 即得第二个界。

有 \(p^{B_+}S\subset U\)，而 \(\log U\subset p^H\Lambda\)。因此 \(\log S\subset p^{H-B_+}\Lambda\subset p\Lambda\)。因 \(S\) 为直和项，\(S/pS\) 给 \(\Gamma/p\Gamma\) 中两个独立的核元素。有理群及当地群的 \(p\) 主挠均为同一条尖点线，故
\[
 \ker(J(\mathbf Q)/p^n\to J(\mathbf Q_p)/p^n)
              \ \simeq\ \ker(\Gamma/p^n\Gamma\to\Lambda/p^n\Lambda)
              \qquad(n\ge1).                                           \tag{6}
\]
这里左边两处记号均指模各自 \(p^n\) 倍子群。具体地，一个自由核元素取任一有理提升后，其当地剩余来自挠点；从有理提升中扣去同一有理尖点倍数便成为原群的核元素。两条挠线在模 \(p^n\) 上同构，故此操作也给单射。(1) 由此得证。

在 \(n=2H\) 取 \(V,p^H Y\)，它们都属于局部化核。\(V\) 在 \(\Gamma/p^{2H}\Gamma\) 中的阶至少为 \(p^{2H-B_-}\)。另一方面，\(V,p^HY\) 在 \(\Gamma_{(p)}\) 中任一本原组合的有理深度至多为 \(H+B_+\)：先从两项在原基 \(Y,V\) 下的系数提出最大的公共 \(p\) 幂，其指数至多 \(H\)，再用 (4)。所以该二元组在其饱和格中的较大 Smith 指数至多 \(H+B_+<2H\)。它们在 \(\Gamma/p^{2H}\Gamma\) 中生成的两个循环因子，较小的阶至少为 \(p^{H-B_+}\)。结合对 \(V\) 自身的阶界，核包含
\[
              \mathbf Z/p^{\,2H-B_-}\ \oplus\
                   \mathbf Z/p^{\,H-B_+}.                              \tag{7}
\]
代入第 1 节即得 (2)。若 \(t_0<H\)，可在 (7) 中同时取 \(B_-,B_+\le t_0-2\)。因此 \(a^{p-1}\) 离 \(1\) 的实际精度可以直接提高两个循环因子的阶界。

## 4. 第一情形对角分支的区别

若 \(abc\) 均为 \(p\) 进单位且 \(h=v_p(a-b)>0\)，取 \(D_i=[P_i-O]\)、\(S_0=D_a+D_b\)。对角分支的深方向为 \(S_0,D_c\)，其当地深度为 \(h-1,h\)。现在按 \(q\mid a,b,c\) 三种类型全部列出 \((S_0,D_c)\) 的尖点系数，
\[
                      (-1,1),\quad (1,-1),\quad(0,0).
\]
所以任意多颗坐标素在此平面只能给秩一。对角局部整格表明，局部可除 \(p\) 的一般组合在模 \(p\) 的三个坐标系数中必须满足 \(u_a=u_b\)；尖点平移的系数也必须为零。这使得改选其他局部深方向仍面对同一张秩一矩阵。[第一情形对角整格及实际见证](FERMAT_FIRST_CASE_DIAGONAL_LOCAL_LATTICE_AND_SIDE_PRIMES.md)

特别地，\(T=D_a+D_b+D_c\) 在全部坐标素上的约化都为零，不能由提升 Frobenius 的计算精度检出。原坐标差的素也有同一限制：若奇素 \(q\nmid pabc\) 整除 \(a-b\)，则 \(P_a,P_b\) 为超椭圆共轭，\(P_c\) 为有限 Weierstrass 点。故 \(\bar T=\bar D_c\) 的阶整除 2。其他两组坐标差由轮换得到。乘 \(p\) 在 2 挠上为自同构，在良约化形式核亦然，故
\[
        T\in\bigcap_{n\ge1}p^nJ(\mathbf Q_q)
       \quad(q\ne p,\ q\mid abc(a-b)(b-c)(c-a)).                       \tag{8}
\]
当 \(q=2\) 时本原三元组必有偶坐标，已属坐标素情形。第二情形同样有 \(T=X_a+X_b+X_c\)，因为三个尖点校正相加为零；(8) 也说明三坐标侧素不可能在这个三维子群上给第三条独立行。第一情形若要检出第二个深方向，须引入该支撑以外的素或另一个全局条件。

**全部三个坐标各有一颗受控侧素。** 令 \(w=v_p(a+b+c)\)。这是有限正整数：若整数和为零，把同号两坐标移到一边，再用 \((x+y)^p>x^p+y^p\) 对 \(x,y>0\) 与费马等式矛盾。对每个 \(i\in\{a,b,c\}\) 仍用经典整数分解 \(M_i^p=j+k,\ i=-M_i C_i\)，其中 \(M_i,C_i\) 互素。恒等式
\[
                     M_i^p/i=-1+(a+b+c)/i
\]
给 \(v_p((M_i^p/i)^e-1)=w\)。若全部 \(q\mid i\) 均有 \(\sigma_i(q)>w\)，则 \(M_i^e,i^e\) 都是 \(1\bmod p^{w+1}\)，与恒等式冲突。故每个 \(i\) 各有一颗 \(\sigma_i(q)\le w\) 的素。这一式在第二情形适用于两个 \(p\) 进单位坐标，此时 \(w=H\)，又给出第 1 节基本界的直接证明。

对角分支的 \(w\) 通常可直接读出。置 \(\kappa^p=2,\ \kappa\in\mathbf Q_p\)（第一情形的底数二 Wieferich 必要条件保证存在），\(\varepsilon=a/b-1\)，\(s_0=v_p(\kappa-2)=v_p(2^{p-1}-1)-1\)。令
\[
    f(\varepsilon)=\left((1+(1+\varepsilon)^p)/2\right)^{1/p}
                =1+\varepsilon/2+(p-1)\varepsilon^2/8+O(p^{3h}).
\]
此展开可将右边取 \(p\) 次幂逐项比较至 \(p^{3h+1}\)，再用提升指数公式。原方程给 \(c/b=-\kappa f(\varepsilon)\)，于是
\[
 (a+b+c)/b=(2-\kappa)(1+\varepsilon/2)
                      -\kappa(p-1)\varepsilon^2/8+O(p^{3h}).
\]
若 \(s_0\ne2h\)，则 \(w=\min(s_0,2h)\)。若 \(s_0=2h\)，则 \(w=2h\)，除非
\[
               (\varepsilon/p^h)^2\equiv
                         4(\kappa-2)/p^{2h}\pmod p .
\]
此同余成立时，上式仅给 \(w\ge2h+1\)。这些结果控制三侧素的 Frobenius 所需精度，同时保留其在 (8) 上不可见的方向。
