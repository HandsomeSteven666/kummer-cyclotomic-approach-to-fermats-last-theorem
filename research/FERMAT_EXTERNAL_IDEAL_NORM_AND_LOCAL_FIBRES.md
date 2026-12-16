# 线性根外部理想的范数表示及非尖点分支的域交

设 \(p\ge5,\ F=\mathbf Q(\xi),\ \pi=1-\xi,\ e=p-1\)，\(\xi\) 为本原 \(p\) 次单位根。假定有第二情形本原整数解 \(a^p+b^p+c^p=0,\ p\mid c\)。固定带符号整数根
\[
 A=m^p=a+c,\qquad B=v^p=b+c,\qquad n^p=p(a+b),\qquad
 V=A+\xi B,\qquad (V/\pi)=I_cJ .
\]
\(J\) 是正号线性根的外部理想，与中央理想 \(I_c\) 的绝对范数互素。\(B\) 在 \(V\) 的支撑上是单位，因为 \(\gcd(A,B)=1\)：若一素数同时整除，费马等式给它也整除 \(c\)，违反本原性。[四理想关系格及上述分解](FERMAT_FOUR_IDEALS_IN_FIXED_CYCLOTOMIC_TOWERS.md)

## 1. 一个只依赖 \(p\) 的范数代数

写 \(s=-\xi\)，令
\[
 Q_u(Z)=(u-Z)^p+(1-Z)^p+Z^p,\qquad G(Z)=-Q_s(Z)/Z .
\]
\(Q_s(0)=0\)，\(G\) 是首一的 \(e\) 次整系数多项式。取所有非零根 \(z\)，再对每根取 \(\eta^p=p(\pi-2z)\)，得到次数 \(pe\) 的有限可分 \(F\) 代数 \(\mathcal E\)（允许是域的直积）。可分性见第 3 节；\(Q_s(\pi/2)=(\pi/2)^p\ne0\)。写 \(\mathcal H(Y)=N_{\mathcal E/F}(Y-v\eta)\)，则
\[
 \mathcal H(Y)=\prod_{G(z)=0}\big(Y^p-pB(\pi-2z)\big)
  =(2pB)^e G\!\left(\frac{\pi-Y^p/(pB)}2\right),
 \qquad \mathcal H(0)=-p^e\pi^e B^e.                       \tag{1}
\]
特别地，在不整除 \(2pv\) 的处，若 \(\mathcal H(Y)=0\) 于剩余域，则所得分支是显式的：\(\eta=Y/v,\ z=(\pi-\eta^p/p)/2\)。在代数判别式外，这给出到 \(\mathcal E\) 某一因子的剩余次数一的提升。

首先有原三元组给出的、没有辅助参数的理想等式
\[
                  \gcd\big((V/\pi),(\mathcal H(n))\big)=J .              \tag{2}
\]
理想最大公因子逐素取较小赋值。证法如下。置 \(u=A/B,\ Z=c/B\)，则 \(Q_u(Z)=0\)。在 \(\mathfrak q\mid V/\pi\) 处令 \(\delta=u-s=V/B,\ w=v_{\mathfrak q}(\delta)>0\)。式 (1) 在 \(Y=n\) 的自变量是 \(Z-\delta/2\)。每颗这样的素都在 \(p,2\) 外：在其剩余域中 \(m/v\) 的 \(p\) 次幂为 \(-\xi\)，故底素为 \(1\bmod p^2\)。若 \(\mathfrak q\mid J\)，则 \(c\) 为单位，因此
\[
     Q_s(Z-\delta/2)\equiv Q_u(Z)=0\bmod\mathfrak q^w,\qquad
                        G(Z-\delta/2)\equiv0\bmod\mathfrak q^w.
\]
若 \(\mathfrak q\mid I_c\)，则 \(Z-\delta/2\equiv0\bmod\mathfrak q\)，而 \(G(0)=p(1+\xi^{-1})\) 是单位。由 \((V/\pi)=I_cJ\) 得 (2)。该等式在多项式模底素有重根时也保持原理想重数。

## 2. 将外部理想的 Artin 值转移到互素支撑

给定任意有限有理素集 \(S\)、任意精度 \(k\ge1\)。存在 \(T\in\mathcal O_F,\ Y=n+TV\)，使
\[
 C_T=\mathcal H(Y)/(p^e\pi^e)\in\mathcal O_F,\qquad
 (C_T)=J D_T,\qquad C_T/(-B^e)\equiv1\bmod p^{k+2}\mathcal O_{F_\pi}.   \tag{3}
\]
\(D_T\) 的有理支撑同时避开 \(S,NI_c,NJ,p\)。可以将 \(2,v\) 及代数判别式的底素加入 \(S\)，使 \(D_T\) 的每个素因子都在上述非尖点代数中有次数一的提升。

**重数的选择。** 在 \(\mathfrak q\mid J\) 有 \(n/v\) 为单位，否则由 (1) 的自变量 \(Z\equiv\pi/2\) 得 \(Q_s(\pi/2)=0\bmod\mathfrak q\)，矛盾。若 \(G'(Z)\ne0\bmod\mathfrak q\)，(1) 给 \(\mathcal H'(n)\ne0\bmod\mathfrak q\)。展开 \(\mathcal H(n+TV)\bmod\mathfrak q^{w+1}\)，至多一个 \(T\bmod\mathfrak q\) 会使赋值超过 \(w\)。若 \(G'(Z)=0\bmod\mathfrak q\)，则 \(\partial_ZQ_u(Z)=0\bmod\mathfrak q\)，而 \(\partial_uQ_u(Z)=p(u-Z)^{p-1}\ne0\bmod\mathfrak q\)。确实，若 \(u-Z=0\)，则 \((1-Z)^p+Z^p=0\)，而 \(\partial_ZQ_u(Z)=0\) 还会给 \(((1-Z)/Z)^{p-1}=1\)。两式强制 \((1-Z)/Z=-1\)，不可能。于是
\[
 Q_s(Z-\delta/2)\equiv-\delta\big(\partial_u Q_u(Z)
                    +\tfrac12\partial_Z Q_u(Z)\big)\bmod\mathfrak q^{w+1}
\]
恰有赋值 \(w\)，且 \(\mathcal H'(n)=0\bmod\mathfrak q\)。这个分支的任意 \(T\) 都给所需重数。中央标记在所有 \(T\) 下继续给单位。

**其余素与 \(p\) 处精度。** 把 \(S\) 扩大到含 \(NI_c,NJ\) 的全部素因子。对这些底素上的每个 \(\mathfrak q\nmid pV\)，\(Y\bmod\mathfrak q\) 可以任取。若 \(v\) 为单位，令 \(Y=0\bmod\mathfrak q\)，由 (1) 即得单位；若 \(\mathfrak q\mid v\)，令 \(Y=1\bmod\mathfrak q\)，各范数因子均为单位。这样也处理了同一有理底素上未标记的所有共轭素。在 \(p\) 处，\(v_\pi(V)=1,\ p\mid n\)，故 \(-n/V\) 在当地为整。使 \(T\) 充分接近这个数即可使 \(\mathcal H(Y)\) 任意接近 (1) 的 \(\mathcal H(0)\)；例如 \(Y\in p^{p+k+2}\mathcal O_{F_\pi}\) 已足够，因为 \(\mathcal H\) 整系数且 \(v_p(p^e\pi^e)=p\)。对这些整同余用中国剩余定理。只在 \(p\) 处有分母，其赋值已算出，故得 (3)。

令 \(\Phi\) 仍为四理想稿中的四个固定字符，\(p\ge11\)。由在 \(p\) 外不分歧、整体互反、各字符消去有理因子，以及局部对数格的标定，(3) 给出
\[
                         \Phi(D_T)\equiv-\Phi(J)\bmod p^k.                \tag{4}
\]
具体地，\(\log(C_T/(-B^e))\in p^{k+2}\mathcal O_{F_\pi}\)，每个所用奇权 \(t\ne1\) 的整局部格为 \(E_t\mathcal O_{F_\pi}\)。在 \(p\) 处 \(C_T\) 为单位，故主理想求和无额外的赋值项。取 \(h=v_p(c)\)、\(Q/L=(a+b)/(p(2c+a+b))\) 为既约分数。对 \(k\ge(p+2)h-2\)，由 (4) 与四理想稿的三次项得
\[
 v_p\varphi_{-3}(I_c^{L-Q}D_T^{Q})=(p+2)h-3,\qquad
                          v_p\psi_W(D_T)=h-1 .                           \tag{5}
\]
第二式用 \(J=(V/\pi)/I_c\) 和两项深度 \(h-1,ph-3\)。每次把已有 \(D_T\) 的底素添入 \(S\)，可得无限多个两两有理支撑互素的非平凡 \(D_T\)。这是带全部原重数的整体等式及其推论。自由选择的 \(T\) 没有给出高度递减，因此这些互素理想本身尚未形成费马下降。

## 3. 每个非尖点分支都与圆分层上的 Galois \(p\) 扩张线性无交

令 \(F_d=\mathbf Q(\mu_{p^d}),\ d\ge1\)。对 \(G\) 的**任一**根 \(z\) 和 \(\eta^p=p(\pi-2z)\) 的任一根，记 \(E=F_d(z,\eta)\)。则 \(E\) 与 \(F_d\) 的任一有限 Galois \(p\) 扩张线性无交。此前已对一座权一固定塔证明过无交。这里需计算后一条 Barlow 根在非尖点分支上的第二个局部系数。[既有正号纤维与局部模型](SECOND_CASE_LINEAR_COMPLEMENTS_FIXED_CHARACTER.md)

置 \(z=\pi w\)，以 \(\pi\) 为 \(F_\pi\) 的一致化参数，剩余域为 \(\mathbf F_p\)。多项式 \(\pi^{-p}Q_s(\pi w)\) 的约化是 \(2w-w^p\)，各根简单。非零根 \(\alpha\) 满足 \(\alpha^p=2\alpha\)。所有这些根在 \(F_\pi\) 的次数 \(f=\operatorname{ord}_p(2)\) 的不分歧扩张 \(K_0\) 中唯一提升，每个根都生成同一个当地扩张。写 \(\widetilde\alpha\) 为其剩余值的 Teichmüller 提升。进一步有
\[
 w\equiv\widetilde\alpha+
        (1-2\alpha)(\alpha^2-\alpha)\pi^2/6\bmod\pi^3.                  \tag{6}
\]
证明取 \(D(\pi)=\sum_{j=1}^{p-1}(-1)^{j+1}\binom pj\pi^{j-1}/p\)，由 \((1-\pi)^p=1\) 有 \(p/\pi^e=-1/D(\pi)\)。在 \(\pi^{-p}Q_s(\pi w)\) 的展开中，除去 \((1-w)^p\)，其余为 \(-1/D(\pi)\) 乘
\[
 \sum_{j=1}^{p-1}(-1)^{j+1}\tfrac1p\binom pj
                      \pi^{j-1}((1-w)^j-w^j).
\]
前两项正好是 \((1-2w)D(\pi)\) 的对应项，三次差为 \(\binom p3(1-2w)(w^2-w)\pi^2/p\)。模 \(\pi^3\) 时 \((1-w)^p\equiv1-\widetilde\alpha^p\)，\(\widetilde\alpha^p\equiv2\widetilde\alpha\)，因为 \(p\in(\pi^4)\)。比较即得 (6)。

设 \(D_z=p(\pi-2z)\)，\(\rho\) 为 \(K_0/F_\pi\) 的算术 Frobenius。\(D_z/\pi^p=(p/\pi^e)(1-2w)\) 是单位，\(1-2\alpha\ne0\)。在 \(\rho(D_z)/D_z\) 中底域因子消去，再除去剩余值的 Teichmüller 提升后，所得主单位模 \(\pi^3\) 为
\[
          1-\tfrac13\big((2\alpha)^2-2\alpha-(\alpha^2-\alpha)\big)\pi^2
            =1-\alpha(3\alpha-1)\pi^2/3 .                              \tag{7}
\]
二次系数非零，因为 \(\alpha\notin\mathbf F_p\)。整单位的 \(p\) 次幂除去 Teichmüller 值后模 \(\pi^3\) 为一，\(\xi^i\) 在一次层为 \(-i\pi\)。故 \([\rho(D_z)/D_z]\) 在 \(K_0^\times/K_0^{\times p}\) 中不属于 \(\langle[\xi]\rangle\)。\(K_0F_{d,p}/K_0\) 为全分歧循环 \(p\) 扩张，若 \(d\ge2\)，其唯一次数 \(p\) 子域是 \(K_0(\xi^{1/p})\)。因此 (7) 在任意 \(K_0F_{d,p}\) 仍非零，\(\rho\) 延拓为固定 \(F_{d,p}\) 的自同构。结果是 \([D_z]\) 的任何非零倍数都不可能来自 \(F_{d,p}^\times\)。

全局有 \([F_d(z):F_d]\le p-1\)，与 \(p\) 互素。若 \(E\) 包含 \(F_d\) 的某个次数 \(p\) 循环子域 \(F_d(u^{1/p})\)，在 \(F_d(z)\) 上它仍是次数 \(p\) 的扩张，必与开 \(D_z\) 的根给出同一 Kummer 直线。完成化后与 (7) 矛盾。任意有限 \(p\) 群的真子群都包含于指数 \(p\) 的正规子群，故 \(E\) 与任意有限 Galois \(p\) 扩张交域平凡，从而线性无交。

## 4. 对逐素判据的含义

固定 \(d\ge2\)、上述任一非尖点分支和 \(F_d\) 的任一有限 Galois \(p\) 扩张 \(M\)。给定 \(\operatorname{Gal}(M/F_d)\) 的任一共轭类，Chebotarev 在 \(EM/E\) 上给出无限多个绝对次数一的素，限制后具有所给 Frobenius，且保留 \(z,\eta\) 的指定分支。可避开判别式和退化值涉及的有限素。令 \(v=1,\ m=-\xi_2+\ell^w\)，其中 \(\ell\) 是有理底素，\(\xi_2^p=\xi,\ w\ge1\) 任意。用简单根 \(z\) 提升 \(Q_{m^p}(c)=0\)，再置 \(a=m^p-c,\ b=1-c\) 并以 \(\eta\bmod\ell\) 提升 \(n^p=p(a+b)\)。于是费马方程和三个 Barlow 幂在这一完备化中精确成立，且 \(v_\ell(A+\xi B)=w\)。这适用于四座固定塔的任意有限联合层在 \(F_d\) 上的扩张。[Chebotarev 定理及局部互反](https://www.jmilne.org/math/CourseNotes/cft.html)

所以外部素的指定分支与完整局部方程允许任意上述 Frobenius。由原整数点得到的式 (2)–(5) 仍对整组素因子的带重数和施加限制。下一处须证明的命题是从原整数点再取得一个整体限制，例如使 (5) 中的同一乘积在第 \((p+2)h-2\) 层为一，或使替换后的理想能回到更小的本原整数三元组。

## 5. 第一情形的普通类群条件

若 \(p\nmid abc\)，在任一排列上取 \(A=m^p=a+c,\ B=v^p=b+c,\ n^p=a+b,\ V=A+\xi B\)。这时 \(p\nmid V\)，因为其模 \(\pi\) 的像为 \(a+b+2c\equiv c\ne0\)。有 \((V)=I_cJ\)，其中 \(I_c^p=(a+\xi b)\)，两个因子的有理支撑互素。确实，若 \(r\mid NI_c\)，则 \(r\mid c,\ r\nmid a+b\)，而 \(r\) 在 \(F\) 分裂；\(V=(a+\xi b)+c(1+\xi)\) 在指定标记恰有 \(v_r(c)=v_r(NI_c)\) 重，其他标记为单位。若 \(r\mid c\) 亦整除 \(V\)，则 \(a+\xi b\equiv0\)，必属前述支撑。所用第一情形分解见[主稿第 3、4 节](../KUMMER_PROOF_WORKING.md)。

用 \(\eta^p=\pi-2z\) 替换原范数代数中的 \(\eta^p=p(\pi-2z)\)。相应地 (1) 变为 \(\mathcal H(Y)=(2B)^eG((\pi-Y^p/B)/2)\)，\(\mathcal H(0)=-\pi^e B^e\)。在 \(Y=n\) 自变量仍是 \(Z-\delta/2\)。所以 (2) 中用 \((V)\) 代 \((V/\pi)\)，(3) 中用 \(C_T=\mathcal H(n+TV)/\pi^e\)。第 2 节的重数及避素证明逐项适用，在 \(p\) 处 \(V\) 是单位，使 \(n+TV\) 任意接近零尤为直接。(7) 取的是 Frobenius 商，有理因子 \(p\) 消去，故第 3 节的线性无交结论对这一代数的**每一个**分支也成立。

此外在两种情形均有普通理想类等式
\[
                            [D_T]=[J]^{-1}=[I_c].                         \tag{8}
\]
两侧等号分别来自 \((C_T)=JD_T\) 及 \((V)_{(p')}=I_cJ\)（唯一的 \(p\) 素为主）。第一情形三个坐标中至少两条原根理想非主，理由是主化迫使相应两个坐标模 \(p\) 相同，而三坐标不能全同。因此在至少两个取向上，(8) 强迫任意指定的有限有理素集之外仍有由该非尖点范数构造的、表示原来非零 \(p\) 阶类的 \(D_T\)。不同取向的这些理想也可以递次取为有理支撑互素；并未断言两个非零类独立。普通类等式对所有 \(T\) 精确成立，(4) 中的高层射线类同余则用到了 \(p\) 处的逼近。

## 6. 不移动整数根时，有理整数本身分离全部标记

记 \(\gamma=1\) 或 \(p\)，分别对应第一、第二情形。令 \(\pi_j=1-\xi^j,\ G_j=\sigma_jG\)，定义
\[
 R_j(X)=2^eG_j((\pi_j-X)/2),\qquad
 P_p(X)=\prod_{j=1}^e R_j(X)\in\mathbf Z[X],\qquad t=(a+b)/B .
\]
这是首一的 \(e^2\) 次多项式。自然参数 \(Y=n\) 给一个完全由原整数决定的整数值
\[
        N_{F/\mathbf Q}\mathcal H(n)=(\gamma B)^{e^2}P_p(t).            \tag{9}
\]
下面的标记分离使 (2) 能在有理素的层面读出。它还给出在任何辅助参数进入之前已存在的余因子。

在 \(K_0\) 用 \(\pi\) 归一化，\(R_j\) 的根除以 \(\pi\) 后的剩余值恰是 \(j(1-2\alpha)\)，其中 \(\alpha^{p-1}=2\)。这是对第 3 节的计算换用 \(\pi_j\)，再用 \(\pi_j/\pi\equiv j\)。全部 \(e^2\) 个值互异。确实若 \(j(1-2\alpha)=k(1-2\beta)\)，则 \(j-k=2(j\alpha-k\beta)\)，两边在剩余 Frobenius 下的特征值分别为 1 与 2，遂得 \(j=k,\alpha=\beta\)。这些值也全不在 \(\mathbf F_p\)。由此得
\[
       v_p(\operatorname{disc}P_p)=e(e^2-1),\qquad
                R_j(\pi_k)\ne0\quad(1\le j,k\le e).                    \tag{10}
\]
第一式因为每对根之差都有 \(v_\pi=1\)。特别地，每个非尖点根 \(t_0=\pi-2z\) 确定自己的 \(\xi\) 标记：任何固定 \(t_0\) 的全局自同构必固定 \(\xi\)，否则同一根落在两个 \(R_j\) 上。因此 \(\mathbf Q(t_0)=F(z)\)，\(\mathbf Q(\eta)=F(z,\eta)\)。

还有一个固定整结式控制重数。置
\[
 D_s(Z)=-(s-Z)^e+(1-Z)^e-Z^e .
\]
对 \(z=\pi w\)，模 \(\pi^2\) 有 \(D_s(z)=e\pi(1-2\alpha)\bmod\pi^2\)。故 \(\operatorname{Res}(G,D_s)\ne0\)，其 \(v_\pi=e\)。定义固定有限素集 \(\mathcal B_p\) 为下列非零整数的乘积的素因子：\(2p,\operatorname{disc}P_p\)，以及 \(\operatorname{Res}(G,D_s)\)、所有 \(R_j(\pi_k)\) 的绝对范数。

在 \(\mathcal B_p\) 外，(9) 的**每一颗**有理素因子 \(r\) 都满足 \(r\equiv1\bmod p\)，并在 \(F\) 恰有一个素标记整除 \(\mathcal H(n)\)。确实若 \(r\mid B\)，则 \(r\nmid n\)，否则 \(a\equiv c,\ b\equiv-c\) 给 \(r\mid c\)，所以 (1) 给单位。对 \(r\nmid B\)，有理剩余值 \(t\) 是 \(P_p\) 的单根；在任一上方素选择 \(\xi\) 后，它恰属于一个 \(R_j\)。剩余 Frobenius 将这个标签送到 \(rj\)，并固定 \(t\)，于是 \(rj=j\bmod p\)。在全部共轭上该标签仅出现一次。

此范围内，所有 \(r\mid NI_c\) 均不整除 (9)，因为 \(t\equiv\pi_k\) 于适当标记，而各 \(R_j(\pi_k)\) 都是单位。若 \(r\mid NJ\)，在其指定标记第 2 节的导数
\(\partial_uQ_u+\tfrac12\partial_ZQ_u\equiv-pD_s(Z)/2\) 为单位，故 **\(r\) 在 (9) 中的重数恰为 \(v_r(NJ)\)**。因此从 \((\mathcal H(n))/J\) 剥去 \(\mathcal B_p\) 上方的素后，剩余部分的有理支撑与 \(NI_c,NJ\) 均互素，每个底素都在 \(F\) 完全分裂且只占一个标记。与 (3) 相比，这次输入始终是实际整数 \(n\)；固定坏素的贡献保留在原等式 (2)、(9) 中。

## 7. 原整数给出的余因子保留三次项的非零位

回到第二情形。设 \(H=ph-1=v_p(t),\ U=(1+\xi)/\pi,\ x=t/\pi\)，并置 \(C_0=\mathcal H(n)/(p^e\pi^e)\)。用 \(G=-Q_s/Z\) 在 (1) 中展开，得精确等式
\[
 \frac{C_0}{-B^e}=(1-x)^e+
             \frac{(U+x)^p-(U-x)^p}{1-x}.
\]
右端在 \(x\) 的幂级数中系数全为当地整元，因为对奇数 \(i<p\) 有 \(v_\pi(\binom pi U^{p-i})=i-1\)。它的一次系数 \(2pU^e-e\equiv-1\bmod\pi\)，用到 \(p/\pi^e\equiv-1,\ (1+\xi)^e\equiv1\)。因此 \(C_0\) 在 \(p\) 处为单位，并在所有其余处整。由 (2)，有真正的整理想 \(D_0=(C_0)/J\)。

中央主元 \(\beta=(a+\xi b)/\pi\) 满足 \((\beta)=I_c^p\)。比较 \(C_0/(-B^e)\) 与 \(\beta/a=1+(\xi/\pi)(a+b)/a\) 的第一项。因 \(B\equiv-a\bmod p,\ \xi\equiv1\bmod\pi\)，两者偏离一的深度都为 \(eH-1\)，在该分次相等，取商后属于 \(1+p^H\mathcal O_{F_\pi}\)。两组有理因子均被奇字符消去。由整体互反及局部整格，
\[
    \Phi(JD_0)\equiv p\Phi(I_c)\bmod p^H,\qquad
                   v_p\psi_W(JD_0)=H-1.                                 \tag{11}
\]
精确赋值用同塔公式 \(v_p\psi_W(I_c)=ph-3\)。于是 \(v_p\psi_W(D_0)=h-1\)，且对第 2 节的相同既约分数有
\[
                  v_p\varphi_{-3}\big(I_c^{L-Q}D_0^Q\big)=(p+2)h-3 .
                                                                            \tag{12}
\]
确实从 \(I_c^{L-Q}/J^Q\) 换成这个理想只增添 \(Q\Phi(JD_0)\)。其深度至少是 \((p-1)h-2+H-1=(2p-1)h-4>(p+2)h-3\)，故不改变首个非零位。式 (11)、(12) 对 \(p\ge11\) 的四字符表述成立。这里的 \(D_0\) 完全由原坐标与线性整数根确定。(10) 隔离了它与原支撑可能相遇的固定坏素。仍需利用 (9) 的实际整数值，约束 \(D_0\) 的带重数 Frobenius 或获得可迭代的高度下降。

## 8. 自然余因子的范数随原坐标增长

后续对实际自然余因子已完成两项比较。[六值 gcd 及权一关系](FERMAT_SIX_NORM_VALUES_AND_COMMON_DIVISORS.md)确定六种排列的范数共同重数，并给一条外部理想消去后的带重数关系。[剩余分支与正规闭包](FERMAT_RESIDUAL_NORM_BRANCHES_AND_NORMAL_CLOSURE.md)处理 \(D^{\rm nat}\) 所对应的其余 \(p-1\) 个根，确定单个分支与整组分支分别能限制哪些固定塔字符。

统一写 \(D^{\rm nat}=(\mathcal H(n))_{(p')}/J\)。第二情形它恰为 \(D_0\)；第一情形 \(\mathcal H(n)\) 在 \(p\) 为单位，因为 \(G(Z)\equiv Z^e\bmod\pi\)，且 \(t=(a+b)/B\) 是单位。置 \(\mathcal T=\max(|a|,|b|,|c|)\)，则有显式可计算隐常数的双向估计
\[
               N D^{\rm nat}\ \asymp_p\ (N I_c)\,
                          \mathcal T^{(p-1)(p-2)} .                       \tag{13}
\]
并且 \([D^{\rm nat}]=[I_c]\) 在普通类群中精确成立，因为 \((\mathcal H(n))_{(p')}\) 仍为主理想。因此第一情形第 5 节的至少两个非零类也由未经辅助平移的整数值直接表示。

为证这一点，(10) 给 \(\mathbf Q(t_0)\supseteq\mathbf Q(\xi)\)，故 \(P_p\) 没有实根。其首一齐次化 \(B^{e^2}P_p(S/B)\) 在实紧集 \(\max(|B|,|S|)=1\) 上处处为正，包含 \(B=0\) 的两点。因此 (9) 剥去 \(p\) 因子后与 \(\max(|B|,|a+b|)^{e^2}\) 可比；在第二情形惟一额外常数是 \(p^{-e}\)。设 \(M=\max(|B|,|a+b|)\)。若 \(|b|>M\)，则 \(a,c\) 均与 \(b\) 异号，由费马式 \(|b|^p\ge2(|b|-M)^p\) 得 \(|b|\le M/(1-2^{-1/p})\)。又 \(|a|,|c|\le M+|b|\)，故 \(M\asymp_p\mathcal T\)。交换坐标同得 \(\max(|A|,|B|)\asymp_p\mathcal T\)。最后 \(N(V)=\prod_{j=1}^e(A+\xi^jB)\) 的实齐次型同样在单位方框边界有正的极小值，故 \(NJ\asymp_p\mathcal T^e/(NI_c)\)。两式相除即得 (13)。需要具体常数时，只须在方框四边对两个显式一元多项式取端点值及实临界值。

因此对每个固定 \(p\)，在充分大的坐标高度上，直接用 \(D^{\rm nat}\) 替换 \(I_c\) 会增大绝对范数。若要从这条范数恒等式下降，须从余因子中另外识别较小的因子，或给出不同的严格递减量。

[局部复算程序](verify_external_ideal_norm_and_fibres.py)分别检验了两种情形的 48 组素幂模型、八个素指数的 124 个非尖点几何根，以及原范数与中央主元的 30 组局部比较。独立用整数结式生成 \(P_5,P_7\) 并计算判别式，得到 \(5,7\) 处的赋值分别为 60、210，与 (10) 相符。

对三个非正则指数，还可得到外部理想 \(J\) 的实际逐素下界。下表每格为 \((r,\xi\bmod r,z\bmod r)\)。程序从小到大遍历所有 \(r=1+2kp^2\) 的素数，对全部 \(\xi\) 分解 \(G\)，保留每个一次根（含重根），再检验 \(\gamma(1-\xi-2z)\) 是否有 \(p\) 次根。

| \(p\) | 第一情形最小可用标记 | 第二情形最小可用标记 |
| --- | --- | --- |
| 37 | \((106783,14044,3474)\) | \((38333,26486,4144)\) |
| 59 | \((146203,127683,115462)\) | \((20887,9950,2972)\) |
| 67 | \((125693,47401,116070)\) | \((80803,34385,18306)\) |

这六个首例都为简单根，故按第 4 节可在该完备化实现全部局部方程及任意正重数。每个假想 \(J\) 的素因子都至少达到对应表中的 \(r\)，此条件只约束这里的外部理想。
