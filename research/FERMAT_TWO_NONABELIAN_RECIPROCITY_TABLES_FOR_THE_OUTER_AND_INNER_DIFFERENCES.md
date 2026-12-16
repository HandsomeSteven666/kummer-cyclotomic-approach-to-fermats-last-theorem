# 两层幂差的标记素与两个非阿贝尔互反表

设 \(p\ge59\)，\(a^p+b^p+c^p=0\) 是本原第一情形非零整数点。取有符号整数根
\[
       x^p=b+c,\qquad y^p=c+a,\qquad z^p=a+b .
\]
这是第一情形的幂和分解，且 \(x\mid b^p+c^p=-a^p\) 的每个素都整除 \(a\)，同理 \(y,z\) 的素因子分别整除 \(b,c\)。故 \(x,y,z\) 两两互素，且 \(p\nmid xyz\)。原幂差分解为
\[
       b^p-a^p=(b-a)\Phi_p(b,a),\qquad
       b-a=x^p-y^p=(x-y)\Phi_p(x,y).
\]
下面对第一份原始因子和第二份原始因子分别给出满秩 \(p\) 的剩余符号表，并求出费马等式强加的整体关系。它们对所有支撑大小成立。【本稿推导】

## 1. 两个标记和两个满秩的循环移位模

置 \(K=\mathbf Q(\zeta),\ \zeta=\zeta_p,\ F=K(\alpha),\ \alpha^p=2\)，取 \(\alpha>0\)。定义
\[
 C_1=\frac{1-\alpha}{\zeta-\alpha},\quad C_0=\frac{1-\alpha}{2},
 \quad \gamma^p=C_1,\quad \eta^p=C_0,\quad B=F(\gamma,\eta).
\]
在 \(F(\gamma)\) 与 \(F(\eta)\) 中分别写
\[
       d_s=1-\gamma\zeta^s,\qquad e_s=1-\eta\zeta^s\quad(s\in\mathbf F_p).
\]

**定理。** \([B:F]=p^2\)。在 \(B^\times/B^{\times p}\) 中，全部 \(d_s,e_s\) 线性无关。在各自的基域 \(F(\gamma),F(\eta)\) 上两组各定义次数 \(p^p\) 的 Kummer 扩张；在 \(F\) 上两座塔各有阶 \(p^{p+1}\) 的非阿贝尔群 \(C_p^p\rtimes C_p\)，右侧循环置换 \(p\) 个坐标。

**证明。** 由第一情形的 Wieferich 同余，二在 \(\mathbf Q_p\) 有根 \(r\) 满足 \(r^p=2\)。故 \(F/K\) 在唯一野素 \(\lambda=(1-\zeta)\) 分裂。选 \(\alpha\mapsto r\) 的完成，\(C_0\) 为有理野单位，约化为非零数；\(C_1-1=(1-\zeta)/(\zeta-\alpha)\) 的赋值恰一，因为 \(r\equiv2\bmod p\)。\(C_1\) 在 \(U_1/U_2\) 非零，而有理野单位除以 Teichmüller 因子后属于 \(U_{p-1}\)。故非零的 \(C_1\) 类与 \(C_0\) 类不能成非零倍数。还须说明 \(C_0\) 类非零。它与 \(1-\alpha\) 同类，因 \(2=\alpha^p\)；若为零，全部共轭 \(1-\alpha\zeta^j\) 都为 \(p\) 次幂，与已证的共轭幂类秩至少三矛盾。这证得 \([B:F]=p^2\)。同样，\(X^p-C_1\) 换元 \(X=1+T\) 在每颗野素都是 Eisenstein，因为 \(\alpha\equiv2\bmod\lambda\)，故 \(F(\gamma)/F\) 在这些素全分歧。[共轭单位的非零性及秩，§1](FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md)

在 \(B\) 中，\(\prod_s d_s=1-C_1=(\zeta-1)/(\zeta-\alpha)\) 的类非零：从 \(F^\times/F^{\times p}\) 到 \(B^\times/B^{\times p}\) 的核是 \(\langle C_1,C_0\rangle\)，两元素的野赋值都为零，而 \(1-C_1\) 的野赋值为一。固定 \(\eta\) 并将 \(\gamma\) 乘 \(\zeta\) 循环置换 \(d_s\)。在 \(\mathbf F_p[C_p]=\mathbf F_p[t]/(t^p),\,t=\sigma-1\) 中，每个非零理想都含 \(t^{p-1}=\sum_i\sigma^i\)。因此生成元的轨道和非零，便没有任何线性关系。

选 \(F\) 中三上的一颗素，使 \(\alpha\equiv-1\)。这样的素存在，因为 \(X^p-2\) 在 \(K\) 的三上剩余域分成 \(p\) 个不同的线性因子。此处 \(v(1+\alpha)=1\)，由 \(N_{F/K}(1+\alpha)=3\) 及不同简单根可知；且 \(C_0\equiv1\)。所以 \(F(\eta)/F\) 在此分裂为 \(p\) 颗素，在 \(\eta\equiv\zeta^{-s}\) 的那颗仅 \(e_s\) 有赋值，赋值恰一，因 \(\prod e_s=(1+\alpha)/2\)。\(C_1\) 在三处为单位，故根式基变换至 \(B\) 在三处不分歧。各 \(d_s\) 在三处均为单位，因为 \(1-C_1\) 是野单位以外处的单位：\(\zeta-\alpha\) 的相对范数为 \(-1\)。逐颗取三上赋值即证明全部 \(2p\) 项独立；也证明 \(e_s\) 在任何进一步于三处不分歧的扩张中仍独立。两组自由 Kummer 根的循环移位均可提升为按下标置换所选的根，给出断面的阶 \(p\) 自同构，从而得到所述半直积。

## 2. 原始外差的全部 \(p\) 个 Artin 值

设 \(\mathfrak d=(b-\zeta a)^\circ\)，圆圈为去掉 \(\lambda\) 的部分。每颗 \(q\mid\Phi_p(b,a),q\ne p\) 在 \(F(\gamma)\) 选出一颗剩余次数一的素
\[
                 \zeta=b/a,\qquad \alpha=-c/a,\qquad\gamma=y/x\bmod q.       \tag{1}
\]
因 \(a^p=b^p\bmod q\)，有 \((-c/a)^p=2\)，且 \((y/x)^p=(a+c)/(b+c)\) 等于 (1) 指定的 \(C_1\) 剩余。所有分母均可逆。令 \(I\) 为这些素按 \(v_q(\Phi_p(b,a))\) 相乘。记 \(P_s=[d_s/I]\)，方括号是算术 Frobenius 的 \(\zeta\) 指数。对 \(K_\lambda\) 中的 \(u,v\) 写 \(h_\lambda(u,v)\) 表示 \(\operatorname{rec}_\lambda(v)\) 作用于 \(\sqrt[p]u\) 的 Hilbert 指数。则对**全部** \(s\in\mathbf F_p\) 有
\[
 P_s=h_\lambda\left(1-\zeta^s y/x,\frac{1-\zeta}{b-\zeta a}\right)
                   +h_\lambda(x,1-\zeta).                                \tag{2}
\]

置 \(D=b-\zeta a,\ E_s=x-\zeta^s y,\ T=(1-\zeta)/D\)。在每颗非野素 \(v\mid E_s\)，有 \(b=a\bmod v\)，因为 \(x^p-y^p=b-a\)。若剩余特征为奇素 \(q\)，则 \(a\) 为当地 \(p\) 次幂：\(2=(-c/a)^p\bmod q,\ z^p=2a\bmod q\)，直接取商给 \(a\) 的 \(p\) 次根。若剩余特征为二，\(a=b\) 模二迫使 \(a,b\) 都为奇单位，亦为有理二进 \(p\) 次幂。因此 \(T\equiv a^{-1}\bmod v\) 为当地 \(p\) 次幂。这包括 \(s=0\) 时 \(x-y\) 的所有普通素。在 \(\mathfrak d\) 的支撑上，\(E_s=x d_s\) 按 (1) 约化，且 \(v(T)=-v(D)\)。两份支撑不交。于是 \((E_s,T)\) 的乘积公式给 \(P_s+[x/\mathfrak d]=h_\lambda(E_s,T)\)。又对 \((x,D)\) 用乘积公式：在 \(q\mid x\) 时 \(q\mid a\)，故 \(D\equiv b\)，同一有理 \(q\) 上的总和等于两个有理数 \(x,b\) 的总和。该总和受圆分群固定，值为零。故 \([x/\mathfrak d]=-h_\lambda(x,D)\)，整理即得 (2)。[Hilbert 乘积公式与算术互反约定](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

特别地，若 \(\Phi_p(b,a)\) 去掉 \(p\) 后为完全 \(p\) 次幂，则式 (2) 右端必须对全部 \(s\) 为零。若只有一颗重数模 \(p\) 非零的素，则它在 (1) 指定取向上的整个 \(p\) 维 Frobenius 等于式 (2) 的向量除以该重数。向量非零时，该标记不能在整个新层完全分裂。这里能给 \(p\) 个互相独立的域字符，未断言式 (2) 的 \(p\) 个当地数对野处变量独立。

## 3. 普通差因子的内层与三上分歧的满块

对 \(q\mid\Phi_p(y,x),q\ne p\)，选 \(F(\eta)\) 中的标记
\[
                    \zeta=y/x,\qquad\alpha=-c/a,\qquad\eta=x/z\bmod q .
\]
此时 \(a=b\) 且 \((x/z)^p=(a+c)/(2a)=C_0\bmod q\)。把全部标记按实际重数相乘为 \(J_{xy}\)，写 \(R_{xy}(s)=[e_s/J_{xy}]\)。同样定义 \(J_{xz}\)，对这一对交换 \(y,z\) 以及相应原坐标，故在该支撑有 \(a=c\)，\(\eta=x/y\)。记
\[
    A_{xy}=[z/(y-\zeta x)^\circ],\qquad A_{xz}=[y/(z-\zeta x)^\circ].
\]
此处两个有理分子在相应支撑可逆。例如 \(q\mid z\Rightarrow q\mid c\)，若亦整除原始 \(\Phi_p(y,x)\)，则 \(a=b\bmod q\)，费马式将给 \(q=2\)，而原始素必须为 \(1\bmod p\)。于是对每个 \(j\ne0\) 有
\[
 R_{xy}(j)-jR_{xz}(j^{-1})+
    h_\lambda(z-\zeta^j x,\,y-\zeta x)=jA_{xz}-A_{xy}.                    \tag{3}
\]
证明对括号里的两个全局元素用 Hilbert 乘积公式。属于 \(y-\zeta x\) 的一组素给 \(R_{xy}(j)+A_{xy}\)。属于 \(z-\zeta^j x\) 的另一组素是 \(z-\zeta x\) 的 \(\tau_j\) 共轭，其中 \(\tau_j(\zeta)=\zeta^j\)。从该组拉回时在 \(\zeta\) 指数上乘 \(j\)，交换两参数再加负号，故给 \(-j(R_{xz}(j^{-1})+A_{xz})\)。两组驯支撑不交，因为交叉要求 \(a=b=c\) 模同一素，唯有可能的三不为原始素。两参数在其它非野处均为单位，遂得 (3)。

从全部 \(j\ne0\) 的 \(p-1\) 行去掉仿射函数 \(j\mapsto jA_{xz}-A_{xy}\)，得到 \(p-3\) 条两表关系。它们在线性表变量上独立，因为第一表的 \(p-1\) 个相应坐标可以独立变化。特别是若一个内层原始因子去野后为完全 \(p\) 次幂，另一个表在非零下标上的允许值至多构成一条仿射直线：前一表连同它自己的常数 \(A\) 都消失。若两者都为完全 \(p\) 次幂，则须
\[
                  h_\lambda(z-\zeta^j x,y-\zeta x)=0
                       \quad\text{对每个 }j\ne0.                           \tag{4}
\]
式 (2) 与 (3) 使用不同的标记和确有 \(2p\) 个独立根式的合成层。式 (3) 检验 \(a-b\) 的原始内因子；残余普通因子 \(x-y\) 已在 (2) 的整体乘积中逐素消去，但其每颗有理素上的三是否为剩余仍须另判。[先前两类原有支撑的阿贝尔特征](FERMAT_TAME_CHARACTERS_OF_THE_POWER_DIFFERENCES_AT_THE_ORIGINAL_V.md) · [原坐标对的交叉互反](FERMAT_CROSS_RECIPROCITY_OF_THREE_DIFFERENCE_QUOTIENTS.md)

## 4. 外层指定的二次开根与一条无条件的零读数

每对 \((a,b)\) 的完整标记理想都满足
\[
                      [\gamma/I]=[1-\gamma/I]=0.                         \tag{5}
\]
若 \(p\mid a-b\)，还满足 \(P_s=0\) 对所有 \(s\)。因此，若外差商去野后恰有一颗重数非 \(p\) 倍的素，其标记上 \(C_1\) 的指定根 \(\gamma=y/x\) 本身仍可开 \(p\) 次根，且 \(1-\gamma\) 也能开根。这两个检验来自独立根式。

事实上 Furtwängler 第一定理给每颗 \(q\mid abc\) 有 \(q^{p-1}=1\bmod p^2\)，故 \(a,b,c,x,y,z\) 都是有理野 \(p\) 次幂。若 \(p\nmid a-b\)，第二定理又给每颗 \(q\mid a-b\) 同样的同余，因为第一情形还有 \(p\nmid a+b\)。此时 \(x-y\) 是野单位且整除 \(a-b\)，故 \(1-y/x\) 也是当地 \(p\) 次幂。由 (2) 得 \(P_0=0\)。若 \(p\mid b-a=x^p-y^p\)，则 \(p\mid x-y\) 且 LTE 给 \(p^2\mid b-a\)。此时 \(T=a^{-1}(1+(b-a)/(a(1-\zeta)))^{-1}\)，括号在 \(U_{2p-3}\subset K_\lambda^{\times p}\) 中，所以 (2) 的全表为零。

在 \(\mathfrak d\) 上 \(\gamma=y/x\)。§2 已证 \([x/\mathfrak d]=-h_\lambda(x,D)=0\)。计算 \([y/\mathfrak d]\) 时，对 \(q\mid y\) 有 \(q\mid b\)，\(D\equiv-\zeta a\bmod q\)。第一定理使 \(\zeta\) 在每颗 \(q\) 上的剩余域可开 \(p\) 次根，而两个有理数在同一 \(q\) 上的 Hilbert 总和为零。余下的 \(h_\lambda(y,D)\) 也为零，这给 (5) 第一式。最后 \([\gamma]\) 在 \(F(\gamma)\) 独立于全部 \([d_s]\)：取到 \(F\) 的范数时，它给类 \([C_1]\)，各 \([d_s]\) 给 \([1-C_1]\)，二者独立，因为前一类非零且为野单位，后一类的野赋值为一。[Furtwängler 两定理的指数及坐标条件](https://arxiv.org/pdf/1103.4692#page=17)

## 5. 内、外两组原始因子的无野项互反式

设 \(\Pi_{ab}(t)\) 是外素以 \(\zeta=b/a,\alpha=-c/a\) 标记后，对 \(1+\alpha\zeta^t\) 取得的完整 Artin 表。设
\[
   U_{xy}(s)=[(1-\eta\zeta^s)/\eta\,/\,J_{xy}],\qquad
   H_{ab}(s)=U_{xy}(s)-\Pi_{ab}(-s).
\]
循环及交换指标定义其它五组。则
\[
          \boxed{\ H_{ab}(j)=jH_{ac}(j^{-1})\quad(j\ne0),\qquad
                    H_{ba}(s)=-H_{ab}(1-s).\ }                          \tag{6}
\]
这是内、外**不同素支撑**之间的关系，不需要两个支撑中的素逐一对应。单独在内层，(3) 可改写为
\[
     U_{xy}(j)-jU_{xz}(j^{-1})
                    =-h_\lambda(z-\zeta^j x,y-\zeta x).                 \tag{7}
\]
因 \((1-\eta\zeta^s)/\eta\) 在 (1) 节的各自专属三上素仍有赋值一，这 \(p\) 个校正根式独立。故 (7) 的 \(p-1\) 条方程在线性表变量上独立。

证明中先注意 \([x/(y-\zeta x)^\circ]=0\)。在整除 \(x\) 的驯素，\(y-\zeta x\equiv y\)，同一有理素上的有理符号总和为零；在野处 \(x\) 是 \(p\) 次幂。在内标记上 \(\eta=x/z\)，故 \([\eta/J_{xy}]=-A_{xy}\)，即 \(U_{xy}=R_{xy}+A_{xy}\)，这给 (7)。交换 \(x,y\) 时标记变为 \(\zeta'=1/\zeta,\ \eta'=\zeta\eta\)，从而 \(R_{yx}(s)=-R_{xy}(1-s)\)。两个 \(A\) 常数亦因共轭而相反，故同一交换式对 \(U\) 成立。

有理野单位为 \(p\) 次幂时等于自己的 \(p\) 次幂模 \(p^2\)。故 \(a+b+c\equiv a^p+b^p+c^p=0\bmod p^2\)，并有 \(x\equiv x^p=b+c\equiv-a\bmod p^2\)，同理 \(y\equiv-b,\ z\equiv-c\bmod p^2\)。对 \(j\ne0\)，每一外因子 \(c-\zeta^j a,\ b-\zeta a\) 的野赋值至多一。因而换成对应内因子的负数，商属于 \(U_{2p-3}\subset K_\lambda^{\times p}\)。于是 (7) 的野符号恰等于外因子的野符号。另一方面在 \((c-\zeta^j a,b-\zeta a)\) 的全局乘积中，两组外素分别给 \(\Pi_{ab}(-j)\) 和 \(-j\Pi_{ac}(-1/j)\)；这就是原交叉互反式，扣掉的坐标及 \(\zeta\) 的整个理想读数均为零。两式相减得 (6) 第一式。第二式再用 \(\Pi_{ba}(t)=-\Pi_{ab}(-1-t)\)。[外表符号、定向及交换式，§2](FERMAT_CROSS_RECIPROCITY_OF_THREE_DIFFERENCE_QUOTIENTS.md)

称去野后的原始因子为完全 \(p\) 次幂时该组无有效素。若 \(\Phi_p(b,a)\) 与 \(\Phi_p(y,x)\) 两组均无有效素，则 \(H_{ab}=H_{ba}=0\)。式 (6) 迫使 \(H_{ac}\) 与 \(H_{bc}\) 在**全部非零下标**消失。因此对另外一对有以下逐素排除。

* 若其内组无有效素而外组只有一颗，该外标记必须在由全部 \(1+\alpha\zeta^s\) 添根的 \(p^p\) 次扩张中完全分裂。事实上非零下标由 (6) 消失，最后一个由 \(\sum_s\Pi(s)=[3/\mathfrak d]=0\) 消失。
* 若其外组无有效素而内组只有一颗，该内标记必须在由 \(s\ne0\) 的全部 \((1-\eta\zeta^s)/\eta\) 添根的 \(p^{p-1}\) 次扩张中完全分裂。

两项中唯一素的重数在 \(\mathbf F_p\) 可逆，因此能从完整理想的读数落到该素。两种结论各自有明确的缺位条件；它们没有给出任意多个有效素的逐素分裂。[外层满秩及其总和，§§1、4](FERMAT_CROSS_RECIPROCITY_OF_THREE_DIFFERENCE_QUOTIENTS.md)

还可精确计算 (6) 两族字符的交。在 \(B^\times/B^{\times p}\) 中，旧族 \(1+\alpha\zeta^t\) 与新族 \(e_s/\eta\) 合计的秩为 \(2p-1\)，唯一公共线来自
\[
            \prod_s(e_s/\eta)=(1+\alpha)/(1-\alpha),\qquad
                         1-\alpha=2\eta^p=(\alpha\eta)^p .
\]
确实旧族的 \(t\ne0\) 各有自己的三上素，该处新族没有赋值。在旧族 \(t=0\) 的支撑，§1 给出新族的 \(p\) 个不同单位坐标向量，旧族为全一向量。基变换至 \(B\) 在三处不分歧，所以这些赋值同时验证秩和关系的唯一性。相应的内表总和可在有理数上计算：
\[
         \sum_s U_{xy}(s)=[(1+\alpha)/J_{xy}]
                        =[(a-c)/(y-\zeta x)^\circ].                     \tag{8}
\]
在该标记上 \(1+\alpha=(a-c)/a\)，且 \(a\) 由 §2 的坐标商在每颗素处开根。式 (8) 右端是前稿式 (1) 的有理驯特征 \(\chi_{y,x}(a-c)\)。故若第二项逐素排除中另有这一个可计算的值为零，最后的 \(s=0\) 也分裂，次数由 \(p^{p-1}\) 提高到 \(p^p\)。

## 6. 所有外差完整标记共同消掉的 \(p+1\) 个独立字符

取 \(\Xi_0=1,\ \Xi_{-1}=(1-\zeta)/\zeta\)。对 \(s\ne0,-1\)，写 \(k=-s\in\mathbf F_p^\times\)，在幂指数中取任意整数提升，在 \(\zeta\) 的指数中按模 \(p\) 计算，置
\[
       \Xi_s=(1-\zeta^{s+1})
          \left(\frac{1-\zeta^{1/k}}{\zeta-\zeta^{1/k}}\right)^{k}\in K^\times .
\]
则
\[
       P_s=[\Xi_s/\mathfrak d]\quad(s\in\mathbf F_p),\qquad
       [d_s/\Xi_s\,/I]=0,\qquad [\gamma/I]=0.                            \tag{9}
\]
在 \(F(\gamma)\) 上，全部 \(d_s/\Xi_s\) 连同 \(\gamma\) 定义一个次数恰为 \(p^{p+1}\) 的初等阿贝尔扩张。它只依赖于 \(p\)。**每个坐标对的完整外标记理想在此域内有平凡 Artin 元。** 特别是若该对的外差商只有一颗重数非 \(p\) 倍的非野素，其坐标选出的素必在整个域中完全分裂，无须对另外五组支撑作假设。

证明在 (2) 的野配对中，\(x,y,a\) 均为当地幂。对 \(s\ne0\)，\(1-\zeta^s y/x\) 与 \(D_s=a-\zeta^s b\) 在野处同类，理由与 §5 的模 \(p^2\) 比较相同；\(x\) 项给零。对 \(s\ne0,-1\)，有 \(D_s=-\zeta^s\tau_k(D)\)，其驯支撑 \(\tau_k\mathfrak d\) 和 \(\mathfrak d\) 不交。在前者，拉回 \(\tau_k\) 后，\(T=(1-\zeta)/D\) 的剩余为
\[
                  (1-\zeta^{1/k})/\bigl(a(\zeta-\zeta^{1/k})\bigr).
\]
在后者，\(D_s\equiv a(1-\zeta^{s+1})\)。对 \((D_s,T)\) 用乘积公式，前组因第一参数有正赋值而贡献逆符号并乘 \(k\)，后组因第二参数有负赋值也贡献逆符号。两组移至等式另一边即得所给 \(\Xi_s\)，因为 \([a/\mathfrak d]=0\)（用 \((a,D)\)，同 §2 处理 \((x,D)\)）。当 \(s=-1\)，\(D_s=-\zeta^{-1}D\)，故
\[
 h_\lambda(D_s,T)=h_\lambda(D,1-\zeta)+h_\lambda(\zeta,D)
                  =[(1-\zeta)/\zeta\,/\,\mathfrak d].
\]
这里使用 Steinberg 等式 \(h_\lambda(\zeta,1-\zeta)=0\)，以及右侧两项各自只有一份驯支撑。\(s=0\) 已由 (5) 证明。

若 \(\prod_s(d_s/\Xi_s)^{c_s}\) 为 \(F(\gamma)\) 中的 \(p\) 次幂，则 \(\sum c_s[d_s]\) 落在来自 \(F\) 的不变部。§1 的自由移位基迫使全部 \(c_s\) 相同。其全乘积为 \((1-C_1)/\prod_s\Xi_s\)，在 \(F\) 的任一野素赋值恰为 \(1-(p-1)=2-p\)：除 \(s=0\) 外所有 \(\Xi_s\) 的野赋值均为一。此数不被 \(p\) 整除，而 \(F^\times/F^{\times p}\to F(\gamma)^\times/F(\gamma)^{\times p}\) 的核由单位 \(C_1\) 生成。因此常数系数也只能为零。最后取到 \(F\) 的范数，\(\gamma\) 给 \(C_1\)，每个 \(d_s/\Xi_s\) 给 \(1-C_1\) 模 \(p\) 次幂，二者独立，故添入 \(\gamma\) 使秩再增一。所有根元均为 \(p\) 外单位，所以在 (1) 的素上取 Artin 元总是合法。多颗有效素时，(9) 保证的是它们按重数相乘为一。

## 7. 与原有零字符合并的精确次数与素数筛

记 \(F'=F(\gamma)\)。先前对第一情形的外标记已证下列五个 \(F\) 中的独立类均给零读数：
\[
    \beta_0,\ \beta_{-1},\ G,\ \zeta,\ 1+\zeta,\qquad
    \beta_s=1-\alpha\zeta^s,\quad
    G=\prod_{s\in\mathbf F_p}\beta_s^{\,i(s+1)-i(s)},\quad
    i(0)=0,\ i(s)=1/s\ (s\ne0).
\]
这里使用 \(d_p\ge(p+1)/2\ge4\) 以及第一情形的三个线性根均无额外 \(p\) 因子。再添三，其整份零读数由交叉互反得到，而三处赋值说明它与上述五个全局单位独立。这六个类都是野单位，包含 \(C_1=\beta_0/(\zeta\beta_{-1})\)。故在 \(F'\) 中余五维。[五个字符及其独立性，§5](FERMAT_DIFFERENCE_NORM_AND_THREE_ARTIN_CONDITIONS.md) · [三的完整零读数，§4](FERMAT_CROSS_RECIPROCITY_OF_THREE_DIFFERENCE_QUOTIENTS.md)

§6 的 \(p+1\) 维空间与来自 \(F\) 的全部野单位类相交为零。事实上若一个这样的单位记为 \(u\)，设它的类等于 \(\gamma^a\prod(d_s/\Xi_s)^{c_s}\) 的类。范数给 \(a=0\)，因为 \(u^p\) 的类为零。循环移位再使 \(c_s\) 恒定，而全乘积的野赋值 \(2-p\) 和 \(u\) 的野赋值零迫使常数也为零。因而取上述所有类的 \(p\) 次根，得到固定于 \(p\) 的扩张
\[
                 [L:F']=p^{p+6},\qquad \operatorname{Art}_{L/F'}(I)=1.     \tag{10}
\]
唯一有效外素必须在 (1) 指定的 \(F'\) 素处于整个 \(L/F'\) 完全分裂。

其中含一个在 \(F\) 上正规的非阿贝尔子域 \(J=F(\zeta_{p^2},C_1^{1/p^2})\)：(10) 包含 \(\zeta,\gamma\) 的 \(p\) 次根。\([\zeta],[C_1]\) 在 \(F\) 独立，由上面五个类的独立性可见。因此 \(C_1\) 在 \(F(\zeta_{p^2})\) 仍非 \(p\) 次幂，在已含 \(\mu_{p^2}\) 的此域添入 \(C_1^{1/p^2}\) 给出 \(p^2\) 次循环扩张。总次数 \(p^3\) 又说明 \(F(C_1^{1/p^2})\) 与 \(F(\zeta_{p^2})\) 在 \(F\) 上线性无交。故可取固定 \(C_1^{1/p^2}\) 的阶 \(p\) 提升，按 \(1+p\) 次幂作用于 \(C_{p^2}\)，确有 \(\operatorname{Gal}(J/F)\simeq C_{p^2}\rtimes C_p\)。在单素分支，下方的 \(F\) 标记也在这座正规非阿贝尔塔中完全分裂。

最后，以所有在 \(F/\mathbf Q\) 完全分裂的有理素为分母，允许两种相反坐标取向同时满足 (10) 的素的相对上密度至多
\[
                         \frac{p-1}{2p^{p+5}} .                           \tag{11}
\]
固定 \(p\)，在 \(F'\) 的所有素理想中，于 \(L/F'\) 分裂者的自然密度为 \(p^{-(p+6)}\)。每一颗真正能作该对唯一有效素的有理素必须在两个不同的次数一标记上通过测试。原标记的 \((\zeta,\alpha,\gamma)\) 剩余为 \((b/a,-c/a,y/x)\)，逆序标记为 \((a/b,-c/b,x/y)\)，两者都是同一抽象域 \(F'\) 的素，且 \(\zeta\) 剩余互逆而不同。因此每个通过双取向筛的有理素至少占用两个完全分裂的 \(F'\) 素。以范数不超过 \(X\) 的素理想计数，再除以在 \(F\) 分裂的有理素数目 \(\sim\mathrm{Li}(X)/(p(p-1))\)，即得 (11)。此界描述固定数域的筛选条件，不限制费马点取值的分布。[Chebotarev 定理与素理想计数](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

[局部标记、交换号与野处同余的有限复算](verify_two_nonabelian_difference_tables.py)
