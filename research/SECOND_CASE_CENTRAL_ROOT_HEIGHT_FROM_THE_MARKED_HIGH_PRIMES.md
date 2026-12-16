# 第二情形中央整数根的高度与一对较小的互素底数

设 \(p\ge5\) 为奇素数，\(a^p+b^p+c^p=0\) 为本原非零整数点，\(p\mid c\)。置 \(H=\max(|a|,|b|)\)，\(h=v_p(c)\)。由原整数分解及已证的第二情形深度条件，有
\[
 m^p=a+c,\quad v^p=b+c,\quad n^p=p(a+b),\quad
 -c=nR,\quad R^p=\frac{a^p+b^p}{p(a+b)},\quad
 R>0,\quad (n,R)=1,\quad |n|=p^h u,\quad h\ge3 .                   \tag{1}
\]
本文用所有素因子的原重数。原有高度界 \(H^{2/p}\le100p^3u^3\) 涉及整个高因子 \(u\)。下面的式 (7) 只含 \(u\) 中使 \(-v/m\) 具有阶 \(p\) 的部分，因而在给定这件整数后有效控制原整数点的高度。另一对由整数根确定的互素底数给出严格较小的同形圆分值；第 4 节给出它何时构成费马下降的充要幂条件。【本稿推导】[原整数分解与 \(h\ge3\)](SECOND_CASE_WEIGHT_ONE_CYCLIC_DEPTH.md) · [原来的实估计与整数野估计](FERMAT_INTEGER_HEIGHT_AND_SPLIT_HIGH_FACTORS.md#1-三个有理整数根给出的实高度下界)

## 1. 高因子的两种剩余与三次整除

对 \(\ell^w\parallel u\)，在 \(\mathbf F_\ell^\times\) 作标记
\[
             \varepsilon_\ell=-v/m,\qquad \rho_\ell=R/m^{p-1}.
\]
二者均在 \(\mu_p\) 内。事实上 \(s=a+b=n^p/p\) 被 \(\ell^{pw}\) 整除，\(a,b,m,v,R\) 均为该处单位。模 \(\ell\) 有 \(m^p=a,\ v^p=b=-a\)；将 \(b=-a+s\) 代入整系数差商得 \(R^p\equiv a^{p-1}\)。定义互素正整数 \(A,B,D\)，分别将满足以下条件的 \(\ell^w\) 全数相乘：
\[
 A:\ \varepsilon_\ell=\rho_\ell=1,\qquad
 B:\ \varepsilon_\ell=1,\ \rho_\ell\ne1,\qquad
 D:\ \varepsilon_\ell\ne1.
\]
于是 \(u=ABD\)。每颗 \(\ell\mid BD\) 都是 \(1\bmod p\) 的素，与 \(R\) 的支撑不交。记
\[
         L=p(m+v)+2n,\qquad T=p(m+v)/n,\qquad
         M=(p-1)(2p-1)/3,\qquad J=\gcd(A^2,M).
\]
\(M\) 为正整数。对 \(\ell^w\parallel u\) 有
\[
 \begin{array}{c|c}
 \ell\mid A& v_\ell(L)\ge3w+\min(v_\ell M,2w)\\
 \ell\mid B& v_\ell(L)=w\\
 \ell\mid D& v_\ell(L)=0 .
 \end{array}                                                         \tag{2}
\]
第一行若 \(v_\ell M<2w\) 则取等号。

**证明。** 固定 \(\ell\)，令 \(t=c/a,\ z=(1+t^p)^{1/p}=-b/a\)，根取约化到 1 的分支。等号由 \(b/a\equiv-1\bmod\ell\) 和 Hensel 唯一性给出。下文用同一字母表示 \(\varepsilon_\ell,\rho_\ell\) 的当地单位根提升。取 \(\alpha^p=a,\ \alpha\equiv m\bmod\ell\)，则
\[
 m=\alpha(1+t)^{1/p},\quad
 v=-\varepsilon_\ell\alpha(z-t)^{1/p},\quad
 R=\rho_\ell\alpha^{p-1}U,\qquad
 U=\left(\frac{1+z+\cdots+z^{p-1}}p\right)^{1/p}.
\]
其中主单位 \(z,U\) 都同余 \(1\bmod\ell^{pw}\)。若 \(\varepsilon_\ell\ne1\)，则 \(m+v\) 为单位，直接得 (2) 末行。若 \(\varepsilon_\ell=1\)，用 \(n=-t\alpha/(\rho_\ell U)\) 得
\[
                 T=-2\rho_\ell
                     -\rho_\ell\,\frac{M}{p^2}t^2+O(\ell^{4w}).       \tag{3}
\]
确实，\(\binom{1/p}{k}\in\mathbf Z_\ell\)，由整数值二项多项式的连续性即得。把 \(z-t\) 换为 \(1-t\) 对两根的差只造成 \(O(\ell^{pw})\) 误差。用 \(1\) 替换 \(U\) 后，保留两根之差的一次与三次项，再乘 \(-p\rho_\ell/t\) 得 (3)；余项深度至少 \(\min(4,p-1)w=4w\)。在 \(B\) 中，\(\ell\equiv1\bmod p\) 蕴含 \(\ell\ge2p+1\)，故 \(\ell\nmid 2M\)。于是 \(v_\ell(T+2)=0\)，而 \(v_\ell(T+2\rho_\ell)=2w\) 恰成立。在 \(A\) 中用 \(\rho_\ell=1\)。因 \(L=n(T+2)\)，三行均证。

在野处有
\[
                       v_p(T+2)=2h-2,\qquad v_p(L)=3h-2.             \tag{4}
\]
回顾其证明。\(p\) 处取 \(\alpha=m/(1+t)^{1/p}\)，同样有 \(z=-b/a=(1+t^p)^{1/p}=1+O(p^{ph-1})\)。\(R/\alpha^{p-1}\) 为 \(1+O(p^{ph-2})\)，因为几何平均 \((1+\cdots+z^{p-1})/p=1+O(p^{ph-1})\)；在 \(z=1\) 展开，一次系数为 \((p-1)/2\)。当地 \(p\) 次根唯一。换去 \(z,U\) 所致误差赋值至少 \(ph-2+1-h>2h-2\)。二项式差的一、三次项给 \(T+2\equiv-M(t/p)^2\bmod p^{2h-1}\)。奇数 \(k\ge5\) 的贡献赋值至少 \((k-1)(h-1)-v_p(k!)>2h-2\)，且 \(p\nmid M\)。遂得 (4)。[野展开完整推导，式 (4j)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md)

## 2. 正整数 \(B^2\) 在另一件圆分值中的精确重数

写 \(T=N/D\) 为既约分数，分母恰等于上面定义的 \(D\)。这是因为 \(\ell\mid D\) 时 \(m+v\) 为单位；\(\ell\mid A B\) 时 (3) 给 \(T\) 整；在 \(p\) 处用 (4)。令
\[
 \gamma=\gcd(N,2D)=\gcd(N,2),\qquad X=N/\gamma,\quad Y=-2D/\gamma .
\]
于是 \(X,Y\) 是互素的非零整数、\(p\) 单位，且
\[
 v_p(X-Y)=2h-2,\qquad
 A^2J\,p^{2h-2}\mid N+2D,\qquad
 P=\frac{\Phi_p(X,Y)}p=B^2 W,\quad W\in\mathbf Z_{>0},\quad
                        (W,2pn)=1 .                                  \tag{5}
\]
所有整除 \(W\) 的素均为 \(1\bmod p\)。第一项和第二项由 (2)–(4) 以及 \(\ell\nmid D\) 对 \(\ell\mid A\) 成立给出。对 \(P\) 的野赋值用 \(p\mid X-Y\) 及升指数，得到 \(v_p(\Phi_p(X,Y))=1\)。在 \(\ell^w\parallel B\) 处，(3) 给 \(v_\ell(T+2\rho_\ell)=2w\)。其余 \(T+2\eta,\ \eta\in\mu_p,\ \eta\ne\rho_\ell\) 全是单位，特别 \(T+2\) 是单位。对 \((T^p+2^p)/(T+2)\) 取赋值，遂有 \(v_\ell(P)=2w\) **精确成立**。在 \(\ell\mid A,\ \ell\ne2\) 处，\(\Phi_p\) 的两底数同余且为单位，故圆分值非零模 \(\ell\)。在 \(\ell\mid D\) 处，只有 \(Y\) 约化到零。二处因 \(X,Y\) 互素，圆分值总为奇数。其余的素整除 \(P\) 时 \(X/Y\) 在剩余域的阶恰为 \(p\)。

## 3. 仅由 \(D\) 控制的实高度

以下显式界均适用于全部坐标符号：
\[
 \begin{gathered}
 D>\frac{p^{2h-2}A^2 J}{3p+2},\qquad
 H^{2/p}\le C_p\, B^2D^3/J,\qquad C_p=4p^2(3p+2),                  \tag{6}\\
 \boxed{\qquad
 R^{2/(p-1)}\ \le\ H^{2/p}\
 \le \frac{C_p}{J}\left(\frac{3p}{\gamma}\right)^{p-1}D^{p+2}.
 \qquad}                                                             \tag{7}
 \end{gathered}
\]
首先 \(|T|<3p\)。把坐标同时变号取得 \(c=-C<0\)；则 \(x=a/C,\ y=b/C\) 满足 \(x^p+y^p=1\)，且 \(x+y>0\)。若两者非负，以 \(x+y\ge1\)、\(0\le x,y\le1\) 代入
\[
 |T|=p^{1-1/p}
 \frac{|(1-x)^{1/p}+(1-y)^{1/p}|}{(x+y)^{1/p}}
\]
得 \(|T|<2p\)，其中实根带符号。否则交换使 \(y=-t_0\le0,\ x=(1+t_0^p)^{1/p}\)，则 \(t_0<x\le t_0+1\)，且 \(1\le p x^{p-1}(x-t_0)\)。对于 \(0\le t_0\le2\)，分子至多 \(3^{1/p}\)，故 \(|T|\le p x^{1-1/p}3^{1/p}<3p\)。对于 \(t_0\ge2\)，分子为 \((1+t_0)^{1/p}-(x-1)^{1/p}\)，由中值定理至多 \(2(x-1)^{1/p-1}/p\)，故 \(|T|\le 2(x/(x-1))^{1-1/p}<4\)。该表示同时给出 \(T\ne0\)：若 \(m+v=0\)，则 \(s+2c=0\)，即 \(x+y=2\)，与上面两种符号下 \(x+y<2\) 矛盾。由 (4)，\(N+2D\ne0\)；结合 (5) 得 (6) 第一式。

交换两坐标使 \(H=|a|\)，此交换不改 \(T,D\)，\(A,B\) 也不变：\(\varepsilon\) 换成其逆，且 \(\varepsilon=1\) 时 \(\rho\) 不变。取 \(t=c/a\)。差商的积分表达给 \(R^p\le H^{p-1}\)，故 \(|t|=|n|R/H\le |n|H^{-1/p}\)。若 \(0<|t|\le1/2\)，则 \(|T+2|\le20t^2\)。具体地，置 \(z=(1+t^p)^{1/p}\)，\(U=R/H^{(p-1)/p}\)；有 \(0<U\le1,\ |z-1|\le 2|t|^p/p,\ |U-1|\le |z-1|\)。在 \(T=-(pU/t)((1+t)^{1/p}-(z-t)^{1/p})\) 中，函数 \(f(w)=w^{1/p}\) 在 \([1/2,3/2]\) 上有 \(|f'''(w)|\le16/p\)，并可将 \(z-t\) 换为 \(1-t\) 付出至多 \(3|z-1|/p\) 的根值误差。用 Taylor 中心差即得此界。结合 (5) 可得
\[
       p^{2h-2} A^2J\le D|T+2|\le20D n^2/H^{2/p}.
\]
代入 \(|n|=p^h ABD\) 得 (6) 第二式，常数在本支可取 \(20p^2\)。若 \(|t|>1/2\)，则 \(H^{1/p}<2|n|\)；用 (6) 第一式消去 \(p^{2h}A^2\) 即得同一结果。最后 \(\Phi_p(X,Y)\le p\max(|X|,|Y|)^{p-1}\le p(3pD/\gamma)^{p-1}\)，故由 (5) 得 \(B^2\le (3pD/\gamma)^{p-1}\)，证明 (7)。

指定整数 \(p,D\) 后，(7) 给出有限搜索上界，例如 \(H\le(C_p(3p)^{p-1}D^{p+2})^{p/2}\)。因此亦可把 \(D\) 限定在一个给定的有限区间。若仅给出 \(D\) 的素因子集合，它们的原重数仍可能任意大；该参数输入不能直接给出这里的有限搜索。本文没有执行这类一般高度枚举。

## 4. 严格较小的中央圆分值与下降条件

**与全部尖点的跨素条件合用。** 以 \(p=59\) 为例，置 \(\Pi=\prod_{q\le311,\ q\ {\rm prime},\ q\notin\{59,137\}}q\)。这 62 颗素对第二情形均满足 \(v_q(a+b)=59v_q(c)>0\)。故它们全整除 \(n\)，且均不为 \(1\bmod59\)；两个相位都只能取一，因此 \(\Pi\mid A\)。此时 \(M=2262=2\cdot3\cdot13\cdot29\) 全被 \(\Pi\) 包含，\(J=M\)。式 (6) 与 \(h\ge3\) 因而给出
\[
 D\ge D_0=\left\lfloor\frac{59^4\,2262\,\Pi^2}{179}\right\rfloor+1>10^{250},
 \qquad
 H\ \ge\frac{(59^3\Pi D_0)^{59}}{118}>10^{22279}.
\]
后一式用 \(|n|^p=p|a+b|\le2pH\)。这里 \(D\) 专指 \(-v/m\) 有严格阶 59 的**另一批**素的完整素幂乘积；其与 \(\Pi\) 互素。两条十进制下界都可直接以整数幂比较验证。指数 59 已另有经典反证，此例用来核对两条一般推导是否对同一假想整数点给出相容的大小约束。[62 颗高因子素及可重算证书，§4](FERMAT_FULL_CUSPIDAL_DESCENT_AND_SECOND_CASE_CLASS_MAP.md) · [整数幂比较](verify_full_cuspidal_class_map.py)

有如下整数与高度的严格比较：
\[
                  1<P<R,\qquad
                  \frac{P}{R}\le 2p
                     \left(\frac{3}{\gamma p^{h-1}}\right)^{p-1}.     \tag{8}
\]
\(D\le u\le(2pH)^{1/p}/p^h\) 来自 (1)。另一方面，令 \(r=b/a\in[-1,1]\)，则 \((1+r^p)/(1+r)\ge1/2\)；故 \(R\ge H^{(p-1)/p}/(2p)^{1/p}\)。和上述 \(P\le(3pD/\gamma)^{p-1}\) 合并即得 (8) 上界，对 \(p\ge5,h\ge3\) 严格小于一。对任意实的 \(X,Y\)，\(\Phi_p(X,Y)\ge\max(|X|,|Y|)^{p-1}/2\)，分别从同号的幂和及异号的差商得出。因此 \(P\ge D^{p-1}/(2p)>1\)，最后一步用 (6) 第一式及 \(p\ge5,h\ge3\)。

对于这一特定有序底数 \(X,Y\)，式 (5) 给 \(p\mid X-Y\) 且 \(\gcd(P,p(X-Y))=1\)。确实任何共同非野素会使 \(\Phi_p(X,Y)\equiv pY^{p-1}\ne0\)；野素已在 \(P\) 中剔除。于是
\[
 \begin{aligned}
 X^p-Y^p\text{ 为整数 }p\text{ 次幂}
 \quad\Longleftrightarrow\quad
 P\text{ 与 }p(X-Y)\text{ 均为整数 }p\text{ 次幂}.                  \tag{9}
 \end{aligned}
\]
在 (9) 成立时 \(X^p-Y^p=(n_1R_1)^p\)，其中 \(R_1^p=P,\ n_1^p=p(X-Y)\)。\(X,-Y,-n_1R_1\) 是两两互素、三项非零的第二情形整数点，新野深为 \(h_1=(2h-1)/p<h\)，新中央整数根为 \(R_1<R\)。因此当原反例取所有同指数反例中的最小深度、且 \(p\mid2h-1\) 时，\(P\) 或 \(X-Y\) 至少有一颗非野素，其原重数不被 \(p\) 整除。\(h=(p+1)/2\) 时不用最小性，因为 (9) 会给野深一，与 (1) 的一般深度条件矛盾。若 \(p\nmid2h-1\)，野赋值本身已阻止这一次下降。一般情形尚未证明 (9) 右侧两项为幂。

## 5. 原中央根与较小幂差的公共部分来自固定整数

下文的固定范数控制原 \(R\) 的支撑。先记录另一组可直接从原高因子检验的下降障碍。

**一次及连续下降的必要条件【本稿推导】。** 若式 (9) 的两项同时成幂，取其中构造的新点，令其第三坐标为 \(c_1=-n_1R_1\)。对原 \(B\) 的每颗 \(\ell^w\parallel B\) 必有
\[
      p\mid w,\qquad v_\ell(R_1)=2w/p,\qquad
      \ell\equiv1\bmod p^2,\qquad X/Y\equiv\rho_\ell\bmod\ell .
\]
事实上式 (5) 给 \(v_\ell(P)=2w\)，而 \(p(X-Y)\) 在 \(\ell\) 是单位；式 (3) 给 \(X/Y=-T/2\equiv\rho_\ell\ne1\)。新点的两个侧边和 \(X+c_1,-Y+c_1\) 都是整数 \(p\) 次幂。因 \(\ell\mid c_1\)，\(X/Y\) 也是 \(p\) 次剩余，且其阶等于 \(p\)，故 \(p^2\mid\ell-1\)。同样，在原 \(A\) 的每颗 \(\ell^w\parallel A,\ \ell\nmid 2M\) 上，式 (2) 的等号给 \(v_\ell(X-Y)=2w,\ v_\ell(P)=0\)，从而 \(p\mid w,\ v_\ell(n_1)=2w/p\)。所以 \(AB\) 在 \(2pM\) 外的部分必须是一个完整的整数 \(p\) 次幂；即使 \(B\) 的重数都合格，只要其中有一个 \(\ell\not\equiv1\bmod p^2\)，仍能排除这一次下降。对每颗 \(\ell\mid B\) 还可在新点的已定取向 \(X/Y\bmod\ell\) 应用中央导数检验，因为它确实整除 \(R_1\)。[中央导数的取向条件](SECOND_CASE_CENTRAL_DERIVATIVE_AND_THE_REAL_CIRCULAR_UNIT.md#2-标记处的整值和导数)

若使用同一有序变换连续成功 \(j\) 次，记各点的野深为 \(h_0=h,h_1,\ldots,h_j\)。由 \(p h_{i+1}=2h_i-1\) 逐次得到
\[
        p^j\bigl((p-2)h_j+1\bigr)=2^j\bigl((p-2)h+1\bigr),\qquad
        j\le v_p\bigl((p-2)h+1\bigr).
\]
在每个成功步骤，右侧对应的野赋值恰减一。这个终止上界只来自整数深度；要排除起始点，还须证明在某一终止分支中发生新的矛盾。

**全部 \(A\) 素的精确重数，包括 \(2\)【本稿推导】。** 令 \(b_\ell=v_\ell((p-1)(2p-1)/6)\)。对每颗 \(\ell^w\parallel A\)，在 \(p\ge7\) 时都有
\[
              v_\ell(X-Y)=2w+b_\ell .                              \tag{9a}
\]
特别地，\(2\mid c\) 时取 \(w=v_2(c)\)，右侧为 \(2w+v_2(p-1)-1\)。在 \(p=5\) 时唯一须更改的情形是 \(\ell=2,w=1\)，其精确值为 5。

在 (3) 的记号中，令 \(t=c/a\)、\(\theta=1/p\)，\(v_\ell(t)=w\)。两标记在 \(A\) 都等于一，且 \(z,U\equiv1\bmod\ell^{pw}\)。在 \(\mathbf Z_\ell\) 上，\(\binom{\theta}{j}\) 为整。把 \(z-t\) 替换为 \(1-t\)、把 \(U\) 替换为一，在 \(x=-T/2\) 中的误差赋值至少为 \((p-1)w-v_\ell(2)\)。故有
\[
 x=1+p\binom{\theta}{3}t^2+
       p\sum_{\substack{j\ge5\\j\ {\rm 奇}}}\binom{\theta}{j}t^{j-1}
       +O\bigl(\ell^{(p-1)w-v_\ell(2)}\bigr).
\]
二次项系数为 \((p-1)(2p-1)/(6p^2)\)。用
\(\binom{\theta}{j}=\theta(\theta-1)(\theta-2)\binom{\theta-3}{j-3}/(j(j-1)(j-2))\)
估计高项。对奇 \(j\ge5\)，有 \(v_\ell(j(j-1)(j-2))-v_\ell(6)<j-3\)。在奇素处三连数至多一项为 \(\ell\) 倍数，且 \(\log_3 j<j-3\)；在二处仅 \(j-1\) 为偶，且 \(\log_2(j-1)-1<j-3\)。因此每个高项均比二次项深。外部误差也更深，因为 \((p-3)w>v_\ell((p-1)(2p-1)/3)\)。对 \(p\ge7\)，后二因子互素，奇素处用 \(\log_3(2p-1)<p-3\)，二处用 \(\log_2(p-1)<p-3\)；\(p=5\) 直接比较。在唯一的边界 \(p=5,\ell=2,w=1\)，在模 256 下遍历全部 \(t\equiv2\bmod4\)，奇单位五次根为其 13 次幂（\(5\cdot13\equiv1\bmod64\)），得到 \(5U((1+t)^{1/5}-(z-t)^{1/5})-2t\equiv128\bmod256\)。除以 \(2t\) 即得 5。因 \(\ell\nmid Y\)，这给出 (9a)。[逐类整数复算](verify_second_case_central_root_height_from_marked_high_primes.py)

**这些重数沿实际下降的传播。** 对每颗 \(\ell\mid c,\ \ell\ne p,\ \ell\not\equiv1\bmod p^2\)，若下一点存在，该素必属于 \(A\)。原 \(R\) 的素都是 \(1\bmod p^2\)，而上文已证明 \(B\) 的素在一次成功下降时亦满足此同余。若 \(\ell\mid D\)，它整除新点侧坐标 \(Y\) 且 \(\ell\equiv1\bmod p\)；新点的侧坐标素须满足 \(\ell^{p-1}\equiv1\bmod p^2\)，这又给 \(\ell\equiv1\bmod p^2\)。于是 (9a) 适用。记第 \(i\) 个实际点此素在中央坐标中的重数为 \(w_i\)。因为 \(P\) 在 \(\ell\mid A\) 处是单位，\(p w_{i+1}=2w_i+b_\ell\)，且 \(w_{i+1}>0\)。当 \(p\ge7\)，经过 \(j\) 次成功下降必有
\[
 p^j((p-2)w_j-b_\ell)=2^j((p-2)w_0-b_\ell),\qquad
 p^j\mid w_0+b_\ell h.                                               \tag{9b}
\]
第二式将重数递推与 \(p h_{i+1}=2h_i-1\) 相加得到。若 \(\ell\nmid(p-1)(2p-1)\) 且 \(\ell>3\)，便有 \(p^j\mid v_\ell(c)\)。特别，每颗满足非相邻剩余条件的浅素 \(q=kp+1,\ p\nmid k\) 都整除原 \(c\)，且 \(q>2p-1\)，故它在同一原坐标上的完整重数都受此约束。偶 \(c\) 更无须寻找辅助素。若 \(p\equiv3\bmod4\)，一次下降已要求 \(p\mid v_2(c)\)；一般 \(p\) 则要求 \(p\mid 2v_2(c)+v_2(p-1)-1\)。这些条件检验式 (9) 能否在指定点上成立。[强制出现的原坐标素，§6](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

令 \(\xi=\zeta_{p^2}\)，\(F=\mathbf Q(\xi)^+\)，并置
\[
 U_\xi=\frac{1-\xi^p}{(1-\xi)^p},\qquad
 E_p=\big|N_{F/\mathbf Q}(p^{p-1}+2^p U_\xi)\big| .
\]
\(U_\xi\) 是实圆分单位：分子在 \(\mathbf Q(\xi)\) 内是 \(p\) 个与 \(1-\xi\) 相伴的共轭素元之积，复共轭给分子、分母同一乘数 \(-\xi^{-p}\)。野处 \(2^pU_\xi\) 为单位，二处 \(p^{p-1}\) 为单位，故 \(E_p>0,\ \gcd(E_p,2p)=1\)。以 \(E_p^{(+)}\) 表示 \(E_p\) 中只保留 \(q\equiv1\bmod p^2\) 素因子的完整部分。则
\[
              \boxed{\qquad
       \gcd(R,\,|X^p-Y^p|)\ \mid\ E_p^{(+)} .
                   \qquad}                                           \tag{10}
\]
这控制整份最大公因数，包括重复出现的同一颗素。令 \(q^w\parallel R\)。模 \(q^w\) 有 \(m^p=a,\ v^p=b,\ n^p=p(a+b)\)，各分母 \(m,v,n,D,\gamma\) 都是单位。取 \(Z=-m/v\)。费马式给 \(Z^{p^2}\equiv1\bmod q^w\)，而 \(Z^p\) 模 \(q\) 的阶为 \(p\)：否则 \(q\mid a+b\)，由 (1) 和 \((n,R)=1\) 排除。故 \(q\equiv1\bmod p^2\)，且可取唯一的 \(q\) 进单位根 \(\widetilde Z\equiv Z\bmod q^w\) 来标记 \(\xi\)。换取向时保持这条原整数确定的同余。用 \((n/v)^p\equiv p(1-Z^p)\) 得
\[
         T^p+2^p\ \equiv\
       \frac{p^{p-1}+2^p U_{\widetilde Z}}{U_{\widetilde Z}}
                      \pmod{q^w}.
\]
因 \(X^p-Y^p=(D/\gamma)^p(T^p+2^p)\)，两整数的公共重数不超过该标记下 \(v_q(p^{p-1}+2^pU_{\widetilde Z})\)。\(q\) 在 \(F\) 完全分裂，所得单个赋值至多 \(v_q(E_p)\)。逐素相乘即得 (10)。还可在 \(E_p^{(+)}\) 中删去没有任何本原 \(Z\bmod q\) 同时满足上式的消失与中央导数检验的素。后者是在 \(-a/b=Z^p\bmod q\) 的指定取向上使用式 (3)。[中央零点所需的另一条整体字符约束](SECOND_CASE_CENTRAL_DERIVATIVE_AND_THE_REAL_CIRCULAR_UNIT.md#2-标记处的整值和导数)

令 \(L(T)=p^{p-1}(1-T)^{p-1}+2^p\Phi_p(T)\)。因 \(L(\xi)=(1-\xi)^{p-1}(p^{p-1}+2^pU_\xi)\)，且 \(N_{\mathbf Q(\xi)/\mathbf Q}(1-\xi)=p\)，有直接可算的整式
\[
             p^{p-1} E_p^2=\operatorname{Res}(\Phi_{p^2},L).
\]
在单位圆上 \(|L(T)|\le(2p)^{p-1}+2^p p\le(2p)^p\)，所以 \(E_p\le(2p)^{p^2(p-1)/2}\)。由 \(|n|\ge p^h,\ |a+b|\le2H\) 及第 4 节得 \(R\ge p^{h(p-1)}/(2p)\)。特别地 \(h\ge p^2\) 时 \(R>E_p\)，故原 \(R\) 的全部素幂不可能都转入 \(X^p-Y^p\)。这也允许因同一颗素在新幂差中重数不足而失去整除。

在 \(p=5\) 得 \(E_5=3567296768307675226030362433249\)，它是素数，且为 \(-1\bmod25\)，因而 (10) 的右端是 \(1\)。程序用三级 Pocklington 算术证书核实素性。\(p=11,\ q=7019\) 带入固定范数得到重数一；对两件会使 \(T^p+2^p\) 消失的指定 \(Z\bmod q\)，中央导数均非零，故这颗素也可从 (10) 的上界删去。相反，在 \(p=19,\ q=20939\) 两个对应取向都通过这一项导数检验。[野首项、1188 个驯标记、实估计和固定范数复算](verify_second_case_central_root_height_from_marked_high_primes.py)

## 6. 一次成功下降在野处和被强制的驯素处固定同一件整数【本稿推导】

设 \(p\ge7\)，写
\[
   C=\frac{(p-1)(2p-1)}6,\qquad
   J_C=\prod_{\ell\mid A}\ell^{v_\ell(C)},\qquad K=C/J_C,\qquad
   \kappa=|Y|/D\in\{1,2\}.
\]
这里 \(J_C\) 取 \(C\) 中的完整素幂，与 (2) 的 \(J\) 分别定义。\(C\) 的每个素因子均非 \(1\bmod p\)：对超过 \(p\) 的因子，唯一可能是 \(2p-1\) 本身。因此对 \(\ell\mid C\)，有 \(\ell\mid A\) 当且仅当 \(\ell\mid c\)。确实 \(BD\) 的素都是 \(1\bmod p\)，\(R\) 的素都是 \(1\bmod p^2\)。后一性质来自 \(\ell\mid R\) 时 \(-b/a=(-v/m)^p\bmod\ell\) 恰有阶 \(p\)。

若 (9) 的两项同时成幂，则有**只涉及原 \(c\) 的固定单位因子检验**
\[
      \boxed{\quad K^{p-1}\equiv1\bmod p^2,\qquad
       K=\prod_{\substack{\ell\mid C\\\ell\nmid c}}\ell^{v_\ell(C)}.\quad}           \tag{11}
\]
并且对任一 \(q=kp+1,\ p\nmid k\) 满足
\((\mathbf F_q^\times)^p\cap(-1-(\mathbf F_q^\times)^p)=\varnothing\)，有 \(q\mid A\)。在该处用加法记 \(p\) 次幂类，并沿用补范数稿的 \(L=p^{p-1},\ K_0=2L^p-(L+2)^p,\ \Delta=H_-^2V,\ H_-=|m-v|/(2/\kappa)\)。则
\[
 [D]=-[\kappa],\qquad 2[R]=2[\kappa]-[K],\qquad
 [m]=[v]=-[R],\qquad [V]=[K_0]-[K]\quad(q\nmid K_0).               \tag{12}
\]
前面三式均不需要 \(q\nmid K_0\)。这些是同一原点的实际单位读数。[被迫整除 \(n\) 的素数及补范数](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md)

**证明。** 由 (9)、(9a) 对所有素数取赋值，得 \(p\mid2h-1\)，且 \(A^2J_C\) 与 \(B\) 是整数 \(p\) 次幂。对 \(B\) 用 \(v_\ell(P)=2v_\ell(B)\)。取 \(s=p\) 或上述 \(s=q\)，令 \([\,\cdot\,]_s\) 表示 \(\mathbf Q_s^\times/\mathbf Q_s^{\times p}\) 中的类。对驯素，§5 的证明给 \(q\mid A\)；在野素与这个驯素均有
\[
                [p(X-Y)]_s=[(C/p)Y(c/a)^2]_s .                      \tag{13}
\]
对 \(q\)，由 \(q\ge2p+1,\ q\nmid 2pC\)，(3) 给出 \(x-1=(C/p^2)(c/a)^2(1+q\mathbf Z_q)\)，其中 \(x=X/Y\)。主单位都可开 \(p\) 次根。对 \(p\) 需相对精度 \(p^2\)。在 (4) 的同一展开中，奇 \(j\ge5\) 项的赋值至少 \((j-1)(h-1)-v_p(j!)\ge2h\)；可用 \(v_p(j!)\le(j-1)/(p-1),\ h\ge3,\ p\ge7\)。替换 \(z,U\) 的误差赋值至少 \((p-1)h-1\ge2h\)。故 \(x-1=(C/p^2)(c/a)^2(1+p^2\mathbf Z_p)\)，且 \(p\nmid C\)。这就证明 (13)。

成功下降使原 \(a\) 与新侧坐标 \(Y\) 在这两个地方都是 \(p\) 次幂。对 \(q\)，原侧根给 \(m^p=a\bmod q\)，新点的侧根给 \(-Y+c_1=-Y\bmod q\)，因 \(q\mid X-Y\) 而 \(q\mid c_1\)；对 \(p\)，原点和新点的中央坐标均被 \(p^3\) 整除，从同两条侧根式得到 \(p\) 次幂单位乘 \(1+p^2\mathbf Z_p\)。又 \([Y]_s=0\) 等价于 \([D]_s=-[\kappa]_s\)。将 \(c=-nR,\ |n|=p^h ABD\) 代入 (13)，用 \(2[A]_s=-[J_C]_s,\ [B]_s=0\) 及 \(p\mid 2h-1\)，即得
\[
                  2[R]_s=2[\kappa]_s-[K]_s .                         \tag{14}
\]
在 \(p\) 处 \(R\equiv1\bmod p^2\)；\(\kappa=2\) 只在 \(c\) 奇时出现，该分支的四端点引理已给 \(2^{p-1}=1\bmod p^2\)。故 (14) 在野处正是 (11)。对 \(q\mid A\)，\(\rho_q=\varepsilon_q=1\)，于是 \(R=m^{p-1},v=-m,\ H_-=\pm\kappa m\bmod q\)。又 \(x=1\bmod q\)，故 \(q\nmid K_0\) 时 \([\Delta]_q=[K_0]_q\)。消去 \(H_-^2\) 即得 (12) 末式。

**在原坐标上排除具体的下降。** 以下逐个遍历 \(C\) 的单位因子（每颗素取零或完整重数）。表列出 (11) 的全部解，证据只用模 \(p^2\) 幂。

| \(p\) | \(C\) 的素幂分解 | 合格的 \(K\) |
| --- | --- | --- |
| 37 | \(2\cdot3\cdot73\) | \(1\) |
| 1093 | \(2\cdot5\cdot7\cdot13\cdot19\cdot23\) | \(1,2\) |
| 3511 | \(3^2\cdot5\cdot7\cdot13\cdot17\cdot59\) | \(1\) |
| \(10000000000001293\) | \(2\cdot5\cdot31\cdot47\cdot229\cdot2497604797\cdot4000000000000517\) | \(1\) |

因此在这四个指数，若 \(C\) 有任何奇素因子不整除原 \(c\)，则 (9) 不成立。对最后一行，\(2^{p-1}\ne1\bmod p^2\) 还给 \(c\) 偶；(9a) 要求 \(C^{(p-1)/2}\mid c\)。此例 \(q=4p+1=40000000000005173\) 是强制素，且 \(K_0\bmod q=13418306352114257,\ K_0^4\bmod q=2039352450700729\ne1\)。由 (12)，若 (9) 成立，则原 \(V\) 须含一颗在这个 \(q\) 非 \(p\) 次剩余的非倍重数素。于是“中央下降成功且原 \(V\) 也成幂”在此指数已被实际排除。这些结论没有使用该指数的类数或费马大定理。

**多颗强制素上的线性独立。** 对 \(p=1093,3511\)，令 \(\Sigma\) 包含所有不超过 \(101\) 的素数及 \(\operatorname{den}(B_{p-1})\) 的全部素因子。后者由 von Staudt–Clausen 定理确定，故 \(|\Sigma|\) 分别为 \(29,30\)。若 (9) 成立，则 \(V\) 在 \(\Sigma\) 以外有一颗非 \(p\) 倍重数素。若 \(c\) 奇，原 \(abcV\) 在 \(\Sigma\) 以外至少有六颗不同的素，每颗在下面列出的原因子之一具有非 \(p\) 倍重数。[Bernoulli 分母的互补支撑，§§8–11](SECOND_CASE_THE_LARGE_EXTERNAL_PART_OF_THE_TRUE_BINARY_FORM.md)

验证时以 \(\Sigma\) 各素及 \(K_0\) 为列，以 \(q=kp+1\) 的下列 \(k\) 为行。每行取本原根 \(u_q\)，矩阵元为 \(\log_{u_q^k}(z^k)\in\mathbf F_p\)。每颗 \(q\) 均为素，\(q\nmid K_0,\ p\nmid k\)，且前述非相邻条件可遍历 \(k\) 个元素验证。两方阵的秩分别为 \(30,31\)。

* \(1093\) 用 \(4,16,40,70,82,106,124,154,166,190,262,280,304,334,346,352,400,406,424,460,490,502,562,586,592,634,640,670,736,754\)。
* \(3511\) 用 \(10,22,46,70,76,106,136,160,172,190,226,262,268,316,340,358,382,448,538,550,592,622,682,736,748,778,850,856,862,868,952\)。

记各行组成的剩余读数映射为 \(\lambda\)，取值于这些局部群的直积。因 \(C\) 的每个素因子在 \(\Sigma\) 内，(12) 及满秩给 \(\lambda(V)\notin\langle\lambda(\Sigma)\rangle\)，即得第一项。现设 \(c\) 奇。此时 \(1093\) 的 \(K=2\)，\(3511\) 的 \(K=1\)。在每行 \(\lambda_q(2)\ne0\)，否则 \(1,-2\) 是和为 \(-1\) 的两个非零 \(p\) 次幂。故 (12) 使 \(m,v,R,D\) 在每行均有非零读数。令 \(U_b=-b/m,\ U_a=-a/v\)，两者在 \(q\) 也都等于 \(m^{p-1}\bmod q\)，有非零读数。取 \(m,v\) 中的奇数 \(m_o\)。五件 \(|m_o|,U_b,U_a,R,D\) 两两互素，且各有一颗非倍重数素在 \(\Sigma\) 以外。对 \(U_b,U_a,R\) 的素，原侧圆分余因子的阶条件与四端点引理给 \(r\equiv1\bmod p^2\)；对 \(D\) 的素，成功下降亦给同一条件。它们均大于 \(\max\Sigma\)。对 \(m_o\)，其素整除侧坐标；直接计算 \(\Sigma\setminus\{2,p\}\) 的每颗素 \(r\) 均有 \(r^{p-1}\ne1\bmod p^2\)，故均不整除 \(m_o\)，且 \(p\nmid m_o\)。[两侧圆分余因子及中央因子的素支撑，§4](SECOND_CASE_EACH_CENTRAL_DIRECTION_AND_EXTERNAL_PRIMES_IN_A_SINGLE_NORM.md)

在有理幂类群模去 \(\Sigma\) 各素张成的空间后，这五件的类线性独立，由五份不交支撑分别取赋值即可。但它们的全部局部读数都属于 \(\langle\lambda(\Sigma)\rangle\)，而 \(V\) 的读数在该空间以外。故加入 \(V\) 后，所得商空间内的六件整数的秩为六。将它们的素数重数矩阵取模 \(p\)，至少需要六颗 \(\Sigma\) 以外的素才有这个秩。此结论也给原点的一种可检验排除：若这六件的表外非倍重数素合计至多五颗，则两项 (9) 不可能同时成幂。[首单位、素数证书及满秩矩阵复算](verify_second_case_central_root_height_from_marked_high_primes.py)

还可计入另一件侧根。设 \(m_e\) 是 \(m,v\) 中的偶数，\(e_2=v_2(m_e)\)。与 \(m_o\) 的论证相同，\(\Sigma\) 中只有 \(2\) 可能整除 \(m_e\)。若 \(|m_e|\) 在表外的全部赋值都是 \(p\) 的倍数，则 \(\lambda(m_e)=e_2\lambda(2)\)。由 (12) 和每行 \(\lambda_q(2)\ne0\)，在 \(p=1093\) 必有 \(e_2\equiv546\bmod1093\)，在 \(p=3511\) 必有 \(e_2\equiv3510\bmod3511\)。只要不满足对应同余，\(|m_e|\) 与前述五件互素；它也增加一个独立的表外类，其读数仍在 \(\langle\lambda(\Sigma)\rangle\)。连同 \(V\)，至少需要**七颗**表外素。在这两个指数，若起点的中央坐标为奇数，§7 的第三位读数与第二步的重数传播结合，已排除两次连续下降。[两次下降的固定整数检验](SECOND_CASE_TWO_CENTRAL_DESCENTS_AND_THE_HEIGHT_FREE_WILD_UNIT.md#1-第二次下降排除第一步的非零第三位)

**在全部原高因子素上的公式。** 当 (9) 成立时，(12) 也适用于每一颗奇素 \(q\mid AB\)，而无需非相邻条件。确实 \(q\mid c_1\)，故新侧根再次给 \([Y]=0\)。在 \(A\) 处 (9a) 的证明已将首项以外的各项严格推到更深；在 \(B\) 处由 (3)，写 \(t=c/a\)，两种情形统一有
\[
     x=\rho\{1+(C/p^2)t^2(1+q\mathbf Z_q)\},
     \qquad [X^p-Y^p]=[C/p]+2[t].
\]
这里 \(\rho\) 是 \(\rho_q\) 的当地 \(p\) 次单位根提升；对第二式将第一式升 \(p\) 次，利用 \(q\ne p,\ \rho^p=1\)。在 \(A\) 有 \(\rho=1\)，在 \(B\) 有 \(q\equiv1\bmod p^2\)，故均有 \([\rho]=0\)。这就给 (14) 和 \([m]=[v]=-[R]\)，而 \(x^p\equiv1\bmod q\) 再给 (12) 的末式。

对于每一颗 \(q\mid D\)，令 \(\varepsilon=-v/m\bmod q\)，有
\[
 \begin{aligned}
    2[R]&=3[p]+2[\kappa/2]+[J_C]+2[1-\varepsilon],\\
    [V]&=3[p]+[J_C]+2[(1-\varepsilon)/(1+\varepsilon)] .             \tag{15}
 \end{aligned}
\]
方括号中的单位按在 \(\mathbf F_q^\times\) 中的约化取类。此时 \(q\equiv1\bmod p^2\)，所以 \([\varepsilon]=[\rho]=0,\ [R]=-[m]\)。因为 \(q\mid Y,\ q\nmid X\)，由 \(p(X-Y)\) 为幂得到 \([pX]=0\)。精确式 \(X=-pY(m+v)/(2n)\)、\(|Y|=\kappa D,\ |n|=p^h ABD\) 在该处给
\[
 0=(2-h)[p]+[\kappa/2]-[A]-[B]+[m]+[1-\varepsilon].
\]
代入 \(2h\equiv1\bmod p,\ 2[A]=-[J_C],\ [B]=0\) 即得首式。补范数在分母端满足 \(\Delta\equiv-(2/\kappa)^pX^{p^2}\bmod q\)，故是当地幂。又 \(H_-=\pm(\kappa/2)m(1+\varepsilon)\bmod q\) 为单位，因为 \(\varepsilon\) 的阶为奇素 \(p\)。在 \(\Delta=H_-^2V\) 中消去 \(H_-\) 即得次式。这把成功下降所需的 \(V\) 读数逐颗落实到全部 \(A,B,D\) 上。

## 7. 从原 \(X-Y\) 的整数部分检测整组坐标之外的素【本稿推导】

置 \(e=p-1\)。这一节继续假设 \(p\ge7\)。对任何原点，(9a) 及 \(B,D\) 的赋值表明
\[
 E_*=\frac{|X-Y|}{p^{2h-2}A^2J_C}\in\mathbf Z_{>0},\quad
 (E_*,pnP)=1,\qquad
 E_*^e\equiv K^e\kappa^e B^{2e}D^{3e}\pmod{p^3}.                    \tag{16}
\]
这里无需假设 (9)。证明中的野展开允许把 (13) 的相对余项写成 \(O(p^3)\)：奇 \(j\ge5\) 的赋值下界 \((j-1)(h-1)-v_p(j!)\) 至少为 \(2h+1\)，而替换 \(z,U\) 的误差也至少为 \(2h+1\)。这可由 \(v_p(j!)\le(j-1)/6,\ h\ge3\) 直接比较。用 \(|c|/p^h=ABDR,\ |Y|=\kappa D\)，取 \(e\) 次方后模 \(p^3\) 得 \(E_*^e\equiv K^e\kappa^e B^{2e}D^{3e}R^{2e}/a^{2e}\)。原中央第三位互反给 \(R\equiv1\bmod p^3,\ a^e\equiv1\bmod p^4\)，即为 (16)。[原中央第三位，式 (8)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md#4-第二情形的非高余因子比较)

此外 \((E_*,\operatorname{den}B_{p-1})=1\)。二处分两种奇偶：\(c\) 偶则 \(2\mid n\)，\(c\) 奇则 \(Y\) 偶而 \(X-Y\) 奇。其余分母素 \(\ell\ne p\) 有 \(\ell-1\mid p-1,\ \ell<p\)。若 \(\ell\mid c\)，必有 \(\ell\mid n\)；若 \(\ell\nmid c\)，原三根在该处按 \(p\) 次幂为恒等约化，得 \(x=1/2\bmod\ell\)，故不整除 \(X-Y\)。因此下面两种外部素见证还都避开整件 Bernoulli 分母。[小素处 \(x\) 的两种约化](SECOND_CASE_THE_LARGE_EXTERNAL_PART_OF_THE_TRUE_BINARY_FORM.md#8-补范数与原坐标的互补素支撑本稿推导)

若 (16) 右边在模 \(p^2\) 非一，则存在一颗实际素 \(r\mid X-Y\)，使
\[
 r\nmid pabcP,\qquad v_p(r^e-1)=1,\qquad p\nmid v_r(X-Y).
\]
事实上若每一颗 \(v_p(r^e-1)=1\) 的 \(r\mid E_*\) 都以 \(p\) 倍重数出现，(16) 左边模 \(p^2\) 就为一。由 (16) 已删掉 \(n\)；而 \(R\) 的素均为 \(1\bmod p^2\)，每颗侧坐标素由四端点引理亦满足 \(r^e\equiv1\bmod p^2\)。特别在原来的剩余分支 \(B^2D\equiv1\bmod p^2\) 中，若 \((K\kappa D^2)^e\not\equiv1\bmod p^2\)，同一个结论仍然成立。这给出在 \(P=B^2W\) 之外、又在全部 \(abc\) 之外的原坐标幂差见证。

**成功下降要求的下一位。** 此时 \(E_*=E^p\)，因为 \(p(X-Y)\) 为整数幂且与其余已提取因子的支撑不交。将第三位互反直接应用于新点的侧坐标 \(Y\)，得
\[
     (\kappa D)^e\equiv1\bmod p^4,\qquad
     E^{pe}\equiv K^e\kappa^{-2e}\bmod p^3 .                        \tag{17}
\]
第二式在 (16) 中代入第一式，并用 \(B\) 是整数 \(p\) 次幂、其各素均为 \(1\bmod p^2\)，故 \(B\equiv1\bmod p^3\)。若 \(K^e\kappa^{-2e}\not\equiv1\bmod p^3\)，则 \(v_p(E^e-1)=1\)。逐素展开与上段同理，必有
\[
           r\mid X-Y,\qquad r\nmid pabcP,\qquad
           v_p(r^e-1)=v_p(v_r(X-Y))=1.                              \tag{18}
\]
这里 \(r\mid E\)，故 \(v_r(X-Y)=p v_r(E)\)。

对于奇 \(c\)，置 \(\omega=2^e\)，则 \(\omega\equiv1\bmod p^2\)。由 \(D\equiv1\bmod p^2\) 在 (17) 首式中作一次二项展开，即得 \(D\equiv1+(1+p)(\omega-1)\bmod p^4\)。若 \(v_p(\omega-1)=2\)，则 \(v_p(D-1)=2,\ v_p(D-\omega)=3\)。在 \(D\) 的实际素中至少有一颗 \(q\) 满足 \(v_p(q-1)=2,\ p\nmid v_q(D)\)。如果原补范数还满足 \(\Delta=Z^p\)，则补范数的分拆式 \(D/D_0^p\equiv\omega\bmod p^4\) 可用，因为 \(p\ge7,\ h\ge3\)。所有 \(D\) 素在成功下降时均为 \(1\bmod p^2\)，故 \(D_0=1\bmod p^2\)。展开得 \(D_0\equiv\omega,\ D_1=D/D_0\equiv1\bmod p^3\)，所需的 \(q\) 可以指定在标记 \(-Z/S=1\bmod q\) 的 \(D_0\) 中。[补范数的两组原素与单位同余，式 (9)](SECOND_CASE_THE_POSITIVE_COMPLEMENTARY_NORM_AND_THE_TWO_DENOMINATOR_MARKS.md#3-原分母模-p2-读数为零时仍有的排除本稿推导)

具体地，\(p=1093,3511\) 的奇中央坐标由 §6 分别给 \(K=2,1\)，故 (17) 强制
\[
  (E^e-1)/p\equiv606\bmod1093,\qquad
  (E^e-1)/p\equiv3409\bmod3511
\]
（各式使用自己的 \(e=p-1\)）。在这两个指数，(18) 都给出一颗表述中指定的原幂差素。另有一颗与它不同的素 \(s\mid P\) 满足 \(v_p(v_s(P))=1\)：\(P\) 是 \(p\) 次幂，但若还是 \(p^2\) 次幂，对 \(P=\Phi_p(X,Y)/p\) 使用四端点引理的 \(d=1,s=2\) 形式，因 \(2\mid Y\) 而得 \(2^e\equiv1\bmod p^3\)，与实算矛盾。故这次下降中 \(p(X-Y)\) 和 \(P\) 两件互素的整数，都各有一个非野素在原重数上恰含一份 \(p\)。精确的 \(D\bmod p^4\) 分别为 \(862377689684,127461765475467\)。[四端点引理，式 (2)](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md#1-高圆分层的四个端点)

对任意原点，还可在一个有理单位中同时消去两组未知因子 \(B,D\)，准确求得其与一之差的野深。若式 (17) 右边的第三位非零，则原点至多成功下降一次。[无条件消元与两步下降的排除](SECOND_CASE_TWO_CENTRAL_DESCENTS_AND_THE_HEIGHT_FREE_WILD_UNIT.md)
