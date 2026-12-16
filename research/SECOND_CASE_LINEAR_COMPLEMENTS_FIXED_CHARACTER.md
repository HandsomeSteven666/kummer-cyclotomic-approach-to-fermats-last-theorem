# 两个线性余因子的固定 Artin 字符

同一组 Barlow 整数给出的 \(m+\xi_2v\) 与 \(m-\xi_2v\) 可以用一个与候选解无关的 \(\mathbb Z_p\) 值字符比较。线性项按一个精确 Teichmüller 倍数相消，二次项由复共轭消去。剩余三次项的赋值可以直接算出。另给出非尖点的局部纤维，检验逐素开根能约束到哪一层。

## 1. 固定字符及局部校准

设 \(p\ge5\)，取第二情形的假想本原非零整数解 \(a^p+b^p+c^p=0\)，记 \(h=v_p(c)\ge3,\ e=p-1,\ s_0=a+b\)。有 \(v_p(s_0)=ph-1\) 及
\[
 m^p=a+c,\qquad v^p=b+c,\qquad n^p=p(a+b),\qquad -c=nR .
\]
令 \(K=\mathbb Q(\zeta_p)\)、\(\zeta=\zeta_p\)、\(\lambda=1-\zeta\)，\(L_j=\mathbb Q(\xi_j)\)，其中 \(\xi_1=\zeta,\ \xi_{j+1}^p=\xi_j\)。约定 \(v_\lambda(\lambda)=1,\ v_p(p)=1\)。前稿的两个主元为
\[
 P_+=\frac{m^p+\zeta v^p}{1-\zeta},\qquad
 P_-=\frac{m^p-\zeta v^p}{1+\zeta},\qquad
 (P_+)=I_c J_W,\qquad (P_-)=J_- .
\]
这里 \((\beta_1)=I_c^p\)，\(\beta_1=(a+\zeta b)/\lambda\)。两个余因子的素均为绝对一次，在上层由 \(m/v\equiv-\xi_2\) 或 \(m/v\equiv\xi_2\) 唯一选支并保留原赋值。[实际线性理想及有理字符](SECOND_CASE_LINEAR_BARLOW_COMPLEMENT_AND_TAME_CANCELLATION.md#3-线性余因子保留两个位)

沿用固定圆分范数列 \(A_j=\prod_{\delta\in\Delta_j}\delta(1-\xi_j)\)，其中 \(\Delta_j\) 是阶 \(e\) 的 Teichmüller 子群。\(A_1=p,\ N_{L_{j+1}/L_j}A_{j+1}=A_j\)。群环 \(\Theta_j=\sum_{i=0}^{p^{j-1}-1}(1+p)^{-i}\tau^i\bmod p^j\)，其中 \(\tau(\xi_j)=\xi_j^{1+p}\)，给 \(A_j^{\Theta_j}\) 的 \(p^j\) 次 Kummer 字符。因为 \(\tau\Theta_j\equiv(1+p)\Theta_j\)，这个相对字符在 \(K\) 的圆分商下不变，且相对扩张在 \(K\) 上阿贝尔。实性使复共轭在相对群上取逆，在圆分商上平凡，因此有唯一反共轭延拓。范数相容给 \(K\) 上的 \(\mathbb Z_p\) 值字符 \(F_P\)，在 \(p\) 外不分歧、模 \(p\) 为 \(p\) 的 Kummer 字符。它在 \(\Delta=\operatorname{Gal}(K/\mathbb Q)\) 下为权重一，使用算术 Frobenius。[圆分范数塔构造](SECOND_CASE_CIRCULAR_ARTIN_EXACT.md#1-任意层的范数相容开根)

写 \(\omega(t)\) 为 Teichmüller 字符，\(e_1=e^{-1}\sum_t\omega(t)^{-1}\sigma_t\) 作用在 \(K_\lambda\) 的加法群上，\(\nu=e_1\zeta\)。由 \(\nu\equiv-\lambda\bmod\lambda^2\)，权重一的非零元素赋值必为 \(1\bmod e\)，故 \(e_1(\lambda^2O_{K_\lambda})=\mathbb Z_p p\nu\)。对足够深的单位 \(B\)，
\[
 F_P(\operatorname{rec}_\lambda B)=
        \gamma\frac{e_1\log B}{p\nu},\qquad
   \gamma=F_P(\operatorname{rec}_\lambda\exp(p\nu))\equiv e\bmod p .
 \tag{1}
\]
校准的符号可由 \(\exp(p\nu)\equiv1+\lambda^p\bmod\lambda^{p+1}\) 取得。以 \((1+\lambda x)^p\) 的约化方程 \(x^p-x=1\) 读取不分歧 Kummer 根，算术 Frobenius 使 \(x\) 加一，因而在 \(\zeta\) 坐标上取 \(-1\)。和赋值为 \(e\) 的 \(p\) 配对再换位，得 \(\gamma\equiv e\)。

对 \(\beta_1\) 用整体互反。它除以 \(a\) 后深至 \((ph-1)e-1\)，权重一投影升至至少 \((ph-1)e+1\)，有理 \(a\) 的局部值为零。用 (1) 并在 \(\mathbb Z_p\) 中除去理想关系的 \(p\)，得到
\[
                       F_P(I_c)\in p^{ph-3}\mathbb Z_p .
 \tag{2}
\]
式 (1)–(2) 只需 \(F_P\) 的固定局部直线。没有调用原线性根支持上的有理范数提升。[已有局部校准及算术 Frobenius](SECOND_CASE_DEPTH_FOUR_LIFT_AND_LOSS.md#3-第三阶-artin-值的精度)

## 2. 线性项消去及首个三次项

定义 \(\rho=2\omega(2)-1,\ x=c/a,\ u_+=(1+\zeta)/(1-\zeta),\ u_-=(1-\zeta)/(1+\zeta)\)。有精确式
\[
 P_+/a=1+xu_++\frac{\zeta s_0}{a\lambda},\qquad
 P_-/a=1+xu_- -\frac{\zeta s_0}{a(1+\zeta)}.
 \tag{3}
\]
两种单位处于对数收敛域。\(s_0\) 项的绝对 \(\lambda\) 深度至少 \((ph-1)e-1\)，大于以下计算所需的 \(3he+1\)。由于
\[
                 u_-=(2\sigma_2-1)u_+,\qquad
                 \bar u_\pm=-u_\pm ,
 \tag{4}
\]
有 \(e_1 u_-=\rho e_1u_+\)，而偶次幂通过权重一投影均消失。因此 \(\log(P_-/a)-\rho\log(P_+/a)\) 的权重一值在线性与二次项为零，三次项为 \(x^3e_1(u_-^3-\rho u_+^3)/3\)。

先算各自的线性首项。因
\[
 \frac{1+\zeta^t}{1-\zeta^t}
       =\frac2{t\lambda}-\frac1t+
                     \frac{t^2-1}{6t}\lambda+O(\lambda^2),
\]
乘以 \(\omega(t)^{-1}\) 求和时，前两项由 \(\sum_t t^{-2}=0\bmod p\) 消失到 \(\lambda^2\) 的精度，第三项为 \(\lambda/6\)。又 \(u_-\equiv\lambda/2\bmod\lambda^2\)，从而 \(e_1u_+/\nu\equiv-1/6,\ e_1u_-/\nu\equiv-1/2\bmod p\)。用 (1)–(3) 及整体互反，
\[
      F_P(J_W)\equiv\frac{\gamma}{6p}\,x,\qquad
      F_P(J_-)\equiv\frac{\gamma}{2p}\,x
                                             \pmod{p^h}.
 \tag{5}
\]
两项的赋值同为 \(h-1\)。

对 \(p\ge7\)，令 \(z=-\lambda-\lambda^2/2-\lambda^3/3-\lambda^4/4-\lambda^5/5\) 为形式对数的截断。这里 \(z\) 只作有限级数代换。用 \(\sigma_t z\equiv t z\bmod\lambda^6\) 和
\[
 u_+=-2/z-z/6+z^3/360+O(\lambda^4)
\]
得到 \(u_+^3=-8z^{-3}-2z^{-1}-(2/15)z+O(\lambda^2)\)。投影中 \(z^{-3},z^{-1}\) 的系数是 \(p\) 倍数，乘回这些极点后在 \(\lambda^2\) 以上，因为 \(e\ge6\)。\(e_1u_-^3\) 的深度也超出 \(\lambda\)。故
\[
                e_1(u_-^3-\rho u_+^3)/\nu\equiv 2/5\bmod p .
\]
对 \(n\ge4\)，对数第 \(n\) 项的 \(\lambda\) 深度下界是 \(n(he-1)-e v_p(n)>3he+1\)。权重一格中超过 \(3he+1\) 的下一深度至少为 \((3h+1)e+1\)。除以 \(p\nu\) 后这些项在模 \(p^{3h}\) 消失。由 (2)–(4) 得精确非零式
\[
     \boxed{\quad F_P(J_-)-\rho F_P(J_W)
              \equiv-\frac{2\gamma}{15p}\,x^3\pmod{p^{3h}},
                          \quad p\ge7.\quad}
 \tag{6}
\]
其赋值恰为 \(3h-1\)。\(p=5\) 时，\(u_+^3\) 的首项 \(8\lambda^{-3}\) 已属于权重一的首层。因为 \(\nu/p\equiv\lambda^{-3}\bmod\lambda^{-2}\)，有 \(e_1(u_-^3-\rho u_+^3)\equiv-24\nu/p\) 至下一权重一层。此时同一推导给
\[
           F_P(J_-)-\rho F_P(J_W)
                 \equiv 8\gamma x^3/p^2\pmod{p^{3h-1}} ,
                 \qquad p=5.
 \tag{7}
\]
首项赋值 \(3h-2\)。这个变化来自 \(-3\equiv1\bmod p-1\) 时极点进入目标投影。

在 \(h=4\) 时，(5) 从 \(p^3\) 层开始非零，\(p\ge7\) 的 (6) 在 \(p^{11}\) 首次非零。为与前稿二阶有理乘积字符对齐，由 (5) 及 \(\gamma\equiv e\) 得
\[
 \Phi_{Z_0,2}(J_W)\equiv
            -3F_P(J_W)/p^2\equiv-F_P(J_-)/p^2\pmod{p^2}.
 \tag{8}
\]
这里 \(Z_0=(mv)^{e/2}\)。在 \(J_-\) 上 \(\Phi_{Z_0,2}\) 的值为零。式 (8) 是整体深度读值的等式，联系这些字符的局部范数关系尚未取得。

## 3. 倍增后的真实整因子

线性比较有一个精确的倍增形式。取 \(A=(-m)^p,\ B=\zeta v^p,\ r=(-v/m)^p\)，则 \(v_p(r-1)=h\)。对整数 \(d\ge1,\ p\nmid d\)，置
\[
       V_d=\frac{A^d-B^d}{1-\zeta^d},\qquad
       L(d)=e_1\log\left(\frac{1-r^d\zeta}{1-\zeta}\right).
\]
在 \(p\) 处 \(V_d/A^d=\sigma_d((1-r^d\zeta)/(1-\zeta))\)。所以 \(F_P((V_d))=-\gamma\omega(d)L(d)/(p\nu)\) 精确成立。在 \(d=1\) 是 \((P_+)\)，而 \(V_2/V_1=(A+B)/(1+\zeta)=-P_-\)。这个乘积分解给出了 (4) 的对数版本。若 \(t=(1-r)/(1+r)\)，则折回到正号函数的参数为 \(2t/(1+t^2)\)，并且
\[
 e_1\log(1+t u_-)=
 \omega(2)e_1\log\left(1+\frac{2t}{1+t^2}u_+\right)
                          -e_1\log(1+t u_+).
 \tag{9}
\]
这由 \((1-r^2\zeta^2)=(1-r\zeta)(1+r\zeta)\) 给出，所有有理因子都被 \(e_1\) 消去。

对 \(k\ge1\)，取整理想
\[
              \mathfrak D_k=(A^{2^{k-1}}+B^{2^{k-1}}).
\]
它等于 \((V_{2^k}/V_{2^{k-1}})\)，因为两者相差一个圆分单位，且 \(\mathfrak D_1=J_-\)。在 \(p\) 上它是单位。在 \(mv\) 的素上其中一项是单位，另一项有正赋值。在任一 \(\mathfrak q\mid\mathfrak D_k\) 的剩余域，令 \(U=-m/v\)，则 \(U^p/\zeta\) 恰有阶 \(2^k\)。确实它的 \(2^{k-1}\) 次幂是 \(-1\)，且特征二无法出现。若在特征二出现，则 \(U\) 的有理剩余为一，同时 \(\zeta^{2^{k-1}}=1\)，矛盾。再由 \(U^{p2^k}=\zeta^{2^k}\) 知 \(\zeta\) 在有理剩余域中，且 \(U\) 恰有阶 \(p^2 2^k\)。因此底素 \(\ell\equiv1\bmod p^2 2^k\)，\(\zeta\) 由 \(U^p\) 的 \(p\) 部分唯一确定。取 \(\xi_2\equiv U\) 的 \(p\) 部分，则 \((-m)^{2^{k-1}}+\xi_2^{2^{k-1}}v^{2^{k-1}}\) 恰在这一上方分支消失。由其范数为 \(\mathfrak D_k\) 的生成元，原重数全部留在此分支。各 \(\mathfrak D_k\) 按有理素支撑两两互素。

由 (1) 和 \(e_1u_+/\nu\equiv-1/6\bmod p\)，\(L(d)/\nu\equiv d(r-1)/12\bmod p^{h+1}\)。因此
\[
       F_P(\mathfrak D_k)\equiv
          -\frac{\gamma}{4p}\,4^{k-1}(r-1)\pmod{p^h},
 \tag{10}
\]
每个 \(k\) 的值均恰有深度 \(h-1\)。相比之下，对 \(D=m^\alpha v^\beta\) 的二阶有理字符，计算 \(V_d\) 在 \(mv\) 上的驯项得到 \(\Phi_{D,2}((V_d))=-dp\,\Phi_{D,2}(I_c)\)。理由和前稿两条线性式相同，\(\bar\lambda_d=-\zeta^{-d}\lambda_d\) 使完整共轭轨道上 \(\lambda_d\) 的和等于 \(\zeta^d\) 的一半，\(p\) 处的 \(V_d/A^d-1\) 又深至 \(\lambda^{he-1}\)。取相邻倍增的差，
\[
         \Phi_{D,2}(\mathfrak D_k)=
              -2^{k-1}p\,\Phi_{D,2}(I_c)\pmod{p^2}.
 \tag{11}
\]
在 \(h=4\) 时这些值全为零。式 (10)–(11) 给出由同一组整数产生的一族互素支撑，分别确定了两种字符的值。即使底素全部满足 \(\ell\equiv1\bmod p^2 2^k\)，仍需额外的整体关系才能连接两种字符。[前稿的驯互反](SECOND_CASE_LINEAR_BARLOW_COMPLEMENT_AND_TAME_CANCELLATION.md#4-同一字符在另一条线性式上消失)

## 4. 非尖点纤维上的精确局部边界

可以检验在单颗原素上只用线性分支和三条 Barlow 方程会得到什么。取 \(k\ge2\)，令 \(s_+=-\zeta,\ s_-=\zeta\)。对任一符号取 \(z_0\) 为固定多项式
\[
                Q_s(Z)=(s-Z)^p+(1-Z)^p+Z^p
 \tag{12}
\]
的一个根，且 \(s=s_\pm\)。在正号线性主元 \(m+\xi_2v\) 的纤维 \(s=-\zeta\) 上，取 \(z_0\ne0\)。在 \(p\) 处满足 \(\lambda^{-p}Q_s(\lambda W)\) 的约化为 \(2W-W^p\)。因而 \(z_0/\lambda\) 的约化满足 \(W^{p-1}=2\)，各根简单，且 \(W\notin\mathbb F_p\)。选其中任一根，由 Hensel 引理得到生成 \(z_0\) 的局部域 \(K_\lambda(z_0)/K_\lambda\) 不分歧。特别地，\(z_0\) 避开 \(0,1,s,(1+s)/2\) 且 \(t_0=1+s-2z_0\) 的 \(\lambda\) 赋值为一。

在另一线性主元的纤维 \(s=\zeta\)，所有根为整，在 \(p\) 处约化为 \(2\)，因为 (12) 的多项式约化为 \(2-Z^p\)。导数 \(Q_s'(z_0)/p\) 在该处剩余域的值为 \(-1\)，所以特征零的根也全简单。端点 \(0,1,s,(1+s)/2\) 代入的各值非零。前者为 \(2\)，中间两者模 \(\lambda\) 为一，最后一个为 \(((1+s)/2)^p\)。因此同样可以取 \(z_0\) 使 \(a,b,c,a+b\) 对应的残基非零。

令 \(E_\pm=L_k(z_0,\eta_0)\)，其中 \(\eta_0^p=p t_0\)。对任意 \(j\ge1\)，记 \(F_P\bmod p^j\) 的固定循环层为 \(M_j\)。因 \(F_P\bmod p\) 非零，\([M_j:K]=p^j\)。\(M_j\cap L_k=K\)，因为前者在复共轭下取逆、后者不变。对正号纤维，交域 \(M_j\cap E_+\) 仍为 \(K\)。确实，若有非平凡交域，则 \(K(p^{1/p})\subseteq E_+\)。在 \(p\) 上，设 \(K_0=K_\lambda(z_0)\)，前面已证它在 \(K_\lambda\) 上不分歧。\(K_0L_k/K_0\) 的唯一 \(p\) 次子域由 \(\zeta^{1/p}\) 生成；\(p\) 在 \(K_0\) 的赋值为 \(e\)，故 \(p^{1/p}\) 尚不在其中。若在 \(K_0L_k(\eta_0)\) 中出现 \(p^{1/p}\)，必有 \([p t_0]=[p^r]\) 于 \(K_0L_k^\times/K_0L_k^{\times p}\)，其中 \(r\ne0\bmod p\)。这会使 \(p t_0/p^r\) 在 \(K_0^\times/K_0^{\times p}\) 的类落到 \([\zeta]\) 的直线上。其 \(\lambda\) 赋值 \(p-r e\) 却非 \(p\) 倍数，矛盾。另一符号至少有 \([E_-:L_k]\le p^2\)，故其交域至多是固定循环塔的前两层。

对 \(E_\pm\) 上的合成扩张用 Chebotarev，可取绝对剩余次数为一的素，避开有限退化集，且有理底素 \(\ell\equiv1\bmod p^k\)。正号纤维可在 \(F_P\bmod p^j\) 上指定任意值。另一符号至少可以指定任意 \(p^2\) 倍数。因此两边对式 (5) 所需的第 \(h-1\) 深度，均允许预先指定非零值。

从这些一次素可取严格的局部整数模型。在 \(\mathbb Q_\ell\) 取 \(\xi_2\) 的指定根，令 \(v=1\)，\(m=\mp\xi_2+\ell^w\)，其中 \(w\ge1\) 任意，与线性主元的符号相配。对 \(Q_{m^p}(z)=0\) 用简单根 \(z_0\bmod\ell\) 提升，取 \(a=m^p-z,b=1-z,c=z\)。\(n\) 由 \(\eta_0\bmod\ell\) 开根，满足 \(n^p=p(a+b)\)。各导数在非例外素上为单位。这样精确保持费马式、三条 Barlow 幂、一个非尖点线性分支及其原赋值 \(w\)。这些是单个完备化上的模型。它们说明固定字符的非零值可出现在满足上述局部条件的单颗素上，式 (6) 与实际整数有关的限制发生在带重数的整体和。[Chebotarev 与 Kummer 对偶](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

## 5. 当前缺口

[复算程序](verify_linear_complements_fixed_character.py)用有理圆分多项式核验 72 组线性与三次投影、32 项倍增对数与 16 个倍增分支，另在三个素指数上取非尖点正号纤维的有限剩余模型并提升到模 \(\ell^2\)。式 (6)–(8) 依赖一个权重一的惯性坐标，式 (10)–(11) 给出倍增整因子上的两个精确读值。一般深度四仍缺由整数方程得出的整体关系，能把 \(\Phi_{Z_0,2}\) 与这个固定值联系到同一支撑上。其余深度和第一情形的全称排除仍未闭合。
