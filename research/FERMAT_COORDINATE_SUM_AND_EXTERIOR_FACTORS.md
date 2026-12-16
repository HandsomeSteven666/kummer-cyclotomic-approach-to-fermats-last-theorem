# 三个坐标和的公共整数、二次型的精确公因子与根理想

续稿把式 (14) 的两类轴因子分别作直线反演，并计算了二次型在第一情形的平方和循环同余。应用项目已引用的 Granville–Monagan 阶六排除后，第一情形的剩余候选均有 \(p\nmid ab+bc+ca\)，因此本稿式 (14) 在此范围的值为 \(k-1\)。[六族直线、独立的循环条件与阶六分支的范围](FERMAT_AXIS_ARTIN_SUMS_AND_CUBIC_PENCIL.md)

设 \(p\ge5\) 为素数，非零本原整数满足 \(a^p+b^p+c^p=0\)。同时变号、重排后坐标为 \(x,y,-H\)，其中 \(0<x\le y<H\)。写 \(D=a+b+c,\ S=ab+bc+ca,\ e=p-1,\ \xi=\zeta_p,\ \pi=1-\xi\)。字母 \(i,j,k\) 指三个不同坐标的下标，坐标写作 \(a_i\)。以下结论均以这个整数解为前提。

## 1. 小于原坐标高度的公共因子

令 \(\delta_i=[p\mid a_i],\ \gamma_i=p^{\delta_i}\)，取带符号的整数 \(n_i\) 和正整数 \(N_i\) 使
\[
 n_i^p=\gamma_i(a_j+a_k),\qquad a_i=-n_iN_i,\qquad A_i=n_i^{p-1}/\gamma_i.
\]
三组根的存在可直接由 \((a_j^p+a_k^p)/(a_j+a_k)\) 在 \(\ell\mid a_j+a_k\) 处的赋值得到。在 \(\ell\ne p\) 处该商是单位，在 \(p\mid a_j+a_k\) 时赋值为一。由此每个 \(n_i\) 吸收其支撑上 \(a_i\) 的全部重数，\(N_i\) 与 \(pn_i\) 互素，跨坐标的因子由本原性互素。\(a_i\) 与 \(n_i\) 异号来自 \(a_j^p+a_k^p\) 与 \(a_j+a_k\) 同号。按循环约定 \(N_i\) 也是根理想 \(I_i\) 的绝对范数。[理想标记及范数](FERMAT_MARKED_RAY_CLASSES_AND_TWO_ORIENTATION_PHASES.md)

由 \(D=n_i(A_i-N_i)\) 及 \(\ell\mid n_i\Rightarrow \ell\mid A_i,\ \ell\nmid N_i\)，每颗 \(\ell\mid n_i\) 满足 \(v_\ell(D)=v_\ell(n_i)\)。若 \(\ell\mid N_i\)，则 \(D\equiv n_iA_i\not\equiv0\bmod\ell\)。故
\[
 d=\frac{D}{n_an_bn_c}\in\mathbf Z_{>0},\qquad (d,abc)=1,\qquad
 A_i-N_i=d n_jn_k.                                                     \tag{1}
\]
这里 \(D>0\)，两个侧根为负。对固定 \(p\) 一致地有 \(d\asymp_p H^{1-3/p}\)。为核对极不平衡的坐标，置 \(t=x/H,\ v=y/H=(1-t^p)^{1/p},\ \Gamma=\prod_i\gamma_i\in\{1,p\}\)。所求比值为
\[
 \frac{d}{H^{1-3/p}}=
 \frac{t+v-1}{[\Gamma(1-v)(1-t)(t+v)]^{1/p}}.
\]
在 \(0<t\le2^{-1/p}\) 上连续为正，且 \(1-v\sim t^p/p\) 使它在零处极限为 \((p/\Gamma)^{1/p}>0\)。

## 2. 三个二元型的外部素幂

定义 \(B(u,v)=((u+v)^p-u^p-v^p)/(p u v(u+v))\)，\(B_i=B(a_j,a_k)\)。二项式定理和代入 \(v=-u\) 给出 \(B\in\mathbf Z[u,v]\)。它在三元组 \((u,v,-u-v)\) 的置换下不变，且 \(B(0,v)=B(-v,v)=v^{p-3}\)。任一非零实方向可用置换与同时变号移入 \(u,v\ge0\)，此时分子在内点严格为正。故 \(B\) 正定。每一对坐标中至少一个绝对值 \(\ge2^{-1/p}H\)，得到 \(B_i\asymp_p H^{p-3}\)。

记 \(\Phi_p(X,Y)=\sum_{s=0}^{p-1}X^{p-1-s}Y^s\)。三次轮换给出
\[
 B_i=d E_i,\qquad
 E_i=\frac{\Phi_p(A_i,N_i)}{p^{1-\delta_i}N_jN_k}
 \in\mathbf Z_{>0},\qquad (E_i,pDabc)=1,\qquad
 E_i\asymp_p H^{p-4+3/p}.                                              \tag{2}
\]
事实上 \(p a_ja_k(a_j+a_k)B_i=(a_j+a_k)^p+a_i^p=n_i^p(A_i-N_i)\Phi_p(A_i,N_i)\)，给出有理数等式。若 \(\ell\mid N_jN_k\)，由 (1) 知 \(\ell\nmid d\)，且 \(B_i\) 在一个变量为零时是单位，从而分母中该素的重数恰被消去。由费马式模 \(p\) 有 \(p\mid D\)。当 \(\delta_i=0\) 时 \(A_i,N_i\) 是模 \(p\) 相等的单位，提升赋值给 \(v_p(\Phi_p)=1\)。当 \(\delta_i=1\) 时 \(p\mid A_i,\ p\nmid N_i\)。对于 \(\ell\mid n_iN_i\)，两变量恰有一个为零；对于 \(\ell\mid d n_jn_k,\ \ell\ne p\)，两变量模 \(\ell\) 相等且非零。这两类素也均不整除 \(E_i\)。最后每个 \(\ell\mid E_i\) 都有唯一的值
\[
 r_i=A_i/N_i=-(a_j+a_k)/a_i\bmod \ell
\]
具有乘法阶 \(p\)，故 \(\ell\equiv1\bmod p\)。此等式中的有理数恒等在约化之前亦成立。

**不同坐标的重叠。** 有仅依赖 \(p\) 的显式正整数 \(C_p\)，使所有 \(i\ne j\) 都满足 \(\gcd(E_i,E_j)\mid C_p\)。在 \(K=\mathbf Q(\xi)\) 写 \(\pi_u=1-\xi^u\)，可取
\[
 C_p=\prod_{u=2}^{p-1}\left|N_{K/\mathbf Q}
     (\pi_u^p+\pi_{1-u}^p-\pi_1^p)\right|
 \le (3\cdot2^p)^{(p-1)(p-2)}.                                      \tag{3}
\]
证明时取 \(\ell^w\mid\gcd(E_i,E_j)\)。在 \(\mathbf Z_\ell\) 选定本原根，\(\Phi_p\) 的线性因子两两相异模 \(\ell\)，故 \(D/a_i\equiv\pi_s,\ D/a_j\equiv\pi_t\bmod\ell^w\)。余坐标除以 \(D\) 后等于 \(1-1/\pi_s-1/\pi_t\equiv-\pi_{s+t}/(\pi_s\pi_t)\)。由它是单位知 \(s+t\ne0\bmod p\)。代回费马式得到 \(\pi_s^p+\pi_t^p-\pi_{s+t}^p\equiv0\bmod\ell^w\)，故范数被 \(\ell^w\) 整除。经自同构可令 \(s+t=1\)。

这些范数均非零。每个 \(\pi_u^p\) 是纯虚数，其绝对值除以 \(|\pi_1|^p\) 后属于 \(b_k^p,\ b_k=\sin(k\pi/p)/\sin(\pi/p)\)，\(1\le k\le(p-1)/2\)。最小值是一，相邻 \(b_k\) 的间距至少 \(2\sin(\pi/(2p))\)（对正弦差用半角公式，在最大 \(k\) 处取下界）。故相邻 \(p\) 次幂的间距至少 \(2p\sin(\pi/(2p))>1\)。两个这样的带符号实数相加，同号时绝对值至少二，异号时绝对值或为零或大于一，故不能等于代表 \(\pi_1^p\) 的 \(\pm1\)。各嵌入上的三角不等式给 (3) 的上界。特别地 \(d\mid\gcd_i B_i\mid d C_p\)。

## 3. 二次因子的公共部分可以精确算出

写 \(Q(u,v)=u^2+uv+v^2,\ Q_i=Q(a_j,a_k)\)，并令
\[
 \nu=\begin{cases}1&p\equiv5\bmod6,\\2&p\equiv1\bmod6.\end{cases}
 \qquad V=B/Q^\nu,\qquad V_i=V(a_j,a_k).
\]
取 \(\omega^2+\omega+1=0\)。对 \(f(X)=(1+X)^p-X^p-1\) 有 \(f(\omega)=0\)。当 \(p\equiv5\bmod6\)，有 \(f'(\omega)/p=\omega^2-\omega\)；当 \(p\equiv1\bmod6\)，有 \(f'(\omega)=0,\ f''(\omega)/p=p-1\)。使用 \(\omega(1+\omega)=-1,\ (2\omega+1)^2=-3\)，首一除法和齐次化给 \(V\in\mathbf Z[u,v]\) 以及
\[
 V(\omega,1)=1\quad(\nu=1),\qquad V(\omega,1)=(p-1)/6\quad(\nu=2).
                                                                         \tag{4}
\]
由此若 \(\ell>p\) 且 \(\ell\mid Q_i\)，则 \(\ell\nmid V_i\)。因为 \(a_j,a_k\) 互素，可在 \(\ell\) 处令第二个变量为一并代入一个本原三次根。\(V\) 在非零实方向上严格为正。

令
\[
 g=\gcd(D,S),\quad g_V=d/g^\nu,\qquad U_i=Q_i/g,\quad W_i=V_i/g_V .
\]
这些量全是正整数，并有
\[
 \begin{gathered}
 E_i=U_i^\nu W_i,\quad (U_i,W_i)=1,\quad
 \gcd(Q_i,Q_j)=g,\quad (U_i,U_j)=1\quad(i\ne j),\\
 \ell\mid U_i\ \Longrightarrow\ \ell\equiv1\bmod 3p,\qquad
 U_i\asymp_p H^2/g\gg_p H^{2-(1-3/p)/\nu}.                           \tag{5}
 \end{gathered}
\]
为证，先用 \(Q_i=D(D-a_i)-S\)。在 \(\ell\mid n_an_bn_c\) 处，三坐标约化为 \(0,z,-z\) 的某种排列，故 \(\ell\nmid S\)。于是 \(\gcd(Q_i,d)=\gcd(Q_i,D)=g\)。在 \(\ell\mid d\) 处由 (2) 有 \(v_\ell d=\nu v_\ell Q_i+v_\ell V_i\)，因此 \(g\) 收齐所有这些素在 \(Q_i\) 中的重数，\(g^\nu\mid d\)，且 \(g_V\) 正好收齐这些素在 \(V_i\) 中的重数。其余部分均支撑于 \(E_i\)，各素均大于 \(p\)，所以 (4) 给 \((U_i,W_i)=1\)，三次根及 (2) 给 \(\ell\equiv1\bmod 3p\)。

若一颗 \(\ell\) 整除两个 \(U_i\)，则模 \(\ell\) 三个坐标非零，两个共用一个变量的坐标对的比值都是本原三次根。若三个坐标互异，它们是同一标量乘 \(1,\omega,\omega^2\)，从而 \(\ell\mid D\)，与 (2) 冲突。若有两个坐标相同，费马式给 \(2+\omega^{\pm p}=0\)，其二次范数为三，也与 \(\ell>p\) 冲突。这证明精确公因子式。正定性及 \(g^\nu\le d\) 给最后的高度界。当 \(p\ge11\)，\(m=p-3-2\nu>0\)，亦有 \(W_i\asymp_p H^m/g_V\gg_p H^{m-1+3/p}\)；当 \(p=5,7\) 则 \(V=1\)。

旧[相位稿第 5 节](FERMAT_EISENSTEIN_PHASE_DIRECTIONS_AND_HEIGHT.md)已经证明 (5) 中二次型的精确公因子，并将 \(g,U_i\) 认作零方向的去分歧部分和三条特殊方向。这里的整数证明给出的额外联系是 \(g^\nu\mid d\) 以及同一方向的 \(U_i^\nu W_i=E_i\)。例如在旧稿式 (5) 给出的高度范围内，第二情形有 \(H^{2/p-4/p^2}<g<H^{2/p+4/p^2}\)，故 \(g_V=d/g^\nu\) 的对数高度除以 \(\log H\) 与 \(1-(3+2\nu)/p\) 之差至多 \(4\nu/p^2+O_p(1/\log H)\)。\(g_V\) 收集的是原坐标和在剩余型上的共同重数。

## 4. 保留根理想的取向与第二情形的首个非零位

按循环取 \(I_a^p=(b+\xi c)_{p'},\ I_b^p=(c+\xi a)_{p'},\ I_c^p=(a+\xi b)_{p'}\)，下标表示删去 \(p\) 素。令 \(J_c\) 为 \(A_c-\xi N_c=(D-\pi c)/n_c\) 在 \(E_c\) 各有理素上方的理想部分，并作循环置换。则
\[
 (A_c-\xi N_c)_{p'}=I_a\bar I_b J_c,\qquad N J_c=E_c,\qquad
 \frac{\prod_i J_i}{\prod_i\bar J_i}
 =\left(\frac{P}{\bar P}\right),\quad P=\prod_{i}(D-\pi a_i).
                                                                         \tag{6}
\]
事实上范数为 \(\Phi_p(A_c,N_c)\)。在 \(\ell\mid N_a\) 时，标记由 \(\xi=-b/c\bmod\ell\) 决定，与 \(I_a\) 相同；在 \(\ell\mid N_b\) 时，为 \(\xi=-a/c\bmod\ell\)，与 \(\bar I_b\) 相同。均仅有一颗上方素，(2) 已给出准确重数。三式相乘，原根理想各出现一次正向和一次反向。分歧素共轭不变，两边有理因子也均消去。

设 \(p\mid c,\ h=v_p(c)\ge1,\ X=a+b,\ u=X/c\)，则 \(v_p(X)=ph-1,\ v_p(D)=h,\ v_p(u)=eh-1\)。归一化令
\[
 M=\frac{P}{\pi^2ab\,\xi c}
   =\left(1-\frac{DX}{\pi ab}+\frac{D^2}{\pi^2ab}\right)(1+u/\xi).
\]
在 \(K_\pi\) 中 \(v_\pi(\pi)=1\)，有
\[
 v_\pi(M/\bar M-1)=2eh-1,\qquad
 M/\bar M-1\equiv\frac{D^2(1+\xi)}{\pi ab}\pmod{\pi^{2eh}}.          \tag{7}
\]
因为 \(v_\pi(DX/\pi)=e((p+1)h-1)-1\ge2eh\)，\(v_\pi(u)=e(eh-1)\ge2eh\)。剩下的两项相减时用 \(\bar\pi=-\xi^{-1}\pi\) 及 \((1-\xi^2)/\pi^2=(1+\xi)/\pi\)。分母 \(\bar M\equiv1\bmod\pi\)，所以除法保留所列首项。\(M/\bar M\) 与 \(P/\bar P\) 生成同一理想，因为二者之比为根单位。

这也是式 (6) 左侧在模 \(\pi^n\) 完整射线类群中的精确阶
\[
 p^{\max(0,\lceil(n-2eh+1)/e\rceil)}\quad(n\ge1).                    \tag{8}
\]
为看出整体单位不能消掉深层奇位，令 \(z=M/\bar M\)。若 \(z^r\equiv\varepsilon\bmod\pi^n\) 对某个整体单位成立，则 \(z^{2r}\equiv\varepsilon/\bar\varepsilon\bmod\pi^n\)。右边是根单位，因为它是各共轭绝对值均为一的代数整数单位。在 \(\mathbf Q(\xi)\) 中无非平凡根单位同余一模 \(\pi^2\)。当 \(n>2eh-1\) 时便须 \(z^{2r}\equiv1\bmod\pi^n\)。对深度 \(k=2eh-1>1\) 的单位，取 \(p\) 次幂恰把深度加 \(e\)，取与 \(p\) 互素次幂保持深度，由二项式展开即得。因此 (7) 给出的局部阶也是射线阶。较小的 \(n\) 直接由 (7) 处理。

## 5. 二次因子以外的两行也必须含有有限层不分裂素

继续令 \(p\mid c\)，现取 \(p\ge11\)。\(m=p-3-2\nu>0\)，且 \(p\nmid m\)。\(V(X,1)\) 的所有复根均为单根：\(f=f'=0\) 且 \(X(X+1)\ne0\) 将给 \((1+X)^{p-1}=X^{p-1}=1\)，比较两个复绝对值仅得 \(X=\omega,\omega^2\)，这两点的全部重数已在 (4) 移除。

三项 \(W_i\) 模 \(p^h\) 相等，且其两两之差的 \(p\) 赋值恰为 \(h\)。同样的结论对 \(U_i\) 成立。证明可对 \(F=V,Q\) 一起进行。记其偶次数为 \(k=m,2\)，则 \(F(1,0)=1\)。由置换不变性和偶次齐次性，
\[
 F(1,t)=F(1+t,-t)=(1+t)^k F(1,-t/(1+t)).
\]
比较一次系数即得 \(F(1,t)=1+kt/2+O(t^2)\)。取 \(t=c/a\)，因 \(b=-a+X,\ v_p(X)=ph-1\ge2h\)，三个型值为
\[
 \frac{(F(b,c),\,F(a,c),\,F(a,b))}{a^k}
 \equiv (1-kt/2,\ 1+kt/2,\ 1)\pmod {p^{2h}}.                         \tag{9}
\]
末项也可用 \(F(a,b)=F(a,-X)\) 检查。除去共同的 \(g_V\) 或 \(g\) 都只除以 \(p\) 进单位，因为 \(p\mid c\) 与 \((d,abc)=1\)。三个一次系数模 \(p\) 互异，得到所称的精确赋值。

每组三个整数中至少两个不等于一模 \(p^{h+1}\)。因每颗素因子 \(\ell\) 均为一模 \(p\)，这些行中各有素满足
\[
      v_p(\ell-1)+v_p(v_\ell W_i)\le h
      \quad\text{或相应的}\quad v_p(\ell-1)+v_p(v_\ell U_i)\le h.       \tag{10}
\]
否则按提升赋值乘回所有素幂将得到一模 \(p^{h+1}\)。至少一个坐标同时属于两组这样的行；在该行可取两颗不同的素，一颗处在三次单位根方向，另一颗处在 \(V\) 的根方向，后者由 (4) 保证不在该行的三次单位根方向。

若 \(p^h>C_p\)，两组共可取四颗互不相同的素，(10) 中重数仍为原整数的全重数。具体地，将六整数的每颗素分给赋值最大的一项，并列时任选；在其余项删去这颗素的全部幂。记各项为留下的部分乘以删去的整数。每个被删指数均不超过另一项在该素上的指数，由 (3)、(5) 知各删去的整数均整除 \(C_p\)。各组若有两项留下的部分都是一模 \(p^{h+1}\)，由 (9) 它们删去的整数模 \(p^h\) 相等。两者都严格小于 \(p^h\)，只能相等，将推出两项原数模 \(p^{h+1}\) 相等，和 (9) 矛盾。这给每组两项具有所求的整素幂，六项中留下部分的支撑已经互斥。

## 6. 第一情形的射线阶与两种情形共用的互反等式

设 \(p\nmid abc,\ k=v_p(D)\)。先有 \(k\ge2\)。因为每个 \(D-a_i=n_i^p\) 是 \(p\) 进单位的 \(p\) 次幂，故 \((D-a_i)^p\equiv D-a_i\bmod p^2\)。另一方面 \(p\mid D\)，故左边为 \(-a_i^p\bmod p^2\)。三式相加并用费马式，得 \(2D\equiv0\bmod p^2\)。

记 \(s=v_p(S)\)，若 \(S=0\) 暂作无穷。则
\[
 s=0\quad\text{或}\quad p\equiv1\bmod6,\ k=2s>0.                     \tag{11}
\]
若 \(p\mid S\)，则 \(p\mid g\)，从 \(Q_i\equiv0\bmod p\) 及 \(p\nmid abc\) 知 \(p\equiv1\bmod6\)。式 (4) 在 \(p\) 处的值亦为单位，故 \(p\nmid V_i\)。由 \(p\nmid E_i n_i\) 和 (1)、(2) 得 \(k=v_p(d)=2v_p(Q_i)\)，于是 \(v_p(g)=k/2<k\)。利用 \(g=\gcd(D,S)\) 即得 (11)，也排除 \(S=0\)。

置 \(M_1=P/(-\pi^3abc)\)。将乘积按 \(D/\pi\) 展开得
\[
 M_1=1-\frac{DS}{\pi abc}+\frac{D^3}{\pi^2abc}-\frac{D^3}{\pi^3abc}.
\]
后两项深度至少 \(3ek-3>e(k+s)-1\)。因 \(\pi^{-1}-\bar\pi^{-1}=(1+\xi)/\pi\)，有
\[
 M_1/\bar M_1-1\equiv-\frac{DS(1+\xi)}{\pi abc}
      \pmod{\pi^{e(k+s)}},\qquad v_\pi(M_1/\bar M_1-1)=e(k+s)-1.     \tag{12}
\]
同 (8) 的单位论证，式 (6) 左侧在模 \(\pi^n\) 射线类群的阶为
\(p^{\max(0,\lceil(n-e(k+s)+1)/e\rceil)}\)。这里的二次因子分解正好处理 \(p\mid S\) 时一次系数的额外赋值。

现在给出一个由原整数直接计算的理想字符。对 \(1\le j<p\) 取 \(t_j\in\{1,\ldots,p-1\}\) 为 \(j^{-2}\bmod p\) 的代表，令 \(\eta=\prod_j(1-\xi^j)^{t_j}\)。它在 \(p\) 外是单位，且 \(\sigma_t\eta\equiv\eta^{t^2}\bmod K^{\times p}\)，故 \(K(\eta^{1/p})/K\) 的 Artin 值在共轭下反号（在零群的情形同样成立）。在 \(\ell\mid E_i\) 置 \(r=1-D/a_i\bmod\ell\)，定义 \(L_i(\ell)\in\mathbf F_p\) 为唯一满足
\[
 r^{L_i(\ell)}
 =\left(\prod_{j=1}^{p-1}(1-r^j)^{t_j}\right)^{(\ell-1)/p}
 \pmod\ell .
\]
则两个情形都满足
\[
                  \sum_i\sum_{\ell\mid E_i}v_\ell(E_i)L_i(\ell)=0
                           \quad\text{于 }\mathbf F_p.                 \tag{13}
\]
证明取算术 Frobenius。各 \(J_i\) 的标记就是 \(r\)，因而有限域幂剩余公式给上面的离散对数。在 \(p\) 之外，扩张由单位的 \(p\) 次根生成而不分歧。在 \(p\) 处，(7)、(12) 给的归一化生成元 \(z\) 满足 \(v_\pi(z-1)\ge2e-1>p\)。由局部对数和指数，\(\exp(\log(z)/p)\in K_\pi\)，故 \(z\) 是局部 \(p\) 次幂。主元整体互反律于是给 \((z)=(\prod J_i)/(\prod\bar J_i)\) 的 Artin 值为零。复共轭在此字符上取负，除去二即为 (13)。

还可把首次非零层固定在同一座塔。令 \(\chi_{-1}\) 为 \(K\) 的模 \(\pi^\infty\) 射线类群中 pro-\(p\) 部的 Teichmüller 权 \(-1\) 投影，取 \(\mathbf Z_p\) 坐标，生成元任选。这个分量同构于局部单位对数格的权 \(-1\) 部分。事实上 Herbrand 定理和 \(B_2=1/6\) 消去该权的 \(p\) 理想类群，整体单位的奇部只在权一可能含 \(p\) 挠元；射线正合列遂给该同构。[项目中所用的类群与单位结论](FERMAT_WEIGHT_ONE_ENDPOINT_AND_COMMON_SPLITTING_TOWER.md)

局部 \(\pi^n/\pi^{n+1}\) 的权为 \(n\bmod e\)，因为 \(\sigma_t(\pi)/\pi\equiv t\bmod\pi\)。模掉 \(\mu_p\) 后可在 \(1+\pi^2 O_{K_\pi}\) 上取对数，权 \(-1\) 的第一格在深度 \(e-1\)，以后每乘 \(p\) 移动 \(e\)。每格的一维性及下一格由乘 \(p\) 得到，均由相继的上述商和完备性可见。由 (7)、(12)，整个首项正落在这个权，故
\[
 v_p\!\left(\sum_i\sum_{\ell\mid E_i}
    v_\ell(E_i)\chi_{-1}(\mathfrak l_{i,\ell})\right)=
 \begin{cases}
 k+s-1 & (p\nmid abc),\\
 2h-1 & (p\mid c),
 \end{cases}\quad
 \mathfrak l_{i,\ell}=(\ell,\xi-r_i).                                 \tag{14}
\]
从反共轭乘积换回三个 \(J_i\) 只需除以二。式 (13) 正是该塔首层的一个非零字符所给的和。为检查字符本身非平凡，将 \(\eta\) 中的 \(\pi^{\sum t_j}\) 去掉（指数是 \(p\) 倍），把 \((1-\xi^j)/\pi\) 换为实单位 \(C_j^+=\xi^{(1-j)/2}(1-\xi^j)/\pi\)。所添根单位的指数为零模 \(p\)，因 \(\sum(j-1)j^{-2}=0\bmod p\)。\(C_j^+/j\) 模 \(\pi^3\) 等于 \(1+(j^2-1)\pi^2/24\)，可在形式变量中对对称几何级数作两次展开，分母 24 在这里是单位。全部有理 \(j\) 的乘积除去 Teichmüller 单位后在模 \(\pi^3\) 等于一。所得二次系数为 \(\sum j^{-2}(j^2-1)/24=e/24\ne0\bmod p\)，而主单位的 \(p\) 次幂模 \(\pi^3\) 为一。故扩张次数为 \(p\)，其非平凡权 \(-1\) 字符必通过该一维首层。

**原整数约束在一颗素上允许哪些值。** 在 \(p=37\)，下表每行模 \(\ell\) 同时满足费马式和全部三个 \(n_i^{37}=\gamma_i(D-a_i)\)。\((\gamma_a,\gamma_b,\gamma_c)\) 中未列的值均为一。每行只有 \(c\) 行的 \(r_i\) 阶为 \(37\)，且 \(V(a/b,1)=0,\ Q(a,b)\ne0\)。

| \(\ell\) | 非平凡 \(\gamma\) | \((a,b,c)\) | \((n_a,n_b,n_c)\) | \(r_c\) | \(V'(a/b,1)\bmod\ell\)（对第一变量求导） | \(L_c(\ell)\) |
| ---: | --- | --- | --- | ---: | ---: | ---: |
| 6143 | \(\gamma_a=37\) | \(1492,4652,3642\) | \(35,64,1\) | 3338 | 1203 | 34 |
| 8363 | 无 | \(6435,1929,4289\) | \(78,47,1\) | 1517 | 3271 | 24 |
| 17317 | \(\gamma_c=37\) | \(4960,11889,2536\) | \(98,264,1\) | 12428 | 9704 | 13 |

三颗素均为一模 \(37\) 且不为一模 \(37^2\)。在每行固定 \(b\) 为表中整数，用 Hensel 引理把简单根 \(a/b\) 提至 \(\alpha\in\mathbf Z_\ell\)，再取 \(a=b(\alpha+\ell^w)\)，任给 \(w\ge1\)。费马式对 \(c\) 的导数及三个幂式对其各自根的导数都是单位，依次提升给真正的 \(\mathbf Z_\ell\) 解，且 \(v_\ell(V(a,b))=w\)。\(D\)、其余两行的 \(B_i\) 及本行 \(Q_i\) 仍是单位。故在每种指定取向下，局部非三次方向可用重数 \(w\) 贡献任意模 \(37\) 的字符值。这个计算只涉及表内素处，不要求存在有理整点。另一个直接检验是 \(p=11,\ell=67,(a,b,c)=(6,1,47)\)：三行均为非三次方向，且 \(r_i=(59,14,64)\) 全有阶 11，说明 (3) 中不同取向容许公共素。

对一般非正则指数，式 (1) 给出高度严格次线性增长的整数；从 \(d\) 恢复更小的费马整点仍缺构造。(13) 仅决定三个完整理想的首层和，(7)、(12) 算出了首次非平凡的更深层。若能由原坐标对分出去的六项 \(U_i,W_i\) 独立求得那个深层的加权和，便可以与射线阶直接比对。表内的局部点说明只检验某一颗素的根条件仍容许非零字符。[恒等式、有限域与分歧素复算](verify_fermat_coordinate_sum_and_exterior_factors.py)
