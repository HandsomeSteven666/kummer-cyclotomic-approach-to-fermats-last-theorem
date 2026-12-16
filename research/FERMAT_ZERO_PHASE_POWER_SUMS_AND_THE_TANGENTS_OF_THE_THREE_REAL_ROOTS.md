# 零相位素上的全部幂和及三个实根的两条切向

设 \(p\ge59\) 为素数，\(a_1^p+a_2^p+a_3^p=0\) 是本原第一情形反例，定向为 \(0<a_1<a_2<-a_3=H\)。写
\[
 S=\sum a_i,\quad P=\sum_{i<j}a_ia_j,\quad Q=a_1a_2a_3,\quad
 T=\sum a_i^2,\quad g=\gcd(S,P),\qquad s=v_p(S).
\]
已知 \(p\nmid g\)，且 \(g\) 正好收齐 \(V=a_1^{2p}+a_1^pa_2^p+a_2^{2p}\) 的全部零相位素幂。本文前两节不假设二次因子开根。自第 3 节起假设六个正整数 \(L_i/g,\ Q_i/g\) 都是 \(p^D\) 次幂，其中 \(L_i=Sa_i-P,\ Q_i=T-L_i,\ D\ge1\)。取 \(x_i^{p^D}=L_i/g,\ y_i^{p^D}=Q_i/g\)，用其正整数根。[零相位与六个商的完整素幂](FERMAT_SIX_QUADRATIC_FACTORS_AND_EQUAL_SUMS_OF_POWERS.md) · [此前在三条复轴上的九阶接触与原坐标和估值](FERMAT_OSCULATING_CUBIC_AT_THE_COMMON_EISENSTEIN_PRIME.md#4-第一情形唯一有效素的高度界)

## 1. 每个整数指数的精确赋值【本稿推导】

对 \(m\in\mathbf Z\) 置 \(A_m=\sum_i a_i^m\)，负指数取有理数。若 \(q^k\Vert g,\ q>3\)，则 \(q\equiv1\bmod3,\ q\nmid pQ\)，且对一切 \(m\ne0,p\) 有
\[
 v_q(A_m)=
 \begin{cases}
  0 & 3\mid m,\\
  k+v_q(m)& m\equiv-p\bmod3,\\
  2k+v_q(m)+v_q(m-p)&m\equiv p\bmod3 .
 \end{cases}                                                        \tag{1}
\]
若 \(3\mid g\)，则 \(v_3(g)=1\)，并对每个 \(m\ne p\) 有
\[
                       v_3(A_m)=1+v_3(m-p).                          \tag{2}
\]

选定定向的本原三次根 \(\rho\in\mathbf Z_q\)，令 \(a_1/a_3=\rho\exp u,\ a_2/a_3=\rho^2\exp v\)。两个对数的赋值均为 \(k\)：两个相应的 \(a_i^2+a_ia_3+a_3^2\) 取得恰好 \(k\) 位，另一三次根与指定根之差是单位。记 \(\alpha=\rho^p,\ \beta=\rho^{2p}\)。函数 \(f(z)=1+\alpha e^{zu}+\beta e^{zv}\) 在 \(\mathbf Z_q\) 上有根 \(0,p\)。由 \(f(p)=0\) 得 \(v/u\equiv-\alpha/\beta\bmod q\)，故 \(\alpha u^2+\beta v^2\) 的赋值恰为 \(2k\)。消去一次项后有
\[
 \frac{f(z)}{z(z-p)}
 =\sum_{j\ge2}\frac{\alpha u^j+\beta v^j}{j!}
                       \sum_{i=0}^{j-2} z^i p^{j-2-i}.
\]
在整个 \(\mathbf Z_q\) 上右端恰有 \(2k\) 位，因为 \(q\ge7\) 使 \(jk-v_q(j!)>2k\) 对每个 \(j\ge3\) 成立。这给 (1) 第三行。把 \(\alpha,\beta\) 互换后，一次项 \(\beta u+\alpha v\) 恰有 \(k\) 位，归一化高项赋值严格更大，给第二行。若 \(3\mid m\)，约化的归一化和为三。三处改用 \(u=\log(a_1/a_3),v=\log(a_2/a_3)\in3\mathbf Z_3\)；此时 \(1+e^{pu}+e^{pv}=0\) 及 \(j-v_3(j!)\ge2\ (j\ge2)\) 给 \(v_3(u+v)=1\)。用 \((f(z)-f(p))/(z-p)\) 的展开得到 (2)。

## 2. 从共同支撑中除尽 \(g\)【本稿推导】

置 \(N=T/g,\ B=(S^2-3P)/g,\ C=-P/g,\ \lambda=S/g\)。在开根情形 \(N=x_i^{p^D}+y_i^{p^D}\)，\(B=\sum_i x_i^{p^D}\)。整数 \(N=\lambda S+2C,\ B=N+C\) 满足
\[
 \gcd(N,B)=\gcd(B,C)=\gcd(C,N)=
 \begin{cases}1&p\equiv1\bmod3,\\ g&p\equiv2\bmod3.\end{cases}    \tag{3}
\]
确实 \(\gcd(\lambda,C)=1\)，故三者均等于 \(\gcd(g,C)\)。对 \(q\mid g\) 应用 (1)、(2) 于 \(A_{-1}=P/Q\)。得 \(p\equiv1\bmod3\) 时 \(C\) 在各处均为单位，\(p\equiv2\bmod3\) 时 \(g\mid C\)，包括 \(q=3\)。后一支 \(N/g,B/g,C/g\) 是两两互素整数。对 \(q^k\Vert g,\ q>3\)，三者的 \(q\) 赋值依次为 \(v_q(p-2),v_q(p-1),v_q(p+1)\)。中项由第 4 节的局部参数给出，其余用 (1)。若 \(3\mid g\)，三者的 \(3\) 赋值依次为 \(v_3(p-2)-1,\ 0,\ v_3(p+1)-1\)，中项可用 \(v_3(S)=1,\ v_3(P)\ge2\)。

还可读出三个额外的 \(g\) 位。在两支上分别有
\[
\begin{array}{ll}
 p\equiv2\bmod3:&
 g^2\mid P,\quad
 3g^3\mid(p+1)(S/g)^2-6P/g^2,\\
 p\equiv1\bmod3:&
 g^2\mid S,\quad
 3g^3\mid6Q(S/g^2)+(p-1)(P/g)^2 .
\end{array}                                                         \tag{4}
\]
前一支亦可写作 \(3g^4\mid3(p-1)N-2(p-2)B\)。证明用 Newton 恒等式：\(A_p\) 是 \(S,P,Q\) 的整系数多项式，其中 \(S^iP^jQ^h\) 满足 \(i+2j+3h=p\)。当 \(p=3l+2\) 时，(1)、(2) 给 \(g^2\mid P\)。模 \(g^5\) 后仅保留 \(i+2j=2\) 的两项，等于 \(pQ^l((l+1)S^2/2-P)\)。当 \(p=3l+1\) 时，\(g^2\mid S\)，按 \(2i+j\) 过滤。模 \(g^5\) 后仅保留 \(2i+j=2\)，得 \(pQ^{l-1}(QS+lP^2/2)\)。上述系数可由 \(\sum_{m\ge1}A_m z^m/m=-\log(1-Sz+Pz^2-Qz^3)\) 读取。因 \(g\) 与 \(2pQ\) 互素，且 \(A_p=0\)，除去可逆因子并乘以三，即得 (4)。

## 3. 可变接触阶的结论【本稿推导】

设 \(1\le j\le D,\ m=p^{D-j+1},\ u_i=x_i^{p^{j-1}}\)，故 \(u_i^m=L_i/g\)。将 \(g\) 中所有 \(q>3,\ p^j\nmid q-1\) 的完整素幂相乘，记为 \(b_j\)。在秩一分支，唯一有效的三外公共素须出现在 \(b_1\)。对任意 \(d\ge2,\ 3d^2<p\) 置 \(t=d(d+1)/2\)。存在完全由 \(p,m,d\) 计算的 \(C_{p,m,d}\)，使
\[
 b_j^{t+1}\le C_{p,m,d}(3H^2/g)^{2d/m}.
                                                                    \tag{5}
\]
当 \(p\equiv1\bmod3\) 时，左侧可以加强为 \(p^{4(s-v_p(m))}b_j^{t+2}\)，还可按第 5 节的逐素式保留 \(S/g\) 的其它因子。当 \(p\equiv2\bmod3\) 时，左侧还可乘 \(\prod_{q\mid b_j}q^{v_q(p-1)}\)。因此高度 \(H\) 在 \(b_j\) 上界中的指数至多为 \(4d/[m(t+1)]\)，可让 \(d\) 随 \(p\) 增长。常数的算法在第 5 节给出，其大小随 \(d\) 改变。证明用三个正实数根 \(u_i\)；第二节关于六个等幂和的整数约束与 (5) 同时成立。

## 4. 公共素处的实根展开与野素检验

在 \(F=\mathbf Q(\rho)\) 中取 \(\eta_1=\rho,\ \eta_2=\rho^2,\ \eta_3=1\)，用 Fourier 反演写
\[
 a_i=(R/3)(\eta_i+U+\eta_i^{-1}W),\qquad U=S/R .
\]
即 \(R=\sum_i\eta_i^{-1}a_i\)，且 \(R^2W=S^2-3P\)。对每一 \(q\mid b_j\)，可从两个 \(q\) 上素中选使 \(R\) 为单位者；此时 \(U,W\) 都在极大理想中。原方程为 \(\sum_i(\eta_i+U+\eta_i^{-1}W)^p=0\)。若 \(p\equiv2\bmod3\)，置参数 \(z=U,\ w=W\)；若 \(p\equiv1\bmod3\)，置 \(z=W,\ w=U\)。在两种情形，除以 \(3p\) 后对 \(w\) 的一次系数为一，于是存在唯一的形式解
\[
                    w(z)=-(p-1)z^2/2+O(z^3).
\]
在 \(q\mid b_j\) 各系数均整，因为 \(q\nmid3p\)。在所选支上 \(v_q(z)=v_q(g)\)：第一种由 (1) 应用于 \(S\)，第二种由 \(R^2 W=S^2-3P,\ v_q(P)=v_q(g)<v_q(S)\)。

更精确地，若 \(p\equiv2\bmod3\)，对每个 \(q^k\Vert g,\ q>3\)，均可选 \(R\) 为单位的一侧，且 \(v_q(w)=2k+v_q(p-1)\)。把隐式方程除以 \(3p\)，其中含 \(w\) 的项合为 \(w\) 乘一个局部单位。余下是 \(\sum_{2\le r\le p,\ r\equiv2\bmod3}(\binom pr/p)z^r\)。二次项恰有 \(2k+v_q(p-1)\) 位；对 \(r\ge5\)，系数赋值至少为 \(v_q(p-1)-v_q(r!)\)，而 \(rk-v_q(r!)>2k\)。这样亦得 \(v_q(B/g)=v_q(R^2w/g^2)=v_q(p-1)\)。

将 \(L_i\) 除以公共因子 \(R^2z/3\)，所得单位级数为
\[
 f_i=\begin{cases}
 \eta_i+w/z+\eta_i^{-1}w,&p\equiv2\bmod3,\\
 1+\eta_i w/z+\eta_i^{-1}w,&p\equiv1\bmod3 .
 \end{cases}
\]
令 \(\beta_i=f_i(0)\in\mu_3\)，选 \(b_i\in\mu_3,\ b_i^m=\beta_i\)；定义 \(U_i=b_i(f_i/\beta_i)^{1/m}\)。对实际比 \(u_i/u_3\) 可在每个上述素处用 \(U_i(z)/U_3(z)\)。事实上原比 \(x_i/x_3\) 模 \(q\) 的阶整除 \(3p^D\)，而 \(p^j\nmid q-1\)。故升到 \(p^{j-1}\) 次幂后其剩余属于 \(\mu_3\)，恰为 \(b_i/b_3\)。主单位的 \(m\) 次根在 \(\mathbf Z_q\) 唯一。

取网格 \(I=\{(h,l): h,l\ge0,\ h+l\le d\}\)。对 \(0\le k<t\)，以
\[
 J_{k,hl}=m^k k!\,[z^k](U_1/U_3)^h(U_2/U_3)^l
                                                                    \tag{6}
\]
组成矩阵。在每个 \(p\) 上素处这些数均整。确实 \(w(z)\) 至 \(z^t\) 的系数在 \(p\) 处整：除以 \(3p\) 后，次数小于 \(p\) 的原方程系数在该处整，隐函数的一次系数为一。因 \(t+1<p\)，\(f_i\) 至所需次数也整。用截断对数及指数，将 (6) 模 \(p\) 得到
\[
 J_{k,hl}\equiv b_1^h b_2^l(h\gamma_1+l\gamma_2)^k,\qquad
 2\gamma_i=\begin{cases}\eta_i^{-1}-1,&p\equiv2\bmod3,\\
                         \eta_i-1,&p\equiv1\bmod3.
         \end{cases}                                                \tag{7}
\]
这是因为乘上 \(m^kk!\) 后，只剩下对数的一次项的 \(k\) 次幂。所有节点 \(h\gamma_1+l\gamma_2\) 互异：\(\gamma_2/\gamma_1\) 为本原六次根，两点之差对应的整范数 \(a^2+ab+b^2\) 在非零时至多 \(3d^2<p\)。矩阵模 \(p\) 有秩 \(t\)。

固定一个野素。在 \(p\equiv2\bmod3\) 时，把 \(B'_{hl}=b_1^{-h}b_2^{-l}\) 和常数行一同时加入 (7)。新矩阵满行秩。确实，若存在关系，写 \(\chi=b_1^h b_2^l\)，除以 \(\chi\) 可得 \(L(Z)=c\chi+d'\chi^{-1}\)，其中 \(\deg L<t\)。两种字符在 \((h,l),(h+1,l),(h,l+1)\) 的值的和均为零，因 \(b_1,b_2\) 恰为两种本原三次根。因此 \(L(Z)+L(Z+\gamma_1)+L(Z+\gamma_2)\) 在 \(h+l\le d-1\) 的 \(t\) 个互异节点为零，遂恒为零。最高系数乘三，迫使 \(L=0\)。字符在 \((0,0),(1,0)\) 的取值线性独立，给 \(c=d'=0\)。以下将 \(B'\) 加为特征零约束，保留常数行检验实际值。

在 \(p\equiv1\bmod3\) 时记 \(e_i=a_i-a_3\bmod p,\ E=he_1+le_2,\ Z=h\gamma_1+l\gamma_2\)。两个线性形式 \(E,Z\) 独立。否则三坐标 \(a_i\) 是 \(\eta_i\) 的同一仿射函数；\(\sum a_i=0\bmod p\) 使常数项为零。任一坐标比遂为本原三次根，与第一情形小阶排除矛盾。

把行 \(h\) 和行 \(E^2\) 加入 (7) 亦有满行秩。若有关系 \(L(Z)=c h+bE^2\)，其中 \(\deg L<t\)，记 \(\Delta_1,\Delta_2\) 为两个方向的前向差分。应用 \(e_2\Delta_1-e_1\Delta_2\) 后右侧为常数。左侧是 \(Z\) 的多项式，在 \(h+l\le d-1\) 的 \(t\) 个节点上与此常数相等。若 \(\deg L=k\ge3\)，最高次 \(k-1\) 的系数为 \(L\) 的首项系数乘 \(k(e_2\gamma_1-e_1\gamma_2)\ne0\)，矛盾。故 \(\deg L\le2\)。原关系是总次数至多二的双变量多项式恒等式，因为次数二的三角网格已唯一决定它。其二次齐次项及 \(E,Z\) 独立给 \(b=0\)，继而由 \(\gamma_2\ne0\) 得 \(c=0,L=0\)。以下把 \(h\) 加为精确约束，以 \(E^2\) 检验二阶实际值。

## 5. 整数取值与系数常数

(6) 每一项已经是代数整数。事实上隐式方程除以 \(3p\) 后，对 \(1\le r<p\) 的 \(r\) 次项，每个非零系数是 \((\binom pr/p)\binom r i\)，为整数。因此 \(w\) 到所需次数具有整数系数，六次根单位及倒数单位级数保留整性。将 \(Z_{hl}=(U_1/U_3)^h(U_2/U_3)^l\) 写成单位根乘 \(B(z)^{1/m}\)，其中 \(B(0)=1\)，截断系数在 \(\mathcal O_F\) 中。对 \(\binom{1/m}{i}\ (i\le k)\) 乘 \(m^kk!\) 即清尽分母。

在 \(p\equiv2\bmod3\) 时，将 \(B'\) 附在 (6) 的下面，在 \(p\equiv1\bmod3\) 时附上 \(h\) 行。两支约束行数均为 \(a=t+1\)。附上相应的独立检验行，选任一在所选野素模 \(p\) 可逆的 \(a+1\) 列子阵。只用约束行的有符号最大子式作系数，在选中各列取单项式 \(X_1^hX_2^lX_3^{d-h-l}\)，得到 \(\Psi\in\mathcal O_F[X_1,X_2,X_3]\)。由 (6)，\(v_q(\Psi(u_1,u_2,u_3))\ge t v_q(g)\) 在每个所选驯素成立，前 \(t\) 个系数在特征零中精确消失，其余形式级数在该素整。

记 \(z_0=\Psi(u_1,u_2,u_3)\)。在 \(p\equiv2\bmod3\) 时 \(u_i\equiv1\bmod p\)，故加入常数行的行列式给 \(z_0\not\equiv0\bmod p\)。在 \(p\equiv1\bmod3\) 时，\(\Psi(X,Y,1)\) 在 \((1,1)\) 有至少二重零点。第零行给函数值为零，新增行 \(h\) 给第一偏导为零。而 (6) 的一次行是 \(h,l\) 的线性组合，其 \(l\) 系数约化为 \(\gamma_2\ne0\)，故另一偏导也在特征零中精确消失。设 \(e=v_p(m)\)。由 \(L_i/L_3=1+S(a_i-a_3)/L_3\) 在主单位中开根得
\[
 \frac{u_i/u_3-1}{p^{s-e}}\equiv
              \frac{S/p^s}{L_3}(a_i-a_3)\pmod p .
\]
这里 \(s-e\ge2\) 由六根深度界给出，余项有严格多的一位。二重零点给 \(z_0\in p^{2(s-e)}\mathcal O_F\)，两颗野素的范数合计至少给 \(p^{4(s-e)}\)。令 \(v_i=u_i/u_3-1\)，每个单项式的二次项为 \(((hv_1+lv_2)^2-hv_1^2-lv_2^2)/2\)。线性网格行 \(h,l\) 已被余子式精确消去。因此所选野素上 \(z_0/p^{2(s-e)}\) 的约化是加入 \(E^2\) 后的行列式乘一个单位，特别 \(z_0\ne0\)。

最后令 \(A_k=\max(1,\max_{\sigma,h,l}|\sigma(J_{k,hl})|)\)，\(\sigma\) 遍历两个复嵌入。可取
\[
            C_{p,m,d}=\big(d(a+1)a^{\,a/2}\prod_{k=0}^{t-1}A_k\big)^2.
\]
各子式用 Hadamard 界，且 \(u_i\le(3H^2/g)^{1/m}\)。由所选一侧，\(b_j^t\) 已整除 \(z_0\) 的非零绝对范数。在 \(p\equiv2\bmod3\) 时，第 4 节 \(v_q(w)\) 的精确值给 \(f_i/\beta_i\equiv1\bmod q^{k+v_q(p-1)}\)。因 \(q\nmid m\)，在所选素处 \(u_i/u_3\) 与 \(b_i\) 同余到这一精度。三根是有理整数，在另一颗共轭素上相同比值与 \(b_i^{-1}\) 同余到同一精度。新增约束给 \(\Psi(b_1^{-1},b_2^{-1},1)=0\)，故另一侧至少贡献 \(k+v_q(p-1)\)。两侧合并即得 (5) 及三余二支的加强式。

在 \(p\equiv1\bmod3\) 时还能使用另一侧。令 \(\lambda_j\) 为 \(\lambda=S/g\) 中所有 \(\ell\ne p,\ p^j\nmid\ell-1\) 的完整素幂积，记 \(b_\ell=v_\ell(\lambda)\)。因为 \((\lambda,C)=1,\ L_i/g=\lambda a_i+C\)，三根在每个这样的 \(\ell\) 处都是单位。原根比 \(x_i/x_3\) 的剩余阶整除 \(p^D\)，故 \(u_i/u_3\equiv1\bmod\ell\)。差 \((u_i/u_3)^m-1\) 在此至少有 \(b_\ell\) 位，且 \(m\) 是当地单位，故 \(u_i/u_3-1\) 亦至少有 \(b_\ell\) 位，包括 \(\ell=2,3\)。由精确二重零点知 \(\ell^{2b_\ell}\mid z_0\) 在 \(\mathcal O_F\) 中成立，绝对范数给四倍指数。对 \(q^k\Vert b_j\)，由 (1) 另有 \(b_q=k+v_q(p-1)\ge k\)，故 \(q\mid\lambda_j\)。选定一侧取 \(tk\) 与 \(2b_q\) 的较大值，另一侧保留 \(2b_q\)。于是 (5) 的左侧可取
\[
 p^{4(s-v_p(m))}\lambda_j^4
         \prod_{q^k\Vert b_j}q^{\max(0,tk-2b_q)}
                 \ \ge\ p^{4(s-v_p(m))} b_j^{t+2}.                 \tag{7a}
\]

## 6. 绝对系数界与按高度选择次数【本稿推导】

可对所有 \(d\) 同时使用 \(A_k\le4(32mp)^k k!\)。为证，设 \(r=1/(32p)\)。把原隐式方程写为 \(w+E(z,w)=0\)，其中 \(E\) 包含次数至少二的项。两变量模均至多 \(r\) 时，原方程的多项式系数给
\[
 |E(z,w)|\le \big(e^{2pr}-1-2pr\big)/p<r/4 .
\]
因此对 \(|z|\le r\)，Rouché 定理在 \(|w|=r\) 内给唯一的单根；它是延续 \(w(0)=0\) 的全纯分支，且 \(|w|\le r/4\)。用最大模原理于 \(w(z)/z\) 得 \(|w/z|\le1/4\)。两种 \(f_i/\beta_i\) 均与一相差小于 \(1/2\)，它们以零为起点的对数绝对值至多 \(\log2\)。于是 \(|Z_{hl}|\le\exp(2d\log2/m)\le4\)。Cauchy 系数界即给所需估计，也适用于共轭嵌入。

置 \(X=3H^2/g,\ L=\log(64mp^2)\)。由 (5) 和这个无隐常数的系数界，有
\[
 (1+1/t)\log b_j\le
   \frac{4\log X}{m(d+1)}
   +\frac{2\log(d(a+1))+a\log a}t+2\log4+(t-1)\log(32mpt).         \tag{8}
\]
在 \(p\equiv1\bmod3\) 时，(8) 的左侧可再加 \((4(s-v_p(m))\log p+\log b_j)/t\)，或直接用 (7a) 左端的对数除以 \(t\)。在另一支可再加 \(\sum_{q\mid b_j}v_q(p-1)\log q/t\)。所以有绝对隐含常数，使
\[
 \boxed{\quad
 \log b_j\ll L+(\log X/m)^{2/3}L^{1/3}
                    +\frac{\log X}{m\sqrt p} .\quad}               \tag{9}
\]
具体地，\(t<p\)，故 (8) 后四项为 \(O(d^2L)\)。取 \(d\) 为
\(\min(\sqrt p/2,(\log X/(mL))^{1/3})\) 的整数部分，不足二时取二。若高度项先达到最小值，两项配平；若 \(\sqrt p/2\) 先截断，则 \(pL\ll(\log X)/(m\sqrt p)\)。当最小值不足二时，直接用 \(d=2\) 即可。式 (9) 对全部层和剩余高度统一成立；它尚未排除 \(g\) 的绝大部分来自 \(p^j\mid q-1\) 的素或 \(b_j\) 本身很小的情形。

[复核程序](verify_zero_phase_power_sums_and_real_root_tangents.py) 对局部费马点直接逐位开根，逐项比较 1260 个幂和的整赋值及 (4)。另从 Fourier 方程独立递推特征零形式级数，对 348 个圆分域系数直接约化，以插值核查两组野素检验行，并把实际余子式多项式代入两种驯素嵌入，共 32 次。运行命令为

~~~text
python research/verify_zero_phase_power_sums_and_real_root_tangents.py
~~~

## 7. 一颗原坐标和的素因子同时区分六个根

**定理【本稿推导】。** 沿用六个正整数根的假设，写 \(n=p^D\)，以 \(r_1,\ldots,r_6\) 表示 \(x_1,x_2,x_3,y_1,y_2,y_3\)。存在同一颗
\[
                  \ell\mid S,\qquad \ell\nmid 6pabc,\qquad
                  \ell\equiv1\bmod p^D
\]
使每一对 \(i\ne j\) 都满足
\[
                  v_p\!\left(\operatorname{ord}_\ell(r_i/r_j)\right)=D.
                                                                    \tag{10}
\]
当 \(p\equiv1\bmod3\)，可取 \(\ell\mid S/g\)，且这十五个商的阶全部恰为 \(p^D\)。在两支上，三原坐标 \(a,b,c\) 也同时在 \(\mathbf F_\ell^\times\) 中可开 \(p\) 次根。定理只要求六个二次因子有指定的整数根，对类群秩及 \(g\) 中的有效素数目均不作假设。

令 \(U_i=r_i^{p^{D-1}},\ X=3H^2/g,\ \lambda=S/g\)。已知六个底数 \(U_i^p\) 为互异正整数，且 \(U_i\le X^{1/p}\)。六数可写成 \(\lambda a_i+C,\ \lambda(S-a_i)+C\)，其中 \(C=-P/g\)，\((\lambda,C)=1\)。故它们模 \(\lambda\) 同余且均为单位。对任何出现在 \(\lambda\) 的 \(\ell\ne p\)，若 \(U_i\equiv U_j\bmod\ell\)，则 \(U_i-U_j\) 含有 \(\lambda\) 中该素的完整重数：分解 \(U_i^p-U_j^p\) 后，余因子模 \(\ell\) 为 \(pU_j^{p-1}\ne0\)。野素处六根均为 \(1\bmod p\)，故 \(v_p(U_i-U_j)\ge s-1\)。

先设 \(p\equiv1\bmod3\)，由 (1)、(2) 有 \(g^2\mid S\)。在 \(\lambda\) 的完整素幂中留下 \(\ell\ne p\) 且六个 \(U_i\bmod\ell\) 两两不同的项，其乘积记作 \(G\)。则
\[
 \lambda/G\mid\prod_{i<j}|U_i-U_j|\le X^{15/p},
 \qquad G\ge 3^{-15/p}S^{(1+15/p)/2}H^{-30/p}.
\]
野素也计入整除式，因为 \(15(s-1)\ge s\)，这里 \(s\ge4\)。每个留下的素上，六个 \(U_i\) 的 \(p\) 次幂全同，各比值的阶因此恰为 \(p\)，等价于原六根的比值具有阶 \(p^D\)。

若 \(\ell\mid S,\ \ell\mid a_i\)，第一情形保证 \(\ell\ne p\)，且 \(\ell\) 不整除另两个坐标。由 \(\ell\mid a_j+a_k\) 和费马等式得到 \(v_\ell(a_j+a_k)=p\,v_\ell(a_i)\)，因而 \(v_\ell(S)=v_\ell(a_i)\)。这也适用于 \(\ell=2\)，此时 \(p\) 是奇数。因此 \(S\) 中来自 \(abc\) 的完整部分不超过 \(|(a+b)(b+c)(c+a)|^{1/p}\le(2H^3)^{1/p}\)。又 \(H-b\le a/p\)，因为 \(H^p-b^p=a^p\) 且差幂商至少 \(pb^{p-1}\)；同一差幂商至少 \(H^{p-1}\)，故
\[
               S\ge(1-1/p)a\ge(1-1/p)H^{1-1/p}.
\]
除去 \(abc\) 后，\(G\) 至少为
\[
 2^{-1/p}3^{-15/p}(1-1/p)^{(1+15/p)/2}
          H^{(p^2-52p-15)/(2p^2)}.                                    \tag{11}
\]
对 \(p\ge59\) 此数大于一。例如 \(H>S\ge p^4\)，高度指数在此范围大于 \(1/20\)，其余因子乘积大于 \(2^{-1/59}3^{-15/59}(58/59)>0.72\)。故至少一颗非坐标素被保留。该素的剩余域有 \(p\) 阶元，自然避开二、三。

再设 \(p\equiv2\bmod3\)。由 (3) 有 \(g\mid C,\ g\mid N=T/g\)，并有 \((g,\lambda)=1\)。由 \(g\mid a_i^2+a_ia_j+a_j^2\) 得 \(a_i^3\equiv a_j^3\bmod g\)。在 \(g\) 上，三个 \(x_i^n\) 分别为 \(\lambda a_i\)，对应的 \(y_i^n\) 各为它们的负数；这些都是单位。因此六个 \(U_i^{6p}\) 在 \(g\) 上全同。它们在 \(\lambda\) 上亦全同，故在 \(S=g\lambda\) 上全同。留下 \(S\) 中 \(\ell\ne p\) 且六个 \(U_i^6\bmod\ell\) 两两不同的完整素幂，乘积仍记作 \(G\)。以上面的差幂分解施于 \(U_i^6,U_j^6\)，有
\[
      S/G\mid\prod_{i<j}|U_i^6-U_j^6|\le X^{90/p}.
\]
六次幂保持野素处至少 \(s-1\) 的深度。对留下的 \(\ell\)，各 \((r_i/r_j)^6\) 在模 \(\ell\) 的阶均为 \(p^D\)。因 \(p\nmid6\)，这正是 (10)。去掉 \(abc\) 后，\(G\) 的剩余部分至少为
\[
            (1-1/p)2^{-1/p}3^{-90/p}H^{1-184/p}.                       \tag{12}
\]
当 \(p\ge191\)，代 \(H\ge p^4\) 已使 (12) 大于一；各因子在此范围的下界可直接在 \(p=191\) 取得。有限区间 \(59\le p<191\) 的每个素数均不满足第一情形所需的 \(2^{p-1}\equiv1\bmod p^2\)，逐素模幂即可验证。[第一情形的底数二必要条件](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

最后，在有符号整数中 \(a_j+a_k\) 是一个 \(p\) 次幂，因为在线性因子与差幂商之间惟一可能的公素为 \(p\)，而本原第一情形有 \(p\nmid a_j+a_k\)。在任何上述 \(\ell\) 处，\(a_j+a_k\equiv-a_i\bmod\ell\) 且非零，\(p\) 又是奇数，故每个 \(a_i\) 都可开 \(p\) 次根。[三个整数根的赋值证明，§1](FERMAT_COORDINATE_SUM_AND_EXTERIOR_FACTORS.md)

## 8. 同时达到最大阶的素给出五个独立读数

**定理【本稿推导】。** 保持 §7 的假设，另取 \(p\ge400^5\)。置 \(b=1\) 当 \(p\equiv1\bmod3\)，\(b=6\) 当 \(p\equiv2\bmod3\)（本节仅用 \(a_i\) 表示原坐标）。取 §7 保留的全部非坐标素，记集合为 \(\mathcal L\)。每颗 \(\ell\in\mathcal L\) 都满足 (10)，在 \(\mathbf F_\ell^\times\) 选任一本原 \(p^D\) 次根 \(\xi_\ell\)，写
\[
      (r_i/r_6)^b\bmod\ell=\xi_\ell^{\,v_{\ell,i}}
                       \qquad(1\le i\le5).
\]
任意删去至多 \(\lfloor n^{4/5}/400\rfloor\) 颗 \(\ell\) 后，剩余向量 \(v_\ell\) 仍张成 \((\mathbf Z/p^D)^5\)，其中 \(n=p^D\)。故 \(\mathcal L\) 至少含 \(\lfloor n^{4/5}/400\rfloor+5\) 颗互异的有理素，每一颗都同时给出十五个最大 \(p\) 阶比。所选剩余根不同，只给对应向量乘一个单位。此处的读数是六个实际整数根的剩余指数。只要指数通过既有第一情形有限排除，\(p\ge400^5\) 便自动满足。[已发表的第一情形有限下界](FIRST_CASE_PUBLISHED_FINITE_BOUNDS.md)

**证明。** 令 \(k=\lambda\) 或 \(S\)，分别对应 \(b=1\) 或 \(6\)。对每个 \(\ell\in\mathcal L\) 取 \(\ell^{d_\ell}\Vert k\)，记 \(G_0=\prod_{\ell\in\mathcal L}\ell^{d_\ell}\)。由 (11)、(12)，对 \(p\ge1000\) 两支均有 \(G_0>\tfrac12 H^{2/5}>X^{1/6}\)，最后一步用 \(H>p^4,\ X\le3H^2\)。各 \(U_i^{bp}\) 是模 \(k\) 的同一个单位。

对任何非零整数向量 \(c=(c_1,\ldots,c_5)\)，补上 \(c_6=-\sum_{i=1}^5c_i\)，构造整数
\[
   B(c)=\prod_{c_i>0}U_i^{b c_i}
                  -\prod_{c_i<0}U_i^{-b c_i}.
\]
它非零，因为六个根两两互素且至多一个等于一；若两侧相等，则所有非单位根的指数皆零，余下指数也因总和为零而消失。若 \(|c_i|\le L\ (1\le i\le5)\)，两边的总次数各不超过 \(5bL\)，故 \(|B(c)|\le X^{5bL/p}\)。若 \(\sum_{i=1}^5c_i v_{\ell,i}=0\bmod p\)，把定义 \(v_\ell\) 的等式升到 \(p^{D-1}\) 次幂可得 \(\ell\mid B(c)\)。由于两单项式是单位且它们的 \(p\) 次幂模 \(\ell^{d_\ell}\) 相同，差幂分解进而给 \(\ell^{d_\ell}\mid B(c)\)。这里保留的是完整素幂。

对一颗 \(\ell\)，取五维盒子 \(\{0,\ldots,\lfloor n^{1/5}\rfloor\}^5\)，其点数超过 \(n\)。映至点积 \(\langle c,v_\ell\rangle\bmod n\) 必有两点同值，故存在非零的短差向量。这次直接以 \(r_i\) 代替 \(U_i\) 构造二项式；模 \(\ell\) 它为零，两单项式的 \(n\) 次幂模 \(\ell^{d_\ell}\) 相同，且 \(\ell\nmid n\)。故该完整素幂至多 \(X^{30n^{-4/5}}\)。另假设删掉 \(K\) 颗后，剩余向量模 \(p\) 未张满。任取其公共消去空间中的一条线 \(C\subset\mathbf F_p^5\)，这次把边长上限 \(\lfloor p^{4/5}\rfloor\) 的五维盒子映至 \(\mathbf F_p^5/C\)，其点数超过 \(p^4\)。非零的差向量 \(c\) 在模 \(p\) 后仍非零，落在 \(C\)，同一个 \(B(c)\) 遂包含每颗未删素的完整重数。合起来得到
\[
            G_0\le X^{30p^{-1/5}+30Kn^{-4/5}}.
\]
但对 \(p\ge400^5,\ K\le n^{4/5}/400\)，右端至多 \(X^{3/20}<X^{1/6}\)，矛盾。因此剩余向量模 \(p\) 张满。选取五行使模 \(p\) 行列式非零，同一个行列式在 \(\mathbf Z/p^D\) 上可逆，得所求的满秩。

## 9. 在任一预先指定的辅助数域上读出五个 Frobenius 方向

保持 §8 的条件。令 \(A/\mathbf Q\) 为任意给定有限数域，\(R_i=(r_i/r_6)^b,\ 1\le i\le5\)。对 \(\ell\in\mathcal L\) 及 \(v\mid\ell\) 的 \(A\) 素，写 \(s_\ell=v_p(\ell-1),\ f_v=[k_v:\mathbf F_\ell]\)。取
\[
    N\ge\max_{\ell\in\mathcal L,\,v\mid\ell}(s_\ell+v_p(f_v)),\qquad
    A_N=A(\mu_{p^N}),\quad H_j=A_N(R_i^{1/p^j}:1\le i\le5).
\]
则
\[
       \mathrm{Gal}(H_N/H_{N-D})\simeq(\mathbf Z/p^D)^5 .              \tag{13}
\]
任意删去 §8 许可数目的有理素后，其余这些素在 \(H_N/A_N\) 中的 Frobenius 生成 (13) 的整个群。尤其可先将三原坐标、\(V,3,z\) 的已指定根加入 \(A\)。这个结论也容许 \(A/\mathbf Q\) 在所选素分歧。

事实上 \(\ell\equiv1\bmod p^D\)，而 \(\mathbf Q_\ell(\mu_{p^N})/\mathbf Q_\ell\) 不分歧，剩余次数为 \(p^{N-s_\ell}\)。\(A_v\) 的最大全不分歧子域有次数 \(f_v\)，其上的全分歧扩张在不分歧基变换后仍全分歧。因此合成后的绝对剩余次数 \(f=\operatorname{lcm}(f_v,p^{N-s_\ell})\)，有 \(v_p(\ell^f-1)=N\)。各 \(R_i\) 都是当地单位，取 \(p^N\) 次根给不分歧扩张。Kummer 配对中，相应 Frobenius 的五个分量是剩余 \(R_i^{(\ell^f-1)/p^N}\)。这个共同指数与 \(p\) 互素，而 \(R_i\) 的剩余都属于 \(\mu_{p^D}\)。识别 \(\mu_{p^D}\) 的两种生成元亦只差一个可逆标量。因此每个这样的 Frobenius 固定 \(H_{N-D}\)，其五个分量生成的直线恰为 §8 的剩余指数直线。另一方面固定 \(H_{N-D}\) 的自同构由五个 \(p^D\) 次单位根确定，所以群至多为 \(\mu_{p^D}^5\)。§8 给出反向包含。[有限圆分层上的 Frobenius 配对，见两根情形 §3](FERMAT_SIX_ROOTS_AND_FROBENIUS_AT_THE_ORIGINAL_COORDINATES.md)

还可预估充分的圆分层。§8 的单素界给 \(s_\ell<30\log X/(n^{4/5}\log p)\)，而 \(p^{v_p(f_v)}\le[A:\mathbf Q]\)。因此可取 \(N=\left\lceil30\log X/(n^{4/5}\log p)+\log_p[A:\mathbf Q]\right\rceil\)。式 (13) 指随之选定的较高圆分层中的相对扩张；它没有给出固定底域 \(A\) 的五个不分歧类。[六根模同一素的精确阶、素幂提升与五行检验](verify_zero_phase_power_sums_and_real_root_tangents.py)
