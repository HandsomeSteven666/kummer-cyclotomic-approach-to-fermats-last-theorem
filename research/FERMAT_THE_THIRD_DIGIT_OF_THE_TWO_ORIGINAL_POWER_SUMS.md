# 第一情形两个原始幂和的全深度同余与三次余式

设 \(p\ge59\)，\(a^p+b^p+c^p=0\) 为本原第一情形，\(p\nmid abc\)，每个非零相位素的 \(V=a^{2p}+a^pb^p+b^{2p}\) 重数均被 \(p^D\) 整除，\(D\ge1\)。令 \(g=\gcd(a+b+c,ab+bc+ca)>0\)，并使用权一互反条件 \(g^{p-1}\equiv1\bmod p^{D+2}\)。记 \([t]\in\mathbf Z_p^\times\) 为非零剩余类的 Teichmüller 提升。以下命题为【本稿推导】。原坐标的既有局部定理给 \(a,b,c\in\mathbf Q_p^{\times p^3}\)，特别 \(a^p,b^p,c^p\) 各自与其 Teichmüller 提升模 \(p^5\) 相同。[公共因子的高阶互反](FERMAT_THE_THIRD_DIGIT_FOR_THREE_AND_THE_COMMON_PRIME.md) · [原坐标权一互反，式 (5)](FERMAT_WEIGHT_ONE_THIRD_DIGIT_RECIPROCITY.md)

## 1. 坐标素、中点素与两个原始幂和的精度

令 \(i,j,l\) 轮换取 \(a,b,c\)，\(A=i^2,\ B=jl,\ M_i=(A-B)/g,\ S=a+b+c\)，并置 \(Q_i=j^2+jl+l^2\)。由六条方向的精确素幂分解，各 \(M_i,Q_i/g\) 都是正整数 \(p^D\) 次幂，它们的素因子均为 \(1\bmod p\)。已排除的三次小阶情形给 \(p\nmid(A-B)gV\)。[六条方向与原重数，第 1 节](FERMAT_SIX_QUADRATIC_FACTORS_AND_EQUAL_SUMS_OF_POWERS.md)

在 \(K=\mathbf Q(\zeta_p)\) 中，权一开根公式给
\[
 Y_t=\frac{A-\zeta_p^tB}{A-\zeta_p^{-t}B},\qquad
 \prod_tY_t^{c_t}=\zeta_p^{h_i}y_i^{p^D},\qquad
 h_i=-2B/(A-B)\bmod p,\qquad \sum_t t c_t=1\bmod p .
\]
整数 \(c_t\) 都可取偶数。第一情形使 \(h_i\) 既非零也非二，因为 \(A,B,A-B\) 都是 \(p\) 单位。若 \(\ell\mid abc\)，本原性使 \(A,B\) 中恰有一个在 \(\ell\) 上为零。若 \(\ell\mid A\)，则 \(Y_t\equiv\zeta_p^{2t}\)；若 \(\ell\mid B\)，则 \(Y_t\equiv1\)。所有分母在相应剩余域均为单位，\(\ell=2\) 也适用。所以 \(\bar y_i^{p^D}\) 的阶为 \(p\)，得到
\[
             p^{D+1}\mid \ell^{p-1}-1\qquad(\ell\mid abc).           \tag{1a}
\]
这里先用剩余次数 \(f=\operatorname{ord}_p\ell\) 得 \(p^{D+1}\mid\ell^f-1\)，再用 \(f\mid p-1\)。[权一的全局开根公式，式 (3)](FERMAT_THE_THIRD_DIGIT_FOR_THREE_AND_THE_COMMON_PRIME.md)

在每个满足 \(h_i\ne1\) 的中点，任一 \(\ell\mid M_i\) 都有 \(A/B\equiv1\bmod\ell\)。于是 \(Y_t\equiv-\zeta_p^t\)，权一乘积约化为 \(\zeta_p\)。同一阶数论证给 \(\ell\equiv1\bmod p^{D+1}\)，此处 \(\ell\equiv1\bmod p\)，所以 \(f=1\)。又 \(M_i\) 已为 \(p^D\) 次幂，故这一整块 \(M_i\equiv1\bmod p^{2D+1}\)。

可选两个 \(h_i\ne1\) 且坐标剩余不同的中点。事实上 \(h_i=1\) 等价于 \(i^3=-abc\bmod p\)。若两个不同的坐标剩余均满足此式，它们之比是本原三次根；因 \(a+b+c=0\bmod p\)，这将使 \(p\mid V\)。若有坐标剩余重复，按比例只有 \((1,1,-2)\)，直接代入三条 \(i^2=-jl\) 均不成立，因为 \(p\ge59\)。因此利用 \(g(M_i-M_j)=S(i-j)\) 得
\[
 S\equiv0\bmod p^{2D+1},\qquad
                 M_i\equiv Q_i/g\equiv1\bmod p^{2D+1}
                    \quad (i=a,b,c).                                \tag{1b}
\]
后半式先由中点间的差推及第三个中点，再由 \(gM_j-Q_i=-S l\ (j\ne i)\) 推及三个轴。特别地，六个正整数 \(p^D\) 次根均为 \(1\bmod p^{D+1}\)：其素因子均为 \(1\bmod p\)，再对其 \(p^D\) 次幂用提升指数。

对每个 \(i\) 取原方程给出的带符号整数根 \(t_i^p=S-i,\ t_i\mid i\)。由 (1a)，\(t_i\) 模 \(p^{D+1}\) 已是 Teichmüller 单位；故 \(S-i\) 模 \(p^{D+2}\) 也是。因为 \(2D+1\ge D+2\)，式 (1b) 遂给 \(i\equiv[i]\bmod p^{D+2}\)，以及 \(i^p\equiv[i]\bmod p^{D+3}\)。于是 \(A,B\) 模 \(p^{D+2}\) 仍为 Teichmüller 单位。由精确因式分解及 \(g\) 的权一互反式得到
\[
 \frac Vg=M_i\frac{A^p-B^p}{A-B}\equiv1\bmod p^{D+2},\qquad
                       V^{p-1}\equiv1\bmod p^{D+2}.                  \tag{1}
\]
等价地，所有非零方向的归一化重数 \(v_\ell(V)/p^D\) 乘 \((\ell-1)/p\) 之和为零模 \(p\)。式 (1) 用整体加权和控制最后一位，而无需假设第一情形的每颗非零相位素都为 \(1\bmod p^2\)。

原坐标的线性和还有两倍于 \(D\) 的精度。设 \(\Omega=[a]+[b]+[c]\)。以 \(i=[i]+u_i,\ v_p(u_i)\ge D+2\) 展开 \(i^p\)，用 \([i]^{p-1}=1\) 得
\[
          (1-p)\Omega+pS\equiv0\bmod p^{2D+5},\qquad
          \Omega\equiv0\bmod p^{\max(5,2D+2)}.                       \tag{1c}
\]
二阶余项含 \(p\,u_i^2\)，更高项精度足够。末式用了 (1b) 及已证的无条件第五位。它也包含由 \(i^p\equiv[i]\bmod p^{D+3}\) 直接得到的 \(D+3\) 位。

还有一组可在原坐标上独立检验的整数。对每个 \(p\nmid i^2+jl\) 的下标，恰有 \(h_i\ne1\)。若 \(\ell\mid i^2+jl\)，本原性给 \(B\) 是 \(\ell\) 单位。令 \(A/B=-1\bmod\ell\)，有 \(Y_t=(1+\zeta_p^t)/(1+\zeta_p^{-t})=\zeta_p^t\) 于该剩余域。故全部这样的 \(\ell\) 均满足 \(p^{D+1}\mid\ell^{p-1}-1\)，包括不整除 \(V\) 的素。相乘并用 \(i,j,l\) 的精度得到
\[
       [i]^2+[j][l]\equiv[i^2+jl]\pmod{p^{D+1}}
                 \qquad(p\nmid i^2+jl).                              \tag{1d}
\]
右侧记号只使用模 \(p\) 剩余。特别，令 \(u=jl/i^2\bmod p\)；若 \(u\ne-1\)，则 \(1+[u]=[1+u]\bmod p^{D+1}\)。由 (1b) 及公共因子 \(g\) 的精度，同时总有 \(1-[u]=[1-u]\bmod p^{D+2}\)。

## 2. 普通轨道压缩成一个剩余参数

设 \(t=a/b\bmod p\)，并记
\[
         J(t)=\frac{(t^2+t+1)^3}{t^2(t+1)^2},\qquad R=D+2 .
\]
以下取普通轨道，即 \(a,b,c\bmod p\) 两两不同，且 \(J(t)\ne0\)。有 \(4J(t)\ne27\)，因相应判别式的其余因子均为单位。置 \(j=[J(t)]\bmod p^R\)。则在 \((\mathbf Z/p^R)[T]\) 中有整除
\[
                       T^3-jT-j\ \mid\ T^{p-1}-1 .                 \tag{2}
\]
证明取 \(x=a^p,\ y=b^p,\ z=c^p,\ u=V,\ v=xyz\)。有 \(x+y+z=0,\ xy+yz+zx=-u\)，所以三者为 \(T^3-uT-v\) 的根。由 (1)，\(u\) 在模 \(p^R\) 已是 Teichmüller 单位；\(x,y,z,v\) 由原坐标定理也有此性质。以 \(u/v\) 同时乘三根，所得三个 Teichmüller 单位满足 \(T^3-(u^3/v^2)(T+1)=0\)。系数 \(u^3/v^2\) 等于 \(j\bmod p^R\)。因三个根的两两差为单位，余式在三根全零即为零多项式，得 (2)。

更精确地，在任一 \(r\ge1\) 的普通轨道上，把 \(j\) 改取 \([J(t)]\bmod p^r\)，式 (2) 等价于以下两个**同时**的条件
\[
       1+[t]=[1+t],\qquad
       1+[t]+[t]^2=[1+t+t^2]\pmod {p^r}.                            \tag{3}
\]
由 (3) 用三数 \([t],1,-[1+t]\) 重复上述构造即得整除。反向在 \(\mathbf F_p\) 中以 \(x_0=t,y_0=1,z_0=-1-t,\ u_0=1+t+t^2,\ v_0=-t(t+1)\) 给出三根 \(b_i=(u_0/v_0)(x_0,y_0,z_0)_i\)。整除 (2) 使三根在 \(\mathbf Z/p^r\) 的唯一提升恰是 \([b_i]\)，因为 \(T^{p-1}-1\) 的每个剩余根都简单。将 \([b_i]\) 全除以 \([b_2]\)，由零的一次对称和得到 (3) 第一式。由负的二次对称和 \(j/[b_2]^2\) 得到 (3) 第二式，因为该商本身是 Teichmüller 单位。这处理普通轨道；若有两个坐标相等模 \(p\)，归一化成 \(1,1,-2\) 后，两个条件分别成为 \(2^{p-1}\equiv3^{p-1}\equiv1\bmod p^r\)。

## 3. 只在有限环中计算

用 \((A_m,B_m,C_m)\in\mathbf Z[X]^3\) 表示 \(T^m\) 除以 \(T^3-X(T+1)\) 的余式三系数。从 \((1,0,0)\) 起迭代
\[
     (A_{m+1},B_{m+1},C_{m+1})=(XC_m,\ A_m+XC_m,\ B_m).
\]
任取 \(J(t)\) 的整数提升 \(J_0\)，置 \(X=J_0^{p^{R-1}}\bmod p^R\)。因此 (2) 完全化为
\[
         A_{p-1}(X)=1,\qquad B_{p-1}(X)=C_{p-1}(X)=0\bmod p^R.      \tag{4}
\]
计算也可在三次商环中二进位求幂。参数 \(J(t)\) 对原三坐标的六种重排相同；式 (3) 的逆向证明保证，在普通轨道上，这次消元精确保留两条 Teichmüller 条件。在线性条件一侧，还可另外检验 (1c) 给出的 \(\max(5,2D+2)\) 位。

在 \(5\le p<3000\) 的 591264 组普通 \((p,t)\) 上，模 \(p^2\) 的线性等式有 474 组成立，同时满足 (3) 的有 12 组，分别是 \(p=59,t=4\) 和 \(p=1093,t=281\) 的两个六点轨道。模 \(p^3\) 时本区间仅线性等式已排除全部普通点。在 \(p\le127,\ r=2,3,4\) 的 4626 组检验中，直接求 Teichmüller 提升与递推求三次余式得到相同布尔值。另在 \(59\le p<1000\) 的 75294 组 \(p\nmid abcV\) 剩余三元组（按 \(1,t,-1-t\) 归一）核过 (1b) 所用的两条不同可取中点。该有限检查没有扩展已知覆盖范围。证明尚未排除所有 \(p\) 上 (4) 的非尖点根。
