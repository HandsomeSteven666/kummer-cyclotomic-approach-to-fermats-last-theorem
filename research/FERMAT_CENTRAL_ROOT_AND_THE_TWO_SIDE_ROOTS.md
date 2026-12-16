# 中央根的本原因子与最小费马坐标的高度

设奇素数 \(p\ge11\)，\((a,b,c)\) 是本原第二情形整数解，\(p\mid c\)，\(H=v_p(c)\ge3\)。同时改变三个坐标的符号使 \(c=-Z<0\)。则 \(a+b>0\)。三条原边的整数根给出
\[
 M^p=a-Z,\quad B^p=Z-b,\quad N^p=p(a+b),\qquad N>0,\quad N\mid Z .
\]
这里的 \(B=-m_b\) 带有负号，\(M=m_a\)；\(M,B\) 均与 \(N\) 互素。由提升指数公式 \(v_p(N)=H\)。[三条原根的整数分解](FERMAT_ORIGINAL_AND_COMPLEMENTARY_ROOT_CHARACTERS.md)

严格下降总稿第 1.6 节已证明 \(p(B-M)/N\) 的首个非零二次项、既约分母的完整素因子描述和下界 \(p^{2H-2}/(3p+2)\)。本稿把上下界与同一组三个整数的实数比联系起来，得到随坐标增长的分母下界，并给野素首项另一个直接证明。[既有式 (4i) 与 (4j)](FERMAT_KUMMER_POINT_COUNTS_AND_STRICT_DESCENT.md#16-不要求首步开根的有理数分母界)

**定理。** 置 \(n=N/p,\ d=B-M,\ R=n/\gcd(n,d)\)。则
\[
 0<d/n<2p,\qquad
 v_p(d/n-2)=2H-2,\qquad R>\frac{p^{2H-2}}{2p-2}.                 \tag{1}
\]
对于 \(q^e\Vert N,\ q\ne p\)，若 \(B/M\) 在 \(\mathbf F_q^\times\) 的阶为 \(p\)，则 \(q^e\Vert R\)，且其在模 \(q^e\) 的阶仍为 \(p\)。其他素均不整除 \(R\)。特别地，中央原根 \(N\) 中必有一颗 \(q\equiv1\bmod p\) 具有如此标记，且这些素连同它们在 \(N\) 中的原重数，乘积满足 (1)。这排除了中央根为纯 \(p\) 幂，以及中央根中所有 \(q\equiv1\bmod p\) 均满足 \(B\equiv M\bmod q\) 的子情形。这里的素整除原坐标 \(c\)；它们与 \(a^{2p}+a^pb^p+b^{2p}\) 互素。

若 \(Z\le X/2,\ X=\max(|a|,|b|)\)，则有更强的
\[
       R>\frac98p^{2H-2}(X/Z)^2,\qquad
       \boxed{\quad Z^3>p^{3H-2}X^{3-1/p}.\quad}                               \tag{1a}
\]
给定中央原根的实际素幂积 \(R\)，第一式直接给 \(Z/X\) 下界。第二式仅涉及原三元组，并排除 \(Z\le\min(X/2,p^{H-2/3}X^{1-1/(3p)})\) 的整个区域。

## 1. 两种实符号下的统一上界

若 \(a,b>0\)，则 \(a,b<Z\)，故 \(B>0>M\)。又 \(a+b\ge Z\)，所以
\[
       0<d/n\le 2p^{1-1/p}<2p .
\]
若两者异号，交换 \(a,b\) 保持 \(d=-(m_a+m_b)\) 不变。写 \(a=X>0,\ b=-Y<0\)，则 \(X^p=Y^p+Z^p\)。设 \(x=Z/X,\ y=Y/X\)，有 \(0<x,y<1,\ x+y>1\)。于是
\[
 \frac dn=\frac p x\left(\frac{1+y+\cdots+y^{p-1}}p\right)^{1/p}
          \big((y+x)^{1/p}-(1-x)^{1/p}\big)>0 .
\]
函数 \(f(x)=(1+x)^{1/p}-(1-x)^{1/p}\) 在 \([0,1]\) 凸且 \(f(0)=0\)，由二阶导数的符号即得。因此 \(f(x)\le x f(1)=2^{1/p}x\)。上述表达式小于 \(p2^{1/p}<2p\)。

### 小坐标处的精确二次量级

若 \(x=Z/X\le1/2\)，两侧坐标必异号，仍用上式的 \(y\)。置 \(\alpha=1-1/p,\ \delta=1-y\le x^p\)。由二项级数逐项积分，
\[
 \frac{p f(x)}{x}=\frac1x\int_{-x}^x(1+t)^{-\alpha}\,dt
   =2\sum_{j\ge0}\frac{\alpha(\alpha+1)\cdots(\alpha+2j-1)}
                       {(2j)!}\frac{x^{2j}}{2j+1}.
\]
非空升阶乘与 \((2j)!\) 之比小于一，\(x^2\) 的系数 \(\alpha(\alpha+1)/3>1/2\)。由此
\[
 2+x^2/2< pf(x)/x < 2+\frac{2x^2}{3(1-x^2)}\le 2+\frac89x^2 .
\]
把 \(1+x\) 换成 \(y+x>1\)，导数界说明 \(pf(x)/x\) 至多损失 \(\delta/x\)。实根表达式里的另一因子介于 \(y\) 和一之间，因为 \((1+\cdots+y^{p-1})/p\ge y^{p-1}\)。故
\[
 \frac dn>(1-\delta)(2+x^2/2-\delta/x)
 \ge 2+x^2/2-\tfrac52x^p-x^{p-1}>2,
 \qquad \frac dn-2<\frac89x^2 .
\]
最后一个下界用 \(p\ge11,\ x\le1/2\)。第 2 节给 \(R(d/n-2)\) 是非零的 \(p^{2H-2}\) 倍数，得到 (1a) 的分母界。又 \(R\le N/p^H\)，且
\[
 N=(pX(1-y))^{1/p}
   =X^{1/p}x\left(\frac p{1+y+\cdots+y^{p-1}}\right)^{1/p}
   \le X^{1/p}x(1-2^{-p})^{-1/p},
\]
因为 \(y^{p-1}\ge y^p=1-x^p\)。合并得
\[
 Z^3>\tfrac98(1-2^{-p})^{1/p}\,p^{3H-2}X^{3-1/p};
\]
前面的常数大于一，证明 (1a)。

对固定 \(p\) 沿实费马曲线取 \(x\to0^+\)，前式中 \(1-y=O(x^p)\)，故
\[
 \lim_{x\to0^+}\frac{d/n-2}{x^2}=\frac{(p-1)(2p-1)}{3p^2}.
\]
所以实变量的误差在这一支确为二次量级。

## 2. 野素处精确到第一个非零二次项

以下的 \(O(u^j)\) 表示 \(u^j\mathbf Z_p\)。令 \(\kappa=d/n,\ \tau=n/M,\ D=a+b=N^p/p\)。\(B^p-M^p=2Z-D\) 有赋值 \(H\)，故 \(v_p(d)=H-1\)，\(\kappa\) 是单位，\(v_p(\tau)=H-1\)。若 \(x,y\) 是 \(p\) 进单位且 \(v_p(x-y)=s\ge1\)，则
\[
 S(x,y)=\frac{x^p-y^p}{p(x-y)}\equiv y^{p-1}\pmod {p^s}.
\]
将 \(x=y+(x-y)\) 展开；中间二项式系数被 \(p\) 整除，末项除以 \(p\) 后的赋值为 \((p-1)s-1\ge s\)。由此 \(S(a,-b)=(Z/N)^p\equiv a^{p-1}\bmod p^{pH-1}\)。又 \(a=M^p+Z\)，所以 \((Z/N)^p\equiv M^{p(p-1)}\bmod p^H\)。模 \(p\) 先约化、再用提升指数公式，得 \(Z/N\equiv M^{p-1}\bmod p^{H-1}\)。因 \(S(B,M)\equiv M^{p-1}\bmod p^{H-1}\)，有
\[
              \kappa=\frac{2Z/N-D/N}{S(B,M)}\equiv2\bmod p^{H-1}.              \tag{2}
\]

置 \(u=\kappa\tau,\ D_0=D/M^p=p^{p-1}\tau^p,\ T=(1+(1+u)^p)/2\)。对三个坐标除以 \(M^p\) 后有
\[
  a/M^p=T+D_0/2,\qquad -b/M^p=T-D_0/2,\qquad
  W=Z/M^p=((1+u)^p-1+D_0)/2 .
\]
费马等式给
\[
 \left(\frac W{p\tau}\right)^p
   =\frac{(T+D_0/2)^p-(T-D_0/2)^p}{pD_0}
   =T^{p-1}\big(1+O(D_0^2/p)\big).
\]
末式由奇数项二项展开成立，\(T\) 是单位。由 (2)，\(W/(p\tau)\) 与 \(T\) 均可取主单位对数，右侧误差经对数及再除 \(p\) 后落在 \(\tau^3\mathbf Z_p\)。因此
\[
 \log_p (W/(p\tau))=\frac{p-1}{p}\log_p T+O(\tau^3).
\]
两边需要的两个展开为
\[
\begin{aligned}
 p^{-1}\log_p T
    &=u/2+(p-2)u^2/8+O(\tau^3),\\
 \log_p(W/(p\tau))
    &=\log_p(\kappa/2)+(p-1)u/2+
       \left((p-1)(p-2)/6-(p-1)^2/8\right)u^2+O(\tau^3).
\end{aligned}
\]
第一行中 \(T=1+pu/2+p(p-1)u^2/4+O(p\tau^3)\)；末个二项式的 \(u^p\) 也属于 \(p\tau^3\mathbf Z_p\)。第二行先从 \(W/(p\tau)\) 提出单位 \(\kappa/2\)。余下二项展开直到 \(u^{p-2}\) 的系数整，末项 \(u^{p-1}/p\) 仍属于 \(\tau^3\mathbf Z_p\)，中央项 \(D_0/(p\tau)\) 同样如此。对数三次以后的第 \(j\) 项有赋值至少 \(jv_p(\tau)-v_p(j)\ge3v_p(\tau)\)，第一行还可先利用 \(T-1\in p\tau\mathbf Z_p\) 再除以 \(p\)。

一次项相消，得到
\[
 \log_p(\kappa/2)
       =\frac{(p-1)(2p-1)}{24}\kappa^2\tau^2+O(\tau^3).                        \tag{3}
\]
系数和 \(\kappa\) 均为 \(p\) 进单位。主单位对数保持差一的赋值，故 \(v_p(\kappa-2)=2H-2\)。更精确地，\((\kappa-2)/\tau^2\equiv1/3\bmod p\)。

## 3. 中央根的完整重数

写 \(\kappa=I/R\) 为正既约分数。由 (1) 的实界与 (3)，有
\[
    0<p^{2H-2}\le |I-2R| <(2p-2)R .
\]
令 \(q^e\Vert N,\ q\ne p\)。从 \(q^e\mid Z\) 与 \(q^{pe}\mid D\) 知 \(B^p-M^p\equiv0\bmod q^e\)。若 \(B\equiv M\bmod q\)，则商 \((B^p-M^p)/(B-M)\) 模 \(q\) 等于单位 \(pM^{p-1}\)，故 \(q^e\mid d\)，此素的整个重数在分母中消去。若 \(B\not\equiv M\)，则 \(q\nmid d\)，其完整 \(q^e\) 保留，且 \(B/M\) 模 \(q\) 和模 \(q^e\) 的阶均为 \(p\)。\(p\) 的重数已由 \(v_p(d)=v_p(n)\) 恰好消去。这证明了定理。

还有一个取决于指数的整数倍数。令 \(J=(I-2R)/p^{2H-2}\)，则由 (3) 和 \(R\equiv1\bmod p\) 得
\[
                3J\equiv\big((n/p^{H-1})/M\big)^2\bmod p .
\]
当 \(Z\le X/2\) 时 \(J>0\)。因此 (1a) 的两个右端还可乘以最小的正整数 \(j\) 满足 \(\left(\frac{3j}{p}\right)=1\)。例如 \(p\equiv5,7\bmod12\) 时，该倍数至少为二。若 \(p\equiv5\bmod12\)，连 \(-3\) 也是非平方，故对 \(J\) 的任意符号均有 \(|J|\ge2\)；(1) 中对 \(R\) 的统一下界也可加倍。

用同一个原坐标 \(c\) 上的根可直接核查 (3) 的首位；复算同时验证三种实际相位在定点近似中的可实现性。[整数复算](verify_exact_side_roots_at_joint_directions.py)
