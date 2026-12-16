# 从精确 \(p^d\) 层向 \(s^h p^d\) 层转移的圆分矩

设 \(p\ge5\) 为素数，\(d\ge1,\ m=p^d\)，\(1\le a\le d,\ M=p^a\)，\(K_d=\mathbf Q(\xi_d),\ \xi_d=\zeta_{p^d}\)，各层根按升 \(p\) 次幂相容。取本原非零整数 \(A,B\)，\(t=B/A\ne\pm1\)。取另一素数 \(s\ne p\)，令 \(N=s^h,\ h\ge1\)。以下假设 \(s\nmid\Phi_m(A,B)\)。当 \(m\nmid s-1\) 时这一条件自动成立。记
\[
      \mathcal P_{mN}=\{r:r\nmid p sAB,\ 
                     \operatorname{ord}_{\mathbf F_r^\times}(t)=mN\},
       \qquad w_r=v_r(\Phi_{mN}(A,B)).
\]
以下为【本稿推导】。底层 \(d=a=h=1\) 的素导子转移及首层导子元已在前稿证明。[底层公式 (5)、(6)](FERMAT_TRANSFER_OF_TWO_TO_PRIMITIVE_PRIMES_OF_THE_OPPOSITE_SIGN.md)

## 1. 单位指标与精确层

置
\[
    G_{d,N}(t)=
       \prod_{\substack{1\le j<m\\p\nmid j}}\Phi_N(\xi_d^j t)^j.
\]
在 \(K_d^\times/K_d^{\times M}\) 中，\(\sigma_u[G]=u^{-1}[G]\)，这里 \(\sigma_u(\xi_d)=\xi_d^u\)。模 \(M\) 它还满足
\[
                  [G_{d,N}(t)]=[G_{a,N}(t^{p^{d-a}})].               \tag{1}
\]
将 \(j\) 按模 \(M\) 分组即可，因为对于 \(P\) 为 \(p\) 的幂有
\(\prod_{\eta^P=1}\Phi_N(\eta X)=\Phi_N(X^P)\)。系数相等来自升 \(P\) 次幂置换本原 \(N\) 次根；首项系数为一，因为 \(P\) 为奇数。特别在模 \(p\) 的精度，所需矩已在 \(\mathbf Q(\zeta_p)\) 中。

野素以外，除子模 \(M\) 仅支撑在 \(\mathcal P_{mN}\)。对 \(r\in\mathcal P_{mN}\) 选 \(\mathfrak r\mid r\)，唯一写
\(\bar t=\nu_r\bar\xi_d^{\,b_r}\)，其中 \(\nu_r\) 是本原 \(N\) 次根，\(p\nmid b_r\)。惟一承担赋值的指标为 \(j=-b_r\bmod m\)，故
\[
                  v_{\mathfrak r}(G_{d,N}(t))=-b_r w_r\bmod M.       \tag{2}
\]
事实上 \(r\nmid mN\) 时，所有有关根模 \(r\) 可分；在乘积
\(\prod_{p\nmid j}\Phi_N(\xi_d^j t)=\Phi_{mN}(t)\) 中，\(\nu_r\) 与 \(p\) 部分唯一确定。若 \(r=s\) 且有单位指标贡献，则 \(\xi_d^j t=1\) 于该处的剩余域，迫使 \(t\bmod s\) 有精确阶 \(m\)，已由假设排除。\(t\) 的极点给 \(\varphi(N)v(t)\sum_{p\nmid j}j\)，其中指数和等于 \(m\varphi(m)/2\)。在唯一野素，赋值模 \(M\) 因复共轭使 \(G\) 取逆而为零。\(\Phi_m,\Phi_{mN}\) 均使用通常的齐次化，分母中的 \(A\) 在各目标素为单位。

## 2. 至任意 \(p^a\) 精度的导子域

记 \(\Delta\) 为 \((\mathbf Z/p^d)^\times\) 中的 Teichmüller 子群（阶 \(p-1\)），\(\Gamma=\ker((\mathbf Z/p^d)^\times\to\mathbf F_p^\times)\)。设 \(\ell\equiv1\bmod m,\ \mathfrak l\mid\ell\)。存在唯一的 \(\Delta\)-权 \(\omega^2\) 幂类 \(\beta\in K_d^\times/K_d^{\times M}\)，其野处局部像为零，且其除子模 \(M\) 只在 \(\Delta\mathfrak l\) 上非零，在 \(\sigma_u\mathfrak l\) 的系数为 \(u^{-2}/(p-1)\)。这里和以下均用 \(\xi_d^{m/M}\) 将剩余符号写作 \(\mathbf Z/M\) 中的对数 \(\psi_{\mathfrak r}\)。赋值为 \(M\) 倍的元素先去掉素元的 \(M\) 倍幂再读取其单位符号。

给出高层存在性的论证。底层普通 \(p\) 类群在 \(\omega^{-1},\omega^2\) 两权均为零：前者由 Herbrand 必要方向与 \(B_2\)，后者若非零即给出 Kummer 反射权 \(\omega^{-1}\) 的不分歧扩张，而该权的伪单位由前者及奇单位消失。[底层反射及野处的校正](FERMAT_TRANSFER_OF_TWO_TO_PRIMITIVE_PRIMES_OF_THE_OPPOSITE_SIGN.md#4-在指定导子域中检测外部素本稿推导)

这两项在每个 \(K_d\) 仍为零。令 \(A_d\) 表示普通 \(p\) 类群，令 \(H_d\) 为 Hilbert \(p\) 类域。\(H_d/K_1\) 正规；在 \(p\) 的惯性群同构投到 \(\Gamma\)，因为 \(K_d/K_1\) 在其唯一野素全分歧，\(H_d/K_d\) 不分歧。于是该群是 \(A_d\rtimes\Gamma\)，其阿贝尔化除去野惯性后为 \((A_d)_\Gamma\)。这给出底层的不分歧阿贝尔 \(p\) 扩张，而底层 Hilbert \(p\) 类域本身经基变换已包含于 \(H_d\)。故典范地 \((A_d)_\Gamma\simeq A_1\)，与 \(\Delta\) 作用相容。有限 \(p\) 群在循环 \(p\) 群作用下，余不变群为零即自身为零：约化模 \(p\) 后 \(\gamma-1\) 幂零。由此得到两权的全层消失。[Greenberg，圆分 \(\mathbf Z_p\) 塔的唯一分歧素情形，第 3 章](https://sites.math.washington.edu/~greenber/book.pdf)

所以指定的 \(\omega^2\) 除子可先由主除子模 \(M\) 实现，再对生成元施 \(\Delta\) 幂等元。为进行野修正，注意全局单位和野局部乘法群的 \(\omega^2\) 部分，在 \(p\) 完备化后都是无挠秩 \(|\Gamma|\) 的 \(\mathbf Z_p\) 模。全局秩来自 Dirichlet 单位定理的对数嵌入，实无穷嵌入给正则偶权表示减去平凡表示；局部秩来自深单位对数和局部正规基定理，赋值、主根单位均无 \(\omega^2\) 部分。模 \(p\) 的局部化核为零：核中非平凡单位给出在野处全裂、处处不分歧、Galois 权为 \(\omega^{-1}\) 的循环扩张。故局部化模 \(p\) 同构，并在模 \(p^a\) 时同样同构，可由全局单位校正野处。两个合格选择之差除子为 \(M\) 倍，此 \(\omega^2\) 权的伪单位由全局单位给出（该权无类群），再用野处的单位单射即证唯一性。

在乘法记号下定义
\[
       \widetilde\beta
          =\prod_{\tau\in\Gamma}(\tau^{-1}\beta)^{\chi(\tau)^2},
          \qquad \chi(\sigma_u)=u\bmod M.                              \tag{3}
\]
它在所有 \(g\mathfrak l\) 的赋值都是 \(\chi(g)^{-2}/(p-1)\)，在野处全裂，其余除子为零模 \(M\)。其权现为整个伽罗瓦群上的 \(\chi^2\)，可由重排或上一段的唯一性看出；它等于用同一处 \(\mathfrak l\) 在 \(K_a\) 下的标记作 (3) 后的基变换，因为这些除子和野归一化完全一致。域 \(K_d(\sqrt[M]{\widetilde\beta})/K_d\) 循环且次数恰为 \(M\)，由某颗 \(\ell\) 上素的赋值是 \(p\) 单位即得。改变 \(\mathfrak l\) 只改变其生成元定标。

## 3. 整个精度的转移公式

假定 \(\ell\ne s,\ \operatorname{ord}_\ell(t)=m\)，在 \(\mathfrak l\) 写 \(\bar t=\bar\xi_d^b\)，故 \(p\nmid b\)。令 \(L_{d,a,h}(b)=\psi_{\mathfrak l}(G_{d,s^h}(\xi_d^b))\)。则
\[
   (p-1)\sum_{r\in\mathcal P_{m s^h}}
       b_r\,w_r\,\psi_{\mathfrak r}(\widetilde\beta)
                  =-L_{d,a,h}(b)\pmod {p^a}.                         \tag{4}
\]
为避免在高层丢失 \(p\) 因子，应先对 \(G\) 与仅在 \(\Delta\) 轨道有赋值的 \(\beta\) 用 Hilbert 乘积公式。驯符号按同一符号约定写为
\(v(\beta)\psi(G_{\rm unit})-v(G)\psi(\beta_{\rm unit})\)；由于 \(M\) 为奇数，\(-1\) 没有贡献。输入素的 \(\Delta\) 轨道求和恰得 \(L_{d,a,h}(b)\)，因为 \(\psi_{\sigma_u\mathfrak l}(G)=u^2\psi_{\mathfrak l}(G)\)。在目标素 \(r\)，先对 \(\Delta\) 相加得 \(p-1\) 倍。再对 \(\Gamma\) 相加时，\(b_{\tau\mathfrak r}=\chi(\tau)b_r\bmod M\) 且
\(\psi_{\tau\mathfrak r}(\beta)=\chi(\tau)\psi_{\mathfrak r}(\tau^{-1}\beta)\)，这一步恰给 (3)。野处因 \(\beta\) 已为当地 \(M\) 次幂而无贡献。其余处用 (2)，即得 (4)。选另一颗 \(\mathfrak r\) 时 \(b_r,\psi_{\mathfrak r}(\widetilde\beta)\) 的标量变化抵消。这里的导子域是固定的一个循环域。

若 \(L\not\equiv0\bmod M,\ j=v_p(L)<a\)，至少有一颗实际 \(r\) 满足
\[
        v_p(w_r)+v_p\big(\psi_{\mathfrak r}(\widetilde\beta)\big)
                          \le j.                                      \tag{5}
\]
因而其 Frobenius 阶至少 \(p^{a-j+v_p(w_r)}\)。这允许同时区分素重数及指定导子域的分解程度。

在模 \(p\) 的精度，(1) 和底层移标给 \(L\equiv-b\psi_{\mathfrak l,p}(s)\pmod p\)，右侧读取 \(p\) 次剩余。故若 \(s\) 在输入素处非 \(p\) 次幂，**每个 \(h\ge1\)** 都有一颗 \(r_h\) 使 \(\operatorname{ord}_{r_h}(t)=s^h p^d\)，其重数素于 \(p\)，且在固定的 \(p^a\) 次导子域中惰性。不同 \(h\) 给不同的素。这也说明取 \(a=d\) 时，每个这样的见证均保有全长 \(p^d\) Frobenius。

## 4. 高位的低层修正与实际例

记 \(F_{k,N}(z)=\prod_{j=0}^{p^k-1}\Phi_N(\xi_k^j z)^j,\ F_{0,N}=1\)，为包含所有指标的乘积。设 \(z=\xi_d^b\)。则
\[
 L_{d,a,h}(b)
    =-b\psi_{\mathfrak l}(s)
           -p\psi_{\mathfrak l}(F_{d-1,s^h}(\xi_d^b))\pmod {p^a}.    \tag{6}
\]
事实上，全指标乘积在 \(z\) 处可作循环平移，产生常数项 \(F_{d,N}(1)\) 与 \(\Phi_N(1)^{-b}=s^{-b}\)。前一项由 \(j,-j\) 配对后余下 \(\xi_d^{\varphi(N)\sum_{1\le j\le(m-1)/2}j^2}\) 模 \(M\) 次幂，平方和 \(m(m^2-1)/24\) 被 \(m\) 整除。再除去所有 \(p\mid j\) 的项，它们正是 \(F_{d-1,N}(z)^p\)。这证明修正的符号和精度。

令 \(c=s^{h-1}\)。由 \(\Phi_{s^h}(X)=\Phi_s(X^c)\)，直接重排单位指标得
\[
          L_{d,a,h}(b)=c^{-1}L_{d,a,1}(bc)\pmod {p^a}.
\]
故这个高位障碍对 \(h\) 以 \(\operatorname{ord}_{p^d}(s)\) 为一周期。还能用至多 \(p-1\) 个初值确定全部取值频率。设 \(e=\operatorname{ord}_p(s),\ \gamma=v_p(s^e-1)\)，固定 \(1\le h_0\le e\)。以下省略 \(d,a,b\) 的下标，置
\[
   S=\psi_{\mathfrak l}\!\left(
                 \frac{s}{\Phi_s(\xi_1^{b s^{h_0-1}})}\right),
     \qquad \delta=\min\{a,\gamma+v_p(L_{h_0}+bS)\}.
\]
当 \(h=h_0+ek\) 遍历一个完整周期，\(L_h\) 均匀遍历加法陪集
\[
      L_{h_0}+p^\delta\mathbf Z/p^a,\qquad
      L_{h_0+ek}=s^{-ek}(L_{h_0}+bS)-bS.                            \tag{7}
\]
证明固定 \(b'\bmod p\)，将输入指标从 \(b'\) 改为与它同余的 \(b''\)。把 \(L_{d,a,1}(b')\) 中乘积下标换成 \(k'=j+b'\)，保留的 \(k'\) 恰是 \(k'\not\equiv b'\bmod p\)，依然相同。指数差一律为 \(-(b''-b')\)。这些因子的乘积是 \(s/\Phi_s(\xi_1^{b'})\)：所有因子乘积为 \(s\)，删去的剩余类的乘积由分布关系求出。取 \(b'=b s^{h_0-1}\) 并使用上一式得到 (7)。在模 \(p^a\) 的单位群中 \(s^e\) 生成 \(1+p^\gamma\) 的整个主单位层，若 \(\gamma\ge a\) 则生成平凡群；该事实直接由提升指数得到。故上述陪集中各读数的出现次数相同。若 \(v_p(L_{h_0})<\delta\)，整组的读数赋值固定。否则该组中零读数占 \(p^{-(a-\delta)}\)。

例取 \(p=5,\ d=a=2,\ \ell=2351,\ \bar\xi=1193,\ t=894=\bar\xi^2\)，\(s=2\)。二在 \(\mathbf F_{2351}\) 是 \(25\) 次幂，\(h=1\) 的完整单位指标矩的 \(25\) 次剩余对数却为 \(5\bmod25\)，被删去的低层乘积之对数为四。四组 \(h_0=1,2,3,4\) 分别给 \(S=9,6,24,11\bmod25\)，每组 \(\delta=1\)。只有 \(h\equiv7,10,17,20\bmod20\) 时读数为零。取 \(A=1,B=894\)，则其余十六个剩余类的每个 \(h\) 都在 \(\Phi_{25\cdot2^h}(1,894)\) 中给出一颗重数非 \(25\) 倍、Frobenius 至少为五阶的原始素。这一例的读数全部由 (6) 的第二项提供。

## 5. 精确二倍层的双向性与三倍层的反向分岔

取 \(s=2,\ h=1\)，将 \(t\) 换成 \(-t\) 可互换 \(m\) 与 \(2m\) 两类精确阶。因此 (4)–(6) 也给从一颗 \(2m\) 阶输入素到 \(m\) 阶实际素的同样高位判据。若二是输入素的非 \(p\) 次剩余，在对应的 \(p^d\) 次导子域上可取完全惰性的 \(m\) 阶素。

若改取 \(\ell\) 使 \(t\) 的阶恰为 \(3m\) 且三非 \(p\) 次剩余，则 \(\Phi_m(A,B)\) 与 \(\Phi_{2m}(A,B)\) 中至少有一件含一颗非 \(p\) 倍重数的原始素，且可选该素在由 \(\mathfrak l\) 所定的循环 \(p^d\) 次导子域上惰性。为读出单位，先取精度一。置 \(x=t^{p^{d-1}}\)，在输入处写 \(x=\nu\zeta_p^{b}\)，其中 \(\nu^3=1,\nu\ne1,\ b\ne0\bmod p\)。用符号 \(G_-(x),G_+(x)\) 分别表示
\(\prod_{j=0}^{p-1}(1-\zeta_p^j x)^j,\ \prod_{j=0}^{p-1}(1+\zeta_p^j x)^j\)。令 \(C=\psi(G_-(\nu))\)。由倒数变换 \(G_-(\nu^{-1})\) 的读数为 \(-C\)，因为重排后指数和与平方和都被 \(p\) 整除。又 \(1+z=(1-z^2)/(1-z)\)，故 \(G_+(\nu)\) 的读数为 \(-3C/2\)。移标后得到
\[
       \psi(G_-(x))=C-\tfrac b2\psi(3),\qquad
       \psi(G_+(x))=-3C/2 .
\]
这里 \(1+\nu^p\) 为六次单位根，\((1-\nu^p)^2=-3\nu^p\)。因此 \(3\psi(G_-(x))+2\psi(G_+(x))=-3b\psi(3)/2\ne0\)。对相应的高层单位指标乘积使用 \(1-X\) 或 \(1+X\) 及 §2 的 \(p^d\) 次导子元。(1) 对 \(1-X\) 同样成立，故至少一件的高层读数是模 \(p\) 单位。其非野赋值的支撑分别要求 \(t\) 或 \(-t\) 有精确阶 \(m\)，在唯一标记处承受完整重数。用 (4) 的乘积公式便得全长惰性。三倍层的反向分岔保留了裸层与二倍层两种可能。

一般 \(N=s^h\) 也有一条三选一的反向结论。若 \(\operatorname{ord}_\ell(t)=Nm\) 且 \(s\) 在此非 \(p\) 次剩余，则可给出两个辅助素 \(u_1,u_2\)，使
\[
      \Phi_m(A,B),\qquad \Phi_{u_1m}(A,B),\qquad \Phi_{u_2m}(A,B)
\]
中至少一件有非 \(p\) 倍重数的真正原始素，在同一个 \(p^d\) 次导子域中惰性。两个辅助素都可以避开预先给定的有限集。

事实上令 \(x=t^{p^{d-1}}=\nu\zeta_p^b\bmod\mathfrak l\)，\(\nu\) 有精确阶 \(N,\ b\ne0\)。因
\(\prod_{k\in(\mathbf Z/N)^\times}(1-\nu^{pk})=\Phi_N(1)=s\)，可选单位 \(k\bmod N\) 使 \(\psi_{\mathfrak l,p}(1-\nu^{pk})\ne0\)。用等差数列的素数定理取 \(u_1,u_2\equiv k\bmod N\)，分别为 \(2,3\bmod p\)。这两份 \(G_-(x^{u_i})\) 的底层读数分别是同一个 \(\psi(G_-(\nu^k))\) 减去 \(u_i b\psi(1-\nu^{pk})\)，故至少一个非零。对相应的 \(t^{u_i}\) 使用前段的高精度乘积公式，得到 \(t^{u_i}\) 有精确阶 \(m\) 的惰性素 \(r\)，故 \(t\) 的阶为 \(m\) 或 \(u_i m\)。这里 \(r\ne u_i\)，因为 \(r\equiv1\bmod p,\ u_i\not\equiv1\bmod p\)。因此对 \(t\) 再取 \(u_i\) 次幂保留实际圆分重数。若裸层全部重数都是 \(p\) 倍，上述选择中必有一件新素阶 \(u_i m\) 出现；反复避开先前的 \(u_i\)，便得到无穷多个不同的这种外部素。

## 6. 两颗输入素给出两个全长普通类群因子

设 \(A,B\) 奇偶不同，有两颗 \(\ell_1,\ell_2\in\mathcal P_m\)，此处 \(\mathcal P_m\) 指 \(t\) 的阶恰为 \(m\) 的素。假设 \(\big(\psi_{\mathfrak l_i,p}(j)\big)_{i=1,2;\,j=2,3}\) 可逆。给定正整数 \(h_2,h_3\)，置 \(N_j=j^{h_j}\)，则分别有 \(r_j\in\mathcal P_{mN_j}\) 使两个重数均为 \(p\) 单位，且在两座 §2 的 \(M\) 次导子域中的 Frobenius 列构成 \((\mathbf Z/M)^2\) 的基。事实上 (4) 的右侧矩阵模 \(p\) 来自上述矩阵乘两个非零输入标记。展开两个带权和的行列式选得两颗实际素，其未加权行列式即为模 \(M\) 单位。

令
\[
     T=t^m,\quad H=1-\Phi_{N_2}(T)\Phi_{N_3}(T)/6,\quad
     E_n=K_d(H^{1/p^n}),\quad
     n\ \ge\ a+\max_{i=1,2}v_p(v_{\ell_i}H).
\]
则普通类群除去全部野素类后有满商
\[
     \mathrm{Cl}(E_n)/\langle[\mathfrak P]:\mathfrak P\mid p\rangle
                              \twoheadrightarrow (\mathbf Z/p^a)^2,    \tag{8}
\]
且两颗 \(r_j\) 各有一颗绝对剩余次数一的素，其像组成这个商的基。

确实，在二处若 \(v_2(t)>0\) 有 \(v_2(H)=-1\)，若 \(v_2(t)<0\) 则为 \(m(\varphi(N_2)+\varphi(N_3))v_2(t)-1\)。二在 \(K_d\) 不分歧，所以 \(H\ne0\) 且各二项式有全次数。在 \(\ell_i\) 处 \(T\equiv1\)，故 \(v_{\ell_i}(H)>0\)。对每个当地分支，其分歧指数至少含因子 \(p^{n-v_p(v_{\ell_i}H)}\)，故吸收对应导子域的 \(p^a\) 次驯惯性；在最大不分歧底上所有这些驯枝均循环。其它处原导子域已经不分歧，野处完全分裂。在 \(r_j\) 处 \(\Phi_{N_j}(T)=0\bmod r_j\)，所以 \(H\equiv1\) 并有一次分支。该分支含有原来的完整 Frobenius 向量，两向量的独立性给基变换后的完整群及 (8)。

可让两层同时取无穷多个值而保持 \(n\) 的阈值不变。若 \(h_2,h_3\) 均为 \(1\bmod\operatorname{lcm}(\ell_1-1,\ell_2-1)\)，则 \(H\) 对 \(T\) 在 1 的导数模每个 \(\ell_i\) 为 \(-3/2\)，因为 \(\Phi_N'(1)/\Phi_N(1)=\varphi(N)/2\)。从而 \(v_{\ell_i}(H)=v_{\ell_i}(T-1)\)。当 \(d>1\) 时，输入素来自 \(\Phi_{p^d}\)，须在此层单独取得秩二的假设。

**显式数域。** \(p=5,\ d=a=2,\ A=1,B=2,\ h_2=h_3=1\) 时，
\[
   \Phi_{25}(1,2)=601\cdot1801,\quad
   \Phi_{50}(1,2)=251\cdot4051,\quad
   \Phi_{75}(1,2)=100801\cdot10567201 .
\]
取两个输入处的 \(\bar\xi_2=2\)，模五的源矩阵为
\(\left(\begin{smallmatrix}4&3\\2&1\end{smallmatrix}\right)\)。两处 \(v_\ell(H)=1\)，故 \(n=2\) 即可：在 \(K_2\) 上取 \(H=-12592978038252347501225/2\) 的 \(25\) 次根，得到 \(500\) 次数域，其普通类群除去五上素类后有满商 \(C_{25}^2\)。可明确选取 \(251\) 和 \(10567201\) 上的标记一次素作为这组基。

为核对标记，写 \(\zeta=\xi_1\)，以
\[
 f_{601}(Z)=-5+Z-2Z^3,\qquad f_{1801}(Z)=-6+Z+Z^2-3Z^3
\]
分别生成 \(K_1\) 的两颗源素。各 \(f(\zeta)\) 的绝对范数等于下标的素数，且 \(f(32)\equiv0\bmod\ell\)，正是 \(\zeta=\xi_2^5\) 的指定约化。置 \(\epsilon=(\zeta^{1/2}+\zeta^{-1/2})^4\)。两处的底层导子类均为 \(e_{\omega^2}[f(\zeta)\epsilon^3]\)。事实上取形式变量 \(Z=e^v\)，\(\log(f(e^v)/f(1))\) 的二次系数模五等于
\[
 \frac12\left(\frac{\sum j^2 f_j}{\sum f_j}-
                      \left(\frac{\sum j f_j}{\sum f_j}\right)^2\right)=1
\]
（\(f_j\) 为多项式系数）。这是模 \((\zeta-1)^3\) 的截断形式计算，只涉及可逆分母二；可把 \(v\) 代为 \((\zeta-1)-(\zeta-1)^2/2\)。\(\epsilon\) 的二次系数为 \(4/8\)，故三次幂正好消去它。投影消去常项和一次项；在 \(K_1\) 的 \(\omega^2\) 野幂类只需此二次系数即可判断。§2 的除子和野归一化说明高层导子类模五正是这两件的基变换。

在 \(r\mid\Phi_{jm},\ j=2,3\) 处取 \(\bar\xi_2=2^j\)，分别对两个导子元读取模五剩余。所得四列依 \(r=251,4051,100801,10567201\) 为
\((3,0),(4,1),(3,0),(3,2)\)。第一个及最后一个组成的行列式等于一模五，故在 \(25\) 阶商中给基。在 \(E_n\) 上均取 \(H\) 的根约化为一的那颗素。这里直接使用整数输入，不需要费马反例。[576 组精度与分布关系、120 组三倍层反向、162 项群环赋值及显式 Frobenius 的复算](verify_primitive_cyclotomic_moments_at_prime_power_levels.py)

## 7. 第一情形三条边在不同素数上保留的共同坐标

设 \(p\ge5\) 为素数，本原整数满足 \(a^p+b^p+c^p=0,\ p\nmid abc\)。置 \(T=-a/c\bmod p\)，于是 \(-b/c=1-T\bmod p\)。对素数 \(q\ne p,\ q\not\equiv1\bmod p\)，置 \(f=\operatorname{ord}_p(q)\)、\(e=(q^f-1)/p\)、\(\delta=e\bmod p\)，以下要求 \(\delta\ne0\)。Gras–Quême 定理 3.3 与推论 3.6(i) 已给出三边的权一剩余符号，其注 6.11 讨论用小辅助素检验第一情形。这里以单一 \(T\) 保留三个符号的数值，计算不同 \(q\) 及野处允许集合的交。[Gras–Quême 原文](https://doi.org/10.5802/pmb.a-146)

在 \(\mathbf F_{q^f}\) 选本原 \(p\) 次单位根 \(\eta\)，对 \(t\in\mathbf F_q^\times\) 定义
\[
 \eta^{\kappa_q(t)}=\left[\eta^{-1}\prod_{u=1}^{p-1}
       \left(\frac{t-\eta^u}{t-\eta^{-u}}\right)^{e_u}\right]^e,
 \qquad e_u\equiv-u^{-1}\pmod p .
\]
右端在 \(\mu_p\) 中。替换 \(\eta\) 为 \(\eta^v\) 后，重排指标使右端取原值的 \(v\) 次幂，故 \(\kappa_q(t)\) 无关于选择。取所有 \(t,w\in\mathbf F_q^\times\) 满足 \(t^p+w^p=1\)，记 \(S_q\subseteq\mathbf F_p\setminus\{0,1\}\) 为下列三式对其中某一对同时成立的 \(T\) 的集合：
\[
 \kappa_q(t)=\delta\frac{1+T}{1-T},\qquad
 \kappa_q(w)=\delta\frac{2-T}{T},\qquad
 \kappa_q(-t/w)=\delta(1-2T).                                      \tag{9}
\]
真实 \(T\) 满足
\[
 T\in W_p\cap\bigcap_q S_q,\qquad
 W_p=\{u\ne0,1:\ u^p+(1-u)^p\equiv1\bmod p^2\}.                    \tag{10}
\]
在 \(W_p\) 内可任取 \(u\) 的整数提升，因为单位变动 \(p\) 倍不改变其 \(p\) 次幂模 \(p^2\)。

**符号与端点。** 对有理比 \(x=-a/c\) 写 \(R(x)=(x-\zeta)/(x-\zeta^{-1})\)，其中 \(\zeta=\zeta_p\)。费马分解中 \(-a-\zeta^u c\) 在全部有限素上理想赋值被 \(p\) 整除，因为其在野处是单位，且不同因子在野外互素。权一类群为零并取负单位部分，故 \(R(x)^{\sum e_u\sigma_u}=\zeta^h z^p\)。在模 \((\zeta-1)^2\) 下展开，得 \(h=2/(1-T)\bmod p\)；这里 \(\sum ue_u=1\bmod p\)。归一化的 \(\zeta^{-1}\) 给第一行。若 \(q\mid a\) 或 \(q\mid c\)，归一化相位分别为 \(1,-1\)，而 \((1+T)/(1-T)\) 两者均取不到；因 \(\delta\ne0\) 得到矛盾。交换 \(a,b\) 还可排除 \(q\mid b\)。故实际比值 \(t=-a/c,\ w=-b/c\bmod q\) 有定义。对 \(-b/c\) 与 \(-a/b\) 分别代入 \(1-T\) 和 \(-T/(1-T)\) 即得另两行。费马等式在 \(\mathbf Q_p\) 中给 \((-a/c)^p+(-b/c)^p=1\)，独立给出 (10) 的野处条件。[权一投影与有限端点的证明，§1](PRIMITIVE_CYCLOTOMIC_FACTORS_WITH_A_FIXED_P_PART_OF_THE_ORDER.md)

**有限证书。** 因 \((p,q-1)=1\)，对每一个 \(t\ne0,1\) 只有一个 \(w=(1-t^p)^{1/p}\)。若 \(k=\kappa_q(t)\)，第一行迫使 \(T=(k-\delta)/(k+\delta)\)；\(k=-\delta\) 无解。下表给出逐个 \(t\) 穷尽三行的结果。

| \(p\) | \(q\) | \(f\) | \(\delta\) | \(S_q\) | \(W_p\cap S_q\) |
|---:|---:|---:|---:|---|---|
| 19 | 11 | 3 | 13 | \(2,10,18\) | \(\varnothing\) |
| 19 | 43 | 9 | 2 | \(8,12\) | \(8,12\) |
| 59 | 503 | 58 | 47 | \(4,15,21,39,45,56\) | \(4,15,21,39,45,56\) |
| 59 | 1823 | 29 | 32 | \(5,12,16,44,48,55\) | \(5,12,16,44,48,55\) |
| 79 | 103 | 6 | 65 | \(5,16,21,59,64,75\) | \(\varnothing\) |
| 79 | 181 | 3 | 10 | \(24,56\) | \(24,56\) |
| 79 | 3559 | 39 | 43 | \(12,33,37,43,47,68\) | \(12,33,37,43,47,68\) |

\(W_{19}=\{8,12\}\)。对非正则素数 \(p=59\)，表中 \(q=503,1823\) 各保留一个六点轨道，两者不交，其并恰是全部十二个野根。对 \(p=79\)，\(q=181,3559\) 分别保留两个、六个野根，两者不交，其并恰是 \(W_{79}\)。在这两例中，每颗辅助素单独连同野处仍保留解，两颗联合便排除全部。计算以整个 \(\mathbf F_q[X]/\Phi_p(X)\) 中的乘积逐一验证，亦在单个次数 \(f\) 的分量按 Frobenius 轨道求和交叉验证。这些小指数早已落入经典计算的范围。一般指数的判据仍需找到使 (10) 为空的辅助素。[精确复算](verify_first_case_three_reciprocity_symbols.py) · [Buhler 等的历史计算](https://www.sciencedirect.com/science/article/pii/S0747717199910118)

