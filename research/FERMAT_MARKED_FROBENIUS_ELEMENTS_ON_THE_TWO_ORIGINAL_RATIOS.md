# 三颗有向原素在两个坐标比根域中生成的子群

取 \(p\ge5\) 的本原非零整数费马点，记 \(a_a=a,a_b=b,a_c=c\)，\(V=a^{2p}+a^pb^p+b^{2p}\)，沿用 \(p\nmid V\)。放 \(D_i=a_j^2+a_ja_k+a_k^2\)，其中 \((i,j,k)\) 按 \((a,b,c)\) 循环排列；令 \(S=a+b+c\)，\(g_0=\gcd(S,ab+bc+ca)>0\)，\(U_i=D_i/g_0\)。已证每个 \(U_i>1\)，三者支撑互斥，每颗 \(q\mid U_i\) 都有 \(q\equiv1\bmod 3p\)，\(v_q(U_i)=v_q(V)=d_q\)。三条相邻坐标比中，恰有一条 \(a_j/a_k\) 的剩余阶为三，另两条为 \(3p\)。可在每个标签选一颗满足 \(\lambda_q+v_p(d_q)\le H_i=v_p(U_i-1)\) 的素，其中 \(\lambda_q=v_p(q-1)\)。且至少两种标签可分别取到统一界 \(H=v_p(S)+\max_{j\ne k}v_p(a_j-a_k)\)，其中至少一颗还可将 \(H\) 换为 \(s=v_p(S)\)。下文不假定三种标签都可取到统一界。[原素存在及层界，§5](FERMAT_FROBENIUS_AT_THE_ACTUAL_SYMMETRIC_NORM_PRIMES.md)

固定相容的 \(\zeta_{p^n}\)，\(\omega^2+\omega+1=0\)，写
\[
 K=\mathbb Q(\omega,\zeta_p),\quad \rho_1=a/b,\quad\rho_2=b/c,\quad
 C_n=K(\mu_{p^n},\rho_1^{1/p^n},\rho_2^{1/p^n}).
\]
这是原对称范数稿式 (5) 的子域。取任意相容的两套坐标比根。在 \(C_n/K\) 中，每颗上述 \(q\) 都不分歧，因为 \(q\nmid 3pabc\)。

**定理【本稿推导】。** 对每个所选 \(q_i\mid U_i\)，在 \(K\) 取满足 \(\zeta_p\equiv-(a_j+a_k)/a_i\bmod\mathfrak q_i\) 的上素。令 \(g_i\) 是其在 \(C_n/K\) 的任一算术 Frobenius，写 \(\lambda_i=v_p(q_i-1)\)。对两个不同标签，
\[
         \operatorname{ord}[g_i,g_j]
             =p^{\max(0,n+1-\lambda_i-\lambda_j)}.                     \tag{1}
\]
在 \(n\ge\max(\lambda_i,\lambda_j)\) 时，这两颗素所生成的群还含一个固定 \(\mu_{p^n}\) 的元素，阶恰为 \(p^{n+1-\max(\lambda_i,\lambda_j)}\)。故两颗浅素在 \(n=H\) 已给非平凡平移，在 \(n\ge2H\) 必不交换；后者也可改成 \(n\ge H+s\)（取一颗满足较小界的浅素，再配另一种标签的浅素）。

三标签各取一颗，设 \(\Lambda=\max_i\lambda_i\)。在 \(n\ge\Lambda\) 时，三颗素的 Frobenius 所生成的群包含
\[
 p^{\Lambda-1}(\mathbf Z/p^n)^2\rtimes
 ((1+p^\Lambda\mathbf Z_p)\bmod p^n).                                \tag{2}
\]
平移群的两个分量是两个坐标比的根；乘法分量对二者同时作标量乘法。对相容的各级 Frobenius，逆极限中的闭生成群包含 \(p^{\Lambda-1}\mathbf Z_p^2\rtimes(1+p^\Lambda\mathbf Z_p)\)。所以在自然的仿射坐标中其指数至多 \(p^{3(\Lambda-1)}\)，这里比较的是 \(\mathbf Z_p^2\rtimes(1+p\mathbf Z_p)\)。

## 1. 选定上素后，三条局部相位都是定值

写 \(r=a_j/a_k\bmod q_i\)，则 \(r^2+r+1=0\)。两个非零 \(p\) 相位相反，故 \(- (a_j+a_k)/a_i=r^2a_k/a_i\) 是本原 \(p\) 次单位根（\(a_i/a_k\) 的三次单位根部分为 \(r^2\)，由原方程模 \(q_i\) 取 \(p\) 次幂得到）。这唯一确定 \(\mathbb Q(\mu_p)\) 的上素；在 \(K\) 可任选其上的两颗素之一，剩余域仍为 \(\mathbf F_{q_i}\)。在相应的完备域 \(K_{\mathfrak q_i}=\mathbb Q_{q_i}\) 中，坐标比与 \(\zeta_p\) 的关系是
\[
 \rho_l/\zeta_p^{\kappa_{il}}\in\mathbf Q_{q_i}^{\times p^n}
 \quad(l=1,2;\ n\ge1),\quad
 \kappa_a=(-1,0),\quad \kappa_b=(1,-1),\quad \kappa_c=(0,1).         \tag{3}
\]
事实上它们的剩余值只差一个三次单位根，而三次单位根和 \(q_i\) 进主单位均可开任意 \(p\) 次根。例如在标签 \(c\) 有 \(a/b=r,\ b/c=r\zeta_p\) 于剩余域，其余两行按循环置换得到。特别 \(m=ab/c^2=\rho_1\rho_2^2\) 的三个相位依次为 \(-1,-1,2\)。

## 2. 半直积中的 Frobenius 及其交换子

若自同构使 \(\zeta_{p^n}\mapsto\zeta_{p^n}^{u}\)，并使第 \(l\) 个根乘上 \(\zeta_{p^n}^{t_l}\)，就将它写成 \((u,t)\)。乘法为 \((u,t)(v,w)=(uv,t+uw)\)。由 (3)，在选定的局部嵌入中，每个坐标根等于 \(\mathbf Q_{q_i}\) 中的元素乘 \(\zeta_{p^{n+1}}^{\kappa_{il}+p z_{il}}\)。在这个临时用来表示根的局部不分歧扩张中，算术 Frobenius 对单位根取 \(q_i\) 次方。限制回 \(C_n\) 给
\[
            g_i=(q_i,t_i),\qquad
        t_i=\frac{q_i-1}{p}\, (\kappa_i+p z_i)\pmod{p^n},              \tag{4}
\]
其中 \(z_i\) 为某个整数向量。这里的 \(q_i\) 在乘法分量约去模 \(p^n\)，在式 (4) 的商中先用有理整数，再约化。改变 \(C_n\) 中的上素或根的选择只影响较高项；若改动一开始指定的 \(\zeta_p\) 标签，上式的首向量也需相应改变。

采用 \([g_i,g_j]=g_ig_jg_i^{-1}g_j^{-1}\)。它是纯平移，其向量为
\[
       (q_i-1)t_j-(q_j-1)t_i
         =\frac{(q_i-1)(q_j-1)}p
                    (\kappa_j-\kappa_i+p(z_j-z_i))\bmod p^n .
\]
不同标签的差模 \(p\) 非零，故得到 (1)，包括它恰为恒等的层。定理的浅素选择如下：先取一颗界 \(s\) 的实现素，再在界 \(H\) 的至少两个标签中取与其标签不同的一颗。

## 3. 在同一层对齐圆分作用

取两个或三个标签，记其 \(\lambda_i\) 的最大值为 \(\Lambda\le n\)。置 \(Q=1+p^\Lambda\)。因 \(p\) 为奇数，\(q_i\) 在模 \(p^{n+1}\) 的单位群中生成 \((1+p^{\lambda_i}\mathbf Z_p)\bmod p^{n+1}\)，可取非负整数 \(b_i\) 使 \(q_i^{b_i}\equiv Q\bmod p^{n+1}\)。用 (4) 及几何和，有
\[
               g_i^{b_i}=(Q,p^{\Lambda-1}(\kappa_i+p z_i))
                    \quad\bmod p^n .
\]
多校准的一位保证除以 \(p\) 后仍有完整的模 \(p^n\) 精度。在同层做 \(g_j^{b_j}(g_i^{b_i})^{-1}\)，即得阶 \(p^{n+1-\Lambda}\) 的纯平移。取三标签时可用两条差向量 \((2,-1),(1,1)\)，行列式为三。较高的 \(pz_i\) 不影响可逆性，故其张成的平移群恰为 \(p^{\Lambda-1}(\mathbf Z/p^n)^2\)。再减掉任一 \(g_i^{b_i}\) 的平移项便得到 \((Q,0)\)，证明 (2)。逆极限中可用 \(b_i=\log(1+p^\Lambda)/\log q_i\in\mathbf Z_p\)；亦可从各层有限结论和闭子群的紧性直接得到所述包含关系。

在 \(p=5,n=2\) 时，复算在有限剩余域中开出相容单位根，对同一 CRT 三元组 \((185731,178182,201315)\) 在 \(q=31,151,61\) 的三个不同标签直接检验 (4)。该组整数仅满足指定的局部方程。另对六种根选择及 \(1\le n\le6\) 逐项计算了 138 个交换子与对齐后的生成元，并核对下节的额外范数素。[有向素和仿射群的精确复算](verify_fermat_marked_frobenius_on_original_ratios.py)

## 4. 有向理想的主元与相消

考虑标签 \(c\)，其余情况循环置换。记 \(K'=\mathbb Q(\zeta_p)\)，
\[
     L_c=a+b+c\zeta_p,\quad
     \delta_{bc}=b^2+bc\zeta_p+c^2\zeta_p^2,\quad
     \delta_{ca}=c^2+ca\zeta_p+a^2\zeta_p^2.
\]
在 \(K'\) 中，两个主理想 \((\delta_{bc}),(\bar\delta_{ca})\) 的最大公因理想恰为
\[
         I_c=(U_c,L_c)=\prod_{q\mid U_c}\mathfrak q(q)^{d_q},
             \qquad \mathcal O_{K'}/I_c\simeq\mathbf Z/U_c\mathbf Z.   \tag{5}
\]
确实，二项的有理范数分别为 \(V/D_a,V/D_b\)，各素支撑的剩余阶为 \(3p\)，其上各只有一个零素，重数为 \(d_q\)。同时为零，需要 \(b/c,c/a\) 的 \(p\) 部分相反，因而 \(a/b\) 的 \(p\) 部分为零，恰为此标签。代数上，两项 \(\delta_{bc},\zeta_p^2\bar\delta_{ca}\) 的差为 \((b-a)L_c\)，将 \(c\zeta_p=-(a+b)\) 代入，两项同为 \(D_c\)。在所选 \(q\)，\(b-a\) 是单位，故 \(L_c\) 具有至少 \(d_q\) 的赋值。其余同一有理素的上素都不使 \(L_c\) 消失，因为它关于 \(\zeta_p\) 是线性的。由 \(q\) 完全分裂及中国剩余定理，得到 (5)，其约化映射送 \(\zeta_p\) 至 \(-(a+b)/c\bmod U_c\)。

在这些有向素上，\(v_{\mathfrak q(q)}(L_c)\) 精确是 \(d_q\)（\(p\equiv5\bmod6\)）或 \(2d_q\)（\(p\equiv1\bmod6\)）。这是因为
\[
      N_{K'/\mathbb Q}(L_c)=((a+b)^p-a^p-b^p)/S
\]
且 \(q\nmid S\)，否则 \(\zeta_p\) 的指定剩余为一。对于 \(X=a/b\)，函数 \((1+X)^p-X^p-1\) 在本原三次根 \(r\) 为零。在 \(p\equiv5\bmod6\) 时，一阶导数在那里是 \(p(r^2-r)\)；在 \(p\equiv1\bmod6\) 时一阶导数为零，二阶导数是 \(p(p-1)((1+r)^{p-2}-r^{p-2})=p(p-1)\)。其中用 \(1+r=-r^2\)。这些首项在 \(q>p\) 均为单位，二阶系数再除以二亦为单位。本原三次根在 \(\mathbf Q_q\) 作唯一提升，故 \(v_q(X-r)=v_q(D_c)=d_q\)，得所称精度。

不过 \((L_c)\) 可有 \(V\) 以外的素因子。其局部方程只要求 \(x+y=x^p+y^p=1\)，其中 \(x=a/(a+b),y=b/(a+b)\)，而 \(m/\zeta_p^2\equiv xy\)。例如 \(p=11,q=2707\)，取模 \(q\) 的 \((a,b,c)=(644,2064,1230)\) 和 \(\zeta_p=1085\)。原费马等式与 \(L_c=0\) 都成立，\(V\ne0\)，而 \((xy)^{246}=79^{246}=596\ne1\)。这个局部例说明，以 \((L_c)\) 替换 (5) 会引入有非平凡剩余符号的额外素。

还有一个发生在原大底域内部的相消。令 \(M_n,N_n\) 同原对称范数稿 (5)，并使用该稿的 \(p\ge11\) 前提及相应层范围。取任意 \(q\mid U_i\) 和 §1 标定的 \(K\) 上素 \(\mathfrak q\)。在 \(M_n\) 的每个上素，由 (3) 和该稿的 \(P/T\) 公式，三个根式 \(\rho_1,\rho_2,P\) 分别等价于固定的 \(\zeta_p^{k}\) 模当地 \(p^n\) 次幂；\(P\) 的正负由已选 \(\omega\) 侧确定。\(v_q(T)=7d_q\) 使 \(\mathcal A_q=(\mathfrak q^{d_q}\mathcal O_{M_n})^{1/p^n}\) 成为整理想。这一整根理想在 \(N_n/M_n\) 的三个 Artin 像全为一。事实上若 \(e,f,g\) 为 \(M_n/K\) 在 \(\mathfrak q\) 的分解数据，其在任一列的 Artin 值为 \(\zeta_p\) 的下列次幂：
\[
          k\,g\,\frac{e d_q}{p^n}\frac{q^f-1}{p^n}
           =k\,\frac{[M_n:K]d_q}{p^{2n}}\frac{q^f-1}{f}.
\]
这里 \(M_n/K\) 为 Galois 扩张，且 \(v_p((q^f-1)/f)=\lambda_q\)。有 \(p^{3n-1}\mid[M_n:K]\)：原稿的 \(L,U_0\) 满足 \(v_p(L)=1,\ v_p(U_0)=0,\ U_0\equiv1+p\bmod p^2\)，两者在 \(\mathbb Q^\times/\mathbb Q^{\times p}\) 独立，升至阿贝尔域 \(K(\mu_{p^n})\) 仍独立（非 \(p\) 次幂有理数的实 \(p\) 次根生成非正规次数 \(p\) 子域）。故它们的 \(p^n\) 次根给次数 \(p^{2n}\)，再乘圆分次数 \(p^{n-1}\)。上述总指数的 \(p\) 赋值至少 \(n-1+\lambda_q\ge n\)。可见个别上素的非零读数，在同一底域先把整组分歧赋值除去 \(p^n\) 后仍会相消。(1)–(2) 读取带原素选定的各个 Frobenius，尚未使单个非零类成为主理想。[大底域与单素的三个 Artin 值，§6](FERMAT_FROBENIUS_AT_THE_ACTUAL_SYMMETRIC_NORM_PRIMES.md)
