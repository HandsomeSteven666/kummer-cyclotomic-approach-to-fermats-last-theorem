# 由全部 Lerch 区间得到一个圆分域中的不分歧扩张秩

**定理【本稿推导】。** 设 \(p\) 是假想第一情形反例的素指数，\(S\) 为上一稿定理 1 允许的整数窗口，且 \(S\to\infty\)。可取 \(S\asymp(\log p/\log\log p)^{1/3}\)；若轨道中有固定阶 \(d\) 的成员，可取 \(S\asymp_d\sqrt{\log p}\)。以下结论使用这两种选择之一。固定 \(0<\alpha\le1\)，令
\[
  M=\operatorname{lcm}\{1\le m\le S:\text{\(m\) 的全部素因子至多为 }S^\alpha\},
  \qquad K=\mathbf Q(\zeta_{pM}).
\]
则 \(K\) 有一个初等阿贝尔 \(p\) 扩张，在所有有限素处不分歧，且在 \(p\) 上每一处完全分裂。其秩至少为
\[
       \left(\frac{\rho(1/\alpha)}{4\zeta(2)^2}+o_\alpha(1)\right)S^2,
       \qquad \log M=O_\alpha(S^\alpha).                               \tag{1}
\]
\(\rho\) 是 Dickman 函数；每个固定 \(\alpha>0\) 时系数为正。相应的类群模 \(p\) 商在复共轭下属于负部。这里计数的是独立的循环扩张；单个类的高 \(p\) 次阶不会增加这个秩。[全区间的共同消失](FIRST_CASE_ALL_LERCH_INTERVALS_IN_A_GROWING_WINDOW.md)

## 1. 每个小导子提供哪些根式

固定 \(3\le m\le S\)，取 \(F_m=\mathbf Q(\zeta_m)^+\)。由全部 Lerch 区间消失，有限对数 \(\sum_{j=1}^{p-1}X^j/j\) 在所有 \(m\) 次根上消失。确切地，其模 \(X^m-1\) 的 \(X^{[-kp]_m}\) 系数为相应区间和除以 \(m\)，由 \(j=mi-kp\) 得出。若 \(\xi\ne1\) 是其中一根的同阶提升，则在非分歧 \(p\) 进域中 \(v=1-\xi\) 满足 \(v^p=\sigma_p(v)\bmod p^2\)。在 Teichmüller 分解 \(v=[\bar v](1+pa)\) 上比较，得 \(p\mid a\)，所以 \(v\) 当地是 \(p\) 次幂。结论在所有 \(p\) 上素成立。[逐单位的局部等价](FIRST_CASE_LERCH_EXTENSIONS_AND_CLASS_CHARACTERS.md)

置 \(b_a=(1-\zeta_m^a)(1-\zeta_m^{-a})\)，取 \(a\in U_m\)。使用全部比值 \(b_a/b_b\) 生成的群 \(C_m\)。它们在 \(F_m\) 中均是全局单位：若 \(m\) 非素幂，各因子是单位；若 \(m\) 为素幂，则所有分子分母在唯一导子素的赋值相同。它们在 \(p\) 上各处均可开 \(p\) 次根，由上段及二次扩张的范数得到实域的断言。每个共轭的对数绝对值均为 \(O(\log m)\)，因为 \(4/m\le|1-\zeta_m^a|\le2\)。

在 \(\mathbf C\) 上，\(C_m\) 的对数表示包含每个导子**恰为 \(m\)** 的偶字符 \(\theta\) 的分量。事实上 \(m>1\) 时这类字符非平凡，取 \(z\uparrow1\)，将 \(\log|1-z\zeta_m^a|\) 按幂级数展开，再作本原 Gauss 和，得
\[
  \sum_{a\in U_m}\bar\theta(a)\log|1-\zeta_m^a|
                    =-\tau(\bar\theta)L(1,\theta)\ne0 .
\]
取比值只去掉平凡分量。使用的是 Dirichlet 非平凡字符在一处的非消失和本原 Gauss 和；该步可在实对数空间进行。[Mathlib 的 Dirichlet 非消失定理](https://leanprover-community.github.io/mathlib4_docs/Mathlib/NumberTheory/LSeries/Nonvanishing.html#DirichletCharacter.LFunction_apply_one_ne_zero) · [本原偶字符的对数公式及独立复核，§6](FIRST_CASE_ACTUAL_DERIVATIVES_AND_GROWING_LERCH_CONDUCTORS.md)

还须验证此独立性约化到特征 \(p\) 后保持。实域中非挠单位 \(w\) 的对数嵌入向量的最大绝对坐标至少为 \(c=(\log2)/2\)，否则每个实共轭都满足 \(|(w')^2-1|<1\)，非零整数范数小于一。取有限生成集中的 \(r\) 个独立比值张成 \(C_m\) 的实对数空间，\(r\le\varphi(m)/2\)。它们的对数平行体在该空间半径 \(O(r\log m)\) 的最大范数球内。所有单位在此空间中的格点两两相距至少 \(c\)（忽略挠元 \(\pm1\)），打包半径 \(c/2\) 的球给平行体内至多 \((1+C r\log m)^r\) 个格点。故 \(C_m\) 在全体单位中相对于其饱和群的指数的对数为 \(O(m\log(2m))<\log p\)，对整个选定窗口内的 \(m\) 以及充分大的 \(p\) 一致成立。

因此 \(C_m/C_m^p\) 单射进 \(F_m^\times/F_m^{\times p}\)，忽略奇素 \(p\) 上无影响的符号。又 \(p\nmid\varphi(m)\)，在含字符值的非分歧 \(p\) 进整数环上用字符幂等元，对自由格取直和因子后约化。其秩等于特征零时的秩，从而每个上述本原偶字符至少提供一维。这个饱和步骤保证了真实的模 \(p\) 独立性。

## 2. 在一个域中合并

所有 \(m\mid M\) 的扩张 \(K/F_m\) 次数都素于 \(p\)：\(M\) 的素因子至多 \(S<p\)，故 \(p\nmid\varphi(M)\)。由范数和限制的合成，上述各分量注入 \(K^\times/K^{\times p}\)。群 \(\operatorname{Gal}(K/\mathbf Q)\) 的阶素于 \(p\)，而不同本原导子的字符提升到此群后仍不同。在分裂域按字符分量求和，至少得到下列维数，且标量扩张不改变原来的总维数，
\[
    \sum_{\substack{3\le m\le S\\P^+(m)\le S^\alpha}}
                \#\{\text{导子为 \(m\) 的本原偶字符}\}.                   \tag{2}
\]
这里 \(P^+(m)\) 为最大素因子。这些单位的 \(p\) 次根在含 \(\mu_p\) 的 \(K\) 上给初等阿贝尔 Kummer 扩张。它们在 \(p\) 上已经当地可开根；在剩余特征非 \(p\) 的地方，单位的 \(p\) 次根扩张不分歧（先在非分歧扩张中开出剩余根，再用 Hensel 引理）。复共轭固定实根式类并在 \(\mu_p\) 上取逆，所以在所得 Galois 群上作负一。类域论给普通类群的同秩负部商。

## 3. 计算独立分量数与辅助导子大小

用 \(P_*(m)\) 记本原字符总数。单位群字符由其本原导子唯一确定，故 \(P_*=\mu*\varphi=\mu*\mu*\operatorname{id}\)。本原偶数减本原奇数的差为
\(\mu(m)+\mathbf1_{2\mid m}\mu(m/2)\)：全体模 \(n\) 字符在 \(-1\) 的和只在 \(n=1,2\) 各给一，再作 Möbius 反演。于是 (2) 与光滑模数上 \(P_*\) 总和的一半相差 \(O(S)\)。

对每个固定正整数 \(c\)，Dickman 定理给
\[
 S^{-2}\!\!\sum_{\substack{h\le S/c\\P^+(h)\le S^\alpha}}h
                   \longrightarrow \frac{\rho(1/\alpha)}{2c^2}.
\]
约定 \(h=1\) 计入。事实上对每个固定 \(0<v\le1/c\)，\(\Psi(vS,S^\alpha)/(vS)\to\rho(1/\alpha)\)，由固定参数定理、单调性和 \(\rho\) 的连续性即可夹逼。再以部分求和或有界收敛得到上式。展开双卷积，令 \(c=ij\)；固定 \(i,j\) 最终也光滑，内和归一后由 \(O(1/(i^2j^2))\) 控制。绝对可和的控制序列容许交换极限，得到光滑模数上 \(P_*\) 总和为
\[
      \big(\rho(1/\alpha)/(2\zeta(2)^2)+o_\alpha(1)\big)S^2 .
\]
这就证明 (1) 的系数。最后，对每个素数 \(q\le S^\alpha\)，进入最小公倍数的最大幂不超过 \(S\)，故 \(\log M\le\pi(S^\alpha)\log S=O_\alpha(S^\alpha)\)。[Dickman 固定参数定理，Granville 综述第 2 页](https://math.utoledo.edu/~codenth/Spring_13/3200/NT-books/Smooth_Numbers-Computational_Number_Theory_and_Beyond-Granville.pdf#page=2)

特别地，可对任意固定 \(\epsilon>0\) 使 \(\log M=O_\epsilon((\log p)^\epsilon)\)，而分别保留 \(\gg_\epsilon(\log p/\log\log p)^{2/3}\) 的一般秩下界，或 \(\gg_{d,\epsilon}\log p\) 的固定阶下界。对导子 \(3\) 至 \(80\) 直接枚举乘性字符，逐模数复核了 (2) 的计数及奇偶差，合计 600 个本原偶字符。这是对假想原点产生的类群的必要条件。现有证明尚未给出与这两个下界冲突的同域上界。[逐导子的精确复算](verify_first_case_lerch_character_windows.py)

## 4. 在原素上直接检验一批 Lucas 同余

同一窗口还有一个不必计算大圆分域类数的推论。对充分大的假想 \(p\)，每个 \(m\le S\) 的 \(F_m\) 中**每个单位**都在每个 \(p\) 上素处是 \(p\) 次幂。证明时，把 \(f\mid m\) 的各群 \(C_f\) 同时放入 \(F_m\)。任一非平凡偶字符都来自其准确导子的本原偶字符，已由第 1 节检出。所生成的实对数空间因而达到全部 \(\varphi(m)/2-1\) 维（\(m\ge3\)）。这些生成元的各共轭仍有 \(O(\log m)\) 的对数上界，同一打包论证给全单位群中的指数小于 \(p\)，符号在奇素处可开根。所有生成元已经当地可开根，指数与 \(p\) 互素，就给出全体单位的断言。对 \(m=1,2\) 直接用有理单位。

具体地，设 \(a\in\mathbf Z,\ b\in\{1,-1\}\)，\(D=a^2-4b>0\) 不是平方，\(\mathbf Q(\sqrt D)\) 的基本判别式 \(f\le S\)，且 \(p\nmid D\)。定义整递推
\[
 U_0=0,\qquad U_1=1,\qquad U_{k+2}=aU_{k+1}-bU_k .
\]
则原素必须同时满足
\[
                 p^2\mid U_{\,p-(D/p)}\qquad\text{对每组上述 }a,b .       \tag{3}
\]
事实上，\(\mathbf Q(\sqrt D)\subset F_f\)，且 \(\lambda=(a+\sqrt D)/2\) 的范数为 \(b\)，是全局单位。令 \(z=\lambda/\bar\lambda\)。当地可开根给 \(z^p=\sigma_p(z)\bmod p^2\)，算术 Frobenius 在二次域上的作用给 \(\sigma_p(z)=z^{(D/p)}\)。因此 \(\lambda^k-\bar\lambda^k=0\bmod p^2\)，\(k=p-(D/p)\)。分母 \(\lambda-\bar\lambda=\sqrt D\) 为当地单位，用 Lucas 公式便得 (3)。整数的同余可由非分歧扩张中读回。特别地，\(b=-1,\ 1\le a\le\sqrt{S-4}\) 全部适用，\(a=1\) 给 Fibonacci 数列。取一项模 \(p^2\) 的非零值即可排除该第一情形指数。公式比较在次数二的剩余代数与独立的模 \(p^2\) 矩阵递推中均可直接复核。
