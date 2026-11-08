# 第一情形的双侧字符秩与反射差

令 \(K=\mathbb Q(\zeta_p)\)，\(p\ge7\)，\(F=K^+\)，\(\lambda=(1-\zeta_p)\)。写 \(\chi_j(\sigma_a)=a^j\)。定义

\[
r_j=\dim_{\mathbb F_p}\big(\mathrm{Cl}(K)/p\mathrm{Cl}(K)\big)_{\chi_j},
\qquad \Delta_k=r_{p-k}-r_k\quad(2\le k\le p-3,\ k\text{ 偶}).
\]

本页证明 \(\Delta_k\in\{0,1\}\)，并在假想第一情形反例下给出每个偶数同余类里的双侧必要条件。对 FIRST_CASE_CONGRUENCE_SPECTRUM.md 中任何合法的 \(2s,c,K_0\)（这里 \(K_0\) 表示所选陪集数），每个偶剩余类 \(b\bmod 2s\) 都满足

\[
\#\{k\equiv b:\Delta_k=1\}\ge cK_0,\qquad
\#\{k\equiv b:\Delta_k=0\}\ge cK_0. \tag{1}
\]

对满足 \(p\nmid h_F\) 的素数，第二个下界也是该类中 Bernoulli 正则指标数的下界。这里该解释明确采用 Herbrand–Ribet 定理。式 (1) 本身只用类域论、Kummer 对偶、单位定理及既有极点和圆分域基础。

## 1. 全局伪单位的两个精确局部维数

设 \(Y\subset K^\times/K^{\times p}\) 为所有有限素理想赋值均为 \(p\) 倍数的类。把 \((a)=\mathfrak a^p\) 送到 \([\mathfrak a]\)，得 Galois 等变正合列

\[
0\longrightarrow \mathcal O_K^\times/\mathcal O_K^{\times p}
\longrightarrow Y\longrightarrow \mathrm{Cl}(K)[p]\longrightarrow0.
\]

其满射来自 \(p\) 阶类的定义。对一个 \(p\) 初等特征分量，\(\mathrm{Cl}(K)[p]\) 与 \(\mathrm{Cl}(K)/p\mathrm{Cl}(K)\) 有同维数，可先按 \(\mathbb Z_p[G]\) 的 Teichmüller 幂等元分解，再在有限阿贝尔 \(p\) 群上比较核与余核。Dirichlet 单位定理的对数嵌入给出单位自由部分在 \(G/\langle-1\rangle\) 的正则表示去掉平凡分量。因此每个非平凡偶字符贡献一维，奇字符只可能来自单位根的 \(\chi_1\)。这里也可在特征零先取幂等元，再将相应自由 \(\mathbb Z_p\) 格约化。

写 \(V=\operatorname{loc}_\lambda(Y)\)。局部化核恰是全局处处不分歧的指数 \(p\) 扩张的 Kummer 根式。一个核内元素在 \(\lambda\) 已是局部 \(p\) 次方，在其他有限素处可取单位代表，故不分歧。反向，任何处处不分歧的 Kummer 扩张的根式在所有有限素处赋值均为 \(p\) 倍数。并且 \(\lambda\) 是主理想，它在 Hilbert 类域中完全分裂，故根式在 \(K_\lambda\) 中已是 \(p\) 次方。Artin 对应及 Kummer 对偶给

\[
\ker(\operatorname{loc}_\lambda|_Y)
\simeq\operatorname{Hom}(\mathrm{Cl}(K)/p\mathrm{Cl}(K),\mu_p)
\]

作为带 Galois 作用的模。目标 \(\mu_p\) 有字符 \(\chi_1\)，所以对偶把 \(\chi_j\) 换成 \(\chi_{1-j}\)。于是

\[
\dim V_{\chi_k}=1+r_k-r_{p-k}=1-\Delta_k,\qquad
\dim V_{\chi_{p-k}}=r_{p-k}-r_k=\Delta_k. \tag{2}
\]

这些量非负，故 \(\Delta_k\) 只能是 0 或 1。这个计算给的是全部伪单位的局部像，个别费马参数未必张成每条允许线。前文的奇类谱可改用 \(\Delta_k=1\) 作为允许条件。Stickelberger 消去又给 \(\Delta_k=1\Rightarrow k\in J_p\)。

若 \(p\nmid h_F\)，延拓和范数在正部分的复合是平方，故 \(r_k=0\) 对所有这里的偶 \(k\)。这时 (2) 给 \(r_{p-k}\in\{0,1\}\)。采用 Herbrand–Ribet 的非零性判据 \(r_{p-k}\ne0\Longleftrightarrow p\mid\operatorname{num}(B_k)\)，便得 \(\Delta_k=1\Longleftrightarrow k\in J_p\)。不采用该定理时，仍保留 (1)、(2) 及上述单向包含。

## 2. 实伪单位的最高阶极点

沿用有向变量对 \(X,Y\) 及归一化 \(w_i=\zeta^{-ai}(X+\zeta^iY)/(X+Y)\)。其反共轭类为 \(u_i=\bar w_i/w_i\)。现在取实类

\[
e_i=w_iw_{-i},\qquad e_{-i}=e_i,\qquad \sigma_b(e_i)=e_{bi}.
\]

它是伪单位。它的全 Galois 范数为 \(p\) 次方，因为 \(\prod_{i=1}^{p-1} w_i=(X^p+Y^p)/(X+Y)^p\)，而分子是带符号的 \(p\) 次方。因此 \(e_i\) 没有平凡字符。实性排除全部奇字符。

以 \(T=\zeta\)、\(v=-Y/X\bmod p\)，实类的有理代表是常数倍的 \(T^{-i}(T^i-v)(T^i-v^{-1})\) 模 \(p\)。若有局部关系，对这些有理代表施用 FIRST_CASE_MIXED_ORBIT_POLES.md 的在 \(T=1\) 处修正、先求导后约化的步骤。分母在 \(1\) 处为单位，清分母后的次数至多 \(2\sum i\)。在预算 \(2\sum i\le p-1\) 内，就得到某个

\[
\sum_{r,i}\mu_{r,i} S_{v_r,i}(T)=\text{常数},\qquad
S_{v,i}(T)=T\frac{d}{dT}\log\big((T^i-v)(T^i-v^{-1})\big).
\]

这里 \(T^{-i}\) 只给常数项。最高阶处的归一化留数是先前两个反演陪集的**和**，每个非零值均为 1。

单族的不同下标有不同最高阶，故单族独立。对六点轨道，设有效阶 \(E_r\) 及 \(E\) 如 FIRST_CASE_FULL_THREE_ORBIT_RANK.md。若同阶组只有两列，就在 \(U(\operatorname{lcm}(E_r,E_t))=U(E)\) 上比较两列。两个归约核交于恒等元。若两列比例，两个支撑相同。每个正陪集至多与对方两个符号陪集各交一点，故相同支撑要求双方正陪集大小同为 1 或同为 2。

- 若均为 1，两个反演逆对相同。这是同一个有效模数上的旧平方重合，或同一个实际阶且逆对相同。后者被六点条件排除。
- 若均为 2，一个正陪集必须碰到另一列两个符号的陪集，故两模数互素。又二者的最小公倍数为 \(E\)，两个单位群指数均为 2，故模数为 3 和 4，\(E=L=12\)。这是已经由结式和底数 2 排除的实际费马情形。

因此六点轨道任取两条无平方重合的族可在原预算内混选。若三族均无平方重合且为非二次轨道，则三列相关会迫使每条支撑被其他两条覆盖。FIRST_CASE_FULL_THREE_ORBIT_RANK.md 的粗细支撑分类和算术排除只用了这个必要覆盖性质，适用于同号留数。因此三族在相同预算下也可任意混选。这里没有把三次型平方重合的换基用于任意混选。

对完整初段 \(1,\ldots,N\)，三次型平方重合仍可处理。分解恒等式为 \(S_{u^2,2j}=S_{u,j}+S_{-u,j}\)，因此可用 FIRST_CASE_DYADIC_ORBITS.md 的同一换基。换基后的独立性只用细支撑分离、以及粗支撑中存在独有极点，均不依赖两个反演陪集的符号。二次轨道也用同一分解表示低阶族的偶下标列，其余列依第 2 节的两列判据独立。由此，当 \(3N(N+1)\le p-1\)，奇、偶两侧分别有至少 \(3N\) 个方向（非二次六点轨道），或至少 \(3N-\lfloor N/2\rfloor\) 个方向（二次轨道）。

## 3. 同一个指标类上的双侧条件

令 \(h\) 的阶为 \(2s\)，取原来的 \(K_0\) 个小代表元陪集和同样的 \(c\) 条族。第 2 节给实类独立性，反共轭类的独立性沿用旧证。给定偶数 \(b\bmod2s\)，对每个实类陪集作 \(\sigma_h\) 特征值 \(h^b\) 的投影。由于 \(e_{-i}=e_i\) 且 \(b\) 偶，投影在 \(s\) 个逆号对上的系数均非零。不同投影支撑不交，给 \(cK_0\) 个独立向量。这些向量只能落在 (2) 的 \(\Delta_k=0,\ k\equiv b\) 的偶线。

对反共轭类改投影到 \(h^{1-b}\)。其非零向量只能来自 \(\chi_{p-k}\) 且 \(p-k\equiv1-b\)，也就是同一偶类 \(k\equiv b\)。由 (2) 这些线必须满足 \(\Delta_k=1\)。同样有 \(cK_0\) 个独立向量，完成 (1)。

特别地，设该类含 \(n_b\) 个偶指标，记 \(a_b=\#(J_p\cap\{k\equiv b\})\)，\(v_b=\#\{k\in J_p:k\equiv b,\ r_k>0\}\)。使用 Herbrand–Ribet 时，任何 \(k\in J_p\) 且 \(\Delta_k=0\) 都有 \(r_k=r_{p-k}>0\)。所以

\[
cK_0\le a_b,\qquad a_b\le n_b-cK_0+v_b.
\]

这个形式把偏离 Bernoulli 双侧配额所需的正类群方向明确列出。现有的低指标部分正则性结论没有提供与该式冲突的上界。本页仍只证明第一情形的必要条件。

类域及 Kummer 基础沿用 FIRST_CASE_LOCAL_GLOBAL_PAIRING.md，关于经典圆分域中相同反射方向可比较 [Gras 的论文](https://www.numdam.org/articles/10.5802/pmb.a-128/)。Herbrand–Ribet 的指标对应也见 [Chen 等的预印本](https://arxiv.org/abs/2602.05090) 所采用的等价定义。
