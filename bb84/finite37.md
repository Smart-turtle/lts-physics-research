# BB84 单向阈值的有限长度上界

## 结论

在 [LTS Physics 的 BB84 问题](https://lefttosolve.com/physics/p/bb84-one-way-error-threshold) 的定义下，若
```math
1-\sqrt3/2\le p\le 1/2,\qquad n\le 37,
```
则对比特和相位错误独立的 Bell 对角攻击、任意经典预处理和公开消息，均有
```math
H(V\mid UE^n)-H(V\mid UY^n)\le0.
```
因常数密钥取等号，在这些长度下最坏攻击的最优值恰为零。这里的 $`n`$ 是预处理可联合使用的全部原始比特数，不能将多个短块作进一步联合处理后仍按一个短块计。**尚未解决任意长度的阈值问题。**

以下证明更一般的结论，即任意字长下，若 Bob 的局部最优得分函数为次数不超过 37 的多项式，则相应的信息曲率不超过 Eve。系数由数值搜索发现，证明只用 [整数证书](certificate.json) 和 [有理数核验器](verify.py)。在本目录运行 `python -I verify.py` 即可核对所有非解析的比较，无需安装第三方库。

## 1. 信道与曲率

记 $`c=1-2p,\ s=\sqrt{1-c^2}`$。考虑合法的独立错误分布 $`q_I=(1-p)^2,\ q_X=q_Z=p(1-p),\ q_Y=p^2`$。输入符号 $`x_i=\pm1`$ 产生 Bob 符号 $`Y_i`$，均值为 $`cx_i`$。Eve 保留纯态
```math
\psi_{x_i}=(\sqrt{1-p},x_i\sqrt p)^{\mathsf T}.
```
事实上将 Bell 纯化按比特错误标记分组，给定 Alice 的测量值，Bob 的正交结果消去不同组间的相干项，每组内相位错误的两个振幅比为 $`x_i\sqrt{p/(1-p)}`$，丢弃独立组标签即得上式。该约化也见 [PR 297885](https://github.com/lefttosolve2/open-math-agents/pull/297885)。当 $`c=0`$ 时 Bob 无信息。以下设 $`0<c\le\sqrt3-1`$。

给定任意严格正先验 $`P`$ 和零和实方向 $`d`$，记 $`T`$ 为 Bob 的条件期望算子，$`(Th)(x)=\mathbb E[h(Y)|x]`$，$`P_B`$ 与 $`d_B`$ 为经 Bob 信道推送的分布与方向。令
```math
\Psi_x=\bigotimes_i\psi_{x_i},\qquad
\rho=\sum_x P(x)\Psi_x\Psi_x^*,\qquad \Delta=\sum_x d(x)\Psi_x\Psi_x^*.
```
由于两个单比特态线性无关，$`\rho`$ 正定。两输出负熵在该方向的二阶导数为
```math
J_B=\sum_y d_B(y)^2/P_B(y),\qquad
J_E=\int_{-1}^1\langle\Delta,\mathcal K_t^{-1}\Delta\rangle\,dt/2,\quad
\mathcal K_t F=((1+t)\rho F+(1-t)F\rho)/2.
```
这里用自然对数和 Hilbert–Schmidt 内积。后一恒等式可在特征基逐项检查，$`\mathcal K_t^{-1}`$ 的标量权重均值为 $`(\log\lambda-\log\mu)/(\lambda-\mu)`$，相等时为 $`1/\lambda`$，即矩阵对数的微分系数。对任意实矩阵 $`F_t`$ 可配方得
```math
J_E\ge\int_{-1}^1(2\langle\Delta,F_t\rangle-\langle F_t,\mathcal K_t F_t\rangle)\,dt/2.
```
这里不要求 $`F_t`$ 对称，因左右乘在全体矩阵空间上均为正定自伴算子。

## 2. Bob 的精确平方和

取实函数 $`h`$，令 $`f=Th`$，$`D_i f(x)=(f(x)-f(x^{(i)}))/2`$，其中 $`x^{(i)}`$ 翻转第 $`i`$ 位。令 $`D_A=\prod_{i\in A}D_i`$，空积为恒等。条件于 $`x`$，各 $`(Y_i-cx_i)/s`$ 的多线性乘积构成正交归一基。逐个展开单项式 $`h(y)=\prod_{j\in S} y_j`$ 可见其对应 $`A`$ 的条件系数为
```math
(s/c)^{|A|}\left(\prod_{i\in A}x_i\right)D_A f(x).
```
若 $`A`$ 不包含于 $`S`$ 则系数为零。线性扩展和 Parseval 给出
```math
T(h^2)(x)=\sum_A(s/c)^{2|A|}(D_A f(x))^2.
```
若 $`h`$ 的多线性次数至多 $`M`$，只有 $`|A|\le M`$ 的项可能非零。

## 3. 构造 Eve 的检验矩阵

取 $`M=37`$。需要实多项式 $`a_m(t)`$，$`0\le m\le M`$，满足
```math
a_0=1,\quad a_m(-t)=\sum_{j=0}^m {m\choose j}2^{m-j}(-1)^j a_j(t),\quad
\int_{-1}^1(1-t)a_m(t)^2\,dt/2\le(3/4)^m.
```
令 $`\psi_z^\perp=(\sqrt p,-z\sqrt{1-p})^{\mathsf T}`$，则它与 $`\psi_z`$ 正交且 $`\langle\psi_{-z},\psi_z^\perp\rangle=s`$。记 $`\Psi_x^{\perp A}`$ 为在 $`A`$ 内换成这些正交向量所得的乘积态。固定 $`x`$，这些向量构成正交归一基。使用另一组通常不正交的基 $`\{\Psi_x\}_x`$ 指定线性算子
```math
F_t\Psi_x=\sum_{|A|\le M}(-c/s)^{|A|}a_{|A|}(t)D_A f(x)\Psi_x^{\perp A}.
```
立即有 $`\langle\Psi_x,F_t\Psi_x\rangle=f(x)`$。

**转置关系**　$`F_t^*=F_{-t}`$。确实，对两个字 $`x,y`$，令 $`D`$ 为不同坐标集。其矩阵元除以 $`c^{|D|}`$ 等于
```math
\sum_{A\subseteq D,\ |A|\le M}(-1)^{|A|}a_{|A|}(t)D_A f(x).
```
对单项式 $`f(x)=\prod_{i\in S}x_i`$，上式为 $`f(x)\sum_{j=0}^r {r\choose j}(-1)^j a_j(t)`$，其中 $`r=|D\cap S|\le M`$。由系数关系和二项式定理，
```math
\sum_{j=0}^r{r\choose j}(-1)^j a_j(-t)
=(-1)^r\sum_{j=0}^r{r\choose j}(-1)^j a_j(t).
```
又 $`f(y)=(-1)^r f(x)`$，故交换 $`x,y`$ 并将 $`t`$ 换为 $`-t`$ 不改变矩阵元。由线性及基的完备性得证。

## 4. 比较与任意预处理

利用转置关系，对称积分后得到
```math
\begin{aligned}
\int\langle F_t,\mathcal K_t F_t\rangle\,dt/2
&=\sum_xP(x)\int(1-t)\|F_t\Psi_x\|^2\,dt/2\\ &\le\sum_xP(x)\sum_{|A|\le M}(c/s)^{2|A|}(3/4)^{|A|}(D_A f(x))^2\\ &\le\sum_xP(x)T(h^2)(x).
\end{aligned}
```
积分区间均为 $`[-1,1]`$。最后一步来自 $`s^4/c^4\ge 3/4`$，在 $`c=\sqrt3-1`$ 等号成立。另一方面 $`\langle\Delta,F_t\rangle=\sum_y d_B(y)h(y)`$。代回变分式，
```math
J_E\ge 2\sum_y d_B(y)h(y)-\sum_yP_B(y)h(y)^2.
```
取 $`h=d_B/P_B`$ 得到 $`J_E\ge J_B`$，只需此函数的次数不超过 $`M`$。当 $`n\le M`$，任意函数均符合。

因此在 $`n\le37`$ 时，输出熵差 $`P\mapsto S(E^n)-H(Y^n)`$ 在概率单纯形内部的任意方向二阶导数非正。连续延拓到边界仍然凹。固定任意公开消息 $`U=u`$，对 $`V`$ 诱导的条件输入分布作 Jensen 比较，即得 $`I(V:E^n\mid U=u)\ge I(V:Y^n\mid U=u)`$。按 $`u`$ 平均即得开头结论。证明不对 $`P`$ 作乘积或对称性假设。

## 5. 有理证书

令 $`C_j(t)`$ 为 JSON 中第 $`j`$ 行整数按升幂组成的多项式除以公共分母。取 $`a_m(t)=\sum_{j\le m}{m\choose j} C_j(t)`$。每个 $`C_j`$ 只有与 $`j`$ 同奇偶的项，故指数生成函数满足 $`A(z,-t)=e^{2z}A(-z,t)`$ 到 37 阶。核验器还逐项直接检查了转置恒等式。若 $`a_m=\sum_i b_i t^i`$，积分就是
```math
\sum_{i,j}\frac{(-1)^{i+j}b_i b_j}{1+i+j+((i+j)\bmod 2)}.
```
零阶为一，正阶各积分与 $`(3/4)^m`$ 的比值严格小于 $`99999/100000`$。最接近界限的阶数是 7。浮点搜索只用于找到整数，不参与严格判定。

## 6. 这种方法不能直接推到无限阶

假如同一列系数对所有阶都符合上面的积分界，将各 $`a_m`$ 对 $`[-1/2,1/2]`$ 平均得到 $`b_m`$，则 $`b_0=1`$，且由 Cauchy–Schwarz，$`|b_m|\le2(\sqrt3/2)^m`$。对称平均保留二项式关系。于是 $`U(w)=\sum_{m\ge0} b_m/w^{m+1}`$ 在 $`|w|>\sqrt3/2`$ 解析，同时 $`U(w)=-U(2-w)`$ 在无穷远附近成立，由 Laurent 级数展开即得。两圆盘不相交，两定义域交集连通，故可拼成整函数，且在无穷远趋于零。由 Liouville 定理它恒为零，与 $`b_0=1`$ 矛盾。此障碍针对上面的逐阶平方和条件，不能推出存在正率协议。
## 7. 第 38 阶的严格障碍

事实上，第 3 节的三个系数条件恰能同时满足到第 37 阶。即使允许所有实可测函数，第 38 阶也不可行。这里的界限只约束这套证明方法。

取 [weights.json](weights.json) 中的 38 个正整数 $`w_1,\ldots,w_{38}`$，另设 $`w_0=0`$。若条件可行，各阶积分加权总和至多为 $`G=\sum_m w_m(3/4)^m`$。固定 $`0\le t<1`$，二项式反演唯一确定实数 $`r_j`$ 使
```math
a_m(t)=\sum_{j=0}^m{m\choose j}r_j,\qquad r_0=1.
```
由反射恒等式，$`a_m(-t)=\sum_{j=0}^m{m\choose j}(-1)^j r_j`$。将两个符号的被积函数合并，得到
```math
\tfrac12\sum_m w_m[(1-t)a_m(t)^2+(1+t)a_m(-t)^2]=r^\mathsf T H(t) r,
```
其中
```math
H_{ij}(t)=\sum_m w_m{m\choose i}{m\choose j}
\begin{cases}1,&i+j\text{ 偶},\\-t,&i+j\text{ 奇}.\end{cases}
```
令 $`g(t)=\inf_{r_0=1}r^\mathsf T H(t)r`$。它是仿射函数族的逐点下确界，故为凹函数，且非负。对 $`t<1`$，去掉第零行列的子矩阵正定，因为正号部分含所有 $`m=1,\ldots,38`$，其限制为可逆的三角变换。因而 $`g(t)`$ 正是将第零坐标保留到最后的 Schur 补。

取分点 $`t_i=1-(1-i/40)^3`$，$`0\le i\le40`$。凹性使弦段给出积分下界。端点 1 只用下界零。用 [dual.py](dual.py) 对每个有理分点清除分母，用整数 Bareiss 消元精确计算 Schur 补，再作梯形求和，得到
```math
\frac1G\int_0^1 g(t)\,dt\ \ge\ \frac1G\sum_{i=1}^{40}\frac{t_i-t_{i-1}}2(\tilde g(t_i)+\tilde g(t_{i-1}))>1.0004,
```
其中 $`\tilde g(1)=0`$，其余 $`\tilde g=g`$。这与加权总和至多为 $`G`$ 矛盾。在本目录运行 `python -I dual.py` 可复算。故继续提高系数多项式次数、积分精度或优化轮数均无法跨过该阶数，必须修改检验矩阵构造或使用不同的代价比较。
