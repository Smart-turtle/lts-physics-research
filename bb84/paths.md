# BB84 逐位替换不等式的精确边界

[原题](https://lefttosolve.com/physics/p/bb84-one-way-error-threshold)问的是整段单向密钥率。下面解决一条可能用于上界证明的辅助不等式。即使辅助寄存器由其余各位真实的 Eve 输出组成，逐位替换也无法缩小原有上界。本文未得出新的密钥阈值。

## 模型与命题

令 $`0\le c=1-2p\le1`$。采用比特、相位错误独立的容许攻击。丢弃与输入无关的标记，每个符号 $`x=\pm1`$ 产生 $`\tau+xW`$，其中 $`Z=\operatorname{diag}(1,-1)`$，$`X_0`$ 为交换两个基向量的矩阵。

* Bob 取 $`\tau=I/2,\ W=cZ/2`$。
* Eve 取 $`\tau=(I+cZ)/2,\ W=\sqrt{1-c^2}X_0/2`$。其两个纯态向量可选为正内积 $`c`$。

这也给出题设 Bell 对角族中最强的 Eve，见[此前的信道约化](https://github.com/lefttosolve2/open-math-agents/pull/297885)。允许任意有限联合分布 $`(V,x,w)`$，其中 $`w`$ 是任意固定长度的二进制字。令 $`Q`$ 为逐位发送 $`w`$ 给 Eve 的乘积输出。可用逐位公开随机掩码在均匀原始比特上实现该分布，即先独立生成 $`(V,x,w)`$，再公开原始字与 $`(x,w)`$ 的异或值。掩码独立于生成的三元组，给定掩码可对两方输出作相应翻转。

**命题**　对所有这样的分布均有 $`I(V:BQ)\le I(V:EQ)`$ 当且仅当 $`c^2\le1/2`$。其中 $`B,E`$ 都指当前符号 $`x`$ 的输出。

充分性来自测量 Eve 的 $`X_0`$，得到相关系数 $`\sqrt{1-c^2}`$，再随机翻转即可模拟 Bob。$`c=1`$ 时取 $`V=x`$ 公平、$`w`$ 固定即反驳。以下设 $`1/2<c^2<1`$。

## 码字

固定正整数 $`k`$ 和整数 $`m\ge2`$。将 $`d=k(2+m)`$ 个坐标依次分成大小为 $`2,m,2,m,\ldots,2,m`$ 的块。用子集代表其指示字。取空集 $`a`$、全集 $`b`$。每块还产生一层字，每个字包含全部此前的块、当前块的一个元素以及零个以后的元素。大小为 2 的奇数层块只选其首元素，偶数层块可选任一元素。因此层大小为 $`1,m,\ldots,1,m`$，总字数 $`N=2+k(1+m)`$。不同层按严格包含排列，层内互不包含。

各坐标分别重复 $`L`$ 次。设 $`\delta=c^L`$。Eve 的辅助态向量 $`u_i`$ 的 Gram 矩阵为 $`G_{ij}=\delta^{d_H(i,j)}`$，这里距离取自未重复的字。$`G`$ 在 $`\delta`$ 足够小时正定，在信号张成空间内可令 $`u_i=G^{1/2}|i\rangle`$。记
```math
S=\sum_i |u_i\rangle\langle u_i|=G,\quad T=|u_a\rangle\langle u_a|,\quad D=|u_b\rangle\langle u_b|.
```

令 $`v,x=\pm1`$，取 $`0<\epsilon,\eta<1`$。按下面的概率生成符号和码字索引
```math
P(v,x,i)=\frac{1+x\epsilon\,1_{i=a}+v\eta\,1_{i=b}}{4N}.
```
因此 $`P(v)=(N+v\eta)/(2N)`$。给定 $`v`$ 时两类联合输出分别有形式
```math
\frac{R+v\eta Y}{N+v\eta},\qquad R=\tau\otimes S+\epsilon W\otimes T,\quad Y=\tau\otimes D.
```

## 熵展开

以下对数用自然底。令 $`L_A,R_A`$ 为左乘、右乘，内积为 Hilbert–Schmidt 内积。记
```math
J(R,Y)=\int_0^\infty\langle Y,(L_R+sR_R)^{-1}Y\rangle\frac{ds}{1+s}.
```
这是 $`\operatorname{tr}(R\log R)`$ 沿 $`Y`$ 的二阶导数。在特征基中系数为 $`\int_0^\infty ds/((u+sv)(1+s))=(\log u-\log v)/(u-v)`$，重根时取 $`1/u`$。将未归一化态的熵函数减去 $`\operatorname{tr}(A)\log\operatorname{tr}(A)`$，再对两个符号取等权平均、减去中心值并除以 $`N`$，就得到互信息。因此
```math
I=\frac{\eta^2}{2N}\left(J(R,Y)-1/N\right)+o(\eta^2).
```

设 $`K_0=L_{\tau\otimes S}+sR_{\tau\otimes S}`$，$`K_1=L_{W\otimes T}+sR_{W\otimes T}`$。在 $`\delta`$ 足够小时，$`K_0\ge C(1+s)I`$，$`\|K_1\|\le C'(1+s)`$，常数只依赖固定参数。故逆算子可在 $`\epsilon=0`$ 附近一致展开，含积分权重的各阶均受常数乘 $`(1+s)^{-2}`$ 控制。写
```math
K_0^{-1}Y=I\otimes H_s,\qquad SH_s+sH_s S=D.
```
零阶与信道无关，一阶由 $`\operatorname{tr}W=0`$ 消失。$`J`$ 中 $`\epsilon^2`$ 系数为
```math
A=\int_0^\infty\langle W\otimes M_s,K_0^{-1}(W\otimes M_s)\rangle\frac{ds}{1+s},\qquad M_s=TH_s+sH_sT.
```

## 最短路径给出多项式

由伴随方程 $`sH_sT=(TH_{1/s})^\dagger`$。对 $`S`$ 的特征值 $`\lambda`$，将方程右乘其谱投影可得
```math
TH_s=|u_a\rangle\langle u_b|f_s(S),\qquad
f_s(\lambda)=\langle u_a|(S+s\lambda I)^{-1}|u_b\rangle
=-s\lambda[(G+s\lambda I)^{-1}]_{ab}.
```
最后一步用了 $`a\ne b`$ 及 $`G(G+tI)^{-1}=I-t(G+tI)^{-1}`$。

写 $`K=G-I`$，用 Neumann 级数展开。长 $`\ell`$ 的非停留步行 $`a=i_0,\ldots,i_\ell=b`$ 的项是
```math
\frac{(-1)^{\ell+1}s\lambda}{(1+s\lambda)^{\ell+1}}\delta^{\sum_j d_H(i_{j-1},i_j)}.
```
距离和至少为 $`d`$，等号要求每个坐标恰翻一次，恰为严格包含链。每层可跳过或取其中一个字。令 $`h=1/(1+s)`$，于是对固定 $`s>0`$，随着 $`L\to\infty`$，所有 $`\lambda\to1`$，有
```math
\delta^{-d} f_s(\lambda)\longrightarrow F(s)=h(1-h)[(1-h)(1-mh)]^k.
```
该归一化量对 $`s`$ 一致有界。事实上至多 $`d`$ 步只有有限多项，其标量因子绝对值至多 1。其余项用 $`\|K\|\le N\delta`$ 求几何级数，归一化后为 $`O(\delta)`$。由谱定理，
```math
\delta^{-d} M_s\longrightarrow F(s)|a\rangle\langle b|+F(1/s)|b\rangle\langle a|.
```
这不需要选择连续的特征向量。

## 符号

由上述界及支配收敛，极限中 $`S=I`$，两个矩阵单位正交，其贡献经 $`s\mapsto1/s`$ 与转置相等。因此
```math
\lim_{L\to\infty}\delta^{-2d} A
=2\int_0^\infty F(s)^2\sum_{i,j}\frac{|W_{ij}|^2}{\tau_i+s\tau_j}\frac{ds}{1+s}.
```
令 $`z=(s-1)/(s+1)`$。代入两信道，得到
```math
\lim_{L\to\infty}\delta^{-2d}(A_B-A_E)
=\int_{-1}^1 F(s(z))^2\left[c^2-\frac{1-c^2}{1-c^2z^2}\right]dz.
```
方括号至少为 $`2c^2-1-c^2z^2`$。对固定 $`k`$，$`F/(-m)^k`$ 一致趋向 $`[h(1-h)]^{k+1}`$。因此权重 $`F^2`$ 下的 $`z^2`$ 均值趋向 $`1/(4k+7)`$，可由对 $`z(1-z^2)^{2k+3}`$ 的导数积分得出。先选 $`k`$ 使 $`2c^2-1>c^2/(4k+7)`$，再依次取充分大的 $`m,L`$、充分小的正 $`\epsilon,\eta`$，得到严格的反向不等式。证毕。

例如 $`k=1,m=4`$ 时只有七个码字，未重复字长为六。此时该均值为 $`5/44`$，故 $`c^2>44/83`$ 已足够，覆盖 $`p=0.134`$。同目录 paths.py 用有理数核对层递推与多项式积分。

## 与整题的距离

此处比较的是 $`BQ`$ 和 $`EQ`$。真正的 Bob 只有其余位的二元对称信道输出，不能使用 $`Q`$。同目录 bounds.md 第一节进一步证明，本构造在辅助位重复足够多次后，整段收益为负。此结果排除了对所有实际辅助字逐位证明同方向不等式的路径，并未提高原题下界。
