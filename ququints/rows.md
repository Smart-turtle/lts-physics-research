# 双五能级纯度不等式的分行证明

[原题](https://lefttosolve.com/physics/p/two-ququint-maximal-stabilizer-entropy) 要求处理全部纯态。这里先对一个有连续复参数的子族给出解析证明，包括振幅不等、某些行消失和任意行相位的情况。

## 命题与归一化

取 $`F=\mathbf F_5`$，$`\omega=\exp(2\pi i/5)`$。令
```math
5\psi(t,y)=w(t,y)=g_t\,\omega^{a y^3+b_t y^2+c_t y},\qquad
a,b_t,c_t\in F,\quad g_t\in\mathbf C,\quad \mathbb E_t|g_t|^2=1.
```
其中 $`a`$ 先取各行相同，其他系数可逐行自由选择。则 $`P(\psi)\ge49/625`$，并且各行振幅不全相等时严格大于该值。平均符号一律表示对应有限集合上的均匀平均。

对位移 $`u,k\in F^2`$ 记
```math
B(u,k)=\mathbb E_x w(x)w(x+u+k)\overline{w(x+u)w(x+k)}.
```
对 $`x\mapsto w(x)\overline{w(x+u)}`$ 先作归一化 Fourier 变换，其模平方为自相关的归一化 Fourier 变换。代回原题再用 Parseval，可得
```math
625P=\sum_{u,k}|B(u,k)|^2.
```
这里 $`u,k`$ 交换不改变 $`B`$。以下各项均为平方，省略的项非负。

## 两个轴的贡献

记 $`A_t=|g_t|^2,\ v=\mathbb E_t(A_t-1)^2,\ R_s=\mathbb E_t A_t A_{t+s}`$。有 $`R_0=1+v,\ \sum_s R_s=5`$。当 $`u`$ 或 $`k`$ 为零时，其总贡献为
```math
10\sum_s R_s^2-R_0^2\ \ge\ 49-2v+\tfrac{23}{2}v^2.
```
这用到了其余四项的平方和至少为 $`(4-v)^2/4`$，原点只计一次。因此只需在 $`0<v\le4/23`$ 补足 $`2v-23v^2/2`$。$`v=0`$ 已满足目标。

## 共同三次项非零

取 $`u=(0,d), k=(s,e)`$ 且 $`d,s\ne0`$。对 $`y`$ 平均后，行 $`t`$ 只有在 $`6ae+2(b_{t+s}-b_t)=0`$ 时才有贡献。因此固定 $`t,s`$ 后只有一个 $`e=e_t`$ 有效。相位中的 $`d^2`$ 项同时消失，余下为
```math
d H_t,\qquad H_t=3ae_t^2+2b_{t+s}e_t+c_{t+s}-c_t.
```
将 $`W_t=A_t A_{t+s}`$ 按 $`(e_t,H_t)`$ 分组，每组的权重和为 $`m_{ej}`$。再令 $`m_e=\sum_j m_{ej}`$。于是
```math
\sum_e\sum_{d\ne0}|B((0,d),(s,e))|^2
=\tfrac1{25}(5\sum_{e,j}m_{ej}^2-\sum_e m_e^2)
\ \ge\ \operatorname{Var}_t W_t.
```
最后一步只用非负权重的合并使平方和增加。

写 $`f_t=A_t-1`$，再对 $`s\ne0`$ 求和。把 $`W_t`$ 去均值分解为 $`f_t+f_{t+s}`$ 和去均值的 $`f_t f_{t+s}`$。前一部分在四个平移下的方差和为 $`6v`$，因为 $`\sum_s\mathbb E f_t f_{t+s}=0`$。后一部分方差和至多 $`5v^2-\mathbb E f^4\le4v^2`$。在四组向量的直和上用反三角不等式，得到总补偿至少
```math
(\sqrt{6v}-2v)_+^2.
```
在所需区间内它严格超过缺口。事实上差除以 $`v`$ 为 $`4-4\sqrt{6v}+(31/2)v`$，关于 $`\sqrt v`$ 的二次式判别式为负。

## 共同三次项为零

只用 $`u=(0,d), k=(0,e)`$，其中 $`d,e\ne0`$。相位为 $`2b_tde`$。同样分组后对 $`d`$ 使用 Fourier 正交，再对四个 $`e`$ 求和，至少得到 $`4\operatorname{Var}(A^2)`$。Cauchy–Schwarz 给出 $`\mathbb E A^3\ge(\mathbb E A^2)^2`$，因而 $`\operatorname{Cov}(A^2,A)\ge v(1+v)`$，从而 $`\operatorname{Var}(A^2)\ge v(1+v)^2`$。这也严格补足了缺口。

## 数值搜索中的误差

另从随机复向量、随机平坦相位、稀疏初态、近实向量与较优解的扰动出发，做了 5000 次无行结构限制的局部优化。382 次结果与阈值相差不超过 $`10^{-10}`$。最低的浮点读数为 0.07839999999999984。保存该向量实际的二进制有理坐标，消去公共分母，得到 [gaussian.json](gaussian.json) 的 25 对高斯整数。此处不假设它满足上面命题的行结构。

[verify1.py](verify1.py) 直接按自相关恒等式把向量归一化后的纯度和 $`49/625`$ 作严格整数比较，差为正，约 $`6.35\times10^{-18}`$。因此这个候选不违反目标不等式。其他近似值没有逐个做整数复验，有限次搜索也不能证明全局最优。
