# 双五能级题的扩展证明

设 $`F=\mathbb F_5`$，$`\omega=e^{2\pi i/5}`$。沿用[归一化和双轴估计](rows.md)。对下列全部状态，均有 $`625P\ge49`$，五行模长不全相同时为严格不等式。

```math
5\psi(t,y)=g_t\,\omega^{a y^4+b_t y^3+c_t y^2+d_t y},\qquad \mathbb E_t |g_t|^2=1.
```

其中 $`g_t`$ 是任意复数，$`b_t,c_t,d_t`$ 是任意逐行变化的域元素，$`a\in F`$ 是共同的四次系数。因而还覆盖任意总次数不超过四的二元相位多项式乘逐行复振幅。若 $`a=0`$，已由[分行证明](rows.md)及[独立三次项的有限检查](cubic/cubic.md)证明。以下只讨论 $`a\ne0`$，无需计算机枚举。

逐行平移变量以消去三次项。此处只用两个竖直方向的差分，所以行内换元不改变这些平均量。换元后每行相位为 $`a y^4+C_t y^2+D_t y+E_t`$，其中 $`C_t=c_t-3b_t^2/(8a)`$。

取 $`d,e\ne0`$，记 $`z=y+(d+e)/2`$。由二阶差分的展开，

```math
p_t(y)+p_t(y+d+e)-p_t(y+d)-p_t(y+e)
=de\,[12a z^2+a(d^2+e^2)+2C_t].
```

令 $`A_t=|g_t|^2`$。二次平均 $`\mathbb E_z\omega^{12ade z^2}`$ 的模平方为 $`1/5`$，因为展开模平方后可把两个变量换成差与和，使用角色正交。故竖直方向贡献为

```math
\sum_{d,e\ne0}|B((0,d),(0,e))|^2
=\frac4{125}\left[5\sum_j\left(\sum_{C_t=j}A_t^2\right)^2-\left(\sum_t A_t^2\right)^2\right]
\ge\frac45\operatorname{Var}(A^2).
```

每个非零乘积 $`de`$ 出现四次。最后一步利用了同组内所有交叉项非负。

写 $`f=A-1`$，$`v=\mathbb E f^2`$。只需处理 $`0<v\le4/23`$。由于五项和为零，用其余四项的 Cauchy–Schwarz 得 $`|f_t|\le2\sqrt v`$。于是

```math
\operatorname{Cov}(A^2,A)=2v+\mathbb E f^3\ge (2-2\sqrt v)v>0,
```
```math
\operatorname{Var}(A^2)\ge(2-2\sqrt v)^2v.
```

减去双轴估计的缺口，再除以 $`v`$，余量至少为
```math
\frac65-\frac{32}5\sqrt v+\frac{147}{10}v>0,
```
因为关于 $`\sqrt v`$ 的二次多项式首项系数为正，判别式为 $`-148/5`$。这证明了命题。由 $`v=0`$ 时的双轴等式，若 $`a\ne0`$ 且取到目标值，五个 $`C_t`$ 还必须互不相同。

[直接检查](check4.py)仅用于复核换元和常数。相位可在不同行使用不同四次项或行内模长可变的一般情形，尚未由上述论证覆盖。
