# 去掉第四方维数限制

这里加强[局部定理](local.md)。保留 (1)，只固定 $A,C,D$ 的维数和 $\rho_*$。

**加强结论。** 存在 $\eta>0$，对任意有限维 $B$、任意四方态，若
$\|\rho_{ACD}-\rho_*\|_1<\eta$，则 $G\ge0$。可同时保留等号分类。$\eta$ 与 $B$ 的维数及其最小特征值无关。

下文给出证明。原文中的顺序号沿用不变。本节中出现的 $O$ 常数均可依赖固定的三个维数。

## 1. 只在固定空间作隐函数分解

取 $\sqrt{\rho_{ACD}}$ 向量化得到连续纯化，辅助空间 $F$ 维数固定为 $\dim(ACD)$。扩张只需任意等距 $F\to BE$（可以增大 $E$）。先在 $ACDF$ 作 (4)，再等距嵌入。这样 $z_0,U$、隐函数邻域及 (7) 至 (9) 都不依赖 $B,E$。下文同样用 $z,v$ 表示等距嵌入后的向量。需要加强的是对带旁观系统的熵估计，即 (6) 与 (10)。

## 2. 变换中的条件熵微分

在 $\|x\|\le2$ 的球内，设 $x$ 为 $JQR$ 上任意振幅，$d=\dim J$，$P=x_{JQ}$ 表示未归一化边缘，$Q_0=I_J\otimes x_Q$，$\Delta=\log P-\log Q_0$。对数用在振幅上时在支撑上取值。先假设正定。设 $M=M^*$ 作用在 $J$ 或 $R$，用 $\partial_M$ 表示振幅方向 $Mx$ 的导数。则
$$
x\longmapsto\partial_M[S_x(JQ)-S_x(Q)]
\quad\text{是 Lipschitz 的，常数至多 } C_d\|M\|_{\rm op}. \tag{17}
$$
这不要求 $Q,R$ 的维数有界。

先证 $\|\Delta x\|^2=\operatorname{Tr}P\Delta^2\le 2d\|x\|^2$。按 $P,Q_0$ 的两组特征基展开，并用 $(\log t)^2\le t+1/t$，左边至多 $\operatorname{Tr}P^2Q_0^{-1}+\operatorname{Tr}Q_0$。由 $P\le d Q_0$，这至多 $2d\operatorname{Tr}P$。

考虑负条件熵，实梯度为 $2\Delta x$。其沿 $Mx$ 的标量方向导数作为 $x$ 的函数，梯度为
$$
2(M\Delta+\Delta M+\partial_M\Delta)x.
$$
其中 $\|\partial_M\log Q_0\|_{\rm op}\le2\|M\|_{\rm op}$，因为 $Q_0$ 的变动夹在 $\pm2\|M\|_{\rm op} Q_0$ 之间。用对数微分的正性即可。若 $M$ 在 $R$ 上，$P$ 也有同样界且 $M$ 与 $\Delta$ 对易。若 $M$ 在 $J$ 上，把前两项写为 $2M\Delta+[\log P,M]$。在 $P$ 的特征基中，
$$
([\log P,M]+\partial_M\log P)_{ij}
=\frac{2p_i(\log p_i-\log p_j)}{p_i-p_j}M_{ij}.
$$
其作用于 $x$ 的平方范数至多 $4\|M\|_{\rm op}^2\operatorname{Tr}P$，因为
$\sqrt{p_ip_j}|\log p_i-\log p_j|\le|p_i-p_j|$。重根取连续值。梯度在该球上因此有界，得到 (17)。同一论证用于稍大的球（如半径 3），以便下文正则化。

去掉正定假设时可在 $R$ 上附加正交的直和空间，给任意线段的两个端点加上相同的振幅，使 $P$ 增加 $\varepsilon I$。若 $M$ 在 $R$ 上，则在新增空间延拓为零。应用线段积分后令 $\varepsilon\downarrow0$。每个端点的方向导数连续，见[熵估计的式 (A)](estimates.md)。此处每次取极限只涉及一组有限维矩阵，常数与维数无关。

## 3. 统一的变换增益

(5) 中含 $B$ 的四项可以写成四个条件熵 $S(J|B)=S(JB)-S(B)$ 的组合，这里的 $J$ 也可为 $CD$。沿 (4) 的变换曲线，生成元是各标签上范数为 $O(r)$ 的厄米矩阵。由 (17)，把 $z+v$ 换成 $z$ 令变换引起的总熵差改变至多 $O(r\sqrt h)$。无需控制对变动维数的二阶导数连续性。

现固定 $z\in L$。对于只含 $A,C,D$ 的项，原证的连续性在固定空间适用。在与 $B$ 有关的四项中把 $BCD$ 改成 $AE$。每一项都成了 $S(JQ)$，只含一个标签 $J$，$Q=B$ 或 $E$。只作 $J$ 本方变换时，熵损失在 $0$ 与本方单独作用导致的 $d_J$ 之间，原文的 Gram 论证和数据处理对任意维都成立。

还要核对四项中同时变换其它两方引起的误差。先看 $S(J|Q)$。只作另两方变换时，$JQ$ 边缘由 $N$ 变为 $N+Y$，$Y$ 只在不同标签间有非对角块，且
$-C r^2 N\le Y\le C r^2 N$。这是因为夹在不同标签向量之间时，两个被迹掉的因子都必须取 $P$ 项，故 $Y$ 直接由在那两方插入 $P_{J'}\otimes P_{J''}$ 得到。$Q$ 边缘不变。沿此路径 $s$ 的线性项为零，余项为 $O(r^4)$。具体地以 $N_t=N+tY$，有 $-C' r^2N_t\le Y\le C' r^2N_t$，因而 $|\operatorname{Tr}Y D\log(N_t)[Y]|\le C'' r^4\operatorname{Tr}N$。

这两个边缘有相距 $O(r^2)$ 的纯化，因为可以用 $\sqrt N$ 与 $\sqrt N (I+N^{-1/2}Y N^{-1/2})^{1/2}$ 作为振幅，在支撑上计算。再作用 $J$ 的变换时由 (17) 多出的误差为 $O(r^3)$。故 $S(J|Q)$ 相比于单独变换 $J$ 的误差为 $O(r^3)$。

最后把四个 $S(Q)$ 加回来。净项为 $S(B)-S(E)$。只作用一方时它们均不变。全部变换时在计算这两边缘的偏迹中，唯一额外项是在 $ACD$ 上插入 $W=P_A\otimes P_C\otimes P_D$。令 $z_B,z_E$ 为原边缘。增量被相应边缘的 $\pm O(r^3)$ 倍夹住。二阶余项如上为 $O(r^6)$。两项之差的线性项中常数抵消，余下绝对值为
$$
|\langle Wz,(\log z_E-\log z_B)z\rangle|
\le\|Wz\|\,\|(\log z_{ACDB}-I_{ACD}\otimes\log z_B)z\|=O(r^3).
$$
等价性来自纯化的施密特分解，末步用第二节的方差界。因此四项总误差为 $O(r^3)$。这证明了 (6) 中 $c$ 可以独立于 $B,E$ 选取。

## 4. 保留振幅自身的熵

原估计 $f(M+N)\ge f(M)+df_M[N]-O(h)$ 舍弃的量可能随维数增大。令
$$
e(N)=\|N\|^2 S(NN^*/\|N\|^2),\qquad e(0)=0.
$$
对 $\|M\|+\|N\|\le 3$，有绝对常数 $K$ 满足
$$
f(M+N)\ge f(M)+df_M[N]+e(N)-K\|N\|^2. \tag{18}
$$

**证明。** 补零成方阵，先在可逆点取左右奇异基使 $M$ 对角，$p_i$ 为降序的奇异值平方。记 $Y=MN^*+NM^*$，$R=MM^*$。则
$$
\tfrac12 f''(M)[N,N]=-\operatorname{Tr}NN^*(1+\log R)-\tfrac12\operatorname{Tr}Y D\log R[Y].
$$
对 $i<j$，后一项的扣除量为
$$
k_{ij}|\sqrt{p_i}\overline{N_{ji}}+\sqrt{p_j}N_{ij}|^2,\qquad
k_{ij}=(\log p_i-\log p_j)/(p_i-p_j).
$$
由 $p_j k_{ij}\le1,\ \sqrt{p_ip_j}k_{ij}\le1,\ p_i k_{ij}=\log(p_i/p_j)+p_j k_{ij}$，它至多为
$\log(p_i/p_j)|N_{ji}|^2+2(|N_{ji}|^2+|N_{ij}|^2)$。对角扣除量至多 $2|N_{ii}|^2$。所以
$$
\tfrac12 f''(M)[N,N]\ge\sum_{i,j}-|N_{ij}|^2\log\max(p_i,p_j)-3\|N\|^2.
$$
归一化 $N$ 后，把 $|N_{ij}|^2$ 记在位置 $\min(i,j)$ 得概率 $m_k$。右侧加权对数部分至少为 $H(m)-\log\sum_i p_i$。要比较 $H(m)$ 和 $S(NN^*)$，对每个 $k$ 观察保留前 $k$ 行或前 $k$ 列所组成的部分，秩至多 $2k$，扣去它的平方误差为 $\sum_{j>k}m_j$。故 $NN^*$ 前 $2k$ 个特征值之和至少为 $\sum_{j\le k}m_j$。这些 $m_j$ **不一定降序**，但对任意 $k$ 个位置同样成立，只需保留对应的 $k$ 行和 $k$ 列。这也控制了最大的 $k$ 项。以奇数指标作相邻和的平均，得 $NN^*$ 谱补零后主序支配把每个 $m_j$ 平分为两份的向量。因此
$S(NN^*)\le H(m)+\log2$。恢复尺度，沿 $M+tN$ 二次积分即得 (18)。此时 $\sum p_i\le 9$，故可取 $K=3+\log 2+\log9<6$。可先微扰起点使行列式沿线只有有限个零点；函数为 $C^1$，扣除上述二次下界后在分段上的凸性可拼接，最后取极限。


## 5. 改用有界迹的正则化

若 $X,Y\ge0$ 且 $Y\le C h T$，$T\ge0$，$\operatorname{Tr}T\le C$，则
$$
s(X+Y)-s(X)=-\operatorname{Tr}Y\log(X+hT)+O_C(h). \tag{19}
$$
计算限制在 $X+T$ 支撑上，先将 $T$ 放大固定常数使 $Y\le hT$，对数之差在算子范数下至多常数。沿 $X+tY$ 积分，需界定的非负量为
$\operatorname{Tr}Y[\log(X+hT)-\log(X+tY)]$。
上界可换成 $X+tY+hT$ 与 $X+tY$ 两个对数之差。为避免 $1/t$ 的不可积界，先写
$$
\log(X+hT)\le\log(X+tY+t hT)+\log(1/t) I .
$$
对 $R=X+tY$，利用 $tY\le R$ 及对数单调性，
$$
t\operatorname{Tr}Y[\log(R+t hT)-\log R]
\le\operatorname{Tr}R[\log(R+t hT)-\log R]\le t h\operatorname{Tr}T .
$$
末步为相对熵的迹差下界，或在 $R$ 的特征基作标量对数切线上界。除以 $t$ 后可积。奇异处先在 $X$ 加正则化，最后取极限。若 $X=(M+N)(M+N)^*$ 且 $NN^*\le C hT$，与 $MM^*+hT$ 作固定倍数的双向序比较即可在 (19) 中改用 $MM^*$。

## 6. 第四方熵抵消

现在把 (10) 的证明改成不含第四方维数的估计。取
$\theta=\operatorname{Tr}_{\ne B}|v\rangle\langle v|/h$。以 $h\theta$ 替代 $h I_B$，即 $L_i=-\log(\sigma_i+h\theta)$，只在相应支撑上求值。在 $BC$ 上用 $h\theta\otimes I_C$ 作正则化，$BD$ 同理。凡用到的正增量均被这一项的固定倍数支配，因为对任一组标签分量，其 $B$ 边缘至多为 $h\theta$，再用正文的正矩阵去相干界。不同标签分量的叠加在取 $B$ 边缘后按标签正交相加。

记 $e_J=h_J S((v_J)_B/h_J)$，下标 $*$ 同理，零质量取零。对 (10) 中的 $m$ 有
$$
e_J-O(h)\le m_L(v_J)\le e_J+h_J\lambda+O(h),\qquad L=A,C,D. \tag{20}
$$
分标签写增量 $Y_i$。对下界，把 $Y_i$ 与 $\sigma_i+h\theta$ 分别归一化，用相对熵非负和后者迹有界。对上界，用 $Y_i\le h\theta$，故 $-\operatorname{Tr}Y_i\log(\sigma_i+h\theta)\le s(Y_i)$。两次都用到按有限个标签分组的平均熵与混合熵之间至多差标签熵，且 $h_J\log(h/h_J)=O(h)$。

式 (11)、(13) 不变，正增量用 (19)。式 (12) 的右侧需补上 $e_C+e_D+e_*$。因为错配部分的归一化 $BCD$ 熵至多为其 $B$ 熵加 $\log(\dim C\dim D)$，并且三个分量对 $B$ 为混合。

式 (14) 第一式的右侧补上 $e_C+e_*$，第二式补上 $e_D+e_*$。确实，(18) 用在第一组列上时，$e(N)$ 对应 $v_C$ 的 $BC$ 熵，按 Araki–Lieb 不等式与 $e_C$ 相差至多 $h_C\log\dim C$。第二组列按 (19) 处理，$v_A$ 项与原证相同，$v_D$ 项仍给出 $m_A(v_D)-O(h)$，$v_*$ 项用同一对数比较及 (20) 给出 $e_*-O(h)$。交换 $C,D$ 即得另一式。

合并后额外剩余为 $e_*$，正好补偿 $-m_A(v_*)$ 中的 $-e_*$。$m_C(v_A)-m_A(v_A)$ 中的 $e_A$ 抵消，另两项 $m_A(v_C),m_A(v_D)$ 仍原样消去。所以 (10) 一字不改，误差常数已与 $B,E$ 无关。代回 (15)、(16) 得加强结论。
