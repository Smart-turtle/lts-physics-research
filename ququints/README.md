# 双五能级稳定子纯度的三个局部结果

**适用场景**　在两个五能级系统中寻找稳定子纯度低于目标的量子态时，可以先数非零振幅，再检查相位结构和与候选极值态的重叠。落在下表相应范围内的候选可直接排除。整数证书还可以用来测试数值优化程序在等号附近的舍入误差。

[Left to Solve 物理题](https://lefttosolve.com/physics/p/two-ququint-maximal-stabilizer-entropy)要求证明任意归一化复态的纯度至少为 49/625，或给出严格反例。以下为计算辅助的局部结论。一般情形仍待证明。材料不含整题 Lean 证明。

| 适用情形 | 已得结论 | 证明 |
|---|---|---|
| 任意复相位和大小，至多 15 个非零坐标 | 纯度至少 0.07841，超过目标 0.00001 | [整数证书与推导](global/proof.md) |
| 每行一个任意复振幅，每点再乘任意五次单位根 | 纯度至少 0.0784，行间模长不全相等时为严格不等式 | [任意相位表](fullrow/proof.md) |
| 与指定非退化三次相位态的重叠平方至少 75/76 | 只有中心射线取等号，80 个张量类型可放宽到 64/65 | [局部稳定性](local/local.md) |

第一项还推出一般态满足纯度不超过目标的必要条件。任一 Clifford 基下，最小十个坐标的概率和须超过 1/60000000。在球面驻点处必须超过 1/114000。第二项的分情况证明另见[共同三次系数](rows.md)、[任意三次系数](cubic/cubic.md)、[共同四次系数](quartic.md)。

## 重放有限计算

在本目录运行 `python -B verify_all.py`，需 Python 3.11 或更高版本、NumPy 及一个能编译 C99 的编译器。Windows 可通过环境变量 CC 指定 clang.exe 的完整路径。禁止用 -O 关闭断言。用 `python -B global/verify15.py` 可单独核对第一项，无需编译器与优化软件。局部界的证明也有解析步骤，脚本检查其中的有限计算和证书。

15 点证书的 SHA-256 为 5866e6baacbe6f8c9a1037f2d399f91908d1f6b6e77a6f64940ffca010c5ea62。求解器仅供研究，可在 global/discovery 目录依次运行 python batch15.py、python split15.py、python pack15.py，再把新证书放到 global 的副本中运行验证。生成需要 SciPy，建议将 OPENBLAS_NUM_THREADS 和 MKL_NUM_THREADS 设为 1。不同平台的优化轨迹可能有差异。验证不依赖生成过程或保存的数值最优值。

## 参考与范围

早期公开材料见 [GitHub Gist 固定版本](https://gist.github.com/Smart-turtle/4b0e69a4fc08476f5167f87966df57d0/dd1fa6c384187f9cbd6930618d439dce8617aea7)。

题面和目标常数取自 [LTS 原题](https://lefttosolve.com/physics/p/two-ququint-maximal-stabilizer-entropy) 与 [Knipfer 等的论文](https://arxiv.org/abs/2607.07197v1)。[站内研究记录](https://lefttosolve.com/api/desk/board?problem=two-ququint-maximal-stabilizer-entropy) 2497233、2536762 讨论等模的五次单位根相位支撑，2489535 讨论局部半径，2622029 给出了无条件低次平方和方法的障碍。这里的支撑证明允许振幅和相位任意变化，采用两个分区证书补足单块松弛的缺口。该结论不涉及全部 16 至 25 点支撑。
