# BB84 单向密钥研究核验包

**适用场景**　给定一个把多位原始密钥合在一起处理的 BB84 单向方案，可以先查看它的块长和误码率是否落入这里的排除区间。若落入，已有一个允许的攻击让信息差不为正。该判据不处理双向后处理，也不决定无限块长的最优阈值。

2026 年 12 月 16 日，LTS Physics [BB84 one-way error threshold](https://lefttosolve.com/physics/p/bb84-one-way-error-threshold)。

**有限长度结论**　对 $`1-\sqrt3/2\le p\le1/2`$，使用至多 38 个原始比特的任意经典预处理和公开消息，在一个容许的独立错误攻击下都不能产生正的信息差。完整阈值涉及任意长度，这个结果没有改变已知的渐近阈值区间。有限长度证书另见 [LTS PR 301759](https://github.com/lefttosolve2/open-math-agents/pull/301759)。该提案只涉及有限长度。

## 建议阅读顺序

1. [基础证明](finite37.md) 给出信道、熵二阶导数和 37 位系数证书。第 7 节用反向证书说明原构造恰好止于第 37 阶。
2. [38 位证明](BB84.md) 通过相邻阶修正越过原方法的界限。第 3 节排除在临界参数下对所有长度使用先验无关的统一线性检验矩阵。
3. [逐位替换的反例](paths.md) 用真实辅助码字解释逐位比较的困难。[其他排除条件](bounds.md) 说明为什么这组反例没有给出正率，并讨论乘积先验和稀疏码本。

## 复算

使用 Python 3.11 或更新版本的标准库，在本目录运行以下命令。请保留断言，不使用优化模式。

~~~text
python -I run_checks.py
~~~

各项检查使用整数、有理数与整数平方根。控制台的小数仅用于显示。verify.py 和 independent.py 分别用系数积分和节点插值核验 37 阶证书。dual.py 核验第 38 阶原系数条件不可行。mixed.py 和 checkmixed.py 分别用主元下界和精确顺序主子式核验相邻阶构造。obstruction.py 检查通用线性方法障碍的误差预算。paths.py 检查若干 Hamming 路径多项式和积分实例。

这些程序只验证证明中指定的算术步骤。其余为解析推导，未用 Lean 形式化，也未经 LTS 官方裁决。已有文献、预印本和开放提案的区分见 [Tikku、Berta 与 Renes 的单次信道比较](https://arxiv.org/abs/2002.06580)、[Physics Commons 231](https://github.com/OpenRSI-Foundation/physics-commons/issues/231) 和 [LTS PR 297885](https://github.com/lefttosolve2/open-math-agents/pull/297885)。
