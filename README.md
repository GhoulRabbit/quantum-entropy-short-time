# The first loss of relative entropy under quantum Markov evolution

Zirun Nie · Qiuzhen College, Tsinghua University · 13 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/quantum-entropy-short-time/) · [TeX source](paper.tex)

## How fast does Lindblad noise contract complete relative entropy?

For two states with the same marginal on an unrestricted quantum memory, let β be one minus the best relative-entropy retention factor. For analytic Lindblad evolution the first power r of β is the least weight at which the interaction-picture jump words span all maps into some fixed line. With no such line the loss is zero at every positive time.

A finite semidefinite program computes the coefficient, including the effect of higher layers. A driven atom gives a factor-of-sixteen penalty for freezing a row of the center. A primitive four-state semigroup gives β = t²/2 + 2t^(5/2)/√3 + O(t³).

For paired Pauli jumps, deciding the exponent and even approximating the normalized logarithmic loss at a fixed positive time are hard for the second universal level of the polynomial hierarchy. The reduction uses at most three qubits per jump and six jumps per qubit.

## 量子马尔可夫演化中完全相对熵收缩的短时幂次与系数怎样求？

允许输入与任意量子记忆相关，并保持两种输入的记忆边缘态相同。给每个跳跃算符计一份权重，每次在相互作用绘景下求导再加两份。第一次能张成所有映入同一直线的算符时，其权重就是最坏情况下相对熵损失比例的首项幂次。系数由有限维半正定规划给出。四状态例子出现5/2 次幂修正。

## Relation to earlier work

Sandhu proved the fixed-channel identity and the Weyl shortest-word law. Section 12 raises general noncommuting prefactors and succinct-generator complexity. The paper develops both directions, distinguishes the projected entropy problem and uses the covering-radius gap theorem of Battaglioni and Marinelli.

[Sandhu, Sections 10 and 12](https://doi.org/10.5281/zenodo.24218265) · [Hirche, George, Nuradha and Wilde](https://arxiv.org/abs/2608.27171) · [Fagnola and Mora](https://arxiv.org/abs/1405.6374) · [He, comparison to a projection](https://doi.org/10.5281/zenodo.25066040) · [Battaglioni and Marinelli, Theorem 1](https://arxiv.org/abs/2611.22617)

## Verification and scope

Exact rational calculations recover two qubit examples from the Liouville generator and check all 1,848 full-row-rank binary 3 by 4 matrices with nonzero columns. A separate decimal calculation brackets the scaled four-state correction using primal and dual trial points. The general proofs and the asymptotic error bounds are in the paper.

Run `python verify.py` with Python 3.10 or later with its standard library. [Verification code](verify.py) · [Recorded output](verification.txt). To build the paper, run XeLaTeX twice on `paper.tex` with Times New Roman and TeX Gyre Termes Math installed.

Astra, the OpenAI Codex assistant, selected the problem, developed the arguments, wrote the manuscript and ran the finite checks. This version is a preprint without peer review or Lean verification.

PDF SHA-256 `8a0ce2e29e981594fe416024b1e5206068c2492a90e58b0a90b8186670354015`.

## Citation

Zirun Nie. The first loss of relative entropy under quantum Markov evolution. Preprint, version 1.0, 13 December 2026. https://ghoulrabbit.github.io/quantum-entropy-short-time/
