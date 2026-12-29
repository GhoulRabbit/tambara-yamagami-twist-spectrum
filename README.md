# Tambara–Yamagami categories from the twist spectrum of the center

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 29 December 2026

[Paper](https://ghoulrabbit.github.io/tambara-yamagami-twist-spectrum/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/tambara-yamagami-twist-spectrum/) · [Version 1.0](https://github.com/GhoulRabbit/tambara-yamagami-twist-spectrum/tree/v1.0)

[check.log](check.log) · [check.py](check.py) · [dyadic.log](dyadic.log) · [dyadic.py](dyadic.py)

## The even-order conjecture

Can two inequivalent Tambara–Yamagami categories have identical numerical Turaev–Viro invariants on every closed oriented three-manifold? [Turaev and Vainerman, immediately after Corollary 0.2](https://arxiv.org/pdf/1009.1798#page=2), conjectured that their odd-order reconstruction theorem extends to even order. We prove this conjecture. The multiset of twists of the simple objects of the Drinfeld center determines the group, the isometry class of the symmetric bicharacter and the sign. Neither dimensions nor labels are needed.

[Basak and Johnson, Theorem 1.1](https://arxiv.org/pdf/1405.7950#page=2), recovered the category from two sums of higher indicators of the input category, one weighted by dimension and the other unweighted. Their [Theorem 6.3](https://arxiv.org/pdf/1405.7950#page=16) gives reconstruction from the lens spaces L(k,1) when the group order has an odd prime factor. The [order-64 pair on the next page](https://arxiv.org/pdf/1405.7950#page=17) agrees on every L(k,1). The mapping torus of the **square of one Dehn twist** separates the pair by **1008 and 528**.

## Reconstruction and the number of tests

The trace U(k) of the k-th power of the twist matrix is the invariant of a torus bundle. Its unweighted sum retains a diagonal Gauss sum that cancels from the lens-space calculation. Suppose the two-primary part has order 2ʳ and the odd-primary data are known. At indices at least four, one adjacent torsion count suffices to separate two Gauss sums in a trace. If the first differing torsion count has index t ≥ 3 and the diagonal sums through index ⌊r/2⌋ − 1 agree, then r ≥ 5t. Matching examples at that threshold force individual tests.

Write n for the group order and rₚ for the exponent of p in n. The identity trace (n² + 7n)/2 recovers n. Theorem 1.1 gives a fixed list for this n using at most 2 + Ω(n) tests including the identity, where Ω counts prime factors with multiplicity.

* **Fixed tests at prime powers.** For known n = pʳ with p odd, the exact minimum is 1 + ⌊r/2⌋. Take exponent 2 and the powers pᵗ for 1 ≤ t ≤ ⌊r/2⌋. For n = 2ʳ the exact minimum is 1 at r = 1. For r ≥ 2 put L = max(2, ⌊r/5⌋) and N = ⌊r/2⌋ + 1 − L. The minimum is L + 2⌊N/4⌋, plus one if N is 3 modulo 4. It is 7r/20 + O(1). An optimal list of exponents 2ˢ uses indices 1 through L, then repeatedly skips two indices and takes two through ⌊r/2⌋ + 1.
* **Adaptive tests at every order.** For known n the optimal worst-case test count is Θ(1 + ∑ₚ√rₚ). The next exponent may depend on the previous exact traces. All bounds count powers of a single torus twist.

## Verification

The paper contains the full proofs. Compile twice with XeLaTeX, Times New Roman and TeX Gyre Termes Math. Run `python check.py` with assertions enabled and a standard Python 3.12 installation to regenerate the optional checks. The order-64 calculation uses exact arithmetic in the eighth cyclotomic ring over one full period. The program also evaluates the three center families directly for orders 1 through 128 and compares fixed-list partitions with the primary data after finite-field reduction. Altogether it checks 23,256 signed block presentations at 150 orders. The independent program [dyadic.py](dyadic.py) uses integral arithmetic in the eighth cyclotomic ring. It checks the optimal lists on 94,368 signed isometry classes through order 2²⁰ and the exact sets of distinguishing indices for 552 lower-bound examples through order 2⁴⁰. Run it with the same Python installation. These finite tests supplement the general proofs.

## Search terms

Turaev–Vainerman conjecture in even order, Turaev–Viro reconstruction, Tambara–Yamagami category, Drinfeld center twist multiset, modular T-matrix, torus bundles, Dehn twist mapping torus, lens space counterexample, Basak–Johnson, Kawauchi–Kojima invariants, adaptive reconstruction, Gauss sums.

Turaev–Vainerman 偶数阶猜想，Tambara–Yamagami 范畴，三流形状态和，中心扭转谱能否决定范畴，模 T 矩阵，环面束，德恩扭转的映射环面，透镜空间反例，固定与自适应测试次数。

## 由中心扭转谱重建 Tambara–Yamagami 范畴

偶数阶 Tambara–Yamagami 范畴能否由闭定向三流形上的图拉耶夫–维罗状态和判定？只用环面束就能确定群、对称双特征的等距类和符号。Basak 与 Johnson 的 64 阶例在所有 L(k,1) 上取值相同，单个德恩扭转平方的映射环面给出 1008 与 528。对每个已知素数幂阶，本文给出预先固定测试清单的精确最小长度。群阶为 2ʳ 时最小长度为 7r/20 + O(1)，允许按前次结果选择下一指数时降至平方根量级。

## Citation

Zirun Nie. Tambara–Yamagami categories from the twist spectrum of the center. Preprint, version 1.0, 29 December 2026. https://github.com/GhoulRabbit/tambara-yamagami-twist-spectrum/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026TYTwist,
  author = {Nie, Zirun},
  title = {{Tambara--Yamagami} categories from the twist spectrum of the center},
  year = {2026},
  month = dec,
  note = {Preprint, version 1.0, December 29},
  url = {https://github.com/GhoulRabbit/tambara-yamagami-twist-spectrum/tree/v1.0}
}
```
