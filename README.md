# Dilogarithm ranks for S-units in five imaginary quadratic fields

**Letian Cheng · Research draft · 16 December 2026**

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Exact checks](check.py) · [Rank calculator](ranks.py)

Which dilogarithm symbols remain independent when we restrict the prime factors of both $z$ and $1-z$? This note gives exact ranks for every prime-norm cutoff in the five norm-Euclidean imaginary quadratic fields. It also gives a joint formula for different fields with different cutoffs.

**Attribution.** [Xuyang Peng's 13 December preprint](https://github.com/Galuisss/papers/blob/a747b532cc73bb28c00d8951e6ad73a86e9e9462/zagiers-dilogarithm-conjecture-and-relations-among-single-valued-polylogarithms.pdf), Theorems 1.1 and 1.2, already gives the general conditional results on [Zagier's dilogarithm question](https://arxiv.org/pdf/math/9712226#page=13) used here. Our initial draft overlapped those results and their method. The present note focuses on the restricted sets of arguments. It makes no priority claim.

## What the formulas count

Take $F=\mathbb Q(\sqrt{-d})$ for $d=1,2,3,7,11$. Allow all prime ideals of norm at most $X$. Write $e$ for the number of rational primes below them and $s$ for the number of these that split. Set $b=1$ if $X$ reaches the threshold below and $b=0$ otherwise.

| $d$ | 1 | 2 | 3 | 7 | 11 |
| --- | --- | --- | --- | --- | --- |
| Threshold | 2 | 3 | 1 | 2 | 4 |

The rational pre-Bloch span has dimension $\binom{e+s}{2}+b$. Its conjugation-negative part has dimension $es+b$. Both results are unconditional. The proof uses a residue calculation adapted from Tate's method, with bounded witnesses and an exact finite check. Across fields, negative ranks add. Full ranks need a correction for shared pairs of rational primes.

**Numerical application.** Assuming the results of Peng cited above, the two ranks are the transcendence degrees of the corresponding classical and Bloch–Wigner dilogarithms over the field generated over the algebraic numbers by all logarithms of nonzero algebraic numbers. This application depends on recent preprints.

## Reproduction

Use Python 3.10 or later. No external packages are required.

```sh
python check.py
python ranks.py 5 5 5 5 5
```

The five integer arguments are cutoffs in the order $d=1,2,3,7,11$. Use zero to omit a field. In the example the joint negative rank is **16** and the joint full rank is **20**.

The verifier checks the initial boundary tables, the 96,177 residue products from Section 3, and the example. It also cross-checks the prime counts in the calculator for each cutoff from 1 through 99. The calculation does not verify the period hypotheses. Compile the paper by running `pdflatex paper.tex` twice.

## Status

OpenAI Codex developed the arguments, wrote the code and drafted the text for review by Letian Cheng. The note has not been independently refereed or formally verified in Lean.
