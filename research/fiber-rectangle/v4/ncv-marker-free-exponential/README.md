# A marker-free exponential lower bound for negative cycle vector multiplicity

[Read the complete proof (PDF)](marker-free-exponential-bound.pdf) · [LaTeX source](marker-free-exponential-bound.tex)

The addendum proves `M(n) >= 2^floor(n/8)` for every `n >= 8`, where (M(n)) is the maximum number of switching-isomorphism classes sharing one negative cycle vector. It does not assert the exact maximum, resolve the typical-case ratio, or modify the original preprint. The earlier exponential construction and replacement lemma are credited in the text.

The small recurrences and their certificates are part of the PDF. No program is needed to justify the distinction between the exponentially many signings. The optional stand-alone check repeats the local inventory and base-case calculations.

```sh
tectonic marker-free-exponential-bound.tex
node check-local-certificates.cjs
```

This complete written proof is not a claim that the strengthened theorem has been fully formalized in Lean.
