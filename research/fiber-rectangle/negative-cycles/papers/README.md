# Three papers on signed graphs

Yuta Shibahara, Tokyo University of Science · 31 December 2026

These three English manuscripts can be read independently. They are research drafts. The new overview and the paper on Questions 6.1 and 6.3 have not been refereed or formally verified.

## 1. [What negative cycle counts miss](From_cycle_counts_to_tunnelling.pdf) · 3 pages

The overview starts with Hamiltonian and removable cycles, then asks how much information is lost by counting negative cycles by length. Two signings of the complete bipartite graph on four and eight vertices have the same negative cycle vector. Their counts of disjoint pairs of negative four-cycles are 340 and 356. This changes the second-order ground-energy coefficient of the exchange Hamiltonian by 8/105.

The 13-spin calculation uses a separate pair of signed complete graphs. They differ by 48 negative six-cycles, and their leading tunnelling coefficients have ratio approximately 1.04798. The weak-field limit precedes the limit in the number of columns. The overview follows the finite-size expansion to a specified motivic multiple zeta value calculation. The elliptic invariant describes a family at depth two. **Nonvanishing of Shibahara's individual iterated bracket at every depth remains a conjecture.**

[TeX source](From_cycle_counts_to_tunnelling.tex) · [Exchange proof](../hamilton/exchange_pairs.pdf) · [Spin model](../core/soliton.pdf) · [Motivic projection](../core/finite/third/third.pdf) · [Selection rule](../core/finite/fourth/fourth.pdf) · [Elliptic identity](../core/finite/alternation/elliptic.md)

## 2. [Two conjectures on negative cycle vectors of signed graphs](ncv_preview_v9.pdf) · 17 pages

This is the unchanged revised manuscript, version 9. It treats dimension, equal vectors for switching nonisomorphic signings of complete graphs, multiplicity and the complete bipartite case with three rows. Section 4.5 gives the bound $2^{\lfloor n/8\rfloor}$ for $n\ge 8$.

Appendix A reports the Lean 4 formalization for that manuscript. The ancillary Lean sources and audit files it refers to belong to the submission package and are not included in this three-PDF set. The earlier Lean version linked in the appendix has narrower coverage.

## 3. [Hamiltonian signs and removable positive cycles](Hamiltonian_signs_and_positive_cycles.pdf) · 10 pages

This edition of the [simultaneous deletion argument](../hamilton/all_lengths/deletion/simultaneous/) addresses [Zaslavsky's Questions 6.1 and 6.3](https://people.math.binghamton.edu/zaslav/Tpapers/npc.pdf) in Section 6 of his problem collection.

- **Question 6.1 and Conjecture 6.1.** Section 8 gives counterexamples to forcing either Hamiltonian sign and to an exhaustive reading of the exception list. Section 9 treats two explicit probability models.
- **Question 6.3.** Under [Conlon's hypotheses](https://doi.org/10.1002/jgt.10156) of a simple 3-connected graph of order at least six and minimum degree at least four, the same positive cycle leaves a nonempty connected graph upon vertex deletion and a 2-connected graph upon edge deletion. Section 8 gives counterexamples for the negative sign at arbitrarily high minimum degree. Other variants of the question are outside the claim.

[TeX source](Hamiltonian_signs_and_positive_cycles.tex) · [Deletion checks](../hamilton/all_lengths/deletion/simultaneous/check.cpp) · [Hamiltonian examples](../hamilton/all_lengths/deletion/simultaneous/examples.py)

## Reproduction and credit

Run the following commands from this directory. The example script uses the standard library in Python 3.10 or later. It checks the two sign tables, the exchange coefficients, the 13-spin cycle counts and path averages, and sample values of the bracket evaluation. It does not prove the asymptotic results or the conjecture.

```sh
python3 -B verify_overview.py | diff -u overview_checks.txt -
tectonic From_cycle_counts_to_tunnelling.tex
tectonic Hamiltonian_signs_and_positive_cycles.tex
```

[Example checks](verify_overview.py) · [Expected output](overview_checks.txt) · [Checksums](../SHA256SUMS) · [Project origins](../ORIGINS.md)

Shibahara proposed the research questions and requested the two deletion properties for the same cycle. ChatGPT developed the signed argument following Conlon, prepared the new texts and wrote the example checks. Version 9 includes its own acknowledgements. The overview summarizes the linked project drafts and makes no claim of priority.
