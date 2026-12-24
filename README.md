# When can a quantum algorithm use exactly half as many queries?

[中文导读](README.zh-CN.md) · [Main paper](pdf/quantum-even-classification.pdf) · [Checks](verify.py)

**Research drafts for scrutiny, updated 24 December 2026.** OpenAI Codex developed the arguments, programs, checks and text. These claims have not had independent human review. Priority has not been established. The eight drafts are parts of one project.

**Supplement to the linear-length preview.** For incomplete promises with two through six minority layers, the draft rules out equality except for the known six-bit, two-query example. The [new arguments](minority-1-6/README.md) exclude additional examples with two or three minority layers. [Run the three additional checks](minority-1-6/verify_small.py) separately from the eight earlier suites.

**Six queries and thirteen weights.** This [draft](linear-layers/thirteen/proof.md) classifies the equality cases for every input length. For more than twelve bits the only possibility, up to exchanging labels, has even length and distinguishes the middle weight from the outermost six weights at each end. Related arguments exclude minority counts 4, 5 and 6 on every incomplete promise with $2T+1$ specified layers at budget $T$.

**Reflection at linear length.** For $n\ge 2^{38}T$, equality forces reflection and alternation after removing the outer runs. In the range $2^{38}T\le n\le2T^q$ with fixed $q\ge1$, only finitely many examples have at least two layers of each label, even as $T$ grows. The constant is large and the old quadratic threshold is smaller for $T<2^{37}$. The unrestricted classification remains open.

[Six-page paper](linear-layers/linear-length.pdf) · [TeX](linear-layers/linear-length.tex) · [中文导读](linear-layers/README.md) · [Checks](linear-layers/verify.py) · [Earlier last-query lemma on a separate tag](https://github.com/w2386411651-lang/exact-quantum-query-layers/blob/signed-moment-20261224/signed-moment/parity.md)

**Finiteness for incomplete promises.** Fix the number of weights carrying the minority answer at any integer of at least two. When one or more weights are omitted, our new draft proves that only finitely many nonconstant tables on $2T+1$ specified weights can be solved exactly with $T$ queries, even allowing both $n$ and $T$ to vary. The draft does not determine all exceptions.

[Seven-page argument](fixed-minority/finiteness.pdf) · [TeX](fixed-minority/finiteness.tex) · [Proof and supporting lemmas](fixed-minority/finite.md) · [Arithmetic checks](fixed-minority/verify.py)

**Eleven weights.** For $n>10$, five exact queries suffice only on even lengths and only for the middle weight against the outermost five weights at each end, up to exchanging answers. The [case analysis](fixed-minority/eleven/proof.md) groups 290,792,922,251 candidate tables for lengths 11 through 49, and the long-input lemmas cover all larger lengths. Some steps depend on the earlier drafts in this repository.

**Long inputs (v0.3.0).** On 200 bits, a nonconstant symmetric promise with 21 specified weights can take as few as ten exact queries. On 201 bits, every such promise needs at least eleven, and eleven suffice for some promises.

Our [analytic proof](pdf/quantum-long-inputs.pdf) covers $n\ge 2T^2$ with exactly $2T+1$ specified weights. If $T$ queries suffice, both label sets are invariant under $k\mapsto n-k$, forcing even $n$. For fixed $n,T$ and minority size $v$ there is at most one candidate up to label exchange. Reflection alone does not imply an exact algorithm. The proof also excludes $v=T\ge2$. Two [additional](quantum_long_20261224/reciprocal.md) [notes](quantum_long_20261224/three/proof.md) exclude $v=2$ and $v=3$, the latter with exact arithmetic checks. This leaves only the generalized Deutsch–Jozsa case for $T\le4$ in this length range.

[TeX](quantum_long_20261224/long-input.tex) · [Chinese proof and arithmetic extensions](quantum_long_20261224/long.md) · [New checks](quantum_long_20261224/replay.py)

**Four missing layers (v0.2.0).** The [four-gap draft](pdf/quantum-four-missing-weights.pdf) treats arbitrary assignments of the two answers. For example, on 14 bits with 11 promised weights, five exact queries suffice only if the four omitted weights are 5, 6, 8 and 9 and the task is to distinguish weight 7 from the other promised weights. Section 2 gives a median constraint valid for any number of omitted weights.

Suppose the answer depends only on how many of the input bits are 1. For a 12-bit input with every weight specified, which nonconstant yes/no problems can a quantum algorithm solve with certainty in six queries?

Our proposed classification gives six sets of accepted weights, together with their complements. Each row below shows one choice.

| Number of accepted weights | Accepted weights |
|---:|---|
| 1 | 6 |
| 2 | 5, 7 |
| 3 | 4, 6, 8 |
| 4 | 3, 5, 7, 9 |
| 5 | 2, 4, 6, 8, 10 |
| 6 | 1, 3, 5, 7, 9, 11 |

The general lower bound is prior work. See [Ye et al.](https://arxiv.org/abs/2612.12924) for the layer bound and the single accepting layer case, and [Xu et al.](https://arxiv.org/abs/2612.09507) for the minimum over total symmetric functions. This project asks which functions attain equality.

## Five cases with the same number of specified weights

Fix an integer $T\ge 1$. Require a nonconstant answer on exactly $2T+1$ whole Hamming layers. The other weights are outside the promise. Only oracle calls are counted. Each statement below is a claim of the linked draft.

| Bits | When do $T$ queries suffice? | Proof and source |
|---|---|---|
| $2T$ | Up to complement, accept $T-v+1,T-v+3,\ldots,T+v-1$ for one $1\le v\le T$. This gives $2T$ functions including complements. | [Paper](pdf/quantum-even-classification.pdf) · [TeX](quantum_even_20261213/review/main.tex) |
| $2T+1$ | Never. Omitting any one layer still requires at least $T+1$ queries. | [Paper](pdf/quantum-one-missing-weight.pdf) · [TeX](quantum_even_20261213/supplement/main.tex) |
| $2T+2$ | Omit the two neighbors of the middle weight. Up to complement, accept the middle weight alone, or, on six bits only, accept 1 and 5. | [Paper](pdf/quantum-two-missing-weights.pdf) · [TeX](quantum_twogap_20261213/review/main.tex) |
| $2T+3$ | Never. The lower bound $T+1$ is attained for some promises. | [Paper](pdf/quantum-three-missing-weights.pdf) · [TeX](quantum_threegap_20261213/review/main.tex) |
| $2T+4$ | Omit the two weights on each side closest to the middle. Up to complement, accept the middle weight alone. | [Paper](pdf/quantum-four-missing-weights.pdf) · [TeX](quantum_fourgap_20261213/review/main.tex) |

The first two arguments are analytic. The last three also depend on finite case coverage and exact arithmetic certificates. The first PDF starts with a Chinese guide followed by the English proof. The remaining PDFs are in English. Dated folders preserve supporting notes and earlier calculations. The five papers in the table state the current claims. The full classification for arbitrary numbers of omitted layers remains open here.

## Reproduce the checks

With Python 3.12, from the root of an unmodified checkout, run

```sh
python -I -B -X utf8 verify.py
```

The eight replays use the Python standard library and the supplied certificates. They check the file manifest, recompute the saved arithmetic tests, recheck the finite branches and test the exceptional six-bit algorithm. They do not formally verify the analytic arguments. The optional certificate search programs are separate and can overwrite files. The [Chinese guide](README.zh-CN.md) lists individual commands.

For a concrete attempt to refute the work, give a function outside the displayed family with an exact $T$-query algorithm, a failed construction inside the family, or a missed branch in the [two-gap](quantum_twogap_20261213/interior/coverage.py), [three-gap](quantum_threegap_20261213/central/branches.py) or [four-gap](quantum_fourgap_20261213/central/coverage.py) proofs.
