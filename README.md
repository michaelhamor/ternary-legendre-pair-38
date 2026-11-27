# A ternary Legendre pair of length 38

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24593589.svg)](https://doi.org/10.5281/zenodo.24593589)

**Result.** This repository exhibits a **ternary Legendre pair of length ℓ = 38**, together with
three independent verifications. This resolves the smallest open case of **Conjecture 10** of
Kotsireas, Liu & Winterhof, *"k-ary Legendre pairs"* ([arXiv:2611.31067](https://arxiv.org/abs/2611.31067)),
which asks whether ternary Legendre pairs exist for every admissible length ℓ ≡ −1 (mod 3).
A complete census, confirmed by two independent enumerations, finds **exactly five** inequivalent
such pairs.

*Author:* Michael Hamor · *Date:* 2026-11-27 · *Status:* existence certified; census complete —
**exactly five** inequivalent pairs, independently confirmed (see **Scope** below).

---

## The pair

Digits `0,1,2` denote the cube roots of unity `ω^0, ω^1, ω^2` with `ω = exp(2πi/3)`.

```
A = 11222021110122020221102212010200110100
B = 00011020220212021120112110112022211020
```

Both sequences have length 38 and composition (number of 0s, 1s, 2s) = **(12, 13, 13)**.
Neither component carries any affine/multiplier (twist) symmetry — this is a *generic* pair.

## What is claimed

A **ternary Legendre pair** of length ℓ is a pair of sequences `A, B ∈ {ω^0, ω^1, ω^2}^ℓ` whose
periodic autocorrelations satisfy

```
PAF(A, s) + PAF(B, s) = −2   for every lag s = 1, …, ℓ−1,
```

where `PAF(X, s) = Σ_j X_j · conj(X_{j+s})`, indices mod ℓ. The pair above satisfies this for ℓ = 38.

## Verification (three independent checks)

1. **Exact, in ℤ[ω]** — `verify.py` (pure Python, integer arithmetic, no floating point in the
   decision; plus an independent float cross-check). Written separately from the search code.
   ```
   python3 verify.py 11222021110122020221102212010200110100 00011020220212021120112110112022211020
   # length 38; composition A [12, 13, 13] B [12, 13, 13]; exact: PASS; float max|PAF_A+PAF_B+2| = 4.45e-15
   python3 verify.py selftest        # sanity-checks the verifier on known small pairs (ℓ = 5, 14, 35)
   ```
2. **PARI/GP** — `check38.gp`, an independent re-implementation in exact cyclotomic arithmetic
   (`Mod(x, x^2+x+1)`). Run: `gp -q check38.gp` → `PARI check l=38: 1`.
3. **Butson–Hadamard** — the pair yields a BH(6, 78) Butson–Hadamard matrix `H` with
   `H H* = 78·I` exactly, a standard structural consequence that a spurious pair would fail.

All three agree. The existence of the pair does not depend on the search that found it: anyone can
re-run the checks above on the two strings.

## Scope — the census

- **Claimed:** there are **exactly five inequivalent ternary Legendre pairs of length 38**, up to the
  natural equivalence (independent cyclic shift and conjugate-reversal of each component, a common
  multiplier `j → t·j (mod 38)` with `gcd(t,38)=1`, common conjugation `r → −r (mod 3)`, and swap
  `A ↔ B`). The pair above is one of the five; all five are listed in `classes38_annotated.txt` and
  `classes38_indep.txt`, each exact-verified.
- **How the count is established.** Two independent enumerations agree on the same five: the original
  compression search, and a from-scratch re-implementation (`census-independent/`) using a two-sided
  PSD filter and exact `ℤ[ω]` join keys. Both are cross-validated against a **zero-compression brute
  force** at lengths 14 and 20 — which shares none of the compression math — and they agree
  case-by-case on the raw counts at length 38 (48 raw pairs → 5 classes). The independent run also
  caught and fixed a bug in its own fold arithmetic, via the length-20 cross-check, *before* the
  length-38 run.
- **Honest limit.** A direct from-scratch brute force at length 38 is infeasible (`3^38` is
  astronomically large), so the length-38 compression is validated *transitively* — by the two
  independent implementations, the brute-force agreement at lengths 14 and 20, and the exact per-case
  match — not by brute-forcing length 38 itself. Completeness also rests on analytic facts: the
  composition must be `(12, 13, 13)` (2 is not a Loeschian number, so both components are balanced),
  the seven balanced cases `(n2A, n2B)` exhaust all pairs, the PSD prune (with a `+1e-6` slack) can
  only admit extra candidates and never drop a valid one, and every surviving candidate gets an exact
  full-PAF re-check. The full argument is in `census-independent.md`.

Existence (the pair itself) is independent of all of this: it rests only on the three checks above.

## Context

- The anchor paper (arXiv:2611.31067, posted 2026-11-23) lists ℓ = 35 and ℓ = 38 as the smallest
  open cases of Conjecture 10.
- ℓ = 35 was settled independently in late November 2026 (Q. Wu; and Moreno-Mejía & Jiménez-Hernández,
  who also settled 41 and 44). That left **ℓ = 38 as the smallest open admissible case** — closed here.
- **Not to be confused with quaternary.** Quaternary Legendre pairs (entries `{±1, ±i}`) of length 38
  were settled by Kotsireas–Winterhof in 2022 ([arXiv:2212.10953](https://arxiv.org/abs/2212.10953)).
  That is a different object and is **not** prior art for the ternary ( `{ω^0, ω^1, ω^2}` ) case here.

## How it was found

Exhaustive compression meet-in-the-middle search over the balanced-composition classes,
case `(n2_A, n2_B) = (6, 6)`. The search is not needed to trust the result — the verification is.

## AI assistance

This result was produced with substantial AI assistance: the search was designed, implemented, and
run, and this writeup prepared, with an AI agent system directed by the author. The pair was found
by exhaustive computer search. Crucially, **nothing here asks the reader to trust that process**:
the result is a pair of finite strings, and every claim about them is independently machine-checkable
by the scripts in this repository (`verify.py`, `check38.gp`), in exact arithmetic, in seconds.


## Citation

Michael Hamor, *A ternary Legendre pair of length 38*, 2026. Zenodo. Concept DOI (always latest): [10.5281/zenodo.24593589](https://doi.org/10.5281/zenodo.24593589); this version (v1.1): [10.5281/zenodo.24593590](https://doi.org/10.5281/zenodo.24593590).

## Files

| file | what |
|---|---|
| `pair38.txt` | the pair `A` (line 1), `B` (line 2) |
| `verify.py` | exact ℤ[ω] verifier + float cross-check + `selftest` |
| `check38.gp` | independent PARI/GP verifier |
| `classes38_annotated.txt` | the **five** inequivalent pairs (original search) |
| `classes38_indep.txt` | the same five, from the independent enumeration |
| `census-independent.md` | full census write-up: method, equivalence, counts, caveats |
| `census-independent/` | the independent census code (`brute.c`, `mitm.c`, tests, l=14/20 validation) |
