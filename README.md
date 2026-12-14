# RANU - Manas A.H. Sonar (manassonar0705@gmail.com)

**Preprint:** [10.5281/zenodo.25174211](https://doi.org/10.5281/zenodo.25174211)


**An experimental ARX stream cipher with wide word-level diffusion — and the verified analysis
toolkit built to study it.**

> ## Status: experimental. Do not use this to protect real data.
> RANU has **not been independently cryptanalyzed**. Every result in this repository and in the
> accompanying paper was produced by its author. Nothing here is a proof of security for the
> full six-round construction. This repository exists to make the design and every analysis
> step fully reproducible, and to invite people to break it.

## What this is

A 512-bit-state stream cipher (16 × 32-bit words, 4×4 toroidal grid). Each round is three
explicit operations rather than one repeated primitive:

1. **ARX layer** — add / rotate / XOR over three neighbours, direction alternating each round
2. **Wide XOR-diffusion layer** — each word XORs in rotated copies of all six other words in its
   row and column
3. **Explicit permutation** — AES-ShiftRows-style row rotation

The full specification is `src/ranu_core.h` (about 100 lines, nothing omitted). The paper is in
`paper/`.

## What has and has not been established

| Category | Result |
|---|---|
| **Proven** (exact, exhaustive) | Branch weight of the linear layer is 8 for 1–4 active words (2,516 configurations); the layer is bijective (full-rank 512×512 over GF(2)); the differential and linear *models* used below match brute force exactly (every input at small word size) |
| **Proven, narrow scope** | One starting difference, best *single characteristic*: round 1 weight is exactly 11; round 2 weight is ≥ 17 (exact value not established). Via an SMT solver; the round-constant addition is given to the attacker for free, so these are lower bounds on the true weight |
| **Search evidence, not proof** | Differential beam search finds no usable trail: best aggregate-probability estimates ≈ 2⁻³⁰⁰ by round 2. Linear full-round measurement for two single-bit trails detects no correlation down to ≈ 10⁻⁴ (400–800M samples) |
| **Empirical** | 2-round saturation, no detectable bias, NIST SP 800-22 (20 sequences, all 15 tests pass), PractRand clean through 4 GB, AVX2 implementation bit-identical to scalar |
| **Open** | No closed-form bound over the full construction. No systematic linear trail search; no multi-round linear result. Other attack families (algebraic, integral, boomerang, slide, structured related-key) untested. **No independent cryptanalysis.** |

Two traps worth naming, because the analysis hit both:
- *Single characteristic vs. aggregate differential probability* are different quantities. The SMT
  proof bounds the former; the beam search (`SUMMODE=1`) estimates the latter. They legitimately
  differ (SMT: 2⁻¹¹ for round 1; beam search: ≈ 2⁻⁸·³). Always say which one you mean.
- *Predicted vs. measured linear correlation.* A single trail's product of per-addition
  correlations understates the measured correlation in the cases we checked (1.5-2.5x). We do
  not yet know why (input reuse breaking independence, or the linear-hull effect); our attempted
  test of the first explanation was invalid. See `analysis/linear/README.md`. Predicted values
  are not bounds.

## Quick start

```bash
bash scripts/verify_all.sh
```

Rebuilds (into a temp directory) and re-runs every fast verification — about 20–60 seconds.
Needs `g++` (C++17) and `python3`; `pip install z3-solver` enables the SMT cross-check; AVX2
checks run automatically if your CPU supports it. Expected end of output:
`Summary: 11 passed, 0 failed, 0 skipped.` (If z3 or AVX2 is unavailable you will see fewer passes
and some skips, not failures.)

This verifies that the *tools* are correct. It cannot verify that the *cipher* is secure.

## Layout

```
src/
  ranu_core.h             reference implementation (the specification)
  ranu_core_avx2.h        AVX2 implementation, 8 blocks in parallel
paper/
  ranu_paper.tex / .pdf   the preprint
scripts/
  verify_all.sh           one-command rebuild + re-run of all fast verifications
analysis/
  differential/           carry-pair automaton (dp.h), fast closed-form enumerator
                          (dp_closed.h), exhaustive verifiers, beam-search trail finder
  sat_smt/                Z3 model of the full round; proves exact/partial weight bounds
  linear/                 linear-correlation automaton, exact diffuse+permute backward
                          masks, full-round search and validation (has its own README)
  statistical/            keystream generator for PractRand / NIST STS, 2M-trial SAC test
  simd/                   AVX2 correctness tests, edge cases, benchmark
```

## Reproducing the longer experiments

```bash
# Differential beam search (4 rounds, several starts; seconds):
SUMMODE=1 ./trail_search 4 16 16 32 32 0.5 12:31,12:0,15:31,0:0,5:15
# SMT proofs (minutes; round 2 only gives a partial bound -- see paper):
python3 analysis/sat_smt/sat_trail.py 1 fixed 60000 12 31
python3 analysis/sat_smt/sat_trail.py 2 fixed 90000 12 31
# Full-round linear measurement (minutes at 400-800M samples):
./full_round_search 12 31 800000000
# Statistical suites: see analysis/statistical/keystream_gen.cpp header for piping into
# PractRand and NIST STS (both third-party; not vendored here).
```
Build commands are visible in `scripts/verify_all.sh` (`g++ -O2 -std=c++17 -I src
-I analysis/differential -I analysis/linear`). One caveat: the PractRand
and NIST STS runs were done in a restricted environment that repeatedly killed long background
jobs, so those numbers are first data points rather than exhaustive evaluations, and the paper
labels them that way.

## How to break it

Useful feedback, roughly in order of value: a distinguisher or key-recovery attack on any
number of rounds, a differential or linear characteristic better than reported, a flaw in a
verified tool (every one has an exhaustive cross-check; if you find an input where it is wrong,
that is a high-priority bug), or any attack family listed as untested above. Please open an
issue with a runnable reproduction.

## License and citation

Code (`src/`, `analysis/`, `scripts/`): MIT, see `LICENSE`. Paper: CC BY 4.0.
Citation metadata is in `CITATION.cff` (Will be updated once assigned).
