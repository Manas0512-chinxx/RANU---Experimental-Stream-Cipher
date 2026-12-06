# Linear cryptanalysis toolkit

```
lin.h                   carry-state automaton for exact linear correlation of modular addition,
                         derived from scratch. General two-variable and add-a-constant variants.
lin_verify.cpp            exhaustive verification: EVERY mask triple at N=6 (262,144 cases, both
                         variants) plus random N=8 samples, against true brute force.
lin_port.py              Python port, cross-checked against the C++ version (60 cases at N=32).
validate_algebra.py       backward mask-propagation model for one word's ARX computation (5
                         chained additions + 1 XOR), with XOR-accumulation for the two inputs
                         (nb1, nb2) each used TWICE in one word. Also measures the real cipher.
validate_strong.py        small search + measurement for one word at clearly-nonzero targets.
diagnose_gap.py            RECORD OF A NEGATIVE RESULT: an attempted test of why predicted and
                         measured correlation differ. The test is invalid (see below); kept so
                         the dead end is documented rather than silently dropped.
diffuse_mask.py            EXACT backward mask propagation through diffuse+permute (pure linear;
                         no search; no correlation loss). 4,000 random checks, zero exceptions.
full_round_search.cpp      full-round tool: all 16 words' backward ARX searches, cross-word mask
                         accumulation, exact diffuse+permute inversion, and direct measurement
                         on the real round function. Prints no predicted/measured ratio when the
                         measurement is below its noise floor.
```

## What is established

- **The correlation automaton is exact** (exhaustive at N=6, sampled at N=8 and N=32).
- **The diffuse+permute backward map is exact** (no search involved).
- **For one word, with clearly nonzero predictions** (target masks 0x1, 0x80000000, 0x7):
  predicted 0.0333 / 0.0584 / 0.0271, measured 0.0836 / 0.1089 / 0.0401 (4M samples,
  noise about +-0.0015). Same sign, same order of magnitude, far above noise. This is good
  evidence the mask bookkeeping is right: wrong bookkeeping would give measured ~ 0.
- **Full-round measurement is model-independent.** For a chosen pair of masks (input, output)
  the tool measures that pair's correlation directly on the real round function. The model only
  proposes which pair to measure; it is not needed to interpret the result.

## What is NOT established

- **Why measured exceeds predicted.** Predicted is one trail's product of per-addition
  correlations; measured is the true correlation of the end masks. Two standard explanations:
  (H1) input reuse breaks piling-up's independence; (H2) the linear-hull effect, where other
  intermediate-mask trails with the same end masks add in. `diagnose_gap.py` tried to test H1 by
  forcing second uses to mask 0, but that makes the correlation identically 0 (an addition with an
  unmasked uniform operand and a nonzero output mask has no correlation), so it cannot
  discriminate. An earlier write-up of this toolkit wrongly described that test as confirming H1.
  **The cause is open.**
- Any result beyond **round 1** and beyond the **two spot-checked single-bit targets**.
- Whether those two pairs are the *best* linear approximations (no systematic mask-space search).
- Any proven bound.

## Full-round results (round 1, two single-bit output-mask targets)

| Output mask | Single-trail product (naive) | Largest measurement |
|---|---|---|
| word 12, bit 31 | 7.33e-10 | -2.91e-05 at 800,000,000 samples (noise floor ~1.06e-04) |
| word 0, bit 0   | 5.96e-10 | -5.82e-05 at 400,000,000 samples (noise floor ~1.50e-04) |

Noise floor here means 3/sqrt(N). Both measurements are below it; for the first target the sign
changed between a 50M-sample run (+2.48e-05) and the 800M run, as expected for a true value
near zero. Reading: **no correlation detected for these two mask pairs down to about 1e-4.**
That says nothing about other mask pairs, and the single-trail product (~1e-9) is not a bound.

## Build and run

```bash
g++ -O2 -std=c++17 -Wall lin_verify.cpp -o lin_verify -I. && ./lin_verify
python3 diffuse_mask.py
g++ -O2 -std=c++17 -Wall full_round_search.cpp -o full_round_search -I.
./full_round_search 12 31 800000000     # word, bit, validation sample count
```
