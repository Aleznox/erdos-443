# Erdős #443 — exact census of |A_m ∩ A_n| up to 48000: maximum 117

**Finite partial result only.** For Erdős problem #443, with
A_r = {k(r−k) : 1 ≤ k ≤ r/2}, this package computes exactly the
largest |A_m ∩ A_n| over distinct m, n ≤ 48000, all maximising
pairs, and the first n at which each value 1..117 is reached.
The problem itself is already solved (Hegyvári; Cambie): the
intersection is unbounded and subpolynomial. These numbers are
finite data alongside that theorem, not a new asymptotic statement.

## Prior work / credit

- David Balsa, submission `voja22` (VERIFIED 2026-12-27, repo
  davidbp87-droid/erdos-443-product-set-intersections): maximum 63
  over distinct m, n ≤ 12000, attained only at (11188, 11692), with
  thresholds for values 1..63. This package extends that frontier
  by a factor of four and reproduces it exactly as a checkpoint
  (n ≤ 12000: max 63).
- Hegyvári (2025) and Cambie for the theorem itself.
- Searches on 2026-12-29 (erdosproblemaday #443 submissions, web,
  GitHub) located no census beyond 12000 and no maximum above 63
  in this range.

## Result

- **Maximum 117** over distinct m, n ≤ 48000, attained only at
  **(46184, 47416)** and **(45876, 47724)**.
- Checkpoints: max 63 (n ≤ 12000), 76 (18000), 86 (24000),
  96 (30000), 104 (36000), 112 (42000), 117 (48000).
- Thresholds: value 64 first reached at n = 12252, value 100 at
  n = 32226, value 117 at n = 47416. Full table of thresholds
  1..117 with witnesses, and all 53837 pairs with value ≥ 64,
  in `results.txt`.

## Verification

```
gcc -O2 -o census443 census443.c
./census443 48000        # full census, ~2 min, writes results
python3 verify443.py     # independent, stdlib only, seconds, PASS
```

`verify443.py` does not use the C census: it checks direct set
intersections from the definition for every threshold witness with
value ≥ 64, both maximising pairs and Balsa's pair (11188, 11692)
= 63; recounts from scratch to n ≤ 2000 (max 27, thresholds
1..27); brute-forces all pairs m < n ≤ 300; checks internal
consistency of `results.txt`; and rejects negative controls.

## AI assistance

The search, computation and code were produced with AI assistance
(Muse, Meta), declared here and in the submission.
