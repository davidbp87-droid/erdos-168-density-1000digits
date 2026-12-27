# Erdős #168 — density constant ρ to 1000 digits (conditional)

**Finite computation, not a solution; no prize.** This package does not
decide irrationality or transcendence of ρ (see Limitations).
Erdős Problem #168 asks for lim F(N)/N, F(N) the largest subset of
{1,…,N} with no triple {n,2n,3n}, and whether the limit ρ is irrational.

## Result

Conditional on the Li–Li–Yang formula (arXiv:2612.11149, 7 Dec 2026;
τ(t)=min_c(N_c(t)−γ_c(t)), Lean-formalised by its authors, not re-proved
here) and the Graham–Spencer–Witsenhausen series
ρ=(1/3)Σ_{k∈K}1/d_k over 3-smooth d_k, ρ to 1000 decimal digits is

```
0.80096575500655898909042032638808241322472498911028458781919045603644708044249630
02189508775171146713184414943565390233083447437435515845571145546504349992052014
12481296188286011998290338267664466629035803085324992742826046437050228066820804
30865306604768727267970276265732467455109021585519024390612712583833919559974789
94755926728009679478161834700127850530799706983827918134826017763583864977119134
69122628806639713044703470766789162074176408037502399483360014982385771314750299
98104753222987541420356515333772341867278381835067139697965783560548808161797900
08079628795389907799119724141015769911106390957715432713021363961224887148681792
49900680503256866611435509423083128476137849077582398881960589558271469514254925
73500266694167449823588834354692992535662786739840634168871673902681649970086008
08082182254541033985640875322794196416514629984863615849765563623837541913615744
89781691736088130482087912814419230884597226552085644981224129143996261998154978
5283146928819133217601010523676019453980
```

Rigorous interval width < 3×10^-1081 (tail bound below), so all 1000
digits are determined. Also f(4091360)=2727574 for the auxiliary
f(k)=k−τ(d_k), with controls f(5000)=3335, f(5020)=3347.

Prior record located 2026-12-27: OEIS A386439 (35 digits, Eberhard);
Li–Li–Yang print about 63 digits; David Balsa's earlier computation
170 digits (EPAD rxf6d0, VERIFIED conditional, 2026-12-24). Novelty
checked 2026-12-27 before computing and again before packaging:
OEIS A386439/A057561/A004059, Zenodo/DataCite Dec-2026 #168 items,
EPAD #168 submissions (170 digits; finite-strip irrationality;
denominator bounds). No computation beyond 170 digits located — a
negative search, not a priority proof. This extends 170 → 1000 digits;
it is an immediate computational corollary of the cited formula, not a
new theorem. Correction 2026-12-27 (EPAD verdict j8adv2, VERIFIED
conditional on Li–Li–Yang; reviewer reran the code, computed the
series independently — all 1000 digits agree — and matched an exact
solver not using the formula for every k ≤ 220): the novelty check
above missed a Zenodo deposit by Yi Yu claiming ρ is transcendental
(see Limitations), and more digits on their own would add little to
the problem (reviewer's assessment, accepted here).

## Method

`compute168.py 3600 1000 result168.json`: all 3-smooth 2^a3^b≤2^3600
(4,091,360 points, b≤2271) sorted by a+b·log2(3) (minimum adjacent gap
6.3×10^-5, float-key error ≪10^-12; exact integer check code included
for gaps <10^-7, none occurred). Incremental N_c, row lengths ℓ_0..ℓ_3,
γ from Li–Li–Yang eq. (2): γ_c=1 if ℓ_0−ℓ_1=2 and c≡ℓ_0−1 (mod 3), or
if (ℓ_0−ℓ_1,ℓ_1−ℓ_2,ℓ_2−ℓ_3)=(1,2,2) and c≡ℓ_0 (mod 3), else 0.
Series summed by rows in fixed point at scale 10^1150 (one floor per
row, error <2272 scale units).

Tail: ρ−partial ≤ (1/3)Σ_{2^a3^b>2^3600}2^-a3^-b. For each b≤2271 the
inner geometric sum is <2·2^-3600 (first term <2^-3600, ratio 1/2);
for b>2271 it is ≤3·2^-3600 in total (Σ_a2^-a=2, Σ_{b>2271}3^-b
=3^-2271/2 and 3^2271>2^3600/3). Hence tail <(1/3)(2272·2^-3599
+3·2^-3600) < 3×10^-1081.

## Verification (adversarial, `verify168.py`)

- Brute-force minimum corner cover agrees with the τ formula for k≤22.
- Direct τ(t) recount from staircase rows (exact row lengths) at
  k=22,100,1000,5000,5020,10000,50000,100000,500000,1000000,2000000,
  4091360.
- Alternative series ρ=1−(1/3)Σ(τ(v)−τ(v−1))/v, independently rescanned,
  gives the same 1000 digits within its tail interval.
- Controls: f(5000)=3335, f(5020)=3347, first 170 digits match the
  previously VERIFIED computation.
- Negative controls: wrong γ index differs at 934 of first 2000 k;
  perturbed last digit rejected.
- Pilot E=600 reproduces the 170-digit result and f(114057)=76039.

`./run.sh` regenerates and verifies (Python 3 + NumPy, a few minutes).
Correction clean-copy check 2026-12-27: `nice -n 10 python3
verify168.py result168.json` in a fresh copy — ALL CHECKS PASS
(clean_verify_2026-12-27.log); the full regeneration was not rerun
for this text-only correction.

## Limitations

- Conditional: everything rests on the Li–Li–Yang formula
  (arXiv:2612.11149). Its proof was not re-checked here, and the EPAD
  reviewer (j8adv2) likewise did not check it. The VERIFIED verdict is
  conditional on that formula.
- Unchecked transcendence claim: Yi Yu has deposited a claim on
  Zenodo (DOI 10.5281/zenodo.25646723, dated 26 December 2026 per the
  EPAD reviewer) that ρ is transcendental, which would settle the
  irrationality question if correct. It is cited here only as an
  unchecked claim, not as a fact: the EPAD reviewer explicitly did
  not check it, and neither did we; it is not used anywhere in this
  package. Existence/author/claim were corroborated 2026-12-27 from
  the reviewer's note and a public listing of Zenodo deposits of
  24–26 December 2026 (which quotes 'there has been no human peer
  review'); a direct fetch of the Zenodo record returned HTTP 403
  that day, so its exact title and metadata were not independently
  confirmed here.
- Digits alone do not bear on irrationality; per the reviewer, more
  digits would add little.

## Disclosure

Signed David Balsa <davidbp87@gmail.com>; consent to publish: yes.
Produced by Muse (Meta), model Muse Spark 1.3, with adversarial
self-review; David authorised the work and publication and did not
personally check the mathematics. Not human peer reviewed.
