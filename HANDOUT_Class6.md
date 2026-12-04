# Handout for Claude Code: Class 6 Lab, PriceCallMC

Budget: 70 minutes. Python standard library only. Least code that passes; no classes, CLI, logging, options or unused helpers. Every number in the README must come from a run; report unfinished parts as unfinished.

## Deliverables

All in `Submissions/YildirimTolgahan/Class6/` (touch nothing else in the repo):

| File | Content |
|---|---|
| `mc.py` | `normal_draws`, `grid_draws`, `black_scholes_call`, `price_call_mc_sums`, `price_call_mc` (Welford) |
| `test_mc.py` | `unittest`, each test runs against both pricer versions |
| `bench.py` | timing, accuracy, grid comparison; writes `results.csv` |
| `results.csv` | raw benchmark rows |
| `README.md` | how to run, what changed sums → Welford, grid answers, AI record, commit id |

## Order of work

1. Write `test_mc.py` and stubs that raise `NotImplementedError`; run and confirm the tests fail (15 min).
2. Implement the draws, Black–Scholes and the sums pricer; run all tests (12 min).
3. Add the Welford pricer; rerun the unchanged tests on both (8 min).
4. Add `grid_draws` and the grid comparison (15 min).
5. Run `bench.py` and write the CSV (15 min).
6. Write the README, commit, push (5 min).

## Algorithm

Shared setup, computed once outside the loop:

```
validate: 0 < S0, K, sigma, T < inf       (written as `not (0 < x < inf)`, so NaN is rejected too)
a = S0 * exp((r - sigma²/2) * T)
b = sigma * sqrt(T)
d = exp(-r * T)
```

Per draw: `y = a * exp(b * z) - K`, floored at 0. Accumulate undiscounted payoffs and multiply by `d` once at the end; it is faster and the constant-payoff case stays exact.

**Version 1, running sums** (`price_call_mc_sums`):

```
m, s, s2 = 0, 0.0, 0.0
for z in draws:  m += 1;  if y > 0: s += y; s2 += y*y
if m < 2: raise ValueError
c = s / m
return d*c, d*sqrt(max(s2 - m*c*c, 0.0) / (m-1) / m)
```

The `max(..., 0.0)` is required: rounding can make `s2 - m*c*c` slightly negative and `sqrt` would raise. Use `y*y`, not `y**2`.

**Version 2, Welford** (`price_call_mc`, the submitted default):

```
k, mean, M = 0, 0.0, 0.0
for z in draws:  k += 1; delta = y - mean; mean += delta/k; M += delta*(y - mean)
if k < 2: raise ValueError
return d*mean, d*sqrt(M / (k-1) / k)
```

`M` is a sum of non-negative terms, so no clamp is needed and there is no cancellation.

**Rules that the mean tests will probe**

- Validate parameters before touching `draws`. The pricer is a plain function, not a generator, so the error is raised at call time.
- Iterate `draws` exactly once and count inside the loop. Never call `len()`, index, or `list()` on it: it may be a generator and must stay O(1) in memory.
- Raise `ValueError` for bad parameters and for m < 2 (this covers empty input and one draw).
- Integer draws such as `[0]*7` must work; `0.0` initial values make all arithmetic float.
- An absurd draw (`b*z > 709`) makes `math.exp` raise `OverflowError`. Leave it; do not add handling.
- Speed: bind `exp = math.exp` locally, build `NormalDist().inv_cdf` once at module level, no function call per draw other than `exp`.

**Draw generators** (both are generators, both yield nothing for m = 0):

```
normal_draws(m, seed):  rnd = random.Random(seed).random
                        per draw: u = rnd(); while u == 0.0: u = rnd(); yield INV(u)
grid_draws(m):          for i in 1..m: yield INV((i - 0.5) / m)
```

Use a private `random.Random(seed)`, never the global `random` module state; otherwise "same seed, same result" breaks when tests interleave calls. `random()` never returns 1.0, so only 0 needs a redraw.

**Black–Scholes**: `v = sigma*sqrt(T)`, `d1 = (log(S0/K) + (r + sigma²/2)*T) / v`, price `= S0*Φ(d1) - K*exp(-rT)*Φ(d1 - v)` with `NormalDist().cdf`. No input checks.

## Traps

Each of these was checked against a prototype or read off the slides.

**Reading the slides**
- The PDF text loses superscripts: "K = 109" is K = 10⁹ and "105 draws" is 10⁵ draws. With K = 109 the estimate is not 0.
- The standard error uses the sample variance (divide by m − 1), then divides by m, and is discounted. Only this reproduces 6.9217.
- Do not validate `r`: zero and negative rates are legal. Only S0, K, sigma, T are checked.
- sigma = 0 does not fail by itself in the Monte Carlo formula; without the explicit check it silently returns a price.
- `price_call_mc` returns a 2-tuple of floats, nothing else. `grid_draws` takes only `m`.

**Draws**
- Use exactly `random.Random(seed).random()` and `NormalDist().inv_cdf(u)`, one `u` per draw in order. `random.gauss`, `normalvariate`, `NormalDist.samples` or `random.seed` give different numbers and fail any test that compares draws against a reference.
- Write `import random` and call `random.Random(seed)`, so a test can patch it to return 0. The redraw must be `while u == 0.0`, not `if`: verified with a fake generator returning 0, 0, 0.5.
- Grid index runs 1..m with `(i − 0.5)/m`. Starting at 0 or using `i/m` hits u ≤ 0 or u = 1 and `inv_cdf` raises.

**Pricer**
- On constant draws the sums version returns exactly 0 for the lab's seven-draw case, but not in general: over 2000 random constant inputs the raw `s2 − m·c²` was negative in 843 cases (crash without the clamp) and the clamped SE was nonzero in 867, up to 1.3e-4. Welford returned exactly 0.0 in all 2000.
- Cancellation: with S0 = 1e6, K = 1, r = 0, sigma = 1e-7, 1000 draws (seed 7), the true SE is 0.0032667; sums gives 0.0032994 (1% off), Welford 0.0032667. Add both as new-case tests for Welford and state in the README that sums fails them. Do not patch the sums version beyond the clamp and do not loosen a tolerance to hide it; this failure is the reason for the revision.
- Therefore `price_call_mc` must be the Welford version, since that is the name an external test calls.

**Tests**
- Expected values are hard-coded numbers found by hand, never computed by calling the code under test.
- Coverage: assert the band 184..196, not 190; use 1.96 and the constant 9.9251.
- Record in the README that the tests failed against the stubs before the implementation existed.

**Grid questions**
- Random draws with one seed do not show a clean rate: errors for seed 42 are 3.41, 0.021, 0.709, 0.016, 0.026. Read the random rate from the standard error (3.14, 1.57, 0.49, 0.144, 0.046, a factor √10 per step), not from these errors.
- Against 9.9251 the last grid ratio collapses (0.00040 → 0.00008, factor 5) because 9.9251 is itself rounded by 4.6e-5. Against `black_scholes_call` the errors are 0.428, 0.0374, 0.00362, 0.000356, 0.0000355: a clean factor 10, rate 1/m.
- Grid coverage: at m = 1000 the error is 0.0037 and the reported SE is 0.455, so the interval always contains the truth. The coverage test would report 200 of 200, not 95%.

**Benchmark**
- Time estimation on a list built beforehand, the same list for both versions; timing a generator mixes in draw generation.
- Keep all three repeats in the CSV, report the median; no printing or file writing inside a timed region.
- Run `tracemalloc` after all timing, never during: it slows the loop several-fold. Build the list inside the traced region for the stored case.

**Submission**
- This handout sits at the repo root, which counts as modifying course folders. Remove it (`git rm HANDOUT_Class6.md`) in the submission commit.
- The AI record must be truthful: this code is AI-assisted, and every line has to be explainable by the author.
- Write only numbers a run produced into the README; mark anything not finished as unfinished.

## Tests and verified expected values

Running case `S0=K=100, r=0.04, sigma=0.2, T=1`. These values were checked with a prototype of both versions:

| Test | Expected | Tolerance |
|---|---|---|
| `black_scholes_call` | 9.9251 (9.925054) | 1e-4 |
| Z = (0.5, −1, 1.5, 0, −0.5) | estimate 10.0849, SE 6.9217 | 1e-4 each |
| Seven draws Z = 0 (also as ints) | estimate 1.9409, SE exactly 0.0 | 1e-4, `==` for SE |
| K = 1e9, 1000 draws | (0.0, 0.0) | exact |
| One draw, empty draws, sigma = 0, and S0, K, T ≤ 0, NaN | `ValueError` | |
| Bad parameter with a generator as draws | raises, generator not consumed | |
| Draws passed as generator vs list | identical result | exact |
| Same seed twice | identical; different seed differs | exact |
| Sums vs Welford, seed 42, m = 1e5 | agree | 1e-9 relative |
| New case, Welford only: constant draws with other parameters | SE exactly 0.0 | `==` |
| New case, Welford only: S0 = 1e6, K = 1, r = 0, sigma = 1e-7, `normal_draws(1000, 7)` | SE 0.0032667 | 1e-6 |
| `normal_draws(10**5, 42)` | mean 0.00065, variance 1.0026, share < 1.96 = 0.97495 | see below |
| Coverage, m = 1000, seeds 1..200 | 188 intervals contain 9.9251 | assert 184 ≤ n ≤ 196 |

Tolerances for the 1e5 draws, each about four standard deviations of the statistic: mean ±0.013 (sd = 1/√m = 0.0032), variance ±0.018 (sd = √(2/m) = 0.0045), share ±0.002 (sd = √(0.975·0.025/m) = 0.0005). The coverage band is 190 ± 2 sd with sd = √(200·0.95·0.05) = 3.1. Interval: `abs(est - 9.9251) <= 1.96 * se`.

Run the same test bodies over both pricers with a loop and `subTest`. Never weaken an expected value to make a test pass.

## Benchmark (`bench.py`)

- m ∈ {1e3, 1e4, 1e5, 1e6}, seed 42, three repeats after one warm-up run at m = 1e3, `time.perf_counter`.
- Phase `draws`: time `list(normal_draws(m, 42))`. Phase `estimate`: time the pricer on that stored list, for sums and Welford on the same list. Phase `total`: the sum of both.
- Grid: m ∈ {10, 1e2, 1e3, 1e4, 1e5}, record |Ĉ − C| for grid and for random seed 42, plus the reported SE.
- CSV columns: `version,m,seed,repeat,phase,seconds,estimate,standard_error`; version ∈ {sums, welford, grid}; seed empty for grid. Write the file after all timing; print only the medians, seconds per path, |error| and √m·SE.
- Optional and last: `tracemalloc` peak at m = 1e6, generator vs list.

Reference figures from the prototype, to sanity-check the run: m = 1e6 gives Ĉ = 9.91438, SE = 0.014402, √m·SE = 14.40; estimation takes about 0.11 s and draw generation about 0.13 s.

Grid errors against 9.9251: 0.428, 0.0375, 0.00366, 0.00040, 0.00008 for m = 10..1e5. Record the error against `black_scholes_call(...)` as well (see Traps).

## README answers to cover (a few lines each)

- Sums → Welford: what changed and why (cancellation in `s2 − m·Ĉ²`).
- Grid: the error falls like 1/m, not 1/√m. The reported SE still shrinks like 1/√m and overstates the error, because the points are not independent; it is not a valid error measure. A seed has no meaning: the result is deterministic, so all 200 intervals are the same one and all contain the true value (200 of 200).
- Twelve dimensions with 10 values each needs 10¹² points; a grid wins only in low dimension, which is why quasi-Monte Carlo uses low-discrepancy sequences instead of full grids.
- AI record: which suggestions were accepted, corrected, rejected.
- Commit id of the submission.
