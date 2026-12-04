# Handout for Claude Code: Class 6 Lab, PriceCallMC

Goal: the smallest standard-library Python submission that is fast, numerically stable and survives hostile tests. Budget 70 minutes. All numbers below come from a prototype run (CPython 3.13); your run must reproduce them before anything is written into the README.

## 1. Bar to beat

The earlier submissions in `Submissions/YildirimTolgahan/` were correct and fast, but large: Class 3 has 401 lines of code, 603 lines of tests, a 9 KB README, NumPy, a dataclass, `--quick`/`--slow` flags, tests that run 2 to 15 minutes and 3 MB of CSV; the folder as a whole is 9.5 MB with an audit tree and dashboards. This lab grades the opposite ("minimal, functioning code", "no bells and whistles").

Keep from the earlier work: independent oracles, extreme-value tests, tests recorded as failing first, every figure taken from a run.

Hard limits for this one:

| Item | Limit |
|---|---|
| Files | exactly five, in `Submissions/YildirimTolgahan/Class6/` |
| `mc.py` | at most 60 lines |
| `test_mc.py` | at most 120 lines, whole suite under 15 seconds |
| `bench.py` | at most 70 lines, under 1 minute |
| `README.md` | at most 40 lines |
| Not allowed | third-party packages, classes, dataclasses, argparse or flags, logging, plots, dashboards, audit or archive folders, type-checking of inputs, custom error messages beyond one short string |

Touch nothing outside `Class6/`. If this handout is in the repository, `git rm` it in the submission commit.

## 2. Files

| File | Content |
|---|---|
| `mc.py` | `normal_draws`, `grid_draws`, `black_scholes_call`, `price_call_mc_sums`, `price_call_mc` |
| `test_mc.py` | `unittest`; shared tests loop over both pricers with `subTest` |
| `bench.py` | timing, accuracy, grid comparison; writes `results.csv` |
| `results.csv` | raw rows from `bench.py` |
| `README.md` | run commands, what changed and why, grid answers, AI record, commit id |

## 3. Order of work

1. Tests plus stubs raising `NotImplementedError`; run, confirm failure, note it (15 min).
2. Draws, Black–Scholes, sums pricer; all shared tests pass (12 min).
3. Welford pricer; rerun the unchanged tests on both (8 min).
4. `grid_draws` and grid comparison (10 min).
5. `bench.py`, CSV (15 min).
6. README, commit, push, record the commit id (10 min).

## 4. Algorithm

Shared setup, once per call and before `draws` is touched:

```
if not (0 < S0 < inf and 0 < K < inf and 0 < sigma < inf and 0 < T < inf): raise ValueError
a = S0 * exp((r - sigma*sigma/2) * T);  b = sigma * sqrt(T);  d = exp(-r * T)
```

Written this way the check also rejects NaN. Do not check `r`: zero and negative rates are legal. Payoffs are accumulated undiscounted; `d` is applied once at the end.

**Version 1, `price_call_mc_sums`: the slide algorithm, literal.**

```
m = 0; s = s2 = 0.0
for z in draws:
    m += 1
    y = a * exp(b * z) - K
    if y > 0: s += y; s2 += y * y
if m < 2: raise ValueError
c = s / m
return d * c, d * sqrt(max(s2 - m * c * c, 0.0) / (m - 1) / m)
```

The clamp is required: `s2 - m*c*c` goes negative by rounding and `sqrt` raises.

**Version 2, `price_call_mc`: Welford on the positive payoffs, zeros merged at the end.**

```
zs = log(K / a) / b                      # payoff is zero exactly when z <= zs
m = k = 0; mean = M = 0.0
for z in draws:
    m += 1
    if z <= zs: continue                 # no exp for out-of-the-money draws
    y = a * exp(b * z) - K
    k += 1; delta = y - mean; mean += delta / k; M += delta * (y - mean)
if m < 2: raise ValueError
M += k * (m - k) / m * mean * mean       # merge the m - k zero payoffs
mean *= k / m
return d * mean, d * sqrt(M / (m - 1) / m)
```

Why this is the submitted default:

- Stable: `M` only ever adds non-negative terms, so there is no cancellation and no clamp.
- Fast: at m = 10⁶ it takes 0.074 s, against 0.111 s for plain Welford and 0.083 s for the sums version, because about half the draws skip `exp` and the update.
- The merge line is the standard formula for combining two groups, here one group of `k` values with mean `mean` and one of `m − k` zeros. Explain it in one comment.
- Write the test as `z <= zs: continue`, never `if z > zs:`; a NaN draw must reach the arithmetic and surface as NaN, not be counted as a zero.

If the skip cannot be finished and explained in time, submit plain Welford (drop the `zs` lines and the merge, floor `y` at 0) and say so in the README.

**Draws** (generators; `INV = NormalDist().inv_cdf` built once at module level):

```
normal_draws(m, seed): rnd = random.Random(seed).random
                       repeat m times: u = rnd(); while u == 0.0: u = rnd(); yield INV(u)
grid_draws(m):         for i in range(1, m + 1): yield INV((i - 0.5) / m)
```

**Black–Scholes**: `v = sigma*sqrt(T)`, `d1 = (log(S0/K) + (r + sigma*sigma/2)*T) / v`, price `S0*Φ(d1) − K*exp(−rT)*Φ(d1 − v)` with `NormalDist().cdf`. No input checks.

## 5. Traps

**Slides**
- Superscripts are lost in copied text: "K = 109" means 10⁹, "105 draws" means 10⁵.
- Standard error = discounted sample standard deviation (divide by m − 1) over √m. Only this gives 6.9217.
- sigma = 0 does not fail on its own; without the explicit check it returns a price.
- Return a 2-tuple of floats. `grid_draws` takes only `m`.

**Draws**
- Exactly `random.Random(seed).random()` and `inv_cdf`, one `u` per draw in order. `gauss`, `normalvariate`, `NormalDist.samples` or `random.seed` give other numbers and break any reference comparison.
- Use `import random` and call `random.Random(seed)` so a test can patch it. The redraw is a `while`: a fake source returning 0, 0, 0.5 must yield one draw, 0.0.
- Grid index 1..m with `(i − 0.5)/m`; starting at 0 or using `i/m` makes `inv_cdf` raise.

**Pricer**
- Iterate `draws` once, count inside the loop; no `len()`, `list()` or indexing. It may be a generator.
- Validation comes first: with sigma = 0 and a `draws` object whose `__iter__` raises, the result must be `ValueError`.
- Integer draws (`[0] * 7`) must work.
- `ValueError` for bad parameters, for one draw and for no draws.
- A draw with `b*z > 709` raises `OverflowError` from `exp`. Leave it.
- The sums version is only exact on the lab's seven-draw case. Over 2000 random constant inputs its raw variance was negative 843 times and the clamped standard error nonzero 867 times, up to 1.3e-4; Welford gave exactly 0.0 every time. With S0 = 1e6, K = 1, r = 0, sigma = 1e-7 the sums standard error is 1% off. State this in the README; do not hide it with a looser tolerance or patch version 1 beyond the clamp.

**Benchmark**
- Estimation is timed on a list built beforehand, the same list for both versions.
- Nothing is printed or written inside a timed region; all three repeats go to the CSV.
- `tracemalloc` runs after all timing.

**Grid questions**
- One seed shows no clean rate for random draws (errors 3.41, 0.021, 0.709, 0.016, 0.026); read the 1/√m rate from the standard error.
- Against the rounded 9.9251 the last grid step drops by 5, not 10. Measure against `black_scholes_call` too.

## 6. Tests

Running case `P = (100, 100, 0.04, 0.2, 1)`. Expected values are literals, never computed by the code under test.

Shared, both pricers:

| Test | Expected |
|---|---|
| `black_scholes_call(*P)` | 9.9251 within 1e-4 |
| Z = (0.5, −1, 1.5, 0, −0.5) | 10.0849 and 6.9217, each within 1e-4 |
| `[0] * 7` and `[0.0] * 7` | 1.9409 within 1e-4; standard error `== 0.0` |
| K = 1e9, `normal_draws(1000, 1)` | `(0.0, 0.0)` |
| One draw; no draws; sigma = 0; S0, K, sigma, T each 0, negative, NaN | `ValueError` |
| sigma = 0 with `draws` whose `__iter__` raises | `ValueError`, iterator untouched |
| Generator against the same draws as a list | equal |
| Same seed twice equal; seeds 1 and 2 differ | |
| Oracle: 300 random parameter sets (seeded), m from 2 to 400; reference `d*fsum(ys)/m` and `d*statistics.stdev(ys)/sqrt(m)` from payoffs computed in the test | relative 1e-9 (prototype: worst 1.3e-14) |
| Estimate non-increasing in K over (50, 90, 100, 110, 200), same draws | |
| Coverage: m = 1000, seeds 1..200, `abs(est − 9.9251) <= 1.96*se` | count is 188; assert 184 ≤ count ≤ 196 |

New cases, `price_call_mc` only (the README says version 1 fails the first two):

| Test | Expected |
|---|---|
| Constant draws for 200 random (S0, z, m) | standard error `== 0.0` |
| S0 = 1e6, K = 1, r = 0, sigma = 1e-7, `normal_draws(1000, 7)` | standard error 0.0032667 within 1e-6 |
| Scale: (100c, 100c) for c in 1e-100, 1e-6, 1e6, 1e100 | estimate and standard error scale by c, relative 1e-12 |

Draws:

| Test | Expected |
|---|---|
| `normal_draws(10**5, 42)` | mean within 0.013 of 0, variance within 0.018 of 1, share below 1.96 within 0.002 of 0.975 (prototype: 0.00065, 1.0026, 0.97495) |
| `random.Random` patched to return 0, 0, 0.5 | one draw, 0.0 |
| `list(grid_draws(4))` | symmetric about 0, increasing, first value `inv_cdf(0.125)` = −1.1503 within 1e-4 |
| `normal_draws(0, 1)` and `grid_draws(0)` | empty |

Tolerances are about four standard deviations of each statistic: mean 1/√m = 0.0032, variance √(2/m) = 0.0045, share √(0.975·0.025/m) = 0.0005. The coverage band is 190 ± 2·√(200·0.95·0.05) = 190 ± 6.

## 7. Benchmark

- m in 10³, 10⁴, 10⁵, 10⁶; seed 42; one warm-up at 10³; three repeats; `time.perf_counter`.
- Phases: `draws` (build the list), `estimate` (pricer on that list), `total` (their sum). Versions `sums` and `welford` use the same list.
- Version `grid`: m in 10, 10², 10³, 10⁴, 10⁵, priced with `price_call_mc`; also price random draws (seed 42) at those m.
- CSV header: `version,m,seed,repeat,phase,seconds,estimate,standard_error`. Seed is empty for grid. Written after all timing.
- Printed summary only: median seconds and seconds per path per phase, estimate, standard error, |error| against 9.9251 and against Black–Scholes, √m × standard error.
- Last and only if time remains: `tracemalloc` peak at 10⁶, generator against list.

Check the run against the prototype: at m = 10⁶ the estimate is 9.91438, the standard error 0.014402 and √m × standard error 14.40. Grid errors against Black–Scholes are 0.428, 0.0374, 0.00362, 0.000356, 0.0000355.

## 8. README, at most 40 lines

- Run: `python -m unittest -v` and `python bench.py`, from the folder (works in PowerShell and bash).
- Tests failed against the stubs before implementation: yes or no, as it happened.
- Revision: sums to Welford with skipped zero payoffs; which tests version 1 fails and why (cancellation in `s2 − m·Ĉ²`); measured speed of both.
- Grid: error falls like 1/m against 1/√m. The reported standard error assumes independent draws, so it overstates the grid error (0.455 reported against 0.0037 actual at m = 1000) and is not a valid error measure. A seed has no meaning; the coverage test would count 200 of 200.
- Twelve dimensions at 10 values each need 10¹² points; grids only win in low dimension, which is why quasi-Monte Carlo uses low-discrepancy sequences.
- AI record, truthful: accepted, corrected and rejected suggestions.
- Unfinished parts named as unfinished. Commit id.
