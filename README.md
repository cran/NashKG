# NashKG

NashKG recommends a pure Nash equilibrium or a profile with a small incentive
to deviate when the players' payoffs are expensive to evaluate.

| Function | Use |
| --- | --- |
| `solve_nash_kg()` | Search a deterministic two-player game with one simulator and a fixed call budget. |
| `solve_rna_game()` | Search a finite game with a cost budget and optional noise or a lower-fidelity evaluator. |
| `nash_gap()` | Compute the exact Nash gap at every profile from a complete payoff table. |

## Install from the source archive

```r
install.packages("NashKG_0.11.0.tar.gz", repos = NULL, type = "source")
library(NashKG)
```

## Single-fidelity knowledge gradient

`solve_nash_kg()` is the entry point for the fixed-budget study. Each call
returns both players' payoffs. Per-player Gaussian process mixtures predict
the joint payoff table, and the query rule values information about the
deviations that can change the final recommendation.

```r
actions <- list(east = (0:8) / 8, west = (0:8) / 8)
payoff <- function(x) {
  c(east = -(x$east - 0.35 - 0.2 * x$west)^2,
    west = -(x$west - 0.7 + 0.2 * x$east)^2)
}
fit <- solve_nash_kg(actions, payoff, budget = 10L, initial = c(1, 9, 41, 73, 81))
fit$profile
fit$history
fit$verified_gap
```

The recommended profile minimizes the estimated posterior expected Nash gap
and can be outside the queried set. The final query, recommendation, and
verified gap are reported separately. A verified gap requires observations at
the recommended profile and all its unilateral deviations. The default stops
as soon as a fully observed profile satisfies `epsilon` (zero by default).
Use `stop_when_verified = FALSE` for fixed-length policy comparisons.
Set `acquisition = "pe"` to query by posterior equilibrium probability with
the same payoff model and final recommendation rule. The replication scripts
call this exported function directly.

## General finite-game solver

The two players have smooth, nonquadratic synthetic payoffs. The detailed
function adds a response term to each coarse payoff.

```r
actions <- list(east = (0:5) / 5, west = (0:5) / 5)

low <- function(x) {
  c(east = sin(5 * x$east + 0.8 * x$west) + 0.2 * x$west,
    west = cos(5 * x$west - 0.8 * x$east) + 0.2 * x$east)
}
high <- function(x) {
  low(x) + c(0.15 * sin(8 * x$east + 2 * x$west),
             0.15 * cos(7 * x$west + 2 * x$east))
}

fit <- solve_rna_game(actions, high, budget = 32, low = low,
                      cost = c(high = 4, low = 1), low_budget = 4, seed = 1L)
fit
summary(fit)$calls
fit$model_weights
plot(fit)
```

This run buys four low-fidelity calls. The final transfer weights are about
0.84 and 0.75 for the two players.

The default `low_budget = NULL` uses the remainder after reserving affordable
high-fidelity calls. An explicit cap can fund low-fidelity queries within the
same total budget. With fewer than two previously observed low-fidelity sites,
the pilot needs three distinct paired sites and enough budget for three
low-fidelity calls while reserving two high-fidelity calls. If a run requests
low fidelity and uses none, it signals an `rna_low_unused` warning unless it
stopped on a certificate. Set `low_budget = 0` to disable new low calls.

With at least four distinct high-fidelity sites, conditional leave-one-out
predictive scores may discount transfer. The calculation holds preprocessing
and candidate kernels fixed. Scores from a small design can be unstable.
When enough high-fidelity queries remain, the acquisition score accounts for
the uncertainty each query can resolve in individual unilateral payoff differences.

Each payoff function takes a list of actions and returns one utility per
player, with larger values preferred. Action sets can be numeric or
categorical. For a multi-coordinate action, supply a matrix or data frame
with one action per row. The callback then receives its coordinates as a
named list. Omit the low-fidelity function for a high-fidelity-only run and
provide just `cost = c(high = 4)` if desired. To initialize by action values,
pass a list such as `initial = list(list(east = 0, west = 0.4))`.

The recommendation reports a model-based posterior probability of an
equilibrium within `epsilon`. On irregular payoffs, that probability can
overstate the frequency of exact hits.
`verified_gap` is available once all payoffs needed to compare the recommended
profile with its unilateral deviations have been observed without noise at
high fidelity. It is the largest gain any player can obtain by deviating
alone. For a known payoff table, `nash_gap()` calculates this quantity at
every profile.

`gap_lower_bound` gives the largest gain already established by noiseless
high-fidelity observations at each profile. A positive bound rules out a pure
equilibrium at that profile. `best_gap_bounds` gives lower and upper bounds
on the smallest gap on the grid. Its upper bound comes from the best fully
verified profile and is `Inf` until one is available. When the bounds agree,
the solver recommends a profile that attains the grid minimum. A positive
lower bound on the grid minimum establishes that the game has no pure
equilibrium on the supplied grid.

The solver stops once these observations establish an equilibrium within
`epsilon` or prove the minimum gap on the grid. Pass
`stop_when_verified = FALSE` to continue collecting observations within the budget.

By default the solver caches deterministic evaluations. For stochastic
simulators, provide known observation variances in payoff units squared, for
example `noise_variance = list(high = c(east = 0.04, west = 0.01))`. The
solver can revisit points to reduce uncertainty about their mean payoffs.
If the variance changes with the actions, pass a function in place of the
variance vector. The function takes the same action list as the payoff
callback and returns the known variances at that profile.

Continue a run on the same action grid by passing its observations as
`initial_data`. The budget covers new calls. Existing data enter the model
immediately, including low-fidelity observations from an external simulator.

```r
continued <- solve_rna_game(actions, high, budget = 16, low = low,
                            cost = c(high = 4, low = 1), seed = 2,
                            initial_data = fit$data, low_budget = 0)
```

External observations can be supplied as a list of `point`, `fidelity` and
`payoffs`. `point` indexes the joint grid with the first player's actions
varying fastest. `payoffs` is a matrix with one observation per row and one
column per player.

The default grid limit is 16,384 joint profiles. Up to `dense_limit` (512 by
default), the solver draws from the dense joint posterior. For larger grids,
it computes posterior means in blocks and samples a joint posterior over
shortlisted profiles and their unilateral deviations. Posterior estimates
are available for the shortlisted profiles. Observed payoffs can establish
exact gaps or rule out equilibria elsewhere on the grid. If a
player has more than 20 actions, posterior draws use the 20 most promising
deviations per candidate for that player. Exact verification uses all actions.

The solver may use one existing high-fidelity call to cover the interior in
a noiseless game with multiple graded numeric coordinates for a player. This
occurs only when past evaluations leave that region uncovered and at least
three high-fidelity calls remain. The solution records this profile in
`interior_query`. Set
`interior_probe = FALSE` to use the posterior acquisition throughout.

Continuous actions can be discretized before calling the solver. In games
without a pure equilibrium, the solver searches for a profile with a small
incentive to deviate.

## Methods and replication

The fixed-budget study uses `solve_nash_kg()` directly. Its companion replication
archive supplies the action grids, payoff tables, starting designs, and scripts
for running policies and rebuilding figures. In the separate general solver,
`R/settings.R` records kernel lengths, model weights, and loss constants.

Run `vignette("finite-games", package = "NashKG")` for worked examples or
`citation("NashKG")` for the software citation.

Report issues to the maintainer, Hengliang Wang, at
<wanghl66@njust.edu.cn>. Include the action sets, a reproducible payoff
function, and the output of `sessionInfo()`.
