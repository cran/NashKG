\name{solve_rna_game}
\alias{solve_rna_game}
\alias{summary.rna_game_solution}
\alias{plot.rna_game_solution}
\title{Solve a Finite Black-Box Game with a Simulation Budget}
\usage{
solve_rna_game(actions, high, budget, low = NULL,
  cost = c(high = 1, low = 0.2), initial = NULL,
  epsilon = 0, n_draws = 96L, seed = 1L, max_profiles = 16384L,
  noise_variance = list(), stop_when_verified = TRUE, initial_data = NULL,
  low_budget = NULL, dense_limit = 512L, interior_probe = TRUE)
\method{summary}{rna_game_solution}(object, ...)
\method{plot}{rna_game_solution}(x, which = c("gap", "probability"),
  xlab = "Cumulative query cost", ylab = NULL, type = "s", ...)
}
\arguments{
\item{actions}{A list of at least two players' finite action sets. Each set is a
  vector, matrix, or data frame with one action per row. Numeric coordinates are
  scaled to their observed range. Character, factor, and logical coordinates are
  categorical. The list names identify the players.}
\item{high, low}{High- and optional low-fidelity payoff functions. Each receives
  a named list holding one action per player and returns one finite numeric value
  per player. A multi-coordinate action is a list of its coordinate values.
  Return larger values for better outcomes. Use player names or player order for
  the returned payoffs. If a function is stochastic, supply the corresponding
  observation variances.}
\item{budget}{Total cost available for payoff evaluations, including initialization.}
\item{cost}{Positive costs named \code{high} and \code{low}.
  When \code{low = NULL}, a single cost named \code{high} is sufficient.}
\item{initial}{Optional row indices of initial high-fidelity profiles in the
  Cartesian product, with the first player's action varying fastest. A list of
  named action tuples in the same form as the payoff function's input is also
  accepted. The default
  reuses available high-fidelity data or starts with a space-filling design sized
  to the budget. An explicit design pays for any listed profiles with no prior
  high-fidelity observation.}
\item{epsilon}{Tolerance in payoff units for the reported posterior equilibrium
  probability and the verified stopping rule.}
\item{n_draws}{Even number of posterior draws, at least 16.}
\item{seed}{Nonnegative integer seed for the initial design and posterior samples.}
\item{max_profiles}{Maximum number of joint profiles to construct.}
\item{noise_variance}{Optional list with entries \code{high} and \code{low}.
  Each entry is one known per-evaluation observation variance shared by all
  players, or a vector of variances in player order or named by player.
  To specify profile-dependent variances, supply a deterministic function
  taking the same action list as the payoff callback and returning a scalar
  or vector. It is evaluated at every profile before the search.
  Variances are on the original payoff scale squared. Omitted entries are zero.
  The model assumes independent,
  zero-mean Gaussian observation errors across calls and players.}
\item{stop_when_verified}{Whether to stop when noiseless high-fidelity
  observations establish a deviation gap of at most \code{epsilon} or prove
  the minimum gap on the grid. Use
  \code{FALSE} to continue collecting observations within the budget.}
\item{initial_data}{Optional past observations. Pass the \code{data} component
  of a previous result, or a list with \code{point} (profile row indices),
  \code{fidelity} (one \code{"high"} or \code{"low"} per observation), and
  \code{payoffs} (a numeric matrix with one row per observation and one column
  per player). Named columns are matched to player names. Use the same action
  grid, payoff functions and observation variances. Past observations need to be
  independent of new evaluations when observation noise is present. Only new
  calls are charged against \code{budget}.}
\item{low_budget}{Optional spending cap for new low-fidelity calls. By default,
  the solver uses only budget left over after reserving all affordable
  high-fidelity calls. An explicit cap allows low-fidelity calls to use a larger
  share of the same total budget. Setting it to zero disables new low-fidelity
  calls. The solver reserves at least two high-fidelity calls before probing
  the cheap fidelity. With fewer than two previously observed low-fidelity
  sites, the pilot requires at least three distinct paired calls and enough
  allowance for three low-fidelity evaluations (\code{3 * cost["low"]}).
  A warning of class
  \code{rna_low_unused} is issued if there are no new low-fidelity evaluations
  with a nonzero or automatic cap, unless search stops on a certificate.}
\item{dense_limit}{Maximum grid size for drawing the dense joint posterior.
  Larger grids use a screened posterior. Set it to zero to use the screened
  method at any grid size. The dense posterior has quadratic storage in the
  number of profiles and cubic factorization time.}
\item{interior_probe}{Allow the first adaptive high-fidelity evaluation to
  cover a profile near the center of the numeric coordinates. This applies to noiseless
  games where a player has at least two numeric coordinates with three or more
  levels each, the observed profiles leave the interior uncovered, and the
  remaining budget after initialization covers at least three high-fidelity
  calls. The evaluation uses the existing budget.}
\item{object, x}{A solved game returned by \code{solve_rna_game}.}
\item{which}{History quantity to plot. The gap is in the original payoff units.}
\item{xlab, ylab, type}{Axis labels and plot type.}
\item{...}{Additional arguments passed to \code{plot}; unused by \code{summary}.}
}
\description{Finds a joint action with a small incentive for unilateral deviation.
  A Gaussian process mixture adapts to additive, interacting or quadratic
  payoff structures and may
  borrow from a cheap simulator through linear or nonlinear transfer. The method
  sets the initial design and fidelity purchases from the budget and observations.}
\details{The score balances posterior equilibrium probability and a smooth loss
  on unilateral payoff improvements. The recommendation gives more weight
  to the posterior mean gap when the data support a quadratic model.
  Player-specific scales estimated from the
  initial high-fidelity evaluations enter the search score. Reported gaps use the
  original payoff units. Deterministic evaluations are cached.
  If a profile has positive observation variance, subsequent evaluations at
  the same profile can refine its estimate of the expected payoff.
  An optional cheap fidelity is probed when the budget permits. Conditional
  leave-one-out predictive scores can reduce its influence once four distinct
  high-fidelity sites are observed. The calculation holds preprocessing and
  candidate covariance matrices fixed. Scores based on a few points can be unstable.
  Later query scores approximate the effect of a low-fidelity observation on
  the high-fidelity model.
  When the remaining budget after initialization covers at least three high-fidelity
  queries, the high-fidelity ranking also favors reducing uncertainty in payoff
  differences near probable equilibria. In screened mode, posterior means are
  computed in blocks across the entire grid. The estimated deviation gaps
  and distance to observations identify candidates for joint posterior draws
  and acquisition. When a player has over 20 available actions, the joint
  draws for that player use the 20 highest-priority deviations per candidate.
  Exact verification always checks all unilateral deviations.}
\value{An object of class \code{rna_game_solution}. \code{profile} and
  \code{point} give the recommended actions and their grid index.
  \code{evaluations} and \code{payoff_calls} record paid calls and the
  corresponding individual payoff vectors for this run. \code{observations} and
  \code{replicates} record profile-level means and counts from all evaluations.
  \code{data} contains the individual evaluations, including supplied past data,
  and can initialize a later run. The history starts at the cost of new calls.
  \code{history} records successive recommendations.
  \code{payoff_mean}, \code{probability},
  and \code{expected_gap} contain posterior estimates by profile. The
  probabilities are conditional on the working model and can be overconfident
  for irregular payoffs. In screened
  mode, \code{probability} and \code{expected_gap} are estimated for shortlisted
  profiles, and \code{payoff_mean} covers the entire grid. Profiles outside
  the shortlist have \code{NA} where exact observations leave the quantity
  undetermined. \code{posterior} identifies the sampling method.
  \code{interior_query} gives the profile index of the interior evaluation
  when one was made, or \code{NA} otherwise.
  \code{verified_gap} is computed when the high-fidelity payoffs needed for
  every unilateral comparison have been observed without noise, and is
  \code{NA} otherwise. \code{gap_lower_bound} contains the largest observed
  noiseless high-fidelity deviation gain at each profile, bounded below by
  zero. \code{best_gap_bounds} is a named vector of bounds on the minimum gap
  across the grid. The lower bound is the minimum of the profile bounds and
  the upper bound is the smallest exactly verified gap, or \code{Inf} if no
  gap has been verified. Equal finite bounds certify the minimum and the
  solver recommends a profile attaining it. \code{model_weights} contains the
  posterior weights for transfer, near-additive and quadratic models for
  each player. \code{summary()} returns query counts, recommendation metrics,
  and separate flags for an epsilon equilibrium and a certified grid minimum.
  \code{plot()} draws the recommendation history and invisibly returns the solution.}
\seealso{\code{\link{solve_nash_kg}}, \code{\link{nash_gap}}}
\examples{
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
summary(fit)$calls
fit$model_weights
}
