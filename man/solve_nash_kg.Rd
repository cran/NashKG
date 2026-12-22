\name{solve_nash_kg}
\alias{solve_nash_kg}
\title{Search a Deterministic Two-Player Game under a Query Budget}
\usage{
solve_nash_kg(actions, payoff, budget, initial = NULL,
  acquisition = c("kg", "pe"), kernel = c("general", "mixed", "additive"),
  recommendation = c("risk", "plug_in"), epsilon = 0,
  stop_when_verified = TRUE, draws = 64L, pe_draws = 8192L,
  seed = 27183L, pe_seed = 82367L, max_profiles = 512L)
}
\arguments{
  \item{actions}{A list of two finite numeric action vectors, optionally named.}
  \item{payoff}{Function taking a named profile list and returning the two
  finite, deterministic payoffs in player order, or named by player.}
  \item{budget}{Maximum number of simulator calls, including initialization.}
  \item{initial}{Unique grid indices or a list of named action tuples.
  The first player varies fastest. The default spreads up to five initial
  sites over the grid indices.}
  \item{acquisition}{Active-contrast knowledge gradient or posterior
  probability of equilibrium. Both use the same posterior and recommendation.}
  \item{kernel}{Use the general, combined, or nearly additive spatial library.
  All members of the selected library have equal prior weight.}
  \item{recommendation}{Minimize the posterior mean gap (\code{"risk"}) or the
  equilibrium gap evaluated at posterior mean payoffs (\code{"plug_in"}).}
  \item{epsilon}{Nonnegative gap tolerance for observation-based verification.}
  \item{stop_when_verified}{Stop and recommend a verified profile with gap
  at most \code{epsilon} when one is available.}
  \item{draws,pe_draws}{Positive even counts of antithetic draws for risk and
  probability of equilibrium, respectively.}
  \item{seed,pe_seed}{Integer seeds for the two banks of draws. The random
  number state is restored on return.}
  \item{max_profiles}{Grid size limit for dense covariance computation.}
}
\value{
  A list with the recommended \code{profile} and grid \code{point}, the
  \code{queried} grid indices in design order, and \code{verified_gap}
  (\code{NA} when a relevant observation is missing). The logical
  \code{certified} indicates whether the recommendation's verified gap is at
  most \code{epsilon}. The \code{observations} matrix records both payoffs,
  with \code{NA} at unqueried profiles. The \code{history} records each query
  and the risk and plug-in recommendations after each budget increment.
}
\description{
  Fits a Gaussian process mixture for each player's payoffs and scores each
  new query by its expected effect on the Nash gap of the final
  recommendation. Active unilateral payoff differences from joint posterior
  draws provide the linearization used by the knowledge gradient.
}
\details{
  Recommendations can be unqueried profiles. Verification uses the observed
  payoff at a profile and at every unilateral alternative. The full grid,
  when affordable, gives an exact minimum gap even when no pure equilibrium
  exists. The simulator returns both players' payoffs at the same profile.
}
\references{
Frazier, P., Powell, W. and Dayanik, S. (2009).
The knowledge-gradient policy for correlated normal beliefs.
\emph{INFORMS Journal on Computing}, 21(4), 599--613.
\doi{10.1287/ijoc.1080.0314}

Picheny, V., Binois, M. and Habbal, A. (2019).
A Bayesian optimization approach to find Nash equilibria.
\emph{Journal of Global Optimization}, 73, 171--192.
\doi{10.1007/s10898-018-0688-0}
}
\seealso{\code{\link{nash_gap}}, \code{\link{solve_rna_game}}}
\examples{
actions <- list(a = seq(0, 1, by = 0.25), b = seq(0, 1, by = 0.25))
payoff <- function(x) c(-(x$a - 0.5)^2, -(x$b - 0.75)^2)
fit <- solve_nash_kg(actions, payoff, budget = 8L, initial = c(1, 5, 21, 25))
fit$profile
fit$history
}
