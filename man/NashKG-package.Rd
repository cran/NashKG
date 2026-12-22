\name{NashKG-package}
\alias{NashKG-package}
\alias{NashKG}
\docType{package}
\title{Knowledge Gradient for Finite Nash Equilibrium Search}
\description{
Searches black-box games for a pure Nash equilibrium or a profile with
a small incentive to deviate. The Nash gap of a profile is the largest
payoff improvement available to any player by changing its own action.
}
\details{
\code{\link{solve_nash_kg}} takes one deterministic joint payoff function
and a call budget. It uses Gaussian process payoff models and an
active-contrast knowledge gradient to select queries. This is the solver
used in the fixed-budget study. Use \code{acquisition = "pe"} to compare with
posterior equilibrium-probability sampling under the same payoff model.

\code{\link{solve_rna_game}} accepts more general finite action sets,
noisy observations with known variances, and an optional lower-fidelity
evaluator. It uses a separate acquisition rule and a cost budget.

\code{\link{nash_gap}} computes exact gaps when the payoff table is complete.
For a worked example, run \code{vignette("finite-games", package = "NashKG")}.
}
