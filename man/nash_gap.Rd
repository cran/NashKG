\name{nash_gap}
\alias{nash_gap}
\title{Compute Nash Gaps on a Complete Payoff Grid}
\usage{nash_gap(actions, payoffs)}
\arguments{
\item{actions}{A list of player action sets, as in \code{\link{solve_rna_game}}.}
\item{payoffs}{A complete numeric matrix with one row per joint profile and one
  column per player in list order. The first player's action varies fastest.}
}
\description{Returns the largest gain available to any player from a unilateral
  deviation, for each joint profile. Exact pure Nash equilibria have a gap of zero.}
\value{A numeric vector in the row order of \code{payoffs}.}
\examples{
payoffs <- cbind(c(1, -1, -1, 1), c(-1, 1, 1, -1))
nash_gap(list(0:1, 0:1), payoffs)
}
