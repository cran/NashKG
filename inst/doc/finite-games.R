### R code from vignette source 'finite-games.Rnw'

###################################################
### code chunk number 1: single_fidelity
###################################################
library(NashKG)
actions <- list(east = (0:4) / 4, west = (0:4) / 4)
payoff <- function(x) {
  c(east = -(x$east - 0.35 - 0.2 * x$west)^2,
    west = -(x$west - 0.7 + 0.2 * x$east)^2)
}
fit <- solve_nash_kg(actions, payoff, budget = 9,
                     initial = c(1, 5, 13, 21, 25))
fit$profile
fit$history


###################################################
### code chunk number 2: fit
###################################################
library(NashKG)
actions <- list(east = (0:5) / 5, west = (0:5) / 5)
low <- function(x) {
  c(east = sin(5 * x$east + 0.8 * x$west) + 0.2 * x$west,
    west = cos(5 * x$west - 0.8 * x$east) + 0.2 * x$east)
}
high <- function(x) {
  low(x) + c(0.15 * sin(8 * x$east + 2 * x$west),
             0.15 * cos(7 * x$west + 2 * x$east))
}
solution <- solve_rna_game(actions, high, 32, low = low,
                           cost = c(high = 4, low = 1), low_budget = 4)
summary(solution)$calls
solution$model_weights


###################################################
### code chunk number 3: history
###################################################
plot(solution)
