library(NashKG)

actions <- list(a = 0:2, b = 0:2)
payoff <- function(x) c(-abs(x$a - 1), -abs(x$b - 1))
set.seed(712)
before <- .Random.seed
verified <- solve_nash_kg(actions, payoff, budget = 9,
                          initial = c(2, 4, 5, 6, 8))
stopifnot(identical(.Random.seed, before), verified$certified,
          verified$point == 5, verified$verified_gap == 0,
          length(verified$queried) == 5)

for (acquisition in c("kg", "pe")) {
  calls <- 0
  observe <- function(x) {
    calls <<- calls + 1
    payoff(x)
  }
  fit <- solve_nash_kg(actions, observe, budget = 9, initial = c(1, 9),
                       acquisition = acquisition, pe_draws = 64,
                       stop_when_verified = FALSE)
  stopifnot(calls == 9, length(unique(fit$queried)) == 9, fit$point == 5,
            fit$verified_gap == 0, fit$certified, identical(.Random.seed, before))
}

matching_pennies <- function(x) {
  gain <- if (x$a == x$b) 1 else -1
  c(gain, -gain)
}
full <- solve_nash_kg(list(a = 0:1, b = 0:1), matching_pennies, budget = 4,
                     initial = list(list(a = 0, b = 0)), pe_draws = 32)
stopifnot(!full$certified, full$verified_gap == 2, length(full$queried) == 4)
