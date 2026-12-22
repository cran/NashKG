library(NashKG)

matching <- cbind(c(1, -1, -1, 1), c(-1, 1, 1, -1))
stopifnot(identical(nash_gap(list(0:1, 0:1), matching), rep(2, 4)))

# Both deviations carry information even when their posterior shifts cancel.
contrast_covariance <- tcrossprod(c(0, 1, -1, 1))
contrast_fit <- list(covariance = contrast_covariance, high_variance = c(0, 1, 1, 2))
contrast_gradient <- list(anchors = 1L, rivals = matrix(c(2L, 3L), nrow = 1L),
                          weights = matrix(c(1, 1), nrow = 1L), relative_scale = 2)
stopifnot(NashKG:::deviation_reduction(contrast_gradient, contrast_fit, 1, 4L) == 2)

actions <- list(x = seq(0, 1, by = .25), y = seq(0, 1, by = .25))
high <- function(x) c(y = -(x$y - .25)^2 + x$x / 10, x = -(x$x - .75)^2)
low <- function(x) c(x = -(x$x - .50)^2, y = -(x$y - .25)^2)
set.seed(765)
state <- .Random.seed
trial <- solve_rna_game(actions, high, 12.4, low = low, seed = 15L)
again <- solve_rna_game(actions, high, 12.4, low = low, seed = 15L)
stopifnot(identical(trial, again), identical(state, .Random.seed),
          trial$cost <= 12.4 + 1e-12,
          all(diff(trial$evaluations$cost) > 0),
          !anyDuplicated(trial$evaluations[c("point", "fidelity")]),
          all(trial$probability >= 0 & trial$probability <= 1),
          all(is.finite(trial$expected_gap)))

mixed <- list(a = c("left", "right"), b = c(.5, 1),
              c = data.frame(speed = c(1, 2), train = c(TRUE, FALSE)))
payoff <- function(x) c(as.numeric(x$a == "right"), -x$b, x$c$speed)
complete <- solve_rna_game(mixed, payoff, budget = 8)
stopifnot(complete$point == 6L, complete$verified_gap == 0,
          all(complete$observations$high[complete$point, ] == c(1, -.5, 2)),
          all(complete$evaluations$fidelity == "high"),
          complete$probability[complete$point] == 1)

short <- solve_rna_game(list(0:1, 0:1), function(x) c(x[[1]], x[[2]]), 0.1,
                        cost = c(high = .1, low = .02))
stopifnot(nrow(short$evaluations) == 1L, short$cost == 0.1,
          inherits(try(solve_rna_game(list(0:1, 0:1), function(x) 1, 1), silent = TRUE),
                   "try-error"))

stochastic <- function(x) c(y = x$y + rnorm(1, sd = 0.5), x = x$x + rnorm(1, sd = 0.2))
binary <- list(x = 0:1, y = 0:1)
fit <- solve_rna_game(binary, stochastic, budget = 9, seed = 712,
                      noise_variance = list(high = c(y = 0.25, x = 0.04)))
stopifnot(fit$cost == 9, sum(fit$replicates$high) == 9L, max(fit$replicates$high) > 1L,
          all(fit$evaluations$fidelity == "high"), is.na(fit$verified_gap),
          identical(colnames(fit$payoff_calls), names(binary)))
for (i in which(fit$replicates$high > 0L)) {
  rows <- fit$evaluations$point == i
  stopifnot(sum(rows) == fit$replicates$high[i],
            isTRUE(all.equal(colMeans(fit$payoff_calls[rows, , drop = FALSE]),
                             fit$observations$high[i, ])))
}
stopifnot(inherits(try(solve_rna_game(binary, stochastic, budget = 9,
                                     noise_variance = list(high = c(-1, 0))),
                       silent = TRUE), "try-error"))

constant_variances <- function(x) c(y = 0.25, x = 0.04)
callback_fit <- solve_rna_game(binary, stochastic, budget = 9, seed = 712,
                               noise_variance = list(high = constant_variances))
stopifnot(identical(fit, callback_fit))

variable_variances <- function(x) c(y = 0, x = if (x$x == 0 && x$y == 0) 0.01 else 0)
variable_payoff <- function(x) {
  variance <- variable_variances(x)
  c(y = x$y, x = x$x + rnorm(1, sd = sqrt(variance[["x"]])))
}
variable_fit <- solve_rna_game(binary, variable_payoff, budget = 8, initial = 1:4,
                              noise_variance = list(high = variable_variances),
                              stop_when_verified = FALSE)
stopifnot(variable_fit$point == 4L, variable_fit$verified_gap == 0,
          identical(variable_fit$replicates$high, c(5L, 1L, 1L, 1L)),
          identical(variable_fit$observations$high[, "y"], c(0, 0, 1, 1)))

measured <- 0L
dominance <- function(x) {
  measured <<- measured + 1L
  c(x$x, x$y)
}
certified <- solve_rna_game(binary, dominance, budget = 6, initial = 2:4,
                           low = function(x) stop("Unexpected low-fidelity query"))
stopifnot(measured == 3L, certified$point == 4L, certified$verified_gap == 0,
          certified$cost == 3, certified$probability[4] == 1)

resumed <- solve_rna_game(binary, dominance, budget = 1, initial_data = certified$data)
stopifnot(measured == 3L, resumed$point == certified$point, resumed$verified_gap == 0,
          resumed$cost == 0, nrow(resumed$evaluations) == 0L, nrow(resumed$payoff_calls) == 0L,
          identical(resumed$data, certified$data))

archived <- list(point = c(2L, 3L), fidelity = c("high", "low"),
                 payoffs = cbind(y = c(0, 1), x = c(1, 0)))
reused <- solve_rna_game(binary, dominance, budget = 1, initial = c(2L, 4L),
                         initial_data = archived)
stopifnot(measured == 4L, reused$cost == 1, identical(reused$evaluations$point, 4L),
          identical(reused$observations$high[2, ], c(x = 1, y = 0)),
          identical(reused$observations$low[3, ], c(x = 0, y = 1)),
          identical(reused$data$point, c(2L, 3L, 4L)))

more <- solve_rna_game(binary, stochastic, budget = 2, seed = 9009,
                       noise_variance = list(high = constant_variances), initial_data = fit$data)
stopifnot(more$cost == 2, length(more$data$point) == 11L, sum(more$replicates$high) == 11L,
          identical(head(more$data$payoffs, 9L), fit$data$payoffs))
for (i in which(more$replicates$high > 0L)) {
  rows <- more$data$point == i & more$data$fidelity == "high"
  stopifnot(sum(rows) == more$replicates$high[i],
            isTRUE(all.equal(colMeans(more$data$payoffs[rows, , drop = FALSE]),
                             more$observations$high[i, ])))
}
stopifnot(inherits(try(solve_rna_game(binary, stochastic, budget = 1,
                                     initial_data = fit$data), silent = TRUE), "try-error"),
          inherits(try(solve_rna_game(list(x = 1:2, y = 0:1), dominance, budget = 1,
                                     initial_data = certified$data), silent = TRUE), "try-error"))

query_cost <- c(high = 4, low = 1)
high_only <- solve_rna_game(actions, high, 32, cost = query_cost,
                            seed = 321, stop_when_verified = FALSE)
unused_warning <- FALSE
reserved <- withCallingHandlers(
  solve_rna_game(actions, high, 32, low = low, cost = query_cost,
                 seed = 321, stop_when_verified = FALSE),
  rna_low_unused = function(w) {
    unused_warning <<- TRUE
    invokeRestart("muffleWarning")
  }
)
stopifnot(unused_warning)
stopifnot(identical(high_only, reserved), sum(reserved$replicates$high) == 8L)
extra <- solve_rna_game(actions, high, 35, low = low, cost = query_cost,
                        seed = 321, stop_when_verified = FALSE)
stopifnot(sum(extra$replicates$high) == 8L, sum(extra$replicates$low) == 3L,
          extra$cost == 35)
allocated <- solve_rna_game(actions, high, 32, low = low, cost = query_cost,
                             seed = 321, stop_when_verified = FALSE, low_budget = 4)
stopifnot(sum(allocated$replicates$high) == 7L, sum(allocated$replicates$low) == 4L,
          allocated$cost == 32)

# The rectangular screening fits the same models and retains all observations.
archive <- list(point = c(1L, 7L, 13L), fidelity = rep("low", 3L),
                payoffs = rbind(low(list(x = 0, y = 0)), low(list(x = .25, y = .25)),
                                low(list(x = .50, y = .50))))
full <- solve_rna_game(actions, high, 4, initial = c(2L, 8L, 14L, 25L),
                       initial_data = archive, noise_variance = list(low = 0.01, high = 0.002))
screened <- solve_rna_game(actions, high, 4, initial = c(2L, 8L, 14L, 25L),
                           initial_data = archive, noise_variance = list(low = 0.01, high = 0.002),
                           dense_limit = 0L)
stopifnot(identical(full$evaluations, screened$evaluations),
          isTRUE(all.equal(full$payoff_mean, screened$payoff_mean)),
          isTRUE(all.equal(full$model_weights, screened$model_weights)),
          screened$posterior == "screened", is.finite(screened$expected_gap[screened$point]))

large <- list(a = seq(0, 1, length.out = 17L), b = seq(0, 1, length.out = 16L),
              c = c("north", "east", "south", "west"))
large_high <- function(x) c(-(x$a - .3)^2, -(x$b - .7)^2, as.numeric(x$c == "east"))
large_fit <- solve_rna_game(large, large_high, budget = 6, n_draws = 16L,
                            stop_when_verified = FALSE)
stopifnot(large_fit$posterior == "screened", nrow(large_fit$profile_index) == 1088L,
          nrow(large_fit$evaluations) == 6L, !anyDuplicated(large_fit$evaluations$point),
          all(is.finite(large_fit$payoff_mean)), anyNA(large_fit$probability),
          is.finite(large_fit$probability[large_fit$point]))

# Exact verification considers every deviation, including wide action sets.
wide <- list(x = 0:20, y = 0:1)
wide_high <- function(x) c(x$x, x$y)
certificate <- list(point = c(21L, 22:42), fidelity = rep("high", 22),
                    payoffs = cbind(x = c(20, 0:20), y = c(0, rep(1, 21))))
verified_wide <- solve_rna_game(wide, wide_high, budget = 1, initial_data = certificate,
                                n_draws = 16L, dense_limit = 0L)
stopifnot(verified_wide$point == 42L, verified_wide$cost == 0, verified_wide$verified_gap == 0,
          verified_wide$probability[42L] == 1, verified_wide$expected_gap[42L] == 0)

# A favorable deviation can be established before completing a neighborhood.
gap_actions <- list(x = 0:2, y = 0:2)
declining <- function(x) c(-x$x, -x$y)
partial_data <- list(point = 1:2, fidelity = rep("high", 2L),
                     payoffs = cbind(x = c(0, -1), y = c(0, 0)))
partial <- solve_rna_game(gap_actions, declining, 1, initial_data = partial_data,
                          dense_limit = 0L, n_draws = 16L)
stopifnot(partial$gap_lower_bound[2L] == 1, partial$probability[2L] == 0,
          identical(partial$best_gap_bounds, c(lower = 0, upper = Inf)))

neighborhood <- list(point = c(1:4, 7L), fidelity = rep("high", 5L),
                     payoffs = cbind(x = c(0, -1, -2, 0, 0), y = c(0, 0, 0, -1, -2)))
continuing <- solve_rna_game(gap_actions, declining, 2, initial_data = neighborhood,
                             stop_when_verified = FALSE, n_draws = 16L)
stopifnot(continuing$cost == 2, all(continuing$history$point == 1L),
          identical(continuing$best_gap_bounds, c(lower = 0, upper = 0)))

# A noisy payoff can be left unresolved when noiseless comparisons prove a positive minimum.
cycle_payoff <- function(x) c(x = as.numeric(x$x == x$y), y = as.numeric(x$y == ((x$x + 1) %% 3)))
cycle_grid <- expand.grid(x = 0:2, y = 0:2)
cycle_values <- t(vapply(1:9, function(i) cycle_payoff(as.list(cycle_grid[i, ])), numeric(2L)))
cycle_data <- list(point = 1:9, fidelity = rep("high", 9L), payoffs = cycle_values)
cycle_noise <- function(x) c(x = as.numeric(x$x == 0 && x$y == 2), y = 0)
cycle <- solve_rna_game(gap_actions, cycle_payoff, 1, initial_data = cycle_data,
                        noise_variance = list(high = cycle_noise), dense_limit = 0L, n_draws = 16L)
stopifnot(identical(cycle$gap_lower_bound, rep(1, 9L)),
          identical(cycle$best_gap_bounds, c(lower = 1, upper = 1)),
          is.na(cycle$expected_gap[7L]) || cycle$expected_gap[7L] >= 1,
          cycle$verified_gap == 1, all(cycle$probability == 0), cycle$cost == 0,
          nrow(cycle$evaluations) == 0L)
cycle_more <- solve_rna_game(gap_actions, cycle_payoff, 1, initial_data = cycle_data,
                             noise_variance = list(high = cycle_noise), dense_limit = 0L, n_draws = 16L,
                             stop_when_verified = FALSE)
stopifnot(cycle_more$cost == 1, cycle_more$evaluations$point == 7L,
          identical(cycle_more$best_gap_bounds, cycle$best_gap_bounds),
          cycle_more$point == cycle$point)

multi <- list(a = expand.grid(q = 0:3, r = 0:3), b = 0:3)
multi_high <- function(x) c(-(x$a$q - 1)^2 - (x$a$r - 2)^2, -(x$b - 1)^2)
corners <- c(1L, 16L, 49L, 64L)
probed <- solve_rna_game(multi, multi_high, budget = 7, initial = corners,
                         dense_limit = 0L, n_draws = 16L, stop_when_verified = FALSE)
plain <- solve_rna_game(multi, multi_high, budget = 7, initial = corners,
                       dense_limit = 0L, n_draws = 16L, stop_when_verified = FALSE,
                       interior_probe = FALSE)
stopifnot(identical(head(probed$evaluations$point, 4), corners),
          probed$evaluations$point[5] == probed$interior_query, probed$cost == 7,
          probed$interior_query %in% c(22L, 23L, 26L, 27L, 38L, 39L, 42L, 43L),
          plain$cost == 7, is.na(plain$interior_query))
covered <- solve_rna_game(multi, multi_high, budget = 7,
                           initial = c(corners[-1L], probed$interior_query),
                           dense_limit = 0L, n_draws = 16L)
short_probe <- solve_rna_game(multi, multi_high, budget = 6, initial = corners,
                              dense_limit = 0L, n_draws = 16L)
stopifnot(is.na(covered$interior_query), is.na(short_probe$interior_query))

multi_low <- function(x) c(-(x$a$q - 1)^2 - (x$a$r - 1)^2, -(x$b - 2)^2)
paired <- solve_rna_game(multi, multi_high, budget = 31, low = multi_low, cost = query_cost,
                         initial = corners, n_draws = 16L, stop_when_verified = FALSE)
stopifnot(paired$posterior == "dense", paired$interior_query == probed$interior_query,
          paired$cost == 31L, sum(paired$replicates$high) == 7L, sum(paired$replicates$low) == 3L,
          all(paired$evaluations$fidelity[5:7] == "low"),
          identical(paired$evaluations$point[8L], paired$interior_query),
          paired$evaluations$fidelity[8L] == "high")
