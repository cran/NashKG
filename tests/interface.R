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
fit <- solve_rna_game(actions, high, 32, low = low,
                      cost = c(high = 4, low = 1), low_budget = 4)
stopifnot(summary(fit)$calls[["low"]] == 4L,
          all(fit$model_weights$transfer_weight > 0.5),
          any(grepl("Grid minimum gap bounds", capture.output(print(fit)))))
off <- withCallingHandlers(
  solve_rna_game(actions, high, 32, low = low, cost = c(high = 4, low = 1), low_budget = 0),
  rna_low_unused = function(w) stop("Zero pilot requests should run quietly"))
single_cost <- solve_rna_game(actions, high, 32, cost = c(high = 4))
stopifnot(identical(off, single_cost))

mixed <- list(a = factor(c("left", "right")), b = c(0.5, 1),
              c = data.frame(speed = c(1, 2), rail = c(TRUE, FALSE)))
payoff <- function(x) c(as.numeric(x$a == "right"), -x$b, x$c$speed)
tuples <- list(list(c = list(rail = FALSE, speed = 2), b = 1, a = factor("left")),
               list(a = "right", b = 0.5, c = list(speed = 1, rail = TRUE)))
tuple_fit <- solve_rna_game(mixed, payoff, 8, initial = tuples)
index_fit <- solve_rna_game(mixed, payoff, 8, initial = c(7L, 2L))
stopifnot(identical(tuple_fit, index_fit),
          summary(tuple_fit)$minimum_certified, summary(tuple_fit)$epsilon_certified)

path <- tempfile(fileext = ".pdf")
grDevices::pdf(path)
plot(fit, which = "probability")
plot(fit)
invisible(grDevices::dev.off())
stopifnot(file.info(path)$size > 0)
unlink(path)
