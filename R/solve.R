solve_rna_game <- function(actions, high, budget, low = NULL,
                           cost = c(high = 1, low = 0.2), initial = NULL,
                           epsilon = 0, n_draws = 96L, seed = 1L,
                           max_profiles = 16384L, noise_variance = list(),
                           stop_when_verified = TRUE, initial_data = NULL,
                           low_budget = NULL, dense_limit = 512L, interior_probe = TRUE) {
  if (!is.function(high) || (!is.null(low) && !is.function(low))) {
    stop("Supply payoff functions for the available fidelities.", call. = FALSE)
  }
  scalar_number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  valid_cost_names <- identical(names(cost), "high") && is.null(low) ||
    length(cost) == 2L && setequal(names(cost), c("high", "low"))
  if (!scalar_number(budget) || budget <= 0 || !is.numeric(cost) ||
      !valid_cost_names ||
      any(!is.finite(cost) | cost <= 0) || budget < cost[["high"]]) {
    stop("Supply positive named query costs and a budget covering a high-fidelity evaluation.",
         call. = FALSE)
  }
  if (length(cost) == 1L) cost <- c(cost, low = 0.2)
  if (!scalar_number(epsilon) || epsilon < 0 || !scalar_number(n_draws) ||
      n_draws < 16L || n_draws %% 2L || !scalar_number(max_profiles) ||
      max_profiles < 1L || max_profiles != floor(max_profiles) ||
      !scalar_number(dense_limit) || dense_limit < 0L || dense_limit != floor(dense_limit) ||
      !scalar_number(seed) || seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("Supply a nonnegative epsilon, an even draw count of at least 16, a grid limit and an integer seed.",
         call. = FALSE)
  }
  if (!is.logical(stop_when_verified) || length(stop_when_verified) != 1L || is.na(stop_when_verified)) {
    stop("stop_when_verified must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(interior_probe) || length(interior_probe) != 1L || is.na(interior_probe)) {
    stop("interior_probe must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(low_budget) && (!scalar_number(low_budget) || low_budget < 0 || low_budget > budget)) {
    stop("low_budget must be NULL or a number between zero and budget.", call. = FALSE)
  }
  space <- game_space(actions, max_profiles, materialize_deviations = FALSE)
  n <- nrow(space$ids)
  players <- ncol(space$ids)
  cost_tolerance <- 32 * .Machine$double.eps * budget
  high_cap <- min(n, floor((budget + cost_tolerance) / cost[["high"]]))
  profiles <- seq_len(n)
  dense <- n <= dense_limit
  coordinates <- action_coordinates(space)
  basis <- action_features(space)
  if (dense) {
    space$deviations <- game_deviations(space)
    distance <- game_distance(space, coordinates = coordinates)
    joint <- Reduce(`+`, distance) / players
    kernels <- kernel_bank(distance, joint, space, action_basis = basis)
  } else {
    joint <- function(column) {
      drop(Reduce(`+`, game_distance(space, profiles, column, coordinates))) / players
    }
  }
  force(initial)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  noise <- game_noise(noise_variance, space)
  past <- initial_observations(initial_data, space, noise)
  prior_high <- unique(past$point[past$fidelity == "high"])
  repeatable <- lapply(noise, function(x) rowSums(x > 0) > 0)
  deterministic <- !any(repeatable$high)
  set.seed(seed)
  if (is.null(initial)) {
    initial <- if (length(prior_high)) prior_high else {
      maximin_profiles(joint, min(high_cap, max(2L, min(2L * players + 1L, floor(high_cap / 2L)))), n)
    }
  }
  if (is.list(initial)) {
    initial <- vapply(initial, action_profile_id, integer(1), space = space)
  }
  if (!is.numeric(initial) || !length(initial) || sum(!initial %in% prior_high) > high_cap ||
      anyNA(initial) || any(initial != floor(initial) | initial < 1L | initial > n) ||
      anyDuplicated(initial)) {
    stop("Initial profiles must be distinct, affordable grid indices or action tuples.",
         call. = FALSE)
  }

  normals <- lapply(seq_len(players), function(i) {
    z <- matrix(rnorm(n * (n_draws / 2L)), n)
    cbind(z, -z)
  })
  lookahead <- matrix(rnorm(12L * players), 12L)
  lookahead <- rbind(lookahead, -lookahead)
  observed <- list(high = matrix(NA_real_, n, players), low = matrix(NA_real_, n, players))
  colnames(observed$high) <- colnames(observed$low) <- colnames(space$ids)
  counts <- list(high = integer(n), low = integer(n))
  calls <- c(high = 0L, low = 0L)
  evaluations <- history <- payoff_calls <- list()
  spent <- function() sum(calls * cost[names(calls)])
  remember <- function(point, fidelity, value) {
    count <- counts[[fidelity]][point]
    average <- if (count == 0L) value else {
      old <- observed[[fidelity]][point, ]
      old * (count / (count + 1L)) + value / (count + 1L)
    }
    exact <- noise[[fidelity]][point, ] == 0
    if (count > 0L && any(value[exact] != observed[[fidelity]][point, exact])) {
      stop(sprintf("Conflicting noiseless %s payoffs at profile %d.", fidelity, point), call. = FALSE)
    }
    average[exact] <- value[exact]
    observed[[fidelity]][point, ] <<- average
    counts[[fidelity]][point] <<- count + 1L
  }
  evaluate <- function(point, fidelity) {
    if (spent() + cost[[fidelity]] > budget + cost_tolerance ||
        (counts[[fidelity]][point] > 0L && !repeatable[[fidelity]][point])) {
      stop("Invalid evaluation requested.")
    }
    fun <- if (fidelity == "high") high else low
    value <- query_payoffs(fun, space, point, fidelity)
    remember(point, fidelity, value)
    calls[[fidelity]] <<- calls[[fidelity]] + 1L
    evaluations[[length(evaluations) + 1L]] <<- data.frame(
      point = point, fidelity = fidelity, cost = spent())
    payoff_calls[[length(payoff_calls) + 1L]] <<- setNames(value, colnames(space$ids))
  }
  for (i in seq_along(past$point)) remember(past$point[i], past$fidelity[i], past$payoffs[i, ])
  for (point in initial[counts$high[initial] == 0L]) evaluate(point, "high")
  observed_gaps <- function() {
    high <- observed$high
    high[noise$high > 0] <- NA_real_
    gaps <- grid_gaps(high, space, partial = TRUE)
    incumbent <- which.min(gaps$exact)
    upper <- if (length(incumbent)) gaps$exact[incumbent] else Inf
    lower <- min(gaps$lower)
    gaps$minimum <- c(lower = lower, upper = upper)
    gaps$certified <- if (is.finite(upper) && (upper <= epsilon || lower >= upper)) {
      incumbent
    } else integer()
    gaps
  }
  bounds <- observed_gaps()
  verified <- function() stop_when_verified && length(bounds$certified) > 0L

  low_cap <- 0
  if (!verified() && !is.null(low) && (any(counts$high == 0L) || !deterministic)) {
    remaining <- budget - spent()
    high_cost <- cost[["high"]]
    high_slots <- floor((remaining + cost_tolerance) / high_cost)
    slack <- max(0, remaining - high_slots * high_cost)
    allowance <- if (is.null(low_budget)) min(0.2 * budget, slack) else low_budget
    low_cap <- max(0, min(allowance, remaining - 2 * high_cost))
    if (sum(counts$low > 0L) < 2L) {
      available_pairs <- initial[counts$low[initial] == 0L]
      paired_count <- min(rna_fidelity_defaults$max_pairs, length(available_pairs),
                          floor((low_cap + cost_tolerance) / cost[["low"]]))
      if (paired_count >= rna_fidelity_defaults$min_pairs) {
        for (point in head(available_pairs, paired_count)) evaluate(point, "low")
      }
    }
  }
  scale <- pmax(apply(observed$high[initial, , drop = FALSE], 2L, stable_sd),
                sqrt(colMeans(noise$high[initial, , drop = FALSE])))
  refine_contrasts <- budget - spent() + cost_tolerance >= 3 * cost[["high"]]
  probe <- if (interior_probe && deterministic && refine_contrasts && !verified()) {
    interior_profile(space, basis, which(counts$high > 0L))
  } else NA_integer_
  interior_query <- NA_integer_
  point <- integer()
  repeat {
    forced <- bounds$certified
    if (dense) {
      fits <- lapply(seq_len(players), function(p) {
        fit_game_player(observed$high[, p], observed$low[, p], kernels[[p]], counts,
                        noise$high[, p], noise$low[, p])
      })
      advice <- posterior_decision(fits, space$deviations, normals, epsilon, scale)
      targets <- candidates <- profiles
    } else {
      active <- screen_decision(space, coordinates, basis, observed, counts, noise, scale,
                                normals, epsilon, repeatable, c(forced, point))
      fits <- active$fits
      advice <- active$decision
      targets <- active$targets
      candidates <- active$candidates
    }
    choice <- if (length(forced)) match(forced, targets) else advice$point
    point <- targets[choice]
    if (is.finite(bounds$exact[point])) {
      probability <- as.numeric(bounds$exact[point] <= epsilon)
      expected_gap <- bounds$exact[point]
    } else {
      probability <- if (bounds$lower[point] > epsilon) 0 else advice$probability[choice]
      expected_gap <- max(bounds$lower[point], advice$expected_gap[choice])
    }
    history[[length(history) + 1L]] <- data.frame(
      cost = spent(), point = point, low = calls[["low"]], high = calls[["high"]],
      probability = probability, expected_gap = expected_gap)
    if (verified()) break
    next_query <- allocate_fidelity(advice, fits, lookahead, lapply(counts, `[`, candidates),
                                    lapply(repeatable, `[`, candidates), cost,
                                    budget - spent() + cost_tolerance,
                                    low_cap - calls[["low"]] * cost[["low"]] + cost_tolerance,
                                    refine_contrasts)
    if (is.null(next_query)) break
    query <- candidates[next_query$point]
    if (next_query$fidelity == "high" && !is.na(probe)) {
      query <- interior_query <- probe
      probe <- NA_integer_
    }
    evaluate(query, next_query$fidelity)
    if (next_query$fidelity == "high") bounds <- observed_gaps()
  }
  if (!is.null(low) && (is.null(low_budget) || low_budget > 0) &&
      calls[["low"]] == 0L && !verified()) {
    warning(structure(list(
      message = paste("No new low-fidelity evaluations were used.",
                      "Check the budget slack or set a positive low_budget."),
      call = NULL),
      class = c("rna_low_unused", "warning", "condition")))
  }
  evidence <- data.frame(player = colnames(space$ids),
                         transfer_weight = vapply(fits, `[[`, numeric(1), "transfer"),
                         additive_weight = vapply(fits, `[[`, numeric(1), "additive"),
                         quadratic_weight = vapply(fits, `[[`, numeric(1), "quadratic"))
  paid <- if (length(evaluations)) do.call(rbind, evaluations) else {
    data.frame(point = integer(), fidelity = character(), cost = numeric())
  }
  values <- if (length(payoff_calls)) do.call(rbind, payoff_calls) else {
    past$payoffs[integer(), , drop = FALSE]
  }
  data <- list(point = c(past$point, paid$point), fidelity = c(past$fidelity, paid$fidelity),
               payoffs = rbind(past$payoffs, values), actions = space$tables, noise = noise)
  probability <- expected_gap <- rep(NA_real_, n)
  probability[targets] <- advice$probability
  expected_gap[targets] <- pmax(advice$expected_gap, bounds$lower[targets])
  certified <- is.finite(bounds$exact)
  probability[bounds$lower > epsilon] <- 0
  probability[certified] <- as.numeric(bounds$exact[certified] <= epsilon)
  expected_gap[certified] <- bounds$exact[certified]
  structure(list(profile = action_profile(space, point), point = point, budget = budget,
                 cost = spent(), evaluations = paid, payoff_calls = values, data = data,
                 replicates = as.data.frame(counts),
                 history = do.call(rbind, history), profile_index = space$ids,
                 observations = observed, model_weights = evidence,
                 probability = probability, expected_gap = expected_gap,
                 posterior = if (dense) "dense" else "screened",
                 interior_query = interior_query,
                 payoff_mean = advice$payoff_mean, verified_gap = bounds$exact[point],
                 gap_lower_bound = bounds$lower, best_gap_bounds = bounds$minimum,
                 epsilon = epsilon),
            class = "rna_game_solution")
}

print.rna_game_solution <- function(x, ...) {
  cat(sprintf("NashKG recommendation (profile %d, cost %.4g of %.4g)\n",
              x$point, x$cost, x$budget))
  print(x$profile)
  cat(sprintf("Posterior equilibrium probability: %.3f\n", x$probability[x$point]))
  if (is.finite(x$verified_gap)) cat(sprintf("Recommended profile gap: %.4g (verified)\n", x$verified_gap))
  bounds <- x$best_gap_bounds
  state <- if (is.finite(bounds[["upper"]]) && bounds[["lower"]] >= bounds[["upper"]]) {
    "certified"
  } else "unresolved"
  cat(sprintf("Grid minimum gap bounds: [%.4g, %.4g] (%s)\n",
              bounds[["lower"]], bounds[["upper"]], state))
  invisible(x)
}

summary.rna_game_solution <- function(object, ...) {
  bounds <- object$best_gap_bounds
  epsilon <- if (is.null(object$epsilon)) 0 else object$epsilon
  list(profile = object$profile, point = object$point,
       calls = table(factor(object$evaluations$fidelity, levels = c("high", "low"))),
       cost = object$cost, budget = object$budget,
       probability = object$probability[object$point],
       expected_gap = object$expected_gap[object$point],
       verified_gap = object$verified_gap, best_gap_bounds = bounds,
       minimum_certified = is.finite(bounds[["upper"]]) && bounds[["lower"]] >= bounds[["upper"]],
       epsilon_certified = is.finite(object$verified_gap) && object$verified_gap <= epsilon,
       model_weights = object$model_weights)
}

plot.rna_game_solution <- function(x, which = c("gap", "probability"),
                                   xlab = "Cumulative query cost", ylab = NULL,
                                   type = "s", ...) {
  which <- match.arg(which)
  column <- if (which == "gap") "expected_gap" else "probability"
  if (is.null(ylab)) {
    ylab <- if (which == "gap") "Expected equilibrium gap" else "Posterior equilibrium probability"
  }
  graphics::plot(x$history$cost, x$history[[column]], xlab = xlab, ylab = ylab,
                 type = type, ...)
  invisible(x)
}
