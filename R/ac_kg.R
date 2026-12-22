kg_kernel_bank <- function(space, family) {
  coordinates <- action_coordinates(space)
  grid <- cbind(coordinates[[1L]][[1L]][space$ids[, 1L]],
                coordinates[[2L]][[1L]][space$ids[, 2L]])
  joint_distance <- as.matrix(stats::dist(grid))^2
  distance <- lapply(1:2, function(i) outer(grid[, i], grid[, i], "-")^2)
  n <- nrow(grid)
  families <- if (family == "mixed") c("general", "additive") else family
  lapply(1:2, function(i) {
    unlist(lapply(families, function(kind) {
      additive <- kind == "additive"
      lengths <- if (additive) c(0.18, 0.32, 0.65) else c(0.18, 0.40, 0.85)
      unlist(lapply(lengths, function(ell) {
        joint <- matern52(joint_distance, ell)
        own <- matern52(distance[[i]], ell)
        if (additive) {
          main <- 0.70 * own + 0.30 * matern52(distance[[3L - i]], 1.3 * ell)
          return(list(0.998 * main + 0.002 * joint, 0.95 * main + 0.05 * joint))
        }
        main <- 0.60 * own + 0.40 * matern52(distance[[3L - i]], ell)
        list(0.72 * joint + 0.26 * main + diag(0.02, n),
             0.30 * joint + 0.34 * main + diag(0.36, n))
      }), recursive = FALSE)
    }), recursive = FALSE)
  })
}

kg_initial_scale <- function(obs) {
  deviation <- if (nrow(obs) == 1L) rep(0, 2L) else apply(obs, 2L, sd)
  list(mean = colMeans(obs), sd = pmax(deviation, 1e-6))
}

kg_fit <- function(payoffs, scale, kernels) {
  ids <- which(is.finite(payoffs[, 1L]))
  lapply(1:2, function(i) {
    y <- (payoffs[ids, i] - scale$mean[i]) / scale$sd[i]
    fits <- lapply(kernels[[i]], function(kernel) gp_condition(3 + kernel, ids, y))
    evidence <- vapply(fits, `[[`, numeric(1), "evidence")
    weights <- exp(evidence - max(evidence))
    weights <- weights / sum(weights)
    means <- lapply(fits, `[[`, "mean")
    mu <- Reduce(`+`, Map(`*`, means, weights))
    covariance <- Reduce(`+`, Map(function(fit, kernel, weight) {
      weight * (3 + kernel - crossprod(fit$white) + tcrossprod(fit$mean - mu))
    }, fits, kernels[[i]], weights))
    mu[ids] <- y
    covariance[ids, ] <- covariance[, ids] <- 0
    list(mean = scale$mean[i] + scale$sd[i] * mu, covariance = scale$sd[i]^2 * covariance)
  })
}

kg_normals <- function(n, draws, seed) {
  set.seed(seed)
  lapply(1:2, function(i) {
    z <- matrix(rnorm(n * (draws %/% 2L)), n)
    cbind(z, -z)
  })
}

kg_draw_payoffs <- function(fits, normals) {
  lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]
    n <- length(fit$mean)
    scale <- max(diag(fit$covariance), 1e-12)
    factor <- chol(fit$covariance / scale + diag(1e-9, n))
    fit$mean + sqrt(scale) * crossprod(factor, normals[[i]])
  })
}

kg_active_contrasts <- function(draws, deviations) {
  n <- nrow(draws[[1L]])
  n_draws <- ncol(draws[[1L]])
  row_id <- rep(seq_len(n), n_draws)
  worst <- matrix(0, n, n_draws)
  challenger <- winner <- matrix(0L, n, n_draws)
  for (i in seq_along(deviations)) {
    dev <- deviations[[i]]
    for (action in seq_len(ncol(dev))) {
      target <- dev[, action]
      improvement <- draws[[i]][target, , drop = FALSE] - draws[[i]]
      higher <- improvement > worst
      worst[higher] <- improvement[higher]
      challenger[higher] <- rep(target, n_draws)[higher]
      winner[higher] <- i
    }
  }
  gradients <- lapply(seq_along(draws), function(i) {
    active <- winner == i
    counts <- matrix(tabulate(row_id[active] + n * (challenger[active] - 1L), nbins = n^2), n)
    (counts - diag(rowSums(counts), n)) / n_draws
  })
  list(loss = rowMeans(worst), gradients = gradients)
}

kg_probability <- function(fits, groups, normals, observed) {
  draws <- kg_draw_payoffs(fits, normals)
  marginal <- lapply(seq_along(fits), function(i) {
    draw <- draws[[i]]
    draw[observed, ] <- fits[[i]]$mean[observed]
    probability <- numeric(nrow(draw))
    for (row in seq_len(nrow(groups[[i]]))) {
      ids <- groups[[i]][row, ]
      values <- draw[ids, , drop = FALSE]
      best <- do.call(pmax, lapply(seq_along(ids), function(j) values[j, ]))
      probability[ids] <- rowMeans(values == rep(best, each = length(ids)))
    }
    probability
  })
  marginal[[1L]] * marginal[[2L]]
}

kg_quadrature <- function(order) {
  jacobi <- matrix(0, order, order)
  k <- seq_len(order - 1L)
  jacobi[cbind(k, k + 1L)] <- jacobi[cbind(k + 1L, k)] <- sqrt(k)
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(nodes = decomposition$values, weights = decomposition$vectors[1L, ]^2)
}

kg_influence <- function(fits) {
  lapply(fits, function(fit) sweep(fit$covariance, 2L,
                                  sqrt(pmax(diag(fit$covariance), 1e-12)), "/"))
}

kg_score <- function(loss, gradients, influence, quadrature) {
  sensitivity <- Map(`%*%`, gradients, influence)
  remaining <- numeric(ncol(influence[[1L]]))
  for (i in seq_along(quadrature$nodes)) {
    first <- loss + sensitivity[[1L]] * quadrature$nodes[i]
    for (j in seq_along(quadrature$nodes)) {
      best <- apply(first + sensitivity[[2L]] * quadrature$nodes[j], 2L, min)
      remaining <- remaining + quadrature$weights[i] * quadrature$weights[j] * best
    }
  }
  pmax(min(loss) - remaining, 0)
}

solve_nash_kg <- function(actions, payoff, budget, initial = NULL,
                          acquisition = c("kg", "pe"),
                          kernel = c("general", "mixed", "additive"),
                          recommendation = c("risk", "plug_in"), epsilon = 0,
                          stop_when_verified = TRUE, draws = 64L, pe_draws = 8192L,
                          seed = 27183L, pe_seed = 82367L, max_profiles = 512L) {
  acquisition <- match.arg(acquisition)
  kernel <- match.arg(kernel)
  recommendation <- match.arg(recommendation)
  whole <- function(x, minimum) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= minimum &&
      x <= .Machine$integer.max && x == floor(x)
  }
  if (!is.list(actions) || length(actions) != 2L ||
      !all(vapply(actions, function(x) is.numeric(x) && is.null(dim(x)), logical(1)))) {
    stop("Supply one numeric action vector per player.", call. = FALSE)
  }
  if (!is.function(payoff) || !whole(budget, 1L) || !whole(max_profiles, 1L) ||
      !whole(seed, 0L) || !whole(pe_seed, 0L) ||
      !whole(draws, 2L) || draws %% 2L != 0 ||
      !whole(pe_draws, 2L) || pe_draws %% 2L != 0 ||
      !is.numeric(epsilon) || length(epsilon) != 1L || !is.finite(epsilon) || epsilon < 0 ||
      !is.logical(stop_when_verified) || length(stop_when_verified) != 1L ||
      is.na(stop_when_verified)) {
    stop("Supply valid payoff, budget, epsilon, draw counts, seeds and grid limit.", call. = FALSE)
  }
  space <- game_space(actions, max_profiles)
  n <- nrow(space$ids)
  budget <- min(budget, n)
  if (is.null(initial)) {
    initial <- unique(as.integer(round(seq(1, n, length.out = min(5L, budget)))))
  } else if (is.list(initial)) {
    initial <- vapply(initial, action_profile_id, integer(1), space = space)
  }
  if (!is.numeric(initial) || !length(initial) || anyNA(initial) ||
      any(!initial %in% seq_len(n)) || anyDuplicated(initial) || length(initial) > budget) {
    stop("Initial profiles must be unique grid indices or named tuples within budget.",
         call. = FALSE)
  }
  initial <- as.integer(initial)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  observed <- matrix(NA_real_, n, 2L)
  for (i in sort(initial)) observed[i, ] <- query_payoffs(payoff, space, i, "high")
  scale <- kg_initial_scale(observed[sort(initial), , drop = FALSE])
  kernels <- kg_kernel_bank(space, kernel)
  normals <- kg_normals(n, draws, seed)
  pe_normals <- if (acquisition == "pe") kg_normals(n, pe_draws, pe_seed)
  quadrature <- kg_quadrature(5L)
  groups <- lapply(space$deviations, unique)
  history <- vector("list", budget - length(initial) + 1L)
  queried <- initial
  query <- NA_integer_
  fallback <- FALSE
  for (step in seq_along(history)) {
    fits <- kg_fit(observed, scale, kernels)
    decision <- kg_active_contrasts(kg_draw_payoffs(fits, normals), space$deviations)
    posterior_mean <- do.call(cbind, lapply(fits, `[[`, "mean"))
    expected <- which.min(decision$loss)
    plug_in <- which.min(profile_gaps(posterior_mean, space$deviations))
    point <- if (recommendation == "risk") expected else plug_in
    verified <- grid_gaps(observed, space, partial = TRUE)$exact
    certificate <- which(is.finite(verified) & verified <= epsilon)
    verified_stop <- stop_when_verified && length(certificate) > 0L
    if (verified_stop) point <- certificate[which.min(verified[certificate])]
    if (length(queried) == n) point <- which.min(verified)
    history[[step]] <- data.frame(budget = length(queried), query = query,
                                  fallback = fallback, expected_gap_point = expected,
                                  plug_in_point = plug_in, point = point)
    if (step == length(history) || verified_stop) break

    high <- seq_len(n) %in% queried
    if (acquisition == "kg") {
      score <- kg_score(decision$loss, decision$gradients, kg_influence(fits), quadrature)
      cutoff <- 1e-12
    } else {
      score <- kg_probability(fits, groups, pe_normals, high)
      cutoff <- 0
    }
    score[high] <- -Inf
    fallback <- max(score) <= cutoff
    if (fallback) {
      variance <- Reduce(`+`, lapply(fits, function(fit) diag(fit$covariance)))
      score[!high] <- variance[!high]
    }
    query <- which.max(score)
    observed[query, ] <- query_payoffs(payoff, space, query, "high")
    queried <- c(queried, query)
  }
  list(profile = action_profile(space, point), point = point, queried = queried,
       verified_gap = verified[point], certified = is.finite(verified[point]) && verified[point] <= epsilon,
       observations = observed, history = do.call(rbind, history))
}
