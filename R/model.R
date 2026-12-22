matern52 <- function(squared, length) {
  z <- sqrt(5 * squared) / length
  (1 + z + z^2 / 3) * exp(-z)
}

# Centered first and second order features of each player's numeric actions.
action_features <- function(space) {
  lapply(seq_along(space$tables), function(player) {
    table <- space$tables[[player]]
    varying <- vapply(table, function(x) is.numeric(x) && diff(range(x)) > 0, logical(1))
    if (!any(varying)) return(NULL)
    z <- vapply(table[varying], function(x) 2 * (x - min(x)) / diff(range(x)) - 1,
                numeric(nrow(table)))
    z <- matrix(z, nrow(table))
    list(z = z, squares = sweep(z^2, 2L, colMeans(z^2), "-"))
  })
}

kernel_bank <- function(distance, joint_distance, space,
                        rows = seq_len(nrow(space$ids)), columns = rows,
                        action_basis = action_features(space)) {
  defaults <- rna_kernel_defaults
  features <- lapply(seq_along(action_basis), function(player) {
    basis <- action_basis[[player]]
    if (is.null(basis)) return(NULL)
    left <- space$ids[rows, player]
    right <- space$ids[columns, player]
    linear <- tcrossprod(basis$z[left, , drop = FALSE], basis$z[right, , drop = FALSE]) / ncol(basis$z)
    squares <- tcrossprod(basis$squares[left, , drop = FALSE],
                          basis$squares[right, , drop = FALSE]) / ncol(basis$z)
    list(linear = linear, quadratic = squares + defaults$quadratic_interactions * linear^2)
  })
  lapply(seq_along(distance), function(player) {
    own <- distance[[player]]
    others <- (joint_distance * length(distance) - own) / (length(distance) - 1L)
    kernels <- unlist(lapply(defaults$length_scales, function(length) {
      joint <- matern52(joint_distance * length(distance), length)
      main <- defaults$main_weights[["own"]] * matern52(own, length) +
        defaults$main_weights[["others"]] * matern52(pmax(others, 0), length)
      list(additive = defaults$additive[["main"]] * main + defaults$additive[["joint"]] * joint,
           interacting = defaults$interacting[["main"]] * main + defaults$interacting[["joint"]] * joint)
    }), recursive = FALSE)
    if (!is.null(features[[player]])) {
      focal <- features[[player]]
      rivals <- lapply(Filter(Negate(is.null), features[-player]), `[[`, "linear")
      rival_linear <- if (length(rivals)) Reduce(`+`, rivals) / length(rivals) else 0
      weight <- defaults$trend
      trend <- weight[["own_linear"]] * focal$linear + weight[["own_quadratic"]] * focal$quadratic +
        weight[["rival_linear"]] * rival_linear + weight[["interaction"]] * focal$linear * rival_linear
      kernels <- c(kernels, list(quadratic = trend + defaults$trend_residual[1L] * kernels[[4L]],
                                 quadratic = trend + defaults$trend_residual[2L] * kernels[[4L]]))
    }
    kernels
  })
}

gp_condition <- function(kernel, ids, values, noise = 0, columns = seq_len(nrow(kernel)),
                         mean_only = FALSE) {
  cross <- kernel[, match(ids, columns), drop = FALSE]
  factor <- chol(cross[ids, , drop = FALSE] + diag(1e-8 + noise, length(ids)))
  response <- forwardsolve(t(factor), values)
  # For mean predictions, apply the backward solve to the response vector.
  white <- if (mean_only) NULL else forwardsolve(t(factor), t(cross))
  mean <- if (mean_only) cross %*% backsolve(factor, response) else crossprod(white, response)
  list(mean = drop(mean), white = white, factor = factor,
       evidence = -sum(log(diag(factor))) - sum(response^2) / 2)
}

stable_sd <- function(x) {
  s <- if (length(x) > 1L) sd(x) else 0
  if (s > 0) s else 1
}

cheap_latent <- function(values, kernels, noise, counts, columns) {
  ids <- which(is.finite(values))
  if (length(ids) < 2L) return(NULL)
  y <- values[ids]
  scale <- max(stable_sd(y), sqrt(mean(noise[ids])))
  standardized <- (y - mean(y)) / scale
  measurement <- (sqrt(noise) / scale)^2
  kernel <- 1 + (kernels[[3L]] + kernels[[4L]]) / 2
  fit <- gp_condition(kernel, ids, standardized, measurement[ids] / counts[ids], columns)
  cov <- kernel - crossprod(fit$white, fit$white[, columns, drop = FALSE])
  variance <- pmax(2 - colSums(fit$white^2), 0)
  exact <- noise[ids] == 0
  fixed <- ids[exact]
  fit$mean[fixed] <- standardized[exact]
  cov[fixed, ] <- cov[, which(columns %in% fixed)] <- 0
  variance[fixed] <- 0
  difference <- outer(fit$mean, fit$mean[columns], "-")
  spread <- pmax(outer(variance, variance[columns], "+") - 2 * cov, 0)
  list(mean = fit$mean, cov = cov, transfer = tcrossprod(fit$mean, fit$mean[columns]) + cov,
       warp = exp(-difference^2 / (2 + 2 * spread)) / sqrt(1 + spread),
       observation_variance = variance + measurement)
}

# Compare conditional leave-one-out scores with preprocessing and kernels fixed.
transfer_adjustment <- function(fits, y, log_weights, transferred) {
  log_sum <- function(x) {
    top <- max(x)
    top + log(sum(exp(x - top)))
  }
  pointwise <- vapply(fits, function(fit) {
    precision <- chol2inv(fit$factor)
    marginal <- diag(precision)
    alpha <- drop(precision %*% y)
    (log(marginal) - alpha^2 / marginal) / 2
  }, numeric(length(y)))
  score <- function(group) {
    full <- log_weights[group]
    without <- sweep(-pointwise[, group, drop = FALSE], 2L, full, "+")
    log_sum(full) - apply(without, 1L, log_sum)
  }
  difference <- sum(score(transferred) - score(!transferred))
  max(rna_kernel_defaults$loo_penalty_floor,
      min(0, rna_kernel_defaults$loo_penalty_scale * difference))
}

fit_game_player <- function(high, low, kernels, counts, high_noise, low_noise,
                            columns = seq_along(high), mean_only = FALSE,
                            prediction_rows = seq_along(high)) {
  ids <- which(is.finite(high))
  center <- mean(high[ids])
  scale <- max(stable_sd(high[ids]), sqrt(mean(high_noise[ids])))
  y <- (high[ids] - center) / scale
  measurement <- (sqrt(high_noise) / scale)^2
  latent <- cheap_latent(low, kernels, low_noise, counts$low, columns)
  structures <- if (is.null(latent)) 1L else 1:3
  defaults <- rna_kernel_defaults
  prior <- if (is.null(latent)) 1 else defaults$transfer_prior

  covariance <- function(base, type) {
    switch(type, 1 + base,
           1 + defaults$transfer_base * base + defaults$transfer_weight[2L] * latent$transfer,
           1 + defaults$transfer_base * base + defaults$warp_weight * base * latent$warp +
             defaults$transfer_weight[3L] * latent$transfer)
  }
  types <- rep(structures, times = length(kernels))
  base_ids <- rep(seq_along(kernels), each = length(structures))
  fits <- Map(function(k, type) {
    gp_condition(covariance(kernels[[k]], type), ids, y, measurement[ids] / counts$high[ids],
                 columns, mean_only = mean_only)
  },
              base_ids, types)
  evidence <- vapply(fits, `[[`, numeric(1), "evidence")
  log_weights <- evidence + log(prior[types])
  if (!is.null(latent) && length(ids) >= defaults$loo_min_high) {
    transferred <- types > 1L
    log_weights[transferred] <- log_weights[transferred] +
      transfer_adjustment(fits, y, log_weights, transferred)
  }
  weights <- exp(log_weights - max(log_weights))
  weights <- weights / sum(weights)
  mu <- Reduce(`+`, Map(function(fit, w) w * fit$mean, fits, weights))
  exact <- high_noise[ids] == 0
  fixed <- ids[exact]
  if (mean_only) {
    mu[fixed] <- y[exact]
    return(center + scale * mu)
  }
  q <- prediction_rows
  mu <- mu[q]
  n <- length(q)
  variance <- cross <- matrix(0, n, n)
  for (j in seq_along(fits)) {
    fit <- fits[[j]]
    type <- types[j]
    model <- covariance(kernels[[base_ids[j]]], type)[q, q, drop = FALSE]
    white <- fit$white[, q, drop = FALSE]
    variance <- variance + weights[j] *
      (model - crossprod(white) + tcrossprod(fit$mean[q] - mu))
    if (type > 1L) {
      coefficient <- defaults$transfer_weight[type] *
        sum(forwardsolve(t(fit$factor), latent$mean[ids]) *
              forwardsolve(t(fit$factor), y))
      correction <- crossprod(white, forwardsolve(t(fit$factor), latent$cov[ids, q, drop = FALSE]))
      cross <- cross + weights[j] * coefficient * (latent$cov[q, q, drop = FALSE] - correction)
    }
  }
  anchors <- which(q %in% fixed)
  mu[anchors] <- y[match(q[anchors], ids)]
  variance[anchors, ] <- variance[, anchors] <- 0
  cross[anchors, ] <- 0
  list(mean = mu, covariance = variance, center = center, scale = scale,
       cross = cross, high_variance = diag(variance) + measurement[q],
       low_variance = if (is.null(latent)) numeric(n) else latent$observation_variance[q],
       transfer = sum(weights[types > 1L]),
       additive = sum(weights[names(kernels)[base_ids] == "additive"]),
       quadratic = sum(weights[names(kernels)[base_ids] == "quadratic"]))
}
