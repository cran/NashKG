posterior_decision <- function(fits, deviations, normals, epsilon, scale,
                               targets = seq_along(fits[[1L]]$mean), query_plugin = NULL) {
  n <- length(targets)
  draws <- ncol(normals[[1L]])
  worst <- matrix(0, n, draws)
  largest_raw <- matrix(0, n, draws)
  winner <- challenger <- matrix(0L, n, draws)
  profiles <- length(fits[[1L]]$mean)
  raw_means <- matrix(0, profiles, length(fits))
  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    factor <- chol(fit$covariance + diag(1e-9, profiles))
    sample <- fit$mean + crossprod(factor, normals[[i]])
    fixed <- diag(fit$covariance) == 0
    sample[fixed, ] <- fit$mean[fixed]
    raw_means[, i] <- fit$center + fit$scale * fit$mean
    for (a in seq_len(ncol(deviations[[i]]))) {
      rival <- deviations[[i]][, a]
      difference <- (sample[rival, , drop = FALSE] - sample[targets, , drop = FALSE]) * fit$scale
      largest_raw <- pmax(largest_raw, difference)
      gain <- difference / scale[i]
      active <- gain > worst
      worst[active] <- gain[active]
      winner[active] <- i
      challenger[active] <- a
    }
  }

  # Smoothly emphasize the gap near zero without discarding larger regrets.
  defaults <- rna_loss_defaults
  width <- defaults$width
  loss <- rowMeans(width * (1 - exp(-worst / width)) + defaults$tail * worst)
  probability <- rowMeans(largest_raw <= epsilon)
  if (is.null(query_plugin)) {
    query_plugin <- profile_gaps(sweep(raw_means, 2L, scale, "/"), deviations, targets)
  }
  plugin <- query_plugin[targets]
  trend_weight <- mean(vapply(fits, `[[`, numeric(1), "quadratic"))
  # A well-supported trend makes posterior-mean contrasts more informative.
  trend_emphasis <- pmax(0, (trend_weight - defaults$trend_threshold) / defaults$trend_range)
  score <- (1 - trend_emphasis) * (loss - defaults$probability * probability) +
    (defaults$plugin + trend_emphasis) * plugin
  point <- order(score, -probability)[1L]
  rows <- rep(seq_len(n), draws)
  derivative <- exp(-as.vector(worst) / width) + defaults$tail
  gradients <- lapply(seq_along(fits), function(i) {
    active <- winner == i
    ids <- rows[active] + n * (challenger[active] - 1L)
    counts <- rowsum(derivative[active], factor(ids), reorder = FALSE)
    rivals <- deviations[[i]]
    entries <- numeric(length(rivals))
    entries[as.integer(rownames(counts))] <- counts[, 1L]
    relative_scale <- fits[[i]]$scale / scale[i]
    list(rivals = rivals, weights = matrix(entries, n) / draws * relative_scale,
         anchors = targets, relative_scale = relative_scale)
  })
  query_probability <- numeric(profiles)
  query_probability[targets] <- probability
  list(point = point, loss = loss, gradients = gradients, probability = probability,
       expected_gap = rowMeans(largest_raw), query_plugin = query_plugin,
       query_probability = query_probability, anchors = targets, payoff_mean = raw_means)
}

# Each loss derivative only links a profile to its unilateral deviations.
gradient_shifts <- function(gradient, covariance) {
  n <- nrow(gradient$weights)
  profiles <- nrow(covariance)
  weights <- gradient$weights
  rivals <- gradient$rivals
  anchors <- gradient$anchors
  if (profiles <= 128L || ncol(weights) > profiles / 8L) {
    dense <- matrix(0, n, profiles)
    dense[as.vector(row(rivals) + n * (rivals - 1L))] <- weights
    anchor_cells <- cbind(seq_len(n), anchors)
    dense[anchor_cells] <- dense[anchor_cells] - rowSums(weights)
    return(dense %*% covariance)
  }
  shifts <- -rowSums(weights) * covariance[anchors, , drop = FALSE]
  for (a in seq_len(ncol(weights))) {
    rows <- which(weights[, a] != 0)
    shifts[rows, ] <- shifts[rows, , drop = FALSE] +
      weights[rows, a] * covariance[rivals[rows, a], , drop = FALSE]
  }
  shifts
}

observation_shifts <- function(gradients, fits, fidelity) {
  Map(function(gradient, fit) {
    cov <- if (fidelity == "high") fit$covariance else fit$cross
    observation_var <- if (fidelity == "high") fit$high_variance else fit$low_variance
    sweep(gradient_shifts(gradient, cov), 2L, sqrt(pmax(observation_var, 1e-12)), "/")
  }, gradients, fits)
}

lookahead_gain <- function(loss, shifts, nodes) {
  expectation <- numeric(ncol(shifts[[1L]]))
  for (j in seq_len(nrow(nodes))) {
    updated <- loss + Reduce(`+`, Map(`*`, shifts, nodes[j, ]))
    expectation <- expectation + apply(updated, 2L, min)
  }
  pmax(min(loss) - expectation / nrow(nodes), 0)
}

deviation_reduction <- function(gradient, fit, relevance, queries) {
  anchor_covariance <- fit$covariance[gradient$anchors, queries, drop = FALSE]
  reduction <- numeric(length(queries))
  for (a in seq_len(ncol(gradient$weights))) {
    active <- which(gradient$weights[, a] > 0)
    rivals <- gradient$rivals[active, a]
    contrast <- fit$covariance[rivals, queries, drop = FALSE] - anchor_covariance[active, , drop = FALSE]
    reduction <- reduction + colSums(relevance[active] * gradient$weights[active, a] * contrast^2)
  }
  # Convert the squared change to units of the normalized Nash gap.
  gradient$relative_scale * reduction / pmax(fit$high_variance[queries], 1e-12)
}

allocate_fidelity <- function(decision, fits, nodes, counts, repeatable, cost, remaining,
                              low_allowance, refine_contrasts) {
  high_ids <- which(counts$high == 0L | repeatable[["high"]])
  if (!length(high_ids) || remaining < cost[["high"]]) return(NULL)
  shifts <- observation_shifts(decision$gradients, fits, "high")
  gain <- lookahead_gain(decision$loss, shifts, nodes)
  uncertainty <- Reduce(`+`, lapply(fits, function(fit) sqrt(pmax(diag(fit$covariance), 0))))
  soft_equilibrium <- exp(-decision$query_plugin / 0.15) + 2 * decision$query_probability
  scale <- max(max(gain[high_ids]), 0.01)
  high_score <- gain[high_ids] + scale *
    (0.35 * soft_equilibrium[high_ids] + 0.12 * uncertainty[high_ids] / length(fits))

  low_ids <- which(counts$low == 0L | repeatable[["low"]])
  can_buy_low <- length(low_ids) && low_allowance >= cost[["low"]] &&
    remaining >= cost[["high"]] + cost[["low"]] &&
    mean(vapply(fits, `[[`, numeric(1), "transfer")) >= 0.35
  if (can_buy_low) {
    low_shifts <- observation_shifts(decision$gradients, fits, "low")
    low_gain <- lookahead_gain(decision$loss, low_shifts, nodes)
    low_pick <- low_ids[which.max(low_gain[low_ids])]
    if (low_gain[low_pick] / cost[["low"]] > max(high_score) / cost[["high"]]) {
      return(list(point = low_pick, fidelity = "low"))
    }
  }
  if (refine_contrasts) {
    # Average the variance reduction for each plausible decisive deviation.
    margin <- decision$loss - min(decision$loss)
    relevance <- exp(-margin / 0.085) * (1 + soft_equilibrium[decision$anchors])
    reduction <- Reduce(`+`, Map(deviation_reduction, decision$gradients, fits,
                                 MoreArgs = list(relevance = relevance, queries = high_ids)))
    high_score <- high_score + 0.65 * scale * sqrt(reduction / max(max(reduction), 1e-15))
  }
  list(point = high_ids[which.max(high_score)], fidelity = "high")
}
