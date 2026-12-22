screen_game <- function(space, coordinates, basis, observed, counts, noise, scale) {
  profiles <- nrow(space$ids)
  train <- which(counts$high > 0L | counts$low > 0L)
  # Bound the size of the kernel blocks as the number of observations grows.
  batch <- min(2048L, max(64L, 262144L %/% length(train)))
  predictions <- matrix(0, profiles, length(space$sizes))
  nearest <- numeric(profiles)
  for (first in seq.int(1L, profiles, by = batch)) {
    block <- seq.int(first, min(profiles, first + batch - 1L))
    rows <- sort(unique(c(train, block)))
    columns <- match(train, rows)
    distance <- game_distance(space, rows, train, coordinates)
    joint <- Reduce(`+`, distance) / length(distance)
    kernels <- kernel_bank(distance, joint, space, rows, train, basis)
    in_block <- match(block, rows)
    local_counts <- lapply(counts, `[`, rows)
    for (p in seq_along(kernels)) {
      mean <- fit_game_player(observed$high[rows, p], observed$low[rows, p], kernels[[p]],
                              local_counts, noise$high[rows, p], noise$low[rows, p],
                              columns, mean_only = TRUE)
      predictions[block, p] <- mean[in_block]
    }
    high_distance <- joint[in_block, counts$high[train] > 0L, drop = FALSE]
    nearest[block] <- sqrt(apply(high_distance, 1L, min))
  }
  list(mean = predictions, plugin = grid_gaps(sweep(predictions, 2L, scale, "/"), space),
       distance = nearest)
}

# Space-filling starts on multidimensional grids can leave the interior unobserved.
interior_profile <- function(space, basis, high) {
  graded <- lapply(basis, function(b) {
    which(vapply(as.data.frame(b$z), function(z) length(unique(z)) >= 3L, logical(1)))
  })
  dimensions <- lengths(graded)
  if (!any(dimensions >= 2L)) return(NA_integer_)
  distance <- numeric(nrow(space$ids))
  for (p in which(dimensions > 0L)) {
    centered <- basis[[p]]$z[, graded[[p]], drop = FALSE]
    distance <- distance + rowSums(centered^2)[space$ids[, p]]
  }
  center <- which.min(distance)
  if (any(distance[high] <= distance[center] + 0.10 * sum(dimensions))) return(NA_integer_)
  center
}

screen_decision <- function(space, coordinates, basis, observed, counts, noise, scale,
                            normals, epsilon, repeatable, incumbent) {
  global <- screen_game(space, coordinates, basis, observed, counts, noise, scale)
  deviations_per_target <- sum(pmin(space$sizes, 20L) - 1L) + 1L
  limit <- max(2L, min(24L, 256L %/% deviations_per_target))
  best <- head(order(global$plugin), ceiling(limit / 2L))
  optimistic <- order(global$plugin - 0.18 * global$distance)
  targets <- head(unique(c(incumbent, best, optimistic)), limit)
  deviations <- game_deviations(space, targets)
  for (p in seq_along(deviations)) {
    alternatives <- deviations[[p]]
    if (ncol(alternatives) > 20L) {
      priority <- global$mean[, p] / scale[p] + 0.18 * global$distance
      deviations[[p]] <- t(vapply(seq_along(targets), function(j) {
        ids <- alternatives[j, ]
        head(ids[order(-priority[ids])], 20L)
      }, numeric(20L)))
    }
  }
  available <- which(counts$high == 0L | repeatable$high)
  exploration <- head(available[order(-global$distance[available])], 12L)
  candidates <- as.integer(sort(unique(c(targets, exploration, unlist(deviations, use.names = FALSE)))))
  train <- which(counts$high > 0L | counts$low > 0L)
  rows <- sort(unique(c(candidates, train)))
  active <- match(candidates, rows)
  distance <- game_distance(space, rows, rows, coordinates)
  joint <- Reduce(`+`, distance) / length(distance)
  kernels <- kernel_bank(distance, joint, space, rows, rows, basis)
  local_counts <- lapply(counts, `[`, rows)
  fits <- lapply(seq_along(kernels), function(p) {
    fit_game_player(observed$high[rows, p], observed$low[rows, p], kernels[[p]],
                    local_counts, noise$high[rows, p], noise$low[rows, p], prediction_rows = active)
  })
  local_deviations <- lapply(deviations, function(x) matrix(match(x, candidates), nrow(x)))
  decision <- posterior_decision(fits, local_deviations,
                                 lapply(normals, function(x) x[candidates, , drop = FALSE]),
                                 epsilon, scale, match(targets, candidates), global$plugin[candidates])
  decision$payoff_mean <- global$mean
  list(fits = fits, decision = decision, targets = targets, candidates = candidates)
}
