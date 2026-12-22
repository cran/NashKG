action_table <- function(x) {
  if (is.null(dim(x))) x <- data.frame(action = x)
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!nrow(x) || !ncol(x) || anyNA(x) || anyDuplicated(x)) {
    stop("Each player needs complete and distinct actions.", call. = FALSE)
  }
  if (!all(vapply(x, function(col) {
    (is.numeric(col) && all(is.finite(col))) || is.character(col) ||
      is.factor(col) || is.logical(col)
  }, logical(1)))) {
    stop("Action coordinates must be finite numbers or category labels.", call. = FALSE)
  }
  x
}

game_space <- function(actions, max_profiles = Inf, materialize_deviations = TRUE) {
  if (!is.list(actions) || is.data.frame(actions) || length(actions) < 2L) {
    stop("Supply a list of action sets, one for each of at least two players.", call. = FALSE)
  }
  labels <- names(actions)
  if (is.null(labels)) labels <- paste0("player", seq_along(actions))
  if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("Player names must be complete and unique.", call. = FALSE)
  }
  tables <- setNames(lapply(actions, action_table), labels)
  sizes <- vapply(tables, nrow, integer(1))
  if (prod(as.double(sizes)) > max_profiles) {
    stop(sprintf("The action grid exceeds max_profiles (%s). Use a coarser grid or raise the limit.",
                 max_profiles), call. = FALSE)
  }
  ids <- as.matrix(do.call(expand.grid, c(unname(lapply(sizes, seq_len)),
                                          list(KEEP.OUT.ATTRS = FALSE))))
  colnames(ids) <- labels
  strides <- cumprod(c(1L, head(sizes, -1L)))
  space <- list(ids = ids, tables = tables, sizes = sizes, strides = strides)
  if (materialize_deviations) space$deviations <- game_deviations(space)
  space
}

game_deviations <- function(space, points = seq_len(nrow(space$ids))) {
  lapply(seq_along(space$sizes), function(i) {
    own <- space$ids[points, i]
    stride <- space$strides[i]
    outer(points - (own - 1L) * stride, (seq_len(space$sizes[i]) - 1L) * stride, "+")
  })
}

action_profile <- function(space, i) {
  setNames(lapply(seq_along(space$tables), function(p) {
    tab <- space$tables[[p]]
    selected <- tab[space$ids[i, p], , drop = FALSE]
    if (ncol(tab) == 1L) selected[[1L]][1L] else as.list(selected)
  }), names(space$tables))
}

action_profile_id <- function(profile, space) {
  if (!is.list(profile) || !setequal(names(profile), names(space$tables)) ||
      length(profile) != length(space$tables)) {
    stop("An initial tuple must name an action for each player.", call. = FALSE)
  }
  positions <- vapply(names(space$tables), function(player) {
    table <- space$tables[[player]]
    action <- profile[[player]]
    if (ncol(table) == 1L) action <- setNames(list(action), names(table))
    if (length(action) != ncol(table) || !setequal(names(action), names(table))) {
      stop("A multi-coordinate action must name each coordinate.", call. = FALSE)
    }
    matches <- lapply(names(table), function(coordinate) {
      value <- action[[coordinate]]
      grid <- table[[coordinate]]
      if (length(value) != 1L || anyNA(value) ||
          (is.numeric(grid) && !is.numeric(value)) ||
          (is.logical(grid) && !is.logical(value)) ||
          ((is.character(grid) || is.factor(grid)) && !(is.character(value) || is.factor(value)))) {
        stop("Initial action values must match the action grid.", call. = FALSE)
      }
      if (is.factor(grid)) grid <- as.character(grid)
      if (is.factor(value)) value <- as.character(value)
      grid == value
    })
    i <- which(Reduce(`&`, matches))
    if (length(i) != 1L) {
      stop("An initial action is outside the supplied action grid.", call. = FALSE)
    }
    i
  }, integer(1))
  as.integer(1 + sum((positions - 1L) * space$strides))
}

action_coordinates <- function(space) {
  lapply(space$tables, function(tab) {
    lapply(tab, function(x) {
      if (!is.numeric(x)) return(x)
      span <- diff(range(x))
      if (span == 0) return(rep(0, length(x)))
      (x - min(x)) / span
    })
  })
}

game_distance <- function(space, rows = seq_len(nrow(space$ids)), columns = rows,
                          coordinates = action_coordinates(space)) {
  lapply(seq_along(coordinates), function(p) {
    left <- space$ids[rows, p]
    right <- space$ids[columns, p]
    squared <- lapply(coordinates[[p]], function(x) {
      if (is.numeric(x)) outer(x[left], x[right], "-")^2 else outer(x[left], x[right], "!=") * 1
    })
    Reduce(`+`, squared) / length(squared)
  })
}

profile_gaps <- function(payoffs, deviations, targets = seq_len(nrow(payoffs))) {
  gap <- numeric(length(targets))
  for (i in seq_along(deviations)) {
    ids <- deviations[[i]]
    gains <- matrix(payoffs[ids, i], nrow(ids)) - payoffs[targets, i]
    gap <- pmax(gap, Reduce(pmax, as.list(as.data.frame(gains))))
  }
  gap
}

# Opponents' actions index the columns of each player's best-response problem.
grid_gaps <- function(payoffs, space, partial = FALSE) {
  n <- nrow(payoffs)
  gap <- numeric(n)
  complete <- rep(TRUE, n)
  for (p in seq_along(space$sizes)) {
    stride <- space$strides[p]
    size <- space$sizes[p]
    slices <- array(payoffs[, p], c(stride, size, n / (stride * size)))
    utilities <- matrix(aperm(slices, c(2L, 1L, 3L)), nrow = size)
    profile_order <- function(x) {
      as.vector(aperm(array(x, c(size, stride, dim(slices)[3L])), c(2L, 1L, 3L)))
    }
    if (partial) {
      missing <- is.na(utilities)
      complete <- complete & profile_order(rep(colSums(missing) == 0L, each = size))
      best <- apply(replace(utilities, missing, -Inf), 2L, max)
    } else {
      best <- apply(utilities, 2L, max)
    }
    gains <- profile_order(-sweep(utilities, 2L, best, "-"))
    if (partial) gains[is.na(gains)] <- 0
    gap <- pmax(gap, gains)
  }
  if (partial) list(lower = gap, exact = replace(gap, !complete, NA_real_)) else gap
}

nash_gap <- function(actions, payoffs) {
  space <- game_space(actions, materialize_deviations = FALSE)
  payoffs <- as.matrix(payoffs)
  if (!is.numeric(payoffs) || any(!is.finite(payoffs)) ||
      !identical(dim(payoffs), dim(space$ids))) {
    stop("Provide one finite numeric payoff per player and joint action.", call. = FALSE)
  }
  grid_gaps(payoffs, space)
}

maximin_profiles <- function(distance, count, profiles = nrow(distance)) {
  column <- if (is.function(distance)) distance else function(i) distance[, i]
  chosen <- sample.int(profiles, 1L)
  nearest <- column(chosen)
  while (length(chosen) < count) {
    nearest[chosen] <- -Inf
    ties <- which(nearest == max(nearest))
    selected <- ties[sample.int(length(ties), 1L)]
    chosen <- c(chosen, selected)
    nearest <- pmin(nearest, column(selected))
  }
  chosen
}

query_payoffs <- function(fun, space, point, fidelity) {
  value <- fun(action_profile(space, point))
  if (!is.numeric(value) || is.object(value) || !is.null(dim(value)) ||
      length(value) != ncol(space$ids) || any(!is.finite(value))) {
    stop(sprintf("The %s callback must return one finite numeric payoff per player (profile %d).",
                 fidelity, point), call. = FALSE)
  }
  if (!is.null(names(value))) {
    if (!setequal(names(value), colnames(space$ids))) {
      stop(sprintf("Named %s payoffs must match the player names.", fidelity), call. = FALSE)
    }
    value <- value[colnames(space$ids)]
  }
  unname(value)
}

game_noise <- function(variance, space) {
  if (!is.list(variance) || is.data.frame(variance) ||
      (length(variance) && (is.null(names(variance)) || anyDuplicated(names(variance)) ||
                            !all(names(variance) %in% c("high", "low"))))) {
    stop("Supply a list of observation variances named high, low or both.", call. = FALSE)
  }
  players <- colnames(space$ids)
  profiles <- nrow(space$ids)
  validate <- function(value, fidelity) {
    if (!is.numeric(value) || !is.null(dim(value)) ||
        !length(value) %in% c(1L, length(players)) || any(!is.finite(value) | value < 0)) {
      stop(sprintf("Supply one or %d nonnegative observation variances for %s.",
                   length(players), fidelity), call. = FALSE)
    }
    if (!is.null(names(value))) {
      if (length(value) != length(players) || !setequal(names(value), players)) {
        stop("Named observation variances must match the player names.", call. = FALSE)
      }
      value <- value[players]
    }
    rep_len(unname(value), length(players))
  }
  setNames(lapply(c("high", "low"), function(fidelity) {
    value <- variance[[fidelity]]
    if (is.null(value)) value <- 0
    if (is.function(value)) {
      values <- t(vapply(seq_len(profiles), function(i) {
        validate(value(action_profile(space, i)), sprintf("%s profile %d", fidelity, i))
      }, numeric(length(players))))
    } else {
      values <- matrix(validate(value, fidelity), profiles, length(players), byrow = TRUE)
    }
    colnames(values) <- players
    values
  }), c("high", "low"))
}

initial_observations <- function(data, space, noise) {
  players <- colnames(space$ids)
  if (is.null(data)) {
    return(list(point = integer(), fidelity = character(),
                payoffs = matrix(numeric(), 0L, length(players), dimnames = list(NULL, players))))
  }
  if (!is.list(data) || !all(c("point", "fidelity", "payoffs") %in% names(data))) {
    stop("Initial data need point, fidelity and payoffs entries.", call. = FALSE)
  }
  point <- data$point
  fidelity <- data$fidelity
  payoffs <- data$payoffs
  if (!is.numeric(point) || !is.null(dim(point)) || any(!is.finite(point)) ||
      any(point != floor(point) | point < 1L | point > nrow(space$ids)) ||
      !is.character(fidelity) || !is.null(dim(fidelity)) || length(fidelity) != length(point) ||
      !all(fidelity %in% c("high", "low")) || !is.numeric(payoffs) || !is.matrix(payoffs) ||
      !identical(dim(payoffs), c(length(point), length(players))) || any(!is.finite(payoffs))) {
    stop("Initial data need a valid profile, fidelity and finite payoff vector in each row.",
         call. = FALSE)
  }
  supplied <- colnames(payoffs)
  if (!is.null(supplied) && !setequal(supplied, players)) {
    stop("Initial payoff column names must match the player names.", call. = FALSE)
  }
  if (!is.null(data$actions) && !identical(data$actions, space$tables)) {
    stop("Initial data were recorded on a different action grid.", call. = FALSE)
  }
  if (!is.null(data$noise) && !isTRUE(all.equal(data$noise, noise, tolerance = 0))) {
    stop("Initial data used different observation variances.", call. = FALSE)
  }
  if (!is.null(supplied)) payoffs <- payoffs[, players, drop = FALSE]
  colnames(payoffs) <- players
  list(point = as.integer(point), fidelity = fidelity, payoffs = payoffs)
}
