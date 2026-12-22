# Fixed defaults for collecting a small paired pilot while leaving high-fidelity
# capacity for the sequential search.
rna_fidelity_defaults <- list(min_pairs = 3L, max_pairs = 4L)

# Candidate kernels and mixture weights are fixed modeling choices on scaled
# action coordinates. Short and long length scales allow different smoothness.
rna_kernel_defaults <- list(
  length_scales = c(0.18, 0.38, 0.78),
  main_weights = c(own = 0.75, others = 0.25),
  additive = c(main = 0.995, joint = 0.005),
  interacting = c(main = 0.25, joint = 0.75),
  quadratic_interactions = 0.25,
  trend = c(own_linear = 0.85, own_quadratic = 1.40, rival_linear = 0.35, interaction = 0.75),
  trend_residual = c(0.015, 0.16),
  transfer_prior = c(0.55, 0.28, 0.17),
  transfer_base = 0.65, warp_weight = 0.35, transfer_weight = c(0, 0.35, 0.20),
  loo_min_high = 4L, loo_penalty_scale = 2, loo_penalty_floor = -8
)

# Decision weights are fixed for all examples and games. They set the loss
# shape and the relative emphasis on probability and the plug-in gap.
rna_loss_defaults <- list(width = 0.12, tail = 0.18, probability = 0.14,
                          trend_threshold = 0.45, trend_range = 0.55, plugin = 0.12)
