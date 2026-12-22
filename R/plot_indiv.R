#' Plot observed index against the simulated distribution
#'
#' @param index_sim Numeric vector of simulated indices
#' @param index_real Single observed index
#' @param test "two-sided", "one-sided", or "all" (three panels)
#' @param side "greater" or "lesser" (used if test = "one-sided")
#' @param alpha Significance level that defines the shaded region
#' @param base_size Base font size
#' @return A ggplot object
#' @importFrom rlang .data
#' @export
#'
plot_GDMI <- function(index_sim, index_real,
                       test = c("two-sided", "one-sided", "all"),
                       side = c("greater", "lesser"),
                       alpha = 0.05, base_size = 16) {

  if (!is.numeric(index_sim)) stop("'index_sim' must be numeric.")
  if (!is.numeric(index_real) || length(index_real) != 1)
    stop("'index_real' must be a single numeric value.")
  index_sim <- index_sim[is.finite(index_sim)]
  if (length(index_sim) < 2) stop("'index_sim' needs at least two finite values.")

  test <- match.arg(test); side <- match.arg(side)
  qs <- function(p) unname(stats::quantile(index_sim, p))

  crit <- list(
    "Two-sided"           = c(qs(alpha / 2), qs(1 - alpha / 2)),
    "One-sided (greater)" = c(NA, qs(1 - alpha)),
    "One-sided (lesser)"  = c(qs(alpha), NA)
  )
  keep <- switch(test,
                 "all"       = names(crit),
                 "two-sided" = "Two-sided",
                 "one-sided" = if (side == "greater") "One-sided (greater)" else "One-sided (lesser)")
  crit <- crit[keep]
  lv <- names(crit)

  d <- stats::density(index_sim)
  dens <- do.call(rbind, lapply(lv, function(k) {
    lo <- crit[[k]][1]; hi <- crit[[k]][2]
    rej <- (!is.na(lo) & d$x <= lo) | (!is.na(hi) & d$x >= hi)
    data.frame(scenario = factor(k, levels = lv), x = d$x, y = d$y,
               y_rej = ifelse(rej, d$y, 0))
  }))
  crit_df <- do.call(rbind, lapply(lv, function(k) {
    v <- stats::na.omit(crit[[k]])
    data.frame(scenario = factor(k, levels = lv), xint = v)
  }))
  obs_df <- data.frame(scenario = factor(lv, levels = lv), xint = index_real)

  p <- ggplot2::ggplot(dens, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = 0, ymax = .data$y_rej, fill = "Rejection region"),
      alpha = 0.65) +
    ggplot2::geom_line(linewidth = 1.5, color = "#1F3A5F") +
    ggplot2::geom_vline(
      data = crit_df,
      ggplot2::aes(xintercept = .data$xint, color = "Critical value"),
      linetype = "dotted", linewidth = 1.4) +
    ggplot2::geom_vline(
      data = obs_df,
      ggplot2::aes(xintercept = .data$xint, color = "Observed"),
      linetype = "dashed", linewidth = 1.6) +
    ggplot2::scale_fill_manual(name = NULL,
                               values = c("Rejection region" = "#F4A261")) +
    ggplot2::scale_color_manual(
      name = NULL,
      breaks = c("Observed", "Critical value"),
      values = c("Observed" = "#D7263D", "Critical value" = "#1B1B1E"),
      guide = ggplot2::guide_legend(
        override.aes = list(linetype = c("dashed", "dotted")))) +
    ggplot2::labs(x = "Index", y = "Density",
                  title = "Observed index vs. random mating",
                  subtitle = paste0("Shaded area: rejection region at alpha = ", alpha)) +
    ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold", size = base_size + 4),
      plot.subtitle   = ggplot2::element_text(size = base_size - 2, color = "grey30"),
      axis.title      = ggplot2::element_text(face = "bold", size = base_size + 1),
      axis.text       = ggplot2::element_text(size = base_size - 1, color = "black"),
      axis.line       = ggplot2::element_line(color = "black", linewidth = 0.8),
      strip.text      = ggplot2::element_text(face = "bold", size = base_size + 1),
      legend.position = "bottom",
      legend.text     = ggplot2::element_text(size = base_size - 1),
      panel.grid.minor = ggplot2::element_blank())

  if (length(lv) > 1) p <- p + ggplot2::facet_wrap(~ scenario, ncol = 1)
  p
}

#' @export
plot.sim_indiv <- function(x, ...) {
  print(plot_indiv(x$index_sim, x$index_real, test = x$test,
                   side = if (is.na(x$side)) "greater" else x$side, ...))
  invisible(x)
}
