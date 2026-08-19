#' Plot: distribution of simulated indices and point where the real index lies
#'
#' @param index_sim Numeric vector containing simulated index values.
#' @param index_real Numeric value representing the observed index.
#' @importFrom rlang .data
#'
#' @return A plot showing the distribution of simulated indices with 2.5% and 97.5% percentiles with the value of where real index stands
#' @export
#'
#' @examples
#' simulated <- rnorm(100, mean = 0.25, sd = 0.04)
#' observed <- 0.35
#'
#' plot_indiv(
#'   index_sim = simulated,
#'   index_real = observed
#' )
#'
plot_indiv <- function(index_sim, index_real){

      if (!is.numeric(index_sim)) {
          stop("'index_sim' must be numeric.")
       }

       if (!is.numeric(index_real) || length(index_real) != 1) {
           stop("'index_real' must be a single numeric value.")
         }

       if (length(index_sim) < 2) {
           stop("'index_sim' must contain at least two non-missing values.")
         }

       q25 <- stats::quantile(index_sim, 0.025)
       q75 <- stats::quantile(index_sim, 0.975)

         p <- ggplot2::ggplot(
            data.frame(index = index_sim),
            ggplot2::aes(x = .data$index)
          ) +
           ggplot2::geom_density() +

            # Actual vertical lines
           ggplot2::geom_vline(
                xintercept = index_real,
                linetype = "dashed",
                color = "red"
                 ) +

             ggplot2::geom_vline(
                 xintercept = q25,
                 linetype = "dotted",
                 color = "black"
               ) +

             ggplot2::geom_vline(
                xintercept = q75,
                linetype = "dotted",
                color = "black"
               ) +

             # Legend
             ggplot2::geom_segment(
                 ggplot2::aes(
                     x = -Inf, xend = Inf,
                     y = -Inf, yend = -Inf,
                     color = "Observed",
                     linetype = "Observed"
                   ),
                 inherit.aes = FALSE
               ) +

             ggplot2::labs(
                 x = NULL,
                 y = "Distribution of simulated indices"
               ) +

             ggplot2::scale_color_manual(
                 name = "Reference",
                 values = c(
                     "Observed" = "red",
                     "2.5% quantile" = "black",
                     "97.5% quantile" = "black"
                   )
               ) +

             ggplot2::scale_linetype_manual(
                 name = "Reference",
                 values = c(
                     "Observed" = "dashed",
                     "2.5% quantile" = "dotted",
                     "97.5% quantile" = "dotted"
                   )
               ) +

             ggplot2::theme_minimal() +
             ggplot2::theme(
                 axis.line.x = ggplot2::element_line(color = "black"))

           return(print(p))
       }
