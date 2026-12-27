#' Plot results of panmix_test
#'
#' @param x A panmix_test result.
#' @param type Quantity to display.
#' @param pairs All distinct pairs, cross-sex pairs or one sex.
#' @param ... Additional histogram arguments, for example breaks.
#' @return Plotted values, invisibly.
#' @importFrom utils head
#' @importFrom stats setNames
#' @export
#' @examples
#' f <- system.file("extdata", package = "PanmixTest")
#' path <- paste0(f, "/toy_data")
#' x <- panmix_test(path = path, n.rep = 100, , alternative= "less")
#' plot(x, type = "null")

plot.panmix_test <- function(x,type=c("null","inbreeding","kinship"),
                             pairs=c("all","between","male","female"),...) {
  type <- match.arg(type); pairs <- match.arg(pairs)

  if (type=="null") {
      v      <- x$null
      obs    <- x$observed
      limits <- x$critical[is.finite(x$critical)]

      # Headroom so the legend never covers the bars
      h    <- graphics::hist(v, plot = FALSE)
      ymax <- max(h$counts)

      graphics::hist(v, main = "", xlab = "Index",
                     xlim = range(c(v, obs, limits)), ylim = c(0, ymax * 1.3),
                     col = "#bbdcd9", border = "white", ...)

      graphics::title(main = paste0("Random mating | ", x$alternative,
                                    " | alpha = ", x$alpha,
                                    " | p = ", signif(x$p.value, 4)))


      # Observed line
      graphics::segments(x0 = obs, y0 = 0, x1 = obs, y1 = ymax,
                         col = "#b64221", lwd = 3)

      # Critical value line(s)
      if (length(limits))
        graphics::segments(x0 = limits, y0 = 0, x1 = limits, y1 = ymax,
                           col = "#25385a", lty = 2, lwd = 2)

      labs <- sprintf("Observed: %.4g", obs)
      cols <- "#b64221"; ltys <- 1; lwds <- 3
      if (length(limits)) {
        labs <- c(labs, "Critical value(s)")
        cols <- c(cols, "#25385a"); ltys <- c(ltys, 2); lwds <- c(lwds, 2)
      }

      graphics::legend("top", legend = labs, col = cols, lty = ltys, lwd = lwds,
                       horiz = TRUE, bty = "n", cex = 0.85)

  } else {
    v <- x$inbreeding

    if (type == "kinship") {
      pairs <- match.arg(pairs, c("all", "male", "female", "between"))
      k <- x$kinship
      s <- x$sex
      if (pairs != "all" && is.null(s)) stop("Observed sex is required.")

      if (pairs %in% c("male", "female")) {
        code <- if (pairs == "male") "1" else "2"
        keep <- which(s == code)
        k <- k[keep, keep, drop = FALSE]
      }

      v <- if (pairs == "between") {
        as.vector(k[which(s == "1"), which(s == "2"), drop = FALSE])
      } else {
        k[upper.tri(k)]
      }
      if (!length(v)) stop("No eligible pairs.")
    }

    ttl <- if (type == "kinship") {
      paste0("Observed kinship: ", pairs)
    } else {
      paste("Observed", type)
    }

    graphics::hist(v, main = ttl, xlab = type,
                   col = "#71b3aa", border = "white", ...)

    invisible(v)}
}







