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
#' x <- panmix_test(path = path, n.rep = 5)
#' plot(x, type = "null", pairs = "all")

plot.panmix_test <- function(x,type=c("null","inbreeding","kinship"),
                             pairs=c("all","between","male","female"),...) {
  type <- match.arg(type); pairs <- match.arg(pairs)

  if (type=="null") {
    v      <- x$null
    obs    <- x$observed
    limits <- x$critical[is.finite(x$critical)]

    # Extra top margin for the title and the legend row
    op <- graphics::par(mar = c(5, 4, 7, 2) + 0.1)
    on.exit(graphics::par(op), add = TRUE)

    graphics::hist(v, main = "", xlab = "Index",
                   xlim = range(c(v, obs, limits)),
                   col = "#bbdcd9", border = "white", ...)

    # Title pushed up to leave room for the legend
    graphics::title(main = paste("Random mating |", x$alternative, "| alpha =", x$alpha),
                    line = 4)

    graphics::abline(v = obs, col = "#b64221", lwd = 3)
    if (length(limits)) graphics::abline(v = limits, col = "#25385a", lty = 2, lwd = 2)

    labs <- sprintf("Observed: %.4g", obs)
    cols <- "#b64221"; ltys <- 1; lwds <- 3
    if (length(limits)) {
      labs <- c(labs, "Critical value(s)")
      cols <- c(cols, "#25385a"); ltys <- c(ltys, 2); lwds <- c(lwds, 2)
    }
    labs <- c(labs, sprintf("p = %.4g", x$p.value))
    cols <- c(cols, NA); ltys <- c(ltys, NA); lwds <- c(lwds, NA)

    # Centered just above the plot box, below the title
    usr <- graphics::par("usr")
    graphics::legend(x = mean(usr[1:2]), y = usr[4],
                     legend = labs, col = cols, lty = ltys, lwd = lwds,
                     horiz = TRUE, xpd = TRUE, xjust = 0.5, yjust = -0.3,
                     bty = "n", cex = 0.85, seg.len = 1.5, x.intersp = 0.6)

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







