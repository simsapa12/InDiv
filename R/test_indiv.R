#' Compare an observed index with simulated indices
#'
#' @param index_sim Numeric vector containing simulated index values.
#' @param index_real Numeric value representing the observed index.
#' @param method Statistical method. Either `"z-test"` or `"p-emp"`.
#'
#' @return A list containing the test method, observed value,
#' simulated mean and standard deviation, and p-value.
#'
#' @examples
#' simulated <- rnorm(100, mean = 0.25, sd = 0.04)
#' observed <- 0.35
#'
#' test_indiv(
#'   index_sim = simulated,
#'   index_real = observed,
#'   method = "p-emp"
#' )
#'
#' @export


test_indiv <- function(index_sim,
                       index_real,
                       method = c("p-emp", "z-test")) {

  method <- match.arg(method)

  if (!is.numeric(index_sim)) {
    stop("'index_sim' must be numeric.")
  }

  if (!is.numeric(index_real) || length(index_real) != 1) {
    stop("'index_real' must be a single numeric value.")
  }

  if (length(index_sim) < 2) {
    stop("'index_sim' must contain at least two non-missing values.")
  }

  mean_sim <- mean(index_sim, na.rm = TRUE)
  sd_sim <- stats::sd(index_sim, na.rm = TRUE)

  if (method == "z-test") {


    if (sd_sim == 0) {
      stop("The standard deviation of index_sim is zero.")
    }

    z <- (index_real - mean_sim) / sd_sim

    p <- 2 * stats::pnorm(-abs(z))

    return(list(
      method = "z-test",
      observed = index_real,
      mean_simulated = mean_sim,
      sd_simulated = sd_sim,
      z = z,
      p = p
    ))


  }

  if (method == "p-emp") {

    p <- (
      sum(
        abs(index_sim - mean_sim) >=
          abs(index_real - mean_sim)
      ) + 1
    ) / (length(index_sim) + 1)

    return(list(
      method = "p-emp",
      observed = index_real,
      mean_simulated = mean_sim,
      sd_simulated = sd_sim,
      p = p
    ))
  }
}
