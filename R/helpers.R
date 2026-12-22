# # R/helpers.R (internal)

#' @noRd
# Prepare diploid, biallelic MoBPS genotypes for popkin in memory.
# No intermediate PLINK files are needed.
# https://github.com/tpook92/MoBPS
# https://github.com/StoreyLab/popkin
#' @param population A MoBPS population. Supply either population or G.
#' @param gen Generation numbers. By default, all generations are included.
#' @param cohorts Cohort names. Use at most one of gen, cohorts and id.
#' @param id Individual IDs to select from the population.
#' @param G An existing numeric genotype matrix with SNPs in rows and
#'   individual IDs as column names. Use 0, 1, 2 or NA.
#' @param subpops Optional vector of subpopulation labels named by individual ID.
#'   popkin uses these labels to estimate baseline kinship. Generations and
#'   cohorts are never automatically treated as subpopulations.
#' @param non.genotyped.as.missing If TRUE, mask unobserved genotypes during
#'   extraction from MoBPS. Defaults to FALSE to retain simulated genotypes.
#' @return A list containing X (SNPs by individuals) and subpops (labels in
#'   column order or NULL). No transposition or imputation is performed.
#' @noRd
#'
#'
mobps_to_popkin <- function(population = NULL, gen = NULL, cohorts = NULL,
                            id = NULL, G = NULL, subpops = NULL,
                            non.genotyped.as.missing = FALSE) {
  if (is.null(population) == is.null(G))
    stop("Supply exactly one input, either a MoBPS population or a genotype matrix G.")

  filter_count <- sum(!vapply(list(gen, cohorts, id), is.null, logical(1)))
  if (filter_count > 1L) stop("Use at most one of gen, cohorts and id.")
  if (is.null(G)) {
    if (!requireNamespace("MoBPS", quietly = TRUE))
      stop("Install MoBPS to extract genotypes from a population.")
    if (!filter_count) gen <- seq_along(population$breeding)
    G <- MoBPS::get.geno(
      population, gen = gen, cohorts = cohorts, id = id,
      use.id = TRUE, export.alleles = FALSE,
      non.genotyped.as.missing = non.genotyped.as.missing,
      remove.missing = FALSE
    )
  } else if (filter_count || non.genotyped.as.missing) {
    stop("When supplying G, filter individuals and mask genotypes before calling this function.")
  }

  if (!is.matrix(G) || !is.numeric(G) || !nrow(G) || ncol(G) < 2L)
    stop("Expected a numeric matrix with at least one SNP and two individuals.")
  individual_ids <- colnames(G)
  if (is.null(individual_ids) || anyNA(individual_ids) ||
      any(!nzchar(individual_ids)) || anyDuplicated(individual_ids))
    stop("Each column of G must have a unique, nonempty individual ID.")

  # Validate genotypes in blocks to limit temporary memory use.
  observed_counts <- numeric(ncol(G))
  keep_marker <- logical(nrow(G))
  for (first_row in seq.int(1L, nrow(G), by = 1000L)) {
    rows <- first_row:min(first_row + 999, nrow(G))
    block <- G[rows, , drop = FALSE]
    if (any(is.nan(block)) || any(!is.na(block) & !(block %in% 0:2)))
      stop("G may contain only 0, 1, 2 and NA.")
    is_observed <- !is.na(block)
    observed_counts <- observed_counts + colSums(is_observed)
    keep_marker[rows] <- rowSums(is_observed) > 0
  }
  if (any(observed_counts == 0))
    stop("No observed genotypes for individual IDs ",
         paste(head(individual_ids[observed_counts == 0]), collapse = ", "))
  if (!all(keep_marker)) {
    message("Removed ", sum(!keep_marker), " marker(s) with no observed genotypes.")
    G <- G[keep_marker, , drop = FALSE]
  }

  # Match labels to genotype columns by individual ID.
  if (!is.null(subpops)) {
    label_ids <- names(subpops)
    if (!is.atomic(subpops) || !is.null(dim(subpops)) || is.null(label_ids) ||
        anyNA(label_ids) || any(!nzchar(label_ids)) || anyDuplicated(label_ids))
      stop("subpops must be a vector named by unique individual IDs.")
    label_index <- match(individual_ids, label_ids)
    if (anyNA(label_index))
      stop("No subpopulation assigned to individual ID ",
           individual_ids[which(is.na(label_index))[1L]])
    subpops <- setNames(as.character(subpops[label_index]), individual_ids)
    if (anyNA(subpops) || any(!nzchar(trimws(subpops))))
      stop("Subpopulation labels cannot be missing or blank.")
    if (length(unique(subpops)) < 2L)
      stop("Only one group was selected. Include at least two groups or set subpops = NULL.")
  }
  list(X = G, subpops = subpops)
}

#' @noRd
compute_index <- function(kin, sex, subset.sex) {
  inb <- popkin::inbr(kin)

  index <- if (subset.sex) ((mean(kin[stringr::str_detect(rownames(kin), "F"), stringr::str_detect(rownames(kin), "M"), drop = FALSE]))- mean(inb, na.rm = TRUE)) / (1 - mean(inb, na.rm = TRUE)) else kin
  (mean(kin, na.rm = TRUE) - mean(inb, na.rm = TRUE)) / (1 - mean(inb, na.rm = TRUE))
}

#' @noRd
gene_drop <- function(G, sex) {
  n <- ncol(G)
  males <- which(sex == 1); females <- which(sex == 2)
  gamete <- function(parents) {
    g <- G[, parents, drop = FALSE]
    matrix(stats::rbinom(length(g), 1L, as.vector(g) / 2), nrow = nrow(g))
  }
  gamete(sample(males, n, replace = TRUE)) + gamete(sample(females, n, replace = TRUE))
}

#' @noRd
test_index <- function(obs, sim, method, test, side) {
  sim <- sim[is.finite(sim)]
  if (length(sim) < 2) stop("Need at least two finite simulated values")
  m <- mean(sim); s <- stats::sd(sim); n <- length(sim)

  if (method == "z-test") {
    if (s == 0) stop("SD of simulated index is zero")
    z <- (obs - m) / s
    p <- if (test == "two-sided") 2 * stats::pnorm(-abs(z))
    else if (side == "greater") stats::pnorm(z, lower.tail = FALSE)
    else stats::pnorm(z)
    stat <- z
  } else {
    p <- if (test == "two-sided") (sum(abs(sim - m) >= abs(obs - m)) + 1) / (n + 1)
    else if (side == "greater") (sum(sim >= obs) + 1) / (n + 1)
    else (sum(sim <= obs) + 1) / (n + 1)
    stat <- NA_real_
  }
  list(method = method, test = test, side = if (test == "one-sided") side else NA,
       mean_sim = m, sd_sim = s, z = stat, p = p)
}
