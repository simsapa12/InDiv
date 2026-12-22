#' Test an observed kinship-inbreeding index against random mating
#'
#' @param path Path prefix of PLINK files (.bed/.bim/.fam) and a VCF (.vcf or .vcf.gz)
#' @param n.rep Number of random-mating replicates
#' @param rand.sex Randomise sex in the .fam file?
#' @param subset.sex Compute kinship only between males and females?
#' @param method "p-emp" or "z-test"
#' @param test "one-sided" or "two-sided"
#' @param side "greater" or "lesser" (used only if test = "one-sided")
#' @param engine "gene-drop" (fast, no linkage) or "mobps"
#' @param seed Optional seed for reproducibility
#' @return Object of class "sim_indiv"
#' @export
#'
#' @examples
#' GDMI(path = "/travail/yshakya/Equids/MOBPS/InDiv/inst/extdata/toy_data/import_test",
#'           n.rep = 5,
#'           rand.sex = TRUE,
#'           subset.sex = TRUE,
#'           method = "p-emp",
#'           test = "one-sided",
#'           side = "greater",
#'           engine = "mobps",
#'           seed = 1)


GDMI <- function(path, n.rep, rand.sex = TRUE, subset.sex = TRUE,
                      method = c("p-emp", "z-test"),
                      test   = c("one-sided", "two-sided"),
                      side   = c("greater", "lesser"),
                      engine = c("gene-drop", "mobps"),
                      seed = NULL) {

  method <- match.arg(method); test <- match.arg(test)
  side <- match.arg(side);     engine <- match.arg(engine)

  if (!is.numeric(n.rep) || length(n.rep) != 1 || n.rep < 1 || n.rep != round(n.rep))
    stop("n.rep must be a positive integer")
  if (!is.logical(rand.sex) || !is.logical(subset.sex))
    stop("rand.sex and subset.sex must be TRUE or FALSE")
  if (!all(file.exists(paste0(path, c(".bed", ".bim", ".fam")))))
    stop("PLINK files not found at: ", path)
  if (!is.null(seed)) set.seed(seed)

  # ---- Part I: real index ----
  fam <- suppressMessages(genio::read_fam(paste0(path, ".fam")))
  n <- nrow(fam)
  sex <- if (rand.sex) sample(rep(1:2, c(floor(n / 2), ceiling(n / 2)))) else fam$sex
  if (subset.sex && !all(c(1, 2) %in% fam$sex)) stop("Both sexes are needed when subset.sex = TRUE")
  n.male <- sum(sex == 1); n.female <- sum(sex == 2)

  X <- BEDMatrix::BEDMatrix(path, simple_names = TRUE)
  kin <- popkin::popkin(X)
  inb <- popkin::inbr(kin)
  individual_inb <- inb
  index_real <- compute_index(popkin::popkin(X, loci_on_cols = TRUE), sex, subset.sex)

  # ---- Part II/III: simulations ----
  G0 <- NULL; pop <- NULL
  if (engine == "gene-drop") {
    G0 <- t(as.matrix(X))                 # loci x individuals, 0/1/2
  } else {
    vcf <- c(paste0(path, ".vcf.gz"), paste0(path, ".vcf"))
    vcf <- vcf[file.exists(vcf)][1]
    if (is.na(vcf)) stop("VCF file not found for the MoBPS engine")
    pop <- suppressMessages(MoBPS::creating.diploid(vcf = vcf, sex.s = sex,
                                                    bpcm.conversion = 1e6))
  }

  index_sim <- numeric(n.rep)
  for (i in seq_len(n.rep)) {
    if (engine == "gene-drop") {
      off <- gene_drop(G0, sex)
      sex_off <- sex                      # same sex ratio as the base
      kin <- popkin::popkin(off)
    } else {
      cohort <- paste0("G", i)
      pop <- suppressMessages(MoBPS::breeding.diploid(
        pop, breeding.size = c(n.male, n.female),
        selection.size = c(n.male, n.female), selection.criteria = "random",
        selection.m.gen = 1, selection.f.gen = 1, name.cohort = cohort))
      sex_off <- MoBPS::get.sex(pop, cohorts = cohort)

      popkin_input <- mobps_to_popkin(population = pop, cohorts = paste0("G", i))

      # Estimate the genomic kinship matrix
      kin <- do.call(popkin::popkin, popkin_input)
    }

    index_sim[i] <- compute_index(kin, sex_off, subset.sex)
  }

  # ---- Part IV: test ----
  res <- test_index(index_real, index_sim, method, test, side)
  structure(c(list(index_real = index_real, index_sim = index_sim, individual_inb = individual_inb,
                   n.male = n.male, n.female = n.female, engine = engine), res), class = "sim_indiv")
}
