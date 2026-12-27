#' Test an observed kinship-inbreeding index against random mating
#'
#' @param path Path prefix of PLINK files (.bed/.bim/.fam) and a VCF (.vcf or .vcf.gz)
#' @param n.rep Number of independent random-mating replicates
#' @param rand.sex Randomize sex in the .fam file, default is TRUE, if FALSE uses plink sex if available
#' @param subset.sex Compute kinship only between males and females, default is TRUE, if false computes mean kinship for all pairs
#' @param alpha Significance level as a proportion.
#' @param alternative Upper, lower or equal-tail two-sided test.
#' @param bpcm.conversion Number of base pairs per centiMorgan. Default 1e6
#' @param seed Integer simulation seed.
#' @param engine "gene-drop" (fast, no linkage) or "mobps"
#' @return A panmix_test list containing observed results, null summaries,Monte Carlo tail probabilities, critical values and analysis settings.
#' @export
#' @examples
#' f <- system.file("extdata", package = "PanmixTest")
#' path <- paste0(f, "/toy_data")
#' panmix_test(path = path,
#'           n.rep = 20,
#'           rand.sex = TRUE,
#'           subset.sex = TRUE,
#'           alpha = 0.05,
#'           alternative= "two.sided",
#'           engine = "mobps",
#'           bpcm.conversion = 1e6,
#'           seed = 1)


panmix_test <- function(path, n.rep,
                        rand.sex = TRUE,
                        subset.sex = TRUE,
                        alpha = 0.05,
                        alternative= c("two.sided","greater","less"),
                        engine = c("gene-drop", "mobps"),
                        bpcm.conversion = 1e6,
                        seed = NULL) {

  alternative <- match.arg(alternative)
  engine <- match.arg(engine)

  if (!is.numeric(n.rep) || length(n.rep) != 1 || n.rep < 1 || n.rep != round(n.rep))
    stop("n.rep must be a positive integer")
  if (!is.logical(rand.sex) || !is.logical(subset.sex))
    stop("rand.sex and subset.sex must be TRUE or FALSE")
  if (!all(file.exists(paste0(path, c(".bed", ".bim", ".fam")))))
    stop("PLINK files not found at: ", path)
  if (!is.null(seed)) set.seed(seed)

  # ---- Part I: real index ---- #
  fam <- suppressMessages(genio::read_fam(paste0(path, ".fam")))
  n <- nrow(fam)
  sex <- if (rand.sex) sample(rep(1:2, c(floor(n / 2), ceiling(n / 2)))) else fam$sex
  if (subset.sex && !all(c(1, 2) %in% fam$sex)) stop("Supply complete sex labels for both sexes or use subset.sex=FALSE")
  n.male <- sum(sex == 1); n.female <- sum(sex == 2)

  X <- BEDMatrix::BEDMatrix(path, simple_names = TRUE)
  kin <- popkin::popkin(X)
  inb <- popkin::inbr(kin)
  individual_inb <- inb
  kinship_pair <- kin
  index_real <- if (subset.sex) ((mean(kin[which(sex == 2), which(sex == 1), drop = FALSE]))- mean(inb, na.rm = TRUE)) / (1 - mean(inb, na.rm = TRUE)) else
  (mean(kin[lower.tri(kin)], na.rm = TRUE) - mean(inb, na.rm = TRUE)) / (1 - mean(inb, na.rm = TRUE))

  # ---- Part II/III: simulations ---- #
  G0 <- NULL; pop <- NULL
  if (engine == "gene-drop") {
    G0 <- t(as.matrix(X))                 # loci x individuals, 0/1/2
  } else {
    vcf <- c(paste0(path, ".vcf.gz"), paste0(path, ".vcf"))
    vcf <- vcf[file.exists(vcf)][1]
    if (is.na(vcf)) stop("VCF file not found for the MoBPS engine")

    if (!is.numeric(bpcm.conversion) || length(bpcm.conversion) != 1 ||
        is.na(bpcm.conversion) || bpcm.conversion <= 0) {
      stop("`bpcm.conversion` must be a single positive number.")
    }

    pop <- MoBPS::creating.diploid(vcf = vcf, sex.s = sex, bpcm.conversion = 1e6, verbose = FALSE)
  }

  index_sim <- numeric(n.rep)
  for (i in seq_len(n.rep)) {
    if (engine == "gene-drop") {
      off <- gene_drop(G0, sex)
      sex_off <- sex                      # same sex ratio as the base
      kin <- popkin::popkin(off)
      inb <- popkin::inbr(kin)

    } else {
      cohort <- paste0("G", i)
      pop <- MoBPS::breeding.diploid(
        pop, breeding.size = c(n.male, n.female),
        selection.size = c(n.male, n.female), selection.criteria = "random",
        selection.m.gen = 1, selection.f.gen = 1, name.cohort = cohort, verbose = FALSE)
      sex_off <- MoBPS::get.sex(pop, cohorts = cohort)

      popkin_input <- mobps_to_popkin(population = pop, cohorts = paste0("G", i))

      # Estimate the genomic kinship matrix
      kin <- do.call(popkin::popkin, popkin_input)
      inb <- popkin::inbr(kin)
    }

    index_sim[i] <- if (subset.sex) ((mean(kin[which(sex == 2), which(sex == 1), drop = FALSE]))- mean(inb, na.rm = TRUE)) / (1 - mean(inb, na.rm = TRUE)) else
      (mean(kin[lower.tri(kin)], na.rm = TRUE) - mean(inb, na.rm = TRUE)) / (1 - mean(inb, na.rm = TRUE))
  }

  # ---- Part IV: test ---- #

    test <- tail_test(index_real,index_sim,alpha,alternative)

#' @export
    output <- structure(c(list(observed= index_real, null=index_sim, inbreeding = individual_inb, kinship = kinship_pair, sex = sex,
                     settings=list(seed=seed,n.rep=n.rep, n_females = n.female, n_males= n.male,
                                   MoBPS=as.character(utils::packageVersion("MoBPS")),popkin=as.character(utils::packageVersion("popkin")))),test),
              class="panmix_test")
  }



