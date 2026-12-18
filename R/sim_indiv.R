
#' Simulation of random mating from provided VCF and index computation
#'
#' @param path path to VCF
#' @param n.rep number of replication
#' @param rand.sex Randomize sex assignment? (logical, default = TRUE)
#'
#' @return S3 object containing a value of real index, a vector of simulated index, no. of female and male in the sample
#' @export
#'
#' @examples
#' sim_indiv(path = "/travail/yshakya/Equids/MOBPS/InDiv/inst/extdata/toy_data/import_test",
#'           n.rep = 5)
#'
#'

sim_indiv <- function(path, n.rep, rand.sex = TRUE) {

  #########-----   Part I: computing real index from the input -----#########

  # Check at least one valid format exists
  plink_files <- paste0(path, c(".bed", ".bim", ".fam"))
  vcf_file    <- paste0(path, c(".vcf.gz", ".gz"))

  if (!all(file.exists(plink_files)) &&
      !file.exists(vcf_file)) {
    stop("No valid input file found at: ", path)  # path not file
  }

  # Check n_rep is a positive integer
  if (!is.numeric(n.rep) || n.rep < 1 || n.rep != round(n.rep)) {
    stop("n_rep must be a positive integer")
  }

  # Check rand.sex is logical
  if (!is.logical(rand.sex)) {
    stop("rand.sex must be TRUE or FALSE")
  }

  print(paste0("Calculating index value from the data"))

  suppressMessages(invisible(utils::capture.output(X2 <- BEDMatrix::BEDMatrix(path)))) #Loading genotype matrix

  kin <- popkin::popkin(X2)

  inb <- popkin::inbr(kin)  #Extract inbreeding coefficients from kinship

  # Store individual results
  individual_results <- data.frame(
    individual_id = colnames(inb),
    inbreeding = inb)

  index_real <- (mean(kin, na.rm = TRUE) - mean(inb, na.rm = TRUE))/(1- mean(inb, na.rm = TRUE))

   #########-----   Part II: Simulation begins -----#########

  suppressMessages(invisible(utils::capture.output(fam <- genio::read_fam(paste0(path, ".fam")))))

  if (rand.sex) {
    message("Sex assigned randomly")

    n <- length(fam[[5]])

    # Guaranteed equal split
    fam[[5]] <- sample(c(rep(1, floor(n/2)),   # males
                    rep(2, ceiling(n/2)))) # females

    n.female <- sum(fam[[5]] == 2)

    n.male <- sum(fam[[5]] == 1)

  } else {

    message("Sex taken from file")

    n.female <- sum(fam[[5]] == 2)

    n.male <- sum(fam[[5]] == 1)

  }

  pop.size <- c( n.male, n.female)

  sex <- fam[[5]]

  #######################starting Simulation ##########################################

  index_sim <- numeric()

  vcf_file <- if (file.exists(paste0(path, ".vcf"))) {
    paste0(path, ".vcf")
  } else if (file.exists(paste0(path, ".vcf.gz"))) {
    paste0(path, ".vcf.gz")
  } else {
    stop("VCF file not found")
  }

  suppressMessages(invisible(utils::capture.output(pop <-  MoBPS::creating.diploid(vcf= vcf_file, sex.s = sex ,bpcm.conversion = 1000000))))

  for (i in 1:n.rep) {

    print(paste0("starting simulation of random mating, round:", i))

    set.seed(i)

    suppressMessages(invisible(utils::capture.output(pop <- MoBPS::breeding.diploid(
                                                      population = pop,
                                                      breeding.size = pop.size,
                                                      selection.size = c(n.male, n.female),
                                                      selection.criteria = "random",
                                                      name.cohort = paste0("G", i)))))

    ##########-----   Part III: Obtaining simulated genotypes(ped,map)   -----#########

    # Extract and prepare genotype data
    popkin_input <- mobps_to_popkin(
      population = pop,
      cohorts = paste0("G", i)
    )

    # Estimate the genomic kinship matrix
    kinship <- do.call(popkin::popkin, popkin_input)

    x <- MoBPS::get.sex(population = pop, gen = 1)

    x <- MoBPS::get.sex(population = pop, gen = 1)

    males   <- as.numeric(names(x)[x == 1])
    females <- as.numeric(names(x)[x == 2])

    kinship_sex <- kinship[males, females, drop = FALSE]

    # Estimate individual inbreeding coefficients
    inbreeding <- popkin::inbr(kinship)


    index <- (mean(kinship, na.rm = TRUE) - mean(inbreeding, na.rm = TRUE))/(1- mean(inbreeding, na.rm = TRUE))
    index_sex <- (mean(kinship_sex, na.rm = TRUE) - mean(inbreeding, na.rm = TRUE))/(1- mean(inbreeding, na.rm = TRUE))

    index_sim <- c(index_sim, index)

    output <- structure(
      list(
        index_real = index_real,
        index_sim = index_sim,
        n.female = n.female,
        n.male = n.male),
      class = "sim_indiv")
  }

  return(output)

  #rm(list = c("X2", "kin", "inb", "index", "fam", "pop", "i", "index_real", "index_sim", "n.female", "n.male", "n", "plink_files", "vcf_file"))
}
