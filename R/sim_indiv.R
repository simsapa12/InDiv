
#' Simulation of random mating from provided VCF and index computation
#'
#' @param path path to VCF
#' @param n.rep number of replication
#'
#' @return S3 object containing a value of real index, a vector of simulated index, no. of female and male in the sample
#' @export
#'
#' @examples
#' sim_indiv(path = "/travail/yshakya/Equids/MOBPS/InDiv/inst/extdata/toy_data/import_test",
#'           n.rep = 5)
#'
#'
sim_indiv <- function(path, n.rep) {

  print(paste0("Calculating index value from the data"))

  suppressMessages(invisible(utils::capture.output(X2 <- BEDMatrix::BEDMatrix(path)))) #Loading genotype matrix

  kin <- popkin::popkin(X2)

  inb <- popkin::inbr(kin)  #Extract inbreeding coefficients from kinship

  index_real <- (mean(kin, na.rm = TRUE) - mean(inb, na.rm = TRUE))/(1- mean(inb, na.rm = TRUE))

  #Simulation begins

  suppressMessages(invisible(utils::capture.output(fam <- genio::read_fam(paste0(path, ".fam")))))

  n.female <- sum(fam[[5]] == 2)

  n.male <- sum(fam[[5]] == 1)

  if (n.female == 0 || n.male == 0) {
    warning("Missing one or both sexes in fam file; randomly assigning sex to all individuals")
    fam[[5]] <- sample(
      c(1, 2),
      length(fam[[5]]),
      replace = TRUE,
      prob = c(0.5, 0.5)
    )
  }

  n.female <- sum(fam[[5]] == 2)

  n.male <- sum(fam[[5]] == 1)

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

  MoBPS::get.pedmap(
    pop,
    path = "sim",
    cohort = paste0("G", i, c("_F", "_M"))
  )

  output <- system2(
    "plink-1-09",
    args = c(
      "--file", "sim",
      "--chr-set", "50",
      "--allow-extra-chr",
      "--make-bed",
      "--out", "sim"
    ),
    stdout = TRUE,
    stderr = TRUE
  )

  status <- attr(output, "status", exact = TRUE)

  if (!is.null(status) && status != 0) {
    stop(
      "PLINK failed with exit status ", status, ":\n",
      paste(output, collapse = "\n")
    )
  }

  #Loading genotype matrix
  suppressMessages(invisible(utils::capture.output(X2 <- BEDMatrix::BEDMatrix("sim"))))

  kin <- popkin::popkin(X2)

  #Extract inbreeding coefficients from kinship
  inb <- popkin::inbr(kin)

  index <- (mean(kin, na.rm = TRUE) - mean(inb, na.rm = TRUE))/(1- mean(inb, na.rm = TRUE))

  index_sim <- c(index_sim, index)

  }

  file.remove(list.files(pattern = "^sim")) #Removing file

  output <- structure(
    list(
      index_real = index_real,
      index_sim = index_sim,
      n.female = n.female,
      n.male = n.male
    ),
    class = "sim_indiv"
  )

  return(output)

  rm(list = c("X2", "kin", "inb", "index", "fam", "pop", "i", "index_real", "index_sim", "n.female", "n.male"))
}
