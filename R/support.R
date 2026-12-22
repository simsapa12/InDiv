
#install.packages("pkgdown")
#getwd()
#file.exists("DESCRIPTION")
#usethis::use_pkgdown()
#pkgdown::build_site()
#pkgdown::preview_site()

# #devtools::document()
output <- GDMI(path = "/travail/yshakya/Equids/MOBPS/InDiv/inst/extdata/toy_data/import_test",
               n.rep = 5,
               rand.sex = TRUE,
               subset.sex = TRUE,
               method = "p-emp",
               test = "one-sided",
               side = "greater",
               engine = "mobps",
               seed = 1)


p <- plot_GDMI(output$index_sim, output$index_real, test = "all")
