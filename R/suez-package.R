#' suez: molecular response QTL mapping
#' 
#' @description Maps expression QTLs and genotype x condition (response) eQTLs with linear mixed models that account for repeated samples, relatedness and hidden confounders, extending the PANAMA approach to repeat measurements and multiple conditions (with optional local-ancestry models for admixed samples)
#' 
#' @name suez-package
#' @aliases suez
#' @useDynLib suez, .registration = TRUE
#' @import methods
#' @import Rcpp
#' @import doMC
#' @importFrom foreach foreach %do% %dopar%
#' @importFrom magrittr %>%
#' @importFrom stats model.matrix pt qnorm sd
#' 
#' @references 
#' * Fusi N, Stegle O, Lawrence ND. 2012. Joint modelling of confounding factors and prominent genetic regulators provides increased accuracy in genetical genomics studies. PLoS Computational Biology 8:e1002330. https://doi.org/10.1371/journal.pcbi.1002330, PMID: 22241974
#' 
#' * Knowles* DA, Burrows* CK, Blischak JD, Patterson KM, Serie DJ, Norton N, Ober C, Pritchard JK and Gilad Y (2018), "Determining the genetic basis of anthracycline-cardiotoxicity by molecular response QTL mapping in induced cardiomyocytes", eLife 7:e33480. https://doi.org/10.7554/eLife.33480
#' 
#' * Stan Development Team. RStan: the R interface to Stan. https://mc-stan.org
#' 
"_PACKAGE"

# foreach loop variable (learn_covariance)
utils::globalVariables("p")
