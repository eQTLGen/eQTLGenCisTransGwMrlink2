#!/usr/bin/env Rscript

library(arrow)
library(tidyverse)
library(data.table)
library(coloc)
library(susieR)
library(rtracklayer)
library(argparse)
library(Rfast)
library(Cairo)
library(IGUtilityPackage)
library(duckdbfs)

setDTthreads(1)

set.seed(8)

parser <- ArgumentParser(description = "Run MRLink2 for every cis-eQTL locus to detect causal effect between cis- and all trans-eQTL.")

parser$add_argument("--finemapped_results",
  metavar = "file", type = "character",
  help = "File with eQTLGen fine-mapped lead variants."
)
parser$add_argument("--gene_id",
  type = "character",
  help = "ENSEMBL Gene ID for which to run the analysis."
)
parser$add_argument("--eqtl_folder",
  metavar = "file", type = "character",
  help = "eQTLGen parquet folder with per gene output files."
)
parser$add_argument("--ld_folder",
  metavar = "file", type = "character",
  help = "eQTLGen parquet folder with LD files derived from permuted analysis. This is used for estimating in-sample LD."
)
parser$add_argument("--reference",
  metavar = "file", type = "character",
  help = "eQTLGen SNP reference file in parquet format."
)
parser$add_argument("--cis_trans_filter",
  metavar = "file", type = "character",
  help = "File with cis and trans genes to analyse. Tab-delimited, headers cis and trans."
)
parser$add_argument("--normalise_effects",
  type = "logical",
  help = "Whether to normalise betas and se(betas)."
)
parser$add_argument("--i2_thresh",
  type = "numeric", default = 40,
  help = "Heterogeneity threshold. Defaults to <40%."
)
parser$add_argument("--maxN_thresh",
  type = "numeric", default = 0.8,
  help = "Per gene maximal sample size threshold. Defaults to 0.8 (SNPs with >=0.8*max(N))."
)
parser$add_argument("--minN_thresh",
  type = "numeric", default = 0,
  help = "Minimal sample size threshold. Defaults to 0 (no filtering)."
)
parser$add_argument("--mr_window",
  type = "numeric", default = 250000,
  help = "Window to use around cis-eQTL lead variant. Defaults to 250000."
)
parser$add_argument("--output",
  metavar = "file", type = "character",
  help = "Output file."
)
parser$add_argument("--gtf",
  metavar = "file", type = "character",
  help = "GTF file for locus visualisation"
)
parser$add_argument("--reverse_mr",
  metavar = "logical",
  help = "Whether to run trans-cis reverse MR"
)

args <- parser$parse_args()

args$reverse_mr <- as.logical(args$reverse_mr)
args$normalise_effects <- as.logical(args$normalise_effects)

print(args$reverse_mr)
isTRUE(args$reverse_mr)

#############
# Functions #
#############

# Extract locus as data table
get_ld_matrix_wide <- function(permuted_dataset, variants) {
  start.time <- Sys.time()

  rho_mat <- permuted_dataset %>%
    filter(variant_index %in% variants) %>%
    collect() %>%
    as.data.table() %>%
    as.matrix(rownames = 1)

  start.time <- Sys.time()

  rho_mat <- rho_mat - rowMeans(rho_mat)
  # Standardize each variable
  rho_mat <- rho_mat / sqrt(rowSums(rho_mat^2))
  # Calculate correlations
  ld_matrix <- tcrossprod(rho_mat)

  end.time <- Sys.time()
  time.taken <- end.time - start.time

  print(time.taken)
  return(ld_matrix)
}

# MRLink2 functions from Dr. Adriaan van der Graaf (https://github.com/adriaan-vd-graaf/mrlink2/blob/main/R/mr_link_2_functions.R)
mr_link2_loglik_reference_v2 <- function(th, lam, c_x, c_y, n_x, n_y) {
  # Convert n_x and n_y to float
  n_x <- as.numeric(n_x)
  n_y <- as.numeric(n_y)
  a <- th[1]
  tX <- abs(th[2])
  tY <- abs(th[3])

  Dyy <- 1 / (n_y * lam + tY)

  if (a != 0) {
    Dxx <- 1 / (exp(log(a^2 * n_y + n_x) + log(lam)) + tX -
      exp(log(a^2 * n_y^2 * lam^2) - log(n_y * lam + tY)))
    Dxy <- -Dxx * a * exp(log(n_y * lam) - log(n_y * lam + tY))
    Dyy <- Dyy + exp(log(Dxx * (a^2 * n_y^2 * lam^2)) - (2 * log(n_y * lam + tY)))
    asq_ny_sq_lam_sq_div_ny_lam_ty <- exp(log(a^2 * n_y^2 * lam^2) - log(n_y * lam + tY))
  } else {
    Dxx <- 1 / (exp(log(n_x) + log(lam)) + tX)
    Dxy <- -Dxx * a * exp(log(n_y * lam) - log(n_y * lam + tY))
    asq_ny_sq_lam_sq_div_ny_lam_ty <- 0 * lam
  }

  dX <- n_x * c_x + a * n_y * c_y
  dY <- n_y * c_y
  m <- length(c_x)

  loglik <- -m * log(2 * pi) -
    (1 / 2) * sum(log((a^2 * n_y + n_x) * lam + tX - asq_ny_sq_lam_sq_div_ny_lam_ty)) -
    (1 / 2) * sum(log(n_y * lam + tY)) +
    (1 / 2) * (sum(dX^2 * Dxx) + 2 * sum(dX * dY * Dxy) + sum(dY^2 * Dyy)) -
    (n_x / 2) * sum((c_x^2) / lam) -
    (n_y / 2) * sum((c_y^2) / lam) +
    (m / 2) * (log(n_x) + log(n_y)) - sum(log(lam)) + (m / 2) * (log(tX) + log(tY))

  return(-loglik)
}

mr_link2_loglik_alpha_h0 <- function(th, lam, cX, cY, nX, nY) {
  return(mr_link2_loglik_reference_v2(c(0, th[1], th[2]), lam, cX, cY, nX, nY))
}

mr_link2_loglik_sigma_y_h0 <- function(th, lam, c_x, c_y, n_x, n_y) {
  n_x <- as.numeric(n_x)
  n_y <- as.numeric(n_y)
  a <- th[1]
  tX <- abs(th[2])

  Dyy <- rep(0, length(lam))

  if (a != 0) {
    Dxx <- 1 / (exp(log(a^2 * n_y + n_x) + log(lam)) + tX)
    Dxy <- rep(0, length(lam))
    asq_ny_sq_lam_sq_div_ny_lam_ty <- rep(0, length(lam))
  } else {
    Dxx <- 1 / (exp(log(n_x) + log(lam)) + tX)
    Dxy <- rep(0, length(lam))
    asq_ny_sq_lam_sq_div_ny_lam_ty <- rep(0, length(lam))
  }

  dX <- n_x * c_x + a * n_y * c_y
  dY <- n_y * c_y
  m <- length(c_x)

  loglik <- -m * log(2 * pi) -
    (1 / 2) * sum(log((a^2 * n_y + n_x) * lam + tX - asq_ny_sq_lam_sq_div_ny_lam_ty)) +
    (1 / 2) * (sum(dX^2 * Dxx) + 2 * sum(dX * dY * Dxy) + sum(dY^2 * Dyy)) -
    (n_x / 2) * sum((c_x^2) / lam) -
    (n_y / 2) * sum((c_y^2) / lam) +
    (m / 2) * (log(n_x) + log(n_y)) - sum(log(lam)) + (m / 2) * log(tX)

  return(-loglik)
}

mr_link2 <- function(selected_eigenvalues, selected_eigenvectors,
                     exposure_betas, outcome_betas,
                     n_exp, n_out, sigma_exp_guess, sigma_out_guess) {
  start_time <- Sys.time()

  # Define optimization options
  method <- "Nelder-Mead"
  control <- list(maxit = 300)

  # Calculate c_x and c_y
  c_x <- t(selected_eigenvectors) %*% exposure_betas
  c_y <- t(selected_eigenvectors) %*% outcome_betas

  max_sigma <- sqrt(.Machine$double.xmax)

  # Alpha h0 estimation
  alpha_h0_guesses <- list(
    c(sigma_exp_guess, sigma_out_guess),
    c(max_sigma, max_sigma),
    c(1, max_sigma),
    c(1e3, 1e3)
  )

  alpha_h0_results <- optim(
    par = alpha_h0_guesses[[1]],
    fn = mr_link2_loglik_alpha_h0,
    gr = NULL,
    selected_eigenvalues, c_x, c_y, n_exp, n_out,
    method = method, control = control
  )

  # Loop over other guesses
  for (alpha_h0_guess in alpha_h0_guesses[-1]) {
    if (alpha_h0_results$convergence == 0) break

    new_alpha_h0_results <- optim(
      par = alpha_h0_guess,
      fn = mr_link2_loglik_alpha_h0,
      gr = NULL,
      selected_eigenvalues, c_x, c_y, n_exp, n_out,
      method = method, control = control
    )

    if (alpha_h0_results$value >= new_alpha_h0_results$value) {
      alpha_h0_results <- new_alpha_h0_results
    }
  }

  # Sigma_y estimation
  sigma_y_guesses <- list(
    c(0.0, sigma_exp_guess),
    c(1.0, sigma_exp_guess),
    c(0.0, alpha_h0_results$par[1]),
    c(1.0, alpha_h0_results$par[1]),
    c(0.0, max_sigma),
    c(1e-10, max_sigma)
  )

  sigma_y_h0_results <- optim(
    par = sigma_y_guesses[[1]],
    fn = mr_link2_loglik_sigma_y_h0,
    gr = NULL,
    selected_eigenvalues, c_x, c_y, n_exp, n_out,
    method = method, control = control
  )

  for (sigma_y_guess in sigma_y_guesses[-1]) {
    if (sigma_y_h0_results$convergence == 0) break

    new_sigma_y_h0_results <- optim(
      par = sigma_y_guess,
      fn = mr_link2_loglik_sigma_y_h0,
      gr = NULL,
      selected_eigenvalues, c_x, c_y, n_exp, n_out,
      method = method, control = control
    )

    if (new_sigma_y_h0_results$value < sigma_y_h0_results$value) {
      sigma_y_h0_results <- new_sigma_y_h0_results
    }
  }

  # Ha estimation
  ha_guesses <- list(
    c(0.0, alpha_h0_results$par[1], alpha_h0_results$par[2]),
    c(sigma_y_h0_results$par[1], sigma_y_h0_results$par[2], sqrt(.Machine$double.xmax)),
    c(1.0, alpha_h0_results$par[1], alpha_h0_results$par[2]),
    c(1e-10, max_sigma, max_sigma)
  )

  ha_results <- optim(
    par = ha_guesses[[1]],
    fn = mr_link2_loglik_reference_v2,
    gr = NULL,
    selected_eigenvalues, c_x, c_y, n_exp, n_out,
    method = method, control = control
  )

  for (ha_guess in ha_guesses[-1]) {
    if (ha_results$convergence == 0) break

    new_ha_result <- optim(
      par = ha_guess,
      fn = mr_link2_loglik_reference_v2,
      gr = NULL,
      selected_eigenvalues, c_x, c_y, n_exp, n_out,
      method = method, control = control
    )

    if (new_ha_result$value < ha_results$value) {
      ha_results <- new_ha_result
    }
  }

  # Likelihood Ratio Test and Estimation
  alpha <- ha_results$par[1]
  alpha_chi_sq <- 2 * (alpha_h0_results$value - ha_results$value)
  alpha_p_val <- pchisq(alpha_chi_sq, df = 1, lower.tail = FALSE)
  z_alpha <- ifelse(alpha_chi_sq <= 0, 0.0, sign(alpha) * sqrt(alpha_chi_sq))
  se_alpha <- ifelse(z_alpha != 0, alpha / z_alpha, NA)

  sigma_y <- 1 / abs(ha_results$par[3])
  sigma_y_chi_sq <- 2 * (sigma_y_h0_results$value - ha_results$value)
  sigma_y_p_val <- pchisq(sigma_y_chi_sq, df = 1, lower.tail = FALSE)
  z_sigma_y <- ifelse(sigma_y_chi_sq <= 0, 0.0, sqrt(sigma_y_chi_sq))
  se_sigma_y <- ifelse(z_sigma_y != 0, sigma_y / z_sigma_y, NA)

  # Return results as a list (equivalent to Python's dictionary)
  list(
    alpha = alpha,
    `se(alpha)` = se_alpha,
    `p(alpha)` = alpha_p_val,
    sigma_y = sigma_y,
    `se(sigma_y)` = se_sigma_y,
    `p(sigma_y)` = sigma_y_p_val,
    sigma_x = 1 / abs(ha_results$par[2]),
    alpha_h0_sigma_x = 1 / abs(alpha_h0_results$par[1]),
    alpha_h0_sigma_y = 1 / abs(alpha_h0_results$par[2]),
    alpha_h0_loglik = alpha_h0_results$value,
    sigma_y_h0_alpha = sigma_y_h0_results$par[1],
    sigma_y_h0_sigma_x = 1 / abs(sigma_y_h0_results$par[2]),
    sigma_y_h0_loglik = sigma_y_h0_results$value,
    ha_loglik = ha_results$value,
    optim_alpha_h0_success = alpha_h0_results$convergence == 0,
    optim_alpha_h0_nit = alpha_h0_results$counts,
    optim_sigma_y_h0_success = sigma_y_h0_results$convergence == 0,
    optim_sigma_y_h0_nit = sigma_y_h0_results$counts,
    optim_ha_success = ha_results$convergence == 0,
    optim_ha_nit = ha_results$counts,
    function_time = as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  )
}

remove_highly_correlated <- function(ld_matrix, snp_ordering, max_correlation) {
  # Remove NAs from the correlation matrix
  ld_matrix[is.na(ld_matrix)] <- 0

  # Initialize a logical vector to mark rows/columns to remove
  idxs_to_remove <- rep(FALSE, nrow(ld_matrix))

  # Find pairs of SNPs that are highly correlated
  correlated_indices <- which(abs(ld_matrix) >= max_correlation, arr.ind = TRUE)

  to_remove <- vector("logical", length = nrow(ld_matrix))

  # Loop through correlated pairs and mark SNPs to remove
  for (i in seq_len(nrow(correlated_indices))) {
    a <- correlated_indices[i, 1]
    b <- correlated_indices[i, 2]

    if ((!to_remove[a] && !to_remove[b]) && (a != b)) {
      to_remove[b] <- TRUE
    }
  }

  # Remove highly correlated SNPs from both the matrix and the SNP list
  ld_matrix <- ld_matrix[!to_remove, !to_remove]
  pruned_snps <- snp_ordering[!to_remove]

  return(list(ld_matrix = ld_matrix, pruned_snps = pruned_snps))
}

mr_link2_analysis <- function(exposure_betas, outcome_betas, ld_matrix, n_exp, n_out, max_correlation = 0.99) {
  # Prune highly correlated SNPs
  snp_ordering <- seq_len(nrow(ld_matrix)) # Simple numbering for SNPs
  pruned_data <- remove_highly_correlated(ld_matrix, snp_ordering, max_correlation)
  pruned_ld_matrix <- pruned_data$ld_matrix
  pruned_snps <- pruned_data$pruned_snps

  # Eigenvalue decomposition
  eigen_decomp <- eigen(pruned_ld_matrix)
  eigenvalues <- eigen_decomp$values
  eigenvectors <- eigen_decomp$vectors

  # Calculate cumulative variance explained
  variance_explained <- cumsum(eigenvalues) / sum(eigenvalues)

  # Select the eigenvectors that explain at least 99% of the variance
  threshold_index <- min(which(variance_explained >= 0.99))
  selected_eigenvectors <- eigenvectors[, 1:threshold_index]
  selected_eigenvalues <- eigenvalues[1:threshold_index]

  # Call the existing MR-link-2 function
  # Assuming `mr_link2` is already defined in R and takes the following arguments:
  # - selected_eigenvalues
  # - selected_eigenvectors
  # - exposure_betas
  # - outcome_betas
  # - n_exp (number of individuals in exposure dataset)
  # - n_out (number of individuals in outcome dataset)
  sigma_exp_guess <- 0.01 # You can adjust or estimate this as needed
  sigma_out_guess <- 0.001 # You can adjust or estimate this as needed

  # Subset the betas based on pruned SNPs
  exposure_betas_pruned <- exposure_betas[pruned_snps]
  outcome_betas_pruned <- outcome_betas[pruned_snps]

  # Perform the MR-link-2 estimation
  mr_result <- mr_link2(
    selected_eigenvalues = selected_eigenvalues,
    selected_eigenvectors = selected_eigenvectors,
    exposure_betas = exposure_betas_pruned,
    outcome_betas = outcome_betas_pruned,
    n_exp = n_exp,
    n_out = n_out,
    sigma_exp_guess = sigma_exp_guess,
    sigma_out_guess = sigma_out_guess
  )

  return(mr_result)
}

## TODO add normalisation functionality
# if (args$normalise_effects == TRUE) {
#       message("Normalising exposure effect sizes...")
#       start_time <- Sys.time()

#       z2_exposure <- z_scores_exposure * z_scores_exposure
#       betas_exposure <- z_scores_exposure / sqrt(n_exposure + z2_exposure)
#       ses_exposure <- 1 / sqrt(n_exposure + z2_exposure)

#       rm(z2_exposure)
# }



############
# Analysis #
############

# Read in fine-mapped results
fine_mapped <- fread(args$finemapped_results)

# Read in cis-trans filter
cis_trans <- fread(args$cis_trans_filter)
cis_trans <- cis_trans[cis %in% args$gene_id]

# get the cis-region of specific gene
fine_mapped <- fine_mapped[phenotype %in% args$gene_id & type == "cis"]

# 250kb +/- position of the lead variant
fine_mapped <- fine_mapped[abs(beta/standard_error) == max(abs(beta/standard_error))][1, ]


cis_region_chr <- as.integer(unique(fine_mapped$chromosome))
cis_region_start <- as.integer(fine_mapped$bp) - 250000
if (cis_region_start < 0 ){cis_region_start <- 0}
cis_region_end <- as.integer(fine_mapped$bp) + 250000

# SNP reference
message("Filter referece...")
ref <- duckdbfs::open_dataset(args$reference) %>%
  filter(bp >= cis_region_start & bp <= cis_region_end & chromosome == cis_region_chr) %>%
  select(variant_index, variant) %>%
  collect() %>%
  as.data.table()

ref <- ref[order(variant_index), ]

snps <- as.integer(ref$variant_index)
message("Filter reference...done!")

print(head(snps))
print(length(snps))

# Get list of all genes aside from cis-eQTL gene

genes <- str_remove(list.files(paste0(args$eqtl_folder)), "phenotype=")

print(length(genes))
genes <- genes[!genes %in% args$gene_id]

# If cis-trans filter active, take only those trans-genes
if (nrow(cis_trans) > 0){
genes <- genes[genes %in% cis_trans$trans]
}
print(length(genes))

# Read in cis-region
message("Reading cis-eQTL parquet file...")
start <- Sys.time()
cis_eqtls <- duckdbfs::open_dataset(list.files(paste0(args$eqtl_folder, "/phenotype=", args$gene_id), full.names = TRUE))
cis_eqtls <- cis_eqtls %>%
  filter(variant_index %in% snps) %>%
  collect() %>%
  filter((i_squared <= args$i2_thresh | is.na(i_squared))) %>%
  filter(sample_size >= args$maxN_thresh * max(sample_size) &
    sample_size >= args$minN_thresh) %>%
  as.data.table()

cis_eqtls <- cis_eqtls[order(variant_index)]

end <- Sys.time()
end - start
message("Reading cis-eQTL parquet file...done!")
message(paste(nrow(cis_eqtls), "variants in the data!"))

cis_snps <- tibble(variant_index = as.integer(cis_eqtls$variant_index))

# Read in LD
ld_dataset <- duckdbfs::open_dataset(args$ld_folder) %>% filter(chr == cis_region_chr)
message("LD loaded!")
ld_mat <- get_ld_matrix_wide(
  permuted_dataset = ld_dataset,
  variants = as.integer(cis_eqtls$variant_index)
)
message("LD read!")


ld_mat <- ld_mat[order(as.integer(rownames(ld_mat))), order(as.integer(colnames(ld_mat)))]

print(dim(ld_mat))


if(!all(colnames(ld_mat) == cis_eqtls$variant_index)){
  stop("Misalignment of variants!")
}

# in the loop read in trans-regions, 
# filter exposure, outcome, and LD matrix 
# calculate n_exposure (median of the region)
# run MRLink2
res1 <- data.table(
    cis = rep(args$gene_id, times = length(genes)),
    trans = NA,
    median_N_cis = NA,
    median_N_trans = NA,
    median_i2_cis = NA,
    median_i2_trans = NA,
    alpha = NA,
    se_alpha = NA,
    p_alpha = NA,
    sigma_y = NA,
    se_sigma_y = NA,
    p_sigma_y = NA,
    sigma_x = NA,
    alpha_h0_sigma_x = NA,
    alpha_h0_sigma_y = NA,
    alpha_h0_loglik = NA,
    sigma_y_h0_alpha = NA,
    sigma_y_h0_sigma_x = NA,
    sigma_y_h0_loglik = NA,
    ha_loglik = NA,
    optim_alpha_h0_success = NA,
    optim_alpha_h0_nit = NA,
    optim_sigma_y_h0_success = NA,
    optim_sigma_y_h0_nit = NA,
    optim_ha_success = NA,
    optim_ha_nit = NA,
    function_time = NA,
    analysis = NA,
    n_snps = NA
)

if (isTRUE(args$reverse_mr)){
  message("Reverse MR active!")
  res2 <- res1
}

max_index <- length(genes)
message("Analyzing trans-eQTL genes in loop")

iterator <- 0
for (gene_index in genes){

iterator <- iterator + 1
if (iterator %in% seq(from = 0, to = 17000, by = 100)) {
  message(paste0("Analysing ", iterator, "/", max_index))
}

start <- Sys.time()
#message("Reading in trans-gene...")
trans_eqtls <- duckdbfs::open_dataset(list.files(paste0(args$eqtl_folder, "/phenotype=", gene_index), full.names = TRUE))
trans_eqtls <- trans_eqtls %>%
  filter(variant_index %in% cis_snps$variant_index) %>%
  #inner_join(cis_snps, by = "variant_index", copy = TRUE) %>%
  collect() %>%
  filter((i_squared <= args$i2_thresh | is.na(i_squared))) %>%
  filter(sample_size >= args$maxN_thresh * max(sample_size) &
         sample_size >= args$minN_thresh) %>%
  as.data.table()

trans_eqtls <- trans_eqtls[order(as.integer(variant_index))]

#message("Reading in trans-gene...done!")

cis_eqtls_f <- cis_eqtls[as.integer(variant_index) %in% as.integer(trans_eqtls$variant_index)]
ld_mat_f <- ld_mat[as.integer(rownames(ld_mat)) %in% as.integer(cis_eqtls_f$variant_index), as.integer(colnames(ld_mat)) %in% as.integer(cis_eqtls_f$variant_index)]

if(!(all(as.integer(cis_eqtls_f$variant_index) == as.integer(rownames(ld_mat_f))) &
all(as.integer(trans_eqtls$variant_index) == as.integer(rownames(ld_mat_f))) &
all(as.integer(colnames(ld_mat_f)) == as.integer(rownames(ld_mat_f)))
)){

    stop("Misalignment of variants!")

}

n_exposure <- median(cis_eqtls_f$sample_size)
n_outcome <- median(trans_eqtls$sample_size)

i2_exposure <- median(cis_eqtls_f$i_squared)
i2_outcome <- median(trans_eqtls$i_squared)

####################
# MRLink2 analysis #
####################

# cis-trans
res_temp <- mr_link2_analysis(
  exposure_betas = cis_eqtls_f$beta,
  outcome_betas = trans_eqtls$beta,
  ld_matrix = ld_mat_f,
  n_exp = n_exposure,
  n_out = n_outcome,
  max_correlation = 0.99
)

res1$trans[iterator] <- gene_index
res1$median_N_cis[iterator] <- n_exposure
res1$median_N_trans[iterator] <- n_outcome
res1$median_i2_cis[iterator] <- i2_exposure
res1$median_i2_trans[iterator] <- i2_outcome
res1$alpha[iterator] <- res_temp$alpha
res1$se_alpha[iterator] <- res_temp$`se(alpha)`
res1$p_alpha[iterator] <- res_temp$`p(alpha)`
res1$sigma_y[iterator] <- res_temp$sigma_y
res1$se_sigma_y[iterator] <- res_temp$`se(sigma_y)`
res1$p_sigma_y[iterator] <- res_temp$`p(sigma_y)`
res1$sigma_x[iterator] <- res_temp$sigma_x
res1$alpha_h0_sigma_x[iterator] <- res_temp$alpha_h0_sigma_x
res1$alpha_h0_sigma_y[iterator] <- res_temp$alpha_h0_sigma_y
res1$alpha_h0_loglik[iterator] <- res_temp$alpha_h0_loglik
res1$sigma_y_h0_alpha[iterator] <- res_temp$sigma_y_h0_alpha
res1$sigma_y_h0_sigma_x[iterator] <- res_temp$sigma_y_h0_sigma_x
res1$sigma_y_h0_loglik[iterator] <- res_temp$sigma_y_h0_loglik
res1$ha_loglik[iterator] <- res_temp$ha_loglik
res1$optim_alpha_h0_success[iterator] <- res_temp$optim_alpha_h0_success
res1$optim_alpha_h0_nit[iterator] <- res_temp$optim_alpha_h0_nit[1]
res1$optim_sigma_y_h0_success[iterator] <- res_temp$optim_sigma_y_h0_success
res1$optim_sigma_y_h0_nit[iterator] <- res_temp$optim_sigma_y_h0_nit[1]
res1$optim_ha_success[iterator] <- res_temp$optim_ha_success
res1$optim_ha_nit[iterator] <- res_temp$optim_ha_nit[1]
res1$function_time[iterator] <- res_temp$function_time
res1$analysis[iterator] <- "cis-trans"
res1$n_snps[iterator] <- nrow(ld_mat_f)

# trans-cis
if (isTRUE(args$reverse_mr)){
  res_temp <- mr_link2_analysis(
    exposure_betas = trans_eqtls$beta,
    outcome_betas = cis_eqtls_f$beta,
    ld_matrix = ld_mat_f,
    n_exp = n_outcome,
    n_out = n_exposure,
    max_correlation = 0.99
  )

  res2$trans[iterator] <- gene_index
  res2$median_N_cis[iterator] <- n_exposure
  res2$median_N_trans[iterator] <- n_outcome
  res2$median_i2_cis[iterator] <- i2_exposure
  res2$median_i2_trans[iterator] <- i2_outcome
  res2$alpha[iterator] <- res_temp$alpha
  res2$se_alpha[iterator] <- res_temp$`se(alpha)`
  res2$p_alpha[iterator] <- res_temp$`p(alpha)`
  res2$sigma_y[iterator] <- res_temp$sigma_y
  res2$se_sigma_y[iterator] <- res_temp$`se(sigma_y)`
  res2$p_sigma_y[iterator] <- res_temp$`p(sigma_y)`
  res2$sigma_x[iterator] <- res_temp$sigma_x
  res2$alpha_h0_sigma_x[iterator] <- res_temp$alpha_h0_sigma_x
  res2$alpha_h0_sigma_y[iterator] <- res_temp$alpha_h0_sigma_y
  res2$alpha_h0_loglik[iterator] <- res_temp$alpha_h0_loglik
  res2$sigma_y_h0_alpha[iterator] <- res_temp$sigma_y_h0_alpha
  res2$sigma_y_h0_sigma_x[iterator] <- res_temp$sigma_y_h0_sigma_x
  res2$sigma_y_h0_loglik[iterator] <- res_temp$sigma_y_h0_loglik
  res2$ha_loglik[iterator] <- res_temp$ha_loglik
  res2$optim_alpha_h0_success[iterator] <- res_temp$optim_alpha_h0_success
  res2$optim_alpha_h0_nit[iterator] <- res_temp$optim_alpha_h0_nit[1]
  res2$optim_sigma_y_h0_success[iterator] <- res_temp$optim_sigma_y_h0_success
  res2$optim_sigma_y_h0_nit[iterator] <- res_temp$optim_sigma_y_h0_nit[1]
  res2$optim_ha_success[iterator] <- res_temp$optim_ha_success
  res2$optim_ha_nit[iterator] <- res_temp$optim_ha_nit[1]
  res2$function_time[iterator] <- res_temp$function_time
  res2$analysis[iterator] <- "trans-cis"
  res2$n_snps[iterator] <- nrow(ld_mat_f)
}

end <- Sys.time()
end - start

}

dir.create(paste0("gene=", args$gene_id))

# write cis-trans
write_parquet(
    res1[, -1, with = FALSE],
    file.path(paste0("gene=", args$gene_id), "part-0.parquet"),
    compression = "zstd"
)

if (isTRUE(args$reverse_mr)){
  # write trans-cis
  write_parquet(
      res2[, -1, with = FALSE],
      file.path(paste0("gene=", args$gene_id), "part-1.parquet"),
      compression = "zstd"
  )
}

warnings()