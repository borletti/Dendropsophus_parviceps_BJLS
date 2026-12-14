# ================================================================
#
# Landscape genetics analyses of Dendropsophus parviceps
#
# Analyses:
#   1. Load and validate distance matrices
#   2. Correlation among explanatory distance matrices
#   3. Multiple Matrix Regression with Randomization (MMRR)
#   4. Maximum-Likelihood Population Effects (MLPE) models
#
# MMRR permutations: 9,999
# MLPE estimation: maximum likelihood (REML = FALSE)
#
# ================================================================

library(ResistanceGA)
library(utils)
library(correlation)
library(see)

# ================================================================
# 1. SET DIRECTORIES
# ================================================================

# Set the root directory of the GitHub repository.
# Change this path to the location of the repository on your computer.

project_dir <- getwd()

landscape_dir <- file.path(project_dir, "landscape_genetics")
data_dir <- file.path(landscape_dir, "data")
results_dir <- file.path(landscape_dir, "results")

matrices_dir <- file.path(
  results_dir,
  "distance_matrices"
)

output_dir <- file.path(
  results_dir,
  "landscape_genetics"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# Load the MMRR function.

source(file.path(landscape_dir, "code", "MMRR.R"))


# ================================================================
# 2. LOAD DISTANCE MATRICES
# ================================================================

# Genetic distance matrix
genMat <- as.matrix(read.table(
  file.path(matrices_dir, "genetic.dist.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "",
  quote = "\""
))

storage.mode(genMat) <- "numeric"

# Geographic distance matrix

geoMat <- as.matrix(read.table(
  file.path(matrices_dir, "dist.geo.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t"
))

storage.mode(geoMat) <- "numeric"


# Environmental and landscape resistance matrices

b15Mat <- as.matrix(read.table(
  file.path(matrices_dir, "dist_b15.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t"
))

b18Mat <- as.matrix(read.table(
  file.path(matrices_dir, "dist_b18.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t"
))

enmMat <- as.matrix(read.table(
  file.path(matrices_dir, "dist_enm.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t"
))

triMat <- as.matrix(read.table(
  file.path(matrices_dir, "dist_tri.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t"
))

rivMat <- as.matrix(read.table(
  file.path(matrices_dir, "dist_river.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t"
))

basMat <- as.matrix(read.table(
  file.path(matrices_dir, "dist_basin.txt"),
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t"
))

#storage.mode(b15Mat) <- "numeric"
#storage.mode(b18Mat) <- "numeric"
#storage.mode(enmMat) <- "numeric"
#storage.mode(triMat) <- "numeric"
#storage.mode(rivMat) <- "numeric"
#storage.mode(basMat) <- "numeric"


# ================================================================
# 3. STANDARDIZE AND VALIDATE SAMPLE IDENTIFIERS
# ================================================================

# Standardize underscores to spaces in geographic and
# landscape resistance matrix identifiers.

#matrices <- list(
 # geo = geoMat,
 # bio15 = b15Mat,
 # bio18 = b18Mat,
 # enm = enmMat,
 # tri = triMat,
 # river = rivMat,
 # basin = basMat
#)

#for (i in seq_along(matrices)) {
  
 # rownames(matrices[[i]]) <- gsub(
 #   "_", " ", rownames(matrices[[i]])
 # )
  
 # colnames(matrices[[i]]) <- gsub(
 #   "_", " ", colnames(matrices[[i]])
  #)
  
#}

#geoMat <- matrices$geo
#b15Mat <- matrices$bio15
#b18Mat <- matrices$bio18
#enmMat <- matrices$enm
#triMat <- matrices$tri
#rivMat <- matrices$river
#basMat <- matrices$basin

# Use the genetic matrix as the reference for sample identifiers.

#sample_ids <- rownames(genMat)

#if (is.null(sample_ids) || is.null(colnames(genMat))) {
#  stop("The genetic matrix must contain row and column identifiers.")
#}

#if (anyDuplicated(sample_ids)) {
#  stop("Duplicated sampling identifiers in the genetic matrix.")
#}

#if (!identical(sample_ids, colnames(genMat))) {
#  stop("Genetic matrix row and column identifiers are not identical.")
#}


# Function to validate and reorder distance matrices.

#check_matrix <- function(x, name, reference_ids) {
  
#  if (nrow(x) != length(reference_ids) ||
#      ncol(x) != length(reference_ids)) {
#    stop("Incorrect matrix dimensions in: ", name)
#  }
  
#  if (is.null(rownames(x)) || is.null(colnames(x))) {
#    stop("Missing row or column identifiers in: ", name)
#  }
  
#  if (anyDuplicated(rownames(x)) ||
#      anyDuplicated(colnames(x))) {
#    stop("Duplicated identifiers in: ", name)
#  }
  
#  if (!setequal(rownames(x), reference_ids) ||
#      !setequal(colnames(x), reference_ids)) {
#    
#    message("\nIdentifier mismatch in matrix: ", name)
#    
#    message("Missing row identifiers:")
#    print(setdiff(reference_ids, rownames(x)))
    
#    message("Additional row identifiers:")
#    print(setdiff(rownames(x), reference_ids))
    
#    message("Missing column identifiers:")
#    print(setdiff(reference_ids, colnames(x)))
    
#    message("Additional column identifiers:")
#    print(setdiff(colnames(x), reference_ids))
    
#    stop(
#      "Sampling identifiers do not match the genetic matrix. ",
#      "Check the original sampling identifiers before proceeding."
#    )
#  }
  
  # Reorder rows and columns to match the genetic matrix.
  
#  x <- x[
#    reference_ids,
#    reference_ids,
#    drop = FALSE
#  ]
  
  # Check matrix symmetry.
  
#  if (!isTRUE(all.equal(
#    x,
#    t(x),
#    tolerance = 1e-8,
#    check.attributes = FALSE
#  ))) {
#    stop("Matrix is not symmetric: ", name)
#  }
  
  # Check for missing or non-finite values.
  
#  if (any(!is.finite(x))) {
#    stop("Missing or non-finite values in matrix: ", name)
  #}
  
  #return(x)
#}


# Validate the genetic matrix.

#genMat <- check_matrix(
  #genMat,
  #"genetic",
  #sample_ids
#)


# Validate all explanatory matrices.

#matrices <- lapply(names(matrices), function(nm) {
  
 # check_matrix(
  #  matrices[[nm]],
  #  nm,
  #  sample_ids
 # )
  
#})

#names(matrices) <- c(
 # "geo", "bio15", "bio18", "enm",
 # "tri", "river", "basin"
#)

#geoMat <- matrices$geo
#b15Mat <- matrices$bio15
#b18Mat <- matrices$bio18
#enmMat <- matrices$enm
#triMat <- matrices$tri
#rivMat <- matrices$river
#basMat <- matrices$basin

# ================================================================
# 4. CORRELATION AMONG EXPLANATORY DISTANCE MATRICES
# ================================================================

# Extract the upper triangle of each matrix.
# Diagonal and duplicated pairwise comparisons are excluded.

vec <- function(m) {
  m[upper.tri(m, diag = FALSE)]
}

geo_v <- vec(geoMat)
b15_v <- vec(b15Mat)
b18_v <- vec(b18Mat)
enm_v <- vec(enmMat)
tri_v <- vec(triMat)
riv_v <- vec(rivMat)
bas_v <- vec(basMat)

mat <- data.frame(
  geo = geo_v,
  bio15 = b15_v,
  bio18 = b18_v,
  enm = enm_v,
  tri = tri_v,
  riv = riv_v,
  bas = bas_v
)


# Correlation analysis.

result <- correlation(mat)

s <- summary(result)

# Plot Figure S1
pdf(
  file.path(output_dir, "FigS1.pdf"),
  width = 8,
  height = 8
)

plot(s)

dev.off()

# Save correlation results.

write.csv(
  as.data.frame(result),
  file = file.path(output_dir, "correlation_results.csv"),
  row.names = FALSE
)

# ================================================================
# 5. DEFINE EXPLANATORY MATRIX LISTS FOR MMRR
# ================================================================

# Individual predictors.

xgeo <- list(geo = geoMat)
xb15 <- list(bio15 = b15Mat)
xb18 <- list(bio18 = b18Mat)
xenm <- list(enm = enmMat)
xriv <- list(riv = rivMat)
xtri <- list(tri = triMat)
xbas <- list(bas = basMat)


# Combined predictors.

xbas_tri <- list(
  bas = basMat,
  tri = triMat
)

xbas_enm <- list(
  bas = basMat,
  enm = enmMat
)


# ================================================================
# 6. RESIDUALIZATION OF BIO18 DISTANCE MATRICES
# ================================================================

# Residualization analyses were performed based on the correlation
# patterns identified among predictor matrices (Supporting
# Information, Fig. S1). These analyses isolate the component of
# BIO18 resistance independent of watershed basin resistance
# (Basins) or geographic distance (IBD), depending on the model.

# BIO18 resistance residualized against basin resistance.
# The original full-matrix vectorization is retained.

bio18_res <- residuals(
  lm(as.vector(b18Mat) ~ as.vector(basMat))
)

bio18_resid_mat <- matrix(
  bio18_res,
  nrow = nrow(b18Mat)
)

xbas_b18 <- list(
  bas = basMat,
  bio18r = bio18_resid_mat
)


# BIO18 resistance residualized against geographic distance.

bio18_res_geo <- residuals(
  lm(as.vector(b18Mat) ~ as.vector(geoMat))
)

bio18_geo_resid_mat <- matrix(
  bio18_res_geo,
  nrow = nrow(b18Mat)
)

xgeo_b18 <- list(
  geo = geoMat,
  bio18r = bio18_geo_resid_mat
)


# Basin + TRI + residual BIO18.

xbas_tri_b18 <- list(
  bas = basMat,
  tri = triMat,
  bio18r = bio18_resid_mat
)


# Geographic distance + TRI + residual BIO18.

xgeo_b18_tri <- list(
  geo = geoMat,
  bio18r = bio18_geo_resid_mat,
  tri = triMat
)


# ================================================================
# 7. MULTIPLE MATRIX REGRESSION WITH RANDOMIZATION (MMRR)
# ================================================================

# All MMRR analyses use 9,999 permutations.


# IBD: geographic distance.

mmrr_geo <- MMRR(
  genMat,
  xgeo,
  nperm = 9999
)


# IBR: topographic ruggedness (TRI).

mmrr_tri <- MMRR(
  genMat,
  xtri,
  nperm = 9999
)


# IBR: precipitation of the warmest quarter (BIO18).

mmrr_bio18 <- MMRR(
  genMat,
  xb18,
  nperm = 9999
)


# IBR: precipitation seasonality (BIO15).

mmrr_bio15 <- MMRR(
  genMat,
  xb15,
  nperm = 9999
)


# IBR: ecological niche model suitability (ENM).

mmrr_enm <- MMRR(
  genMat,
  xenm,
  nperm = 9999
)


# IBR: rivers.

mmrr_river <- MMRR(
  genMat,
  xriv,
  nperm = 9999
)


# IBR: basin boundaries.

mmrr_basin <- MMRR(
  genMat,
  xbas,
  nperm = 9999
)


# Combined models.


# Basin + TRI.

mmrr_bas_tri <- MMRR(
  genMat,
  xbas_tri,
  nperm = 9999
)


# Basin + ENM.

mmrr_bas_enm <- MMRR(
  genMat,
  xbas_enm,
  nperm = 9999
)


# Basin + residual BIO18.

mmrr_bas_b18 <- MMRR(
  genMat,
  xbas_b18,
  nperm = 9999
)


# Geographic distance + residual BIO18.

mmrr_geo_b18 <- MMRR(
  genMat,
  xgeo_b18,
  nperm = 9999
)


# Basin + TRI + residual BIO18.

mmrr_bas_tri_b18 <- MMRR(
  genMat,
  xbas_tri_b18,
  nperm = 9999
)


# Geographic distance + TRI + residual BIO18.

mmrr_geo_b18_tri <- MMRR(
  genMat,
  xgeo_b18_tri,
  nperm = 9999
)


# ================================================================
# 8. MAXIMUM-LIKELIHOOD POPULATION EFFECTS MODELS (MLPE)
# ================================================================

# Individual predictors.


# Geographic distance.

mod_geo <- MLPE.lmm(
  geoMat,
  genMat,
  REML = FALSE
)


# Topographic ruggedness (TRI).

mod_tri <- MLPE.lmm(
  triMat,
  genMat,
  REML = FALSE
)


# Precipitation of the warmest quarter (BIO18).

mod_b18 <- MLPE.lmm(
  b18Mat,
  genMat,
  REML = FALSE
)


# Precipitation seasonality (BIO15).

mod_b15 <- MLPE.lmm(
  b15Mat,
  genMat,
  REML = FALSE
)


# Ecological niche model suitability (ENM).

mod_enm <- MLPE.lmm(
  enmMat,
  genMat,
  REML = FALSE
)


# Rivers.

mod_riv <- MLPE.lmm(
  rivMat,
  genMat,
  REML = FALSE
)


# Basin boundaries.

mod_bas <- MLPE.lmm(
  basMat,
  genMat,
  REML = FALSE
)


# ================================================================
# 9. MLPE MODELS WITH COMBINED RESISTANCE MATRICES
# ================================================================

# Basin + TRI.

comb_bas_tri <- basMat + triMat

mod_bas_tri <- MLPE.lmm(
  comb_bas_tri,
  genMat,
  REML = FALSE
)


# Basin + ENM.

comb_bas_enm <- basMat + enmMat

mod_bas_enm <- MLPE.lmm(
  comb_bas_enm,
  genMat,
  REML = FALSE
)


# Basin + residual BIO18.

comb_bas_b18 <- basMat + bio18_resid_mat

mod_bas_b18 <- MLPE.lmm(
  comb_bas_b18,
  genMat,
  REML = FALSE
)


# Geographic distance + residual BIO18.

comb_geo_b18 <- geoMat + bio18_geo_resid_mat

mod_geo_b18 <- MLPE.lmm(
  comb_geo_b18,
  genMat,
  REML = FALSE
)


# Basin + TRI + residual BIO18.

comb_bas_tri_b18 <-
  basMat +
  triMat +
  bio18_resid_mat

mod_bas_tri_b18 <- MLPE.lmm(
  comb_bas_tri_b18,
  genMat,
  REML = FALSE
)


# Geographic distance + TRI + residual BIO18.

comb_geo_tri_b18 <-
  geoMat +
  triMat +
  bio18_geo_resid_mat

mod_geo_tri_b18 <- MLPE.lmm(
  comb_geo_tri_b18,
  genMat,
  REML = FALSE
)


# ================================================================
# 10. SAVE ANALYSIS RESULTS
# ================================================================

# Collect MMRR results.

mmrr_results <- list(
  IBD = mmrr_geo,
  IBR_TRI = mmrr_tri,
  IBR_BIO18 = mmrr_bio18,
  IBR_BIO15 = mmrr_bio15,
  IBR_ENM = mmrr_enm,
  IBR_Rivers = mmrr_river,
  IBR_Basins = mmrr_basin,
  Basins_TRI = mmrr_bas_tri,
  Basins_ENM = mmrr_bas_enm,
  Basins_residual_BIO18 = mmrr_bas_b18,
  IBD_residual_BIO18 = mmrr_geo_b18,
  Basins_TRI_residual_BIO18 = mmrr_bas_tri_b18,
  IBD_TRI_residual_BIO18 = mmrr_geo_b18_tri
)


# Collect MLPE results.

mlpe_results <- list(
  IBD = mod_geo,
  IBR_TRI = mod_tri,
  IBR_BIO18 = mod_b18,
  IBR_BIO15 = mod_b15,
  IBR_ENM = mod_enm,
  IBR_Rivers = mod_riv,
  IBR_Basins = mod_bas,
  Basins_TRI = mod_bas_tri,
  Basins_ENM = mod_bas_enm,
  Basins_residual_BIO18 = mod_bas_b18,
  IBD_residual_BIO18 = mod_geo_b18,
  Basins_TRI_residual_BIO18 = mod_bas_tri_b18,
  IBD_TRI_residual_BIO18 = mod_geo_tri_b18
)


# Save all model objects and residualized matrices.

saveRDS(
  list(
    MMRR = mmrr_results,
    MLPE = mlpe_results,
    BIO18_residualized_by_basins = bio18_resid_mat,
    BIO18_residualized_by_geography = bio18_geo_resid_mat
    # correlation = cor_matrix
  ),
  file = file.path(
    output_dir,
    "landscape_genetics_results.rds"
  )
)


# Save R session information for reproducibility.

writeLines(
  capture.output(sessionInfo()),
  con = file.path(output_dir, "sessionInfo.txt")
)


# ================================================================
# END OF SCRIPT
# ================================================================