#Primeiro passo do protocolo
#Criar código para analise de uma dada matriz



#Passo 0: Organizando o espaço

#Delete all previous objects
rm(list= ls())

#Load or install the required packages
packages <- c("bipartite", "gdata", "ggplot2",
              "grid", "gridExtra", "here",
              "igraph", "MASS", "questionr", "Rmisc",
              "tidyverse", "vegan")

for (pkg in packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}


#Load UDFs
lapply(c("MyDiamond.R", "RestNullModel.R", "PosteriorProb.R", "Scaling.R"), 
       function(x) source(here::here("Code", x)))

#Check if all subfolders exist and create them if not
for (folder in c("Data", "Figures", "Results")) {
  if (!dir.exists(folder)) {
    dir.create(folder)
    cat(sprintf("Folder '%s' created in the working directory!\n", folder))
  } else {
    cat(sprintf("Folder '%s' already exists.\n", folder))
  }
}

data <- as.matrix(read.csv2(here::here("Data", "fonseca&ganade.csv"), row.names = 1 ))
data

#Inspect the matrix
class(data)
dim(data)
min(data)
max(data)
data



png(filename = "Figures/matrix.png", res= 300, height= 3000, width= 3500)
par(mfrow=c(1,1),mar=c(1,1,1,5))

visweb(data,
       type = "diagonal",
       labsize = 0.7)

par(mfrow=c(1,1))
dev.off()

#C - score
obs_cscores <- grouplevel(data, index = "C score")
obs_low <- obs_cscores[2]
obs_high <- obs_cscores[1]


# Null models ##################################################################


# Permutations are key in the following analyses. Here we set a low value just
# for allowing you to test our protocol. In real analyses, we use figures 
# between 1,000 and 10,000 permutations. Keep in mind that more permutations
# mean longer calculation time or even computer crash. Check your computer's
# processing power, operating memory (RAM), and storage capacity before setting
# the number of permutations to be used. Start small.

#Set the number of permutations to be used in all null model analyses.
permutations <- 1000

#Set seed
set.seed(123)

#Generate randomized matrices
# Preallocate list to store null models
nulls <- vector("list", permutations)

# Start timer
start_time <- Sys.time()

# Generate null models with progress updates
for (i in seq_len(permutations)) {
  iteration_start <- Sys.time()
  
  message(sprintf("Generating null model %d of %d...", i, permutations))
  
  nulls[[i]] <- nullmodel(data, N = 1, method = "r2dtable")[[1]]
  
  iteration_end <- Sys.time()
  iteration_duration <- as.numeric(difftime(iteration_end, iteration_start, units = "secs"))
  avg_duration <- as.numeric(difftime(iteration_end, start_time, units = "secs")) / i
  remaining_time <- avg_duration * (permutations - i)
  
  message(sprintf("Iteration %d took %.2f seconds. Estimated remaining time: %.2f minutes.",
                  i, iteration_duration, remaining_time / 60))
}

# Report total object size
model_size <- utils::object.size(nulls)
message(sprintf("Total object size: %s", format(model_size, units = "auto")))

# Report total execution time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to generate all null models: %.2f minutes.", total_time))

save.image(here::here("Results/03null_models.RData"))
#load(here::here("Results/03null_models.RData"))


## Null models ####

# Preallocate vectors for C-scores from null models
null_c_low <- numeric(length(nulls))
null_c_high <- numeric(length(nulls))

# Start timer
start_time <- Sys.time()

# Loop through null models with progress and time estimation
for (i in seq_along(nulls)) {
  iteration_start <- Sys.time()
  
  message(sprintf("Processing null model %d of %d...", i, length(nulls)))
  
  cs <- grouplevel(nulls[[i]], index = "C score")
  null_c_low[i] <- cs[2]
  null_c_high[i] <- cs[1]
  
  iteration_end <- Sys.time()
  iteration_duration <- as.numeric(difftime(iteration_end, iteration_start, units = "secs"))
  avg_duration <- as.numeric(difftime(iteration_end, start_time, units = "secs")) / i
  remaining_time <- avg_duration * (length(nulls) - i)
  
  message(sprintf("Iteration %d took %.2f seconds. Estimated remaining time: %.2f minutes.",
                  i, iteration_duration, remaining_time / 60))
}

# Report total time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to extract all C-scores: %.2f minutes.", total_time))


## Distribution plots ####

#Plot the observed value against the distribution of randomized values
png(filename = "Figures/cscore.png", res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(null_c_low,
     main = "C-score: Lower Trophic Level (Rows)",
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     xlim = range(c(null_c_low, obs_low)))
abline(v = obs_low, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_low, 3)), col = "red", lwd = 2)

hist(null_c_high,
     main = "C-score: Higher Trophic Level (Columns)",
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     xlim = range(c(null_c_high, obs_high)))
abline(v = obs_high, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_high, 3)), col = "red", lwd = 2)

par(mfrow=c(1,1))
dev.off()


## P-values ####

#Estimate p-values for each tail separately
#Lower trophic level
Grad_p_low_upper <- mean(null_c_low >= obs_low)  # Upper tail
Grad_p_low_lower <- mean(null_c_low <= obs_low)  # Lower tail
Grad_mean_low <- mean(null_c_low)  # Mean of randomized values (lower trophic level)

#Higher trophic level
Grad_p_high_upper <- mean(null_c_high >= obs_high)  # Upper tail
Grad_p_high_lower <- mean(null_c_high <= obs_high)  # Lower tail
Grad_mean_high <- mean(null_c_high)  # Mean of randomized values (higher trophic level)

#Print results
cat("Lower trophic level:\n")
cat("  Observed c-score:", obs_low, "\n")
cat("  Mean null c-scores:", Grad_mean_low, "\n")
cat("  Upper tail p-value:", Grad_p_low_upper, "\n")
cat("  Lower tail p-value:", Grad_p_low_lower, "\n\n")

cat("Higher trophic level:\n")
cat("  Observed c-score:", obs_high, "\n")
cat("  Mean null c-scores:", Grad_mean_high, "\n")
cat("  Upper tail p-value:", Grad_p_high_upper, "\n")
cat("  Lower tail p-value:", Grad_p_high_lower, "\n")


## Partial image ####

save.image(here::here("Results/04gradient_topology.RData"))
#load(here::here("Results/04gradient_topology.RData"))


# Gradient topology (weighted: Diagonal Decay) #############################

## Observed network ####

# The idea here is to test whether interaction weights concentrate near the
# diagonal of the interaction matrix (after ordering), and decay as we move
# away from it. This captures the essence of a gradient topology, in which
# species are ordered along a single axis and interactions weaken with distance.

# Order rows and columns by the first singular vector (SVD), aligning the
# strongest gradient along the diagonal.
sv <- svd(scale(data, center = TRUE, scale = TRUE))
row_order <- order(sv$u[, 1])
col_order <- order(sv$v[, 1])
Xo <- data[row_order, col_order]


# Build distance from diagonal for each cell
nr <- nrow(Xo); nc <- ncol(Xo)
i_idx <- rep(seq_len(nr), times = nc)
j_idx <- rep(seq_len(nc), each = nr)
dist_diag <- abs(i_idx - j_idx)
w <- as.vector(Xo)

# Observed statistics: linear slope and Spearman correlation
GradDiag_slope_obs <- coef(lm(w ~ dist_diag))[2]
GradDiag_cor_obs   <- suppressWarnings(cor(w, dist_diag, method = "spearman"))


model <- lm(w ~ dist_diag)
GradDiag_slope_obs <- coef(model)[2]
GradDiag_cor_obs <- suppressWarnings(cor(w, dist_diag, method = "spearman"))

# ---- PLOT ----

# Basic plot with regression line
plot(dist_diag, w,
     main = paste("Diagonal Gradient Analysis"),
     xlab = "Distance from Diagonal",
     ylab = "Matrix Value (w)",
     pch = 19,
     col = rgb(0.2, 0.4, 0.8, 0.3),
     cex = 0.5)

# Add regression line
abline(model, col = "red", lwd = 2)

# Add statistics on the plot
text(x = max(dist_diag) * 0.7,
     y = max(w) * 0.9,
     labels = paste(
       "Slope =", round(GradDiag_slope_obs, 4),
       "\nR² =", round(summary(model)$r.squared, 4),
       "\nSpearman =", round(GradDiag_cor_obs, 4)
     ),
     col = "darkred",
     cex = 0.9)



## Null models ####

# Preallocate vectors
null_slope <- numeric(length(nulls))
null_cor   <- numeric(length(nulls))

# Loop through null matrices by permuting within rows
for (b in seq_along(nulls)) {
  Xn <- t(apply(Xo, 1, sample))
  wn <- as.vector(Xn)
  null_slope[b] <- coef(lm(wn ~ dist_diag))[2]
  null_cor[b]   <- suppressWarnings(cor(wn, dist_diag, method = "spearman"))
}

## Distribution plots ####

png(filename = "Figures/gradient_diagonal_decay.png", res=300, height=3000, width=5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(null_slope,
     main = "Diagonal Decay: slope",
     xlab = "Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     xlim = range(c(null_slope, GradDiag_slope_obs)))
abline(v = GradDiag_slope_obs, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(GradDiag_slope_obs, 3)),
       col = "red", lwd = 2)

hist(null_cor,
     main = "Diagonal Decay: Spearman correlation",
     xlab = "Correlation",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     xlim = range(c(null_cor, GradDiag_cor_obs)))
abline(v = GradDiag_cor_obs, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(GradDiag_cor_obs, 3)),
       col = "red", lwd = 2)

par(mfrow = c(1,1))
dev.off()

## P-values ####

GradDiag_slope_p_lower <- mean(null_slope <= GradDiag_slope_obs)
GradDiag_slope_p_upper <- mean(null_slope >= GradDiag_slope_obs)
GradDiag_cor_p_lower   <- mean(null_cor   <= GradDiag_cor_obs)
GradDiag_cor_p_upper   <- mean(null_cor   >= GradDiag_cor_obs)

cat("Diagonal Decay:\n")
cat("  Observed slope =", GradDiag_slope_obs, "\n")
cat("  P(lower) =", GradDiag_slope_p_lower, "  P(upper) =", GradDiag_slope_p_upper, "\n")
cat("  Observed correlation =", GradDiag_cor_obs, "\n")
cat("  P(lower) =", GradDiag_cor_p_lower, "  P(upper) =", GradDiag_cor_p_upper, "\n")

## Partial image ####

save.image(here::here("Results/05gradient_diagonal_decay.RData"))
#load(here::here("Results/05gradient_diagonal_decay.RData"))


# Gradient topology (weighted: Scree slope) ####################################

## Observed network ####

# Another way to capture gradient vs nested structure is through
# "compressibility": if the network is nested, a single principal axis
# (PC1) explains most variation, so the eigenvalue/scree plot drops fast.
# In a gradient, species contribute more independently, so the drop is slow.

Xs <- scale(data, center = TRUE, scale = TRUE)
s  <- svd(Xs, nu = 0, nv = 0)$d
k  <- seq_along(s)

# Observed slope of log(scree values) vs index
Scree_slope_obs <- coef(lm(log(s) ~ k))[2]


s <- head(s,-1)
k  <- seq_along(s)

plot(log(s) ~k)
model <- lm(log(s) ~k)
abline(model, col = "red", lwd = 2)

## Null models ####

null_scree_slope <- rep(NA_real_, length(nulls))
fail_count <- 0
for (b in seq_along(nulls)) {
  # if you are using precomputed nulls: Xn <- nulls[[b]]
  # Here you used simple row-shuffle null in your script:
  Xn <- t(apply(data, 1, sample))
  sv_null <- safe_svd(safe_scale(Xn, center = TRUE, scale = TRUE), nu = 0, nv = 0)
  if (is.null(sv_null)) {
    sv_null <- safe_svd(safe_scale(Xn, center = TRUE, scale = FALSE), nu = 0, nv = 0)
  }
  if (is.null(sv_null)) {
    null_scree_slope[b] <- NA_real_
    fail_count <- fail_count + 1
  } else {
    sn <- sv_null$d
    if (all(is.finite(sn)) && all(sn > 0)) {
      null_scree_slope[b] <- coef(lm(log(sn) ~ k))[2]
    } else {
      null_scree_slope[b] <- NA_real_
      fail_count <- fail_count + 1
    }
  }
}
message(sprintf("%d null scree iterations failed SVD and were set to NA.", fail_count))
# When computing p-values later, use na.rm = TRUE or explicitly handle NAs.

## Distribution plots ####

png(filename = "Figures/gradient_scree.png", res=300, height=3000, width=4000)
par(mfrow = c(1,1), mar = c(5, 5, 4, 2))

hist(null_scree_slope,
     main = "Scree slope (compressibility)",
     xlab = "Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     xlim = c(-2,2))
abline(v = Scree_slope_obs, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(Scree_slope_obs, 3)),
       col = "red", lwd = 2)

par(mfrow = c(1,1))
dev.off()

## P-values ####

Scree_slope_p_lower <- mean(null_scree_slope <= Scree_slope_obs)
Scree_slope_p_upper <- mean(null_scree_slope >= Scree_slope_obs)

cat("Scree slope:\n")
cat("  Observed slope =", Scree_slope_obs, "\n")
cat("  P(lower) =", Scree_slope_p_lower, "  P(upper) =", Scree_slope_p_upper, "\n")

## Partial image ####

save.image(here::here("Results/06gradient_scree.RData"))
#load(here::here("Results/06gradient_scree.RData"))

