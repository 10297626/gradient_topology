#### GRADIENT TOPOLOGY PROTOCOL ################################################

#### GitHub repo: gradient_topology

#### Protocol for the assessment of gradient topology in interaction networks

#### This script is part of the supplement of the monograph: Bilbao et al.,
#### in prep.

#### Ecological Synthesis Lab (SintECO): https://marcomellolab.wordpress.com

#### See README: https://github.com/10297626/gradient_topology


# General instructions #########################################################


# Setting the stage ############################################################

#Delete all previous objects
rm(list= ls())

#Load or install the required packages
packages <- c("bipartite", "gdata", "ggplot2",
              "grid", "gridExtra", "here",
              "igraph", "MASS", "questionr", "Rmisc",
              "tidyverse", "vegan","progress","ineq")

for (pkg in packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}


#Load UDFs
source(here::here("Code", "safe_scale.R"))
source(here::here("Code", "safe_svd.R"))

#Check if all subfolders exist and create them if not
for (folder in c("Data", "Figures", "Results")) {
  if (!dir.exists(folder)) {
    dir.create(folder)
    cat(sprintf("Folder '%s' created in the working directory!\n", folder))
  } else {
    cat(sprintf("Folder '%s' already exists.\n", folder))
  }
}

save.image(here::here("Results/01setting_the_stage.RData"))
#load(here::here("Results/01setting_the_stage.RData"))



# The network ##################################################################


# Import the example network from Fonseca & Ganade. (1996, British Ecological 
# Society: https://doi.org/10.2307/5880) as a matrix. The network represents
# ant-myrmecophyte associations in a Central Amazon tropical rainforest,
# organized  according to partner similarity.

# The original matrix was altered so that the species name and genus were in the
# same cell. This way the first row has the ants species and the first column 
# the plant species

#Expected gradient
data <- as.matrix(read.csv2(here::here("Data", "fonseca&ganade.csv"), row.names = 1 ))

#Expected nested
#data <- as.matrix(read.csv2(here::here("Data", "vizentin-bugoni_et_al_2016_complementary.csv"), row.names = 1 ))


#Inspect the matrix object
class(data)
dim(data)
min(data)
max(data)
data


#Convert the network from matrix into igraph format
data2 <- graph_from_biadjacency_matrix(data, directed = F, weighted = TRUE) 

#Inspect the igraph object
class(data2)
data2
vertex_attr(data2)
edge_attr(data2)



## Plot the matrix ####


#Sort and plot the matrix in a way that facilitates visualizing the compound
#topology, if the network is really structured in that way.

png(filename = "Figures/matrix.png", res= 300, height= 3000, width= 7000)
par(mfrow=c(1,1),mar=c(1,1,1,5))

visweb(data,
       type = "nested",
       labsize = 0.7)


par(mfrow=c(1,1))
dev.off()


## Plot the network ####


#Set the plotting layout of the graph
set.seed(123)
lay1 <- layout_nicely(data2)

#Set edge attributes
E(data2)$width = E(data2)$weight/5+1

# Set vertex shapes 
# Rows = Plants (circles), Columns = Ants (squares)
shape_map <- c("Plants" = "circle", "Ants" = "square")
V(data2)$shape <- ifelse(V(data2)$type, "circle", "square")


#Calculate modularity (DIRTLPAwb+) and save the output
set.seed(123)
Mod <- computeModules(data, method = "Beckett")
modules <- module2constraints(Mod)
df <- data.frame(vertices = c(rownames(data), colnames(data)),
                 modules = modules)
mod_vec <- setNames(df$modules, df$vertices)
group_list <- split(df$vertices, df$modules)

#Set vertex colors by module
colors <- rainbow(length(group_list), s = 1, v = 0.8)
V(data2)$color <- colors[mod_vec[V(data2)$name]]
clouds <- colors

#Set edge colors by module
v1 <- mod_vec[as_ids(head_of(data2, E(data2)))]
v2 <- mod_vec[as_ids(tail_of(data2, E(data2)))]
E(data2)$color <- ifelse(v1 == v2,
                         adjustcolor(colors[v1], alpha.f = 0.3),
                         adjustcolor("grey", alpha.f = 0.3))


#Plot the network using a force-directed algorithm, which highlights modularity
#and centrality in the network, facilitating the visualization of different 
#archetypical topologies
png(filename = "Figures/network.png", res= 300, height= 3000, width= 4000)
par(mfrow=c(1,1),mar=c(1,1,1,5))

plot(data2,
     layout = lay1,
     vertex.size = 7.5,
     vertex.label = V(data2)$name,
     vertex.label.color = "white",
     vertex.label.cex = 0.4,
     vertex.frame.color = NA,
     edge.width = E(data2)$width,
     edge.color = E(data2)$color,
     edge.curved = 0.3,
     mark.groups = group_list,
     mark.col = adjustcolor(clouds, alpha.f = 0.2),
     mark.border = adjustcolor(clouds, alpha.f = 0.2))


legend(x = 1.0, y = 1.0, legend = names(shape_map),
       pch = c(19, 15), title = "Class",
       text.col = "gray20", title.col = "black",
       box.lwd = 0, cex = 2, col = "grey", bg = NA)

par(mfrow=c(1,1))
dev.off()

save.image(here::here("Results/02the_network.RData"))
#load(here::here("Results/02the_network.RData"))


# Null models ##################################################################


# Permutations are key in the following analyses. Here we set a low value just
# for allowing you to test our protocol. In real analyses, we use figures 
# between 1,000 and 10,000 permutations. Keep in mind that more permutations
# mean longer calculation time or even computer crash. Check your computer's
# processing power, operating memory (RAM), and storage capacity before setting
# the number of permutations to be used. Start small.

#Set the number of permutations to be used in all null model analyses.
permutations <- 100

#Set seed
set.seed(123)

#Generate randomized matrices
# Preallocate list to store null models
nulls <- vector("list", permutations)

# Start timer
start_time <- Sys.time()

#Progress Bar:
pb <- progress_bar$new(
  format ="Generating null model :number of :total [:bar] :percent ETA: :eta", total = permutations, width = 80
)

# Generate null models with progress updates
for (i in seq_len(permutations)) {
  iteration_start <- Sys.time()
  nulls[[i]] <- nullmodel(data, N = 1, method = "r2dtable")[[1]]
  
  # iteration_end <- Sys.time()
  # iteration_duration <- as.numeric(difftime(iteration_end, iteration_start, units = "secs"))
  # avg_duration <- as.numeric(difftime(iteration_end, start_time, units = "secs")) / i
  # remaining_time <- avg_duration * (permutations - i)
  
  pb$tick(token=list(number= i))
  
  
}


# Report total object size
model_size <- utils::object.size(nulls)
message(sprintf("Total object size: %s", format(model_size, units = "auto")))

# Report total execution time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to generate all null models: %.2f minutes.", total_time))

save.image(here::here("Results/03null_models.RData"))
#load(here::here("Results/03null_models.RData"))


##############################################################################

#Gradient Topology
#C - score
obs_cscores <- grouplevel(data, index = "C score")
obs_low <- obs_cscores[2]
obs_high <- obs_cscores[1]

## Null models ####

# Preallocate vectors for C-scores from null models
null_c_low <- numeric(length(nulls))
null_c_high <- numeric(length(nulls))


#Progress Bar:
pb <- progress_bar$new(
  format ="Processing null model :number of :total [:bar] :percent ETA: :eta ", total = permutations, width = 80
)

# Start timer
start_time <- Sys.time()

# Loop through null models with progress and time estimation
for (i in seq_along(nulls)) {
  iteration_start <- Sys.time()
  
  cs <- grouplevel(nulls[[i]], index = "C score")
  null_c_low[i] <- cs[2]
  null_c_high[i] <- cs[1]
  
  # iteration_end <- Sys.time()
  # iteration_duration <- as.numeric(difftime(iteration_end, iteration_start, units = "secs"))
  # avg_duration <- as.numeric(difftime(iteration_end, start_time, units = "secs")) / i
  # remaining_time <- avg_duration * (length(nulls) - i)
  # 
  pb$tick(token=list(number= i))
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

# Build distance from diagonal for each cell
nr <- nrow(data); nc <- ncol(data)



#Changing formula to calculate distance on a rectangular matrix
# Square matrix dist_diag <- abs(i_idx - j_idx)
#for rectangular matrices its best to use a different formula
#example
D1 <- abs(row(data) - col(data)) #Old formula
D2 <-  abs((row(data) - 1) / (nr - 1) - (col(data) - 1) / (nc - 1)) # New one

#plotting the distances of both methods as a heatmap, not included in the rmd
#its mostly to visualise the difference between each method
png(filename = "Figures/diag_dist.png", res= 300, height= 3000, width= 6500)
par(mfrow=c(1,2),mar=c(1,1,1,5))

image(t(D1)[, nr:1],main = "Old")  

image(t(D2)[, nr:1],main = "New")  

par(mfrow=c(1,1))
dev.off()



# Order rows and columns by the first singular vector (SVD), aligning the
# strongest gradient along the diagonal.

sv <- svd(scale(data, center = TRUE, scale = TRUE))
row_order <- order(sv$u[, 1])
col_order <- order(sv$v[, 1])
Xo <- data[row_order, col_order]

ca <- cca(data)
Xo <- data[order(scores(ca, display = "sites", choices = 1), 
                 decreasing = TRUE), order(scores(ca, display = "species", 
                                                  choices = 1), decreasing = TRUE)]

w <- as.vector(Xo)
i_idx <- rep(seq_len(nr), times = nc)
j_idx <- rep(seq_len(nc), each = nr)
dist_diag <-  abs((i_idx - 1) / (nr - 1) - (j_idx - 1) / (nc - 1))

ord <- order(dist_diag)
total_w <- sum(w)
cum_w <- cumsum(w[ord])/total_w
dist_95 <- approx(cum_w, dist_diag[ord], xout=0.95)$y


png(filename = "Figures/lorenzFonseca.png", res= 300, height= 3000, width= 6500)
par(mfrow=c(1,1))
plot( dist_diag[ord],cum_w, type="o",axes = FALSE)
axis(1, at = seq(0,1,by= 0.05))   
axis(2, at = seq(0,1,by= 0.05)) 
abline(0.95, 0, col = "red", lwd = 2)
text(x = 0.7,
     y = 0.9,
     labels = paste(
       "Distance when cum_w is at 95% =", round(dist_95, 4)
     ), 
     col = "red",
     cex = 0.9
)
par(mfrow=c(1,1))
dev.off()

#Removing where there is no interaction to remove noise
#As most interaction matrices are sparse
#present <- w != 0



model <- lm(w ~ dist_diag)


# Observed statistics: linear slope and Spearman correlation
GradDiag_slope_obs <- coef(model)[2]
GradDiag_cor_obs   <- suppressWarnings(cor(w, dist_diag, method = "spearman"))



# ---- PLOT ----
# Plot the Liner model to see the linear correlation model.

png(filename = "Figures/diagonal_decay_plotF.png", res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))

plot(dist_diag, w,
     main = paste("Diagonal Gradient Analysis"),
     xlab = "Distance from Diagonal",
     ylab = "Matrix Value (w)",
     pch = 19,
     col = "black",
     cex = 0.5
     )

# Add regression line
abline(model, col = "red", lwd = 2)

# Add statistics on the plot
text(x = max(dist_diag) * 0.7,
     y = max(w) * 0.9,
     labels = paste(
       "Slope =", round(GradDiag_slope_obs, 4),
       "\nSpearman =", round(GradDiag_cor_obs, 4)
     ),
     col = "darkred",
     cex = 0.9
     )

par(mfrow=c(1,1))

invisible(capture.output(dev.off()))

## Null models ####

# Preallocate vectors
null_slope <- numeric(length(nulls))
null_cor   <- numeric(length(nulls))

# Loop through null matrices by permuting within rows
for (b in seq_along(nulls)) {
  Xn <- t(apply(Xo, 1, sample))
  wn <- as.vector(Xn)
  presentn <- wn != 0
  null_slope[b] <- coef(lm(wn[presentn] ~ dist_diag[presentn]))[2]
  null_cor[b]   <- suppressWarnings(cor(wn[presentn], dist_diag[presentn], method = "spearman"))
}

## Distribution plots ####

png(filename = "Figures/diagonal_decay.png", res=300, height=3000, width=5000)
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


### First Approach: All data


# Another way to capture gradient vs nested structure is through
# "compressibility": if the network is nested, a single principal axis
# (PC1) explains most variation, so the eigenvalue/scree plot drops fast.
# In a gradient, species contribute more independently, so the drop is slow.
Xs <- scale(data, center = TRUE, scale = TRUE)
s  <- svd(Xs, nu = 0, nv = 0)$d
k  <- seq_along(s)

#The singular values of the Principal components often decrease exponentially, so by taking the natural logarithm of these values we get a linear relation
pc <- log(s) ~k
model <- lm(pc)

# Observed slope of log(scree values) vs index
Scree_slope_obs <- coef(model)[2]


### Plotting the Principal Components and the Linear Regression Model

png(filename = "Figures/scree_slope_plot1.png", res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

plot(pc, 
     main = paste("Scree Slope Linear Model"),
     xlab = "Principal Component",
     ylab = "Log of Singular Values",
     pch = 19,
     col = "black",
     cex = 0.5
     )

abline(model, col = "red", lwd = 2)


plot(s~k,  
     main = paste("Scree Slope"),
     xlab = "Principal Component",
     ylab = "Singular Values",
     pch = 19,
     col = "black",
     cex = 0.5
     )

par(mfrow = c(1,1))

invisible(capture.output(dev.off()))


### Null models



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

png(filename = "Figures/scree_slope.png", res=300, height=3000, width=4000)
par(mfrow = c(1,1), mar = c(5, 5, 4, 2))

hist(null_scree_slope,
     main = "Scree slope (compressibility) All data",
     xlab = "Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     xlim = c(-2,2)) #error need finite xlim values
abline(v = Scree_slope_obs, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(Scree_slope_obs, 3)),
       col = "red", lwd = 2)

par(mfrow = c(1,1))

invisible(capture.output(dev.off()))

## P-values ####

Scree_slope_p_lower <- mean(null_scree_slope <= Scree_slope_obs)
Scree_slope_p_upper <- mean(null_scree_slope >= Scree_slope_obs)

cat("Scree slope:\n")
cat("  Observed slope =", Scree_slope_obs, "\n")
cat("  P(lower) =", Scree_slope_p_lower, "  P(upper) =", Scree_slope_p_upper, "\n")

## Partial image ####

save.image(here::here("Results/06gradient_scree.RData"))
#load(here::here("Results/06gradient_scree.RData"))

### Second Approach: Cut the Tail

#For this approach we removed all principal components with singular values bellow 1,
#following Kaiser-Guttman Rule (Kaiser criterion).


Xs <- scale(data, center = TRUE, scale = TRUE)
s  <- svd(Xs, nu = 0, nv = 0)$d

s <- s[s>=1]

k  <- seq_along(s)

#The singular values of the Principal components often decrease exponentially, so by taking the natural logarithm of these values we get a linear relation
pc <- log(s) ~k
model <- lm(pc)

# Observed slope of log(scree values) vs index
Scree_slope_obs <- coef(model)[2]


### Plotting the Principal Components and the Linear Regression Model


png(filename = "Figures/scree_slope_plot2.png", res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

plot(pc, 
     main = paste("Scree Slope Linear Model (Kaiser criterion)"),
     xlab = "Principal Component",
     ylab = "Log of Singular Values",
     pch = 19,
     col = "black",
     cex = 0.5
     )

abline(model, col = "red", lwd = 2)


plot(s~k,  
     main = paste("Scree Slope (Kaiser criterion)"),
     xlab = "Principal Component",
     ylab = "Singular Values",
     pch = 19,
     col = "black",
     cex = 0.5
     )

par(mfrow = c(1,1))

invisible(capture.output(dev.off()))


### Null models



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
    sn <-sn[sn>=1]
    k<- seq_along(sn)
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

png(filename = "Figures/scree_slope2.png", res=300, height=3000, width=4000)
par(mfrow = c(1,1), mar = c(5, 5, 4, 2))

hist(null_scree_slope,
     main = "Scree slope (compressibility) Kaiser criterion",
     xlab = "Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     xlim = range(c(null_scree_slope, Scree_slope_obs)))
abline(v = Scree_slope_obs, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(Scree_slope_obs, 3)),
       col = "red", lwd = 2)

par(mfrow = c(1,1))

invisible(capture.output(dev.off()))


save.image(here::here("Results/07gradient_scree2.RData"))
#load(here::here("Results/07gradient_scree2.RData"))


