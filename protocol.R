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
#Need to check if were actually using all these packages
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
#data <- as.matrix(read.csv2(here::here("Data", "fonseca.csv"), row.names = 1 ))




#Expected nested
data <- as.matrix(read.csv2(here::here("Data", "bezerra.csv"), row.names = 1 ))

#Modular
#data <- as.matrix(read.csv2(here::here("Data", "queiroz.csv"), row.names = 1 ))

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


#Sort and plot the matrix in a way that facilitates visualizing the gradient
#topology, if the network is really structured in that way.

png(filename = "Figures/matrix.png", res= 300, height= 3000, width= 7000)
par(mfrow=c(1,2),oma = c(0, 0, 3, 0))

visweb(data,
       type = "none",
       labsize = 0.7
       )
mtext("Original matrix", side = 3, outer = TRUE, at = 0.25,
      line = -1.5, cex = 1.5, font = 2)

visweb(data,
       type = "diagonal",
       labsize = 0.7)
mtext("Ordered matrix", side = 3, outer = TRUE, at = 0.75,
                           line = -1.5, cex = 1.5, font = 2)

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
#Important to change this labels when looking at different data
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
permutations <- 10000

#Set seed
null_seed <- 123

# Start timer
start_time <- Sys.time()


#vaznull
f <- function (x, n, ...) 
{
  x <- as.matrix(bipartite::empty(x))
  vaznull.fast <- function(x) {
    rs.p <- rowSums(x)/sum(x)
    cs.p <- colSums(x)/sum(x)
    P <- P1 <- tcrossprod(rs.p, cs.p)
    finalmat <- matrix(0, nrow(x), ncol(x))
    n.int.finalmat <- 0
    while (n.int.finalmat < sum(dim(x))) {
      sel <- sample(1:length(x), 1, prob = P, replace = TRUE)
      finalmat[sel] <- 1
      P[outer(1 * (rowSums(finalmat) > 0), 1 * (colSums(finalmat) > 
                                                  0)) == 1] <- 0
      n.int.finalmat <- sum(rowSums(finalmat) > 0) + sum(colSums(finalmat) > 
                                                           0)
    }
    conn.remain <- sum(x > 0) - sum(finalmat > 0)
    if (conn.remain > 0) {
      if (length(which(finalmat == 0)) == 1) {
        add <- which(finalmat == 0)
      }
      else {
        add <- sample(which(finalmat == 0), conn.remain, 
                      prob = P1[finalmat == 0])
      }
      finalmat[add] <- 1
    }
    int.remain <- sum(x) - sum(finalmat)
    if (int.remain > 0) {
      add <- sample(which(finalmat > 0), int.remain, prob = P1[which(finalmat > 
                                                                       0)], replace = TRUE)
      finalmat[as.numeric(names(table(add)))] <- finalmat[as.numeric(names(table(add)))] + 
        table(add)
    }
    finalmat
  }
  replicate(n, vaznull.fast(x))
}

cs <- commsim("vazn", fun=f, binary=FALSE,
               isSeq=FALSE, mode="integer")



#r2dtable null models
model_r2d <- vegan::nullmodel(data,cs)
nulls_r2d <- simulate(model_r2d,nsim=permutations, seed=null_seed)

#Quasiswap_count or swap.web
model_quasi <- vegan::nullmodel(data,"quasiswap_count")
nulls_quasi <-simulate(model_quasi,nsim=permutations, seed=null_seed)


# Report total object size
model_size_r2d <- utils::object.size(nulls_r2d)
model_size_quasi <- utils::object.size(nulls_quasi)
message(sprintf("Total object size r2d: %s \nTotal object size quasi: %s", format(model_size_r2d, units = "auto")
                              , format(model_size_quasi, units = "auto", )))

# Report total execution time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to generate all %d null models: %.2f minutes.", permutations,total_time))

save.image(here::here("Results/03null_models.RData"))
#load(here::here("Results/03null_models.RData"))
##############################################################################

#Gradient Topology
#C - score

#We want to compare normalized and not normalized C-scores

#First normalized C score for comparison between matrixes
obs_cscores_norm <-grouplevel(data, index = "C score")
obs_low_norm<- obs_cscores_norm[2]
obs_high_norm <- obs_cscores_norm[1]

#Now not normalized C- score for comparison with null models

obs_cscores <- grouplevel(data, index = "C score",normalise= FALSE)
obs_low<- obs_cscores[2]
obs_high <- obs_cscores[1]

## Null models ####

# Preallocate vectors for C-scores from null models
null_c_low <- list(
  r2d  = numeric(permutations),
  quasi= numeric(permutations))
null_c_high <- list(
  r2d  = numeric(permutations),
  quasi= numeric(permutations))
ses_cscore_low  <- list (
  r2d = 0,
  quasi = 0
  )
ses_cscore_high  <- list (
  r2d = 0,
  quasi = 0
)


#Progress Bar:
pb <- progress_bar$new(
  format ="Processing r2d null model :number of :total [:bar] :percent ETA: :eta ", total = permutations, width = 80
)
# Start timer
start_time <- Sys.time()
# Loop through null models with progress and time estimation
for (i in seq_len(permutations)) {
  iteration_start <- Sys.time()
  
  cs <- grouplevel(nulls_r2d[,,i], index = "C score",normalise= FALSE)
  null_c_low$r2d[i] <- cs[2]
  null_c_high$r2d[i] <- cs[1]
  pb$tick(token=list(number= i))
}

ses_cscore_low$r2d <-(obs_low - mean(null_c_low$r2d))/ sd(null_c_low$r2d)
ses_cscore_high$r2d <- (obs_high - mean(null_c_high$r2d))/ sd(null_c_high$r2d)

pb <- progress_bar$new(
  format ="Processing quasi null model :number of :total [:bar] :percent ETA: :eta ", total = permutations, width = 80
)
# Loop through null models with progress and time estimation
for (i in  seq_len(permutations)) {
  iteration_start <- Sys.time()
  
  cs <- grouplevel(nulls_quasi[,,i], index = "C score",normalise= FALSE)
  null_c_low$quasi[i] <- cs[2]
  null_c_high$quasi[i] <- cs[1]
  pb$tick(token=list(number= i))
}

ses_cscore_low$quasi <-(obs_low - mean(null_c_low$quasi))/ sd(null_c_low$quasi)
ses_cscore_high$quasi <- (obs_high - mean(null_c_high$quasi))/ sd(null_c_high$quasi)

# Report total time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to extract all C-scores: %.2f minutes.", total_time))


## Distribution plots ####




#Plot the observed value against the distribution of randomized values
png(filename = "Figures/cscore_low.png", res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(null_c_low$r2d,
     main = "C-score: Lower Trophic Level (Rows) R2d",
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     xlim = range(c(null_c_low$r2d, obs_low)))
abline(v = obs_low, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_low, 3),"\n SES: ",round(ses_cscore_low$r2d,3) ), col = "red", lwd = 2)

hist(null_c_low$quasi,
     main = "C-score: Lower Trophic Level (Rows) quasi",
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     xlim = range(c(null_c_low$quasi, obs_low)))
abline(v = obs_low, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_low, 3),"\n SES: ",round(ses_cscore_low$quasi,3) ), col = "red", lwd = 2)
par(mfrow=c(1,1))
dev.off()



png(filename = "Figures/cscore_high.png", res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(null_c_high$r2d,
     main = "C-score: Higher Trophic Level (Columns) R2d",
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     xlim = range(c(null_c_high$r2d, obs_high)))
abline(v = obs_high, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_high, 3),"\n SES: ",round(ses_cscore_high$r2d,3) ), col = "red", lwd = 2)

hist(null_c_high$quasi,
     main = "C-score: Higher Trophic Level (Columns) quasi",
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     xlim = range(c(null_c_high$quasi, obs_high)))
abline(v = obs_high, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_high, 3),"\n SES: ",round(ses_cscore_high$quasi,3) ), col = "red", lwd = 2)
par(mfrow=c(1,1))
dev.off()

## P-values ####
# 
# #Estimate p-values for each tail separately
# #Lower trophic level
# Grad_p_low_upper <- mean(null_c_low >= obs_low)  # Upper tail
# Grad_p_low_lower <- mean(null_c_low <= obs_low)  # Lower tail
# Grad_mean_low <- mean(null_c_low)  # Mean of randomized values (lower trophic level)
# 
# #Higher trophic level
# Grad_p_high_upper <- mean(null_c_high >= obs_high)  # Upper tail
# Grad_p_high_lower <- mean(null_c_high <= obs_high)  # Lower tail
# Grad_mean_high <- mean(null_c_high)  # Mean of randomized values (higher trophic level)
# 
# #Print results
# cat("Lower trophic level:\n")
# cat("  Observed c-score:", obs_low, "\n")
# cat("  Mean null c-scores:", Grad_mean_low, "\n")
# cat("  Upper tail p-value:", Grad_p_low_upper, "\n")
# cat("  Lower tail p-value:", Grad_p_low_lower, "\n\n")
# 
# cat("Higher trophic level:\n")
# cat("  Observed c-score:", obs_high, "\n")
# cat("  Mean null c-scores:", Grad_mean_high, "\n")
# cat("  Upper tail p-value:", Grad_p_high_upper, "\n")
# cat("  Lower tail p-value:", Grad_p_high_lower, "\n")




## Partial image ####

save.image(here::here("Results/04gradient_topology.RData"))
#load(here::here("Results/04gradient_topology.RData"))


# Gradient topology (weighted: Diagonal Decay) #############################

## Observed network ####

# The idea here is to test whether interaction weights concentrate near the
# diagonal of the interaction matrix (after ordering), and decay as we move
# away from it. This captures the essence of a gradient topology, in which
# species are ordered along a single axis and interactions weaken with distance.

areafun <- function(data){
  nr <- nrow(data); nc <- ncol(data)
  D <-  abs((row(data) - 1) / (nr - 1) - (col(data) - 1) / (nc - 1))
  ca <- cca(data)
  Xo <- data[order(scores(ca, display = "sites", choices = 1),
                   decreasing = TRUE), order(scores(ca, display = "species",
                                                    choices = 1), decreasing = TRUE)]
  w <- as.vector(Xo)
  dist_diag <- as.vector(D)
  ord <- order(dist_diag)
  cum_w <- cumsum(w[ord])/sum(w)
   dist_95 <-  suppressWarnings(approx(cum_w, dist_diag, xout=0.95)$y)
  area_obs <- 1 - sum(w* dist_diag) / sum(w)
  return(area_obs)
  
}

diagonal_r2d <- oecosimu(nulls_r2d,areafun)
diagonal_quasi <- oecosimu(nulls_quasi,areafun)


# Build distance from diagonal for each cell
nr <- nrow(data); nc <- ncol(data)



#Formula to calculate distance on a rectangular matrix
# This way both cells on (1,1) and (m,n) have 0 distance from diagonal
# And cells on  (1,n) and (m,n) have 1 of distance
D <-  abs((row(data) - 1) / (nr - 1) - (col(data) - 1) / (nc - 1)) # New one



# Order rows and columns by the constrained or canonical correspondence analysis (CCA),
# aligning the strongest gradient along the diagonal.


ca <- cca(data)
Xo <- data[order(scores(ca, display = "sites", choices = 1),
                 decreasing = TRUE), order(scores(ca, display = "species",
                                                  choices = 1), decreasing = TRUE)]

# The values of each cell after ordering as a list
w <- as.vector(Xo)
# The distance of each cell after ordering from the rectangular diagonal as a list
dist_diag <- as.vector(D)


#ordering in ascending to plot the cumulative values
ord <- order(dist_diag)
total_w <- sum(w)
cum_w <- cumsum(w[ord])/total_w
#Adding (0,0) to start
cum_w <- c(0,cum_w)
dist_ord <-c(0,dist_diag[ord])
dist_95 <- approx(cum_w, dist_ord, xout=0.95)$y

#Calculating the area beneath the curve, to estimate how much of a diagonal the matrix is
#after ordering
area_obs <- 0
for (i in 2:length(dist_ord)){
  base = dist_ord[i] - dist_ord[i-1]
  #rectangle
  area_obs <- area_obs + base* cum_w[i-1]
  #triangle
  area_obs <- area_obs + base * (cum_w[i] -cum_w[i-1]) /2
}
gini_obs <- (area_obs -0.5)/0.5

#plot the cumulative values over the distance from diagonal, with Areas

png(filename = "Figures/diagonal_coefficient.png", res= 300, height= 3500, width= 3500)
par(mfrow=c(1,1))
plot( dist_ord,cum_w, type="l", lwd=2,pch=20,axes = FALSE,
      col=rgb(0.2,0.1,0.5,0.9),
      xlim = c(0,1), ylim = c(0,1),
      xlab="Relative distance from rectangular diagonal",
      ylab="Cumulative values of interactions"
      )
#This way the axis have more values
axis(1, at = c(dist_95, seq(0,1,by= 0.05)),
     labels = c(sprintf("%.2f", dist_95),           
                sprintf("%.2f", seq(0, 1, by = 0.05)))
     )   
axis(2, at =seq(0,1,by= 0.05)) 

#Distance required for 0.95%
abline(h=0.95, col = "black", lwd = 1,lty="dashed")
abline(v=dist_95, col = "black", lwd = 1,lty="dashed")
#Diagonal Line and border
abline(0,1,col="black",lwd=2)
abline(h=1,col="black",lwd=2)
abline(v=0,col="black",lwd=2)
#to paint the area below the plot
#A Area
polygon(c(dist_ord ,rev(dist_ord)),
        c(cum_w ,rev(dist_ord)),
        col=rgb(0.2,0.1,0.5,0.2),  
        border = NA
        )
text(x = 0.5,
     y = 0.6,
     labels="A",
     col="Black",
     cex=0.9
     )
#B Area
polygon(c(dist_ord ,rev(dist_ord)),
        c(rep(1,length(dist_ord)) ,rev(cum_w)),
        col=rgb(0.5, 1, 0.5, 0.6),  
        border = NA
)
text(x = 0.1,
     y = 0.9,
     labels="B",
     col="Black",
     cex=0.9
)

#Putting calculated values on plot
text(x = 0.7,
     y = 0.1,
     labels = paste("Distance when total interactions are at 95% =", round(dist_95, 4),"\n",
       "Diagonal coefficient (Percentage)=", round(gini_obs*100, 2), "%\n",
       "Total area (Percentage)=", round(area_obs*100,2)
     ), 
     col = "red",
     cex = 0.9
)
par(mfrow=c(1,1))
dev.off()

## Null models ####

# # Preallocate vectors
# null_area <- numeric(length(nulls))
# null_gini <- numeric(length(nulls))
# 
# #Progress Bar
# pb <- progress_bar$new(
#   format ="Processing null model :number of :total [:bar] :percent ETA: :eta ", total = permutations, width = 80
# )
# 
# # Loop through null matrices 
# for (b in seq(length(nulls))) {
#   ca_n <- cca(nulls[[b]])
#   Xn <- nulls[[b]][order(scores(ca_n, display = "sites", choices = 1), 
#                    decreasing = TRUE), order(scores(ca_n, display = "species", 
#                                                     choices = 1), decreasing = TRUE)]
#   
#   # The values of each cell after ordering as a list
#   wn <- as.vector(Xn)
# 
#   #ordering in ascending to plot the cumulative values
#   ord <- order(dist_diag)
#   total_w <- sum(wn)
#   cum_w <- cumsum(wn[ord])/total_w
#   #Adding (0,0) to start
#   cum_w <- c(0,cum_w)
#   dist_ord <-c(0,dist_diag[ord])
#   
#   #Calculating the area beneath the curve, to estimate how much of a diagonal the matrix is
#   #after ordering
#   area <- 0
#   for (i in 2:length(dist_ord)){
#     base = dist_ord[i] - dist_ord[i-1]
#     #rectangle
#     area <- area + base* cum_w[i-1]
#     #triangle
#     area <- area + base * (cum_w[i] -cum_w[i-1]) /2
#   }
#   gini <- (area -0.5)/0.5
#   null_gini[b]<- gini 
#   null_area[b]<- area
#   pb$tick(token=list(number= b))
#   
# }
# 
# ## Distribution plots ####
# 
# ses_diagonal  <- (gini_obs - mean(null_gini))/ sd(null_gini)


png(filename = "Figures/diagonal_coefficient_null.png", res=300, height=3000, width=6000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(diagonal_r2d$oecosimu$simulated,
     main = "Diagonal Coefficient r",
     xlab = "Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     xlim = c(0.5,1))
abline(v = diagonal_r2d$statistic, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(diagonal_r2d$statistic, 3),"\n SES: ",round(diagonal_r2d$oecosimu$z,3) ),
       col = "red", lwd = 2)


hist(diagonal_quasi$oecosimu$simulated,
     main = "Diagonal Coefficient q",
     xlab = "Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     xlim = c(0.5,1))
abline(v = diagonal_quasi$statistic, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(diagonal_quasi$statistic, 3),"\n SES: ",round(diagonal_quasi$oecosimu$z,3) ),
       col = "red", lwd = 2)


par(mfrow = c(1,1))
dev.off()

# readline(prompt = "Press [Enter] to continue: ")
# 
# 
# 
# cat("Total Area:\n")
# cat("  Observed Area =", area_obs, "\n")
# cat("  P(lower) =", GradDiag_area_p_lower, "  P(upper) =", GradDiag_area_p_upper, "\n")
# 
# cat("Diagonal Coefficient:\n")
# cat("  Observed =", gini_obs, "\n")
# cat("  P(lower) =", GradDiag_gini_p_lower, "  P(upper) =", GradDiag_gini_p_upper, "\n")
# 
# 
# ses_diagonal  <- (gini_obs - mean(null_gini))/ sd(null_gini)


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
  Xn <- nulls[[b]]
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
     xlim =c(-5,0)) #error need finite xlim values range(c(null_scree_slope, Scree_slope_obs))) 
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

#For this approach we removed all principal components with singular values bellow the 95% margin
#when comparing with all singular values found on null models.

##Not yet implemented correctly 

## Commented for now

# Xs <- scale(data, center = TRUE, scale = TRUE)
# s  <- svd(Xs, nu = 0, nv = 0)$d
# 
# ### Null models
# length(s)
# null_scree_values<- matrix(NA_real_, permutations,length(s))
# 
# 
# fail_count <- 0
# for (b in seq_along(nulls)) {
#   # if you are using precomputed nulls: 
#   #Xn <- nulls[[b]]
#   # Here you used simple row-shuffle null in your script:
#   Xn <- t(apply(data, 1, sample))
#   sv_null <- safe_svd(safe_scale(Xn, center = TRUE, scale = TRUE), nu = 0, nv = 0)
#   if (is.null(sv_null)) {
#     sv_null <- safe_svd(safe_scale(Xn, center = TRUE, scale = FALSE), nu = 0, nv = 0)
#   }
#   if (is.null(sv_null)) {
#     null_scree_slope[b] <- NA_real_
#     fail_count <- fail_count + 1
#   } else {
#     sn <- sv_null$d
#     null_scree_values[b, ] <- sn  
#   }
# }
# message(sprintf("%d null scree iterations failed SVD and were set to NA.", fail_count))
# # When computing p-values later, use na.rm = TRUE or explicitly handle NAs.
# ### Plotting the Principal Components and the Linear Regression Model
# #q <- quantile(unlist(null_scree_values), probs = c(0.05, 0.95), na.rm = TRUE)
# upper <- apply(null_scree_values, 2,mean, na.rm = TRUE)
# upper
# 
# s <- s[s>= q[1]]
# s
# k <-seq_along(s)
# 
# pc <- log(s) ~k
# model <- lm(pc)
# 
# # Observed slope of log(scree values) vs index
# Scree_slope_obs <- coef(model)[2]
# 
# png(filename = "Figures/scree_slope_plot2.png", res= 300, height= 3000, width= 5000)
# par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))
# 
# plot(pc, 
#      main = paste("Scree Slope Linear Model (Kaiser criterion)"),
#      xlab = "Principal Component",
#      ylab = "Log of Singular Values",
#      pch = 19,
#      col = "black",
#      cex = 0.5
#      )
# 
# abline(model, col = "red", lwd = 2)
# 
# 
# plot(s~k,  
#      main = paste("Scree Slope (Kaiser criterion)"),
#      xlab = "Principal Component",
#      ylab = "Singular Values",
#      pch = 19,
#      col = "black",
#      cex = 0.5
#      )
# 
# par(mfrow = c(1,1))
# 
# invisible(capture.output(dev.off()))
# 
# 
# null_scree_slope <- rep(NA_real_, length(nulls))
# fail_count <- 0
# for (b in seq_along(nulls)) {
#   # if you are using precomputed nulls: 
#   Xn <- nulls[[b]]
#   # Here you used simple row-shuffle null in your script:
#   #Xn <- t(apply(data, 1, sample))
#   sv_null <- safe_svd(safe_scale(Xn, center = TRUE, scale = TRUE), nu = 0, nv = 0)
#   if (is.null(sv_null)) {
#     sv_null <- safe_svd(safe_scale(Xn, center = TRUE, scale = FALSE), nu = 0, nv = 0)
#   }
#   if (is.null(sv_null)) {
#     null_scree_slope[b] <- NA_real_
#     fail_count <- fail_count + 1
#   } else {
#     sn <- sv_null$d
#     sn <-sn[sn>= q[[1]]]
#     k<- seq_along(sn)
#     if (all(is.finite(sn)) && all(sn > 0)) {
#       null_scree_slope[b] <- coef(lm(log(sn) ~ k))[2]
#     } else {
#       null_scree_slope[b] <- NA_real_
#       fail_count <- fail_count + 1
#     }
#   }
# }
# 
# 
# ## Distribution plots ####
# 
# png(filename = "Figures/scree_slope2.png", res=300, height=3000, width=4000)
# par(mfrow = c(1,1), mar = c(5, 5, 4, 2))
# 
# hist(null_scree_slope,
#      main = "Scree slope (compressibility) Kaiser criterion",
#      xlab = "Slope",
#      ylab = "Frequency",
#      col = "lightgray", border = "white",
#      xlim = range(c(null_scree_slope, Scree_slope_obs)))
# abline(v = Scree_slope_obs, col = "red", lwd = 2)
# legend("topright", legend = paste("Observed =", round(Scree_slope_obs, 3)),
#        col = "red", lwd = 2)
# 
# par(mfrow = c(1,1))
# 
# invisible(capture.output(dev.off()))
# 
# 
# save.image(here::here("Results/07gradient_scree2.RData"))
# #load(here::here("Results/07gradient_scree2.RData"))
# 
cat(ses_cscore_low)
cat(ses_cscore_high)
cat(ses_diagonal)
