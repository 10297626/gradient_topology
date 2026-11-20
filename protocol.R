#### GRADIENT TOPOLOGY PROTOCOL ################################################

#### GitHub repo: gradient_topology

#### Protocol for the assessment of gradient topology in interaction networks

#### This script is part of the supplement of the monograph: Bilbau et al.,
#### in prep.

#### Ecological Synthesis Lab (SintECO): https://marcomellolab.wordpress.com

#### See README: https://github.com/10297626/gradient_topology


# General instructions #########################################################


# Setting the stage ############################################################

#Delete all previous objects
rm(list= ls())

#Load or install the required packages
#Need to check if were actually using all these packages
packages <- c("bipartite", "here",
              "vegan","igraph")

for (pkg in packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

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
# In this protocol we can analyse three networks with known topologies
# The objective is to test if the metrics are able to recover this classification


# Gradient network #############################################################

# Import the example network from Fonseca & Ganade. (1996, British Ecological 
# Society: https://doi.org/10.2307/5880) as a matrix. The network represents
# ant-myrmecophyte associations in a Central Amazon tropical rainforest,
# organized  according to partner similarity.

# Nested network ###############################################################

# Import the example network from Bezzra et al. (2009, Journal of Animal Ecology: 
# https://doi.org/10.1111/j.1365-2656.2009.01567.x) as a matrix. 
# The network represents a network of Malpighiaceae oil-flowers and associated 
# oil-collecting bees from a Brazilian steppe ("caatinga").

# Compound network #############################################################

# Import the example network from Queiroz et al. (2020, Biotropica:
# https://doi.org/10.1111/btp.12902) as a matrix. The network represents
# interactions of nocturnal flower visitation (assumed to result in pollination)
# between bats, hawkmoths, and plants in a Brazilian caatinga (xeric
# environment).


# 1. Choose your network here: "gradient", "nested", or "compound"
network_choice <- "gradient"

# 2. Define your network configurations in a single lookup list
network_configs <- list(
  gradient = list(
    file = "fonseca.csv",
    top = "gradient",
    description = "Ant-myrmecophyte associations (Fonseca & Ganade, 1996)"
  ),
  nested = list(
    file = "bezerra.csv",
    top = "nested",
    description = "Malpighiaceae oil-flowers and bees (Bezerra et al., 2009)"
  ),
  compound = list(
    file = "queiroz.csv",
    top = "compound",
    description = "Nocturnal flower visitation (Queiroz et al., 2020)"
  ),
  unknown = list(
    file = "filename.csv", #Insert the path to the csv2 file here
    top = "unknown", #This is the name on the saved files and folder
    description = "Unknown" #For reference
  )
)

# 3. Validate the choice and load dynamically
if (!network_choice %in% names(network_configs)) {
  stop("Invalid network choice. Please choose from: ",
       paste(names(network_configs), collapse = ", "))
}

cfg <- network_configs[[network_choice]]

# Load data and topology
data <- as.matrix(read.csv2(here::here("Data", cfg$file), row.names = 1))
exp_top <- cfg$top
message("Loaded network: ", cfg$description)


# Create the network's subfolder and ensure it exists
output_dir <- file.path("Figures", exp_top)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Define a generic file path prefix (e.g., "Figures/gradient/gradient")
file_prefix <- file.path(output_dir, exp_top)

# Capitalize network name for clean plot titles
net_name <- paste0(toupper(substr(exp_top, 1, 1)), substr(exp_top, 2, nchar(exp_top)))

message("Figure saved successfully.")

#Convert the network from matrix into igraph format
data2 <- graph_from_biadjacency_matrix(data, directed = F, weighted = TRUE) 

#Inspect the igraph object
class(data2)
data2
vertex_attr(data2)
edge_attr(data2)

### Metrics #####
#Calculating metrics for the Data
data_metrics <-list(
    #basic descriptors
    n_rows = nrow(data),
    n_cols = ncol(data),
    n_cells = sum(data > 0, na.rm = TRUE),
    connectance = networklevel(data, index = c("connectance")), 
    # First order
    total_weight = sum(data),
    mean_row = mean(rowSums(data, na.rm = TRUE)),
    mean_col = mean (colSums(data, na.rm = TRUE)),
    h2 =  networklevel(data, index = c("H2"))
)

## Plot the matrix ####


#Sort and plot the matrix in a way that facilitates visualizing the gradient
#topology, if the network is really structured in that way.

png(filename =  paste0(file_prefix,"_matrix.png"), res= 300, height= 3000, width= 7000)
par(mfrow=c(1,2),oma = c(0, 0, 3, 0))

visweb(data,
       type = "none",
       labsize = 1.2
       )
mtext("Original matrix", side = 3, outer = TRUE, at = 0.25,
      line = -1.5, cex = 1.5, font = 2)

visweb(data,
       type = "diagonal",
       labsize = 1.2)
mtext("Ordered matrix", side = 3, outer = TRUE, at = 0.75,
                           line = -1.5, cex = 1.5, font = 2)

par(mfrow=c(1,1))
dev.off()


png(filename =  paste0(file_prefix,"_matrix_ordered.png"), res= 300, height= 4500, width= 3000)
par(mfrow=c(1,1),oma = c(0, 0, 3, 0))
visweb(data,
       type = "diagonal",
       prednames = FALSE,
       preynames = FALSE,
       xlab= "Espécies da coluna",
       ylab= "Espécies da linha",
       labsize =1.5,
)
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

#############################################################
#Important to change this labels when looking at different data
# Since most analysis are based on the biadjacency matrix this part we left
# Ants and plants as standard
#############################################################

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
png(filename =  paste0(file_prefix,"_network.png"), res= 300, height= 3000, width= 4000)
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

#Number of parallel processes. To read more about it check vegan's oecosimu 
#function documentation
oeco_parallel <- 1

#Set seed
null_seed <- 123

# Start timer
start_time <- Sys.time()

#r2dtable null models
message("Creating null models with r2dtable, please wait:")
model_r2d <- vegan::nullmodel(data,"r2dtable")
nulls_r2d <- simulate(model_r2d,nsim=permutations, seed=null_seed)
message("null models created.")

#Quasiswap_count or swap.web
message("Creating null models with quasiswap_count, please wait:")
model_quasi <- vegan::nullmodel(data,"quasiswap_count")
nulls_quasi <-simulate(model_quasi,nsim=permutations, seed=null_seed)
message("null models created.")

# Report total object size
model_size_r2d <- utils::object.size(nulls_r2d)
model_size_quasi <- utils::object.size(nulls_quasi)
message(sprintf("Total object size r2d: %s
                \nTotal object size quasi: %s", format(model_size_r2d, units = "auto")
                , format(model_size_quasi, units = "auto" )))

# Report total execution time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to generate all %d null models: %.2f minutes.", 
                permutations,total_time))

save.image(here::here("Results/03null_models.RData"))
#load(here::here("Results/03null_models.RData"))
##############################################################################


# Gradient topology (binary: C score) ########################################


#First normalized C score for comparison between matrices
obs_cscores_norm <-grouplevel(data, index = "C score")
obs_low_norm<- obs_cscores_norm[2]
obs_high_norm <- obs_cscores_norm[1]


#Now not normalized C- score for comparison with null models
cscore <- function(x){out<-grouplevel(x, index = "C score",normalise= FALSE)}

############ NULL MODELS ####################################################

# Start timer
start_time <- Sys.time()

#Using oecosimu for the metrics since it is faster.
message("Calculating C score for r2dtable null models, please wait: ")
cscore_r2d <- oecosimu (comm =nulls_r2d,
                  nestfun = cscore,
                  parallel = oeco_parallel)
message("Finished r2dtable null models.")

message("Calculating C score for quasiswap_count null models, please wait: ")
cscore_quasi <- oecosimu (comm =nulls_quasi,
                        nestfun = cscore,
                        parallel = oeco_parallel)
message("Finished quasiswap_count null models.")


# Report total time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to extract all C-scores: %.2f minutes.", total_time))

#Saving values for protocol
obs_low  <-cscore_r2d$statistic[["C.score.LL"]]
obs_high <-cscore_r2d$statistic[["C.score.HL"]]
cscore_ses_r2d <- list(
  low  = cscore_r2d$oecosimu$z[["C.score.LL"]],
  high = cscore_r2d$oecosimu$z[["C.score.HL"]]
)

cscore_ses_quasi <- list(
  low  = cscore_quasi$oecosimu$z[["C.score.LL"]],
  high = cscore_quasi$oecosimu$z[["C.score.HL"]]
)


## Distribution plots ####
#Plot the observed value against the distribution of randomized values

##### LOW LEVEL C SCORE ######################################################
png(filename = paste0(file_prefix, "_cscore_low.png"), res= 300, height= 3000, width= 6000)
par(mfrow = c(1,2), mar = c(5, 5, 4, 2))

hist(cscore_r2d$oecosimu$simulated[2, ],
     main = "C-score: Lower Trophic Level (Rows) r2dtable",
     cex.main = 2,  
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     cex.lab = 1.4,
     xlim = range(c(cscore_r2d$oecosimu$simulated[2, ], 
                    obs_low)))
abline(v = obs_low, col = "red", lwd = 2)
legend("topright", 
       legend = paste("Observed =", round(obs_low, 3),
                      "\n SES: ",round(cscore_ses_r2d$low,3) 
                      ), col = "red", lwd = 2,cex    = 1.5)

hist(cscore_quasi$oecosimu$simulated[2, ],
     main = "C-score: Lower Trophic Level (Rows) quasiswap_count",
     cex.main = 2,  
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     cex.lab = 1.4,
     xlim = range(c(cscore_quasi$oecosimu$simulated[2, ], 
                    obs_low)))
abline(v = obs_low, col = "red", lwd = 2)
legend("topright", 
       legend = paste("Observed =", round(obs_low, 3),
                      "\n SES: ",round(cscore_ses_quasi$low,3) 
       ), col = "red", lwd = 2,cex    = 1.5)

par(mfrow=c(1,1))
dev.off()


##### HIGH LEVEL C SCORE #####################################################
png(filename =  paste0(file_prefix,"_cscore_high.png"), res= 300, height= 3000, width= 6000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(cscore_r2d$oecosimu$simulated[1, ],
     main = "C-score: Higher Trophic Level (Rows) r2dtable",
     cex.main = 2,  
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     cex.lab = 1.4,
     xlim = range(c(cscore_r2d$oecosimu$simulated[1, ], 
                    obs_high)))
abline(v =obs_high, col = "red", lwd = 2)
legend("topright", 
       legend = paste("Observed =", round(obs_high, 3),
                      "\n SES: ",round(cscore_ses_r2d$high,3) 
       ), col = "red", lwd = 2,cex    = 1.5)

hist(cscore_quasi$oecosimu$simulated[1, ],
     main = "C-score: Higher Trophic Level (Rows) quasiswap_count",
     cex.main = 2,  
     xlab = "C-score",
     ylab = "Frequency",
     col = "lightgray",
     border = "white",
     cex.lab = 1.4,
     xlim = range(c(cscore_quasi$oecosimu$simulated[1, ], 
                    obs_high)))
abline(v = obs_high, col = "red", lwd = 2)
legend("topright", 
       legend = paste("Observed =", round(obs_high, 3),
                      "\n SES: ",round(cscore_ses_quasi$high,3) 
       ), col = "red", lwd = 2,cex    = 1.5)

par(mfrow=c(1,1))
dev.off()


## Partial image ####

save.image(here::here("Results/04gradient_cscore.RData"))
#load(here::here("Results/04gradient_topology.RData"))

##############################################################################


# Gradient topology (weighted: Diagonal Distance Coefficient (CDD)) ###########

# The idea here is to test whether interaction weights concentrate near the
# diagonal of the interaction matrix (after ordering), and decay as we move
# away from it. This captures the essence of a gradient topology, in which
# species are ordered along a single axis and interactions weaken with distance.


##############################################################################
# Plotting the diagonal area 
# This plot is mostly to help see what is the metric calculating 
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
dist_95 <- suppressWarnings(approx(cum_w, dist_ord, xout=0.95)$y)

#Calculating the area beneath the curve, to estimate how much of a diagonal the matrix is
#after ordering
area_obs <- 1 - sum(w* dist_diag) / sum(w)
gini_obs <- (area_obs -0.5)/0.5

#plot the cumulative values over the distance from diagonal, with Areas

png(filename =  paste0(file_prefix,"_CDD.png"), res= 300, height= 3500, width= 3500)
par(mfrow=c(1,1))
plot( dist_ord,cum_w, type="l", lwd=2,pch=20,axes = FALSE,
      col=rgb(0.2,0.1,0.5,0.9),
      xlim = c(0,1), ylim = c(0,1),
      xlab="Relative distance from rectangular diagonal",
      cex.lab = 1.4,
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
polygon(
  c(0, dist_ord, max(dist_ord), 0),
  c(0, cum_w, 0, 0),
  col = rgb(0.2, 0.4, 0.8, 0.3),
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
       "CDD =", round(gini_obs, 2), "%\n",
       "Total area (Percentage)=", round(area_obs*100,2)
     ), 
     col = "red",
     cex = 0.9
)
par(mfrow=c(1,1))
dev.off()


############ NULL MODELS ####################################################

#defining function for oecosimu
areafun <- function(data){
  #Distance from diagonal
  nr <- nrow(data); nc <- ncol(data)
  D <-  abs((row(data) - 1) / (nr - 1) - (col(data) - 1) / (nc - 1))
  #Ordering using CCA to highlight diagonal
  ca <- cca(data)
  Xo <- data[order(scores(ca, display = "sites", choices = 1),
                   decreasing = TRUE), order(scores(ca, display = "species",
                                                    choices = 1), decreasing = TRUE)]
  #plotting values over distance
  w <- as.vector(Xo)
  dist_diag <- as.vector(D)
  #area beneath the line of interaction values over distance
  area_obs <- 1 - sum(w* dist_diag) / sum(w)
  gini_obs <- (area_obs -0.5)/0.5
  return(gini_obs)
}

# Start timer
start_time <- Sys.time()

#Using oecosimu for the metrics since it is faster.
message("Calculating diagonal area for r2dtable null models, please wait: ")
diagonal_r2d  <- oecosimu (comm =nulls_r2d,
                        nestfun = areafun,
                        parallel = oeco_parallel)
message("Finished r2dtable null models.")

message("Calculating diagonal area for quasiswap_count null models, please wait: ")
diagonal_quasi <- oecosimu (comm =nulls_quasi,
                          nestfun = areafun,
                          parallel = oeco_parallel)
message("Finished quasiswap_count null models.")


# Report total time
total_time <- difftime(Sys.time(), start_time, units = "mins")
message(sprintf("Total time to extract all diagonal areas: %.2f minutes.", total_time))

#Saving values for protocol
diagonal_ses_r2d <- diagonal_r2d$oecosimu$z
diagonal_ses_quasi <- diagonal_quasi$oecosimu$z


## Distribution plots ####
#Plot the observed value against the distribution of randomized values

png(filename = paste0(file_prefix, "_CDD_null.png"), res=300,height= 3000, width= 6000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(diagonal_r2d$oecosimu$simulated,
     main = "Diagonal Coefficient r2d",
     cex.main = 2,  
     xlab = "CDD",
     ylab = "Frequency",
     cex.lab = 1.4,
     col = "lightgray", border = "white",
     xlim = c(0,1))
abline(v = diagonal_r2d$statistic, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(diagonal_r2d$statistic, 3),"\n SES: ",round(diagonal_ses_r2d,3) ),
       col = "red", lwd = 2,cex    = 1.5)

hist(diagonal_quasi$oecosimu$simulated,
     main = "Diagonal Coefficient quasi",
     cex.main = 2,  
     xlab = "CDD",
     ylab = "Frequency",
     cex.lab = 1.4,
     col = "lightgray", border = "white",
     xlim = c(0,1))
abline(v = diagonal_quasi$statistic, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(diagonal_quasi$statistic, 3),"\n SES: ",round(diagonal_ses_quasi,3) ),
       col = "red", lwd = 2,cex    = 1.5)


par(mfrow = c(1,1))
dev.off()


## Partial image ####

save.image(here::here("Results/05gradient_cdd.RData"))
#load(here::here("Results/05gradient_diagonal_decay.RData"))


# Gradient topology (weighted: Scree slope) ####################################

# Another way to capture gradient vs nested structure is through
# "compressibility": if the network is nested, a single principal axis
# (PC1) explains most variation, so the eigenvalue/scree plot drops fast.
# In a gradient, species contribute more independently, so the drop is slow.

#first we define some functions
p_comp <- function (x){
  s <- eigenvals(rda(x,scale=TRUE))
  return(s)
}

variance_cut <- function(s){
  cum_comp <- cumsum(s)
  total_comp <-sum(s)
  cut <- which(cum_comp >= 0.95 * total_comp)[1]
  return(s[1:max(cut,2)])
}

slope <- function(s){
  k <-seq_along(s)
  #The singular values of the Principal components often decrease exponentially, 
  #so by taking the natural logarithm of these values we get a linear relation
  pc <- log(s) ~k
  model <- lm(pc)
  
  # Observed slope of log(scree values) vs index
  return( coef(model)[2])
}

cut_slope <-function(x){
  s <- p_comp(x)
  s <-variance_cut(s)
  return(slope(s))
}



## First Approach: All data ###################################################
# This part is mostly to see why it is needed to cut the tail of eigenvalues

s_old  <- p_comp(data)
k_old  <- seq_along(s_old)


#The singular values of the Principal components often decrease exponentially, so by taking the natural logarithm of these values we get a linear relation
pc_old <- log(s_old ) ~k_old
model_old <- lm(pc_old)

# Observed slope of log(scree values) vs index
scree_slope_obs_old <- coef(model_old)[2]


## Second Approach: Variance cut ###################################################
# For this approach we cut all retain only the eigenvalues that are necessary
# to explain 95% of variance

ns <- variance_cut(s_old)
k  <- seq_along(ns)

total_comp <-length(s_old)
removed_s <-  total_comp - length(ns)

#The singular values of the Principal components often decrease exponentially, so by taking the natural logarithm of these values we get a linear relation
pc <- log(ns) ~k
model <- lm(pc)

scree_slope_obs<- coef(model)[2]

### Plotting the Principal Components x indices showing differenes between all 
# components and variance cut
y_lim <- c(0,max(s_old))
x_lim <- c(0,max(k_old))
png(filename = paste0(file_prefix, "_scree_normal.png"), res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))


plot(s_old~k_old,
     main = paste("Scree plot all components"),
     xlab = "Principal Component",
     ylab = "Eigenvalues",
     ylim =y_lim,
     xlim =x_lim,
     pch = 19,
     col = "black",
     cex.lab = 1.4,
     cex = 0.5
     )

plot(ns~k,
     main = paste("Scree plot variance cut"),
     xlab = "Principal Component",
     ylab = "Eigenvalues",
     ylim =y_lim,
     xlim =x_lim,
     pch = 19,
     col = "black",
     cex.lab = 1.4,
     cex = 0.5
)

par(mfrow = c(1,1))

invisible(capture.output(dev.off()))

### Plotting the log of Principal Components x indices showing differenes between 
# all components and variance cut


y_lim <-range (log(s_old))
x_lim <- range(k_old)
png(filename =  paste0(file_prefix,"_scree_log.png"), res= 300, height= 3000, width= 5000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

plot(pc_old,
     main = paste("Scree Slope Linear Model"),
     xlab = "Principal Component",
     ylab = "Log of eigenvalues",
     ylim =y_lim,
     xlim =x_lim,
     pch = 19,
     col = "black",
     cex.lab = 1.4,
     cex = 0.5
)

abline(model_old, col = "red", lwd = 2)
legend("topright", 
       legend = paste("Slope =", round(coef(model_old)[2], 3))
       , col = "red", lwd = 2)

plot(pc,
     main = paste("Scree Slope Linear Model"),
     xlab = "Principal Component",
     ylab = "Log of eigenvalues",
     ylim =y_lim,
     xlim =x_lim,
     pch = 19,
     col = "black",
     cex.lab = 1.4,
     cex = 0.5
)

abline(model, col = "red", lwd = 2)
legend("topright", 
       legend = paste("Slope =", round(coef(model)[2], 3))
       , col = "red", lwd = 2)


par(mfrow = c(1,1))

invisible(capture.output(dev.off()))

############ NULL MODELS ####################################################
# All null models are measured for the second approach only.
# This is because the first approach would often show NA values of slopes for the
# nested network, so it required some makeshift fixes for the graphs


message("Processing r2dtable null models, please wait: ")
scree_r2d  <- oecosimu (comm =nulls_r2d,
                           nestfun = cut_slope,
                           parallel = oeco_parallel)
message("Finished r2dtable null models.")

message("Processing quasiswap_count null models, please wait: ")
scree_quasi  <- oecosimu (comm =nulls_quasi,
                        nestfun = cut_slope,
                        parallel = oeco_parallel)
message("Finished quasiswap_count null models.")

#Saving values for protocol
obs_slope <- scree_r2d$statistic
scree_ses_r2d <- scree_r2d$oecosimu$z
scree_ses_quasi <- scree_quasi$oecosimu$z



png(filename = paste0(file_prefix, "_scree_null.png"), res=300, height= 3000, width= 6000)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

hist(scree_r2d$oecosimu$simulated,
     main = "Scree slope r2d",
     cex.main = 2,  
     xlab = "Scree Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     cex.lab = 1.4,
     xlim =  range(c(scree_r2d$oecosimu$simulated, 
                     obs_slope)))
abline(v = obs_slope, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_slope, 3),"\n SES: ",round(scree_ses_r2d,3) ),
       col = "red", lwd = 2,cex    = 1.5)

hist(scree_quasi$oecosimu$simulated,
     main = "Scree slope quasi",
     cex.main = 2,  
     xlab = "Scree Slope",
     ylab = "Frequency",
     col = "lightgray", border = "white",
     cex.lab = 1.4,
     xlim = range(c(scree_quasi$oecosimu$simulated, 
                    obs_slope)))
abline(v = obs_slope, col = "red", lwd = 2)
legend("topright", legend = paste("Observed =", round(obs_slope, 3),"\n SES: ",round(scree_ses_quasi,3) ),
       col = "red", lwd = 2,cex    = 1.5)


par(mfrow = c(1,1))
dev.off()


## Partial image ####

save.image(here::here("Results/06gradient_scree.RData"))
#load(here::here("Results/06gradient_scree.RData"))

message("Finised protocol. Knit Protocol.rmd ")

    