#############################################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 30/10-2026
## Purpose: Keldermans CLR test type I error on no LD data
#############################################
## Last Changed: 1/11 - 2026
## By: Sebastian Kvist
#############################################
##### Packages #####
library("TAM")
library("iarm")
library("eRm")
library("gRm")
####################
p2p <- "../.."
p2d <- "data/simulated_data/s_emotion_sim_CML_NO_LD"

n <- c(100, 250, 500, 750, 1000)
specific.folder <- paste("n", n, "_obs", sep = "")

N <- 1000
seed <- 777
ld.mech <- "none" # saved no-LD filenames end in "none_noLD.rds"

# i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
alpha <- 0.05
# max.step <- 5000
# max.delta <- 0.0001

###################################
########## Load datasets ##########
###################################

sim.files <- setNames(vector("list", length(n)), specific.folder)
all.data <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files[[i]] <- file.path(
    p2d, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_noLD.rds",
            n[i], seq_len(N), seed, ld.mech)
  )
  
  # Each sample-size sublist contains the N loaded data frames.
  all.data[[i]] <- lapply(sim.files[[i]], function(file){
    dat <- readRDS(file)
    items <- setdiff(names(dat), c("Koen", "Alder"))
    dat[items] <- lapply(dat[items], as.integer)
    dat
  })
  names(all.data[[i]]) <- sprintf("rep%03d", seq_len(N))
  message("Loaded ", N, " datasets with ", n[i], " observations each.")
}

# Examples:
# all.data[["n250_obs"]][[1]]           # first dataset with 250 observations
# all.data[["n250_obs"]][["rep1000"]]   # replication 1000 with 250 observations
# lengths(all.data)                     # number of datasets in each sublist

test.data <- all.data[["n250_obs"]][[1]]
exo.names <- c("Koen", "Alder")
i.names <- setdiff(names(test.data), exo.names)

#################################################
##### Kelderman's CLR tests for one dataset #####
# 
analysis <- gRm(test.data, i.names, exo.names, item_levels = 0:2)
fit0 <- fit(gllrm(analysis))
fit0
summary(fit0)
ld <- local_dependence(fit0)
test <- ld$values$tests
test$padj.BH <- p.adjust(test$p_value, method = "BH")
test$LD <- test$padj.BH < 0.05
test <- test[, c("item1_name", "item2_name", "chi_square", "degrees_of_freedom",
                 "p_value", "padj.BH", "LD", "converged", "delta")]
#test2 <- kelderman_LD(test.data[,i.names])

#############################################
########## Kelderman Type I error ###########
#############################################

# raw.type1err <- numeric(length(n))
#adj.type1err <- numeric(length(n))
#planned_number_of_datasets <- rep(length(all.data[[1]]), length(n))
#number_of_failed_datasets <- numeric(length(n))

res <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  per_test_typ1err = numeric(),
                  FWER = numeric())

# i <- 1
# data <- 4
i <- 1
for (i in seq_along(all.data)){
  print(paste("loop number: ",i))
  local.list <- all.data[[i]]
  TN <- 0
  FP <- 0
  planned_N <- length(local.list)
  used_N <- length(local.list)
  FWE_count <- 0
  # local.adj.type1.count <- 0
  # local.num_of_failed_datasets <- 0
  
  for (data in seq_along(local.list)){
  #for (data in 950:1000){
  #for (data in 1:25){
    if (data %% 50 == 0){
      print(paste("inner loop at: ",data))
    }
    #print(data)
    local.data <- local.list[[data]]
    n <- nrow(local.data)
    ### Kelderman part
    gRm.object <- gRm(data = local.data,
                      items = i.names,
                      exogenous = exo.names, item_levels = 0:2)
    ## gRm error handling: Error: Rasch fitting requires every 
    ## declared item category to occur in the source estimation 
    ## rows; missing category support for: unhappy.
    if (
      !all((c(0,1,2) %in% unique(local.data[,i.names[1]]))) || 
      !all((c(0,1,2) %in% unique(local.data[,i.names[2]]))) ||
      !all((c(0,1,2) %in% unique(local.data[,i.names[3]]))) ||
      !all((c(0,1,2) %in% unique(local.data[,i.names[4]]))) ||
      !all((c(0,1,2) %in% unique(local.data[,i.names[5]]))) 
    ) {
      used_N <- used_N-1
      next
    }
    fit0 <- fit(gllrm(gRm.object))
    if (!isTRUE(fit0$convergence$converged)){
      used_N <- used_N-1
      print(paste("dataset: ",data, "with n=", nrow(local.data), "failed"))
      next
    }
    ld <- local_dependence(fit0)
    tests <- ld$values$tests
    if (!all(tests$converged %in% TRUE) || any(!is.finite(tests$p_value))){
      used_N <- used_N-1
      print(paste("dataset: ",data, "with n=", nrow(local.data), "failed"))
      next
    }
    ### Control for FDR using BH
    tests$padj.BH <- p.adjust(tests$p_value, method = "BH")
    tests <- tests[, c("item1_name", "item2_name", "chi_square", "degrees_of_freedom",
                      "p_value", "padj.BH", "converged", "delta")]
    local.FP <- sum(tests$padj.BH<alpha)
    local.TN <- 10-local.FP
    FWE_count <- sum(FWE_count, as.numeric(any(tests$padj.BH<alpha)))
    
    TN <- sum(TN, local.TN) # get the TN for all datasets with these settings
    FP <- sum(FP, local.FP) # get the FP for all datasets with these settings
    #raw.up1 <- any(tests$p_value < alpha)
    #adj.up1 <- any(tests$padj.BH < alpha)
    
    #local.raw.type1.count <- sum(local.raw.type1.count, raw.up1)
    #local.adj.type1.count <- sum(local.adj.type1.count, adj.up1)
  
  }
  # raw.type1err[i] <- local.raw.type1.count
  # adj.type1err[i] <- local.adj.type1.count
  # number_of_failed_datasets[i] <- local.num_of_failed_datasets
  local.df <- data.frame(n = n,
                         planned_N = planned_N,
                         used_N = used_N,
                         per_test_type1err = FP/(used_N*10),
                         FWER = FWE_count/used_N)
  res <- rbind(res, local.df)
}

res$per_test_type1err_MCSE <- sqrt((res$per_test_type1err*(1-res$per_test_type1err))/(res$used_N*10))
res$FWER_MCSE <- sqrt((res$FWER*(1-res$FWER))/res$used_N)
res$method <- rep("Kelderman", 5)
res$LD <- rep("None", 5)


# results <- data.frame("number_of_obs" = n,
#                       "number_of_planned_datasets" = lengths(all.data),
#                       "used_number_of_datasets" = (rep(1000, 5) - number_of_failed_datasets),
#                       raw_type_1_err_count = raw.type1err,
#                       adj_type_1_err_count = adj.type1err,
#                       "method" = rep("Kelderman", 5),
#                       "LD" = rep("none", 5))
# 
# results$adj_type_1_err <- results$adj_type_1_err_count/results$used_number_of_datasets
# results$raw_type_1_err <- results$raw_type_1_err_count/results$used_number_of_datasets
# results$raw_MCSE <- sqrt((results$raw_type_1_err*(1-results$raw_type_1_err))/results$used_number_of_datasets)
# results$adj_MCSE <- sqrt((results$adj_type_1_err*(1-results$adj_type_1_err))/results$used_number_of_datasets)
# rownames(results) <- NULL
# results


p2s <- "results/noLD"
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
# dir.exists(file.path(p2s))
file_name <- "new_Kelderman_noLD.results.rds"
saveRDS(res, file.path(p2s,file_name))





