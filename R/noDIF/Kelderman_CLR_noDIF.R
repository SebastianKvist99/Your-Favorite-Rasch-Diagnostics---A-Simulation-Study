#############################################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 30/10-2026
## Purpose: Keldermans CLR test type I error on no DIF data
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
alpha <- 0.05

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

test.data <- all.data[["n1000_obs"]][[1]]
# test2 <- readRDS("data/simulated_data/s_emotion_sim_CML_loglinear_DIF/Koen-M_somatic_1/n1000_obs/s.emo_sim_CML_n1000_rep001_seed777_loglinear_DIF_noLD.rds")
# test3 <- readRDS("data/simulated_data/s_emotion_sim_CML_loglinear_DIF/Koen-M_somatic_1/n1000_obs/s.emo_sim_CML_n1000_rep002_seed777_loglinear_DIF_noLD.rds")

exo.names <- c("Koen", "Alder")
i.names <- setdiff(names(test.data), exo.names)
# test.data$somatic[test.data$somatic == 1] <- 0
# grm.obj <- gRm(test.data, i.names, exo.names, item_levels = 0:2)
# fit0 <- fit(gllrm(grm.obj))
# summary(fit0)
# test.dif <- gRm::dif(fit0)
# summary(test.dif)
# test.dif$values$tests
# 
# 
# 
# test.dif$values$tests
# pp <- test.dif$values$tests$chi_square
# dff <- test.dif$values$tests$degrees_of_freedom
# # for (i in seq_along(pp)){print(pchisq(pp[i], dff[i]))}
# ppp <- numeric()
# for (i in seq_along(pp)){ppp <- c(ppp, pchisq(pp[i], dff[i], lower.tail = FALSE))}
# p.adj_bh <- stats::p.adjust(ppp, "BH")
# which(p.adj_bh<0.05)

##

# raw.type1err <- numeric(length(n))
# adj.type1err <- numeric(length(n))
# planned_number_of_datasets <- rep(length(all.data[[1]]), length(n))
# number_of_failed_datasets <- numeric(length(n))
res <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  TN = numeric(),
                  FP = numeric(),
                  per_test_type1err = numeric(),
                  FWER = numeric())

# i <- 1
# data <- 4
for (i in seq_along(all.data)){
  print(paste("loop number: ",i))
  local.list <- all.data[[i]]
  planned_N <- length(local.list)
  used_N <- length(local.list)
  
  FP <- 0
  TN <- 0
  FWE_count <- 0
  
  print("so far so good")
  
  for (data in seq_along(local.list)){
  # for (data in 1:100){
    if (data %% 50 == 0){
      print(paste("inner loop at ", data))
    }
    
    local.data <- local.list[[data]]
    local.n <- nrow(local.data)
    ### Kelderman part
    gRm.object <- gRm(data = local.data,
                      items = i.names,
                      exogenous = exo.names,
                      item_levels = 0:2)
    ## Error handling: Rasch fitting requires every declared item category to occur 
    ## in the source estimation rows; missing category support for: x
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
      next
    }
    test.dif <- gRm::dif(fit0)
    tests <- test.dif$values$tests
    if (!all(tests$converged %in% TRUE) || any(!is.finite(tests$p_value))){
      used_N <- used_N-1
      next
    }
    ### Control for FDR using BH
    tests$padj.BH <- p.adjust(tests$p_value, method = "BH")
    tests <- tests[, c("item_name", "background_name", "chi_square", "degrees_of_freedom",
                       "p_value", "padj.BH", "converged", "delta")]
    
    local.FP <- sum(tests$padj.BH < alpha)
    local.TN <- 10-local.FP
    FWE_count <- FWE_count + as.integer(local.FP >0)
    
    FP <- sum(FP, local.FP)
    TN <- sum(TN, local.TN)
  }
  per_test_type1err <- FP/(used_N*10)
  FWER <- FWE_count/used_N
  
  local.res <- data.frame(n = local.n,
                    planned_N = planned_N,
                    used_N = used_N,
                    TN = TN,
                    FP = FP,
                    per_test_type1err = per_test_type1err,
                    FWER = FWER)
  res <- rbind(res, local.res)
  
}
res$per_test_type1err_MCSE <- sqrt((res$per_test_type1err*(1-res$per_test_type1err))/(res$used_N*10))
res$FWER_MCSE <- sqrt((res$FWER*(1-res$FWER))/res$used_N)
res$method <- rep("Kelderman", 5)
res$DIF <- rep("None", 5)
res

p2s <- "results/noDIF"
dir.create(file.path(p2p, p2s), recursive = TRUE, showWarnings = FALSE)
# dir.exists(file.path(p2s))
file_name <- "new_Kelderman_noDIF.results.rds"
saveRDS(res, file.path(p2p, p2s, file_name))
