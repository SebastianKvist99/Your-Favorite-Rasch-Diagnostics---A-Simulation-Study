#############################################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 10/11-2026
## Purpose: Load simulated datasets and 
##          investigate partial gamma method
#############################################
## Last Changed: 10/11-2026
## By:          Sebastian Kvist
#############################################
##### Packages #####
library("TAM")
library("iarm")
library("eRm")
####################
p2p <- "../.."
p2d <- "data/simulated_data/s_emotion_sim_CML_NO_LD"

n <- c(100, 250, 500, 750, 1000)
specific.folder <- paste("n", n, "_obs", sep = "")

N <- 1000
seed <- 777
ld.mech <- "none" # saved no-LD filenames end in "none_noLD.rds"

###################################
########## Load datasets ##########
###################################

sim.files <- setNames(vector("list", length(n)), specific.folder)
all.data <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files[[i]] <- file.path(
    p2p, p2d, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_noLD.rds",
            n[i], seq_len(N), seed, ld.mech)
  )
  
  # Each sample-size sublist contains the N loaded data frames.
  all.data[[i]] <- lapply(sim.files[[i]], readRDS)
  names(all.data[[i]]) <- sprintf("rep%03d", seq_len(N))
  message("Loaded ", N, " datasets with ", n[i], " observations each.")
}

# Examples:
# all.data[["n250_obs"]][[1]]           # first dataset with 250 observations
# all.data[["n250_obs"]][["rep1000"]]   # replication 1000 with 250 observations
# lengths(all.data)                     # number of datasets in each sublist

test.data <- all.data[["n250_obs"]][[1]]
i.names <- names(all.data[["n250_obs"]][[1]])
exo.names <- c("Koen", "Alder")
i.names <- setdiff(i.names, exo.names)


#############################################
########## Partial gamma Type I error ########
#############################################

quiet_partgam_LD <- function (dat.items){
  # padj <- match.arg(p.adj)
  score <- apply(dat.items, 1, sum, na.rm = T)
  ok <- complete.cases(dat.items)
  k <- dim(dat.items)[2]

  result <- data.frame(Item1 = character(), Item2 = character(), 
                       gamma = double(), se = double(), pvalue = double(), 
                      lower = double(), upper = double(),
                       stringsAsFactors = FALSE)
  result <- list(result, result)
  for (i in 1:k) {
    for (j in 1:k) {
      if (i != j) {
        rest <- score[ok] - dat.items[ok, j]
        mm <- partgam(dat.items[ok, i], dat.items[ok, j], rest)
        pvalue <- ifelse(mm[dim(mm)[1], 1] > 0, 
                         2 * (1 - pnorm(mm[dim(mm)[1], 1]/mm[dim(mm)[1], 2])), 
                         2 * (pnorm(mm[dim(mm)[1], 1]/mm[dim(mm)[1], 2])))

        if (i < j) 

          result[[1]][nrow(result[[1]]) + 1, ] <- c(names(dat.items)[i], 
                                                  names(dat.items)[j], mm[dim(mm)[1], 1:2], 
                                                  pvalue, mm[dim(mm)[1], 3:4])

        else result[[2]][nrow(result[[2]]) + 1, ] <- c(names(dat.items)[i], 
                                                  names(dat.items)[j], mm[dim(mm)[1], 1:2], 
                                                  pvalue, mm[dim(mm)[1], 3:4])
      }
    }
  }
  result[[1]]$padj_BH <- stats::p.adjust(result[[1]]$pvalue, method = "BH")
  result[[2]]$padj_BH <- stats::p.adjust(result[[2]]$pvalue, method = "BH")
  invisible(result)
}

partgam_sig_pairs <- function(quiet_partgam_LD_output, alpha){
  left <- quiet_partgam_LD_output[[1]]
  left.sig <- left[which(left$padj_BH<alpha),]
  left.pairs <- apply(left.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))

  right <- quiet_partgam_LD_output[[2]]
  right.sig <- right[which(right$padj_BH<alpha),]
  right.pairs <- apply(right.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))

  pairs <- intersect(left.pairs, right.pairs)
  invisible(pairs)
}

partgam_sig_pairs_union <- function(quiet_partgam_LD_output, alpha){
  left <- quiet_partgam_LD_output[[1]]
  left.sig <- left[which(left$padj_BH<alpha),]
  left.pairs <- apply(left.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))
  
  right <- quiet_partgam_LD_output[[2]]
  right.sig <- right[which(right$padj_BH<alpha),]
  right.pairs <- apply(right.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))
  
  pairs <- union(left.pairs, right.pairs)
  invisible(pairs)
}
# partgam_sig_pairs <- function(quiet_partgam_LD_output, alpha){
#   pairs <- lapply(quiet_partgam_LD_output, function(direction) {
#     sig <- direction[direction$padj_BH < alpha, ] 
#     with(sig, paste(pmin(Item1, Item2), pmax(Item1, Item2), sep = ":"))
#   })
#   invisible(intersect(pairs[[1]], pairs[[2]]))
# }




# ## Test
# q.test <- quiet_partgam_LD(test.data[,i.names])
# 
# q.test[[1]][1,8] <- 0.049
# q.test[[1]][3,8] <- 0.035
# 
# q.test[[2]][1,8] <- 0.03
# q.test[[2]][4,8] <- 0.02
# 
# lapply(q.test, function(direction) {
#   sig <- direction[direction$padj_BH < alpha, ] 
#   with(sig, paste(pmin(Item1, Item2), pmax(Item1, Item2), sep = ":"))})
# # 
# # q.test[[2]][6,8] <- 0.002
# # 
# # q.test[[1]][6,8] <- 0.002
# 
# pairs.test <- partgam_sig_pairs(q.test, 0.05)
# length(pairs.test)
# sum(5, length(pairs.test))




###################################################
###################################################
############### per test Type I err  ##############
############### freq and FWER moduel ##############
###################################################
###################################################

alpha <- 0.05
# type1err <- numeric(length(all.data))
res <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  per_test_typ1err = numeric(),
                  FWER = numeric())


i <- 1
# j <- 1
for (i in seq_along(all.data)){
  print(paste("running datasets with n obs = : ",n[i]))
  local.data.list <- all.data[[i]]
  
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  TN <- 0
  FP <- 0
  FWE_count <- 0
  
  print("so far so good")
  for (j in seq_along(local.data.list)){
    if (j %% 50 == 0){
      print(paste("inner loop at: ",j))
    }
    
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    
    local.partgam_LD <- quiet_partgam_LD(local.data[,i.names])
    
    # Check that we got real p-values
    if (any(is.na(local.partgam_LD))){
      used_N <- used_N-1 
      next
    }
    
    LD_pairs <- partgam_sig_pairs(local.partgam_LD, alpha)
    
    local.FP <- length(LD_pairs)
    local.TN <- 10-local.FP
    FWE_count <- FWE_count + as.integer(local.FP>0) # get the local contribution towards FWER
    
    FP <- sum(FP, local.FP)
    TN <- sum(TN, local.TN)
  }
  per_test_type1err <- FP/(used_N*10)
  FWER <- FWE_count/used_N
  
  local.res <- data.frame(n = local.n,
                          planned_N = planned_N,
                          used_N = used_N,
                          per_test_typ1err = per_test_type1err,
                          FWER = FWER)
  res <- rbind(res, local.res)
}
print(res)
res$per_test_type1err_MCSE <- sqrt((res$per_test_typ1err*(1-res$per_test_typ1err))/(res$used_N*10))
res$FWER_MCSE <- sqrt((res$FWER*(1-res$FWER))/res$used_N)
res$method <- rep("partgam", 5)
res$LD <- rep("none", 5)
print(res)




output.file <- "correct_new_partgam_noLD.results.rds"
p2s <- "results/noLD"
dir.create(file.path(p2p, p2s), recursive = TRUE, showWarnings = FALSE)
# dir.exists(file.path(p2s))

saveRDS(res, file.path(p2p, p2s, output.file))



######## union test ######

res2 <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  per_test_typ1err = numeric(),
                  FWER = numeric())



# j <- 1
for (i in seq_along(all.data)){
  print(paste("running datasets with n obs = : ",n[i]))
  local.data.list <- all.data[[i]]
  
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  TN <- 0
  FP <- 0
  FWE_count <- 0
  
  print("so far so good")
  for (j in seq_along(local.data.list)){
    if (j %% 50 == 0){
      print(paste("inner loop at: ",j))
    }
    
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    
    local.partgam_LD <- quiet_partgam_LD(local.data[,i.names])
    
    # Check that we got real p-values
    if (any(is.na(local.partgam_LD))){
      used_N <- used_N-1 
      next
    }
    
    LD_pairs <- partgam_sig_pairs_union(local.partgam_LD, alpha)
    
    local.FP <- length(LD_pairs)
    local.TN <- 10-local.FP
    FWE_count <- FWE_count + as.integer(local.FP>0) # get the local contribution towards FWER
    
    FP <- sum(FP, local.FP)
    TN <- sum(TN, local.TN)
  }
  per_test_type1err <- FP/(used_N*10)
  FWER <- FWE_count/used_N
  
  local.res <- data.frame(n = local.n,
                          planned_N = planned_N,
                          used_N = used_N,
                          per_test_typ1err = per_test_type1err,
                          FWER = FWER)
  res2 <- rbind(res2, local.res)
}
print(res2)
names(res2)[4]<- "per_test_type1err"
res2$per_test_type1err_MCSE <- sqrt((res2$per_test_type1err*(1-res2$per_test_type1err))/(res2$used_N*10))
res2$FWER_MCSE <- sqrt((res2$FWER*(1-res2$FWER))/res2$used_N)
res2$method <- "partgam"
res2$LD <- "none"
print(res2)




output.file <- "new_partgam_noLD.results_union.rds"
p2s <- "results/noLD"

saveRDS(res2, file.path(p2p, p2s, output.file))









