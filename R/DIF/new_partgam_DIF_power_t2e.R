#############################################
## Project: Thesis
## Author:  Sebastian Kvist
## Created: 11/11-2026
## Purpose: Partial-gamma DIF power, type II error and FDR, 
##          relative to simulated truth.
#############################################
## Last Changed: 11/11 2026
## By:          Sebastian Kvist
#############################################
##### Packages #####
library("TAM")
library("eRm")
library("iarm")
####################
####################

library(iarm)

##### Settings #####
project <- "../.."
p2d <- file.path(project, "data/simulated_data/s_emotion_sim_CML_loglinear_DIF")
p2s <- file.path(project, "results/DIF")
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
n <- c(100, 250, 500, 750, 1000)
N <- 1000
seed <- 777
strength <- c(0.5, 1, 1.5)
alpha <- 0.05
i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
exo.names <- c("Koen", "Alder")
dif.type <- "loglinear"

true.dif <- "Koen:somatic"

sf1 <- c("Koen-M_somatic_0.5")
sf2 <- c("Koen-M_somatic_1")
sf3 <- c("Koen-M_somatic_1.5")

specific.folder <- paste("n", n, "_obs", sep = "")
######### Load Data #########
## strength = 0.5
sim.files1 <- setNames(vector("list", length(n)), specific.folder)
all.data1 <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files1[[i]] <- file.path(
    p2d, sf1, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_DIF_noLD.rds",
            n[i], seq_len(N), seed, dif.type)
  )
  
  # Each sample-size sublist contains the N loaded data frames.
  all.data1[[i]] <- lapply(sim.files1[[i]], function(file){
    dat <- readRDS(file)
    items <- setdiff(names(dat), c("Koen", "Alder"))
    dat[items] <- lapply(dat[items], as.integer)
    dat
  })
  names(all.data1[[i]]) <- sprintf("rep%03d", seq_len(N))
  message("Loaded ", N, " datasets with ", n[i], " observations each.")
}
#########
## strength = 1
sim.files2 <- setNames(vector("list", length(n)), specific.folder)
all.data2 <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files2[[i]] <- file.path(
    p2d, sf2, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_DIF_noLD.rds",
            n[i], seq_len(N), seed, dif.type)
  )
  
  # Each sample-size sublist contains the N loaded data frames.
  all.data2[[i]] <- lapply(sim.files2[[i]], function(file){
    dat <- readRDS(file)
    items <- setdiff(names(dat), c("Koen", "Alder"))
    dat[items] <- lapply(dat[items], as.integer)
    dat
  })
  names(all.data2[[i]]) <- sprintf("rep%03d", seq_len(N))
  message("Loaded ", N, " datasets with ", n[i], " observations each.")
}
#########
## strength = 1.5
sim.files3 <- setNames(vector("list", length(n)), specific.folder)
all.data3 <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files3[[i]] <- file.path(
    p2d, sf3, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_DIF_noLD.rds",
            n[i], seq_len(N), seed, dif.type)
  )
  
  # Each sample-size sublist contains the N loaded data frames.
  all.data3[[i]] <- lapply(sim.files3[[i]], function(file){
    dat <- readRDS(file)
    items <- setdiff(names(dat), c("Koen", "Alder"))
    dat[items] <- lapply(dat[items], as.integer)
    dat
  })
  names(all.data3[[i]]) <- sprintf("rep%03d", seq_len(N))
  message("Loaded ", N, " datasets with ", n[i], " observations each.")
}

###########
all.data <- list(strength_0.5 = all.data1, strength_1 = all.data2, strength_1.5 = all.data3)

## silent partgam_DIF ###
q.pg_DIF <- function (dat.items, dat.exo){
  if (!is.data.frame(dat.exo)) {
    gname <- deparse(substitute(dat.exo))
    dat.exo <- data.frame(dat.exo)
    names(dat.exo) <- gname
  }
  if (is.null(names(dat.items))) 
    names(dat.items) <- paste("I", 1:dim(dat.items)[2], sep = "")
  score <- apply(dat.items, 1, sum, na.rm = T)
  ok <- complete.cases(cbind(dat.items, dat.exo))
  k <- dim(dat.items)[2]
  l <- dim(dat.exo)[2]
  result <- data.frame(Item = character(), Var = character(), 
                       gamma = double(), se = double(), pvalue = double(), 
                       lower = double(), upper = double(), 
                       stringsAsFactors = FALSE)
  z <- 1
  for (i in 1:k) {
    for (j in 1:l) {
      mm <- partgam(dat.items[ok, i], dat.exo[ok, j], score[ok])
      pvalue <- ifelse(mm[dim(mm)[1], 1] > 0, 2 * (1 - pnorm(mm[dim(mm)[1], 1]/mm[dim(mm)[1], 2])), 
                       2 * (pnorm(mm[dim(mm)[1], 1]/mm[dim(mm)[1], 2])))
      result[z, ] <- c(names(dat.items)[i], names(dat.exo)[j], 
                       mm[dim(mm)[1], 1:2], pvalue, mm[dim(mm)[1], 3:4])
      z <- z + 1
    }
  }
  result$padj_BH <- stats::p.adjust(result$pvalue, "BH")
  invisible(result)
}

sig_pairs <- function(q.pg_DIF_output, alpha = 0.05){
  sig.rows <-  q.pg_DIF_output[which(q.pg_DIF_output$padj_BH<alpha),]
  pairs <- apply(sig.rows[,c("Item", "Var")], 1, function(x) paste(x["Var"], x["Item"], sep=":"))
  invisible(pairs)
}


#### #### #### #### #### #### #### #### #### 
#### Helper funciton test
test.data <- all.data3[[5]][[1]]
test <- q.pg_DIF(test.data[,i.names], test.data[,exo.names])
sig.rows <- test[which(test$padj_BH<alpha),]
pairs <- apply(sig.rows[,c("Item", "Var")], 1, function(x) paste(x["Var"], x["Item"], sep=":"))
print(as.numeric(true.dif %in% pairs))
#### Lets loop this some bitch

alpha <- 0.05
res <- data.frame(DIF_strength = numeric(), 
                  n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  TP = numeric(),
                  FP = numeric(),
                  TN = numeric(),
                  FN = numeric(),
                  FDR = numeric(),
                  per_test_typ1err = numeric(),
                  FWER = numeric()
)

for (str in seq_along(strength)){
  # print(str)
  print(paste("strength = ", strength[str]))
  local.all.data.list <- all.data[[str]]
  # print(length(local.all.data.list))
  
  local.str <- strength[str]
  for (i in seq_along(local.all.data.list)){
    print(paste("middle loop at ", i))
    
    local.data.list <- local.all.data.list[[i]]
    
    TN <- 0
    TP <- 0
    FN <- 0
    FP <- 0
    FWE_count <- 0
    FDP_sum <- 0
    
    planned_N <- length(local.data.list)
    used_N <- length(local.data.list)
    
    for (j in seq_along(local.data.list)){
      if (j %% 100 ==0 || j==1){
        print(paste("inner loop at ", j))
      }
      
      local.data <- local.data.list[[j]]
      local.n <- nrow(local.data)
      local.dif.df <- q.pg_DIF(local.data[,i.names], local.data[,exo.names])
      
      if(any(is.na(local.dif.df))){
        used_N <- used_N-1
        next
      }
      
      sig.pairs <- sig_pairs(local.dif.df)
      
      local.FP <- length(setdiff(sig.pairs, true.dif))
      local.TN <- 9-local.FP
      
      local.TP <- as.numeric(true.dif %in% sig.pairs)
      local.FN <- 1-local.TP
      
      FWE_count <- FWE_count + as.numeric(local.FP>0)
      FDP_sum <- FDP_sum + local.FP/(max(local.TP+local.FP, 1))
        
      FP <- sum(FP, local.FP)
      TN <- sum(TN, local.TN)
      TP <- sum(TP, local.TP)
      FN <- sum(FN, local.FN)
      
    }
    per_test_type1err <- FP/(used_N*9)
    FWER <- FWE_count/used_N
    FDR <- FDP_sum/used_N
    
    local.res <- data.frame(DIF_strength = local.str,
                            n = local.n,
                            planned_N = planned_N,
                            used_N = used_N,
                            TP = TP,
                            FP = FP,
                            TN = TN,
                            FN = FN,
                            FDR = FDR,
                            per_test_typ1err = per_test_type1err,
                            FWER = FWER)
    res <- rbind(res, local.res)
  }
  
}
res
res$type2err <- with(res, FN/used_N)
res$power <- with(res, TP/used_N)
res$method <- "partgam"
res$DIF_type <- "loglinear"
res

file_name <- "new_partgam_DIF_power.rds"
saveRDS(res, file.path(p2s, file_name))




