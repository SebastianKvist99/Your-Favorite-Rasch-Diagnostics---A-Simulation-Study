#############################################
## Project: Thesis
## Author:  Sebastian Kvist
## Created: 31/10-2026
## Purpose: Load simulated datasets and investigate
##          per test Type I error and FWER for partial gamma in DIF detecting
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
    p2p, p2d, specific.folder[i],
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
i.names <- names(all.data[["n250_obs"]][[1]])
exo.names <- c("Koen", "Alder")
i.names <- setdiff(i.names, exo.names)

######### helper functions ###########
### silent partgam_DIG ###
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



tt <- q.pg_DIF(test.data[, i.names], test.data[,exo.names])
p.raw.up <- any(tt$pvalue < alpha)
p.adj.up <- any(tt$padj.BH < alpha)

#############################################
######## Partial gamma Type I error #########
#############################################
res <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  TN = numeric(),
                  FP = numeric(),
                  per_test_typ1err = numeric(),
                  FWER = numeric())

# raw_type1_err_count <- numeric(length(n))
# adj_type1_err_count <- numeric(length(n))

for (i in seq_along(all.data)){
  print(paste("loop number: ",i))
  local.data.list <- all.data[[i]]
  
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  TN <- 0
  FP <- 0
  FWE_count <- 0
  
  print("so far so good")
  
  for (j in seq_along(local.data.list)){
    if (j %% 100 ==0){
      print(paste("inner loop at ", j))
    }
    
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    local.dif.df <- q.pg_DIF(local.data[,i.names], local.data[,exo.names])
    
    if(any(is.na(local.dif.df))){
      used_N <- used_N-1
      next
    }
    
    local.FP <- sum(local.dif.df$padj_BH < alpha)
    local.TN <- 10-local.FP
    FWE_count <- FWE_count + as.integer(local.FP>0)
    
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
                          per_test_typ1err = per_test_type1err,
                          FWER = FWER)
  res <- rbind(res, local.res)
}
print(res)
res$per_test_type1err_MCSE <- (res$per_test_typ1err*(1-res$per_test_typ1err))/(res$used_N*10)
res$FWER_MCSE <- sqrt((res$FWER*(1-res$FWER))/res$used_N)
res$method <- rep("partgam", 5)
res$DIF <- rep("none", 5)

print(res)

p2s <- "results/noDIF"
dir.create(file.path(p2p, p2s), recursive = TRUE, showWarnings = FALSE)
# dir.exists(file.path(p2s))
file_name <- "correct_new_partgam.noDIF.results.rds"
saveRDS(res, file.path(p2p, p2s, file_name))





