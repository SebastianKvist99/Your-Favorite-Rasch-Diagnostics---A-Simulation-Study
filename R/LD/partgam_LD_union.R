#############################################
## Project: Thesis
## Author:  Sebastian Kvist
## Created: 6/12-2026
## Purpose: Partial gamma LD power, type II error and FDR, 
##          relative to simulated truth without the added 
##          screening layer that both directions must agree 
##          for us to flag the pair
#############################################
## Last Changed: 6/12 2026
## By:          Sebastian Kvist
#############################################
##### Packages #####
library(iarm)
####################

##### Settings #####
project <- "../.."
p2d <- file.path(project, "data/simulated_data/s_emotion_sim_CML_loglinear_LD")
p2s <- file.path(project, "results/LD")
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
n <- c(100, 250, 500, 750, 1000)
N <- 1000
seed <- 777
strength <- c(0.5, 1, 1.5)
alpha <- 0.05
i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
exo.names <- c("Koen", "Alder")
ld.type <- "loglinear"

true.ld <- "somatic:worries"

sf1 <- c("LD_pairs_1_strength_0.5")
sf2 <- c("LD_pairs_1_strength_1")
sf3 <- c("LD_pairs_1_strength_1.5")

specific.folder <- paste("n", n, "_obs", sep = "")

######### Load Data #########
## strength = 0.5
sim.files1 <- setNames(vector("list", length(n)), specific.folder)
all.data1 <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files1[[i]] <- file.path(
    p2d, sf1, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_LD_somatic-worries_0.5.rds",
            n[i], seq_len(N), seed, ld.type)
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
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_LD_somatic-worries_1.rds",
            n[i], seq_len(N), seed, ld.type)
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
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_LD_somatic-worries_1.5.rds",
            n[i], seq_len(N), seed, ld.type)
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

########### stack data in one list ###########
all.data <- list(strength_0.5 = all.data1, strength_1 = all.data2, strength_1.5 = all.data3)

########### Helper functions  ###########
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

partgam_sig_pairs_union <- function(quiet_partgam_LD_output, alpha=0.05){
  left <- quiet_partgam_LD_output[[1]]
  left.sig <- left[which(left$padj_BH<alpha),]
  left.pairs <- apply(left.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))
  
  right <- quiet_partgam_LD_output[[2]]
  right.sig <- right[which(right$padj_BH<alpha),]
  right.pairs <- apply(right.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))
  
  pairs <- union(left.pairs, right.pairs) # changed ffrom "intersect()" to "union()"
  invisible(pairs)
}

# partgam_sig_pairs_intersect <- function(quiet_partgam_LD_output, alpha=0.05){
#   left <- quiet_partgam_LD_output[[1]]
#   left.sig <- left[which(left$padj_BH<alpha),]
#   left.pairs <- apply(left.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))
#   
#   right <- quiet_partgam_LD_output[[2]]
#   right.sig <- right[which(right$padj_BH<alpha),]
#   right.pairs <- apply(right.sig[,c("Item1", "Item2")], 1, function(x) paste(min(x), max(x), sep = ":"))
#   
#   pairs <- intersect(left.pairs, right.pairs)
#   invisible(pairs)
# }
########### test run ########
test.data <- all.data[[3]][[3]][[1]]
test.out <- quiet_partgam_LD(test.data[,i.names])
test.out

# sp_intersect <- partgam_sig_pairs_intersect(test.out)
sp_union <- partgam_sig_pairs_union(test.out)
# sp_intersect
sp_union


########### full loop ########
res <- data.frame(LD_strength = numeric(), 
                  n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  TP = numeric(),
                  FP = numeric(),
                  TN = numeric(),
                  FN = numeric(),
                  FDR = numeric(),
                  per_test_type1err = numeric(),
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
      local.ld.df <- quiet_partgam_LD(local.data[,i.names])
      
      if(any(is.na(local.ld.df[[1]]))){
        used_N <- used_N-1
        next
      }
      if(any(is.na(local.ld.df[[2]]))){
        used_N <- used_N-1
        next
      }
      
      sig.pairs <- partgam_sig_pairs_union(local.ld.df)
      
      local.FP <- length(setdiff(sig.pairs, true.ld))
      local.TN <- 9-local.FP
      
      local.TP <- as.numeric(true.ld %in% sig.pairs)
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
    
    local.res <- data.frame(LD_strength = local.str,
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
res$type2err <- res$FN/res$used_N
res$power <- 1-res$type2err
res$method <- "partgam"
res$LD_type <- "loglinear"
res

p2s <- file.path(project, "results/LD")
file_name <- "new_partgam_LD_power_t2e_union.rds"
saveRDS(res, file.path(p2s, file_name))
