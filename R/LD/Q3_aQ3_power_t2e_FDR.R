#############################################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 13/11-2026
## Purpose: Determine power, Type 2 error and more for Yen's Q3 and adjusted Q3
##          on simulated data with known LD
#############################################
## Last Changed: 13/11-2026
## By: Sebastian Kvit
#############################################

##### Packages #####
library("TAM")
library("iarm")
library("eRm")

##### Settings #####
project <- "../../"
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
  # Construct paths in replication order, 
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
  # Construct paths in replication order,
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
  # Construct paths in replication order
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

######## Helper functions ########
nboot <- 399 # attempted bootstrap datasets per analysed dataset
# Full run: 5 * 1000 * 399 = 1,995,000 bootstrap refits.
set.seed(seed)

# Bootstrap each dataset separately, using new no-LD responses for calibration.
# Item parameters are estimated by MML, as in the Q3 example above.
bootstrap_Q3_cutoff <- function(fit, dat, nboot, alpha = 0.05){
  theta.mu <- drop(fit$Y %*% fit$beta)
  theta.sigma <- sqrt(fit$variance[1, 1])
  # Failed attempts stay NA and are excluded from the cutoffs.
  boot.Q3 <- rep(NA_real_, nboot)
  boot.aQ3 <- rep(NA_real_, nboot)
  
  for (b in seq_len(nboot)){
    # if (b %% 200 == 0){
    #   print(paste("bootstrap round ", b))
    # }
    theta.b <- matrix(rnorm(nrow(dat), mean = theta.mu, sd = theta.sigma))
    items.b <- unclass(TAM::IRT.simulate(fit, theta = theta.b))
    colnames(items.b) <- i.names
    
    fit.b <- tryCatch(TAM::tam.mml(
      resp = items.b,
      irtmodel = "PCM",
      formulaY = ~ Koen + Alder,
      dataY = dat,
      verbose = FALSE
    ), error = function(e) NULL)
    if (is.null(fit.b) || fit.b$iter >= fit.b$control$maxiter) next
    
    q3.b <- tryCatch(TAM::tam.Q3(fit.b), error = function(e) NULL)
    if (is.null(q3.b) || ncol(q3.b$Q3.matr) != length(i.names)) next
    u <- upper.tri(q3.b$Q3.matr)
    if (!all(is.finite(q3.b$Q3.matr[u])) ||
        !all(is.finite(q3.b$aQ3.matr[u]))) next
    
    # Each replicate contributes its maximum across unique item pairs.
    # tam.Q3() recalculates the mean adjustment within each replicate.
    boot.Q3[b] <- max(q3.b$Q3.matr[u])
    boot.aQ3[b] <- max(q3.b$aQ3.matr[u])
  }
  
  n.success <- sum(is.finite(boot.Q3))
  if (n.success == 0) return(c(Q3 = NA_real_, aQ3 = NA_real_, n.success = 0))
  
  c(Q3 = unname(quantile(boot.Q3, 1 - alpha, na.rm = TRUE)),
    aQ3 = unname(quantile(boot.aQ3, 1 - alpha, na.rm = TRUE)),
    n.success = n.success)
}



###### one test run 
one.df <- all.data[[2]][[5]][[2]]
true.ld.cell.after.uppertri.tranformation <- 1
fit <- TAM::tam.mml(
   resp = one.df[, i.names],
   irtmodel = "PCM",
   formulaY = ~ Koen + Alder,
   dataY = one.df,
   verbose = FALSE
)

q3 <- TAM::tam.Q3(fit)
# summary(q3)
u <- upper.tri(q3$Q3.matr)
# q3$Q3.matr

cutoff <- bootstrap_Q3_cutoff(fit, one.df, nboot, alpha)
fp.q3 <- sum((q3$Q3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > cutoff["Q3"])
fp.q3
tn.q3 <- 9 - fp.q3
tn.q3

tp.q3 <- as.numeric((q3$Q3.matr[u])[true.ld.cell.after.uppertri.tranformation] > cutoff["Q3"])
tp.q3
fn.q3 <- 1-tp.q3
fn.q3

fp.aq3 <- sum((q3$aQ3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > cutoff["aQ3"])
fp.aq3
tn.aq3 <- 9 - fp.aq3
tn.aq3

tp.aq3 <- as.numeric((q3$aQ3.matr[u])[true.ld.cell.after.uppertri.tranformation] > cutoff["aQ3"])
tp.aq3
fn.aq3 <- 1-tp.aq3
fn.aq3


# ###### loop #######
# alpha <- 0.05
# all.res <- data.frame(LD_strength = numeric(),
#                       method = character(),
#                       n = numeric(),
#                       planned_N = numeric(),
#                       used_N = numeric(),
#                       TP = numeric(),
#                       FP = numeric(),
#                       TN = numeric(),
#                       FN = numeric(),
#                       FDR = numeric(),
#                       per_test_typ1err = numeric(),
#                       FWER = numeric())


###################################################

## final settings before loop
alpha <- 0.05
true.ld.cell.after.uppertri.tranformation <- 1

###################################################
############ loop ###########
### lets break the loop up for each category of strength and append all the results at the end
# strength = 0.5
res1.Q3 <- data.frame(n = numeric(),
                      planned_N = numeric(),
                      used_N = numeric(),
                      n_boot.attempted = numeric(),
                      n_boot.successful = numeric(),
                      TP = numeric(),
                      FP = numeric(),
                      TN = numeric(),
                      FN = numeric(),
                      FDR = numeric(),
                      per_test_typ1err = numeric(),
                      FWER = numeric())

res1.aQ3 <- data.frame(n = numeric(),
                       planned_N = numeric(),
                       used_N = numeric(),
                       n_boot.attempted = numeric(),
                       n_boot.successful = numeric(),
                       TP = numeric(),
                       FP = numeric(),
                       TN = numeric(),
                       FN = numeric(),
                       FDR = numeric(),
                       per_test_typ1err = numeric(),
                       FWER = numeric())

# i <- 1
# j <- 1
for (i in seq_along(all.data1)){
  print(paste("testing datasets with n= ", n[i]))
  
  local.data.list <- all.data1[[i]]
  ld.strength <- 1
  TN.q3 <- 0
  TP.q3 <- 0
  FN.q3 <- 0
  FP.q3 <- 0
  FWE_count.q3 <- 0
  FDP_sum.q3 <- 0
  
  TN.aq3 <- 0
  TP.aq3 <- 0
  FN.aq3 <- 0
  FP.aq3 <- 0
  FWE_count.aq3 <- 0
  FDP_sum.aq3 <- 0
  
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  local.boot.attempted <- 0
  local.boot.successful <- 0
  
  for (j in seq_along(local.data.list)){
    if (j %% 50 ==200 || j == 1){
      print(paste("inner loop at round ", j))
    }
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    local.fit <- tryCatch(TAM::tam.mml(
      resp = local.data[, i.names],
      irtmodel = "PCM",
      formulaY = ~ Koen + Alder,
      dataY = local.data,
      verbose = FALSE
    ), error = function(e) NULL)
    if (is.null(local.fit) || local.fit$iter >= local.fit$control$maxiter){ 
      used_N <- used_N - 1
      next
    }
    # compute Q3 and aQ3
    local.q3 <- tryCatch(TAM::tam.Q3(local.fit), error = function(e) NULL)
    
    # check that it was succesfull
    if (is.null(local.q3) || ncol(local.q3$Q3.matr) != length(i.names)){
      used_N <- used_N - 1
      next
    } 
    u <- upper.tri(local.q3$Q3.matr)
    if (!all(is.finite(local.q3$Q3.matr[u])) ||
        !all(is.finite(local.q3$aQ3.matr[u]))){
      used_N <- used_N - 1
      next
    }
    local.cutoff <- bootstrap_Q3_cutoff(local.fit, local.data, nboot, alpha)
    local.boot.attempted <- local.boot.attempted + nboot
    local.boot.successful <- local.boot.successful + local.cutoff["n.success"]
    if (!all(is.finite(local.cutoff[c("Q3", "aQ3")]))){
      used_N <- used_N - 1
      next
    }
    print("so far so good")
    #### Local FP, TP, FN, FP, FWE_count and FDP ####
    ## Q3
    local.FP.q3 <- sum((local.q3$Q3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > local.cutoff["Q3"])
    local.TN.q3 <- 9 - local.FP.q3
    
    
    local.TP.q3 <- as.numeric((local.q3$Q3.matr[u])[true.ld.cell.after.uppertri.tranformation] > local.cutoff["Q3"])
    local.FN.q3 <- 1-local.TP.q3
    
    FWE_count.q3 <- FWE_count.q3 + as.numeric(local.FP.q3>0)
    FDP_sum.q3 <- FDP_sum.q3 + local.FP.q3/(max(local.TP.q3+local.FP.q3, 1))
    
    print("so far so good 1")
    # update overall stats
    FP.q3 <- sum(FP.q3, local.FP.q3)
    TN.q3 <- sum(TN.q3, local.TN.q3)
    TP.q3 <- sum(TP.q3, local.TP.q3)
    FN.q3 <- sum(FN.q3, local.FN.q3)
    
    print("so far so good 2")
    ## aQ3
    local.FP.aq3 <- sum((local.q3$aQ3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > local.cutoff["aQ3"])
    local.TN.aq3 <- 9 - local.FP.aq3
    
    local.TP.aq3 <- as.numeric((local.q3$aQ3.matr[u])[true.ld.cell.after.uppertri.tranformation] > local.cutoff["aQ3"])
    local.FN.aq3 <- 1-local.TP.aq3
    
    FWE_count.aq3 <- FWE_count.aq3 + as.numeric(local.FP.aq3>0)
    FDP_sum.aq3 <- FDP_sum.aq3 + local.FP.aq3/(max(local.TP.aq3+local.FP.aq3, 1))
    print("so far so good 3") 
    # update overall stats
    FP.aq3 <- sum(FP.aq3, local.FP.aq3)
    TN.aq3 <- sum(TN.aq3, local.TN.aq3)
    TP.aq3 <- sum(TP.aq3, local.TP.aq3)
    FN.aq3 <- sum(FN.aq3, local.FN.aq3)
  }
  print("almost there")
  # Q3
  per_test_type1err.q3 <- FP.q3/(used_N*9)
  FWER.q3 <- FWE_count.q3/used_N
  FDR.q3 <- FDP_sum.q3/used_N
  # aQ3
  per_test_type1err.aq3 <- FP.aq3/(used_N*9)
  FWER.aq3 <- FWE_count.aq3/used_N
  FDR.aq3 <- FDP_sum.aq3/used_N
  print("so close")
  # update dataframe results
  # Q3
  local.res.q3 <- data.frame(n = local.n,
                             planned_N = planned_N,
                             used_N = used_N,
                             n_boot.attempted = local.boot.attempted,
                             n_boot.successful= local.boot.successful,
                             TP = TP.q3,
                             FP = FP.q3,
                             TN = TN.q3,
                             FN = FN.q3,
                             FDR = FDR.q3,
                             per_test_typ1err = per_test_type1err.q3,
                             FWER = FWER.q3)
  # aQ3
  local.res.aq3 <- data.frame(n = local.n,
                              planned_N = planned_N,
                              used_N = used_N,
                              n_boot.attempted = local.boot.attempted,
                              n_boot.successful= local.boot.successful,
                              TP = TP.aq3,
                              FP = FP.aq3,
                              TN = TN.aq3,
                              FN = FN.aq3,
                              FDR = FDR.aq3,
                              per_test_typ1err = per_test_type1err.aq3,
                              FWER = FWER.aq3)
  #update full res df's
  res1.Q3 <- rbind(res1.Q3, local.res.q3)
  res1.aQ3 <- rbind(res1.aQ3, local.res.aq3)
}
res1.Q3
res1.Q3$type2err <- res1.Q3$FN/res1.Q3$used_N
res1.Q3$power <- 1-res1.Q3$type2err
res1.Q3$method <- rep("Q3", 5)
res1.Q3$LD_type <- rep("loglinear", 5)
res1.Q3

res1.aQ3
res1.aQ3$type2err <- res1.aQ3$FN/res1.aQ3$used_N
res1.aQ3$power <- 1-res1.aQ3$type2err
res1.aQ3$method <- rep("aQ3", 5)
res1.aQ3$LD_type <- rep("loglinear", 5)
res1.aQ3

all.res1 <- rbind(res1.Q3, res1.aQ3)
res1.filename <- "Q3_aQ3_ld_strength_0.5_results.rds"
saveRDS(all.res1, file.path(p2s, res1.filename))

###################################################
###################################################
# strength = 1
res2.Q3 <- data.frame(n = numeric(),
                      planned_N = numeric(),
                      used_N = numeric(),
                      n_boot.attempted = numeric(),
                      n_boot.successful = numeric(),
                      TP = numeric(),
                      FP = numeric(),
                      TN = numeric(),
                      FN = numeric(),
                      FDR = numeric(),
                      per_test_typ1err = numeric(),
                      FWER = numeric())

res2.aQ3 <- data.frame(n = numeric(),
                       planned_N = numeric(),
                       used_N = numeric(),
                       n_boot.attempted = numeric(),
                       n_boot.successful = numeric(),
                       TP = numeric(),
                       FP = numeric(),
                       TN = numeric(),
                       FN = numeric(),
                       FDR = numeric(),
                       per_test_typ1err = numeric(),
                       FWER = numeric())

# i <- 1
# j <- 1
for (i in seq_along(all.data2)){
  print(paste("testing datasets with n= ", n[i]))
  
  local.data.list <- all.data2[[i]]
  ld.strength <- 0.5
  TN.q3 <- 0
  TP.q3 <- 0
  FN.q3 <- 0
  FP.q3 <- 0
  FWE_count.q3 <- 0
  FDP_sum.q3 <- 0
  
  TN.aq3 <- 0
  TP.aq3 <- 0
  FN.aq3 <- 0
  FP.aq3 <- 0
  FWE_count.aq3 <- 0
  FDP_sum.aq3 <- 0
  
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  local.boot.attempted <- 0
  local.boot.successful <- 0
  
  for (j in seq_along(local.data.list)){
    if (j %% 50 ==0){
      print(paste("inner loop at round ", j))
    }
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    local.fit <- tryCatch(TAM::tam.mml(
      resp = local.data[, i.names],
      irtmodel = "PCM",
      formulaY = ~ Koen + Alder,
      dataY = local.data,
      verbose = FALSE
    ), error = function(e) NULL)
    if (is.null(local.fit) || local.fit$iter >= local.fit$control$maxiter){ 
      used_N <- used_N - 1
      next
    }
    # compute Q3 and aQ3
    local.q3 <- tryCatch(TAM::tam.Q3(local.fit), error = function(e) NULL)
    
    # check that it was succesfull
    if (is.null(local.q3) || ncol(local.q3$Q3.matr) != length(i.names)){
      used_N <- used_N - 1
      next
    } 
    u <- upper.tri(local.q3$Q3.matr)
    if (!all(is.finite(local.q3$Q3.matr[u])) ||
        !all(is.finite(local.q3$aQ3.matr[u]))){
      used_N <- used_N - 1
      next
    }
    local.cutoff <- bootstrap_Q3_cutoff(local.fit, local.data, nboot, alpha)
    local.boot.attempted <- local.boot.attempted + nboot
    local.boot.successful <- local.boot.successful + local.cutoff["n.success"]
    if (!all(is.finite(local.cutoff[c("Q3", "aQ3")]))){
      used_N <- used_N - 1
      next
    }
    #### Local FP, TP, FN, FP, FWE_count and FDP ####
    ## Q3
    local.FP.q3 <- sum((local.q3$Q3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > local.cutoff["Q3"])
    local.TN.q3 <- 9 - local.FP.q3
    
    
    local.TP.q3 <- as.numeric((local.q3$Q3.matr[u])[true.ld.cell.after.uppertri.tranformation] > local.cutoff["Q3"])
    local.FN.q3 <- 1-local.TP.q3
    
    FWE_count.q3 <- FWE_count.q3 + as.numeric(local.FP.q3>0)
    FDP_sum.q3 <- FDP_sum.q3 + local.FP.q3/(max(local.TP.q3+local.FP.q3, 1))
    
    # update overall stats
    FP.q3 <- sum(FP.q3, local.FP.q3)
    TN.q3 <- sum(TN.q3, local.TN.q3)
    TP.q3 <- sum(TP.q3, local.TP.q3)
    FN.q3 <- sum(FN.q3, local.FN.q3)
    
    ## aQ3
    local.FP.aq3 <- sum((local.q3$aQ3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > local.cutoff["aQ3"])
    local.TN.aq3 <- 9 - local.FP.aq3
    
    local.TP.aq3 <- as.numeric((local.q3$aQ3.matr[u])[true.ld.cell.after.uppertri.tranformation] > local.cutoff["aQ3"])
    local.FN.aq3 <- 1-local.TP.aq3
    
    FWE_count.aq3 <- FWE_count.aq3 + as.numeric(local.FP.aq3>0)
    FDP_sum.aq3 <- FDP_sum.aq3 + local.FP.aq3/(max(local.TP.aq3+local.FP.aq3, 1))
    
    # update overall stats
    FP.aq3 <- sum(FP.aq3, local.FP.aq3)
    TN.aq3 <- sum(TN.aq3, local.TN.aq3)
    TP.aq3 <- sum(TP.aq3, local.TP.aq3)
    FN.aq3 <- sum(FN.aq3, local.FN.aq3)
  }
  # Q3
  per_test_type1err.q3 <- FP.q3/(used_N*9)
  FWER.q3 <- FWE_count.q3/used_N
  FDR.q3 <- FDP_sum.q3/used_N
  # aQ3
  per_test_type1err.aq3 <- FP.aq3/(used_N*9)
  FWER.aq3 <- FWE_count.aq3/used_N
  FDR.aq3 <- FDP_sum.aq3/used_N
  
  # update dataframe results
  # Q3
  local.res.q3 <- data.frame(n = local.n,
                             planned_N = planned_N,
                             used_N = used_N,
                             n_boot.attempted = local.boot.attempted,
                             n_boot.successful= local.boot.successful,
                             TP = TP.q3,
                             FP = FP.q3,
                             TN = TN.q3,
                             FN = FN.q3,
                             FDR = FDR.q3,
                             per_test_typ1err = per_test_type1err.q3,
                             FWER = FWER.q3)
  # aQ3
  local.res.aq3 <- data.frame(n = local.n,
                              planned_N = planned_N,
                              used_N = used_N,
                              n_boot.attempted = local.boot.attempted,
                              n_boot.successful= local.boot.successful,
                              TP = TP.aq3,
                              FP = FP.aq3,
                              TN = TN.aq3,
                              FN = FN.aq3,
                              FDR = FDR.aq3,
                              per_test_typ1err = per_test_type1err.aq3,
                              FWER = FWER.aq3)
  #update full res df's
  res2.Q3 <- rbind(res2.Q3, local.res.q3)
  res2.aQ3 <- rbind(res2.aQ3, local.res.aq3)
}
res2.Q3
res2.Q3$type2err <- res2.Q3$FN/res2.Q3$used_N
res2.Q3$power <- 1-res2.Q3$type2err
res2.Q3$method <- rep("Q3", 5)
res2.Q3$LD_type <- rep("loglinear", 5)
res2.Q3

res2.aQ3
res2.aQ3$type2err <- res2.aQ3$FN/res2.aQ3$used_N
res2.aQ3$power <- 1-res2.aQ3$type2err
res2.aQ3$method <- rep("aQ3", 5)
res2.aQ3$LD_type <- rep("loglinear", 5)
res2.aQ3

all.res2 <- rbind(res2.Q3, res2.aQ3)
res2.filename <- "Q3_aQ3_ld_strength_1_results.rds"
saveRDS(all.res2, file.path(p2s, res2.filename))

###################################################
###################################################
# strength = 1.5
res3.Q3 <- data.frame(n = numeric(),
                      planned_N = numeric(),
                      used_N = numeric(),
                      n_boot.attempted = numeric(),
                      n_boot.successful = numeric(),
                      TP = numeric(),
                      FP = numeric(),
                      TN = numeric(),
                      FN = numeric(),
                      FDR = numeric(),
                      per_test_typ1err = numeric(),
                      FWER = numeric())

res3.aQ3 <- data.frame(n = numeric(),
                       planned_N = numeric(),
                       used_N = numeric(),
                       n_boot.attempted = numeric(),
                       n_boot.successful = numeric(),
                       TP = numeric(),
                       FP = numeric(),
                       TN = numeric(),
                       FN = numeric(),
                       FDR = numeric(),
                       per_test_typ1err = numeric(),
                       FWER = numeric())

# i <- 1
# j <- 1
for (i in seq_along(all.data3)){
  print(paste("testing datasets with n= ", n[i]))
  
  local.data.list <- all.data3[[i]]
  ld.strength <- 1.5
  TN.q3 <- 0
  TP.q3 <- 0
  FN.q3 <- 0
  FP.q3 <- 0
  FWE_count.q3 <- 0
  FDP_sum.q3 <- 0
  
  TN.aq3 <- 0
  TP.aq3 <- 0
  FN.aq3 <- 0
  FP.aq3 <- 0
  FWE_count.aq3 <- 0
  FDP_sum.aq3 <- 0
  
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  local.boot.attempted <- 0
  local.boot.successful <- 0
  
  for (j in seq_along(local.data.list)){
    if (j %% 50 ==0){
      print(paste("inner loop at round ", j))
    }
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    local.fit <- tryCatch(TAM::tam.mml(
      resp = local.data[, i.names],
      irtmodel = "PCM",
      formulaY = ~ Koen + Alder,
      dataY = local.data,
      verbose = FALSE
    ), error = function(e) NULL)
    if (is.null(local.fit) || local.fit$iter >= local.fit$control$maxiter){ 
      used_N <- used_N - 1
      next
    }
    # compute Q3 and aQ3
    local.q3 <- tryCatch(TAM::tam.Q3(local.fit), error = function(e) NULL)
    
    # check that it was succesfull
    if (is.null(local.q3) || ncol(local.q3$Q3.matr) != length(i.names)){
      used_N <- used_N - 1
      next
    } 
    u <- upper.tri(local.q3$Q3.matr)
    if (!all(is.finite(local.q3$Q3.matr[u])) ||
        !all(is.finite(local.q3$aQ3.matr[u]))){
      used_N <- used_N - 1
      next
    }
    local.cutoff <- bootstrap_Q3_cutoff(local.fit, local.data, nboot, alpha)
    local.boot.attempted <- local.boot.attempted + nboot
    local.boot.successful <- local.boot.successful + local.cutoff["n.success"]
    if (!all(is.finite(local.cutoff[c("Q3", "aQ3")]))){
      used_N <- used_N - 1
      next
    }
    #### Local FP, TP, FN, FP, FWE_count and FDP ####
    ## Q3
    local.FP.q3 <- sum((local.q3$Q3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > local.cutoff["Q3"])
    local.TN.q3 <- 9 - local.FP.q3
    
    
    local.TP.q3 <- as.numeric((local.q3$Q3.matr[u])[true.ld.cell.after.uppertri.tranformation] > local.cutoff["Q3"])
    local.FN.q3 <- 1-local.TP.q3
    
    FWE_count.q3 <- FWE_count.q3 + as.numeric(local.FP.q3>0)
    FDP_sum.q3 <- FDP_sum.q3 + local.FP.q3/(max(local.TP.q3+local.FP.q3, 1))
    
    # update overall stats
    FP.q3 <- sum(FP.q3, local.FP.q3)
    TN.q3 <- sum(TN.q3, local.TN.q3)
    TP.q3 <- sum(TP.q3, local.TP.q3)
    FN.q3 <- sum(FN.q3, local.FN.q3)
    
    ## aQ3
    local.FP.aq3 <- sum((local.q3$aQ3.matr[u])[-true.ld.cell.after.uppertri.tranformation] > local.cutoff["aQ3"])
    local.TN.aq3 <- 9 - local.FP.aq3
    
    local.TP.aq3 <- as.numeric((local.q3$aQ3.matr[u])[true.ld.cell.after.uppertri.tranformation] > local.cutoff["aQ3"])
    local.FN.aq3 <- 1-local.TP.aq3
    
    FWE_count.aq3 <- FWE_count.aq3 + as.numeric(local.FP.aq3>0)
    FDP_sum.aq3 <- FDP_sum.aq3 + local.FP.aq3/(max(local.TP.aq3+local.FP.aq3, 1))
    
    # update overall stats
    FP.aq3 <- sum(FP.aq3, local.FP.aq3)
    TN.aq3 <- sum(TN.aq3, local.TN.aq3)
    TP.aq3 <- sum(TP.aq3, local.TP.aq3)
    FN.aq3 <- sum(FN.aq3, local.FN.aq3)
  }
  # Q3
  per_test_type1err.q3 <- FP.q3/(used_N*9)
  FWER.q3 <- FWE_count.q3/used_N
  FDR.q3 <- FDP_sum.q3/used_N
  # aQ3
  per_test_type1err.aq3 <- FP.aq3/(used_N*9)
  FWER.aq3 <- FWE_count.aq3/used_N
  FDR.aq3 <- FDP_sum.aq3/used_N
  
  # update dataframe results
  # Q3
  local.res.q3 <- data.frame(n = local.n,
                             planned_N = planned_N,
                             used_N = used_N,
                             n_boot.attempted = local.boot.attempted,
                             n_boot.successful= local.boot.successful,
                             TP = TP.q3,
                             FP = FP.q3,
                             TN = TN.q3,
                             FN = FN.q3,
                             FDR = FDR.q3,
                             per_test_typ1err = per_test_type1err.q3,
                             FWER = FWER.q3)
  # aQ3
  local.res.aq3 <- data.frame(n = local.n,
                              planned_N = planned_N,
                              used_N = used_N,
                              n_boot.attempted = local.boot.attempted,
                              n_boot.successful= local.boot.successful,
                              TP = TP.aq3,
                              FP = FP.aq3,
                              TN = TN.aq3,
                              FN = FN.aq3,
                              FDR = FDR.aq3,
                              per_test_typ1err = per_test_type1err.aq3,
                              FWER = FWER.aq3)
  #update full res df's
  res3.Q3 <- rbind(res3.Q3, local.res.q3)
  res3.aQ3 <- rbind(res3.aQ3, local.res.aq3)
}
res3.Q3
res3.Q3$type2err <- res3.Q3$FN/res3.Q3$used_N
res3.Q3$power <- 1-res3.Q3$type2err
res3.Q3$method <- rep("Q3", 5)
res3.Q3$LD_type <- rep("loglinear", 5)
res3.Q3

res3.aQ3
res3.aQ3$type2err <- res3.aQ3$FN/res3.aQ3$used_N
res3.aQ3$power <- 1-res3.aQ3$type2err
res3.aQ3$method <- rep("aQ3", 5)
res3.aQ3$LD_type <- rep("loglinear", 5)
res3.aQ3

all.res3 <- rbind(res3.Q3, res3.aQ3)
res3.filename <- "Q3_aQ3_ld_strength_1.5_results.rds"
saveRDS(all.res3, file.path(p2s, res3.filename))

###################################################
################# stack the results #################
###################################################
res.all.Q3 <- rbind(res1.Q3, res2.Q3, res3.Q3)
res.all.Q3

res.all.aQ3 <- rbind(res1.aQ3, res2.aQ3, res3.aQ3)

q3.filename <- "Yen_Q3_all_stregnths_power_t2e.rds"
aq3.filename <- "Yen_aQ3_all_stregnths_power_t2e.rds"

saveRDS(res.all.Q3, file.path(p2s, q3.filename))
saveRDS(res.all.aQ3, file.path(p2s, aq3.filename))
