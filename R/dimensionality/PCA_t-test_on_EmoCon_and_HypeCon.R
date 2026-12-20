#############################################
## Project: Thesis
## Author:  Sebastian Kvist
## Created: 7/12-2026
## Purpose: PCA/t-test on con+emo and con+hype
#############################################
## Last Changed: 7/12 2026
## By:          Sebastian Kvist
#############################################
##### Packages #####
# library("TAM")
library(eRm)
####################

##### Settings #####
N <- 1000
n <- c(100, 250, 500, 750, 1000)
p2p <- "../.."
p2d_n.friends <- "data/simulated_data/dimensionality_test_data/sampling_with_replacement_data/multi_dim_emo_and_con/"
p2d_friends <- "data/simulated_data/dimensionality_test_data/sampling_with_replacement_data/one_dim_con_and_hype_10_items"
specific.folder <- paste("n_obs_", n, sep="")

emotion.items <- c("somatic", "worries", "unhappy", "clingy", "afraid")
conduct.items <- c("tantrum", "obeys", "fights", "lies", "steals")
hyper.items <- c("restles", "fidgety", "distrac", "reflect", "attends")

##### Load data ##### 
## con + hype
sim.files1 <- setNames(vector("list", length(n)), specific.folder)
all.data_friends <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files1[[i]] <- file.path(
    p2p, p2d_friends, specific.folder[i],
    paste("s_con_and_hype_resampled_data_n_obs_", n[i], "_rep_", seq_len(N), ".rds", sep="")
  )
  
  # Each sample-size sublist contains the N loaded data frames.
  all.data_friends[[i]] <- lapply(sim.files1[[i]], function(file){
    dat <- readRDS(file)
    items <- setdiff(names(dat), c("Koen", "Alder"))
    dat[items] <- lapply(dat[items], as.integer)
    dat
  })
  names(all.data_friends[[i]]) <- sprintf("rep%03d", seq_len(N))
  message("Loaded ", N, " datasets with ", n[i], " observations each.")
}

### emo + con
sim.files2 <- setNames(vector("list", length(n)), specific.folder)
all.data_n.friends <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files2[[i]] <- file.path(
    p2p, p2d_n.friends, specific.folder[i],
    paste("s_emo_and_con_resampled_data_n_obs_", n[i], "_rep_", seq_len(N), ".rds", sep="")
  )
  
  # Each sample-size sublist contains the N loaded data frames.
  all.data_n.friends[[i]] <- lapply(sim.files2[[i]], function(file){
    dat <- readRDS(file)
    items <- setdiff(names(dat), c("Koen", "Alder"))
    dat[items] <- lapply(dat[items], as.integer)
    dat
  })
  names(all.data_n.friends[[i]]) <- sprintf("rep%03d", seq_len(N))
  message("Loaded ", N, " datasets with ", n[i], " observations each.")
}
############
## one run on conduct + hyper 
# obeys, reflect and attends are reversed scored and should be re-mapped before analyzing 
one <- all.data_friends[[1]][[11]]
# consider item responses
X <- one[,c(hyper.items, conduct.items)]
X$obeys <- 2-X$obeys
X$reflect <- 2 - X$reflect
X$attends <- 2-X$attends 
# fit entire data to PCM
mod <- eRm::PCM(X)
# get person params
person.p <- eRm::person.parameter(mod)
# get standardized residuals
model_residuals <- residuals(person.p)
# PCA transform standardized res
pca.res <- prcomp(model_residuals)
# get first principal component
pc1 <- as.matrix(pca.res$x)[,1]
# compute loadings 
loadings <- cor(model_residuals, pc1)
# Form item subsets A and B
rownames(loadings)
A.id <- which(loadings>0.3)
A <- row.names(loadings)[A.id]
B.id <- which(-0.3 > loadings)
B <- row.names(loadings)[B.id]
# fit PCM to the two subsets 
A.model <- PCM(X[,A])
B.model <- PCM(X[,B])
## get person params 
A.pp <- person.parameter(A.model)
B.pp <- person.parameter(B.model)
# get person params and SE estiamtes
A.person.p <- A.pp$theta.table[,1]
B.person.p <- B.pp$theta.table[,1]
A.person.p.se <- unname(unlist(A.pp$theta.table[,2]))
B.person.p.se <-unname(unlist(B.pp$theta.table[,2]))

# hmmm... something about putting the persons params on the same scale/origin..
## Idea: take item locations from all three models (full, and the two sub)
## compute the mean shift between the full models item locations and the sub models 
## add this shift to the person parameters of the sub models
## Ask Karl?! 
####### update: Karl says this does make sense !! ########

thres.full <- thresholds(mod)
loc.full <- thres.full$threshtable[[1]][,1]

thres.A <- thresholds(A.model)
loc.A <- thres.A$threshtable[[1]][,1]
shift.A <- mean(loc.full[A] - loc.A)

thres.B <- thresholds(B.model)
loc.B <- thres.B$threshtable[[1]][,1]
shift.B <- mean(loc.full[B] - loc.B)

A.person.p <- A.person.p + shift.A
B.person.p <- B.person.p + shift.B


# Exclude people with minimum/maximum scores on either subset
score.A <- rowSums(X[, A])
score.B <- rowSums(X[, B])
max.scores <- apply(X, 2, max)
# sum(max.scores[A])
valid <- score.A > 0 & score.A < sum(max.scores[A]) &
  score.B > 0 & score.B < sum(max.scores[B]) &
  is.finite(A.person.p) & is.finite(B.person.p) &
  is.finite(A.person.p.se ) & is.finite(B.person.p.se )

# compute t-stats for each person
t.stats <- (A.person.p - B.person.p) / sqrt(A.person.p.se**2 + B.person.p.se**2)
length(A.person.p)
length(B.person.p)
length(A.person.p.se)
length(B.person.p.se)
# drop t-tests for personos with max/min scores in their respective subsets.
t.stats[!valid] <- NA
# Two-sided significance at 5%: |t| > 1.96
significant <- abs(t.stats) > qnorm(0.975)

# Calculate the significant proportion and 95% binomial CI
n.tested <- sum(!is.na(t.stats))
print(n.tested)
n.significant <- sum(significant, na.rm = TRUE)

proportion <- n.significant / n.tested

CI <- binom.test(
  n.significant, n.tested, conf.level = 0.95
)$conf.int

# results
one.dim.n100.res <- data.frame(
  n_tested = n.tested,
  n_excluded = nrow(one) - n.tested,
  n_significant = n.significant,
  proportion_significant = proportion,
  CI_lower = CI[1],
  CI_upper = CI[2],
  lower_bound_above_5pct = CI[1] > 0.05
)
one.dim.n100.res

# legacy.res <- one.dim.n100.res
# legacy.res



################ Above workflow looped for emo+con subscale (not friends)
alpha <- 0.05

# all.data_n.friends 
# names(all.data_n.friends [[1]][[1]]) 
# [1] "Koen"    "Alder"   "somatic" "worries" "unhappy" "clingy"  "afraid"  "tantrum" "obeys"   "fights"  "lies"   
# [12] "steals" 
emotion.items <- c("somatic", "worries", "unhappy", "clingy", "afraid")
conduct.items <- c("tantrum", "obeys", "fights", "lies", "steals")
emo_con_items <- c(emotion.items, conduct.items)
# obeys is reversed scored and should be re-mapped before analyzing 

res <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  failure_percentage = numeric(),
                  failure_count_sparse_subsets = numeric(),
                  rejection_rate = numeric(), # how often we reject the null
                  non_rejection_rate = numeric() # how often we FAIL to reject the null
)

for (i in seq_along(all.data_n.friends)){
  print(paste("examining items with n=", n[i]))
  local.list <- all.data_n.friends[[i]]
  local.n <- n[i]
  planned_N <- length(local.list)
  failure_count <- 0
  failure_count_sparse_subsets <- 0
  rejection_count <- 0
  non_rejection_count <- 0
  
  for (j in seq_along(local.list)){
    if (j %% 100 == 0){
      print(paste("inner loop at iteration ", j))
    }
    run.error <- tryCatch({
      local.data <- local.list[[j]]
      X <- local.data[, emo_con_items]
      X$obeys <- 2 - X$obeys
      # fit full model
      mod <- eRm::PCM(X)
      if (!mod$convergence %in% c(1, 2)) {
        stop("Full PCM convergence check failed")
      }
      
      if (ncol(mod$X) != ncol(X)) {
        stop("Full PCM dropped an item")
      }
      # get pp
      person.p <- eRm::person.parameter(mod)
      # get standardized residuals
      model_residuals <- residuals(person.p)
      # PCA transform standardized res
      pca.res <- prcomp(model_residuals)
      # get first principal component
      pc1 <- as.matrix(pca.res$x)[,1]
      # compute loadings 
      loadings <- cor(model_residuals, pc1)
      # Form item subsets A and B
      # rownames(loadings)
      A.id <- which(loadings>0.3)
      A <- row.names(loadings)[A.id]
      B.id <- which(-0.3 > loadings)
      B <- row.names(loadings)[B.id]
      # if either of the two subscales contain less than 2 items we cannot fit a new
      # PCM hence we concider the test failed
      if (length(A)< 2 || length(B)< 2){
        failure_count <- failure_count + 1
        failure_count_sparse_subsets <- failure_count_sparse_subsets + 1
        next
      }
      # fit PCM to the two subsets 
      A.model <- PCM(X[,A])
      B.model <- PCM(X[,B])
      if (!all(c(A.model$convergence, B.model$convergence) %in% c(1, 2))) {
        stop("Subset PCM convergence check failed")
      }
      ## get person params 
      A.pp <- person.parameter(A.model)
      B.pp <- person.parameter(B.model)
      # get person params and SE estiamtes
      A.person.p <- A.pp$theta.table[,1]
      B.person.p <- B.pp$theta.table[,1]
      A.person.p.se <- unname(unlist(A.pp$theta.table[,2]))
      B.person.p.se <-unname(unlist(B.pp$theta.table[,2]))
      
      # Put the new person params on the same relative scale 
      thres.full <- thresholds(mod)
      loc.full <- thres.full$threshtable[[1]][,1]
      
      thres.A <- thresholds(A.model)
      loc.A <- thres.A$threshtable[[1]][,1]
      shift.A <- mean(loc.full[A] - loc.A)
      
      thres.B <- thresholds(B.model)
      loc.B <- thres.B$threshtable[[1]][,1]
      shift.B <- mean(loc.full[B] - loc.B)
      
      A.person.p <- A.person.p + shift.A
      B.person.p <- B.person.p + shift.B
      
      
      # Exclude people with minimum/maximum scores on either subset
      score.A <- rowSums(X[, A])
      score.B <- rowSums(X[, B])
      max.scores <- apply(X, 2, max)
      # sum(max.scores[A])
      valid <- score.A > 0 & score.A < sum(max.scores[A]) &
        score.B > 0 & score.B < sum(max.scores[B]) &
        is.finite(A.person.p) & is.finite(B.person.p) &
        is.finite(A.person.p.se ) & is.finite(B.person.p.se )
      valid <- valid & A.person.p.se > 0 & B.person.p.se > 0
      # compute t-stats for each person
      t.stats <- (A.person.p - B.person.p) / sqrt(A.person.p.se**2 + B.person.p.se**2)
  
      # drop t-tests for personos with max/min scores in their respective subsets.
      t.stats[!valid | !is.finite(t.stats)] <- NA
      # Two-sided significance at 5%: |t| > 1.96
      significant <- abs(t.stats) > qnorm(1 - alpha / 2)
      
      # Calculate the significant proportion and 95% binomial CI
      n.tested <- sum(!is.na(t.stats))
      if (n.tested == 0) {
        stop("No eligible persons")
      }
      # print(n.tested)
      n.significant <- sum(significant, na.rm = TRUE)
      
      proportion <- n.significant / n.tested
      
      CI <- binom.test(
        n.significant, n.tested, conf.level = 0.95
      )$conf.int
      
      # results
      one.df.res <- data.frame(
        n_tested = n.tested,
        n_excluded = nrow(X) - n.tested,
        n_significant = n.significant,
        proportion_significant = proportion,
        CI_lower = CI[1],
        CI_upper = CI[2],
        lower_bound_above_5pct = (CI[1] > alpha)
      )
      if (one.df.res$lower_bound_above_5pct && one.df.res$proportion_significant > 0.05){
        rejection_count <- rejection_count + 1
      } else {
        non_rejection_count <- non_rejection_count + 1
      }
      NULL  # No error: the replication completed successfully.
      
    }, error = function(e) conditionMessage(e))
    
    # Count failed analyses and continue to the next replication.
    if (!is.null(run.error)) {
      failure_count <- failure_count + 1
      message("n=", local.n, ", rep=", j, ": ", run.error)
    }
  }
  used_N <- rejection_count + non_rejection_count
  failure_count <- planned_N - used_N
  
  local.failure_percentage <- 100 * failure_count / planned_N
  
  local.rejection_rate <- if (used_N > 0) {
    rejection_count / used_N
  } else NA_real_
  
  local.non_rejection_rate <- if (used_N > 0) {
    non_rejection_count / used_N
  } else NA_real_
  
  local.res <- data.frame(n = local.n, 
                          planned_N = planned_N,
                          used_N = used_N,
                          failure_percentage = local.failure_percentage,
                          failure_count_sparse_subsets = failure_count_sparse_subsets,
                          rejection_rate = local.rejection_rate,
                          non_rejection_rate = local.non_rejection_rate)
  res <- rbind(res, local.res)
}
res
res.filename <- "PCA_t_test_con_emo_not_friends_with_sparse_subset_counter.rds"
p2s <- "results/multidim"
dir.create(file.path(p2p, p2s), recursive = TRUE, showWarnings = FALSE)
saveRDS(res, file.path(p2p, p2s, res.filename))


####### ####### ####### ####### ####### ####### 
####### ####### ####### ####### ####### ####### 
####### full loop for con + hype ####### 
hyper.items <- c("restles", "fidgety", "distrac", "reflect", "attends")
conduct.items <- c("tantrum", "obeys", "fights", "lies", "steals")
hype_con_items <- c(hyper.items, conduct.items)
# obeys, reflect and attends are reversed scored and should be re-mapped before analyzing 

res2 <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  failure_percentage = numeric(), 
                  rejection_rate = numeric(), # how often we reject the null
                  non_rejection_rate = numeric() # how often we FAIL to reject the null
)

for (i in seq_along(all.data_friends)){
  print(paste("examining items with n=", n[i]))
  local.list <- all.data_friends[[i]]
  local.n <- n[i]
  planned_N <- length(local.list)
  failure_count <- 0
  failure_count_sparse_subsets <- 0
  rejection_count <- 0
  non_rejection_count <- 0
  
  for (j in seq_along(local.list)){
    if (j %% 100 == 0){
      print(paste("inner loop at iteration ", j))
    }
    run.error <- tryCatch({
      local.data <- local.list[[j]]
      X <- local.data[, hype_con_items]
      X$obeys <- 2 - X$obeys
      X$reflect <- 2 - X$reflect
      X$attends <- 2 - X$attends
      
      # fit full model
      mod <- eRm::PCM(X)
      if (!mod$convergence %in% c(1, 2)) {
        stop("Full PCM convergence check failed")
      }
      
      if (ncol(mod$X) != ncol(X)) {
        stop("Full PCM dropped an item")
      }
      # get pp
      person.p <- eRm::person.parameter(mod)
      # get standardized residuals
      model_residuals <- residuals(person.p)
      # PCA transform standardized res
      pca.res <- prcomp(model_residuals)
      # get first principal component
      pc1 <- as.matrix(pca.res$x)[,1]
      # compute loadings 
      loadings <- cor(model_residuals, pc1)
      # Form item subsets A and B
      # rownames(loadings)
      A.id <- which(loadings>0.3)
      A <- row.names(loadings)[A.id]
      B.id <- which(-0.3 > loadings)
      B <- row.names(loadings)[B.id]
      # if either of the two subscales contain less than 2 items we cannot fit a new
      # PCM hence we concider the test failed
      if (length(A)< 2 || length(B)< 2){
        failure_count <- failure_count + 1
        failure_count_sparse_subsets <- failure_count_sparse_subsets + 1 
        next
      }
      # fit PCM to the two subsets 
      A.model <- PCM(X[,A])
      B.model <- PCM(X[,B])
      if (!all(c(A.model$convergence, B.model$convergence) %in% c(1, 2))) {
        stop("Subset PCM convergence check failed")
      }
      ## get person params 
      A.pp <- person.parameter(A.model)
      B.pp <- person.parameter(B.model)
      # get person params and SE estiamtes
      A.person.p <- A.pp$theta.table[,1]
      B.person.p <- B.pp$theta.table[,1]
      A.person.p.se <- unname(unlist(A.pp$theta.table[,2]))
      B.person.p.se <-unname(unlist(B.pp$theta.table[,2]))
      
      # put the person params on the same realteve scale
      thres.full <- thresholds(mod)
      loc.full <- thres.full$threshtable[[1]][,1]
      
      thres.A <- thresholds(A.model)
      loc.A <- thres.A$threshtable[[1]][,1]
      shift.A <- mean(loc.full[A] - loc.A)
      
      thres.B <- thresholds(B.model)
      loc.B <- thres.B$threshtable[[1]][,1]
      shift.B <- mean(loc.full[B] - loc.B)
      
      A.person.p <- A.person.p + shift.A
      B.person.p <- B.person.p + shift.B
      
      
      # Exclude people with minimum/maximum scores on either subset
      score.A <- rowSums(X[, A])
      score.B <- rowSums(X[, B])
      max.scores <- apply(X, 2, max)
      # sum(max.scores[A])
      valid <- score.A > 0 & score.A < sum(max.scores[A]) &
        score.B > 0 & score.B < sum(max.scores[B]) &
        is.finite(A.person.p) & is.finite(B.person.p) &
        is.finite(A.person.p.se ) & is.finite(B.person.p.se )
      valid <- valid & A.person.p.se > 0 & B.person.p.se > 0
      # compute t-stats for each person
      t.stats <- (A.person.p - B.person.p) / sqrt(A.person.p.se**2 + B.person.p.se**2)
      
      # drop t-tests for personos with max/min scores in their respective subsets.
      t.stats[!valid | !is.finite(t.stats)] <- NA
      # Two-sided significance at 5%: |t| > 1.96
      significant <- abs(t.stats) > qnorm(1 - alpha / 2)
      
      # Calculate the significant proportion and 95% binomial CI
      n.tested <- sum(!is.na(t.stats))
      if (n.tested == 0) {
        stop("No eligible persons")
      }
      # print(n.tested)
      n.significant <- sum(significant, na.rm = TRUE)
      
      proportion <- n.significant / n.tested
      
      CI <- binom.test(
        n.significant, n.tested, conf.level = 0.95
      )$conf.int
      
      # results
      one.df.res <- data.frame(
        n_tested = n.tested,
        n_excluded = nrow(X) - n.tested,
        n_significant = n.significant,
        proportion_significant = proportion,
        CI_lower = CI[1],
        CI_upper = CI[2],
        lower_bound_above_5pct = (CI[1] > alpha)
      )
      if (one.df.res$lower_bound_above_5pct && one.df.res$proportion_significant > 0.05){
        rejection_count <- rejection_count + 1
      } else {
        non_rejection_count <- non_rejection_count + 1
      }
      NULL  # No error: the replication completed successfully.
      
    }, error = function(e) conditionMessage(e))
    
    # Count failed analyses and continue to the next replication.
    if (!is.null(run.error)) {
      failure_count <- failure_count + 1
      message("n=", local.n, ", rep=", j, ": ", run.error)
    }
  }
  used_N <- rejection_count + non_rejection_count
  failure_count <- planned_N - used_N
  
  local.failure_percentage <- 100 * failure_count / planned_N
  
  local.rejection_rate <- if (used_N > 0) {
    rejection_count / used_N
  } else NA_real_
  
  local.non_rejection_rate <- if (used_N > 0) {
    non_rejection_count / used_N
  } else NA_real_
  
  local.res <- data.frame(n = local.n, 
                          planned_N = planned_N,
                          used_N = used_N,
                          failure_percentage = local.failure_percentage,
                          failure_count_sparse_subsets = failure_count_sparse_subsets,
                          rejection_rate = local.rejection_rate,
                          non_rejection_rate = local.non_rejection_rate)
  res2 <- rbind(res2, local.res)
}
res2
res.filename2 <- "PCA_t_test_hype_con_friends_with_sparse_subset_counter.rds"
p2s <- "results/multidim"
# dir.create(file.path(p2p, p2s))
saveRDS(res2, file.path(p2p, p2s, res.filename2))
