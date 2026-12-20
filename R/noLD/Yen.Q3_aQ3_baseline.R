#############################################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 23/10-2026
## Purpose: Load simulated datasets and investigate
##          Type I error for partial gamma, Q3 and aQ3
#############################################
## Last Changed: 25/10-2026
## By: 
#############################################

##### Packages #####
library("TAM")
library("iarm")
library("eRm")

###################################
########## Load datasets ##########
###################################
p2p <- "../.."
p2d <- "data/simulated_data/s_emotion_sim_CML_NO_LD"
n <- c(100, 250, 500, 750, 1000)
specific.folder <- paste("n", n, "_obs", sep = "")
N <- 1000
seed <- 777
ld.mech <- "none" # saved no-LD filenames end in "none_noLD.rds"
sim.files <- setNames(vector("list", length(n)), specific.folder)
all.data <- setNames(vector("list", length(n)), specific.folder)
i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
alpha <- 0.05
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

###########################################################
###########################################################
######################  Yen's Q3   ########################
###########################################################
###########################################################
nboot <- 399 # attempted bootstrap datasets per analysed dataset
# Full run: 5 * 1000 * 399 = 4,995,000 bootstrap refits.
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
    theta.b <- matrix(rnorm(nrow(dat), mean = theta.mu, sd = theta.sigma))
    items.b <- unclass(TAM::IRT.simulate(fit, theta = theta.b))
    colnames(items.b) <- i.names
    if (b == 10){
      print(b)
    } else if (b == 50){
      print(b)
    } else if (b == 100){
      print(b)
    } else if (b == 200){
      print(b)
    } else if (b == 300){
      print(b)
    }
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

#############################################
########## Q3 and aQ3 Type I error ###########
#############################################

type1err.Q3 <- numeric(length(all.data))
type1err.aQ3 <- numeric(length(all.data))
false.positives.Q3 <- numeric(length(all.data))
false.positives.aQ3 <- numeric(length(all.data))
datasets.tested <- numeric(length(all.data))
bootstrap.attempted <- numeric(length(all.data))
bootstrap.successful <- numeric(length(all.data))

for (i in seq_along(all.data)){
  print(paste("Q3 loop number: ", i))
  local.data.list <- all.data[[i]]
  local.type1err.Q3 <- 0
  local.type1err.aQ3 <- 0
  local.fp.Q3 <- 0
  local.fp.aQ3 <- 0
  local.tested <- 0
  local.boot.attempted <- 0
  local.boot.successful <- 0
  
  for (j in seq_along(local.data.list)){
    print(paste("n_obs=", n[i], "dataset=", j))
    local.data <- local.data.list[[j]]
    local.fit <- tryCatch(TAM::tam.mml(
      resp = local.data[, i.names],
      irtmodel = "PCM",
      formulaY = ~ Koen + Alder,
      dataY = local.data,
      verbose = FALSE
    ), error = function(e) NULL)
    if (is.null(local.fit) || local.fit$iter >= local.fit$control$maxiter) next
    
    local.q3 <- tryCatch(TAM::tam.Q3(local.fit), error = function(e) NULL)
    if (is.null(local.q3) || ncol(local.q3$Q3.matr) != length(i.names)) next
    u <- upper.tri(local.q3$Q3.matr)
    if (!all(is.finite(local.q3$Q3.matr[u])) ||
        !all(is.finite(local.q3$aQ3.matr[u]))) next
    
    local.cutoff <- bootstrap_Q3_cutoff(local.fit, local.data, nboot, alpha)
    local.boot.attempted <- local.boot.attempted + nboot
    local.boot.successful <- local.boot.successful + local.cutoff["n.success"]
    if (!all(is.finite(local.cutoff[c("Q3", "aQ3")]))) next
    
    local.tested <- local.tested + 1
    fp.Q3 <- sum(local.q3$Q3.matr[u] > local.cutoff["Q3"])
    fp.aQ3 <- sum(local.q3$aQ3.matr[u] > local.cutoff["aQ3"])
    local.fp.Q3 <- local.fp.Q3 + fp.Q3
    local.fp.aQ3 <- local.fp.aQ3 + fp.aQ3
    local.type1err.Q3 <- local.type1err.Q3 + (fp.Q3 > 0)
    local.type1err.aQ3 <- local.type1err.aQ3 + (fp.aQ3 > 0)
    
    if (j == 1 || j %% 100 == 0){
      print(paste("Q3: n =", n[i], "dataset", j, "of", length(local.data.list)))
    }
  }
  type1err.Q3[i] <- local.type1err.Q3
  type1err.aQ3[i] <- local.type1err.aQ3
  false.positives.Q3[i] <- local.fp.Q3
  false.positives.aQ3[i] <- local.fp.aQ3
  datasets.tested[i] <- local.tested
  bootstrap.attempted[i] <- local.boot.attempted
  bootstrap.successful[i] <- local.boot.successful
}



q3.results <- data.frame(
  n = rep(n, 2),
  type_1_err = c(type1err.Q3, type1err.aQ3),
  datasets_tested = rep(datasets.tested, 2),
  datasets_skipped = rep(lengths(all.data) - datasets.tested, 2),
  bootstrap_attempted = rep(bootstrap.attempted, 2),
  bootstrap_successful = rep(bootstrap.successful, 2),
  bootstrap_skipped = rep(bootstrap.attempted - bootstrap.successful, 2),
  method = rep(c("Q3", "aQ3"), each = length(n)),
  LD = "none",
  alpha = alpha,
  nboot = nboot
)

# FWER counts datasets with at least one false positive.
q3.results$FWER <- ifelse(q3.results$datasets_tested > 0,
                          q3.results$type_1_err / q3.results$datasets_tested,
                          NA_real_)

# Per-test Type I error counts all false positives at the same bootstrap cutoffs.
q3.results$false_positive_pairs <- c(false.positives.Q3, false.positives.aQ3)
q3.results$pairs_tested <- q3.results$datasets_tested * choose(length(i.names), 2)
q3.results$per_test_type1err <- ifelse(q3.results$pairs_tested > 0,
                                      q3.results$false_positive_pairs / q3.results$pairs_tested,
                                      NA_real_)
q3.results <- q3.results[, -2]
# print(q3.results)
p2s <- file.path(p2p, "results/noLD")
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
saveRDS(q3.results, file.path(p2s, "Q3.noLD.results.rds"))
