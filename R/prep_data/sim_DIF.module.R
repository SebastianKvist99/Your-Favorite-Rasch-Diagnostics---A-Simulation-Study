########################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 23/10-2026
## Purpose: Simulate s_emotion data using CML item parameter estimates. The simulated data should
##          exhibit loglinear DIF wrt item-cov pair both defined in the scirpt.
########################
## Last changed: 25/10-2026
## By: Sebastian Kvist
########################

###### Packages ######
library(eRm)
library(TAM)

###### Load Raw data ######
p2project <- "."
X <- readRDS(file.path(p2project, "data/Raw_data_splitted_into_subscales/s.emo_complete_cases_2026-10-17_.rds"))

i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
exo.vars <- c("Koen", "Alder")

# CML thresholds
pcm <- eRm::PCM(X[, i.names])
thresholds <- eRm::thresholds(pcm)$threshtable[[1]][i.names, -1]
xsi <- as.vector(t(as.matrix(thresholds)))

# Ability regression with thresholds fixed
fit <- TAM::tam.mml(
  resp = X[, i.names], irtmodel = "PCM",
  xsi.fixed = cbind(seq_along(xsi), xsi),
  beta.fixed = FALSE,
  formulaY = ~ Koen + Alder,
  dataY = X, verbose = FALSE
)

mu <- drop(fit$Y %*% fit$beta)
sigma <- sqrt(fit$variance[1, 1])


simulate_DIF <- function(n, dif_item_and_str, focal_grp) {
  
  delta <- setNames(numeric(length(i.names)), i.names)
  delta[names(dif_item_and_str)] <- dif_item_and_str
  
  # Resample covariates together and draw abilities
  rows <- sample.int(nrow(X), n, replace = TRUE)
  covariates <- X[rows, exo.vars, drop = FALSE]
  group <- as.integer(covariates$Koen == focal_grp)
  theta <- rnorm(n, mu[rows], sigma)
  
  responses <- matrix(0, n, length(i.names),
                      dimnames = list(NULL, i.names))
  
  for (j in seq_along(i.names)) {
    # Loglinear DIF is of the form: delta[j] * category * group
    logw <- outer(theta + group * delta[j], 0:2)
    logw <- sweep(logw, 2, fit$AXsi[j, ], "+")
    
    w <- exp(logw - apply(logw, 1, max))
    p <- w / rowSums(w)
    
    u <- runif(n)
    responses[, j] <- (u >= p[, 1]) +
      (u >= p[, 1] + p[, 2])
  }
  
  result <- cbind(covariates, as.data.frame(responses))
  rownames(result) <- NULL
  result
}


#### simulate data ####
## data settings
sample_sizes <- c(100, 250, 500, 750, 1000)
N <- 1000
seed <- 777



## DIF settings
focal <- "M"
dif <- c(somatic = 1.5)

## loop 
dif_strengths <- c(0.5, 1, 1.5)
dif_items <- names(dif)

out.dir <- file.path(p2project, "data/simulated_data/s_emotion_sim_CML_loglinear_DIF")
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

for (strength in dif_strengths) {
  current_dif <- setNames(rep(strength, length(dif_items)), dif_items)
  
  specific.folder <- paste0(
    "Koen-", focal, "_",
    paste(names(current_dif), current_dif, sep = "_", collapse = "__")
  )
  
  out.dir2 <- file.path(out.dir, specific.folder)
  dir.create(out.dir2, showWarnings = FALSE)
  set.seed(seed)
  
  for (n in sample_sizes) {
    specific.folder2 <- file.path(out.dir2, paste0("n", n, "_obs"))
    dir.create(specific.folder2, showWarnings = FALSE)
    
    for (r in seq_len(N)) {
      dat <- simulate_DIF(n = n, dif = current_dif, focal = focal)
      
      filename <- sprintf(
        "s.emo_sim_CML_n%d_rep%03d_seed%d_loglinear_DIF_noLD.rds",
        n, r, seed
      )
      
      attr(dat, "simulation") <- list(seed = seed, replication = r, dif.group = focal,
                                     dif.strength = current_dif, ld = "none", item.estimation = "CML")
      saveRDS(dat, file.path(specific.folder2, filename))
    }
    
    message("Saved ", N, " datasets: n = ", n,
            ", DIF strength = ", strength)
  }
}
