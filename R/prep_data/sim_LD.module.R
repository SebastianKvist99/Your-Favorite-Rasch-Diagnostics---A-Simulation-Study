########################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 19/10-2026
## Purpose: Simulate s_emotion data using CML item parameter estimates
## Item parameters: conditional maximum likelihood using eRm
## Latent regression: marginal maximum likelihood with CML items held fixed
########################
## Last changed: 22/10-2026
## By: Sebastian Kvist
########################

###### Packages ######
library(eRm)
library(TAM)

###### Load Raw data ######
p2d <- "data/Raw_data_splitted_into_subscales/"
file.name <- "s.emo_complete_cases_2026-10-17_.rds"
obs.data <- readRDS(file.path(p2d, file.name))
# head(obs.data)
# dim(obs.data)
i.names <- setdiff(names(obs.data), c("ID", "Koen", "Alder", "semotion"))
exo.names <- c("Koen", "Alder")

# 1. Estimate CML item thresholds
pcm <- eRm::PCM(obs.data[, i.names])
thresholds <- eRm::thresholds(pcm)$threshtable[[1]][i.names, -1]
xsi <- as.vector(t(as.matrix(thresholds)))

# 2. Fit the ability regression, keeping item thresholds fixed
fit <- TAM::tam.mml(
  resp = obs.data[, i.names],
  irtmodel = "PCM",
  xsi.fixed = cbind(seq_along(xsi), xsi),
  beta.fixed = FALSE,
  formulaY = ~ Koen + Alder,
  dataY = obs.data,
  verbose = FALSE
)

mu    <- drop(fit$Y %*% fit$beta)
sigma <- sqrt(fit$variance[1, 1])

# 3. Prepare all 3^5=243 response patterns and their PCM intercepts
patterns <- as.matrix(expand.grid(rep(list(0:2), length(i.names))))
colnames(patterns) <- i.names
scores <- rowSums(patterns)

base <- numeric(nrow(patterns))
for (j in seq_along(i.names)) {
  base <- base + fit$AXsi[j, patterns[, j] + 1]
}


#### simulate function
simulate_new_dataset <- function(n, pair, strength) {

  # Resample covariate rows together, then draw theta
  rows  <- sample.int(nrow(obs.data), n, replace = TRUE)
  theta <- rnorm(n, mean = mu[rows], sd = sigma)
  # Add loglinear interaction for the chosen pair
  intercept <- base +
    strength * patterns[, pair[1]] * patterns[, pair[2]]
  
  # Draw one complete response pattern per person
  responses <- matrix(NA_real_, n, length(i.names))
  
  for (i in seq_len(n)) {
    logw <- theta[i] * scores + intercept
    chosen <- sample.int(
      nrow(patterns), 1,
      prob = exp(logw - max(logw))
    )
    responses[i, ] <- patterns[chosen, ]
  }
  
  colnames(responses) <- i.names
  result <- cbind(obs.data[rows, exo.names, drop = FALSE],
                  as.data.frame(responses))
  rownames(result) <- NULL
  attr(result, "item.estimation") <- "CML"
  attr(result, "population.estimation") <- "MML with CML items fixed"
  attr(result, "ld.mechanism") <- ld.mechanism
  attr(result, "ld.pairs") <- data.frame(item1 = pair[1], item2 = pair[2], strength = strength)
  result
}
###### simulate datasets ###### 
# settings
seed <- 777
sample_sizes <- c(100, 250, 500, 750, 1000)
# The original 0.5 simulations followed the draws for 0.1 and 0.3.
strengths <- c(0.1, 0.3, 0.5, 1, 1.5)
ld.mechanism <- "loglinear"
N <- 1000
ld.pair <- c("somatic", "worries")

##
output_dir <- "data/simulated_data/s_emotion_sim_CML_loglinear_LD"

set.seed(seed)

for (strength in strengths) {
  if (strength == 1) set.seed(seed)  # The second run started at strength 1.
  dir.name <- paste("LD_pairs_1_strength", strength, sep = "_")
  for (n in sample_sizes) {
    dir.name2 <- paste("n", n, "_obs", sep = "")
    final.dir <- file.path(output_dir, dir.name, dir.name2)
    if (strength >= 0.5) dir.create(final.dir, recursive = TRUE, showWarnings = FALSE)
    for (r in seq_len(N)) {
      
      dat <- simulate_new_dataset(
        n = n,
        pair = ld.pair,
        strength = strength
      )
      
      if (strength < 0.5) next
      filename <- sprintf(
        "s.emo_sim_CML_n%d_rep%03d_seed%d_loglinear_LD_%s_%g.rds",
        n, r, seed, paste(ld.pair, collapse = "-"), strength)
      
      saveRDS(dat, file = file.path(final.dir, filename))
    }
    
    if (strength >= 0.5) message("Saved ", N, " datasets: n = ", n,
            ", strength = ", strength)
  }
}
