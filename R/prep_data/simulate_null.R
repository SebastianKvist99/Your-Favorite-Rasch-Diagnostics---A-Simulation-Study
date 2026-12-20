########################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 10/10-2026
## Purpose: Simulate data from s_emotion data which fulfills the Rasch assumptions 
##          and hence is error free by construnciton. 
########################
## Last changed: 10/10-2026
## By: Sebastian Kvist
########################


# Simulate the shared no-LD, no-DIF baseline for the emotion subscale.
obs <- readRDS("data/Raw_data_splitted_into_subscales/s.emo_complete_cases_2026-10-17_.rds")
items <- c("somatic", "worries", "unhappy", "clingy", "afraid")
output_dir <- "data/simulated_data/s_emotion_sim_CML_NO_LD"

# Estimate item thresholds by CML, then hold them fixed in the latent regression.
pcm <- eRm::PCM(obs[items])
thresholds <- eRm::thresholds(pcm)$threshtable[[1]][items, -1]
xsi <- as.vector(t(thresholds))
fit <- TAM::tam.mml(
  resp = obs[items], irtmodel = "PCM",
  xsi.fixed = cbind(seq_along(xsi), xsi), beta.fixed = FALSE,
  formulaY = ~ Koen + Alder, dataY = obs, verbose = FALSE
)
mu <- drop(fit$Y %*% fit$beta)
sigma <- sqrt(fit$variance[1, 1])

# Seed once so the random draws continue across sample sizes.
seed <- 777
set.seed(seed)
for (n in c(100, 250, 500, 750, 1000)) {
  folder <- file.path(output_dir, sprintf("n%d_obs", n))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)

  for (r in 1:1000) {
    rows <- sample.int(nrow(obs), n, replace = TRUE)
    theta <- matrix(rnorm(n, mu[rows], sigma), ncol = 1)
    responses <- TAM::IRT.simulate(fit, theta = theta)
    dat <- cbind(obs[rows, c("Koen", "Alder")], as.data.frame(unclass(responses)))
    names(dat) <- c("Koen", "Alder", items)
    rownames(dat) <- NULL

    # Preserve the metadata in the original baseline files.
    attr(dat, "item.estimation") <- "CML"
    attr(dat, "ld.mechanism") <- "none"
    attr(dat, "ld.pairs") <- data.frame(item1 = "somatic", item2 = "worries", strength = 0)

    filename <- sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_none_noLD.rds", n, r, seed)
    saveRDS(dat, file.path(folder, filename))
  }
  message("Saved 1,000 datasets for n = ", n)
}
