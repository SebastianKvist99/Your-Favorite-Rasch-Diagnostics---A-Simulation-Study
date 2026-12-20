#############################################
## Project: Thesis
## Author:  Sebastian Kvist
## Created: 16/11-2026
## Purpose: test Martin-Löf test for unidimensionality on multidim data
#############################################
## Last Changed: 16/11 2026
## By:          Sebastian Kvist
#############################################
##### Packages #####
library(eRm)
####################

##### Settings #####
N <- 1000
n <- c(100, 250, 500, 750, 1000)
p2p <- "../.."
p2d <- "data/simulated_data/dimensionality_test_data/sampling_with_replacement_data/multi_dim_emo_and_con/"
specific.folder <- paste("n_obs_", n, sep="")

conduct.items <- c(
  "tantrum", "obeys", "fights", "lies", "steals"
)
emotion.items <- c(
  "somatic", "worries", "unhappy", "clingy", "afraid"
)

##### Load data ##### 
sim.files <- setNames(vector("list", length(n)), specific.folder)
all.data <- setNames(vector("list", length(n)), specific.folder)
i <- 1
for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files[[i]] <- file.path(
    p2p, p2d, specific.folder[i],
    paste("s_emo_and_con_resampled_data_n_obs_", n[i], "_rep_", seq_len(N), ".rds", sep="")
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
####### Helper functions #######

safe_PCM <- function(X) {
  tryCatch(
    eRm::PCM(X),
    warning = function(w) NULL,
    error   = function(e) NULL
  )
}

####### one dataset #######
one.df <- all.data[["n_obs_1000"]][[1]]
X.mat <- as.matrix(one.df[,c(emotion.items, conduct.items)])
# Note: obey's is in reverse order 
X.mat[,"obeys"] <- 2-X.mat[,"obeys"]
fit0 <- safe_PCM(X.mat)

ml.two <- eRm::MLoef(
  fit0,
  splitcr = c(rep(1, 5), rep(2, 5))
)
summary(ml.two)
ml.two$p.value
################################################
######### Loop over all 5000 datasets ##########
################################################

conduct.items <- c(
  "tantrum", "obeys", "fights", "lies", "steals"
)
emotion.items <- c(
  "somatic", "worries", "unhappy", "clingy", "afraid"
)

alpha <- 0.05

res <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  failure_percentage = numeric(), 
                  rejection_rate = numeric(), # how often we reject the null
                  non_rejection_rate = numeric() # how often we FAIL to reject the null
                  )
i <- 1
for (i in seq_along(n)){
  print(paste("Testing datasets of size ",n[i]))
  local.data.list <- all.data[[i]]
  
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  failure_count <- 0
  rejection_count <- 0
  non_rejection_count <- 0
  
  # local.df <- data.frame(
  #   n = numeric(),
  #   LR = numeric(),
  #   df = numeric(),
  #   p_value = numeric(),
  # )
  
  for (j in seq_along(local.data.list)){
    if (j %% 100 == 0){
      print(paste("inner loop at", j))
    }
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    X <- as.matrix(local.data[, c(emotion.items, conduct.items)])
    # Obeys is reversed ordered
    X[,"obeys"] <- 2 - X[,"obeys"]
    fit0 <- safe_PCM(X)
    # chack that we fitted the model successfully 
    if (is.null(fit0)){
      used_N <- used_N - 1
      failure_count <- failure_count + 1
      next
    }
    martin.lof <- tryCatch(
      eRm::MLoef(fit0, splitcr = c(rep(1, 5), rep(2, 5))),
      error = function(e) {
        message(
          "MLoef failed: n=", n[i], ", replication=", j,
          ": ", conditionMessage(e)
        )
        NULL
      }
    )
    
    if (is.null(martin.lof)) next
    
    p <- martin.lof$p.value
    valid_p <- length(p) == 1 && is.finite(p) && p >= 0 && p <= 1
    
    if (valid_p){
      if (p < alpha){
        rejection_count <- rejection_count + 1
      } else {
        non_rejection_count <- non_rejection_count + 1
      }
    } else {
      failure_count <- failure_count + 1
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
                          rejection_rate = local.rejection_rate,
                          non_rejection_rate = local.non_rejection_rate)
  res <- rbind(res, local.res)
}
res.filename <- "Martin_loef_power_t2e_emo_con.rds"
p2s <- "results/multidim"
dir.create(file.path(p2p, p2s), recursive = TRUE, showWarnings = FALSE)
saveRDS(res, file.path(p2p, p2s, res.filename))

# Martin_loef_power_t2e <- readRDS("results/multidim/Martin_loef_power_t2e_emo_con.rds")
# ggplot(data = Martin_loef_power_t2e, aes(x = n, y = rejection_rate)) + 
#   geom_line() + 
#   scale_x_continuous(breaks = n) + 
#   theme_bw()



###############





