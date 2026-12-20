#############################################
## Project: Thesis
## Author:  Sebastian Kvist
## Created: 17/11-2026
## Purpose: test Martin-Löf test for unidimensionality on supposed 1 dim data
#############################################
## Last Changed: 17/11 2026
## By:          Sebastian Kvist
#############################################
##### Packages #####
library(eRm)
####################

##### Settings #####
N <- 1000
n <- c(100, 250, 500, 750, 1000)
p2p <- "../.."
p2d <- "data/simulated_data/dimensionality_test_data/sampling_with_replacement_data/one_dim_emo_and_peer_10_items"
p2d1 <- "data/simulated_data/dimensionality_test_data/sampling_with_replacement_data/one_dim_con_and_hype_10_items"

specific.folder <- paste("n_obs_", n, sep="")

peer.items <- c("loner", "friend", "popular", "bullied", "oldbest")
emotion.items <- c("somatic", "worries", "unhappy", "clingy", "afraid")


hyper.items <- c("restles", "fidgety", "distrac", "reflect", "attends")
conduct.items <- c("tantrum", "obeys", "fights", "lies", "steals")

##### Load data ##### 
sim.files <- setNames(vector("list", length(n)), specific.folder)
all.data <- setNames(vector("list", length(n)), specific.folder)
i <- 1
for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files[[i]] <- file.path(
    p2p, p2d, specific.folder[i],
    paste("s_emo_and_peer_resampled_data_n_obs_", n[i], "_rep_", seq_len(N), ".rds", sep="")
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

#### load con+hype data
sim.files1 <- setNames(vector("list", length(n)), specific.folder)
all.data1 <- setNames(vector("list", length(n)), specific.folder)
# i <- 1
for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files1[[i]] <- file.path(
    p2p, p2d1, specific.folder[i],
    paste("s_con_and_hype_resampled_data_n_obs_", n[i], "_rep_", seq_len(N), ".rds", sep="")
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


###### Helper function ###### 
safe_PCM <- function(X) {
  tryCatch(
    eRm::PCM(X),
    warning = function(w) NULL,
    error   = function(e) NULL
  )
}


###### One dataset ######
one.df <- all.data[[3]][[9]]
## friend and popular are reversed scored 
one.df[,"friend"] <- 2 - one.df[,"friend"]
one.df[,"popular"] <- 2 - one.df[,"popular"]
one.df[one.df$unhappy == 2,] <- 1
X.mat <- as.matrix(one.df[,c(emotion.items, peer.items)])

fit0 <- safe_PCM(X.mat)

ml.two <- eRm::MLoef(fit0, splitcr = c(rep(1, 5), rep(2, 5)))
summary(ml.two)
ml.two$p.value
### produce the p-value yourself from the observed log-likelihood values of the three fitted models
log_likelihood_term <- 2*((-980.373-803.842)+2411.147)
# X: response matrix containing your 10 items
# stopifnot(ncol(X.mat) == 10, !anyNA(X.mat))

score_A <- rowSums(X.mat[, 1:5, drop = FALSE])
score_B <- rowSums(X.mat[, 6:10, drop = FALSE])

n_ab <- table(score_A, score_B)
n_t  <- table(score_A + score_B)

# Sum of n * log(n/N), excluding zero counts
score_term <- function(n) {
  positive <- n[n > 0]
  sum(positive * log(positive / sum(n)))
}

C <- score_term(n_ab) - score_term(n_t)

T_ML <- log_likelihood_term + 2 * C

p_value <- pchisq(T_ML, df = 99, lower.tail = FALSE)

c(statistic = T_ML, df = 99, p_value = p_value)

###############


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
    X <- as.matrix(local.data[, c(emotion.items, peer.items)])
    # friend and popular are reversed scored 
    X[,"friend"] <- 2 - X[,"friend"]
    X[,"popular"] <- 2 - X[,"popular"]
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
    
    if (is.null(martin.lof)) {
      used_N <- used_N - 1
      failure_count <- failure_count + 1
      next
    }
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
      used_N <- used_N - 1 
      next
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
res
res.filename <- "Martin_loef_t1e_baseline_10_items_peer_emo.rds"
p2s <- "results/multidim"
dir.create(file.path(p2p, p2s), recursive = TRUE, showWarnings = FALSE)
saveRDS(res, file.path(p2p, p2s, res.filename))

library(ggplot2)
ggplot(data = res, aes(x = n, y = rejection_rate)) + 
  geom_line() + 
  scale_x_continuous(breaks = n) + 
  theme_bw()

################################
# all.data1
alpha <- 0.05

res1 <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  failure_percentage = numeric(), 
                  rejection_rate = numeric(), # how often we reject the null
                  non_rejection_rate = numeric() # how often we FAIL to reject the null
)
# i <- 1
for (i in seq_along(n)){
  print(paste("Testing datasets of size ",n[i]))
  local.data.list <- all.data1[[i]]
  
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
    X <- as.matrix(local.data[, c(hyper.items, conduct.items)])
    # obeys, reflect and attends are reversed scored 
    X[,"obeys"] <- 2 - X[,"obeys"]
    X[,"reflect"] <- 2 - X[,"reflect"]
    X[,"attends"] <- 2 - X[,"attends"]
    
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
    
    if (is.null(martin.lof)) {
      used_N <- used_N - 1
      failure_count <- failure_count + 1
      next
    }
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
      used_N <- used_N - 1 
      next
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
  res1 <- rbind(res1, local.res)
}
res1
res1.filename <- "Martin_loef_t1e_baseline_10_items_con_hype.rds"
p2s <- "results/multidim"
# dir.create(file.path(p2p, p2s))
saveRDS(res1, file.path(p2p, p2s, res1.filename))

# library(ggplot2)
# ggplot(data = res1, aes(x = n, y = rejection_rate)) + 
#   geom_line() + 
#   scale_x_continuous(breaks = n) + 
#   theme_bw()









