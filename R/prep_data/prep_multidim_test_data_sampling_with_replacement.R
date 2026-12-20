########################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 15/10-2026
## Purpose: prep combined emotion + conduct data for multidim tests
##          and sample the datasets for multidim tests via sampling 
##          with replacement (i.e. bootstrapping)
########################
## Last changed: 16/10-2026
## By: Sebastian Kvist
########################

##### load data ######
p2d <- "data/Raw_data_splitted_into_subscales"
emo <- readRDS(file.path(p2d, "s.emo_complete_cases_2026-10-17_.rds"))
con <- readRDS(file.path(p2d, "s.con_complete_cases_2026-10-17_.rds"))
hype <- readRDS(file.path(p2d, "s.hype_complete_cases_2026-10-17.rds"))
peer <- readRDS(file.path(p2d, "s.peer_complete_cases_2026-10-17_.rds"))

##### exo vars and ID ######
id.var <- "ID"
exo.vars <- c("Koen", "Alder")

##### items names for each subscale ######
emotion.vars <- c("somatic", "worries", "unhappy", "clingy", "afraid")
conduct.vars <- c("tantrum", "obeys", "fights", "lies", "steals")
hype.vars <- c("restles", "fidgety", "distrac", "reflect", "attends")
peer.vars <- c("loner", "friend", "popular", "bullied", "oldbest")

# Keep the original row order so the seeded samples select the same participants.
keys <- c(id.var, exo.vars)
stopifnot(!anyDuplicated(emo$ID), identical(emo[keys], con[keys]),
          identical(emo[keys], hype[keys]), identical(emo[keys], peer[keys]))
data <- cbind(emo[c(exo.vars, emotion.vars)], con[conduct.vars],
              hype[hype.vars], peer[peer.vars])

data.sub <- data[,c(exo.vars, emotion.vars, conduct.vars)]
data.sub.cc <- complete.cases(data.sub)
data.cc <- data.sub[data.sub.cc,]
dim(data.cc)
row.names(data.cc) <- NULL
sample_dir <- "data/simulated_data/dimensionality_test_data/sampling_with_replacement_data"


########### sample 1 dim datasets ###########
emo.data <- data[,c(exo.vars, emotion.vars)]
emo.cc <- emo.data[complete.cases(emo.data), ]
row.names(emo.cc) <- NULL
## set seed for reporoducability 
set.seed(777)
n <- c(100, 250, 500, 750, 1000)
N <- 1000

p2s <- file.path(sample_dir, "one_dim_only_emo")
# dir.exists(p2s)
i <- 1
j <- 1
for (i in seq_along(n)){
  local.n <- n[i]
  specific.folder <- paste("n_obs" ,local.n, sep="_")
  dir.create(file.path(p2s, specific.folder), recursive = TRUE, showWarnings = FALSE)
  
  for (j in seq_len(N)){
    sampled_data <- emo.cc[sample(seq_len(nrow(emo.cc)), size = local.n, replace = TRUE), ,drop = TRUE]
    sample.file <- paste("s_emo_resampled_data_n_obs", local.n, "rep", j,sep = "_")
    sample.file.name <- paste(sample.file, ".rds", sep = "")
    saveRDS(sampled_data, file.path(p2s, specific.folder, sample.file.name))
  }
  print(paste("saved ", N, " datasets with n=", local.n, sep = ""))
}


########### sample 2 dim datasets ###########
## set seed for reporoducability 
set.seed(888)
n <- c(100, 250, 500, 750, 1000)
N <- 1000


## notice that "obeys" in conduit items is reversed scored, so we need to map 0's to 2's and 2's to 0's # this will be done in the R scirpts that analyse these data
p2s <- file.path(sample_dir, "multi_dim_emo_and_con")
# dir.exists(p2s)
# i <- 1
# j <- 1
for (i in seq_along(n)){
  local.n <- n[i]
  specific.folder <- paste("n_obs" ,local.n, sep="_")
  dir.create(file.path(p2s, specific.folder), recursive = TRUE, showWarnings = FALSE)
  
  for (j in seq_len(N)){
    sampled_data <- data.cc[sample(seq_len(nrow(data.cc)), size = local.n, replace = TRUE), ,drop = TRUE]
    sample.file <- paste("s_emo_and_con_resampled_data_n_obs", local.n, "rep", j, sep = "_")
    sample.file.name <- paste(sample.file, ".rds", sep = "")
    saveRDS(sampled_data, file.path(p2s, specific.folder, sample.file.name))
  }
  print(paste("saved ", N, " datasets with n=", local.n, sep = ""))
}


#####################

########### sample 1 dim datasets with 10 items (emo + peer) ###########
data.emo.peer <- data[,c(exo.vars, emotion.vars, peer.vars)]
data.emo.peer.cc <- data.emo.peer[complete.cases(data.emo.peer), ]
rownames(data.emo.peer.cc) <- NULL
## set seed for reporoducability 
set.seed(999)
n <- c(100, 250, 500, 750, 1000)
N <- 1000


## notice that "obeys" in conduit items is reversed scored, so we need to map 0's to 2's and 2's to 0's # this will be done in the R scirpts that analyse these data
p2s <- file.path(sample_dir, "one_dim_emo_and_peer_10_items")
# dir.create(file.path(p2s))
# dir.exists(p2s)
# i <- 1
# j <- 1
i <- 1
j <- 1
for (i in seq_along(n)){
  local.n <- n[i]
  specific.folder <- paste("n_obs" ,local.n, sep="_")
  dir.create(file.path(p2s, specific.folder), recursive = TRUE, showWarnings = FALSE)
  
  for (j in seq_len(N)){
    sampled_data <- data.emo.peer.cc[sample(seq_len(nrow(data.emo.peer.cc)), size = local.n, replace = TRUE), ,drop = TRUE]
    rownames(sampled_data) <- NULL
    sample.file <- paste("s_emo_and_peer_resampled_data_n_obs", local.n, "rep", j, sep = "_")
    sample.file.name <- paste(sample.file, ".rds", sep = "")
    saveRDS(sampled_data, file.path(p2s, specific.folder, sample.file.name))
  }
  print(paste("saved ", N, " datasets with n=", local.n, sep = ""))
}


########### sample 1 dim datasets with 10 items (conduct + hyper) ###########

hyper.items <- c("restles", "fidgety", "distrac", "reflect", "attends")
conduct.items <- c("tantrum", "obeys", "fights", "lies", "steals")

# obeys, reflect and attends are reversed scored, will be re-mapped in analysing script
data.hype.con <- data[, c(exo.vars, hyper.items, conduct.items)]
data.hype.con.cc <- data.hype.con[complete.cases(data.hype.con), ]
rownames(data.hype.con.cc) <- NULL
## set seed for reporoducability 
set.seed(1111)
n <- c(100, 250, 500, 750, 1000)
N <- 1000


## notice that "obeys" in conduit items is reversed scored, so we need to map 0's to 2's and 2's to 0's # this will be done in the R scirpts that analyse these data
p2s <- file.path(sample_dir, "one_dim_con_and_hype_10_items")
# dir.create(file.path(p2s))
# dir.exists(p2s)
# i <- 1
# j <- 1
for (i in seq_along(n)){
  local.n <- n[i]
  specific.folder <- paste("n_obs" ,local.n, sep="_")
  dir.create(file.path(p2s, specific.folder), recursive = TRUE, showWarnings = FALSE)
  
  for (j in seq_len(N)){
    sampled_data <- data.hype.con.cc[sample(seq_len(nrow(data.hype.con.cc)), size = local.n, replace = TRUE), ,drop = TRUE]
    rownames(sampled_data) <- NULL
    sample.file <- paste("s_con_and_hype_resampled_data_n_obs", local.n, "rep", j, sep = "_")
    sample.file.name <- paste(sample.file, ".rds", sep = "")
    saveRDS(sampled_data, file.path(p2s, specific.folder, sample.file.name))
  }
  print(paste("saved ", N, " datasets with n=", local.n, sep = ""))
}



#













