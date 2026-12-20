########################
## Project: Thesis
## Author:  Sebastian Kvist 
## Created: 2/12-2026
## Purpose: baseline for logistic regression to detect DIF. Transforming score to a factor
##          and using the "MASS::polr"
########################
## Last changed: 3/12-2026 
## By: Sebastian Kvist
########################
#### Packages ####
library(MASS)
#### load data ####
project.folder <- "../.."
p2d <- file.path(project.folder, "data/simulated_data/s_emotion_sim_CML_NO_LD")
p2s <- file.path(project.folder, "results/noDIF")
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
n <- c(100, 250, 500, 750, 1000)
N <- 1000
seed <- 777
ld.mech <- "none"
alpha <- 0.05
i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
exo.names <- c("Koen", "Alder")

specific.folder <- paste0("n",n,"_obs", sep = "")

sim.files <- setNames(vector("list", length(n)), specific.folder)
all.data <- setNames(vector("list", length(n)), specific.folder)

for (folder in seq_along(specific.folder)){
  # record the file names of all datasets in the given folder
  sim.files[[folder]] <- file.path(
    p2d, specific.folder[folder],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_noLD.rds",
            n[folder], seq_len(N), seed, ld.mech)
  )
  
  # load them datasets
  all.data[[folder]] <- lapply(sim.files[[folder]], readRDS)
  names(all.data[[folder]]) <- sprintf("rep%03d", seq_len(N))
  print(paste("loaded ",N, " datasets, with n=", n[folder]))
}

######## One dataset  #######
dd.no_DIF <- all.data[[1]][[1]]

# create score variable
dd.no_DIF$score <- with(dd.no_DIF, rowSums(dd.no_DIF[,i.names]))
# correct data structure 
dd.no_DIF$score <- as.factor(dd.no_DIF$score)
dd.no_DIF$Koen <- as.factor(dd.no_DIF$Koen)
#dd.no_DIF$Alder <- as.factor(dd.no_DIF$Alder)
for (item in i.names){
  dd.no_DIF[,item] <- ordered(dd.no_DIF[,item])
}

# m_0 <- MASS::polr(somatic ~ score, data = dd.no_DIF, method = "logistic")
res.test <- data.frame(exo = character(),
                  item = character(), 
                  p = numeric())
# item <- i.names[1]
# exo <- exo.names[1]
for (item in i.names){
  print(paste("testing item ", item))
  m0 <- MASS::polr(as.formula(paste(item, "~score", sep = "")), data = dd.no_DIF)
  conv <- m0$convergence
  if (conv != 0){
    print(paste("failed m0 at ", item))
  }
  
  for (exo in exo.names){
    print(paste("testing exo: ", exo))
    m1 <- MASS::polr(as.formula(paste(item, "~score*", exo, sep = "")), data = dd.no_DIF)
    test <- anova(m0,m1)
    local.p <- test[2,7]
    
    local.res <- data.frame(exo = exo, 
                            item = item, 
                            p = local.p)
    res.test <- rbind(res.test, local.res)
  }
}
res.test$adj.p <- stats::p.adjust(res.test$p, "BH")
res.test
print(sum(res.test$adj.p<= 0.05))


#### helper functions ####
lrt.p <- function(m0,m2){
  # check that models converged
  for (m in list(m0, m2)){
    conv.code <- m$convergence
    if ((!length(conv.code) || any(conv.code != 0))){
      return(NA_real_)
    }
  }
  tryCatch({
    test <- anova(m0,m2)
    p <- test[2,7]
    if (is.finite(p) && p >= 0 && p <= 1) p else NA_real_
  }, error = function(e) {
    message("Likelihood-ratio test failed: ", conditionMessage(e))
    NA_real_
  })
}

log.reg.analysis <- function(data, exo.names, i.names, alpha){
  tests <- data.frame(item = character(),
                      exo = character(), 
                      p = numeric())
  #data$score <- rowSums(data[,i.names]) # total score 
  #data$score <- as.factor(data$score) # set score to factor
  for (item in i.names){
    data$response <- ordered(data[[item]])
    f0 <- response ~ score
    # m0 <- ordinal::clm(as.formula(f0), data = data, link = "logit")
    m0 <- MASS::polr(as.formula(f0), data = data, method = "logistic",
      control = list(maxit = 1000)
    )
    for (exo in exo.names){
      f2 <- paste("response ~ score*", exo )
      # m2 <- ordinal::clm(as.formula(f2), data = data, link = "logit")
      m2 <- MASS::polr(as.formula(f2), data = data, method = "logistic",
        control = list(maxit = 1000)
      )
      inner.loop.test <- lrt.p(m0,m2)
      local.df <- data.frame(item = item,
                             exo = exo, p = inner.loop.test)
      tests <- rbind(tests, local.df)
    }
  }
  tests$p.adj <- p.adjust(tests$p, method = "BH")
  return(tests)
}

lrt.test <- log.reg.analysis(dd.no_DIF, exo.names, i.names, alpha)

######## Loop ######## 
res <- data.frame(n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  per_test_type1err = numeric(),
                  FWER = numeric())

for (i in seq_along(all.data)){
  print(paste("outer loop at: ",i))
  local.data.list <- all.data[[i]]
  FP <- 0
  TN <- 0
  planned_N <- length(local.data.list)
  used_N <- length(local.data.list)
  FWE_count <- 0
  replicate_rates <- numeric(0)
  
  for (j in seq_along(local.data.list)){
    if (j %% 100 == 0){
      print(paste("inner loop at round ",j))
    }
    local.data <- local.data.list[[j]]
    local.n <- nrow(local.data)
    
    lrt.test <- tryCatch({
      local.data$score <- factor(rowSums(local.data[, i.names]))
      local.data$Koen <- factor(local.data$Koen)
      
      log.reg.analysis(local.data, exo.names, i.names, alpha)
      
    }, error = function(e) {
      message(sprintf(
        "Dataset %d (n = %d) failed: %s",
        j, local.n, conditionMessage(e)
      ))
      NULL
    })
    if (is.null(lrt.test)) {
      used_N <- used_N - 1
      next
    }
    
    # Includes errors caught inside lrt.p(), nonconvergence,
    # and invalid p-values
    if (anyNA(lrt.test$p.adj)) {
      message(sprintf(
        "Dataset %d (n = %d) produced NA p-values and was skipped.",
        j, local.n
      ))
      used_N <- used_N - 1
      next
    }
    local.FP <- sum(lrt.test$p.adj<alpha) # get the local per test type 1 error count
    local.TN <- 10-local.FP # get the local True negative count 
    FWE_count <- sum(FWE_count, as.numeric(any(lrt.test$p.adj<alpha))) # get the local contribution towards FWER
    replicate_rates <- c(replicate_rates, local.FP / 10)
    
    TN <- sum(TN, local.TN) # get the TN for all datasets with these settings
    FP <- sum(FP, local.FP) # get the FP for all datasets with these settings
  }
  local.df <- data.frame(n = n[i],
                         planned_N = planned_N,
                         used_N = used_N,
                         per_test_type1err = FP/(used_N*10),
                         FWER = FWE_count/used_N)
  local.df$per_test_type1err_MCSE <-
    if (used_N > 1) {
      sd(replicate_rates) / sqrt(used_N)
    } else {
      NA_real_
    }
  res <- rbind(res, local.df)
}
res$FWER_MSCE <- sqrt((res$FWER*(1-res$FWER))/res$used_N)
# res$per_test_type1err_MCSE <- sqrt((res$per_test_type1err*(1-res$per_test_type1err))/res$used_N)
res$method <- "Logisitc_regression"
res$DIF <- "none"

output.file <- "pacMASS_logistic_regssion_noDIF.rds"
saveRDS(res, file.path(p2s,output.file))

