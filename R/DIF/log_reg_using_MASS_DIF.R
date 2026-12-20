########################
## Project: Thesis
## Author:  Sebastian Kvist 
## Created: 3/11-2026
## Purpose: Re-run the DIF analysis using logistic regression via MASS package 
##          with correct link funciton porportional odds, on data with simulated DIF
########################
## Last changed:  20/11-2026
## By:  Sebastian Kvist
########################
#### Packages ####
library(MASS)
#### load data ####
project <- "../.."
p2d <- file.path(project, "data/simulated_data/s_emotion_sim_CML_loglinear_DIF")
p2s <- file.path(project, "results/DIF")
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
n <- c(100, 250, 500, 750, 1000)
N <- 1000
seed <- 777
strength <- c(0.5, 1, 1.5)
alpha <- 0.05
i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
exo.names <- c("Koen", "Alder")
dif.type <- "loglinear"

true.dif <- "Koen:somatic"

sf1 <- c("Koen-M_somatic_0.5")
sf2 <- c("Koen-M_somatic_1")
sf3 <- c("Koen-M_somatic_1.5")

specific.folder <- paste("n", n, "_obs", sep = "")
######### Load Data #########
## strength = 0.5
sim.files1 <- setNames(vector("list", length(n)), specific.folder)
all.data1 <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files1[[i]] <- file.path(
    p2d, sf1, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_DIF_noLD.rds",
            n[i], seq_len(N), seed, dif.type)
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
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files2[[i]] <- file.path(
    p2d, sf2, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_DIF_noLD.rds",
            n[i], seq_len(N), seed, dif.type)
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
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files3[[i]] <- file.path(
    p2d, sf3, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_DIF_noLD.rds",
            n[i], seq_len(N), seed, dif.type)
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
##############
all.data <- list(strength_0.5 = all.data1, strength_1 = all.data2, strength_1.5 = all.data3)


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
    m0 <- MASS::polr( as.formula(f0), data = data, method = "logistic",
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


sig_pairs <- function(log.reg.analysis_output, alpha = 0.05){
  sig.rows <-  log.reg.analysis_output[which(log.reg.analysis_output$p.adj<alpha),]
  pairs <- apply(sig.rows[,c("item", "exo")], 1, function(x) paste(x["exo"], x["item"], sep=":"))
  invisible(pairs)
}

###### loop ######
res <- data.frame(DIF_strength = numeric(), 
                  n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  TP = numeric(),
                  FP = numeric(),
                  TN = numeric(),
                  FN = numeric(),
                  FDR = numeric(),
                  per_test_type1err = numeric(),
                  FWER = numeric()
)

#str <- 2
###
for (str in seq_along(strength)){
  print(paste("strength = ", strength[str]))
  local.all.data.list <- all.data[[str]]
  local.strength <- strength[str]
  
  for (i in seq_along(local.all.data.list)){
    print(paste("middle loop at ", i))
    
    local.data.list <- local.all.data.list[[i]]
    
    TN <- 0
    TP <- 0
    FN <- 0
    FP <- 0
    FWE_count <- 0
    FDP_sum <- 0
    replicate_rates <- numeric(0)
    
    planned_N <- length(local.data.list)
    used_N <- length(local.data.list)
    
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
          "Strength %.1f, dataset %d (n = %d) failed: %s",
          local.strength, j, local.n, conditionMessage(e)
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
          "Strength %.1f, dataset %d (n = %d) produced NA p-values and was skipped.",
          local.strength, j, local.n
        ))
        used_N <- used_N - 1
        next
      }
      
      sig.pairs <- sig_pairs(lrt.test, alpha)
      local.FP <- length(setdiff(sig.pairs, true.dif))
      local.TN <- 9-local.FP
      
      local.TP <- as.numeric(true.dif %in% sig.pairs)
      local.FN <- 1-local.TP
      FDP_sum <- FDP_sum +
        local.FP / max(local.TP + local.FP, 1)
      
      FWE_count <- FWE_count + as.numeric(local.FP>0)
      
      replicate_rates <- c(replicate_rates, local.FP / 9)
      
      FP <- sum(FP, local.FP)
      TN <- sum(TN, local.TN)
      TP <- sum(TP, local.TP)
      FN <- sum(FN, local.FN)
    }
    local.res <- data.frame(DIF_strength = local.strength,
                            n = n[i],
                            planned_N = planned_N,
                            used_N = used_N,
                            TP = TP,
                            FP = FP,
                            TN = TN,
                            FN = FN,
                            FDR = if (used_N > 0) FDP_sum / used_N else NA_real_,
                            per_test_type1err =
                              if (used_N > 0) FP / (used_N * 9) else NA_real_,
                            FWER =
                              if (used_N > 0) FWE_count / used_N else NA_real_)
    local.res$per_test_type1err_MCSE <-
      if (used_N > 1) {
        sd(replicate_rates) / sqrt(used_N)
      } else {
        NA_real_
      }
    
    res <- rbind(res, local.res)
  }
}
res
res$type2err <- with(res, ifelse(used_N > 0, FN / used_N, NA_real_))
res$power <- with(res, ifelse(used_N > 0, TP / used_N, NA_real_))
res$method <- "logistic regression"
res$DIF_type <- "loglinear"


file_name <- "pacMASS_new_my_lrDIF_power.rds"
saveRDS(res, file.path(p2s, file_name))
