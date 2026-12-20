#############################################
## Project: Thesis
## Author:  Sebastian Kvist
## Created: 12/11-2026
## Purpose: Kelderman CLR test for LD power, type II error and FDR, 
##          relative to simulated truth.
#############################################
## Last Changed: 12/11 2026
## By:          Sebastian Kvist
#############################################
##### Packages #####
library("gRm")
####################

##### Settings #####
project <- "../.."
p2d <- file.path(project, "data/simulated_data/s_emotion_sim_CML_loglinear_LD")
p2s <- file.path(project, "results/LD")
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
n <- c(100, 250, 500, 750, 1000)
N <- 1000
seed <- 777
strength <- c(0.5, 1, 1.5)
alpha <- 0.05
i.names <- c("somatic", "worries", "unhappy", "clingy", "afraid")
exo.names <- c("Koen", "Alder")
ld.type <- "loglinear"

### lets try to specify max.step and max.delta for the fit and ld test
# max.step <- 5000L
# max.delta <- 0.0001
# ^this apperently already is pre-specified in the calls

###

true.ld <- "somatic:worries"

sf1 <- c("LD_pairs_1_strength_0.5")
sf2 <- c("LD_pairs_1_strength_1")
sf3 <- c("LD_pairs_1_strength_1.5")

specific.folder <- paste("n", n, "_obs", sep = "")

######### Load Data #########
## strength = 0.5
sim.files1 <- setNames(vector("list", length(n)), specific.folder)
all.data1 <- setNames(vector("list", length(n)), specific.folder)

for (i in seq_along(n)) {
  # Construct paths in replication order, including rep1000 after rep999.
  sim.files1[[i]] <- file.path(
    p2d, sf1, specific.folder[i],
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_LD_somatic-worries_0.5.rds",
            n[i], seq_len(N), seed, ld.type)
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
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_LD_somatic-worries_1.rds",
            n[i], seq_len(N), seed, ld.type)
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
    sprintf("s.emo_sim_CML_n%d_rep%03d_seed%d_%s_LD_somatic-worries_1.5.rds",
            n[i], seq_len(N), seed, ld.type)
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

########### stack data in one list ###########
all.data <- list(strength_0.5 = all.data1, strength_1 = all.data2, strength_1.5 = all.data3)





##### Kelderman's CLR tests for one dataset #####
kelderman.analyse <- function(d) {
  d[i.names] <- lapply(d[i.names], as.integer)
  if (
    !all((c(0,1,2) %in% unique(d[,i.names[1]]))) || 
    !all((c(0,1,2) %in% unique(d[,i.names[2]]))) ||
    !all((c(0,1,2) %in% unique(d[,i.names[3]]))) ||
    !all((c(0,1,2) %in% unique(d[,i.names[4]]))) ||
    !all((c(0,1,2) %in% unique(d[,i.names[5]]))) 
  ) stop("every possible answer category must be observed for every item")
  analysis <- gRm::gRm(d, items = i.names, exogenous = exo.names, item_levels = 0:2)
  fit0 <- gRm::fit(gRm::gllrm(analysis))
  if (!isTRUE(fit0$convergence$converged)) stop("Null model did not converge")
  tests <- gRm::local_dependence(fit0)$values$tests
  pairs <- paste(tests$item_name, tests$background_name, sep = ":") # con prob be deleted
  if (nrow(tests) != 10 || !all(tests$converged %in% TRUE) || 
      any(!is.finite(tests$p_value)) ||
      any(tests$p_value < 0 | tests$p_value > 1)) {
    stop("Incomplete, invalid or nonconverged LD tests")
  }
  tests$padj.BH <- p.adjust(tests$p_value, method = "BH") # All ten tests together.
  tests <- tests[,-c(1,2,3)]
  invisible(tests)
}

sig_pairs <- function(kelderman.analyse, alpha = 0.05){
  sig.rows <-  kelderman.analyse[which(kelderman.analyse$padj.BH<alpha),]
  pairs <- apply(sig.rows[,c("item1_name", "item2_name")], 1, function(x) paste(min(x), max(x), sep=":"))
  invisible(pairs)
}

### test run on 1 dataset ### 
test.data <- all.data[[3]][[5]][[2]]
analysis <- gRm(test.data, items = i.names, exogenous = exo.names, item_levels = 0:2)
fit0 <- gRm::fit(gllrm(analysis))
fit0
ld_tests <- local_dependence(fit0)
ld_tests$values
summary(ld_tests)
##
ka <- kelderman.analyse(test.data)
sp <- sig_pairs(ka)



######### Lets loop this #########
alpha <- 0.05
res <- data.frame(DIF_strength = numeric(), 
                  n = numeric(),
                  planned_N = numeric(),
                  used_N = numeric(),
                  TP = numeric(),
                  FP = numeric(),
                  TN = numeric(),
                  FN = numeric(),
                  FDR = numeric(),
                  per_test_typ1err = numeric(),
                  FWER = numeric()
)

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
    
    planned_N <- length(local.data.list)
    used_N <- length(local.data.list)
    
    for (j in seq_along(local.data.list)){
      if (j %% 50 == 0 || j == 1){
        print(paste("inner loop at ", j))
      }
      
      local.data <- local.data.list[[j]]
      local.n <- nrow(local.data)
      ### Kelderman part
      kelderman.tests <- tryCatch(
        kelderman.analyse(local.data),
        error = function(e) {
          message(sprintf(
            "Dataset %d (n = %d) failed: %s",
            j, local.n, conditionMessage(e)
          ))
          return(NULL)
        }
      )
      
      if (is.null(kelderman.tests) || anyNA(kelderman.tests$padj.BH)) {
        used_N <- used_N - 1
        next
      }
      sig.pairs <- sig_pairs(kelderman.tests)
      
      local.FP <- length(setdiff(sig.pairs, true.ld))
      local.TN <- 9-local.FP
      
      local.TP <- as.numeric(true.ld %in% sig.pairs)
      local.FN <- 1-local.TP
      
      FWE_count <- FWE_count + as.numeric(local.FP>0)
      FDP_sum <- FDP_sum + local.FP/(max(local.TP+local.FP, 1))
      
      FP <- sum(FP, local.FP)
      TN <- sum(TN, local.TN)
      TP <- sum(TP, local.TP)
      FN <- sum(FN, local.FN)
    }
    per_test_type1err <- FP/(used_N*9)
    FWER <- FWE_count/used_N
    FDR <- FDP_sum/used_N
    
    local.res <- data.frame(DIF_strength = local.strength,
                            n = local.n,
                            planned_N = planned_N,
                            used_N = used_N,
                            TP = TP,
                            FP = FP,
                            TN = TN,
                            FN = FN,
                            FDR = FDR,
                            per_test_typ1err = per_test_type1err,
                            FWER = FWER)
    res <- rbind(res, local.res)
  }
}

res
res$type2err <- with(res, FN/used_N)
res$power <-with(res, TP/used_N)
res$method <- rep("Kelderman", 15)
res$LD_type <- rep("loglinear", 15)


file_name <- "correct_new_kelderman_LD_power_t2e.rds"
saveRDS(res, file.path(p2s, file_name))




