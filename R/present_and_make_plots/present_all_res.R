########################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 30/11-2026
## Purpose: plot results
########################
## Last changed: 14/12-2026
## By: Sebastian Kvist
########################
library(ggplot2)
library(patchwork)
p2p <- "../.."
p2res <- "results"
output_folder <- file.path(p2p, "plots")
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
## load data ###
##### noDIF #####
noDIF_part <- readRDS(file.path(paste(p2p, p2res, "noDIF/correct_new_partgam.noDIF.results.rds", sep = "/")))
noDIF_kelder <- readRDS(file.path(paste(p2p, p2res, "noDIF/new_Kelderman_noDIF.results.rds", sep = "/")))
noDIF_logreg <- readRDS(file.path(paste(p2p, p2res, "noDIF/pacMASS_logistic_regssion_noDIF.rds", sep = "/")))

names(noDIF_logreg)[7] <- "FWER_MCSE"
noDIF_res1 <- rbind(noDIF_part[,c("n", "used_N", "FWER", "FWER_MCSE", "method")],
                    noDIF_kelder[, c("n", "used_N", "FWER", "FWER_MCSE", "method")],
                    noDIF_logreg[, c("n", "used_N", "FWER", "FWER_MCSE", "method")])
noDIF_res1$method <- c(rep("Partial gamma", 5), rep("Kelderman", 5), rep("Logistic regression", 5))
noDIF_res1$method <- factor(noDIF_res1$method)
noDIF_res1$FWER_lower_CI <- pmax(0, with(noDIF_res1, FWER - 1.96 * FWER_MCSE))
noDIF_res1$FWER_upper_CI <- pmin(1, with(noDIF_res1, FWER + 1.96 * FWER_MCSE))

plot_noDIF_FWER <- ggplot(data = noDIF_res1, mapping = aes(x = n, y = FWER, 
                                                           colour = method,
                                                           group = method)) + 
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "black") + 
  geom_line(linewidth = 0.55) +
  geom_errorbar(aes(ymin = FWER_lower_CI, ymax = FWER_upper_CI), 
                width = 17, linewidth = 0.4) +
  geom_point(aes(shape = method), size = 2.2) +
  scale_colour_manual(values = c(
    "Kelderman" = "steelblue",
    "Logistic regression" = "red",
    "Partial gamma" = "green"
  )) + 
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"),
                     expand = expansion(mult = c(0.02, 0.05))) +
  expand_limits(y = 0) +
  labs(title = "No DIF",
        subtitle = "Familywise false-positive rate before comparing power",
        x = "Sample size (n)",
        y = "FWER",
        colour = NULL,
        shape = NULL,
        linetype = NULL#,
        #caption = paste("Rates condition on successfully analysed datasets.",
      #"Error bars: Shows approximate 95% Monte Carlo confidence interval.",
      #"Dashed line: 5% calibration reference.",
      #sep = "\n")
      ) +
  theme_bw(base_size = 11) +
  theme( panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(hjust = 0, size = 9))

print(plot_noDIF_FWER)


names(noDIF_part)[6] <- "per_test_type1err"
noDIF_res2 <- rbind(noDIF_part[,c("n", "used_N", "per_test_type1err", "method")],
                    noDIF_kelder[, c("n", "used_N", "per_test_type1err", "method")],
                    noDIF_logreg[, c("n", "used_N", "per_test_type1err", "method")])
noDIF_res2$method <- c(rep("Partial gamma", 5), rep("Kelderman", 5), rep("Logistic regression", 5))
noDIF_res2$method <- factor(noDIF_res2$method)

plot_noDIF_per_test_type1err <- ggplot(data = noDIF_res2, 
                                       mapping = aes(x = n, y = per_test_type1err,
                                                     colour = method,
                                                     group = method)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "black") + 
  geom_line(linewidth = 0.55) +
  geom_point(aes(shape = method), size = 2.2) +
  scale_colour_manual(values = c("Kelderman" = "steelblue",
                                 "Logistic regression" = "red",
                                 "Partial gamma" = "green")) + 
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(labels = function(x) sprintf("%.1f%%", 100 * x),
                     expand = expansion(mult = c(0.02, 0.05)))+
  expand_limits(y = 0) +
  labs(title = "No DIF", subtitle = "Per test type I error rate before comparing power",
    x = "Sample size (n)", y = "Type I error", colour = NULL, shape = NULL, linetype = NULL#,
    #caption = paste(
    #   "Rates condition on successfully analysed datasets.",
    #   "Dashed line: nominal 5% reference; not the per-test target",
    #   "after BH adjustment.",
    #   sep = "\n"
    # )
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(hjust = 0, size = 9)
  )
print(plot_noDIF_per_test_type1err)

## combine the two plots to show side by side:
combined_noDIF <- plot_noDIF_FWER | plot_noDIF_per_test_type1err

print(combined_noDIF)

ggplot2::ggsave(filename = "new_new_combined_noDIF.png", path = output_folder,
                plot = combined_noDIF, width = 35, height = 18, units = "cm",
                dpi = 300, bg = "white")

##### noLD #####
noLD_part <- readRDS(file.path(paste(p2p, p2res, "noLD/correct_new_partgam_noLD.results.rds", sep = "/")))
# noLD_part$method[noLD_part$method]
noLD_part$method <- "Partial gamma intersection"
noLD_part_union <- readRDS(file.path(paste(p2p, p2res, "noLD/new_partgam_noLD.results_union.rds", sep = "/")))
noLD_part_union$method <- "Partial gamma union"

names(noLD_part)[names(noLD_part) == "per_test_typ1err"] <- "per_test_type1err"
noLD_Q3 <- readRDS(file.path(paste(p2p, p2res, "noLD/Q3.noLD.results.rds", sep = "/")))
# names(noLD_Q3)[names(noLD_Q3) == "per_test_typ1err"] <-
#   "per_test_type1err"
noLD_Q3$used_N <- noLD_Q3$datasets_tested - noLD_Q3$datasets_skipped
noLD_kelder <- readRDS(file.path(paste(p2p, p2res, "noLD/new_Kelderman_noLD.results.rds", sep = "/")))

noLD_res1 <- rbind(noLD_part[,c("n", "used_N", "FWER", "method")],
                   noLD_part_union[,c("n", "used_N", "FWER", "method")],
                   noLD_kelder[,c("n", "used_N", "FWER", "method")],
                   noLD_Q3[, c("n", "used_N", "FWER", "method")])
noLD_res1$FWER_MCSE <- with(noLD_res1, sqrt(FWER*(1-FWER)/used_N))

# noLD_res1$method[noLD_res1$method == "partgam"] <- "Partial gamma"

noLD_res1$method[noLD_res1$method == "aQ3"] <- "Adjusted Q3"
noLD_res1$method <- factor(noLD_res1$method)

noLD_res1$FWER_lower_CI <- pmax(0, with(noLD_res1, FWER - 1.96 * FWER_MCSE))
noLD_res1$FWER_upper_CI <- pmin(1, with(noLD_res1, FWER + 1.96 * FWER_MCSE))


plot_noLD_FWER <- ggplot(data = noLD_res1, mapping = aes(x = n, y = FWER, 
                                                           colour = method,
                                                           group = method)) + 
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "black") + 
  geom_line(linewidth = 0.55) +
  geom_errorbar(aes(ymin = FWER_lower_CI, ymax = FWER_upper_CI), 
                width = 17, linewidth = 0.4) +
  geom_point(aes(shape = method), size = 2.2) +
  scale_colour_manual(values = c(
    "Kelderman" = "steelblue",
    "Q3" = "red",
    "Adjusted Q3" = "orange",
    "Partial gamma intersection" = "green",
    "Partial gamma union" = "forestgreen"
  )) + 
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(
    labels = function(x) paste0(round(100 * x), "%"),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  expand_limits(y = 0) +
  labs(title = "No LD",
    subtitle = "Familywise false-positive rate before comparing power",
    x = "Sample size (n)",
    y = "FWER",
    colour = NULL,
    shape = NULL,
    linetype = NULL#,
    # caption = paste(
    #   "Rates condition on successfully analysed datasets.",
    #   "Error bars: Shows approximate 95% Monte Carlo confidence interval.",
    #   "Dashed line: 5% calibration reference.",
    #   sep = "\n")
    ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(hjust = 0, size = 9))



noLD_res2 <- rbind(noLD_part[,c("n", "used_N", "per_test_type1err", "method")],
                   noLD_part_union[,c("n", "used_N", "per_test_type1err", "method")],
                    noLD_kelder[, c("n", "used_N", "per_test_type1err", "method")],
                    noLD_Q3[, c("n", "used_N", "per_test_type1err", "method")])

#noLD_res2$method[noLD_res2$method == "partgam"] <- "Partial gamma"
noLD_res2$method[noLD_res2$method == "aQ3"] <- "Adjusted Q3"

noLD_res2$method <- factor(noLD_res2$method)

plot_noLD_per_test_type1err <- ggplot(data = noLD_res2, 
                                       mapping = aes(x = n, y = per_test_type1err,
                                                     colour = method,
                                                     group = method)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "black") + 
  geom_line(linewidth = 0.55) +
  geom_point(aes(shape = method), size = 2.2) +
  scale_colour_manual(values = c(
    "Kelderman" = "steelblue",
    "Q3" = "red",
    "Adjusted Q3" = "orange",
    "Partial gamma intersection" = "green",
    "Partial gamma union" = "forestgreen"
  )) + 
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(labels = function(x) sprintf("%.1f%%", 100 * x), 
                     expand = expansion(mult = c(0.02, 0.05)))+
  expand_limits(y = 0) +
  labs(title = "No LD", subtitle = "Per test type I error rate before comparing power",
    x = "Sample size (n)", y = "Type I error", 
    colour = NULL,
    shape = NULL,
    linetype = NULL#,
    # caption = paste(
    #   "Rates condition on successfully analysed datasets.",
    #   "Dashed line: nominal 5% reference; not the per-test target",
    #   "after BH adjustment.",
    #   sep = "\n")
    ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(hjust = 0, size = 9))
# print(plot_noLD_per_test_type1err)

## combine the two plots to show side by side:
combined_noLD <- plot_noLD_FWER | plot_noLD_per_test_type1err

print(combined_noLD)

ggplot2::ggsave(filename = "combined_noLD.png", path = output_folder,
  plot = combined_noLD, width = 35, height = 18,units = "cm",
  dpi = 300,bg = "white")

 #### DIF ####
DIF_part <- readRDS(file.path(paste(p2p, p2res, "DIF/new_partgam_DIF_power.rds", sep = "/")))
DIF_logreg <- readRDS(file.path(paste(p2p, p2res, "DIF/pacMASS_new_my_lrDIF_power.rds", sep = "/")))
DIF_kelder <- readRDS(file.path(paste(p2p, p2res, "DIF/correct_new_kelderman_DIF_power.rds", sep = "/")))
keep_FDR <- c("DIF_strength", "n", "used_N", "FDR", "method")

DIF_res1 <- rbind(DIF_part[,keep_FDR],
                  DIF_logreg[,keep_FDR],
                  DIF_kelder[,keep_FDR])
DIF_res1$method[DIF_res1$method == "partgam"] <- "Partial gamma"
DIF_res1$FDR_MCSE <- with(DIF_res1, sd(FDR)/sqrt(used_N))
DIF_res1$FDR_lower_CI <- pmax(0, with(DIF_res1, FDR - 1.96 * FDR_MCSE))
DIF_res1$FDR_upper_CI <- pmin(1, with(DIF_res1, FDR + 1.96 * FDR_MCSE))


keep_power <- c("DIF_strength", "n", "used_N", "power", "method")
DIF_res2 <- rbind(DIF_part[,keep_power],
                  DIF_logreg[,keep_power],
                  DIF_kelder[,keep_power])
DIF_res2$method[DIF_res2$method == "partgam"] <- "Partial gamma"


# Combine power and FDR into one plotting dataframe.
keep <- c("DIF_strength", "n", "used_N", "method")

DIF_plot_data <- rbind(data.frame(DIF_res2[, keep],
                                  measure = "Power",
                                  rate = DIF_res2$power),
                       data.frame(DIF_res1[, keep], 
                                  measure = "FDR",
                                  rate = DIF_res1$FDR))

# Standardise method labels, including the spelling in the saved LR files.
DIF_plot_data$method <- as.character(DIF_plot_data$method)
DIF_plot_data$method[DIF_plot_data$method == "partgam"] <- "Partial gamma"
DIF_plot_data$method[grepl("^log", tolower(DIF_plot_data$method))] <- "Logistic regression"
DIF_plot_data$method <- factor(DIF_plot_data$method,
                               levels = c("Kelderman", "Logistic regression", "Partial gamma"))

# Arrange power above FDR, with strengths increasing from left to right.
DIF_plot_data$measure <- factor(DIF_plot_data$measure, levels = c("Power", "FDR"))

DIF_plot_data$strength_label <- factor(paste("Strength =", DIF_plot_data$DIF_strength),
                                       levels = paste("Strength =", 
                                                      sort(unique(DIF_plot_data$DIF_strength))))

# Power MCSE and approximate 95% Monte Carlo intervals.
# Each successfully analysed dataset contains one true DIF target.
is_power <- DIF_plot_data$measure == "Power"

DIF_plot_data$MCSE <- NA_real_

DIF_plot_data$MCSE[is_power] <- with(DIF_plot_data[is_power, ], sqrt(rate * (1 - rate) / used_N))

DIF_plot_data$lower95 <- pmax(0,DIF_plot_data$rate - 1.96 * DIF_plot_data$MCSE)

DIF_plot_data$upper95 <- pmin(1, DIF_plot_data$rate + 1.96 * DIF_plot_data$MCSE)

# Draw the nominal 5% BH reference only in the FDR panels.
FDR_reference <- unique(DIF_plot_data[DIF_plot_data$measure == "FDR",
                                      c("measure", "strength_label")])

DIF_plot <- ggplot(DIF_plot_data, aes(x = n, y = rate, colour = method, group = method)) +
  geom_hline(data = FDR_reference, aes(yintercept = 0.05), linetype = "dashed", colour = "black",
             inherit.aes = FALSE) +
  geom_line(aes(linetype = method), linewidth = 0.55) +
  geom_errorbar(data = DIF_plot_data[is_power, ], aes(ymin = lower95, ymax = upper95),
                width = 14, linewidth = 0.35) +
  geom_point(aes(shape = method), size = 2) +
  facet_grid(measure ~ strength_label) +
  scale_colour_manual(values = c( "Kelderman" = "steelblue",
                                  "Logistic regression" = "red",
                                  "Partial gamma" = "green")) +
  scale_shape_manual(values = c("Kelderman" = 16, "Logistic regression" = 17,
                                "Partial gamma" = 15)) +
  scale_linetype_manual(values = c("Kelderman" = "solid",
                                   "Logistic regression" = "longdash",
                                   "Partial gamma" = "dashed")) +
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(limits = c(0, 1),breaks = seq(0, 1, 0.25),
    labels = function(x) paste0(round(100 * x), "%"),
    expand = expansion(mult = c(0.02, 0.05))) +
  labs(title = "DIF: detection and false discoveries",
    subtitle = "Loglinear DIF across three strengths",
    x = "Sample size (n)",
    y = "Rate",
    colour = NULL,
    shape = NULL,
    linetype = NULL#,
    # caption = paste(
    #   "Rates condition on successfully analysed datasets.",
    #   "Power error bars: approximate 95% Monte Carlo confidence intervals.",
    #   "FDR is shown without error bars. Dashed line: nominal 5% BH reference.",
    #   sep = "\n")
    ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "#F0F0F0"),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(hjust = 0, size = 9)
  )

print(DIF_plot)

ggplot2::ggsave(filename = "new_combined_DIF.png",path = output_folder,plot = DIF_plot,
  width = 35,height = 20,units = "cm",dpi = 300,bg = "white")


#### LD ####
LD_part <- readRDS(file.path(paste(p2p, p2res, "LD/new_partgam_LD_power_t2e.rds", sep = "/")))
LD_part_union <- readRDS(file.path(paste(p2p, p2res, "LD/new_partgam_LD_power_t2e_union.rds", sep = "/")))
LD_kelder <- readRDS(file.path(paste(p2p, p2res, "LD/correct_new_kelderman_LD_power_t2e.rds", sep = "/")))
LD_Q3 <- readRDS(file.path(paste(p2p, p2res, "LD/Yen_Q3_all_stregnths_power_t2e.rds", sep = "/")))
LD_aQ3 <- readRDS(file.path(paste(p2p, p2res, "LD/Yen_aQ3_all_stregnths_power_t2e.rds", sep = "/")))


# Standardise the strength columns.
LD_kelder$LD_strength <- LD_kelder$DIF_strength

# Q3/aQ3 rows are ordered:
# strength 0.5: n = 100, 250, 500, 750, 1000
# strength 1.0: n = 100, 250, 500, 750, 1000
# strength 1.5: n = 100, 250, 500, 750, 1000
expected_n <- rep(c(100, 250, 500, 750, 1000), times = 3)

LD_Q3$LD_strength <- rep(c(0.5, 1, 1.5), each = 5)
LD_aQ3$LD_strength <- rep(c(0.5, 1, 1.5), each = 5)

# Stack all four methods.
keep <- c("LD_strength", "n", "used_N", "power", "FDR")

LD_res <- rbind(
  data.frame(LD_part[, keep], method = "Partial gamma intersection"),
  data.frame(LD_part_union[, keep], method = "Partial gamma union"),
  data.frame(LD_kelder[, keep], method = "Kelderman"),
  data.frame(LD_Q3[, keep], method = "Q3"),
  data.frame(LD_aQ3[, keep], method = "aQ3")
)

# Stack power and FDR into one plotting dataframe.
common <- c("LD_strength", "n", "used_N", "method")

LD_plot_data <- rbind(data.frame(LD_res[, common],
                                 measure = "Power",
                                 rate = LD_res$power),
                      data.frame(LD_res[, common],
                                 measure = "FDR", rate = LD_res$FDR))

LD_plot_data$method <- factor(LD_plot_data$method,
                              levels = c("Kelderman", "Partial gamma union", "Partial gamma intersection", "Q3", "aQ3"))

LD_plot_data$measure <- factor( LD_plot_data$measure, levels = c("Power", "FDR"))

LD_plot_data$strength_label <- factor(paste("Strength =", LD_plot_data$LD_strength),
                                      levels = paste("Strength =", c(0.5, 1, 1.5)))

# Power MCSE and approximate 95% Monte Carlo intervals.
is_power <- LD_plot_data$measure == "Power"

LD_plot_data$MCSE <- NA_real_

LD_plot_data$MCSE[is_power] <- with(LD_plot_data[is_power, ],
                                    sqrt(rate * (1 - rate) / used_N))

LD_plot_data$lower95 <- pmax(0, LD_plot_data$rate - 1.96 * LD_plot_data$MCSE)

LD_plot_data$upper95 <- pmin(1, LD_plot_data$rate + 1.96 * LD_plot_data$MCSE)

# Show the 5% reference only in the FDR panels.
FDR_reference <- unique(LD_plot_data[LD_plot_data$measure == "FDR", c("measure", "strength_label")])

LD_plot <- ggplot(LD_plot_data, aes(x = n, y = rate, colour = method, group = method)) +
  geom_hline(data = FDR_reference, aes(yintercept = 0.05), linetype = "dashed",
             colour = "black", inherit.aes = FALSE) +
  geom_line(aes(linetype = method), linewidth = 0.55) +
  geom_errorbar(data = LD_plot_data[is_power, ], aes(ymin = lower95, ymax = upper95),
                width = 14, linewidth = 0.35) +
  geom_point(aes(shape = method), size = 2) +
  facet_grid(measure ~ strength_label) +
  scale_colour_manual(values = c( "Kelderman" = "steelblue", 
                                  "Partial gamma intersection" = "green",
                                  "Partial gamma union" = "forestgreen", 
                                  "Q3" = "purple", "aQ3" = "darkorange")) +
  scale_shape_manual(values = c("Kelderman" = 16, "Partial gamma intersection" = 15,
    "Partial gamma union" = 15, "Q3" = 1, "aQ3" = 2)) +
  scale_linetype_manual(values = c( "Kelderman" = "solid",
                                    "Partial gamma intersection" = "dashed", 
                                    "Partial gamma union" = "dashed",
                                    "Q3" = "dotdash",
                                    "aQ3" = "twodash")) +
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = function(x) paste0(round(100 * x), "%"),
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(title = "LD: detection and false discoveries",
       subtitle = "Loglinear local dependence across three strengths",
       x = "Sample size (n)",
       y = "Rate", colour = NULL, shape = NULL, linetype = NULL#,
    # caption = paste(
    #   "Rates condition on successfully analysed datasets.",
    #   "Power error bars: approximate 95% Monte Carlo confidence intervals.",
    #   "FDR is shown without error bars. Dashed line: 5% reference.",
    #   "Partial gamma intersection requires BOTH BH-adjusted directions.",
    #   "Partial gamma union flags a pair if one direction is significant after BH-adjusting.",
    #   "Q3/aQ3 use bootstrap maximum-statistic cutoffs.",
    #   sep = "\n"
    # )
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "#F0F0F0"),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(hjust = 0, size = 9)
  )

print(LD_plot)

ggplot2::ggsave(filename = "combined_LD.png", path = output_folder, plot = LD_plot,
  width = 35, height = 20,units = "cm",dpi = 300,bg = "white")

###### ###### ###### ###### ###### 
###### Martin Löf ######
p2ML <- file.path(p2p, p2res, "multidim")

ML_con_hype <- readRDS(file.path(p2ML,"Martin_loef_t1e_baseline_10_items_con_hype.rds"))

ML_emo_con <- readRDS(file.path(p2ML,"Martin_loef_power_t2e_emo_con.rds"))

# Stack the results and attach descriptive labels.
ML_res <- rbind(data.frame(ML_con_hype, item_set = "Conduct + hyperactivity"),
                data.frame(ML_emo_con,
                           item_set = "Emotion + conduct"))

ML_res$item_set <- factor(ML_res$item_set, levels = c("Conduct + hyperactivity","Emotion + conduct"))

# Inspect the combined results.
ML_res

# MCSE and approximate 95% Monte Carlo confidence intervals.
ML_res$rejection_MCSE <- with(ML_res, sqrt(rejection_rate * (1 - rejection_rate) / used_N))

ML_res$rejection_lower_CI <- pmax(0,ML_res$rejection_rate - 1.96 * ML_res$rejection_MCSE)

ML_res$rejection_upper_CI <- pmin(1,ML_res$rejection_rate + 1.96 * ML_res$rejection_MCSE)

ML_plot <- ggplot(ML_res, aes(x = n, y = rejection_rate, colour = item_set, group = item_set)) +
  geom_line(aes(linetype = item_set), linewidth = 0.55) +
  geom_errorbar(aes(ymin = rejection_lower_CI, ymax = rejection_upper_CI),
                width = 17, linewidth = 0.4) +
  geom_point(aes(shape = item_set), size = 2.2) +
  scale_colour_manual(values = c(
    # "Peer + emotion" = "#0072B2",
    "Conduct + hyperactivity" = "#009E73",
    "Emotion + conduct" = "#D55E00")) +
  scale_shape_manual(values = c(
    # "Peer + emotion" = 16,
    "Conduct + hyperactivity" = 17,
    "Emotion + conduct" = 15)) +
  scale_linetype_manual(values = c(
    # "Peer + emotion" = "solid",
    "Conduct + hyperactivity" = "longdash",
    "Emotion + conduct" = "dashed")) +
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = function(x) paste0(round(100 * x), "%"), 
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(
    title = "Empirical dimensionality rejections",
    subtitle = "Martin–Löf test on two empirical 10-item sets",
    x = "Sample size (n)",
    y = "Rejection rate",
    colour = NULL,
    shape = NULL,
    linetype = NULL#,
    # caption = paste(
    #   "Empirical row-resampling; rates condition on successfully analysed datasets.",
    #   "Error bars: approximate 95% Monte Carlo confidence intervals.",
    #   sep = "\n")
    ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        plot.caption = element_text(hjust = 0, size = 9))

print(ML_plot)


ggplot2::ggsave(filename = "ML_plot.png", path = output_folder,
                plot = ML_plot, width = 35, height = 18,
                units = "cm", dpi = 300, bg = "white")

######### PCA/t-test approach for multidim ########
p2pcaT <- file.path(p2p, p2res, "multidim")
pcaT_con_hype <- readRDS(file.path(p2pcaT, "PCA_t_test_hype_con_friends_with_sparse_subset_counter.rds"))
pcaT_con_emo <- readRDS(file.path(p2pcaT, "PCA_t_test_con_emo_not_friends_with_sparse_subset_counter.rds"))

# side quest:
# failure count and; 
# percentage of failure percentage in pcaT_con_hype which is due to sparse subsets
# print(pcaT_con_hype)
# print(with(pcaT_con_hype, planned_N)
# print(with(pcaT_con_hype, (failure_count_sparse_subsets/10)/failure_percentage))


pcaT_res <- rbind(data.frame(pcaT_con_hype[names(pcaT_con_emo)],
                             item_set = "Conduct + hyperactivity"),
                  data.frame(pcaT_con_emo, 
                             item_set = "Emotion + conduct"))


pcaT_res$rejection_MCSE <- with(pcaT_res, sqrt(rejection_rate * (1 - rejection_rate) / used_N))

pcaT_res$rejection_lower_CI <- pmax(0,pcaT_res$rejection_rate - 1.96 * pcaT_res$rejection_MCSE)

pcaT_res$rejection_upper_CI <- pmin(1,pcaT_res$rejection_rate + 1.96 * pcaT_res$rejection_MCSE)

pcaT_plot <- ggplot(pcaT_res, aes(x = n, y = rejection_rate, colour = item_set, group = item_set)) +
  geom_line(aes(linetype = item_set), linewidth = 0.55) +
  geom_errorbar(aes(ymin = rejection_lower_CI, ymax = rejection_upper_CI),
                width = 17, linewidth = 0.4) +
  geom_point(aes(shape = item_set), size = 2.2) +
  scale_colour_manual(values = c(
    "Conduct + hyperactivity" = "#009E73",
    "Emotion + conduct" = "#D55E00")) +
  scale_shape_manual(values = c(
    "Conduct + hyperactivity" = 17,
    "Emotion + conduct" = 15)) +
  scale_linetype_manual(values = c(
    "Conduct + hyperactivity" = "longdash",
    "Emotion + conduct" = "dashed")) +
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = function(x) paste0(round(100 * x), "%"), 
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(
    title = "Empirical dimensionality rejections",
    subtitle = "pca/t-test on two empirical 10-item sets",
    x = "Sample size (n)",
    y = "Rejection rate",
    colour = NULL,
    shape = NULL,
    linetype = NULL#,
    # caption = paste(
    #   "Empirical row-resampling; rates condition on successfully analysed datasets.",
    #   "Error bars: approximate 95% Monte Carlo confidence intervals.",
    #   sep = "\n")
    ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        plot.caption = element_text(hjust = 0, size = 9))

pcaT_res$failure_rate <- pcaT_res$failure_percentage/100
pcaT_failure_plot <- ggplot(pcaT_res, aes(x = n, y = failure_rate, colour = item_set, group = item_set)) +
  geom_line(aes(linetype = item_set), linewidth = 0.55) +
  geom_point(aes(shape = item_set), size = 2.2) +
  scale_colour_manual(values = c(
    "Conduct + hyperactivity" = "#009E73",
    "Emotion + conduct" = "#D55E00")) +
  scale_shape_manual(values = c(
    "Conduct + hyperactivity" = 17,
    "Emotion + conduct" = 15)) +
  scale_linetype_manual(values = c(
    "Conduct + hyperactivity" = "longdash",
    "Emotion + conduct" = "dashed")) +
  scale_x_continuous(breaks = c(100, 250, 500, 750, 1000)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = function(x) paste0(round(100 * x), "%"), 
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(
    title = "Empirical dimensionality failure percentage",
    subtitle = "PCA/t-test on two empirical 10-item sets",
    x = "Sample size (n)",
    y = "Failure rate",
    colour = NULL,
    shape = NULL,
    linetype = NULL
    ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        plot.caption = element_text(hjust = 0, size = 9))


print(pcaT_failure_plot)

combined_emp_rejection_rate_plot <-  ML_plot | pcaT_plot

# combined_pcaT_plot <- pcaT_plot | pcaT_failure_plot

# ggplot2::ggsave(filename = "pcaT_plot_rejection_rate.png", path = output_folder,
#                 plot = pcaT_plot, width = 35, height = 18,
#                 units = "cm", dpi = 300, bg = "white")
ggplot2::ggsave(filename = "combined_emp_rejection_rate_plot.png", path = output_folder,
                plot = combined_emp_rejection_rate_plot, width = 35, height = 20,
                units = "cm", dpi = 300, bg = "white")

ggplot2::ggsave(filename = "pcaT_plot_failure_rate.png", path = output_folder,
                plot = pcaT_failure_plot, width = 35, height = 18,
                units = "cm", dpi = 300, bg = "white")

# ggplot2::ggsave(filename = "combined_pcaT_plot.png", path = output_folder,
#                 plot = combined_pcaT_plot, width = 35, height = 18,
#                 units = "cm", dpi = 300, bg = "white")

