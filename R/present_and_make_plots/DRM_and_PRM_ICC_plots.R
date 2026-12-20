########################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 18/12-2026
## Purpose: make grpahs for background part in thesis
########################
## Last changed: 19/12-2026
## By: Sebastian Kvist
########################

library(ggplot2)

p2p <- "../.."

##### ICC for DRM 

theta.ticks <- seq(-3,3, 0.01)
beta <- 0
prob <- exp(theta.ticks-beta)/(1+exp(theta.ticks-beta))
d <- data.frame(theta = theta.ticks,
                prob = prob)

iic.drm <- ggplot(data = d, aes(x=theta, y = prob)) + geom_line(linewidth = 0.55) + 
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red") + 
  scale_x_continuous(breaks = seq(-3,3, 1)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) + 
  labs(title = "Item characteristc curve",
       x = expression("Latent trait " * theta),
       y = expression(P(Y[i] == 1 ~ "|" ~ theta))) + 
  theme_bw(base_size = 11) + 
  theme( panel.grid.minor = element_blank(),
         panel.grid.major.x = element_blank(),
         legend.position = "bottom",
         plot.title = element_text(face = "bold", size = 10))

output_folder <- file.path(p2p, "plots")
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(filename = "new_ICC.DRM.png", path = output_folder,
                plot = iic.drm, width = 10, height = 5, units = "cm",
                dpi = 300, bg = "white")

### ICC for PRM
theta.ticks <- seq(-3,3, 0.01)
mi <- c(0,1,2)
beta1 <- -1
beta2 <- 1

prob0 <- exp(0)/(1+exp(theta.ticks-beta1)+exp(2*theta.ticks-beta1-beta2))
prob1 <- exp(theta.ticks-beta1)/(1+exp(theta.ticks-beta1)+exp(2*theta.ticks-beta1-beta2))
prob2 <- exp(theta.ticks*2-beta1-beta2)/(1+exp(theta.ticks-beta1)+exp(2*theta.ticks-beta1-beta2))
d <- rbind(data.frame(theta = theta.ticks,
                      prob = prob0,
                      resp = rep("0", length(prob0))),
           data.frame(theta = theta.ticks,
                      prob = prob1,
                      resp = rep("1", length(prob1))),
           data.frame(theta = theta.ticks,
                      prob = prob2,
                      resp = rep("2", length(prob2))))

iic.prm <- ggplot(data = d, aes(x=theta, y = prob, colour = resp, group = resp)) + 
  geom_line(linewidth = 0.55) + 
  geom_vline(xintercept = -1, linetype = "dashed", colour = "red") + 
  geom_vline(xintercept = 1, linetype = "dashed", colour = "red") + 
  scale_colour_manual(values = c(
    "0" = "steelblue",
    "1" = "orange",
    "2" = "green"
  )) +
  scale_x_continuous(breaks = seq(-3,3, 1)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) + 
  labs(title = "Category probability curves",
    x = expression("Latent trait " * theta),
    y = expression(P(Y[i] == y ~ "|" ~ theta)),
    colour = "Response category") + 
  theme_bw(base_size = 11) + 
  theme( panel.grid.minor = element_blank(),
         panel.grid.major.x = element_blank(),
         legend.position = "bottom",
         plot.title = element_text(face = "bold", size = 10))
iic.prm

output_folder <- file.path(p2p, "plots")
ggplot2::ggsave(filename = "new_ICC.PRM.png", path = output_folder,
                plot = iic.prm, width = 10, height = 5, units = "cm",
                dpi = 300, bg = "white")


