########################
## Project: Thesis
## Author: Sebastian Kvist
## Created: 15/10-2026
## Purpose: prep and split raw data
########################
## Last changed: 16/10-2026
## By: Sebastian Kvist
########################


##### load data ######
p2d <- "data/Raw_data/"
file.name <- "ass.csv"
data <- read.csv(file.path(paste0(p2d,file.name)))

##### exo vars and ID ######
id.var <- "ID"
exo.vars <- c("Koen", "Alder")

##### items names for each subscale ######
## students/self
emotion.vars <- c("somatic", "worries", "unhappy", "clingy", "afraid")
conduct.vars <- c("tantrum", "obeys", "fights", "lies", "steals")
hype.vars <- c("restles", "fidgety", "distrac", "reflect", "attends")
peer.vars <- c("loner", "friend", "popular", "bullied", "oldbest")
pros.vars <- c("consid", "shares", "caring", "kind", "helpout")

## parent
pros.id <- c(1,4,9,17,20)
hype.id <- c(2,10,15,21,25)
emo.id <- c(3,8,13,16,24)
con.id <- c(5,7,12,18,22)
peer.id <- c(6,11,14,19,23)

parent.id2vars <- function(item.ids){
  parent.vars.id <- c()
  for (id in item.ids){
    parent.vars.id <- c(parent.vars.id, paste("SDQ_", id, "_foraeldre", sep=""))
  }
  return(parent.vars.id)
}
p.pros.vars <- parent.id2vars(pros.id)
p.hype.vars <- parent.id2vars(hype.id)
p.emotion.vars <- parent.id2vars(emo.id)
p.con.vars <- parent.id2vars(con.id)
p.peer.vars <- parent.id2vars(peer.id)


##### impact subscale vars: 
impact.sup.elev <- paste0("SDQ_",29:33, "_elev")
impact.sup.foraeldre <- paste0("SDQ_",29:33, "_foraeldre")

#### total socres
# students/self
s.conduct.total <- "sconduct"
s.hype.total <- "shyper"
s.emotion.total <- "semotion"
s.peer.total <- "speer"
s.pros.total <- "sprosoc"
s.impact.total <- "simpact" # sum of impact quesitons i.e. SDQ29-SDQ33
s.total.all.sub <- "s_totalscore" # The sum of s.conduct.total+s.hype.total+s.emotion.total+s.peer.total
 
# parent
p.conduct.total <- "pconduct"
p.hype.total <- "phyper"
p.emotion.total <- "pemotion"
p.peer.total <- "ppeer"
p.pros.total <- "pprosoc"
p.impact.total <- "pimpact" # sum of impact quesitons i.e. SDQ29-SDQ33
p.total.all.sub <- "p_totalscore" # The sum of p.conduct.total+p.hype.total+p.emotion.total+p.peer.total

####### split the data ######
## students/self
s.emo <- data[,c(id.var, exo.vars, emotion.vars, s.emotion.total)]
s.con <- data[,c(id.var, exo.vars, conduct.vars, s.conduct.total)]
s.hype <- data[,c(id.var, exo.vars, hype.vars, s.hype.total)]
s.peer <- data[,c(id.var, exo.vars, peer.vars, s.peer.total)]
s.pros <- data[,c(id.var, exo.vars, pros.vars, s.pros.total)]
s.imp <- data[, c(id.var, exo.vars, impact.sup.elev, s.impact.total)]

## forældre/parent
p.emo <- data[,c(id.var, exo.vars, p.emotion.vars)]
p.emo$pemotion <- rowSums(p.emo[,p.emotion.vars])
p.con <- data[,c(id.var, exo.vars, p.con.vars, p.conduct.total)]
p.hype <- data[,c(id.var, exo.vars, p.hype.vars, p.hype.total)]
p.peer <- data[,c(id.var, exo.vars, p.peer.vars, p.peer.total)]
p.pros <- data[,c(id.var, exo.vars, p.pros.vars, p.pros.total)]
p.imp  <- data[,c(id.var, exo.vars, impact.sup.foraeldre, p.impact.total)]

## turn datasets into complete cases 
s.emo.cc <- s.emo[complete.cases(s.emo),]
s.con.cc <- s.con[complete.cases(s.con),]
s.hype.cc <- s.hype[complete.cases(s.hype),]
s.peer.cc <- s.peer[complete.cases(s.peer),]
s.pros.cc <- s.pros[complete.cases(s.pros),]
s.imp.cc <- s.imp[complete.cases(s.imp),]

p.emo.cc <- p.emo[complete.cases(p.emo),]
p.con.cc <- p.con[complete.cases(p.con),]
p.hype.cc <- p.hype[complete.cases(p.hype),]
p.peer.cc <- p.peer[complete.cases(p.peer),]
p.pros.cc <- p.pros[complete.cases(p.pros),]
p.imp.cc <- p.imp[complete.cases(p.imp),]

all.sub_scales <- list(s.emo.cc, s.con.cc, s.hype.cc, s.peer.cc, s.pros.cc, s.imp.cc,
                       p.emo.cc, p.con.cc, p.hype.cc, p.peer.cc, p.pros.cc, p.imp.cc)
names.sub_scales <- c("s.emo", "s.con", "s.hype", "s.peer", "s.pros", "s.imp",
                      "p.emo", "p.con", "p.hype", "p.peer", "p.pros", "p.imp")

######### Save data ######### 
p2s <- "data/Raw_data_splitted_into_subscales/"
dir.create(p2s, recursive = TRUE, showWarnings = FALSE)
# sub.scale <- 1
for (sub.scale in seq_along(all.sub_scales)){
  # Match the archived filenames, including the hyperactivity suffix.
  suffix <- if (names.sub_scales[sub.scale] == "s.hype") ".rds" else "_.rds"
  file.name <- paste0(names.sub_scales[sub.scale], "_complete_cases_2026-10-17", suffix)
  sub.scale2save <- all.sub_scales[[sub.scale]]
  saveRDS(sub.scale2save, file.path(paste(p2s, file.name, sep = "")))
}




