## simmap summary using maximum a posteriori
library(phytools)
library(ape)
library(cowplot)
library(patchwork)
library(ggplot2)
library(latex2exp)
library(RevGadgets)
library(tidyverse)
library(deeptime)

source("scripts/utility_functions.R")

#palms5 <- read.nexus("data/Phylogeny_Con_Checklist.nex")[[5]]
#write.nexus(palms5, file = "data/Phylogeny_Con_Checklist_5.nex")
palms2 <- readTrees("data/Phylogeny_Con_Checklist_5.nex")

load("output/mcmc_palms_mu_7_lambda_7.rda")
smaps <- list()
j <- 1; for (i in seq(1, 1000, by = 20)){
  smaps[[j]] <- phytools::read.simmap(text = df$simmap[[i]])
  j <- j + 1L;
}

processed_joint <- processStochMaps(tree=palms2, simmap = smaps, states = c("0", "1"))

processed_joint |> head()
colnames(processed_joint)[6] = "large"
colnames(processed_joint)[7] = "small"

trait_colors <- c("small" = "#00a6ed", "large" = "#f15152")
#trait_colors <- c("small" = "#00a6ed", "large" = "green")

p <- plotStochMaps(tree=palms2, maps = processed_joint, 
                   color_by = "MAP",
                   colors = trait_colors,
                   tip_labels = FALSE,
                   tip_labels_remove_underscore = FALSE,
                   tip_labels_offset = 0.5,
                   tip_labels_size = 2,
                   timeline = FALSE,
                   geo=FALSE,
                   time_bars = FALSE,
                   line_width=0.3,
                   tree_layout = "fan",
                   ladderize = TRUE,
) 

p2 <- revts(p) +
  coord_radial(theta = "y", start = -0.5 * pi, end = 1.35 * pi) +
  scale_x_continuous(breaks = seq(-120, 0, 20), labels = abs(seq(-120, 0, 20)),
                     expand = expansion(mult = c(0.05, 0)),
                     guide = guide_axis_stack(guide_geo("periods", neg = TRUE,
                                                        rot = -90, size = "auto",
                                                        height = unit(1, "line")),
                                              guide_axis(),
                                              spacing = unit(0, "line"))) +
  scale_y_continuous(guide = NULL, expand = expansion(mult = c(0.01, 0.01)))

  
ggsave("figures/palms_simmap_summary.pdf", p2, units = "mm", height = 130, width = 150)

## now plot the branch rates
read.extended.newick <- function(txt){
  con <- textConnection(txt)
  tr <- treeio::read.beast.newick(con)
  
  return(tr)
}

branch_rate_trees <- list()
indices <- seq(1, to = 1000, by = 20)
for (i in seq_along(indices)){
  index <- indices[[i]]
  branch_rate_trees[[i]] <- read.extended.newick(df$branch_rates[[index]])
}

## create a summary by averaging across posterior samples
palms <- branch_rate_trees[[1]]

palms@data$netdiv <- apply(sapply(branch_rate_trees, function(x) x@data$netdiv), 1, mean)

p_branch_rates_ <- ggtree(palms, aes(color = netdiv), ladderize = TRUE, layout = "circular") +
  scale_color_gradient(low = "#1a3320", high = "#96ebad")

p_branch_rates <- revts(p_branch_rates_) +
  coord_radial(theta = "y", start = -0.5 * pi, end = 1.35 * pi) +
  scale_x_continuous(breaks = seq(-120, 0, 20), labels = abs(seq(-120, 0, 20)),
                     expand = expansion(mult = c(0.05, 0)),
                     guide = guide_axis_stack(guide_geo("periods", neg = TRUE,
                                                        rot = -90, size = "auto",
                                                        height = unit(1, "line")),
                                              guide_axis(),
                                              spacing = unit(0, "line"))) +
  scale_y_continuous(guide = NULL, expand = expansion(mult = c(0.01, 0.01)))

p_branch_rates

ggsave("figures/palms_branch_rates_summary.pdf", p_branch_rates, 
       units = "mm", height = 130, width = 150)
#x <- image_read("figures/palms_branch_rates.pdf", density=300)
#y <- image_trim(x)
#plot(y)

