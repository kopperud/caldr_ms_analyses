library(ggplot2)
library(ggtree)
library(phytools)
library(tibble)
library(tidyr)
library(dplyr)
library(patchwork)
library(cowplot)

setwd("~/projects/caldr_ms_analyses/")
load("output/mcmc_palms_mu_7_lambda_7.rda")

## figure 1: the fruit size evolution
smap <- read.simmap(text = df$simmap[[105]])
trait_colors <- c("1" = "#00a6ed", "0" = "#f15152")
#pdf(file = "figures/smap105.pdf")
plot(smap, ftype = "off", type = "fan", colors = trait_colors)
#dev.off()

## figure 4: branch rates
read.extended.newick <- function(txt){
  con <- textConnection(txt)
  tr <- treeio::read.beast.newick(con)
  
  return(tr)
}

branch_rate_trees <- list()
indices <- seq(1, to = 400, by = 5)
for (i in seq_along(indices)){
  index <- indices[[i]]
  branch_rate_trees[[i]] <- read.extended.newick(df$branch_rates[[index]])
}

## create a summary by averaging across posterior samples
palms <- branch_rate_trees[[1]]

palms@data$netdiv <- apply(sapply(branch_rate_trees, function(x) x@data$netdiv), 1, mean)

p_branch_rates <- ggtree(palms, aes(color = netdiv), ladderize = FALSE, layout = "circular") +
  scale_color_gradient(low = "#1a3320", high = "#96ebad")
ggsave("figures/palms_branch_rates.pdf", p_branch_rates, 
       units = "mm", height = 130, width = 150)
x <- image_read("figures/palms_branch_rates.pdf", density=300)
y <- image_trim(x)

plot(y)

