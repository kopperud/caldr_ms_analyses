library(ggplot2)
library(ggtree)
library(phytools)
library(tibble)
library(tidyr)
library(dplyr)
library(patchwork)
library(legendry)
library(cowplot)

setwd("~/projects/caldr_ms_analyses/")

#df <- read.csv("output/mcmc_palms.csv") |> as_tibble()
## loads "analysis"
load("output/mcmc_palms_mu_7_lambda_7.rda")
#load("output/mcmc_palms_mu_1_lambda_7.rda")

df <- analysis$trace

df_div_rates <- df |>
  mutate(
    "small" = lambda_small - mu_small,
    "large" = lambda_large - mu_large
         ) |>
  select(starts_with(c("small", "large"))) |>
  pivot_longer(everything(), names_to = "Fruit size", values_to = "value")

df_change_rates <- df |>
  mutate(
    "fruit size" = tau,
    "speciation" = alpha,
    "extinction" = beta,
         ) |>
  select(starts_with(c("fruit size", "speciation", "extinction"))) |>
  pivot_longer(everything(), names_to = "Change event", values_to = "value")


p1 <- ggplot(df_div_rates, aes(y = value, x = `Fruit size`, fill = `Fruit size`)) + 
  geom_violin() +
  theme_classic() + 
  labs(title = "a) Net-diversification", y = "no. events/myr", x = "") +
  scale_fill_manual(values = c("#f15152", "#00a6ed")) +
  ylim(c(0.0, 0.18))

range_key <- key_range_manual(
    start = c(2), end = c(3),
  name = c(
    "background rate shift"
    )
)

df_change_rates$`Change event` <- factor(df_change_rates$`Change event`, levels = c("fruit size", "speciation", "extinction"))
p2 <- ggplot(df_change_rates, aes(y = value, x = `Change event`, fill = `Change event`)) + 
  geom_violin() +
  theme_classic() + 
  labs(title = "b) Change events", y = "", x = "") +
  scale_fill_manual(values = c("white", "lightgray", "darkgray"), breaks = c("fruit size", "speciation", "extinction")) +
  coord_cartesian(ylim = c(0.0, 0.04)) +
  guides(x = compose_stack("axis_base", primitive_bracket(range_key, "curvy")))
  #ylim(c(0.0, 0.013))
  #ylim(c(0.0, 0.18))

p_parameters <- p1 + p2 + plot_layout(guides = "collect")

## figure 2: the posterior distributions
ggsave(filename = "figures/parameters_posterior.pdf", p_parameters,
       width = 165, height = 70, units = "mm")

## figure 3: the simmap
smap <- read.simmap(text = df$simmap[[105]])
trait_colors <- c("0" = "#00a6ed", "1" = "#f15152")
pdf(file = "figures/smap105.pdf")
plot(smap, ftype = "off", type = "fan", colors = trait_colors)
dev.off()
#plotSimmap(ladderize.simmap(smap), ftype = "off", type = "fan", colors = trait_colors)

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

## genome size analysis
bhadra <- read_xlsx("~/Downloads/rspb20253116_si_002.xlsx", sheet = 2, skip = 4)
bhadra$`GenomeSize_Gbp/1C` <- as.numeric(bhadra$`GenomeSize_Gbp/1C`)

hist(bhadra$`GenomeSize_Gbp/1C`, breaks = 60)
sum(!is.na(bhadra$`GenomeSize_Gbp/1C`))
genome_threshold <- 4
genome_size <- ifelse(bhadra$`GenomeSize_Gbp/1C` > genome_threshold, "large", "small")
genome_size[is.na(genome_size)] <- "?"
names(genome_size) <- bhadra$Species_name_Faurby



## remove the extra data
extra_species <- names(genome_size)[which(!names(genome_size) %in% tree$tip.label)]
genome_size <- genome_size[!names(genome_size) %in% extra_species]

## add missing data for the other species in the tree
missing_species <- tree$tip.label[which(!tree$tip.label %in% names(genome_size))]

new_data <- sapply(seq_along(missing_species), function(x) "?")
names(new_data) <- missing_species

genome_size <- c(genome_size, new_data)


df_genome_size <- caldr::caldr_mcmc(tree, genome_size, 1.0, n = 1500, burnin = 500)
df_bds <- caldr::bds2_wrapper(write.tree(tree), 1.0, n = 1500, burnin = 500, thinning = 10)

df_bds$lambda
hist(df_bds$eta)
mean(df_genome_size$log_likelihood)
mean(df_genome_size$log_likelihood)

smap_genome <- read.simmap(text = df_genome_size$simmap[[10]])
plotSimmap(smap_genome, ftype = "off", type = "fan", colors = trait_colors)
plotSimmap(ladderize.simmap(smap_genome), ftype = "off", type = "fan", colors = trait_colors)
#plotSimmap(smap_genome, ftype = "off")

table(genome_size)

dev.off()
hist(df_genome_size$lambda_small - df_genome_size$mu_small)
hist(df_genome_size$lambda_large - df_genome_size$mu_large)

df_div_rates_genome <- df |>
  mutate(
    "small" = lambda_small - mu_small,
    "large" = lambda_large - mu_large
         ) |>
  select(starts_with(c("small", "large"))) |>
  pivot_longer(everything(), names_to = "Genome size", values_to = "value")

p3 <- ggplot(df_div_rates_genome, aes(y = value, x = `Genome size`, fill = `Genome size`)) + 
  geom_violin() +
  theme_classic() + 
  labs(title = "a) Net-diversification", y = "no. events/myr", x = "") +
  scale_fill_manual(values = c("#f15152", "#00a6ed")) + 
  ylim(c(0.0, 0.18))
p3
