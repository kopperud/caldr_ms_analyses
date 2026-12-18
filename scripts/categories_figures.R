library(phytools)
library(ggtree)
library(ggplot2)
library(coda)
library(ape)
library(vroom)
library(dplyr)
library(legendry)
library(tibble)
library(patchwork)

setwd("~/projects/caldr_ms_analyses")

marginal_liks_homogeneous <- list()
marginal_liks_heterogeneous <- list()
marginal_liks_hisse <- list()

dfs_caldr_simple <- list()
dfs_caldr <- list()
dfs_hisse <- list()

for (i in 1:3){
  load(paste0("output/mcmc_hisse_",i+1,".rda"))
  df <- analysis$trace |>
    select(starts_with("log")) |>
    mutate("categories" = i+1,
           "label" = "hisse")
  dfs_hisse[[i]] <- df
  
  
  
  marginal_liks_hisse[[i]] <- tibble(
      "marginal_log_likelihood" = analysis$marginal_likelihood$marginal_log_likelihood,
      "standard_error" = analysis$marginal_likelihood$standard_error,
      "num_categories" = i+1,
      "num_parameters" = (i+1)*4 + 2,
      "label" = "hisse",
    )
}


for (i in 1:6){
  load(paste0("output/mcmc_palms_mu_1_lambda_",i+1,".rda"))
  load(paste0("output/mcmc_palms_mu_1_lambda_", i+1, "_marginal_log_prob.rda"))
  
  df <- df |>
    select(starts_with("log")) |>
    mutate("categories" = i+1,
           "label" = "caldr simple",
           "log_likelihood" = log_prob_clamped)
  dfs_caldr_simple[[i]] <- df
  
  marginal_liks_homogeneous[[i]] <- tibble(
      "marginal_log_likelihood" = mlp[1],
      "standard_error" = mlp[2],
      "num_categories" = i+1,
      "num_parameters" = 6,
      "label" = "caldr simple",
    )
  
}

for (i in 1:6){
  load(paste0("output/mcmc_palms_mu_",i+1,"_lambda_",i+1,".rda"))
 
  if (TRUE){
    load(paste0("output/mcmc_palms_mu_", i+1, "_lambda_", i+1, "_marginal_log_prob.rda"))
  }else{
    mlp <- c(NA, NA)
  }
  
  df <- df |>
  #df <- analysis$trace |>
    select(starts_with("log")) |>
    mutate("categories" = i+1,
           "label" = "caldr",
           "log_likelihood" = log_prob_clamped)
  dfs_caldr[[i]] <- df
  
  marginal_liks_heterogeneous[[i]]  <- tibble(
      "marginal_log_likelihood" = mlp[1],
      "standard_error" = mlp[2],
      "num_categories" = i+1,
      "num_parameters" = 7,
      "label" = "caldr",
    )
}

df_hisse <- bind_rows(dfs_hisse)
df_caldr_simple <- bind_rows(dfs_caldr_simple)
df_caldr <- bind_rows(dfs_caldr)

plot_df <- bind_rows(df_hisse, df_caldr_simple, df_caldr)

plot_df$label_category <- paste0(plot_df$label, "_", plot_df$categories)
plot_df$delta_log_likelihood <- plot_df$log_likelihood - max(plot_df$log_likelihood, na.rm = TRUE)
plot_df$delta_log_posterior <- plot_df$log_posterior - max(plot_df$log_posterior, na.rm = TRUE)


df_marginal_lik <- bind_rows(
  bind_rows(marginal_liks_hisse),
  bind_rows(marginal_liks_homogeneous),
  bind_rows(marginal_liks_heterogeneous),
) |> mutate(
    label_category = paste0(label, num_categories),
    "delta_marginal_log_likelihood" = marginal_log_likelihood - max(marginal_log_likelihood, na.rm=TRUE),
)

range_key <- key_range_manual(
  start = c(1,7,13), end = c(6,12,15),
name = c(
  "caldr (6 parameters)",
  "caldr (7 pars.)",
  "hisse (10-18 p.)")
)

#plot_df$label <- factor(plot_df$label, levels = c("caldr_simple", "caldr", "hisse"))

cols <- scales::hue_pal()(3)
p_cats <- ggplot(plot_df, aes(x = label_category, y = delta_log_likelihood, fill = label)) +
    geom_violin() +
    #stat_summary(fun = "mean",  geom = "crossbar", width = 0.6, colour = "gray") +
    theme_classic() +
    labs(x = "number of rate categories", y = "log likelihood") +
    #guides(x = compose_stack("axis_base", primitive_bracket(range_key, "curvy"))) +
    scale_x_discrete(labels = c(2*(2:8), 2*(2:7)^2, 4,6,8)) +
  scale_fill_manual(values = cols[1:3], breaks = c("caldr simple", "caldr", "hisse"), name = "model")
p_cats
#ggsave("figures/caldr_vs_hisse234.png", units = "mm", height = 70, width = 150)
#ggsave("figures/caldr_vs_hisse2.pdf", units = "mm", height = 70, width = 150)




range_key <- key_range_manual(
  start = c(1,7,13), end = c(6,12,15),
name = c(
  "caldr (6 parameters)",
  "caldr (7 pars.)",
  "hisse (10-18 p.)")
  #"hisse (10 p.)")
)

df_marginal_lik$label <- factor(df_marginal_lik$label, levels = c("caldr simple", "caldr", "hisse"))

p_marginal_cats <- df_marginal_lik |>
  ggplot(aes(x = label_category, y = delta_marginal_log_likelihood, group = label, color = label)) +
    geom_point() +
    geom_line(alpha = 0.5) +
    geom_errorbar(aes(ymin = delta_marginal_log_likelihood - standard_error, ymax = delta_marginal_log_likelihood + standard_error)) +
    #stat_summary(fun = "mean",  geom = "crossbar", width = 0.6, colour = "gray") +
    theme_classic() +
    labs(x = "number of rate categories", y = "marginal log likelihood") +
    guides(
      x = compose_stack(
        "axis_base",
        primitive_bracket(range_key, "curvy")
        )
    ) +
    scale_x_discrete(labels = c(2*(2:7), 2*(2:7)^2, 4, 6, 8)) +
  scale_fill_manual(values = cols[1:3], breaks = c("caldr simple", "caldr", "hisse"), name = "model")

p_marginal_cats

p_lik <- p_cats + theme(axis.title.x = element_blank(),
               axis.text.x = element_blank()) + 
  p_marginal_cats + theme(legend.position = "none") +
  plot_layout(ncol = 1, guides = "collect")
p_lik
ggsave("figures/categories_marginal_likelihoods.pdf", p_lik, width = 130, height = 90, units = "mm")
ggsave("figures/categories_marginal_likelihoods.png", p_lik, width = 130, height = 90, units = "mm")




