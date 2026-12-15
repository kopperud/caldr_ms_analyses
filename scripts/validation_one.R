#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)

# Setup one:   simulate a tree with __one__ background shift
#              event (lambda upshift), and simulate unrelated, binary 
#              Mkv model trait.

library(caldr)
library(ape)

DATASET_INDEX <- as.numeric(args[1])

phy <- read.tree(paste0("data/simulations/grafts/upshift_unobserved/", DATASET_INDEX, ".tre"))
trait_df <- read.csv(paste0("data/simulations/grafts/upshift_unobserved/", DATASET_INDEX, ".csv"))
trait <- trait_df$state; names(trait) <- trait_df$taxon

netdiv_0 <- Uniform(0.0, 1.0)
netdiv_1 <- Uniform(0.0, 1.0)

mu_0 <- Uniform(0.0, 1.0)
mu_1 <- Uniform(0.0, 1.0)

lambda_0 <- netdiv_0 + mu_0
lambda_1 <- netdiv_1 + mu_1

trait_change_rate <- Uniform(0.0, 0.1)
speciation_shift_rate <- Uniform(0.0, 0.1)
extinction_shift_rate <- Constant(0.0)

moves <- list(
  Scale(mu_0),
  Scale(mu_1),
  Scale(netdiv_0),
  Scale(netdiv_1),
  Scale(trait_change_rate),
  Scale(speciation_shift_rate)
)

standard_deviation <- Constant(0.587)
sampling_fraction <- 1.0

tr <- CharacterAndLineageDivRates(c(lambda_0, lambda_1),
                                  c(mu_0, mu_1),
                                  trait_change_rate,
                                  speciation_shift_rate,
                                  extinction_shift_rate,
                                  standard_deviation,
                                  sampling_fraction, trait,
                                  phy,
                                  num_lambda_discretization = 6,
                                  num_mu_discretization = 1)

monitors <- list(
  BranchRateMonitor(tr),
  StochasticMapMonitor(tr)
  )

model <- Model(
  netdiv_0,
  netdiv_1,
  mu_0,
  mu_1,
  trait_change_rate,
  speciation_shift_rate,
  tr
)

df <- mcmc(model, moves,  burnin = 3000, n_iter = 10000, thin = 10, monitors = monitors)

## add the deterministic parameters
df$lambda_0 <- df$mu_0 + df$netdiv_0
df$lambda_1 <- df$mu_1 + df$netdiv_1

out_name_table <- paste0("output/mcmc_validation_one_", DATASET_INDEX, ".rda")
save(df, file = out_name_table)