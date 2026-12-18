## munge the output files and calculate things
library(tibble)
#library(ggtree)
library(ape)

read.extended.newick <- function(txt){
  #con <- textConnection(txt)
  #tr <- treeio::read.beast.newick(con)
  tr <- fastreadbeast::read_beast_string(txt)
  
  return(tr)
}

get_descendants <- function(tree, node, include_self = TRUE) {
  ntip <- Ntip(tree)
  nnode_max <- ntip + tree$Nnode
  
  if (length(node) != 1 || !(node > ntip && node <= nnode_max)) {
    stop("`node` must be a single internal node index in ",
         ntip + 1, ":", nnode_max, ".")
  }
  parent <- tree$edge[, 1]
  child  <- tree$edge[, 2]
  
  result   <- if (include_self) node else integer(0)
  frontier <- node
  
  while (length(frontier) > 0) {
    kids     <- child[parent %in% frontier]
    result   <- c(result, kids)
    frontier <- kids[kids > ntip]  # tips have no children
  }
  sort(result)
}

## True per-branch rates for a grafted tree.
## shifts: list of clades, each with a tip-label suffix, the shift age
##         (time before present), and the rates inside the clade.
true_branch_rates <- function(
    phy,
    lambda0 = 0.325, mu0 = 0.235,
    shifts = list(
      list(suffix = "x", age = 15, lambda = 0.52, mu = 0.235),
      list(suffix = "z", age = 15, lambda = 0.52, mu = 0.235)
                  )
    ) {
  ntip   <- Ntip(phy)
  nd     <- node.depth.edgelength(phy)   # time from root
  height <- max(nd)
  
  ## label every tip by clade ("" = backbone)
  tip_clade <- rep("", ntip)
  for (s in shifts) tip_clade[grepl(paste0(s$suffix, "$"), phy$tip.label)] <- s$suffix
  
  ## label every node: its clade if all descendant tips share one, else NA
  node_clade <- c(tip_clade, rep(NA_character_, phy$Nnode))
  po <- reorder(phy, "postorder")
  for (i in seq_len(nrow(po$edge))) {          # children come before parents
    p <- po$edge[i, 1]; ch <- po$edge[i, 2]
    node_clade[p] <- if (is.na(node_clade[p])) node_clade[ch]
    else if (identical(node_clade[p], node_clade[ch])) node_clade[p]
    else NA_character_
  }
  
  out <- data.frame(edge = seq_len(nrow(phy$edge)),
                    parent = phy$edge[, 1], child = phy$edge[, 2],
                    lambda = NA_real_, mu = NA_real_)
  
  for (e in out$edge) {
    tp <- nd[out$parent[e]]; tc <- nd[out$child[e]]
    cl <- node_clade[out$child[e]]
    lam <- lambda0; mu <- mu0                        # backbone default
    if (!is.na(cl) && cl != "") {
      s  <- Filter(function(s) s$suffix == cl, shifts)[[1]]
      ts <- height - s$age                           # forward time of the shift
      w  <- (tc - max(tp, ts)) / (tc - tp)           # fraction after the shift
      w  <- min(max(w, 0), 1)
      lam <- (1 - w) * lambda0 + w * s$lambda
      mu  <- (1 - w) * mu0     + w * s$mu
    }
    out$lambda[e] <- lam; out$mu[e] <- mu
  }
  out$true_netdiv <- out$lambda - out$mu
  out
}

munged_data <- list()
idx <- 1; for (analysis_index in c("zero", "one", "two", "three")) {
  for (replicate_index in 1:20) {
    ## read trace file
    fpath <- paste0("output/mcmc_validation_", analysis_index, "_", replicate_index, ".rda")
    load(fpath)
    
    ## create a summary by calculating posterior mean branch rates
    branch_rate_trees <- list()
    indices <- seq(1, to = 1000, by = 10)
    for (i in seq_along(indices)) {
      index <- indices[[i]]
      branch_rate_trees[[i]] <- read.extended.newick(df$branch_rates[[index]])
    }
    
    ## calculate the mean squared error
    tree <- branch_rate_trees[[1]]
    tree$annotations$netdiv <- apply(sapply(branch_rate_trees, function(x)
      x$annotations$netdiv),
      1,
      mean)
    
    ground_truth <- true_branch_rates(tree)
    ground_truth$node <- ground_truth$child
    
    tree$annotations <- dplyr::left_join(tree$annotations, ground_truth, by = "node")
    mean_squared_error <- mean((tree$annotations$netdiv - tree$annotations$true_netdiv)^2,
                               na.rm = TRUE)
    mean_absolute_error <- mean(abs(tree$annotations$netdiv - tree$annotations$true_netdiv),
                               na.rm = TRUE)
    
    munged_data[[idx]] <- 
      tibble(
        "mean_squared_error" = mean_squared_error,
        "mean_absolute_error" = mean_absolute_error,
             "ntip" = Ntip(tree),
             "validation" = analysis_index,
             "replicate_index" = replicate_index
             )
    idx <- idx + 1;
  }
}

munged_df <- dplyr::bind_rows(munged_data)

munged_df$validation <- factor(munged_df$validation, levels = c("zero", "one", "two", "three"))

#munged_df$validation
library(ggplot2)

p <- ggplot(munged_df, aes(x = ntip, y = mean_absolute_error, col = validation)) +
  theme_classic() +
  geom_point() +
  #facet_wrap(vars(validation)) +
  geom_smooth(method = "lm", alpha = 0.25) +
  scale_x_log10() +
  theme(legend.position = c(0.15, 0.8)) +
  labs(y = "mean absolute error (netdiv rate)", x = "number of tips")
p

plot(munged_df$ntip, munged_df$mean_squared_error)

load("output/mcmc_validation_three_20.rda")
load("output/mcmc_validation_three_19.rda")

library(ggplot2)
tr <- fastreadbeast::read_beast_string(df$branch_rates[[200]])
ggtree::ggtree(tr, aes(color = netdiv))



fpaths <- Sys.glob("data/simulations/grafts/backbone/*.tre")
trees <- lapply(fpaths, ape::read.tree)
sort(sapply(trees, ape::Ntip))





