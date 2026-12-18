## Validation of the CALDR model
#
# Setup zero:  simulate backbone trees from the CBD model
#              use this to test for false positive inference
#
# Setup one:   simulate a tree with __one__ background shift
#              event (lambda upshift), and simulate unrelated, binary 
#              Mkv model trait.
#
# Setup two:   Simulate a tree with one trait change event.
#              No background shift events.
#
# Setup three: Simulate a tree with two events:
#              - one background shift event
#              - one trait change event

# some setup functions

library(TESS)
library(ape)

set.seed(1234)

## find all active lineages at time t
## and draw a node index at random (uniform)
draw_random_node <- function(time1, phy){
  nd <- node.depth.edgelength(phy)
  is_active <- apply(phy$edge, 1, function(x) (nd[x[1]] < time1) && (nd[x[2]] > time1))
  active_branch_indices <- which(is_active)
  
  edge_index <- sample(active_branch_indices, 1)
  node_index <- phy$edge[edge_index,1]
  return(node_index)
}

## graft a young tree onto an older tree
graft_tree <- function(old_tree, young_tree, break_time, suffix = "x"){
  node_index <- draw_random_node(break_time, old_tree)
  
  nd <- node.depth.edgelength(old_tree)
  old_height <- max(nd)
  
  ## add some extra tip label
  young_tree$tip.label <- paste0(young_tree$tip.label, suffix)
  
  ## ensure that the grafted tree stays ultrametric
  time_node_to_present <- old_height - nd[node_index] 
  young_height <- max(node.depth.edgelength(young_tree))
  delta_time <- time_node_to_present - young_height
  young_tree$root.edge <- delta_time
  
  hybrid_tree <- bind.tree(old_tree, young_tree, where = node_index)
  
  ## find the polytomy
  tbl <- table(hybrid_tree$edge[,1])
  polytomy_node <- as.numeric(names(tbl)[which.max(tbl)])
  
  ## find the tips in one of the subtrees descending from node_index
  left_branch <- which(hybrid_tree$edge[,1] == polytomy_node)[2]
  left_node <- hybrid_tree$edge[left_branch,2]
  
  if (left_node > length(hybrid_tree$tip.label)){
    tips_to_drop <- extract.clade(hybrid_tree, left_node)$tip.label
  }else{
    tips_to_drop <- hybrid_tree$tip.label[[left_node]]
  }
  
  ## drop those tips from the old tree
  if (any(grepl("x", tips_to_drop))){
    stop("error")  
  }
  hybrid_tree <- drop.tip(hybrid_tree, tips_to_drop, collapse.singles = TRUE) 
  
  return(hybrid_tree)
}

sim_mkv_trait <- function(phy, rate, max_tries = 1000){
  Q <- matrix(c(-rate, rate,
                 rate, -rate), nrow = 2, byrow = TRUE,
              dimnames = list(c("0", "1"), c("0", "1")))

  for (k in seq_len(max_tries)){
    root_state <- sample(c("0", "1"), 1) ## stationary distribution is (0.5, 0.5)
    x <- rTraitDisc(phy, model = Q, states = c("0", "1"),
                    root.value = which(c("0", "1") == root_state),
                    ancestor = FALSE)
    ## Mkv: only keep datasets where the trait is variable
    if (length(unique(x)) == 2){
      return(x)
    }
  }
  stop("could not simulate a variable trait")
}

## simulate backbone trees 
age <- 60

tr <- tess.sim.age(n = 20, age = age, lambda = 0.325, mu = 0.235)

backbone_trees <- list()
j = 1; for (i in seq_along(tr)){
  if (length(tr[[i]]$tip.label) > 99){ ## discard too small trees
    backbone_trees[[j]] = tr[[i]]
    j = j + 1
  }
}

## simulate high-diversity trees for a short time 
high_div_lambda_trees <- tess.sim.age(n = 20, age = 15, lambda = 0.52, mu = 0.235)
high_div_lambda_trees2 <- tess.sim.age(n = 20, age = 15, lambda = 0.5705, mu = 0.235, MRCA = F, maxTaxa = 700)
#high_div_lambda_trees3 <- tess.sim.age(n = 20, age = 15, lambda = 0.73, mu = 0.4, MRCA = F)
#sapply(high_div_lambda_trees3, Ntip) |> mean()
#sapply(high_div_lambda_trees3, Ntip) |> sort()

#high_div_mu_trees <- tess.sim.age(n = 20, age = 15, lambda = 0.325, mu = 0.0)
## simulate low-diversity trees for a longer time (so we might have a chance of recovering them)
#low_div_trees <- tess.sim.age(n = 500, age = 40, lambda = 0.13, mu = 0.235)

expected_number_of_tips <- function(lambda, mu, age, num_starting_lineages = 2){
  res <- num_starting_lineages * (1 + (lambda/(lambda-mu))*(exp(age*(lambda-mu))-1))
  return(res)
}
expected_number_of_tips(0.325, 0.235, 60)
expected_number_of_tips(0.52, 0.235, 15)
expected_number_of_tips(0.5705, 0.235, 15, num_starting_lineages = 1)
#expected_number_of_tips(0.325, 0.0, 15)
#expected_number_of_tips(0.13, 0.235, 40)


upshift_unobserved_trees <- list()
for (i in 1:20){
  upshift_unobserved_trees[[i]] <- graft_tree(backbone_trees[[i]], high_div_lambda_trees[[i]], 45)
}

plot.phylo(upshift_unobserved_trees[[10]], show.tip.label = FALSE)

ntip1 <- sapply(backbone_trees, function(x) length(x$tip.label))
ntip2 <- sapply(upshift_unobserved_trees, function(x) length(x$tip.label))

## save the backbone trees to file
for (i in seq_along(backbone_trees)){
  trait_rate <- 0.02   ## symmetric transition rate between states 0 and 1
  x <- sim_mkv_trait(backbone_trees[[i]], trait_rate)
  
  ## first write the tree 
  fpath <- paste0("data/simulations/grafts/backbone/", i, ".tre")
  write.tree(backbone_trees[[i]], fpath) 
  
  ## second write the trait data 
  fpath <- paste0("data/simulations/grafts/backbone/", i, ".csv")
  df <- data.frame(taxon = names(x), state = as.integer(as.character(x)))
  write.csv(df, fpath, row.names = FALSE, quote = FALSE)
}
  

  #fpath <- paste0("data/simulations/grafts/upshift_mu/", i, ".tre")
  #write.tree(upshift_mu_trees[[i]], fpath) 
  
  #fpath <- paste0("data/simulations/grafts/downshift/", i, ".tre")
  #write.tree(downshift_trees[[i]], fpath) 


## Setup one, trait part: simulate a binary trait that is unrelated to the
## diversification process (symmetric Mk model, conditioned on both states
## being observed, i.e. the Mkv ascertainment bias correction)


upshift_unobserved_traits <- list()
for (i in seq_along(upshift_unobserved_trees)){
  
  trait_rate <- 0.02   ## symmetric transition rate between states 0 and 1
  x <- sim_mkv_trait(upshift_unobserved_trees[[i]], trait_rate)
  upshift_unobserved_traits[[i]] <- x
 
  ## first write the tree 
  fpath <- paste0("data/simulations/grafts/upshift_unobserved/", i, ".tre")
  write.tree(upshift_unobserved_trees[[i]], fpath) 

  ## second write the trait data 
  fpath <- paste0("data/simulations/grafts/upshift_unobserved/", i, ".csv")
  df <- data.frame(taxon = names(x), state = as.integer(as.character(x)))
  write.csv(df, fpath, row.names = FALSE, quote = FALSE)
}

## quick check: plot one tree with the simulated trait at the tips
plot.phylo(upshift_unobserved_trees[[1]], show.tip.label = FALSE, type = "fan")
#ggtree(upshift_observed_trees[[1]], layout = "circular") 
tiplabels(pch = 19, col = c("steelblue", "firebrick")[as.integer(as.character(upshift_unobserved_traits[[1]])) + 1], cex = 0.4)

## Setup two: tree with trait-dependent diversification 
##            instead of modeling using BiSSE, we assign
##            the in-clade to the trait state one, and the
##            out-group to the trait state two
upshift_observed_traits <- list()
for (i in seq_along(upshift_unobserved_trees)){
  phy <- upshift_unobserved_trees[[i]]
  trait <- ifelse(grepl("x", phy$tip.label), "1", "0")
  names(trait) <- phy$tip.label
  upshift_observed_traits[[i]] <- trait
  
  ## first write the tree 
  fpath <- paste0("data/simulations/grafts/upshift_observed/", i, ".tre")
  write.tree(upshift_unobserved_trees[[i]], fpath) 

  ## second write the trait data 
  fpath <- paste0("data/simulations/grafts/upshift_observed/", i, ".csv")
  df <- data.frame(taxon = names(trait), state = as.integer(as.character(trait)))
  write.csv(df, fpath, row.names = FALSE, quote = FALSE)
}

# save to file

## Setup three: two events: one background rate shift event, and one shift event
##              that corresponds to the observed trait
trait_and_background_trees <- list()
for (i in 1:20){
  phy <- graft_tree(backbone_trees[[i]], high_div_lambda_trees[[i]], 45)
  phy <- graft_tree(phy, high_div_lambda_trees[[i]], 45, suffix = "z")
  
  trait_and_background_trees[[i]] <- phy
}

## save them to a file
trait_and_background_traits <- list()
for (i in seq_along(trait_and_background_trees)){
  phy <- trait_and_background_trees[[i]]
  trait <- ifelse(grepl("x", phy$tip.label), "1", "0")
  names(trait) <- phy$tip.label
  trait_and_background_traits[[i]] <- trait
  
  ## first write the tree 
  fpath <- paste0("data/simulations/grafts/trait_and_background/", i, ".tre")
  write.tree(trait_and_background_trees[[i]], fpath) 

  ## second write the trait data 
  fpath <- paste0("data/simulations/grafts/trait_and_background/", i, ".csv")
  df <- data.frame(taxon = names(trait), state = as.integer(as.character(trait)))
  write.csv(df, fpath, row.names = FALSE, quote = FALSE)
}



## some quick plots
fpaths <-Sys.glob("data/simulations/grafts/*/1.tre")
tr <- lapply(fpaths, read.tree)
par(mfrow=c(1,3))
plot.phylo(tr[[1]], show.tip.label = F, main = paste0("backbone (n=", length(tr[[1]]$tip.label), ")"))
plot.phylo(tr[[2]], show.tip.label = F, main = paste0("downshift (n=", length(tr[[2]]$tip.label), ")"))
plot.phylo(tr[[3]], show.tip.label = F, main = paste0("upshift (n=", length(tr[[3]]$tip.label), ")"))


## plot some more
par(mfrow = c(1,1))

hist(ntip2 - ntip3)

par(mfrow = c(2,1))
upshift_tips1 <- sapply(high_div_lambda_trees, function(x) length(x$tip.label))
upshift_tips2 <- sapply(high_div_mu_trees, function(x) length(x$tip.label))
hist(upshift_tips1, main = paste0("model w/ high lambda, mean ntip = ",mean(upshift_tips1)), breaks = 30, xlim = c(0.0, 1500))
hist(upshift_tips2, main = paste0("model w/ low lambda, mean ntip = ",mean(upshift_tips2)), breaks = 30, xlim = c(0.0, 1500))

var(upshift_tips1)
var(upshift_tips2)

mean(upshift_tips1)
mean(upshift_tips2)



hist(ntip3, main = "upshift (mu)", breaks = 30)
mean(ntip2)
mean(ntip3)
