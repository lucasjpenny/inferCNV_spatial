library(dplyr)
library(GenomicRanges)
library(pheatmap)
library(data.table)
library(stringr)
library(tibble)
library(plyranges)


lvl3 <- c("0","1")

# State 1: 0x: complete loss
# State 2: 0.5x: loss of one copy
# State 3: 1x: neutral
# State 4: 1.5x: addition of one copy
# State 5: 2x: addition of two copies
# State 6: 3x: essentially a placeholder for >2x copies but modeled as 3x.

ordered_combn <- function(x, m = 2) {
  # Generate all ordered combinations (permutations)
  perms <- gtools::permutations(length(x), m, x)
  
  # Convert to list of character vectors like combn(..., simplify = FALSE)
  out <- split(perms, seq(nrow(perms)))
  out <- lapply(out, as.character)
  return(out)
}

make_pair_counts_fast_exact <- function(df, g1, g2, lvl3 = c("0","1")) {
  dt <- as.data.table(df)

  # match dplyr::first semantics by preserving input row order
  dt[, orig_row__ := .I]

  # recode exactly as your case_when (effectively: state==3 -> 0, else -> 1)
  # keep TRUE ~ state behavior: if state not in 1:6, keep it as-is
  dt[, state2__ := fifelse(state == 3, 0L,
                   fifelse(state %in% c(1L,2L,4L,5L,6L), 1L, as.integer(state)))]

  # filter to the two groups and only required cols
  dt <- dt[cell_group_name %chin% c(g1, g2), .(gene, cell_group_name, state2__, orig_row__)]

  # if nothing, return completed zero table identical to your intent
  if (nrow(dt) == 0L) {
    out <- CJ(x = lvl3, y = lvl3)
    out[, `:=`(
      n = 0L,
      cell = paste0(x, y),
      group1 = g1,
      group2 = g2,
      percent = NA_real_
    )]
    out[cell != "00", percent := NA_real_] # denom would be 0 in your code; keep NA
    return(as.data.frame(out))
  }

  # values_fn = dplyr::first: for each (gene, group) keep first in original order
  setorder(dt, orig_row__)
  dt <- dt[, .(state = state2__[1L]), by = .(gene, cell_group_name)]

  # pivot_wider with values_fill = 0 for missing group per gene
  # build a wide table with columns named exactly g1 and g2
  d1 <- dt[cell_group_name == g1, .(gene, x = state)]
  d2 <- dt[cell_group_name == g2, .(gene, y = state)]
  wide <- merge(d1, d2, by = "gene", all = TRUE)
  wide[is.na(x), x := 0L]
  wide[is.na(y), y := 0L]

  # group_by(across(all_of(c(g1,g2)))) %>% summarise(n=n())
  tab <- wide[, .(n = .N), by = .(x, y)]

  # rename + mutate x/y as character, complete over lvl3
  tab[, `:=`(x = as.character(x), y = as.character(y))]
  out <- CJ(x = lvl3, y = lvl3)[tab, on = .(x, y)]
  out[is.na(n), n := 0L]

  # cell/group labels + percent excluding "00"
  out[, `:=`(
    cell = paste0(x, y),
    group1 = g1,
    group2 = g2
  )]
  denom <- out[cell != "00", sum(n)]
  out[, percent := fifelse(cell != "00" & denom > 0, 100 * n / denom, NA_real_)]

  as.data.frame(out)
}


make_matrix_fast <- function(df, cell_type, all_groups, idx, agg = c("last","sum","max","mean")) {
  agg <- match.arg(agg)
  n <- length(all_groups)  
  sub <- df[df$cell == cell_type, c("group1","group2","percent")]
  if (nrow(sub) == 0L) {
    return(matrix(0, n, n, dimnames = list(all_groups, all_groups)))
  }

  i <- idx[sub$group1]
  j <- idx[sub$group2]

  mat <- matrix(0, n, n, dimnames = list(all_groups, all_groups))

  # If you can guarantee uniqueness of (group1, group2) per cell_type, this is fastest:
  # mat[cbind(i, j)] <- sub$percent

  # If duplicates can exist, choose an aggregation:
  if (agg == "last") {
    mat[cbind(i, j)] <- sub$percent
  } else {
    key <- i + (j - 1L) * n
    if (agg == "sum")  val <- tapply(sub$percent, key, sum)
    if (agg == "max")  val <- tapply(sub$percent, key, max)
    if (agg == "mean") val <- tapply(sub$percent, key, mean)

    k <- as.integer(names(val))
    ii <- ((k - 1L) %% n) + 1L
    jj <- ((k - 1L) %/% n) + 1L
    mat[cbind(ii, jj)] <- as.numeric(val)
  }

  mat
}





score_directional_lineage <- function(mat_10, mat_11, mat_01,
                                      loss_penalty = 2.5,
                                      gain_reward = 0.5,
                                      min_score = NULL,
                                      min_mat11 = 0.05) {
  # Compute composite score for all pairs
  # Higher score = stronger parent→child signal
  # mat_11: shared CNVs (reward)
  # mat_10: putative losses (penalize)
  # mat_01: putative gains (slightly penalize)
  
  
  loss_penalty_term <- loss_penalty * mat_10
  gain_reward_term <- gain_reward * mat_01
  
  score_mat <- mat_11 - loss_penalty_term - gain_reward_term
  
  # Convert to long format
  pairs <- expand.grid(
    group1 = rownames(score_mat),
    group2 = colnames(score_mat),
    stringsAsFactors = FALSE
  ) %>%
    filter(group1 != group2) %>%
    mutate(
      mat10 = mapply(function(g1, g2) mat_10[g1, g2], group1, group2),
      mat11 = mapply(function(g1, g2) mat_11[g1, g2], group1, group2),
      mat01 = mapply(function(g1, g2) mat_01[g1, g2], group1, group2),
      score = mapply(function(g1, g2) score_mat[g1, g2], group1, group2)
    )
  
  # Filter: require minimum shared CNVs to even consider
  pairs <- pairs %>%
    filter(mat11 >= min_mat11)
  
  # Apply score threshold if provided
  if (!is.null(min_score)) {
    pairs <- pairs %>%
      filter(score >= min_score)
  }
  
  # For each child (group2), select best parent (highest score)
  final_results <- pairs %>%
    group_by(group2) %>%
    arrange(desc(score), .by_group = TRUE) %>%
    slice(1:10) %>%
    ungroup() %>%
    arrange(desc(score))
  
  return(final_results)
}





build_newick_from_scores <- function(final_results, min_score = 0,max_score = 99) {
  
  # Filter by minimum score threshold
  edges <- final_results %>%
    arrange(desc(score)) %>%  # process highest confidence edges first
    filter(score >= min_score & score < max_score) %>%
    distinct(group1, group2, .keep_all = TRUE) %>%
    transmute(
      parent = group1,
      child  = group2,
      score  = score,
      mat10  = mat10,
      mat11  = mat11
    ) 
    
  
  if (nrow(edges) == 0) {
    stop("No edges remain after score filtering.")
  }
  
  # Build graph incrementally, skipping edges that create cycles
  # Process in score order so higher-confidence edges take priority
  all_nodes <- unique(c(edges$parent, edges$child))
  g <- make_empty_graph(directed = TRUE)
  g <- add_vertices(g, length(all_nodes))
  V(g)$name <- all_nodes
  
  kept_edges <- list()
  
  for (i in 1:nrow(edges)) {
    test_g <- add_edges(g, c(edges$parent[i], edges$child[i]))
    if (igraph::is_dag(test_g)) {
      g <- test_g
      kept_edges[[length(kept_edges) + 1]] <- edges[i, ]
    } else {
      message("Skipping edge ", edges$parent[i], " → ", edges$child[i], " (creates cycle)")
    }
  }
  
  edges <- bind_rows(kept_edges)
  
  if (nrow(edges) == 0) {
    stop("No valid edges after cycle removal.")
  }
  
  # Identify roots (nodes that never appear as child)
  roots <- setdiff(edges$parent, edges$child)
  if (length(roots) == 0) {
    stop("No root found — every node appears as a child.")
  }
  
  # Recursive Newick builder
  # Sort children by descending score (highest confidence first)
  to_newick <- function(node, edges, visited = character()) {
    if (node %in% visited) {
      stop("Cycle detected during recursion.")
    }
    
    kids <- edges %>%
      filter(parent == node) %>%
      arrange(desc(score)) %>%
      pull(child)
    
    if (length(kids) == 0) {
      return(node)
    } else {
      subtrees <- vapply(
        kids,
        function(ch) to_newick(ch, edges, c(visited, node)),
        character(1)
      )
      return(paste0("(", paste(subtrees, collapse = ","), ")", node))
    }
  }
  
  # Build Newick string
  if (length(roots) == 1) {
    newick <- paste0(to_newick(roots, edges), ";")
  } else {
    # Multiple roots — wrap under synthetic root
    root_trees <- vapply(
      roots, 
      function(r) to_newick(r, edges), 
      character(1)
    )
    newick <- paste0("(", paste(root_trees, collapse = ","), ")ROOT;")
  }
  
  cat(newick, "\n")
  invisible(list(
    newick = newick,
    edges = edges,
    roots = roots
  ))
}


igraph_to_phylo <- function(g) {
  all_nodes <- igraph::V(g)$name
  out_degree <- igraph::degree(g, mode = "out")
  tips <- all_nodes[out_degree == 0]
  internal <- all_nodes[out_degree > 0]
  
  node_map <- setNames(
    c(seq_along(tips), seq_along(internal) + length(tips)),
    c(tips, internal)
  )
  
  el <- igraph::as_edgelist(g, names = TRUE)
  edges_phylo <- matrix(c(node_map[el[,1]], node_map[el[,2]]), ncol = 2)
  
  list(
    edge = edges_phylo,
    # edge.length = igraph::E(g)$weight,
    tip.label = tips,
    node.label = internal,  # <-- Add this for internal node names
    Nnode = length(internal)
  ) |> structure(class = "phylo")
}

                     compare_reconstruction <- function(scoring_matrix, true_newick) {
  # RECONSTRUCTION PIPELINE
  edges_df <- scoring_matrix %>%
    filter(score > -100 & score < 100) %>%
    select(from = group1, to = group2, weight = score) %>%
    arrange(desc(weight))
  
  cycle_free_edges <- tibble()
  processed_pairs <- character()
  
  for(i in 1:nrow(edges_df)) {
    edge <- edges_df[i, ]
    pair_id <- paste(sort(c(edge$from, edge$to)), collapse = "_")
    
    if(!pair_id %in% processed_pairs) {
      cycle_free_edges <- bind_rows(cycle_free_edges, edge)
      processed_pairs <- c(processed_pairs, pair_id)
    }
  }
  
  tree_edges <- cycle_free_edges %>%
    group_by(to) %>%
    slice_max(weight, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  reconstructed_dag <- graph_from_data_frame(tree_edges, directed = TRUE)
  
  # Convert true newick to DAG
  true_dag <- phylo_to_igraph(true_newick)
  
  # Calculate metrics
  shd_val <- shd(reconstructed_dag, true_dag)
  jaccard_val <- reachability_jaccard(reconstructed_dag, true_dag)
  
  return(c(shd = shd_val, jaccard = jaccard_val))
}

# Helper: Convert newick (phylo) to igraph DAG
phylo_to_igraph <- function(newick_string) {
  require(ape)
  require(igraph)
  
  # Read newick as phylo object
  phylo <- read.tree(text = newick_string)
  
  # Get node labels
  ntips <- length(phylo$tip.label)
  nnodes <- phylo$Nnode
  
  # Create full node name vector: tips (1:ntips) + internal nodes (ntips+1:ntips+nnodes)
  node_names <- c(phylo$tip.label, 
                  if(!is.null(phylo$node.label)) phylo$node.label 
                  else paste0("Node", 1:nnodes))
  
  # Convert edge matrix (integer indices) to node names
  edges_named <- data.frame(
    from = node_names[phylo$edge[,1]],
    to = node_names[phylo$edge[,2]]
  )
  
  # Create directed graph
  dag <- graph_from_data_frame(edges_named, directed = TRUE)
  
  return(dag)
}


reconstruct_dag <- function(scoring_matrix, 
                            score_min = -100, 
                            score_max = 100, 
                            plot = FALSE) {
  
  # Filter and prepare edges
  edges_df <- scoring_matrix %>%
    filter(score > score_min & score < score_max) %>%
    select(from = group1, to = group2, weight = score) %>%
    arrange(desc(weight))
  
  # STEP 1: Cycle elimination - keep higher-scoring direction
  cycle_free_edges <- tibble()
  processed_pairs <- character()
  
  for(i in 1:nrow(edges_df)) {
    edge <- edges_df[i, ]
    pair_id <- paste(sort(c(edge$from, edge$to)), collapse = "_")
    
    if(!pair_id %in% processed_pairs) {
      cycle_free_edges <- bind_rows(cycle_free_edges, edge)
      processed_pairs <- c(processed_pairs, pair_id)
    }
  }
  
  # STEP 2: Greedy max - keep best parent per child
  tree_edges <- cycle_free_edges %>%
    group_by(to) %>%
    slice_max(weight, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  # Build DAG
  g <- graph_from_data_frame(tree_edges, directed = TRUE)
  E(g)$weight <- tree_edges$weight
  
  # Optional plot
  if(plot) {
    l <- layout_as_tree(g)
    plot(g, 
         edge.label = round(E(g)$weight, 2),
         edge.arrow.size = 0.5,
         vertex.size = 10,
         vertex.label.cex = 0.7,
         layout = cbind(l[,2], l[,1]))
  }
  
  return(g)
}

# shd <- function(dag1, dag2) {
#   e1 <- get.edgelist(dag1)
#   e2 <- get.edgelist(dag2)
#   edges1 <- paste(e1[,1], e1[,2], sep = "->")
#   edges2 <- paste(e2[,1], e2[,2], sep = "->")
#   length(setdiff(edges1, edges2)) + length(setdiff(edges2, edges1))
# }

# reachability_jaccard <- function(dag1, dag2) {
#   r1 <- distances(dag1, mode = "out") < Inf
#   r2 <- distances(dag2, mode = "out") < Inf
#   sum(r1 & r2) / sum(r1 | r2)
# }

reachability_jaccard <- function(dag1, dag2) {
  # Get all unique nodes from both DAGs
  nodes1 <- V(dag1)$name
  nodes2 <- V(dag2)$name
  all_nodes <- sort(unique(c(nodes1, nodes2)))
  
  # Add missing nodes to each DAG (as isolated vertices)
  missing1 <- setdiff(all_nodes, nodes1)
  missing2 <- setdiff(all_nodes, nodes2)
  
  if(length(missing1) > 0) dag1 <- add_vertices(dag1, length(missing1), name = missing1)
  if(length(missing2) > 0) dag2 <- add_vertices(dag2, length(missing2), name = missing2)
  
  # Reorder vertices to match
  dag1 <- permute(dag1, match(all_nodes, V(dag1)$name))
  dag2 <- permute(dag2, match(all_nodes, V(dag2)$name))
  
  # Now compute reachability on aligned DAGs
  r1 <- distances(dag1, mode = "out") < Inf
  r2 <- distances(dag2, mode = "out") < Inf
  
  sum(r1 & r2) / sum(r1 | r2)
}

shd <- function(dag1, dag2) {
  # Get edges from both
  e1 <- get.edgelist(dag1)
  e2 <- get.edgelist(dag2)
  
  edges1 <- if(nrow(e1) > 0) paste(e1[,1], e1[,2], sep = "->") else character(0)
  edges2 <- if(nrow(e2) > 0) paste(e2[,1], e2[,2], sep = "->") else character(0)
  
  length(setdiff(edges1, edges2)) + length(setdiff(edges2, edges1))
}
