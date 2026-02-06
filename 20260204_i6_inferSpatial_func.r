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

make_pair_counts <- function(df, g1, g2) {
  wide <- df %>%
    mutate(
      state = case_when(
        state == 6 ~ 1,
        state == 5 ~ 1,
        state == 4 ~ 1,
        state == 3 ~ 0,
        state == 2 ~ 1,
        state == 1 ~ 1,
        TRUE ~ state
      )
    ) %>%
    filter(cell_group_name %in% c(g1, g2)) %>%
    select(gene, cell_group_name, state) %>%
    pivot_wider(
      names_from  = cell_group_name,
      values_from = state,
      values_fill = 0,
      values_fn   = list(state = dplyr::first)
    )

  tab <- wide %>%
    group_by(across(all_of(c(g1, g2)))) %>%
    summarise(n = dplyr::n(), .groups = "drop") %>%
    dplyr::rename(x = !!g1, y = !!g2) %>%
    mutate(x = as.character(x), y = as.character(y)) %>%
    complete(x = lvl3, y = lvl3, fill = list(n = 0)) %>%
    mutate(
      cell = paste0(x, y),   # "00","01","10","11"
      group1 = g1,
      group2 = g2
    ) %>%
    # ---- remove "00" before percent calculation ----
    mutate(percent = ifelse(cell != "00", 100 * n / sum(n[cell != "00"]), NA))

  tab
}


ordered_combn <- function(x, m = 2) {
  # Generate all ordered combinations (permutations)
  perms <- gtools::permutations(length(x), m, x)
  
  # Convert to list of character vectors like combn(..., simplify = FALSE)
  out <- split(perms, seq(nrow(perms)))
  out <- lapply(out, as.character)
  return(out)
}



make_matrix <- function(df, cell_type, all_groups) {
  wide <- df %>%
    filter(cell == cell_type) %>%
    select(group1, group2, percent) %>%
    pivot_wider(
      names_from = group2,
      values_from = percent,
      values_fill = 0
    ) %>%
    complete(group1 = all_groups, fill = list(percent = 0)) %>%
    arrange(factor(group1, levels = all_groups))

  # Convert to data.frame and enforce square matrix
  mat <- as.data.frame(wide)
  rownames(mat) <- mat$group1
  mat <- mat[, setdiff(colnames(mat), "group1"), drop = FALSE]

  # Ensure all_groups appear as columns too
  missing_cols <- setdiff(all_groups, colnames(mat))
  if (length(missing_cols) > 0) {
    for (mc in missing_cols) {
      mat[[mc]] <- 0
    }
  }

  # Reorder rows and cols in the same order
  mat <- mat[all_groups, all_groups, drop = FALSE]
  as.matrix(mat)
}





extract_directional_pairs <- function(mat_10, mat_11,
                                      values_mat10 = c(1,1,1,1,15,10,15,20,25,30,30),
                                      values_mat11 = c(95,90,80,70,60,30,30,25,20,15,10)) {
  results <- list()
  seen_pairs <- character()

  for (i in seq_along(values_mat10)) {
    thr10 <- values_mat10[i]
    thr11 <- values_mat11[i]

    cond <- (mat_10 < thr10) & (mat_11 > thr11)
    idx <- which(cond, arr.ind = TRUE)

    if (nrow(idx) > 0) {
      pairs <- data.frame(
        level   = i,
        group1  = rownames(mat_10)[idx[,1]],
        group2  = colnames(mat_10)[idx[,2]],
        mat10   = mat_10[idx],
        mat11   = mat_11[idx],
        stringsAsFactors = FALSE
      )

      pairs$key <- paste(pairs$group1, pairs$group2, sep = "_")
      pairs <- pairs[!(pairs$key %in% seen_pairs), ]

      if (nrow(pairs) > 0) {
        seen_pairs <- c(seen_pairs, pairs$key)
        results[[i]] <- pairs
      }
    }
  }

  # Combine & apply selection rule
  final_results <- dplyr::bind_rows(results) %>%
    dplyr::select(level, group1, group2, mat10, mat11) %>%
    dplyr::group_by(group2) %>%
    dplyr::arrange(mat10, .by_group = TRUE) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(level)

  return(final_results)
}

score_directional_lineage <- function(mat_10, mat_11, mat_01,
                                      loss_penalty = 2.5,
                                      gain_penalty = 0.5,
                                      min_score = NULL,
                                      min_mat11 = 10) {
  # Compute composite score for all pairs
  # Higher score = stronger parent→child signal
  # mat_11: shared CNVs (reward)
  # mat_10: putative losses (penalize)
  # mat_01: putative gains (slightly penalize)
  
  reward <- mat_11 * (mat_11 < 60)
  loss_penalty_term <- loss_penalty * mat_10
  gain_penalty_term <- gain_penalty * mat_01
  
  score_mat <- reward - loss_penalty_term - gain_penalty_term
  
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
    slice(1) %>%
    ungroup() %>%
    arrange(desc(score))
  
  return(final_results)
}


# build_newick_from_results <- function(final_results) {

#   # 1) Build a clean edge table
#   edges <- final_results %>%
#     distinct(group1, group2, .keep_all = TRUE) %>%
#     transmute(
#       parent = group1,
#       child  = group2,
#       level  = coalesce(level, Inf),
#       mat10  = coalesce(mat10, Inf),
#       mat11  = coalesce(mat11, -Inf)
#     )

#   # 2) Validate DAG (no cycles)
#   g <- graph_from_data_frame(edges, directed = TRUE)
#   if (!igraph::is_dag(g)) stop("❌ The parent→child edges contain a cycle. Cannot make a Newick tree.")
build_newick_from_results <- function(final_results) {
  edges <- final_results %>%
    distinct(group1, group2, .keep_all = TRUE) %>%
    transmute(
      parent = group1,
      child  = group2,
      level  = coalesce(level, Inf),
      mat10  = coalesce(mat10, Inf),
      mat11  = coalesce(mat11, -Inf)
    )
  
  # Build graph incrementally, skipping edges that create cycles
  g <- make_empty_graph(directed = TRUE)
  g <- add_vertices(g, length(unique(c(edges$parent, edges$child))))
  V(g)$name <- unique(c(edges$parent, edges$child))
  
  for (i in 1:nrow(edges)) {
    test_g <- add_edges(g, c(edges$parent[i], edges$child[i]))
    if (igraph::is_dag(test_g)) {
      g <- test_g
    } else {
      message("Skipping edge ", edges$parent[i], " → ", edges$child[i], " (creates cycle)")
    }
  }
  

  # 3) Identify roots (nodes that never appear as child)
  roots <- setdiff(edges$parent, edges$child)
  if (length(roots) == 0) stop("❌ No root found — every node appears as a child. Check your edges.")

  # 4) Recursive builder
  to_newick <- function(node, edges, visited = character()) {
    if (node %in% visited) stop("Cycle detected during recursion (should not happen in a DAG).")

    kids <- edges %>%
      filter(parent == node) %>%
      arrange(level, mat10, desc(mat11), child) %>%
      pull(child)

    if (length(kids) == 0) {
      return(node) # leaf
    } else {
      subtrees <- vapply(
        kids,
        function(ch) to_newick(ch, edges, c(visited, node)),
        character(1)
      )
      return(paste0("(", paste(subtrees, collapse = ","), ")", node))
    }
  }

  # 5) Build Newick string for single or multiple roots
  newick <-
    if (length(roots) == 1) {
      paste0(to_newick(roots, edges), ";")
    } else {
      paste0(
        "(",
        paste(vapply(roots, to_newick, edges = edges, character(1)), collapse = ","),
        ")ROOT;"
      )
    }

  cat(newick, "\n")
  invisible(newick)
}





build_newick_from_scores <- function(final_results, min_score = 0) {
  
  # Filter by minimum score threshold
  edges <- final_results %>%
    filter(score >= min_score) %>%
    distinct(group1, group2, .keep_all = TRUE) %>%
    transmute(
      parent = group1,
      child  = group2,
      score  = score,
      mat10  = mat10,
      mat11  = mat11
    ) %>%
    arrange(desc(score))  # process highest confidence edges first
  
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


#######################
# SIMILARITY FUNCTION
#######################


#--------------------------------#
# 1. Preprocess CNV data
#--------------------------------#
filter_cnv_data <- function(df_cnv, min_cells = 10) {
  df_cnv %>%
    filter(n_cells > min_cells & !is.na(n_cells)) %>%
    dplyr::rename(ID = cell_group_name,
           chrom = chr,
           loc_start = start,
           loc_end = end,
           cnv_state = state)
}

#--------------------------------#
# 2. Build GRanges per subclone
#--------------------------------#

make_granges_list <- function(df_filtered) {
  make_gr <- function(sample_df) {
    GRanges(
      seqnames = sample_df$chrom,
      ranges = IRanges(start = sample_df$loc_start, end = sample_df$loc_end),
      cnv_state = sample_df$cnv_state,
      ID = rep(sample_df$ID[1], nrow(sample_df))
    )
  }
  lapply(split(df_filtered, df_filtered$ID), make_gr)
}

#--------------------------------#
# 3. Harmonize genomic windows
#--------------------------------#
harmonize_windows <- function(gr_list) {
  all_gr <- GenomicRanges::reduce(unlist(GRangesList(y), use.names=FALSE))
  all_gr$size <- width(all_gr)
  all_gr
}

#--------------------------------#
# 4. Map CNV states to unified windows
#--------------------------------#
map_sample_to_windows <- function(gr, all_gr) {
  ov <- findOverlaps(all_gr, gr)
  states <- rep(0, length(all_gr))
  states[queryHits(ov)] <- gr$cnv_state[subjectHits(ov)]
  states
}

build_cnv_matrix <- function(gr_list, all_gr) {
  mat <- sapply(gr_list, map_sample_to_windows, all_gr = all_gr)
  rownames(mat) <- paste0(seqnames(all_gr), ":", start(all_gr), "-", end(all_gr))
  mat
}

#--------------------------------#
# 5. Compute directional similarity
#--------------------------------#
compute_similarity <- function(mat, sizes) {
  samples <- colnames(mat)
  n <- length(samples)
  
  # Initialize sensitivity matrix
  sens_mat <- matrix(0, n, n, dimnames = list(samples, samples))
  
  # --- Loop over sample pairs ---
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      a <- mat[, i]  # profile A (row)
      b <- mat[, j]  # profile B (column)
      
      # --- Sensitivity: how much of B’s CNVs are captured by A ---
      mask_b <- (b != 0)
      sens_mat[i, j] <- if (any(mask_b)) {
        num <- sum(sizes[mask_b] * (a[mask_b] * b[mask_b]))
        denom <- sum(sizes[mask_b])
        round(num / denom, 2)
      } else {
        0
      }
    }
  }
  
  return(sens_mat)
}



#--------------------------------#
# 6. Plot and save heatmap
#--------------------------------#
plot_similarity_heatmap <- function(mat, title, outfile) {
  p <- pheatmap(
    mat,
    color = colorRampPalette(c("blue", "white", "red"))(50),
    breaks = seq(-1, 1, length.out = 51),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    display_numbers = TRUE,
    number_format = "%.2f",
    number_color = "black",
    fontsize_number = 8,
    main = title
  )
  
  png(outfile, width = 2000, height = 1800, res = 300)
  print(p)
  dev.off()
}

#--------------------------------#
# 7. Extract high-similarity pairs
#--------------------------------#
extract_high_similarity <- function(sens_mat, thr = 0.80, out_file = NULL) {
  sens_df <- as.data.frame(as.table(sens_mat)) 
  
  high_sim <- sens_df %>%
    filter(Freq >= thr, Var1 != Var2) %>%
    arrange(desc(Freq))
  
  if (!is.null(out_file) && nrow(high_sim) > 0) {
    fwrite(high_sim, out_file, sep = ",")
    message("→ Saved ", nrow(high_sim), " high-similarity pairs.")
  } else if (nrow(high_sim) == 0) {
    message("→ No pairs ≥ ", thr)
  }
  
  high_sim
}

#--------------------------------#
# 8. Wrapper to run full analysis
#--------------------------------#
run_cnv_similarity <- function(df_cnv, base_dir,patient_id = NULL,thr = 0.50) {
  plot_dir <- file.path(base_dir, "plots")
  if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
  
  message("Running CNV similarity on df_cnv...")

  df_filtered <- filter_cnv_data(df_cnv)
  gr_list <- make_granges_list(df_filtered)
  all_gr <- harmonize_windows(gr_list)
  cnv_matrix <- build_cnv_matrix(gr_list, all_gr)
  
  sim <- compute_similarity(cnv_matrix, all_gr$size)

  plot_similarity_heatmap(
    sim,
    "CNV Sensitivity (A vs B)",
    file.path(plot_dir,  paste0(patient_id,"CNV_sensitivity.png"))
  )
  
  extract_high_similarity(
    sim,
    thr,
    out_file = file.path(plot_dir, paste0(patient_id,"_high_similarity_pairs.csv"))
  )
  
  message("Finished CNV similarity analysis.")
  invisible(sim)
}


merge_cnv_groups <- function(df_cnv, group1, group2) {
  # --- Extract data for each group
  df1 <- subset(df_cnv, cell_group_name == group1)
  df2 <- subset(df_cnv, cell_group_name == group2)

  n_cells_sum = unique(df1$n_cells) + unique(df2$n_cells)
  
  # --- Helper to build GRanges
  make_gr <- function(df) {
    gr <- GRanges(
      seqnames = df$chr,
      ranges   = IRanges(start = df$start, end = df$end)
    )
    mcols(gr) <- df[, c("cell_group_name", "gene_region_name", "state", "gene")]
    gr
  }
  
  gr1 <- make_gr(df1)
  gr2 <- make_gr(df2)
  
  # --- Merge & clean
  merged <- bind_ranges(gr1, gr2) %>%
    arrange(seqnames, start)
  
  merged_dedup <- merged %>%
    as_tibble() %>%
    distinct(seqnames, start, end, gene, state, .keep_all = TRUE) %>%
    filter(state != 2) %>%
    as_granges()
  
  # --- Find duplicated genes
  dups <- merged_dedup %>%
    mcols() %>%
    as_tibble() %>%
    count(gene) %>%
    filter(n > 1) %>%
    pull(gene)
  
  merged_check <- merged_dedup[mcols(merged_dedup)$gene %in% dups]
  merged_check_group1 <- merged_check[mcols(merged_check)$cell_group_name == group1]
  
  # --- Combine back, preferring group1
  merged_final <- merged_dedup[!mcols(merged_dedup)$gene %in% dups]
  merged_final <- c(merged_final, merged_check_group1)
  merged_final <- sort(merged_final)
  
  # --- Convert back to tibble & rebuild df_cnv_updated
  df_final <- as_tibble(merged_final) %>%
    transmute(
      cell_group_name = group1,
      gene_region_name = gene_region_name,
      state = state,
      gene = gene,
      chr = as.character(seqnames),
      start = start,
      end = end,
      n_cells = n_cells_sum
    )
  
  df_cnv_updated <- df_cnv %>%
    filter(!cell_group_name %in% c(group1, group2)) %>%
    bind_rows(df_final)
  
  return(df_cnv_updated)
}



find_top_reciprocal_pair <- function(df) {
  df %>%
    inner_join(df, by = c("Var1" = "Var2", "Var2" = "Var1"), suffix = c("_x", "_y")) %>%
    filter(Var1 < Var2) %>%
    mutate(Freq_mean = (Freq_x + Freq_y) / 2) %>%
    arrange(desc(Freq_mean)) %>%
    slice(1) %>%
    select(Var1, Var2)
}

