#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Agent-based model of advice network formation (Lazega corporate law firm data)
# and large-scale parallel parameter exploration.
#
# Usage:
#   Rscript abm_sweeps.R [options]
#   Rscript abm_sweeps.R --quick        # small test run (see below)
#   Rscript abm_sweeps.R --help
#
# Dependencies (see README.md): R, igraph, data.table, writexl, foreach,
# doParallel (the 'parallel' package ships with base R).
# ------------------------------------------------------------------------------

help_text <- "
Options (all optional; defaults in brackets):
  --data-dir=PATH         Folder containing ELadv.dat and ELattr.dat [data]
  --output-dir=PATH       Folder where results are written [output]
  --output-file=NAME      Name of the Excel summary file [metrics_summary.xlsx]
  --lib-path=PATH         Extra R library folder, e.g. ~/R/libs (useful on HPC)
  --cores=N               Number of parallel workers [detected cores - 1]
  --n-reps=N              Stochastic replications per parameter combination [20]
  --n-iter=N              Iterations per simulation [1000]
  --metric-every=N        Compute network metrics every N iterations [10]
  --seed=N                Base seed for reproducible runs [none]
  --quick                 Small test run: 2 parameter combinations, 2 replications,
                          100 iterations, at most 2 workers
  --install-missing       Install missing R packages instead of stopping
  -h, --help              Show this message

Full design (default): 6,250 parameter combinations x 20 replications
= 125,000 simulations of 1,000 iterations each.
"

# ---- 1. Configuration ---------------------------------------------------------

defaults <- list(
  data_dir        = "data",
  output_dir      = "output",
  output_file     = "metrics_summary.xlsx",
  lib_path        = "",
  cores           = max(1L, parallel::detectCores() - 1L, na.rm = TRUE),
  n_reps          = 20,
  n_iter          = 1000,
  metric_every    = 10,
  seed            = NA_real_,
  quick           = FALSE,
  install_missing = FALSE
)

parse_args <- function(defaults, args = commandArgs(trailingOnly = TRUE)) {
  opts <- defaults
  for (a in args) {
    if (a %in% c("-h", "--help")) {
      cat(help_text)
      quit(save = "no", status = 0)
    }
    m <- regmatches(a, regexec("^--([A-Za-z_-]+)(=(.*))?$", a))[[1]]
    if (length(m) == 0) stop("Unrecognised argument: ", a, "\n(see --help)")
    key <- gsub("-", "_", m[2])
    if (!key %in% names(defaults)) stop("Unknown option: --", m[2], "\n(see --help)")
    val <- m[4]
    if (is.logical(defaults[[key]])) {
      opts[[key]] <- if (nzchar(val)) as.logical(val) else TRUE
    } else if (is.numeric(defaults[[key]])) {
      if (!nzchar(val) || is.na(suppressWarnings(as.numeric(val)))) {
        stop("Option --", m[2], " needs a numeric value, e.g. --", m[2], "=10")
      }
      opts[[key]] <- as.numeric(val)
    } else {
      opts[[key]] <- val
    }
  }
  opts
}

opts <- parse_args(defaults)

# ---- 2. Packages --------------------------------------------------------------

# Optional extra library location (formerly hardcoded as ~/R/libs)
lib_path <- if (nzchar(opts$lib_path)) path.expand(opts$lib_path) else NULL
if (!is.null(lib_path)) {
  dir.create(lib_path, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib_path, .libPaths()))
}

required_pkgs <- c("igraph", "data.table", "writexl", "foreach", "doParallel")
missing_pkgs  <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  if (isTRUE(opts$install_missing)) {
    install.packages(missing_pkgs,
                     lib = if (is.null(lib_path)) .libPaths()[1] else lib_path,
                     repos = "https://cloud.r-project.org",
                     dependencies = TRUE)
  } else {
    stop("Missing R packages: ", paste(missing_pkgs, collapse = ", "),
         "\nInstall them, or re-run with --install-missing.")
  }
}

suppressPackageStartupMessages({
  library(igraph)
  library(writexl)
  library(data.table)
  library(parallel)
  library(doParallel)
  library(foreach)
})

# ---- 3. Model -----------------------------------------------------------------

# Function to run a single simulation
run_simulation <- function(
    sim_id,
    n,
    delta,
    sigma_zero,
    sigma_T1,
    sigma_T2,
    sigma_T3,
    xi_in,
    xi_out,
    p,
    q,
    r,
    theta,
    alpha_zero_adj,
    beta_zero_adj,
    n_iter = 1000,       # iterations per simulation
    metric_every = 10,   # network metrics are computed every 'metric_every' steps
    seed = NULL          # optional per-simulation seed (reproducibility)
) {

  if (!is.null(seed)) set.seed(seed)

  # igraph >= 2.0 renamed get.edge.ids() to get_edge_ids()
  edge_id <- if (exists("get_edge_ids", envir = asNamespace("igraph"), inherits = FALSE)) {
    igraph::get_edge_ids
  } else {
    igraph::get.edge.ids
  }

  # Create empty network
  adv_net_sim <- make_empty_graph(n)

  # Initialize status and skills variables
  alpha <- alpha_zero_adj
  beta <- beta_zero_adj

  # Initialize metrics dataframe
  # One row for the initial state (iteration 0) plus one row for every iteration
  # at which metrics are computed (iteration 1 and every 'metric_every' steps)
  metric_iters <- unique(c(1L, seq_len(n_iter %/% metric_every) * metric_every))
  metric_rows <- length(metric_iters) + 1
  metrics <- data.frame(
    iteration = numeric(metric_rows),
    n_gurus = numeric(metric_rows),
    n_partners = numeric(metric_rows),
    transitivity_net = numeric(metric_rows),
    centr_in = numeric(metric_rows),
    dens_net = numeric(metric_rows),
    centr_out = numeric(metric_rows),
    edges_net = numeric(metric_rows),
    modularity_net = numeric(metric_rows)
  )

  # Initialize first row with iteration 0 data
  metrics[1, ] <- c(0, 0, 0)

  # Track the current row in the metrics dataframe
  metric_row_index <- 2

  # Pre-compute distance matrix for homophily using outer vector product
  # Convert logical to numeric with * 1
  age_diff <- outer(theta$age_group, theta$age_group, "!=") * 1
  gender_diff <- outer(theta$gender, theta$gender, "!=") * 1
  office_diff <- outer(theta$office, theta$office, "!=") * 1

  # Combine the differences and apply sqrt
  homophily_distance <- sqrt(age_diff + gender_diff + office_diff)

  # Set diagonal to 0 (no self-comparisons)
  diag(homophily_distance) <- 0

  # Main loop
  for(i in 1:n_iter) {

    # Select a random node to update its connections
    j <- sample(1:n, 1)

    # Compute differences between j and all other nodes (vectorized)
    alpha_diffs <- alpha - alpha[j]  # alpha[k] - alpha[j] for all k
    beta_diffs <- beta - beta[j]     # beta[k] - beta[j] for all k

    # Extract the homophily distances for node j
    homophily_j <- homophily_distance[j, ]

    # Calculate all probabilities at once for j
    # In other words, here we compute p_{jk} for each k != j, k = 1, ..., n
    P <- 1/(1 + exp(-(sigma_zero +
                        sigma_T1 * alpha_diffs +
                        sigma_T2 * beta_diffs +
                        sigma_T3 * homophily_j)))

    # Set j's self-probability to 0
    P[j] <- 0

    # Update all connections for node j efficiently
    for(k in 1:n) {
      if(k != j) {
        if(!are_adjacent(adv_net_sim, j, k) && P[k] >= delta) {
          adv_net_sim <- add_edges(adv_net_sim, c(j, k))
        } else if(are_adjacent(adv_net_sim, j, k) && P[k] < delta) {
          adv_net_sim <- delete_edges(
                                     adv_net_sim,
                                     edge_id(adv_net_sim, c(j, k))
                                     )
        }
      }
    }

    # Calculate normalized degrees once (vectorized)
    out_degree <- degree(adv_net_sim, V(adv_net_sim), "out", normalized = TRUE)
    in_degree <- degree(adv_net_sim, V(adv_net_sim), "in", normalized = TRUE)

    # Update status and expertise levels
    tmp_gamma <- alpha^p #status loss
    tmp_phi <- alpha^q #status gain
    tmp_lambda <- beta^r #up-skilling

    # Update alpha and beta efficiently
    alpha <- pmin(pmax((alpha - out_degree * tmp_gamma + in_degree * tmp_phi), 0), 1)
    beta <- pmin(pmax((beta + out_degree * tmp_lambda), 0), 1)

    # Compute network metrics
    # Only compute network metrics every 'metric_every' steps
    if(i %% metric_every == 0 || i == 1) {

      edges_net <- ecount(adv_net_sim)
      dens_net <- edge_density(adv_net_sim)
      transitivity_net <- transitivity(adv_net_sim)

      modularity_net <- tryCatch({
        if(edges_net > 0) modularity(cluster_walktrap(adv_net_sim)) else NA
      }, error = function(e) NA)

      centr_in <- tryCatch({
        if(edges_net > 0) centr_degree(adv_net_sim, mode = "in")$centralization else NA
      }, error = function(e) NA)

      centr_out <- tryCatch({
        if(edges_net > 0) centr_degree(adv_net_sim, mode = "out")$centralization else NA
      }, error = function(e) NA)

      # Count gurus
      indeg_condition <- in_degree > xi_in
      outdeg_condition <- out_degree < xi_out
      n_gurus <- sum(indeg_condition & outdeg_condition)
      guru_indices <- which(indeg_condition & outdeg_condition)
      if(length(guru_indices) == 0) {
        n_partners <- 0
      } else {
        n_partners <- sum(theta$status[guru_indices] == 1, na.rm = TRUE)
      }
      #n_partners <- table(theta$status[guru_indices])[1]

      # Update metrics dataframe only when we calculate metrics
      metrics[metric_row_index, ] <- c(i, n_gurus, n_partners,
                                       transitivity_net, centr_in,
                                       dens_net, centr_out,
                                       edges_net, modularity_net)

      # Increment the row index for next time
      metric_row_index <- metric_row_index + 1
    }
  }

  # Remove unused rows in the metrics dataframe
  metrics <- metrics[1:(metric_row_index-1), ]

  # Add simulation ID and parameters
  metrics$sim <- sim_id
  metrics$p <- p
  metrics$q <- q
  metrics$r <- r
  metrics$sigma_zero <- sigma_zero
  metrics$sigma_T1 <- sigma_T1
  metrics$sigma_T2 <- sigma_T2
  metrics$sigma_T3 <- sigma_T3

  return(metrics)
}

# ---- 4. Main execution --------------------------------------------------------

main <- function(opts) {

  # Input files (Lazega data: see README for download link)
  adv_file  <- file.path(opts$data_dir, "ELadv.dat")
  attr_file <- file.path(opts$data_dir, "ELattr.dat")
  absent <- c(adv_file, attr_file)[!file.exists(c(adv_file, attr_file))]
  if (length(absent) > 0) {
    stop("Input file(s) not found: ", paste(absent, collapse = ", "),
         "\nDownload the Lazega data (see README) or set --data-dir.")
  }
  dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

  # Run size
  cores        <- as.integer(opts$cores)
  num_sims     <- as.integer(opts$n_reps)   # replications per parameter set
  n_iter       <- as.integer(opts$n_iter)
  metric_every <- as.integer(opts$metric_every)
  base_seed    <- opts$seed

  if (!is.na(base_seed)) set.seed(base_seed)

  # Uploading the file from Lazega
  adv_data <- read.table(adv_file, header = FALSE)
  colnames(adv_data) <- as.character(c(1:ncol(adv_data)))
  adv_data <- as.matrix(adv_data)

  adv_att <- read.table(attr_file, header = FALSE)
  colnames(adv_att) <- c("senority", "status", "gender", "office",
                         "years with the firm", "age", "practice", "law school")

  # Create the network from Lazega data
  adv_net_lazega <- graph_from_adjacency_matrix(adv_data, "directed")

  # Set parameters
  n <- vcount(adv_net_lazega)
  d_max <- edge_density(adv_net_lazega)
  theta <- adv_att[, c(2,3,4,5,6,8)] # status, gender, office, years with the firm, age, law school

  # Create age groups
  theta$age_group <- cut(theta$age,
                         breaks = c(0, 35, 45, 55, Inf),
                         labels = 1:4,
                         right = FALSE)
  theta$age_group <- as.numeric(as.character(theta$age_group))

  # Generate initial reputation and expertise levels
  alpha_zero <- runif(n, min = 0, max = 1)
  beta_zero <- runif(n, min = 0, max = 1)

  # Order in descending order
  alpha_zero <- alpha_zero[order(alpha_zero, decreasing = TRUE)]
  beta_zero <- beta_zero[order(beta_zero, decreasing = TRUE)]

  # Adjust by characteristics
  adjustment_factor1 <- 0.8
  #adjustment_factor2 <- 0.1
  adjustment_factor3 <- 1.8

  alpha_zero_adj <- as.vector(
    alpha_zero +
      #adjustment_factor1*scale(1/theta$status) +
      adjustment_factor1*scale(1/theta$`law school`)
  )
  beta_zero_adj <- as.vector(
    beta_zero +
      #adjustment_factor2*scale(1/theta$status) +
      adjustment_factor3*scale(as.numeric(theta$`years with the firm`))
  )

  # Normalize to [0,1]
  alpha_zero_adj <- (alpha_zero_adj - min(alpha_zero_adj))/(max(alpha_zero_adj) - min(alpha_zero_adj))
  beta_zero_adj <- (beta_zero_adj - min(beta_zero_adj))/(max(beta_zero_adj) - min(beta_zero_adj))

  # Check correlation
  cat("Correlation between alpha and beta:", cor(alpha_zero_adj, beta_zero_adj), "\n")

  # Should be 0.60 out from (0.8, 1.8) as adjustment factors

  # Set simulation parameters
   #dislike for heterophily --> Penalty
  xi_in <- 0.1
  xi_out <- 0.1
  delta <- 0.5
  #p <- 1.2 # Status loss
  #r <- 0.2 #upskilling fixed
  #q <- 0.5 #Status gain
  # Define parameter grid
  param_grid <- expand.grid(
    sigma_T1 = c(0.5, 1, 1.5, 2, 2.5),
    sigma_T2 = c(0.5, 1, 1.5, 2, 2.5),
    sigma_zero = c(-1.5, -1, -0.5, -0.3, -0.1),
    sigma_T3 = c(-1.5, -1, -0.5, -0.3, -0.1),
    q = c(0.05, 0.25, 0.50, 0.75, 0.95),
    r = c(0.2, 0.8)
  )

  # Reduced design for a quick functional test (--quick)
  if (isTRUE(opts$quick)) {
    param_grid <- expand.grid(
      sigma_T1 = c(0.5, 2.5), sigma_T2 = 1, sigma_zero = -0.5,
      sigma_T3 = -0.5, q = 0.5, r = 0.2
    )
    num_sims     <- 2L
    n_iter       <- 100L
    cores        <- min(cores, 2L)
  }

  # Setup parallel processing
  cl <- makeCluster(cores)
  on.exit(stopCluster(cl), add = TRUE)
  registerDoParallel(cl)

  cat("Running", nrow(param_grid) * num_sims, "simulations (",
      nrow(param_grid), "parameter combinations x", num_sims,
      "replications ) on", cores, "workers\n")

  # Run parallel simulations
  results <- foreach(i = 1:nrow(param_grid),
                     .packages = c("igraph", "data.table"),
                     .combine = rbind,
                     .export = c("run_simulation")) %:%
    foreach(sim = 1:num_sims,
            .combine = rbind,
            .packages = c("igraph", "data.table")) %dopar% {

              # Extract parameter combination from grid
              # All the others are fixed to the values defined above
              sigma_T1_val <- param_grid$sigma_T1[i]
              sigma_T2_val <- param_grid$sigma_T2[i]
              sigma_zero_val <- param_grid$sigma_zero[i]
              sigma_T3_val <- param_grid$sigma_T3[i]
              q_val <- param_grid$q[i]
              r_val <- param_grid$r[i]

              # Per-simulation seed (NULL = not seeded, as in the original runs)
              sim_seed <- if (is.na(base_seed)) NULL else base_seed + (i - 1) * num_sims + sim

              run_simulation(
                sim_id = paste0("sim_", i, "_", sim),
                n = n,
                delta = delta,
                sigma_zero = sigma_zero_val,
                sigma_T1 = sigma_T1_val,
                sigma_T2 = sigma_T2_val,
                sigma_T3 = sigma_T3_val,
                xi_in = xi_in,
                xi_out = xi_out,
                q = q_val,
                p = (1 / q_val),
                r = r_val,
                theta = theta,
                alpha_zero_adj = alpha_zero_adj,
                beta_zero_adj = beta_zero_adj,
                n_iter = n_iter,
                metric_every = metric_every,
                seed = sim_seed
              )
            }

  # (The cluster is stopped automatically on exit)

  # Convert to data.table for efficient analysis
  metrics_all <- as.data.table(results)

  # Calculate means
  metrics_mean <- metrics_all[, lapply(.SD, function(x) mean(x, na.rm = TRUE)),
                              by = .(iteration, p, q, r, sigma_zero, sigma_T1, sigma_T2, sigma_T3),
                              .SDcols = c("n_gurus", "n_partners",
                                          "transitivity_net", "centr_in",
                                          "dens_net", "centr_out",
                                          "edges_net", "modularity_net")]

  # Rename mean columns
  setnames(metrics_mean,
           old = c("n_gurus", "n_partners",
                    "transitivity_net", "centr_in",
                    "dens_net", "centr_out",
                    "edges_net", "modularity_net"),
           new = paste0("mean_", c("n_gurus", "n_partners",
                                   "transitivity_net", "centr_in",
                                   "dens_net", "centr_out",
                                   "edges_net", "modularity_net")))

  # Calculate standard deviations
  metrics_sd <- metrics_all[, lapply(.SD, function(x) sd(x, na.rm = TRUE)),
                            by = .(iteration, p, q, r, sigma_zero, sigma_T1, sigma_T2, sigma_T3),
                            .SDcols = c("n_gurus", "n_partners",
                                        "transitivity_net", "centr_in",
                                        "dens_net", "centr_out",
                                        "edges_net", "modularity_net")]

  # Rename sd columns
  setnames(metrics_sd,
           old = c("n_gurus", "n_partners",
                   "transitivity_net", "centr_in",
                   "dens_net", "centr_out",
                   "edges_net", "modularity_net"),
           new = paste0("sd_", c("n_gurus", "n_partners",
                                 "transitivity_net", "centr_in",
                                 "dens_net", "centr_out",
                                 "edges_net", "modularity_net")))

  # Merge the two data tables
  metrics_summary <- merge(metrics_mean, metrics_sd,
                           by = c("iteration", "p", "q", "r", "sigma_zero", "sigma_T1", "sigma_T2", "sigma_T3"))

  # Save results
  out_path <- file.path(opts$output_dir, opts$output_file)
  write_xlsx(metrics_summary, out_path)

  # Record the R and package versions used for this run
  writeLines(capture.output(sessionInfo()),
             file.path(opts$output_dir, "sessionInfo.txt"))

  cat("Simulations complete! Results saved to", out_path, "\n")
  return(metrics_summary)
}

# Execute the main function
results <- main(opts)
