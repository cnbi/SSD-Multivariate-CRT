############################ run_simulation() ##################################
# One call builds the design matrix of ALL figures, runs every row in parallel,
# and collects the results and running times.
#
#   source("run_simulation.R")
#   out <- run_simulation()                           # everything
#   out <- run_simulation(figures = c("f1", "f4"))    # only some figures
#   out <- run_simulation(run = FALSE)                # only build/save the design
#   out <- run_simulation(two_hyp = FALSE)            # the old 4-hypotheses version
#
# two_hyp = TRUE (default): intersection-union and omnibus tests only evaluate the
# tested hypothesis vs. its complement. The homogeneity test always has 2
# hypotheses, so it is run as before. Two-hypothesis results go to separate
# folders (fig_IU_2hyp, fig_omni_2hyp) so they never mix with 4-hypotheses results.
#
# Requires functions_simulation.R (collect_results, collect_times) and
# find_n2_multiv_v2.R (SSD_mult_CRT) in the working directory.
################################################################################

library(parallel)

source("functions_simulation.R")
source("find_n2_multiv_v2.R")


# 1. WHAT TO SIMULATE ----------------------------------------------------------
# Folder / file naming per test. Results end up in:
#   <output_dir>/<dir>/<figure>/<FindN2_<tag>_><row>.RDS   (and Time files)
test_info <- list(
    "intersection-union" = list(dir = "fig_IU",    tag = "IU"),
    "omnibus"            = list(dir = "fig_omni",  tag = "omni"),
    "homogeneity"        = list(dir = "fig_homog", tag = "homog")
)

# Default value of every factor. A figure only has to list what is different.
#  - eff_size: a vector (each value is used for BOTH outcomes) or a 2-column
#    matrix (each row is one pair c(eff_size1, eff_size2)).
#  - delta: only used by the homogeneity test (NA = not passed to the function).
default_factors <- list(
    eff_size                 = matrix(c(0.3, 0.5), nrow = 1),
    out_specific_ICC         = c(0.01, 0.05),    # rho0
    intersubj_between_outICC = c(0.005, 0.025),  # rho1
    intrasubj_between_outICC = c(0.2, 0.5, 0.8),      # rho2
    bf_thresh                = 5,
    eta                      = 0.8,
    delta                    = NA_real_,
    fixed                    = "n1",
    n1                       = c(5, 15, 30),
    n2                       = 30,
    Bayes_pack               = "bain"
)

fig_spec <- function(figure, test, ...) {
    test <- match.arg(test, names(test_info))
    list(figure = figure, test = test,
         factors = modifyList(default_factors, list(...)))
}

eff_grid <- c(0.1, 0.3, 0.5, 0.7, 0.9)
# All unique pairs with eff_size1 != eff_size2 (10 pairs total)
eff_pairs <- t(combn(eff_grid, 2))

# Reversed order (eff_size1 > eff_size2) required by homogeneity tests (f8, f9)
eff_pairs_homog <- eff_pairs[, c(2, 1)]

default_specs <- list(
    # --- Intersection-union
    f1 = fig_spec("f1", "intersection-union"),
    f2 = fig_spec("f2", "intersection-union", eff_size = eff_pairs,
                  intersubj_between_outICC = 0.025, intrasubj_between_outICC = 0.5),
    f3 = fig_spec("f3", "intersection-union", eff_size = eff_pairs,
                  out_specific_ICC = 0.05, intersubj_between_outICC = 0.025,
                  intrasubj_between_outICC = 0.5, bf_thresh = c(3, 5, 10)),
    # --- Omnibus
    f4 = fig_spec("f4", "omnibus"),
    f5 = fig_spec("f5", "omnibus", eff_size = eff_pairs,
                  intersubj_between_outICC = 0.025, intrasubj_between_outICC = 0.5),
    f6 = fig_spec("f6", "omnibus", eff_size = eff_pairs,
                  out_specific_ICC = 0.05, intersubj_between_outICC = 0.025,
                  intrasubj_between_outICC = 0.5, bf_thresh = c(3, 5, 10)),
    # --- Homogeneity
    # homogeneity needs eff_size1 >= eff_size2 (check_inputs), so the pair is reversed
    f7 = fig_spec("f7", "homogeneity", eff_size = matrix(c(0.5, 0.3), nrow = 1),
                  delta = 0.3),
    f8 = fig_spec("f8", "homogeneity", eff_size = eff_pairs_homog,
                  intersubj_between_outICC = 0.025, intrasubj_between_outICC = 0.5,
                  delta = c(0.2, 0.3)),
    f9 = fig_spec("f9", "homogeneity", eff_size = eff_pairs_homog,
                  out_specific_ICC = 0.05, intersubj_between_outICC = 0.025,
                  intrasubj_between_outICC = 0.5, bf_thresh = c(3, 5, 10),
                  delta = 0.3)
)


# 2. DESIGN MATRIX -------------------------------------------------------------
design_cols <- c("eff_size1", "eff_size2", "out_specific_ICC",
                 "intersubj_between_outICC", "intrasubj_between_outICC",
                 "bf_thresh", "eta", "delta", "fixed", "n1", "n2",
                 "test", "Bayes_pack", "seed")

# Full factorial design of ONE figure
build_design <- function(spec, output_dir, two_hyp) {
    f <- spec$factors
    eff <- f$eff_size
    if (!is.matrix(eff)) eff <- cbind(eff, eff)
    if (ncol(eff) != 2) stop("eff_size must be a vector or a matrix with 2 columns (", spec$figure, ")")
    
    others <- f[setdiff(names(f), "eff_size")]
    grid <- do.call(expand.grid, c(others, list(eff_id = seq_len(nrow(eff)),
                                                stringsAsFactors = FALSE,
                                                KEEP.OUT.ATTRS = FALSE)))
    design <- data.frame(
        eff_size1 = eff[grid$eff_id, 1],
        eff_size2 = eff[grid$eff_id, 2],
        grid[, c("out_specific_ICC", "intersubj_between_outICC",
                 "intrasubj_between_outICC", "bf_thresh", "eta", "delta",
                 "fixed", "n1", "n2")],
        test = spec$test,
        Bayes_pack = grid$Bayes_pack,
        stringsAsFactors = FALSE
    )
    info <- test_info[[spec$test]]
    # Homogeneity always has two hypotheses and does not use the two_hyp option
    row_two_hyp <- isTRUE(two_hyp) && spec$test != "homogeneity"
    dir_name <- if (row_two_hyp) paste0(info$dir, "_2hyp") else info$dir
    tag      <- if (row_two_hyp) paste0(info$tag, "_2hyp") else info$tag
    design$figure         <- spec$figure
    design$row            <- seq_len(nrow(design))   # number used in the file names
    design$two_hyp        <- row_two_hyp
    design$results_folder <- file.path(output_dir, dir_name, spec$figure)
    design$name_results   <- paste0("FindN2_", tag, "_")
    design$name_times     <- paste0("TimeN2_", tag)
    design
}

# Big matrix with every row of every figure (one row = one simulation run)
build_master_design <- function(specs, output_dir, master_seed, two_hyp) {
    figs <- vapply(specs, function(s) s$figure, character(1))
    if (anyDuplicated(figs)) stop("Figure names must be unique")
    
    master <- do.call(rbind, lapply(specs, build_design, output_dir = output_dir,
                                    two_hyp = two_hyp))
    set.seed(master_seed)
    master$seed <- sample.int(.Machine$integer.max, nrow(master))
    master$id <- seq_len(nrow(master))
    master <- master[, c("id", "figure", "row", design_cols, "two_hyp",
                         "results_folder", "name_results", "name_times")]
    rownames(master) <- NULL
    master
}

# Same input checks as check_inputs() / SSD_mult_CRT, but BEFORE starting, so a bad
# design stops immediately instead of failing hours into the run
validate_design <- function(master) {
    problems <- character(0)
    bad <- master$n2 %% 2 > 0
    if (any(bad)) problems <- c(problems, paste0("n2 must be even (figure(s): ",
                                                 paste(unique(master$figure[bad]), collapse = ", "), ")"))
    bad <- master$test == "homogeneity" & master$eff_size1 < master$eff_size2
    if (any(bad)) problems <- c(problems, paste0("homogeneity needs eff_size1 >= eff_size2 (figure(s): ",
                                                 paste(unique(master$figure[bad]), collapse = ", "), ")"))
    bad <- master$test == "homogeneity" & is.na(master$delta)
    if (any(bad)) problems <- c(problems, paste0("homogeneity needs a delta (figure(s): ",
                                                 paste(unique(master$figure[bad]), collapse = ", "), ")"))
    bad <- master$two_hyp & master$Bayes_pack != "bain"
    if (any(bad)) problems <- c(problems, "two_hyp = TRUE only works with Bayes_pack = 'bain'")
    if (length(problems)) stop("Invalid design:\n  - ", paste(problems, collapse = "\n  - "), call. = FALSE)
    invisible(TRUE)
}

result_path <- function(d) file.path(d$results_folder, paste0(d$name_results, d$row, ".RDS"))
time_path   <- function(d) file.path(d$results_folder, paste0(d$name_times,   d$row, ".RDS"))


# 3. ONE SIMULATION ROW --------------------------------------------------------
# Runs one row of the master matrix and saves result + running time.
run_simulation_row <- function(row, ndatasets, n2_min, n2_max, second_out_ICC) {
    start_time <- Sys.time()
    
    args <- list(
        test = as.character(row$test),
        effect_sizes = c(row$eff_size1, row$eff_size2),
        n1 = row$n1,
        n2 = row$n2,
        ndatasets = ndatasets,
        out_specific_ICCs = c(row$out_specific_ICC, second_out_ICC),
        intersubj_between_outICC = row$intersubj_between_outICC,
        intrasubj_between_outICC = row$intrasubj_between_outICC,
        bf_thresh = row$bf_thresh,
        eta = row$eta,
        fixed = as.character(row$fixed),
        max = n2_max,
        min = n2_min,
        Bayes_pack = as.character(row$Bayes_pack),
        master.seed = row$seed,
        nlme_package = FALSE,
        density = FALSE,
        two_hyp = row$two_hyp
    )
    if (!is.na(row$delta)) args$difference <- row$delta   # only homogeneity
    
    ssd_results <- do.call(SSD_mult_CRT, args)
    
    saveRDS(ssd_results, file = result_path(row))
    saveRDS(as.numeric(difftime(Sys.time(), start_time, units = "mins")),
            file = time_path(row))
    rm(ssd_results); gc()
    "done"
}


# 4. COLLECT RESULTS AND TIMES -------------------------------------------------
collect_figures <- function(master) {
    results <- list(); times <- list()
    for (fig in unique(master$figure)) {
        d <- master[master$figure == fig, ]
        d <- d[order(d$row), ]
        done_rows <- d$row[file.exists(result_path(d)) & file.exists(time_path(d))]
        if (length(done_rows) == 0) {
            message("  ", fig, ": no finished rows, nothing to collect")
            next
        }
        fig_design <- d[, design_cols]
        if (all(is.na(fig_design$delta))) fig_design$delta <- NULL
        tag <- sub("^FindN2_(.*)_$", "\\1", d$name_results[1])   # e.g. "IU_2hyp"
        
        results[[fig]] <- tryCatch(
            collect_results(design_matrix = fig_design,
                            results_folder = d$results_folder[1],
                            finding = "N2",
                            name_results = d$name_results[1],
                            test = d$test[1],
                            file_name = paste0("results_", tag, "_", fig),
                            rows = done_rows,
                            two_hyp = d$two_hyp[1]),
            error = function(e) {warning(fig, " (results): ", conditionMessage(e)); NULL})
        times[[fig]] <- tryCatch(
            collect_times(design_matrix = fig_design,
                          results_folder = d$results_folder[1],
                          finding = "N2",
                          name_results = d$name_times[1],
                          test = d$test[1],
                          rows = done_rows),
            error = function(e) {warning(fig, " (times): ", conditionMessage(e)); NULL})
        message("  ", fig, ": collected ", length(done_rows), "/", nrow(d), " rows")
    }
    list(results = results, times = times)
}

# 4b. SEED OVERRIDES -----------------------------------------------------------
# Gives chosen rows a NEW seed. The new seeds are saved in seed_overrides<suffix>.RDS
# and applied in every later call, so the design stays consistent with the results.
apply_seed_overrides <- function(master, override_file, reseed, reseed_id, master_seed, save) {
    key <- function(d) paste(d$figure, d$row)
    overrides <- if (file.exists(override_file)) readRDS(override_file) else
        data.frame(figure = character(), row = integer(), seed = integer(),
                   reseed_id = integer(), stringsAsFactors = FALSE)
    forced <- character(0)
    if (!is.null(reseed)) {
        if (is.null(names(reseed))) stop("reseed must be a named list, e.g. list(f1 = c(5, 12))")
        req <- do.call(rbind, lapply(names(reseed), function(fg)
            data.frame(figure = fg, row = as.integer(reseed[[fg]]), stringsAsFactors = FALSE)))
        pos <- match(key(req), key(master))
        if (anyNA(pos)) stop("reseed: not in the design: ", paste(key(req)[is.na(pos)], collapse = ", "))
        set.seed(master_seed + reseed_id)
        pool <- sample.int(.Machine$integer.max, nrow(master))
        req$seed <- pool[pos]
        req$reseed_id <- as.integer(reseed_id)
        prev <- overrides$seed[match(key(req), key(overrides))]
        forced <- key(req)[is.na(prev) | prev != req$seed]   # only rows whose seed really changes
        overrides <- rbind(overrides[!(key(overrides) %in% key(req)), ], req)
        if (save) saveRDS(overrides, override_file)
    }
    if (nrow(overrides) > 0) {
        pos <- match(key(overrides), key(master))
        ok <- !is.na(pos)
        master$seed[pos[ok]] <- overrides$seed[ok]
    }
    list(master = master, n_overrides = nrow(overrides), forced = forced)
}


# 5. MASTER FUNCTION -----------------------------------------------------------
# specs:      list of figure specifications (see default_specs)
# figures:    names of the figures to run, e.g. c("f1", "f4"). NULL = all
# output_dir: root folder for everything
# n_cores:    NULL = all cores but one (never more than the rows to run)
# resume:     TRUE = skip rows whose result AND time file already exist
# two_hyp:    TRUE = test 2 hypotheses (tested vs. complement) in the IU and omnibus
#             tests; FALSE = the original 4 hypotheses. Homogeneity is not affected.
# run/collect: switch the simulation / collection step on or off
# reseed:     rows that get a NEW seed, e.g. list(f1 = c(5, 12)) = rows 5 and 12 of f1.
#             Their old result files are moved to <figure folder>/replaced_seeds/ and the
#             rows are run again. Saved in seed_overrides<suffix>.RDS, so later calls keep
#             the new seeds. Use a different reseed_id to draw yet another seed.

run_simulation <- function(specs = default_specs,
                           figures = NULL,
                           output_dir = ".",
                           n_cores = NULL,
                           ndatasets = 1000,
                           n2_min = 6,
                           n2_max = 500,
                           second_out_ICC = 0.1,
                           two_hyp = TRUE,
                           master_seed = 1234,
                           run = TRUE,
                           collect = TRUE,
                           resume = TRUE,
                           reseed = NULL,
                           reseed_id = 1) {
    t0 <- Sys.time()
    if (!is.null(figures)) {
        unknown <- setdiff(figures, names(specs))
        if (length(unknown)) stop("Unknown figures: ", paste(unknown, collapse = ", "))
        specs <- specs[figures]
    }
    
    # Design matrix + folders
    master <- build_master_design(specs, output_dir, master_seed, two_hyp)
    validate_design(master)
    suffix <- if (two_hyp) "_2hyp" else "_4hyp"
    ov <- apply_seed_overrides(master, file.path(output_dir, paste0("seed_overrides", suffix, ".RDS")),
                               reseed, reseed_id, master_seed, save = run)
    master <- ov$master
    for (f in unique(master$results_folder)) dir.create(f, recursive = TRUE, showWarnings = FALSE)
    if (run && length(ov$forced) > 0) {   # keep the old results of re-seeded rows
        stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
        d <- master[paste(master$figure, master$row) %in% ov$forced, ]
        for (i in seq_len(nrow(d))) {
            old_dir <- file.path(d$results_folder[i], "replaced_seeds")
            dir.create(old_dir, showWarnings = FALSE)
            for (pth in c(result_path(d[i, ]), time_path(d[i, ]))) {
                if (file.exists(pth)) file.rename(pth, file.path(old_dir, paste0(basename(pth), ".", stamp)))
            }
        }
        message("New seed for ", length(ov$forced), " row(s): ", paste(ov$forced, collapse = ", "))
    }
    if (ov$n_overrides > 0) message(ov$n_overrides, " row(s) use an overridden seed (seed_overrides", suffix, ".RDS)")
    suffix <- if (two_hyp) "_2hyp" else "_4hyp"
    design_file <- file.path(output_dir, paste0("master_design", suffix, ".RDS"))
    status_file <- file.path(output_dir, paste0("simulation_status", suffix, ".RDS"))
    saveRDS(master, design_file)
    if (requireNamespace("nanoparquet", quietly = TRUE)) {
        nanoparquet::write_parquet(master, sub("\\.RDS$", ".parquet", design_file))
    }
    message("Design matrix: ", nrow(master), " rows in ", length(unique(master$figure)),
            " figures, ", sum(master$two_hyp), " with two hypotheses (saved in ", design_file, ")")
    
    status <- setNames(rep("pending", nrow(master)), master$id)
    
    # Simulation
    if (run) {
        finished <- file.exists(result_path(master)) & file.exists(time_path(master))
        if (resume) status[finished] <- "skipped (already done)"
        todo <- if (resume) which(!finished) else seq_len(nrow(master))
        
        if (length(todo) > 0) {
            cores <- if (is.null(n_cores)) max(1, detectCores() - 1) else n_cores
            cores <- min(cores, length(todo))
            if (.Platform$OS.type == "windows" && cores > 1) {
                warning("mclapply (forking) does not work on Windows: using 1 core")
                cores <- 1
            }
            message("Running ", length(todo), " rows on ", cores, " cores...")
            # Failed rows write their full call stack to <output_dir>/errors<suffix>/,
            # which shows WHERE inside SSD_mult_CRT / helpers the error happened
            error_dir <- file.path(output_dir, paste0("errors", suffix))
            dir.create(error_dir, showWarnings = FALSE, recursive = TRUE)
            
            run_safely <- function(i) {
                tryCatch(
                    withCallingHandlers(
                    run_simulation_row(master[i, ], ndatasets, n2_min, n2_max,
                                       second_out_ICC),
                    error = function(e) {
                        stack <- vapply(sys.calls(), function(x) deparse(x, nlines = 1)[1], "")
                        writeLines(c(conditionMessage(e), "", "Call stack:", stack),
                                   file.path(error_dir, paste0("row_", master$id[i], ".txt")))
                    }),
                    error = function(e) paste("ERROR:", conditionMessage(e)))
            }
            # mc.preschedule = FALSE: rows are handed out one by one, so cores that
            # finish early pick up new rows (running times differ a lot per row)
            res <- mclapply(todo, run_safely, mc.cores = cores, mc.preschedule = FALSE)
            status[todo] <- vapply(res, function(x) {
                if (is.character(x) && length(x) == 1) x else "ERROR: worker died (memory?)"
            }, character(1))
        }
        status_df <- data.frame(master[, c("id", "figure", "row")], status = unname(status))
        saveRDS(status_df, status_file)
        failed <- grepl("^ERROR", status_df$status)
        message("Finished: ", sum(status_df$status == "done"), " run, ",
                sum(grepl("^skipped", status_df$status)), " skipped, ",
                sum(failed), " failed")
        if (any(failed)) {
            message("Failed rows (call stacks in ", file.path(output_dir, paste0("errors", suffix)),
                    "/row_<id>.txt, status in ", status_file, "):")
            print(status_df[failed, ], row.names = FALSE)
        }
    } else {
        status_df <- NULL
    }
    
    # Collect
    collected <- NULL
    if (collect) {
        message("Collecting results and times...")
        collected <- collect_figures(master)
    }
    
    message("Total time: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
    invisible(list(design = master, status = status_df,
                   results = collected$results, times = collected$times))
}