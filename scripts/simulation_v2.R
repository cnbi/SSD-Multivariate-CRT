####################### SIMULATION FOR FIGURES ###################

# Library
library(nanoparquet)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(dplyr)   # Format tables
library(purrr)    # Format tables

# Source
source("functions_simulation.R")
source("find_n2_multiv_v2.R")


# Figure 1----------------------------------------------------------------------
# Directory
dir.create("fig_IU")
folder_results <- "fig_IU/f1"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation Design
eff_size <- matrix(c(0.3, 0.5), nrow = 1, ncol = 2)
bf_thresh <- 5
eta <- 0.8
outcome_icc <- c(0.01, 0.05)   #rho0
intersubj_icc <- c(0.005, 0.025) #rho1
intrasubj_icc <- c(0.2, 0.5)  #rho2
test <- "intersection-union"
bf_pack <- "bain"

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)

design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "bf_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)
write_parquet(design_matrix_n2, "fig_IU/design_iu_f1")

arg_fx <- c("FindN2_IU_", "TimeN2_IU")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 2----------------------------------------------------------------------
# Directory
folder_results <- "fig_IU/f2"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation Design
eff_size <- c(0.1 ,0.3, 0.5, 0.7, 0.9)
outcome_icc <- c(0.01, 0.05)   #rho0
intersubj_icc <- 0.025
intrasubj_icc <- 0.5
bf_thresh <- 5
eta <- 0.8
test <- "intersection-union"
bf_pack <- "bain"

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "pmp_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)
write_parquet(design_matrix_n2, "fig_IU/design_iu_f2")

arg_fx <- c("FindN2_IU_", "TimeN2_IU")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 3----------------------------------------------------------------------
# Directory
folder_results <- "fig_IU/f3"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation Design
eff_size <- c(0.1 ,0.3, 0.5, 0.7, 0.9)
outcome_icc <- 0.05   #rho0
intersubj_icc <- 0.025
intrasubj_icc <- 0.5
bf_thresh <- c(3, 5, 10)
eta <- 0.8
test <- "intersection-union"
bf_pack <- "bain"

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "pmp_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)
write_parquet(design_matrix_n2, "fig_IU/design_iu_f3")

arg_fx <- c("FindN2_IU_", "TimeN2_IU")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 4----------------------------------------------------------------------
dir.create("fig_omni")
# Directory
folder_results <- "fig_omni/f4"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation Design
eff_size <- matrix(c(0.3, 0.5), nrow = 1, ncol = 2)
outcome_icc <- c(0.01, 0.05)   #rho0
intersubj_icc <- c(0.005, 0.025) #rho1
intrasubj_icc <- c(0.2, 0.5)  #rho2
bf_thresh <- 5
eta <- 0.8
test <- "omnibus"
bf_pack <- "bain"

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "bf_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)
write_parquet(design_matrix_n2, "fig_omni/design_omni_f4")

arg_fx <- c("FindN2_omni_", "TimeN2_omni")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 5 ---------------------------------------------------------------------
# Directory
folder_results <- "fig_omni/f5"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation design
eff_size <- c(0.1 ,0.3, 0.5, 0.7, 0.9)
outcome_icc <- c(0.01, 0.05)   #rho0
intersubj_icc <- 0.025        #rho1
intrasubj_icc <- 0.5        # rho2
bf_thresh <- 5
eta <- 0.8
test <- "omnibus"
bf_pack <- "bain"

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "pmp_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)

write_parquet(design_matrix_n2, "fig_omni/design_omni_f5")

arg_fx <- c("FindN2_omni_", "TimeN2_omni")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 6 ---------------------------------------------------------------------
# Directory
folder_results <- "fig_omni/f6"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation Design
eff_size <- c(0.1 ,0.3, 0.5, 0.7, 0.9)
outcome_icc <- 0.05   #rho0
intersubj_icc <- 0.025
intrasubj_icc <- 0.5
bf_thresh <- c(3, 5, 10)
eta <- 0.8
test <- "omnibus"
bf_pack <- "bain"

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "pmp_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)
write_parquet(design_matrix_n2, "fig_omni/design_omni_f6")

arg_fx <- c("FindN2_omni_", "TimeN2_omni")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 7---------------------------------------------------------------------
dir.create("fig_homogeneity")

# Directory
folder_results <- "fig_homog/f7"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation Design
eff_size <- matrix(c(0.3, 0.5), nrow = 1, ncol = 2)
outcome_icc <- c(0.01, 0.05)   #rho0
intersubj_icc <- c(0.005, 0.025) #rho1
intrasubj_icc <- c(0.2, 0.5)  #rho2
bf_thresh <- 5
eta <- 0.8
test <- "homogeneity"
bf_pack <- "bain"
delta <- 0.3

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "bf_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)
write_parquet(design_matrix_n2, "fig_homog/design_homog_f7")

arg_fx <- c("FindN2_homog_", "TimeN2_homog")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 8----------------------------------------------------------------------
# Directory
folder_results <- "fig_homog/f8"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation design
eff_size <- c(0.1 ,0.3, 0.5, 0.7, 0.9)
outcome_icc <- c(0.01, 0.05)   #rho0
intersubj_icc <- 0.025        #rho1
intrasubj_icc <- 0.5        # rho2
bf_thresh <- 5
eta <- 0.8
test <- "homogeneity"
bf_pack <- "bain"
delta <- c(0.2, 0.3)

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    delta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "pmp_thresh",
    "eta",
    "delta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)

write_parquet(design_matrix_n2, "fig_homog/design_homog_f8")

arg_fx <- c("FindN2_homog_", "TimeN2_homog")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Figure 9---------------------------------------------------------

# Directory
folder_results <- "fig_homog/f9"
if (!dir.exists(folder_results)) {
    dir.create(folder_results)
}

# Simulation Design
eff_size <- c(0.1 ,0.3, 0.5, 0.7, 0.9)
outcome_icc <- 0.05   #rho0
intersubj_icc <- 0.025
intrasubj_icc <- 0.5
bf_thresh <- c(3, 5, 10)
eta <- 0.8
test <- "homogeneity"
bf_pack <- "bain"

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
    outcome_icc,
    intersubj_icc,
    intrasubj_icc,
    bf_thresh,
    eta,
    fixed,
    n1,
    n2,
    test,
    bf_pack
)
design_matrix_n2 <- cbind.data.frame(eff_size, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                          2, n())))
colnames(design_matrix_n2) <- c(
    "eff_size1",
    "eff_size2",
    "out_specific_ICC",
    "intersubj_between_outICC",
    "intrasubj_between_outICC",
    "pmp_thresh",
    "eta",
    "fixed",
    "n1",
    "n2",
    "test",
    "Bayes_pack",
    "seed"
)
write_parquet(design_matrix_n2, "fig_homog/design_omni_f9")

arg_fx <- c("FindN2_homog_", "TimeN2_homog")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
    run_simulation(
        Row = i,
        name_results = arg_fx[1],
        name_times = arg_fx[2],
        design_matrix = design_matrix_n2,
        results_folder = folder_results
    )
}, mc.cores = 179)

# Collect data figures----------------------------------------------------------
# Figure 1: data
design_matrix_n2 <- read_parquet("fig_IU/design_iu_f1")
results_iu_f1 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_IU/f1",
    finding = "N2",
    name_results = "FindN2_IU_",
    file_name = "results_iu_f1",
    test = "intersection-union",
    save = TRUE
)

# Figure 1: times
times_iu_f1 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_IU/f1",
    finding = "N2",
    name_results = "TimeN2_IU",
    test = test,
    file_name = "times_FindN2_IU_f1"
)

# Figure 2: data
design_matrix_n2 <- read_parquet("fig_IU/design_iu_f2")
results_iu_f2 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_IU/f2",
    finding = "N2",
    name_results = "FindN2_IU_",
    test = "intersection-union",
    file_name = "results_iu_f2",
    save = TRUE
)
# Figure 2: Times
times_iu_f2 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_IU/f2",
    finding = "N2",
    name_results = "TimeN2_IU",
    test = "intersection-union",
    file_name = "times_FindN2_IU-f2"
)

# Figure 3: data
design_matrix_n2 <- read_parquet("fig_IU/design_iu_f3")
results_iu_f3 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_IU/f3",
    finding = "N2",
    name_results = "FindN2_IU_",
    test = "intersection-union",
    file_name = "results_iu_f3",
    save = TRUE
)
# Figure 3: Times
times_iu_f3 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_IU/f3",
    finding = "N2",
    name_results = "TimeN2_IU",
    test = "intersection-union",
    file_name = "times_FindN2_IU-f3"
)

# Figure 4:data
design_matrix_n2 <- read_parquet("fig_omni/design_omni_f4")
results_omni_f4 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_omni/f4",
    finding = "N2",
    name_results = "FindN2_omni_",
    test = "omnibus",
    file_name = "results_FindN2_omni_f4",
    save = TRUE
)
# Figure 4: times
times_omni_f4 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_omni/f4",
    finding = "N2",
    name_results = "TimeN2_omni",
    test = "omnibus",
    file_name = "times_FindN2_omni_f4"
)

# Figure 5:data
design_matrix_n2 <- read_parquet("fig_omni/design_omni_f5")
results_omni_f5 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_omni/f5",
    finding = "N2",
    name_results = "FindN2_omni_",
    test = "omnibus",
    file_name = "results_FindN2_omni_f5",
    save = TRUE
)
# Figure 5: times
times_omni_f5 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_omni/f5",
    finding = "N2",
    name_results = "TimeN2_omni",
    test = "omnibus",
    file_name = "times_FindN2_omni_f5"
)

# Figure 6:data
design_matrix_n2 <- read_parquet("fig_omni/design_omni_f6")
results_omni_f6 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_omni/f6",
    finding = "N2",
    name_results = "FindN2_omni_",
    test = "omnibus",
    file_name = "results_FindN2_omni_f6",
    save = TRUE
)
# Figure 6: times
times_omni_f6 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_omni/f6",
    finding = "N2",
    name_results = "TimeN2_omni",
    test = "omnibus",
    file_name = "times_FindN2_omni_f6"
)

# Figure 7: data
design_matrix_n2 <- read_parquet("fig_homog/design_homog_f7")
results_omni_f7 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_homog/f7",
    finding = "N2",
    name_results = "FindN2_homog_",
    test = "homogeneity",
    file_name = "results_FindN2_homog_f7",
    save = TRUE
)
times_omni_f7 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_homog/f7",
    finding = "N2",
    name_results = "TimeN2_homog_",
    test = "homogeneity",
    file_name = "times_findN2_homog_f7"
)

# Figure 8: data
design_matrix_n2 <- read_parquet("fig_homog/design_homog_f8")
results_omni_f8 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_homog/f8",
    finding = "N2",
    name_results = "FindN2_homog_",
    test = "homogeneity",
    file_name = "results_FindN2_homog_f8",
    save = TRUE
)
times_omni_f8 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_homog/f8",
    finding = "N2",
    name_results = "TimeN2_homog_",
    test = "homogeneity",
    file_name = "times_findN2_homog_f8"
)

# Figure 9: data
design_matrix_n2 <- read_parquet("fig_homog/design_homog_f9")
results_omni_f9 <- collect_results(
    design_matrix = design_matrix_n2,
    results_folder = "fig_homog/f9",
    finding = "N2",
    name_results = "FindN2_homog_",
    test = "homogeneity",
    file_name = "results_FindN2_homog_f9",
    save = TRUE
)
times_omni_f9 <- collect_times(
    design_matrix = design_matrix_n2,
    results_folder = "fig_homog/f9",
    finding = "N2",
    name_results = "TimeN2_homog_",
    test = "homogeneity",
    file_name = "times_findN2_homog_f9"
)