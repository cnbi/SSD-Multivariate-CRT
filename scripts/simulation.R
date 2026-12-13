###################### SIMULATION ########################################333
# Library
library(nanoparquet)
library(tidyverse)
library(ggplot2)
library(patchwork)

# Simulation for intersection-union test------------------------------------------
## Design matrix-----------------------------------------------------------------
# General factors
eff_size <- c(0.3, 0.5, 0.7, 0.9)
outcome_icc <- c(0.01, 0.05)   #rho0
intersubj_icc <- c(0.005, 0.025) #rho1
intrasubj_icc <- c(0.2, 0.5)  #rho2
pmp_thresh <- c(0.9, 0.95)
eta <- c(0.8)

# Test-specific factors
test <- c("intersection-union")
effect_sizes <- matrix(NA, nrow = 6, ncol = 2)
i <- 1
if (test == "intersection-union") {
  for (a in 1:length(eff_size)) {
    eff1 <- eff_size[a]
    for (b in 2:length(eff_size)) {
      eff2 <- eff_size[b]
      if (!eff1 == eff2) {
        if (eff1 < eff2) {
          effect_sizes[i, ] <- c(eff1, eff2)
          i <- i + 1
        }
      }
    }
    
  }
}
bf_pack <- c("bain")

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
  outcome_icc,
  intersubj_icc,
  intrasubj_icc,
  pmp_thresh,
  eta,
  fixed,
  n1,
  n2,
  test,
  bf_pack
)
effect_sizes  <- matrix(rep(t(effect_sizes), nrow(design_matrix_n2)),
                        ncol = ncol(effect_sizes),
                        byrow = TRUE)
effect_sizes <- effect_sizes[order(effect_sizes[, 1], effect_sizes[, 2]), ]
design_matrix_n2 <- cbind.data.frame(effect_sizes, design_matrix_n2)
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
write_parquet(design_matrix_n2, "design_matrix_iu")
design_matrix_n2 <- read_parquet("scripts/design_matrix_iu")
# Finding cluster size
n2 <- c(10, 40, 60) # Total number of clusters
fixed <- c("n2")
n1 <- 15
design_matrix_n1 <- expand.grid(
  eff_size,
  outcome_icc,
  intersubj_icc,
  intrasubj_icc,
  pmp_thresh,
  eta,
  fixed,
  n2,
  n1,
  test,
  bf_pack
)
colnames(design_matrix_n1) <- c(
  "effect_sizes",
  "out_specific_ICC",
  "intersubj_between_outICC",
  "intrasubj_between_outICC",
  "pmp_thresh",
  "eta",
  "fixed",
  "n2",
  "n1",
  "test",
  "Bayes_pack"
)

# Source
source("functions_simulation.R")
source("find_n2_multiv.R")

#Libraries
library(dplyr)   # Format tables
library(purrr)    # Format tables

# Creation folder for results
folder_results <- "IU4"
if (!dir.exists(folder_results)) {
  dir.create(folder_results)
}
arg_fx <- c("FindN2_IU_", "TimeN2_IU")

## Loop for every row-----------------------------------------------------------
for (Row in 3) {
  run_simulation(
    Row,
    name_results = arg_fx[1],
    name_times = arg_fx[2],
    design_matrix = design_matrix_n2,
    results_folder = folder_results,
    seed = 17
  )
}

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
  run_simulation(
    Row = i,
    name_results = arg_fx[1],
    name_times = arg_fx[2],
    design_matrix = design_matrix_n2,
    results_folder = folder_results
  )
}, mc.cores = 179)

## Collect results------------------------------------------------------------
collect_results(
  design_matrix = design_matrix_n2,
  results_folder = folder_results,
  finding = "N2",
  name_results = "FindN2_IU_",
  file_name = "results_iu",
  test = "intersection-union"
)
index_missingBF <- which(is.na(final_results_findN2$median.BF1c))
missing_BF <- final_results_findN2[which(is.na(final_results_findN2$median.BF1c)), ]
# Loop for every row
for (Row in 81) {
  seed <- 2106
  options(error = recover)
  run_simulation(
    Row,
    name_results = "FindN2_IU_",
    name_times = "TimeN2_IU",
    design_matrix = design_matrix_n2,
    results_folder = folder_results,
    seed
  )
}



## Parallelise version with future-----------------------------------------------
# Source
source("functions_simulation.R")
source("find_n2_multiv.R")

# Creation folder for results
folder_results <- "FindN2_iu_new"
if (!dir.exists(folder_results)) {
  dir.create(folder_results)
}
# Run simulation

arg_fx <- c("FindN2_IU_", "TimeN2_IU_") #Name of results, name of time, seed

simulation_parallelised(
  design_matrix = design_matrix_n2[1:5, ],
  folder = folder_results,
  nclusters = 5,
  parall = "future",
  required_fx = arg_fx
)


## Collect results in one matrix --------------------------------------------------
results_iu <- collect_results(
  design_matrix = design_matrix_n2,
  results_folder = "results/sim_results/IU4",
  finding = "N2",
  name_results = "FindN2_IU_",
  file_name = "results_iu",
  test = "intersection-union",
  save = TRUE
)

times_iu <- collect_times(
  design_matrix = design_matrix_n2,
  results_folder = "results/sim_results/IU4",
  finding = "N2",
  name_results = "TimeN2_IU",
  test = test,
  file_name = "times_FindN2_IU"
)

# Simulation fo Homogeneity of effect sizes-------------------------------------
# General factors
outcome_icc <- c(0.01, 0.05)
intersubj_icc <- c(0.005, 0.025)
intrasubj_icc <- c(0.2, 0.5)
pmp_thresh <- c(0.9, 0.95)
eta <- c(0.8)

# Test-specific factors
test <- c("homogeneity")
delta <- c(0.2, 0.3)
eff_size <- c(0.3, 0.6, 0.9)
effect_sizes <- matrix(NA, nrow = 3, ncol = 2)
i <- 1
for (a in 1:length(eff_size)) {
  eff1 <- eff_size[a]
  eff2 <- eff1 - 0.1
  effect_sizes[i, ] <- c(eff1, eff2)
  i <- i + 1
}

bf_pack <- c("bain")
# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
  delta,
  outcome_icc,
  intersubj_icc,
  intrasubj_icc,
  pmp_thresh,
  eta,
  fixed,
  n1,
  n2,
  test,
  bf_pack
)
effect_sizes  <- matrix(rep(t(effect_sizes), nrow(design_matrix_n2)),
                        ncol = ncol(effect_sizes),
                        byrow = TRUE)
effect_sizes <- effect_sizes[order(effect_sizes[, 1], effect_sizes[, 2]), ]
design_matrix_n2 <- cbind.data.frame(effect_sizes, design_matrix_n2)
design_matrix_n2 <- mutate(design_matrix_n2, seed = as.integer(sample(2^32 /
                                                                        2, n())))
colnames(design_matrix_n2) <- c(
  "eff_size1",
  "eff_size2",
  "delta",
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
write_parquet(design_matrix_n2, "design_matrix_homog")
design_matrix_n2 <- read_parquet("design_matrix_homog")
# Finding cluster size
n2 <- c(10, 40, 60) # Total number of clusters
fixed <- c("n2")
n1 <- 15
design_matrix_n1 <- expand.grid(
  eff_size,
  outcome_icc,
  intersubj_icc,
  intrasubj_icc,
  pmp_thresh,
  eta,
  fixed,
  n2,
  n1,
  test,
  bf_pack
)
colnames(design_matrix_n1) <- c(
  "effect_sizes",
  "out_specific_ICC",
  "intersubj_between_outICC",
  "intrasubj_between_outICC",
  "pmp_thresh",
  "eta",
  "fixed",
  "n2",
  "n1",
  "test",
  "Bayes_pack"
)

# Source
source("functions_simulation.R")
source("find_n2_multiv.R")

#Libraries
library(dplyr)   # Format tables
library(purrr)    # Format tables

# Creation folder for results
folder_results <- "homogeneity2"
if (!dir.exists(folder_results)) {
  dir.create(folder_results)
}
arg_fx <- c("FindN2_homog_", "TimeN2_homog_")

# Change name
# change <- list.files(folder_results, recursive = TRUE, full.names = TRUE)
# change <- change[252:502]
# change <- str_sort(change , numeric = TRUE)
# index <- c(252:502)
# change_df <- cbind(index, change)
# change_df <- change_df[order(as.numeric(change_df[, 1]), decreasing = TRUE), ]
# change_vector <- change_df[, 2]
# for (file in change_vector) {
#   file_name <- basename(file)
#   file_name_alone <- gsub(".RDS$", "", file_name)
#   number <- gsub("TimeN2_homoge_", "", file_name_alone)
#   actual_number <- as.integer(number) + 36
#   new_name <- paste0(folder_results, "/TimeN2_homoge_", actual_number, ".RDS")
#   file.rename(file, new_name)
# }
## Parallelise version with future-----------------------------------------------
# Source
source("functions_simulation.R")
source("find_n2_multiv.R")

results <- mclapply(1:nrow(design_matrix_n2), function(i) {
  run_simulation(
    Row = i,
    name_results = arg_fx[1],
    name_times = arg_fx[2],
    design_matrix = design_matrix_n2,
    results_folder = folder_results
  )
}, mc.cores = 179)

# Simulation for omnibus test-----------------------------------------------

# General factors
outcome_icc <- c(0.01, 0.05)
intersubj_icc <- c(0.005, 0.025)
intrasubj_icc <- c(0.2, 0.5)
pmp_thresh <- c(0.9, 0.95)
eta <- c(0.8)

# Test-specific factors
test <- c("omnibus")
eff_size <- c(0.2, 0.3, 0.5, 0.7, 0.9)
effect_sizes <- matrix(NA, nrow = 10, ncol = 2)
i <- 1
for (a in 1:length(eff_size)) {
  eff1 <- eff_size[a]
  for (b in 2:length(eff_size)) {
    eff2 <- eff_size[b]
    if (!eff1 == eff2) {
      if (eff1 < eff2) {
        effect_sizes[i, ] <- c(eff1, eff2)
        i <- i + 1
      }
    }
  }
}

bf_pack <- c("bain")

# Finding number of clusters
n1 <- c(5, 15, 30)
n2 <- 30
fixed <- c("n1")
design_matrix_n2 <- expand.grid(
  outcome_icc,
  intersubj_icc,
  intrasubj_icc,
  pmp_thresh,
  eta,
  fixed,
  n1,
  n2,
  test,
  bf_pack
)
effect_sizes  <- matrix(rep(t(effect_sizes), nrow(design_matrix_n2)),
                        ncol = ncol(effect_sizes),
                        byrow = TRUE)
effect_sizes <- effect_sizes[order(effect_sizes[, 1], effect_sizes[, 2]), ]
design_matrix_n2 <- cbind.data.frame(effect_sizes, design_matrix_n2)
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
write_parquet(design_matrix_n2, "design_matrix_omni")

design_matrix_n2 <- read_parquet("design_matrix_omni")

# Finding cluster size
n2 <- c(10, 40, 60) # Total number of clusters
fixed <- c("n2")
n1 <- 15
design_matrix_n1 <- expand.grid(
  eff_size,
  outcome_icc,
  intersubj_icc,
  intrasubj_icc,
  pmp_thresh,
  eta,
  fixed,
  n2,
  n1,
  test,
  bf_pack
)
colnames(design_matrix_n1) <- c(
  "effect_sizes",
  "out_specific_ICC",
  "intersubj_between_outICC",
  "intrasubj_between_outICC",
  "pmp_thresh",
  "eta",
  "fixed",
  "n2",
  "n1",
  "test",
  "Bayes_pack"
)

# Source
source("functions_simulation.R")
source("find_n2_multiv.R")

#Libraries
library(dplyr)   # Format tables
library(purrr)    # Format tables

# Creation folder for results
folder_results <- "omnibus2"
if (!dir.exists(folder_results)) {
  dir.create(folder_results)
}
arg_fx <- c("FindN2_omni_", "TimeN2_omni_")

## Parallelised simulation
clusters <- makeForkCluster(detectCores() * 0.75)
results <- mclapply(1:nrow(design_matrix_n2), function(i) {
  run_simulation(
    Row = i,
    name_results = arg_fx[1],
    name_times = arg_fx[2],
    design_matrix = design_matrix_n2,
    results_folder = folder_results
  )
}, mc.cores = 179)


#-----------------------------------------
simulation_parallelised(
  design_matrix = design_matrix_n2,
  folder = folder_results,
  nclusters = 160,
  parall = "future",
  required_fx = arg_fx
) # Name of results file, Name time files, master.seed

## Collect results
results_omni <- collect_results(
  design_matrix = design_matrix_n2,
  results_folder = "results/sim_results/omnibus4",
  finding = "N2",
  name_results = "FindN2_omni_",
  test = "omnibus",
  file_name = "results_FindN2_omni",
  save = TRUE
)
times_omni <- collect_times(
  design_matrix = design_matrix_n2,
  results_folder = "results/sim_results/omnibus4",
  finding = "N2",
  name_results = "TimeN2_omni_",
  test = "omnibus",
  file_name = "times_FindN2_omni"
)


# Plots-------------------------------------------------------------------------
library(ggplot2)
library(dplyr)
library(patchwork)

## Figure 4 ================================================
# results_FindN2_IU <- readRDS("IU2/results_FindN2_IU.RDS")
#ICCs
results_iu
rho_labs_intra <- c("rho[2]~'='~0.2", "rho[2]~'='~0.5")
names(rho_labs_intra) <- c("0.2", "0.5")
rho_labs_inter <- c("rho[1]~'='~0.005", "rho[1]~'='~0.025")
names(rho_labs_inter) <- c("0.005", "0.025")
panel_labels <- data.frame(
  intrasubj_between_outICC  = c("0.2", "0.5", "0.2", "0.5"),
  intersubj_between_outICC  = c("0.005", "0.005", "0.025", "0.025")
)

pairs_panels <- list(
  c(inter = 0.005, intra = 0.2),
  c(inter = 0.005, intra = 0.5),
  c(inter = 0.025, intra = 0.2),
  c(inter = 0.025, intra = 0.5)
)


results_iu_plot <- results_iu[(results_iu$eff_size1 == 0.3) &
                                (results_iu$eff_size2 == 0.5) &
                                (results_iu$pmp_thresh == 0.95) , ]
base <- ggplot(results_iu_plot,
               aes(
                 x = n1.final,
                 y = n2.final,
                 color = as.factor(out_specific_ICC),
                 shape = as.factor(out_specific_ICC)
               )) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = bquote(rho[0]), shape = bquote(rho[0])) +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(text = element_text(size = 12), legend.position = "bottom") + ylim(0, (90 + 5)) +
  scale_x_continuous(breaks = c(5, 15, 30))

plot_iccs <- base + facet_grid(
  rows = vars(intersubj_between_outICC),
  cols = vars(intrasubj_between_outICC),
  labeller = labeller(
    intersubj_between_outICC = rho_labs_inter,
    intrasubj_between_outICC = rho_labs_intra,
    .default = label_parsed
  )
) + geom_text(
  size = 5,
  fontface = "bold",
  data = panel_labels,
  mapping = aes(x = -Inf, y = -Inf, label = label),
  hjust = -0.5,
  vjust = -0.5,
  inherit.aes = FALSE
)
plot_iccs


plots <- lapply(pairs_panels, function(co) {
  sub <- results_iu_plot[results_iu_plot$intersubj_between_outICC == co["inter"] &
                           results_iu_plot$intrasubj_between_outICC == co["intra"], ]
  
  # Build strip label strings for title
  row_lab <- rho_labs_inter[as.character(co["inter"])]
  col_lab <- rho_labs_intra[as.character(co["intra"])]
  
  sub$panel_lab <- paste0(col_lab, "~','~", row_lab)
  
  ggplot(sub,
         aes(
           x = n1.final,
           y = n2.final,
           color = as.factor(out_specific_ICC),
           shape = as.factor(out_specific_ICC)
         )) +
    geom_point() + geom_line() +
    scale_color_brewer(palette = "Set2") +
    scale_fill_brewer("Set2") +
    labs(color = bquote(rho[0]), shape = bquote(rho[0])) +
    xlab("Cluster size") +
    ylab("Number of\nclusters") +
    ylim(0, 95) +
    scale_x_continuous(breaks = c(5, 15, 30)) +
    facet_wrap( ~ panel_lab, labeller = label_parsed) +
    theme(
      text          = element_text(size = 12),
      axis.title    = element_text(size = 10),
      axis.text     = element_text(size = 10),
      plot.title    = element_text(size = 9, hjust = 0.5),
      legend.position = "none"
    )
})

plot_iccs <- wrap_plots(plots, ncol = 2) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &
  theme(plot.tag    = element_text(size = 12, face = "bold"),
        legend.position = "bottom")

# Save plot with proportions for slide
ggsave(
  plot = plot_iccs,
  filename = "plot_iccs.eps",
  width = 180,
  height = 130,
  units = "mm",
  device = "eps",
  dpi = 300
)
ggsave(
  plot = plot_iccs,
  filename = "figure4.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)
## Figure 5============================================================
# Effect sizes
eff_size1_lab <- c("d 1: 0.3", "d 1: 0.5", "d 1:0.7")
eff_size1_lab <-  c("d[1]~': 0.3'", "d[1]~': 0.5'", "d[1]~': 0.7'")

names(eff_size1_lab) <- c("0.3", "0.5", "0.7")
eff_size2_lab <- c("d 2: 0.5", "d 2: 0.7", "d 2: 0.9")
names(eff_size2_lab) <- c("0.5", "0.7", "0.9")

panel_labels2 <- data.frame(eff_pair = factor(
  c(
    "atop(d[1]~': 0.3', d[2]~': 0.5')",
    "atop(d[1]~': 0.3', d[2]~': 0.7')",
    "atop(d[1]~': 0.3', d[2]~': 0.9')",
    "atop(d[1]~': 0.5', d[2]~': 0.7')",
    "atop(d[1]~': 0.5', d[2]~': 0.9')",
    "atop(d[1]~': 0.7', d[2]~': 0.9')"
  ),
  levels = c(
    "atop(d[1]~': 0.3', d[2]~': 0.5')",
    "atop(d[1]~': 0.3', d[2]~': 0.7')",
    "atop(d[1]~': 0.3', d[2]~': 0.9')",
    "atop(d[1]~': 0.5', d[2]~': 0.7')",
    "atop(d[1]~': 0.5', d[2]~': 0.9')",
    "atop(d[1]~': 0.7', d[2]~': 0.9')"
  )
),
label = c("A", "B", "C", "D", "E", "F"))

results_iu_plot <- results_iu[(results_iu$intersubj_between_outICC == 0.025) &
                                (results_iu$intrasubj_between_outICC == 0.5) &
                                (results_iu$pmp_thresh == 0.95) , ]

results_iu_plot2 <- results_iu_plot %>%
  mutate(
    eff_pair = paste0(eff_size1, "_", eff_size2),
    eff_pair = factor(
      eff_pair,
      levels = c(
        "0.3_0.5",
        "0.3_0.7",
        "0.3_0.9",
        "0.5_0.7",
        "0.5_0.9",
        "0.7_0.9"
      ),
      labels = c(
        "atop(d[1]~': 0.3', d[2]~': 0.5')",
        "atop(d[1]~': 0.3', d[2]~': 0.7')",
        "atop(d[1]~': 0.3', d[2]~': 0.9')",
        "atop(d[1]~': 0.5', d[2]~': 0.7')",
        "atop(d[1]~': 0.5', d[2]~': 0.9')",
        "atop(d[1]~': 0.7', d[2]~': 0.9')"
      )
    )
  )
base2 <- ggplot(results_iu_plot2,
                aes(
                  x = n1.final,
                  y = n2.final,
                  colour = as.factor(out_specific_ICC),
                  shape  = as.factor(out_specific_ICC)
                )) +
  geom_point() +
  geom_line() + scale_x_continuous(breaks = c(5, 15, 30)) +
  scale_color_brewer(palette = "Set2") +
  labs(colour =  bquote(rho[0]), shape =  bquote(rho[0])) +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom", text =  element_text(size = 12)) +
  ylim(0, 95)

plot_effsiz <- base2 +
  facet_wrap(~ eff_pair, ncol = 3, labeller = label_parsed) +
  geom_text(
    size = 3,
    fontface = "bold",
    data = panel_labels2,
    mapping = aes(x = -Inf, y = -Inf, label = label),
    hjust = -0.5,
    vjust = -0.5,
    inherit.aes = FALSE
  )

plot_effsiz

# Split into 6 individual plots, one per eff_pair level
eff_levels <- levels(results_iu_plot2$eff_pair)

plots <- lapply(eff_levels, function(ep) {
  base2 +
    subset(results_iu_plot2, eff_pair == ep) +
    facet_wrap( ~ eff_pair, labeller = label_parsed) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "none",
      axis.title = element_text(size = 10)
    ) +
    ylab("Number of\nclusters") +   # two-line y-axis
    xlab("Cluster size")
})

# Combine and add A, B, C... tags outside panels
plot_effsiz <- wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &  # single shared legend
  theme(plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom")

# Save plot with proportions for slide
ggsave(
  plot = plot_effsiz,
  filename = "figure5.eps",
  width = 180,
  height = 115,
  units = "mm",
  device = "eps",
  dpi = 300
)
ggsave(
  plot = plot_effsiz,
  filename = "figure5.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)

## Figure 6====================================================================
# Thresholds
results_iu_plot <- results_iu[(results_iu$intersubj_between_outICC == 0.025) &
                                (results_iu$intrasubj_between_outICC ==
                                   0.5) &
                                (results_iu$out_specific_ICC == 0.05) , ]

panel_labels2 <- data.frame(eff_pair = factor(
  c(
    "atop(d[1]~': 0.3', d[2]~': 0.5')",
    "atop(d[1]~': 0.3', d[2]~': 0.7')",
    "atop(d[1]~': 0.3', d[2]~': 0.9')",
    "atop(d[1]~': 0.5', d[2]~': 0.7')",
    "atop(d[1]~': 0.5', d[2]~': 0.9')",
    "atop(d[1]~': 0.7', d[2]~': 0.9')"
  ),
  levels = c(
    "atop(d[1]~': 0.3', d[2]~': 0.5')",
    "atop(d[1]~': 0.3', d[2]~': 0.7')",
    "atop(d[1]~': 0.3', d[2]~': 0.9')",
    "atop(d[1]~': 0.5', d[2]~': 0.7')",
    "atop(d[1]~': 0.5', d[2]~': 0.9')",
    "atop(d[1]~': 0.7', d[2]~': 0.9')"
  )
),
label = c("A", "B", "C", "D", "E", "F"))


results_iu_plot2 <- results_iu_plot %>%
  mutate(
    eff_pair = paste0(eff_size1, "_", eff_size2),
    # Simple key like "0.3_0.5"
    eff_pair = factor(
      eff_pair,
      levels = c(
        "0.3_0.5",
        "0.3_0.7",
        "0.3_0.9",
        "0.5_0.7",
        "0.5_0.9",
        "0.7_0.9"
      ),
      labels = c(
        "atop(d[1]~': 0.3', d[2]~': 0.5')",
        "atop(d[1]~': 0.3', d[2]~': 0.7')",
        "atop(d[1]~': 0.3', d[2]~': 0.9')",
        "atop(d[1]~': 0.5', d[2]~': 0.7')",
        "atop(d[1]~': 0.5', d[2]~': 0.9')",
        "atop(d[1]~': 0.7', d[2]~': 0.9')"
      )
    )
  )
base2 <- ggplot(results_iu_plot2,
                aes(
                  x = n1.final,
                  y = n2.final,
                  colour = as.factor(pmp_thresh),
                  shape  = as.factor(pmp_thresh)
                )) +
  geom_point() +
  geom_line() + scale_x_continuous(breaks = c(5, 15, 30)) +
  scale_color_brewer(palette = "Set2") +
  labs(colour = "PMP threshold", shape = "PMP threshold") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom", text =  element_text(size = 12)) +
  ylim(0, 95)
#
# plot_thres <- base2 +
#   facet_wrap( ~ eff_pair, ncol = 3, labeller = label_parsed)
#
# plot_thres


# Split into 6 individual plots, one per eff_pair level
eff_levels <- levels(results_iu_plot2$eff_pair)

plots <- lapply(eff_levels, function(ep) {
  base2 %+%
    subset(results_iu_plot2, eff_pair == ep) +
    facet_wrap( ~ eff_pair, labeller = label_parsed) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "none",
      axis.title = element_text(size = 10)
    ) +
    ylab("Number of\nclusters") +   # two-line y-axis
    xlab("Cluster size")
})

# Combine and add A, B, C... tags outside panels
plot_thres <- wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &  # single shared legend
  theme(plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom")

# Save plot with proportions for slide
ggsave(
  plot = plot_thres,
  filename = "figure6.eps",
  width = 180,
  height = 115,
  units = "mm",
  device = "eps",
  dpi = 300
)
ggsave(
  plot = plot_thres,
  filename = "figure6.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)
# OMNIBUS #-------------
## Figure 7========================================================================
# results_FindN2_omni <- readRDS("omnibus/results_FindN2_omni.RDS")
results_omni <- results_FindN2_omni
rho_labs_intra <- c("rho[2]~'='~0.2", "rho[2]~'='~0.5")
names(rho_labs_intra) <- c("0.2", "0.5")
rho_labs_inter <- c("rho[1]~'='~0.005", "rho[1]~'='~0.025")
names(rho_labs_inter) <- c("0.005", "0.025")
results_omni_plot <- results_omni[(results_omni$eff_size1 == 0.3) &
                                    (results_omni$eff_size2 == 0.5) &
                                    (results_omni$pmp_thresh == 0.95), ]
pairs_panels <- list(
  c(inter = 0.005, intra = 0.2),
  c(inter = 0.005, intra = 0.5),
  c(inter = 0.025, intra = 0.2),
  c(inter = 0.025, intra = 0.5)
)

# base <- ggplot(results_omni_plot,
#                aes(
#                  x = n1.final,
#                  y = n2.final,
#                  color = as.factor(out_specific_ICC),
#                  shape = as.factor(out_specific_ICC)
#                )) +
#   geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
#   scale_fill_brewer("Set2") + labs(color = bquote(rho[0]), shape = bquote(rho[0])) +
#   xlab("Cluster size") + ylab("Number of clusters") +
#   theme(text = element_text(size = 12), legend.position = "bottom") + ylim(0, 90) +
#   scale_x_continuous(breaks = c(5, 15, 30))
#
# plot_iccs_omni <- base + facet_grid(
#   rows = vars(intersubj_between_outICC),
#   cols = vars(intrasubj_between_outICC),
#   labeller = labeller(
#     intersubj_between_outICC = rho_labs_inter,
#     intrasubj_between_outICC = rho_labs_intra,
#     .default = label_parsed
#   )
# )
# plot_iccs_omni


plots <- lapply(pairs_panels, function(co) {
  sub <- results_omni_plot[results_omni_plot$intersubj_between_outICC == co["inter"] &
                             results_omni_plot$intrasubj_between_outICC == co["intra"], ]
  
  # Build strip label strings for title
  row_lab <- rho_labs_inter[as.character(co["inter"])]
  col_lab <- rho_labs_intra[as.character(co["intra"])]
  
  sub$panel_lab <- paste0(col_lab, "~','~", row_lab)
  
  ggplot(sub,
         aes(
           x = n1.final,
           y = n2.final,
           color = as.factor(out_specific_ICC),
           shape = as.factor(out_specific_ICC)
         )) +
    geom_point() + geom_line() +
    scale_color_brewer(palette = "Set2") +
    scale_fill_brewer("Set2") +
    labs(color = bquote(rho[0]), shape = bquote(rho[0])) +
    xlab("Cluster size") +
    ylab("Number of\nclusters") +
    ylim(0, 95) +
    scale_x_continuous(breaks = c(5, 15, 30)) +
    facet_wrap( ~ panel_lab, labeller = label_parsed) +
    theme(
      text          = element_text(size = 12),
      axis.title    = element_text(size = 10),
      axis.text     = element_text(size = 10),
      plot.title    = element_text(size = 9, hjust = 0.5),
      legend.position = "none"
    )
})

plot_iccs_omni <- wrap_plots(plots, ncol = 2) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &
  theme(plot.tag    = element_text(size = 12, face = "bold"),
        legend.position = "bottom")


# Save plot with proportions for slide
ggsave(
  plot = plot_iccs_omni,
  filename = "figure7.eps",
  width = 180,
  height = 130,
  units = "mm",
  device = "eps",
  dpi = 300
)

ggsave(
  plot = plot_iccs_omni,
  filename = "figure7.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)

## Figure 8=========================================================
# Effect sizes
eff_size1_lab <- c("d 1: 0.2", "d 1: 0.3", "d 1: 0.5", "d 1: 0.7")
names(eff_size1_lab) <- c("0.2", "0.3", "0.5", "0.7")
eff_size2_lab <- c("d 2: 0.3", "d 2: 0.5", "d 2: 0.7", "d 2: 0.9")
names(eff_size2_lab) <- c("0.3", "0.5", "0.7", "0.9")


panel_labels2 <- data.frame(
  eff_pair = factor(
    c(
      "atop(d[1]~': 0.2', d[2]~': 0.3')",
      "atop(d[1]~': 0.2', d[2]~': 0.5')",
      "atop(d[1]~': 0.2', d[2]~': 0.7')",
      "atop(d[1]~': 0.2', d[2]~': 0.9')",
      "atop(d[1]~': 0.3', d[2]~': 0.5')",
      "atop(d[1]~': 0.3', d[2]~': 0.7')",
      "atop(d[1]~': 0.3', d[2]~': 0.9')",
      "atop(d[1]~': 0.5', d[2]~': 0.7')",
      "atop(d[1]~': 0.5', d[2]~': 0.9')",
      "atop(d[1]~': 0.7', d[2]~': 0.9')"
    ),
    levels = c(
      "atop(d[1]~': 0.2', d[2]~': 0.3')",
      "atop(d[1]~': 0.2', d[2]~': 0.5')",
      "atop(d[1]~': 0.2', d[2]~': 0.7')",
      "atop(d[1]~': 0.2', d[2]~': 0.9')",
      "atop(d[1]~': 0.3', d[2]~': 0.5')",
      "atop(d[1]~': 0.3', d[2]~': 0.7')",
      "atop(d[1]~': 0.3', d[2]~': 0.9')",
      "atop(d[1]~': 0.5', d[2]~': 0.7')",
      "atop(d[1]~': 0.5', d[2]~': 0.9')",
      "atop(d[1]~': 0.7', d[2]~': 0.9')"
    )
  ),
  label = c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J")
)

results_omni_plot <- results_omni[(results_omni$intersubj_between_outICC == 0.025) &
                                    (results_omni$intrasubj_between_outICC == 0.5) &
                                    (results_omni$pmp_thresh == 0.95), ]

results_omni_plot2 <- results_omni_plot %>%
  mutate(
    eff_pair = paste0(eff_size1, "_", eff_size2),
    eff_pair = factor(
      eff_pair,
      levels = c(
        "0.2_0.3",
        "0.2_0.5",
        "0.2_0.7",
        "0.2_0.9",
        "0.3_0.5",
        "0.3_0.7",
        "0.3_0.9",
        "0.5_0.7",
        "0.5_0.9",
        "0.7_0.9"
      ),
      labels = c(
        "atop(d[1]~': 0.2', d[2]~': 0.3')",
        "atop(d[1]~': 0.2', d[2]~': 0.5')",
        "atop(d[1]~': 0.2', d[2]~': 0.7')",
        "atop(d[1]~': 0.2', d[2]~': 0.9')",
        "atop(d[1]~': 0.3', d[2]~': 0.5')",
        "atop(d[1]~': 0.3', d[2]~': 0.7')",
        "atop(d[1]~': 0.3', d[2]~': 0.9')",
        "atop(d[1]~': 0.5', d[2]~': 0.7')",
        "atop(d[1]~': 0.5', d[2]~': 0.9')",
        "atop(d[1]~': 0.7', d[2]~': 0.9')"
      )
    )
  )

# base <- ggplot(results_omni_plot,
#                aes(
#                  x = n1.final,
#                  y = n2.final,
#                  color = as.factor(out_specific_ICC),
#                  shape = as.factor(out_specific_ICC)
#                )) +
#   geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
#   scale_fill_brewer("Set2") + labs(color = "ρ_0", shape = "ρ_0") +
#   xlab("Cluster size") + ylab("Number of clusters") +
#   theme(legend.position = "bottom", text = element_text(size = 8)) + ylim(0, (250 + 5))
#
# plot_effsiz_omni <- base + facet_grid(
#   rows = vars(eff_size1),
#   cols = vars(eff_size2),
#   labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
# )
# plot_effsiz_omni
#
# results_omni_plot2 <- results_omni_plot %>%
#   mutate(eff_pair = factor(paste0("d 1: ", eff_size1, "\nd 2: ", eff_size2)))
#
base2 <- ggplot(
  results_omni_plot2,
  aes(
    x = n1.final,
    y = n2.final,
    colour = as.factor(out_specific_ICC),
    shape  = as.factor(out_specific_ICC)
  )
) +
  geom_point() +
  geom_line() + scale_x_continuous(breaks = c(5, 15, 30)) +
  scale_color_brewer(palette = "Set2") +
  labs(colour = "ρ_0", shape = "ρ_0") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom", text =  element_text(size = 12)) +
  ylim(0, 200)
#
# plot_effsiz_omni <- base2 +
#   facet_wrap( ~ eff_pair, ncol = 3)

# Split into 6 individual plots, one per eff_pair level
eff_levels <- levels(results_omni_plot2$eff_pair)

plots <- lapply(eff_levels, function(ep) {
  base2 +
    subset(results_omni_plot2, eff_pair == ep) +
    facet_wrap( ~ eff_pair, labeller = label_parsed) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "none",
      axis.title = element_text(size = 10)
    ) +
    ylab("Number of\nclusters") +   # two-line y-axis
    xlab("Cluster size")
})

# Combine and add A, B, C... tags outside panels
plot_effsiz <- wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &  # single shared legend
  theme(plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom")


plot_effsiz

# Save plot with proportions for slide
ggsave(
  plot = plot_effsiz_omni,
  filename = "plot_effsiz_omni.eps",
  width = 180,
  height = 150,
  units = "mm",
  device = "eps",
  dpi = 300
)

ggsave(
  plot = plot_effsiz,
  filename = "figure8.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)

# Figure 9 ============================================================================
# Thresholds
results_omni_plot <- results_omni[(results_omni$intersubj_between_outICC == 0.025) &
                                    (results_omni$intrasubj_between_outICC == 0.5) &
                                    (results_omni$out_specific_ICC == 0.05), ]

panel_labels2 <- data.frame(
  eff_pair = factor(
    c(
      "atop(d[1]~': 0.2', d[2]~': 0.3')",
      "atop(d[1]~': 0.2', d[2]~': 0.5')",
      "atop(d[1]~': 0.2', d[2]~': 0.7')",
      "atop(d[1]~': 0.2', d[2]~': 0.9')",
      "atop(d[1]~': 0.3', d[2]~': 0.5')",
      "atop(d[1]~': 0.3', d[2]~': 0.7')",
      "atop(d[1]~': 0.3', d[2]~': 0.9')",
      "atop(d[1]~': 0.5', d[2]~': 0.7')",
      "atop(d[1]~': 0.5', d[2]~': 0.9')",
      "atop(d[1]~': 0.7', d[2]~': 0.9')"
    ),
    levels = c(
      "atop(d[1]~': 0.2', d[2]~': 0.3')",
      "atop(d[1]~': 0.2', d[2]~': 0.5')",
      "atop(d[1]~': 0.2', d[2]~': 0.7')",
      "atop(d[1]~': 0.2', d[2]~': 0.9')",
      "atop(d[1]~': 0.3', d[2]~': 0.5')",
      "atop(d[1]~': 0.3', d[2]~': 0.7')",
      "atop(d[1]~': 0.3', d[2]~': 0.9')",
      "atop(d[1]~': 0.5', d[2]~': 0.7')",
      "atop(d[1]~': 0.5', d[2]~': 0.9')",
      "atop(d[1]~': 0.7', d[2]~': 0.9')"
    )
  ),
  label = c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J")
)

# results_omni_plot2 <- results_omni_plot %>%
#   mutate(eff_pair = factor(paste0("d 1: ", eff_size1, "\nd 2: ", eff_size2)))

results_omni_plot2 <- results_omni_plot %>%
  mutate(
    eff_pair = paste0(eff_size1, "_", eff_size2),
    eff_pair = factor(
      eff_pair,
      levels = c(
        "0.2_0.3",
        "0.2_0.5",
        "0.2_0.7",
        "0.2_0.9",
        "0.3_0.5",
        "0.3_0.7",
        "0.3_0.9",
        "0.5_0.7",
        "0.5_0.9",
        "0.7_0.9"
      ),
      labels = c(
        "atop(d[1]~': 0.2', d[2]~': 0.3')",
        "atop(d[1]~': 0.2', d[2]~': 0.5')",
        "atop(d[1]~': 0.2', d[2]~': 0.7')",
        "atop(d[1]~': 0.2', d[2]~': 0.9')",
        "atop(d[1]~': 0.3', d[2]~': 0.5')",
        "atop(d[1]~': 0.3', d[2]~': 0.7')",
        "atop(d[1]~': 0.3', d[2]~': 0.9')",
        "atop(d[1]~': 0.5', d[2]~': 0.7')",
        "atop(d[1]~': 0.5', d[2]~': 0.9')",
        "atop(d[1]~': 0.7', d[2]~': 0.9')"
      )
    )
  )


# base2 <- ggplot(
#   results_omni_plot2,
#   aes(
#     x = n1.final,
#     y = n2.final,
#     colour = as.factor(pmp_thresh),
#     shape  = as.factor(pmp_thresh)
#   )
# ) +
#   geom_point() +
#   geom_line() + scale_x_continuous(breaks = c(5, 15, 30)) +
#   scale_color_brewer(palette = "Set2") +
#   labs(colour = "PMP threshold", shape = "PMP threshold") +
#   xlab("Cluster size") + ylab("Number of clusters") +
#   theme(legend.position = "bottom", text =  element_text(size = 12)) +
#   ylim(0, 200)

# plot_thres_omni <- base2 +
#   facet_wrap( ~ eff_pair, ncol = 3)

# plot_thres_omni

eff_levels <- levels(results_omni_plot2$eff_pair)

plots <- lapply(eff_levels, function(ep) {
  base2 %+%
    subset(results_omni_plot2, eff_pair == ep) +
    facet_wrap( ~ eff_pair, labeller = label_parsed) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "none",
      axis.title = element_text(size = 10)
    ) +
    ylab("Number of\nclusters") +   # two-line y-axis
    xlab("Cluster size")
})

# Combine and add A, B, C... tags outside panels
plot_thres <- wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &  # single shared legend
  theme(plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom")

# Save plot with proportions for slide
ggsave(
  plot = plot_thres_omni,
  filename = "plot_thres_omni.eps",
  width = 180,
  height = 140,
  units = "mm",
  device = "eps",
  dpi = 300
)

ggsave(
  plot = plot_thres,
  filename = "figure9.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)

# HOMOGENEITY----------------

collect_results(
  design_matrix = design_matrix_n2,
  results_folder = "results/sim_results/homogeneity3",
  finding = "N2",
  name_results = "FindN2_homog_",
  test = "homogeneity",
  file_name = "results_FindN2_homog",
  save = TRUE
)
collect_times(
  design_matrix = design_matrix_n2,
  results_folder = "results/sim_results/homogeneity3",
  finding = "N2",
  name_results = "TimeN2_homog_",
  test = "homogeneity",
  file_name = "times_findN2_homog"
)

# Figure 11 ===============================================

## Data
results_FindN2_homoge <- readRDS("homogeneity/results_FindN2_homoge.RDS")
results_homoge <- results_FindN2_homoge

## ICCs
rho_labs_intra <- c("rho[2]~'='~0.2", "rho[2]~'='~0.5")
names(rho_labs_intra) <- c("0.2", "0.5")
rho_labs_inter <- c("rho[1]~'='~0.005", "rho[1]~'='~0.025")
names(rho_labs_inter) <- c("0.005", "0.025")

panel_labels <- data.frame(
  intrasubj_between_outICC  = c("0.2", "0.5", "0.2", "0.5"),
  intersubj_between_outICC  = c("0.005", "0.005", "0.025", "0.025")
)

pairs_panels <- list(
  c(inter = 0.005, intra = 0.2),
  c(inter = 0.005, intra = 0.5),
  c(inter = 0.025, intra = 0.2),
  c(inter = 0.025, intra = 0.5)
)

results_homoge_plot <- results_homoge[(results_homoge$eff_size1 == 0.3) &
                                        (results_homoge$pmp_thresh == 0.95) &
                                        (results_homoge$delta == 0.3), ]

# base <- ggplot(
#   results_homoge_plot,
#   aes(
#     x = n1.final,
#     y = n2.final,
#     color = as.factor(out_specific_ICC),
#     shape = as.factor(out_specific_ICC)
#   )
# ) +
#   geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
#   scale_fill_brewer("Set2") + labs(color = bquote(rho[0]), shape = bquote(rho[0])) +
#   xlab("Cluster size") + ylab("Number of clusters") +
#   theme(legend.position = "bottom", text =  element_text(size = 12)) + ylim(0, (280)) +
#   scale_x_continuous(breaks = c(5, 15, 30))
#
# plot_iccs_homoge <- base + facet_grid(
#   rows = vars(intersubj_between_outICC),
#   cols = vars(intrasubj_between_outICC),
#   labeller = labeller(
#     intersubj_between_outICC = rho_labs_inter,
#     intrasubj_between_outICC = rho_labs_intra,
#     .default = label_parsed
#   )
# )
# plot_iccs_homoge

plots <- lapply(pairs_panels, function(co) {
  sub <- results_homoge_plot[results_homoge_plot$intersubj_between_outICC == co["inter"] &
                               results_homoge_plot$intrasubj_between_outICC == co["intra"], ]
  
  # Build strip label strings for title
  row_lab <- rho_labs_inter[as.character(co["inter"])]
  col_lab <- rho_labs_intra[as.character(co["intra"])]
  
  sub$panel_lab <- paste0(col_lab, "~','~", row_lab)
  
  ggplot(sub,
         aes(
           x = n1.final,
           y = n2.final,
           color = as.factor(out_specific_ICC),
           shape = as.factor(out_specific_ICC)
         )) +
    geom_point() + geom_line() +
    scale_color_brewer(palette = "Set2") +
    scale_fill_brewer("Set2") +
    labs(color = bquote(rho[0]), shape = bquote(rho[0])) +
    xlab("Cluster size") +
    ylab("Number of\nclusters") +
    ylim(0, 300) +
    scale_x_continuous(breaks = c(5, 15, 30)) +
    facet_wrap( ~ panel_lab, labeller = label_parsed) +
    theme(
      text          = element_text(size = 12),
      axis.title    = element_text(size = 10),
      axis.text     = element_text(size = 10),
      plot.title    = element_text(size = 9, hjust = 0.5),
      legend.position = "none"
    )
})

plot_iccs <- wrap_plots(plots, ncol = 2) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &
  theme(plot.tag    = element_text(size = 12, face = "bold"),
        legend.position = "bottom")

# Save plot with proportions for slide
ggsave(
  plot = plot_iccs_homoge,
  filename = "plot_iccs_homoge.eps",
  width = 180,
  height = 130,
  units = "mm",
  device = "eps",
  dpi = 300
)

ggsave(
  plot = plot_iccs,
  filename = "figure11.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)

# Figure 12 ====================================

# Effect sizes
# results_homog_plot2 <- results_homog_plot2 %>%
#   mutate(
#     delta_fac = factor(delta, levels = c(0.2, 0.3), labels = c("Delta == 0.2", "Delta == 0.3"))
#   )
results_homoge_filtered <- results_homoge %>%
  filter(intersubj_between_outICC == 0.025,
         intrasubj_between_outICC == 0.5,
         pmp_thresh == 0.95) %>%
  mutate(
    # Set up math-friendly character factors for effect sizes
    eff_pair = paste0(eff_size1, "_", eff_size2),
    eff_pair = factor(
      eff_pair,
      levels = c("0.3_0.2", "0.6_0.5", "0.9_0.8"),
      labels = c(
        "atop(d[1]~': 0.3', d[2]~': 0.2')",
        "atop(d[1]~': 0.6', d[2]~': 0.5')",
        "atop(d[1]~': 0.9', d[2]~': 0.8')"
      )
    ),
    # Setup row layout factors for delta
    delta_fac = factor(
      delta,
      levels = c(0.2, 0.3),
      labels = c("Delta == 0.2", "Delta == 0.3")
    )
  )

grid_layout <- expand.grid(
  eff_pair  = levels(results_homoge_filtered$eff_pair),
  delta_fac = levels(results_homoge_filtered$delta_fac)
) %>%
  arrange(desc(delta_fac), eff_pair)

plot_list <- lapply(1:nrow(grid_layout), function(i) {
  current_eff   <- grid_layout$eff_pair[i]
  current_delta <- grid_layout$delta_fac[i]
  
  # Filter data specific to just this matrix coordinate block
  panel_data <- results_homoge_filtered %>%
    filter(eff_pair == current_eff, delta_fac == current_delta)
  
  ggplot(panel_data,
         aes(
           x = n1.final,
           y = n2.final,
           colour = as.factor(out_specific_ICC),
           shape = as.factor(out_specific_ICC)
         )) +
    geom_point() +
    geom_line() +
    scale_x_continuous(breaks = c(5, 15, 30)) +
    scale_color_brewer(palette = "Set2") +
    ylim(0, 500) +
    labs(
      colour = expression(rho[0]),
      shape  = expression(rho[0]),
      x = "Cluster size",
      y = "Number of clusters"
    ) +
    # Kept inside facet to preserve the grey header background strip format
    facet_grid(delta_fac ~ eff_pair,
               labeller = labeller(delta_fac = label_parsed, eff_pair = label_parsed)) +
    theme_bw() +
    theme(
      legend.position = "none",
      # Strip legends out of individual plots
      text = element_text(size = 11),
      axis.title = element_text(size = 10)
    )
})

# 4. Use patchwork to stitch them into a 2x3 layout matrix & inject A, B, C, D... tags
plot_effsiz_final <- wrap_plots(plot_list, ncol = 3, nrow = 2) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &
  # Collect into a single common shared legend
  theme(
    plot.tag = element_text(size = 14, face = "bold"),
    # Settings for the A, B, C labels
    legend.position = "bottom"
  )

panel_labels2 <- data.frame(
  eff_pair = factor(
    c(
      "atop(d[1]~': 0.3', d[2]~': 0.2')",
      "atop(d[1]~': 0.6', d[2]~': 0.5')",
      "atop(d[1]~': 0.9', d[2]~': 0.8')"
    ),
    levels = c(
      "atop(d[1]~': 0.3', d[2]~': 0.2')",
      "atop(d[1]~': 0.6', d[2]~': 0.5')",
      "atop(d[1]~': 0.9', d[2]~': 0.8')"
    )
  ),
  label = c("A", "B", "C", "D", "E", "F", "G", "H", "I")
)

results_homoge_plot <- results_homoge[(results_homoge$intersubj_between_outICC == 0.025) &
                                        (results_homoge$intrasubj_between_outICC == 0.5) &
                                        (results_homoge$pmp_thresh == 0.95), ]

results_homog_plot2 <- results_homoge_plot %>%
  mutate(
    eff_pair = paste0(eff_size1, "_", eff_size2),
    eff_pair = factor(
      eff_pair,
      levels = c(
        "0.3_0.2",
        "0.3_0.5",
        "0.3_0.8",
        "0.6_0.2",
        "0.6_0.5",
        "0.6_0.8",
        "0.9_0.2",
        "0.9_0.5",
        "0.9_0.8"
      ),
      labels = c(
        "atop(d[1]~': 0.3', d[2]~': 0.2')",
        "atop(d[1]~': 0.3', d[2]~': 0.5')",
        "atop(d[1]~': 0.3', d[2]~': 0.8')",
        "atop(d[1]~': 0.6', d[2]~': 0.2')",
        "atop(d[1]~': 0.6', d[2]~': 0.5')",
        "atop(d[1]~': 0.6', d[2]~': 0.8')",
        "atop(d[1]~': 0.9', d[2]~': 0.2')",
        "atop(d[1]~': 0.9', d[2]~': 0.5')",
        "atop(d[1]~': 0.9', d[2]~': 0.8')"
      )
    )
  )


# base <- ggplot(
#   results_homoge_plot,
#   aes(
#     x = n1.final,
#     y = n2.final,
#     color = as.factor(out_specific_ICC),
#     shape = as.factor(out_specific_ICC)
#   )
# ) +
#   geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
#   scale_fill_brewer("Set2") + labs(color = "Outcome-specific", shape = "Outcome-specific") +
#   xlab("Cluster size") + ylab("Number of clusters") +
#   theme(legend.position = "bottom") + ylim(0, 200)
#
# plot_effsiz_homoge <- base + facet_grid(
#   rows = vars(eff_size1),
#   cols = vars(eff_size2),
#   labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
# )
#
# base + facet_grid(
#   rows = vars(eff_size1),
#   cols = vars(eff_size2),
#   labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
# )
# plot_effsiz_homoge
#
# results_homoge_plot2 <- results_homoge_plot %>%
#   mutate(eff_pair = factor(
#     paste0(
#       "Treatment effect 1: ",
#       eff_size1,
#       "\nTreatment effect 2: ",
#       eff_size2
#     )
#   ))
#
# base2 <- ggplot(
#   results_homoge_plot2,
#   aes(
#     x = n1.final,
#     y = n2.final,
#     colour = as.factor(out_specific_ICC),
#     shape  = as.factor(out_specific_ICC)
#   )
# ) +
#   geom_point() +
#   geom_line() + scale_x_continuous(breaks = c(5, 15, 30)) +
#   scale_color_brewer(palette = "Set2") +
#   labs(colour = "Outcome-specific ICC", shape = "Outcome-specific ICC") +
#   xlab("Cluster size") + ylab("Number of clusters") +
#   theme(legend.position = "bottom", text =  element_text(size = 12)) +
#   ylim(0, 500)
#
# # plot_effsiz <- base2 +
# #     facet_grid( ~eff_pair)
#
# plot_effsiz <- base2 +
#   facet_grid(delta ~ eff_pair, labeller = labeller(delta = delta_label))

eff_levels <- levels(results_homog_plot2$eff_pair)

plots <- lapply(eff_levels, function(ep) {
  base2 +
    subset(results_homog_plot2, eff_pair == ep) +
    facet_wrap( ~ eff_pair, labeller = label_parsed) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "none",
      axis.title = element_text(size = 10)
    ) +
    ylab("Number of\nclusters") +   # two-line y-axis
    xlab("Cluster size")
})

# Combine and add A, B, C... tags outside panels
plot_effsiz <- wrap_plots(plots, ncol = 3) +
  plot_annotation(tag_levels = "A") +
  plot_layout(guides = "collect") &  # single shared legend
  theme(plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom")


# Save plot with proportions for slide
ggsave(
  plot = plot_effsiz,
  filename = "plot_effsiz_delta_homoge.eps",
  width = 180,
  height = 115,
  units = "mm",
  device = cairo_ps,
  dpi = 300
)

ggsave(
  plot = plot_effsiz,
  filename = "figure12.pdf",
  width = 180,
  height = 115,
  units = "mm",
  device = "pdf",
  dpi = 300
)

# Figure 13====================================================
# Thresholds
# results_homoge_plot <- results_homoge[(results_homoge$intersubj_between_outICC ==
#                                            0.025) &
#                                           (results_homoge$intrasubj_between_outICC ==
#                                                0.5) & (results_homoge$out_specific_ICC == 0.05)
#                                       &
#                                           (results_homoge$delta == 0.3), ]
results_homoge_plot <- results_homoge[(results_homoge$intersubj_between_outICC ==
                                         0.025) &
                                        (results_homoge$intrasubj_between_outICC ==
                                           0.5) &
                                        (results_homoge$out_specific_ICC == 0.05), ]
# base <- ggplot(
#   results_homoge_plot,
#   aes(
#     x = n1.final,
#     y = n2.final,
#     color = as.factor(pmp_thresh),
#     shape = as.factor(pmp_thresh)
#   )
# ) +
#   geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
#   scale_fill_brewer("Set2") + labs(color = "PMP threshold", shape = "PMP threshold") +
#   xlab("Cluster size") + ylab("Number of clusters") +
#   theme(legend.position = "bottom") + ylim(0, (200 + 5))
#
# plot_thres_homoge <- base + facet_grid(
#   rows = vars(eff_size2),
#   cols = vars(eff_size1),
#   labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
# )

results_homoge_plot2 <- results_homoge_plot %>%
  mutate(eff_pair = factor(
    paste0(
      "Treatment effect 1: ",
      eff_size1,
      "\nTreatment effect 2: ",
      eff_size2
    )
  ))

base2 <- ggplot(
  results_homoge_plot2,
  aes(
    x = n1.final,
    y = n2.final,
    colour = as.factor(pmp_thresh),
    shape  = as.factor(pmp_thresh)
  )
) +
  geom_point() +
  geom_line() + scale_x_continuous(breaks = c(5, 15, 30)) +
  scale_color_brewer(palette = "Set2") +
  labs(colour = "PMP threshold", shape = "PMP threshold") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom", text =  element_text(size = 12)) +
  ylim(0, 500)

plot_thres_homoge <- base2 +
  facet_grid(delta ~ eff_pair, labeller = labeller(delta = delta_label))

plot_thres_homoge

# Save plot with proportions for slide
ggsave(
  plot = plot_thres_homoge,
  filename = "plot_thres_delta_homoge.eps",
  width = 180,
  height = 115,
  units = "mm",
  device = cairo_ps,
  dpi = 300
)

# Interactive plots ---------------------------------------------------------------
library(ggplot2)
#ICCs
results_iu <- results_FindN2_IU
rho_labs_intra <- c("Intrasubject between-out: 0.2",
                    "Intrasubject between-out: 0.5")
names(rho_labs_intra) <- c("0.2", "0.5")
rho_labs_inter <- c("Intersubject between-out: 0.005",
                    "Intersubject between-out: 0.025")
names(rho_labs_inter) <- c("0.005", "0.025")
results_iu_plot <- results_iu[(results_iu$eff_size1 == 0.3) &
                                (results_iu$eff_size2 == 0.5) &
                                (results_iu$pmp_thresh == 0.9) , ]
base <- ggplot(results_iu_plot,
               aes(
                 x = n1.final,
                 y = n2.final,
                 color = as.factor(out_specific_ICC),
                 shape = as.factor(out_specific_ICC)
               )) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "Outcome-specific", shape = "Outcome-specific") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, (90 + 5))

plot_iccs <- base + facet_grid(
  rows = vars(intersubj_between_outICC),
  cols = vars(intrasubj_between_outICC),
  labeller = labeller(
    intersubj_between_outICC = rho_labs_inter,
    intrasubj_between_outICC = rho_labs_intra
  )
)
plot_iccs
# Save plot with proportions for slide
ggsave(
  plot = plot_iccs,
  filename = "plot_iccs.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# Effect sizes
eff_size1_lab <- c("d 1: 0.3", "d 1: 0.5", "d 1:0.7")
names(eff_size1_lab) <- c("0.3", "0.5", "0.7")
eff_size2_lab <- c("d 2: 0.5", "d 2: 0.7", "d 2: 0.9")
names(eff_size2_lab) <- c("0.5", "0.7", "0.9")
results_iu_plot <- results_iu[(results_iu$intersubj_between_outICC == 0.025) &
                                (results_iu$intrasubj_between_outICC ==
                                   0.5) &
                                (results_iu$pmp_thresh == 0.95) , ]
base <- ggplot(results_iu_plot,
               aes(
                 x = n1.final,
                 y = n2.final,
                 color = as.factor(out_specific_ICC),
                 shape = as.factor(out_specific_ICC)
               )) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "Outcome-specific", shape = "Outcome-specific") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, (90 + 5))

plot_effsiz <- base + facet_grid(
  rows = vars(eff_size1),
  cols = vars(eff_size2),
  labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
)

# Save plot with proportions for slide
ggsave(
  plot = plot_effsiz,
  filename = "plot_effsiz.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# Thresholds
results_iu_plot <- results_iu[(results_iu$intersubj_between_outICC == 0.025) &
                                (results_iu$intrasubj_between_outICC ==
                                   0.5) &
                                (results_iu$out_specific_ICC == 0.05) , ]
results_iu_plot <- results_iu_plot[results_iu_plot$eff_size2 == 0.9, ]
base <- ggplot(results_iu_plot,
               aes(
                 x = n1.final,
                 y = n2.final,
                 color = as.factor(pmp_thresh),
                 shape = as.factor(pmp_thresh)
               )) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "PMP threshold", shape = "PMP threshold") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, (90 + 5))

plot_thres <- base + facet_grid(
  cols = vars(eff_size1),
  labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
)
# Save plot with proportions for slide
ggsave(
  plot = plot_thres,
  filename = "plot_thres.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# OMNIBUS #
#ICCs
results_FindN2_omni <- readRDS("omnibus/results_FindN2_omni.RDS")
results_omni <- results_FindN2_omni
rho_labs_intra <- c("Intrasubject between-out: 0.2",
                    "Intrasubject between-out: 0.5")
names(rho_labs_intra) <- c("0.2", "0.5")
rho_labs_inter <- c("Intersubject between-out: 0.005",
                    "Intersubject between-out: 0.025")
names(rho_labs_inter) <- c("0.005", "0.025")
results_omni_plot <- results_omni[(results_omni$eff_size1 == 0.3) &
                                    (results_omni$eff_size2 == 0.7) &
                                    (results_omni$pmp_thresh == 0.95) , ]
base <- ggplot(results_omni_plot,
               aes(
                 x = n1.final,
                 y = n2.final,
                 color = as.factor(out_specific_ICC),
                 shape = as.factor(out_specific_ICC)
               )) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "Outcome-specific", shape = "Outcome-specific") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, 305)

plot_iccs_omni <- base + facet_grid(
  rows = vars(intersubj_between_outICC),
  cols = vars(intrasubj_between_outICC),
  labeller = labeller(
    intersubj_between_outICC = rho_labs_inter,
    intrasubj_between_outICC = rho_labs_intra
  )
)
# Save plot with proportions for slide
ggsave(
  plot = plot_iccs_omni,
  filename = "plot_iccs_omni.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# Effect sizes
eff_size1_lab <- c("d 1: 0.2", "d 1: 0.3", "d 1: 0.5", "d 1: 0.7")
names(eff_size1_lab) <- c("0.2", "0.3", "0.5", "0.7")
eff_size2_lab <- c("d 2: 0.3", "d 2: 0.5", "d 2: 0.7", "d 2: 0.9")
names(eff_size2_lab) <- c("0.3", "0.5", "0.7", "0.9")
results_omni_plot <- results_omni[(results_omni$intersubj_between_outICC ==
                                     0.025) &
                                    (results_omni$intrasubj_between_outICC ==
                                       0.5) &
                                    (results_omni$pmp_thresh == 0.95) , ]
base <- ggplot(results_omni_plot,
               aes(
                 x = n1.final,
                 y = n2.final,
                 color = as.factor(out_specific_ICC),
                 shape = as.factor(out_specific_ICC)
               )) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "Outcome-specific", shape = "Outcome-specific") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, (250 + 5))

plot_effsiz_omni <- base + facet_grid(
  rows = vars(eff_size1),
  cols = vars(eff_size2),
  labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
)
# Save plot with proportions for slide
ggsave(
  plot = plot_effsiz_omni,
  filename = "plot_effsiz_omni.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# Thresholds
results_omni_plot <- results_omni[(results_omni$intersubj_between_outICC ==
                                     0.025) &
                                    (results_omni$intrasubj_between_outICC ==
                                       0.5) &
                                    (results_omni$out_specific_ICC == 0.05) , ]
results_omni_plot <- results_omni_plot[results_omni_plot$eff_size2 == 0.9, ]
base <- ggplot(results_omni_plot,
               aes(
                 x = n1.final,
                 y = n2.final,
                 color = as.factor(pmp_thresh),
                 shape = as.factor(pmp_thresh)
               )) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "PMP threshold", shape = "PMP threshold") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, (200 + 5))

plot_thres_omni <- base + facet_grid(
  rows = vars(eff_size2),
  cols = vars(eff_size1),
  labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
)
# Save plot with proportions for slide
ggsave(
  plot = plot_thres_omni,
  filename = "plot_thres_omni.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

#HOMOGENEITY
collect_results(
  design_matrix = design_matrix_n2,
  results_folder = "homogeneity",
  finding = "N2",
  name_results = "FindN2_homoge_",
  test = "homogeneity",
  file_name = "results_FindN2_homoge"
)
collect_times(
  design_matrix = design_matrix_n2,
  results_folder = "homogeneity",
  finding = "N2",
  name_results = "TimeN2_homoge_",
  test = "homogeneity",
  file_name = "times_findN2_homoge"
)

## Data
results_FindN2_homoge <- readRDS("~/GitHub/SSD-Multivariate-CRT/scripts/homogeneity/results_FindN2_homoge.RDS")
results_homoge <- results_FindN2_homoges
## ICCs
rho_labs_intra <- c("Intrasubject between-out: 0.2",
                    "Intrasubject between-out: 0.5")
names(rho_labs_intra) <- c("0.2", "0.5")
rho_labs_inter <- c("Intersubject between-out: 0.005",
                    "Intersubject between-out: 0.025")
names(rho_labs_inter) <- c("0.005", "0.025")
results_homoge_plot <- results_homoge[(results_homoge$eff_size1 == 0.3) &
                                        (results_homoge$pmp_thresh == 0.95) &
                                        (results_homoge$delta == 0.2), ]
base <- ggplot(
  results_homoge_plot,
  aes(
    x = n1.final,
    y = n2.final,
    color = as.factor(out_specific_ICC),
    shape = as.factor(out_specific_ICC)
  )
) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "Outcome-specific", shape = "Outcome-specific") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, (300))

plot_iccs_homoge <- base + facet_grid(
  rows = vars(intersubj_between_outICC),
  cols = vars(intrasubj_between_outICC),
  labeller = labeller(
    intersubj_between_outICC = rho_labs_inter,
    intrasubj_between_outICC = rho_labs_intra
  )
)
# Save plot with proportions for slide
ggsave(
  plot = plot_iccs_homoge,
  filename = "plot_iccs_homoge.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# Effect sizes
eff_size1_lab <- c("d 1: 0.3", "d 1: 0.6", "d 1: 0.9")
names(eff_size1_lab) <- c("0.3", "0.6", "0.9")
eff_size2_lab <- c("d 2: 0.2", "d 2: 0.5", "d 2: 0.8")
names(eff_size2_lab) <- c("0.2", "0.5", "0.8")
results_homoge_plot <- results_homoge[(results_homoge$intersubj_between_outICC == 0.025) &
                                        (results_homoge$intrasubj_between_outICC == 0.5) &
                                        (results_homoge$pmp_thresh == 0.95) &
                                        (results_homoge$delta == 0.3), ]
base <- ggplot(
  results_homoge_plot,
  aes(
    x = n1.final,
    y = n2.final,
    color = as.factor(out_specific_ICC),
    shape = as.factor(out_specific_ICC)
  )
) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "Outcome-specific", shape = "Outcome-specific") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, 200)

plot_effsiz_homoge <- base + facet_grid(
  rows = vars(eff_size1),
  cols = vars(eff_size2),
  labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
)
# Save plot with proportions for slide
ggsave(
  plot = plot_effsiz_homoge,
  filename = "plot_effsiz_homoge.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# Thresholds
results_homoge_plot <- results_homoge[(results_homoge$intersubj_between_outICC ==
                                         0.025) &
                                        (results_homoge$intrasubj_between_outICC ==
                                           0.5) &
                                        (results_homoge$out_specific_ICC == 0.05)
                                      &
                                        (results_homoge$delta == 0.3), ]
results_homoge_plot <- results_homoge_plot[results_homoge_plot$eff_size2 == 0.9, ]
base <- ggplot(
  results_homoge_plot,
  aes(
    x = n1.final,
    y = n2.final,
    color = as.factor(pmp_thresh),
    shape = as.factor(pmp_thresh)
  )
) +
  geom_point() + geom_line() + scale_color_brewer(palette = "Set2") +
  scale_fill_brewer("Set2") + labs(color = "PMP threshold", shape = "PMP threshold") +
  xlab("Cluster size") + ylab("Number of clusters") +
  theme(legend.position = "bottom") + ylim(0, (200 + 5))

plot_thres_homoge <- base + facet_grid(
  rows = vars(eff_size2),
  cols = vars(eff_size1),
  labeller = labeller(eff_size1 = eff_size1_lab, eff_size2 = eff_size2_lab)
)
# Save plot with proportions for slide
ggsave(
  plot = plot_thres_homoge,
  filename = "plot_thres_homoge.png",
  width = 13.33,
  height = 7.5,
  dpi = 300
)

# Check simulation--------------------
missing_rows <- function(folder_path,
                         name_pattern = NULL,
                         check_numbers) {
  files_names <- list.files(folder_path)
  
  # Filter by name pattern
  if (!is.null(name_pattern)) {
    filtered_names <- files_names[grep(name_pattern, files_names)]
  }
  # Extract the number of row
  row_numbers <- sapply(filtered_names, function(names) {
    parts <- unlist(strsplit(names, "_"))
    number <- parts[length(parts)]
    
    # Remove extension
    number_only <- sub("\\.[^.]+$", "", number)
    return(number_only)
  })
  browser()
  difference <- setdiff(check_numbers, row_numbers)
  print(difference)
}

# Collect data for plots ============
ndatasets <- 500
design_matrixN2 <- read_parquet("design_matrix_omni")
data_plot_omni <- collect_results_pl(
  design_matrix = design_matrixN2,
  results_folder = "omnibus2",
  finding = "N2",
  name_results = "FindN2_omni_",
  test = "omnibus",
  file_name = "data_omni_pl",
  save = TRUE,
  ndatasets = ndatasets
)
design_matrixN2 <- read_parquet("design_matrix_iu")
data_plot_iu <- collect_results_pl(
  design_matrix = design_matrixN2,
  results_folder = "IU2",
  finding = "N2",
  name_results = "FindN2_IU_",
  test = "intersection-union",
  file_name = "data_iu_pl",
  save = TRUE,
  ndatasets = ndatasets
)
design_matrixN2 <- read_parquet("design_matrix_homog")
data_plot_homog <- collect_results_pl(
  design_matrix = design_matrixN2,
  results_folder = "homogeneity2",
  finding = "N2",
  name_results = "FindN2_homog_",
  test = "homogeneity",
  file_name = "data_homog_pl",
  save = TRUE,
  ndatasets = ndatasets
)
