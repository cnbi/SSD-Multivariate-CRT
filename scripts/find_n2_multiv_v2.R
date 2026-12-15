############################ FIND SAMPLE SIZE ############################

#'effect_sizes: Vector with effect sizes (slopes).
#'n1: Common cluster sizes.
#'n2: Common number of clusters.
#'ndatasets: Number of data sets generated.
#'out_specific_ICCs: Vector with outcome/endpoint-specific intraclass correlation coefficient.
#'intersubj_between_outICC: Intersubject between-endpoint/outcome intraclass correlation coefficient.
#'intrasubj_between_outICC: Intrasubject between-endpoint/outcomes intraclass correlation coefficient.
#'Bayes_pack


SSD_mult_CRT <- function(test,
                         effect_sizes,
                         n1 = 15,
                         n2 = 30,
                         ndatasets = 1000,
                         out_specific_ICCs,
                         intersubj_between_outICC,
                         intrasubj_between_outICC,
                         bf_thresh = 5,
                         eta = 0.8,
                         fixed = "n1",
                         difference = 0.2,
                         max,
                         master.seed,
                         Bayes_pack,
                         min,
                         nlme_package = FALSE,
                         density = FALSE,
                         two_hyp = FALSE) {
    # Libraries
    required_packages <- c("MASS",
                           "dplyr",
                           "numDeriv",
                           "stringr",
                           "stargazer",
                           "lavaan",
                           "nlme",
                           "tidyr")
    if (Bayes_pack == "bain") {
        required_packages <-  c(required_packages, "bain")
    } else if (Bayes_pack == "BFpack") {
        required_packages <-  c(required_packages, "BFpack")
    }
    miss <- required_packages[!vapply(
        required_packages,
        requireNamespace,
        FUN.VALUE = logical(1),
        quietly = TRUE
    )]
    if (length(miss))
        stop("Please install missing packages: ",
             paste(miss, collapse = ", "))
    
    
    # Functions
    required_functions <- c(
        "multiv_data_generation.R",
        "aafbf.R",
        "helpers_functions.R",
        "print_results.R"
    )
    sapply(required_functions, source)
    
    # Warnings
    check_inputs(
        test,
        effect_sizes,
        n1,
        n2,
        ndatasets,
        out_specific_ICCs,
        intersubj_between_outICC,
        intrasubj_between_outICC,
        bf_thresh,
        eta,
        fixed,
        difference,
        max,
        master.seed,
        Bayes_pack
    )
    if (two_hyp && test == "homogeneity") {
        stop("two_hyp = TRUE applies to 'intersection-union' and 'omnibus' only")
    }
    if (two_hyp && Bayes_pack != "bain") {
        stop("two_hyp = TRUE is only implemented for Bayes_pack = 'bain'")
    }
    
    
    #TODO: Add warnings for ICCs adn PMP
    
    # Hypotheses
    if (test == "intersection-union") {
        H1 <- "Outcome1>0 & Outcome2>0"
        H2 <- "Outcome1>0 & Outcome2<0"
        H3 <- "Outcome1<0 & Outcome2>0"
        H4 <- "Outcome1<0 & Outcome2<0"
        H4b <- "Outcome1=0 & Outcome2=0"
        effect_sizesH2 <- effect_sizes * c(1, -1)
        effect_sizesH3 <- effect_sizes * c(-1, 1)
        effect_sizesH4 <- effect_sizes * c(-1, -1)
    } else if (test == "omnibus") {
        H1 <- "Outcome1>0 & Outcome2>0"
        H2 <- "Outcome1>0 & Outcome2<0"
        H3 <- "Outcome1<0 & Outcome2>0"
        H4 <- "Outcome1<0 & Outcome2<0"
        H4b <- "Outcome1=0 & Outcome2=0"
        effect_sizesH2 <- effect_sizes * c(1, -1)
        effect_sizesH3 <- effect_sizes * c(-1, 1)
        effect_sizesH4 <- effect_sizes * c(-1, -1)
    } else if (test == "homogeneity") {
        n_outcomes <- length(effect_sizes)
        marginal_variance <- 30
        scaled_difference <- difference * sqrt(marginal_variance)
        H1 <- hypothesis_maker(c("Outcome1", "Outcome2"), scaled_difference, "<")
        H2 <- hypothesis_maker(c("Outcome1", "Outcome2"), scaled_difference, ">")
        effect_sizesH2 <- c(effect_sizes[1] + (2 * difference), effect_sizes[2])
        H1_print <- hypothesis_maker(c("Outcome1", "Outcome2"), difference, "<")
        H2_print <- hypothesis_maker(c("Outcome1", "Outcome2"), difference, ">")
        if (density == TRUE) {
            H1 <- "Outcome1-Outcome2=0"
        }
    }
    
    #Starting values
    # Binary search start
    if (fixed == "n1") {
        if (missing(min)) {
            min_sample <- 6                     # Minimum number of clusters
        } else {
            min_sample <- min
        }
        low <- min_sample                   #lower bound
    } else if (fixed == "n2") {
        if (missing(min)) {
            min_sample <- 5                     # Minimum cluster size
        } else {
            min_sample <- min
        }
        low <- min_sample                   #lower bound
    }
    high <- max                    #higher bound
    
    # Staring values
    n_outcomes <- length(effect_sizes)
    b <- 1
    previous_high <- 0
    previous_eta <- 0
    current_eta <- 0
    ultimate_sample_sizes <- FALSE
    condition_met <- FALSE
    
    if (test == "intersection-union") {
        results_H1 <- matrix(NA, ndatasets, 5)
        results_H2 <- matrix(NA, ndatasets, 4)
        results_H3 <- matrix(NA, ndatasets, 4)
        results_H4 <- matrix(NA, ndatasets, 4)
    } else if (test == "homogeneity") {
        results_H1 <- matrix(NA, ndatasets, 5)
        results_H2 <- matrix(NA, ndatasets, 5)
    } else if (test == "omnibus") {
        results_H1 <- matrix(NA, ndatasets, 3)
        results_H2 <- matrix(NA, ndatasets, 3)
        results_H3 <- matrix(NA, ndatasets, 3)
        results_H4 <- matrix(NA, ndatasets, 5)
    }
    
    seed <- ifelse(missing(master.seed), 225, master.seed)
    
    
    
    scenario_info <- list(
        "intersection-union" = list(
            H1 = list(
                ind = c(1, 5, 6, 10, 13),
                cols = c("BF.1u", "BF.12", "BF.13", "BF.1c", "PMP.1")
            ),
            H2 = list(
                ind = c(2, 7, 14, 1),
                cols = c("BF.2u", "BF.21", "PMP.2", "BF.1u")
            ),
            H3 = list(
                ind = c(3, 8, 15, 1),
                cols = c("BF.3u", "BF.31", "PMP.3", "BF.1u")
            ),
            H4 = list(
                ind = c(4, 9, 16, 1),
                cols = c("BF.4u", "BF.41", "PMP.c", "BF.1u")
            )
        ),
        "homogeneity" = list(
            H1 = list(
                ind = c(1, 3, 2, 4, 5),
                cols = c("BF.1u", "BF.1c", "BF.cu", "BF.c1", "PMP.1")
            ),
            H2 = list(
                ind = c(1, 3, 2, 4, 5),
                cols = c("BF.2u", "BF.2c", "BF.cu", "BF.c2", "PMP.2")
            )
        ),
        "omnibus" = list(
            H1 = list(
                ind = c(1, 5, 11),
                cols = c("BF.1u", "BF.1c", "PMP.1")
            ),
            H2 = list(
                ind = c(2, 6, 12),
                cols = c("BF.2u", "BF.2c", "PMP.2")
            ),
            H3 = list(
                ind = c(3, 7, 13),
                cols = c("BF.3u", "BF.3c", "PMP.3")
            ),
            H4 = list(
                ind = c(4, 8, 9, 10, 14),
                cols = c(
                    "BF.4u",
                    "BF.41",
                    "BF.42",
                    "BF.43",
                    "PMP.c"
                )
            )
        )
    )
    two_hyp_cols <- c("BF.1u", "BF.1c", "BF.c1", "PMP.1", "PMP.c")
    two_hyp_spec <- list(ind = two_hyp_cols, cols = two_hyp_cols)
    scenario_info2 <- list(
        "intersection-union" = list(H1 = two_hyp_spec, H2 = two_hyp_spec,
                                    H3 = two_hyp_spec, H4 = two_hyp_spec),
        "omnibus"            = list(H1 = two_hyp_spec, H2 = two_hyp_spec,
                                    H3 = two_hyp_spec, H4 = two_hyp_spec)
    )
    
    # When testing only two hypotheses
    if (two_hyp == TRUE) {
        specifications <- scenario_info2[[test]]
        # Tested hypothesis: H1 for the IUT, H4 for the omnibus test
        tested <- ifelse(test == "intersection-union", "H1", "H4")
        hypotheses <- ifelse(test == "intersection-union", H1, H4)
        # BF used in the power criterion: tested vs. complement when the tested
        # hypothesis is true (BF.1c), complement vs. tested otherwise (BF.c1)
        bf_cols <- setNames(rep("BF.c1", 4), c("H1", "H2", "H3", "H4"))
        bf_cols[tested] <- "BF.1c"
    } else {
        
        specifications <- scenario_info[[as.character(test)]]
        if (test != "homogeneity") {
            hypotheses <- paste0(H1, ";", H2, ";", H3)
        }
    }


    # if (test != "homogeneity") {
    #     hypotheses <- paste0(H1, ";", H2, ";", H3)
    # }
    
    while (!ultimate_sample_sizes) {
        # IU--------------------
        if (test == "intersection-union") {
            # If H1 is true -------------------------------------------------
            ## Data generation-----------------
            results_H1 <- data_and_bf(effects = effect_sizes, scenario_info =  specifications$H1,
                                      hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                      n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                      intersubj_between_outICC = intersubj_between_outICC,
                                      intrasubj_between_outICC = intrasubj_between_outICC,
                                      n_outcomes = n_outcomes, master.seed = master.seed,
                                      nlme_package = nlme_package, 
                                      Bayes_pack = Bayes_pack, test = test,
                                      two_hyp = two_hyp,  homogeneity = FALSE)
            
            ## Proportion-----------------------
            prop_BF1c_H1 <- length(which(results_H1[, "BF.1c"] > bf_thresh)) / ndatasets
            prop_BF12_H1 <- ifelse(two_hyp, NA_real_,
                                   length(which(results_H1[, "BF.12"] > bf_thresh)) / ndatasets)
            prop_BF13_H1 <- ifelse(two_hyp, NA_real_,
                                   length(which(results_H1[, "BF.13"] > bf_thresh)) / ndatasets)
            
            
            message("Empirical eta BF1c_H1: ", prop_BF1c_H1)
            if (two_hyp == FALSE) {
                message("Empirical eta BF12_H1: ", prop_BF12_H1)
                message("Empirical eta BF13_H1: ", prop_BF13_H1)
            }
            message("n2: ", n2)
            message("n1: ", n1)
            
            prop_BF1 <- min(prop_BF1c_H1, prop_BF12_H1, prop_BF13_H1, na.rm = TRUE)
            
            ## Evaluation of power criteria-----
            condition_met_H1 <- ifelse(prop_BF1 > eta, TRUE, FALSE)
            
            
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(
                condition_met = condition_met_H1,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF1,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            list2env(updated_sample, environment())
            if (!condition_met_H1) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H2 is true-----------
            ## Data generation ----------
            results_H2 <- data_and_bf(effects = effect_sizesH2, scenario_info = specifications$H2,
                                   hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = FALSE)
            
            
            ## Proportion------------------------
            prop_BF21_H2 <- length(which(results_H2[, ifelse(two_hyp, "BF.c1", "BF.21")] > bf_thresh)) / ndatasets
            message("empirical eta H2: ", prop_BF21_H2)
            
            ## Evaluation of power criterion-----
            condition_met_H2 <- ifelse(prop_BF21_H2 > eta, TRUE, FALSE)
            
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(
                condition_met = condition_met_H2,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF21_H2,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            list2env(updated_sample, environment())
            if (!condition_met_H2) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H3 is true-----------
            ## Data generation------------------
            results_H3 <- data_and_bf(effects = effect_sizesH3, scenario_info = specifications$H3,
                                   hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = FALSE)
            
            ## Proportion-------------------------
            prop_BF31_H3 <- length(which(results_H3[, ifelse(two_hyp, "BF.c1", "BF.31")] > bf_thresh)) / ndatasets
            message("empirical eta H3: ", prop_BF31_H3)
            
            ## Evaluation of power criterion------
            condition_met_H3 <- ifelse(prop_BF31_H3 > eta, TRUE, FALSE)
            
            ## Increase sample size if condition is not met
            updated_sample <- binary_search(
                condition_met = condition_met_H3,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF31_H3,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            list2env(updated_sample, environment())
            if (!condition_met_H3) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H4 is true------------------------------
            ## Data generation---------------------------
            results_H4 <- data_and_bf(effects = effect_sizesH4, scenario_info = specifications$H4, 
                                   hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = FALSE)
            
            ## Proportion--------------------------------
            prop_BF41_H4 <- length(which(results_H4[, ifelse(two_hyp, "BF.c1", "BF.41")] > bf_thresh)) / ndatasets
            
            ## Evaluation of power criterion ------------
            condition_met_H4 <- ifelse(prop_BF41_H4 > eta, TRUE, FALSE)
            message("Empirical eta H4: ", prop_BF41_H4)
            prop_all <- min(prop_BF41_H4, prop_BF31_H3, prop_BF21_H2, prop_BF1c_H1, prop_BF12_H1, prop_BF13_H1, na.rm = TRUE)
            
            ## Update sample size
            updated_sample <- final_binary_search(
                condition_met = condition_met_H4,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_all,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            
            print("For the next iteration")
            message(
                " High: ",
                updated_sample$high,
                "   Number of clusters: ",
                updated_sample$n2,
                "   Low: ",
                updated_sample$low,
                "   Previous high: ",
                updated_sample$previous_high,
                "   Previous eta: ",
                updated_sample$previous_eta
            )
            list2env(updated_sample, environment())
            if (!condition_met_H4) {
                if (!n2 == max) {
                    next
                }
            }
            
        } else if (test == "homogeneity") {
            # Homogeneity ----------------------------
            # If H1 is true----
            ## Data generation------------
            # H2 is used as the testing hypothesis for bain, but the power criterion uses Hc
            # The reason for this is to include the equality in H1. 
            #Specifications of H1 but evaluation of H2. Because the true hypothesis is H1, we use BFc1
            data_H1 <- data_and_bf(effects = effect_sizes, scenario_info = specifications$H1, 
                                   hypotheses = H1, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp, homogeneity = TRUE)
            
            ## Proportion-----------------------
            prop_BF12 <- length(which(data_H1[, "BF.1c"] > bf_thresh)) / ndatasets
            
            ## Evaluation of power criteria-----
            condition_met_H1 <- ifelse(prop_BF12 > eta, TRUE, FALSE)
            message("Empirical eta H1: ", prop_BF12)
            
            ## Increase sample size if condition is not met
            updated_sample <- binary_search(
                condition_met = condition_met_H1,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF12,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            
            list2env(updated_sample, environment())
            if (!condition_met_H1) {
                if (fixed == "n1") {
                    if (!n2 == max) {
                        next
                    }
                } else if (fixed == "n2") {
                    if (!n1 == max) {
                        next
                    }
                }
            }
            
            # If H2 is true----
            # Specifications of H1 but evaluation of H2.
            # Because the true hypothesis is H2, we use BF1c
            data_H2 <- data_and_bf(effects = effect_sizesH2, scenario_info = specifications$H1, 
                                   hypotheses = H1, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = TRUE)
            
            ## Proportion------------------------
            prop_BF21 <- length(which(data_H2[, "BF.c1"] > bf_thresh)) / ndatasets
            
            ## Evaluation of power criterion-----
            condition_met_H2 <- ifelse(prop_BF21 > eta, TRUE, FALSE)
            message("Empirical eta H2: ", prop_BF21)
            
            ## sample size is updated if condition is not met
            updated_sample <- final_binary_search(
                condition_met = condition_met_H2,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF21,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            print("For the next iteration")
            message(
                " High: ",
                updated_sample$high,
                "   Number of clusters: ",
                updated_sample$n2,
                "   Low: ",
                updated_sample$low,
                "   Previous high: ",
                updated_sample$previous_high,
                "   Previous eta: ",
                updated_sample$previous_eta
            )
            list2env(updated_sample, environment())
            if (!condition_met_H2) {
                if (!n2 == max) {
                    next
                }
            }
        } else if (test == "omnibus") {
            # Omnibus-----------------------------------------
            # If H1 is true -------------------------------------------------
            data_H1 <- data_and_bf(effects = effect_sizes, scenario_info =  specifications$H1,
                                   hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = FALSE)
            
          
            ## Proportion-----------------------
            prop_BF1c_H1 <- length(which(data_H1[, ifelse(two_hyp, "BF.c1", "BF.1c")] > bf_thresh)) / ndatasets
            # browser()
            ## Evaluation of power criteria-----
            condition_met_H1 <- ifelse(prop_BF1c_H1 > eta, TRUE, FALSE)
            message("Empirical eta H1: ", prop_BF1c_H1)
            
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(
                condition_met = condition_met_H1,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF1c_H1,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            list2env(updated_sample, environment())
            if (!condition_met_H1) {
                if (!n2 == max) {
                    next
                }
                
            }
            
            # If H2 is true-----------
            ## Data generation ----------
            data_H2 <- data_and_bf(effects = effect_sizesH2, scenario_info = specifications$H2,
                                   hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = FALSE)
            
            ## Proportion------------------------
            prop_BF2c_H2 <- length(which(data_H2[, ifelse(two_hyp, "BF.c1", "BF.2c")] > bf_thresh)) / ndatasets
            
            ## Evaluation of power criterion-----
            condition_met_H2 <- ifelse(prop_BF2c_H2 > eta, TRUE, FALSE)
            message("Empirical eta H2: ", prop_BF2c_H2)
            
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(
                condition_met = condition_met_H2,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF2c_H2,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            list2env(updated_sample, environment())
            if (!condition_met_H2) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H3 is true-----------
            ## Data generation------------------
            data_H3 <- data_and_bf(effects = effect_sizesH3, scenario_info = specifications$H3,
                                   hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = FALSE)
            
            ## Proportion-------------------------
            prop_BF3c_H3 <- length(which(data_H3[, ifelse(two_hyp, "BF.c1", "BF.3c")] > bf_thresh)) / ndatasets
            
            ## Evaluation of power criterion------
            condition_met_H3 <- ifelse(prop_BF3c_H3 > eta, TRUE, FALSE)
            message("Empirical eta H3: ", prop_BF3c_H3)
            
            ## Increase sample size if condition is not met
            updated_sample <- binary_search(
                condition_met = condition_met_H3,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_BF3c_H3,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            list2env(updated_sample, environment())
            if (!condition_met_H3) {
                if (!n2 == max) {
                    next
                }
                
            }
            
            # If H4 is true------------------------------
            ## Data generation---------------------------
            data_H4 <- data_and_bf(effects = effect_sizesH4, scenario_info = specifications$H4, 
                                   hypotheses = hypotheses, ndatasets = ndatasets, n1 = n1,
                                   n2 = n2, out_specific_ICCs = out_specific_ICCs, 
                                   intersubj_between_outICC = intersubj_between_outICC,
                                   intrasubj_between_outICC = intrasubj_between_outICC,
                                   n_outcomes = n_outcomes, master.seed = master.seed,
                                   nlme_package = nlme_package, 
                                   Bayes_pack = Bayes_pack, test = test,
                                   two_hyp = two_hyp,  homogeneity = FALSE)
            
            ## Proportion--------------------------------
            if (two_hyp) {
                # H4 is the tested hypothesis: BF of H4 vs. its complement
                # (stored in prop_BFc1_H4 to keep the object's structure)
                prop_BFc1_H4 <- length(which(data_H4[, "BF.1c"] > bf_thresh)) / ndatasets
                prop_BFc2_H4 <- NA_real_
                prop_BFc3_H4 <- NA_real_
            } else {
                prop_BFc1_H4 <- length(which(data_H4[, "BF.c1"] > bf_thresh)) / ndatasets
                prop_BFc2_H4 <- length(which(data_H4[, "BF.c2"] > bf_thresh)) / ndatasets
                prop_BFc3_H4 <- length(which(data_H4[, "BF.c3"] > bf_thresh)) / ndatasets
            }

            ## Evaluation of power criterion ------------
            prop_H4 <- min(prop_BFc1_H4, prop_BFc2_H4, prop_BFc3_H4, na.rm = TRUE)
            condition_met_H4 <- ifelse(prop_H4 > eta, TRUE, FALSE)
            
            message("Lowest empirical eta: ", prop_H4)
            
            ## Update sample size
            updated_sample <- final_binary_search(
                condition_met = condition_met_H4,
                test = test,
                fixed = fixed,
                n1 = n1,
                n2 = n2,
                low = low,
                high = high,
                max = max,
                eta = eta,
                current_eta = prop_H4,
                previous_eta = previous_eta,
                previous_high = previous_high,
                min_sample = min_sample
            )
            print("For the next iteration")
            message(
                " High: ",
                updated_sample$high,
                "   Number of clusters: ",
                updated_sample$n2,
                "   Low: ",
                updated_sample$low,
                "   Previous high: ",
                updated_sample$previous_high,
                "   Previous eta: ",
                updated_sample$previous_eta
            )
            list2env(updated_sample, environment())
            if (!condition_met_H4) {
                next
            }
        }
        
    }
    if (two_hyp == TRUE) {
        if (test == "intersection-union") {
            prop_two <- c(H1 = prop_BF1c_H1, H2 = prop_BF21_H2,
                          H3 = prop_BF31_H3, H4 = prop_BF41_H4)
            data_two <- list(results_H1 = results_H1, results_H2 = results_H2,
                             results_H3 = results_H3, results_H4 = results_H4)
        } else {
            prop_two <- c(H1 = prop_BF1c_H1, H2 = prop_BF2c_H2,
                          H3 = prop_BF3c_H3, H4 = prop_BFc1_H4)
            data_two <- list(results_H1 = data_H1, results_H2 = data_H2,
                             results_H3 = data_H3, results_H4 = data_H4)
        }
        SSD_object <- list(
            "n1" = n1,
            "n2" = n2,
            "two_hyp" = TRUE,
            "tested" = tested,
            "tested_hypothesis" = hypotheses,
            "bf_used" = bf_cols,
            "Empirical.prob" = prop_two,
            "bf_thresh" = bf_thresh,
            "Desired.prob" = eta,
            "data" = data_two
        )
    } else if (test == "intersection-union") {
        SSD_object <- list(
            "n1" = n1,
            "n2" = n2,
            "Empirical.prob" = list(
                "Proportion.BF12" = prop_BF12_H1,
                "Proportion.BF13" = prop_BF13_H1,
                "Proportion.BF1c" = prop_BF1c_H1,
                "Proportion.BF21" = prop_BF21_H2,
                "Proportion.BF31" = prop_BF31_H3,
                "Proportion.BFc1" = prop_BF41_H4
            ),
            "bf_thresh" = bf_thresh,
            "Desired.prob" = eta,
            "data" = list(
                results_H1 = results_H1,
                results_H2 = results_H2,
                results_H3 = results_H3,
                results_H4 = results_H4
            )
        )
        
    } else if (test == "homogeneity") {
        
        SSD_object <- list(
            "n1" = n1,
            "n2" = n2,
            "Empirical.prob" = list(
                "Proportion.BF12" = prop_BF12,
                "Proportion.BF21" = prop_BF21
            ),
            "bf_thresh" = bf_thresh,
            "Desired.prob" = eta,
            "data" = list(results_H1 = data_H1, results_H2 = data_H2)
        )
    } else if (test ==  "omnibus") {
        SSD_object <- list(
            "n1" = n1,
            "n2" = n2,
            "Empirical.prob" = list(
                "Proportion.BF1c" = prop_BF1c_H1,
                "Proportion.BF2c" = prop_BF2c_H2,
                "Proportion.BF3c" = prop_BF3c_H3,
                "Proportion.BFc1" = prop_BFc1_H4,
                "Proportion.BFc2" = prop_BFc2_H4,
                "Proportion.BFc3" = prop_BFc3_H4
            ),
            "bf_thresh" = bf_thresh,
            "Desired.prob" = eta,
            "data" = list(
                results_H1 = data_H1,
                results_H2 = data_H2,
                results_H3 = data_H3,
                results_H4 = data_H4
            )
        )
    }
    
    # Final output ------
    if (two_hyp == TRUE) {
        print_results_two_hyp(SSD_object, test, list(H1, H2, H3, H4))
    } else if (test == "intersection-union") {
        print_results_multiv(SSD_object, test, list(H1, H2, H3, H4))
    } else if (test == "homogeneity") {
        print_results_multiv(SSD_object, test, list(H1_print, H2_print))
    } else if (test == "omnibus") {
        print_results_multiv(SSD_object, test, list(H1, H2, H3, H4))
    }
    invisible(SSD_object)
}