############################ FIND SAMPLE SIZE ############################

#'effect_sizes: Vector with effect sizes (slopes).
#'n1: Common cluster sizes.
#'n2: Common number of clusters.
#'ndatasets: Number of data sets generated.
#'out_specific_ICCs: Vector with outcome/endpoint-specific intraclass correlation coefficient.
#'intersubj_between_outICC: Intersubject between-endpoint/outcome intraclass correlation coefficient.
#'intrasubj_between_outICC: Intrasubject between-endpoint/outcomes intraclass correlation coefficient.
#'Bayes_pack


SSD_mult_CRT <- function(test, effect_sizes, n1 = 15, n2 = 30, ndatasets = 1000, out_specific_ICCs, 
                         intersubj_between_outICC, intrasubj_between_outICC,
                         pmp_thresh = 0.9, eta = 0.8, fixed = "n1", difference = 0.2, max,
                         master.seed, Bayes_pack, nlme_package = FALSE, density = FALSE) {
    # Libraries
    required_packages <- c("MASS", "dplyr", "numDeriv", "stringr", "stargazer", "lavaan", "nlme",
                           "tidyr")
    if (Bayes_pack == "bain") {
        required_packages <-  c(required_packages, "bain")
    } else if (Bayes_pack == "BFpack") {
        required_packages <-  c(required_packages, "BFpack")
    }
    miss <- required_packages[!vapply(required_packages, requireNamespace, FUN.VALUE = logical(1), quietly = TRUE)]
    if (length(miss)) stop("Please install missing packages: ", paste(miss, collapse = ", "))
    
    
    # Functions
    required_functions <- c("multiv_data_generation.R",
                            "aafbf.R", "helpers_functions.R", "print_results.R")
    sapply(required_functions, source)
    
    # Warnings
    check_inputs(test, effect_sizes, n1, n2, ndatasets, out_specific_ICCs, 
                 intersubj_between_outICC, intrasubj_between_outICC,
                 pmp_thresh, eta, fixed, difference, max,
                 master.seed, Bayes_pack)
    
    #TODO: Add warnings for ICCs adn PMP
    
    # Hypotheses
    if (test == "intersection-union") {
        H1 <- "Outcome1>0 & Outcome2>0"
        H2 <- "Outcome1>0 & Outcome2<0"
        H3 <- "Outcome1<0 & Outcome2>0"
        H4 <- "Outcome1<0 & Outcome2<0"
        effect_sizesH2 <- effect_sizes * c(1, -1)
        effect_sizesH3 <- effect_sizes * c(-1, 1)
        effect_sizesH4 <- effect_sizes * c(-1, -1)
    } else if (test == "omnibus") {
        H1 <- "Outcome1>0 & Outcome2>0"
        H2 <- "Outcome1>0 & Outcome2<0"
        H3 <- "Outcome1<0 & Outcome2>0"
        H4 <- "Outcome1<0 & Outcome2<0"
        effect_sizesH2 <- effect_sizes * c(1, -1)
        effect_sizesH3 <- effect_sizes * c(-1, 1)
        effect_sizesH4 <- effect_sizes * c(-1, -1)
    } else if (test == "homogeneity") {
        n_outcomes <- length(effect_sizes)
        marginal_variance <- 30
        scaled_difference <- difference * sqrt(marginal_variance)
        H1 <- hypothesis_maker(c("Outcome1", "Outcome2"), scaled_difference, "<")
        H2 <- hypothesis_maker(c("Outcome1", "Outcome2"), scaled_difference, ">")
        effect_sizesH2 <- c(effect_sizes[1] + (2*difference), effect_sizes[2])
        H1_print <- hypothesis_maker(c("Outcome1", "Outcome2"), difference, "<")
        H2_print <- hypothesis_maker(c("Outcome1", "Outcome2"), difference, ">")
        if (density == TRUE) {
            H1 <- "Outcome1-Outcome2=0"
        }
    }
    
    #Starting values
    # Binary search start
    if (fixed == "n1") {
        min_sample <- 6                     # Minimum number of clusters
        low <- min_sample                   #lower bound
    } else if (fixed == "n2") {
        min_sample <- 5                     # Minimum cluster size
        low <- min_sample                   #lower bound
    }
    high <- max                    #higher bound
    
    # Staring values
    n_outcomes <- length(effect_sizes)
    # b <- 1
    previous_high <- 0
    previous_eta <- 0
    current_eta <- 0
    ultimate_sample_sizes <- FALSE
    condition_met <- FALSE
    
    if (test == "intersection-union") {
        results_H1 <- matrix(NA, ndatasets, 5)
        results_H2 <- matrix(NA, ndatasets, 4)
        results_H3 <- matrix(NA, ndatasets, 4)
        results_H4 <- matrix(NA, ndatasets, 3)
    } else if (test == "homogeneity") {
        results_H1 <- matrix(NA, ndatasets, 5)
        results_H2 <- matrix(NA, ndatasets, 5)
    } else if (test == "omnibus") {
        results_H1 <- matrix(NA, ndatasets, 5)
        results_H2 <- matrix(NA, ndatasets, 5)
        results_H3 <- matrix(NA, ndatasets, 5)
        results_H4 <- matrix(NA, ndatasets, 7)
    }
    
    seed <- ifelse(missing(master.seed), 225, master.seed)
    
    
    
    while (!ultimate_sample_sizes) {
        # IU--------------------
        if (test == "intersection-union") {
            # If H1 is true -------------------------------------------------
            ## Data generation-----------------
            
            data_H1 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizes,
                                                     out_specific_ICCs,
                                                     intersubj_between_outICC,
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed, nlme_package))
            
            ## Effective sample size-----------
            effective_nH1 <- Map(effective_sample, list(n1), list(n2), data_H1$ICCs, list(n_outcomes))
            effective_nH1 <- Map(min, effective_nH1)
            
            ## Bayes factor and PMPs-----------
            output_BF_H1 <- Map(BF_multiv, data_H1$estimations, data_H1$Sigma, effective_nH1, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results-----------------
            results_H1[, 1] <- unlist(lapply(output_BF_H1, extract_res, 1)) # Bayes factor H1vsHu
            results_H1[, 2] <- unlist(lapply(output_BF_H1, extract_res, 5)) # Bayes factor H1vsH2
            results_H1[, 3] <- unlist(lapply(output_BF_H1, extract_res, 6)) # Bayes factor H1vsH3
            results_H1[, 4] <- unlist(lapply(output_BF_H1, extract_res, 10)) # Bayes factor H1vsHc
            results_H1[, 5] <- unlist(lapply(output_BF_H1, extract_res, 13)) # PMP H1vsHc
            colnames(results_H1) <- c("BF.1u", "BF.12", "BF.13", "BF.1c", "PMP.1c")
            
            ## Proportion-----------------------
            prop_PMP1 <- length(which(results_H1[, "PMP.1c"] > pmp_thresh)) / ndatasets
            message("empirical eta H1: ", prop_PMP1)
            message("n2: ", n2)
            message("n1: ", n1)
            ## Evaluation of power criteria-----
            condition_met_H1 <- ifelse(prop_PMP1 > eta, TRUE, FALSE)
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(condition_met = condition_met_H1, 
                                            test = test, fixed = fixed,
                                            n1 = n1, n2 = n2, low = low,
                                            high = high, max = max, eta = eta,
                                            current_eta = prop_PMP1, 
                                            previous_eta = previous_eta,
                                            previous_high = previous_high,
                                            min_sample = min_sample)
            list2env(updated_sample, environment())
            if (!condition_met_H1) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H2 is true-----------
            ## Data generation ----------
            data_H2 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH2, 
                                                     out_specific_ICCs, 
                                                     intersubj_between_outICC, 
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed, nlme_package))
            
            ## Effective sample size-----------
            effective_nH2 <- Map(effective_sample, list(n1), list(n2), data_H2$ICCs, list(n_outcomes))
            effective_nH2 <- Map(min, effective_nH2)
            
            ## Bayes factors and PMPs------------
            output_BF_H2 <- Map(BF_multiv, data_H2$estimations, data_H2$Sigma, effective_nH2, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results ------------------
            results_H2[, 1] <- unlist(lapply(output_BF_H2, extract_res, 2)) # Bayes factor H2vsHu
            results_H2[, 2] <- unlist(lapply(output_BF_H2, extract_res, 7)) # Bayes factor H2vsH1
            results_H2[, 3] <- unlist(lapply(output_BF_H2, extract_res, 11)) # Bayes factor H2vsHc
            results_H2[, 4] <- unlist(lapply(output_BF_H2, extract_res, 14)) # PMP H2vsHc
            colnames(results_H2) <- c("BF.2u", "BF.21", "BF.2c", "PMP.2c")
            
            ## Proportion------------------------
            prop_PMP2 <- length(which(results_H2[, "PMP.2c"] > pmp_thresh)) / ndatasets
            message("empirical eta H2: ", prop_PMP2)
            ## Evaluation of power criterion-----
            condition_met_H2 <- ifelse(prop_PMP2 > eta, TRUE, FALSE)
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(condition_met = condition_met_H2, 
                                            test = test, fixed = fixed,
                                            n1 = n1, n2 = n2, low = low,
                                            high = high, max = max, eta = eta,
                                            current_eta = prop_PMP2, 
                                            previous_eta = previous_eta,
                                            previous_high = previous_high,
                                            min_sample = min_sample)
            list2env(updated_sample, environment())
            if (!condition_met_H2) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H3 is true-----------
            ## Data generation------------------
            data_H3 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH3, 
                                                     out_specific_ICCs, 
                                                     intersubj_between_outICC, 
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     nlme_package))
            ## Effective sample size-------------
            effective_nH3 <- Map(effective_sample, list(n1), list(n2), data_H3$ICCs, list(n_outcomes))
            effective_nH3 <- Map(min, effective_nH3)
            ## Bayes factors and PMPs-----------
            output_BF_H3 <- Map(BF_multiv, data_H3$estimations, data_H3$Sigma, effective_nH3, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results------------------
            results_H3[, 1] <- unlist(lapply(output_BF_H3, extract_res, 3)) # Bayes factor H3vsHu
            results_H3[, 2] <- unlist(lapply(output_BF_H3, extract_res, 8)) # Bayes factor H3vsH1
            results_H3[, 3] <- unlist(lapply(output_BF_H3, extract_res, 12)) # Bayes factor H3vsHc
            results_H3[, 4] <- unlist(lapply(output_BF_H3, extract_res, 15)) # PMP H3vsHc
            colnames(results_H3) <- c("BF.3u", "BF.31", "BF.3c", "PMP.3c")
            ## Proportion-------------------------
            prop_PMP3 <- length(which(results_H3[, "PMP.3c"] > pmp_thresh)) / ndatasets
            message("empirical eta H3: ", prop_PMP3)
            ## Evaluation of power criterion------
            condition_met_H3 <- ifelse(prop_PMP3 > eta, TRUE, FALSE)
            
            ## Increase sample size if condition is not met
            updated_sample <- binary_search(condition_met = condition_met_H3, 
                                            test = test, fixed = fixed,
                                            n1 = n1, n2 = n2, low = low,
                                            high = high, max = max, eta = eta,
                                            current_eta = prop_PMP3, 
                                            previous_eta = previous_eta,
                                            previous_high = previous_high,
                                            min_sample = min_sample)
            list2env(updated_sample, environment())
            if (!condition_met_H3) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H4 is true------------------------------
            ## Data generation---------------------------
            data_H4 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH4, 
                                                     out_specific_ICCs, 
                                                     intersubj_between_outICC, 
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     nlme_package))
            
            ##Effective sample size---------------------
            effective_nH4 <- Map(effective_sample, list(n1), list(n2), data_H4$ICCs, list(n_outcomes))
            effective_nH4 <- Map(min, effective_nH4)
            
            ## Bayes factors and PMPs--------------------
            output_BF_H4 <- Map(BF_multiv, data_H4$estimations, data_H4$Sigma, effective_nH4, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results --------------------------
            results_H4[, 1] <- unlist(lapply(output_BF_H4, extract_res, 4)) # Bayes factor H4vsHu
            results_H4[, 2] <- unlist(lapply(output_BF_H4, extract_res, 9)) # Bayes factor H4vsH1
            results_H4[, 3] <- unlist(lapply(output_BF_H4, extract_res, 16)) # PMP Hc
            colnames(results_H4) <- c("BF.4u", "BF.41", "PMP.c")
            
            ## Proportion--------------------------------
            prop_PMP4 <- length(which(results_H4[, "PMP.c"] > pmp_thresh)) / ndatasets
            
            ## Evaluation of power criterion ------------
            condition_met_H4 <- ifelse(prop_PMP4 > eta, TRUE, FALSE)
            message("empirical eta H4: ", prop_PMP4)
            current_eta <- min(prop_PMP1, prop_PMP2, prop_PMP3, prop_PMP4)
            message(" Current eta: ", current_eta)
            ## Update sample size
            updated_sample <- final_binary_search(condition_met = condition_met_H4, 
                                                  test = test, fixed = fixed,
                                                  n1 = n1, n2 = n2, low = low,
                                                  high = high, max = max, eta = eta,
                                                  current_eta = current_eta, 
                                                  previous_eta = previous_eta,
                                                  previous_high = previous_high,
                                                  min_sample = min_sample)
            
            print("For the next iteration")
            message(" High: ", updated_sample$high, "/",
                    " Number of clusters: ", updated_sample$n2, "/",
                    " Low: ", updated_sample$low, "/",
                    " Previous high: ", updated_sample$previous_high, "/",
                    " Previous eta: ", updated_sample$previous_eta)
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
            data_H1 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizes,
                                                     out_specific_ICCs,
                                                     intersubj_between_outICC,
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     homogeneity = TRUE,
                                                     nlme_package))
            
            ## Effective sample size-----------
            effective_nH1 <- Map(effective_sample, list(n1), list(n2), data_H1$ICCs, list(n_outcomes))
            effective_nH1 <- Map(min, effective_nH1)
            
            ## Bayes factor and PMPs-----------
            output_BF_H1 <- Map(BF_multiv, data_H1$estimations, data_H1$Sigma, effective_nH1, list(H1), list(Bayes_pack), list(test))
            
            ## Extract results-----------------
            results_H1[, 1] <- unlist(lapply(output_BF_H1, extract_res, 1)) # Bayes factor H1 vs Hu
            results_H1[, 2] <- unlist(lapply(output_BF_H1, extract_res, 3)) # Bayes factor H1 vs Hc
            results_H1[, 3] <- unlist(lapply(output_BF_H1, extract_res, 2)) # Bayes factor Hc vs Hu
            results_H1[, 4] <- unlist(lapply(output_BF_H1, extract_res, 4)) # Bayes factor Hc vs H1
            results_H1[, 5] <- unlist(lapply(output_BF_H1, extract_res, 5)) # PMP H1vsHc
            colnames(results_H1) <- c("BF.1u", "BF.1c", "BF.cu", "BF.c1", "PMP.1")
            
            ## Proportion-----------------------
            prop_PMP1 <- length(which(results_H1[, "PMP.1"] > pmp_thresh)) / ndatasets
            
            ## Evaluation of power criteria-----
            condition_met_H1 <- ifelse(prop_PMP1 > eta, TRUE, FALSE)
            
            ## Increase sample size if condition is not met
            updated_sample <- binary_search(condition_met = condition_met_H1, 
                                            test = test, fixed = fixed,
                                            n1 = n1, n2 = n2, low = low,
                                            high = high, max = max, eta = eta,
                                            current_eta = current_eta, 
                                            previous_eta = previous_eta,
                                            previous_high = previous_high,
                                            min_sample = min_sample)
            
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
            data_H2 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH2, 
                                                     out_specific_ICCs, 
                                                     intersubj_between_outICC, 
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     homogeneity = TRUE,
                                                     nlme_package))
            
            ## Effective sample size-----------
            effective_nH2 <- Map(effective_sample, list(n1), list(n2), data_H2$ICCs, list(n_outcomes))
            effective_nH2 <- Map(min, effective_nH2)
            
            ## Bayes factors and PMPs------------
            output_BF_H2 <- Map(BF_multiv, data_H2$estimations, data_H2$Sigma, effective_nH2, list(H2), list(Bayes_pack), list(test))
            
            ## Extract results-----------------
            results_H2[, 1] <- unlist(lapply(output_BF_H2, extract_res, 1)) # Bayes factor H2 vs Hu
            results_H2[, 2] <- unlist(lapply(output_BF_H2, extract_res, 3)) # Bayes factor H2 vs Hc
            results_H2[, 3] <- unlist(lapply(output_BF_H2, extract_res, 2)) # Bayes factor Hc vs Hu
            results_H2[, 4] <- unlist(lapply(output_BF_H2, extract_res, 4)) # Bayes factor Hc vs H2
            results_H2[, 5] <- unlist(lapply(output_BF_H2, extract_res, 5)) # PMP H2
            colnames(results_H2) <- c("BF.2u", "BF.2c", "BF.cu", "BF.c2", "PMP.2")
            
            ## Proportion------------------------
            prop_PMP2 <- length(which(results_H2[, "PMP.2"] > pmp_thresh)) / ndatasets
            
            ## Evaluation of power criterion-----
            condition_met_H2 <- ifelse(prop_PMP2 > eta, TRUE, FALSE)
            
            ## sample size is updated if condition is not met
            updated_sample <- final_binary_search(condition_met = condition_met_H2, 
                                                  test = test, fixed = fixed,
                                                  n1 = n1, n2 = n2, low = low,
                                                  high = high, max = max, eta = eta,
                                                  current_eta = current_eta, 
                                                  previous_eta = previous_eta,
                                                  previous_high = previous_high,
                                                  min_sample = min_sample)
            print("For the next iteration")
            message(" High: ", updated_sample$high, "/",
                    " Number of clusters: ", updated_sample$n2, "/",
                    " Low: ", updated_sample$low, "/",
                    " Previous high: ", updated_sample$previous_high, "/",
                    " Previous eta: ", updated_sample$previous_eta)
            list2env(updated_sample, environment())
            if (!condition_met_H2) {
                if (!n2 == max) {
                    next
                }
            }
        } else if (test == "omnibus") {
            # Omnibus-----------------------------------------
            # If H1 is true -------------------------------------------------
            ## Data generation-----------------
            data_H1 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizes,
                                                     out_specific_ICCs,
                                                     intersubj_between_outICC,
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     nlme_package))
            
            ## Effective sample size-----------
            effective_nH1 <- Map(effective_sample, list(n1), list(n2), data_H1$ICCs, list(n_outcomes))
            effective_nH1 <- Map(min, effective_nH1)
            
            ## Bayes factor and PMPs-----------
            output_BF_H1 <- Map(BF_multiv, data_H1$estimations, data_H1$Sigma, effective_nH1, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results-----------------
            results_H1[, 1] <- unlist(lapply(output_BF_H1, extract_res, 1)) # Bayes factor H1vsHu
            results_H1[, 2] <- unlist(lapply(output_BF_H1, extract_res, 5)) # Bayes factor H1vsHc
            results_H1[, 3] <- unlist(lapply(output_BF_H1, extract_res, 11)) # PMP H1
            results_H1[, 4] <- unlist(lapply(output_BF_H1, extract_res, 12)) # PMP H2
            results_H1[, 5] <- unlist(lapply(output_BF_H1, extract_res, 13)) # PMP H3
            colnames(results_H1) <- c("BF.1u", "BF.1c", "PMP.1", "PMP.2", "PMP.3")
            
            ## Proportion-----------------------
            combined_pmpH1 <- results_H1[, "PMP.1"] + results_H1[, "PMP.2"] + results_H1[, "PMP.3"]
            prop_PMP_H1 <- length(which(combined_pmpH1 > pmp_thresh)) / ndatasets
            
            ## Evaluation of power criteria-----
            condition_met_H1 <- ifelse(prop_PMP_H1 > eta, TRUE, FALSE)
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(condition_met = condition_met_H1, 
                                            test = test, fixed = fixed,
                                            n1 = n1, n2 = n2, low = low,
                                            high = high, max = max, eta = eta,
                                            current_eta = current_eta, 
                                            previous_eta = previous_eta,
                                            previous_high = previous_high,
                                            min_sample = min_sample)
            list2env(updated_sample, environment())
            if (!condition_met_H1) {
                if (!n2 == max) {
                    next
                }
                
            }
            
            # If H2 is true-----------
            ## Data generation ----------
            data_H2 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH2, 
                                                     out_specific_ICCs, 
                                                     intersubj_between_outICC, 
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     nlme_package))
            
            ## Effective sample size-----------
            effective_nH2 <- Map(effective_sample, list(n1), list(n2), data_H2$ICCs, list(n_outcomes))
            effective_nH2 <- Map(min, effective_nH2)
            
            ## Bayes factors and PMPs------------
            output_BF_H2 <- Map(BF_multiv, data_H2$estimations, data_H2$Sigma, effective_nH2, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results ------------------
            results_H2[, 1] <- unlist(lapply(output_BF_H2, extract_res, 2)) # Bayes factor H2vsHu
            results_H2[, 2] <- unlist(lapply(output_BF_H2, extract_res, 6)) # Bayes factor H2vsHc
            results_H2[, 3] <- unlist(lapply(output_BF_H2, extract_res, 11)) # PMP H1
            results_H2[, 4] <- unlist(lapply(output_BF_H2, extract_res, 12)) # PMP H2
            results_H2[, 5] <- unlist(lapply(output_BF_H2, extract_res, 13)) # PMP H3
            colnames(results_H2) <- c("BF.2u", "BF.2c", "PMP.1", "PMP.2", "PMP.3")
            
            ## Proportion------------------------
            combined_pmpH2 <- results_H2[, "PMP.1"] + results_H2[, "PMP.2"] + results_H2[, "PMP.3"]
            prop_PMP_H2 <- length(which(combined_pmpH2 > pmp_thresh)) / ndatasets
            
            ## Evaluation of power criterion-----
            condition_met_H2 <- ifelse(prop_PMP_H2 > eta, TRUE, FALSE)
            
            ## Increases sample size if condition is not met
            updated_sample <- binary_search(condition_met = condition_met_H2, 
                                            test = test, fixed = fixed,
                                            n1 = n1, n2 = n2, low = low,
                                            high = high, max = max, eta = eta,
                                            current_eta = current_eta, 
                                            previous_eta = previous_eta,
                                            previous_high = previous_high,
                                            min_sample = min_sample)
            list2env(updated_sample, environment())
            if (!condition_met_H2) {
                if (!n2 == max) {
                    next
                }
            }
            
            # If H3 is true-----------
            ## Data generation------------------
            data_H3 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH3, 
                                                     out_specific_ICCs, 
                                                     intersubj_between_outICC, 
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     nlme_package))
            ## Effective sample size-------------
            effective_nH3 <- Map(effective_sample, list(n1), list(n2), data_H3$ICCs, list(n_outcomes))
            effective_nH3 <- Map(min, effective_nH3)
            ## Bayes factors and PMPs-----------
            output_BF_H3 <- Map(BF_multiv, data_H3$estimations, data_H3$Sigma, effective_nH3, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results------------------
            results_H3[, 1] <- unlist(lapply(output_BF_H3, extract_res, 3)) # Bayes factor H3vsHu
            results_H3[, 2] <- unlist(lapply(output_BF_H3, extract_res, 7)) # Bayes factor H3vsH1
            results_H3[, 3] <- unlist(lapply(output_BF_H3, extract_res, 11)) # PMP H1
            results_H3[, 4] <- unlist(lapply(output_BF_H3, extract_res, 12)) # PMP H2
            results_H3[, 5] <- unlist(lapply(output_BF_H3, extract_res, 13)) # PMP H3
            colnames(results_H3) <- c("BF.3u", "BF.3c", "PMP.1", "PMP.2", "PMP.3")
            
            ## Proportion-------------------------
            combined_pmpH3 <- results_H3[, "PMP.1"] + results_H3[, "PMP.2"] + results_H3[, "PMP.3"]
            prop_PMP_H3 <- length(which(combined_pmpH3 > pmp_thresh)) / ndatasets
            
            ## Evaluation of power criterion------
            condition_met_H3 <- ifelse(prop_PMP_H3 > eta, TRUE, FALSE)
            
            ## Increase sample size if condition is not met
            updated_sample <- binary_search(condition_met = condition_met_H3, 
                                            test = test, fixed = fixed,
                                            n1 = n1, n2 = n2, low = low,
                                            high = high, max = max, eta = eta,
                                            current_eta = current_eta, 
                                            previous_eta = previous_eta,
                                            previous_high = previous_high,
                                            min_sample = min_sample)
            list2env(updated_sample, environment())
            if (!condition_met_H3) {
                if (!n2 == max){
                    next
                }
                
            }
            
            # If H4 is true------------------------------
            ## Data generation---------------------------
            data_H4 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH4, 
                                                     out_specific_ICCs, 
                                                     intersubj_between_outICC, 
                                                     intrasubj_between_outICC,
                                                     n_outcomes, master.seed,
                                                     nlme_package))
            
            ##Effective sample size---------------------
            effective_nH4 <- Map(effective_sample, list(n1), list(n2), data_H4$ICCs, list(n_outcomes))
            effective_nH4 <- Map(min, effective_nH4)
            
            ## Bayes factors and PMPs--------------------
            output_BF_H4 <- Map(BF_multiv, data_H4$estimations, data_H4$Sigma, effective_nH4, list(paste0(H1, ";", H2, ";", H3)), list(Bayes_pack), list(test))
            
            ## Extract results --------------------------
            results_H4[, 1] <- unlist(lapply(output_BF_H4, extract_res, 4)) # Bayes factor H4vsHu
            results_H4[, 2] <- unlist(lapply(output_BF_H4, extract_res, 8)) # Bayes factor H4vsH1
            results_H4[, 3] <- unlist(lapply(output_BF_H4, extract_res, 9)) # Bayes factor H4vsH2
            results_H4[, 4] <- unlist(lapply(output_BF_H4, extract_res, 10)) # Bayes factor H4vsH3
            results_H4[, 5] <- unlist(lapply(output_BF_H4, extract_res, 11)) # PMP 1
            results_H4[, 6] <- unlist(lapply(output_BF_H4, extract_res, 12)) # PMP 2
            results_H4[, 7] <- unlist(lapply(output_BF_H4, extract_res, 13)) # PMP 3
            colnames(results_H4) <- c("BF.4u", "BF.41",  "BF.42", "BF.43",
                                      "PMP.1", "PMP.2", "PMP.3")
            
            ## Proportion--------------------------------
            combined_PMPs <- results_H4[, "PMP.1"] + results_H4[, "PMP.2"] + results_H4[, "PMP.3"]
            PMP_4 <- 1 - combined_PMPs
            prop_PMP_H4 <- length(which(PMP_4 > pmp_thresh)) / ndatasets
            
            ## Evaluation of power criterion ------------
            condition_met_H4 <- ifelse(prop_PMP_H4 > eta, TRUE, FALSE)
            current_eta <- min(prop_PMP_H1, prop_PMP_H2, prop_PMP_H3, prop_PMP_H4)
            
            ## Update sample size
            updated_sample <- final_binary_search(condition_met = condition_met_H4, 
                                                  test = test, fixed = fixed,
                                                  n1 = n1, n2 = n2, low = low,
                                                  high = high, max = max, eta = eta,
                                                  current_eta = current_eta, 
                                                  previous_eta = previous_eta,
                                                  previous_high = previous_high,
                                                  min_sample = min_sample)
            print("For the next iteration")
            message(" High: ", updated_sample$high, "/",
                    " Number of clusters: ", updated_sample$n2, "/",
                    " Low: ", updated_sample$low, "/",
                    " Previous high: ", updated_sample$previous_high, "/",
                    " Previous eta: ", updated_sample$previous_eta)
            list2env(updated_sample, environment())
            if (!condition_met_H4) {
                next
            }
        }
        
    }
    
    if (test == "intersection-union") {
        SSD_object <- list("n1" = n1,
                           "n2" = n2,
                           "Proportion.PMP1" = prop_PMP1,
                           "Proportion.PMP2" = prop_PMP2,
                           "Proportion.PMP3" = prop_PMP3,
                           "Proportion.PMP4" = prop_PMP4,
                           "pmp_thresh" = pmp_thresh,
                           "eta" = eta,
                           "data" = list(results_H1 = results_H1,
                                         results_H2 = results_H2,
                                         results_H3 = results_H3,
                                         results_H4 = results_H4))
        
    } else if (test == "homogeneity") {
        SSD_object <- list("n1" = n1,
                           "n2" = n2,
                           "Proportion.PMP1" = prop_PMP1,
                           "Proportion.PMP2" = prop_PMP2,
                           "pmp_thresh" = pmp_thresh,
                           "eta" = eta,
                           "data" = list(results_H1 = results_H1,
                                         results_H2 = results_H2))
    } else if (test ==  "omnibus") {
        SSD_object <- list("n1" = n1,
                           "n2" = n2,
                           "Proportion.PMP1" = prop_PMP_H1,
                           "Proportion.PMP2" = prop_PMP_H2,
                           "Proportion.PMP3" = prop_PMP_H3,
                           "Proportion.PMP4" = prop_PMP_H4,
                           "pmp_thresh" = pmp_thresh,
                           "eta" = eta,
                           "Combined.PMP.H1" = combined_pmpH1,
                           "Combined.PMP.H2" = combined_pmpH2,
                           "Combined.PMP.H3" = combined_pmpH3,
                           "PMP.H4" = PMP_4,
                           "data" = list(results_H1 = results_H1,
                                         results_H2 = results_H2,
                                         results_H3 = results_H3,
                                         results_H4 = results_H4))
    }
    
    # Final output ------
    if (test == "intersection-union") {
        print_results_multiv(SSD_object, test, list(H1, H2, H3, H4))
    } else if (test == "homogeneity") {
        print_results_multiv(SSD_object, test, list(H1_print, H2_print))
    } else if (test == "omnibus") {
        print_results_multiv(SSD_object, test, list(H1, H2, H3, H4))
    }
    invisible(SSD_object)
}

# Version 2-------------------------------------------------------------------
# SSD_mult_CRT2 <- function(test, effect_sizes, n1 = 15, n2 = 30, ndatasets = 1000, out_specific_ICCs, 
#                          intersubj_between_outICC, intrasubj_between_outICC,
#                          BF_thresh = 3, eta = 0.8, fixed = "n1", difference = 0.2, max,
#                          seed, Bayes_pack) {
#     # Libraries
#     if (Bayes_pack == "bain") {
#         if (!require("bain")) {install.packages("bain")}
#     } else if (Bayes_pack == "BFpack") {
#         if (!require("BFpack")) {install.packages("BFpack")}
#     }
#     if (!require("MASS")) {install.packages("MASS")} #Multivariate data generation
#     if (!require("dplyr")) {install.packages("dplyr")} #?
#     if (!require("numDeriv")) {install.packages("numDeriv")} #Hessian
#     if (!require("nlme")) {install.packages("nlme")} #Multilevel model
#     if (!require("lme4")) {install.packages("lme4")} #Multilevel model
#     if (!require("stringr")) {install.packages("stringr")} #Multilevel model
#     if (!requireNamespace("numDeriv", quietly = TRUE)) {
#         install.packages("numDeriv")
#     }
#     if (!requireNamespace("nlme", quietly = TRUE)) {
#         install.packages("nlme")
#     }
#     if (!requireNamespace("mvtnorm", quietly = TRUE)) {
#         install.packages("mvtnorm")
#     }
#     if (!requireNamespace("stargazer", quietly = TRUE)) {
#         install.packages("stargazer")
#     } # Format table of output
#     if (!requireNamespace("lavaan", quietly = TRUE)) {
#         install.packages("lavaan")
#     } # Format table of output
#     
#     # Functions
#     source("scripts/multiv_data_generation.R")
#     source("scripts/loglikelihood.R")
#     source("scripts/EM_algorithm.R")
#     source("scripts/aafbf.R")
#     source("scripts/helpers_functions.R")
#     source("scripts/print_results.R")
#     
#     
#     # Warnings
#     if (is.numeric(c(effect_sizes, n1, n2, ndatasets, out_specific_ICCs, 
#                      intersubj_between_outICC, intrasubj_between_outICC, BF_thresh, 
#                      eta, max)) == FALSE) 
#         stop("All arguments, except 'fixed', must be numeric")
#     # if (n2 %% 2 > 0) stop("The number of clusters must be even")
#     #if (rho < 0) stop("The intraclass correlation must be a positive value")
#     if (eta > 1) stop("The probability of exceeding Bayes Factor threshold cannot be larger than 1")
#     if (eta < 0) stop("The probability of exceeding Bayes Factor threshold must be a positive value")
#     if (is.character(fixed) == FALSE) stop("Fixed can only be a character indicating n1 or n2.")
#     if (fixed %in% c("n1", "n2") == FALSE) stop("Fixed can only be a character indicating n1 or n2.")
#     if ((test == "homogeneity") && (effect_sizes[1] < effect_sizes[2]))
#         stop("Effect size 1 must be larger than effect size 2")
#     
#     #TODO: Add warnings for ICCs.
#     
#     # Hypotheses
#     if (test == "intersection-union") {
#         H1 <- "Treatment1>0 & Treatment2>0"
#         H2 <- "Treatment1>0 & Treatment2<0"
#         H3 <- "Treatment1<0 & Treatment2>0"
#         H4 <- "Treatment1<0 & Treatment2<0"
#         effect_sizesH2 <- effect_sizes * c(1, -1)
#         effect_sizesH3 <- effect_sizes * c(-1, 1)
#         effect_sizesH4 <- effect_sizes * c(-1, -1)
#     } else if (test == "omnibus") {
#         H1 <- "Treatment1>0 & Treatment2>0" #Change this
#         H2 <- "Treatment1>0 & Treatment2<0" #Change this
#     } else if (test == "homogeneity") {
#         H1 <- hypothesis_maker(c("Treatment1", "Treatment2"), difference, "<")
#         H2 <- hypothesis_maker(c("Treatment1", "Treatment2"), difference, ">")
#         effect_sizesH2 <- c(effect_sizes[1] + difference, effect_sizes[2])
#     }
#     
#     #Starting values
#     # Binary search start ------------------------------------------------------
#     if (fixed == "n1") {
#         min_sample <- 6                     # Minimum number of clusters
#         low <- min_sample                   #lower bound
#     } else if (fixed == "n2") {
#         min_sample <- 5                     # Minimum cluster size
#         low <- min_sample                   #lower bound
#     }
#     high <- max                    #higher bound
#     
#     # Staring values
#     n_outcomes <- length(effect_sizes)
#     # b <- 1
#     previous_high <- 0
#     previous_eta <- 0
#     current_eta <- 0
#     ultimate_sample_sizes <- FALSE
#     
#     if (test == "intersection-union") {
#         results_H1 <- matrix(NA, ndatasets, 5)
#         results_H2 <- matrix(NA, ndatasets, 3)
#         results_H3 <- matrix(NA, ndatasets, 3)
#         results_H4 <- matrix(NA, ndatasets, 3)
#     } else if (test == "homogeneity") {
#         results_H1 <- matrix(NA, ndatasets, 3)
#         results_H2 <- matrix(NA, ndatasets, 3)
#     }
#     
#     seed <- ifelse(missing(seed), 45, seed)
#     
#     
#     # Data generation
#     while (ultimate_sample_sizes == FALSE) {
#         if (test == "intersection-union") {
#             # If H1 is true
#             data_H1 <- do.call(gen_multiv_data, list(1, n1, n2, effect_sizes,
#                                                      out_specific_ICCs,
#                                                      intersubj_between_outICC,
#                                                      intrasubj_between_outICC,
#                                                      n_outcomes, seed))
#             
#             # If H2 is true
#             data_H2 <- do.call(gen_multiv_data, list(1, n1, n2, effect_sizesH2, 
#                                                      out_specific_ICCs, 
#                                                      intersubj_between_outICC, 
#                                                      intrasubj_between_outICC,
#                                                      n_outcomes, seed))
#             
#             data_H3 <- do.call(gen_multiv_data, list(1, n1, n2, effect_sizesH3, 
#                                                      out_specific_ICCs, 
#                                                      intersubj_between_outICC, 
#                                                      intrasubj_between_outICC,
#                                                      n_outcomes, seed))
#             
#             data_H4 <- do.call(gen_multiv_data, list(1, n1, n2, effect_sizesH4, 
#                                                      out_specific_ICCs, 
#                                                      intersubj_between_outICC, 
#                                                      intrasubj_between_outICC,
#                                                      n_outcomes, seed))
#             
#         } else if (test == "homogeneity") {
#             data_H1 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizes,
#                                                      out_specific_ICCs,
#                                                      intersubj_between_outICC,
#                                                      intrasubj_between_outICC,
#                                                      n_outcomes, seed))
#             
#             # If H2 is true
#             data_H2 <- do.call(gen_multiv_data, list(ndatasets, n1, n2, effect_sizesH2, 
#                                                      out_specific_ICCs, 
#                                                      intersubj_between_outICC, 
#                                                      intrasubj_between_outICC,
#                                                      n_outcomes, seed))
#             
#         }
#         
#         # Sample from distribution
#         set.seed(master.seed)
#         if (test == "intersection-union") {
#             data_H1_df <- mvrnorm(5000, mu = data_H1$estimations[[1]][3:4], Sigma = data_H1$Sigma[[1]], empirical = TRUE)
#             data_H2_df <- mvrnorm(5000, mu = data_H2$estimations[[1]][3:4], Sigma = data_H2$Sigma[[1]], empirical = TRUE)
#             data_H3_df <- mvrnorm(5000, mu = data_H3$estimations[[1]][3:4], Sigma = data_H3$Sigma[[1]], empirical = TRUE)
#             data_H4_df <- mvrnorm(5000, mu = data_H4$estimations[[1]][3:4], Sigma = data_H4$Sigma[[1]], empirical = TRUE)
#         } else if (test == "omnibus") {
#             data_H1_df <- mvrnorm(5000, mu = data_H1$estimations, Sigma = data_H1$Sigma, empirical = TRUE)
#             data_H2_df <- mvrnorm(5000, mu = data_H2$estimations, Sigma = data_H2$Sigma, empirical = TRUE)
#         } else if (test == "homogeneity") {
#             data_H1_df <- mvrnorm(5000, mu = data_H1$estimations, Sigma = data_H1$Sigma, empirical = TRUE)
#             data_H2_df <- mvrnorm(5000, mu = data_H2$estimations, Sigma = data_H2$Sigma, empirical = TRUE)
#         }
#         
#         # Effective sample size
#         if (test == "intersection-union") {
#             effective_nH1 <- effective_sample(n1, n2, data_H1$ICCs, n_outcomes)
#             effective_nH1 <- min(effective_nH1)
#             effective_nH2 <- effective_sample(n1, n2, data_H2$ICCs, n_outcomes)
#             effective_nH2 <- min(effective_nH2)
#             effective_nH3 <- effective_sample(n1, n2, data_H3$ICCs, n_outcomes)
#             effective_nH3 <- min(effective_nH3)
#             effective_nH4 <- effective_sample(n1, n2, data_H4$ICCs, n_outcomes)
#             effective_nH4 <- min(effective_nH4)
#             
#         } else if (test == "omnibus") {
#             effective_n <- effective_sample(n1, n2, data_H1$ICCs, n_outcomes)
#             effective_n <- min(effective_n)
#             
#         } else if (test == "homogeneity") {
#             effective_nH1 <- effective_sample(n1, n2, data_H1$ICCs, n_outcomes)
#             effective_nH1 <- min(effective_nH1)
#             effective_nH2 <- effective_sample(n1, n2, data_H2$ICCs, n_outcomes)
#             effective_nH2 <- min(effective_nH2)
#         }
#         print("Effective sample size done")
#         
#         #Bayes factors-----------------------------------------------------------------
#         
#         if (test == "intersection-union") {
#             output_BF_H1 <- BF_multiv(data_H1_df, data_H1$Sigma, effective_nH1, paste0(H1, ";", H2, ";", H3), Bayes_pack, test)
#             output_BF_H2 <- BF_multiv(data_H2_df, data_H2$Sigma, effective_nH2, paste0(H1, ";", H2, ";", H3), Bayes_pack, test)
#             output_BF_H3 <- BF_multiv(data_H3_df, data_H3$Sigma, effective_nH3, paste0(H1, ";", H2, ";", H3), Bayes_pack, test)
#             output_BF_H4 <- BF_multiv(data_H4_df, data_H4$Sigma, effective_nH4, paste0(H1, ";", H2, ";", H3), Bayes_pack, test)
#             
#         } else if (test == "omnibus") {
#             output_BF_H1 <- Map(BF_multiv, data_H1$estimations, data_H1$Sigma, effective_n, list(H1), list(Bayes_pack))
#             
#         } else if (test == "homogeneity") {
#             output_BF_H1 <- Map(BF_multiv, data_H1$estimations, data_H1$Sigma, effective_nH1, list(H1), list(Bayes_pack), list(difference), list(test))
#             output_BF_H2 <- Map(BF_multiv, data_H2$estimations, data_H2$Sigma, effective_nH2, list(H1), list(Bayes_pack), list(difference), list(test))
#         }
#         browser()
#         # Results ---------------------------------------------------------------------
#         if (test == "intersection-union") {
#             
#             results_H1[, 1] <- unlist(lapply(output_BF_H1, extract_res, 1)) # Bayes factor H1vsHu
#             results_H1[, 2] <- unlist(lapply(output_BF_H1, extract_res, 5)) # Bayes factor H1vsH2
#             results_H1[, 3] <- unlist(lapply(output_BF_H1, extract_res, 6)) # Bayes factor H1vsH3
#             results_H1[, 4] <- unlist(lapply(output_BF_H1, extract_res, 7)) # Bayes factor H1vsH4
#             results_H1[, 5] <- unlist(lapply(output_BF_H1, extract_res, 11)) # Bayes factor H1vsHc
#             #results_H1[, 6] <- unlist(lapply(output_BF_H1, extract_res, 15)) #posterior model probabilities of H1vsHc
#             colnames(results_H1) <- c("BF.1u", "BF.12", "BF.13", "BF.14", "BF.1c")
#             
#             results_H2[, 1] <- unlist(lapply(output_BF_H2, extract_res, 2)) # Bayes factor H2vsHu
#             results_H2[, 2] <- unlist(lapply(output_BF_H2, extract_res, 8)) # Bayes factor H2vsH1
#             results_H2[, 3] <- unlist(lapply(output_BF_H2, extract_res, 12)) # Bayes factor H2vsHc
#             #results_H2[, 4] <- unlist(lapply(output_BF_H2, extract_res, 16)) #posterior model probabilities of H2vsHc
#             colnames(results_H2) <- c("BF.2u", "BF.21", "BF.2c")
#             
#             results_H3[, 1] <- unlist(lapply(output_BF_H3, extract_res, 3)) # Bayes factor H3vsHu
#             results_H3[, 2] <- unlist(lapply(output_BF_H3, extract_res, 9)) # Bayes factor H3vsH1
#             results_H3[, 3] <- unlist(lapply(output_BF_H3, extract_res, 13)) # Bayes factor H3vsHc
#             #results_H3[, 4] <- unlist(lapply(output_BF_H3, extract_res, 17)) #posterior model probabilities of H3vsHc
#             colnames(results_H3) <- c("BF.3u", "BF.31", "BF.3c")
#             browser()
#             results_H4[, 1] <- unlist(lapply(output_BF_H4, extract_res, 4)) # Bayes factor H4vsHu
#             results_H4[, 2] <- unlist(lapply(output_BF_H4, extract_res, 10)) # Bayes factor H4vsH1
#             results_H4[, 3] <- unlist(lapply(output_BF_H4, extract_res, 14)) # Bayes factor H4vsHc
#             #results_H4[, 4] <- unlist(lapply(output_BF_H4, extract_res, 18)) #posterior model probabilities of H4vsHc
#             colnames(results_H4) <- c("BF.4u", "BF.41", "BF.4c")
#             
#         } else if (test == "homogeneity") {
#             results_H1[, 1] <- unlist(lapply(output_BF_H1, extract_res, 1)) # Bayes factor H1vsHu
#             results_H1[, 2] <- unlist(lapply(output_BF_H1, extract_res, 3)) # Bayes factor H1vsH2
#             results_H1[, 3] <- unlist(lapply(output_BF_H1, extract_res, 5)) # Bayes factor H1vsHc
#             colnames(results_H1) <- c("BF.1u", "BF.12", "BF.1c")
#             
#             results_H2[, 1] <- unlist(lapply(output_BF_H2, extract_res, 2)) # Bayes factor H2vsHu
#             results_H2[, 2] <- unlist(lapply(output_BF_H2, extract_res, 4)) # Bayes factor H2vsH1
#             results_H2[, 3] <- unlist(lapply(output_BF_H2, extract_res, 6)) # Bayes factor H2vsHc
#             colnames(results_H2) <- c("BF.2u", "BF.21", "BF.2c")
#             
#         }
#         
#         print("Bayes factor done!")
#         
#         #Evaluation of condition -------------------------------------------
#         # Proportion
#         if (test == "intersection-union") {
#             prop_BF12 <- length(which(results_H1[, "BF.12"] > BF_thresh)) / ndatasets
#             prop_BF13 <- length(which(results_H1[, "BF.13"] > BF_thresh)) / ndatasets
#             prop_BF14 <- length(which(results_H1[, "BF.14"] > BF_thresh)) / ndatasets
#             prop_BF21 <- length(which(results_H2[, "BF.21"] > BF_thresh)) / ndatasets
#             prop_BF31 <- length(which(results_H3[, "BF.31"] > BF_thresh)) / ndatasets
#             prop_BF41 <- length(which(results_H4[, "BF.41"] > BF_thresh)) / ndatasets
#         } else if (test == "homogeneity") {
#             prop_BF12 <- length(which(results_H1[, "BF.12"] > BF_thresh)) / ndatasets
#             prop_BF21 <- length(which(results_H2[, "BF.21"] > BF_thresh)) / ndatasets
#         }
#         
#         # Evaluation
#         if (test == "intersection-union") {
#             condition_met <- ifelse(prop_BF12 > eta & prop_BF13 > eta & prop_BF14 > eta & prop_BF21 > eta & prop_BF31 > eta & prop_BF41 > eta, TRUE, FALSE)
#             previous_eta <- current_eta
#             if (prop_BF12 < eta & prop_BF21 < eta & prop_BF31 < eta & prop_BF41 < eta) {
#                 current_eta <- min(prop_BF12, prop_BF21, prop_BF31, prop_BF41, prop_BF13, prop_BF14)
#             } else if (prop_BF12 < eta | prop_BF21 < eta | prop_BF31 < eta | prop_BF41 < eta | prop_BF13 | prop_BF14) {
#                 current_eta <- min(prop_BF12, prop_BF21, prop_BF31, prop_BF41, prop_BF13, prop_BF14)
#             } else if (condition_met) {
#                 current_eta <- min(prop_BF12, prop_BF21, prop_BF31, prop_BF41, prop_BF13, prop_BF14)
#             }
#         } else if (test == "homogeneity") {
#             #TODO: Change these
#             condition_met <- ifelse(prop_BF12 > eta & prop_BF21 > eta, TRUE, FALSE)
#             previous_eta <- current_eta
#             if (prop_BF12 < eta & prop_BF21 < eta) {
#                 current_eta <- min(prop_BF12, prop_BF21)
#             } else if (prop_BF12 < eta | prop_BF21 < eta) {
#                 current_eta <- min(prop_BF12, prop_BF21)
#             } else if (condition_met) {
#                 current_eta <- min(prop_BF12, prop_BF21)
#             }
#         }
#         print("Bayes factor check!")
#         
#         # Binary search algorithm ------------------------------------------
#         if (condition_met == FALSE) {
#             if (test == "intersection-union") {
#                 print(c("Using cluster size:", n1, 
#                         "and number of clusters:", n2,
#                         "prop_BF12: ", prop_BF12,
#                         "prop_BF13: ", prop_BF13,
#                         "prop_BF14: ", prop_BF14,
#                         "prop_BF21: ", prop_BF21,
#                         "prop_BF31: ", prop_BF31,
#                         "prop_BF41: ", prop_BF41,
#                         "low:", low, "high:", high))
#             } else if (test == "homogeneity") {
#                 print(c("Using cluster size:", n1, 
#                         "and number of clusters:", n2,
#                         "prop_BF12: ", prop_BF12,
#                         "prop_BF21: ", prop_BF21,
#                         "low:", low, "high:", high))
#             }
#             
#             print("Increasing sample")
#             if (fixed == "n1") {
#                 if (n2 == max)    { # If the sample size reaches the maximum
#                     low <- min_sample
#                     high <- max
#                     ultimate_sample_sizes <- TRUE
#                 } else {
#                     # Increase the number of clusters since eta is too small
#                     low <- n2                         #lower bound
#                     high <- high                      #higher bound
#                     n2 <- round2((low + high) / 2)     #point in the middle
#                     ifelse(n2 %% 2 == 0, n2 <- n2, n2 <- n2 + 1) # To ensure number of clusters is even
#                     
#                     # Adjust higher bound when there is a ceiling effect
#                     if (low + n2 == high * 2) {
#                         low <- n2                         #lower bound
#                         if (previous_high > 0) {
#                             high <- previous_high
#                         } else {
#                             high <- max                       #higher bound
#                         }
#                         n2 <- round2((low + high) / 2)     #point in the middle
#                     }
#                 }
#             } else if (fixed == "n2") {
#                 if (n1 == max)    {# If the sample size reaches the maximum
#                     low <- min_sample
#                     high <- max
#                     ultimate_sample_sizes <- TRUE
#                 } else {
#                     # Increase the cluster sizes since eta is too small
#                     low <- n1                        #lower bound
#                     high <- high                     #higher bound
#                     n1 <- round2((low + high) / 2)    #point in the middle
#                     
#                     # Adjust higher bound when there is a ceiling effect
#                     if ((low + n1 == high * 2) | (current_eta == previous_eta)) {
#                         low <- n1                        #lower bound
#                         #Set the higher bound based on the previous high or the maximum
#                         if (previous_high > 0 ) {
#                             high <- previous_high
#                         } else {
#                             high <- max
#                         }
#                         n1 <- round2((low + high) / 2)    #point in the middle
#                     }
#                 }
#             }
#         } else if (condition_met == TRUE) {
#             if (test == "intersection-union") {
#                 print(c("Using cluster size:", n1,
#                         "and number of clusters:", n2,
#                         "prop_BF12: ", prop_BF12,
#                         "prop_BF13: ", prop_BF13,
#                         "prop_BF14: ", prop_BF14,
#                         "prop_BF21: ", prop_BF21,
#                         "prop_BF31: ", prop_BF31,
#                         "prop_BF41: ", prop_BF41,
#                         "low: ", low, "high: ", high))
#             } else if (test == "homogeneity") {
#                 print(c("Using cluster size:", n1, 
#                         "and number of clusters:", n2,
#                         "prop_BF12: ", prop_BF12,
#                         "prop_BF21: ", prop_BF21,
#                         "low:", low, "high:", high))
#             }
#             
#             previous_high <- high
#             print("Lowerign sample")
#             print(c("previous:", previous_eta))
#             previous_eta <- current_eta
#             
#             if (fixed == "n1") {
#                 # Eta is close enough to the desired eta
#                 if (current_eta - eta < 0.1 && n2 - low == 2) {
#                     low <- min_sample
#                     high <- max
#                     ultimate_sample_sizes <- TRUE
#                     
#                 } else if (previous_eta == current_eta && n2 - low == 2) {
#                     # If there is no change in eta and the lower bound is close to the middle point
#                     low <- min_sample
#                     high <- max
#                     ultimate_sample_sizes <- TRUE
#                     
#                 } else {
#                     # Decreasing to find the ultimate number of clusters
#                     low <- low                         #lower bound
#                     high <- n2                         #higher bound
#                     n2 <- round2((low + high) / 2)      #point in the middle
#                     ifelse(n2 %% 2 == 0, n2 <- n2, n2 <- n2 + 1)
#                     if (n2 < 30) warning("The number of groups is less than 30.
#                                              This may cause problems in convergence and singularity.")
#                     print("Lowering") # Eliminate later
#                     
#                 }
#             } else if (fixed == "n2") {
#                 # Eta is close enough to the desired eta
#                 if (current_eta - eta < 0.1 && n1 - low == 1) {
#                     low <- min_sample
#                     high <- max
#                     ultimate_sample_sizes <- TRUE
#                     
#                 } else if (current_eta == previous_eta && n1 - low == 1) {
#                     # If there is no change in eta and the lower bound is close to the middle point
#                     low <- min_sample
#                     high <- max
#                     ultimate_sample_sizes <- TRUE
#                     
#                 } else if (current_eta == previous_eta && low + n2 == high * 2) {
#                     # Reached the minimum number that meets the Bayesian power condition
#                     low <- min_sample
#                     high <- max
#                     ultimate_sample_sizes <- TRUE
#                     
#                 } else {
#                     # Decreasing the cluster size to find the ultimate sample size
#                     low <- low                         #lower bound
#                     high <- n1                         #higher bound
#                     n1 <- round2((low + high) / 2)      #point in the middle
#                     print("Lowering") # Eliminate later
#                 }
#             }
#         } # Finish condition met
#         
#     } # Finish while loop ultimate_sample_size
#     
#     if (test == "intersection-union") {
#         SSD_object <- list("n1" = n1,
#                            "n2" = n2,
#                            "Proportion.BF12" = prop_BF12,
#                            "Proportion.BF13" = prop_BF13,
#                            "Proportion.BF14" = prop_BF14,
#                            "Proportion.BF21" = prop_BF21,
#                            "Proportion.BF31" = prop_BF31,
#                            "Proportion.BF41" = prop_BF41,
#                            "BF_thres" = BF_thresh,
#                            "eta" = eta,
#                            "data" = list(results_H1 = results_H1,
#                                          results_H2 = results_H2,
#                                          results_H3 = results_H3,
#                                          results_H4 = results_H4))
#         
#     } else if (test == "homogeneity") {
#         SSD_object <- list("n1" = n1,
#                            "n2" = n2,
#                            "Proportion.BF12" = prop_BF12,
#                            "Proportion.BF21" = prop_BF21,
#                            "BF_thres" = BF_thresh,
#                            "eta" = eta,
#                            "data" = list(results_H1 = results_H1,
#                                          results_H2 = results_H2))
#     }
#     
#     # Final output ------
#     if (test == "intersection-union") {
#         print_results_multiv(SSD_object, test, list(H1, H2, H3, H4))
#     } else if (test == "homogeneity") {
#         print_results_multiv(SSD_object, test, list(H1, H2))
#     }
#     invisible(SSD_object)
# }
