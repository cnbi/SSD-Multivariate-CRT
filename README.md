# Bayesian Sample Size Determination in Multivariate Cluster Randomised Trials

Research compendium of the project *Bayesian Sample Size Determination in Multivariate Cluster Randomised Trials*. The aim of this project is to develop a method and tools for sample size determination of multivariate cluster randomised trials when using the Bayes factor for hypothesis testing. Further details about the project can be found in the OSF project [Sample Size Determination for Cluster Randomised Trials with Multiple Outcomes: A Bayesian Hypothesis Testing Approach](https://osf.io/g5ydk)

# Repository Structure

-   **docs**
    -   **Manuscript**
    -   references.bib
-   **results**
    -   **Slides** - Contains the slides used in presentation of this research
    -   **Posters** - Contains the posters where this research was presented
    -   **Plots** - Constains the plots used in the manuscript, slides, and posters
-   **scripts**
-   **data** - Contains the data used in the application of the methodology in the manuscript
-   CITATION
-   LICENSE
-   README

# R package

The functions developed in this study are part of the R package `BayesSSD`, which is located in the following [GitHub repository](https://github.com/ulrichlosener/BayesSSD).

# Shiny App

The simulation results can be explored in the Shiny app Sample Size Determination for Multivariate Cluster Randomised Trials. There are two ways to access to the Shiny App:

-   Online access via [SSD-Multivariate-App](https://cnbi.shinyapps.io/SSD-Multivariate-App/)

-   Clone the [repository](https://github.com/cnbi/SSD-Multivariate-App)and run the app locally from the `app.R` script.

# Citing

Barragan Ibanez, C. N. (2026, April 24). Sample Size Determination for Cluster Randomised Trials with Multiple Outcomes: A Bayesian Hypothesis Testing Approach. https://doi.org/10.17605/OSF.IO/G5YDK

# Session information

```         
─ Session info ─────────────────────────────────────────────────────────────────── 

setting  value
 version  R version 4.4.2 (2024-10-31)
 os       Ubuntu 24.04.4 LTS
 system   x86_64, linux-gnu
 ui       RStudio
 language (EN)
 collate  C.UTF-8
 ctype    C.UTF-8
 tz       Etc/UTC
 date     2026-04-24
 rstudio  2024.09.1+394 Cranberry Hibiscus (server)
 pandoc   3.1.3 @ /usr/bin/pandoc

─ Packages ────────────────────────────────────────────────────────────────────────
 
 package      * version date (UTC) lib source
 bain         * 0.2.11  2024-06-12 [1] CRAN (R 4.4.2)
 cli            3.6.3   2024-06-21 [2] CRAN (R 4.4.2)
 clipr          0.8.0   2022-02-22 [2] CRAN (R 4.4.2)
 dplyr        * 1.1.4   2023-11-17 [2] CRAN (R 4.4.2)
 fansi          1.0.6   2023-12-08 [2] CRAN (R 4.4.2)
 farver         2.1.2   2024-05-13 [2] CRAN (R 4.4.2)
 forcats      * 1.0.0   2023-01-29 [2] CRAN (R 4.4.2)
 generics       0.1.3   2022-07-05 [2] CRAN (R 4.4.2)
 ggplot2      * 4.0.0   2025-09-11 [1] CRAN (R 4.4.2)
 glue           1.8.0   2024-09-30 [2] CRAN (R 4.4.2)
 gtable         0.3.6   2024-10-25 [2] CRAN (R 4.4.2)
 hms            1.1.3   2023-03-21 [2] CRAN (R 4.4.2)
 lavaan       * 0.6-19  2024-09-26 [1] CRAN (R 4.4.2)
 lifecycle      1.0.4   2023-11-07 [2] CRAN (R 4.4.2)
 lubridate    * 1.9.3   2023-09-27 [2] CRAN (R 4.4.2)
 magrittr       2.0.3   2022-03-30 [2] CRAN (R 4.4.2)
 MASS         * 7.3-61  2024-06-13 [2] CRAN (R 4.4.2)
 mnormt         2.1.1   2022-09-26 [1] CRAN (R 4.4.2)
 nanoparquet  * 0.4.3   2025-12-17 [1] CRAN (R 4.4.2)
 pbivnorm       0.6.0   2015-01-23 [1] CRAN (R 4.4.2)
 pillar         1.9.0   2023-03-22 [2] CRAN (R 4.4.2)
 pkgconfig      2.0.3   2019-09-22 [2] CRAN (R 4.4.2)
 purrr        * 1.0.4   2025-02-05 [1] CRAN (R 4.4.2)
 quadprog       1.5-8   2019-11-20 [1] CRAN (R 4.4.2)
 R6             2.5.1   2021-08-19 [2] CRAN (R 4.4.2)
 RColorBrewer   1.1-3   2022-04-03 [2] CRAN (R 4.4.2)
 readr        * 2.1.5   2024-01-10 [2] CRAN (R 4.4.2)
 rlang          1.1.6   2025-04-11 [1] CRAN (R 4.4.2)
 rstudioapi     0.17.1  2024-10-22 [2] CRAN (R 4.4.2)
 S7             0.2.0   2024-11-07 [1] CRAN (R 4.4.2)
 scales         1.4.0   2025-04-24 [1] CRAN (R 4.4.2)
 sessioninfo    1.2.2   2021-12-06 [2] CRAN (R 4.4.2)
 stargazer    * 5.2.3   2022-03-04 [1] CRAN (R 4.4.2)
 stringi        1.8.4   2024-05-06 [2] CRAN (R 4.4.2)
 stringr      * 1.5.1   2023-11-14 [2] CRAN (R 4.4.2)
 tibble       * 3.2.1   2023-03-20 [2] CRAN (R 4.4.2)
 tidyr        * 1.3.1   2024-01-24 [2] CRAN (R 4.4.2)
 tidyselect     1.2.1   2024-03-11 [2] CRAN (R 4.4.2)
 tidyverse    * 2.0.0   2023-02-22 [2] CRAN (R 4.4.2)
 timechange     0.3.0   2024-01-18 [2] CRAN (R 4.4.2)
 tzdb           0.4.0   2023-05-12 [2] CRAN (R 4.4.2)
 utf8           1.2.4   2023-10-22 [2] CRAN (R 4.4.2)
 vctrs          0.6.5   2023-12-01 [2] CRAN (R 4.4.2)
 withr          3.0.2   2024-10-28 [2] CRAN (R 4.4.2)

 [1] /data/cnbi/R/packages
 [2] /opt/R/4.4.2/lib/R/library
```
