Testing sensitivity to reproductive size thresholds
================
Eleanor Jackson
14 December, 2026

``` r
library("tidyverse"); theme_set(theme_bw(base_size = 20))
library("broom.mixed")
library("brms")
library("ggdist")
library("loo")
library("patchwork")
library("ggtext")
```

``` r
file_names <- as.list(
        c(here::here("output", "models", "full_conn_binom_nseeds_abund.rds"),
        here::here("output", "models", "full_conn_binom_nseeds_abund_modsizethresh.rds"))
)

model_list <- map(file_names, readRDS, environment())

names(model_list) <- c("Main model", "Model with species subset")
```

``` r
model_list$`Main model`
```

    ##  Family: beta_binomial 
    ##   Links: mu = logit; phi = identity 
    ## Formula: abscised_seeds | trials(total_seeds) ~ (conn_RC_sc + conn_RH_sc + conn_NRC_sc) * log_total_seeds_sc + (conn_RC_sc + conn_RH_sc + conn_NRC_sc) * log_median_abundance_sc + (1 | quadrat/trap) + (1 | year) + (1 + conn_RC_sc + conn_RH_sc + conn_NRC_sc | sp4) 
    ##    Data: test_data (Number of observations: 41405) 
    ##   Draws: 4 chains, each with iter = 5000; warmup = 2500; thin = 1;
    ##          total post-warmup draws = 10000
    ## 
    ## Multilevel Hyperparameters:
    ## ~quadrat (Number of levels: 96) 
    ##               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)     0.15      0.05     0.03     0.24 1.01      987     1245
    ## 
    ## ~quadrat:trap (Number of levels: 418) 
    ##               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)     0.38      0.03     0.32     0.44 1.00     2775     5904
    ## 
    ## ~sp4 (Number of levels: 78) 
    ##                             Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)                   1.98      0.19     1.65     2.39 1.00     2402     4068
    ## sd(conn_RC_sc)                  0.78      0.19     0.46     1.23 1.00     2166     4332
    ## sd(conn_RH_sc)                  0.34      0.06     0.24     0.47 1.00     4531     7569
    ## sd(conn_NRC_sc)                 0.04      0.03     0.00     0.12 1.00     4273     6428
    ## cor(Intercept,conn_RC_sc)      -0.14      0.17    -0.46     0.19 1.00     3354     5476
    ## cor(Intercept,conn_RH_sc)       0.07      0.18    -0.27     0.41 1.00     7713     7402
    ## cor(conn_RC_sc,conn_RH_sc)     -0.36      0.22    -0.73     0.11 1.00     3565     5704
    ## cor(Intercept,conn_NRC_sc)     -0.03      0.43    -0.79     0.77 1.00    14638     7508
    ## cor(conn_RC_sc,conn_NRC_sc)     0.27      0.42    -0.65     0.89 1.00    10122     8371
    ## cor(conn_RH_sc,conn_NRC_sc)    -0.16      0.41    -0.84     0.66 1.00    12977     8711
    ## 
    ## ~year (Number of levels: 35) 
    ##               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)     0.24      0.03     0.18     0.32 1.00     3768     6419
    ## 
    ## Regression Coefficients:
    ##                                     Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## Intercept                              -2.21      0.30    -2.80    -1.63 1.00     1385     2887
    ## conn_RC_sc                              0.74      0.17     0.43     1.10 1.00     3041     5066
    ## conn_RH_sc                             -0.14      0.07    -0.28    -0.00 1.00     6242     7142
    ## conn_NRC_sc                             0.13      0.04     0.03     0.20 1.00     5653     4472
    ## log_total_seeds_sc                      1.29      0.02     1.25     1.34 1.00    17730     8279
    ## log_median_abundance_sc                 0.43      0.25    -0.03     0.93 1.00     1886     3327
    ## conn_RC_sc:log_total_seeds_sc          -0.30      0.02    -0.33    -0.27 1.00    19308     8101
    ## conn_RH_sc:log_total_seeds_sc           0.04      0.02    -0.01     0.09 1.00    20542     7780
    ## conn_NRC_sc:log_total_seeds_sc         -0.12      0.01    -0.14    -0.10 1.00    18822     8705
    ## conn_RC_sc:log_median_abundance_sc      0.01      0.15    -0.30     0.29 1.00     3757     5182
    ## conn_RH_sc:log_median_abundance_sc      0.06      0.07    -0.08     0.20 1.00     6143     7193
    ## conn_NRC_sc:log_median_abundance_sc     0.02      0.04    -0.07     0.08 1.00     5967     5354
    ## 
    ## Further Distributional Parameters:
    ##     Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## phi     1.13      0.02     1.10     1.17 1.00    23588     7208
    ## 
    ## Draws were sampled using sampling(NUTS). For each parameter, Bulk_ESS
    ## and Tail_ESS are effective sample size measures, and Rhat is the potential
    ## scale reduction factor on split chains (at convergence, Rhat = 1).

``` r
model_list$`Model with species subset`
```

    ##  Family: beta_binomial 
    ##   Links: mu = logit; phi = identity 
    ## Formula: abscised_seeds | trials(total_seeds) ~ (conn_RC_sc + conn_RH_sc + conn_NRC_sc) * log_total_seeds_sc + (conn_RC_sc + conn_RH_sc + conn_NRC_sc) * log_median_abundance_sc + (1 | quadrat/trap) + (1 | year) + (1 + conn_RC_sc + conn_RH_sc + conn_NRC_sc | sp4) 
    ##    Data: test_data_modsizethresh (Number of observations: 37222) 
    ##   Draws: 4 chains, each with iter = 5000; warmup = 2500; thin = 1;
    ##          total post-warmup draws = 10000
    ## 
    ## Multilevel Hyperparameters:
    ## ~quadrat (Number of levels: 96) 
    ##               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)     0.15      0.06     0.02     0.27 1.00      769     1331
    ## 
    ## ~quadrat:trap (Number of levels: 418) 
    ##               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)     0.45      0.03     0.39     0.52 1.00     2878     5917
    ## 
    ## ~sp4 (Number of levels: 44) 
    ##                             Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)                   1.89      0.24     1.49     2.43 1.00     3413     5596
    ## sd(conn_RC_sc)                  0.57      0.13     0.34     0.86 1.00     3939     6178
    ## sd(conn_RH_sc)                  0.35      0.07     0.23     0.52 1.00     4615     6976
    ## sd(conn_NRC_sc)                 1.55      0.58     0.74     2.99 1.00     3787     4503
    ## cor(Intercept,conn_RC_sc)      -0.25      0.19    -0.60     0.15 1.00     3969     5835
    ## cor(Intercept,conn_RH_sc)       0.02      0.21    -0.38     0.42 1.00     5532     6857
    ## cor(conn_RC_sc,conn_RH_sc)     -0.32      0.23    -0.72     0.17 1.00     3586     5794
    ## cor(Intercept,conn_NRC_sc)     -0.40      0.29    -0.90     0.21 1.00     4839     6580
    ## cor(conn_RC_sc,conn_NRC_sc)     0.46      0.33    -0.30     0.93 1.00     5114     6653
    ## cor(conn_RH_sc,conn_NRC_sc)    -0.38      0.35    -0.90     0.41 1.00     4940     6582
    ## 
    ## ~year (Number of levels: 35) 
    ##               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## sd(Intercept)     0.26      0.04     0.20     0.35 1.00     3436     6063
    ## 
    ## Regression Coefficients:
    ##                                     Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## Intercept                              -2.46      0.33    -3.11    -1.81 1.00     1584     3525
    ## conn_RC_sc                              0.64      0.13     0.41     0.92 1.00     3445     4761
    ## conn_RH_sc                             -0.17      0.08    -0.32    -0.02 1.00     6723     7494
    ## conn_NRC_sc                            -0.06      0.52    -1.09     0.98 1.00     7912     7216
    ## log_total_seeds_sc                      1.18      0.03     1.12     1.24 1.00    15186     8009
    ## log_median_abundance_sc                 0.05      0.34    -0.62     0.72 1.00     2418     4124
    ## conn_RC_sc:log_total_seeds_sc          -0.29      0.02    -0.33    -0.26 1.00    19533     8292
    ## conn_RH_sc:log_total_seeds_sc           0.05      0.03    -0.00     0.10 1.00    19667     7133
    ## conn_NRC_sc:log_total_seeds_sc         -1.08      0.14    -1.34    -0.79 1.00    15648     8178
    ## conn_RC_sc:log_median_abundance_sc      0.13      0.12    -0.11     0.37 1.00     4278     5922
    ## conn_RH_sc:log_median_abundance_sc      0.05      0.08    -0.10     0.21 1.00     6576     6948
    ## conn_NRC_sc:log_median_abundance_sc     0.40      0.58    -0.71     1.57 1.00    11641     7449
    ## 
    ## Further Distributional Parameters:
    ##     Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    ## phi     1.14      0.02     1.10     1.18 1.00    23903     6904
    ## 
    ## Draws were sampled using sampling(NUTS). For each parameter, Bulk_ESS
    ## and Tail_ESS are effective sample size measures, and Rhat is the potential
    ## scale reduction factor on split chains (at convergence, Rhat = 1).

## Compare estimates

``` r
my_coef_tab <-
    tibble(
        fit = model_list[c(1, 2)],
        model = names(model_list[c(1, 2)])
    ) %>%
    mutate(
        tidy = purrr::map(
            fit,
            tidy,
            effects = "fixed",
            robust = TRUE
        )
    ) %>%
    unnest(tidy)
```

    ## Warning: There were 2 warnings in `mutate()`.
    ## The first warning was:
    ## ℹ In argument: `tidy = purrr::map(fit, tidy, effects = "fixed", robust = TRUE)`.
    ## Caused by warning in `tidy.brmsfit()`:
    ## ! some parameter names contain underscores: term naming may be unreliable!
    ## ℹ Run ]8;;x-r-run:dplyr::last_dplyr_warnings()dplyr::last_dplyr_warnings()]8;; to see the 1 remaining warning.

``` r
names <-
  c("Intercept",
    "Reproductive conspecific density",
    "Reproductive heterospecific density",
    "Non-reproductive conspecific density",
    "log Total conspecific seeds",
    "log Species abundance")

values <-
  c("(Intercept)",
    "conn_RC_sc",
    "conn_RH_sc",
    "conn_NRC_sc",
    "log_total_seeds_sc",
    "log_median_abundance_sc")

lookup <- setNames(names, values)
```

``` r
my_coef_tab %>%
    mutate(term = str_replace_all(term, lookup)) %>%
    mutate(term = as.factor(term)) %>%
    ggplot(aes(x = term, y = estimate, ymin = conf.low, ymax = conf.high)) +
    geom_pointrange(shape = 21, fill = "white", size = 0.5) +
    labs(x = "Parameters", y = "Estimate ± CI [95%]") +
    geom_hline(yintercept = 0, color = "blue") +
    coord_flip() +
    theme_bw() +
    facet_wrap(~model, nrow = 1) +
    theme(strip.text = element_markdown())
```

![](figures/38_repro-size-sensitivity/estimate-compare-1.png)<!-- -->
