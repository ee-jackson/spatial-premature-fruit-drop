Testing different values of alpha for beta-binomial models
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
file_names <- as.list(dir(path = here::here("output", "models", "alpha-tests-subset-abund"),
                          full.names = TRUE))

model_list <- map(file_names, readRDS, environment())

alphas <-
  round(exp(seq(log(0.07), log(0.40), length.out = 6)),
                digits = 4) %>%
  formatC(format = "f", drop0trailing = FALSE,
           width = 3)

names(model_list) <- alphas
```

## Compare the predictive accuracy of the models using Leave-One-Out Cross Validation

Leave-one-out cross-validation (LOO-CV) is a popular method for
comparing Bayesian models based on their estimated predictive
performance on new/unseen data.

Expected log predictive density (ELPD): If new observations are
well-accounted by the posterior predictive distribution, then the
density of the posterior predictive distribution is high and so is its
logarithm. So higher ELPD = better predictive performance.

``` r
comp <-
  loo_compare(model_list$`0.0700`,
              model_list$`0.0992`,
              model_list$`0.1406`,
              model_list$`0.1992`,
              model_list$`0.2823`,
              model_list$`0.4000`)

print(comp, digits = 3)
```

    ##                     elpd_diff se_diff 
    ## model_list$`0.1406`    0.000     0.000
    ## model_list$`0.1992`   -4.115     9.237
    ## model_list$`0.2823`  -68.684    16.524
    ## model_list$`0.0992`  -73.511     9.509
    ## model_list$`0.4000` -160.663    21.602
    ## model_list$`0.0700` -186.549    17.488

``` r
p1 <-
    comp %>%
    data.frame() %>%
    rownames_to_column(var = "model_name") %>%
    mutate(model_name = str_remove(model_name, "`")) %>%
    mutate(model_name = str_remove(model_name, "`")) %>%
    mutate(
        model_name = str_replace(
            string = model_name,
            pattern = fixed("model_list$"),
            replacement = "&alpha; = "
        )
    ) %>%

    ggplot(aes(
        x = model_name,
        elpd_diff,
        y = elpd_diff,
        ymin = elpd_diff - se_diff,
        ymax = elpd_diff + se_diff
    )) +
    geom_pointrange(shape = 21, fill = "white") +
    coord_flip() +
    geom_hline(yintercept = 0, colour = "blue", linetype = 2) +
    labs(
        x = NULL,
        y = "ELPD difference"
    ) +
    theme(axis.text.y = element_markdown())
```

## Compare estimates

Has changing alpha changed the results of our model?

``` r
my_coef_tab <-
    tibble(
        fit = model_list[c(1, 2, 3, 4, 5, 6)],
        model = names(model_list[c(1, 2, 3, 4, 5, 6)])
    ) %>%
    mutate(
        tidy = purrr::map(
            fit,
            tidy,
            effects = "fixed",
            robust = TRUE
        )
    ) %>%
    unnest(tidy) |>
    mutate(model_name = paste("&alpha; = ", model, sep = ""))
```

    ## Warning: There were 6 warnings in `mutate()`.
    ## The first warning was:
    ## ℹ In argument: `tidy = purrr::map(fit, tidy, effects = "fixed", robust = TRUE)`.
    ## Caused by warning in `tidy.brmsfit()`:
    ## ! some parameter names contain underscores: term naming may be unreliable!
    ## ℹ Run ]8;;x-r-run:dplyr::last_dplyr_warnings()dplyr::last_dplyr_warnings()]8;; to see the 5 remaining warnings.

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
p2 <-
    my_coef_tab %>%
    mutate(term = str_replace_all(term, lookup)) %>%
    mutate(term = as.factor(term)) %>%
    ggplot(aes(x = term, y = estimate, ymin = conf.low, ymax = conf.high)) +
    geom_pointrange(shape = 21, fill = "white", size = 0.25) +
    labs(x = "Parameters", y = "Estimate ± CI [95%]") +
    geom_hline(yintercept = 0, color = "blue") +
    coord_flip() +
    theme_bw() +
    facet_wrap(~model_name, nrow = 1) +
    theme(strip.text = element_markdown())
```

``` r
p2 / p1 + plot_layout(heights = c(1,1.5))
```

![](figures/27_testing-alpha-values-bbinom/unnamed-chunk-5-1.png)<!-- -->
