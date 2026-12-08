#!/usr/bin/env Rscript

library(qs2)
library(tidyverse)
library(ggplot2)
library(scales)
library(patchwork)
library(withr)
library(readr)
library(purrr)
library(assertthat)
library(forcats)
library(ggthemes)
library(future)
library(parameters)
library(fs)

# Path on minerva
pdfcrop_path <- "pdfcrop"

pdfcrop <- function(fname) {
    for (fn in fname) {
        system2(pdfcrop_path, args = fn)
    }
}

pdfcrop_inplace <- function(fname) {
    for (fn in fname) {
        temp_file_name <- tempfile(fileext = ".pdf")
        out_file_name <- str_replace(temp_file_name, rex(".pdf", end), "-crop.pdf")
        assert_that(
            out_file_name != temp_file_name
        )
        file_copy(fn, temp_file_name)
        on.exit(file_delete(temp_file_name))
        assert_that(system2(pdfcrop_path, args = temp_file_name) == 0)
        assert_that(
            file_exists(out_file_name),
            file_size(out_file_name) > 0
        )
        file_move(out_file_name, fn)
    }
}

with_cropped_pdf <- function(new, ...) {
    res <- with_pdf(new = new, ...)
    pdfcrop_inplace(new)
    # Make sure we return the same thing as with_pdf
    res
}

copy_ggplot <- function(p) unserialize(serialize(p, connection = NULL))

## Actually many plots in this directory
setwd("[PROJECT_DIR]/Figures/Figure 3")

sim_results_list <- qs_read("sim_full_summary_table.qs2") %>%
    split(.$summary_group)

sim_results <- sim_results_list$Main %>%
    mutate(n_samples = n_subjects * n_samples_per_subject)

## Make sure we have all the simulations we expect to have (currently
## we don't)
expected_n_main_sim_results <- sim_results %>%
    select(n_subjects:seed) %>%
    map(unique) %>%
    lengths() %>%
    prod()
if (is(try(assert_that(expected_n_main_sim_results == nrow(sim_results))), "try-error")) {
    warning("Continuing with incomplete simulation grid")
}

## How many sims take more than X time?
ref_times <- c(
    minute = 60,
    hour = 60 * 60,
    day = 60 * 60 * 24
)
colSums(outer(sim_results$FOMO_Run_Time_Seconds, ref_times, `<=`)) / (nrow(sim_results) + 198)


sim_param_names <- c(
    "n_subjects", "n_samples_per_subject", "n_label_domains", "fraction_mislabel",
    "fraction_anchor", "fraction_ghost", "n_samples"
)
assert_that(all(sim_param_names %in%  colnames(sim_results)))

sim_results <- sim_results %>%
    filter(valid_parameters)

## Runtime performance

sim_param_names_for_runtime <- setdiff(sim_param_names, "n_samples")
worst_case_runtimes_by_params <- map(sim_param_names, function(p) {
    runtime_by_param <- sim_results %>%
        drop_na(FOMO_Run_Time_Seconds) %>%
        summarise(
            .by = all_of(p),
            Med_Runtime = median(FOMO_Run_Time_Seconds, na.rm = TRUE),
            Q9_Runtime = quantile(FOMO_Run_Time_Seconds, 0.9, na.rm = TRUE),
            Q99_Runtime = quantile(FOMO_Run_Time_Seconds, 0.99, na.rm = TRUE),
            Q999_Runtime = quantile(FOMO_Run_Time_Seconds, 0.999, na.rm = TRUE),
            Q9999_Runtime = quantile(FOMO_Run_Time_Seconds, 0.9999, na.rm = TRUE),
            Max_Runtime = max(FOMO_Run_Time_Seconds, na.rm = TRUE)
        ) %>%
        arrange(pick(all_of(p)))
})
names(worst_case_runtimes_by_params) <- sim_param_names
worst_case_runtimes_by_params

params_of_interest <- c("n_subjects", "n_samples_per_subject", "fraction_mislabel")

ref_lines <- c(
    `1 minute` = 1/60,
    `1 hour` = 1,
    `1 day` = 24
) %>% enframe("name", "value") %>%
    mutate(name = fct_inorder(name))
ref_linetypes <- set_names(
    c("dotted", "dashed", "longdash"),
    nm = ref_lines$name
)

worst_case_runtime_plots <- map(worst_case_runtimes_by_params[params_of_interest], function(tab) {
    param_name <- colnames(tab)[1]
    tab$param <- tab[[param_name]]
    tab$use_label <- rep(c(TRUE, FALSE), length.out = nrow(tab))
    q_labels <- c(
        Med_Runtime = "Median",
        Q9_Runtime = "90th Percentile",
        Q99_Runtime = "99th Percentile",
        Q999_Runtime = "99.9th Percentile",
        Q9999_Runtime = "99.99th Percentile",
        Max_Runtime = "Maximum"
    )
    tab_long <- tab %>%
        pivot_longer(cols = ends_with("Runtime")) %>%
        mutate(Quantile = q_labels[name]) %>%
        filter(name %in% c("Med_Runtime", "Q99_Runtime"))
    ggplot(tab_long) +
        geom_hline(
            data = ref_lines,
            inherit.aes = FALSE,
            aes(
                yintercept = value,
                linetype = name
            )
        ) +
        scale_linetype_manual(
            values = ref_linetypes
        ) +
        aes(x = param, y = value / 3600, color = Quantile) +
        geom_line(alpha = 1/3) +
        geom_point(size = 1) +
        labs(x = param_name, y = "FOMO run time quantile, hours", linetype = "Reference runtime") +
        scale_y_log10() +
        scale_x_log10() +
        coord_fixed()
})

## Unify y-axes (log scale)
y_log_limits <- map(
  worst_case_runtime_plots,
  ~ range(unlist(map(ggplot_build(.x)$layout$panel_scales_y, ~.x$range$range)))
)
# Compute unified range in log10 space
common_log_limits <- range(unlist(y_log_limits))
# Convert back to original data scale
common_y_limits <- 10^common_log_limits
worst_case_runtime_plots <- map(
    worst_case_runtime_plots,
    ## Would prefer a coord_ function here, but patchwork wants
    ## identical scales
  ~ .x + scale_y_log10(limits = common_y_limits, breaks = 10^seq(-10, 10, by = 2))
)

p_runtime <- wrap_plots(
    worst_case_runtime_plots$n_subjects,
    worst_case_runtime_plots$n_samples_per_subject +
    expand_limits(x = c(1.75,11)),
    worst_case_runtime_plots$fraction_mislabel +
    expand_limits(x = 0.01)
) +
    plot_layout(
        nrow = 1,
        axis_titles = "collect",
        guides = "collect"
    ) +
    plot_annotation(
        tag_levels = "a"
    ) &
    theme(
        legend.position = "right",
        legend.box = "vertical"
    ) &
    labs(
        color = "Run time\nquantile",
        linetype = "Reference\nrun time"
    ) &
    guides(
        color = guide_legend(order = 1),
        linetype = guide_legend(reverse = TRUE, order = 2)
    )
for (i in 2:length(p_runtime)) {
    p_runtime[[i]] <- p_runtime[[i]] + theme(axis.title.y = element_blank())
}
with_cropped_pdf(
    "FOMO_runtime.pdf",
    width = 8,
    height = 6,
    print(p_runtime)
)
