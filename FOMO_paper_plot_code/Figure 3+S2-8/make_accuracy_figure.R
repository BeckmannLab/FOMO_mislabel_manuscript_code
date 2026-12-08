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
library(tune)
library(RColorBrewer)
library(forcats)
library(fs)
library(parameters)
library(writexl)
library(fomo)
library(future)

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

with_cropped_cairo_pdf <- function(new, ...) {
    res <- with_cairo_pdf(new = new, ...)
    pdfcrop_inplace(new)
    # Make sure we return the same thing as with_pdf
    res
}

copy_ggplot <- function(p) unserialize(serialize(p, connection = NULL))

setwd("[PROJECT_DIR]/Figures/Figure 3")

sim_results_list <- qs_read("sim_full_summary_table.qs2") %>%
    split(.$summary_group)

ablation_extra_results <- qs_read("sim_ablation_extra_table.qs2")
sim_results <- sim_results_list$Main %>%
    mutate(n_samples = n_subjects * n_samples_per_subject)

## Make sure we have all the simulations we expect to have (currently
## we don't since the last <200 are still running)
expected_n_main_sim_results <- sim_results %>%
    select(n_subjects:seed) %>%
    map(unique) %>%
    lengths() %>%
    prod()
d <- expected_n_main_sim_results - nrow(sim_results)
if (d > 0) {
    warning("Missing ", d, " simulations. Continuing with incomplete simulation grid")
}

sim_param_names <- c(
    "n_subjects", "n_samples_per_subject", "n_label_domains", "fraction_mislabel",
    "fraction_anchor", "fraction_ghost", "n_samples"
)
assert_that(all(sim_param_names %in%  colnames(sim_results)))

n_invalid <- sum(!sim_results$valid_parameters)

sim_results <- sim_results %>%
    filter(valid_parameters)

summary(sim_results$NSA_Sample)

# No label domains, ghosts, or anchors
sim_results_baseline <- sim_results %>%
    filter(
        fraction_ghost == 0,
        fraction_anchor == 0,
        n_label_domains == 1
    ) %>%
    arrange(n_samples_per_subject) %>%
    mutate(n_samples_per_subject_plot = fct_inorder(if_else(
        n_samples_per_subject > 5,
        "6–10",
        as.character(n_samples_per_subject)
    )))

sim_results_baseline_median <- sim_results_baseline %>%
    summarise(
        .by = c(fraction_mislabel, n_samples_per_subject_plot),
        across(
            c(starts_with("NSA_"), FOMO_Run_Time_Seconds),
            \(x) median(x, na.rm = TRUE)
        )
    )

## Numbers for the paper
sim_results_baseline_median %>%
    filter(
        ## I love floating point math
        fraction_mislabel <= 0.2001,
        n_samples_per_subject_plot != "2"
    ) %>%
    arrange(NSA_Sample)

sim_results_baseline_median %>%
    filter(
        ## I love floating point math
        fraction_mislabel <= 0.2001,
        n_samples_per_subject_plot == "2"
    ) %>%
    arrange(NSA_Sample)

sim_results_baseline_median %>%
    filter(
        ## I love floating point math
        near(fraction_mislabel, 0.4)
    ) %>%
    arrange(n_samples_per_subject_plot)

sim_results_baseline_median %>%
    filter(
        ## I love floating point math
        near(fraction_mislabel, 0.4),
        n_samples_per_subject_plot == "2"
    ) %>%
    arrange(NSA_Sample)

no_correction_baseline <- tibble(
    fraction_mislabel = range(c(0, sim_results$fraction_mislabel)),
    NSA_Sample = 0,
    NSA_Sample_Ambig = 0,
    NSA_Subject = 0,
    NSA_Subject_Ambig = 0,
    FOMO_Run_Time_Seconds = 0
)

custom_boxplot_quantiles <- function(x, probs = c(0.00, 0.25, 0.5, 0.75, 1), ...) {
    assert_that(length(probs) == 5)
    res <- quantile(x = x, probs = probs, ...)
    names(res) <- c("ymin", "lower", "middle", "upper", "ymax")
    return(bind_rows(res))
}

## Custom probs defaults
geom_tufteboxplot_custom <- function(..., probs = c(0.05, 0.25, 0.5, 0.75, 0.95)) {
    geom_tufteboxplot(
        ...,
        probs = probs
    )
}

## Gray bands to clarify grouping of position-offset boxplots
gray_band_pos <- sort(unique(sim_results_baseline$fraction_mislabel))
gray_band_pos <- c(0, gray_band_pos[rep(c(FALSE,TRUE), length.out = length(gray_band_pos)) | gray_band_pos > 0.2])
gray_band_width <- min(diff(sort(unique(sim_results_baseline$fraction_mislabel))))
gray_band_x_table <- tibble(
    fraction_mislabel = gray_band_pos,
    xmin = fraction_mislabel - gray_band_width / 2,
    xmax = fraction_mislabel + gray_band_width / 2
)

{
    fig3a <- ggplot(sim_results_baseline) +
        aes(
            x = fraction_mislabel,
            y = NSA_Subject,
            color = factor(n_samples_per_subject_plot),
            group = factor(n_samples_per_subject_plot)
        ) +
        geom_rect(
            data = gray_band_x_table,
            aes(
                xmin = xmin,
                xmax = xmax,
                ymin = -Inf,
                ymax = Inf
            ),
            inherit.aes = FALSE,
            alpha = 0.1,
            fill = "gray60",
            color = NA
        ) +
        geom_line(
            data = no_correction_baseline,
            aes(color = NULL, group = NULL),
            linetype = "dotted",
            color = "black"
        ) +
        ## geom_label(
        ##     data = no_correction_baseline_text,
        ##     aes(label = text, color = NULL, group = NULL),
        ##     hjust = 0.5,
        ##     vjust = 0.5,
        ##     show.legend = FALSE
        ## ) +
        geom_line(
            data = sim_results_baseline_median,
            aes(group = factor(n_samples_per_subject_plot)),
            alpha = 0.3,
            position = position_dodge(width = 0.015)
        ) +
        geom_tufteboxplot_custom(
            aes(group = interaction(n_samples_per_subject_plot, fraction_mislabel)),
            median.type = "line",
            outlier.colour = NA,
            fill = NA,
            hoffset = 0,
            width = 4,
            size = 0.2,
            position = position_dodge(width = 0.015)
        ) +
        labs(
            x = "Fraction of samples mislabeled",
            y = "Net individual accuracy",
            color = "Mean Samples\nper individual\n(panels a & b)"
        ) +
        scale_y_continuous(labels = percent) +
        ## scale_x_continuous(
        ##     breaks = c(0, unique(sim_results_baseline$fraction_mislabel)),
        ##     minor_breaks = NULL
        ## ) +
        coord_cartesian(
            xlim = range(0, sim_results_baseline$fraction_mislabel),
            ylim = c(0,1)
        ) +
        # scale_color_brewer(palette = "Set1") +
        # scale_fill_brewer(palette = "Set1") +
        scale_color_hue() +
        scale_fill_hue() +
        theme(
            legend.position = "inside",
            legend.position.inside = c(0.05, 0.05),
            legend.justification = c(0, 0) # ,
            # legend.background = element_rect(color = "black", linewidth = 0.25)
        )
    fig3a
    fig3b <- copy_ggplot(fig3a) +
        aes(y = NSA_Sample) +
        ylab("Net sample accuracy")
    fig3b
    label_domain_plot_data <- sim_results %>%
        filter(
            fraction_ghost == 0,
            fraction_anchor == 0,
            n_label_domains %in% c(1, 3, 10)
        )
    label_domain_plot_data_median <- label_domain_plot_data %>%
        summarise(
            .by = c(fraction_mislabel, n_label_domains),
            across(
                starts_with("NSA_"),
                \(x) median(x, na.rm = TRUE)
            )
        )
    fig3c <- ggplot(label_domain_plot_data) +
        aes(
            x = fraction_mislabel,
            y = NSA_Sample,
            color = factor(n_label_domains),
            group = factor(n_label_domains)
        ) +
        geom_rect(
            data = gray_band_x_table,
            aes(
                xmin = xmin,
                xmax = xmax,
                ymin = -Inf,
                ymax = Inf
            ),
            inherit.aes = FALSE,
            alpha = 0.1,
            fill = "gray60",
            color = NA
        ) +
        geom_line(
            data = no_correction_baseline,
            aes(color = NULL, group = NULL),
            linetype = "dotted",
            color = "black"
        ) +
        geom_line(
            data = label_domain_plot_data_median,
            aes(group = factor(n_label_domains)),
            alpha = 0.3,
            position = position_dodge(width = 0.015)
        ) +
        geom_tufteboxplot_custom(
            aes(group = interaction(n_label_domains, fraction_mislabel)),
            median.type = "line",
            outlier.colour = NA,
            fill = NA,
            hoffset = 0,
            width = 4,
            size = 0.2,
            position = position_dodge(width = 0.015)
        ) +
        labs(
            x = "Fraction of samples mislabeled",
            y = "Net sample accuracy",
            color = "Label domains\n(panel c)"
        ) +
        scale_y_continuous(
            labels = percent,
            breaks = seq(0, 1, length.out = 5)
        ) +
        coord_cartesian(
            xlim = range(0, label_domain_plot_data$fraction_mislabel),
            ylim = c(0,1)
        ) +
        scale_color_brewer(palette = "Dark2") +
        scale_fill_brewer(palette = "Dark2") +
        theme(
            legend.position = "inside",
            legend.position.inside = c(0.05, 0.05),
            legend.justification = c(0, 0) # ,
            # legend.background = element_rect(color = "black", linewidth = 0.25)
        )
    fig3c
    TODO <- grid::textGrob(
        "TODO",
        gp = grid::gpar(
            fontsize = 72,
            col = "red"
        )
    )

    figure3 <- (fig3a + fig3b + fig3c + guide_area()) +
        plot_annotation(tag_levels = "a") +
        plot_layout(
            ncol = 2,
            ## axes = "collect_x",
            guides = "collect"
        ) &
        theme(
            legend.box = "vertical",
            legend.direction = "vertical"
        )
    figure3
    with_cropped_cairo_pdf(
        "Figure3_FOMO_accuracy.pdf",
        width = 8,
        height = 8,
        print(figure3)
    )
}

# Numbers for paper text
sim_results_baseline %>%
    group_by(fraction_mislabel) %>%
    summarise(NSA_Sample = median(NSA_Sample, na.rm = TRUE))

sim_results %>%
    filter(
        n_label_domains %in% c(1, 3, 10),
        fraction_anchor == 0,
        fraction_ghost == 0,
        fraction_mislabel == 0.4
    ) %>%
    group_by(n_label_domains) %>%
    summarise(NSA_Sample = median(NSA_Sample, na.rm = TRUE))

## Accuracy by each parameter
{
    get_default_x_limits <- function(x) {
        p_blank <- ggplot(tibble(x = x), aes(x = x)) +
            geom_blank()
        ggplot_build(p_blank)$layout$panel_params[[1]]$x.range
    }
    params_to_plot <- sim_param_names %>%
        setdiff("n_samples")
    nsa_by_param_sim_results <- sim_results %>%
        mutate(across(
            c("seed", "n_label_domains"),
            factor
        ))
    nsa_by_param_plot_base <- ggplot(nsa_by_param_sim_results) +
        aes(
            y = NSA_Sample,
            x = n_samples_per_subject,
            group = factor(n_samples_per_subject)
        ) +
        geom_tufteboxplot_custom(
            median.type = "line",
            outlier.colour = NA,
            fill = NA,
            hoffset = 0,
            width = 4,
            size = 0.5
        ) +
        labs(y = "Net sample accuracy")##  +
        ## theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
    nsa_by_param_plots <- list()
    for (i in params_to_plot) {
        xlab <- str_replace(i, "subject", "individual")
        p <- nsa_by_param_plot_base +
            aes(
                x = !!sym(i),
                group = factor(!!sym(i))
            ) +
            coord_cartesian(
                xlim = get_default_x_limits(nsa_by_param_plot_base$data[[i]]),
                ylim = c(0,1),
                expand = c(left = FALSE, right = FALSE)
            ) +
            labs(x = xlab)
        if (is.numeric(nsa_by_param_plot_base$data[[i]])) {
            ## Use per-boxplot breaks if appropriate
            i_unique <- sort(unique(nsa_by_param_plot_base$data[[i]]))
            i_diff <- diff(sort(i_unique))
            if (diff(range(i_diff)) <= sqrt(.Machine$double.eps)) {
                manual_breaks <- i_unique
                p <- p + scale_x_continuous(
                    breaks = manual_breaks,
                    minor_breaks = NULL
                )
            }
        }
        nsa_by_param_plots[[i]] <- p
    }
    ## Log10 scales for n_subjects
    nsa_by_param_plots$n_subjects <- nsa_by_param_plots$n_subjects +
        scale_x_log10(
            breaks = 10^(0:10),
            minor_breaks = outer(c(25, 50), 0:10, \(x,y) x * 10^y)
        ) +
        coord_cartesian(
            xlim = 10^get_default_x_limits(log10(nsa_by_param_plot_base$data$n_subjects)),
            ylim = c(0,1),
            expand = c(left = FALSE, right = FALSE)
        )
    ## Remove axis titles between plots
    y_axes_to_remove <- which(seq_along(nsa_by_param_plots) %% 2 != 1)
    for (i in y_axes_to_remove) {
        nsa_by_param_plots[[i]] <- nsa_by_param_plots[[i]] +
            theme(axis.title.y = element_blank())
        ## This just removes the title, the axes are removed below
    }
    nsa_by_param_full_plot <- wrap_plots(nsa_by_param_plots) +
        plot_layout(
            ncol = 2,
            axes = "collect",
            axis_titles = "keep"
        ) +
        plot_annotation(tag_levels = "a")
    with_cropped_cairo_pdf(
        "NSA_by_parameters.pdf",
        width = 5,
        height = 8,
        print(nsa_by_param_full_plot)
    )
}

## Relabeled by
relabeled_by_plot_data <- sim_results %>%
    mutate(
        Fraction_Global = Relabeled_By_Global / Relabeled_Total,
        Fraction_Majority = Relabeled_By_Majority / Relabeled_Total,
        Fraction_Local = Relabeled_By_Local / Relabeled_Total
    ) %>%
    select(
        sim_name,
        any_of(sim_param_names),
        starts_with("Fraction_", ignore.case = FALSE)
    )
param_fraction_tests <- expand_grid(
    param = intersect(sim_param_names, colnames(sim_results)),
    fractions = c("Fraction_Global", "Fraction_Majority", "Fraction_Local")
) %>%
    mutate(TEST = bind_rows(map2(
        as.list(relabeled_by_plot_data)[param],
        as.list(relabeled_by_plot_data)[fractions],
        \(x,y) model_parameters(cor.test(x,y, method = "spearman"))
    ))) %>%
    unnest(where(is.data.frame)) %>%
    select(-Parameter1, -Parameter2)
param_fraction_tests %>%
    arrange(p, desc(abs(rho))) %>%
    filter(param != "n_samples") %>%
    print(n = Inf)

{
    relabeled_by_heatmap_data <- relabeled_by_plot_data %>%
        summarise(
            .by = c(fraction_mislabel, n_subjects),
            across(
                starts_with("Fraction_", ignore.case = FALSE),
                \(x) mean(x, na.rm = TRUE)
            )
        ) %>%
        pivot_longer(
            starts_with("Fraction_", ignore.case = FALSE),
            names_to = "Solver",
            values_to = "Mean_Fraction"
        ) %>%
        arrange(fraction_mislabel) %>%
        mutate(
            Solver = factor(
                str_remove(Solver, "Fraction_"),
                levels = c("Global", "Majority", "Local")),
            mislabel_percent_label = fct_inorder(label_percent()(fraction_mislabel))
        )
    relabeled_by_heatmap <- ggplot(relabeled_by_heatmap_data) +
        facet_wrap("Solver") +
        aes(
            x = factor(n_subjects),
            y = mislabel_percent_label,
            fill = Mean_Fraction
        ) +
        geom_tile() +
        coord_fixed() +
        scale_fill_distiller(
            palette = "Blues",
            direction = 1,
            limits = c(0,1),
            labels = label_percent()
        ) +
        labs(
            x = "Number of individuals",
            y = "Mislabeled fraction",
            fill = "Mean fraction relabeled by solver"
        ) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom"
        ) +
        guides(fill = guide_colorbar(barwidth = unit(5, "cm")))
    relabeled_by_heatmap
    with_cropped_cairo_pdf(
        "Relabeled_By_Heatmap.pdf",
        width = 8,
        height = 6.5,
        print(relabeled_by_heatmap)
    )
}

## Ablation
{
    sim_results_list$Ablation %>%
        select(any_of(sim_param_names), starts_with("use_")) %>%
        map(. %>% unique %>% sort)
    ablation_plot_data <- sim_results_list$Ablation %>%
        drop_na(NSA_Sample) %>%
        mutate(
            Solvers_Used = str_c(
                if_else(use_global, "G", ""),
                if_else(use_majority, "M", ""),
                if_else(use_local, "L", "")
            ) %>%
                factor(levels = c(
                    "GML",
                    "GM", "GL", "ML",
                    "G", "M", "L"
                ))
        )
    ## Filter to only simulations that have run on all solver sets
    ablation_plot_data_full <- ablation_plot_data %>%
        group_by(pick(n_subjects:seed)) %>%
        filter(n() == 7) %>%
        ungroup() %>%
        mutate(
            subset_facet = str_c(min(n_subjects), " <= n_subjects <= ", max(n_subjects))
        )
    ablation_plot_data_small <- ablation_plot_data_full %>%
        filter(n_subjects <= 100) %>%
        mutate(
            subset_facet = str_c(min(n_subjects), " <= n_subjects <= ", max(n_subjects))
        )
    ablation_plot_data <- bind_rows(
        ablation_plot_data_full,
        ablation_plot_data_small
    ) %>%
        mutate(subset_facet = fct_inorder(subset_facet))
    ablation_plot_data_median <- ablation_plot_data %>%
        summarise(
            .by = c(fraction_mislabel, Solvers_Used, subset_facet),
            across(
                starts_with("NSA_"),
                \(x) median(x, na.rm = TRUE)
            )
        )
    ## Color theory: single solvers are primary colors, 2-solver
    ## ensembles are secondary colors
    solver_set_colors <- c(
        GML = "black",
        muted(c(
            G = "green",
            M = "red",
            L = "blue",
            GM = "yellow",
            GL = "cyan",
            ML = "magenta"
        ), l = 70)
    )
    ## solver_set_colors[2:7] <- brewer_pal(palette = "Set1")(6)[c(1,3,2,6,5,4)]
    dodge_width <- 0.005
    ablation_plot <- ggplot(ablation_plot_data) +
        facet_wrap(
            "subset_facet",
            labeller = as_labeller(\(x) str_replace_all(x, "<=", "\u2264"))
        ) +
        aes(
            x = fraction_mislabel,
            y = NSA_Sample,
            color = Solvers_Used,
            group = Solvers_Used
        ) +
        geom_rect(
            data = gray_band_x_table,
            aes(
                xmin = xmin,
                xmax = xmax,
                ymin = -Inf,
                ymax = Inf
            ),
            inherit.aes = FALSE,
            alpha = 0.1,
            fill = "gray60",
            color = NA
        ) +
        geom_line(
            data = no_correction_baseline,
            aes(color = NULL, group = NULL),
            linetype = "dotted",
            color = "black"
        ) +
        geom_line(
            data = ablation_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 1,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)            
        ) +
        geom_line(
            data = ablation_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 0.5,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_line(
            data = ablation_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 0.25,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_line(
            data = ablation_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 0.125,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_point(
            data = ablation_plot_data_median,
            position = position_dodge(width = dodge_width)            
        ) +
        ## geom_tufteboxplot_custom(
        ##     aes(group = interaction(Solvers_Used, fraction_mislabel)),
        ##     median.type = "line",
        ##     outlier.colour = NA,
        ##     fill = NA,
        ##     hoffset = 0,
        ##     width = 4,
        ##     size = 0.2,
        ##     position = position_dodge(width = dodge_width)
        ## ) +
        labs(
            x = "Fraction of samples mislabeled",
            y = "Net sample accuracy (median)",
            color = "Solvers used"
        ) +
        scale_y_continuous(
            labels = percent,
            breaks = seq(0, 1, length.out = 5)
        ) +
        coord_fixed(
            xlim = range(0, ablation_plot_data$fraction_mislabel),
            ylim = c(0,1),
            ratio = 0.5
        ) +        
        scale_color_manual(values = solver_set_colors) +
        scale_fill_manual(values = solver_set_colors) +
        theme(
            legend.position = "right"## ,
            ## legend.position.inside = c(0.95, 0.075),
            ## legend.justification = c(1, 0) # ,
            # legend.background = element_rect(color = "black", linewidth = 0.25)
        )
    with_cropped_cairo_pdf(
        "FOMO_ablation.pdf",
        width = 8,
        height = 4,
        {
            print(ablation_plot)
            ## print(ablation_plot +
            ##       aes(y = NSA_Sample_Ambig) +
            ##       ylab("Net sample accuracy (ambig, median)") +
            ##       coord_cartesian(
            ##           xlim = range(0, ablation_plot_data$fraction_mislabel),
            ##           ylim = c(0.9,1)
            ##       )
            ##       )
        }
    )
    ablation_full_runtime <- ablation_plot_data_full %>%
        filter(Solvers_Used == "GML") %>%
        select(
            any_of(sim_param_names),
            seed,
            GML_Run_Time_Seconds = FOMO_Run_Time_Seconds
        )
    ablation_local_runtime <- ablation_plot_data_full %>%
        filter(Solvers_Used == "L") %>%
        select(
            any_of(sim_param_names),
            seed,
            L_Run_Time_Seconds = FOMO_Run_Time_Seconds
        )
    ablation_run_time_table <- inner_join(
        ablation_full_runtime,
        ablation_local_runtime,
        relationship = "one-to-one"
    ) %>%
        mutate(
            Speedup = GML_Run_Time_Seconds / L_Run_Time_Seconds
        )        
    ## Ablation extra
    ablation_extra_plot_data <- ablation_extra_results %>%
        mutate(
            Solvers_Used = str_c(
                if_else(use_global, "G", ""),
                if_else(use_majority, "M", ""),
                if_else(use_local, "L", "")
            ) %>%
                factor(levels = c(
                    "GML",
                    "GM", "GL", "ML",
                    "G", "M", "L"
                ))
        ) %>%
        ## Filter to only simulations that have run on all solver sets
        group_by(pick(n_subjects:seed)) %>%
        filter(n() == 21) %>%
        ungroup() %>%
        filter(
            Component_Size_Limit == Inf |
            (Component_Size_Limit == 100 & n_subjects <= 100)
        )
    ablation_extra_plot_data_median <- ablation_extra_plot_data %>%
        summarise(
            .by = c(fraction_mislabel, Solvers_Used, Component_Size_Limit),
            across(
                starts_with("NSA_"),
                \(x) median(x, na.rm = TRUE)
            )
        )
    ablation_extra_plot <- ggplot(ablation_extra_plot_data) +
        aes(
            x = fraction_mislabel,
            y = NSA_Sample,
            color = Solvers_Used,
            group = Solvers_Used
        ) +
        facet_wrap("Component_Size_Limit", ncol = 1) +
        geom_rect(
            data = gray_band_x_table,
            aes(
                xmin = xmin,
                xmax = xmax,
                ymin = -Inf,
                ymax = Inf
            ),
            inherit.aes = FALSE,
            alpha = 0.1,
            fill = "gray60",
            color = NA
        ) +
        geom_line(
            data = no_correction_baseline,
            aes(color = NULL, group = NULL),
            linetype = "dotted",
            color = "black"
        ) +
        geom_line(
            data = ablation_extra_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 1,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)            
        ) +
        geom_line(
            data = ablation_extra_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 0.5,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_line(
            data = ablation_extra_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 0.25,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_line(
            data = ablation_extra_plot_data_median,
            aes(group = factor(Solvers_Used)),
            alpha = 0.125,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_point(
            data = ablation_extra_plot_data_median,
            position = position_dodge(width = dodge_width)            
        ) +
        ## geom_tufteboxplot_custom(
        ##     aes(group = interaction(Solvers_Used, fraction_mislabel)),
        ##     median.type = "line",
        ##     outlier.colour = NA,
        ##     fill = NA,
        ##     hoffset = 0,
        ##     width = 4,
        ##     size = 0.2,
        ##     position = position_dodge(width = dodge_width)
        ## ) +
        labs(
            x = "Fraction of samples mislabeled",
            y = "Net sample accuracy (median)",
            color = "Solvers used"
        ) +
        scale_y_continuous(
            labels = percent,
            breaks = seq(0, 1, length.out = 5)
        ) +
        coord_cartesian(
            xlim = range(0, ablation_extra_plot_data$fraction_mislabel),
            ylim = c(0,1)
        ) +        
        scale_color_manual(values = solver_set_colors) +
        scale_fill_manual(values = solver_set_colors)##  +
        ## theme(
        ##     legend.position = "inside",
        ##     legend.position.inside = c(0.95, 0.075),
        ##     legend.justification = c(1, 0) # ,
        ##     # legend.background = element_rect(color = "black", linewidth = 0.25)
        ## )
    with_cropped_cairo_pdf(
        "FOMO_ablation_comp_size.pdf",
        width = 4,
        height = 4,
        {
            print(ablation_extra_plot)
            print(ablation_extra_plot +
                  aes(y = NSA_Sample_Ambig) +
                  ylab("Net sample accuracy (ambig, median)")
                  )
        }
    )
}

ablation_run_time_table %>%
    filter(fraction_mislabel == 0.4, n_subjects == 10000) %>%
    pull(Speedup) %>%
    summary()

ablation_run_time_table %>%
    summarise(
        .by = n_subjects,
        Median_Speedup = median(Speedup)
    ) %>%
    arrange(n_subjects)
ablation_run_time_table %>%
    summarise(
        .by = fraction_mislabel,
        Median_Speedup = median(Speedup)
    ) %>%
    arrange(fraction_mislabel)

## Penalty
{
    sim_results_list$Penalty %>%
        select(any_of(sim_param_names), contains("penalty")) %>%
        map(. %>% unique %>% sort)
    default_del_penalty <- eval(as.list(args(fomo::solveGlobalSearch))$deletion_penalty)
    penalty_plot_data <- sim_results_list$Penalty %>%
        drop_na(NSA_Sample) %>%
        ## Prepare for fct_inorder
        arrange(global_deletion_penalty) %>%
        mutate(
            Penalty_Level = sign(global_deletion_penalty - default_del_penalty) %>%
                recode_values(
                    -1 ~ "Low",
                    0 ~ "Default",
                    1 ~ "High"
                ),
            Penalty_String = str_c(
                Penalty_Level, " (ghost = ", global_ghost_penalty, ", deletion = ", global_deletion_penalty, ")"
            ) %>% fct_inorder()
        )
    penalty_plot_data_median <- penalty_plot_data %>%
        summarise(
            .by = c(fraction_mislabel, Penalty_Level, Penalty_String),
            across(
                starts_with("NSA_"),
                \(x) median(x, na.rm = TRUE)
            )
        )
    dodge_width <- 0.01
    penalty_plot <- ggplot(penalty_plot_data) +
        aes(
            x = fraction_mislabel,
            y = NSA_Sample,
            color = Penalty_String,
            group = Penalty_String
        ) +
        geom_rect(
            data = gray_band_x_table,
            aes(
                xmin = xmin,
                xmax = xmax,
                ymin = -Inf,
                ymax = Inf
            ),
            inherit.aes = FALSE,
            alpha = 0.1,
            fill = "gray60",
            color = NA
        ) +
        geom_line(
            data = no_correction_baseline,
            aes(color = NULL, group = NULL),
            linetype = "dotted",
            color = "black"
        ) +
        geom_line(
            data = penalty_plot_data_median,
            aes(group = Penalty_String),
            alpha = 1,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_line(
            data = penalty_plot_data_median,
            aes(group = Penalty_String),
            alpha = 0.5,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_line(
            data = penalty_plot_data_median,
            aes(group = Penalty_String),
            alpha = 0.25,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_line(
            data = penalty_plot_data_median,
            aes(group = Penalty_String),
            alpha = 0.125,
            ## linetype = "dotted",
            position = position_dodge(width = dodge_width)
        ) +
        geom_point(
            data = penalty_plot_data_median,
            position = position_dodge(width = dodge_width)
        ) +
        ## geom_tufteboxplot_custom(
        ##     aes(group = interaction(Penalty_Level, fraction_mislabel)),
        ##     median.type = "line",
        ##     outlier.colour = NA,
        ##     fill = NA,
        ##     hoffset = 0,
        ##     width = 4,
        ##     size = 0.2,
        ##     position = position_dodge(width = dodge_width)
        ## ) +
        labs(
            x = "Fraction of samples mislabeled",
            y = "Net sample accuracy (median)",
            color = "Penalty level"
        ) +
        scale_y_continuous(
            labels = percent,
            breaks = seq(0, 1, length.out = 5)
        ) +
        coord_cartesian(
            xlim = range(0, penalty_plot_data$fraction_mislabel),
            ylim = c(0,1)
        ) +        
        theme(
            legend.position = "inside",
            legend.position.inside = c(0.05, 0.05),
            legend.justification = c(0, 0) # ,
            # legend.background = element_rect(color = "black", linewidth = 0.25)
        )
    with_cropped_cairo_pdf(
        "FOMO_penalty.pdf",
        width = 4,
        height = 4,
        print(penalty_plot)
    )
}

## DRAMS

## First verify our claim that NSA and NILA are equivalent
with(sim_results_list$DRAMS, assert_that(
    all(NSA_Sample == NSA_Subject),
    all(DRAMS_NSA_Sample == DRAMS_NSA_Subject)
))

sim_results_list$DRAMS %>%
    filter(
        n_samples_per_subject >= 3,
        mislabel_model == "FOMO") %$%
    table(
        FOMO_Better = sign(NSA_Sample - DRAMS_NSA_Sample),
        Both_Perfect = NSA_Sample == 1 & DRAMS_NSA_Sample == 1
    ) %>%
    addmargins()

## Medan of differences
sim_results_list$DRAMS %>%
    filter(
        n_samples_per_subject >= 3,
        mislabel_model == "FOMO"## ,
        ## NSA_Sample != DRAMS_NSA_Sample
    ) %>%
    transmute(
        NSA_Diff = NSA_Sample - DRAMS_NSA_Sample
    ) %>%
    pull(NSA_Diff) %>%
    summary()

## Difference of medians
sim_results_list$DRAMS %>%
    filter(
        n_samples_per_subject >= 3,
        mislabel_model == "FOMO"## ,
        ## NSA_Sample != DRAMS_NSA_Sample
    ) %>%
    summarise(
        NSA_Sample = mean(NSA_Sample),
        DRAMS_NSA_Sample = mean(DRAMS_NSA_Sample)
    ) %>%
    mutate(
        NSA_Diff = NSA_Sample - DRAMS_NSA_Sample
    )

x <- sim_results_list$DRAMS %>%
    filter(
        n_samples_per_subject >= 3,
        mislabel_model == "FOMO"## ,
        ## NSA_Sample != DRAMS_NSA_Sample
    ) %>%
    mutate(
        NSA_Diff = NSA_Sample - DRAMS_NSA_Sample
    ) %>%
    arrange(NSA_Diff)

## All sims where either DRAMS or FOMO is imperfect
drams_results_imperfect <- sim_results_list$DRAMS %>%
    filter(
        NSA_Sample < 1 | DRAMS_NSA_Sample < 1
    )

drams_hist <- ggplot(drams_results_imperfect) +
    aes(
        x = NSA_Sample - DRAMS_NSA_Sample,
        group = fraction_mislabel,
        fill = fraction_mislabel
    ) +
    geom_histogram(binwidth = 0.01) +
    labs(x = expression(NSA[FOMO] - NSA[DRAMS]))
drams_hist

with_seed(1986, {
    drams_results_plot_data <- sim_results_list$DRAMS %>%
        filter(
            mislabel_model == "FOMO",
            n_label_domains > 2
        ) %>%
        arrange(fraction_mislabel) %>%
        mutate(
            mislabel_percent_label = str_c(label_percent()(fraction_mislabel), " mislabeling") %>%
                fct_inorder(),
            Better_NSA = case_when(
                NSA_Sample > DRAMS_NSA_Sample ~ "FOMO",
                NSA_Sample < DRAMS_NSA_Sample ~ "DRAMS",
                .default = "Tied"
            ) %>% factor(levels = c("FOMO", "DRAMS", "Tied"))
        ) %>%
        ## Shuffle to make sure color overplotting is random
        slice_sample(prop = 1)
    drams_results_non_jitter <- drams_results_plot_data %>%
        filter(NSA_Sample < 1)
    drams_results_jitter_x <- drams_results_plot_data %>%
        filter(NSA_Sample == 1, DRAMS_NSA_Sample < 1)
    drams_results_jitter_both <- drams_results_plot_data %>%
        filter(NSA_Sample == 1, DRAMS_NSA_Sample == 1)
    plot_colors <- brewer_pal(palette = "Set1")(4)[c(2,1,4)]
    names(plot_colors) <- c("FOMO", "DRAMS", "Tied")
    drams_scatter <- ggplot() +
        aes(x = NSA_Sample, y = DRAMS_NSA_Sample, color = Better_NSA) +
        aes(color = factor(n_label_domains)) +
        geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dotted", alpha = 0.5) +
        geom_point(
            data = drams_results_non_jitter,
            size = 0.3
        ) +
        geom_point(
            data = drams_results_jitter_x,
            size = 0.3,
            position = position_jitter(width = 0.01, height = 0.000, seed = 1986)
        ) +
        geom_point(
            data = drams_results_jitter_both,
            size = 0.3,
            position = position_jitter(width = 0.01, height = 0.01, seed = 1987)
        ) +
        coord_obs_pred(xlim = c(0,1), ylim = c(0,1)) +
        ## scale_color_manual(values = plot_colors) +
        ## scale_color_brewer(palette = "Set1", direction = -1) +
        labs(
            x = "FOMO Net sample accuracy",
            y = "DRAMS Net sample accuracy",
            color = "Samples (and label domains) per individual"
        ) +
        scale_color_hue() +
        expand_limits(x = c(0,1), y = c(0,1)) +
        facet_wrap(
            "mislabel_percent_label",
            ncol = 4
        ) +
        theme(
            legend.position = "bottom",
            legend.title.position = "top"
        ) +
        ## Make points bigger in legend
        guides(color = guide_legend(override.aes = list(size = 2))) +
        theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1))
    drams_scatter
    with_cropped_cairo_pdf(
        "FOMO_vs_DRAMS_scatter.pdf",
        width = 8,
        height = 6.5,
        print(drams_scatter)
    )
    drams_results_boxplot_data <- bind_rows(
        drams_results_plot_data %>%
        mutate(Method = "DRAMS", NSA = DRAMS_NSA_Sample),
        drams_results_plot_data %>%
        mutate(Method = "FOMO", NSA = NSA_Sample)
    ) %>%
        mutate(n_label_domains_text = str_c(n_samples_per_subject, " samples (and LDs) per individual"))
    drams_results_boxplot_medians <- drams_results_boxplot_data %>%
        summarise(
            .by = c(Method, fraction_mislabel, n_label_domains_text),
            NSA = median(NSA)
        )
    drams_no_correction_baseline <- tibble(
        fraction_mislabel = range(drams_results_boxplot_data$fraction_mislabel),
        NSA = 0
    )
    drams_boxplot <- ggplot(drams_results_boxplot_data) +
        aes(
            x = fraction_mislabel,
            y = NSA,
            color = Method,
            group = Method
        ) +
        geom_line(
            data = drams_no_correction_baseline,
            aes(color = NULL, group = NULL),
            linetype = "dotted",
            color = "black"
        ) +
        geom_line(
            data = drams_results_boxplot_medians,
            alpha = 0.3,
            position = position_dodge(width = 0.02)
        ) +
        geom_tufteboxplot_custom(
            aes(group = interaction(Method, fraction_mislabel)),
            median.type = "line",
            outlier.colour = NA,
            fill = NA,
            hoffset = 0,
            width = 2,
            size = 0.75,
            position = position_dodge(width = 0.02)
        ) +
        facet_wrap("n_label_domains_text") +
        coord_cartesian(xlim = range(drams_results_boxplot_data$fraction_mislabel)) +
        expand_limits(y = c(0,1)) +
        theme(legend.position = "bottom") +
        ## scale_x_continuous(labels = label_percent()) +
        scale_y_continuous(labels = label_percent()) +
        labs(x = "Fraction of samples mislabeled", y = "Net sample accuracy", color = "Method")
    drams_boxplot
    with_cropped_cairo_pdf(
        "FOMO_vs_DRAMS_boxplot.pdf",
        width = 5,
        height = 4,
        print(drams_boxplot)
    )
})

## Output tables
sim_results_tables <- sim_results_list %>%
    map(function (x) {
        x %>%
            rename(Simulation_Group = summary_group) %>%
            ## Rename subject to individual
            rename_all(\(x) str_replace_all(x, "subject", "individual")) %>%
            ## Filter out some unused sims
            filter(n_individuals >= 10) %>%
            ## Remove filenames
            select(-contains("summary")) %>%
            ## Remove empty columns
            select(where(\(x) !all(is.na(x)))) %>%
            ## Discard the "DRAMS" mislabel model rows
            filter(mislabel_model == "FOMO") %>%
            select(-mislabel_model) %>%
            ## Sort appropriately
            arrange(pick(n_individuals:seed, starts_with("use_"), ends_with("_penalty"))) %>%
            ## Replace NaN with NA
            mutate(across(where(is.numeric), \(x) if_else(is.finite(x), x, NA)))
    })

for (i in names(sim_results_tables)) {
    write_csv(sim_results_tables[[i]], str_c("Supplementary_Data_XX_", i, "_Simulation_Results.csv.gz"))
}

ablation_extra_table <- ablation_extra_results %>%
            rename(Simulation_Group = summary_group) %>%
            ## Rename subject to individual
            rename_all(\(x) str_replace_all(x, "subject", "individual")) %>%
            ## Filter out some unused sims
            filter(n_individuals >= 10) %>%
            ## Remove filenames
            select(-contains("summary")) %>%
            ## Remove empty columns
            select(where(\(x) !all(is.na(x)))) %>%
            ## Sort appropriately
            arrange(pick(n_individuals:seed, starts_with("use_"), ends_with("_penalty"))) %>%
            ## Replace NaN with NA
            mutate(across(where(is.numeric), \(x) if_else(is.finite(x), x, NA)))

write_csv(ablation_extra_results, "Supplementary_Data_XX_Ablation_Simulation_Extra_Results.csv.gz")

write_csv(relabeled_by_heatmap_data, "Supplementary_Data_XX_Relabeled_By_Heatmap_Data.csv.gz")
