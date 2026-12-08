library(rlang)
library(dplyr)
library(tidyr)
library(glue)
library(fs)
library(withr)
library(assertthat)
library(stringr)
library(rex)
library(rctutils)
library(fomo)
library(R.utils)
library(purrr)
library(qs2)
library(BiocParallel)

library(future)
library(furrr)
library(future.batchtools)
library(parallelly)

setwd("[PROJECT_DIR]/fomo_sim")

workdir <- getwd()

source("scripts/common.R")

tsmsg("Finding all ablation sim saved data files")

sim_output_dirs <- dir_ls(workdir, glob = "*/fomo_results_ablation")
names(sim_output_dirs) <- path_file(sim_output_dirs)

sim_result_files <- list.files.fast(sim_output_dirs, full.names = TRUE) %>%
    str_subset("summary_", negate = TRUE) %>%
    str_subset(rex(".qs2", end))
## Also pick up the corresponding "full ensemble" files from the main grid
more_sim_result_files <- sim_result_files %>%
    str_remove("Ablation-") %>%
    str_remove("-Solvers[A-Z]+") %>%
    unique() %>%
    str_replace("fomo_results_ablation", "fomo_results") %>%
    .[file_exists(.)]
assert_that(all(file_exists(more_sim_result_files)))
sim_result_files <- c(sim_result_files, more_sim_result_files) %>%
    unique()
tsmsg("Reading all data files")

## compute_C50 <- function(comp_sizes) {
##     comp_sizes <- sort(comp_sizes, decreasing = TRUE)
##     csum <- cumsum(comp_sizes)
##     cfrac <- csum / tail(csum, 1)
##     c50_index <- which(cfrac >= 0.5)[1]
##     comp_sizes[c50_index]
## }

process_file <- function(data_file, global_max_genotypes = 8, majority_max_genotypes = 100) {
    res <- qs_read(data_file)
    ## These are incomplete, so we just skip them for now
    if (is.na(res$result_summary$FOMO_Run_Time_Seconds)) {
        return(tibble())
    }
    solved_out <- collateOutput(res$final_solver)
    ## c50 <- solved_out$Component %>%
    ##     mutate(csize = pmax(n_Genotype_Groups, n_Subjects)) %>%
    ##     pull(csize) %>%
    ##     compute_C50
    corrections <- solved_out$Sample %>%
        select(
            Connected_Component_ID,
            starts_with("Initial"),
            contains("Final"),
            Mislabeled_Call = Mislabeled,
            Solved_By, Relabeled_By,
            Multiple_Valid_Solutions,
            starts_with("All_Valid")
        ) %>%
        mutate(across(
            starts_with("All_Valid"),
            \(x) str_split(x, rex(",", maybe(spaces)))
        ))
    answer_key <- corrections %>%
        inner_join(res$sample_meta_data, join_by(Initial_Sample_ID == Sample_ID, Initial_Subject_ID == Subject_ID)) %>%
        mutate(
            correct_sample = Proposed_Final_Sample_ID == True_Sample_ID,
            correct_sample_ambig = correct_sample | map2_lgl(True_Sample_ID, All_Valid_Sample_IDs, `%in%`),
            correct_subject = Proposed_Final_Subject_ID == True_Subject_ID,
            correct_subject_ambig = correct_subject | map2_lgl(True_Subject_ID, All_Valid_Subject_IDs, `%in%`),
            correct_mislabeled = Mislabeled_Call == Mislabeled
        )
    
    global_allowed_comps <- solved_out$Component %>%
        filter(n_Subjects <= global_max_genotypes) %>%
        pull(Connected_Component_ID)
    majority_allowed_comps <- solved_out$Component %>%
        filter(n_Subjects <= majority_max_genotypes) %>%
        pull(Connected_Component_ID)

    answer_counts <- answer_key %>%
        select(where(is.logical)) %>%
        mutate(n_samples = TRUE) %>%
        relocate(n_samples) %>%
        map_int(sum)
    answer_counts_global_allowed <- answer_key %>%
        filter(Connected_Component_ID %in% global_allowed_comps) %>%
        mutate(n_samples = TRUE) %>%
        relocate(n_samples) %>%
        select(where(is.logical)) %>%
        map_int(sum)
    answer_counts_majority_allowed <- answer_key %>%
        filter(Connected_Component_ID %in% majority_allowed_comps) %>%
        mutate(n_samples = TRUE) %>%
        relocate(n_samples) %>%
        select(where(is.logical)) %>%
        map_int(sum)

    return_table_start <- res$result_summary %>%
        select(sim_name:FOMO_Run_Time_Seconds)
    return_table <- bind_rows(
        c(Component_Size_Limit = global_max_genotypes, answer_counts_global_allowed),
        c(Component_Size_Limit = majority_max_genotypes, answer_counts_majority_allowed),
        c(Component_Size_Limit = Inf, answer_counts)
    ) %>%
        rename(Initial_Mislabeled = Mislabeled) %>%
        mutate(
            Final_Mislabeled_Sample = n_samples - correct_sample,
            Final_Mislabeled_Sample_Ambig = n_samples - correct_sample_ambig,
            Final_Mislabeled_Subject = n_samples - correct_subject,
            Final_Mislabeled_Subject_Ambig = n_samples - correct_subject_ambig,
            across(
                starts_with("Final_Mislabeled_"),
                \(x) (Initial_Mislabeled - x) / Initial_Mislabeled,
                .names = '{str_replace(.col, "Final_Mislabeled_", "NSA_")}'
            )            
        )
    bind_cols(return_table_start, return_table)
}

## plan(multicore, workers = min(32, availableCores())) # NOTE: IO-bound, not CPU-bound
plan(multicore, workers = availableCores() * 1.5)
## A dance to try to make multicore operation viable by combining
## before sending across processes
nchunks <- nbrOfWorkers() * 100
chunk_i <- ceiling(seq_along(sim_result_files) / length(sim_result_files) * nchunks)
srf_split <- split(sim_result_files, chunk_i)
sim_result_tables <- future_map(srf_split, function(x) {
    x %>%
        map(process_file) %>%
        bind_rows
}, .progress = TRUE)
sim_result_table <- bind_rows(sim_result_tables)
rm(sim_result_tables)

tsmsg("Fixing some data issues")
fomo_default_args <- formals(fomo::solveEnsemble) %>%
    discard(is_missing) %>%
    map(eval)

## Fix a typo in Relabeled_By column names for some rows. These need
## to be coalesced with the correct column name and then deleted.
for (bad_colname in str_subset(colnames(sim_result_table), "Relebaled_")) {
    correct_colname <- str_replace(bad_colname, "Relebaled_", "Relabeled_")
    if (correct_colname %in% colnames(sim_result_table)) {
        sim_result_table[[correct_colname]] <- coalesce(
            sim_result_table[[correct_colname]],
            sim_result_table[[bad_colname]]
        )
    } else {
        sim_result_table[[correct_colname]] <- sim_result_table[[bad_colname]]
    }
    sim_result_table[[bad_colname]] <- NULL
}
assert_that(!any(str_detect(colnames(sim_result_table), "Relebaled")))

sim_result_table <- sim_result_table %>%
    mutate(
        summary_group = "Ablation",
        ## We always use all 3 solvers unless we're in the ablation
        ## group.
        use_global = coalesce(
            use_global,
            if_else(summary_group == "Ablation", NA, "global" %in% fomo_default_args$use_solvers)
        ),
        use_majority = coalesce(
            use_majority,
            if_else(summary_group == "Ablation", NA, "majority" %in% fomo_default_args$use_solvers)
        ),
        use_local = coalesce(
            use_local,
            if_else(summary_group == "Ablation", NA, "local" %in% fomo_default_args$use_solvers)
        ),
        ## Penalties are always the defaults outside of the penalty
        ## group.
        global_ghost_penalty = coalesce(
            global_ghost_penalty,
            if_else(summary_group == "Penalty", NA, fomo_default_args$global_ghost_penalty)
        ),
        global_deletion_penalty = coalesce(
            global_deletion_penalty,
            if_else(summary_group == "Penalty", NA, fomo_default_args$global_deletion_penalty)
        )
    )

## Make sure that FOMO ran successfully on every simulation for which
## a data set could be generated
assert_that(!any(sim_result_table$valid_parameters & is.na(sim_result_table$FOMO_Run_Time_Seconds)))

qs_save(sim_result_table, "sim_ablation_extra_table.qs2")
