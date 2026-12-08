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

tsmsg("Finding all summary files")

sim_output_dirs <- dir_ls(workdir, glob = "*/fomo_results*")
names(sim_output_dirs) <- path_file(sim_output_dirs)

sim_summary_files <- list.files.fast(sim_output_dirs, full.names = TRUE) %>%
    str_subset(rex("summary_", anything, ".qs2", end))

tsmsg("Reading all summary files")
plan(multicore, workers = min(16, availableCores())) # NOTE: IO-bound, not CPU-bound
## A dance to try to make multicore operation viable by combining
## before sending across processes
nchunks <- nbrOfWorkers() * 100
chunk_i <- ceiling(seq_along(sim_summary_files) / length(sim_summary_files) * nchunks)
ssf_split <- split(sim_summary_files, chunk_i)
sim_summary_tables <- future_map(ssf_split, function(x) {
    x %>%
        map(qs_read) %>%
        bind_rows
}, .progress = TRUE)
sim_summary_table <- bind_rows(sim_summary_tables)
rm(sim_summary_tables)
assert_that(nrow(sim_summary_table) == length(sim_summary_files))

tsmsg("Fixing some data issues")
fomo_default_args <- formals(fomo::solveEnsemble) %>%
    discard(is_missing) %>%
    map(eval)

## Fix a typo in Relabeled_By column names for some rows. These need
## to be coalesced with the correct column name and then deleted.
for (bad_colname in str_subset(colnames(sim_summary_table), "Relebaled_")) {
    correct_colname <- str_replace(bad_colname, "Relebaled_", "Relabeled_")
    if (correct_colname %in% colnames(sim_summary_table)) {
        sim_summary_table[[correct_colname]] <- coalesce(
            sim_summary_table[[correct_colname]],
            sim_summary_table[[bad_colname]]
        )
    } else {
        sim_summary_table[[correct_colname]] <- sim_summary_table[[bad_colname]]
    }
    sim_summary_table[[bad_colname]] <- NULL
}
assert_that(!any(str_detect(colnames(sim_summary_table), "Relebaled")))

sim_summary_table <- sim_summary_table %>%
    mutate(
        summary_file_path = sim_summary_files,
        summary_group = path_file(path_dir(summary_file_path)) %>%
            recode_values(
                "fomo_results" ~ "Main",
                "fomo_results_ablation" ~ "Ablation",
                "fomo_results_penalty" ~ "Penalty",
                "fomo_results_drams_grid" ~ "DRAMS"
            ),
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
        ),
        ## Mislabel model is always FOMO unless otherwise noted
        mislabel_model = coalesce(mislabel_model, "FOMO"),
        ## Fill in missing Relabeled_By counts. We leave them as NA if
        ## the corresponding solver was not used.
        Relabeled_By_Global = coalesce(
            Relabeled_By_Global,
            if_else(use_global & !is.na(FOMO_Run_Time_Seconds), 0, NA)
        ),
        Relabeled_By_Majority = coalesce(
            Relabeled_By_Majority,
            if_else(use_majority & !is.na(FOMO_Run_Time_Seconds), 0, NA)
        ),
        Relabeled_By_Local = coalesce(
            Relabeled_By_Local,
            if_else(use_local & !is.na(FOMO_Run_Time_Seconds), 0, NA)
        )
    )

## Make sure that FOMO ran successfully on every simulation for which
## a data set could be generated
assert_that(!any(sim_summary_table$valid_parameters & is.na(sim_summary_table$FOMO_Run_Time_Seconds)))

## The ablation and penalty grids need to be "completed" with the
## corresponding subsets of the main grid, which were skipped to avoid
## wasting compute resources running the same simulations twice. We
## just duplicate the required rows of the main grid and then change
## the summary_group column.

tsmsg("Completing the ablation grid")

non_ablated_sims <- sim_summary_table %>%
    filter(summary_group == "Ablation") %>%
    select(
        n_subjects,
        n_samples_per_subject,
        n_label_domains,
        fraction_mislabel,
        fraction_anchor,
        fraction_ghost,
        seed
    ) %>%
    distinct() %>%
    mutate(summary_group = "Main") %>%
    inner_join(sim_summary_table, by = colnames(.), relationship = "one-to-one") %>%
    mutate(summary_group = "Ablation")

tsmsg("Completing the penalty grid")

## Do the same for the penalty grid
default_penalty_sims <- sim_summary_table %>%
    filter(summary_group == "Penalty") %>%
    select(
        n_subjects,
        n_samples_per_subject,
        n_label_domains,
        fraction_mislabel,
        fraction_anchor,
        fraction_ghost,
        seed
    ) %>%
    distinct() %>%
    mutate(summary_group = "Main") %>%
    inner_join(sim_summary_table, by = colnames(.), relationship = "one-to-one") %>%
    mutate(summary_group = "Penalty")

## Add the completed grid sections in
sim_summary_table <- bind_rows(
    sim_summary_table,
    non_ablated_sims,
    default_penalty_sims
) %>%
    distinct() %>%
    ## Sort the newly-added rows with everything else.
    mutate(summary_group = factor(summary_group, levels = c(
        "Main", "Ablation", "Penalty", "DRAMS"
    ))) %>%
    arrange(summary_group, global_ghost_penalty, use_global, use_majority, use_local)

qs_save(sim_summary_table, "sim_full_summary_table.qs2")

if (FALSE) {
    library(magrittr)
    sim_summary_table %$% table(summary_group)
    sim_summary_table %$% table(valid_parameters,summary_group)
    sim_summary_table %$% table(FOMO_Ran = !is.na(FOMO_Run_Time_Seconds),summary_group)
    sim_summary_table %$% table(FOMO_Ran = !is.na(FOMO_Run_Time_Seconds),valid_parameters)
}

if (FALSE) {
    library(magrittr)

    ## Quick DRAMS results. TODO Move to another file later.
    sim_summary_table %>%
        filter(summary_group == "DRAMS") %>%
        select(contains("Run_Time")) %>%
        map(summary)

    x <- sim_summary_table %>%
        filter(summary_group == "DRAMS") %>%
        relocate(contains("NSA"))
    summary(x$NSA_Sample - x$DRAMS_NSA_Sample)

    x %>% split(.$mislabel_model) %>%
        map(. %>% select(contains("NSA")) %>% map(summary))

    x %>% filter(NSA_Sample < DRAMS_NSA_Sample)
}

## Move invalid params results so we can try to re-run them, since
## recent code changes may have allowed some of these to run
## successfully.
if (FALSE) {
    paths_to_move <- sim_summary_table %>%
        filter(!valid_parameters) %>%
        distinct(summary_file_path) %>%
        unlist() %>%
        unname()
    dest_paths <- str_replace(paths_to_move, "/fomo_sim_new/", "/fomo_sim_new/TEMP/")
    dest_dirs <- dest_paths %>%
        path_dir() %>%
        unique()
    dir_create(dest_dirs)
    file_move(paths_to_move, dest_paths)
}
