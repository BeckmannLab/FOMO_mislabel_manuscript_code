library(rlang)
library(magrittr)
library(dplyr)
library(tidyr)
library(glue)
library(fs)
library(withr)
library(assertthat)
library(stringr)
library(rex)
library(rctutils)
library(forcats)
library(fomo)
library(R.utils)
library(purrr)
library(qs2)
library(BiocParallel)
library(processx)
library(readr)

library(future)
library(furrr)
library(future.batchtools)
library(parallelly)

setwd("[PROJECT_DIR]/fomo_sim")

workdir <- getwd()

source("scripts/common.R")

sim_output_dir <- path(workdir, "fomo_results_drams_grid")
dir_create(sim_output_dir)

## This is the original DRAMS grid, but we extend the label_domains
## down to 2 for testing a specific hypothesis, and we extend the
## fraction of mislabels to 50% to be consistent with our other sims.
individual_param_grids <- list(
    ## Note: "samples" in DRAMS's terminolgy correspond to subjects
    ## here
    n_subjects = c(50, 100, 150, 200, 250, 300),
    ## "Omics" in DRAMS terminology correspond to label domains here
    n_label_domains = c(2, 3, 4, 5, 6),
    ## We extend the mislabel fraction out to 0.5 for consistency
    fraction_mislabel = c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50),
    ## Values held constant in DRAMS
    fraction_anchor = 0,
    fraction_ghost = 0,
    fraction_sex_error = 0.02,
    mislabel_model = c("FOMO", "DRAMS"),
    seed = gen_seeds(5, seed = 1986)
)

full_param_grid <- do.call(expand_grid, individual_param_grids) %>%
    mutate(
        ## Technically this variable is only a convenience alias for
        ## n_label_domains in this scenario.
        n_samples_per_subject = n_label_domains,
        n_samples = n_subjects * n_samples_per_subject,
        n_mislabels = floor(fraction_mislabel * n_samples),
        ## We need at least 2 mislabels to make a swap (not simulating
        ## indels). Note that there are other more complex valid-ness
        ## conditions that will be discovered empirically.
        valid_params = n_mislabels >= 2,
        ## TODO
        sim_name = glue("Sub{n_subjects}-SPS{n_samples_per_subject}-Dom{n_label_domains}-MFrac{fraction_mislabel}-AFrac{fraction_anchor}-GFrac{fraction_ghost}-FSE{fraction_sex_error}-MMod{mislabel_model}-Seed{seed}"),
        summary_output_file = path(sim_output_dir, glue("summary_{sim_name}.qs2"))
    ) %>%
    update_done() %>%
    ## Sort the easiest ones first, hardest ones last (approximately)
    arrange(
        n_mislabels,
        fraction_mislabel,
        desc(n_label_domains)
    )
assert_that(!anyDuplicated(full_param_grid$sim_name))

DRAMS_script_path <- "/sc/arion/projects/mscic1/results/Ryan/fomo_sim_new/DRAMS/run_DRAMS.py"

local({
    n_subjects = 50
    n_samples = 50*3
    n_label_domains = 3
    n_mislabels = floor(n_samples * 0.1)
    fraction_sex_error = 0.02
    mislabel_model = "FOMO"
    seed = 1986
})

## Redefine the relevant simulation functions to handle DRAMS-specific
## features
sim_mislabeled_sample_meta_data <- function (
                                             n_subjects,
                                             n_samples,
                                             n_label_domains,
                                             n_mislabels,
                                             fraction_sex_error,
                                             mislabel_model = c("FOMO", "DRAMS"),
                                             seed
                                             ) {
    if (!missing(seed)) {
        local_seed(seed)
    }

    assert_that(
        n_subjects > 1,
        n_samples >= n_subjects,
        n_label_domains >= 1,
        n_mislabels >= 0 & n_mislabels != 1,
        n_mislabels <= n_samples,
        ## DRAMS-specific conditions
        fraction_sex_error >= 0,
        ## Need exactly 1 sample per subject per label domain
        n_samples / n_subjects == n_label_domains
    )

    mislabel_model <- match.arg(mislabel_model)

    ## Generate the subjects
    subjects <- generate_ids("Subj", n_subjects)
    subject_meta_table <- tibble(
        Subject_ID = subjects,
        n_samples = n_label_domains,
        ## exact 50/50 sex ratio as specified by DRAMS simulations
        Sex = sample(rep_along(Subject_ID, c("M", "F")))
    )
    assert_that(sum(subject_meta_table$n_samples) == n_samples)

    ## Generate the samples
    genotype_digit_format <- str_c("%0", digits(n_subjects), "i")
    full_sample_meta_data <- subject_meta_table %>%
        rowwise(everything()) %>%
        reframe(
            Sample_ID = generate_ids(str_c(Subject_ID, "_Sample"), n_samples, num_digits=digits(max(subject_meta_table$n_samples))),
            Label_Domain = generate_ids("Label_Domain", n_samples, num_digits=digits(max(subject_meta_table$n_samples)))
        ) %>%
        ungroup() %>%
        mutate(
            Label_Domain = fct_inorder(Label_Domain),
            True_Sample_ID = Sample_ID,
            True_Subject_ID = Subject_ID,
            True_Sex = Sex,
            Genotyped_Sex = Sex,
            Genotype_Group_ID = str_c("Genotype_Group", sprintf(genotype_digit_format, (as.numeric(factor(True_Subject_ID))))),
            Mislabeled = FALSE,
            Mislabeled_Subject = FALSE,
            Sex_Error = FALSE
        ) %>%
        select(-n_samples) %>%
        relocate(Sample_ID)

    ## Add sex ascertainment errors (before mislabeling, so that they
    ## get "carried" along with any mislabels).
    n_sex_errors <- floor(n_samples * fraction_sex_error)
    if (n_sex_errors > 0) {
        tsmsg("Introducing ", n_sex_errors, " sex errors.")
        sex_errors <- sample(seq_len(nrow(full_sample_meta_data)), n_sex_errors)
        full_sample_meta_data$Genotyped_Sex[sex_errors] <- if_else(
            full_sample_meta_data$True_Sex[sex_errors] == "M",
            "F",
            "M"
        )
        full_sample_meta_data$Sex_Error[sex_errors] <- TRUE
    }

    if (mislabel_model == "FOMO") {
        tsmsg("Using FOMO mislabel model")
        ## FOMO wants these in separate data frames
        sample_meta_data <- full_sample_meta_data %>%
            select(-Label_Domain)
        label_domains <- full_sample_meta_data %>%
            select(Sample_ID, Label_Domain)

        ## Create mislabeled samples
        tsmsg("Swapping samples to create mislabels")
        ## A few seeds result in pathological cases where the exact
        ## specified number of mislabels cannot be generated. To get
        ## around this, we simply retry several times without resetting
        ## the seed in between. The result is still deterministic, and it
        ## won't step on the toes of other seeds. If we still can't do it
        ## after several tries, then we eventually give up.
        genswap_success <- FALSE
        for (i in 1:10) {
            tsmsg("Attempt ", i, " at generating mislabels")
            new_sample_meta_data <- try(genswaps_random_with_replacement(
                sample_meta_data,
                n_mislabels,
                label_domains,
                additional_label_columns = "Sex"
            ))
            if (!is(new_sample_meta_data, "try-error")) {
                sample_meta_data <- new_sample_meta_data
                genswap_success <- TRUE
                break
            }
        }
        if (!genswap_success) {
            tsmsg("Final attempt at generating mislabels")
            ## Try one more time and let the error get thrown this time
            sample_meta_data <- genswaps_random_with_replacement(
                sample_meta_data,
                n_mislabels,
                label_domains,
                additional_label_columns = "Sex"
            )
            genswap_success <- TRUE
        }
    } else if (mislabel_model == "DRAMS") {
        tsmsg("Using DRAMS mislabel model")
        ## Batch size = 25, from DRAMS paper
        batch_size <- 25
        subject_batch_table <- tibble(
            Subject_ID = unique(full_sample_meta_data$Subject_ID)
        ) %>%
            mutate(
                Batch = sample(generate_ids(
                    str_c("Batch"),
                    ceiling(seq_len(n())/batch_size)
                ))
            )

        sample_meta_data <- full_sample_meta_data %>%
            left_join(subject_batch_table, by = "Subject_ID") %>%
            ## The groups within which mislabels occur are the unique
            ## combinations of label domain and batch.
            mutate(Domain_Batch = str_c(Label_Domain, "_", Batch))
        all_batches <- unique(sample_meta_data$Domain_Batch)
        ## Assign mislabels to batches, making sure we don't choose
        ## exactly 1 mislabel for any batch
        batch_sample_counts <- table(sample_meta_data$Domain_Batch)
        batch_mislabel_counts <- table(sample(factor(sample_meta_data$Domain_Batch), size = n_mislabels, replace = FALSE))
        ## We can't permute the labels of exactly 1 sample, so any
        ## batch with exactly 1 mislabel needs to either give away its
        ## mislabel to another batch or steal one from another batch.
        ## We do this in a stochastic fashion to preserve as much
        ## randomness as possible.
        bad_batches <- names(which(batch_mislabel_counts == 1))
        for (i in seq_len(1e5)) {
            if (length(bad_batches) == 0) {
                break
            }
            bad_batch <- sample(bad_batches, 1)
            other_batch <- sample(setdiff(sample_meta_data$Domain_Batch, bad_batch), 1)
            if (batch_mislabel_counts[other_batch] == 0) {
                ## Don't steal from zero
                steal_delta <- c(-1,1)
            } else if (batch_mislabel_counts[other_batch] == batch_sample_counts[other_batch]) {
                ## Always steal from a full batch
                steal_delta <- c(1, -1)
            } else if (i <= 0.9e5) {
                ## Normal case: one batch randomly steals from the
                ## other
                steal_delta <- sample(c(1, -1))
            } else {
                ## If we are 90% through the loop and still stuck,
                ## start only stealing FROM batches with 1 sample
                ## (whenever possible), which should guarantee
                ## termination.
                steal_delta <- c(-1, 1)
            }
            batch_mislabel_counts[c(bad_batch, other_batch)] <- batch_mislabel_counts[c(bad_batch, other_batch)] + steal_delta
            bad_batches <- names(which(batch_mislabel_counts == 1))
        }
        assert_that(
            all(batch_mislabel_counts >= 0),
            !any(batch_mislabel_counts == 1),
            msg = "Failed to generate valid batch mislabel counts."
        )
        samples_by_batch <- split(sample_meta_data$Sample_ID, sample_meta_data$Domain_Batch)
        samples_to_mislabel_by_batch <- map2(
            samples_by_batch[names(batch_mislabel_counts)],
            batch_mislabel_counts,
            sample
        )
        for (bname in names(batch_mislabel_counts)) {
            mis_samples <- sample(samples_by_batch[[bname]], batch_mislabel_counts[[bname]])
            mis_samples <- samples_to_mislabel_by_batch[[bname]]
            if (length(mis_samples) == 0) {
                next
            }
            tsmsg("Introducing ", length(mis_samples), " mislabels in batch ", bname)
            indices_to_mislabel <- match(mis_samples, sample_meta_data$Sample_ID)
            ## Generate a permutation with 0 fixed points, since a
            ## fixed point would not generate a mislabel.
            derangement <- sample(seq_along(indices_to_mislabel))
            while (any(derangement == seq_along(derangement))) {
                fixed_point <- which(derangement == seq_along(derangement))[1]
                other_point <- sample(seq_along(derangement), 1)
                if (other_point != fixed_point) {
                    derangement[c(fixed_point, other_point)] <-
                        derangement[c(other_point, fixed_point)]
                }
            }
            indices_to_relabel <- indices_to_mislabel[derangement]
            sample_meta_data[indices_to_mislabel,c("Sample_ID", "Subject_ID", "Sex")] <-
                sample_meta_data[indices_to_relabel,c("Sample_ID", "Subject_ID", "Sex")]
        }
        sample_meta_data <- sample_meta_data %>%
            mutate(
                Mislabeled = Sample_ID != True_Sample_ID,
                Mislabeled_Subject = Subject_ID != True_Subject_ID
            )
        label_domains <- sample_meta_data %>%
            select(Sample_ID, Label_Domain)
        sample_meta_data <- sample_meta_data %>%
            select(-Label_Domain)
    }

    return(list(sample_meta_data = sample_meta_data, label_domains = label_domains))
}

assert_valid_python3 <- function(python3_path) {
    assert_that(
        is_string(python3_path),
        msg = "python3_path must be a path to a valid Python 3 interpreter."
    )
    assert_that(
        file_access(Sys.which(python3_path), "execute"),
        msg = glue("{deparse1(python3_path)} does not appear to be a valid Python 3 interpreter. Set python3_path appropriately.")
    )
    python_check <- processx::run(python3_path, args = "--version", error_on_status = FALSE)
    assert_that(
        python_check$status == 0,
        str_detect(python_check$stdout, "Python 3"),
        msg = glue("{deparse1(python3_path)} does not appear to be a valid Python 3 interpreter. Set python3_path appropriately.")
    )
    invisible(TRUE)
}

assert_drams_runnable <- function(drams_script, python3_path = "python3") {
    assert_valid_python3(python3_path)
    assert_that(
        is_string(drams_script),
        msg = "drams_script must be a path to the DRAMS script."
    )
    assert_that(
        file_exists(drams_script),
        file_size(drams_script) > 0,
        msg = "{drams_script} does not appear to be a valid Python script. Set drams_script to the path to the DRAMS script."
    )
    res <- processx::run(python3_path, c(drams_script, "--help"), error_on_status = FALSE)
    assert_that(
        ## The help option exits with code 1
        res$status == 1,
        str_detect(res$stdout, "Usage:"),
        msg = "{drams_script} does not appear to be runnable. Set drams_script to the path to the DRAMS script."
    )
    invisible(TRUE)
}

run_drams <- function
(
    sample_meta_data,
    label_domains,
    stringent = FALSE,
    drams_script = DRAMS_script_path,
    python3_path = "python3"
) {
    assert_drams_runnable(drams_script, python3_path)
    result_list <- list(
        success = FALSE,
        trueid_table = NULL,
        run_time = NA_real_,
        stdout = NULL,
        stderr = NULL
    )

    ## https://github.com/Yi-Jiang/DRAMS#input-file-examples
    sample_join_table <- sample_meta_data %>%
        inner_join(label_domains, by = "Sample_ID") %>%
        select(Sample_ID, Subject_ID, Genotype_Group_ID, Label_Domain)
    sample_join_tables <- split(sample_join_table, sample_join_table$Genotype_Group_ID)
    highly_related_pairs_table <- sample_join_tables %>%
        map(function(x) {
        cross_join(x, x, suffix = c("1", "2")) %>%
            filter(
                Sample_ID1 < Sample_ID2
            ) %>%
            mutate(
                ## Genetic match. For this simulation, we assume that the
                ## genetic relatedness tool is perfect and always outputs
                ## 1 for a match and 0 for a mismatch.
                Relatedness = if_else(Genotype_Group_ID1 == Genotype_Group_ID2, 1, 0),
                ## Subject label match
                Match = if_else(Subject_ID1 == Subject_ID2, "Y", "N")
            )
        }) %>%
        bind_rows() %>%
        select(
            ## Yes, this is correct because DRAMS assumes one biological
            ## sample from each subject, from which multiple assays are
            ## generated. So DRAMS "sample ID" is the subject ID, and
            ## individual assays are distingiushed by the unique
            ## combination of this sample ID and the omics type (label
            ## domain).
            OmicsType1 = Label_Domain1,
            SampleID1 = Subject_ID1,
            OmicsType2 = Label_Domain2,
            SampleID2 = Subject_ID2,
            Relatedness,
            Match
        )
    omics_type_prio_table <- tibble(
        OmicsType = unique(label_domains$Label_Domain),
        ## All omics types (label domains)
        Priority = 1
    )
    reported_sex_table <- sample_meta_data %>%
        transmute(
            SampleID = Subject_ID,
            ReportedSex = Sex
        ) %>%
        distinct()
    ## Make sure each person only has one reported (labeled) sex
    assert_that(!anyDuplicated(reported_sex_table$SampleID))
    genotyped_sex_table <- sample_meta_data %>%
        inner_join(label_domains, by = "Sample_ID") %>%
        transmute(
            OmicsType = Label_Domain,
            SampleID = Subject_ID,
            GeneticSex = Genotyped_Sex
        )

    with_tempdir({
        write_tsv(highly_related_pairs_table, "highly_related_pairs.tsv")
        ## For this specific input file, DRAMS requires no header line
        write_tsv(omics_type_prio_table, "omics_type_priority.tsv", col_names = FALSE)
        write_tsv(reported_sex_table, "reported_sex.tsv")
        write_tsv(genotyped_sex_table, "genotyped_sex.tsv")

        ## python3 run_DRAMS.py --pair=data/genotypes.merge.highlyrelatedpairs.txt --prior=data/omics_priority --nsex=data/samplelist.reportedSex --gsex=data/samplelist.snpSex --output=data/res
        drams_args <- c(
            "--pair", "highly_related_pairs.tsv",
            "--prior", "omics_type_priority.tsv",
            "--nsex", "reported_sex.tsv",
            "--gsex", "genotyped_sex.tsv",
            "--output", "out",
            if (stringent) "--stringent"
        )
        ## TODO: Return "null" result if run fails
        start_time <- Sys.time()
        drams_systime <- system.time({
            drams_process_result <- processx::run(python3_path, args = c(drams_script, drams_args), error_on_status = FALSE)
        })
        end_time <- Sys.time()

        run_time <- end_time - start_time
        run_time_seconds <- as.numeric(difftime(end_time, start_time, units = "secs"))
        run_time_string <- sprintf("%0.3g %s", as.numeric(run_time), attr(run_time, "units"))

        result_list$success <- drams_process_result$status == 0
        result_list$run_time <- run_time_seconds
        result_list$stdout = drams_process_result$stdout
        result_list$stderr = drams_process_result$stderr

        if (result_list$success) {
            tryCatch({
                result_list$trueid_table <- read_tsv("out.trueID") %>%
                    ## Assert that we have the right columns
                    select(
                        OmicsType,
                        OriginalID,
                        TrueID,
                        SwitchedOrNot,
                        GeneticSex,
                        ReportedSex_NewID,
                        SexMatchedOrNot
                    )
            }, error = function(e) {
                tsmsg("ERROR: Unable to read output file")
                result_list$success <- FALSE
                result_list$trueid_table <- NULL
            })
        }
    })
    return(result_list)
}

## Test params
local({
    n_subjects = 300
    n_samples_per_subject = 5
    n_label_domains = 5
    fraction_mislabel = 0.3
    fraction_anchor = 0.00
    fraction_ghost = 0.00
    fraction_sex_error = 0.02
    mislabel_model = "DRAMS"
    seed = 1986
    use_global = TRUE
    use_majority = TRUE
    use_local = TRUE
    global_ghost_penalty = 1.5
    global_deletion_penalty = 4
    sim_name = "test"
    outdir = local_tempdir()
    drams_script = DRAMS_script_path
    python3_path = "python3"
    args_list = list(
        n_subjects = n_subjects,
        n_samples_per_subject = n_samples_per_subject,
        n_label_domains = n_label_domains,
        fraction_mislabel = fraction_mislabel,
        fraction_anchor = fraction_anchor,
        fraction_ghost = fraction_ghost,
        fraction_sex_error = fraction_sex_error,
        mislabel_model = mislabel_model,
        seed = seed,
        sim_name = sim_name,
        outdir = outdir,
        drams_script = DRAMS_script_path,
        python3_path = "python3"
    )
})

run_sim <- function
(
    n_subjects,
    n_samples_per_subject,
    n_label_domains,
    fraction_mislabel,
    fraction_anchor,
    fraction_ghost,
    fraction_sex_error,
    mislabel_model = c("FOMO", "DRAMS"),
    seed,
    ## solveEnsemble defaults
    use_global = TRUE,
    use_majority = TRUE,
    use_local = TRUE,
    global_ghost_penalty = 1.5,
    global_deletion_penalty = 4,
    sim_name = "unnamed_simulation",
    outdir,
    drams_script = DRAMS_script_path,
    python3_path = "python3"
)
{
    full_job_start_time <- Sys.time()
    job_walltime <- function(start_time = full_job_start_time, as_string = FALSE) {
        if (as_string) {
            dtime <- difftime(Sys.time(), start_time)
            return(sprintf("%0.3g %s", as.numeric(dtime), attr(dtime, "units")))
        } else {
            as.numeric(difftime(Sys.time(), start_time, units = "secs"))
        }
    }

    if (missing(seed)) {
        ## Need something to put in the parameter list
        seed <- NA
    } else {
        local_seed(seed)
    }
    phase_seeds <- list(
        sample_meta = gen_seeds(1),
        select_ghost = gen_seeds(1),
        select_anchor = gen_seeds(1),
        solve = gen_seeds(1)
    )

    dir_create(outdir)
    outfile <- path(outdir, str_c(sim_name, ".qs2"))
    summary_outfile <- path(outdir, str_c("summary_", sim_name, ".qs2"))
    if (file_exists(summary_outfile)) {
        if (check_qs2_readable(summary_outfile)) {
            tsmsg(glue("Simulation {sim_name} has already been run. Skipping."))
            return(invisible(TRUE))
        } else {
            tsmsg(glue("Deleting invalid output file for simulation {sim_name}."))
            file_delete(summary_outfile)
        }
    }

    tsmsg(glue("Running simulation {sim_name}"))

    solvers_to_use <- c(
        if (use_global) "global",
        if (use_majority) "majority",
        if (use_local) "local"
    )
    assert_that(length(solvers_to_use) > 0)
    solve_extra_args <- list(
        global_ghost_penalty = global_ghost_penalty,
        global_deletion_penalty = global_deletion_penalty,
        use_solvers = solvers_to_use
    )

    return_list <- list(
        sim_name = sim_name,
        parameters = list(
            n_subjects = n_subjects,
            n_samples_per_subject = n_samples_per_subject,
            n_label_domains = n_label_domains,
            fraction_mislabel = fraction_mislabel,
            fraction_anchor = fraction_anchor,
            fraction_ghost = fraction_ghost,
            mislabel_model = mislabel_model,
            seed = seed,
            use_global = use_global,
            use_majority = use_majority,
            use_local = use_local,
            global_ghost_penalty = global_ghost_penalty,
            global_deletion_penalty = global_deletion_penalty
        ),
        valid_parameters = NA,
        sample_meta_data = NULL,
        label_domains = NULL,
        anchor_samples = NULL,
        initial_solver = NULL,
        final_solver = NULL,
        output_tables = NULL,
        result_summary = NULL
        ## TODO: Add DRAMS-specific things here
    )

    ## Create empty result summary
    return_list$result_summary <- bind_rows(return_list$parameters) %>%
        mutate(
            sim_name = sim_name,
            valid_parameters = NA,
            FOMO_Run_Time_Seconds = NA_real_,
            Initial_Mislabeled = NA_integer_,
            Initial_Mislabeled_Subject = NA_integer_,
            Final_Mislabeled_Sample = NA_integer_,
            Final_Mislabeled_Sample_Ambig = NA_integer_,
            Final_Mislabeled_Subject = NA_integer_,
            Final_Mislabeled_Subject_Ambig = NA_integer_,
            NSA_Sample = NA_real_,
            NSA_Sample_Ambig = NA_real_,
            NSA_Subject = NA_real_,
            NSA_Subject_Ambig = NA_real_,
            Relabeled_Total = NA_integer_,
            Relabeled_By_Global = NA_integer_,
            Relabeled_By_Majority = NA_integer_,
            Relabeled_By_Local = NA_integer_,
            DRAMS_Run_Time_Seconds = NA_real_,
            DRAMS_Final_Mislabeled_Sample = NA_integer_,
            DRAMS_Final_Mislabeled_Subject = NA_integer_,
            DRAMS_NSA_Sample = NA_real_,
            DRAMS_NSA_Subject = NA_real_,
            DRAMS_Relabeled_Total = NA_integer_
        ) %>%
        relocate(sim_name)

    return_list$valid_parameters <- tryCatch({
        tsmsg("Simulating mislabeled data")
        n_subjects_per_group <- as.integer(n_subjects/2)
        n_samples_per_group <- n_subjects_per_group * n_samples_per_subject
        n_samples <- n_samples_per_group * 2
        n_mislabels <- as.integer(fraction_mislabel * n_samples)
        n_anchor_samples <- as.integer(fraction_anchor * n_samples)
        n_ghost_samples <- as.integer(fraction_ghost * n_samples)

        assert_that(
            n_anchor_samples + n_mislabels <= n_samples,
            n_anchor_samples + n_ghost_samples <= n_samples
        )
        sample_meta_data_params <- list(
            n_subjects = n_subjects,
            n_samples = n_subjects * n_label_domains,
            n_label_domains = n_label_domains,
            n_mislabels = n_mislabels,
            fraction_sex_error = fraction_sex_error,
            mislabel_model = mislabel_model,
            seed = phase_seeds$sample_meta
        )
        results_list <- do.call(sim_mislabeled_sample_meta_data, sample_meta_data_params)
        sample_meta_data <- results_list$sample_meta_data
        label_domains <- results_list$label_domains

        sample_genotype_data <- sample_meta_data %>%
            select(Sample_ID, Subject_ID, Genotype_Group_ID)
        ## Select ghost samples
        if (n_ghost_samples > 0) {
            tsmsg("Selecting ", n_ghost_samples, " ghost samples.")
            with_seed(phase_seeds$select_ghost, {
                ghost_samples <- sample_meta_data$Sample_ID %>%
                    sample(n_ghost_samples, replace=FALSE)
            })
        } else {
            ghost_samples <- character(0)
        }
        ## Select anchor samples
        if (n_anchor_samples > 0) {
            tsmsg("Selecting ", n_anchor_samples, " anchor samples.")
            with_seed(phase_seeds$select_anchor, {
                anchor_samples <- sample_meta_data %>%
                    ## Don't select mislabeled samples as anchor samples
                    filter(!Mislabeled) %>%
                    pull(Sample_ID) %>%
                    ## Don't select ghost samples as anchor samples
                    setdiff(ghost_samples) %>%
                    sample(n_anchor_samples, replace=FALSE)
            })
        } else {
            anchor_samples <- character(0)
        }

        ## Delete genotype information for ghost samples
        if (n_ghost_samples > 0) {
            sample_genotype_data[sample_genotype_data$Sample_ID %in% ghost_samples, "Genotype_Group_ID"] <- NA_character_
        }

        mislabel_solver <- new("MislabelSolver", sample_genotype_data, NULL, label_domains, anchor_samples)
        results_df <- sample_meta_data %>%
            select(Sample_ID, Subject_ID, Genotype_Group_ID, True_Sample_ID, True_Subject_ID, Mislabeled) %>%
            left_join(label_domains, by="Sample_ID") %>%
            rename(Init_Sample_ID = Sample_ID,
                   Init_Subject_ID = Subject_ID,
                   True_Sample_ID = True_Sample_ID,
                   True_Subject_ID = True_Subject_ID) %>%
            mutate(
                Genotype_Group_ID = ifelse(Init_Sample_ID %in% ghost_samples, NA_character_, Genotype_Group_ID),
                Is_Anchor = Init_Sample_ID %in% anchor_samples
            )

        n_total_subject_mislabels <- sum((results_df$Init_Subject_ID != results_df$True_Subject_ID) & !is.na(results_df$Genotype_Group_ID))
        n_total_sample_mislabels <- sum((results_df$Init_Sample_ID != results_df$True_Sample_ID) & !is.na(results_df$Genotype_Group_ID))
        tsmsg(glue("{n_total_subject_mislabels} total subject mislabels"))
        tsmsg(glue("{n_total_sample_mislabels} total sample mislabels"))
        TRUE
    }, error = function(e) {
        tsmsg("ERROR: Failed to simulate data. Simulation parameters may be incompatible. The error was:\n", conditionMessage(e))
        FALSE
    })
    return_list$result_summary$valid_parameters <- return_list$valid_parameters

    if (!return_list$valid_parameters) {
        tsmsg("Not running FOMO or DRAMS for ", sim_name)
        ## TODO: Make an "empty" result_summary
        qs_save(return_list, outfile)
        ## We save the summary file to indicate that this simulation
        ## is done
        qs_save(return_list$result_summary, summary_outfile)
        return(invisible(FALSE))
    }

    return_list$sample_meta_data <- sample_meta_data
    return_list$label_domains <- label_domains
    return_list$anchor_samples <- anchor_samples
    ## This includes the actual genotype info provided after ghosting
    ## some samples
    return_list$initial_solver <- mislabel_solver
    tsmsg("Finished simulating data.")

    tsmsg("Saving initial setup")
    qs_save(return_list, outfile)

    tsmsg("Starting DRAMS run at ", job_walltime(as_string = TRUE), " into job.")
    ## The DRAMS paper said they used stringent mode
    drams_results = run_drams(
        sample_meta_data,
        label_domains,
        stringent = TRUE,
        drams_script = drams_script,
        python3_path = python3_path
    )
    cat(drams_results$stdout, file = stderr())
    tsmsg("DRAMS Run time: ", sprintf("%0.3g secs", drams_results$run_time))

    if (drams_results$success) {
        tsmsg("Collecting and scoring DRAMS output")
        subject_domain_sample_map <- sample_meta_data %>%
            inner_join(label_domains, by = "Sample_ID") %>%
            select(Sample_ID = True_Sample_ID, Subject_ID = True_Subject_ID, Label_Domain)
        drams_answer_key <- drams_results$trueid_table %>%
            transmute(
                Label_Domain = OmicsType,
                Initial_Subject_ID = OriginalID,
                Proposed_Final_Subject_ID = TrueID,
                Proposed_Final_Sex = ReportedSex_NewID,
                Mislabeled_Call = recode_values(
                    SwitchedOrNot,
                    "Y" ~ TRUE,
                    "N" ~ FALSE,
                    default = NA
                )
            ) %>%
            ## Add initial sample ID (since DRAMS doesn't track it)
            inner_join(subject_domain_sample_map, join_by(
                Label_Domain,
                Initial_Subject_ID == Subject_ID
            )) %>%
            rename(Initial_Sample_ID = Sample_ID) %>%
            relocate(Initial_Sample_ID, .before = Initial_Subject_ID) %>%
            ## Same with final sample ID
            inner_join(subject_domain_sample_map, join_by(
                Label_Domain,
                Proposed_Final_Subject_ID == Subject_ID
            )) %>%
            rename(Proposed_Final_Sample_ID = Sample_ID) %>%
            relocate(Proposed_Final_Sample_ID, .before = Proposed_Final_Subject_ID) %>%
            inner_join(sample_meta_data, join_by(
                Initial_Sample_ID == Sample_ID,
                Initial_Subject_ID == Subject_ID
            )) %>%
            mutate(

                correct_sample = Proposed_Final_Sample_ID == True_Sample_ID,
                correct_subject = Proposed_Final_Subject_ID == True_Subject_ID,
                correct_mislabeled = Mislabeled_Call == Mislabeled
            )
        drams_answer_counts <- drams_answer_key %>%
            select(where(is.logical)) %>%
            map_int(sum)

        return_list$result_summary <- return_list$result_summary %>%
            mutate(
                DRAMS_Run_Time_Seconds = drams_results$run_time,
                Initial_Mislabeled = drams_answer_counts["Mislabeled"],
                Initial_Mislabeled_Subject = drams_answer_counts["Mislabeled_Subject"],
                DRAMS_Final_Mislabeled_Sample = n_samples - drams_answer_counts["correct_sample"],
                DRAMS_Final_Mislabeled_Subject = n_samples - drams_answer_counts["correct_subject"],
                DRAMS_NSA_Sample = (Initial_Mislabeled - DRAMS_Final_Mislabeled_Sample) / Initial_Mislabeled,
                DRAMS_NSA_Subject = (Initial_Mislabeled_Subject - DRAMS_Final_Mislabeled_Subject) / Initial_Mislabeled_Subject,
                DRAMS_Relabeled_Total = drams_answer_counts["Mislabeled_Call"]
            )
    } else {
        tsmsg("DRAMS failed")
    }

    tsmsg("Starting FOMO run at ", job_walltime(as_string = TRUE), " into job.")
    {
        tsmsg("Running solveEnsemble()")
        solve_args <- c(
            list(
                object = mislabel_solver,
                ## We run with infinite time limit. The time limit
                ## will be enforced by LSF. We assume that all jobs
                ## will be able to finish within the maximum allowed
                ## walltime.
                time_limit = Inf,
                ## For normal usage, you would pretty much never set
                ## the seed, but we do so here in order to guarantee
                ## that each simulation gets solved differently even
                ## if the generated sample data are sometimes
                ## topologically equivalent for small simulations.
                seed = phase_seeds$solve
            ),
            solve_extra_args
        )
        start_time = Sys.time()
        solved <- do.call(solveEnsemble, solve_args)
        end_time = Sys.time()
    }

    return_list$final_solver <- solved

    run_time <- end_time - start_time
    run_time_seconds <- as.numeric(difftime(end_time, start_time, units = "secs"))
    run_time_string <- sprintf("%0.3g %s", as.numeric(run_time), attr(run_time, "units"))
    tsmsg("FOMO Run time: ", run_time_string)
    return_list$run_time <- run_time_seconds

    tsmsg("Collecting and scoring FOMO output")
    solved_out <- collateOutput(solved)
    return_list$output_tables <- solved_out

    relabeled_by_counts <- table(solved_out$Sample$Relabeled_By)

    corrections <- solved_out$Sample %>%
        select(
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
        inner_join(sample_meta_data, join_by(Initial_Sample_ID == Sample_ID, Initial_Subject_ID == Subject_ID)) %>%
        mutate(
            correct_sample = Proposed_Final_Sample_ID == True_Sample_ID,
            correct_sample_ambig = correct_sample | map2_lgl(True_Sample_ID, All_Valid_Sample_IDs, `%in%`),
            correct_subject = Proposed_Final_Subject_ID == True_Subject_ID,
            correct_subject_ambig = correct_subject | map2_lgl(True_Subject_ID, All_Valid_Subject_IDs, `%in%`),
            correct_mislabeled = Mislabeled_Call == Mislabeled
        )

    ## with(answer_key, table(Relabeled_By, correct_sample))

    answer_counts <- answer_key %>%
        select(where(is.logical)) %>%
        map_int(sum)

    return_list$result_summary <- return_list$result_summary %>%
        mutate(
            FOMO_Run_Time_Seconds = run_time_seconds,
            Initial_Mislabeled = answer_counts["Mislabeled"],
            Initial_Mislabeled_Subject = answer_counts["Mislabeled_Subject"],
            Final_Mislabeled_Sample = n_samples - answer_counts["correct_sample"],
            Final_Mislabeled_Sample_Ambig = n_samples - answer_counts["correct_sample_ambig"],
            Final_Mislabeled_Subject = n_samples - answer_counts["correct_subject"],
            Final_Mislabeled_Subject_Ambig = n_samples - answer_counts["correct_subject_ambig"],
            NSA_Sample = (Initial_Mislabeled - Final_Mislabeled_Sample) / Initial_Mislabeled,
            NSA_Sample_Ambig = (Initial_Mislabeled - Final_Mislabeled_Sample_Ambig) / Initial_Mislabeled,
            NSA_Subject = (Initial_Mislabeled_Subject - Final_Mislabeled_Subject) / Initial_Mislabeled_Subject,
            NSA_Subject_Ambig = (Initial_Mislabeled_Subject - Final_Mislabeled_Subject_Ambig) / Initial_Mislabeled_Subject,
            Relabeled_Total = sum(relabeled_by_counts),
            Relabeled_By_Global = relabeled_by_counts["global"],
            Relabeled_By_Majority = relabeled_by_counts["majority"],
            Relabeled_By_Local = relabeled_by_counts["local"]
        )

    tsmsg("Saving final result and summary")
    qs_save(return_list, outfile)
    qs_save(return_list$result_summary, summary_outfile)
    tsmsg(glue("Job complete for {sim_name} after {job_walltime(as_string = TRUE)} (FOMO run time {run_time_string})"))
    invisible(TRUE)
}

run_job <- function(job_subtable, suppress_messages = FALSE, mem_limit_gb = NULL, ugly_env_hack = FALSE, largest_first = FALSE) {
    if (ugly_env_hack) {
        rctutils::tsmsg("GROSS UGLY HACK: Loading main script")
        suppressMessages(invisible(capture.output({
            ## Yes, apparently I have to explicitly load these
            ## packages even through sourcing the script should
            ## already load them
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
            library(forcats)
            library(fomo)
            library(R.utils)
            library(purrr)
            library(qs2)
            library(BiocParallel)
            library(future)
            library(furrr)
            library(future.batchtools)
            library(parallelly)
            source("/sc/arion/projects/mscic1/results/Ryan/fomo_sim_new/scripts/run_drams_grid.R")
        })))
        rctutils::tsmsg("END GROSS UGLY HACK")
    }
    ## withr::defer({
    ##     tsmsg("Sleeping 30 seconds at end of job for bpeek")
    ##     Sys.sleep(30)
    ## })
    ## tsmsg("Sleeping 30 seconds at start of job for bpeek")
    ## Sys.sleep(30)
    tsmsg("Running ", nrow(job_subtable) , " in this job.")
    wrapper_fun_1 <- identity
    if (suppress_messages) {
        wrapper_fun_1 <- suppressMessages
    }
    wrapper_fun_2 <- identity
    if (!is.null(mem_limit_gb)) {
        ## Some simulations are getting "stuck" in a memory leak. I
        ## don't think any valid simulation run should ever exceed 20
        ## GB.
        wrapper_fun_2 <- function(...) {
            eval_with_memory_limit(
                ...,
                mem_gb = mem_limit_gb,
                ## We don't actually need this, but it suppresses the
                ## warning
                seed = TRUE
            )
        }
    }
    results <- rep(NA, nrow(job_subtable))
    for (i in seq_len(nrow(job_subtable))) {
        job_params <- job_subtable[i,]
        job_params$outdir <- path_dir(job_params$summary_output_file)
        arg_names <- names(job_params) %>%
            intersect(names(formals(run_sim)))
        run_sim_arglist <- job_params[arg_names]
        results[i] <- tryCatch(
            wrapper_fun_2(wrapper_fun_1(do.call(run_sim, run_sim_arglist))),
            error = function(err) {
                tsmsg(
                    "ERROR: Simulation ", job_params$sim_name, " failed for some reason:\n",
                    conditionMessage(err)
                )
                FALSE
            }
        )
    }
    invisible(results)
}

## With a reduced grid, the max value used as a reference may not be
## in the grid, so we define it manually here
max_est_cost <- 40000^2 * 100000 + 100

## The maximum walltime you can submit is 144 hours, so we force the
## runtime estimate to be less than that, or else we can't submit the
## job.
max_est_runtime <- 143 * 3600

prepare_job_table <- function(full_grid, randomize_rows_sd = 50) {
    job_table <- full_grid %>%
        update_done() %>%
        mutate(
            ## I estimate that using only local search, runtime is
            ## O(n_mislabels^2 * n_samples), because local search
            ## iterations is O(n_mislables) and the time for each
            ## iteration is O(n_mislabels * n_samples).
            estimated_cost = n_mislabels^2 * n_samples + 100,
            ## Just scaling the above to specified ranges. For time,
            ## we add a constant 5 minutes for setup (see ugly hack
            ## above, plus LSF setup and batchtools setup).
            estimated_runtime = pmin(
                max_est_runtime,
                estimated_cost / max_est_cost * 60*60*24*5.5 + 60*5
            ),
            ## For memory, we add a constant 3 GB because even tiny
            ## jobs seem to get mem-killed at any lower than that.
            estimated_mem_gb = estimated_cost / max_est_cost * 4.5 + 3.5
        ) %>%
        filter(!done) %>%
        slice_sample(prop = 1) %>%
        arrange(estimated_cost) %>%
        ## We randomize the rows slightly so that if different LSF
        ## jobs are submitted with overlapping simulations planned,
        ## they will be less likely to run the same one at the same
        ## time.
        randomize_rows_slightly(randomize_sd = randomize_rows_sd)
    job_table
}

if (interactive()) try({
    job_table <- prepare_job_table(full_param_grid)
    print(job_table, width = Inf)
    print(with(job_table, table(n_subjects, fraction_mislabel)))    
})

if (FALSE) {
    ## Run this for continuous updates
    while (TRUE) {
        message();
        message();
        tsmsg("Current remaining jobs:");
        job_table <- prepare_job_table(full_param_grid)
        job_table %>%
            with(table(n_subjects, fraction_mislabel)) %>%
            print(zero.print = "-");
        Sys.sleep(60*5)
    }
}

run_jobs_local_serial <- function() {
    prev_sims_to_run <- Inf
    sims_to_run <- nrow(full_param_grid)
    for (i in 1:100) {
        tsmsg("Preparing job table")
        job_table <- prepare_job_table(full_param_grid)
        sims_to_run <- nrow(job_table)
        if (sims_to_run == 0) {
            tsmsg("Finished all simulations. Stopping.")
            break
        }
        if (sims_to_run == prev_sims_to_run) {
            tsmsg("Last loop did not complete any sims. Stopping.")
            break
        }
        tsmsg("Need to run ", nrow(job_table), " simulations")
        tsmsg("Running jobs serially on local CPU")
        result_list <- try(run_job(job_table))
        prev_sims_to_run <- sims_to_run
    }
}

run_jobs_local_parallel <- function(ncores = parallelly::availableCores()) {
    prev_sims_to_run <- Inf
    sims_to_run <- nrow(full_param_grid)
    for (i in 1:100) {
        tsmsg("Preparing job table")
        job_table <- prepare_job_table(full_param_grid)
        sims_to_run <- nrow(job_table)
        if (sims_to_run == 0) {
            tsmsg("Finished all simulations. Stopping.")
            break
        }
        if (sims_to_run == prev_sims_to_run) {
            tsmsg("Last loop did not complete any sims. Stopping.")
            break
        }
        tsmsg("Need to run ", nrow(job_table), " simulations")
        tsmsg("Running jobs on local CPUs")
        myparam <- MulticoreParam(ncores)
        myparam$force.GC <- TRUE
        bpprogressbar(myparam) <- TRUE
        ## Split in a round-robin fashion such that each core starts
        ## with small jobs and works its way up to big ones
        job_table$chunk <- rep(seq_len(bpworkers(myparam)), length.out = nrow(job_table))
        job_list <- job_table %>%
            split(.$chunk)
        try(result_list <- bplapply(job_list, run_job, suppress_messages = TRUE, mem_limit_gb = 20, BPPARAM = myparam))
        prev_sims_to_run <- sims_to_run
    }
}

run_jobs_lsf <- function(max_concurrent_jobs = 10000, resource_tier = 1) {
    prev_sims_to_run <- Inf
    sims_to_run <- nrow(full_param_grid)
    for (i in 1:100) {
        tsmsg("Preparing job table")
        job_table <- prepare_job_table(full_param_grid)
        sims_to_run <- nrow(job_table)
        if (sims_to_run == 0) {
            tsmsg("Finished all simulations. Stopping.")
            break
        }
        if (sims_to_run == prev_sims_to_run) {
            tsmsg("Last loop did not complete any sims. Stopping.")
            break
        }
        tsmsg("Using resource tier ", resource_tier)
        resources <- job_resource_tiers[resource_tier,]
        print(resources)
        tsmsg("Starting with ", nrow(job_table), " jobs")
        job_table <- job_table %>%
            mutate(allowed = (estimated_runtime / 3600 < resources$walltime_hours) & (estimated_mem_gb < resources$mem_gb))
        if (any(!job_table$allowed)) {
            tsmsg("Eliminated ", sum(!job_table$allowed), " simulations that don't fit into this tier's maximum walltime or memory.")
        }
        job_table <- job_table %>%
            filter(allowed)
        if (nrow(job_table) == 0) {
            warning("No more jobs can be run at this resource tier. Try moving up to tier ", resource_tier + 1)
            break
        }
        if (nrow(job_table) <= max_concurrent_jobs) {
            ## If we have enough jobs, just run each sim in its own
            ## LSF job
            job_table$chunk <- seq_len(nrow(job_table))
            tsmsg("Need to run ", nrow(job_table), " simulations.")
        } else {
            ## For jobs smaller than 1 hour, pack them into chunks of
            ## 1 hour each. (Larger ones just get their own jobs)
            target_walltime_hours <- min(resources$walltime_hours, 1)
            job_table <- job_table %>%
                ## This formula does not give an optimal "packing" of
                ## simulations into chunks, but it's close enough. The
                ## estimated runtime is approximate anyway.
                mutate(chunk = ceiling(cumsum(estimated_runtime / 3600) / target_walltime_hours) %>%
                           factor %>% as.numeric)
            tsmsg("Need to run ", nrow(job_table), " simulations, grouped by runtime into ", length(unique(job_table$chunk)), " LSF jobs.")
        }
        ## TODO
        ## if (largest_first) {
        ##     tsmsg("Running largest simulations first")
        ##     job_subtable <- job_subtable %>%
        ##         arrange(desc(estimated_cost))
        ## } else {
        ##     tsmsg("Running smallest simulations first")
        ##     job_subtable <- job_subtable %>%
        ##         arrange(estimated_cost)
        ## }
        n_chunks <- length(unique(job_table$chunk))
        if (n_chunks > max_concurrent_jobs) {
            job_table <- job_table %>%
                filter(chunk <= max_concurrent_jobs)
            tsmsg("Selected only the smallest ", max_concurrent_jobs, " LSF jobs containing ", nrow(job_table), " simulations.")
        }
        mem_to_request <- max(job_table$estimated_mem_gb)
        tsmsg("Requesting ", round(mem_to_request, digits = 2), " GB of memory for each LSF job")
        job_list <- job_table %>%
            split(.$chunk)
        tsmsg("Submitting jobs")
        packages_to_load <- search() %>%
            str_extract(rex(anything %if_prev_is% group(start, "package:"))) %>%
            na.omit() %>%
            rev()
        ## regArgs <- batchtoolsRegistryargs(packages = packages_to_load, file.dir = tempfile("batchtools"))
        myparam <- make_param(
            queue = resources$queue,
            walltime = resources$walltime_hours * 60 * 60,
            threads = 1,
            mem_per_cpu = mem_to_request * 1000,
            workers = length(job_list),
            stop.on.error = FALSE,
            log = FALSE,
            progressbar = TRUE## ,
            ## registryargs = regArgs
        )
        ## try(result_list <- bplapply_hack(job_list, run_job, BPPARAM = myparam))
        try(result_list <- bplapply(job_list, run_job, BPPARAM = myparam, ugly_env_hack = TRUE))
        prev_sims_to_run <- sims_to_run
    }
}

run_jobs_lsf_future <- function(max_concurrent_jobs = 10000, resource_tier = 1) {
    stop("BROKEN")
    prev_sims_to_run <- Inf
    sims_to_run <- nrow(full_param_grid)
    for (i in 1:100) {
        tsmsg("Preparing job table")
        job_table <- prepare_job_table(full_param_grid)
        sims_to_run <- nrow(job_table)
        if (sims_to_run == 0) {
            tsmsg("Finished all simulations. Stopping.")
            break
        }
        if (sims_to_run == prev_sims_to_run) {
            tsmsg("Last loop did not complete any sims. Stopping.")
            break
        }
        tsmsg("Using resouirce tier ", resource_tier)
        resources <- job_resource_tiers[resource_tier,]
        print(resources)
        tsmsg("Starting with ", nrow(job_table), " jobs")
        job_table <- job_table %>%
            mutate(allowed = (estimated_runtime / 3600 < resources$walltime_hours) & (estimated_mem_gb < resources$mem_gb))
        tsmsg("Eliminated ", sum(!job_table$allowed), " simulations that don't fit into this tier's maximum walltime or memory.")
        job_table <- job_table %>%
            filter(allowed) %>%
            mutate(chunk = ceiling(cumsum(estimated_runtime / 3600) / resources$walltime_hours) %>%
                       factor %>% as.numeric)
        if (nrow(job_table) == 0) {
            warning("No more jobs can be run at this resource tier. Try moving up to tier ", resource_tier + 1)
            break
        }
        tsmsg("Need to run ", nrow(job_table), " simulations, grouped by runtime into ", length(unique(job_table$chunk)), " LSF jobs.")
        job_table <- job_table %>%
            filter(chunk <= max_concurrent_jobs)
        n_chunks <- length(unique(job_table$chunk))
        if (n_chunks > max_concurrent_jobs) {
            tsmsg("Selected only the smallest ", max_concurrent_jobs, " LSF jobs containing ", nrow(job_table), " simulations.")
        }
        mem_to_request <- max(job_table$estimated_mem_gb)
        tsmsg("Requesting ", round(mem_to_request, digits = 2), " GB of memory for each LSF job")
        job_list <- job_table %>%
            split(.$chunk)
        tsmsg("Submitting jobs")
        plan_cluster_jobs <- tweak(batchtools_custom, resources = list(
            ## 24 hours; entirely dependent on how long it takes for child
            ## jobs to be scheduled.
            walltime = resources$walltime_hours * 60 * 60,
            threads_per_job = 1,
            memory = mem_to_request * 1000,
            queue = resources$queue,
            max.concurrent.jobs = max_concurrent_jobs
        ))
        plan(plan_cluster_jobs)
        try(result_list <- future_map(job_list, run_job))
    }
}

run_methods <- c(
    "run_jobs_local_serial()",
    "run_jobs_local_parallel()",
    "run_jobs_lsf(resource_tier = 1, max_concurrent_jobs = 10) # For testing",
    "run_jobs_lsf(resource_tier = 1, max_concurrent_jobs = 1000)",
    "run_jobs_lsf(resource_tier = 2, max_concurrent_jobs = 1000)",
    "run_jobs_lsf(resource_tier = 3, max_concurrent_jobs = 1000)",
    "run_jobs_lsf(resource_tier = 4, max_concurrent_jobs = 1000)"
)

tsmsg(
    "Select a run method:\n",
    str_c(run_methods, collapse = "\n")
)

## Code for finding invalid sims that were generated using the wrong
## code. These simulations have the wrong number of anchor samples
## and/or an overlap between anchor and ghost samples.
if (FALSE) {
    check_sim_for_anchor_issue <- function(sim_name) {
        sim_data_file <- path(
            "/sc/arion/projects/mscic1/results/Ryan/fomo_sim_new/fomo_results",
            str_c(sim_name, ".qs2")
        )
        if (!file_exists(sim_data_file)) {
            return(FALSE)
        }
        sim_data <- qs_read(sim_data_file)
        if (is.null(sim_data$sample_meta_data)) {
            ## Never got as far as making data, so no issue
            return(FALSE)
        }
        expected_n_anchors <- with(sim_data$parameters, as.integer(n_subjects * n_samples_per_subject * fraction_anchor))
        actual_anchors <- sim_data$anchor_samples
        actual_ghosts <- with(sim_data$sample_meta_data, Sample_ID[is.na(Genotype_Group_ID)])
        if (length(actual_anchors) != expected_n_anchors) {
            return(TRUE)
        } else if (any(actual_anchors %in% actual_ghosts)) {
            return(TRUE)
        } else {
            ## If neither of the above issues happened, then there's
            ## no issue
            return(FALSE)
        }
    }
    plan(multicore)
    delete_table <- full_param_grid %>%
        update_done() %>%
        filter(valid_params, done) %>%
        slice_sample(prop = 1) %>%
        arrange(seed, fraction_ghost) %>%
        mutate(NEED_DELETE = future_map_lgl(sim_name, check_sim_for_anchor_issue))
    to_delete_table <- delete_table %>%
        filter(NEED_DELETE)
}

## Check for invalid qs2 files
if (FALSE) {
    plan(multicore)
    delete_table <- full_param_grid %>%
        update_done() %>%
        filter(valid_params, done) %>%
        mutate(NEED_DELETE = !check_qs2_readable(summary_output_file))
}
