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
library(forcats)

library(future)
library(furrr)
library(future.batchtools)
library(parallelly)

setwd("[PROJECT_DIR]/fomo_sim")

workdir <- getwd()

source("scripts/common.R")

sim_output_dir <- path(workdir, "fomo_results")
dir_create(sim_output_dir)

## file_exists_fast <- function() # TODO?

individual_param_grids <- list(
    n_subjects = c(10, 25, 50, 100, 250, 500, 1000, 2500, 5000, 7500, 10000),
    n_samples_per_subject = seq.int(2, 10, by=1),
    n_label_domains = c(1, 2, 3, 4, 5, 10, 20),
    fraction_mislabel = c(seq.int(0.02, 0.20, by=0.02), 0.25, 0.30, 0.35, 0.40, 0.50),
    fraction_anchor = seq.int(0.00, 0.10, by=0.02),
    fraction_ghost = seq.int(0.00, 0.10, by=0.02),
    seed = gen_seeds(5, seed = 1986)
)

full_param_grid <- do.call(expand_grid, individual_param_grids) %>%
    mutate(
        n_samples = n_subjects * n_samples_per_subject,
        n_mislabels = floor(fraction_mislabel * n_samples),
        ## We need at least 2 mislabels to make a swap (not simulating
        ## indels). Note that there are other more complex valid-ness
        ## conditions that will be discovered empirically.
        valid_params = n_mislabels >= 2,
        sim_name = glue("Sub{n_subjects}-SPS{n_samples_per_subject}-Dom{n_label_domains}-MFrac{fraction_mislabel}-AFrac{fraction_anchor}-GFrac{fraction_ghost}-Seed{seed}"),
        summary_output_file = path(sim_output_dir, glue("summary_{sim_name}.qs2"))
    ) %>%
    update_done() %>%
    ## mutate(
    ##     done = coalesce(file_size(summary_output_file) > 0, FALSE)
    ## ) %>%
    ## Sort the easiest ones first, hardest ones last (approximately)
    arrange(
        n_mislabels,
        fraction_mislabel,
        desc(n_label_domains)
    )
assert_that(!anyDuplicated(full_param_grid$sim_name))

## chunk_weighted <- function(x, chunk_size, prefix = "chunk") {
##     chunks <- rep_along(x, NA_integer_)
##     chunk <- 1
##     chunk_start <- 1
##     while(chunk_start <= length(x)) {
##         chunk_end <- max(chunk_start, sum(cumsum(x) <= chunk_size))
##         chunk_i <- seq(from = chunk_start, to = chunk_end)
##         chunks[chunk_i] <- chunk
##         x[chunk_i] <- 0
##         chunk <- chunk + 1
##         chunk_start <- chunk_end + 1
##     }
##     chunks <- as.numeric(factor(chunks))
##     chunk_names <- generate_ids(prefix, length(chunks))
##     return(chunk_names[chunks])
## }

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
            library(fomo)
            library(R.utils)
            library(purrr)
            library(qs2)
            library(BiocParallel)
            library(future)
            library(furrr)
            library(future.batchtools)
            library(parallelly)
            source("/sc/arion/projects/mscic1/results/Ryan/fomo_sim_new/scripts/run_main_grid.R")
        })))
        rctutils::tsmsg("END GROSS UGLY HACK")
    }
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
        ## log_file_path <- path(job_params$outdir, str_c(sim_name, ".log"))
        ## log_file <- file(log_file_path, open = "wt")
        results[i] <- tryCatch(
            wrapper_fun_2(wrapper_fun_1({
                ## withr::with_output_sink(log_file, withr::with_message_sink(log_file, {
                    do.call(run_sim, run_sim_arglist)
                ## }))
            })),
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

prepare_job_table <- function(full_grid, randomize_rows_sd = 10) {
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
            ## For memory, we add a constant because even tiny jobs
            ## seem to get mem-killed at any lower than that.
            estimated_mem_gb = estimated_cost / max_est_cost * 4 + 6
        ) %>%
        filter(!done) %>%
        slice_sample(prop = 1) %>%
        ## arrange(desc(fraction_mislabel), desc(n_samples), desc(n_subjects), desc(estimated_cost)) %>%
        arrange(estimated_cost) %>%
        ## We randomize the rows slightly so that if different LSF
        ## jobs are submitted with overlapping simulations planned,
        ## they will be less likely to run the same one at the same
        ## time.
        randomize_rows_slightly(randomize_sd = randomize_rows_sd)
    job_table
}

job_table <- prepare_job_table(full_param_grid)
print(job_table, width = Inf)
print(with(job_table, table(n_subjects, fraction_mislabel)))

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
        tsmsg("Running jobs serially on local CPU:")
        print(with(job_table, table(n_subjects, fraction_mislabel)))
        result_list <- try(run_job(job_table))
        prev_sims_to_run <- sims_to_run
    }
}

run_jobs_local_parallel <- function(ncores = parallelly::availableCores(), mem_limit_gb = 20) {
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
        tsmsg("Running jobs on local CPUs:")
        print(with(job_table, table(n_subjects, fraction_mislabel)))
        myparam <- MulticoreParam(ncores)
        myparam$force.GC <- TRUE
        bpprogressbar(myparam) <- TRUE
        ## Split in a round-robin fashion such that each core starts
        ## with small jobs and works its way up to big ones
        job_table$chunk <- rep(seq_len(bpworkers(myparam)), length.out = nrow(job_table))
        job_list <- job_table %>%
            split(.$chunk)
        try(result_list <- bplapply(job_list, run_job, suppress_messages = TRUE, mem_limit_gb = mem_limit_gb, BPPARAM = myparam))
        prev_sims_to_run <- sims_to_run
    }
}

run_jobs_lsf <- function(max_concurrent_jobs = 10000, resource_tier = 1) {
    prev_sims_to_run <- Inf
    sims_to_run <- nrow(full_param_grid)
    for (i in 1:100) {
        tsmsg("Preparing job table")
        job_table <- prepare_job_table(full_param_grid)
        tsmsg("Found ", nrow(job_table), " unfinished jobs.")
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
            filter(allowed) %>%
            arrange(estimated_runtime)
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
        n_chunks <- length(unique(job_table$chunk))
        if (n_chunks > max_concurrent_jobs) {
            job_table <- job_table %>%
                filter(chunk <= max_concurrent_jobs) %>%
                ## Out of the selected chunks, run the largest ones
                ## first
                arrange(desc(estimated_runtime)) %>%
                randomize_rows_slightly(10) %>%
                ## Relabel chunks in new order
                mutate(chunk = chunk %>% as.character %>% fct_inorder %>% as.numeric)
            tsmsg("Selected only the smallest ", max_concurrent_jobs, " LSF jobs containing ", nrow(job_table), " simulations.")
        }
        mem_to_request <- max(job_table$estimated_mem_gb)
        tsmsg("Requesting ", round(mem_to_request, digits = 2), " GB of memory for each LSF job")
        job_list <- job_table %>%
            split(.$chunk)
        tsmsg("Submitting jobs:")
        print(with(job_table, table(n_subjects, fraction_mislabel)))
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
    "run_jobs_lsf(resource_tier = 1, max_concurrent_jobs = 10000)",
    "run_jobs_lsf(resource_tier = 2, max_concurrent_jobs = 10000)",
    "run_jobs_lsf(resource_tier = 3, max_concurrent_jobs = 10000)",
    "run_jobs_lsf(resource_tier = 4, max_concurrent_jobs = 10000)"
)

tsmsg(
    "Select a run method:\n",
    str_c(run_methods, collapse = "\n")
)
