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
library(extraDistr)

library(future)
library(furrr)
library(future.batchtools)
library(parallelly)

list.files.fast <- function(path = ".", full.names = FALSE) {
    withr::with_tempfile("tempf", {
        processx::run(
            "find", c(path, "-mindepth", "1", "-maxdepth", "1"),
            stdout = tempf
        )
        files <- readr::read_lines(tempf)
        if (!full.names) {
            files <- fs::path_file(files)
        }
        return(files)
    })
}

check_qs2_readable <- function(fname) {
    ## "Vectorize"
    if (length(fname) != 1) {
        return(future_map_lgl(fname, check_qs2_readable))
    }
    if (!file_exists(fname)) {
        return(FALSE)
    } else {
        tryCatch({
            qs_read(fname)
            TRUE
        },
        error = \(e) FALSE
        )
    }
}

## Given a single initial seed, generate a sequence of random integers
## to be used as e.g. seeds for each of several steps in a simulation.
gen_seeds <- function(n = 1, seed) {
    if (!missing(seed)) {
        local_seed(seed)
    }
    rdunif(n, min = -.Machine$integer.max, max = .Machine$integer.max)
}


## Return an index vector that "slightly" reorders the thing being
## indexed. "Slightly" means that each element will (probably) not be
## moved very far from its initial position.
randomize_indices_slightly <- function(n, randomize_sd) {
    initial_index <- seq_len(n)
    shift <- rnorm(n, sd = randomize_sd)
    order(initial_index + shift)
}

## Moderately randomize the row order of a data frame (or anything else with rows)
randomize_rows_slightly <- function(x, randomize_sd) {
    if (randomize_sd == 0 || nrow(x) <= 1) {
        return(x)
    }
    reordering_index <- randomize_indices_slightly(nrow(x), randomize_sd)
    return(x[reordering_index,, drop = FALSE])
}

## Hack that manually sends the entire global env and loaded
## packages to the workers
bplapply_hack <- function (X, FUN, ..., BPREDO = list(), BPPARAM = bpparam(),
                           BPOPTIONS = bpoptions(), .envir = .GlobalEnv,
                           .vars_to_export = names(.envir)) {
    with_tempfile("tempf", {
        WRAPPER_FUN <- FUN
        if (is(BPPARAM, "BatchtoolsParam")) {
            tsmsg("Applying environment hack to bplapply")
            packages_to_load <- search() %>%
                str_extract(rex(anything %if_prev_is% group(start, "package:"))) %>%
                na.omit() %>%
                rev()
            BPPARAM$registryargs$packages <- unique(unlist(c(
                BPPARAM$registryargs$packages,
                packages_to_load
            )))
            if (is.list(.vars_to_export)) {
                var_list_to_export <- .vars_to_export
            } else {
                .vars_to_export <- intersect(.vars_to_export, names(.envir))
                .vars_to_export <- setdiff(.vars_to_export, c('.GlobalEnv','.Random.seed'))
                var_list_to_export <- mget(.vars_to_export, envir = .envir)
            }
            assert_that(is_named2(var_list_to_export))
            ## tsmsg("Saving environment for workers to temp file: ", deparse1(tempf))
            ## tsmsg("Environment includes:\n", str_c(deparse(sort(names(var_list_to_export))), collapse = "\n"))
            qs_save(var_list_to_export, tempf)
            WRAPPER_FUN <- function(...) {
                library(qs2)
                library(rctutils)
                ## tsmsg("Loading packages: ", deparse1(packages_to_load))
                for (pkg in packages_to_load) {
                    library(pkg, character.only = TRUE)
                }
                ## tsmsg("Reading saved environment from: ", deparse1(tempf))
                loaded_vars <- qs_read(tempf)
                fun_env <- environment(FUN)
                for (i in names(loaded_vars)) {
                    fun_env[[i]] <- loaded_vars[[i]]
                }
                ## tsmsg("Running FUN")
                FUN(...)
            }
        }
        bplapply(X = X, FUN = WRAPPER_FUN, ..., BPREDO = BPREDO, BPPARAM = BPPARAM, BPOPTIONS = BPOPTIONS)
    })
}

## Written by ChatGPT, modified by RCT
eval_with_memory_limit <- function(expr, envir = parent.frame(), ..., memory, mem_gb, poll_interval = 1) {
    expr <- substitute(expr)

    if (missing(memory)) {
        memory = mem_gb * 1024^3
    }

    if (!is.numeric(memory) || length(memory) != 1L ||
        !is.finite(memory) || memory <= 0) {
        stop("`memory` must be a positive number of bytes.")
    }

    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)

    # Each callr future gets a fresh R process.
    future::plan(future.callr::callr)

    # Splice the user's expression directly into the expression passed
    # to future(), so that future's normal global discovery can
    # inspect it.
    future_expr <- bquote({
        current_rlimit <- unix::rlimit_as()

        if (.(memory) > current_rlimit$max) {
            stop(
                sprintf(
                    paste0(
                        "Requested memory limit (%.1f MB) exceeds the ",
                        "current hard RLIMIT_AS limit (%.1f MB)."
                    ),
                    .(memory) / 1024^2,
                    current_rlimit$max / 1024^2
                )
            )
        }

        # Set the child's soft limit, leaving the hard limit
        # unchanged.
        unix::rlimit_as(cur = .(memory))

        # Evaluate the user's expression.
        .(expr)
    })

    f <- future::future(
        future_expr,
        envir = envir,
        substitute = FALSE,
        ...
    )

    # Poll the future so that early-signal conditions, including messages,
    # are relayed to the calling R session while the child is running.
    while (!future::resolved(f)) {
        Sys.sleep(poll_interval)
    }

    future::value(f)
}

MinervaParam <- function(...,
                         workers = 500,
                         template = batchtools::findTemplateFile("lsf"),
                         registryargs = batchtoolsRegistryargs(file.dir = tempfile("batchtools")),
                         conf.file = fs::path_expand("~/.batchtools.conf.R")) {
    if (is.null(conf.file)) {
        stop("Need conf.file")
    }
    registryargs$conf.file <- conf.file
    bt_conf <- within(list(), {
        source(conf.file, local = TRUE)
    })
    myargs <- list(
        cluster = "lsf",
        workers = workers,
        registryargs = registryargs,
        template = template,
        ...
    )
    param <- suppressMessages(do.call(BatchtoolsParam, myargs))
    if (!is.null(bt_conf$default.resources)) {
        merged_resources <- bt_conf$default.resources
        merged_resources[names(param$resources)] <- param$resources
        param$resources <- merged_resources
    }
    bpstart(param)
    if (!is.null(bt_conf$cluster.functions)) {
        param$registry$cluster.functions <- bt_conf$cluster.functions
    }
    param
}

make_param <- function(walltime = 30*60, threads = 1, mem_per_cpu = 5000, workers = 100, queue = "express", priority = 50, ...) {
    MinervaParam(
        workers = workers,
        resources = list(
            queue = queue,
            walltime = walltime,
            memory = mem_per_cpu,
            threads_per_job = threads,
            priority = priority
        ),
        ...
    )
}

local({
    n_subjects_per_group = 5000
    n_samples_per_group = n_subjects_per_group * 10
    n_label_domains = 20
    n_mislabels = n_samples_per_group * 2 * 0.4
    seed = 1986
})

sim_mislabeled_sample_meta_data <- function (
                                             n_subjects_per_group,
                                             n_samples_per_group,
                                             n_label_domains,
                                             n_mislabels,
                                             seed
                                             ) {
    if (!missing(seed)) {
        local_seed(seed)
    }

    n_samples <- 2 * n_samples_per_group

    assert_that(
        n_subjects_per_group > 1,
        n_samples_per_group >= n_subjects_per_group,
        n_label_domains >= 0,
        n_mislabels >= 0 & n_mislabels != 1,
        n_mislabels <= n_samples
    )

    ## Generate the subjects
    ctrl_subjects <- generate_ids("Ctrl", n_subjects_per_group)
    case_subjects <- generate_ids("Case", n_subjects_per_group)
    subject_meta_table <- tibble(
        Subject_ID = c(ctrl_subjects, case_subjects),
        n_samples = 1
    )

    ## Determine number of samples per subject
    addl_samples <- c(
        table(sample(ctrl_subjects, n_samples_per_group - n_subjects_per_group, replace = TRUE)),
        table(sample(case_subjects, n_samples_per_group - n_subjects_per_group, replace = TRUE))) %>%
        as.data.frame() %>%
        rename(c("addl_samples" = "."))
    addl_samples$Subject_ID <- rownames(addl_samples)
    subject_meta_table %<>%
        left_join(addl_samples, by="Subject_ID") %>%
        replace_na(list(addl_samples=0)) %>%
        mutate(
            n_samples = n_samples + addl_samples
        ) %>% select(-addl_samples)

    ## Generate the samples
    genotype_digit_format <- str_c("%0", digits(2*n_subjects_per_group), "i")
    sample_meta_data <- tibble(
        Subject_ID = rep.int(subject_meta_table$Subject_ID, times=subject_meta_table$n_samples)
    ) %>%
        group_by( Subject_ID ) %>%
        mutate(
            Sample_ID = generate_ids(str_c(Subject_ID, "_Sample"), n(), num_digits=digits(max(subject_meta_table$n_samples)))
        ) %>%
        ungroup() %>%
        left_join(
            subject_meta_table, by="Subject_ID"
        ) %>%
        mutate(
            True_Sample_ID = Sample_ID,
            True_Subject_ID = Subject_ID,
            Genotype_Group_ID = str_c("Genotype_Group", sprintf(genotype_digit_format, (as.numeric(factor(True_Subject_ID))))),
            Mislabeled = FALSE,
            Mislabeled_Subject = FALSE
        ) %>%
        select(-n_samples) %>%
        relocate(Sample_ID)

    label_domains = data.frame(Sample_ID=sample_meta_data$Sample_ID)
    if (n_label_domains > 0) {
        label_domain_groups <- generate_ids("Label_Domain", n_label_domains)
        label_domains[["Label_Domain"]] <- as.factor(sample(label_domain_groups, nrow(sample_meta_data), replace=TRUE))
    }

    sample_meta_data <- as.data.frame(sample_meta_data)
    label_domains <- as.data.frame(label_domains)

    ## Create mislabeled samples
    tsmsg("Swapping samples to create mislabels")
    ## A few seeds result in pathological cases where the exact
    ## specified number of mislabels cannot be generated. To get
    ## around this, we simply retry several times with different seeds
    ## (deterministically generated from the existing seeded RNG
    ## stream). If we still can't do it after several tries, then we
    ## eventually give up.
    genswap_success <- FALSE
    genswap_seeds <- gen_seeds(10)
    for (i in seq_along(genswap_seeds)) {
        tsmsg("Attempt ", i, " at generating mislabels, with seed = ", genswap_seeds[i])
        new_sample_meta_data <- try(with_seed(genswap_seeds[i], {
            genswaps_random_with_replacement(sample_meta_data, n_mislabels, label_domains)
        }))
        if (!is(new_sample_meta_data, "try-error")) {
            sample_meta_data <- new_sample_meta_data
            genswap_success <- TRUE
            break
        }
    }
    if (!genswap_success) {
        tsmsg("Final attempt at generating mislabels")
        ## Try one more time and let the error get thrown this time
        sample_meta_data <- genswaps_random_with_replacement(sample_meta_data, n_mislabels, label_domains)
        genswap_success <- TRUE
    }

    return(list(sample_meta_data = sample_meta_data, label_domains = label_domains))
}

digits <- function(x, base = 10) {
    1 + floor(log(x, base = base))
}

generate_ids <- function(prefix, n, num_digits=digits(max(n))) {
    if (length(n) == 1) {
        if (n <= 0) {
            return(character(0))
        }
        n <- seq_len(n)
    }
    digit_format <- str_c("%0", num_digits, "i")
    str_c(prefix, sprintf(digit_format, n))
}

swap_sample_labels <- function(sample_meta_data, swaps, additional_label_columns = NULL) {
    if (nrow(swaps) == 0) {return(sample_meta_data)}

    unexpected_samples <- setdiff(unique(unlist(swaps)), sample_meta_data$Sample_ID)
    assert_that(
        length(unexpected_samples) == 0,
        msg = glue("Cannot swap samples that aren't part of Sample_ID set:\n{deparse1(head(unexpected_samples, 5))}")
    )

    ## Note: This CANNOT be vectorized because the indices for each
    ## swap need to be computed AFTER performing the previous swaps.
    for (row in seq_len(nrow(swaps))) {
        swap_indices <- match(
            unlist(swaps[row,c("from", "to")]),
            sample_meta_data$Sample_ID
        )
        ## Note the index orders
        label_columns <- unique(c("Sample_ID", "Subject_ID", additional_label_columns))
        sample_meta_data[swap_indices, label_columns] <- 
            sample_meta_data[rev(swap_indices), label_columns]
    }
    sample_meta_data <- sample_meta_data %>%
        mutate(
            Mislabeled = Sample_ID != True_Sample_ID,
            Mislabeled_Subject = Subject_ID != True_Subject_ID
        )
    return(sample_meta_data)
}

genswaps_random_with_replacement <- function
(
    sample_meta_data,
    n_mislabels,
    label_domains,
    max_rounds = 500,
    initial_rounds = 50,
    additional_label_columns = NULL
) {
    ## Figure out the maximum number of new mislabels you can make
    ## since samples that are singletons in their label_domains cannot be mislabeled
    label_domains_counts <- label_domains %>%
        group_by(Label_Domain) %>%
        summarize(n_samples = n(), prob = n_samples/nrow(label_domains))
    ## Pathological case: If all label domains have either 1 or 2
    ## samples, then generating an odd number of swaps is impossible.
    ## (This case would also fail below, but we can skip a lot of
    ## pointless computation by checking a simple criterion here.)
    if (all(label_domains_counts$n_samples <= 2) && (n_mislabels %% 2 != 0)) {
        stop("Cannot generate an odd number of mislabels with the given label domains.")
    }
    all_label_domains <- label_domains_counts$Label_Domain
    single_vertex_label_domains <- label_domains_counts[label_domains_counts$n_samples == 1, "Label_Domain"]
    eligible_label_domains <- all_label_domains[!(all_label_domains %in% single_vertex_label_domains)]
    single_vertices <- label_domains[label_domains$Label_Domain %in% single_vertex_label_domains, "Sample_ID"]
    n_correct_labels <- nrow(sample_meta_data %>% filter(!Mislabeled))
    n_max_new_mislabels <- n_correct_labels - length(single_vertices)
    assert_that(n_mislabels <= n_max_new_mislabels,
                msg = glue("Can't generate {n_mislabels} new mislabels, max that can be generated is {n_max_new_mislabels}"))
    ## Overall strategy: Each round, we randomly generate an excess of
    ## candidate swaps and then downsample to the largest subset that
    ## we can with zero risk of overshooting our target. Because
    ## sometimes the same sample will be swapped multiple times, the
    ## actual number of mislabels generated will likely be less than
    ## the target, so we run multiple rounds until we hit our target.
    ## In early rounds, swapping is completely random. At later
    ## rounds, we bias the selection to only swaps that generate new
    ## mislabels (i.e. prioritizing never-mislabeled samples) in order
    ## to hit the target number of mislabels faster.
    n_curr_mislabels <- nrow(sample_meta_data %>% filter(Mislabeled))
    n_goal_mislabels <- n_curr_mislabels + n_mislabels
    round_number <- 1
    while (n_curr_mislabels < n_goal_mislabels && round_number <= max_rounds) {
        tsmsg("Generating swaps, round ", round_number)
        sample_mislabels <- sample_meta_data$Sample_ID[sample_meta_data$Mislabeled]
        ## Number of mislabels we still need to generate
        n_new_mislabels <- n_goal_mislabels - n_curr_mislabels
        ## Decide how many mislabels to aim for within each label domain
        sampled_label_domains <- sample(
            eligible_label_domains,
            size = n_new_mislabels,
            replace = TRUE,
            prob = label_domains_counts$prob
        )
        ## Generate a large pool of potential swaps distributed
        ## proportionally among all swappable label domains
        sample_counts <- 5*2*table(sampled_label_domains)
        samples_to_swap <- c()
        for (label_domain_name in names(sample_counts)) {
            num_to_sample <- sample_counts[label_domain_name]
            new_samples_to_swap <- label_domains %>%
                filter(Label_Domain == label_domain_name) %>%
                pull(Sample_ID) %>%
                sample(size = num_to_sample, replace=TRUE)
            samples_to_swap <- c(samples_to_swap, new_samples_to_swap)
        }
        edges <- matrix(samples_to_swap, ncol = 2, byrow = TRUE) %>%
            as.data.frame()
        colnames(edges) <- c("from", "to")
        edges <- edges %>%
            ## Remove self-swaps
            filter(from != to) %>%
            ## Remove duplicate swaps, since selecting both would be
            ## equivalent to not swapping at all.
            distinct() %>%
            mutate(
                from_mislabeled = from %in% sample_mislabels,
                to_mislabeled = to %in% sample_mislabels,
                n_mislabels = from_mislabeled + to_mislabeled
            )
        if (round_number > initial_rounds) {
            ## If we're in "try-hard" mode, only accept swaps that
            ## generate 2 new mislabels (unless we only need 1 more
            ## mislabel, in which case only accept swaps that generate
            ## 1 new mislabel).
            if (n_new_mislabels == 1) {
                edges <- edges %>% filter(n_mislabels == 1)
                if (nrow(edges) == 0) {
                    ## Fallback: manually pick a valid swap of 1
                    ## mislabeled and 1 non-mislabeled sample, since
                    ## picking pairs at random may be very unlikely to
                    ## generate this.
                    sample_not_mislabels <- setdiff(
                        sample_meta_data$Sample_ID,
                        sample_mislabels
                    )
                    ## This assertion should always succeed given the
                    ## paramter grid used.
                    assert_that(
                        length(sample_mislabels) > 0,
                        length(sample_not_mislabels) > 0,
                        msg = "Cannot find at least one mislabeled sample and one non-mislabeled sample when choosing final swap. This probably indicates a bug or pathological parameters."
                    )
                    ## Search all domains in random order for a valid
                    ## swap
                    domain_samples <- split(label_domains$Sample_ID, label_domains$Label_Domain)
                    selected_swap <- NULL
                    for (dom in unique(sampled_label_domains)) {
                        domain_sample_mislabels <- intersect(sample_mislabels, domain_samples)
                        domain_sample_not_mislabels <- intersect(sample_not_mislabels, domain_samples)
                        if (length(domain_sample_mislabels) > 0 && length(domain_sample_not_mislabels) > 0) {
                            selected_swap <- c(
                                sample(domain_sample_mislabels, 1),
                                sample(domain_sample_not_mislabels, 1)
                            )
                            break # Breaking out of the domain for loop
                        }
                    }
                    if (is.null(selected_swap)) {
                        ## This case probably only occurs if every
                        ## label domain is either 100% mislabeled or
                        ## 0% mislabeled, such that no single swap can
                        ## increase the number of mislabels by exactly
                        ## 1.
                        warning("Generated 1 fewer mislabel than specified.")
                        break # Breaking out of the main while loop
                    }
                    stop("UNIMPLEMENTED")
                }
            } else {
                ## Pick only swaps that generate 2 new mislabels
                edges <- edges %>% filter(n_mislabels == 0)
            }
        }
        edges_swap_order <- edges %>%
            mutate(potential_new_mislabels = 2 - n_mislabels) %>%
            ## This filter only applies if we're down to one last
            ## mislabel needed
            filter(potential_new_mislabels <= n_new_mislabels) %>%
            slice_sample(prop = 1) %>%
            mutate(cumulative_potential_new_mislabels = cumsum(potential_new_mislabels))
        ## If we failed to generate any valid candidate swaps, skip to
        ## the next round
        if (nrow(edges_swap_order) == 0) {
            round_number <- round_number + 1
            next
        }
        while(nrow(edges_swap_order) > 0 && n_new_mislabels > 0) {
            edges_to_swap <- edges_swap_order %>%
                filter(cumulative_potential_new_mislabels <= n_new_mislabels) %>%
                select(from, to)
            if (nrow(edges_to_swap) > 0) {
                tsmsg("Need to generate ", n_new_mislabels, " additional mislabels.")
                tsmsg("Performing ", nrow(edges_to_swap), " swap", if(nrow(edges_to_swap) > 1) "s")
                sample_meta_data <- swap_sample_labels(sample_meta_data, edges_to_swap, additional_label_columns)
                n_curr_mislabels <- sum(sample_meta_data$Mislabeled)
                edges_swap_order <- edges_swap_order[-seq_len(nrow(edges_to_swap)),, drop = FALSE] %>%
                    mutate(cumulative_potential_new_mislabels = cumsum(potential_new_mislabels))
                n_new_mislabels <- n_goal_mislabels - n_curr_mislabels
            } else {
                break
            }
        }
        round_number <- round_number + 1
        n_curr_mislabels <- sum(sample_meta_data$Mislabeled)
    }
    if (n_new_mislabels > 0) {
        ## If we can't hit the target mislabel count by now, it
        ## probably means we have some pathologically constrained case
        ## where it isn't possible to hit the target mislabel count.
        stop("Target mislabel count was ", n_goal_mislabels , " but only ", n_curr_mislabels, " mislabels could be generated in ", max_rounds, " rounds.")
    }
    return(sample_meta_data)
}

## Test params
local({
    n_subjects = 100
    n_samples_per_subject = 10
    n_label_domains = 1
    fraction_mislabel = 0.4
    fraction_anchor = 0.00
    fraction_ghost = 0.02
    seed = 1988
    sim_name = "test"
    use_global = TRUE
    use_majority = TRUE
    use_local = TRUE
    global_ghost_penalty = 1.5
    global_deletion_penalty = 4
    outdir = local_tempdir()
    args_list = list(
        n_subjects = n_subjects,
        n_samples_per_subject = n_samples_per_subject,
        n_label_domains = n_label_domains,
        fraction_mislabel = fraction_mislabel,
        fraction_anchor = fraction_anchor,
        fraction_ghost = fraction_ghost,
        seed = seed,
        sim_name = sim_name,
        outdir = outdir,
        use_global = TRUE,
        use_majority = TRUE,
        use_local = TRUE,
        global_ghost_penalty = 1.5,
        global_deletion_penalty = 4
    )
})

run_sim <- function(
                    n_subjects,
                    n_samples_per_subject,
                    n_label_domains,
                    fraction_mislabel,
                    fraction_anchor,
                    fraction_ghost,
                    seed,
                    ## solveEnsemble defaults
                    use_global = TRUE,
                    use_majority = TRUE,
                    use_local = TRUE,
                    global_ghost_penalty = 1.5,
                    global_deletion_penalty = 4,
                    sim_name = "unnamed_simulation",
                    outdir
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
            Relabeled_By_Local = NA_integer_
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
            n_subjects_per_group = n_subjects_per_group,
            n_samples_per_group = n_samples_per_group,
            n_label_domains = n_label_domains,
            n_mislabels = n_mislabels,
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
    }, error = function(...) {
        tsmsg("ERROR: Failed to simulate data. Simulation parameters may be incompatible.")
        FALSE
    })
    return_list$result_summary$valid_parameters <- return_list$valid_parameters

    if (!return_list$valid_parameters) {
        tsmsg("Not running FOMO for ", sim_name)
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

    tsmsg("Saving initial setup")
    qs_save(return_list, outfile)

    tsmsg("Finished simulating data. Starting FOMO run at ", job_walltime(as_string = TRUE), " into job.")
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
                ## random variation in tie-breaking behavior even
                ## across simulations with coincidentally equivalent
                ## topologies.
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


## system.time(x <- do.call(run_sim, mget(names(formals(run_sim)))))

job_resource_tiers <- tibble(
    walltime_hours = c(12, 24*4, 144, 144),
    ## Longer walltime requires premium queue
    queue = if_else(walltime_hours <= 12, "express", "premium"),
    ## 20 GB should be enough to solve the largest cases according to
    ## my tests
    mem_gb = c(5, 5, 10, 20),
    )

make_tier_param <- function(tier_num, ...) {
    if (tier_num > nrow(job_resource_tiers)) {
        warning("Using max available tier")
        tier_num <- nrow(job_resource_tiers)
    }
    packages_to_load <- search() %>%
        str_extract(rex(anything %if_prev_is% group(start, "package:"))) %>%
        na.omit() %>%
        rev()
    regArgs <- batchtoolsRegistryargs(packages = packages_to_load, file.dir = tempfile("batchtools"))
    make_param(
        walltime = job_resource_tiers$walltime_hours[tier_num] * 60 * 60,
        threads = 1,
        mem_per_cpu = job_resource_tiers$mem_gb[tier_num] * 1000,
        queue = job_resource_tiers$queue[tier_num],
        registryargs = regArgs,
        ...
    )
}

## Function to update the done column as quickly as possible
## considering we need to check the existince of 1.7M files
update_done <- function(x, fname_column = "summary_output_file", done_column = "done", check_non_empty = FALSE, check_all = FALSE) {
    fnames <- x[[fname_column]]
    assert_that(
        is.character(fnames),
        !anyNA(fnames)
    )
    done <- as.logical(x[[done_column]])
    if (length(done) == 0) {
        done <- rep_along(fnames, FALSE)
    }
    assert_that(length(done) == length(fnames))
    if (check_all) {
        to_check <- rep_along(fnames, TRUE)
    } else {
        to_check <- !done
    }
    if (check_non_empty) {
        x[[done_column]][to_check] <- coalesce(file_size(fnames[to_check]) > 0, FALSE)
    } else {
        dir_names <- unique(path_dir(fnames[to_check]))
        listed_files <- list.files.fast(dir_names, full.names = TRUE)
        x[[done_column]][to_check] <- fnames[to_check] %in% listed_files
    }
    x
}
