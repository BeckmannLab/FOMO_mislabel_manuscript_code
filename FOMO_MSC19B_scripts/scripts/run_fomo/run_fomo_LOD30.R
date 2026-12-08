library(magrittr)
library(tidyverse)
library(fs)
library(rex)
library(assertthat)
library(openxlsx)
library(qs2)

library(fomo)

sample_meta_table <- read_csv("[PROJECT_DIR]/MSCBB/all_files/sample_metadata_df.csv")
crosscheck_results_table <- read_csv("[PROJECT_DIR]/MSCBB/all_files/all_merged_non_ghost_crosscheck_output_df.csv")

estimate_n_mislabels(sample_meta_table$Labeled_Sex, sample_meta_table$Genotyped_Sex)

estimate_n_mislabels(sample_meta_table$Labeled_Sex, sample_meta_table$Genotyped_Sex, return_fraction = TRUE)


sample_meta_table %>%
    filter(!Ghost) %>%
    split(.$Label_Domain) %>%
    lapply(\(x) estimate_n_mislabels(x$Labeled_Sex, x$Genotyped_Sex, return_fraction = TRUE))

sample_meta_table %>%
    filter(!Ghost) %>%
    split(.$Label_Domain) %>%
    sapply(\(x) estimate_n_mislabels(x$Labeled_Sex, x$Genotyped_Sex, return_fraction = FALSE))

sample_meta_table %>%
    filter(!Ghost) %>%
    split(.$Label_Domain) %>%
    sapply(\(x) estimate_n_mislabels(x$Labeled_Sex, x$Genotyped_Sex, return_fraction = FALSE)) %>%
    sum

sample_meta_table %>%
    split(.$Label_Domain) %>%
    lapply(\(x) x %$% table(Labeled_Sex, Genotyped_Sex))

## Sample stats
x <- sample_meta_table %>%
    filter(!Ghost) %>%
    group_by(Subject_ID) %>%
    summarise(
        n = n(),
        n_pairs = n * (n-1) / 2
    )

x <- sample_meta_table %>%
    group_by(Label_Domain) %>%
    summarise(
        n_samples = n(),
        n_subjects = length(unique(Subject_ID)),
        mean_n_samples_per_subject = n_samples / n_subjects,
        median_samples_per_subject = median(table(Subject_ID))
    )

xg <- sample_meta_table %>%
    filter(!Ghost) %>%
    group_by(Label_Domain) %>%
    summarise(
        n_samples = n(),
        n_subjects = length(unique(Subject_ID)),
        mean_samples_per_subject = n_samples / n_subjects,
        median_samples_per_subject = median(table(Subject_ID))
    )


xgt <- sample_meta_table %>%
    filter(!Ghost) %>%
    summarise(
        n_samples = n(),
        n_subjects = length(unique(Subject_ID)),
        mean_samples_per_subject = n_samples / n_subjects,
        median_samples_per_subject = median(table(Subject_ID))
    )

crosscheck_results_table %>%
    mutate(
        ## Code redacted due to reference to internal ID details
        subjectA = stop("Redacted code for extracting subjectA from sampleA"),
        subjectB = stop("Redacted code for extracting subjectB from sampleB"),
        Expected_Match = subjectA == subjectB
    ) %>%
    split(.$Expected_Match) %>% lapply(\(x) summary(x$LOD_SCORE))

all_non_ghost_samples <- sample_meta_table %>%
    filter(!Ghost) %>%
    pull(Sample_ID) %>%
    sort
assert_that(!anyDuplicated(all_non_ghost_samples))

## This is the WRONG threshold, used for comparison purposes
lod_match_threshold <- 30

## Known pathological case, should be a mismatch but the LOD is
## greater than the above threshold.
pathological_pair <- c("RNA-PICR8023T1_Plate_13", "RNA-PICR8023T1_Plate_19")
crosscheck_results_table %>%
    filter(
        sampleA %in% pathological_pair,
        sampleB %in% pathological_pair
    )

## Increasing threshold to reject this match will break other matches,
## so instead we must flag it as a contaminated sample, since it sends
## the contamination metric to 0.5 on the component.
all_non_ghost_samples <- setdiff(all_non_ghost_samples, "RNA-PICR8023T1_Plate_13")

crosscheck_matches_df <- crosscheck_results_table %>%
    filter(LOD_SCORE > lod_match_threshold) %>%
    mutate(across(starts_with("sample"), \(x) factor(x, levels = all_non_ghost_samples)))

## Verify that the pair doesn't appear in the matches df any more
crosscheck_matches_df %>%
    filter(
        sampleA %in% pathological_pair,
        sampleB %in% pathological_pair
    )

## maybe_problem_subjects <- crosscheck_matches_df %>%
##     arrange(LOD_SCORE) %>%
##     head(5) %>%
##     pull(sampleA, sampleB) %>%
##     unlist %>%
##     str_extract("PICR[0-9]+") %>%
##     unique %>% sort

## crosscheck_results_table %>%
##     filter(
##         str_detect(sampleA, rex(or(maybe_problem_subjects))),
##         str_detect(sampleB, rex(or(maybe_problem_subjects))),
##         str_extract(sampleA, rex(or(maybe_problem_subjects))) == str_extract(sampleB, rex(or(maybe_problem_subjects)))
##     ) %>%
##     arrange(LOD_SCORE) %>%
##     split(str_extract(.$sampleA, rex(or(maybe_problem_subjects))))

genotype_matches_matrix <- table(crosscheck_matches_df$sampleA, crosscheck_matches_df$sampleB)
genotype_matches_matrix <- genotype_matches_matrix | t(genotype_matches_matrix)

output_dir <- "/sc/arion/projects/mscic1/results/Charles/MSCBB/all_files/fomo_output"
dir_create(output_dir)

mislabel_solver <- MislabelSolver(
    sample_metadata = sample_meta_table %>% select(-Label_Domain),
    genotype_matrix=genotype_matches_matrix,
    label_domains = sample_meta_table %>% select(Sample_ID, Label_Domain)
)
qs_save(mislabel_solver, path(output_dir, "solver_pre_solve_LOD30.qs2"))

mislabel_solver_solved <- solveEnsemble(mislabel_solver)
qs_save(mislabel_solver_solved, path(output_dir, "solver_solved_LOD30.qs2"))

## Currently this actually just returns the thing instead of writing
## it (which is arguably the correct behavior)
summary_list <- collateOutput(mislabel_solver_solved)
write.xlsx(summary_list, file = path(output_dir, "corrections_summary_LOD30.xlsx"))

relabel_table <- mislabel_solver_solved@.solve_state$relabel_data

full_relabel_table <- relabel_table %>%
    left_join(sample_meta_table, join_by(Init_Sample_ID == Sample_ID, Init_Subject_ID == Subject_ID, Label_Domain, Is_Ghost == Ghost)) %>%
    select(-fingerprint_file, -vertex_size_scalar, -Label_Domain_Shape, -Is_Anchor) %>%
    as_tibble

relabeled_samples <- full_relabel_table %>%
    filter(Init_Subject_ID != Subject_ID) %>%
    as_tibble()
unsolved_samples <- full_relabel_table %>%
    filter(!Solved)


relabeled_samples %>% filter(Label_Domain == "WGS") %>%
    select(-Is_Ghost)

x <- full_relabel_table %>%
    filter(
        Label_Domain == "WGS",
        Labeled_Sex != Genotyped_Sex
    )

y <- full_relabel_table %>%
    filter(Subject_ID %in% x$Subject_ID) %>%
    mutate(Sex_Matched = Labeled_Sex == Genotyped_Sex)

x_bad_sex <- x %>%
    select(Subject_ID, WGS_Genotyped_Sex = Genotyped_Sex)

full_relabel_table %>%
    inner_join(x_bad_sex) %>%
    mutate(Matches_WGS_Sex = Genotyped_Sex == WGS_Genotyped_Sex) %>%
    group_by(Subject_ID) %>%
    drop_na(Matches_WGS_Sex) %>%
    summarise(n = n(), n_match = sum(Matches_WGS_Sex)) %>%
    print(n = Inf)

full_relabel_table %>%
    filter(Subject_ID %in% x$Subject_ID) %>%
    mutate(Sex_Matched = Labeled_Sex == Genotyped_Sex) %$%
    table(Subject_ID, Sex_Matched)

full_relabel_table %>%
    filter(Subject_ID %in% x$Subject_ID) %>%
    mutate(Sex_Matched = Labeled_Sex == Genotyped_Sex) %>%
    filter(!Sex_Matched)

## Plot the bad components
bad_subjects <- c("PICR7354", "PICR7507", "PICR4003", "PICR7429", "PICR7237", "PICR5124", "PICR5025")
bad_comps <- summary_list$Sample %>%
    filter(Initial_Subject_ID %in% bad_subjects) %>%
    pull(Connected_Component_ID) %>%
    unique() %>%
    sort()

comp_plots <- map(bad_comps, function(comp) plot(mislabel_solver, query_by = "Init_Component_ID", query_val = comp))
saveRDS(comp_plots, "~/temp/bad_lod30.rds")


## plot(
##     mislabel_solver,
##     query_by = "Init_Component_ID",
##     query_val = bad_comps[2]
## )
