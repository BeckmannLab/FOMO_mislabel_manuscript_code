library(magrittr)
library(tidyverse)
library(fs)
library(rex)
library(assertthat)
library(readxl)
library(qs2)
library(purrr)

library(fomo)

sort_delimited_values <- function(x, sep = ",", trim = TRUE, add_space = TRUE, sortfun = sort) {
    isna <- is.na(x)
    xs <- str_split(na.omit(x), rex(sep))
    if (trim) {
        xs <- map(xs, str_trim)
    }
    xs <- map(xs, sortfun)
    collapse_str <- sep
    if (add_space) {
        collapse_str <- str_c(collapse_str, " ")
    }
    replacement <- map_chr(xs, str_c, collapse = collapse_str)
    result <- x
    result[!isna] <- replacement
    result
}

table_full <- \(...) table(..., useNA = "ifany")

output_dir <- "[PROJECT_DIR]/MSCBB/all_files/fomo_output"

fnames <- list(
    ## OLD: Results as of initial submission to NAR
    OLD = path(output_dir, "OLD", "corrections_summary.xlsx"),
    ## NEW: Results after FOMO code updates for revised submission to NAR
    NEW = path(output_dir, "corrections_summary.xlsx"),
    LOD0 = path(output_dir, "corrections_summary_LOD0.xlsx"),
    LOD30 = path(output_dir, "corrections_summary_LOD30.xlsx")
)
corrections_tables <- map(fnames, read_excel, guess_max = 1e6) %>%
    map(function(x) {
        x %>% select(
            Initial_Subject_ID,
            Initial_Sample_ID,
            Selected_For_Review,
            Mislabeled,
            Multiple_Valid_Solutions,
            All_Valid_Subject_IDs,
            All_Valid_Sample_IDs,
            Proposed_Final_Subject_ID,
            Proposed_Final_Sample_ID,
            starts_with("Sample_Contamination_Metric")
        ) %>%
            mutate(
                ## Sort ambiguous values deterministically
                across(
                    starts_with("All_Valid"),
                    sort_delimited_values
                ),
                ## Remove arbitrary ID that we don't expect to match
                across(
                    starts_with("Proposed_Final_Sample_ID"),
                    \(x) str_remove(x, rex("#", not("#"), end))
                )
            )
    })
for (i in names(corrections_tables)) {
    corrections_tables[[i]] <- corrections_tables[[i]] %>%
        rename_with(
            .cols = !starts_with("Initial"),
            \(x) str_c(x, "_", i)
        )
}

common_cols <- corrections_tables %>% map(colnames) %>% reduce(intersect)

combined_corrections_table <- reduce(corrections_tables, full_join, by = common_cols)

## Old vs. new: verify that code udpates have not changed the real data results
combined_corrections_table %$%
    table_full(
        Sample_ID = Proposed_Final_Sample_ID_OLD == Proposed_Final_Sample_ID_NEW,
        Sample_Ambig = All_Valid_Sample_IDs_OLD == All_Valid_Sample_IDs_NEW
    )

## All sample IDs match (except for randomly generated deleted label
## IDs, in which case just the non-random part describing the subject
## ID matches). Also, all subject IDs match, and all ambiguity sets
## match.
combined_corrections_table %$% assert_that(
    all(Proposed_Final_Sample_ID_OLD == Proposed_Final_Sample_ID_NEW),
    all(Proposed_Final_Subject_ID_OLD == Proposed_Final_Subject_ID_NEW),
    identical(All_Valid_Sample_IDs_OLD, All_Valid_Sample_IDs_NEW)
)

compare_col <- function(x, colname) {
    colnames_to_compare <- select(x, starts_with(colname)) %>% .[1:2] %>% colnames()
    ## Usually we want the first variable as the rows and the 2nd one
    ## as the columns
    x <- x[colnames_to_compare][2:1]
    do.call(table_full, x)
}

## Compare the LOD30 and LOD0 results against the normal results

bad_lod30 <- combined_corrections_table %>%
    filter_out(
        Proposed_Final_Sample_ID_NEW == Proposed_Final_Sample_ID_LOD30 |
        All_Valid_Sample_IDs_NEW == All_Valid_Sample_IDs_LOD30
    ) %>%
    select(
        all_of(common_cols),
        ends_with("_NEW"),
        ends_with("_LOD30")
    ) %>%
    .[order(colnames(.))] %>%
    relocate(starts_with("Initial"))
print(bad_lod30, width = Inf)

bad_lod30 %>% compare_col("Mislabeled")
bad_lod30 %>% compare_col("Selected_For_Review")
bad_lod30 %>% compare_col("Proposed_Final_Subject_ID")
## How many got the same subject but different samples?
bad_lod30 %$% table_full(Proposed_Final_Subject_ID_NEW == Proposed_Final_Subject_ID_LOD30)

bad_lod0 <- combined_corrections_table %>%
    filter_out(
        Proposed_Final_Sample_ID_NEW == Proposed_Final_Sample_ID_LOD0 |
        All_Valid_Sample_IDs_NEW == All_Valid_Sample_IDs_LOD0
    ) %>%
    select(
        all_of(common_cols),
        ends_with("_NEW"),
        ends_with("_LOD0")
    ) %>%
    .[order(colnames(.))] %>%
    relocate(starts_with("Initial"))
print(bad_lod0, width = Inf)

bad_lod0 %>% compare_col("Mislabeled")
bad_lod0 %>% compare_col("Selected_For_Review") %>%
    addmargins()
bad_lod0 %>% compare_col("Proposed_Final_Subject_ID")
## How many got the same subject but different samples?
bad_lod0 %$% table_full(Proposed_Final_Subject_ID_NEW == Proposed_Final_Subject_ID_LOD0)

c(
    LOD0 = nrow(bad_lod0),
    LOD30 = nrow(bad_lod30)
)
