## NOTE: This script was run on a separate computing system from the
## others, so the file paths may not line up exactly.

library(devtools)
library(fomo)
library(data.table)
library(dplyr)
library(igraph)
library(withr)
library(assertthat)
library(tidyverse)
library(fs)
library(scales)

pdfcrop <- function(fname) {
    for (fn in fname) {
        system2("pdfcrop", args = fn)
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
        assert_that(system2("pdfcrop", args = temp_file_name) == 0)
        assert_that(
            file_exists(out_file_name),
            file_size(out_file_name) > 0
        )
        file_move(out_file_name, fn)
    }
}

with_cropped_pdf <- function(new, ...) {
    with_pdf(new = new, ...)
    pdfcrop_inplace(new)
}

setwd("[PROJECT_DIR]/LBP/all_files")

subject_sex_table <- read_csv("LBP_sex_data.csv")



sample_metadata_df <- fread("sample_metadata_df.csv", data.table = FALSE)
genotype_matrix <- as.matrix(fread("genotype_matrix.csv"))
rownames(genotype_matrix) <- colnames(genotype_matrix)

label_domains_input <- sample_metadata_df %>%
    select(
        Sample_ID = UID,
        Label_Domain = ASSAYGROUP_SHORT
    )
sample_metadata_input <- sample_metadata_df %>%
    select(
        Sample_ID = UID,
        Subject_ID = IID
    )
genotype_matrix_input <- genotype_matrix

LBP_mislabel_solver_init <- MislabelSolver(
    sample_metadata = sample_metadata_input,
    genotype_matrix = genotype_matrix_input,
    label_domains = label_domains_input
)
# plot(LBP_mislabel_solver_init, unsolved = TRUE)
LBP_mislabel_solver <- solveEnsemble(LBP_mislabel_solver_init)

relabel_table <- LBP_mislabel_solver@.solve_state$relabel_data %>%
    filter(Init_Sample_ID != Sample_ID)

# plot(
#     LBP_mislabel_solver,
#     unsolved = FALSE,
#     query_by = "Init_Component_ID",
#     query_val = relabel_table$Init_Component_ID[1]
# )


x <- LBP_mislabel_solver
y <- NULL
unsolved <- FALSE
collapse_samples <- FALSE
query_by <- c("Init_Component_ID", "Component_ID", "Subject_ID", "Genotype_Group_ID", "Sample_ID")[1]
query_val <- relabel_table$Init_Component_ID
if (unsolved) {
    relabel_data <- x@.solve_state$unsolved_relabel_data
    ghost_data <- x@.solve_state$unsolved_ghost_data
} else {
    relabel_data <- x@.solve_state$relabel_data |>
        dplyr::filter(!Is_Ghost)
    ghost_data <- x@.solve_state$relabel_data |>
        dplyr::filter(Is_Ghost)
}
if (!is.null(query_val)) {
    query_by <- as.character(query_by)
    # query_by <- match.arg(query_by)
    if (query_by == "Init_Component_ID") {
        component_id <- rbind(relabel_data, ghost_data) |>
            dplyr::filter(!!sym(query_by) %in% query_val) |>
            dplyr::pull(Init_Component_ID) |>
            unique()
    } else {
        component_id <- rbind(relabel_data, ghost_data) |>
            dplyr::filter(!!sym(query_by) %in% query_val) |>
            dplyr::pull(Component_ID) |>
            unique()
    }
    if (length(component_id) == 0) {
        stop(paste("No samples found for 'query_by'", paste0("'", query_by, "'"), "and 'query_val'", paste0("'", query_val, "'")))
    }
    # component_id <- component_id[[1]]
    if (query_by == "Init_Component_ID") {
        relabel_data <- relabel_data |>
            dplyr::filter(Init_Component_ID %in% component_id)
        ghost_data <- ghost_data |>
            dplyr::filter(Init_Component_ID %in% component_id)
    } else {
        relabel_data <- relabel_data |>
            dplyr::filter(Component_ID %in% component_id)
        ghost_data <- ghost_data |>
            dplyr::filter(Component_ID %in% component_id)
    }
}

# triangle vertex shape
mytriangle <- function(coords, v = NULL, params) {
    vertex.color <- params("vertex", "color")
    if (length(vertex.color) != 1 && !is.null(v)) {
        vertex.color <- vertex.color[v]
    }
    vertex.size <- params("vertex", "size")
    if (length(vertex.size) != 1 && !is.null(v)) {
        vertex.size <- vertex.size[v]
    }
    symbols(
        x = coords[, 1], y = coords[, 2], bg = vertex.color,
        stars = cbind(vertex.size, vertex.size, vertex.size),
        add = TRUE, inches = FALSE
    )
}
add_shape("triangle",
    clip = shape_noclip,
    plot = mytriangle
)

set.seed(1986)
relabel_data_igraph <- relabel_data %>%
    mutate(
        Label_Domain_Shape = case_match(
            Label_Domain,
            "BULKRNA" ~ "circle",
            "WGS" ~ "square",
            "SCRNA" ~ "triangle",
            .default = "circle"
        ),
        vertex_size_scalar = 0.5 * case_match(
            Label_Domain_Shape,
            "dot" ~ 1,
            "circle" ~ 1,
            "square" ~ 1,
            "triangle" ~ 1.5,
            .default = 1
        )
    )
graph <- fomo:::.generate_graph(
    LBP_mislabel_solver_init@.solve_state$relabel_data,
    graph_type = "combined",
    ghost_data,
    genotype_matrix = x@genotype_matrix,
    populate_plotting_attributes = TRUE,
    collapse_samples = collapse_samples
)
graph <- subgraph(graph, relabel_data$Init_Sample_ID)
assert_that(all(names(V(graph)) == relabel_data_igraph$Init_Sample_ID))
V(graph)$color <- if_else(
    names(V(graph)) %in% relabel_table$Init_Sample_ID,
    "red",
    "green"
) %>% muted(c = 70, l = 80)
# Contaminated samples, so mark them as ghosts by making them gray
V(graph)[c("SCRNASEQ|PT-0289|blood|left", "SCRNASEQ|PT-0280|blood|left")]$color <-
    muted(V(graph)[c("SCRNASEQ|PT-0289|blood|left", "SCRNASEQ|PT-0280|blood|left")]$color, c = 0, l = 80)
V(graph)$shape <- relabel_data_igraph$Label_Domain_Shape
V(graph)$size <- relabel_data_igraph$vertex_size_scalar * 12
with_cropped_pdf(
    "LBP_full_mislabel_network.pdf",
    plot(graph),
    height = 10,
    width = 10
)

component_graphs <- relabel_data %>%
    split(.$Init_Component_ID) %>%
    map(\(x) subgraph(graph = graph, x$Init_Sample_ID))
with_cropped_pdf(
    "LBP_mislabel_network_components.pdf",
    for (gr in component_graphs) {
        V(gr)$size <- V(gr)$size * 3
        plot(gr)
    },
    height = 5,
    width = 5
)
