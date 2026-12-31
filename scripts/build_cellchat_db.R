

# Rscript ./scripts/build_cellchat_db.R

# load cellphonedb_V5
input_file <- "./cellphonedb_V5/v5.0.0/interaction_input.csv"
interaction_input <- read.csv(input_file, stringsAsFactors = FALSE)

interaction_lr <- subset(
  interaction_input,
  directionality == "Ligand-Receptor"
)

pair <- trimws(interaction_lr$interactors)
separator <- regexpr("-", pair, fixed = TRUE)
ligand_raw <- trimws(substr(pair, 1L, separator - 1L))
receptor_raw <- trimws(substring(pair, separator + 1L))

mouse_case <- function(x) {
  paste0(toupper(substr(x, 1L, 1L)), tolower(substring(x, 2L)))
}

is_complex <- function(x) grepl("+", x, fixed = TRUE)
complex_id <- function(x) gsub("+", "_", x, fixed = TRUE)

format_partner <- function(x) {
  ifelse(is_complex(x), complex_id(x), mouse_case(x))
}

display_partner <- function(x) {
  ifelse(is_complex(x), paste0("(", x, ")"), x)
}

# Build complex_db, including complexes on the ligand side.
partners <- c(ligand_raw, receptor_raw)
raw_complexes <- unique(partners[is_complex(partners)])
complex_ids <- complex_id(raw_complexes)
subunits <- lapply(strsplit(raw_complexes, "+", fixed = TRUE), function(x) {
  mouse_case(trimws(x))
})

n_subunits <- max(c(1L, lengths(subunits)))
complex_matrix <- matrix(
  "", nrow = length(subunits), ncol = n_subunits,
  dimnames = list(complex_ids, paste0("subunit_", seq_len(n_subunits)))
)
for (i in seq_along(subunits)) {
  complex_matrix[i, seq_along(subunits[[i]])] <- subunits[[i]]
}
complex_db <- as.data.frame(complex_matrix, stringsAsFactors = FALSE)

evidence <- interaction_lr$source
evidence[is.na(evidence) | evidence == ""] <- "curated"

# build interaction_db
interaction_db <- unique(data.frame(
  interaction_name = gsub("-", "_", pair, fixed = TRUE),
  pathway_name = interaction_lr$classification,
  ligand = format_partner(ligand_raw),
  receptor = format_partner(receptor_raw),
  evidence = evidence,
  annotation = "cellphonedb_V5",
  interaction_name_2 = paste(
    display_partner(ligand_raw), "-", display_partner(receptor_raw)
  ),
  stringsAsFactors = FALSE
))
rownames(interaction_db) <- make.unique(interaction_db$interaction_name)

# Load geneInfo
geneInfo <- read.csv("./cellphonedb_V5/v5.0.0/gene_input.csv")

## build CellChatDB.custom
CellChatDB.custom <- list(
  interaction = interaction_db,
  complex = complex_db,
  cofactor = data.frame(),
  geneInfo = geneInfo
)


