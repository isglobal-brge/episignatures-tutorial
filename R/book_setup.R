# Runs before each chapter. Keep this file lightweight so the book can render
# on machines that do not have methylation analysis packages installed.

defaults <- list(
  run_code = FALSE,
  project_root = normalizePath(file.path(".."), winslash = "/", mustWork = FALSE),
  epiflare_utils = "/PROJECTES/GENOMICS/aalegret/Epimutations_Episignatures/EpiFLARE/R/utils.R",
  discovery_geo = "GSE119778",
  discovery_syndrome = "Williams",
  external_williams_geo = "GSE66552",
  kabuki_training_geo = "GSE97362",
  kabuki_long_read_id = "PMID41225292"
)

book_params <- if (exists("params", inherits = FALSE)) {
  modifyList(defaults, params)
} else {
  defaults
}

run_code <- isTRUE(book_params$run_code)
project_root <- book_params$project_root
epiflare_utils <- book_params$epiflare_utils
discovery_geo <- book_params$discovery_geo
discovery_syndrome <- book_params$discovery_syndrome
external_williams_geo <- book_params$external_williams_geo
kabuki_training_geo <- book_params$kabuki_training_geo
kabuki_long_read_id <- book_params$kabuki_long_read_id

path_williams <- file.path(project_root, "Williams")
path_kabuki <- file.path(project_root, "Kabuki")
path_discovery <- file.path(path_williams, discovery_geo)
path_external_williams <- file.path(path_williams, external_williams_geo)
path_kabuki_training <- file.path(path_kabuki, kabuki_training_geo)
path_kabuki_long_read <- file.path(path_kabuki, kabuki_long_read_id)
