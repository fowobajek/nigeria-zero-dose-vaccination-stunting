# Invoke from the extracted code directory.
ROOT <- normalizePath(".")
for (module in c("settings", "survey", "models", "checkpoint", "reporting", "analysis")) {
  source(file.path(ROOT, paste0(module, ".R")))
}
input <- normalizePath(Sys.getenv("DHS_DATA_DIR", "data"), mustWork = TRUE)
manifest <- fread(file.path(ROOT, "input_files.csv"))
files <- list.files(input, full.names = TRUE, recursive = TRUE)
raw_tables <- new.env(parent = emptyenv())
for (i in seq_len(nrow(manifest))) {
  survey <- manifest[i]
  path <- files[toupper(basename(files)) == toupper(survey$file)]
  if (length(path) != 1L) stop("Expected one licensed file named ", survey$file)
  fields <- strsplit(survey$fields, " ", fixed = TRUE)[[1]]
  headers <- names(read_sav(path, n_max = 0))
  selected <- headers[match(fields, tolower(headers))]
  stopifnot(!anyNA(selected))
  data <- as.data.table(read_sav(path, col_select = tidyselect::all_of(selected)))
  setnames(data, tolower(names(data)))
  assign(paste(survey$year, survey$recode), data, envir = raw_tables)
}
raw <- function(y, r) copy(get(paste(y, r), envir = raw_tables, inherits = FALSE))
children <- rbindlist(lapply(YEARS, make_child), fill = TRUE)
assert_unique(children, "id", "child")
read_cache <- function(name) {stopifnot(name == "children"); copy(children)}
fingerprint <- refit_hash(list(inputs = children, frame = survey_frame(), code = tools::md5sum(review_code_files()), profile = PROFILE))
BASE <- file.path(Sys.getenv("TRANSPORT_WORK_DIR", "work"), fingerprint)
OUT <- file.path(BASE, "output", PROFILE)
dir.create(file.path(OUT, "transport"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(BASE, "cache"), recursive = TRUE, showWarnings = FALSE)
if ("--prepare-only" %in% commandArgs(trailingOnly = TRUE)) {
  message("Vaccination records: ", nrow(cohort("zero")), ". Stunting records under 36 months: ", nrow(cohort("stunting")[age < 36]))
} else {
  # The flow file is rebuilt once for each invocation, including resumed runs.
  flow_file <- file.path(OUT, "transport", "cohort_flow.csv")
  if (file.exists(flow_file)) unlink(flow_file)
  run_transport()
  message("Results written to ", normalizePath(file.path(OUT, "transport")))
}
