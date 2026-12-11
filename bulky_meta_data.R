# README ------
#
#
#

# library load ------
library(readxl)
library(dplyr)

# function 1: extract_sheet_from_bulkyMETADATA ------
extract_sheet_from_bulkyMETADATA<- function(
    default_url = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/pgs_all_metadata.xlsx",
    customized_url = NULL,
    customized_xlsx = NULL,
    default_sheet = "Scores",
    timeout_seconds = 300) {
  # check package "readxl" ------
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Install readxl with install.packages('readxl').", call. = FALSE)
  }
  
  # download bulky metadata ------
  ## set timeout for download ------
  old_timeout <- getOption("timeout")
  options(timeout = timeout_seconds)
  on.exit(options(timeout = old_timeout), add = TRUE)
  
  ## set destination path ------
  dest_path <- file.path(dest_folder_path, "pgs_all_metadata.xlsx")
  
  ## download and read function for metadata ------
  download_and_read <- function(url) {
    tmp <- tempfile(pattern = "pgs_metadata_", fileext = ".xlsx")
    on.exit(unlink(tmp), add = TRUE)
    ### download ------
    status <- download.file(url = url, destfile = tmp,mode = "wb",quiet = TRUE)
    if (status != 0L) {
      stop("download.file() returned status ", status, call. = FALSE)
    }
    readxl::read_xlsx(tmp, sheet = default_sheet)
  }
  
  # 
  sources <- list(
    default_url = default_url,
    customized_url = customized_url,
    customized_xlsx = customized_xlsx)
  failures <- character()
  
  for (source_name in names(sources)) {
    source_path <- sources[[source_name]]
    if (is.null(source_path)) next
    
    result <- tryCatch(
      {
        if (source_name == "customized_xlsx") {
          readxl::read_xlsx(source_path, sheet = default_sheet)
        } else {
          download_and_read(source_path)
        }
      },
      error = function(e) e
    )
    
    if (!inherits(result, "error")) {
      message("Loaded ", default_sheet, " using ", source_name, ".")
      return(result)}
    
    failures <- c(failures, paste0(source_name, ": ", conditionMessage(result)))
  }
  
  stop(paste(c("Could not read PGS metadata from any configured source.", failures),
          collapse = "\n"), call. = FALSE)
}
  

# function 2: extract_PGSID_by_trait ------
extract_PGSID_by_trait <- function(trait_keywords, mode = c("any", "all")) {
  mode <- match.arg(mode)
  # ignore differences in capitalization ------
  keywords <- tolower(trimws(trait_keywords))
  
  if (!length(keywords) || anyNA(keywords) || any(keywords == "")) {
    stop("Provide at least one keyword, with no missing or blank values.")
  }
  
  metadata_score <- extract_sheet_from_bulkyMETADATA(
    default_url, default_sheet = "Scores")
  
  traits <- tolower(metadata_score[["Reported Trait"]])
  keyword_matches <- lapply(keywords, function(keyword) {
    grepl(keyword, traits, fixed = TRUE)})
  
  keep <- if (mode == "any") {
    Reduce(`|`, keyword_matches)
  } else {
    Reduce(`&`, keyword_matches)
  }
  
  metadata_score[keep, , drop = FALSE]
}


# function 3: extract_cohort_by_trait ------
try_dat<-extract_sheet_from_bulkyMETADATA(default_sheet = "Score Development Samples")

extract_cohort_by_PGSID<-function(PGSID,
                                  development_stage=NULL){
  SDS_dat<-extract_sheet_from_bulkyMETADATA(default_sheet = "Score Development Samples")
  idx <- which(SDS_dat[["Polygenic Score (PGS) ID"]] == PGSID)
  cohort_text <- SDS_dat[["Cohort(s)"]][idx]
  cohort_list <- strsplit(cohort_text, "|", fixed = TRUE)
  cohorts <- unique(unlist(cohort_list, use.names = FALSE))
  cohorts_res <- cohorts[!is.na(cohorts) & nzchar(cohorts)]
  cohorts_res
  }













