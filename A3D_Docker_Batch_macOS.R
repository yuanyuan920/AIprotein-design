# Aggrescan3D Docker batch runner for macOS / RStudio
# Base R only; optional rstudioapi for folder selection.
# Tested for R syntax separately; actual A3D Docker execution must be validated locally.

# ======================== USER CONFIG ========================
INPUT_DIR <- ""                  # Empty: choose folder interactively in RStudio
OUTPUT_DIR <- ""                 # Empty: sibling folder <input>_A3D_results
DOCKER_IMAGE <- "lcbio/a3d_server:latest"
A3D_EXECUTABLE <- "/opt/conda/bin/aggrescan"
DOCKER_PLATFORM <- "linux/amd64"
CHAIN_ID <- ""                   # Empty = ALL chains; set e.g. "B" for binder-only
DISTANCE <- 10                   # A3D distance: 5 or 10 Angstrom
MAX_FILES <- Inf                 # Set 3 for initial smoke test, then Inf
RETRY_FAILED <- TRUE
RECOMPUTE_SUCCESS <- FALSE
SAVE_ALL_RESIDUES <- TRUE
PLOT_TOP_N <- 30
# =============================================================

options(stringsAsFactors = FALSE)
if (!DISTANCE %in% c(5, 10)) stop("DISTANCE must be 5 or 10")

choose_folder <- function() {
  if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    return(rstudioapi::selectDirectory(caption = "Select output_rfa_prnn_pdbs folder"))
  }
  readline("Paste full path to PDB folder: ")
}
if (!nzchar(INPUT_DIR)) INPUT_DIR <- choose_folder()
if (is.null(INPUT_DIR) || !nzchar(INPUT_DIR)) stop("No input folder selected")
INPUT_DIR <- normalizePath(path.expand(INPUT_DIR), mustWork = TRUE)
if (!dir.exists(INPUT_DIR)) stop("Input directory does not exist")
if (!nzchar(OUTPUT_DIR)) OUTPUT_DIR <- paste0(INPUT_DIR, "_A3D_results")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUTPUT_DIR <- normalizePath(OUTPUT_DIR, mustWork = TRUE)
RAW_DIR <- file.path(OUTPUT_DIR, "raw")
LOG_DIR <- file.path(OUTPUT_DIR, "logs")
FIG_DIR <- file.path(OUTPUT_DIR, "figures")
for (d in c(RAW_DIR, LOG_DIR, FIG_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

pdb_files <- sort(list.files(INPUT_DIR, pattern = "\\.pdb$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE))
if (!length(pdb_files)) stop("No .pdb files found")
# Files in nested folders get a unique stable ID via their relative path.
rel_paths <- substring(pdb_files, nchar(INPUT_DIR) + 2L)
ids <- sub("\\.[Pp][Dd][Bb]$", "", rel_paths)
ids <- gsub("[^A-Za-z0-9._-]", "_", ids)
ids <- make.unique(ids, sep = "__dup")
if (is.finite(MAX_FILES)) {
  keep <- seq_len(min(length(pdb_files), as.integer(MAX_FILES)))
  pdb_files <- pdb_files[keep]; ids <- ids[keep]
}

write_csv <- function(x, path) {
  tmp <- paste0(path, ".tmp")
  utils::write.csv(x, tmp, row.names = FALSE, na = "")
  if (file.exists(path)) file.remove(path)
  if (!file.rename(tmp, path)) stop("Could not write ", path)
}

status_file <- file.path(OUTPUT_DIR, "01_A3D_Run_Status.csv")
status <- data.frame(Protein_ID = ids, PDB_Path = pdb_files, Status = "pending", Message = "", stringsAsFactors = FALSE)
if (file.exists(status_file)) {
  old <- tryCatch(read.csv(status_file, check.names = FALSE), error = function(e) NULL)
  if (!is.null(old) && all(c("Protein_ID", "PDB_Path", "Status", "Message") %in% names(old))) {
    matched <- match(status$PDB_Path, old$PDB_Path)
    ok <- !is.na(matched)
    status$Status[ok] <- old$Status[matched[ok]]
    status$Message[ok] <- old$Message[matched[ok]]
  }
}

# Docker call with safe argument quoting and separate stdout/stderr capture.
run_docker <- function(args, logfile) {
  out <- tryCatch(suppressWarnings(system2("docker", args = vapply(args, shQuote, ""), stdout = TRUE, stderr = TRUE)),
                  error = function(e) structure(conditionMessage(e), status = 127L))
  writeLines(as.character(out), logfile, useBytes = TRUE)
  code <- attr(out, "status")
  if (is.null(code)) code <- 0L
  as.integer(code)
}

# Parse the native five-column A3D.csv, allowing case variations and separators.
read_a3d <- function(path, protein_id) {
  if (!file.exists(path) || file.info(path)$size == 0) stop("Missing or empty A3D.csv")
  x <- tryCatch(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(x) || ncol(x) < 5L) {
    x <- tryCatch(read.table(path, header = TRUE, sep = "", check.names = FALSE,
                             stringsAsFactors = FALSE, quote = "\"", comment.char = ""),
                  error = function(e) NULL)
  }
  if (is.null(x)) stop("Cannot parse A3D.csv")
  names(x) <- tolower(trimws(names(x)))
  required <- c("chain", "residue", "residue_name", "score")
  if (!all(required %in% names(x))) stop("Unexpected A3D.csv columns: ", paste(names(x), collapse = ", "))
  scores <- suppressWarnings(as.numeric(x$score))
  if (!length(scores) || any(!is.finite(scores))) stop("Missing/non-numeric residue scores")
  data.frame(Protein_ID = protein_id, Chain = as.character(x$chain),
             Residue = as.character(x$residue), Residue_Name = as.character(x$residue_name),
             Score = scores, stringsAsFactors = FALSE)
}

summarize_a3d <- function(x, pdb_path) {
  s <- x$Score
  data.frame(Protein_ID = unique(x$Protein_ID)[1], PDB_Path = pdb_path,
             Chains = paste(sort(unique(x$Chain)), collapse = ";"),
             Residue_Count = length(s), Mean_A3D = mean(s), Total_A3D = sum(s),
             Median_A3D = median(s), Max_A3D = max(s), Min_A3D = min(s),
             Positive_Residues = sum(s > 0), Positive_Percent = 100 * mean(s > 0),
             Positive_Score_Sum = sum(s[s > 0]), stringsAsFactors = FALSE)
}

if (!nzchar(Sys.which("docker"))) stop("Docker command not found in RStudio PATH. Start Docker Desktop and restart RStudio.")
cat("Found", length(pdb_files), "PDB files. Output:", OUTPUT_DIR, "\n")

for (i in seq_along(pdb_files)) {
  id <- ids[i]; pdb <- pdb_files[i]
  job_dir <- file.path(RAW_DIR, id)
  a3d_csv <- file.path(job_dir, "A3D.csv")
  log_file <- file.path(LOG_DIR, paste0(id, ".log"))
  cat(sprintf("[%d/%d] %s ... ", i, length(ids), id))

  # Reuse only if the output exists, parses correctly, and is not older than the input.
  valid_cache <- FALSE
  if (file.exists(a3d_csv)) {
    valid_cache <- !inherits(try(read_a3d(a3d_csv, id), silent = TRUE), "try-error") &&
      file.info(a3d_csv)$mtime >= file.info(pdb)$mtime
  }
  if (valid_cache && !RECOMPUTE_SUCCESS) {
    status$Status[i] <- "success"; status$Message[i] <- "reused existing valid result"
    cat("cached\n")
    write_csv(status, status_file)
    next
  }
  if (identical(status$Status[i], "failed") && !RETRY_FAILED) {
    cat("skipped failed job\n"); next
  }
  if (file.exists(a3d_csv)) unlink(a3d_csv)
  dir.create(job_dir, recursive = TRUE, showWarnings = FALSE)

  # Mount a single input PDB as read-only and output root as writable.
  # This avoids copying 1000+ files into the container.
  args <- c("run", "--rm", "--platform", DOCKER_PLATFORM,
            "-v", paste0(pdb, ":/work/input.pdb:ro"),
            "-v", paste0(job_dir, ":/work/results"),
            "--entrypoint", A3D_EXECUTABLE,
            DOCKER_IMAGE, "-i", "/work/input.pdb", "-w", "/work/results", "-D", as.character(DISTANCE), "-v", "1")
  if (nzchar(CHAIN_ID)) args <- c(args, "-C", CHAIN_ID)
  exit_code <- run_docker(args, log_file)
  valid <- file.exists(a3d_csv) &&
    !inherits(try(read_a3d(a3d_csv, id), silent = TRUE), "try-error")
  if (exit_code == 0L && valid) {
    status$Status[i] <- "success"; status$Message[i] <- "computed"
    cat("OK\n")
  } else {
    status$Status[i] <- "failed"
    status$Message[i] <- paste0("docker exit=", exit_code, "; see logs/", id, ".log")
    cat("FAILED\n")
  }
  write_csv(status, status_file)
}

# Always rebuild summaries from valid A3D.csv, including resumed jobs.
summaries <- list(); residues <- list()
for (i in seq_along(ids)) {
  if (!identical(status$Status[i], "success")) next
  path <- file.path(RAW_DIR, ids[i], "A3D.csv")
  x <- tryCatch(read_a3d(path, ids[i]), error = function(e) NULL)
  if (is.null(x)) {
    status$Status[i] <- "failed"; status$Message[i] <- "A3D.csv unreadable during aggregation"
    next
  }
  summaries[[length(summaries) + 1L]] <- summarize_a3d(x, pdb_files[i])
  if (SAVE_ALL_RESIDUES) residues[[length(residues) + 1L]] <- x
}
write_csv(status, status_file)
if (!length(summaries)) stop("No successful A3D outputs. Inspect logs and Docker image.")
ranked <- do.call(rbind, summaries)
ranked <- ranked[order(ranked$Mean_A3D, ranked$Positive_Percent, ranked$Protein_ID), ]
ranked$Rank <- seq_len(nrow(ranked))
ranked <- ranked[, c("Rank", setdiff(names(ranked), "Rank"))]
write_csv(ranked, file.path(OUTPUT_DIR, "03_A3D_Protein_Ranking.csv"))
if (SAVE_ALL_RESIDUES && length(residues))
  write_csv(do.call(rbind, residues), file.path(OUTPUT_DIR, "02_A3D_All_Residue_Scores.csv"))

# Base R plot for the top proteins (no ggplot2 needed).
top <- head(ranked, max(1L, as.integer(PLOT_TOP_N)))
png(file.path(FIG_DIR, "01_Top_Mean_A3D.png"), width = 1800, height = max(900, 45 * nrow(top) + 240), res = 150)
par(mar = c(5, max(9, min(22, max(nchar(top$Protein_ID)) * 0.65)), 4, 2))
barplot(rev(top$Mean_A3D), names.arg = rev(top$Protein_ID), horiz = TRUE,
        las = 1, cex.names = 0.7, xlab = "Mean A3D score", main = "Top candidates: lower mean A3D first")
abline(v = 0, lty = 2)
dev.off()

png(file.path(FIG_DIR, "02_Mean_vs_Positive_Percent.png"), width = 1400, height = 1100, res = 150)
plot(ranked$Mean_A3D, ranked$Positive_Percent, pch = 19, cex = 0.6,
     xlab = "Mean A3D score", ylab = "Positive residues (%)", main = "All A3D candidates")
dev.off()

writeLines(c(
  paste("Input:", INPUT_DIR), paste("Output:", OUTPUT_DIR),
  paste("PDB attempted:", length(ids)),
  paste("Successful:", sum(status$Status == "success")),
  paste("Failed:", sum(status$Status == "failed")),
  paste("Chain selection:", if (nzchar(CHAIN_ID)) CHAIN_ID else "ALL"),
  paste("Distance (Angstrom):", DISTANCE),
  "Mean_A3D: lower (more negative) generally means lower predicted aggregation propensity.",
  "Rank is exploratory, not a validated pass/fail threshold.",
  "When comparing minibinders, ensure all PDBs contain comparable chains and states.",
  "Resume by rerunning the script: valid results newer than their PDBs are reused.",
  "If configuration (CHAIN_ID, DISTANCE, image) changes, set RECOMPUTE_SUCCESS=TRUE.",
  "Raw A3D.csv files are retained in raw/<Protein_ID>/A3D.csv."
), file.path(OUTPUT_DIR, "04_README.txt"))
cat("\nDONE. Success:", sum(status$Status == "success"),
    " Failed:", sum(status$Status == "failed"), "\nRanking:",
    file.path(OUTPUT_DIR, "03_A3D_Protein_Ranking.csv"), "\n")
