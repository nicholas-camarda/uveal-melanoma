# Build a collaborator package from a published snapshot.
#
# A package is a selection of files from one published snapshot
# (EXPORT_ANALYSIS_DIR/<snapshot-id>), copied to
# EXPORT_SHARED_DIR/<paper folder>/<stage>/<YYYY-MM-DD>-<name>/ with a README,
# SHA256SUMS.txt, and a zip of the same files. Packages are built only from a
# snapshot, so every number a collaborator receives traces to a validated full
# run and its source commit.

#' Read the source commit recorded in a published snapshot's run log
#'
#' @param snapshot_dir Character scalar path to a published snapshot.
#' @return Named list with `run_log` (basename) and `commit` (character).
#' @examples
#' \dontrun{
#' read_snapshot_provenance(get_export_snapshot_dir("2026-10-21"))
#' }
read_snapshot_provenance <- function(snapshot_dir) {
    run_logs <- list.files(snapshot_dir, pattern = "^run_log_[0-9]{8}_[0-9]{6}\\.txt$")
    if (length(run_logs) != 1L) {
        stop(sprintf(
            "Cannot build package: snapshot %s must contain exactly one run_log_*.txt (found %d).",
            snapshot_dir, length(run_logs)
        ), call. = FALSE)
    }
    log_lines <- readLines(file.path(snapshot_dir, run_logs), warn = FALSE)
    revision_line <- grep("Source revision: ", log_lines, value = TRUE, fixed = TRUE)
    if (length(revision_line) == 0L) {
        stop(sprintf(
            "Cannot build package: %s does not record a source revision; only snapshots that log their commit can be packaged.",
            run_logs
        ), call. = FALSE)
    }
    revision_line <- revision_line[[1L]]
    if (!grepl("uncommitted changes: FALSE", revision_line, fixed = TRUE)) {
        stop(sprintf(
            "Cannot build package: %s was run from a working tree with uncommitted changes.",
            run_logs
        ), call. = FALSE)
    }
    list(
        run_log = run_logs,
        commit = sub("^.*Source revision: ([0-9a-f]+).*$", "\\1", revision_line)
    )
}

#' Build a collaborator package from files in one published snapshot
#'
#' @param paper Character scalar key of `SHARE_PAPER_FOLDERS`.
#' @param stage Character scalar stage folder such as `"03_revision-3"`:
#'   two digits, an underscore, then lowercase letters, digits, or hyphens.
#' @param package_name Character scalar short name such as
#'   `"tim-revision3"`; lowercase letters, digits, or hyphens.
#' @param snapshot_id Character scalar published snapshot to package from.
#' @param files Character vector of paths relative to the snapshot. Each must
#'   be listed as copied in that snapshot's `publish_manifest.csv`.
#' @param recipient Character scalar of who receives the package.
#' @param purpose Character scalar one-sentence description for the README.
#' @param package_date Date the package is built; prefixes the folder name.
#' @param dry_run Logical; when TRUE, validate and report without writing.
#' @return List with `package_dir`, `zip_path`, `files`, `commit`, and `dry_run`.
#' @examples
#' \dontrun{
#' build_share_package(
#'     paper = "objective_4", stage = "00_initial-submission",
#'     package_name = "tim-gep-tables", snapshot_id = "2026-10-21",
#'     files = "merged_tables/merged_baseline_characteristics.xlsx",
#'     recipient = "Tim", purpose = "Tables for the first GEP draft."
#' )
#' }
build_share_package <- function(
    paper,
    stage,
    package_name,
    snapshot_id,
    files,
    recipient,
    purpose,
    package_date = Sys.Date(),
    dry_run = TRUE
) {
    if (!(paper %in% names(SHARE_PAPER_FOLDERS))) {
        stop(sprintf(
            "Unknown paper '%s'. Use one of: %s.",
            paper, paste(names(SHARE_PAPER_FOLDERS), collapse = ", ")
        ), call. = FALSE)
    }
    if (!grepl("^[0-9]{2}_[a-z0-9-]+$", stage)) {
        stop(sprintf("Stage '%s' must look like '03_revision-3'.", stage), call. = FALSE)
    }
    if (!grepl("^[a-z0-9-]+$", package_name)) {
        stop(sprintf("Package name '%s' may use only lowercase letters, digits, and hyphens.", package_name), call. = FALSE)
    }
    for (text_value in list(recipient, purpose)) {
        if (length(text_value) != 1L || is.na(text_value) || !nzchar(trimws(text_value))) {
            stop("recipient and purpose must be non-empty strings.", call. = FALSE)
        }
    }
    files <- unique(as.character(files))
    if (length(files) == 0L) {
        stop("Cannot build package: no files were selected.", call. = FALSE)
    }
    # Paths stay inside the package folder and never collide with the files the
    # package writes itself.
    unsafe <- files[grepl("(^|/)\\.\\.(/|$)", files) | grepl("^(/|~|[A-Za-z]:)", files) |
        files %in% c("README.md", "SHA256SUMS.txt")]
    if (length(unsafe) > 0L) {
        stop(sprintf(
            "Cannot build package: use plain snapshot-relative paths (no '..', absolute paths, README.md or SHA256SUMS.txt): %s",
            paste(unsafe, collapse = ", ")
        ), call. = FALSE)
    }

    snapshot_dir <- get_export_snapshot_dir(snapshot_id = snapshot_id)
    manifest_path <- file.path(snapshot_dir, "publish_manifest.csv")
    if (!file.exists(manifest_path)) {
        stop(sprintf("Cannot build package: %s is not a published snapshot (no publish_manifest.csv).", snapshot_dir), call. = FALSE)
    }
    if (file.exists(file.path(snapshot_dir, "SUPERSEDED.txt"))) {
        stop(sprintf("Cannot build package: snapshot %s is marked SUPERSEDED.", snapshot_id), call. = FALSE)
    }
    provenance <- read_snapshot_provenance(snapshot_dir)

    # The manifest records absolute destination paths from publish time; compare
    # paths relative to the snapshot folder so a moved export root still matches.
    manifest <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
    copied_destinations <- manifest$destination_path[manifest$status == "copied"]
    snapshot_marker <- paste0("/", basename(snapshot_dir), "/")
    marker_at <- regexpr(snapshot_marker, copied_destinations, fixed = TRUE)
    copied_relative <- ifelse(
        marker_at > 0L,
        substring(copied_destinations, marker_at + nchar(snapshot_marker)),
        NA_character_
    )
    not_published <- files[!(files %in% copied_relative) | !file.exists(file.path(snapshot_dir, files))]
    if (length(not_published) > 0L) {
        stop(paste(
            sprintf("Cannot build package: these files are not published in snapshot %s:", snapshot_id),
            paste(not_published, collapse = "\n"),
            sep = "\n"
        ), call. = FALSE)
    }

    package_folder <- paste0(format(as.Date(package_date), "%Y-%m-%d"), "-", package_name)
    stage_dir <- file.path(EXPORT_SHARED_DIR, SHARE_PAPER_FOLDERS[[paper]], stage)
    package_dir <- file.path(stage_dir, package_folder)
    zip_path <- paste0(package_dir, ".zip")
    if (dir.exists(package_dir) || file.exists(zip_path)) {
        stop(sprintf("Cannot build package: %s already exists and is never overwritten.", package_dir), call. = FALSE)
    }

    result <- list(
        package_dir = package_dir,
        zip_path = zip_path,
        files = files,
        commit = provenance$commit,
        dry_run = isTRUE(dry_run)
    )
    if (isTRUE(dry_run)) {
        return(result)
    }

    # Build in a hidden staging folder and move it into place only after every
    # step succeeds, so a failed build never leaves a package-looking folder.
    dir.create(stage_dir, recursive = TRUE, showWarnings = FALSE)
    staging_dir <- file.path(stage_dir, paste0(".building-", package_folder))
    if (dir.exists(staging_dir)) {
        stop(sprintf("Cannot build package: an earlier build was interrupted; remove %s first.", staging_dir), call. = FALSE)
    }
    on.exit(unlink(staging_dir, recursive = TRUE, force = TRUE), add = TRUE)
    staging_zip <- file.path(staging_dir, paste0(package_folder, ".zip"))
    final_dir <- package_dir
    package_dir <- file.path(staging_dir, package_folder)

    for (relative_path in files) {
        destination <- file.path(package_dir, relative_path)
        dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
        if (!file.copy(file.path(snapshot_dir, relative_path), destination, overwrite = FALSE, copy.date = TRUE)) {
            stop(sprintf("Copy failed: %s", relative_path), call. = FALSE)
        }
    }

    hashes <- vapply(file.path(package_dir, files), function(path) {
        digest::digest(file = path, algo = "sha256")
    }, character(1))
    source_hashes <- vapply(file.path(snapshot_dir, files), function(path) {
        digest::digest(file = path, algo = "sha256")
    }, character(1))
    if (!identical(unname(hashes), unname(source_hashes))) {
        stop("Copied files do not match the snapshot byte for byte.", call. = FALSE)
    }
    writeLines(paste0(hashes, "  ", files), file.path(package_dir, "SHA256SUMS.txt"))

    writeLines(c(
        sprintf("# %s", package_folder),
        "",
        trimws(purpose),
        "",
        sprintf("- Sent to: %s", trimws(recipient)),
        sprintf("- Built: %s", format(as.Date(package_date), "%Y-%m-%d")),
        sprintf("- Source snapshot: `outputs/%s`", snapshot_id),
        sprintf("- Source commit: `%s` (run log `%s`)", provenance$commit, provenance$run_log),
        "- Checksums: `SHA256SUMS.txt`",
        "",
        "## Files",
        "",
        paste0("- `", files, "`")
    ), file.path(package_dir, "README.md"))

    zip::zipr(
        zipfile = staging_zip,
        files = file.path(package_dir, c("README.md", "SHA256SUMS.txt", unique(sub("/.*$", "", files)))),
        include_directories = TRUE
    )

    if (!file.rename(package_dir, final_dir) || !file.rename(staging_zip, zip_path)) {
        unlink(c(final_dir, zip_path), recursive = TRUE, force = TRUE)
        stop(sprintf("Cannot build package: moving the finished package into %s failed.", stage_dir), call. = FALSE)
    }

    result
}

#' Parse command-line arguments for direct `share_package.R` execution
#'
#' @param args Character vector of command-line arguments.
#' @return Named list of options for `build_share_package()` plus `help`.
#' @examples
#' parse_share_package_args(c("--paper", "objective_4", "--execute"))
parse_share_package_args <- function(args = commandArgs(trailingOnly = TRUE)) {
    opts <- list(dry_run = TRUE, help = FALSE)
    value_flags <- c(
        "--paper" = "paper", "--stage" = "stage", "--name" = "package_name",
        "--snapshot-id" = "snapshot_id", "--recipient" = "recipient",
        "--purpose" = "purpose", "--files-from" = "files_from"
    )
    i <- 1L
    while (i <= length(args)) {
        arg <- args[[i]]
        if (arg %in% c("--help", "-h")) {
            opts$help <- TRUE
        } else if (identical(arg, "--execute")) {
            opts$dry_run <- FALSE
        } else if (arg %in% names(value_flags)) {
            if (i == length(args)) {
                stop(sprintf("Missing value for %s", arg), call. = FALSE)
            }
            opts[[value_flags[[arg]]]] <- args[[i + 1L]]
            i <- i + 1L
        } else {
            stop(sprintf("Unrecognized argument: %s", arg), call. = FALSE)
        }
        i <- i + 1L
    }
    opts
}

#' Run the direct `Rscript` entry point for building a collaborator package
#'
#' @param opts Parsed options from `parse_share_package_args()`.
#' @return Invisibly returns the result of `build_share_package()`, or `NULL`
#'   when showing help text.
#' @examples
#' \dontrun{
#' share_package_main()
#' }
share_package_main <- function(opts = parse_share_package_args()) {
    usage <- paste(
        "Usage:",
        "  Rscript scripts/workflow/share_package.R --paper objective_4",
        "      --stage 03_revision-3 --name tim-revision3 --snapshot-id 2026-10-21",
        "      --recipient Tim --purpose 'One sentence.' --files-from files.txt [--execute]",
        "",
        "files.txt lists one snapshot-relative path per line. Without --execute,",
        "the files are only checked and the target folder is reported.",
        sep = "\n"
    )
    if (isTRUE(opts$help)) {
        cat(usage, "\n")
        return(invisible(NULL))
    }
    required <- c("paper", "stage", "package_name", "snapshot_id", "recipient", "purpose", "files_from")
    missing_opts <- setdiff(required, names(opts))
    if (length(missing_opts) > 0L) {
        stop(sprintf("Missing options: %s\n%s", paste(missing_opts, collapse = ", "), usage), call. = FALSE)
    }
    if (!exists("EXPORT_SHARED_DIR", inherits = TRUE)) {
        suppressPackageStartupMessages(source(here::here("scripts", "load_all.R")))
    }
    files <- trimws(readLines(opts$files_from, warn = FALSE))
    files <- files[nzchar(files) & !startsWith(files, "#")]

    result <- build_share_package(
        paper = opts$paper, stage = opts$stage, package_name = opts$package_name,
        snapshot_id = opts$snapshot_id, files = files, recipient = opts$recipient,
        purpose = opts$purpose, dry_run = opts$dry_run
    )
    cat(
        if (result$dry_run) "DRY RUN: nothing written" else "BUILT",
        sprintf("\nPackage: %s\nZip: %s\nFiles: %d\nSource commit: %s\n",
            result$package_dir, result$zip_path, length(result$files), result$commit)
    )
    invisible(result)
}

if (sys.nframe() == 0L) {
    share_package_main()
}
