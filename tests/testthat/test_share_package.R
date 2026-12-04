#' Create a synthetic published snapshot and point the share paths at it
#'
#' @param tmp_root Character scalar temporary directory.
#' @param log_revision Character scalar source-revision line for the run log.
#' @param env Environment whose exit restores the global path settings.
#' @return Named list with `snapshot_dir`, `shared_dir`, and `files`.
local_share_snapshot <- function(
    tmp_root,
    log_revision = "[INFO] Source revision: abc1234def56 (uncommitted changes: FALSE)",
    env = parent.frame()
) {
    old_values <- mget(c("EXPORT_ANALYSIS_DIR", "EXPORT_SHARED_DIR"), envir = .GlobalEnv)
    withr::defer({
        for (setting_name in names(old_values)) {
            assign(setting_name, old_values[[setting_name]], envir = .GlobalEnv)
        }
    }, envir = env)
    assign("EXPORT_ANALYSIS_DIR", file.path(tmp_root, "outputs"), envir = .GlobalEnv)
    assign("EXPORT_SHARED_DIR", file.path(tmp_root, "shared"), envir = .GlobalEnv)

    snapshot_dir <- file.path(tmp_root, "outputs", "2026-12-01")
    files <- c("merged_tables/table_1.xlsx", "uveal_full/01_Efficacy/figure_2.png")
    for (relative_path in c(files, "uveal_full/unpublished_note.txt")) {
        dir.create(dirname(file.path(snapshot_dir, relative_path)), recursive = TRUE, showWarnings = FALSE)
        writeLines(paste("synthetic", relative_path), file.path(snapshot_dir, relative_path))
    }
    writeLines(c("[INFO] start", log_revision), file.path(snapshot_dir, "run_log_20261201_120000.txt"))
    utils::write.csv(data.frame(
        source_path = "runtime",
        destination_path = file.path(snapshot_dir, files),
        status = "copied",
        bytes = 10,
        message = "Copied successfully."
    ), file.path(snapshot_dir, "publish_manifest.csv"), row.names = FALSE)

    list(snapshot_dir = snapshot_dir, shared_dir = file.path(tmp_root, "shared"), files = files)
}

#' Call build_share_package with fixed synthetic arguments
#'
#' @param ... Arguments overriding the defaults.
#' @return Result of `build_share_package()`.
build_test_package <- function(...) {
    defaults <- list(
        paper = "objective_4", stage = "01_revision-1", package_name = "coauthor-tables",
        snapshot_id = "2026-12-01", files = c("merged_tables/table_1.xlsx", "uveal_full/01_Efficacy/figure_2.png"),
        recipient = "Co-author", purpose = "Synthetic package.", package_date = as.Date("2026-12-04"),
        dry_run = FALSE
    )
    do.call(build_share_package, utils::modifyList(defaults, list(...)))
}

test_that("a package lands in shared/<paper>/<stage>/<date>-<name> with checksums, README and zip", {
    fixture <- local_share_snapshot(withr::local_tempdir())
    result <- build_test_package()

    expected_dir <- file.path(fixture$shared_dir, "objective 4", "01_revision-1", "2026-12-04-coauthor-tables")
    expect_equal(result$package_dir, expected_dir)
    expect_equal(result$commit, "abc1234def56")
    for (relative_path in fixture$files) {
        expect_equal(
            unname(tools::md5sum(file.path(expected_dir, relative_path))),
            unname(tools::md5sum(file.path(fixture$snapshot_dir, relative_path)))
        )
    }
    sums <- readLines(file.path(expected_dir, "SHA256SUMS.txt"))
    expect_length(sums, 2L)
    expect_true(all(grepl("^[0-9a-f]{64}  ", sums)))
    readme <- readLines(file.path(expected_dir, "README.md"))
    expect_true(any(grepl("outputs/2026-12-01", readme, fixed = TRUE)))
    expect_true(any(grepl("abc1234def56", readme, fixed = TRUE)))
    zipped <- zip::zip_list(result$zip_path)$filename
    expect_true(all(c("README.md", "SHA256SUMS.txt", fixture$files) %in% zipped))
    expect_false(file.exists(file.path(expected_dir, "uveal_full", "unpublished_note.txt")))
    expect_equal(
        sort(list.files(dirname(expected_dir), all.files = TRUE, no.. = TRUE)),
        sort(c("2026-12-04-coauthor-tables", "2026-12-04-coauthor-tables.zip"))
    )
})

test_that("published files still match after the export root moves", {
    tmp_root <- withr::local_tempdir()
    fixture <- local_share_snapshot(tmp_root)
    moved_root <- file.path(tmp_root, "moved")
    dir.create(moved_root)
    file.rename(file.path(tmp_root, "outputs"), file.path(moved_root, "outputs"))
    assign("EXPORT_ANALYSIS_DIR", file.path(moved_root, "outputs"), envir = .GlobalEnv)
    expect_no_error(build_test_package(dry_run = TRUE))
})

test_that("a failed build leaves no package folder behind and can be retried", {
    fixture <- local_share_snapshot(withr::local_tempdir())
    testthat::local_mocked_bindings(zipr = function(...) stop("disk full"), .package = "zip")
    expect_error(build_test_package(), "disk full")
    stage_dir <- file.path(fixture$shared_dir, "objective 4", "01_revision-1")
    expect_length(list.files(stage_dir, all.files = TRUE, no.. = TRUE), 0L)
})

test_that("the command line reports a flag given without a value", {
    expect_error(parse_share_package_args(c("--paper", "objective_4", "--purpose")), "Missing value for --purpose")
})

test_that("dry run validates and writes nothing", {
    fixture <- local_share_snapshot(withr::local_tempdir())
    result <- build_test_package(dry_run = TRUE)
    expect_true(result$dry_run)
    expect_false(dir.exists(fixture$shared_dir))
})

test_that("packages never overwrite, never take unpublished files, and refuse bad snapshots", {
    fixture <- local_share_snapshot(withr::local_tempdir())
    build_test_package()
    expect_error(build_test_package(), "never overwritten")
    expect_error(
        build_test_package(package_name = "other", files = "uveal_full/unpublished_note.txt"),
        "not published in snapshot"
    )
    expect_error(build_test_package(paper = "objectives_1_2"), "Unknown paper")
    expect_error(
        build_test_package(package_name = "escape", files = "uveal_full/../../2026-12-01/merged_tables/table_1.xlsx"),
        "plain snapshot-relative paths"
    )
    expect_error(build_test_package(package_name = "readme", files = "README.md"), "plain snapshot-relative paths")
    expect_error(build_test_package(stage = "revision3"), "must look like")
    expect_error(build_test_package(snapshot_id = "2026-01-01"), "not a published snapshot")

    writeLines("Superseded.", file.path(fixture$snapshot_dir, "SUPERSEDED.txt"))
    expect_error(build_test_package(package_name = "after-supersede"), "SUPERSEDED")
})

test_that("a snapshot run from a dirty working tree cannot be packaged", {
    local_share_snapshot(
        withr::local_tempdir(),
        log_revision = "[INFO] Source revision: abc1234def56 (uncommitted changes: TRUE)"
    )
    expect_error(build_test_package(), "uncommitted changes")
})
