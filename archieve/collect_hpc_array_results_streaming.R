# Memory-efficient collector for the 1,950 HPC scenario results.
#
# Each .rds contains full annual trajectories. Read one result at a time,
# immediately append only its two analysis tables to temporary CSV files, and
# then release the full simulation object. This avoids holding all 1,950
# trajectories in memory at once.

results_dir <- file.path("results", "intervention_factorial_1950_100_runs_parallel")
grid_file <- file.path(results_dir, "scenario_grid.csv")
scenario_grid <- read.csv(grid_file, stringsAsFactors = FALSE)

result_files <- file.path(results_dir, paste0(scenario_grid$scenario_id, ".rds"))
missing <- scenario_grid$scenario_id[!file.exists(result_files)]
if (length(missing)) {
  stop(
    length(missing), " scenario result(s) are still missing. First missing: ",
    paste(head(missing, 10L), collapse = ", ")
  )
}

summary_file <- file.path(results_dir, "scenario_summary.csv")
final_file <- file.path(results_dir, "replicate_final_results.csv")
summary_tmp <- paste0(summary_file, ".tmp_", Sys.getpid())
final_tmp <- paste0(final_file, ".tmp_", Sys.getpid())
on.exit(unlink(c(summary_tmp, final_tmp)), add = TRUE)

write_first <- TRUE
for (i in seq_along(result_files)) {
  one_result <- readRDS(result_files[[i]])

  utils::write.table(
    one_result$summary,
    file = summary_tmp,
    sep = ",",
    row.names = FALSE,
    col.names = write_first,
    append = !write_first,
    quote = TRUE
  )
  utils::write.table(
    one_result$final_results,
    file = final_tmp,
    sep = ",",
    row.names = FALSE,
    col.names = write_first,
    append = !write_first,
    quote = TRUE
  )

  write_first <- FALSE
  rm(one_result)
  if (i %% 50L == 0L) {
    gc(FALSE)
    cat("Collected", i, "of", length(result_files), "scenarios\n")
  }
}

if (!file.rename(summary_tmp, summary_file))
  stop("Could not save: ", summary_file)
if (!file.rename(final_tmp, final_file))
  stop("Could not save: ", final_file)

cat("Wrote", nrow(scenario_grid), "scenario summaries and ",
    nrow(scenario_grid) * 100L, "replicate-level rows.\n", sep = "")
