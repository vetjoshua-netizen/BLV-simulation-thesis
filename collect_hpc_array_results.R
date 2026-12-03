# Run only after all array tasks have completed successfully. It combines the
# independently saved scenario .rds files into the two analysis CSV files.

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

all_results <- lapply(result_files, readRDS)
summary_table <- do.call(rbind, lapply(all_results, `[[`, "summary"))
final_table <- do.call(rbind, lapply(all_results, `[[`, "final_results"))

summary_table <- summary_table[order(summary_table$scenario_id), , drop = FALSE]
final_table <- final_table[order(final_table$scenario_id, final_table$replicate), , drop = FALSE]

write.csv(summary_table, file.path(results_dir, "scenario_summary.csv"), row.names = FALSE)
write.csv(final_table, file.path(results_dir, "replicate_final_results.csv"), row.names = FALSE)

cat("Wrote", nrow(summary_table), "scenario summaries and", nrow(final_table),
    "replicate-level rows.\n")
