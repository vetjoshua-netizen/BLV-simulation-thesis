# Build a manifest containing only scenarios that do not already have a
# compatible saved result. Run this once on the HPC before submitting the
# Slurm array.

results_dir <- file.path("results", "intervention_factorial_1950_100_runs_parallel")
grid_file <- file.path(results_dir, "scenario_grid.csv")
manifest_file <- file.path(results_dir, "hpc_array_manifest.csv")

if (!file.exists(grid_file))
  stop("Missing scenario grid: ", grid_file)

scenario_grid <- read.csv(grid_file, stringsAsFactors = FALSE)
if (nrow(scenario_grid) != 1950L)
  stop("Expected 1,950 scenarios, found ", nrow(scenario_grid), ".")

# The original runner writes each result to a temporary path and renames it to
# its final .rds name only after saveRDS() succeeds. Therefore a final .rds is
# a reliable completion marker and avoids decompressing every large result just
# to prepare an array manifest. Use a new results directory if model settings
# are intentionally changed.
complete <- file.exists(file.path(
  results_dir, paste0(scenario_grid$scenario_id, ".rds")
))

pending_indices <- which(!complete)
manifest <- data.frame(
  task_slot = seq_along(pending_indices),
  scenario_index = pending_indices,
  scenario_id = scenario_grid$scenario_id[pending_indices],
  stringsAsFactors = FALSE
)

temporary_file <- paste0(manifest_file, ".tmp_", Sys.getpid())
write.csv(manifest, temporary_file, row.names = FALSE)
if (!file.rename(temporary_file, manifest_file))
  stop("Could not save manifest: ", manifest_file)

cat("Compatible completed scenarios:", sum(complete), "\n")
cat("Pending scenarios:", nrow(manifest), "\n")
cat("Manifest:", normalizePath(manifest_file), "\n")
