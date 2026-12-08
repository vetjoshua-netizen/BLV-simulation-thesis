# One Slurm array task runs exactly one 100-replicate BLV scenario.
# It does not use local PSOCK workers: Slurm provides the parallelism.

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1L)
  stop("Usage: Rscript run_hpc_array_task.R <task_slot>")

task_slot <- suppressWarnings(as.integer(arguments[[1L]]))
if (is.na(task_slot) || task_slot < 1L)
  stop("task_slot must be a positive integer.")

source("simulation.R")
source("analysis.R")

results_dir <- file.path("results", "intervention_factorial_1950_100_runs_parallel")
grid_file <- file.path(results_dir, "scenario_grid.csv")
state_file <- file.path(results_dir, "initial_state_used.csv")
manifest_file <- file.path(results_dir, "hpc_array_manifest.csv")
model_version <- "v7_local_parallel_stable_age_1950_cohort_vaccination"
n_runs <- 100L
master_seed <- 12345L
horizon_years <- 40L

for (file in c(grid_file, state_file, manifest_file)) {
  if (!file.exists(file)) stop("Missing required file: ", file)
}

scenario_grid <- read.csv(grid_file, stringsAsFactors = FALSE)
initial_state_used <- read.csv(state_file, stringsAsFactors = FALSE)
manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)

task <- manifest[manifest$task_slot == task_slot, , drop = FALSE]
if (nrow(task) != 1L)
  stop("No unique scenario for task slot ", task_slot, ".")

scenario <- scenario_grid[task$scenario_index, , drop = FALSE]
state_row <- initial_state_used[
  match(scenario$herd_size, initial_state_used$herd_size),
  , drop = FALSE
]
if (nrow(state_row) != 1L || is.na(state_row$initial_prevalence))
  stop("No initial state found for herd size ", scenario$herd_size, ".")

result_file <- file.path(results_dir, paste0(scenario$scenario_id, ".rds"))
error_dir <- file.path(results_dir, "worker_errors")
dir.create(error_dir, recursive = TRUE, showWarnings = FALSE)
error_file <- file.path(error_dir, paste0(scenario$scenario_id, ".txt"))

# A final .rds is written atomically only after a scenario has fully completed.
# This project directory contains the matching code and results snapshot.
if (file.exists(result_file)) {
  cat("Skipping existing completed scenario:", scenario$scenario_id, "\n")
  quit(status = 0L)
}

started <- Sys.time()
cat("Starting", scenario$scenario_id, "(task slot", task_slot, ")\n")

tryCatch({
  params <- do.call(make_params, list(
    herd_size = scenario$herd_size,
    horizon_years = horizon_years,
    init_prevalence = state_row$initial_prevalence,
    init_LH_ratio = state_row$initial_LH_ratio,
    initial_prevalence_scope = state_row$initial_prevalence_scope,
    corrective_management = if (scenario$corrective_management == "CM_0") NULL else scenario$corrective_management,
    testing_enabled = scenario$testing_enabled,
    testing_interval_years = scenario$testing_interval_years,
    testing_target_group = scenario$testing_target_group,
    testing_remove_policy = scenario$testing_remove_policy,
    vaccination_enabled = scenario$vaccination_enabled,
    vaccination_groups = "heifer",
    vaccination_coverage = scenario$vaccination_coverage,
    vaccination_interval_years = scenario$vaccination_interval_years
  ))

  simulation_results <- run_strategy(
    params, n_runs = n_runs, master_seed = master_seed
  )
  scenario_summary <- cbind(
    scenario,
    master_seed = master_seed,
    horizon_years = horizon_years,
    summarise_intervention_outcomes(simulation_results)
  )
  final_results <- cbind(
    scenario_id = scenario$scenario_id,
    summarise_final_results(simulation_results)
  )
  scenario_result <- list(
    model_version = model_version,
    scenario = scenario,
    n_runs = n_runs,
    master_seed = master_seed,
    horizon_years = horizon_years,
    initial_state_used = state_row,
    params = params,
    summary = scenario_summary,
    final_results = final_results,
    simulation_results = simulation_results
  )

  temporary_file <- paste0(result_file, ".tmp_", Sys.getpid())
  on.exit(unlink(temporary_file), add = TRUE)
  saveRDS(scenario_result, temporary_file, compress = "gzip")
  if (!file.rename(temporary_file, result_file))
    stop("Could not save result to: ", result_file)

  if (file.exists(error_file)) unlink(error_file)
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  cat("Completed", scenario$scenario_id, "in", round(elapsed, 2), "minutes\n")
}, error = function(e) {
  writeLines(c(
    paste("Scenario:", scenario$scenario_id),
    paste("Task slot:", task_slot),
    paste("Time:", as.character(Sys.time())),
    paste("Error:", conditionMessage(e))
  ), error_file)
  stop(e)
})
