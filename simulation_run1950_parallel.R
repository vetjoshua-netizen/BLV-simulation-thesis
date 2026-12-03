# Parallel Windows runner for the 1,950-scenario BLV intervention design.
#
# Each worker runs one complete scenario (100 stochastic replicates by default)
# and writes one independent .rds result.  This makes the batch resumable:
# rerunning this file reuses compatible completed scenarios.
#
# On the 16-logical-core laptop, start with 8 workers. Do not increase this
# unless memory remains comfortably below about 80% during a full 100-run job.

script_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_file))
  setwd(dirname(normalizePath(sub("^--file=", "", script_file[1]))))

# This is the formal analysis runner.  Keep it explicitly tied to the
# validated original model so a leftover R option cannot accidentally switch
# a production run to the experimental optimized implementation.
model_source <- "simulation.R"
if (!file.exists(model_source) || !file.exists("analysis.R"))
  stop("Cannot find simulation.R or analysis.R in the BLV-simulation folder.")

source(model_source)
source("analysis.R")
# Diagnostic scripts are deliberately separate from the formal runner.
# They are useful for one-off checks, but a 1,950-scenario production run
# must not depend on them being present in the project folder.
# -------------------------------------------------------------------------
# Batch settings
# -------------------------------------------------------------------------
n_runs <- getOption("blv_intervention_n_runs", 100L)
master_seed <- 12345L
horizon_years <- 40L
overwrite_existing <- FALSE
selected_scenario_ids <- getOption("blv_parallel_selected_scenario_ids", NULL)

# Recommended local setting: eight simultaneous scenarios. A user may set
# options(blv_parallel_workers = 6L) before sourcing this file to reduce load.
requested_workers <- getOption("blv_parallel_workers", 10L)
available_cores <- parallel::detectCores(logical = TRUE)
if (is.na(available_cores)) available_cores <- 2L
max_safe_workers <- max(1L, available_cores - 2L)

initial_state_mode <- "stable_age_structure"
initial_prevalence_scope <- "all_age_groups"
initial_LH_ratio <- 0.70

# Change this one value after the C50 analysis is complete.
c50_coverage <- 0.70
herd_sizes <- c(100L, 200L, 800L)
management_levels <- c("CM_0", "CM_25", "CM_50", "CM_90", "CM_99")

# 1 no-testing setting + 3 intervals x 2 removal policies x 2 target groups.
testing_active <- expand.grid(
  testing_interval_years = c(0.25, 0.50, 1.00),
  testing_remove_policy = c("high_only", "all_positive"),
  testing_target_group = c("all", "heifer_cow"),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
testing_active$testing_enabled <- TRUE
testing_active$testing_setting <- paste(
  testing_active$testing_remove_policy,
  ifelse(testing_active$testing_target_group == "all", "all_herd", "heifer_cow"),
  paste0(testing_active$testing_interval_years * 12, "_months"),
  sep = "_"
)
testing_levels <- rbind(
  data.frame(
    testing_setting = "none",
    testing_enabled = FALSE,
    testing_remove_policy = "all_positive",
    testing_target_group = "all",
    testing_interval_years = 0.25,
    stringsAsFactors = FALSE
  ),
  testing_active[, c("testing_setting", "testing_enabled", "testing_remove_policy",
                     "testing_target_group", "testing_interval_years")]
)

# 1 no-vaccination setting + 3 coverages x 3 campaign intervals.
vaccination_active <- expand.grid(
  vaccination_coverage_label = c("50", "C50", "100"),
  vaccination_interval_years = c(0.25, 0.50, 1.00),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
coverage_lookup <- c("50" = 0.50, "C50" = c50_coverage, "100" = 1.00)
vaccination_active$vaccination_coverage <- unname(
  coverage_lookup[vaccination_active$vaccination_coverage_label]
)
vaccination_active$vaccination_enabled <- TRUE
vaccination_active$vaccination_setting <- paste0(
  "coverage_", vaccination_active$vaccination_coverage_label, "_",
  vaccination_active$vaccination_interval_years * 12, "_months"
)
vaccination_programmes <- rbind(
  data.frame(
    vaccination_setting = "none",
    vaccination_enabled = FALSE,
    vaccination_coverage_label = "0",
    vaccination_coverage = 0,
    vaccination_interval_years = 0.25,
    stringsAsFactors = FALSE
  ),
  vaccination_active[, c("vaccination_setting", "vaccination_enabled",
                         "vaccination_coverage_label", "vaccination_coverage",
                         "vaccination_interval_years")]
)

if (isTRUE(all.equal(c50_coverage, 0.50)))
  warning("C50 coverage equals 50%; these two vaccination programmes are duplicates.")

# Kept separate from the sequential runner to avoid concurrent writes to the
# same result folder.  Do not run both runner scripts against one folder.
results_dir <- getOption(
  "blv_parallel_results_dir",
  file.path("results", "intervention_factorial_1950_100_runs_parallel")
)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Burn-in endemic prevalence and initial age composition
# -------------------------------------------------------------------------
# Direct values from the completed 100-run replacement burn-in.  For each
# herd size, this is the median of mean_prevalence_active_runs across the six
# one-animal introduction scenarios (calf/heifer/cow x I_L/I_H).
stable_prevalence <- data.frame(
  herd_size = c(100L, 200L, 800L),
  initial_prevalence = c(
    0.888216253556,
    0.891099607537,
    0.890266331043
  )
)

initial_compositions <- lapply(herd_sizes, default_initial_composition)
initial_state_used <- data.frame(
  herd_size = herd_sizes,
  initial_state_mode = initial_state_mode,
  initial_prevalence_scope = initial_prevalence_scope,
  init_calves = vapply(initial_compositions, function(x) x$calves, numeric(1)),
  init_heifers = vapply(initial_compositions, function(x) x$heifers, numeric(1)),
  init_cows = vapply(initial_compositions, function(x) x$cows, numeric(1)),
  initial_prevalence_source = "Completed 100-run replacement burn-in; median across six introduction scenarios",
  initial_prevalence = stable_prevalence$initial_prevalence[
    match(herd_sizes, stable_prevalence$herd_size)
  ],
  initial_LH_ratio = initial_LH_ratio,
  stringsAsFactors = FALSE
)
if (anyNA(initial_state_used$initial_prevalence))
  stop("The burn-in summary is missing one or more herd sizes.")
write.csv(initial_state_used, file.path(results_dir, "initial_state_used.csv"), row.names = FALSE)

# -------------------------------------------------------------------------
# Create the 3 x 5 x 13 x 10 = 1,950 scenario grid
# -------------------------------------------------------------------------
scenario_grid <- expand.grid(
  herd_size = herd_sizes,
  corrective_management = management_levels,
  testing_setting = testing_levels$testing_setting,
  vaccination_setting = vaccination_programmes$vaccination_setting,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
scenario_grid <- merge(scenario_grid, testing_levels, by = "testing_setting", all.x = TRUE, sort = FALSE)
scenario_grid <- merge(scenario_grid, vaccination_programmes,
                       by = "vaccination_setting", all.x = TRUE, sort = FALSE)
scenario_grid$corrective_management <- factor(scenario_grid$corrective_management,
                                               levels = management_levels)
scenario_grid$testing_setting <- factor(scenario_grid$testing_setting,
                                        levels = testing_levels$testing_setting)
scenario_grid$vaccination_setting <- factor(scenario_grid$vaccination_setting,
                                            levels = vaccination_programmes$vaccination_setting)
scenario_grid <- scenario_grid[order(
  scenario_grid$herd_size,
  scenario_grid$corrective_management,
  scenario_grid$testing_setting,
  scenario_grid$vaccination_setting
), ]
scenario_grid$corrective_management <- as.character(scenario_grid$corrective_management)
scenario_grid$testing_setting <- as.character(scenario_grid$testing_setting)
scenario_grid$vaccination_setting <- as.character(scenario_grid$vaccination_setting)
scenario_grid$scenario_id <- sprintf("scenario_%04d", seq_len(nrow(scenario_grid)))
scenario_grid$initial_state_mode <- initial_state_mode
scenario_grid$initial_prevalence_scope <- initial_prevalence_scope
scenario_grid <- scenario_grid[, c(
  "scenario_id", "herd_size", "initial_state_mode", "initial_prevalence_scope",
  "corrective_management", "testing_setting", "testing_enabled",
  "testing_target_group", "testing_remove_policy", "testing_interval_years",
  "vaccination_setting", "vaccination_enabled", "vaccination_coverage_label",
  "vaccination_coverage", "vaccination_interval_years"
)]
stopifnot(nrow(scenario_grid) == 1950L)
write.csv(scenario_grid, file.path(results_dir, "scenario_grid.csv"), row.names = FALSE)
selected_indices <- if (is.null(selected_scenario_ids)) {
  seq_len(nrow(scenario_grid))
} else {
  match(selected_scenario_ids, scenario_grid$scenario_id)
}
if (anyNA(selected_indices))
  

model_version <- if (identical(normalizePath(model_source), normalizePath("simulation.R"))) {
  "v7_local_parallel_stable_age_1950_cohort_vaccination"
} else {
  paste0(
    "v9_optimized_replacement_index_1950_",
    unname(tools::md5sum(model_source))
  )
}
progress_file <- file.path(results_dir, "progress.csv")
progress <- data.frame(
  scenario_id = scenario_grid$scenario_id,
  status = "pending",
  started_at = NA_character_,
  completed_at = NA_character_,
  elapsed_minutes = NA_real_,
  message = NA_character_,
  stringsAsFactors = FALSE
)
if (file.exists(progress_file)) {
  previous_progress <- read.csv(progress_file, stringsAsFactors = FALSE)
  keep <- intersect(names(progress), names(previous_progress))
  progress[, keep] <- previous_progress[match(progress$scenario_id,
                                                previous_progress$scenario_id), keep]
}
write_progress <- function() write.csv(progress, progress_file, row.names = FALSE)

completed_summaries <- list()
completed_finals <- list()
save_partial_tables <- function() {
  if (!length(completed_summaries)) return(invisible(NULL))
  write.csv(do.call(rbind, completed_summaries),
            file.path(results_dir, "scenario_summary_partial.csv"), row.names = FALSE)
  write.csv(do.call(rbind, completed_finals),
            file.path(results_dir, "replicate_final_results_partial.csv"), row.names = FALSE)
  invisible(NULL)
}

# A worker receives only one scenario. It writes its own .rds file, avoiding
# large simulation-result transfers back to the main R process.
run_scenario_worker <- function(job) {
  started <- Sys.time()
  scenario <- job$scenario
  result_file <- job$result_file
  temporary_file <- paste0(result_file, ".tmp_", Sys.getpid())
  error_file <- file.path(job$results_dir, "worker_errors",
                          paste0(scenario$scenario_id, ".txt"))
  if (file.exists(error_file)) unlink(error_file)
  on.exit(unlink(temporary_file), add = TRUE)

  output <- tryCatch({
    params_args <- list(
      herd_size = scenario$herd_size,
      horizon_years = job$horizon_years,
      init_prevalence = job$initial_prevalence,
      init_LH_ratio = job$initial_LH_ratio,
      initial_prevalence_scope = job$initial_prevalence_scope,
      corrective_management = if (scenario$corrective_management == "CM_0") NULL else scenario$corrective_management,
      testing_enabled = scenario$testing_enabled,
      testing_interval_years = scenario$testing_interval_years,
      testing_target_group = scenario$testing_target_group,
      testing_remove_policy = scenario$testing_remove_policy,
      vaccination_enabled = scenario$vaccination_enabled,
      vaccination_groups = "heifer",
      vaccination_coverage = scenario$vaccination_coverage,
      vaccination_interval_years = scenario$vaccination_interval_years
    )
    params <- do.call(make_params, params_args)
    simulation_results <- run_strategy(
      params, n_runs = job$n_runs, master_seed = job$master_seed
    )
    scenario_summary <- cbind(
      scenario,
      master_seed = job$master_seed,
      horizon_years = job$horizon_years,
      summarise_intervention_outcomes(simulation_results)
    )
    final_results <- cbind(
      scenario_id = scenario$scenario_id,
      summarise_final_results(simulation_results)
    )
    scenario_result <- list(
      model_version = job$model_version,
      scenario = scenario,
      n_runs = job$n_runs,
      master_seed = job$master_seed,
      horizon_years = job$horizon_years,
      initial_state_used = job$initial_state_used,
      params = params,
      summary = scenario_summary,
      final_results = final_results,
      simulation_results = simulation_results
    )
    saveRDS(scenario_result, temporary_file, compress = "gzip")
    if (!file.rename(temporary_file, result_file))
      stop("Could not move temporary result into place: ", result_file)
    list(ok = TRUE, summary = scenario_summary, final_results = final_results)
  }, error = function(e) {
    error_dir <- file.path(job$results_dir, "worker_errors")
    dir.create(error_dir, recursive = TRUE, showWarnings = FALSE)
    error_file <- file.path(error_dir, paste0(scenario$scenario_id, ".txt"))
    writeLines(
      c(
        paste("Scenario:", scenario$scenario_id),
        paste("Time:", as.character(Sys.time())),
        paste("Error:", conditionMessage(e))
      ),
      con = error_file
    )
    list(ok = FALSE, message = conditionMessage(e))
  })

  output$scenario_id <- scenario$scenario_id
  output$started_at <- as.character(started)
  output$completed_at <- as.character(Sys.time())
  output$elapsed_minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  output
}

# Reuse compatible existing results before starting the cluster.
pending_indices <- integer(0)
for (i in selected_indices) {
  scenario <- scenario_grid[i, , drop = FALSE]
  result_file <- file.path(results_dir, paste0(scenario$scenario_id, ".rds"))
  existing <- if (file.exists(result_file) && !overwrite_existing) {
    tryCatch(readRDS(result_file), error = function(e) NULL)
  } else {
    NULL
  }
  compatible <- !is.null(existing) &&
    identical(existing$model_version, model_version) &&
    identical(existing$n_runs, n_runs) &&
    identical(existing$master_seed, master_seed) &&
    identical(existing$scenario, scenario)

  progress_index <- match(scenario$scenario_id, progress$scenario_id)
  if (compatible) {
    completed_summaries[[length(completed_summaries) + 1L]] <- existing$summary
    completed_finals[[length(completed_finals) + 1L]] <- existing$final_results
    progress$status[progress_index] <- "complete_existing"
    progress$completed_at[progress_index] <- as.character(Sys.time())
    progress$message[progress_index] <- "Compatible saved result reused."
  } else {
    pending_indices <- c(pending_indices, i)
    progress$status[progress_index] <- "pending"
  }
}
write_progress()
save_partial_tables()

if (!length(pending_indices)) {
  message("All selected compatible scenarios are already complete.")
} else {
  n_workers <- min(as.integer(requested_workers), max_safe_workers, length(pending_indices))
  if (is.na(n_workers) || n_workers < 1L) n_workers <- 1L
  project_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  message("Starting ", n_workers, " local workers for ", length(pending_indices),
          " pending scenarios (", length(selected_indices), " selected).")
  message("Progress is updated after each batch of up to ", n_workers, " scenarios.")

  worker_log <- file.path(results_dir, "parallel_worker_console.log")
  cluster <- parallel::makeCluster(n_workers, type = "PSOCK", outfile = worker_log)
  parallel::clusterExport(cluster, c("project_dir", "model_source", "run_scenario_worker"),
                          envir = environment())
  parallel::clusterEvalQ(cluster, {
    setwd(project_dir)
    source(model_source)
    source("analysis.R")
    NULL
  })

  batches <- split(pending_indices,
                   ceiling(seq_along(pending_indices) / n_workers))
  for (batch_number in seq_along(batches)) {
    indices <- batches[[batch_number]]
    jobs <- lapply(indices, function(i) {
      scenario <- scenario_grid[i, , drop = FALSE]
      state_row <- initial_state_used[match(scenario$herd_size,
                                            initial_state_used$herd_size), , drop = FALSE]
      list(
        scenario = scenario,
        result_file = file.path(results_dir, paste0(scenario$scenario_id, ".rds")),
        results_dir = results_dir,
        initial_prevalence = state_row$initial_prevalence,
        initial_state_used = state_row,
        initial_LH_ratio = initial_LH_ratio,
        initial_prevalence_scope = initial_prevalence_scope,
        n_runs = n_runs,
        master_seed = master_seed,
        horizon_years = horizon_years,
        model_version = model_version
      )
    })

    scenario_ids <- vapply(jobs, function(x) x$scenario$scenario_id, character(1))
    message("Starting batch ", batch_number, "/", length(batches), ": ",
            paste(scenario_ids, collapse = ", "))
    for (scenario_id in scenario_ids) {
      progress_index <- match(scenario_id, progress$scenario_id)
      progress$status[progress_index] <- "running"
      progress$started_at[progress_index] <- as.character(Sys.time())
      progress$completed_at[progress_index] <- NA_character_
      progress$message[progress_index] <- NA_character_
    }
    write_progress()

    batch_results <- parallel::parLapplyLB(cluster, jobs, run_scenario_worker)
    for (one_result in batch_results) {
      progress_index <- match(one_result$scenario_id, progress$scenario_id)
      progress$started_at[progress_index] <- one_result$started_at
      progress$completed_at[progress_index] <- one_result$completed_at
      progress$elapsed_minutes[progress_index] <- one_result$elapsed_minutes
      if (isTRUE(one_result$ok)) {
        completed_summaries[[length(completed_summaries) + 1L]] <- one_result$summary
        completed_finals[[length(completed_finals) + 1L]] <- one_result$final_results
        progress$status[progress_index] <- "complete"
        progress$message[progress_index] <- "Saved successfully."
      } else {
        progress$status[progress_index] <- "error"
        progress$message[progress_index] <- one_result$message
      }
    }
    write_progress()
    save_partial_tables()
    complete_n <- sum(progress$status %in% c("complete", "complete_existing"))
    message("Finished batch ", batch_number, ". Completed: ", complete_n,
            " / ", nrow(scenario_grid))
  }
  parallel::stopCluster(cluster)
}

save_partial_tables()
if (length(completed_summaries)) {
  write.csv(do.call(rbind, completed_summaries),
            file.path(results_dir, "scenario_summary.csv"), row.names = FALSE)
  write.csv(do.call(rbind, completed_finals),
            file.path(results_dir, "replicate_final_results.csv"), row.names = FALSE)
}
write_progress()
message("Finished. Completed scenarios: ",
        sum(progress$status %in% c("complete", "complete_existing")),
        " / ", nrow(scenario_grid))
message("Results saved in: ", normalizePath(results_dir))


#setwd("C:/Users/jjagk/Desktop/study/thesis/code/simulation/BLV-simulation")
#options(blv_parallel_workers = 14L)
#source("simulation_run1950_parallel.R")