herd_size <- 100L                 # Choose: 100L, 200L, or 800L
initial_infected_age <- "cow"     # Choose: "calf", "heifer", or "cow"
initial_infected_state <- "I_H"   # Choose: "I_L" or "I_H"
n_runs <- 20L                     # Use 20 for a quick meeting check; 100 for formal burn-in
horizon_years <- 100L             # Annual trajectories will be saved from year 0 to this year

master_seed <- 12345L
overwrite_existing <- FALSE        # TRUE = rerun and replace previously saved replicate files


script_file <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_file))
  setwd(dirname(normalizePath(sub("^--file=", "", script_file[1]))))

if (!file.exists("simulation.R"))
  stop("Cannot find simulation.R. Set the working directory to the BLV-simulation folder first.")

source("simulation.R")
if (!exists("run_one", mode = "function"))
  stop("simulation.R was loaded, but run_one() is unavailable.")

if (!(herd_size %in% c(100L, 200L, 800L)))
  stop("herd_size must be 100L, 200L, or 800L.")
if (!(initial_infected_age %in% c("calf", "heifer", "cow")))
  stop("initial_infected_age must be calf, heifer, or cow.")
if (!(initial_infected_state %in% c("I_L", "I_H")))
  stop("initial_infected_state must be I_L or I_H.")


composition <- default_initial_composition(herd_size)

params <- make_params(
  herd_size = herd_size,
  horizon_years = horizon_years,
  init_calves = composition$calves,
  init_heifers = composition$heifers,
  init_cows = composition$cows,
  init_prevalence = 0,
  initial_infected_age = initial_infected_age,
  initial_infected_state = initial_infected_state,
  corrective_management = NULL,
  testing_enabled = FALSE,
  vaccination_enabled = FALSE,
  surveillance_interval_years = NULL,
  external_replacements_tested = TRUE
)

scenario_label <- paste(
  paste0("N", herd_size),
  paste0("one_", initial_infected_age),
  initial_infected_state,
  sep = "_"
)
output_dir <- file.path("results", "single_burnin", scenario_label)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(master_seed)
replicate_seeds <- sample.int(.Machine$integer.max, n_runs)
model_md5 <- unname(tools::md5sum("simulation.R"))

# Convert one annual record from the simulator into a simple one-row data frame.
extract_year <- function(record) {
  counts <- record$population_by_age_state
  population <- sum(unlist(record$population_by_age))

  low <- sum(vapply(AGE_CLASSES, function(ac) counts[[ac]][["I_L"]], integer(1)))
  high <- sum(vapply(AGE_CLASSES, function(ac) counts[[ac]][["I_H"]], integer(1)))

  data.frame(
    year = as.integer(record$year),
    population = population,
    calf_population = record$population_by_age$calf,
    heifer_population = record$population_by_age$heifer,
    cow_population = record$population_by_age$cow,
    infected_low = low,
    infected_high = high,
    prevalence_total = (low + high) / population,
    prevalence_calf = sum(unlist(counts$calf[c("I_L", "I_H")])) / record$population_by_age$calf,
    prevalence_heifer = sum(unlist(counts$heifer[c("I_L", "I_H")])) / record$population_by_age$heifer,
    prevalence_cow = sum(unlist(counts$cow[c("I_L", "I_H")])) / record$population_by_age$cow,

    # Annual demographic flows.  These make the population balance auditable.
    births_female = record$births_female,
    deaths_natural_calf = record$deaths_natural$calf,
    deaths_natural_heifer = record$deaths_natural$heifer,
    deaths_natural_cow = record$deaths_natural$cow,
    deaths_blv_calf = record$dead_blv$calf,
    deaths_blv_heifer = record$dead_blv$heifer,
    deaths_blv_cow = record$dead_blv$cow,
    calves_aged_to_heifer = record$calves_aged_to_heifer,
    heifers_aged_to_cow = record$heifers_aged_to_cow,
    heifers_promoted_for_replacement = record$heifers_promoted_for_replacement,
    heifers_sold_surplus = record$heifers_sold_surplus,
    cows_culled = record$culled_cow,
    external_cow_purchases = record$external_purchases,
    test_removed_calf = record$test_positive_removed_by_age$calf,
    test_removed_heifer = record$test_positive_removed_by_age$heifer,
    test_removed_cow = record$test_positive_removed_by_age$cow
  )
}

# The pale lines are individual stochastic runs.  The black line is the
# year-specific median, including runs in which infection has gone extinct.
plot_prevalence <- function(yearly) {
  years <- sort(unique(yearly$year))
  panel <- function(column, title, ylab = "Prevalence (%)", multiply_by_100 = TRUE) {
    values <- sapply(split(yearly[[column]], yearly$replicate), identity)
    if (is.null(dim(values))) values <- matrix(values, ncol = 1L)
    scale <- if (multiply_by_100) 100 else 1
    ymax <- if (multiply_by_100) 100 else max(values, na.rm = TRUE) * 1.08
    plot(range(years), c(0, ymax), type = "n", xlab = "Year", ylab = ylab, main = title)
    matlines(years, scale * values, col = adjustcolor("#2F80ED", alpha.f = 0.18), lty = 1)
    lines(years, scale * apply(values, 1, median, na.rm = TRUE), lwd = 2.5, col = "black")
  }

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 3, 0))
  panel("prevalence_total", "Total prevalence: I_L + I_H")
  panel("infected_low", "Number of low-infectious animals", ylab = "Animals", multiply_by_100 = FALSE)
  panel("infected_high", "Number of high-infectious animals", ylab = "Animals", multiply_by_100 = FALSE)
  active <- sapply(split(yearly, yearly$replicate), function(x) x$infected_low + x$infected_high > 0)
  if (is.null(dim(active))) active <- matrix(active, ncol = 1L)
  plot(years, rowSums(active), type = "l", lwd = 2.5, col = "#17365D",
       ylim = c(0, ncol(active)), xlab = "Year", ylab = "Runs with infection",
       main = "Infection persistence")
  mtext(paste("Single burn-in:", scenario_label, "|", n_runs, "runs"), outer = TRUE, cex = 1.1)
}

plot_age_structure <- function(yearly) {
  years <- sort(unique(yearly$year))
  panel <- function(column, title, color) {
    values <- sapply(split(yearly[[column]], yearly$replicate), identity)
    if (is.null(dim(values))) values <- matrix(values, ncol = 1L)
    ymax <- max(values, na.rm = TRUE) * 1.08
    plot(range(years), c(0, ymax), type = "n", xlab = "Year", ylab = "Number of animals", main = title)
    matlines(years, values, col = adjustcolor(color, alpha.f = 0.18), lty = 1)
    lines(years, apply(values, 1, median, na.rm = TRUE), lwd = 2.5, col = "black")
  }

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 3, 0))
  panel("calf_population", "Calves", "#3AAED8")
  panel("heifer_population", "Heifers", "#2CA25F")
  panel("cow_population", "Cows", "#756BB1")
  panel("population", "Total herd", "#444444")
  mtext(paste("Age structure:", scenario_label, "| black = yearly median"), outer = TRUE, cex = 1.1)
}

plot_age_prevalence <- function(yearly) {
  years <- sort(unique(yearly$year))
  panel <- function(column, title, color) {
    values <- sapply(split(yearly[[column]], yearly$replicate), identity)
    if (is.null(dim(values))) values <- matrix(values, ncol = 1L)
    plot(range(years), c(0, 100), type = "n", xlab = "Year", ylab = "Prevalence (%)", main = title)
    matlines(years, 100 * values, col = adjustcolor(color, alpha.f = 0.18), lty = 1)
    lines(years, 100 * apply(values, 1, median, na.rm = TRUE), lwd = 2.5, col = "black")
  }

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 3, 0))
  panel("prevalence_calf", "Calf prevalence", "#3AAED8")
  panel("prevalence_heifer", "Heifer prevalence", "#2CA25F")
  panel("prevalence_cow", "Cow prevalence", "#756BB1")
  panel("prevalence_total", "Whole-herd prevalence", "#17365D")
  mtext(paste("Prevalence by age:", scenario_label), outer = TRUE, cex = 1.1)
}

# Reconstruct the demographic balance for every replicate and every year.
# The event counts at year y describe events since the previous annual snapshot.
build_demographic_balance <- function(yearly) {
  by_run <- lapply(split(yearly, yearly$replicate), function(x) {
    x <- x[order(x$year), ]
    out <- data.frame(
      replicate = x$replicate,
      year = x$year,
      calf_population = x$calf_population,
      heifer_population = x$heifer_population,
      cow_population = x$cow_population,
      calf_observed_change = c(NA_real_, diff(x$calf_population)),
      heifer_observed_change = c(NA_real_, diff(x$heifer_population)),
      cow_observed_change = c(NA_real_, diff(x$cow_population)),
      births_female = x$births_female,
      calves_aged_to_heifer = x$calves_aged_to_heifer,
      heifers_aged_to_cow = x$heifers_aged_to_cow,
      heifers_promoted_for_replacement = x$heifers_promoted_for_replacement,
      heifers_sold_surplus = x$heifers_sold_surplus,
      heifer_natural_deaths = x$deaths_natural_heifer,
      heifer_blv_deaths = x$deaths_blv_heifer,
      heifer_test_removed = x$test_removed_heifer,
      cow_culled = x$cows_culled,
      external_cow_purchases = x$external_cow_purchases,
      stringsAsFactors = FALSE
    )

    out$calf_net_from_events <-
      out$births_female - x$deaths_natural_calf - x$deaths_blv_calf -
      out$calves_aged_to_heifer - x$test_removed_calf
    out$heifer_total_outflow <-
      out$heifer_natural_deaths + out$heifer_blv_deaths +
      out$heifers_aged_to_cow + out$heifers_promoted_for_replacement +
      out$heifers_sold_surplus + out$heifer_test_removed
    out$heifer_net_from_events <- out$calves_aged_to_heifer - out$heifer_total_outflow
    out$cow_net_from_events <-
      out$heifers_aged_to_cow + out$heifers_promoted_for_replacement +
      out$external_cow_purchases - x$deaths_natural_cow - x$deaths_blv_cow -
      out$cow_culled - x$test_removed_cow
    out
  })

  each_run <- do.call(rbind, by_run)
  number_columns <- setdiff(
    names(each_run)[vapply(each_run, is.numeric, logical(1))],
    c("replicate", "year")
  )
  mean_by_year <- aggregate(each_run[number_columns], list(year = each_run$year), mean, na.rm = TRUE)
  names(mean_by_year)[1] <- "year"
  list(each_run = each_run, mean_by_year = mean_by_year)
}

# This figure answers the question: why did the heifer group change?
# All flow lines are mean numbers of animals per run in that year.
plot_heifer_balance <- function(balance) {
  x <- balance$mean_by_year
  x <- x[x$year > 0, ]
  years <- x$year

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 3, 0))

  plot(years, x$heifer_population, type = "l", lwd = 2.5, col = "black",
       xlab = "Year", ylab = "Mean number of heifers", main = "Heifer population")

  ylim_change <- range(c(x$heifer_observed_change, x$heifer_net_from_events), na.rm = TRUE)
  plot(years, x$heifer_observed_change, type = "l", lwd = 2.5, col = "black",
       ylim = ylim_change, xlab = "Year", ylab = "Mean change in heifers",
       main = "Observed change versus event balance")
  lines(years, x$heifer_net_from_events, lwd = 2, col = "#D55E00", lty = 2)
  abline(h = 0, lty = 3, col = "grey50")
  legend("topright", c("Observed change", "Inflow − outflow"),
         col = c("black", "#D55E00"), lwd = c(2.5, 2), lty = c(1, 2), bty = "n")

  plot(years, x$calves_aged_to_heifer, type = "l", lwd = 2.5, col = "#009E73",
       ylim = range(c(x$calves_aged_to_heifer, x$heifer_total_outflow), na.rm = TRUE),
       xlab = "Year", ylab = "Mean animals per year", main = "Heifer inflow and total outflow")
  lines(years, x$heifer_total_outflow, lwd = 2.5, col = "#CC79A7")
  legend("topright", c("Calves aged to heifer", "All heifer outflow"),
         col = c("#009E73", "#CC79A7"), lwd = 2.5, bty = "n")

  components <- cbind(
    natural_death = x$heifer_natural_deaths,
    BLV_death = x$heifer_blv_deaths,
    scheduled_to_cow = x$heifers_aged_to_cow,
    replacement_promotion = x$heifers_promoted_for_replacement,
    surplus_sale = x$heifers_sold_surplus,
    test_removal = x$heifer_test_removed
  )
  matplot(years, components, type = "l", lty = 1, lwd = 2,
          col = c("#E69F00", "#D55E00", "#0072B2", "#CC79A7", "#666666", "#000000"),
          xlab = "Year", ylab = "Mean animals per year", main = "Where heifers leave")
  legend("topright", legend = colnames(components),
         col = c("#E69F00", "#D55E00", "#0072B2", "#CC79A7", "#666666", "#000000"),
         lwd = 2, cex = 0.72, bty = "n")

  mtext(paste("Heifer demographic balance:", scenario_label), outer = TRUE, cex = 1.1)
}

trajectories <- vector("list", n_runs)
for (j in seq_len(n_runs)) {
  run_file <- file.path(output_dir, sprintf("run_%03d.rds", j))
  use_existing <- FALSE

  if (file.exists(run_file) && !overwrite_existing) {
    saved <- tryCatch(readRDS(run_file), error = function(e) NULL)
    use_existing <- !is.null(saved) &&
      identical(saved$params, params) &&
      identical(saved$model_md5, model_md5) &&
      identical(saved$seed, replicate_seeds[j])
  }

  if (use_existing) {
    trajectory <- saved$trajectory
    message("Using saved run ", j, "/", n_runs)
  } else {
    message("Running ", scenario_label, ": replicate ", j, "/", n_runs)
    run <- run_one(params, replicate_seeds[j])
    trajectory <- do.call(rbind, lapply(run$year_records, extract_year))
    trajectory <- trajectory[!duplicated(trajectory$year, fromLast = TRUE), ]
    saveRDS(list(params = params, model_md5 = model_md5,
                 seed = replicate_seeds[j], trajectory = trajectory), run_file)
  }

  trajectory$replicate <- j
  trajectory$seed <- replicate_seeds[j]
  trajectories[[j]] <- trajectory
}

yearly <- do.call(rbind, trajectories)
write.csv(yearly, file.path(output_dir, "yearly_trajectories.csv"), row.names = FALSE)

# These two files provide the year-by-year numerical explanation for changes
# in each age group.  The heifer columns are the main diagnostic output.
demographic_balance <- build_demographic_balance(yearly)
write.csv(demographic_balance$each_run,
          file.path(output_dir, "demographic_balance_each_run.csv"), row.names = FALSE)
write.csv(demographic_balance$mean_by_year,
          file.path(output_dir, "demographic_balance_mean_by_year.csv"), row.names = FALSE)

final <- yearly[yearly$year == horizon_years, ]
active <- final$infected_low + final$infected_high > 0
summary <- data.frame(
  scenario = scenario_label,
  herd_size = herd_size,
  introduced_age = initial_infected_age,
  introduced_state = initial_infected_state,
  n_runs = n_runs,
  horizon_years = horizon_years,
  active_runs_at_horizon = sum(active),
  extinct_runs_at_horizon = sum(!active),
  mean_final_prevalence_all_runs = mean(final$prevalence_total),
  median_final_prevalence_all_runs = median(final$prevalence_total),
  mean_final_prevalence_active_runs = if (any(active)) mean(final$prevalence_total[active]) else NA_real_,
  stringsAsFactors = FALSE
)
write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
saveRDS(list(params = params, replicate_seeds = replicate_seeds,
             yearly = yearly, summary = summary),
        file.path(output_dir, "single_scenario_result.rds"))

# Save all four figures as PNG files and then draw them in RStudio's plot pane.
plot_files <- c(
  prevalence = file.path(output_dir, "01_prevalence_and_persistence.png"),
  age_structure = file.path(output_dir, "02_age_structure.png"),
  age_prevalence = file.path(output_dir, "03_prevalence_by_age.png"),
  heifer_balance = file.path(output_dir, "04_heifer_demographic_balance.png")
)

png(plot_files[["prevalence"]], width = 1800, height = 1300, res = 160)
plot_prevalence(yearly)
dev.off()

png(plot_files[["age_structure"]], width = 1800, height = 1300, res = 160)
plot_age_structure(yearly)
dev.off()

png(plot_files[["age_prevalence"]], width = 1800, height = 1300, res = 160)
plot_age_prevalence(yearly)
dev.off()

png(plot_files[["heifer_balance"]], width = 1800, height = 1300, res = 160)
plot_heifer_balance(demographic_balance)
dev.off()

if (interactive()) {
  dev.new(); plot_prevalence(yearly)
  dev.new(); plot_age_structure(yearly)
  dev.new(); plot_age_prevalence(yearly)
  dev.new(); plot_heifer_balance(demographic_balance)
}

print(summary)
message("Finished. Results and all plots are saved in: ", normalizePath(output_dir))
View(read.csv(
  "C:/Users/jjagk/Desktop/study/thesis/code/simulation/BLV-simulation/results/single_burnin/12-38-50/demographic_balance_mean_by_year.csv"
))

View(read.csv(
  "C:/Users/jjagk/Desktop/study/thesis/code/simulation/BLV-simulation/results/single_burnin/9-24-50/demographic_balance_mean_by_year.csv"
))

