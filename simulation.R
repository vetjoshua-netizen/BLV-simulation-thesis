# BLV individual-based simulation. No plotting dependency.
# Hybrid model: exact SSA stochastic events + chronological scheduled events.
# TODOs preserved: confirm receiving-age-class I_L/I_H assignment and dam-state
# vertical assignment.
# "eradicated" means undetected under surveillance, not infection-free.
# Transmission is herd-wide, with age retained for demography and diagnosis.
# A vaccine dose takes with a specified probability; successful protection is permanent.

if (!requireNamespace("R6", quietly=TRUE)) 
  stop("Package 'R6' is required.")

#1 constants
STATES <- c("S","R","I_L","I_H");
AGE_CLASSES <- c("calf","heifer","cow")

# Stable age composition estimated from the 12-38-50 burn-in:
# 9.26 calves, 24.49 heifers and 50.00 cows (total = 83.75 animals).
# The values are normalised so that herd_size remains the total starting herd.
stable_age_proportions <- c(
  calf = 9.26 / 83.75,
  heifer = 24.49 / 83.75,
  cow = 50.00 / 83.75
)

default_initial_composition <- function(n) {
  x <- round(stable_age_proportions[c("calf", "heifer")] * n)
  list(
    calves = as.integer(x["calf"]),
    heifers = as.integer(x["heifer"]),
    cows = as.integer(n - sum(x))
  )
}

#2 parameters
make_params <- function(
    herd_size=100L,
    horizon_years=40,
    init_calves=NULL,
    init_heifers=NULL,
    init_cows=NULL,
    init_prevalence=.2,#use 0,2 to run burnin, and use burnin result as real init_prevalence
    init_LH_ratio=.70,
    initial_prevalence_scope="cows_only",
    female_calf_entry_rate=.38,
    calf_mortality_rate=.10, #0.05
    heifer_mortality_rate=.08,
    cow_culling_rate=.34,
    calf_to_heifer_age=.5,
    heifer_to_cow_age=2,
    # A heifer may fill a vacant cow place only when close to first calving.
    # Default window: 22–24 months.  If no eligible heifer is available,
    # a replacement cow is purchased.
    replacement_heifer_min_age=22/12,
    replacement_heifer_max_age=24/12,
    target_cows=NULL,
    perinatal_transmission_rate=.186,
    maternal_waning_rate=NULL,
    beta_Snv_LInv=.008722059 * 365,
    beta_Snv_HInv=.09607751 * 365,
    beta_Sv_LInv=7.518942e-05 * 365,
    beta_Sv_HInv=.0008282463 * 365,
    beta_Snv_LIv=3.454594e-268 * 365,
    beta_Sv_LIv=2.978069e-270 * 365,
    blv_mortality_rate=c(calf=0,heifer=0,cow=.05),
    external_replacements_tested=TRUE,
    external_prevalence=.15, #doesnt matter
    external_LH_ratio=.5, #doesnt matter
    surveillance_interval_years=.25,
    n_clean_samples_required=3L,
    cap_herd_at_target=TRUE,

    # Corrective management reduces the horizontal force of infection by the
    corrective_management=NULL,
    corrective_management_efficacy=c(CM_0=0,CM_25=.25,CM_50=.50,CM_90=.90,CM_99=.99), #tbc
    
    # Test-and-remove intervention.
    testing_enabled=FALSE,
    testing_interval_years=.5, #0.25; 0.50; 1.00
    testing_target_group="all",  # "all" or "heifer_cow"
    testing_remove_policy="all_positive",
    testing_sensitivity_older=.95,
    testing_sensitivity_calf=.91,
    surveillance_sensitivity_older=.95,
    surveillance_sensitivity_calf=.91,

    # Coverage is uptake. Vaccine take is all-or-nothing; successful
    # protection lasts for the remainder of the animal's life.
    vaccination_enabled=FALSE,

    vaccination_groups="heifer",
    vaccination_coverage=1,
    vaccination_interval_years=.5,
    vaccine_efficacy=.70,
    vaccination_initial_campaign=TRUE,
    seed=12345L,
    initial_infected_age=NULL,
    initial_infected_state=NULL
) {d<-default_initial_composition(herd_size); 
if(is.null(init_calves))
  init_calves<-d$calves; 
if(is.null(init_heifers))
  init_heifers<-d$heifers; 
if(is.null(init_cows))
  init_cows<-d$cows; 
if(is.null(target_cows))
  target_cows<-init_cows;
as.list(environment())
}

#3 parameter validation
validate_params <- function(p) {
  if(
    any(
      c(
        p$horizon_years,p$init_calves,p$init_heifers,p$init_cows
      )<0
    )
  )
    stop("Invalid negative size/horizon.")

  # A single introduced infection is an alternative to prevalence-based seeding.
  if (xor(is.null(p$initial_infected_age), is.null(p$initial_infected_state)))
    stop("Specify both initial_infected_age and initial_infected_state.")
  if (!is.null(p$initial_infected_age)) {
    if (length(p$initial_infected_age)!=1L ||
        !(p$initial_infected_age %in% AGE_CLASSES))
      stop("initial_infected_age must be calf, heifer, or cow.")
    if (length(p$initial_infected_state)!=1L ||
        !(p$initial_infected_state %in% c("I_L", "I_H")))
      stop("initial_infected_state must be I_L or I_H.")
    if (p$init_prevalence != 0)
      stop("Set init_prevalence=0 when introducing one infected animal.")
  }

  if (!(p$initial_prevalence_scope %in% c("cows_only", "all_age_groups")))
    stop("initial_prevalence_scope must be 'cows_only' or 'all_age_groups'.")

  if (!is.null(p$corrective_management) &&
      !(p$corrective_management %in% names(p$corrective_management_efficacy)))
    stop("Unknown corrective_management level.")

  if (!is.numeric(p$vaccination_coverage) || length(p$vaccination_coverage) != 1L ||
      is.na(p$vaccination_coverage) || p$vaccination_coverage < 0 || p$vaccination_coverage > 1)
    stop("vaccination_coverage must be a single value from 0 to 1.")

  if (length(p$vaccine_efficacy)!=1L || is.na(p$vaccine_efficacy) ||
      p$vaccine_efficacy<0 || p$vaccine_efficacy>1)
    stop("vaccine_efficacy must be between 0 and 1.")

  if (any(!(p$vaccination_groups %in% AGE_CLASSES)))
    stop("vaccination_groups must contain only calf, heifer, and/or cow.")

  if (!is.numeric(p$vaccination_interval_years) ||
      length(p$vaccination_interval_years) != 1L ||
      is.na(p$vaccination_interval_years) || p$vaccination_interval_years <= 0)
    stop("vaccination_interval_years must be a positive number.")

  if (length(p$female_calf_entry_rate)!=1L ||
      is.na(p$female_calf_entry_rate) || p$female_calf_entry_rate<0)
    stop("female_calf_entry_rate must be nonnegative.")

  if (length(p$target_cows)!=1L || is.na(p$target_cows) ||
      p$target_cows < 0 || p$target_cows != as.integer(p$target_cows))
    stop("target_cows must be one nonnegative integer.")

  if (any(!is.finite(c(p$replacement_heifer_min_age,
                        p$replacement_heifer_max_age))) ||
      p$replacement_heifer_min_age < 0 ||
      p$replacement_heifer_max_age < p$replacement_heifer_min_age ||
      p$replacement_heifer_max_age > p$heifer_to_cow_age)
    stop("Replacement-heifer ages must be ordered, nonnegative, and end no later than heifer_to_cow_age.")

  if (!is.numeric(p$testing_interval_years) || length(p$testing_interval_years) != 1L ||
      p$testing_interval_years <= 0)
    stop("testing_interval_years must be positive.")

  if (!(p$testing_target_group %in% c("all", "heifer_cow")))
    stop("testing_target_group must be 'all' or 'heifer_cow'.")

  if (!(p$testing_remove_policy %in% c("all_positive", "high_only")))
    stop("testing_remove_policy must be 'all_positive' or 'high_only'.")

  for (nm in c("testing_sensitivity_older", "testing_sensitivity_calf",
               "surveillance_sensitivity_older", "surveillance_sensitivity_calf"))
    if (length(p[[nm]]) != 1L || is.na(p[[nm]]) || p[[nm]] < 0 || p[[nm]] > 1)
      stop(nm, " must be between 0 and 1.")
}

# Backwards-compatible name used by older baseline scripts.
validate_baseline_params <- validate_params

#4 animal class
Animal<-R6::R6Class(
  "Animal",
  public=list(
    id=NULL,
    birth_time=NULL,
    age_class=NULL,
    state=NULL,
    r_source=NULL,
    vaccinated=FALSE,
    vaccination_offer_decided=FALSE,
    alive=TRUE,
    initialize=function(
    id,
    birth_time,
    age_class,
    state,
    r_source=NULL
    )
    {
      self$id<-id;
      self$birth_time<-birth_time;
      self$age_class<-age_class;
      self$state<-state;self$r_source<-r_source
      }
    )
  )

#5 index function
IndexedSet<-R6::R6Class(
  "IndexedSet",
  public=list(
    ids=NULL,
    initialize=function()
      self$ids<-integer(),
    add=function(id){
      if(!(id%in%self$ids))
        self$ids<-c(self$ids,id)
      },
    discard=function(id)
      self$ids<-self$ids[self$ids!=id],
    size=function()length(self$ids),
    as_vector=function()
      self$ids,
    random_one=function(){
      if(!length(self$ids))
        stop("empty set");
      self$ids[sample.int(length(self$ids),1L)]
      }
    )
  )

#6 herd class
Herd <- R6::R6Class(
  "Herd",
  public=list(
    
    animals=NULL,
    members=NULL,
    by_age=NULL,
    id_counter=0L,
    
    initialize=function() {
      self$animals <- new.env(hash=TRUE, parent=emptyenv())
      
      self$members <- setNames(
        lapply(
          AGE_CLASSES,
          function(a)
            setNames(
              lapply(STATES, function(s) IndexedSet$new()),
              STATES
            )
        ),
        AGE_CLASSES
      )
      
      self$by_age <- setNames(
        lapply(AGE_CLASSES, function(a) IndexedSet$new()),
        AGE_CLASSES
      )
    },
    
    add_animal=function(a) {
      assign(
        as.character(a$id),
        a,
        self$animals
      )
      
      self$members[[a$age_class]][[a$state]]$add(a$id)
      self$by_age[[a$age_class]]$add(a$id)
    },
    
    new_animal=function(
    birth_time,
    age_class,
    state,
    r_source=NULL
    ) {
      self$id_counter <- self$id_counter + 1L
      
      a <- Animal$new(
        self$id_counter,
        birth_time,
        age_class,
        state,
        r_source
      )
      
      self$add_animal(a)
      a
    },
    
    get_animal=function(id) {
      k <- as.character(id)
      
      if (!exists(
        k,
        self$animals,
        inherits=FALSE
      ))
        return(NULL)
      
      get(
        k,
        self$animals,
        inherits=FALSE
      )
    },
    
    remove_animal=function(a) {
      if (a$alive) {
        self$members[[a$age_class]][[a$state]]$discard(a$id)
        self$by_age[[a$age_class]]$discard(a$id)
        a$alive <- FALSE
      }
    },
    
    set_state=function(
    a,
    state,
    r_source=NULL
    ) {
      self$members[[a$age_class]][[a$state]]$discard(a$id)
      a$state <- state
      a$r_source <- r_source
      self$members[[a$age_class]][[state]]$add(a$id)
    },
    
    set_age_class=function(a, age_class) {
      self$members[[a$age_class]][[a$state]]$discard(a$id)
      self$by_age[[a$age_class]]$discard(a$id)
      
      a$age_class <- age_class
      
      self$members[[age_class]][[a$state]]$add(a$id)
      self$by_age[[age_class]]$add(a$id)
    },
    
    n_age=function(ac)
      self$by_age[[ac]]$size(),
    
    n_state=function(ac, s)
      self$members[[ac]][[s]]$size()
  )
)

#7 eventheap
EventHeap <- R6::R6Class(
  "EventHeap",
  public=list(
    events=NULL,
    sequence=0L,
    
    initialize=function()
      self$events <- list(),
    
    size=function()
      length(self$events),
    
    peek_time=function()
      if (length(self$events))
        self$events[[1]]$time
    else
      Inf,
    
    push=function(time, kind, meta=list()) {
      self$sequence <- self$sequence + 1L
      
      self$events[[length(self$events)+1L]] <- list(
        time=time,
        kind=kind,
        meta=meta,
        sequence=self$sequence
      )
      
      self$events <- self$events[
        order(
          vapply(
            self$events,
            function(x) x$time,
            numeric(1)
          ),
          vapply(
            self$events,
            function(x) x$sequence,
            integer(1)
          )
        )
      ]
    },
    
    pop=function() {
      if (!length(self$events))
        return(NULL)
      
      x <- self$events[[1]]
      self$events <- self$events[-1]
      x
    }
  )
)

#8 event accumulators
blank_acc <- function() {
  list(
    births_female = 0L,
    births_male = 0L,
    
    deaths_natural = setNames(
      as.list(rep(0L, 3)),
      AGE_CLASSES
    ),
    
    dead_blv = setNames(
      as.list(rep(0L, 3)),
      AGE_CLASSES
    ),
    
    new_infected = setNames(
      as.list(rep(0L, 3)),
      AGE_CLASSES
    ),
    
    external_purchases = 0L,
    external_purchases_for_test_positive = 0L,
    culled_cow = 0L,
    heifers_sold_surplus = 0L,

    # Demographic flows are recorded separately so that yearly changes in
    # calf/heifer/cow population can be explained with a balance equation.
    calves_aged_to_heifer = 0L,
    heifers_aged_to_cow = 0L,
    heifers_promoted_for_replacement = 0L,
    
    tested_by_age = setNames(
      as.list(rep(0L, 3)),
      AGE_CLASSES
    ),

    test_positive_removed_by_age = setNames(
      as.list(rep(0L, 3)),
      AGE_CLASSES
    ),
    
    vaccinated_total = 0L,
    
    vaccinated_by_age = setNames(
      as.list(rep(0L, 3)),
      AGE_CLASSES
    )
  )
}

#9 simulation class
Simulation <- R6::R6Class(
  "Simulation",
  public = list(
    
    p = NULL,
    seed = NULL,
    herd = NULL,
    t = 0,
    heap = NULL,
    acc = NULL,
    year_records = NULL,
    processed_events = NULL,
    ever_infected = FALSE,
    consecutive_clean_samples = 0L,
    eradicated = FALSE,
    eradication_time = NULL,
    
    initialize = function(params, seed = NULL) {
      validate_params(params)
      
      self$p <- params
      self$seed <- as.integer(
        if (is.null(seed)) params$seed else seed
      )
      
      set.seed(self$seed)
      
      self$herd <- Herd$new()
      self$heap <- EventHeap$new()
      self$acc <- blank_acc()
      self$year_records <- list()
      self$processed_events <- list()
      
      init_population(self)
      schedule_recurring_events(self)
    },
    
    run = function() {
      run_ssa(self)
    }
  )
)

#10 aging
schedule_age_up <- function(sim, a) {
  if (a$age_class == "calf")
    sim$heap$push(
      a$birth_time + sim$p$calf_to_heifer_age,
      "age_to_heifer",
      list(id = a$id)
    )
  
  if (a$age_class == "heifer")
    sim$heap$push(
      a$birth_time + sim$p$heifer_to_cow_age,
      "age_to_cow",
      list(id = a$id)
    )
}

#11 initial population
init_population <- function(sim) {
  p <- sim$p
  h <- sim$herd

  initial_states <- function(n, prevalence) {
    ni <- round(n * prevalence)
    nl <- round(ni * p$init_LH_ratio)
    z <- c(rep("S", n - ni), rep("I_L", nl), rep("I_H", ni - nl))
    if (length(z) > 1L)
      z <- z[sample.int(length(z))]
    z
  }

  prevalence_for_age <- function(age_class) {
    if (p$initial_prevalence_scope == "all_age_groups" || age_class == "cow")
      p$init_prevalence
    else
      0
  }
  
  for (s in initial_states(p$init_calves, prevalence_for_age("calf"))) {
    a <- h$new_animal(
      -runif(1, 0, p$calf_to_heifer_age),
      "calf",
      s
    )
    
    schedule_age_up(sim, a)
    if (s %in% c("I_L", "I_H"))
      sim$ever_infected <- TRUE
  }
  
  for (s in initial_states(p$init_heifers, prevalence_for_age("heifer"))) {
    a <- h$new_animal(
      -runif(
        1,
        p$calf_to_heifer_age,
        p$heifer_to_cow_age
      ),
      "heifer",
      s
    )
    
    schedule_age_up(sim, a)
    if (s %in% c("I_L", "I_H"))
      sim$ever_infected <- TRUE
  }
  
  for (s in initial_states(p$init_cows, prevalence_for_age("cow"))) {
    h$new_animal(
      -runif(
        1,
        p$heifer_to_cow_age,
        p$heifer_to_cow_age + 6
      ),
      "cow",
      s
    )
    
    if (s %in% c("I_L", "I_H"))
      sim$ever_infected <- TRUE
  }

  if (!is.null(p$initial_infected_age)) {
    ids <- h$members[[p$initial_infected_age]]$S$as_vector()
    if (!length(ids))
      stop("No susceptible animal in the requested initial age class.")
    index_animal <- h$get_animal(ids[sample.int(length(ids), 1L)])
    h$set_state(index_animal, p$initial_infected_state)
    sim$ever_infected <- TRUE
  }
}

#12 recur a scheduled event
schedule_recurring_events <- function(sim) {
  # At programme start, offer vaccine to the initially eligible cohort.
  # Later campaigns only consider animals that entered an eligible group
  # since the preceding campaign.
  if (isTRUE(sim$p$vaccination_enabled)) {
    first_campaign <- if (isTRUE(sim$p$vaccination_initial_campaign)) {
      0
    } else {
      sim$p$vaccination_interval_years
    }
    sim$heap$push(first_campaign, "vaccination_campaign")
  }

  sim$heap$push(
    0,
    "snapshot"
  )
  
  if (
    !is.null(sim$p$surveillance_interval_years) &&
    sim$p$surveillance_interval_years > 0
  )
    sim$heap$push(
      sim$p$surveillance_interval_years,
      "surveillance"
    )

  if (isTRUE(sim$p$testing_enabled))
    sim$heap$push(
      sim$p$testing_interval_years,
      "control_test"
    )
  
  sim$heap$push(
    sim$p$horizon_years,
    "end"
  )
}

#13 force of infection
corrective_factor <- function(sim) {
  if (is.null(sim$p$corrective_management))
    return(1)

  efficacy <- sim$p$corrective_management_efficacy[[sim$p$corrective_management]]
  max(0, 1 - efficacy)
}

infectious_counts <- function(sim) {
  h <- sim$herd
  counts <- c(LInv=0L,HInv=0L,LIv=0L)
  for (ac in AGE_CLASSES) {
    counts[["LInv"]] <- counts[["LInv"]] + h$n_state(ac, "I_L")
    counts[["HInv"]] <- counts[["HInv"]] + h$n_state(ac, "I_H")
  }
  counts
}

foi <- function(sim, i=infectious_counts(sim)) {
  h <- sim$herd
  n <- sum(vapply(AGE_CLASSES, h$n_age, integer(1)))
  if (n == 0L) return(0)
  p <- sim$p
  x <- p$beta_Snv_LInv*i[["LInv"]] + p$beta_Snv_HInv*i[["HInv"]]
  corrective_factor(sim) * x / n
}

susceptible_ids <- function(sim, ac) {
  sim$herd$members[[ac]]$S$as_vector()
}

maternal_protected_ids <- function(sim) {
  ids <- sim$herd$members$calf$R$as_vector()
  ids[vapply(ids, function(id)
    identical(sim$herd$get_animal(id)$r_source, "maternal"), logical(1))]
}

#14 stochastic event rates
stochastic_rates <- function(sim) {
  p <- sim$p
  h <- sim$herd
  r <- list()
  
  add <- function(x, k, a) {
    if (x > 0) {
      list(
        rate = x,
        kind = k,
        ac = a
      )
    } else {
      NULL
    }
  }
  
  r <- c(r, list(add(
    h$n_age("calf") * p$calf_mortality_rate,
    "death_natural",
    "calf"
  )))
  
  r <- c(r, list(add(
    h$n_age("heifer") * p$heifer_mortality_rate,
    "death_natural",
    "heifer"
  )))
  
  r <- c(r, list(add(
    h$n_age("cow") * p$cow_culling_rate,
    "cull_background",
    "cow"
  )))
  
  for (ac in AGE_CLASSES) {
    r <- c(r, list(add(
      (
        h$n_state(ac, "I_L") +
          h$n_state(ac, "I_H")
      ) * p$blv_mortality_rate[[ac]],
      "death_blv",
      ac
    )))
  }
  
  r <- c(r, list(add(
    h$n_age("cow") * p$female_calf_entry_rate,
    "birth",
    "cow"
  )))
  
  if (!is.null(p$maternal_waning_rate)) {
    r <- c(r, list(add(
      length(maternal_protected_ids(sim)) * p$maternal_waning_rate,
      "wane",
      "calf"
    )))
  }
  
  i <- infectious_counts(sim)
  force <- foi(sim, i)
  for (ac in AGE_CLASSES)
    r <- c(r, list(add(h$n_state(ac,"S") * force, "infect", ac)))
  
  # Remove NULL entries
  Filter(Negate(is.null), r)
}

#15 random animal selection
random_member <- function(sim, ac, state = NULL) {
  s <- if (is.null(state)) {
    sim$herd$by_age[[ac]]
  } else {
    sim$herd$members[[ac]][[state]]
  }
  
  sim$herd$get_animal(
    s$random_one()
  )
}


random_infected <- function(sim, ac) {
  h <- sim$herd
  
  ids <- c(
    h$members[[ac]]$I_L$as_vector(),
    h$members[[ac]]$I_H$as_vector()
  )
  
  h$get_animal(
    ids[sample.int(length(ids), 1L)]
  )
}

#16 birth and vertical transmission
do_birth_from_dam <- function(sim, dam) {
  # The event rate already represents live female calves entering the herd.
  sim$acc$births_female <-
    sim$acc$births_female + 1L
  
  if (dam$state %in% c("I_L", "I_H")) {
    
    if (runif(1) < sim$p$perinatal_transmission_rate) {
      s <- if (runif(1) < sim$p$init_LH_ratio) "I_L" else "I_H"
      src <- NULL
    } else {
      s <- "R"
      src <- "maternal"
    }
    
  } else {
    s <- "S"
    src <- NULL
  }
  
  calf <- sim$herd$new_animal(
    sim$t,
    "calf",
    s,
    src
  )
  
  schedule_age_up(sim, calf)
  
  if (s %in% c("I_L", "I_H")) {
    sim$acc$new_infected$calf <-
      sim$acc$new_infected$calf + 1L
    
    sim$ever_infected <- TRUE
  }
  
  invisible(NULL)
}

#17 horizontal infection
do_birth <- function(sim) {
  do_birth_from_dam(
    sim,
    random_member(sim, "cow")
  )
}


do_infection <- function(sim, ac) {
  h <- sim$herd
  ids <- susceptible_ids(sim, ac)
  a <- h$get_animal(ids[sample.int(length(ids), 1L)])
  h$set_state(
    a,
    if (runif(1) < sim$p$init_LH_ratio)
      "I_L"
    else
      "I_H"
  )
  
  sim$acc$new_infected[[ac]] <-
    sim$acc$new_infected[[ac]] + 1L
  
  sim$ever_infected <- TRUE
}

#18 preventive vaccination -------------------------------------------------
# A successful dose moves an eligible susceptible animal into permanently protected R.
# A failed dose leaves the animal susceptible with its full original infection risk.
# Previously infected animals are not vaccinated in this prevention model.
vaccinate_animal <- function(sim, a) {
  if (a$vaccinated || a$state != "S")
    return(invisible(FALSE))

  a$vaccinated <- TRUE
  sim$acc$vaccinated_total <- sim$acc$vaccinated_total + 1L
  sim$acc$vaccinated_by_age[[a$age_class]] <-
    sim$acc$vaccinated_by_age[[a$age_class]] + 1L

  if (runif(1) < sim$p$vaccine_efficacy)
    sim$herd$set_state(a, "R", r_source="vaccine")

  invisible(TRUE)
}

# Each animal is considered once: at the first scheduled campaign after it
# enters an eligible age group. Coverage is therefore cohort uptake, not
# repeated vaccination of all unvaccinated cows at every campaign.
run_vaccination_campaign <- function(sim) {
  p <- sim$p
  ids <- unlist(lapply(p$vaccination_groups, function(ac) {
    sim$herd$by_age[[ac]]$as_vector()
  }), use.names = FALSE)

  candidates <- ids[vapply(ids, function(id) {
    a <- sim$herd$get_animal(id)
    !is.null(a) && a$alive && !a$vaccination_offer_decided && a$state == "S"
  }, logical(1))]

  if (!length(candidates))
    return(invisible(NULL))

  # Choose exactly the requested fraction. For example, 34 candidates at
  # 50% coverage receive 17 offers; the others remain unvaccinated.
  n_offered <- round(p$vaccination_coverage * length(candidates))
  offered_ids <- if (n_offered > 0L) {
    sample(candidates, size = n_offered, replace = FALSE)
  } else {
    integer(0)
  }

  for (id in candidates) {
    a <- sim$herd$get_animal(id)
    a$vaccination_offer_decided <- TRUE
  }
  for (id in offered_ids)
    vaccinate_animal(sim, sim$herd$get_animal(id))

  invisible(NULL)
}

#19 replacement cow ----------------------------------------------------------
# A cow vacancy is filled from the heifer group only by an animal in the
# replacement window (22–24 months by default).  Younger heifers remain in the
# heifer group.  If no eligible heifer is available, an external cow is bought.
eligible_replacement_heifer_ids <- function(sim) {
  h <- sim$herd
  ids <- h$by_age$heifer$as_vector()
  if (!length(ids)) return(integer(0))
  ages <- vapply(ids, function(id) {
    a <- h$get_animal(id)
    sim$t - a$birth_time
  }, numeric(1))
  ids[
    ages >= sim$p$replacement_heifer_min_age &
      ages <= sim$p$replacement_heifer_max_age
  ]
}

replace_cow <- function(sim, reason) {
  h <- sim$herd
  ids <- eligible_replacement_heifer_ids(sim)
  
  if (length(ids)) {
    bt <- vapply(
      ids,
      function(id)
        h$get_animal(id)$birth_time,
      numeric(1)
    )
    
    a <- h$get_animal(ids[which.min(bt)])
    h$set_age_class(a, "cow")
    sim$acc$heifers_promoted_for_replacement <-
      sim$acc$heifers_promoted_for_replacement + 1L
    
    return()
  }
  
  if (
    isTRUE(sim$p$external_replacements_tested) ||
    runif(1) >= sim$p$external_prevalence
  )
    s <- "S"
  else
    s <- if (
      runif(1) < sim$p$external_LH_ratio
    ) "I_L" else "I_H"
  
  a <- h$new_animal(
    sim$t - sim$p$heifer_to_cow_age,
    "cow",
    s
  )

  sim$acc$external_purchases <-
    sim$acc$external_purchases + 1L
  
  if (s %in% c("I_L", "I_H"))
    sim$ever_infected <- TRUE
}

make_empty_sim <- function() {
  p <- make_params(
    herd_size=1L,
    init_calves=0L,
    init_heifers=0L,
    init_cows=0L,
    target_cows=1L,
    horizon_years=1,
    female_calf_entry_rate=0,
    cow_culling_rate=0,
    calf_mortality_rate=0,
    heifer_mortality_rate=0,
    blv_mortality_rate=c(calf=0, heifer=0, cow=0),
    surveillance_interval_years=NULL
  )
  Simulation$new(p, seed=1L)
}

# Optional self-check. It is not run automatically when workers source this
# file, because hundreds of parallel workers would otherwise repeat it.
run_replacement_window_checks <- function(verbose = TRUE) {
  # Only the 23-month heifer is eligible; the 21-month heifer remains a heifer.
  sim <- make_empty_sim()
  young <- sim$herd$new_animal(-21/12, "heifer", "S")
  eligible <- sim$herd$new_animal(-23/12, "heifer", "S")
  schedule_age_up(sim, young)
  schedule_age_up(sim, eligible)
  stopifnot(identical(eligible_replacement_heifer_ids(sim), eligible$id))
  invisible(replace_cow(sim, "test"))
  stopifnot(sim$herd$n_age("cow") == 1L,
            sim$herd$get_animal(young$id)$age_class == "heifer",
            sim$herd$get_animal(eligible$id)$age_class == "cow",
            sim$acc$external_purchases == 0L)

  # With no eligible heifer, the missing cow is bought externally.
  sim <- make_empty_sim()
  young <- sim$herd$new_animal(-21/12, "heifer", "S")
  schedule_age_up(sim, young)
  invisible(replace_cow(sim, "test"))
  stopifnot(sim$herd$n_age("cow") == 1L,
            sim$herd$n_age("heifer") == 1L,
            sim$acc$external_purchases == 1L)

  if (isTRUE(verbose)) message("Replacement-window checks passed.")
  invisible(TRUE)
}

#20 execute a stochastic event
execute_stochastic <- function(sim, rates, total) {
  draw <- runif(1) * total
  cumulative <- 0
  event <- rates[[length(rates)]]
  
  for (x in rates) {
    cumulative <- cumulative + x$rate
    
    if (draw <= cumulative) {
      event <- x
      break
    }
  }
  
  h <- sim$herd
  
  if (event$kind == "death_natural") {
    
    h$remove_animal(
      random_member(sim, event$ac)
    )
    
    sim$acc$deaths_natural[[event$ac]] <-
      sim$acc$deaths_natural[[event$ac]] + 1L
  }
  
  else if (event$kind == "cull_background") {
    h$remove_animal(
      random_member(sim, "cow")
    )
    
    sim$acc$culled_cow <-
      sim$acc$culled_cow + 1L
    
    replace_cow(
      sim,
      "normal_cull"
    )
  }
  
  else if (event$kind == "death_blv") {
    h$remove_animal(
      random_infected(sim, event$ac)
    )
    
    sim$acc$dead_blv[[event$ac]] <-
      sim$acc$dead_blv[[event$ac]] + 1L
    
    if (event$ac == "cow")
      replace_cow(
        sim,
        "blv_death"
      )
  }
  
  else if (event$kind == "birth")
    do_birth(sim)
  
  else if (event$kind == "wane")
    {
      ids <- maternal_protected_ids(sim)
      h$set_state(h$get_animal(ids[sample.int(length(ids), 1L)]), "S")
    }
  
  else if (event$kind == "infect")
    do_infection(
      sim,
      event$ac
    )
}

#21 surveillance
surveillance <- function(sim) {
  if (!sim$ever_infected)
    return()
  
  h <- sim$herd
  
  ids <- unlist(
    lapply(
      AGE_CLASSES,
      function(ac)
        c(
          h$members[[ac]]$I_L$as_vector(),
          h$members[[ac]]$I_H$as_vector()
        )
    )
  )
  
  found <- any(vapply(ids, function(id) {
    a <- h$get_animal(id)
    sensitivity <- if (a$age_class == "calf")
      sim$p$surveillance_sensitivity_calf else sim$p$surveillance_sensitivity_older
    runif(1) < sensitivity
  }, logical(1)))
  
  if (found)
    sim$consecutive_clean_samples <- 0L
  else {
    sim$consecutive_clean_samples <-
      sim$consecutive_clean_samples + 1L
    
    if (
      !sim$eradicated &&
      sim$consecutive_clean_samples >=
      sim$p$n_clean_samples_required
    ) {
      sim$eradicated <- TRUE
      sim$eradication_time <- sim$t
    }
  }
}

#22 save one year's information
flush_year <- function(sim) {
  h <- sim$herd
  
  pa <- setNames(
    lapply(AGE_CLASSES, h$n_age),
    AGE_CLASSES
  )
  
  ps <- setNames(
    lapply(
      AGE_CLASSES,
      function(ac)
        setNames(
          lapply(
            STATES,
            function(s)
              h$n_state(ac, s)
          ),
          STATES
        )
    ),
    AGE_CLASSES
  )
  
  sim$year_records[[
    length(sim$year_records) + 1L
  ]] <- c(
    list(
      time = sim$t,
      year = floor(sim$t),
      population_by_age = pa,
      population_by_age_state = ps
    ),
    sim$acc
  )
  
  sim$acc <- blank_acc()
}

#23 scheduled events
handle_scheduled <- function(sim, kind, meta) {
  sim$processed_events[[
    length(sim$processed_events) + 1L
  ]] <- list(
    time = sim$t,
    kind = kind
  )
  
  h <- sim$herd
  
  if (kind == "age_to_heifer") {
    a <- h$get_animal(meta$id)
    
    if (
      !is.null(a) &&
      a$alive &&
      a$age_class == "calf"
    ) {
      h$set_age_class(
        a,
        "heifer"
      )
      sim$acc$calves_aged_to_heifer <-
        sim$acc$calves_aged_to_heifer + 1L
      
      if (identical(a$r_source, "maternal"))
        h$set_state(
          a,
          "S"
        )
      
      schedule_age_up(
        sim,
        a
      )

    }
  }
  
  else if (kind == "age_to_cow") {
    a <- h$get_animal(meta$id)
    
    if (
      !is.null(a) &&
      a$alive &&
      a$age_class == "heifer"
    ) {
      # At 24 months, a heifer enters the cow group only if an adult-cow
      # place is vacant.  Otherwise she is recorded as surplus and leaves
      # the herd.  This prevents automatic promotion from inflating cow
      # numbers and makes target_cows the active adult-herd target.
      if (h$n_age("cow") < sim$p$target_cows) {
        h$set_age_class(
          a,
          "cow"
        )
        sim$acc$heifers_aged_to_cow <-
          sim$acc$heifers_aged_to_cow + 1L

      } else {
        h$remove_animal(a)
        sim$acc$heifers_sold_surplus <-
          sim$acc$heifers_sold_surplus + 1L
      }
    }
  }

  else if (kind == "vaccination_campaign") {
    run_vaccination_campaign(sim)
    sim$heap$push(
      sim$t + sim$p$vaccination_interval_years,
      "vaccination_campaign"
    )
  }

  else if (kind == "control_test") {
    do_control_test(sim)

    sim$heap$push(
      sim$t + sim$p$testing_interval_years,
      "control_test"
    )
  }
  
  else if (kind == "snapshot") {
    flush_year(sim)
    
    sim$heap$push(
      sim$t + 1,
      "snapshot"
    )
  }
  
  else if (kind == "surveillance") {
    surveillance(sim)
    
    sim$heap$push(
      sim$t + sim$p$surveillance_interval_years,
      "surveillance"
    )
  }
}

# Test-and-remove intervention.  Vaccine-protected R animals are not
# considered infected and cannot be test-positive in this simplified model.
target_ids <- function(sim, target_group) {
  if (identical(target_group, "all")) {
    return(unlist(lapply(AGE_CLASSES, function(ac) {
      sim$herd$by_age[[ac]]$as_vector()
    }), use.names = FALSE))
  }

  if (identical(target_group, "heifer_cow")) {
    return(unlist(lapply(c("heifer", "cow"), function(ac) {
      sim$herd$by_age[[ac]]$as_vector()
    }), use.names = FALSE))
  }

  stop("Unknown testing target group: ", target_group)
}

do_control_test <- function(sim) {
  p <- sim$p
  h <- sim$herd

  # Snapshot the IDs because removals mutate the herd indexes.
  for (id in target_ids(sim, p$testing_target_group)) {
    a <- h$get_animal(id)
    if (is.null(a) || !a$alive)
      next

    sim$acc$tested_by_age[[a$age_class]] <-
      sim$acc$tested_by_age[[a$age_class]] + 1L

    sensitivity <- if (a$age_class == "calf")
      p$testing_sensitivity_calf else p$testing_sensitivity_older
    if (!(a$state %in% c("I_L", "I_H")) || runif(1) >= sensitivity)
      next

    if (identical(p$testing_remove_policy, "high_only") && a$state != "I_H")
      next

    age_at_removal <- a$age_class
    h$remove_animal(a)
    sim$acc$test_positive_removed_by_age[[age_at_removal]] <-
      sim$acc$test_positive_removed_by_age[[age_at_removal]] + 1L

    if (identical(age_at_removal, "cow"))
      replace_cow(sim, "test_positive")
  }

  invisible(NULL)
}

#24 main SSA loop
run_ssa <- function(sim) {
  repeat {
    rates <- stochastic_rates(sim)
    
    total <- sum(
      vapply(
        rates,
        function(x) x$rate,
        numeric(1)
      )
    )
    
    ts <- if (total > 0)
      sim$t + rexp(1, total)
    else
      Inf
    
    if (sim$heap$peek_time() <= ts) {
      e <- sim$heap$pop()
      
      sim$t <- e$time
      
      handle_scheduled(
        sim,
        e$kind,
        e$meta
      )
      
      if (e$kind == "end")
        break
    } else {
      sim$t <- ts
      
      if (sim$t >= sim$p$horizon_years) {
        sim$t <- sim$p$horizon_years
        break
      }
      
      execute_stochastic(
        sim,
        rates,
        total
      )
    }
  }
  
  flush_year(sim)
  results(sim)
}

#25 return results
results <- function(sim) {
  list(
    seed = sim$seed,
    params_seed = sim$p$seed,
    year_records = sim$year_records,
    eradicated = sim$eradicated,
    eradication_time = sim$eradication_time,
    ever_infected = sim$ever_infected,
    final_population = setNames(
      lapply(
        AGE_CLASSES,
        sim$herd$n_age
      ),
      AGE_CLASSES
    )
  )
}

#26 run one replicate
run_one <- function(params, seed = NULL) {
  Simulation$new(
    params,
    seed
  )$run()
}

#27 seeds

run_strategy <- function(params, n_runs, master_seed = 12345L) {
  set.seed(master_seed)
  replicate_seeds <- sample.int(.Machine$integer.max, n_runs)
  
  list(
    n_runs = n_runs,
    master_seed = master_seed,
    replicate_seeds = replicate_seeds,
    runs = lapply(replicate_seeds, function(seed) run_one(params, seed))
  )
}

#28 consistency check
herd_indexes_consistent <- function(h) {
  for (ac in AGE_CLASSES) {
    
    if (
      h$n_age(ac) !=
      sum(
        vapply(
          STATES,
          function(s)
            h$n_state(ac, s),
          integer(1)
        )
      )
    )
      return(FALSE)
    
    for (s in STATES)
      for (
        id in h$members[[ac]][[s]]$as_vector()
      ) {
        a <- h$get_animal(id)
        
        if (
          is.null(a) ||
          !a$alive ||
          a$age_class != ac ||
          a$state != s
        )
          return(FALSE)
      }
  }
  
  TRUE
}


parallel::detectCores()

