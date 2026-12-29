# 60_composition/section_60o_joint_bounds.R
# Can any pair of mature mixtures explain all four ATAC changes at once?
# Unit    A control and mutant composition held fixed across the specified genomic sets
# Inputs  60h,k2,l2 lab intervals and class profiles
# Outputs 60_composition/tables/mixture_{joint,solutions,extremes}_* and solver checks
# From research/R in mariner_env run   Rscript 60_composition/section_60o_joint_bounds.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/mixture_bounds.R")
out <- "60_composition/tables"
groups <- list(closed_center = atac_targets[1],closed = atac_targets[1:2],atac = atac_targets,
               frank = frank_targets,regional = regional_targets,
               atac_frank = c(atac_targets,frank_targets),all = all_targets)

# 60o.1  Begin with the absolute changes at four ATAC measurements
# The model can add a common 1 pp shift in either direction. A minimum
# extra margin of zero means at least one pair of class mixtures fits
# within all four laboratory intervals simultaneously.
example <- mixture_data(mixture_tables("sum"))
observed <- example$lab_target[1:4,c("panel","delta","lo","hi")]
strict <- mixture_limit(example,atac_targets)
closest <- mixture_limit(example,atac_targets,goal = "site_error")
print(data.frame(observed,closest = closest$predicted[atac_targets]))
cat("Feasible without widening",!is.null(strict),"minimum extra error",closest$residual_allowed,"pp\n")

# 60o.2  Compute three distinct optima for each collection of panels
# First minimize total variation. Then minimize the margin needed on the
# targets. Finally ask how much the marker intervals would have to expand
# if the specified target intervals were held fixed.
joint_limits <- function(s,spec,offset) {
  rows <- solutions <- checks <- list()
  for (name in names(groups)) {
    panels <- groups[[name]]
    fit <- mixture_limit(s,panels,offset)
    slack <- mixture_limit(s,panels,offset,goal = "site_error")
    marker <- mixture_limit(s,panels,offset,goal = "marker_error",marker_slack = 0)
    stopifnot(!is.null(slack),is.null(fit) == is.null(marker))
    header <- data.frame(spec,offset_limit = offset,panel_set = name)
    rows[[name]] <- data.frame(header,possible = !is.null(fit),
      least_tv = if (is.null(fit)) NA_real_ else fit$tv,
      min_marker_slack = if (is.null(marker)) NA_real_ else marker$residual_allowed,
      min_site_slack = slack$residual_allowed)
    estimates <- list(min_tv = fit,min_site_slack = slack,min_marker_slack = marker)
    for (goal in names(estimates)) {
      result <- estimates[[goal]]
      if (is.null(result)) next
      solutions[[length(solutions)+1L]] <- data.frame(header,objective_name = goal,solution_row(result))
      checks[[length(checks)+1L]] <- data.frame(header,objective_name = goal,max_error = result$max_error)
    }
  }
  list(limits = bind_rows(rows),solutions = bind_rows(solutions),checks = bind_rows(checks))
}

# 60o.3  Leave each target unconstrained and find its full feasible range
# Fit only marker contrasts, optionally requiring agreement with each
# genotype's absolute marker levels. Every feasible marker model must
# admit ordered minimum and maximum target predictions.
marker_limits <- function(s,spec,offset) {
  levels <- if (spec == "primary" && offset == 1) c(NA,10,5) else NA_real_
  targets <- if (spec == "primary") all_targets else c(atac_targets[c(1,3)],frank_targets[c(1,3)])
  extrema <- solutions <- checks <- list()
  for (level in levels) {
    absolute <- if (is.na(level)) NULL else level
    for (error in c(0,1,2,3,5)) {
      allowed <- mixture_limit(s,character(),offset,marker_slack = error,level_slack = absolute,constrain_sites = FALSE)
      header <- data.frame(spec,offset_limit = offset,level_slack = level,marker_slack = error)
      for (panel in targets) {
        z <- s$lab_target[s$lab_target$panel == panel, ]
        row <- data.frame(header,feasible = !is.null(allowed),panel,observed = z$delta,lo = z$lo,hi = z$hi,
                          min = NA_real_,max = NA_real_)
        if (!is.null(allowed)) {
          bound <- function(sign) mixture_limit(s,character(),offset,goal = "target",marker_slack = error,
                      level_slack = absolute,target = panel,sign = sign,constrain_sites = FALSE)
          low <- bound(1)
          high <- bound(-1)
          stopifnot(!is.null(low),!is.null(high))
          row$min <- low$predicted[[panel]]
          row$max <- high$predicted[[panel]]
          stopifnot(row$max+1e-7 >= row$min)
          checks[[length(checks)+1L]] <- data.frame(header,panel,
            max_error = max(allowed$max_error,low$max_error,high$max_error))
          if (panel == atac_targets[1]) {
            solutions[[length(solutions)+1L]] <- data.frame(header,panel_set = panel,
                      objective_name = "max_by_markers",solution_row(high))
          }
        }
        extrema[[length(extrema)+1L]] <- row
      }
    }
  }
  list(extremes = bind_rows(extrema),solutions = bind_rows(solutions),checks = bind_rows(checks))
}

# 60o.4  Change one marker or reference definition at a time
for (kind in c("sum","mod")) {
  tables <- mixture_tables(kind)
  limits <- solutions <- extremes <- residuals <- list()
  for (spec in versions) {
    s <- mixture_data(tables,spec)
    offsets <- if (spec == "primary") c(0,1,5) else 1
    for (offset in offsets) {
      a <- joint_limits(s,spec,offset)
      b <- marker_limits(s,spec,offset)
      key <- paste(spec,offset)
      limits[[key]] <- a$limits
      extremes[[key]] <- b$extremes
      solutions[[key]] <- bind_rows(a$solutions,b$solutions)
      residuals[[key]] <- bind_rows(a$checks,b$checks)
      cat(kind,spec,offset,sum(a$limits$possible),"feasible panel sets\n")
    }
  }
  files <- list(joint = bind_rows(limits),solutions = bind_rows(solutions),extremes = bind_rows(extremes),
                solver_checks = bind_rows(residuals))
  print(filter(files$joint,spec == "primary",offset_limit == 1))
  for (field in names(files)) {
    readr::write_tsv(files[[field]],file.path(out,paste0("mixture_",field,"_",kind,".tsv")),num_threads = 1)
  }
}
cat("Saved both release-specific comparisons and numerical checks to",out,"\n")
