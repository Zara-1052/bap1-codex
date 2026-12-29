# 60_composition/section_60p2_level_constraints.R
# How much unmeasured DNA is needed if absolute laboratory levels must also agree?
# Unit    A pair of compositions and an unknown per-panel contribution within each genotype
# Inputs  60h,k2,l2 target and marker levels, intervals and reference profiles
# Outputs 60_composition/tables/unmeasured_{limits,profiles}_* for both DNA releases
# From research/R in mariner_env run   Rscript 60_composition/section_60p2_level_constraints.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/unmeasured_sources.R")
out <- "60_composition/tables"
platform_limit <- 5
genotype_limit <- 1

# 60p2.1  Keep the unknown contributions explicit
# First come the two sets of reference proportions. Then allow one unknown
# contribution for every panel in each group. A platform offset affects all
# measurements, a second offset affects mutants, and the final variable
# caps the unknown mass in both groups.
constrain_levels <- function(input,tolerance,floor) {
  a <- input$reference
  d <- input$observed
  n <- nrow(a)
  k <- ncol(a)
  variables <- 2*k+2*n+3L
  ctrl <- seq_len(k)
  mut <- ctrl+k
  hidden <- 2*k+seq_len(2*n)
  shift <- variables-1L
  base <- variables-2L
  bounds <- cbind(c(rep(0,2*k+2*n),-platform_limit,-genotype_limit,0),
                  c(rep(1,2*k),rep(100,2*n),platform_limit,genotype_limit,1))
  prediction <- matrix(0,2*n,variables)
  prediction[1:n,ctrl] <- a
  prediction[n+(1:n),mut] <- a
  prediction[,hidden] <- diag(2*n)
  prediction[,base] <- 1
  prediction[n+(1:n),shift] <- 1

  # In each group the represented mass cannot exceed one. Each unknown
  # contribution must fit within 100 times that group's omitted fraction.
  mass <- matrix(0,2L,variables)
  mass[1,ctrl] <- 1
  mass[2,mut] <- 1
  deficit <- -mass
  deficit[,variables] <- -1
  capacity <- 100*mass[rep(1:2,each = n), ]
  capacity[,hidden] <- diag(2*n)
  lhs <- rbind(mass,deficit,capacity)
  rhs <- c(1,1,-1,-1,rep(100,2*n))
  if (!is.na(floor)) {
    minimum <- matrix(0,2,variables)
    minimum[1,ctrl[1]] <- -1
    minimum[2,mut[1]] <- -1
    lhs <- rbind(lhs,minimum)
    rhs <- c(rhs,-floor,-floor)
  }
  if (!is.na(tolerance)) {
    observed <- c(d$control,d$mutant)
    lhs <- rbind(lhs,prediction,-prediction)
    rhs <- c(rhs,observed+tolerance,tolerance-observed)
  }
  difference <- prediction[n+(1:n), ,drop = FALSE]-prediction[1:n, ,drop = FALSE]
  lhs <- rbind(lhs,difference,-difference)
  rhs <- c(rhs,d$hi+input$slack,input$slack-d$lo)
  solution <- linear_minimum(c(rep(0,variables-1),1),lhs,rhs,bounds)
  if (is.null(solution)) return(NULL)
  z <- solution$x
  fraction <- 1-as.numeric(mass %*% z)
  stopifnot(abs(solution$minimum-max(fraction)) < 1e-7)
  fitted <- matrix(as.numeric(prediction %*% z),nrow = n)
  unknown <- matrix(z[hidden],nrow = n)
  details <- data.frame(panel = d$panel,ctrl_fit = fitted[,1],mut_fit = fitted[,2],
        ctrl_present = drop(a %*% z[ctrl]),mut_present = drop(a %*% z[mut]),
        ctrl_hidden = unknown[,1],mut_hidden = unknown[,2],
        ctrl_unseen_percent = if (fraction[1] > 1e-7) unknown[,1]/fraction[1] else NA_real_,
        mut_unseen_percent = if (fraction[2] > 1e-7) unknown[,2]/fraction[2] else NA_real_,row.names = NULL)
  summary <- data.frame(least_missing = solution$minimum,offset = z[base],delta_offset = z[shift],
         granule_ctrl = z[ctrl[1]],granule_mut = z[mut[1]],frac_ctrl = fraction[1],frac_mut = fraction[2])
  list(summary = summary,details = details)
}

# 60p2.2  Vary marker tolerance, level tolerance and the granule floor
# Without a floor or level requirement this must recover the simpler 60p
# bound. An infeasible combination is an outcome and remains in the table.
sets <- list(four = atac_targets,all = all_targets)
for (kind in c("sum","mod")) {
  s <- mixture_data(mixture_tables(kind))
  records <- details <- list()
  for (name in names(sets)) {
    for (extra in c(NA,0,1,3)) {
      target <- constraints_for(s,sets[[name]],extra)
      simple <- least_missing(target$reference,target$observed$lo-target$slack,target$observed$hi+target$slack,1)
      for (tolerance in c(NA,10,5,3,1)) {
        for (minimum in c(NA,.70,.85)) {
          fit <- constrain_levels(target,tolerance,minimum)
          settings <- data.frame(sites = name,marker_extra = extra,level_tolerance = tolerance,granule_floor = minimum)
          row <- data.frame(settings,feasible = !is.null(fit))
          if (!is.null(fit)) {
            if (is.na(minimum) && is.na(tolerance)) stopifnot(abs(fit$summary$least_missing-simple$required) < 1e-7)
            row <- data.frame(row,fit$summary)
            details[[length(details)+1L]] <- data.frame(fit$details,settings)
          }
          records[[length(records)+1L]] <- row
        }
      }
    }
  }
  bounds <- bind_rows(records)
  print(filter(bounds,sites == "four",marker_extra == 1,granule_floor == .7))
  readr::write_tsv(bounds,file.path(out,paste0("unmeasured_limits_",kind,".tsv")),num_threads = 1)
  readr::write_tsv(bind_rows(details),file.path(out,paste0("unmeasured_profiles_",kind,".tsv.gz")),num_threads = 1)
  cat(kind,sum(bounds$feasible),"of",nrow(bounds),"scenarios feasible. Saved to",out,"\n")
}
