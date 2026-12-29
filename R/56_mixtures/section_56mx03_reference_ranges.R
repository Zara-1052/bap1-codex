# 56_mixtures/section_56mx03_reference_ranges.R
# How far apart are the measured cell classes on the pilot scale?
# Unit: an adult reference class under one of five coverage assumptions.
# Inputs: 56mx01 class-specific and paired profiles, 56pi04 pilot effects.
# Outputs: 56_mixtures/tables/mixture_{profiles,limits,inputs}.tsv.gz,
# reference_sets.rds plus tables/full_precision versions and pilot_targets.tsv.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx03_reference_ranges.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/reference_profiles.R")
profiles <- profile_table()
pilot <- read.delim(file.path(pilot_folder,"pilot_effects.tsv.gz"))
target_modes <- c("paired_normal","both_strands","single_adjusted")
classes <- reference_twelve()
variants <- c("reported","full_precision")
dir.create(file.path(mixture_folder,"full_precision"),showWarnings=FALSE)

# 1. The age-matched pilot comparison used sites measured by the
# four He WGBS references. Also keep the broader two-strand and
# adjusted single-strand comparisons as sensitivity targets.
target <- pilot %>% filter(group=="gain",metric=="A",response=="pilot",comparison=="all",
          result=="mutant_minus_control",mode %in% target_modes) %>%
  arrange(match(mode,target_modes)) %>% transmute(pilot=mode,value)
stopifnot(identical(target$pilot,target_modes))
print(target)

# 2. The earlier optimizer read 10-significant-digit text exports.
# Apply that handoff to our own results once and keep a separate
# calculation using the unrounded inputs. A precision choice cannot
# silently change the sign of a constraint or switch its feasibility.
printed <- function(x) as.numeric(sprintf("%.10g",x))
prepare_data <- function(variant) {
  d <- profiles
  outcome <- target
  if (variant=="reported") {
    d$A <- printed(d$A)
    d$mean_T <- printed(d$mean_T)
    outcome$value <- printed(outcome$value)
  }
  list(input=screen_averages(d),target=outcome)
}
reported <- prepare_data("reported")
whole <- filter(reported$input,population=="both")
a <- profile_matrix(whole,"local","gain_A",classes)
print(class_range(a,"local")$profiles)
cat("The largest possible reduction from granule is",a["Granule",1]-min(a[,1]),"points per SD\n")

# 3. Repeat with age calibration, paired positions and seven-class
# shared coverage. Each half is a check on reference estimation.
# The seven-class requirement applies only to the full reference.
compile_classes <- function(analysis,folder) {
  matrices <- rows <- limits <- targets <- list()
  for (population in c("both","0","1")) {
    data <- analysis$input[analysis$input$population==population,]
    for (method in reference_methods) {
      if (method=="all7" && population!="both") next
      labels <- if (method=="all7") reference_seven else classes
      fields <- reference_targets
      if (method %in% c("all7","overlap") || population!="both") fields <- fields[1:3]
      for (feature in fields) {
        values <- profile_matrix(data,method,feature,labels)
        matrices[[population]][[method]][[feature]] <- values
        stats <- class_range(values,method)
        tags <- data.frame(population,method,feature)
        id <- length(rows)+1L
        rows[[id]] <- data.frame(tags[rep(1,nrow(values)),],stats$profiles,row.names=NULL)
        limits[[id]] <- data.frame(tags,stats$limits)
      }
      if (population=="both") targets[[method]] <- observed_targets(data,method,fields)
    }
  }
  effects <- bind_rows(targets)
  write_precise(bind_rows(rows),file.path(folder,"mixture_profiles.tsv.gz"))
  write_precise(bind_rows(limits),file.path(folder,"mixture_limits.tsv.gz"))
  write_precise(effects,file.path(folder,"mixture_inputs.tsv.gz"))
  write_precise(analysis$target,file.path(folder,"pilot_targets.tsv"))
  saveRDS(list(classes=matrices,targets=effects,pilot=analysis$target),file.path(folder,"reference_sets.rds"))
  print(filter(bind_rows(limits),population=="both",feature=="gain_A"))
  cat(nrow(effects),"adult targets saved in",folder,"\n")
}
compile_classes(reported,mixture_folder)
compile_classes(prepare_data("full_precision"),file.path(mixture_folder,"full_precision"))
