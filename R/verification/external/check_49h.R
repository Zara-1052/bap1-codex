# Rscript verification/external/check_49h.R
# Verify from the library roster independently. Compare each site-level
# mutant-minus-control value before weighting with 49d's per-pool result.
# Original bounds 1e-8 for library arithmetic and 1e-7 for 48d agreement.
source("verification/core/compare.R")
source("shared/precision.R")
source("49_four_dna/paired_profiles.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
ref <- "../investigations/four_dna/results"
replay <- "verification/dna/replay_49"
data.table::setDTthreads(1L)
hash <- function(path) digest::digest(file=path,algo="sha256")
for (name in c("inventory","full_inventory")) {
  index <- read_tsv(file.path(ref,paste0(name,".tsv")))
  p <- file.path(ref,index$file)
  stopifnot(all(file.size(p)==index$bytes),all(vapply(p,hash,"")==index$sha256))
}
old_hash <- hash(file.path(replay,"earlier/match.py"))
stopifnot(any(startsWith(readLines("../investigations/four_dna/logs/interim.log"),old_hash)))
print(c(before_subsets=old_hash,after=hash("../investigations/four_dna/match.py")))

# Check the original small display with the printed three decimals.
log <- readLines("../investigations/four_dna/logs/interim.log")
start <- grep("^analysis +band +contrast",log)
stopifnot(length(start)==1)
previous <- read.table(text=log[start:(length(log)-1L)],header=TRUE)
current <- read_tsv(file.path(tables,"interim.tsv"))
fields <- c("value","chr_lo","chr_hi","b1","b2")
current[fields] <- lapply(current[fields],round,digits=3)
ev <- list(interim=compare_tables(current,previous,"interim",c("analysis","band","contrast","form")))

# Compare like scopes before and after the new weight definition. Replay
# ten-digit text precision on the earlier estimates for the error summary.
effects <- read_tsv(file.path(tables,"effects.tsv.gz"))
subset_effects <- read_tsv(file.path(tables,"subset_effects.tsv"))
original <- read_tsv(file.path(Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables"),"four_effects.tsv.gz"))
old <- original[original$selection=="supported", ]
prior <- effects[effects$method=="published_weights", ]
prior$contrast <- old_names[prior$contrast]
match_set <- merge(prior,old,by.x=c("analysis","band","contrast","form","stage"),
         by.y=c("program","scope","contrast","form","stage"),suffixes=c("_new","_old"))
stopifnot(nrow(match_set)==nrow(prior),all(match_set$sites==match_set$landmarks),
          all(match_set$typed==match_set$n_with_share))
err <- data.frame(program=match_set$analysis,band=match_set$band)
for (field in c("value","chr_lo","chr_hi","pool_lo","pool_hi")) {
  earlier <- match_set[[paste0(field,"_old")]]
  newer <- match_set[[paste0(field,"_new")]]
  err[[field]] <- abs(newer-as.numeric(sprintf("%.10g",earlier)))
}
summary <- aggregate(.~program+band,err,max)
stopifnot(max(as.matrix(summary[-(1:2)]))<1e-7)
write_precise(summary,file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49_prior.tsv"))
ev$prior <- compare_tables(summary,file.path(ref,"prior_check.tsv"),"earlier",c("program","band"),
                            names(summary)[-(1:2)],atol=1e-7)

# Pair the pools from their sex and suffix or recorded batch.
library <- read_tsv("45_acquisition/tables/libraries.tsv")
library$test <- ifelse(library$stage=="P12",as.integer(sub(".*-","",library$sample_id[1:8]))[rep(1:8,2)],library$batch)
pairs <- merge(subset(library,condition=="control"),subset(library,condition=="mutant"),
               by=c("stage","sex","test"),suffixes=c("_c","_m"))
stopifnot(nrow(pairs)==8L,!anyDuplicated(pairs[c("stage","sex","test")]))
independent <- list()
metrics <- list()
arms <- list(concordant=c(4L,1L),discordant=c(2L,3L))
for (name in names(models_by_question)) for (model in models_by_question[[name]]) {
  cohort <- read_population(name)
  sites <- cohort$sites
  label <- if (model=="original") "frozen" else model
  w <- test_weights(name,label,sites)
  input <- if (name %in% c("solo","nearby")) subset_effects else effects
  reported <- input[input$analysis==name & input$method==label, ]
  observed <- list()
  for (band in names(cohort$dna)) for (contrast in names(arms)) {
    rows <- reported[reported$contrast==contrast & reported$band==band, ]
    selected <- arms[[contrast]]
    for (i in 1:8) {
      k <- pairs$test[i]
      sample <- paste0(substr(pairs$sex[i],1,1),k)
      train <- w[[3L-k]]
      diff <- train[,selected[1]]/sum(train[,selected[1]])-train[,selected[2]]/sum(train[,selected[2]])
      for (form in four_labels) {
        y <- cohort$dna[[band]][[form]]
        site <- y[,pairs$offset_m[i]+1L]-y[,pairs$offset_c[i]+1L]
        value <- sum(diff*site)
        estimate <- rows[[sample]][rows$stage==pairs$stage[i] & rows$form==form]
        stopifnot(length(estimate)==1L,abs(value-estimate)<1e-8)
        observed[[length(observed)+1L]] <- data.frame(analysis=name,method=label,band,contrast,form,
                    stage=pairs$stage[i],sample,value,estimate,error=abs(value-estimate))
      }
    }
  }
  checks <- do.call(rbind,observed)
  prefix <- paste(name,model,sep="_")
  independent[[prefix]] <- checks
  info <- read_tsv(file.path(replay,paste0(prefix,".tsv.gz")))
  r_fit <- read_tsv(file.path(tables,"fits",paste0(prefix,"_fits.tsv.gz")))
  stopifnot(all(info$converged),all(r_fit$converged),all(r_fit$max_smd<1e-6))
  metrics[[prefix]] <- data.frame(analysis=name,method=label,sites=nrow(sites),
     typed=sum(typed_support(cohort$dna)),fits=nrow(r_fit),minimum_ess=min(r_fit$minimum_ess),
     max_mass=max(r_fit$maximum_weight),stops=sum(!info$bfgs_success),
     max_correction=max(info$max_weight_change),max_smd=max(info$max_smd),
     n_checked=nrow(checks),max_error=max(checks$error))
}
checks <- do.call(rbind,independent)
summary <- do.call(rbind,metrics)
write_precise(checks,file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49_pool_reduction.tsv.gz"))
write_precise(summary,file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49_fit_audit.tsv"))
for (tag in c("verified","subset_verified")) {
  keep <- summary$analysis %in% c("solo","nearby")
  target <- read_tsv(file.path(ref,paste0(tag,".tsv")))
  part <- summary[keep==(tag=="subset_verified"),names(target)]
  ev[[tag]] <- compare_tables(part,target,tag,c("analysis","method"),
         c("minimum_ess","max_mass","max_error","max_correction","max_smd"),atol=1e-8)
}
cat(nrow(checks),"individual direction checks. Maximum error",max(checks$error),"\n")
save_comparison(do.call(rbind,ev),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49h.tsv"))
