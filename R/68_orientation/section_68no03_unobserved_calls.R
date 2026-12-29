# 68_orientation/section_68no03_unobserved_calls.R
# Can the unknown states of failed calls erase a gain-minus-loss separation?
# Unit: one arm or a paired gain-minus-loss contrast by panel, mouse and rule.
# Inputs: all 68no02 rematched panels, including every chromosome omission.
# Outputs: tables/orientation_balance.tsv.gz and historical/{orientation_balance.tsv.gz,bound_changes.tsv}.
# Working directory: research/R
# Rscript 68_orientation/section_68no03_unobserved_calls.R

suppressPackageStartupMessages(library(dplyr))
source("68_orientation/match_words.R")
hist <- "68_orientation/historical"
dir.create(hist,showWarnings=FALSE)
raw <- data.table::fread(file.path(orientation_tables,"balance_omissions.tsv.gz"),
             data.table=FALSE,colClasses=c(split="character"))
keys <- c("panel","method","sample","split","arm","omit")
metrics <- setdiff(names(raw),keys)
sizes <- c("base_n","overlap_n","matched","effective","strata","motifs")
counts <- metrics %in% sizes | grepl("(_n|_motifs)$",metrics)
lower <- paste0(orientation_sets,"_min_gap")
upper <- paste0(orientation_sets,"_max_gap")
stopifnot(!anyDuplicated(raw[keys]),!anyNA(raw),all(c(lower,upper) %in% metrics))

# 1. Keep screens paired across arms and across samples. Every
# column contains a different summary for the same observations.
read_panel <- function(d,arm,sample,omits) {
  part <- d[d$arm==arm & d$sample==sample,]
  lapply(age_screens,function(key) {
    frame <- part[part$split==key,]
    i <- match(c(0L,omits),frame$omit)
    stopifnot(length(i)==nrow(frame),!anyNA(i))
    as.matrix(frame[i,metrics])
  })
}
intervals <- function(by_screen) {
  average <- Reduce("+",by_screen)/length(by_screen)
  omitted <- average[-1,,drop=FALSE]
  n <- nrow(omitted)
  spread <- sqrt((n-1)/n*colSums(sweep(omitted,2,colMeans(omitted))^2))
  half <- qt(.975,n-1)*spread
  value <- average[1,]
  individual <- lapply(by_screen,function(x) x[1,])
  data.frame(metric=metrics,value,lo=value-half,hi=value+half,
       split_min=Reduce(pmin,individual),split_max=Reduce(pmax,individual),row.names=NULL)
}

# 2. If failures can carry arbitrary states in each arm, the smallest
# gain minus loss combines the smallest gain and *largest* loss.
# Reproduce the prior like-endpoint subtraction separately for comparison.
difference_bounds <- function(gain,loss) {
  difference <- gain-loss
  difference[,lower] <- gain[,lower]-loss[,upper]
  difference[,upper] <- gain[,upper]-loss[,lower]
  stopifnot(all(difference[,lower]<=difference[,upper]))
  difference
}
previous <- revised <- list()
for (panel in names(panel_chromosomes)) for (method in orientation_methods) {
  d <- raw[raw$panel==panel & raw$method==method,]
  mice <- lapply(orientation_arms,function(arm) {
    z <- setNames(lapply(mouse_ids,function(mouse)
       read_panel(d,arm,mouse,panel_chromosomes[[panel]])),mouse_ids)
    z$mice <- Map(function(x,y) (x+y)/2,z$CBM2,z$CBM3)
    z
  })
  names(mice) <- orientation_arms
  for (sample in c(mouse_ids,"mice")) {
    gain <- mice$gain[[sample]]
    loss <- mice$loss[[sample]]
    results <- list(gain=gain,loss=loss,gain_minus_loss=Map(difference_bounds,gain,loss))
    for (arm in names(results)) {
      fixed <- intervals(results[[arm]])
      early <- if (arm=="gain_minus_loss") intervals(Map("-",gain,loss)) else fixed
      previous[[length(previous)+1L]] <- data.frame(panel,method,sample,arm,early)
      fixed[counts,c("lo","hi")] <- NA_real_
      revised[[length(revised)+1L]] <- data.frame(panel,method,sample,arm,fixed)
    }
  }
}
original <- bind_rows(previous)
current <- bind_rows(revised)
write_precise(original,file.path(hist,"orientation_balance.tsv.gz"))
write_precise(current,file.path(orientation_tables,"orientation_balance.tsv.gz"))

# 3. Identify every changed endpoint and whether it changes the
# apparent sign. A numerical interval on an endpoint differs from
# the interval between the lower and upper possible effects.
id <- c("panel","method","sample","arm","metric")
changed <- inner_join(filter(original,arm=="gain_minus_loss",metric %in% c(lower,upper)),
               current,by=id,suffix=c("_early","_fixed"),relationship="one-to-one") %>%
  mutate(moved=value_fixed-value_early,sign_changed=sign(value_fixed)!=sign(value_early))
stopifnot(all((original$value!=current$value)==(current$arm=="gain_minus_loss" &
              current$metric %in% c(lower,upper))))
print(filter(current,panel=="reserved",method=="other10",sample=="mice",
             metric %in% c("both_T","both_M","both_H","opposed_T")))
print(filter(changed,panel=="reserved",method=="other10",sample=="mice",
             metric %in% c("both_min_gap","both_max_gap","Astrong_min_gap")) %>%
      select(metric,value_early,value_fixed,sign_changed))
write_precise(changed,file.path(hist,"bound_changes.tsv"))
cat(nrow(changed),"bounds changed sign in",sum(changed$sign_changed),"cases.",
    sum(is.na(current$hi)),"support intervals removed. Saved",nrow(current),"rows in",orientation_tables,"\n")
