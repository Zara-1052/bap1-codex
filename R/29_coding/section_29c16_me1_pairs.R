# 29_coding/section_29c16_me1_pairs.R
# Do high and low H3K27me1 responses in one gene occur at comparable positions?
# Unit    One extreme pair per expressed gene, selected in one half of the me1 samples.
# Inputs  29c15 profiles, split design, sequence measurements and block eligibility.
# Outputs 29_coding/tables/ me1_within_initial pair weights, diagnostics, exclusions and pooled weights.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c16_me1_pairs.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_balance.R")
methods <- c("map30","unique")
basic <- c("midpoint","bp","GC","CG","hidden","unresolved","first","last")
activity <- c("ac_ctrl","ac_effect","k36_ctrl","k36_effect")

# 29c16.1  Trace an individual gene from candidate blocks to selected pair ----
# The high member has the larger log response among all available
# positions in an expressed gene. Use A to nominate, then B measures
# how much of that ordering recurs independently.
d <- load_blocks("map30")$blocks
example_pair <- block_pair(d,"internal",d$me1_effect_A)
print(d[id==d$id[example_pair$h[1L]],.(id,ordinal,internal,bp,me1_effect_A,me1_effect_B)])
print(d[c(example_pair$h[1L],example_pair$l[1L]),.(id,block,ordinal,me1_effect_A,me1_effect_B)])
trial <- orientation_fit(d,example_pair,features(d,basic))
cat("Position-adjusted effective size",trial$ess,"maximum residual",trial$maximum,"\n")

# 29c16.2  Which additional measurements could explain the ordering? ----
# An equally weighted comparison leaves the orientation imbalance
# intact. The next specifications adjust for orientation alone,
# position and sequence, starting me3, or the other measured marks.
matching_sets <- function(policy,area,choice) {
  base <- data.table(match=c("equal","oriented","position"),baseline="none")
  if (choice=="ends" || area=="whole") return(base[1L])
  if (policy=="unique") return(base)
  alternatives <- c("baseline","chromatin")
  if (study_stage %in% c("ub","all")) alternatives <- c(alternatives,"ubiquitin")
  if (study_stage %in% c("normal","all")) alternatives <- c(alternatives,"development")
  rbind(base,CJ(match=alternatives,baseline=names(halves),sorted=FALSE))
}
terms_for <- function(rule,baseline) {
  terms <- if (rule %in% c("equal","oriented")) character() else basic
  if (baseline!="none") terms <- c(terms,paste0(c("adult_ctrl_","early_ctrl_"),baseline))
  if (rule %in% c("chromatin","ubiquitin","development")) terms <- c(terms,activity)
  if (rule=="ubiquitin") terms <- c(terms,"ub_ctrl","ub_effect")
  if (rule=="development") terms <- c(terms,"normal_ctrl","normal_effect")
  terms
}

# 29c16.3  Keep unsupported choices and discrete directions ----
# Record all ties, assignments and checks for each measured covariate.
# Whole requires the complete 25 kb, internal excludes the first and
# last block, and ends compares positions by ordinal without selection.
diagnose <- function(d,pair,fit,choice) {
  h <- pair$h
  l <- pair$l
  w <- fit$weight
  row <- data.table(n=length(h),n5=sum(h<l),effective=fit$ess,max_weight=max(w),
        nearer_mass=sum(w[h<l]),median_distance=median(abs(d$ordinal[h]-d$ordinal[l]))*block_width,
        max_smd=fit$maximum,tie_high=pair$tie_high,tie_low=pair$tie_low)
  reported <- c("midpoint","GC","CG","hidden","first","last","k36_effect","adult_effect",
                "early_effect","me1_effect_A","me1_effect_B","ac_effect","ub_effect","normal_effect")
  for (field in intersect(reported,names(d))) {
    value <- as.numeric(d[[field]])
    diff <- value[h]-value[l]
    row[,(field):=sum(w*diff)]
    row[,(paste0(field,"_positive")):=sum(diff>0)]
    row[,(paste0(field,"_negative")):=sum(diff<0)]
    row[,(paste0(field,"_zero")):=sum(diff==0)]
  }
  if (choice!="ends") {
    row[,assignment:=row[[paste0("me1_effect_",choice)]]]
    row[,validation:=row[[paste0("me1_effect_",opposite[choice])]]]
  }
  row
}
support <- weights <- failed <- readouts <- list()
for (policy in methods) {
  d <- load_blocks(policy)$blocks
  areas <- if (policy=="map30") c("all","internal","whole") else c("all","internal")
  for (area in areas) {
    pool <- list()
    choices <- c("A","B",if (area=="all") "ends")
    for (choice in choices) {
      response <- if (choice=="ends") NULL else d[[paste0("me1_effect_",choice)]]
      pick <- block_pair(d,area,response)
      schemes <- matching_sets(policy,area,choice)
      for (i in seq_len(nrow(schemes))) {
        scheme <- schemes[i]
        tag <- data.table(mode=policy,area=area,nomination=choice,match=scheme$match,baseline=scheme$baseline)
        x <- features(d,terms_for(scheme$match,scheme$baseline))
        fit <- tryCatch(orientation_fit(d,pick,x,uniform=scheme$match=="equal",require40=TRUE),
                        BalanceFailure=function(e)e)
        if (inherits(fit,"BalanceFailure")) {
          failed[[length(failed)+1L]] <- cbind(tag,error=conditionMessage(fit))
          next
        }
        membership <- data.table(id=d$id[pick$h],high=d$block[pick$h],low=d$block[pick$l],weight=fit$weight)
        weights[[length(weights)+1L]] <- cbind(membership,tag)
        support[[length(support)+1L]] <- cbind(tag,diagnose(d,pick,fit,choice))
        w <- block_masses(d,pick,fit$weight)
        readouts[[length(readouts)+1L]] <- list(tag=tag,weights=arm_table(d,w))
        if (choice!="ends") {
          label <- paste(scheme$match,scheme$baseline)
          pool[[label]][[choice]] <- w
        }
      }
    }
    # Average mass on each position, not estimates from the two splits.
    for (label in names(pool)) if (length(pool[[label]])==2L) {
      fields <- strsplit(label," ",fixed=TRUE)[[1L]]
      tag <- data.table(mode=policy,area=area,nomination="mean",match=fields[1],baseline=fields[2])
      averaged <- (pool[[label]]$A+pool[[label]]$B)/2
      readouts[[length(readouts)+1L]] <- list(tag=tag,weights=arm_table(d,averaged))
    }
  }
}
details <- rbindlist(support,fill=TRUE)
print(details[mode=="map30" & area=="internal",.(nomination,match,baseline,n,effective,assignment,validation)])
rejected <- if (length(failed)) rbindlist(failed) else
  data.table(mode=character(),area=character(),nomination=character(),match=character(),baseline=character(),error=character())
write_precise(details,stage_name("me1_within","support"))
write_precise(rbindlist(weights),stage_name("me1_within","weights",TRUE))
write_precise(rejected,stage_name("me1_within","unsupported"))
saveRDS(readouts,file.path(within_out,paste0("me1_assignments_",study_stage,".rds")))
cat("Saved",nrow(details),"choices and",length(readouts),"weight sets in",within_out,"\n")
