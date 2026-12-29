# 61_state_mixture/historical/section_61ah2_sparse_summary.R
# Historical errors only. How did zero counts change an earlier-state tally?
# Unit    One ordered donor profile per sensitivity analysis.
# Inputs  61ah opposite_profiles.tsv.gz and the corrected reference summaries.
# Outputs Historical assertion failure, Boolean tallies and changed rows in 61_state_mixture/historical.
# From research/R run   Rscript 61_state_mixture/historical/section_61ah2_sparse_summary.R

source("shared/precision.R")
source("61_state_mixture/states.R")
inputs <- "61_state_mixture/tables"
out <- "61_state_mixture/historical"
profiles <- read.delim(file.path(inputs,"opposite_profiles.tsv.gz"))
corrected <- read.delim(file.path(inputs,"opposite_reference.tsv"))
classes <- c(state_names,paste0(rep(c("P63mat","P14diff","P14mat"),each=4L),"Q",1:4))
main <- subset(profiles,ref %in% c("F","M","both") & state %in% classes)

# 1. The first run asserted that every state had positive signal in
# both groups. Repeat that test in the original order. Only this failing
# operation is reconstructed from the first log.
first <- which(main$a_vs_adult<=0 | main$b_vs_adult<=0)[1]
failure <- main[first,]
message <- tryCatch({
  stopifnot(failure$a_vs_adult>0 && failure$b_vs_adult>0)
  "passed"
},error=function(e) conditionMessage(e))
stopifnot(message!="passed")
print(failure)
write_precise(data.frame(failure,message=message),file.path(out,"first_zero.tsv"))

# 2. Once undefined values were preserved, a mixed Boolean and missing
# column could use logical OR during object addition. Recreate that
# operation explicitly. The eight earlier-state measurements were complete.
historical <- corrected
for (i in seq_len(nrow(corrected))) {
  spec <- corrected[i,]
  d <- main[main$mode==spec$mode & main$split==spec$split & main$distal==spec$distal &
            main$disjoint==spec$disjoint & main$ref==spec$ref,]
  earlier <- d[d$state %in% early_states,]
  stopifnot(nrow(d)==length(classes),nrow(earlier)==8L,!anyNA(earlier$opposed))
  original_count <- if (anyNA(d$opposed)) as.integer(any(earlier$opposed)) else sum(earlier$opposed)
  historical$n_earlier_opposed[i] <- original_count
  stopifnot(sum(earlier$a_vs_adult<1 & earlier$b_vs_adult>1)==spec$n_earlier_opposed)
}
changed <- historical$n_earlier_opposed!=corrected$n_earlier_opposed
impact <- data.frame(historical[changed,c("mode","split","distal","disjoint","ref","n_earlier_opposed")],
                     corrected=corrected$n_earlier_opposed[changed])
print(impact)
write_precise(historical,file.path(out,"opposite_reference.tsv"))
write_precise(impact,file.path(out,"changed_opposition.tsv"))
cat(sum(changed),"historical tallies differ. No library or profile was altered.\n")
