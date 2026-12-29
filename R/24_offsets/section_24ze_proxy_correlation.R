# 24_offsets/section_24ze_proxy_correlation.R
# Was the reported upper bound on the adult H3K27me3 proxy correlation correct?
# Unit is a candidate plotted track compared to H3K27me3Ctrl.bw on chr19.
# Inputs are 24t correlations and 24w reported annotations.
# Outputs are tables/corrected/proxy_rankings.tsv, p99.tsv and summary_by_set.tsv.
# Working directory is research/R
# Rscript 24_offsets/section_24ze_proxy_correlation.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- "24_offsets/tables"
out <- file.path(root,"corrected")
dir.create(out,showWarnings=FALSE)
matches <- fread(file.path(root,"proxy_identity.tsv"))
p99 <- fread(file.path(root,"p99.tsv"),colClasses=list(character="batch"),na.strings="NA")
summary <- fread(file.path(root,"summary_by_set.tsv"),na.strings="NA")
control <- matches[basename(proxy)=="H3K27me3Ctrl.bw"]
stopifnot(nrow(control)==8L)

# 24ze.1  Separate the two rankings ----
# The earlier printout chose the two candidates with the highest
# fraction of ratios within 1% of their median. This does not rank
# candidates by the correlation of log-transformed heights.
control[,ratio_rank:=frank(-frac_within_1pct,ties.method="first")]
control[,correlation_rank:=frank(-r,ties.method="first")]
control[,above_stated_limit:=r>.82]
setorder(control,correlation_rank)
print(control[,.(candidate=basename(candidate),r,frac_within_1pct,correlation_rank,ratio_rank)])
write_precise(control,file.path(out,"proxy_rankings.tsv"))
cat("Printed pair maximum r",max(control[ratio_rank<=2L,r]),"all candidates",max(control$r),"\n")

# 24ze.2  Correct only the false bound and preserve the qualifier ----
# No candidate establishes a proportional control copy. Even the most
# consistent ratio covers under 9% of bins, and the source is unresolved.
note <- sprintf("Mutant matches plotting track 2 times 0.9832. Control identity unresolved. Maximum r %.6f at %s.",
                control$r[1L],basename(control$candidate[1L]))
p99[set_id=="proxy_me3",rule_status:=note]
summary[set_id=="proxy_me3",rule_status:=note]
write_precise(p99,file.path(out,"p99.tsv"))
write_precise(summary,file.path(out,"summary_by_set.tsv"))
cat("Saved revised proxy interpretation in",out,"\n")

