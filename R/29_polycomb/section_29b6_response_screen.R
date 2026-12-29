# 29_polycomb/section_29b6_response_screen.R
# How often does H3K27me3 rise at active sites that gained H2AK119ub?
# Unit    a training-chromosome summit with a native-width or centered H3K27me3 response
# Inputs  29b1 annotations and 29b2 H2AK119ub windows
# Outputs 29_polycomb/tables/screen/ group memberships and 52 descriptive responses
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b6_response_screen.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/landmark_tables.R")
out <- "29_polycomb/tables/screen"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
windows <- c("core","near","local","body")

# 29b6.1  Inspect the population before looking at the response ----
# A training gain overlaps a control H3K27ac peak at the summit base.
# Do not require either a control or mutant H3K27me3 call. Split
# agreement uses the two pairs of plotted tracks within each genotype.
local <- landmark_set()
stopifnot(!any(local$held))
membership <- screen_membership(local)
active <- local[membership$gain_ac]
print(active[,.(n=.N,positive=sum(me3_d>0),both_positive=sum(me3_a_d>0 & me3_b_d>0)),
             by=.(epi_me3,epi_me3_mut)])
print(head(active[,.(landmark,me3_c,me3_m,me3_d,me3_a_d,me3_b_d)]))
fwrite(cbind(local[,.(landmark,chrom,center)],membership),file.path(out,"screen_labels.tsv.gz"),sep="\t")

# 29b6.2  Count overlapping classes using the same membership across widths ----
# The original quantities were stored in single precision. Compute
# all summaries in double precision here, with exact comparisons to
# zero and one on the individual stored measurements.
summarize_group <- function(d) {
  data.table(n=nrow(d),pos=sum(d$me3_d>0),bothpos=sum(d$me3_a_d>0 & d$me3_b_d>0),
     above1=sum(d$me3_d>1),below_n1=sum(d$me3_d< -1),me3call=sum(d$me3_gain),
     no_me3_hist=sum(!d$epi_me3),consensus_new=sum(!d$epi_me3 & d$epi_me3_mut),
     consensus_staylow=sum(!d$epi_me3 & !d$epi_me3_mut),
     control=mean(d$me3_c),mutant=mean(d$me3_m),mean=mean(d$me3_d),median=median(d$me3_d),
     p10=quantile(d$me3_d,.10),p90=quantile(d$me3_d,.90),
     split_r=cor(d$me3_a_d,d$me3_b_d),split_rho=cor(d$me3_a_d,d$me3_b_d,method="spearman"))
}
summaries <- list()
for (window in windows) {
  d <- landmark_set("ub",window)
  stopifnot(identical(d$landmark,local$landmark))
  values <- lapply(membership,function(use) summarize_group(d[use]))
  summaries[[window]] <- rbindlist(values,idcol="group")
}
results <- rbindlist(summaries,idcol="window")
print(results[window=="local",.(group,n,pos,bothpos,consensus_new,mean,split_rho)])
write_precise(results,file.path(out,"screen_members.tsv"))
cat("Saved training populations and their descriptive contrasts in",out,"\n")
