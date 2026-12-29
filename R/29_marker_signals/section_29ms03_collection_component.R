# 29_marker_signals/section_29ms03_collection_component.R
# What does the cross-collection pair measure compared with the four actual genotype pairs?
# Unit    one H2AK119ub summit in the full, selected or held chromosome panel
# Inputs  29b1–2 H3K27me1 signal, 29c11–12 midpoint counts and 29ms01 nominations
# Outputs 29_marker_signals/tables/ me1_proxy_effects, full-precision sites and original single-precision handoff
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms03_collection_component.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/proxy_tracks.R")
out <- marker_root
d <- landmark_set("ub","local","all")
x <- fragment_panel("me1",d)
selected <- joint_sites()
meta <- x$key
stopifnot(meta$key[3L]==candidates[["ctrl"]],meta$key[5L]==candidates[["mut"]],
          all(selected$landmark %in% d$landmark))
primary <- d$landmark %in% selected$landmark
populations <- list(all=rep(TRUE,nrow(d)),active_gains=primary,held=primary & d$held)
np <- reticulate::import("numpy",convert=FALSE)

# 29ms03.1  Compare a difference across collections with pairwise differences ----
# Proxy control is control 3 (P78). Proxy mutant is mutant 1 (P63).
# Algebraically this comparison adds the collection component to
# the average of the two same-number genotype differences. Age,
# sex, preparation and individual variation can all contribute.
responses <- function(log_signal) {
  control <- log_signal[,1:4]
  mutant <- log_signal[,5:8]
  change <- mutant-control
  table <- data.table(candidate_pair=mutant[,1L]-control[,3L],
      opposite_pair=mutant[,3L]-control[,1L],
      same_pairs=.5*(mutant[,1L]-control[,1L]+mutant[,3L]-control[,3L]),
      date_component=.5*(control[,1L]-control[,3L]+mutant[,1L]-mutant[,3L]),
      other_pairs=.5*(mutant[,2L]-control[,2L]+mutant[,4L]-control[,4L]),
      other_date=.5*(control[,2L]-control[,4L]+mutant[,2L]-mutant[,4L]),
      each_P63=rowMeans(change[,1:2]),each_P78=rowMeans(change[,3:4]),full_panel=ordered_mean(change))
  stopifnot(max(abs(table$same_pairs+table$date_component-table$candidate_pair))<1e-8)
  table
}

# 29ms03.2  Exclude exact zeros from the sign comparison ----
# Use the original binary32 reduction for the plotted summary.
# The counts, directions and raw signal correlations use doubles.
results <- list()
for (mode in c("all","map30","unique")) {
  n <- x$counts[[paste0(mode,"_local")]]
  y <- historical_log(sweep(n*1e6,2L,x$depth[[mode]],"/")+.25)
  comparisons <- responses(y)
  for (population in names(populations)) {
    i <- populations[[population]]
    proxy <- d$k27me1_d[i]
    proxy_sum <- as.numeric(reticulate::py_to_r(np$sum(np$asarray(proxy,dtype="float32"))))
    for (term in names(comparisons)) {
      v <- comparisons[[term]][i]
      good <- proxy!=0 & v!=0
      same <- proxy[good]*v[good]>0
      results[[length(results)+1L]] <- data.table(mode=mode,population=population,measure=term,
          n=sum(i),sign_n=sum(good),agree=sum(same),n_opposite=sum(!same),fraction=mean(same),
          mean=mean(v),proxy_mean=float32(proxy_sum/length(proxy)),median=median(v),
          proxy_median=float32(median(proxy)),std=sqrt(mean((v-mean(v))^2)),
          rho=cor(v,proxy,method="spearman"),r=cor(v,proxy))
    }
  }
  if (mode=="map30") sites <- cbind(d[,.(landmark,chrom,center,k27me1_d,held)],primary=primary,comparisons)
}
summary <- rbindlist(results)
print(summary[mode=="map30" & population=="active_gains",.(measure,n,sign_n,agree,fraction,mean,rho)])
write_precise(summary,file.path(out,"me1_proxy_effects.tsv"))
write_precise(sites,file.path(out,"me1_proxy_sites.tsv.gz"))
# One later comparison read the shortest decimal representing the
# original single-precision plotted difference. Keep that file distinct.
historical <- copy(sites)
historical[,k27me1_d:=array_from_file(np$asarray(sites$k27me1_d,dtype="float32")$astype("str"))]
write_precise(historical,file.path(out,"me1_proxy_sites_decimal.tsv.gz"))
cat("Saved",nrow(sites),"summit differences and",nrow(summary),"comparisons in",out,"\n")
