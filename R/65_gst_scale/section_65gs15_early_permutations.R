# 65_gst_scale/section_65gs15_early_permutations.R
# Do the small held-out enrichment shifts exceed within-run variation?
# Unit    A whole-library assignment, balanced separately in each collection.
# Inputs  65gs14 per-library log2 read enrichment and matched controls.
# Outputs 65_gst_scale/tables/ young_perm.tsv, young_noise.tsv,
#         enrichment_assignments.tsv.gz, enrichment_combined.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs15_early_permutations.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
d <- read_scale("read_heldout_libraries.tsv")
groups <- c("P12_260404","P13_260226","adult_250724")
labels <- c("A","B","C","D")
metrics <- character()
noise <- list()
for (id in labels) {
  gain <- paste0("E_",id,"_up")
  reference <- paste0("E_",id,"_matchedNS")
  name <- paste0(id,"_up_minus_matched")
  d[[name]] <- d[[gain]]-d[[reference]]
  metrics <- c(metrics,gain,name)
  noise[[id]] <- d %>% group_by(grp,genotype) %>% summarise(set=id,n=n(),E_up_min=min(.data[[gain]]),
         E_up_max=max(.data[[gain]]),range=E_up_max-E_up_min,.groups="drop")
}
write_precise(bind_rows(noise),file.path(scale_tables,"young_noise.tsv"))

# 1. Each label travels with one library and its complete set
# of measurements. The observed pairing is among the assignments.
# July is held out for A, C and D only. It contributed to B.
single <- joint <- tests <- list()
test_tail <- function(name,stat,value,observed) {
  stopifnot(sum(observed)==1L)
  data.frame(test=name,statistic=stat,n_assignments=length(value),observed=value[observed],
      p_one_sided=mean(value>=value[observed]-1e-12),min_attainable_p=1/length(value))
}
for (group in groups) {
  x <- d[d$grp==group,]
  mutants <- which(x$genotype=="mut")
  options <- combn(seq_len(nrow(x)),length(mutants),simplify=FALSE)
  observed <- vapply(options,identical,TRUE,mutants)
  assignment <- vapply(options,function(i) paste(x$track[i],collapse=","),"")
  values <- as.matrix(x[metrics])
  differences <- t(vapply(options,function(i) {
    colMeans(values[i,,drop=FALSE])-colMeans(values[-i,,drop=FALSE])
  },numeric(length(metrics))))
  colnames(differences) <- metrics
  single[[group]] <- data.frame(group,assignment,observed,differences)
  for (field in metrics) {
    tests[[paste(group,field)]] <- test_tail(group,field,differences[,field],observed)
  }
}
print(head(single[[1]]))

# 2. The original twelve tests covered A and B separately. The
# extension includes C, D and all 6 × 252 joint early assignments,
# averaging the two within-date effects with equal weight.
p12 <- single[["P12_260404"]]
p13 <- single[["P13_260226"]]
joint <- expand.grid(P13=seq_len(nrow(p13)),P12=seq_len(nrow(p12)))
joint$observed <- p12$observed[joint$P12] & p13$observed[joint$P13]
for (field in metrics) {
  values <- (p12[[field]][joint$P12]+p13[[field]][joint$P13])/2
  joint[[field]] <- values
  tests[[paste("stratified",field)]] <- test_tail("young_P12xP13_stratified",field,values,joint$observed)
}
report <- bind_rows(tests)
print(report)
write_precise(report,file.path(scale_tables,"young_perm.tsv"))
write_precise(bind_rows(single),file.path(scale_tables,"enrichment_assignments.tsv.gz"))
write_precise(joint,file.path(scale_tables,"enrichment_combined.tsv.gz"))
cat("Saved all 1,512 joint assignments and eight directional tests per comparison in",scale_tables,"\n")
