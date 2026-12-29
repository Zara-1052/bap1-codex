# 65_gst_scale/section_65gs11d_gene_relabeling.R
# Does the gene-body read-share decrease exceed variation under genotype relabeling?
# Unit    A whole set of adult library assignments balanced within sequencing date.
# Inputs  65gs11b read shares at both endpoints and 65ga01 library key.
# Outputs 65_gst_scale/tables/ gene_permutations.tsv, gene_assignments.tsv.gz,
#         gene_stratified.tsv, gene_permutation_summary.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs11d_gene_relabeling.R

source("65_gst_scale/signal_grid.R")
source("65_gst_scale/gene_ratios.R")
adult <- subset(gst_libraries(),stage=="adult")
input <- read_scale("gene_ratios.rds")
dates <- c("250917","250724","260404")

# 1. Move whole libraries, retaining observed group sizes. Preserve
# the observed assignment among all 252, six and two possibilities.
# The singleton date contributes to the stratified comparison only.
assignments <- function(x,date) {
  d <- adult[adult$batch==date,]
  k <- sum(d$genotype=="mut")
  pools <- combn(seq_len(nrow(d)),k,simplify=FALSE)
  stopifnot(nrow(d)==2*k)
  mut <- lapply(pools,function(i) d$track[i])
  ctrl <- lapply(pools,function(i) d$track[-i])
  observed <- vapply(pools,function(i) identical(i,which(d$genotype=="mut")),TRUE)
  estimates <- vapply(seq_along(pools),function(i) median_ratio(x,ctrl[[i]],mut[[i]])["median"],0)
  stopifnot(sum(observed)==1L)
  key <- data.frame(batch=date,index=seq_along(pools),observed,
      control=vapply(ctrl,paste,"",collapse=","),mutant=vapply(mut,paste,"",collapse=","),value=estimates)
  list(table=key,ctrl=ctrl,mut=mut)
}
single <- separate <- combined <- summaries <- list()
for (endpoint in c("original","restored")) {
  x <- input$read_share[[endpoint]]
  cases <- setNames(lapply(dates,function(date) assignments(x,date)),dates)
  single[[endpoint]] <- do.call(rbind,lapply(cases,"[[","table"))
  for (date in dates[1:2]) {
    d <- cases[[date]]$table
    v <- d$value
    actual <- v[d$observed]
    separate[[paste(endpoint,date)]] <- data.frame(endpoint,batch=date,n_assignments=nrow(d),
      observed=actual,n_le_observed=sum(v<=actual+1e-12),n_abs_ge_observed=sum(abs(v)>=abs(actual)-1e-12),
      perm_min=min(v),perm_q05=unname(quantile(v,.05)),perm_median=median(v),
      perm_q95=unname(quantile(v,.95)),perm_max=max(v))
  }

  # 2. Cross the within-date assignments. Equal date weights and
  # equal library weights address different summaries of the data.
  # For the pooled form, average the eight libraries before taking
  # a log ratio for each gene. The gene denominator can vary.
  grid <- expand.grid(april=1:2,july=1:6,september=1:252)
  by_date <- cases[[1]]$table$value[grid$september]+cases[[2]]$table$value[grid$july]+cases[[3]]$table$value[grid$april]
  grid$S_mean <- by_date/3
  grid$is_observed <- cases[[1]]$table$observed[grid$september] &
               cases[[2]]$table$observed[grid$july] & cases[[3]]$table$observed[grid$april]
  pooled <- t(vapply(seq_len(nrow(grid)),function(i) {
    key <- c(grid$september[i],grid$july[i],grid$april[i])
    controls <- unlist(lapply(1:3,function(j) cases[[j]]$ctrl[[key[j]]]),use.names=FALSE)
    mutants <- unlist(lapply(1:3,function(j) cases[[j]]$mut[[key[j]]]),use.names=FALSE)
    median_ratio(x,controls,mutants)[c("median","n")]
  },c(median=0,n=0)))
  grid$S_pool <- pooled[,"median"]
  grid$n_genes <- pooled[,"n"]
  grid$endpoint <- endpoint
  stopifnot(sum(grid$is_observed)==1L)
  print(grid[grid$is_observed,])
  combined[[endpoint]] <- grid

  # 3. For a negative shift, the one-sided tail points down. Both
  # tails include the observed assignment and numerical ties.
  for (statistic in c("S_mean","S_pool")) {
    v <- grid[[statistic]]
    obs <- v[grid$is_observed]
    summaries[[paste(endpoint,statistic)]] <- data.frame(endpoint,statistic,n_assignments=nrow(grid),
      observed=obs,p_one_sided=mean(v<=obs+1e-12),p_two_sided=mean(abs(v)>=abs(obs)-1e-12),
      perm_q025=unname(quantile(v,.025)),perm_q975=unname(quantile(v,.975)))
  }
}
print(do.call(rbind,separate))
print(do.call(rbind,summaries))
write_precise(dplyr::bind_rows(single,.id="endpoint"),file.path(scale_tables,"gene_permutations.tsv"))
write_precise(do.call(rbind,combined),file.path(scale_tables,"gene_assignments.tsv.gz"))
write_precise(do.call(rbind,summaries),file.path(scale_tables,"gene_stratified.tsv"))
write_precise(do.call(rbind,separate),file.path(scale_tables,"gene_permutation_summary.tsv"))
cat("Saved complete genotype assignments in",scale_tables,"\n")
