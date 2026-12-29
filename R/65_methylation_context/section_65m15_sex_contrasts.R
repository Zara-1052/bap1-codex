# 65_methylation_context/section_65m15_sex_contrasts.R
# How large is the autosomal sex effect without borrowing information across intervals?
# Unit    A measured feature in eight DNA pools or a reported interval on chromosome Y.
# Inputs  65m02 counts and 65m01 sample order, chrY Tabix records.
# Outputs 65_methylation_context/tables/sex_autosomal_*, cgi_sex_limma_hits.tsv,
#         chrY_{rows,locations,depth}.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m15_sex_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_models.R")
source("65_methylation_context/context_counts.R")
meta <- read_meta()
ids <- meta$sample_id
terms <- pool_contrasts(meta)
x <- cbind(intercept=1,terms[,c("G","S","B")])
par_start <- 90745845L
np <- reticulate::import("numpy",convert=FALSE)
print(data.frame(meta,x))

# 1. With four model columns in eight pools, the four interaction
# contrasts estimate the residual variance. A ±1 coefficient is half
# the corresponding male-minus-female or mutant-minus-control contrast.
ols <- function(d,field) {
  y <- 100*pool_matrix(d,field,ids)/pool_matrix(d,"n",ids)
  stopifnot(all(is.finite(y)))
  fit <- lm.fit(x,t(y))
  beta <- fit$coefficients
  se <- sqrt(colSums(fit$residuals^2)/4/8)
  # Constant responses provide no residual information. A historical
  # SVD can leave a numerical residual. Keep its t-test separately.
  available <- apply(y,1,var)>0 & se>1e-12
  t <- beta["S",]/se
  t[!available] <- NA_real_
  p <- 2*pt(-abs(t),4)
  old <- np$linalg$lstsq(x,t(y),rcond=NULL)
  b <- reticulate::py_to_r(old[[0L]])
  residual <- t(y)-reticulate::py_to_r(np$matmul(x,b))
  original_t <- b[3,]/sqrt(colSums(residual^2)/32)
  prior <- 2*pt(-abs(original_t),4)
  data.frame(d[c(keys,"name","context","row")],mark=field,
    male_minus_female_pp=2*b[3,],genotype_pp=2*b[2,],t_sex_ols4=original_t,p_sex_ols4=prior,
    sex_qr=2*beta["S",],genotype_qr=2*beta["G",],t_qr=t,p_qr=p,available)
}
intervals <- bind_rows(lapply(contexts,function(ctx) {
  d <- region_counts(ctx)
  use <- d$Chromosome %in% autosomes & rowSums(pool_matrix(d,"n",ids)==0)==0
  bind_rows(lapply(marks,function(mark) ols(d[use,],mark)))
}))
summary <- intervals %>% group_by(context,mark) %>%
  summarise(n=n(),p_lt_001=sum(p_sex_ols4<.001,na.rm=TRUE),p_lt_01=sum(p_sex_ols4<.01,na.rm=TRUE),
    expected_p_lt_001=n*.001,expected_p_lt_01=n*.01,unestimable=sum(!available),
    qr_lt_001=sum(p_qr<.001,na.rm=TRUE),qr_lt_01=sum(p_qr<.01,na.rm=TRUE),.groups="drop")
top <- intervals %>% arrange(p_sex_ols4) %>% group_by(context,mark) %>%
  slice_head(n=8) %>% ungroup() %>% arrange(p_sex_ols4)
print(summary)
saveRDS(intervals,file.path(tables,"sex_autosomal_models.rds"))
write_precise(summary,file.path(tables,"sex_autosomal_ols.tsv"))
write_precise(top,file.path(tables,"sex_autosomal_top.tsv"))

# 2. The original island-specific follow-up controlled BH only among
# variable rows and used a four-column fit. Its calibration counterpart
# in 65m03 includes constant rows at p=1 and an interaction column.
islands <- region_counts("cgi")
islands <- islands[islands$Chromosome %in% autosomes,]
f <- mark_fraction(islands,"mc",ids)
y <- asin(sqrt(f))
good <- rowSums(abs(y-rowMeans(y)))>1e-12
design <- cbind(1,terms[,c("G","B","S")])
fit <- limma::eBayes(limma::lmFit(y[good,],design),trend=log10(islands$new_sites[good]),robust=TRUE)
q <- p.adjust(fit$p.value[,"S"],"BH")
p_all <- rep(1,nrow(y))
p_all[good] <- fit$p.value[,"S"]
male <- meta$sex=="male"
subset <- f[good,]
details <- data.frame(islands[good,c(keys,"new_sites")],
  male_minus_female_pp=100*(rowMeans(subset[,male])-rowMeans(subset[,!male])),
  mean_mc_pct=100*rowMeans(subset),sigma=fit$sigma,s2post=fit$s2.post,q=q,
  q_all=p.adjust(p_all,"BH")[good])
hits <- details %>% filter(q<.05) %>% arrange(q)
cat(nrow(details),"variable islands,",nrow(hits),"calls,",sum(details$q_all<.05),"under full BH\n")
print(summary(abs(hits$male_minus_female_pp)))
print(summary(hits$mean_mc_pct))
print(c(low_average=sum(hits$mean_mc_pct<2),small_effect=sum(abs(hits$male_minus_female_pp)<1),
        median_sigma=median(details$sigma),median_hit_sigma=median(hits$sigma)))
write_precise(hits,file.path(tables,"cgi_sex_limma_hits.tsv"))
saveRDS(details,file.path(tables,"cgi_sex_limma.rds"))

# 3. Quantify female coverage on Y. The verification's pseudoautosomal
# label requires the start at or beyond the supplied mm10 boundary.
# An interval crossing that boundary differs from one entirely inside.
chromosome_y <- bind_rows(lapply(contexts,function(ctx) {
  d <- region_counts(ctx)
  d[d$Chromosome=="Y",]
}))
depth <- pool_matrix(chromosome_y,"n",ids)
panel <- with(chromosome_y,data.frame(context,chrom=Chromosome,start=Start,end=End,name,
   female_calls=rowSums(depth[,!male]),male_calls=rowSums(depth[,male]),
   lab_mc_q=mc_q,lab_hmc_q=hmc_q,mc_delta,hmc_delta))
locations <- bind_rows(lapply(marks,function(mark) {
  data.frame(context=context_label(panel$context),mark,start=panel$start,end=panel$end,name=panel$name,
    q=chromosome_y[[paste0(mark,"_q")]],cov=chromosome_y$mean_coverage,n=chromosome_y$num_contexts,
    in_PAR=panel$start>=par_start,crosses=panel$start<par_start & panel$end>par_start,
    boundary_minus_end=par_start-panel$end)
}))
print(locations %>% filter(q<.05))
write_precise(panel,file.path(tables,"chrY_rows.tsv"))
write_precise(locations,file.path(tables,"chrY_locations.tsv"))

# 4. A count before filtering, the number of CpGs and a classified
# read count answer different questions. Show all for Kdm5d and Uty.
raw <- tabix_sites("Y",ids)
total <- raw$counts[,,"num_total"]
classified <- raw$counts[,,"num_modC"]+raw$counts[,,"num_C"]
support <- bind_rows(lapply(seq_len(nrow(panel)),function(i) {
  in_bed <- raw$pos>=panel$start[i] & raw$pos<panel$end[i]
  data.frame(context=panel$context[i],start=panel$start[i],end=panel$end[i],name=panel$name[i],
      sample=ids,sex=meta$sex,total_reads=colSums(total[in_bed,,drop=FALSE]),
      classified_reads=colSums(classified[in_bed,,drop=FALSE]),
      observed_sites=colSums(classified[in_bed,,drop=FALSE]>0),passing_reads=depth[i,],
      passing_sites=chromosome_y$new_sites[i],row.names=NULL)
}))
print(support %>% filter(name %in% c("Kdm5d","Uty")) %>%
      select(name,sex,total_reads,classified_reads,observed_sites,passing_reads))
write_precise(support,file.path(tables,"chrY_depth.tsv"))
cat("Saved raw and moderated sex tests and Y diagnostics in",tables,"\n")
