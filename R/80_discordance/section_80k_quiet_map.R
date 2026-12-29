# 80_discordance/section_80k_quiet_map.R
# Does regional H2AK119ub redistribution track total modified CG or its H share?
# Unit: a 25 kb bin or an equally weighted megabase with at least 20 such bins.
# Inputs: 80f regional data, 80e ordered log signals, 39g contact labels.
# Outputs: 80_discordance/tables/{maps.tsv.gz,map_rho.tsv,map_fifths.tsv,
# fifth_assignment.tsv,contact_dna.tsv,hub_alignment.tsv.gz,map_cutoffs.tsv}
# Working directory: research/R
# Rscript 80_discordance/section_80k_quiet_map.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/regional_design.R")
source("shared/precision.R")
out <- discord_tables
measurements <- model_input()
contacts <- as.data.frame(readRDS("39_contact_reviews/tables/grid.rds"))
labels <- c("hub","ordinary","early_hub","hub_ring","ac_top")
fields <- c("adult_T","adult_share","adult_M","adult_H","P12_T","P12_share","all_CAC_diff","all_CAC_base",
    "all_CC_diff","all_other_CA_diff","emseq_CAC","wgbs_CAC","adult_gst_response","adult_k36me2_baseline",
    "adult_k36me2_meanrank","adult_ub_response","adult_ub_raw","P12_ub_raw","adult_ac_raw","P12_ac_raw",
    "adult_atac_raw","adult_k27_raw","adult_k36me2_response","cov_change","adult_change","P13_change",
    "adult_ctrl","gc_frac","genes_bp","ntss","adult_T_1","adult_T_2","full_total","far_CAC_diff",
    "adult_T_ctrl","adult_share_ctrl")
map_fields <- c("ub_map","ub_inter","ub_genic","me1_map")
chemistry <- c("adult_T","adult_share","adult_M","adult_H","P12_T","P12_share",
               "all_CAC_diff","all_CC_diff","adult_gst_response")
predictors <- c("adult_T","adult_share","all_CAC_diff","adult_ub_raw","P12_ub_raw","adult_ac_raw",
    "P12_ac_raw","adult_atac_raw","adult_ub_response","adult_k36me2_response",
    "adult_k27_raw","cov_change","adult_change","P13_change")
minimum <- 20L
data.table::setDTthreads(1L)

# 1. Quiet refers to a control chromatin label. It does not mean
# untranscribed or intergenic. Each 25 kb bin with a valid map supplies
# one observation to its parent. Skip only missing values in each field.
# Compensated summation in the original row order preserves tied ranks.
mean_in_order <- function(series) {
  values <- series[is.finite(series)]
  if (!length(values)) return(NA_real_)
  total <- error <- 0
  for (value in values) {
    remainder <- value-error
    current <- total+remainder
    error <- (current-total)-remainder
    total <- current
  }
  total/length(values)
}
linked <- filter(measurements,map_ok)
parents <- linked %>% group_by(chrom,mb) %>%
  summarise(one_value=n_distinct(ub_map)==1L,bins=n(),
       across(all_of(fields),mean_in_order),across(all_of(map_fields),first),.groups="drop")
stopifnot(all(parents$one_value),max(parents$bins)<=40L)
maps <- parents %>% filter(bins>=minimum) %>% select(-one_value) %>% relocate(bins,.after=last_col()) %>% arrange(chrom,mb,.locale="C")
print(head(maps[c("chrom","mb","bins","ub_map","adult_T","adult_share","all_CAC_diff")]))
cat(nrow(maps),"megabases with",sum(maps$bins),"contributing bins\n")
write_precise(maps,file.path(out,"maps.tsv.gz"))

# 2. Inside the selected megabases subtract their own means. Compare
# deviations from those means, whole megabases and the broader 25 kb
# cohort separately. The two units do not have the same denominator.
key <- function(x) paste(x$chrom,x$mb)
j <- match(key(linked),key(maps))
include <- which(!is.na(j))
within <- linked[include,fields]-as.data.frame(maps[j[include],fields])
stopifnot(nrow(within)==sum(maps$bins))
rank_pairs <- function(x,predictors,outcomes,label) {
  values <- unique(c(predictors,outcomes))
  available <- 1*is.finite(as.matrix(x[values]))
  sizes <- crossprod(available)
  # Rerank after pairwise removal, using average ranks in ties.
  rho <- cor(x[values],method="spearman",use="pairwise.complete.obs")
  pairs <- expand.grid(outcome=outcomes,predictor=predictors,stringsAsFactors=FALSE) %>%
           filter(predictor!=outcome)
  idx <- cbind(pairs$predictor,pairs$outcome)
  data.frame(unit=label,predictor=pairs$predictor,outcome=pairs$outcome,n=sizes[idx],rho=rho[idx])
}
rho <- bind_rows(rank_pairs(measurements,predictors,chemistry,"25kb"),
        rank_pairs(maps,c(map_fields,predictors),fields,"1Mb"),
        rank_pairs(within,predictors,chemistry,"within_1Mb"))
print(filter(rho,predictor %in% c("ub_map","adult_ub_raw"),
                   outcome %in% c("adult_T","adult_share","all_CAC_diff")))
write_precise(rho,file.path(out,"map_rho.tsv"))

# 3. Form fifths separately for each map. Place values equal to an
# interior boundary in the lower group. Count the actual available
# observations for each outcome rather than assigning a common n.
assigned <- maps[c("chrom","mb")]
fifths <- cutoffs <- list()
for (variable in map_fields) {
  score <- maps[[variable]]
  edges <- quantile(score,(0:5)*.2,na.rm=TRUE,type=7L,names=FALSE)
  group <- cut(score,edges,include.lowest=TRUE,right=TRUE,labels=FALSE)
  assigned[[variable]] <- group
  cutoffs[[variable]] <- data.frame(predictor=variable,boundary=0:5,cut=edges,
            ties=vapply(edges,function(value) sum(score==value,na.rm=TRUE),0L))
  for (fifth in 1:5) {
    i <- which(group==fifth)
    fifths[[paste(variable,fifth)]] <- bind_rows(lapply(fields,function(name) {
      y <- maps[[name]][i]
      y <- y[is.finite(y)]
      data.frame(predictor=variable,fifth,field=name,n_units=length(y),avg=mean(y),median=median(y),
         low1=sum(y< -1),high1=sum(y>1),negative=sum(y<0),positive=sum(y>0))
    }))
  }
}
summary <- bind_rows(fifths)
print(filter(summary,predictor=="ub_map",field=="adult_T"))
write_precise(summary,file.path(out,"map_fifths.tsv"))
write_precise(assigned,file.path(out,"fifth_assignment.tsv"))
write_precise(bind_rows(cutoffs),file.path(out,"map_cutoffs.tsv"))

# 4. Reuse the five review labels at the original coordinates.
# For the jackknife, remove all contributing bins of one autosome
# and recompute the mean. These ranges measure spatial influence.
keys <- c("chrom","start","end")
review <- contacts[contacts$valid,c(keys,labels)]
x <- left_join(measurements,review,by=keys,relationship="one-to-one")
write_precise(x[c(keys,labels)],file.path(out,"hub_alignment.tsv.gz"))
groups <- list()
for (label in labels) {
  selected <- filter(x,!is.na(hub) & .data[[label]])
  groups[[label]] <- bind_rows(lapply(fields,function(field) {
    use <- which(is.finite(selected[[field]]))
    y <- selected[[field]][use]
    chromosome <- selected$chrom[use]
    estimate <- mean(y)
    omit <- vapply(autosomes,function(chr) mean(y[chromosome!=chr]),0)
    half <- 2.100922*sqrt(18*mean((omit-mean(omit))^2))
    data.frame(panel=label,n=length(y),field,mean=estimate,genome_lo=estimate-half,
            genome_hi=estimate+half,median=median(y),positive=sum(y>0))
  }))
}
results <- bind_rows(groups)
print(filter(results,field=="adult_T"))
write_precise(results,file.path(out,"contact_dna.tsv"))
cat(nrow(rho),"rank comparisons and",nrow(results),"contact summaries in",out,"\n")
