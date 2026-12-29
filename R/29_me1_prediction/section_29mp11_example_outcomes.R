# 29_me1_prediction/section_29mp11_example_outcomes.R
# Do the candidate site responses describe the whole gene?
# Unit    one of eight example genes or one of the 48 qualifying intervals near four genes
# Inputs  29mp02 features, 29mp04 held estimates, 29mp10 site responses, 29c19 examples and 03b individual signals
# Outputs 29_me1_prediction/tables/ paper_profile gene, site and locus summaries for initial and extended analyses
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp11_example_outcomes.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/assay_inputs.R")
source("29_polycomb/anchor_regions.R")
out <- prediction_root
whole <- fread(file.path(out,"me1_gene_initial_features.tsv.gz"),dec=".")
predictions <- fread(file.path(out,"me1_prediction_initial_predictions.tsv.gz"),dec=".")
roster <- fread(file.path(out,"paper_site_candidates.tsv"),dec=".")
main <- fread(file.path(out,"paper_sites_adult.tsv"),dec=".")
reference <- readRDS("29_joint/tables/matched_relative.rds")
broad <- readRDS("29_joint/tables/broad_relative.rds")
regions <- as.data.table(read_panel("ub","local"))
tracks <- paste0("adult_k36me2_",rep(c("ctrl","mut"),each=6L),"_main_",1:6)
stopifnot(!anyDuplicated(roster$landmark),identical(roster$landmark,main$landmark),
          identical(roster$candidate,main$candidate))

# 29mp11.1  Revisit all eight examples at gene resolution ----
# The two predictions are from the original long-gene fit.
# Leave them missing for examples outside the expressed,
# at-least-100-kb prediction population.
genes <- whole[name %in% loci][match(loci,name)]
stopifnot(identical(genes$name,loci))
gene_table <- genes[,.(id,id10,chrom,name,gene_bp,retained_bp,strand,expressed,
      early_lfc,adult_lfc,interaction_lfc,early_q,adult_q,interaction_q,k36_effect,k36_effect_drop4)]
forecast <- predictions[scope=="long" & version=="fit" & outcome=="adult"]
stopifnot(!anyDuplicated(forecast$id))
predicted <- forecast[match(genes$id,id)]

# 29mp11.2  Compare the five-pair and six-pair K36 effects at each summit ----
# Use the original source row rather than the order among
# candidates. The plot tracks had single precision throughout
# this specific site summary, including the logarithm.
sites <- main[candidate==TRUE]
stopifnot(all(sites[,above+below+uncertain+untested==1L]),!anyNA(sites$gain),!anyNA(sites$loss))
z <- broad[match(sites$landmark,landmark)]
loc <- regions[match(z$row,row)]
stopifnot(all(z$center==sites$center),all(loc$center==sites$center))
height <- as.matrix(loc[,..tracks])
np <- reticulate::import("numpy",convert=FALSE)
logged <- array_from_file(np$log2(np$array(float32(1+height),dtype="float32")))
change <- float32(logged[,7:12]-logged[,1:6])
average <- function(x) {
  total <- x[,1L]
  for (i in 2:ncol(x)) total <- float32(total+x[,i])
  float32(total/ncol(x))
}
stopifnot(max(abs(average(change[,-4L])-sites$k36me2_d))<2e-6)
sites[,k36_all6:=average(change)]
id <- which(sites$primary)
j <- match(sites$landmark[id],reference$landmark)
stopifnot(!anyNA(j),identical(sites$relative_new[id],reference$relative_new[j]))

# 29mp11.3  Compare the full set, the acetylation losses and the primary subset ----
# Keep all candidates even when no H3K27me3 change could be
# fitted. Normal reference changes are P94 minus P12.
for (phase in c("initial","all")) {
  assays <- c("me1","adult","early","ac",versions[[phase]])
  d <- copy(gene_table)
  x <- copy(sites)
  for (mark in assays) {
    q <- fread(file.path(coding_path(mark),paste0("coding_",mark,"_examples.tsv")),dec=".")[match(d$id,id)]
    stopifnot(identical(q$name,d$name),all(q$model=="coding_map30_depth_main"))
    d[,(c(mark,paste0(mark,"_fdr"))):=list(q$logFC,q$q)]
    panel <- fread(file.path(out,paste0("paper_sites_",mark,".tsv")),dec=".")[match(x$landmark,landmark)]
    stopifnot(identical(panel$locus,x$locus))
    fields <- c("mean_first","mean_second","log_change")
    values <- panel[,..fields]
    x[,(paste0(mark,"_",fields)):=values]
  }
  d[,me1_only_prediction:=predicted$me1]
  d[,all_mark_prediction_initial:=predicted$complete]
  groups <- list(all=rep(TRUE,nrow(x)),acetylation_loss=x$ac_loss,primary=x$primary)
  tables <- list()
  for (label in names(groups)) {
    use <- x[which(groups[[label]])]
    summary <- use[,.(n=.N,peak=sum(epi_me3_mut),new=sum(relative_new),fit=sum(!is.na(logFC)),
       positive=sum(logFC>0,na.rm=TRUE),negative=sum(logFC<0,na.rm=TRUE),
       supported=sum(gain),loss=sum(loss),high=sum(above),low=sum(below),uncertain=sum(uncertain),
       unfit=sum(untested),positive_k36=sum(k36_all6>0),partner=sum(normal_partner_region),
       me3_median=median(logFC,na.rm=TRUE),me3_max=max(logFC,na.rm=TRUE),
       k36_median=float32(median(k36_all6))),by=locus]
    for (mark in assays) {
      result <- use[,.(value=median(get(paste0(mark,"_log_change")))),by=locus]
      stopifnot(identical(result$locus,summary$locus))
      summary[,(paste0(mark,"_median_log")):=result$value]
    }
    tables[[label]] <- summary
  }
  groups <- rbindlist(tables,idcol="group")
  print(d[,.(name,adult_lfc,adult,me1_only_prediction,all_mark_prediction_initial)])
  print(groups[group=="all",.(locus,n,unfit,supported,low,high,partner)])
  prefix <- file.path(out,paste0("paper_profile_",phase,"_"))
  write_precise(d,paste0(prefix,"genes.tsv"))
  write_precise(x,paste0(prefix,"candidates.tsv"))
  write_precise(groups,paste0(prefix,"counts.tsv"))
}
cat("Saved gene and candidate contrasts separately in",out,"\n")
