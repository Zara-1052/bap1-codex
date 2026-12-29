# From research/R   Rscript verification/rna/check_65gc03_05.R
source("verification/rna/gst_checks.R")
tables <- arrays <- hashes <- list()
ratios <- read_gst("age_ratios.tsv")
tables$ratios <- check_gst(old_runs,"age_ratios.tsv",ratios,c("genotype","ratio"),tol=1e-10)
replication <- read_gst("age_replication.tsv")
# The final row in each historical genotype overloads the two
# 'median' fields. Test the old display without sharing its labels.
full <- !is.na(replication$slope)
replication$median_D[full] <- replication$slope[full]
replication$median_W[full] <- replication$r[full]
tables$replication <- check_gst(old_runs,"age_within_run_replication.tsv",replication,
                               c("genotype","selection"),tol=1e-10)
peer <- read_gst("age_null_w.tsv")
tables$peers <- check_gst(old_runs,"age_null_w.tsv",peer,c("genotype","ratio"),tol=1e-10)
tables$slopes <- check_gst(old_runs,"v_g4_slopes.tsv",read_gst("age_slopes.tsv"),
                           c("genotype","filter","pseudocount"),TRUE,tol=1e-10)
tables$deciles <- check_gst(old_runs,"v_g4_strength_deciles.tsv",read_gst("age_deciles.tsv"),
                            c("genotype","P90_strength_decile"),TRUE,tol=1e-10)
partial <- read_gst("partial_slopes.tsv")
tables$partial <- check_gst(old_runs,"v_g4_partial_nulls.tsv",subset(partial,coordinates=="historical"),
                            c("genotype","strength"),TRUE,tol=1e-10)
nulls <- list()
identity <- function(g,label,x) {
  data.frame(genotype=g,measurement=label,n=length(x),total=sum(x),sha256=integer_hash(x))
}
for (g in c("ctrl","mut")) {
  folder <- file.path(run_tables,"age_models",g)
  z <- read_gst("strength.rds",folder)
  linked <- read_gst("strength_links.rds",folder)
  null <- read_gst("age_ratios.rds",folder)$null
  rows <- subset(peer,genotype==g & kind=="null")
  stopifnot(identical(null$key$ratio,rows$ratio))
  nulls[[g]] <- data.frame(genotype=g,null$key,slope=rows$slope_on_D,r=rows$r_with_D,
                           W_pos_at_D_gt1=rows$frac_positive_at_D_adult_gt2fold)
  values <- list(all_filter=z$screens[[1]],D_filter=z$screens[[2]],P90_filter=z$screens[[3]],
                 p90=z$membership$strata,all15=z$membership$strata_all)
  for (pc in names(z$ratios)) {
    x <- z$ratios[[pc]]
    effects <- with(x,list(D_sign=sign(d),W_sign=sign(w),D_gt1=d>1,D_gt2=d>2,D_lt1=d< -1,D_lt2=d< -2))
    names(effects) <- paste(names(effects),pc,sep="_")
    values <- c(values,effects)
  }
  for (rule in c("historical","closed")) {
    info <- if(rule=="historical") linked$raw else linked$closed
    values[[paste0(rule,"_other")]] <- ifelse(is.na(info$selected$other),0,info$selected$other)
    values[[paste0(rule,"_bp")]] <- ifelse(is.na(info$selected$overlap),0,info$selected$overlap)
    for (s in c("othergen","otheryoung")) {
      values[[paste(rule,s,sep="_")]] <- linked$strata[[paste(g,rule,s)]]$decile
    }
  }
  for (name in names(values)) hashes[[paste(g,name)]] <- identity(g,name,values[[name]])
}
tables$null <- check_gst(old_runs,"v_g4_nulls.tsv",do.call(rbind,nulls),
                  c("genotype","run","one","pair"),TRUE,tol=1e-10)
membership <- do.call(rbind,hashes)
write_precise(membership,file.path(gst_checks,"65gc03_05_membership.tsv"))
tables$members <- compare_sheet(membership,read4("strength/keys.tsv",gst_replay),
                   "Strength and assignment digests",c("genotype","measurement"))
young <- subset(read_gst("age_matching.tsv"),sign== -1)
arrays$young <- part4("young_higher verification",
      round(as.numeric(t(young[c("n","replicated","rate","matched","overall")])),3),
      c(849,726,.855,.744,.534,13,13,1,.883,.534,342,228,.667,.49,.195,3,3,1,.608,.195))
strength <- read_gst("strength_adjustment.tsv")
arrays$adjust <- part4("partial slope and r",round(as.numeric(t(strength[c("slope","r")])),3),
                        c(.448,.355,.838,.642,.616,.523,.854,.736))
pair <- read_gst("pair_noise.tsv")
arrays$sd <- part4("five within-date pairs",round(pair$sd[pair$comparison!="C"],3),
                   c(1.003,.935,.667,1.050,.533,.916,1.081,.690,1.084,.668))
arrays$contrast <- part4("age contrast C",round(as.numeric(t(subset(pair,comparison=="C")[c("median","sd","r_with_D")])),3),
                        c(-.270,.838,-.477,-.286,.672,-.444))
print(partial[,1:9])
cat(sum(membership$n),"discrete entries in",nrow(membership),"ordered vectors\n")
finish_arrays(arrays,"c03_05_logs")
finish_gst(tables,"c03_05")
