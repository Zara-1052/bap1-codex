# 29_specificity/section_29sp09_compare_assays.R
# Which normal chromatin patterns recur in RNA-poor windows measured by other laboratories?
# Unit    one rounded window and one laboratory, P7 or P21 profile
# Inputs  29sp04 common profiles, 29sp05 independently assigned active gains and 29f01 immunoprecipitation links
# Outputs 29_specificity/tables/ laas input key, groups, profiles, regional correlations and held validation by release
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp09_compare_assays.R

library(data.table)
setDTthreads(1L)
source("29_specificity/normal_profiles.R")
out <- specific_root
d <- readRDS(file.path(out,"laas_windows.rds"))
active <- readRDS(file.path(out,"active_arms.rds"))
matlik <- fread(file.path(public_root,"matlik_pairs.tsv"))
laas <- fread(file.path(public_root,"laas_manifest.tsv"))

# 29sp09.1  Keep pooled Laas assays and distinct Mätlik inputs separate ----
# Mätlik IPs 1 and 2 share a single input. Use that input only
# once when averaging reference intensities across unique files.
metadata <- rbind(
   laas[,.(study="laas",cohort=age,mark,assay=role,source=gsm)],
   matlik[stage %in% c("P7","P21"),.(study="matlik",cohort=stage,mark="H3K27me3",assay="IP",source=ip)],
   unique(matlik[stage %in% c("P7","P21"),.(study="matlik",cohort=stage,mark="H3K27me3",assay="input",source=input_gsm)]))
for (gt in c("ctrl","mut")) for (mark in names(assays)) {
  metadata <- rbind(metadata,data.table(study="lab",cohort=gt,mark=assays[[mark]],assay="CUT",source=profile_ids(mark,gt)))
}
metadata[,label:=profile_name(cohort,mark,assay)]
metadata[,index:=seq_len(.N),by=label]
stopifnot(!anyDuplicated(metadata$source))
profile <- split(metadata,by="label")
values <- lapply(profile,function(x)as.matrix(d[,x$source,with=FALSE]))
print(metadata[study!="lab",.(n=.N),by=.(cohort,mark,assay)])
write_precise(metadata,file.path(out,"assay_groups.tsv"))
saveRDS(values,file.path(out,"assay_values.rds"))

# 29sp09.2  Define tails with the first two H3K27me3 measurements ----
# Require both upper quartiles for the jointly high group.
# The remaining libraries evaluate this selection. Biological
# replication differs by assay, so retain the individual scores.
groups <- normal_groups(d,values,active)
print(colSums(groups))
id <- c("chrom","start","end","landmark","part","n_read_max","ensembl","name","P7_Math1","P7_Neurod1","P21_Neurod1")
common <- d[,..id]
saveRDS(list(locations=common,groups=groups),file.path(out,"normal_classes.rds"))
validation <- list()
for (label in c("wt_high","wt_low","p21_high","p21_low","both_upper_quartile")) {
  use <- groups[[label]]
  for (cohort in c("ctrl","P21")) {
    tag <- profile_name(cohort,"H3K27me3",if (cohort=="ctrl") "CUT" else "IP")
    held <- values[[tag]][,-(1:2),drop=FALSE]
    high <- held[use,,drop=FALSE]
    reference <- held[groups$expressed_3,,drop=FALSE]
    validation[[length(validation)+1L]] <- data.table(group=label,cohort=cohort,n=sum(use),
           mean_me3=mean(high),active_me3=mean(reference),held_ratio=mean(colMeans(high)/colMeans(reference)))
  }
}
print(rbindlist(validation)[group=="both_upper_quartile"])

# 29sp09.3  Distinguish IP, input and adjusted signals ----
# Average separately before forming the log ratio with 0.25
# added to each mean. Correlations use all quiet windows, not
# only those with jointly elevated H3K27me3.
for (release in releases) {
  prefix <- file.path(out,paste0("laas_",release,"_"))
  selected <- unique(release_ids(metadata,release)$label)
  means <- lapply(values[selected],rowMeans)
  for (field in selected[endsWith(selected,"_IP")]) {
    control <- sub("_IP$","_input",field)
    adjustment <- sub("_IP$","_adj",field)
    means[[adjustment]] <- log2((means[[field]]+.25)/(means[[control]]+.25))
  }
  pos <- cbind(common,as.data.table(means),groups)
  quiet <- which(groups$quiet)
  tests <- CJ(K36_track=grep("H3K36me3",names(means),value=TRUE),
              K27_track=grep("H3K27me3",names(means),value=TRUE))
  tests[,n:=length(quiet)]
  tests[,rho:=mapply(function(a,b)cor(means[[a]][quiet],means[[b]][quiet],method="spearman"),
                 K36_track,K27_track)]
  write_precise(pos,paste0(prefix,"regions.tsv.gz"))
  write_precise(tests,paste0(prefix,"rho.tsv.gz"))
  write_precise(rbindlist(validation),paste0(prefix,"validation.tsv.gz"))
  cat(release,nrow(tests),"rank correlations and",nrow(pos),"regions in",out,"\n")
}
