# From research/R   Rscript verification/rna/check_65gy13_16.R
source("verification/rna/gst_checks.R")
checks <- arrays <- list()
test <- function(name,keys,verify=FALSE,file=name,tol=1e-10) {
  current <- read_gst(paste0(name,".tsv"),young_tables)
  check_gst(old_young,paste0(file,".tsv"),current,keys,verify,tol=tol,
   signs=c("effect","slope","lo","hi","jk_lo","jk_hi","rep_lo","rep_hi","welch_lo","welch_hi"),
   hits=c("relabel_p_two","relabel_p","min_padj"))
}
checks$aggregate <- test("effects_aggregate",c("site_set","scale","run"))
checks$library_interaction <- test("interaction_aggregate",c("site_set","contrast"))
checks$slopes <- test("effects_slopes",c("scope","run"))
checks$matched <- test("effects_signs",c("site_set","run"))
checks$ends <- test("fc_effects",c("site_set","scale","run"),TRUE)
checks$simultaneous <- test("samerun_aggregate",c("scale","sd_model"),TRUE)
checks$unique <- test("dedup_effects","run",TRUE)
checks$wald <- test("dedup_calls","design",TRUE)
arrays$minimum <- part4("q30 minimum q",read_gst("dedup_calls.tsv",young_tables)$min_padj,
                      ref_gst(old_young,"dedup_calls.tsv",TRUE)$min_padj,1e-8,TRUE,cut=.05)
for (pair in list(c("effects_relabels","effects_aggregate","relabel_p_two"),
                  c("fc_assignments","fc_effects","relabel_p"))) {
  draws <- read_gst(paste0(pair[1],".tsv.gz"),young_tables)
  ref <- ref_gst(old_young,paste0(pair[2],".tsv"),pair[1]=="fc_assignments")
  key <- c("site_set","scale","run")
  id <- do.call(paste,draws[key])
  stopifnot(!anyDuplicated(draws[c(key,"assignment")]))
  count <- table(id)
  proportion <- tapply(draws$in_tail,id,mean)
  included <- match(names(count),do.call(paste,ref[key]))
  stopifnot(!anyNA(included),length(included)==sum(!is.na(ref$relabel_n)))
  arrays[[pair[1]]] <- part4(paste(pair[1],"all labels"),as.integer(count),ref$relabel_n[included])
  arrays[[pair[2]]] <- part4(paste(pair[1],"exact tails"),as.numeric(proportion),ref[[pair[3]]][included],
                             1e-12,TRUE,cut=.05)
}
finish_arrays(arrays,"y13_16_labels")
finish_gst(checks,"y13_16")
