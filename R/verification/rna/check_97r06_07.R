# verification/rna/check_97r06_07.R
# Rscript verification/rna/check_97r06_07.R from research/R in mariner_env
# Exact sets and cell counts. Use 1e-9 absolute plus relative on Fisher
# inversions, 1e-9 on intervals and 1e-12 plus relative for per-pool rates.
source("shared/precision.R")
out <- "97_rna_discussion/tables"
legacy <- "../reviews/audit_methylation/results"
final <- "../reviews/final"
read <- function(name) read.delim(file.path(out,paste0("gst_",name,".tsv")))
old <- read.delim(file.path(legacy,"coordinated_GST_enrichment_revisions.tsv"))
joint <- read.delim(file.path(final,"eligibility_joint.tsv"))
local <- read.delim(file.path(final,"coordinates/gst_confirmed.tsv"))
m <- read("odds")
solvers <- read("fisher_solvers")
populations <- read.delim(file.path(out,"gst_assignment.tsv.gz"))
user <- read.delim("95_lab_review/tables/gst_versions.tsv")
rules <- c("historical","selected_nearest","nearest","position","local")
cols <- c("gain_hits","gains","other_hits","others")
checks <- list()
for (name in rules) {
  if (name %in% c("historical","selected_nearest")) {
    row <- old[if (name=="historical") 1L else 2L,]
    x <- with(row,c(GST_up_coord,GST_up_coord+GST_up_other,GST_other_coord,GST_other_coord+GST_other_other))
    expected <- with(row,c(OR,CI_low,CI_high))
  } else if (name %in% c("nearest","position")) {
    definition <- if (name=="nearest") "GST_nearest_gain" else "GST_by_position"
    row <- joint[joint$population=="all joint symbols" & joint$first==definition & joint$second=="cg_coordination",]
    x <- with(row,c(both,both+only_first,only_second,only_second+neither))
    expected <- with(row,c(conditional_odds,exact_lo,exact_hi))
  } else {
    row <- subset(local,method=="all")
    x <- with(row,c(gain_joint,gain_n,rest_joint,rest_n))
    expected <- with(row,c(odds,odds_low,odds_high))
  }
  measured <- m[m$definition==name,]
  values <- with(measured,c(odds,lo,hi))
  stopifnot(length(x)==4L,all(x==unlist(measured[cols])),all(abs(expected-values)<=1e-9+1e-9*abs(expected)),
            identical(round(expected,2),round(values,2)),all((values>1)==(expected>1)))
  if (name %in% user$definition) {
    base <- user[user$definition==name,]
    value <- if (name=="historical") solvers$default_odds[solvers$definition==name] else measured$odds
    stopifnot(all(base[cols]==measured[cols]),abs(base$odds-value)<1e-9)
  }
  checks[[name]] <- data.frame(definition=name,rows=x[2]+x[4],cells_exact=TRUE,
    max_error=max(abs(expected-values)),reported=round(values[1],2),includes_one=values[2]<=1 && values[3]>=1)
}
# Verify the hybrid sign and FDR switch in the restricted population.
all <- read.delim(file.path(legacy,"GST_gene_classes.tsv.gz"),quote="")
assigned <- subset(populations,definition=="available")
with_fdr <- all[is.finite(all$mecp2_nearest_fdr),]
stopifnot(setequal(assigned$gene,with_fdr$gene))
restricted <- subset(populations,definition=="selected_nearest")
i <- match(assigned$gene,restricted$gene)
diff <- which(assigned$up!=restricted$up[i])
prior <- read.delim(file.path(legacy,"GST_sign_mismatches.tsv"))
stopifnot(identical(assigned$outcome,restricted$outcome[i]),setequal(assigned$gene[diff],prior$gene))
# The population restricted only to recorded assignments is an extra
# diagnostic. Verify its cells directly before applying any OR estimator.
legacy_class <- with_fdr$legacy_classes=="up_only"
stopifnot(all(legacy_class==assigned$up[match(with_fdr$gene,assigned$gene)]))
flags <- read("legacy_flags")
stopifnot(flags$gain_flag_changes==nrow(prior),flags$available==nrow(assigned),
          flags$unmeasured==nrow(all)-nrow(assigned))
switches <- read("restored_changes")
stopifnot(identical(switches$gene[switches$any_local_clean!=switches$any_local_new],"Slx1b"),
          identical(switches$gene[switches$old_joint!=switches$new_joint],"Jpt1"))
drop <- read("local_omissions")
original <- read.delim(file.path(final,"coordinates/gst_genes.tsv.gz"))
observed <- subset(populations,definition=="local")
stopifnot(identical(observed$gene,original$gene),all(observed$up==as.logical(original$gain_local_new)),
          all(observed$outcome==as.logical(original$new_joint)))
for (i in seq_len(nrow(drop))) {
  cells <- with(observed[original$chrom!=drop$omit[i],],table(up,outcome))
  stopifnot(cells[2,2]==drop$gain_hits[i],cells[1,2]==drop$other_hits[i],
            sum(cells[2,])==drop$gains[i],sum(cells[1,])==drop$others[i],
            abs(cells[2,2]*cells[1,1]/(cells[2,1]*cells[1,2])-drop$odds[i])<1e-12)
}
values <- read("local_magnitudes")
expected <- read.delim(file.path(final,"coordinates/gst_pools.tsv"))
effects <- read.delim(file.path(final,"coordinates/updated_gst.tsv"))
part <- read("pool_effects")
details <- list()
for (i in seq_len(nrow(expected))) {
  mark <- expected$mark[i]
  x <- values[values$mark==mark,]
  v <- c(x$gap,x$pool_lo,x$pool_hi,part$contrast[part$mark==mark])
  e <- unlist(expected[i,c("mean","low","high","F1","F2","M1","M2")])
  ref <- effects[[paste0(mark,"_delta")]][effects$state=="local"]
  stopifnot(abs(ref-x$gap)<=1e-12,all(abs(v-e)<=1e-12+1e-12*abs(e)))
  details[[mark]] <- data.frame(mark,rows=nrow(observed),max_error=max(abs(v-e)),change_error=abs(ref-x$gap),
                                positive=sum(v[4:7]>0),pool_includes_zero=v[2]<=0 & v[3]>=0)
}
print(do.call(rbind,checks))
print(do.call(rbind,details))
write_precise(do.call(rbind,checks),"verification/rna/97r06.tsv")
write_precise(do.call(rbind,details),"verification/rna/97r07.tsv")
