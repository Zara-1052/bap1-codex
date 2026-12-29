# 25_assays/section_25g_excess.R
# Could a change in library enrichment explain the classes that lose share?
# Unit: a numbered control–mutant pair or all libraries from one date.
# Inputs: 25a territories, 25d midpoint counts, 25f shares by preparation.
# Outputs: tables/excess/ detailed class, overlay, Hox and joint-cell effects
# and the intermediate rounded summaries needed by the original reports.
# Working directory: research/R
# Rscript 25_assays/section_25g_excess.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("25_assays/excess_share.R")
root <- assay_root
out <- file.path(root,"excess")
dir.create(out,showWarnings=FALSE)
counts <- readRDS(file.path(root,"all_counts.rds"))[assay_sample==TRUE & version=="full"]
cells <- fread(file.path(root,"cells.tsv"))
territory <- fread(file.path(root,"share/territory_shares.tsv"))
shares <- fread(file.path(root,"share/library_shares.tsv"),colClasses=list(character="date"))[dedup=="unique"]
core <- class_names[1:7]
categories <- c("quiet",core,"ov_up","ov_down","ov_invariant")
reference <- "H2AK119ub_adult_reference"

# 25g.1  Test a single signal-fraction change ----
# Suppose nonspecific reads are spread uniformly over readable territory
# t. Each share s would then be (1−f)t + f p, where p is the biological
# distribution. If only f changes, the mutant/control ratio of s−t is
# the same in every class. Test this relative to the estimate in quiet.
expected <- territory[definition=="historical",setNames(fraction,group)]
pair1 <- shares[assay=="RING1B_adult" & route=="pairs" & definition=="historical" & pair=="260810_p1"]
ctrl <- pair1[genotype=="ctrl"]
mut <- pair1[genotype=="mut"]
quiet_ratio <- (mut$s_quiet-expected["quiet"])/(ctrl$s_quiet-expected["quiet"])
domain_ratio <- (mut$s_me3_only-expected["me3_only"])/(ctrl$s_me3_only-expected["me3_only"])
print(data.table(ctrl=ctrl$s_me3_only,mut=mut$s_me3_only,expected=expected["me3_only"],
                 quiet_ratio,domain_ratio,adjusted=log2(domain_ratio/quiet_ratio)))

# 25g.2  Repeat across dates and pairs, flagging low enrichments ----
# The earlier report read shares and territories printed at six
# significant digits. The adult reference retained full precision.
# Keep that arithmetic separate from both full-precision estimates.
class_test <- function(s,t,unit_name) {
  d <- copy(s)
  d[,unit:=get(unit_name)]
  d[,unit_type:=unit_name]
  d[,assay_route:=paste(assay,route,sep="|")]
  d[,{
    control <- genotype=="ctrl"
    v <- list(n_ctrl=sum(control),n_mut=sum(!control))
    for (k in categories) {
      x <- .SD[[paste0("s_",k)]]
      sc <- mean(x[control])
      sm <- mean(x[!control])
      v[[paste0("e_ctrl_",k)]] <- sc/t[k]
      v[[paste0("R_",k)]] <- excess_ratio(sc,sm,t[k])
      v[[paste0("unstable_",k)]] <- sc/t[k]<1.5
    }
    for (k in categories)
      v[[paste0("adj_",k)]] <- positive_log_ratio(v[[paste0("R_",k)]],v$R_quiet)
    v
  },by=.(assay=assay_route,unit_type,unit),.SDcols=paste0("s_",categories)]
}
results <- list()
for (release in c("readable","historical","reported")) {
  basis <- if (release=="readable") "readable" else "historical"
  t <- territory[definition==basis,setNames(fraction,group)]
  s <- shares[definition==basis]
  if (release=="reported") {
    values <- paste0("s_",categories)
    s[assay!=reference,(values):=lapply(.SD,reported,6L),.SDcols=values]
    t[] <- reported(t,6L)
  }
  results[[release]] <- rbind(class_test(s,t,"pair"),class_test(s,t,"date"))
}
class_effects <- rbindlist(results,idcol="release")
write_precise(class_effects,file.path(out,"snr_diagnostic.tsv"))
print(class_effects[release=="readable" & unit_type=="pair" & endsWith(assay,"|pairs"),
   .(R_quiet=mean(R_quiet),me3=mean(adj_me3_only[!unstable_me3_only]),ub_up=mean(adj_ov_up[!unstable_ov_up])),
   by=assay])

# 25g.3  Separate the area occupied by an overlay from its share ----
# Each joint cell is the intersection of two annotations. "none" means
# no tested ub peak, whereas "invariant" means a tested peak without
# a significant call. Each occurrence contributes to one of 28 cells.
cell_territory <- cells[class!="unreadable",.(class,overlay,bp=50L*bins,territory_share=bins/readable_bins)]
write_precise(cell_territory,file.path(out,"cell_territory.tsv"))
cell_groups <- paste(cell_territory$class,cell_territory$overlay,sep="__")
fraction <- counts[,.(assay,sample=library,genotype,date,pair,primary)]
for (field in c(cell_groups,core,"ov_up","ov_down","ov_invariant"))
  fraction[,(field):=counts[[field]]/counts$readable_total]
fraction[,quiet:=quiet_genic+quiet_inter]
for (k in overlay_names[2:4]) fraction[,(paste0("ov_",k,"_readable")):=counts[[paste0("rd_",k)]]/counts$readable_total]
fraction[,hox:=counts$n_hox/counts$readable_total]
fraction[,hoxspan:=counts$hoxspan/counts$readable_total]
fraction[,hoxgene:=counts$hoxgene/counts$readable_total]
all_terr <- fread("25_assays/tables/territory.tsv",integer64="double")[chrom=="autosomes"]
t <- c(setNames(cell_territory$territory_share,cell_groups),expected,
       territory[definition=="readable" & startsWith(group,"ov_"),setNames(fraction,paste0(group,"_readable"))],
       hox=all_terr$hox_span_bins/all_terr$readable_bins,
       hoxspan=all_terr$hox_span_bins/all_terr$readable_bins,
       hoxgene=all_terr$hox_gene_bins/all_terr$readable_bins)
stopifnot(all(names(t) %in% names(fraction)),!anyDuplicated(names(t)))
saveRDS(list(x=fraction,t=t),file.path(out,"shares_and_territory.rds"))
write_precise(fraction,file.path(out,"joint_shares.tsv"))

# 25g.4  Test the domain-only compositional explanation ----
# If only me3-only share changed, the remaining mass would be scaled by
# (1−s_mut)/(1−s_ctrl). Report this closure term before interpreting any
# apparent increase elsewhere in the same library.
detailed <- fraction[,{
  ctrl <- mean_profile(.SD[genotype=="ctrl"],names(t))
  mut <- mean_profile(.SD[genotype=="mut"],names(t))
  test <- compare_fractions(ctrl,mut,t)
  closure <- log2((1-mut["me3_only"])/(1-ctrl["me3_only"]))
  test[,closure_me3_only:=closure]
  test
},by=.(assay,pair,primary)]
write_precise(detailed,file.path(out,"signal_fraction_pairs.tsv"))
print(detailed[quantity %in% c("quiet","me3_only","hox","active__up","active__none") & primary==TRUE,
    .(n=.N,mean_raw=mean(raw),mean_difference_from_closure=mean(raw-closure_me3_only),
      n_interpretable=sum(stable & is.finite(adj)),mean_adj=mean(adj[stable],na.rm=TRUE)),by=.(assay,quantity)])

# 25g.5  Recreate the earlier display using its printed cell areas ----
# The cell diagnostic blanks estimates near the assumed background.
# Save all raw, ungated estimates above so the effect of this decision
# is visible at every coordinate group.
examples <- c("me3_only__down","me3_only__invariant","me3_only__none","me3_only__up",
  "bivalent__down","bivalent__none","active__up","active__invariant","active__none","active__down",
  "ub_other__up","ub_other__invariant","ub_other__down","ub_other__none")
printed_t <- t[cell_groups]
printed_t[] <- reported(printed_t,6L)
printed_t["quiet"] <- sum(printed_t[startsWith(names(printed_t),"quiet")])
historical <- fraction[,{
  control <- mean_profile(.SD[genotype=="ctrl"],names(printed_t))
  mutant <- mean_profile(.SD[genotype=="mut"],names(printed_t))
  z <- compare_fractions(control,mutant,printed_t)
  z[quantity %in% examples]
},by=.(assay,pair)]
historical[stable==FALSE,adj:=NA_real_]
write_precise(historical,file.path(out,"cell_diagnostic_reported.tsv"))
hox <- counts[,.(assay,sample=library,genotype,pair,n_readable=readable_total,n_hox,
                 s_hox=n_hox/readable_total,e_hox=(n_hox/readable_total)/t["hox"])]
pairs <- detailed[quantity=="hox",.(assay,pair,e_ctrl=ctrl/expected,e_mut=mut/expected,log2_share_ratio=raw,R_hox=R)]
write_precise(hox,file.path(out,"hox_library_shares.tsv"))
write_precise(pairs,file.path(out,"hox_pair_effects.tsv"))
cat("Saved all signal-fraction and raw comparisons in",out,"\n")
