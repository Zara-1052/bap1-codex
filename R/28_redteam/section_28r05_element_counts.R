# 28_redteam/section_28r05_element_counts.R
# Does the H2AK119ub gain survive pooling fragments before calculating a ratio?
# Unit    one control acetylated element across all adult libraries, then a date within mark
# Inputs  22g element effects, 28r04 sample identities, 67r1 counts by element and fragment length
# Outputs 28_redteam/tables/element_panel.rds, exclusions, grouping and same-date summed counts
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r05_element_counts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_redteam/element_shares.R")
out <- "28_redteam/tables"
counts <- "67_snp_blocks/redteam/counts"
source_elements <- "22_ubiquitin/tables/temporal/element_effects.tsv.gz"
lengths <- fread(file.path(out,"exact_lengths.tsv"),colClasses=list(character="date"))
samples <- lengths[,.(srr,public_name,mark,genotype,date,sex)]

# 28r05.1  Use the same control elements as the preceding temporal test ----
# Each key encodes one half-open interval. Longer elements often have
# larger total control counts. Dividing CPM by length in kb asks how
# concentrated the signal is instead.
eligible <- fread(source_elements,select=c("id","ctrl_adult_ac_cpm","base_ok"))
stopifnot(!anyDuplicated(eligible$id),!anyNA(eligible$base_ok))
excluded <- eligible[base_ok==FALSE]
elements <- eligible[base_ok==TRUE,.(id,ctrl_adult_ac_cpm)]
parts <- tstrsplit(elements$id,"[:-]")
elements[,c("chrom","start","end"):=list(parts[[1]],as.integer(parts[[2]]),as.integer(parts[[3]]))]
elements[,width:=end-start]
stopifnot(all(elements$width>0L))
elements[,ac_density:=ctrl_adult_ac_cpm/(width/1000)]
elements[,ac_cpm_decile:=quantile_group(ctrl_adult_ac_cpm,10)]
elements[,ac_density_decile:=quantile_group(ac_density,10)]
elements[,ac_density_quintile:=quantile_group(ac_density,5)]
elements[,width_tertile:=c("narrow","mid","wide")[quantile_group(width,3)]]
print(head(excluded))
print(head(elements))
write_precise(excluded,file.path(out,"excluded_elements.tsv"))
write_precise(elements,file.path(out,"element_groups.tsv.gz"))
association <- elements[,.(n=.N,median_width_bp=median(width),
     rho_CPM=cor(width,ctrl_adult_ac_cpm,method="spearman"),
     rho_density=cor(width,ac_density,method="spearman"))]
print(association)
write_precise(association,file.path(out,"width_associations.tsv"))

# 28r05.2  Align every count by coordinate before selecting rows ----
# Body and ring count the right central base in an element and in its
# two outer 2 kb flanks. The three fragment groups are disjoint here.
read_element_counts <- function(s) {
  d <- fread(file.path(counts,paste0("elem_",s,".tsv.gz")))
  lost <- setdiff(eligible$id,d$id)
  extra <- setdiff(d$id,eligible$id)
  if (length(lost) || length(extra) || anyDuplicated(d$id) || any(d$srr!=s)) {
    print(list(missing=head(lost),added=head(extra),duplicated=head(d[duplicated(id)])))
    stop("Check ",s)
  }
  d <- d[match(elements$id,id)]
  d[,body_all:=body_sub+body_mono+body_di]
  d[,ring_all:=ring_sub+ring_mono+ring_di]
  d
}
per_library <- setNames(lapply(samples$srr,read_element_counts),samples$srr)
fields <- setdiff(names(per_library[[1L]]),c("id","srr"))
measurements <- lapply(fields,function(column) {
  vapply(per_library,function(x) x[[column]],integer(nrow(elements)))
})
names(measurements) <- fields
depth <- rbindlist(lapply(samples$srr,function(s) fread(file.path(counts,paste0("tot_",s,".tsv")))))
depth[,readable_all:=readable_total]
stopifnot(identical(depth$srr,samples$srr),
          all(depth$readable_sub+depth$readable_mono+depth$readable_di==depth$readable_all))
samples <- cbind(samples,depth[,!"srr"])
panel <- list(samples=samples,ids=elements$id,counts=measurements,elements=elements)
saveRDS(panel,file.path(out,"element_panel.rds"))

# 28r05.3  First inspect the sums for one comparison ----
# Sum across libraries in each genotype on a date, divide by total
# readable midpoints, then take the mutant-to-control ratio. Pooling
# gives high-count elements more influence than an average of log ratios.
one_element <- elements$id[1L]
print(pooled_shares(panel,one_element,marks["ub"]))
all_elements <- pooled_shares(panel,elements$id,marks["ub"])
print(all_elements)
by_date <- share_effect(panel,elements$id,marks["ub"])
print(by_date)
cat("Mean of four date-specific log2 ratios",mean(by_date),"\n")
write_precise(all_elements,file.path(out,"ubiquitin_pooled_shares.tsv"))
write_precise(samples,file.path(out,"assay_denominators.tsv"))
cat(nrow(elements),"retained and",nrow(excluded),"excluded. Saved counts to",out,"\n")
