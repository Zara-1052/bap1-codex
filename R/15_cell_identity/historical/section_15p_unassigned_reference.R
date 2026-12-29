# 15_cell_identity/historical/section_15p_unassigned_reference.R
# Historical comparison. What happens if nuclei without a cell-type label leave the denominator?
# Unit    One gene at one Sepp age and one gene ranked for a UBC marker panel
# Inputs  15a Sepp group counts, 15e bulk eligibility and unique M10 gene keys
# Outputs 15_cell_identity/historical/{unassigned_groups,focus_denominators,marker_ranks,
#         sepp_rank_switches,panel_membership_counts}.tsv or .tsv.gz
# From research/R in cleave run   Rscript 15_cell_identity/historical/section_15p_unassigned_reference.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "15_cell_identity/tables"
out <- "15_cell_identity/historical"
groups <- read.delim(file.path(tables,"sepp_groups.tsv"),na.strings="")
counts <- read.delim(file.path(tables,"sepp_umi.tsv.gz"),check.names=FALSE,na.strings="")
bulk <- read.delim(file.path(tables,"gene_context.tsv.gz"),check.names=FALSE,na.strings="")
focus <- c("Eomes","Hcrtr2","Dnmt1","Bap1","Trpc3","Plcb4","Calb2","Gabra6","Slc2a3","Zic1",
           "Galntl6","Gprin3","Rasgrf1","Grm1","Grm2","Chrm3","Kirrel3","Lmx1a")
periods <- list(postnatal=c("P0","P4","P7","P14"),later=c("P4","P7","P14"))
types <- c("UBC_Hcrtr2","UBC_Trpc3","UBC_diff","UBC")
panel_size <- 20L

# 15p.1  Distinguish the exported text label from a missing count
# The original default reader converted "nan" to missing. Grouping
# then lost these rows, although their batch, age and UMIs are known.
stopifnot(!anyNA(groups$group),!anyDuplicated(groups$sample),!anyDuplicated(counts$gid),
          identical(names(counts)[-(1:2)],groups$sample))
umi <- as.matrix(counts[groups$sample])
stopifnot(all(colSums(umi)==groups$n_counts))
groups$unassigned <- groups$group=="nan"
groups$earlier <- !groups$unassigned
groups$corrected <- TRUE
print(filter(groups,unassigned))
write_precise(groups,file.path(out,"unassigned_groups.tsv"))
cat(sum(groups$n_nuclei[groups$unassigned]),"unassigned nuclei and",
    sum(groups$n_counts[groups$unassigned]),"UMIs in the corrected totals\n")

# 15p.2  Keep the UBC numerator fixed and examine the denominator by age
# The separate GC/UBC class is retained in both total counts. Neither
# category of unclear identity contributes to the UBC-only numerator.
index <- which(counts$symbol %in% focus)
age_counts <- function(age) {
  keep <- groups$stage==age
  total <- function(included) rowSums(umi[index,keep & included,drop=FALSE])
  result <- data.frame(stage=age,counts[index,c("gid","symbol")],
           earlier=total(groups$earlier),corrected=total(groups$corrected),
           unassigned=total(groups$unassigned),granule=total(groups$group=="GC"),
           ubc=total(startsWith(groups$group,"UBC_")))
  stopifnot(all(result$earlier+result$unassigned==result$corrected))
  result %>% mutate(
     ubc_percent_earlier=ifelse(earlier>0,100*ubc/earlier,NA_real_),
     ubc_percent_corrected=ifelse(corrected>0,100*ubc/corrected,NA_real_))
}
age_table <- bind_rows(lapply(sort(unique(groups$stage),method="radix"),age_counts))
print(filter(age_table,symbol=="Eomes"))
write_precise(age_table,file.path(out,"focus_denominators.tsv"))

# 15p.3  Rank the same candidates with and without unassigned UMIs
# Maintain the original order at an equal share. Rank separately
# among each subset's genes that pass the earlier bulk screen. Only
# the denominator changes when the unassigned nuclei return.
stopifnot(!anyDuplicated(bulk$gene_id_unversioned))
j <- match(counts$gid,bulk$gene_id_unversioned)
registry <- data.frame(counts[c("gid","symbol")],gene=bulk$gene[j],
   expressed=!is.na(j) & bulk$eligible[j],
   named=!is.na(j) & !bulk$gene[j] %in% c("Eomes","Hcrtr2"))
ranked <- function(period,type) {
  included <- groups$stage %in% periods[[period]]
  ubc <- if (type=="UBC") startsWith(groups$group,"UBC_") else groups$group==type
  totals <- function(status) rowSums(umi[,included & status,drop=FALSE])
  d <- data.frame(panel=paste("Sepp",period,type,sep="_"),registry,
    numerator=totals(ubc),denominator_earlier=totals(groups$earlier),
    denominator_corrected=totals(groups$corrected))
  d$eligible <- with(d,expressed & named & numerator>=4L)
  for (version in c("earlier","corrected")) {
    denominator <- d[[paste0("denominator_",version)]]
    share <- ifelse(denominator>0,d$numerator/denominator,NA_real_)
    eligible <- which(d$eligible)
    stopifnot(all(is.finite(share[eligible])),length(eligible)>=panel_size)
    positions <- eligible[order(-share[eligible],method="radix")]
    rank <- rep(NA_integer_,nrow(d))
    rank[positions] <- seq_along(positions)
    d[[paste0("share_",version)]] <- share
    d[[paste0("rank_",version)]] <- rank
    d[[version]] <- !is.na(rank) & rank<=panel_size
  }
  d
}
example <- ranked("postnatal","UBC_Hcrtr2")
print(filter(example,earlier!=corrected) %>% select(gene,numerator,denominator_earlier,
        denominator_corrected,rank_earlier,rank_corrected))
panels <- list()
for (period in names(periods)) for (type in types) {
  panels[[paste(period,type)]] <- ranked(period,type)
}
candidates <- bind_rows(panels)
selected <- filter(candidates,earlier | corrected)
counts_by_panel <- candidates %>% group_by(panel) %>%
  summarise(genes=n(),eligible_genes=sum(eligible),
    dropped=sum(earlier & !corrected),added=sum(corrected & !earlier),
    rank_shift=sum(earlier & corrected & rank_earlier!=rank_corrected),
    retained=sum(earlier & corrected),.groups="drop")
print(counts_by_panel)
write_precise(candidates,file.path(out,"marker_ranks.tsv.gz"))
write_precise(selected,file.path(out,"sepp_rank_switches.tsv"))
write_precise(counts_by_panel,file.path(out,"panel_membership_counts.tsv"))
cat("Saved earlier and corrected denominator choices in",out,"\n")
