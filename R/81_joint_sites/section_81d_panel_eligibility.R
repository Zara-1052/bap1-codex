# 81_joint_sites/section_81d_panel_eligibility.R
# Which anchors allow changes in CpG chemistry and protected CAC to be compared?
# Unit: one stable interval row and, for a matched study, one control-pool assignment.
# Inputs: 80b centers, 81c DNA profiles, 79b weights, 59j raw matches and 44l RING1B groups.
# Outputs: 81_joint_sites/selected/{weights,panel,support,dna_<zone>}.rds and
# 81_joint_sites/tables/{mask_sizes,weight_support}.tsv
# Working directory: research/R
# Rscript 81_joint_sites/section_81d_panel_eligibility.R

suppressPackageStartupMessages(library(dplyr))
source("81_joint_sites/selected_panel.R")
source("shared/decimal_input.R")
dir.create(panel_root,showWarnings=FALSE)
regions <- region_key()
windows <- filter(regions,panel=="window")
original_path <- "79_same_sites/regions/windows.tsv.gz"
raw_path <- "59_masking/tables/rematch_ub_6_windows.rds"
ring_path <- "44_valleys/tables/chromatin_per_peak.rds"
assignments <- transfer_map()
stopifnot(!anyDuplicated(windows$ref),!anyDuplicated(regions$row))

# 1. Retain the eight original positive-weight columns. Use the same
# text decoder at this handoff as the spatial study. No column of
# averaged weights is used for a genotype effect.
original <- tsv_decimal(original_path)
first <- assignments$column[1]
show <- original[original[[first]]>0,c("site","group","chrom","start",first)]
print(head(show))
print(assignments[1, ])
matched <- lapply(assignments$column,function(key) {
  z <- original[original[[key]]>0,c("group","site","chrom","start",key)]
  z$assignment <- key
  z$weight <- z[[key]]
  link_windows(z,"original",windows)
})

# 2. The H2AK119ub read-defined comparison applies a different match.
# Keep the same site keys and use the read-only screen without a peak criterion.
raw <- readRDS(raw_path) %>% filter(scenario=="read_only") %>%
       mutate(assignment=paste0("w",early,adult,test_sex),group=arm)
read_based <- link_windows(raw,"raw_U",windows)

# 3. Each RING1B summit has equal weight within its group and screen.
# A screen has the same summit set for the two held-out sexes. The
# identifiers below are source peak numbers, not the 500 bp site IDs.
ring <- readRDS(ring_path) %>% select(ref=row,center,chrom,group,early,late)
lookup <- filter(regions,panel=="ring") %>% select(ref,center,chrom,row)
missing <- anti_join(ring,lookup,by=c("ref","center","chrom"))
if (nrow(missing)) stop("Unmatched RING1B peak ",missing$ref[1])
summits <- inner_join(ring,lookup,by=c("ref","center","chrom"),relationship="many-to-one")
ring_sets <- lapply(c("F","M"),function(sex) {
  summits %>% mutate(assignment=paste0("w",early,late,sex),comparison="ring") %>%
    group_by(group,assignment) %>% mutate(weight=1/n()) %>% ungroup() %>%
    select(row,comparison,assignment,group,weight)
})
weights <- bind_rows(bind_rows(matched),read_based,bind_rows(ring_sets))
stopifnot(!anyDuplicated(weights[c("row","comparison","assignment","group")]),
          !anyNA(weights),all(weights$weight>0),all(weights$assignment %in% assignments$column))
mass <- weights %>% group_by(comparison,assignment,group) %>% summarise(total=sum(weight),.groups="drop")
stopifnot(max(abs(mass$total-1))<1e-7)
print(weights %>% group_by(comparison,group) %>% summarise(rows=n_distinct(row),.groups="drop"))

# 4. Retain every acetylation element, including ones excluded by the
# next filters. Only nominated windows and RING1B summits are needed.
panel <- filter(regions,panel=="element" | row %in% weights$row)
stopifnot(!is.unsorted(panel$row,strictly=TRUE))
print(count(panel,panel))
saveRDS(weights,file.path(panel_root,"weights.rds"))
saveRDS(panel,file.path(panel_root,"panel.rds"))
counts <- list()
for (zone in all_bands) {
  full <- readRDS(file.path(joint_root,"zones",paste0(zone,".rds")))
  x <- full[panel$row+1L, ]
  stopifnot(identical(x$row,panel$row))
  if (zone=="core") {
    window <- panel$panel=="window"
    stopifnot(all(x$nCG[window]==panel$n[window]))
  }
  counts[[zone]] <- x[c("nCG","nCAC","nCC","nCTC","nother_CA","nCG5","width","readable","readCG")]
  rownames(x) <- NULL
  saveRDS(x,file.path(panel_root,paste0("dna_",zone,".rds")))
}

# 5. Every main band needs a measured CpG and all four CH contexts.
# The wider analysis requires those same contexts through ±25 kb. The
# full-peak variant can instead ask only for a single measured CpG.
element <- panel$panel=="element"
main_ok <- joint_coverage(counts,main_bands)
wide_ok <- joint_coverage(counts,all_bands)
main <- element & panel$clean & panel$n_atac>0 & main_ok
strict <- with(counts$core,nCG5>=3 & nCAC>=5 & readable>=400)
masks <- data.frame(row=panel$row,main,distal=main & panel$distal,promoter=main & panel$prom,
  single=main & panel$n_atac==1L,one_peak=main & panel$active25==1L,strict=main & strict,
  full=element & panel$full_clean & joint_coverage(counts,"full"),
  any=element & panel$full_clean & counts$full$nCG>0,
  multi=main & wide_ok & panel$far_clean,windows=!element & panel$clean & main_ok,
  chosen=!element & panel$clean,profiles=!element & panel$far_clean & wide_ok)
stopifnot(!anyNA(masks))
sizes <- data.frame(mask=names(masks)[-1],rows=colSums(masks[-1]))
print(sizes)
print(panel[masks$chosen & !masks$windows,c("row","chrom","start","end","panel")])
included <- weights %>% left_join(select(masks,row,windows,chosen,profiles),by="row",relationship="many-to-one") %>%
   group_by(comparison,group) %>%
   summarise(sites=n_distinct(row),across(c(windows,chosen,profiles),mean),.groups="drop")
print(included)
saveRDS(masks,file.path(panel_root,"support.rds"))
write_precise(sizes,file.path(joint_tables,"mask_sizes.tsv"))
write_precise(included,file.path(joint_tables,"weight_support.tsv"))
cat(nrow(panel),"rows saved with ten measured profiles under",panel_root,"\n")
