# 29_contacts/section_29z19_abc_partners.R
# How much of the Zic ABC numerator change comes from activity and how much from contact?
# Unit    an enhancer–gene link passing the historical score screen in either genotype
# Inputs  32o1 links and restored gene assignments, 29p02 gene starts and 29z03 P7 regions
# Outputs 29_contacts/tables/ zic_abc.tsv, zic_abc_by_region.tsv and per-link decomposition
# Working directory research/R
# Rscript 29_contacts/section_29z19_abc_partners.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_regions.R")
folder <- "32_promoters/tables/abc"
links <- readRDS(file.path(folder,"source.rds"))
restored <- fread(file.path(folder,"abc_restored_pairs.tsv.gz"),na.strings="NA")
keys <- c("chr","start","end","TargetGene")

# 29z19.1  Check both gene eligibility and positional overlap ----
# The historical ABC analysis selected pairs above threshold in at
# least one condition. 32o1 restores some missing promoter predictions.
# Join to the local list on both boundaries and the target gene.
fields <- names(links)[seq_len(match("has_hic_either",names(links)))]
selected <- links[TargetGene %in% genes_zic,..fields]
stopifnot(!anyDuplicated(selected,by=keys),!anyDuplicated(restored,by=keys))
position <- restored[selected,on=keys,which=TRUE]
values <- c("reinstated_condition","dABC_fixed","dAC_fixed")
links_here <- cbind(selected,restored[position,..values])
print(links_here[,.(n=.N,restored=sum(!is.na(reinstated_condition))),by=TargetGene])
# Named sites are single bases. The clusters can intersect a link
# anywhere along its width, even if no named base is covered.
labels <- vapply(seq_len(nrow(links_here)),function(i) {
  included <- links_here$chr[i]==zic_chr & links_here$start[i]<=centers & centers<links_here$end[i]
  if (any(included)) paste(names(centers)[included],collapse=",") else NA_character_
},"")
links_here[,named:=labels]
for (i in seq_len(nrow(p7_regions))) {
  cluster <- p7_regions[i]
  links_here[,(cluster$region):=chr==zic_chr & start<cluster$end & end>cluster$start]
}
write_precise(links_here,file.path(zic_root,"zic_abc.tsv"))

# 29z19.2  Decompose the change in activity times contact ----
# Average the two orders of replacing activity and contact by their
# mutant values. Each component is on the unnormalized product scale.
# The residual uses the exported rounded numerator for each genotype.
zic <- links_here[TargetGene %in% c("Zic1","Zic4")]
stopifnot(all(is.na(zic$reinstated_condition)),all(zic$activity_base_WT>0 & zic$activity_base_KO>0),
          max(abs(zic$ABC.Score_KO-zic$ABC.Score_WT-zic$delta_ABC))<=2e-6)
zic[,by_activity:=(activity_base_KO-activity_base_WT)*
            (hic_contact_pl_scaled_adj_KO+hic_contact_pl_scaled_adj_WT)/2]
zic[,by_contact:=(hic_contact_pl_scaled_adj_KO-hic_contact_pl_scaled_adj_WT)*
            (activity_base_KO+activity_base_WT)/2]
zic[,numerator_change:=ABC.Score.Numerator_KO-ABC.Score.Numerator_WT]
zic[,remainder:=numerator_change-by_activity-by_contact]
print(zic[named=="ABC_90693",.(TargetGene,start,end,delta_ABC,numerator_change,by_activity,by_contact)])
write_precise(zic,file.path(zic_root,"zic_abc_terms.tsv"))

# 29z19.3  Keep the 25 kb promoter and overall summaries separate ----
# The promoter and full sets overlap with cluster rows. Never sum
# these summaries as though they partitioned a gene's ABC denominator.
zic[,promoter_25kb:=distance<25000]
zic[,total:=!is.na(distance)]
groups <- c(p7_regions$region,"promoter_25kb","total")
rows <- list()
for (gene_name in c("Zic1","Zic4")) for (label in groups) {
  selected <- zic[TargetGene==gene_name & get(label)==TRUE]
  if (!nrow(selected)) next
  rows[[paste(gene_name,label)]] <- selected[,.(gene=gene_name,region=label,n=.N,
    ctrl=sum(ABC.Score_WT),mut=sum(ABC.Score_KO),diff=sum(delta_ABC),delta_numerator=sum(numerator_change),
    activity_component=sum(by_activity),contact_component=sum(by_contact),
    rounding=sum(numerator_change)-sum(by_activity)-sum(by_contact))]
}
summaries <- rbindlist(rows)
stopifnot(max(abs(summaries$rounding))<1e-3)
print(summaries)
write_precise(summaries,file.path(zic_root,"zic_abc_by_region.tsv"))
cat("Saved Zic contact and activity terms in",zic_root,"\n")
