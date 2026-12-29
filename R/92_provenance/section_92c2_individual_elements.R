# 92_provenance/section_92c2_individual_elements.R
# Does a small change in the mean imply agreement element by element?
# Unit  adult H3K27ac element, then one of five split-defined response groups
# Inputs  92b2 repeated counts and depths, 92c split summaries
# Outputs  92_provenance/tables/time/{element_comparison,element_agreement,
#          comparison_pair_min}.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92c2_individual_elements.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/temporal_effects.R")
out <- "92_provenance/tables/time"
recounts <- readRDS(file.path(out,"recounts.rds"))
summary <- fread(file.path(out,"summary.tsv"))
fields <- c("p12_ub","p12_ac","ctrl_dev_ub","ctrl_dev_ac","adult_ub","adult_ac")

# 92c2.1  Recreate the population before imposing the adult depth floor ----
# The first release required positive TLEN. The independent complete
# recount used the lower MAPQ of the two mates. Leave all adult values
# unchanged between releases, including controls used for developmental change.
site_effects <- function(record) {
    meta <- record$metadata
    counts <- record$counts
    stopifnot(identical(meta$name,colnames(counts)))
    ub <- select_libraries(meta,"ub","adult")
    ac <- select_libraries(meta,"ac","adult")
    cpm <- sweep(counts+.5,2,meta$readable_total,"/")*1e6
    data.table(id=rownames(counts),
       adult_ub=genotype_effect(cpm,meta,ub),adult_ac=genotype_effect(cpm,meta,ac),
       p12_ub=genotype_effect(cpm,meta,select_libraries(meta,"ub","P12")),
       p12_ac=genotype_effect(cpm,meta,select_libraries(meta,"ac","P12")),
       ctrl_dev_ub=normal_development(cpm,meta,"ub"),ctrl_dev_ac=normal_development(cpm,meta,"ac"),
       ctrl_adult_ub_cpm=rowMeans(cpm[,select_libraries(meta,"ub","adult",genotype="ctrl")]),
       ctrl_adult_ac_cpm=rowMeans(cpm[,select_libraries(meta,"ac","adult",genotype="ctrl")]),
       base_ok=rowSums(counts[,ub])>=60L & rowSums(counts[,ac])>=60L)
}
initial <- site_effects(recounts$half)
complete <- site_effects(recounts$pair_min)
stopifnot(identical(initial$id,complete$id),identical(initial$base_ok,complete$base_ok))
by_site <- rbind(initial[,release:="half"],complete[,release:="pair_min"])
write_precise(by_site,file.path(out,"element_comparison.tsv.gz"))

# 92c2.2  Contrast the entire set with the eligible adult population -------
# A high correlation across sites does not guarantee invariant signs near
# zero. Keep the mean change in the complete-minus-earlier direction.
agreement <- rbindlist(lapply(fields,function(label) {
    early <- initial[[label]]
    full <- complete[[label]]
    definitions <- list(all=seq_along(early),eligible=which(initial$base_ok))
    rbindlist(lapply(definitions,function(i) data.table(quantity=label,n=length(i),
            r=cor(early[i],full[i]),difference=mean(full[i]-early[i]),
            sign_changes=sum(sign(full[i])!=sign(early[i])))),idcol="sites")
}))
print(agreement)
write_precise(agreement,file.path(out,"element_agreement.tsv"))

# 92c2.3  Compare the five group estimates using all adult controls -------
# This comparison uses the original control age contrast. The separate
# 92c sensitivity excludes the selecting adult dates.
terms <- c("n","adult_ub_heldout","adult_ac_heldout","p12_ub","p12_ac","ctrl_dev_ub","ctrl_dev_ac")
wide <- melt(summary[version %in% c("half","pair_min")],id.vars=c("version","group"),
             measure.vars=terms,variable.name="quantity")
shift <- dcast(wide,group+quantity~version,value.var="value")
shift[,difference:=pair_min-half]
print(shift[group=="canonical_ubUp_acDown"])
write_precise(shift,file.path(out,"comparison_pair_min.tsv"))
cat("Saved paired element and group comparisons under",out,"\n")
