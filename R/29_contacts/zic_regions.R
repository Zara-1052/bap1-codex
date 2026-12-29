# 29_contacts/zic_regions.R
# Shared named chromosome 9 intervals for contact partners, summits,
# public regulatory features and gene bodies. The original selection
# followed the observed responses at two H2AK119ub gain sites.
source("29_polycomb/anchor_regions.R")
zic_root <- "29_contacts/tables"
zic_chr <- "chr9"
limits <- c(90200000L,92100000L)
genes_zic <- c("Zic1","Zic4","Gm29478","Gm28703","Gm31409","Gm28652","A730094K22Rik")
models <- fread(file.path(zic_root,"zic_region_genes.tsv"),na.strings="NA")
gene_regions <- models[match(genes_zic,name)]
p7_regions <- fread(file.path(zic_root,"zic_regions_p7.tsv"))
stopifnot(identical(gene_regions$name,genes_zic))
centers <- c(PeakA=91405758L,PeakB=91409943L,ABC_90693=90693310L,PIF_91548=91548721L,
             setNames(gene_regions$tss,genes_zic),Zic4_alt=91368366L)
# The original interval choices are exploratory. The three additional
# regions represent the reporter pair, an independent ABC interval,
# and the combined two-summit neighborhood.
extra_regions <- data.table(region=c("Reporters","ABC_interval","New_pair"),
                            start=c(90691147L,90693060L,91403758L),
                            end=c(90695995L,90693560L,91411944L))
local_rows <- function(x) x[chrom==zic_chr & start<limits[2] & end>limits[1]]
