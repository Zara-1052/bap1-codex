# 65_histones/06_development/section_65y3_link_coverage.R
# Which measured developmental regions also had an adult genotype test?
# Unit    One developmental parent and its possible adult overlap.
# Inputs  65y sites and libraries, 65y2 counts, 65t2 partners and 65t5 labels.
# Outputs 65_histones/06_development/tables/{counts.tsv.gz,paired.tsv.gz,
#         overlaps.tsv,midpoint_checks.tsv.gz}.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65y3_link_coverage.R

source("shared/precision.R")
out <- "65_histones/06_development/tables"
folder <- "65_histones/04_overlap/tables"
sites <- read.delim(file.path(out,"sites.tsv.gz"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
links <- readRDS(file.path(folder,"links.rds"))
data.table::setDTthreads(1L)

# 1. Bind all 18 columns by sample ID before separating full and
# summit measurements. The 12 lab-reference denominators must be the
# measured unique counts, regardless of overlap with any peak.
counts <- sites
probes <- list()
for (i in seq_len(nrow(libraries))) {
  name <- libraries$sample[i]
  x <- readRDS(file.path(out,"counts",paste0(name,".rds")))
  stopifnot(x$sample==name,sum(x$depth)==libraries$unique[i],length(x$positions)==nrow(sites))
  counts[[name]] <- x$positions
  probes[[name]] <- data.frame(sample=name,x$probes)
}
print(head(counts[c("dev_id","region","group","state",libraries$sample[1:4])]))
write_precise(counts,file.path(out,"counts.tsv.gz"))
write_precise(do.call(rbind,probes),file.path(out,"midpoint_checks.tsv.gz"))

# 2. One row per full developmental peak. Use the independent
# reciprocal assignment in 65t2. Carry the adult opportunity and
# control context to both geometries by developmental row ID.
genotype <- links$tables$development_full_Dev_GenoLate
full <- subset(sites,region=="full")
stopifnot(identical(genotype$row,full$dev_id),identical(genotype$chrom,full$chrom),
   identical(genotype$start,full$start),identical(genotype$end,full$end),
   identical(genotype$label,full$group),!anyDuplicated(genotype$row))
paired <- data.frame(dev_id=full$dev_id,group=full$group,state=full$state,
      adult_any=genotype$measured,adult_paired=genotype$paired,
      pair_id=genotype$partner_row,pair_label=genotype$partner_label,pair_logFC=genotype$partner_Fold)
print(with(paired,table(group,adult_any,adult_paired)))
write_precise(paired,file.path(out,"paired.tsv.gz"))

# 3. Recount every combination of primary overlap, sign and eligible
# population by a 2 by 2 table. The independent interval engine and
# partner checks are kept separately from these outcomes.
recount <- function(d,chosen,response,population) {
  selected <- d$label==chosen
  keep <- switch(population,all=rep(TRUE,nrow(d)),target=d$measured,reciprocal=d$paired)
  hit <- if (population=="reciprocal") d$paired & d$partner_label==response else d[[response]]>0L
  table <- table(factor(selected[keep],levels=c(TRUE,FALSE)),factor(hit[keep],levels=c(TRUE,FALSE)))
  corrected <- log2(table+.5)
  data.frame(d[1,c("series","geometry","query","target")],population,direction=chosen,response,
    hits=table[1,1],n=sum(table[1,]),ref_hits=table[2,1],ref_n=sum(table[2,]),
    log2OR=corrected[1,1]+corrected[2,2]-corrected[1,2]-corrected[2,1])
}
grid <- expand.grid(direction=c("up","dn"),population=c("all","target","reciprocal"),
                    response=c("up","dn"),stringsAsFactors=FALSE)
rows <- lapply(links$tables[links$primary],function(d)
  do.call(rbind,lapply(seq_len(nrow(grid)),function(i)
    recount(d,grid$direction[i],grid$response[i],grid$population[i]))))
summary <- do.call(rbind,rows)
write_precise(summary,file.path(out,"overlaps.tsv"))
cat("Saved",nrow(paired),"developmental assignments and",nrow(summary),"overlap counts in",out,"\n")
