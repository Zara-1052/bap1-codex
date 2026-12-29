# 29_gene_links/section_29g05_local_and_broad.R
# Can the genomic neighborhood and the local K36 change be measured on separate windows?
# Unit    one summit and either paired flanks or disjoint gene-interior tiles
# Inputs  29g01 single-gene links, 29b3 flank and 29b9 interior profiles, 29l0 regional RNA
# Outputs 29_gene_links/tables/ scale-specific observations, explicit eligibility and analysis matrices
# From research/R in mariner_env run
# Rscript 29_gene_links/section_29g05_local_and_broad.R

library(data.table)
setDTthreads(1L)
source("29_gene_links/regional_context.R")
out <- link_root
scopes <- c("training","holdout","all")
flanks <- flank_table(use="all",fields=regional_fields)
interior <- readRDS("29_polycomb/tables/interior/interior.rds")
stopifnot(!anyDuplicated(interior,by=c("definition","ensembl")))

# 29g05.1  Compare each summit with either a local background or a gene body ----
# The original neighborhood comprises tiles 11–50 kb away from the
# summit tile on each side. For gene backgrounds take the active-gene
# representative after applying any strict window restriction.
assemble_regions <- function(scope,method) {
  if (method=="neighborhood") {
    x <- matching_population(scope)
    background <- flanks[match(x$landmark,landmark)]
    stopifnot(identical(x$landmark,background$landmark),all(background$adequate))
    rna <- k36_panels(x)$rna
    x[,rna_start:=ordered_mean(rna[,rna_fit])]
    x[,rna_outcome:=ordered_mean(rna[,rna_held+7L]-rna[,rna_held])]
    x[,rna_check:=rna_cov_change]
    available <- rep(TRUE,nrow(x))
  } else {
    links <- linked_sites(scope)
    if (method=="inside") links <- links[strict_inside==TRUE]
    x <- representative_sites(links,"active")
    source <- if (method=="distant") "distant" else "disjoint"
    raw <- interior[definition==source]
    background <- raw[match(x$ensembl,ensembl)]
    available <- !is.na(background$tiles) & background$tiles>=5L & background$ncg>=10L
    stopifnot(all(x$chrom[available]==background$chrom[available]))
    x[,rna_start:=wb_start]
    x[,rna_outcome:=wb_test_d]
    x[,rna_check:=te_d]
  }
  decisions <- x[,.(landmark,chrom,center)]
  decisions[,sufficient_background:=available]
  x <- x[available]
  signals <- background[available,regional_fields,with=FALSE]
  setnames(signals,paste0("b_",regional_fields))
  d <- cbind(x,signals)
  stopifnot(!anyDuplicated(names(d)))

  # Keep the single-precision subtraction of the two stored regional
  # means for descriptive outcomes. Predictors in 29g06 instead use
  # differences within each individual pair before averaging.
  for (mark in c(me3="me3",k36="k36me2",k363="k36me3",ac="ac",z="z")) {
    name <- switch(mark,k36me2="k36",k36me3="k363",mark)
    field <- paste0(mark,"_d")
    d[,(paste0("focal_",name)):=float32(d[[field]]-d[[paste0("b_",field)]])]
  }
  required <- unique(c(base_context,extended_context,outcomes,"rna_start","rna_check"))
  observed <- complete.cases(d[,..required])
  decisions[,retained:=landmark %in% d$landmark[observed]]
  keep <- unique(c("row","landmark","chrom","center","rna_start","rna_outcome","rna_check",changes,
           paste0("b_",regional_fields),"focal_me3","focal_k36","focal_k363","focal_ac","focal_z",required))
  if (method!="neighborhood") keep <- c(keep,"name","ensembl","gene_bp","pos","loglength")
  list(sites=d[observed,keep,with=FALSE],decisions=decisions)
}

# 29g05.2  Preserve the sample exclusions and regional sample-level signals ----
# Each definition is fitted separately. The amount of missing
# background controls the gene eligibility before model adjustment.
for (scope in scopes) {
  results <- setNames(lapply(definitions,function(method)assemble_regions(scope,method)),definitions)
  populations <- lapply(results,"[[","sites")
  decisions <- rbindlist(lapply(results,"[[","decisions"),idcol="definition")
  print(decisions[,.(candidates=.N,enough_tiles=sum(sufficient_background),modeled=sum(retained)),by=definition])
  fields <- c("landmark","chrom","center","rna_start","rna_outcome","rna_check",changes,paste0("b_",changes),
           "focal_me3","focal_k36","focal_k363","focal_ac","focal_z","Fold","name","ensembl","gene_bp","pos")
  report <- rbindlist(lapply(populations,function(x)x[,intersect(fields,names(x)),with=FALSE]),
                      fill=TRUE,idcol="definition")
  prefix <- file.path(out,paste0("scales_",scope))
  write_precise(report,paste0(prefix,"_observations.tsv.gz"))
  write_precise(decisions,paste0(prefix,"_eligibility.tsv.gz"))
  saveRDS(populations,paste0(prefix,"_populations.rds"))
}
cat("Saved four regional definitions for each chromosome set under",out,"\n")
