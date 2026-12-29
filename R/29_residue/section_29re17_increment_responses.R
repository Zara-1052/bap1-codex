# 29_residue/section_29re17_increment_responses.R
# Which third criterion adds information about adult expression after matching two-mark genes?
# Unit    an RNA library effect under a complete 144-assignment comparison
# Inputs  29re16 supported pooled weights, 29re07 RNA counts and 29re08 gene annotations
# Outputs 29_residue/tables/ residue_increment_effects.tsv, residue_increment_samples.tsv.gz and residue_increment_events.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re17_increment_responses.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_rotations.R")
out <- residue_root
d <- selected_gene("initial")
rna <- readRDS(file.path(out,"rna_observations.rds"))
prefix <- file.path(out,"residue_increment_")
weights <- fread(paste0(prefix,"weights.tsv.gz"))
support <- fread(paste0(prefix,"support.tsv"))
endpoints <- c("adult_genotype_down","adult_genotype_up","early_genotype_down","genotype_age_interaction_down")
draws <- chromosome_draws(d$chrom)
fields <- c("criterion","method")

# 29re17.1  Diagnose exclusions before estimating a pooled effect ----
# An unconfirmed mark can mean the opposite response or a
# measurement that does not settle its direction. No missing
# adjusted comparison is replaced by the unadjusted result.
print(support[available<planned,.(criterion,method,available,planned)])
stopifnot(nrow(weights)==sum(support$available==support$planned)*nrow(d))
group <- split(weights,by=fields)
transcripts <- events <- list()
for (label in names(group)) {
  z <- group[[label]]
  tag <- z[1L,..fields]
  stopifnot(identical(z$id10,d$id10),identical(z$landmark,rna$landmark))
  w <- as.matrix(z[,.(higher,comparison)])
  transcripts[[label]] <- gene_rna(d,rna$meta,rna$raw,rna$prior,w,draws,tag)
  for (endpoint in endpoints) {
    stats <- weighted_event(d,w,d[[endpoint]],cbind(tag,event=endpoint),draws)
    events[[length(events)+1L]] <- stats$results
  }
}

# 29re17.2  Contrast the reserved adult observations and inspect the interval ----
# The direction is three confirmed marks minus the two-mark
# comparison. The interaction subtracts the P11–P12 difference
# from the adult difference.
effects <- rbindlist(lapply(transcripts,"[[","effects"))
print(effects[library_set=="held" & arm=="difference" & age=="adult",
       .(criterion,method,estimate,low,high,chr_low,chr_high)])
write_precise(effects,paste0(prefix,"effects.tsv"))
write_precise(rbindlist(lapply(transcripts,"[[","individual")),paste0(prefix,"samples.tsv.gz"))
write_precise(rbindlist(events),paste0(prefix,"events.tsv"))
cat("Saved",length(group),"supported models for",nrow(d),"genes in",out,"\n")
