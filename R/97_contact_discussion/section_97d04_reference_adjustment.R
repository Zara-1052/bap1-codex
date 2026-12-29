# 97_contact_discussion/section_97d04_reference_adjustment.R
# Does local chromatin explain the same correlations as normal RNA?
# HTML 20. Unit is an equidistant triplet with a complete reference panel.
# Inputs are the 38n2 control maps and 38p4 chromosome-held-out residuals.
# Outputs in 97_contact_discussion/tables are reference_triplets.tsv.gz,
# reference_effects.tsv and reference_omissions.tsv.gz.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d04_reference_adjustment.R

source("38_gene_contacts/ordered_partners.R")
source("38_gene_contacts/contact_statistics.R")
tables <- "97_contact_discussion/tables"
input <- "38_gene_contacts/tables"
maps <- readRDS(file.path(input,"triples.rds"))
control <- readRDS(file.path(input,"synthesis/control_coordinates.rds"))
residuals <- readRDS(file.path(input,"reference_residuals.rds"))
model_inputs <- readRDS(file.path(input,"adjustments/external_models.rds"))
models <- c("raw","P12","granule","acetyl","external","external_only")
marks <- c("F","T")

# 1. Require strong preference in the P13 control maps only. A complete
# observation needs reference measurements in all three bins. Keep
# excluded triplets so the reader can locate each changed denominator.
scores <- map_totals(maps,"P13","ctrl")
strong <- which(scores$other>1.5*scores$same)
index <- control$index[strong, ]
triplets <- copy(control$triplets[strong])
for(arm in c("center","same","other")) {
  i <- index[,arm]
  stopifnot(all(residuals$chrom[i]==triplets$chrom),all(residuals$start[i]==triplets[[arm]]*5000))
  set(triplets,j=paste0(arm,"_measured"),value=model_inputs$measured[i])
}
triplets[,complete:=center_measured & same_measured & other_measured]
print(triplets[,.(rows=.N,genes=uniqueN(focal)),by=complete])
print(head(triplets[complete==FALSE]))
write_precise(triplets,file.path(tables,"reference_triplets.tsv.gz"))
keep <- which(triplets$complete)
index <- index[keep, ]
chosen <- triplets[keep]
weight <- focal_weights(chosen$focal)
chr <- as.integer(sub("chr","",chosen$chrom))
stopifnot(setequal(chr,1:19))
print(model_inputs$terms[c("P12","granule","acetyl","external")])

# 2. The 38p4 model predicted adult DNA changes from the other
# chromosomes, one response per unique 5 kb bin and batch. Reusing a
# bin in multiple triplets changes its role only in the correlation.
# Keep full-data ranks while omitting complete chromosomes.
partner_gap <- function(model,mark) {
  fields <- paste0(model,"_",mark,1:2)
  predicted_error <- as.matrix(residuals[,..fields])
  z <- array(predicted_error[as.vector(index), ],c(nrow(index),3L,2L))
  stopifnot(all(is.finite(z)))
  first <- cbind(z[,1,1],z[,2,2],z[,3,2])
  second <- cbind(z[,1,2],z[,2,1],z[,3,1])
  gaps <- function(v) {
    ranks <- apply(v,2,weighted_midrank,w=weight)
    contact_correlation(ranks,chr,weight)[,"gap"]
  }
  (gaps(first)+gaps(second))/2
}
print(genomic_interval(partner_gap("raw","F")))

# 3. Subtract the two gaps for every omission. A model that captures a
# common gene component can reduce the first correlation term without
# revealing the biological origin of that component.
effects <- omissions <- list()
for(name in models) {
  share <- partner_gap(name,"F")
  total <- partner_gap(name,"T")
  trials <- cbind(F=share,T=total,"F-T"=share-total)
  limits <- apply(trials,2,genomic_interval)
  effects[[name]] <- data.table(model=name,target=colnames(trials),rows=nrow(chosen),
     genes=uniqueN(chosen$focal),value=limits[1, ],lo=limits[2, ],hi=limits[3, ])
  omissions[[name]] <- data.table(model=name,omit=0:19,trials)
}
summary <- rbindlist(effects)
print(summary[target=="F-T"])
write_precise(summary,file.path(tables,"reference_effects.tsv"))
write_precise(rbindlist(omissions),file.path(tables,"reference_omissions.tsv.gz"))
cat("Saved the common-reference comparison in",tables,"\n")
