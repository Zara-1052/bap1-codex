# 29_visibility/section_29v06_probe_visibility.R
# When the hard index loses a fragment, which part of it touched concealed sequence?
# Unit    one source spot among the 5,000 paired probe records
# Inputs  29v04 pair positions, 27f mask intervals, both FASTAs and 29w03 study windows
# Outputs 29_visibility/tables/ probe_contacts.tsv.gz, mask_probe_states.tsv, mask_probe_recovery.tsv and probe_counts.rds
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v06_probe_visibility.R

library(data.table)
setDTthreads(1L)
source("29_visibility/fragment_visibility.R")
panel <- fread(file.path(out,"mask_h3k27_libraries.tsv"))
key <- panel[1L,.(run=run_accession,label,stage,condition,rep)]
files <- unique(fread(file.path(out,"mask_h3k27_indices.tsv"))[,.(reference,index_path)])
fastas <- setNames(paste0(files$index_path,".fa"),files$reference)
pairs <- readRDS(file.path(out,"probe_pairs.rds"))
mask <- added_mask()
layout <- visibility_windows()

# 29v06.1  Follow both placements of one spot and identify the lost mates ----
# At least one reference must have a proper autosomal alignment
# with minimum mate MAPQ 30 for its position to enter the counts.
lab <- mapped_interval(pairs,"hard")
full <- mapped_interval(pairs,"full")
lost <- which(lab$outcome!=5L & full$outcome==5L)
stopifnot(length(lost)>0L)
example <- lost[1L]
print(pairs[example])
print(full[example])
obs <- paired_placements(pairs,mask)
print(obs$states[full=="autosome_high"])
print(obs$recovery[reference=="full"])
write_precise(cbind(obs$states,key),file.path(out,"mask_probe_states.tsv"))
write_precise(cbind(obs$recovery,key),file.path(out,"mask_probe_recovery.tsv"))

# 29v06.2  Compare both actual sequences across all eligible mate intervals ----
# A base can be hidden under a mate, inside an unsequenced gap,
# or outside the fragment. Both alignments can still pass when
# only a few bases of a mate overlap the mask.
compare_bases <- function(z,ref) {
  contact <- contact_class(z,mask)
  i <- which(z$outcome==5L)
  loc <- z[i]
  same_bases <- function(first,last) {
    ranges <- GenomicRanges::GRanges(paste0("chr",loc$ch),IRanges::IRanges(first+1L,last))
    a <- Rsamtools::scanFa(fastas[["hard"]],param=ranges)
    b <- Rsamtools::scanFa(fastas[["full"]],param=ranges)
    a==b
  }
  first <- !same_bases(loc$first,loc$first+loc$len1)
  second <- !same_bases(loc$second,loc$second+loc$len2)
  hidden <- !same_bases(loc$left,loc$right)
  manual <- fifelse(first & second,"both_mates",fifelse(first|second,"one_mate",
                  fifelse(hidden,"gap_only","no_contact")))
  errors <- which(manual!=contact[i])
  if (length(errors)) stop("Mask mismatch at ",ref," spot ",pairs$spot[i[errors[1L]]])
  data.table(spot=pairs$spot[i],reference=ref,ch=loc$ch,first,second,hidden,contact=manual)
}
direct <- rbind(compare_bases(lab,"hard"),compare_bases(full,"full"))
print(direct[spot==pairs$spot[example]])
write_precise(direct,file.path(out,"probe_contacts.tsv.gz"))

# 29v06.3  Check interval edges and the decomposition into lost, moved and shared hits ----
result <- interval_totals(obs$hits,layout)
print(colSums(result$counts))
saveRDS(result,file.path(out,"probe_counts.rds"))
cat("Saved",nrow(direct),"direct sequence comparisons and",result$checks,"window tests in",out,"\n")
