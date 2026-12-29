# 29_visibility/section_29v04_same_mates.R
# Does changing only the sequence mask alter how these same 5,000 pairs map?
# Unit    one filtered adult H3K27me3 spot across two references
# Inputs  the retained SRR37101551 probe mates, 04b contigs, 29v02 index paths and 29v03 block ranges
# Outputs 29_visibility/tables/ probe_positions.rds, probe_pairs.rds and probe_parser.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v04_same_mates.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("29_visibility/map_same_mates.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pilot <- file.path(work,"scratch/polycomb/mask_pairs/pilot")
mates <- file.path(pilot,paste0("mate",1:2,".fq"))
mapper <- file.path(work,"environments/mariner_env/bin/bowtie2")
out <- "29_visibility/tables"
run_id <- fread(file.path(out,"mask_h3k27_libraries.tsv"))$run_accession[1L]
intervals <- fread(file.path(out,"ranges.tsv"))[run==run_id]
indices <- unique(fread(file.path(out,"mask_h3k27_indices.tsv"))[,.(reference,index_path)])
contigs <- fread("04_reference/tables/index_sequences.tsv")[index=="lab"]
n <- 5000L
split <- 1732L

# 29v04.1  Start from the actual retained filtered mate files ----
# This probe uses the first 5,000 retained spots. Unmapped
# pairs stay in the denominator. The hard reference conceals
# additional sequence, so it can lose alignable fragments.
hard <- align_spots(mapper,mates,indices[reference=="hard",index_path],contigs,0L,n)
full <- align_spots(mapper,mates,indices[reference=="full",index_path],contigs,0L,n)
stopifnot(all(hard$spot==full$spot))
pairs <- join_mappings(hard,full,intervals)
stopifnot(all(pairs$stratum==0L))
print(pairs[hard_state!=3L & full_state==3L][1:3])
print(table(hard=mask_states[hard$state+1L],full=mask_states[full$state+1L]))

# 29v04.2  Verify the split choice independently on both references ----
# Neither offsets nor partition sizes may change a spot assignment.
# The separate verification also compares the original binary streams.
probe <- list(hard=hard,full=full)
counts <- list()
for (ref in mask_labels) {
  path <- indices[reference==ref,index_path]
  first <- align_spots(mapper,mates,path,contigs,0L,split)
  second <- align_spots(mapper,mates,path,contigs,split,n-split)
  z <- probe[[ref]]
  combined <- rbind(first,second)
  for (field in names(z)) if (!identical(combined[[field]],z[[field]]))
     stop("Split alignment changed ",ref," ",field," spot ",z$spot[which(combined[[field]]!=z[[field]])[1L]])
  counts[[ref]] <- cbind(data.table(reference=ref,run=run_id,pairs=nrow(z),split=nrow(combined),
             mate1=mask_hash(mates[1L]),mate2=mask_hash(mates[2L])),
             as.data.table(as.list(mapping_counts(z))),tlen_disagree=sum(z$tlen_disagree))
}
summary <- rbindlist(counts)
print(summary[,.(reference,pairs,proper,auto,high,tlen_disagree)])
write_precise(summary,file.path(out,"probe_parser.tsv"))
saveRDS(probe,file.path(out,"probe_positions.rds"))
saveRDS(pairs,file.path(out,"probe_pairs.rds"))
cat("Saved the paired probe and both independent split checks in",out,"\n")
