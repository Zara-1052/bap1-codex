# 29_residue/section_29re20_original_tracks.R
# Which base-level chromatin measurements support the independently selected genes?
# Unit    one 4,001 bp interval read directly from a BigWig for a specific library
# Inputs  29re18 selected loci, 02 raw track identities and 29k02 K36 assignment key
# Outputs 29_residue/tables/ recount_tracks.tsv.gz and recount_other_sources.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re20_original_tracks.R

library(data.table)
setDTthreads(1L)
source("29_residue/recount_windows.R")
out <- recount_root
selected <- fread(file.path(out,"recount_genes.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
marks <- names(track_sizes)

# 29re20.1  Keep the complete six-pair K36 set ----
# Five control H3K27ac tracks have already been measured on
# the broad panel, while ATAC enters only for the controls.
# Verify the disputed sample as K36me2 replicate four in
# the sheet while retaining the older filename in the receipt.
roster <- reference_catalog[mark %in% marks & !(mark=="ac" & condition=="ctrl") &
                           !(mark=="atac" & condition=="mut")]
roster <- roster[order(match(mark,marks),condition,replicate)]
print(roster[,.N,by=.(mark,condition)])
print(track_labels[filename_conflict==TRUE,.(track,dba_id,filename_label,condition,rep)])
stopifnot(nrow(roster)==47L)
observed <- measure_tracks(roster,selected,workers)

# 29re20.2  Confirm that no biological column was silently repeated ----
# Every value is log2(1 + the mean base height), with the
# original binary32 storage of the mean before taking the log.
d <- cbind(selected,observed$signal)
stopifnot(!anyDuplicated(names(d)),all(is.finite(as.matrix(observed$signal))))
print(d[1:3,.(landmark,ac_ctrl_1,ac_mut_1,k36me2_mut_4,k36me3_mut_4)])
write_precise(d,file.path(out,"recount_tracks.tsv.gz"))
write_precise(observed$info,file.path(out,"recount_other_sources.tsv"))
cat("Saved direct values for",nrow(selected),"sites in",out,"\n")
