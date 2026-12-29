# 29_residue/section_29re13_repeated_confirmation.R
# Which of the eight combinations recur after changing the library split?
# Unit    one gene under each of 144 disjoint marker selections
# Inputs  29re02 primary assay arrays and 29re07–08 location and RNA records
# Outputs 29_residue/tables/ residue_rotation_codes.tsv.gz, residue_rotation_combinations.tsv and rotation_panels.rds
# From research/R in mariner_env run
# Rscript 29_residue/section_29re13_repeated_confirmation.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_rotations.R")
out <- residue_root
d <- selected_gene("initial")
observed <- readRDS(file.path(out,"marker_arrays.rds"))
rna <- readRDS(file.path(out,"rna_observations.rds"))
index <- match(d$landmark,observed$sites$landmark)
stopifnot(!anyNA(index),!anyDuplicated(index),all(d$center==observed$sites$center[index]),
       identical(d$landmark,rna$landmark))

# 29re13.1  Score the three conditions independently ----
# Code 7 requires the decline in me1, decline in K36me3 and
# rise in K36me2 in both sets. Code 6 misses only the rise.
# Lack of confirmation can mean an opposite response, a single
# positive half or neither. Keep these possibilities separate.
first <- confirmed_marks(observed,observed$plans[[1L]],index)
stopifnot(identical(first$code==7L,d$confirmed=="higher"))
print(table(first$code))
combinations <- list()
for (pattern in 0:7) {
  take <- first$code==pattern
  z <- d[take]
  row <- data.table(code=pattern,me1=bitwAnd(pattern,4L)>0,tri=bitwAnd(pattern,2L)>0,
      di=bitwAnd(pattern,1L)>0,n=nrow(z),RNA_down=sum(z$adult_genotype_down),RNA_up=sum(z$adult_genotype_up),
      RNA_negative=sum(z$adult_genotype_negative),mean_RNA=mean(z$log2_adult_genotype),
      H3K27me3_gain=sum(z$gain),H3K27me3_loss=sum(z$loss),H3K27me3_above=sum(z$above),H3K27me3_below=sum(z$below))
  if (pattern %in% reference_code) {
    mark <- names(reference_code)[reference_code==pattern]
    reverse <- first$reverse[take,mark]
    one <- first$once[take,mark]
    row <- cbind(row,unconfirmed=mark,opposite_both=sum(reverse),only_one=sum(one),neither_other=sum(!reverse & !one))
  }
  combinations[[pattern+1L]] <- row
}
summary <- rbindlist(combinations,fill=TRUE)
print(summary[,.(code,n,RNA_down,RNA_up,unconfirmed,opposite_both,only_one)])
write_precise(summary,file.path(out,"residue_rotation_combinations.tsv"))

# 29re13.2  Repeat the same criteria across all allocations ----
# A change in assignment can still give the same set of
# confirmed genes. Count distinct sets separately from rotations.
panels <- lapply(observed$plans,function(plan)confirmed_marks(observed,plan,index))
codes <- do.call(cbind,lapply(panels,"[[","code"))
colnames(codes) <- paste0("code_",seq_len(ncol(codes))-1L)
stopifnot(all(rowSums(codes==7L)==d$verified_higher))
print(range(colSums(codes==7L)))
cat(nrow(unique(t(codes==7L))),"distinct fully confirmed gene sets\n")
table <- cbind(d[,.(landmark,id10,gene,verified_higher)],as.data.table(codes))
write_precise(table,file.path(out,"residue_rotation_codes.tsv.gz"))
plan <- rbindlist(lapply(seq_along(panels),function(i)assignment_key(i,observed$plans[[i]])))
plan[,split:=seq_len(.N)-1L]
plan[,rotation:=NULL]
setnames(plan,"k36_hold","check")
values <- gene_readouts(d,rna)
write_precise(cbind(d[,.(landmark,id10)],values),file.path(out,"rotation_readouts.tsv"))
saveRDS(list(landmark=d$landmark,plan=plan,panels=panels,values=values),file.path(out,"rotation_panels.rds"))
cat("Saved",length(codes),"assignment codes in",out,"\n")
