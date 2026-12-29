# Rscript verification/chromatin/check_25i3.R
# Exact rows and cell counts for all 32 libraries and 16 paired contrasts
# under three definitions. The paired effect tables allow 1e-12 for log2.
source("verification/chromatin/compare_tables.R")
out <- "25_assays/tables/direction"
original <- "../reviews/opus_audit/upstream/results"
for (k in c("libraries","effects")) {
  file <- paste0("fragment_parity_",k,".tsv")
  x <- fread(file.path(out,file))
  y <- fread(file.path(original,file))
  ids <- if(k=="libraries") "name" else c("version","mark","unit")
  values <- if(k=="libraries")"frac_retained" else setdiff(names(x),ids)
  compare_tables(paste0("25i3_",k),x,y,ids,values,1e-12)
}
# Verify each reconstructed input was checked against an original multiset,
# including the P12 H2AK119ub copies stored outside retained/.
paired <- fread("verification/chromatin/20b_fragments.tsv")
extra <- fread("verification/chromatin/25b_paired.tsv")
registry <- fread("25_assays/tables/library_key.tsv")[input=="lab_bam"]
z <- fread(file.path(out,"fragment_parity_libraries.tsv"))
current <- registry$library[match(z$name,registry$name)]
checked <- rbind(paired[version=="both_mates",.(sample,rows)],
                 extra[startsWith(sample,"H2AK119ub"),.(sample,rows=autosomes)])
half <- paired[version=="historical_positive_tlen"]
stopifnot(all(z$n_opus==half$rows[match(current,half$sample)]),
          all(z$n_full==checked$rows[match(current,checked$sample)]),
          all(z$frac_opus_keys_in_full==1),!any(z$opus_equals_full_fwd_r1_multiset))
cat("Matched both original input multisets for",nrow(z),"libraries\n")
