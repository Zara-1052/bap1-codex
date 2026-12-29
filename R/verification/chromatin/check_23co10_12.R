# verification/chromatin/check_23co10_12.R
# Run from research/R with Rscript verification/chromatin/check_23co10_12.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# Exact equality for unaffected fields including 26i membership and
# covariance matrices. Change estimates remain full precision. Require
# agreement to 1e-12 absolute between independent log2 differences.
a <- "26_background/tables"
b <- file.path(corrections,"26_background")
ids <- list("compartment/active/a_compare"="unit",
            "compartment/active/a_effects"=c("definition","pairing","unit"),
            "compartment/active/a_library_shares"="name",
            "compartment/active/a_me3_cell_shares_by_library"=c("lib","definition"),
            "compartment/active/a_me3_up_vs_none_effects"=c("definition","pairing","unit"),
            "compartment/active/a_me3_up_vs_none_summary"=c("definition","pairing"),
            "compartment/active/active_unrounded"="unit",
            "compartment/active/f3_pairing"=c("pairing","pair"),
            "compartment/support/coarse_classes"="id",
            "compartment/support/f1_class_share_half_vs_full"="half",
            "compartment/support/registrations"="id",
            "igg/by_chromosome"=c("genotype","chrom","class","overlay"),
            "igg/cell_signal"=c("genotype","class","overlay"),
            "igg/igg_class_shares"="class",
            "igg/snr_background_shape"=c("assay","pair","primary","shape","anchor","cell"),
            "igg/snr_background_shape_means"=c("cohort","assay","cell","shape","anchor"),
            "pure/background_libraries"=c("library","version"))
files <- paste0(names(ids),".tsv")
files[startsWith(files,"pure/")] <- paste0(files[startsWith(files,"pure/")],".gz")
all <- list.files(b,"[.]tsv([.]gz)?$",recursive=TRUE)
same <- unchanged_files(a,b,setdiff(all,files))
write_precise(same,file.path(evidence,"23co_background_identical.tsv"))
report <- rbindlist(lapply(seq_along(files),function(i) audit_export(a,b,files[i],ids[[i]])))
print(report[changed_missing>0 | changed_sign>0])
write_precise(report,file.path(evidence,"23co_background.tsv"))
print(report[table=="igg/igg_class_shares.tsv" & changed>0])
for (folder in c("rna","rna/isolated","rna/requantified")) {
  x <- readRDS(file.path(a,folder,"clustered_models.rds"))
  y <- readRDS(file.path(b,folder,"clustered_models.rds"))
  stopifnot(identical(x,y))
  cat(folder,length(x),"clustered model objects including all memberships and scores identical.\n")
}
pairs <- fread(file.path(difference,"background_pairs.tsv.gz"))
print(pairs[changed_sign==TRUE | was_used!=now_used])
print(pairs[,.(rows=.N,used=sum(was_used),new_eligibility=sum(was_used!=now_used),
       reversals=sum(changed_sign,na.rm=TRUE)),by=primary])

# Recover the 23a unadjusted estimates by a separate 26m 50 bp count and
# the original pair map. Also compare exact-midpoint results from 26m.
for (version in c("as_read","workbook")) {
  active <- if (version=="as_read") "23_active_domains/tables" else file.path(corrections,"23_active_domains")
  base <- if (version=="as_read") a else b
  d <- fread(file.path(active,"reproduce_pair_effects.tsv"))[pair!="mean"]
  d[,number:=as.integer(sub(".*_p","",pair))]
  x <- fread(file.path(base,"compartment/active/a_me3_up_vs_none_effects.tsv"))[
                     definition=="bin_active3_up_vs_none" & pairing=="numbered"]
  x[,number:=as.integer(sub("Ctrl([1-4])/.*","\\1",unit))]
  stopifnot(setequal(x$number,d$number),nrow(x)==4)
  j <- match(d$number,x$number)
  # In the 26m auditor reconstruction, all readable sites contribute.
  # The 23a denominator explicitly excludes gap bins. Predict both
  # observed differences from this library-size distinction.
  totals <- fread(file.path(base,"compartment/support/registrations.tsv"))[assay=="me3_adult"]
  ratio <- totals[,.(shift=log2(without_gap[genotype=="mut"]/readable[genotype=="mut"])-
                 log2(without_gap[genotype=="ctrl"]/readable[genotype=="ctrl"])),by=pair]
  expected <- ratio$shift[match(d$number,ratio$pair)]
  print(data.table(pair=d$number,expected,found=x$up[j]-d$active__up))
  same_bin <- fread(file.path(base,"compartment/active/a_effects.tsv"))[
       definition=="bin" & pairing=="numbered"]
  stopifnot(identical(same_bin$unit,x$unit))
  error <- max(abs(c(x$up[j]-d$active__up-expected,x$none[j]-d$active__none-expected,
                     x$up_minus_none[j]-d$excess_up_minus_none,
                     same_bin$up[j]-d$active__up,same_bin$none[j]-d$active__none)))
  stopifnot(error<1e-12)
  cat(version,"largest 23a to 26m share effect difference",error,"\n")
  r <- fread(file.path(base,"compartment/active/a_library_shares.tsv"))
  independent <- r[,.(value=log2((sx_up[genotype=="mut"]/sx_none[genotype=="mut"])/
                                (sx_up[genotype=="ctrl"]/sx_none[genotype=="ctrl"]))),by=unit]
  exact <- fread(file.path(base,"compartment/active/a_effects.tsv"))[
                    definition=="exact_midpoint" & pairing=="numbered"]
  k <- match(paste0("p",1:4),independent$unit)
  stopifnot(identical(exact$unit,paste0("Ctrl",1:4,"/Mut",1:4)),
            max(abs(exact$up_minus_none-independent$value[k]))<1e-12)
}
cat(nrow(same),"byte-identical exports and",length(files),"paired exports checked.\n")
