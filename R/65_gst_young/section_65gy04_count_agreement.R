# 65_gst_young/section_65gy04_count_agreement.R
# Does a change in the definition of a fragment alter the adult GST counts?
# Unit    One library and one full-width adult interval.
# Inputs  65ga02 depths, 65ga03 inferred August integers, 65ga08 inserts,
#         65gy01 regions, 65gy02 aligned-end counts in two coordinate sets.
# Outputs 65_gst_young/tables/ fc_counts.rds, fc_libraries.tsv, fc_totals.tsv,
#         lab_factors.tsv, fc_sizefactors.tsv, lab_comparison.tsv, fc_comparison.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_young/section_65gy04_count_agreement.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
lib <- read_gst("library_size.tsv")
primary <- read_gst("raw_aug.rds")
hypothesis <- subset(read_gst("export_columns.tsv"),table=="aug")
pd <- reticulate::import("pandas",convert=FALSE)

# 1. Check BAM identities against the independently parsed library
# sheet. The whole autosome rows were counted as features in the
# same pass. X contributes to one depth measure only.
ends <- function(id) {
  path <- file.path(young_tables,paste0("aligned_ends_",id,".tsv"))
  fc <- data.table::fread(path,skip=1,sep="\t",data.table=FALSE,check.names=FALSE)
  paths <- names(fc)[-(1:6)]
  j <- match(paths,lib$bam)
  stopifnot(!anyNA(j),!anyDuplicated(j),!anyDuplicated(fc$Geneid))
  x <- as.matrix(fc[paths])
  rownames(x) <- fc$Geneid
  colnames(x) <- lib$lib[j]
  list(libraries=lib[j,],counts=x,regions=fc[1:6])
}
adult <- ends("adult")
early <- ends("p13")
d <- adult$libraries
auto <- adult$regions$Chr %in% autosomes & !startsWith(adult$regions$Geneid,"WHOLE_")
y <- adult$counts[auto,]
whole <- adult$counts[paste0("WHOLE_",c(autosomes,"chrX")),]
library_counts <- d %>% transmute(run=batch,index,age_token,stage,genotype,rep=replicate,grp=group,
    lib,tot_aut=colSums(whole[1:19,]),tot_autX=colSums(whole),in_regions=colSums(y),
    frip_adult_regions=in_regions/tot_aut,bam=basename(bam),track,diffbind_libsize)
totals <- library_counts %>% transmute(lib,tot_aut,aut_frag_q15=d$frag_q15,diffbind_libsize,
                                   fc_minus_auditor=tot_aut-aut_frag_q15)
print(totals[totals$fc_minus_auditor!=0,])
write_precise(library_counts,file.path(young_tables,"fc_libraries.tsv"))
write_precise(totals,file.path(young_tables,"fc_totals.tsv"))

# 2. Recover integers independently by multiplying by the first
# acceptable factor k/minimum with k in 1–4. Each k must work for
# every peak, including zeros. Keep all chromosomes in this step.
data <- reticulate::py_to_r(pd$read_csv(table_file("aug",TRUE),index_col=0L))
columns <- hypothesis$column
matrix <- as.matrix(data[columns])
rownames(matrix) <- peak_key(data)
factor_for <- function(x) {
  for (k in 1:4) {
    f <- k/min(x[x>0])
    dev <- max(abs(f*x-round(f*x)))
    if(dev<1e-6) return(c(f=f,k=k,max_dev_from_integer=dev))
  }
  stop("No valid multiplier")
}
factors <- data.frame(lib=columns,t(apply(matrix,2,factor_for)),n_zero=colSums(matrix==0))
own <- round(sweep(matrix,2,factors$f,"*"))
storage.mode(own) <- "integer"
factors$total_raw <- colSums(own)
factors$f_over_mean <- factors$f/mean(factors$f)
stopifnot(identical(rownames(own),peak_key(primary$interval)),all(own==primary$raw))
i <- match(hypothesis$track,d$track)
sizes <- data.frame(lib=d$lib[i],lab=columns,f=factors$f,diffbind_libsize=d$diffbind_libsize[i]) %>%
   mutate(f_from_libsize=diffbind_libsize/mean(diffbind_libsize),rel_diff=f_from_libsize/f-1)
cat("Maximum relative error in normalized depths",max(abs(sizes$rel_diff)),"\n")
write_precise(factors,file.path(young_tables,"lab_factors.tsv"))
write_precise(sizes,file.path(young_tables,"fc_sizefactors.tsv"))

# 3. Align each assay by chromosome, one-based start and inclusive
# end. The fragment matrix is ordered by genomic position while
# featureCounts follows the input SAF. Compare every observation.
regions <- gst_region("adult")
keys <- sprintf("%s:%.0f-%.0f",regions$chrom,regions$a+1L,regions$b)
insert <- gst_counts("adult","q15")
rownames(insert) <- keys
j <- match(rownames(y),keys)
stopifnot(!anyNA(j),!anyDuplicated(j),length(j)==nrow(regions),all(keys %in% rownames(own)))
lab <- own[keys,]
spans <- insert[,hypothesis$track]
aligned <- y[keys,sizes$lib]
comparison <- function(other) {
  data.frame(lab_sum=colSums(lab),other_sum=colSums(other),
    ratio=colSums(other)/colSums(lab),frac_identical=colMeans(lab==other),
    frac_within1=colMeans(abs(lab-other)<=1),
    pearson_log=vapply(seq_along(columns),function(i) cor(log1p(lab[,i]),log1p(other[,i])),0))
}
full <- cbind(data.frame(lib=columns,auditor_track=hypothesis$track),comparison(spans)) %>%
     rename(auditor_sum=other_sum)
part <- cbind(data.frame(lab_lib=columns,fc_lib=sizes$lib),comparison(aligned)) %>%
     rename(fc_sum=other_sum)
print(full)
print(part)
write_precise(full,file.path(young_tables,"lab_comparison.tsv"))
write_precise(part,file.path(young_tables,"fc_comparison.tsv"))
saveRDS(list(adult=y,p13=early$counts,regions=regions[j,],lab=own,whole=whole),
        file.path(young_tables,"fc_counts.rds"))
cat("Saved",nrow(y),"adult regions and",nrow(early$counts),"P13 windows in",young_tables,"\n")
