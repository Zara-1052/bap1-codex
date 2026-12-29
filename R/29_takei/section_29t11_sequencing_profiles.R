# 29_takei/section_29t11_sequencing_profiles.R
# Which developmental, RNA and laboratory measurements share each image region?
# Unit    One nominal 200 kb region and the available measurements within it.
# Inputs  29t10 masked tile means, 03a genes and adult compartment scores,
#         34b RNA log CPM and 29i03 public IP and input medians.
# Outputs 29_takei/tables/transfer/ locus_coverage.rds, laboratory.rds,
#         coverage of the 25 kb bins and eligibility at every region.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t11_sequencing_profiles.R

library(data.table)
setDTthreads(1L)
source("29_takei/probe_coverage.R")
source("29_takei/image_regions.R")
out <- transfer
d <- readRDS(file.path(out,"probe_support.rds"))
samples <- readRDS(file.path(out,"laboratory_samples.rds"))
coding <- fread("03_regions/tables/genes.tsv.gz")
rna <- as.data.table(tsv_decimal("34_regional/tables/rna_bin_logcpm.tsv.gz"))
pc <- fread("03_regions/tables/adult_pc1.tsv.gz")[clean==TRUE]
rna_columns <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)
holdout <- paste0("chr",c(3,7,11,15,19))
minimum <- 6L
stopifnot(identical(samples$bin_id,d$bin_id),all(coding$gene_type=="protein_coding"))

# 29t11.1  Characterize the entire nominal region ----
# Sequence composition in 29t10 was measured in the eligible 1 kb
# tiles. Gene counts and starts describe the whole nominal 200 kb span,
# including uncovered bases. A long gene can overlap several regions.
d[,coding:=touching(d,coding)]
starts <- coding[,.(chrom,start=tss,end=tss+1L)]
d[,n_start:=touching(d,starts)]
overlaps <- matches(d,coding)
overlaps[,span:=coding$end[j]-coding$start[j]]
largest <- overlaps[,.(max_gene_bp=max(span)),by=i]
d[,max_gene_bp:=0L]
d[largest$i,max_gene_bp:=largest$max_gene_bp]
d[,gene_size:=log1p(max_gene_bp/1000)]
d[,start_count:=log1p(n_start)]
d[,gene_count:=log1p(coding)]
d[,held:=chrom %in% holdout]
print(head(d[,.(bin_id,clean_tiles,coding,n_start,max_gene_bp)]))

# 29t11.2  Require six 25 kb observations separately for RNA and PC1 ----
# The RNA inputs are already log2 CPM. Take the arithmetic mean in
# each library over its observed 25 kb intervals. Preserve the ordered
# compensated sum used by the group-mean calculation in the source.
group_bins <- function(x,fields,regions) {
  stopifnot(!anyDuplicated(x,by=c("chrom","start")),all(x$start%%25000L==0L))
  key <- paste0(x$chrom,"-g",x$start%/%200000L)
  parent <- match(key,regions$bin_id)
  slots <- data.table(bin=parent,row=seq_len(nrow(x)))[!is.na(bin)]
  slots[,order:=seq_len(.N),by=bin]
  n <- tabulate(slots$bin,nrow(regions))
  stopifnot(max(n)<=8L)
  value <- as.matrix(x[,..fields])
  stopifnot(all(is.finite(value)))
  total <- compensation <- matrix(0,nrow(regions),length(fields),dimnames=list(NULL,fields))
  for (k in seq_len(max(n))) {
    block <- slots[order==k]
    i <- block$bin
    amount <- value[block$row,,drop=FALSE]-compensation[i,,drop=FALSE]
    previous <- total[i,,drop=FALSE]
    total[i,] <- previous+amount
    compensation[i,] <- (total[i,,drop=FALSE]-previous)-amount
  }
  total[n<minimum,] <- NA_real_
  list(n=n,mean=total/pmax(n,1L),assignment=data.table(chrom=x$chrom,start=x$start,
       bin_id=key,observed=!is.na(parent)))
}
# As in 29b1, return to each of the three raw PC1 values. The 03a
# export of their means has 15 significant digits, enough to split
# tied regional ranks. Reproduce the earlier decimal handoff once.
pc[,wt:=(ctrl_M1+ctrl_M2+ctrl_M3)/3]
pc[,mutant:=(mut_M1+mut_M2+mut_M3)/3]
pc[,delta:=mutant-wt]
fields <- c("wt","mutant","delta")
reparsed <- reparse_decimal(pc[,fields,with=FALSE])
pc[,(fields):=reparsed]
expression <- group_bins(rna,rna_columns,d)
compartment <- group_bins(pc,c("wt","delta"),d)
d[,RNA_tiles:=expression$n]
d[,rna_c:=ordered_mean(expression$mean[,1:7])]
d[,rna_d:=ordered_mean(expression$mean[,8:14]-expression$mean[,1:7])]
d[,PC1_tiles:=compartment$n]
d[,pc_c:=compartment$mean[,"wt"]]
d[,pc_d:=compartment$mean[,"delta"]]
write_precise(rbindlist(list(RNA=expression$assignment,PC1=compartment$assignment),idcol="measurement"),
              file.path(out,"bin_assignments.tsv.gz"))
saveRDS(d,file.path(out,"locus_coverage.rds"))

# 29t11.3  Average laboratory tracks after the regional log transform ----
# Each column is one sample mean from the same represented 1 kb tiles.
# The full and split comparisons use the same control-first ordering.
# Each signed outcome is mutant minus control on the log2(1 + signal) scale.
panels <- takei_tracks()
splits <- list(me3=1:2,early_me3=1:2,k36me2=c(1L,4L,6L),k36me3=c(1L,4L,6L),ac=1:3,ub=1:3)
values <- list()
for (tag in names(panels)) {
  x <- as.matrix(samples[,panels[[tag]],with=FALSE])
  transformed <- signal_log(x)
  n <- ncol(x)%/%2L
  control <- transformed[,seq_len(n),drop=FALSE]
  mutant <- transformed[,n+seq_len(n),drop=FALSE]
  values[[paste0(tag,"_c")]] <- ordered_mean(control)
  values[[paste0(tag,"_m")]] <- ordered_mean(mutant)
  values[[paste0(tag,"_d")]] <- ordered_mean(mutant-control)
  if (tag %in% names(splits)) {
    partitions <- list(A=splits[[tag]],B=setdiff(seq_len(n),splits[[tag]]))
    for (half in names(partitions)) {
      j <- partitions[[half]]
      values[[paste0(tag,"_c_",half)]] <- ordered_mean(control[,j,drop=FALSE])
      values[[paste0(tag,"_d_",half)]] <- ordered_mean(mutant[,j,drop=FALSE]-control[,j,drop=FALSE])
    }
  }
}

# 29t11.4  Adjust the public IPs for inputs before averaging ----
# Divide each track by its chromosome-specific 5 kb median, add 0.1
# and take log2. Subtract input from IP. Average the first two me3
# contrasts sharing a single input before calculating the age means.
public <- list(value=as.matrix(samples[,..public_signals]),valid=d$clean_tiles>0L)
normal <- public_signals_by_age(public,reference_vector(d))
joined <- cbind(d,as.data.table(values),normal)
stopifnot(!anyDuplicated(names(joined)))
saveRDS(joined,file.path(out,"laboratory.rds"))

# Keep every exclusion. The fixed set must be shared across normal
# image profiles and the five targets used for prediction.
lab <- copy(joined)
lab[,age_interaction:=me3_d-early_me3_d]
eligibility <- lab[,.(bin_id,chrom,start,end,n_loci,complete,clean_tiles,eligible,RNA_tiles,PC1_tiles)]
available <- complete.cases(lab[,required,with=FALSE])
eligibility[,complete_case:=available]
eligibility[,analysis:=eligible & complete_case]
print(eligibility[,.N,by=.(complete,eligible,complete_case,analysis)])
write_precise(eligibility,file.path(out,"regional_eligibility.tsv"))
cat("Saved",sum(eligibility$analysis),"complete observations of",nrow(d),"autosomal regions in",out,"\n")
