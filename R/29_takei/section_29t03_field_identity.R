# 29_takei/section_29t03_field_identity.R
# Can the singlet and probe labels still be traced in each retained field?
# Unit is one DNA spot within one nucleus, field of view and replicate.
# Inputs are the seven archived single-cell Parquets, their receipts and
# the independent cell and locus keys from 29t01. The raw tars were removed.
# Outputs are tables/fields.tsv, missing.tsv and spot_membership.tsv.
# Working directory is research/R
# Rscript 29_takei/section_29t03_field_identity.R

library(data.table)
setDTthreads(2L)
source("29_takei/spot_groups.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
field_dir <- file.path(study,"spots")
out <- "29_takei/tables"
singlets <- readRDS(file.path(out,"singlets.rds"))
loci <- readRDS(file.path(out,"loci.rds"))
bins <- readRDS(file.path(out,"bins.rds"))

# 29t03.1  Follow one field from the RNA label to the genomic interval ----
# A cell outside the five profiles is still in the singlet file. A retained
# locus outside the 200 kb panel receives -1. Neither enters a region mean.
first <- field_positions(file.path(field_dir,"rep1_field0.parquet"),
                         singlets[rep==1L & fov==0L],loci,bins)
example <- first[cellID==first$cellID[1L]][1:5]
example[,locus:=loci$locus[locus_index+1L]]
example[,bin:=loci$bin_id[locus_index+1L]]
print(example)

# 29t03.2  Verify all retained cells and inspect all exclusions ----
# The receipt reports the earlier unassigned and doublet rows. These
# cannot be counted directly from the surviving singlet records.
fields <- unique(singlets[,.(rep,fov)])[order(rep,fov)]
fields[,file:=sprintf("rep%d_field%d.parquet",rep,fov)]
checks <- exclusions <- missing <- vector("list",nrow(fields))
for (i in seq_len(nrow(fields))) {
  r <- fields$rep[i]
  f <- fields$fov[i]
  path <- file.path(field_dir,fields$file[i])
  note <- jsonlite::read_json(sub("parquet$","json",path))
  local <- singlets[rep==r & fov==f]
  x <- field_positions(path,local,loci,bins)
  receipt <- sha256(path)
  stopifnot(receipt==note$sha,nrow(x)==note$rows,
            note$n==note$kept+note$doublet+note$unassigned)
  checks[[i]] <- data.table(rep=r,fov=f,file=basename(path),rows=nrow(x),bytes=file.size(path),
      sha=receipt,n_filtered=nrow(local),kept=nrow(x),absent_bin=sum(x$bin_number<0L),
      typed=sum(!is.na(x$type_index)),raw_rows_reported=note$n,
      unassigned_reported=note$unassigned,doublet_reported=note$doublet)
  exclusions[[i]] <- x[,.(spots=.N,cells=uniqueN(cellID)),by=.(rep,fov,
    known_type=!is.na(type_index),known_bin=bin_number>=0L,assigned=dbscan_ldp_nbr_allele>0)]
  keys <- c(position_fields,"x_um","y_um","z_um",markers)
  na_count <- vapply(keys,function(k) sum(is.na(read_parquet(path,k)[[k]])),integer(1L))
  missing[[i]] <- as.data.table(as.list(c(na_count,rep=r,fov=f)))
  cat(basename(path),nrow(x),"spots,",length(unique(x$cellID)),"cells,",
      sum(!is.na(x$region)),"usable,",sum(na_count),"missing values\n")
}
write_precise(rbindlist(checks),file.path(out,"fields.tsv"))
write_precise(rbindlist(missing),file.path(out,"missing.tsv"))
write_precise(rbindlist(exclusions),file.path(out,"spot_membership.tsv"))
print(rbindlist(exclusions)[,.(spots=sum(spots)),by=.(known_type,known_bin,assigned)])
cat("Saved field checks in",out,"\n")

