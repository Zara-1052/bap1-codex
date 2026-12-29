# 28_specificity/section_28a_comparison_space.R
# How much of an apparent H2AK119ub loss could be shared with the
# surrounding genome? Set up the two measures of global quiet coverage.
# Unit: a 50 bp autosomal bin and a pooled collection date × genotype.
# Inputs: 22a WT labels and readability, 22d unique MAPQ-30 midpoints,
# laboratory Cre artifact intervals and the January 2025 blacklist.
# Outputs: tables/pools/ chromosome and date totals, per-bin counts
# and separate historical and updated quiet-reference offsets.
# Working directory: research/R
# Rscript 28_specificity/section_28a_comparison_space.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("28_specificity/relative_signal.R")
root <- "22_ubiquitin/tables"
out <- file.path(peak_result_dir("28_specificity","tables"),"pools")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
cre <- read_bed(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"))
black <- read_bed(file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed"))
libraries <- fread(file.path(root,"library_key.tsv"),colClasses=list(character="date"))[
      mark=="ub" & stage=="adult" & input=="public",.(srr,library=sub("^H2AK119ubLate","",name),date,genotype)]
calendar <- sort(unique(libraries$date))
pool_key <- CJ(date=calendar,genotype=c("ctrl","mut"))
pool_key[,id:=paste(substr(genotype,1L,1L),date,sep="_")]
print(libraries)
stopifnot(!anyDuplicated(libraries$srr),nrow(libraries)==12L,nrow(pool_key)==8L)

# 28a.1  Pool readable molecules, retaining the whole-library denominator ----
# Excluding artifacts from a candidate quiet region changes its numerator
# only. Keep the original readable library size in every comparison.
raw_depth <- excluded <- membership <- rows <- list()
first_bin <- 0L
for (chr in mouse_autosomes) {
  domain <- readRDS(file.path(overlay_root,"labels",paste0(chr,".rds")))
  n <- length(domain$lab)
  readable <- domain$lab!=7L
  cre_bin <- overlap_bins(cre[chrom==chr],n)
  black_bin <- overlap_bins(black[chrom==chr],n)
  records <- vapply(libraries$srr,function(srr)
    readRDS(file.path(root,"midpoints",paste0(srr,"_",chr,".rds"))),integer(n))
  raw_depth[[chr]] <- cbind(chrom=chr,libraries,n_all=colSums(records),
                         readable=colSums(records[readable,,drop=FALSE]))
  records[!readable,] <- 0L
  combined <- vapply(seq_len(nrow(pool_key)),function(i) {
    role <- pool_key[i]
    use <- libraries$date==role$date & libraries$genotype==role$genotype
    as.integer(rowSums(records[,use,drop=FALSE]))
  },integer(n))
  colnames(combined) <- pool_key$id
  stopifnot(sum(combined)==sum(records))
  # Bin offsets are zero-based in the original chromosome-concatenated
  # coordinate system. The stored arrays below are ordinary R vectors.
  membership[[chr]] <- data.table(chrom=chr,offset=first_bin,n=n,readable=sum(readable))
  saved <- list(counts=combined,lab=as.raw(domain$lab),overlay=as.raw(domain$ovl),rf=domain$rf,
                cre=cre_bin,blacklist=black_bin,offset=first_bin)
  saveRDS(saved,file.path(out,paste0(chr,".rds")))
  first_bin <- first_bin+n

  # 28a.2  Compare the first mask choice with the corrected exclusion ----
  # The initial global analysis excluded artifact bins but still included
  # blacklisted bins. The local analysis excluded both. Quantify each
  # source of excluded coverage and retain the unfiltered offset.
  for (choice in c("q01","q0")) {
    quiet <- if (choice=="q01") domain$lab %in% c(0L,1L) else domain$lab==0L
    for (mask in c("inclusive","cre","both")) {
      eligible <- switch(mask,inclusive=quiet,cre=quiet & !cre_bin,both=quiet & !cre_bin & !black_bin)
      id <- paste(chr,choice,mask)
      rows[[id]] <- cbind(chrom=chr,reference=choice,exclusion=mask,bins=sum(eligible),
                          pool_key,count=colSums(combined[eligible,,drop=FALSE]))
    }
  }
  excluded[[chr]] <- data.table(chrom=chr,cre=sum(cre_bin & readable),blacklist=sum(black_bin & readable),
                         intersection=sum(cre_bin & black_bin & readable))
  cat(format(Sys.time()),chr,n,"bins and",sum(combined),"readable fragments\n")
  rm(records,combined,saved,domain)
  gc(verbose=FALSE)
}

# 28a.3  Obtain a separate quiet change on every date ----
# The log ratio is formed after pooling within date and genotype. This
# is a different estimand from the average log share in 22e.
by_library <- rbindlist(raw_depth)
lib <- by_library[,.(readable_total=sum(readable)),by=.(srr,library,date,genotype)]
by_pool <- lib[,.(N=sum(readable_total)),by=.(date,genotype)]
observations <- rbindlist(rows)
total <- observations[,.(count=sum(count),bins=sum(bins)),by=.(reference,exclusion,date,genotype)]
total[by_pool,on=c("date","genotype"),depth:=i.N]
total[,share:=count/depth]
offsets <- total[,.(effect=log2_number(share[genotype=="mut"]/share[genotype=="ctrl"])),
                     by=.(reference,exclusion,date)]
depths <- dcast(by_pool,date~genotype,value.var="N")
setnames(depths,c("ctrl","mut"),c("N_ctrl","N_mut"))
depths[,pseudocount_share:=1/((N_mut+N_ctrl)/2)]
for (version in c("global","corrected","float32","width_only")) {
  mask <- switch(version,global="cre",corrected="both",float32="inclusive",width_only="inclusive")
  selected <- dcast(offsets[exclusion==mask],date~reference,value.var="effect")
  all <- dcast(offsets[exclusion=="inclusive"],date~reference,value.var="effect")
  setnames(selected,c("q01","q0"),c("q01_shift","q0_shift"))
  suffix <- if (version=="global") "_shift_incl_cre" else "_shift_incl_cre_blacklist"
  setnames(all,c("q01","q0"),paste0(c("q01","q0"),suffix))
  shifts <- merge(merge(depths,selected,by="date"),all,by="date")
  print(shifts)
  saveRDS(shifts,file.path(out,paste0(version,"_dates.rds")))
  write_precise(shifts,file.path(out,paste0(version,"_date_shifts.tsv")))
}
write_precise(lib,file.path(out,"libraries.tsv"))
write_precise(rbindlist(membership),file.path(out,"bin_index.tsv"))
write_precise(by_library,file.path(out,"by_chromosome.tsv"))
write_precise(observations,file.path(out,"quiet_counts.tsv"))
write_precise(rbindlist(excluded),file.path(out,"excluded_bins.tsv"))
cat("Saved whole-genome offsets and pools in",out,"\n")
