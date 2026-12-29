# From research/R   Rscript verification/rna/check_65ga01_07.R
source("verification/rna/gst_checks.R")
checks <- list()
lib <- read_gst("library_size.tsv")
# Check the source HDF5 keys using the documented historical root.
# The chapter itself uses the earlier R reconstruction of those files.
original_h5 <- lib$h5
lib$h5 <- file.path(work,"retained/noncg/fragments",basename(original_h5))
stopifnot(all(file.exists(original_h5)))
cat("Original fragment files still present",sum(file.exists(lib$h5)),"of",length(original_h5),"\n")
checks$libraries <- check_gst(old_scale,"lib_table.tsv",lib,"track")
y <- lib
y$aut_frag_all <- y$frag_all
y$aut_frag_q15 <- y$frag_q15
y$aut_frag_q30u <- y$frag_q30u
checks$young <- check_gst(old_young,"library_table.tsv",y,"track")
mapping <- data.frame(bam=basename(lib$bam),mapped_reads_idxstats=lib$bam_mapped,
                      mapped_reads_autosomes=lib$bam_aut)
checks$mapped <- check_gst(old_runs,"bam_libsizes.tsv",mapping,"bam")
headers <- read_gst("headers.tsv")
source_header <- read.delim(file.path(old_young,"verify/results/pg_proper_pair_filter.tsv"),
                           header=FALSE,col.names=c("proper_pair_filter","bam"))
checks$headers <- compare_sheet(headers[names(source_header)],source_header,"PG headers","bam")
flags <- read_gst("bam_flags.tsv")
k <- grep("_S48_|_S50_",flags$bam)
qc <- flags[k,]
# Independent samtools flagstat records in the P90 comparison.
previous <- readLines(file.path(old_runs,"logs/s48_bam_check.log"))
for(i in seq_len(nrow(qc))) {
  marker <- grep("^== ",previous)[i]
  part <- previous[seq.int(marker+1L,min(marker+22L,length(previous)))]
  fields <- c(records="in total",primary="primary$",secondary="secondary$",supplementary="supplementary$",
    duplicates="0 duplicates$",mapped="0 mapped",read1="read1$",read2="read2$",proper="properly paired",
    both="itself and mate",singletons="singletons",inter="different chr$",inter_q5="mapQ>=5")
  value <- vapply(fields,function(pattern) {
      seen <- grep(pattern,part,value=TRUE)
      stopifnot(length(seen)>=1L)
      as.numeric(sub(" .*","",seen[1]))
    },0)
  checks[[paste0("flag",i)]] <- compare_sheet(qc[i,names(value),drop=FALSE],
    as.data.frame(as.list(value)),paste("Read flags",i))
}
windows <- read_gst("length_windows.tsv")
checks$length_draws <- compare_sheet(windows[c("chrom","start0")],read4("lengths.tsv",gst_replay),
                                      "Recreated 100 length queries")
checks$length <- check_gst(old_young,"fragment_lengths.tsv",read_gst("fragment_lengths.tsv"),"bam",TRUE)
checks$core <- check_gst(old_young,"bap1_core_counts.tsv",read_gst("bap1_first_reads.tsv"),"bam",TRUE)
rc <- read_gst("sampled_counts.rds")
loci <- rc$region[c(key,"table")]
checks$draws <- compare_sheet(loci,read4("sampled.tsv",gst_replay),"Ordered four-table samples")
counts <- data.frame(loci,rc$counts,check.names=FALSE)
checks$all <- check_gst(old_runs,"region_counts.tsv.gz",counts)
rules <- read_gst("read_rule_counts.tsv.gz")
checks$rules <- check_gst(old_runs,"v_bam_counts.tsv.gz",rules[rules$seed==7L,],verify=TRUE)
alternate <- rules[rules$seed==11L,]
alternate$proper <- alternate$pairs_proper
ref <- read4("s48.tsv",gst_replay)
checks$s48 <- compare_sheet(alternate[names(ref)],ref,"S48 five rules")
checks$identity <- check_gst(old_runs,"identity_columns.tsv",read_gst("identity_columns.tsv"),c("table","column"))
checks$feb <- check_gst(old_runs,"feb_candidates.tsv",read_gst("feb_candidates.tsv"),"candidate",tol=1e-10)
checks$age <- check_gst(old_runs,"age_samples.tsv",read_gst("age_samples.tsv"),c("genotype","column"))
# All normalized columns should recover the same integers with
# the measured Q15 denominators, independent of the minimum test.
columns <- read_gst("export_columns.tsv")
sizes <- read_gst("scale_products.tsv")
proof <- list()
for (version in c("aug","agectrl","agemut")) {
  rec <- read_gst(paste0("raw_",version,".rds"))
  obs <- read_normalized(version)
  ref <- read_results(version,key)
  j <- match(peak_key(rec$interval),peak_key(ref))
  stopifnot(!anyNA(j),!anyDuplicated(j),nrow(ref)==nrow(rec$interval))
  s <- sizes[sizes$table==version,]
  stopifnot(identical(s$column,colnames(rec$raw)))
  depth <- s$diffbind_libsize
  mat <- sweep(as.matrix(obs[s$column]),2,depth/mean(depth),"*")
  proof[[version]] <- part4(version,round(mat),rec$raw)
  proof[[paste0(version,"_step")]] <- part4(paste0(version," inverse depth"),s$diffbind_factor,
                                            mean(depth)/depth,1e-12)
  cat(version,"maximum distance to nearest integer",max(abs(mat-round(mat))),"\n")
  stopifnot(max(abs(mat-round(mat)))<1e-6)
}
finish_arrays(proof,"a03_raw")
finish_gst(checks,"a01_07")
