# From research/R after replay_67_pileup.py   Rscript verification/rna/check_67o.R
source("verification/rna/snp_checks.R")
root <- "67_snp_blocks/pileup/candidates"
replay <- "verification/rna/iterations/67_pileup"
logs <- file.path(audit,"verify/logs")
libraries <- read67("libraries.tsv")
checks <- list()
data.table::setDTthreads(1L)
# Historical receipts for 234 launched combinations. Original genome
# order was ATAC first, then all 50 remaining BAMs. Current paths hold
# final regional parse counts. Nine earlier totals recovered separately
# from the prior revision are compared in check_67p13.py.
subsample <- libraries$lib[libraries$depth=="subsampled"]
atac <- libraries$lib[libraries$assay=="ATAC"]
jobs <- list(run_pileups_regional=libraries$lib,run_pileups_regional_allsites=libraries$lib,
             run_pileups_genome=subsample,run_pileup_genome_full=atac,
             run_k6_all=setdiff(libraries$lib,atac),run_private=subsample)
panels <- c("superseded","regional","genome","genome_full","genome_full","private")
receipts <- do.call(rbind,lapply(seq_along(jobs),function(i) {
  id <- names(jobs)[i]
  lines <- readLines(file.path(logs,paste0(id,".log")))
  rows <- strsplit(grep(" done( |$)",lines,value=TRUE)," ",fixed=TRUE)
  names <- vapply(rows,function(x) if (x[2]=="done") x[3] else x[2],character(1))
  names <- names[names!="all"]
  stopifnot(setequal(names,jobs[[i]]),!anyDuplicated(names))
  parsed <- rep(NA_integer_,length(names))
  if (panels[i]!="superseded") {
    parsed <- vapply(names,function(lib) {
      text <- readLines(file.path(logs,"pile",paste(lib,panels[i],"err",sep=".")))
      hits <- grep("^positions parsed ",text,value=TRUE)
      stopifnot(length(hits)==1L)
      as.integer(sub("positions parsed ","",hits))
    },integer(1))
  }
  data.frame(job=id,lib=names,panel=panels[i],parsed,stringsAsFactors=FALSE)
}))
print(table(receipts$job))
print(aggregate(parsed~panel,receipts,sum))
write_precise(receipts,"verification/rna/67o_original_runs.tsv")

# The two original strain readers used different genotype parsing
# and bit order. Their surviving per-strain checks and limitations
# are separate from direct validation on the reduced empirical screen.
strain <- read.delim("67_snp_blocks/mgp_files.tsv")
a <- readLines(file.path(audit,"logs/build_sites.log"))
v <- readLines(file.path(logs,"build_sites_v.log"))
first <- read.table(text=paste(grep("biallelic SNPs",a,value=TRUE),collapse="\n"))
second <- read.table(text=paste(v[seq_len(nrow(strain))],collapse="\n"))
stopifnot(identical(first[[2]],strain$strain))
reported <- read67("site_strain_summary.tsv",reference67)
index <- match(first[[2]],second[[2]])
tally <- data.frame(strain=first[[2]],original_bit=2^(seq_len(nrow(strain))-1),
  verifier_bit=2^(index-1),original_calls=first[[ncol(first)]],verified_calls=second[[3]][index],
  union=reported$sites_in_union,private=reported$private_sites)
stopifnot(all(tally$original_calls==tally$verified_calls),identical(tally$strain,reported$strain))
write_precise(tally,"verification/rna/67o_original_strains.tsv")

# Independent empirical screen. Check all sampled coordinates and
# per-call A/C/G/T data, including calls that match neither allele.
target <- read.table(file.path(root,"all_candidates.bed"),col.names=c("chrom","start","end"))
other <- read.table(file.path(replay,"positions.bed"),col.names=names(target))
checks$bed <- compare_sheet(target,other,"candidate intervals")
reader <- function(id) readRDS(file.path(root,"counts/all_candidates",paste0(id,".rds")))
observed <- do.call(rbind,lapply(libraries$lib[libraries$depth=="full"],reader))
independent <- read67("counts.tsv",replay)
checks$count <- compare_sheet(observed[names(independent)],independent,"all candidate BAMs",
                              key=c("lib","chrom","pos1"),atol=0,rtol=0)
old <- read67("strata.tsv",replay)
summary <- subset(read67("depth_assignments.tsv.gz",root),n>0)
checks$depth <- compare_sheet(summary[names(old)],old,"conditional depth grouping",key=c("lib","pos1"))
raw <- read67("alignment_counts.tsv",file.path(root,"counts"))
prompt <- grep("^positions parsed ",readLines("logs/rna/replay_67_pileup.1.log"),value=TRUE)
stopifnot(all(raw$parsed==as.integer(sub("positions parsed ","",prompt))),sum(raw$positions)==nrow(independent))

# Use a direct interval length calculation to check the lab list
# against each newly estimated carrier span.
mask <- read67("cre_exclusions.tsv")
d <- read67("linked_exposure.tsv")
overlap <- vapply(seq_len(nrow(d)),function(i) {
  z <- mask[mask$chrom==d$chrom[i],]
  sum(pmax(0,pmin(d$end[i],z$end)-pmax(d$start[i],z$start)))
},numeric(1))
checks$exposure <- compare_sheet(d["excluded_bp"],data.frame(excluded_bp=overlap),"linked exposure")
coverage <- read67("gap_coverage.tsv")
old <- read67("windows.tsv.gz",reference67)
k6 <- read67("k6/window_calls.tsv.gz",review67)
test <- data.frame(mb=40:51)
test$primary_measured <- as.integer(table(factor(old$mb[old$chrom=="chr8" & old$shared_site_reads>=10],levels=40:51)))
test$k6_measured <- as.integer(table(factor(k6$mb[k6$chrom=="chr8" & k6$call!="unmeasured"],levels=40:51)))
checks$availability <- compare_sheet(coverage[names(test)],test,"shared-site measurement masks")
write_checks(do.call(rbind,checks),"verification/rna/67o.tsv")
