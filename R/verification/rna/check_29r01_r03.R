# Rscript verification/rna/check_29r01_r03.R
# Verify every raw label and endpoint, BAM identity and all block counts.
# The historical command and binary are provenance for the earlier C++
# execution. The 29r02 recount used the independent R implementation.
source("verification/rna/panel_checks.R")
source("shared/precision.R")
folder <- "29_within_rna/tables"
pairs <- "29_within_rna/pairs"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
old <- file.path(retained,"long_genes")
earlier <- "../investigations/long_genes"
original <- file.path(retained,"polycomb/within_rna")
fingerprint <- function(f) digest::digest(file=f,algo="sha256")
proof <- jsonlite::fromJSON(file.path(panel_source,"within_rna_source.json"))
prior <- fread(file.path(earlier,"results/intron_pairs_depth.tsv"))
validation <- fread(file.path(panel_source,"within_rna_validation.tsv"))
measured <- fread(file.path(folder,"within_rna_validation.tsv"))
stopifnot(fingerprint(proof$program)==proof$binary_sha,all(prior$program_sha==proof$binary_sha),
          fingerprint(file.path(earlier,"intron_pairs.cpp"))==proof$source_sha,
          fingerprint(file.path(old,"intron.saf"))==proof$original_saf,all(prior$saf_sha==proof$original_saf),
          fingerprint("17_introns/tables/intron.saf")==proof$original_saf,
          fingerprint(file.path(folder,"within.saf"))==proof$saf_sha,fingerprint(proof$saf)==proof$saf_sha,
          nrow(fread(file.path(folder,"within.saf")))==proof$rows)
for (field in c("parts","units","blocks")) {
  name <- paste0("within_rna_",field,".tsv.gz")
  stopifnot(fingerprint(file.path(panel_source,name))==proof[[paste0(field,"_sha")]])
}
units <- fread(file.path(folder,"within_rna_units.tsv.gz"))
stopifnot(nrow(units)==proof$units,sum(units$unchanged)==proof$uncut)
# The direct per-library reader writes the old order. Compare exact bytes
# and parse the six columns independently so the percentages are traceable.
records <- list()
for (i in seq_len(nrow(validation))) {
  s <- validation[i]
  run <- s$sample
  name <- paste0(run,".tsv")
  from <- file.path(original,name)
  to <- file.path(pairs,name)
  stamp <- jsonlite::fromJSON(file.path(original,paste0(run,".json")))
  stopifnot(stamp$binary==proof$binary_sha,stamp$command==s$command,
            s$command==paste(proof$program,proof$saf,s$bam),
            identical(s$sample,measured$sample[i]),s$digest==measured$digest[i],
            s$sha==stamp$sha,fingerprint(from)==s$sha,fingerprint(to)==s$sha)
  a <- fread(from)
  b <- fread(to)
  stopifnot(nrow(a)==proof$units,identical(a$GeneID,b$GeneID),!anyDuplicated(a$GeneID))
  differences <- as.matrix(a[,-1L])-as.matrix(b[,-1L])
  records[[i]] <- data.table(sample=run,bam=s$digest,counts=s$sha,labels=nrow(a),
       fields=ncol(differences),comparisons=length(differences),changed=sum(differences!=0))
}
raw <- rbindlist(records)
print(raw[,.(samples=.N,comparisons=sum(comparisons),changed=sum(changed))])
write_precise(raw,"verification/rna/29r02_bams.tsv")
stopifnot(!any(raw$changed>0L))
compare <- list(compare_sheet(as.data.frame(measured),as.data.frame(validation[,names(measured),with=FALSE]),
          "validation",atol=0,rtol=0))
for (label in c("parts","units","blocks","sense","opposite","no_clip_or_insertion","overlap")) {
  name <- paste0("within_rna_",label,".tsv.gz")
  compare[[label]] <- panel_check(name,folder=folder)
}
write_checks(do.call(rbind,unname(compare)),"verification/rna/29r01_r03.tsv")
