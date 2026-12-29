# 67_snp_blocks/section_67q4_measured_regions.R
# Where do the two scans agree, and which disagreements are consequences of depth or arithmetic?
# Unit    An autosomal Mb, with explicit support and family membership in each scan.
# Inputs  67i animal tests, 67q2 fingerprints, 67q3 genome-wide tests and the lab exclusion intervals.
# Outputs 67_snp_blocks/genome/{cohort_comparison.tsv.gz,selected_ranges.tsv,scan_summary.tsv,
#         changed_pairs.tsv,arithmetic_tests.tsv}.
# From research/R run   Rscript 67_snp_blocks/section_67q4_measured_regions.R

source("shared/precision.R")
out <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
primary <- readRDS("67_snp_blocks/tables/tests.rds")
reference <- subset(read.delim("67_snp_blocks/tables/cre_exclusions.tsv"),chrom=="chr8")
key <- c("chrom","mb")
load_genome <- function(branch,file) read.delim(file.path(out,branch,file))
historical <- load_genome("historical","genome_scan_tests.tsv.gz")
alternative <- load_genome("ratio","genome_scan_tests.tsv.gz")
data.table::setDTthreads(1L)

# 1. A missing P means insufficient support. Do not replace it
# with a null result or require the same family in the two methods.
primary <- subset(primary,chrom!="chrX",select=c(chrom,mb,n_mut,n_ctrl,mut_carriers,ctrl_carriers,
                                                 p_carrier,p_carrier_fwer_perm))
names(primary)[7:8] <- c("p","fwer_perm")
joint <- merge(primary,historical,by=key,all=TRUE,suffixes=c("_audit","_review"))
decision <- function(x) ifelse(is.na(x),"insufficient",ifelse(x<.05,"selected","not_selected"))
joint$audit <- decision(joint$fwer_perm_audit)
joint$review <- decision(joint$fwer_perm_review)
print(with(joint,table(audit,review)))
write_precise(joint,file.path(out,"cohort_comparison.tsv.gz"))

# 2. Do not shade the whole interval between the first and last
# discoveries as measured. Count continuous *selected* windows and
# show any overlap with the original exclusions in base pairs.
ranges <- summary <- list()
scans <- list(audit=primary,review=historical)
for (label in names(scans)) {
  t <- scans[[label]]
  x <- subset(t,!is.na(fwer_perm) & fwer_perm<.05)
  x <- x[order(x$chrom,x$mb,method="radix"),]
  new <- c(TRUE,diff(x$mb)!=1L | diff(data.table::rleid(x$chrom))!=0L)
  parts <- split(x,cumsum(new))
  ranges[[label]] <- do.call(rbind,lapply(parts,function(d) {
    start <- min(d$mb)
    end <- max(d$mb)+1L
    excluded <- if (d$chrom[1]=="chr8") sum(pmax(0,pmin(end*1e6,reference$end)-pmax(start*1e6,reference$start))) else 0
    data.frame(method=label,chrom=d$chrom[1],start_mb=start,end_mb=end,
               windows=nrow(d),excluded_bp=excluded,outside_list_bp=(end-start)*1e6-excluded)
  }))
  rest <- subset(t,chrom!="chr8" & is.finite(p))
  best <- rest[which.min(rest$p),]
  summary[[label]] <- data.frame(method=label,tested=sum(is.finite(t$p)),selected=nrow(x),
         elsewhere=sum(x$chrom!="chr8"),closest_chrom=best$chrom,closest_mb=best$mb,
         p=best$p,fwer=best$fwer_perm)
}
print(do.call(rbind,ranges))
print(do.call(rbind,summary))
write_precise(do.call(rbind,ranges),file.path(out,"selected_ranges.tsv"))
write_precise(do.call(rbind,summary),file.path(out,"scan_summary.tsv"))

# 3. The alternative ratio formula changes a Ring1Bmut1 call on
# chr13. Compare every pair and every animal table, retaining
# numerical differences only where present. A window with fewer
# than 16 observations cannot pass both eight-animal thresholds
# under *any* relabeling.
old <- load_genome("historical","pairwise_identity_mine.tsv")
fresh <- load_genome("ratio","pairwise_identity_mine.tsv")
pairs <- merge(old,fresh,by=c("lib1","lib2"),all=TRUE,suffixes=c("_original","_simplified"))
changes <- subset(pairs,is.na(frac_original) | is.na(frac_simplified) |
   carrier_either_original!=carrier_either_simplified | discordant_original!=discordant_simplified)
changes$crosses_0p15 <- with(changes,(frac_original<=.15)!=(frac_simplified<=.15))
print(table(changes$crosses_0p15))
write_precise(changes,file.path(out,"changed_pairs.tsv"))
tests <- merge(historical,alternative,by=key,suffixes=c("_original","_simplified"))
different <- with(tests,mut_carriers_original!=mut_carriers_simplified |
  ctrl_carriers_original!=ctrl_carriers_simplified | xor(is.na(p_original),is.na(p_simplified)) |
  (!is.na(fwer_perm_original) & !is.na(fwer_perm_simplified) & fwer_perm_original!=fwer_perm_simplified))
print(tests[different,])
write_precise(tests[different,],file.path(out,"arithmetic_tests.tsv"))
cat("Saved the two support masks and boundary results in",out,"\n")
