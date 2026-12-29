# 67_snp_blocks/section_67m4_bap1_power.R
# Could a 129-like chromosome around Bap1 have gone unnoticed for lack of sequence?
# Unit    One library, with two distinct definitions of 129-associated sites and duplicate filtering.
# Inputs  67g2 dosage, retained shared depths, archived 129 site aggregates or 67m regenerated counts.
# Outputs 67_snp_blocks/tables/{bap1_support,local_power_methods,background_rates,base_rate_summary}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67m4_bap1_power.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
root <- "../reviews/opus_audit/snp_blocks"
regenerated <- Sys.getenv("SNP_SUBSTRAIN","")
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
data.table::setDTthreads(1L)

# 1. Distinguish a sparse read tally from an independently rebuilt
# dosage call. Use exact chromosome and integer Mb keys in both paths.
if (nzchar(regenerated)) {
  d <- read.delim(file.path(regenerated,"windows.tsv.gz"))
  local <- read.delim(file.path(regenerated,"ancestry_depth.tsv"))
  rate <- read.delim(file.path(regenerated,"site_background.tsv"))
} else {
  d <- read.delim("67_snp_blocks/from_scores/dosage_paths.tsv.gz")
  fields <- c("lib","chrom","mb","shared_site_reads","shared_site_alt_frac")
  x <- data.table::fread(file.path(root,"results/windows.tsv.gz"),select=fields,data.table=FALSE,na.strings=c("","NA"))
  stopifnot(identical(d$lib,x$lib),identical(d$chrom,x$chrom),identical(d$mb,x$mb))
  d[fields[4:5]] <- x[fields[4:5]]
  local <- data.table::fread(file.path(root,"results/bap1_power_by_library.tsv"),
                 select=c("lib","genotype","sites_with_reads","reads","alt_reads"),data.table=FALSE)
  rate <- data.table::fread(file.path(root,"results/background_by_library.tsv"),
                 select=c(1L,3L),data.table=FALSE)
  names(rate) <- c("lib","other_base_rate")
}
stopifnot(identical(local$lib,libraries$lib),identical(local$genotype,libraries$genotype))
auto <- subset(d,chrom!="chrX")
auto$dose[auto$shared_site_reads<10] <- NA_integer_
near <- subset(auto,chrom=="chr14" & mb %in% 30:31)
counts <- lapply(libraries$lib,function(id) {
  z <- subset(near,lib==id)
  z <- z[order(z$mb),]
  symbols <- ifelse(is.na(z$dose),"nan",sprintf("%.1f",z$dose))
  data.frame(lib=id,shared_site_reads_w30_31=sum(z$shared_site_reads),
    dose_w30_31=paste(symbols,collapse=","),measured=sum(!is.na(z$dose)),
    carriers=sum(z$dose>0,na.rm=TRUE))
})
support <- cbind(local,do.call(rbind,counts)[-1L])
print(support[order(support$reads)[1:5],])
print(table(support$measured,support$carriers))
write_precise(support,file.path(out,"bap1_support.tsv"))

# 2. The independent reviewer omitted sites carried by *either* B6
# substrain and retained PCR copies in the pileup counts. These two
# changes cannot be separated from the surviving aggregate files.
other <- read.delim(file.path(root,"verify/results/k6/bap1_129.tsv"))
methods <- rbind(data.frame(method="deduplicated",local),
   with(other,data.frame(method="pileup",lib,genotype,sites_with_reads=sites,reads=n,alt_reads=nalt)))
by_method <- do.call(rbind,lapply(split(methods,methods$method),function(x)
   data.frame(method=x$method[1],libraries=nrow(x),min_library=x$lib[which.min(x$reads)],
    minimum=min(x$reads),median=median(x$reads),non_reference=sum(x$alt_reads),
    reads=sum(x$reads),fraction=sum(x$alt_reads)/sum(x$reads))))
print(by_method)
write_precise(by_method,file.path(out,"local_power_methods.tsv"))
write_precise(methods,file.path(out,"local_power_libraries.tsv"))

# 3. At autosomal windows called B6, ALT observations should be
# rare. The published background includes B6-state windows even when
# they failed the later measurement requirement. Show both versions.
# Unassigned bases use a different denominator across all usable sites.
baseline <- subset(auto,state=="B6")
frequencies <- do.call(rbind,lapply(sort(libraries$lib,method="radix"),function(id) {
  x <- baseline[baseline$lib==id,]
  a <- with(x,shared_site_alt_frac*shared_site_reads)
  use <- x$shared_site_reads>=10
  data.frame(lib=id,all_windows=nrow(x),measured=sum(use),
    b6window_shared_alt=sum(a,na.rm=TRUE)/sum(x$shared_site_reads),
    depth_screened=sum(a[use],na.rm=TRUE)/sum(x$shared_site_reads[use]),
    other_base_rate=rate$other_base_rate[match(id,rate$lib)])
}))
frequencies$group <- ifelse(startsWith(frequencies$lib,"H3K27me1"),"me1",
                     ifelse(frequencies$lib=="ATACmut1","ATACmut1","other"))
summary <- do.call(rbind,lapply(split(frequencies,frequencies$group),function(x)
  data.frame(group=x$group[1],n=nrow(x),low=min(x$b6window_shared_alt),high=max(x$b6window_shared_alt),
    low_oth=min(x$other_base_rate),high_oth=max(x$other_base_rate),
    max_depth_change=max(abs(x$depth_screened-x$b6window_shared_alt)))))
print(summary)
write_precise(frequencies,file.path(out,"background_rates.tsv"))
write_precise(summary,file.path(out,"base_rate_summary.tsv"))
cat("Raw site-level support requires all of 67d/f. Library-level comparisons saved in",out,"\n")
