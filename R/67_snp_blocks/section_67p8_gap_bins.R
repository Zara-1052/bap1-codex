# 67_snp_blocks/section_67p8_gap_bins.R
# Where does the pattern in flank-carrying controls separate from the Cre-positive animal?
# Unit    A half-Mb and pooled group of *libraries*, following the exploratory 46–48 Mb comparison.
# Inputs  67p7 animal calls, k6 library counts and archived half-Mb summaries or 67p6 full-site input.
# Outputs 67_snp_blocks/regional/{gap_groups,gap_bins_long,gap_binned_depth,gap_library_depth}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67p8_gap_bins.R

source("shared/precision.R")
out <- Sys.getenv("SNP_REGIONAL_OUTPUT","67_snp_blocks/regional")
site_source <- Sys.getenv("SNP_REGIONAL_INPUT","")
old <- "../reviews/opus_audit/snp_blocks/verify/results/gap_bins.tsv"
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
choices <- read.delim(file.path(out,"gap_choices.tsv"))
segments <- read.delim(file.path(out,"gap_44_49_per_library.tsv"))
k6 <- read.delim(file.path(out,"k6/window_calls.tsv.gz"))
data.table::setDTthreads(1L)

# 1. Select the seven intermediate controls from the preceding
# 46–48 Mb result. Only the chosen representative of each of these
# animals was designated flank control in the original follow-up.
# The Cre-positive control was handled differently. It contributes
# both its linked ub and RNA libraries. Keep these roles explicit.
middle <- subset(choices,segment=="46-48" & chosen & genotype=="ctrl")
flank <- subset(middle,call=="ambiguous")$lib
positive <- subset(middle,call=="carrier")$animal
stopifnot(length(positive)==1L)
samples <- subset(libraries,genotype %in% c("ctrl","mut"),select=c(lib,genotype,assay))
samples$animal <- segments$animal[match(samples$lib,segments$lib)]
samples$grp <- with(samples,ifelse(genotype=="mut",ifelse(lib=="ATACmut1","ATACmut1","mutants"),
                    ifelse(lib %in% flank,"flank_ctrl",ifelse(animal==positive,"crepos_ctrl","other_ctrl"))))
print(subset(samples,grp %in% c("flank_ctrl","crepos_ctrl")))
print(table(samples$grp))
write_precise(samples,file.path(out,"gap_groups.tsv"))

# 2. Full-site calculation. A 1-based SNP exactly at a half-Mb
# boundary belongs to the preceding zero-based bin. Sum the capped
# numerator and depth, not the ratios. The saved report provides
# only three decimal places for this particular result.
if (nzchar(site_source)) {
  x <- readRDS(file.path(site_source,"gap_sites.rds"))
  x$grp <- samples$grp[match(x$lib,samples$lib)]
  x$bin <- ((x$pos1-1L)%/%500000L)/2
  x$cls <- ifelse(x$n_classical>=6L,"k6","k1_5")
  raw <- aggregate(cbind(a,nn)~cls+bin+grp,subset(x,!is.na(grp)),sum)
  raw$alt <- raw$a/raw$nn
  write_precise(raw,file.path(out,"gap_bins_full.tsv"))
  bins <- transform(raw,alt=round(alt,3),nn=round(nn,0))
  bins <- bins[c("cls","bin","grp","nn","alt")]
} else {
  raw <- read.delim(old,na.strings=c("","NA"),check.names=FALSE)
  bins <- do.call(rbind,lapply(unique(samples$grp),function(g)
    data.frame(cls=raw$cls,bin=raw$bin,grp=g,nn=raw[[paste0("reads_",g)]],alt=raw[[g]])))
  bins <- subset(bins,!is.na(nn))
}
print(subset(bins,cls=="k1_5" & bin>=46 & bin<50 & grp=="flank_ctrl"))
write_precise(bins,file.path(out,"gap_bins_long.tsv"))

# 3. Independent checks at the coarser resolutions that survived.
# Reaggregate the available half-Mb totals and the earlier library
# totals separately. The last half of Mb 49 crosses the insertion,
# so 48–49.66 Mb cannot be recreated at this resolution.
aggregate_groups <- function(x) {
  x <- subset(x,!is.na(segment) & !is.na(grp))
  aggregate(cbind(a,nn,uncertainty)~cls+segment+grp,x,sum)
}
bins$segment <- ifelse(bins$cls=="k6",ifelse(bins$bin<50,as.character(floor(bins$bin)),NA),
                ifelse(bins$bin<44,"43-44",ifelse(bins$bin<46,"44-46",
                    ifelse(bins$bin<48,"46-48",NA))))
bins$a <- ifelse(bins$nn>0,bins$alt*bins$nn,0)
bins$uncertainty <- .0005*bins$nn
aggregated <- aggregate_groups(bins)
write_precise(aggregated,file.path(out,"gap_binned_depth.tsv"))

# A separately retained number has a half-unit error in its last
# significant digit. Exact zeros and counts stay exact.
rounding <- function(x) ifelse(is.na(x) | x==0,0,.5*10^(floor(log10(pmax(x,1e-20)))-3))
minority <- subset(segments,segment %in% c("43-44","44-46","46-48"))
one <- with(minority,data.frame(cls="k1_5",segment,lib,nn=reads_capped,
  a=ifelse(reads_capped>0,alt_frac_capped*reads_capped,0),
  uncertainty=rounding(alt_frac_capped)*reads_capped))
common <- subset(k6,chrom=="chr8" & mb>=43 & mb<50)
two <- with(common,data.frame(cls="k6",segment=as.character(mb),lib,nn,a,uncertainty=rounding(a)))
both <- rbind(one,two)
both$grp <- samples$grp[match(both$lib,samples$lib)]
by_library <- aggregate_groups(both)
write_precise(by_library,file.path(out,"gap_library_depth.tsv"))
cat("Saved",nrow(bins),"supported cells and both coarser aggregates in",out,"\n")
