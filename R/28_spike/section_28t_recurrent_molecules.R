# 28_spike/section_28t_recurrent_molecules.R
# Are identical calibration fragments specific to a library or
# recovered across independent reactions and collection dates?
# Unit: an ordered pair of libraries, then a single shared endpoint set.
# Inputs: 28q mouse diagnostic, 28r read-1 fields and 28s 10 kb counts.
# Outputs: tables/sharing/ read-1 membership, pilot duplicate profiles,
# pairwise sharing, shifted controls and pool-size estimates.
# Working directory: research/R
# Rscript 28_spike/section_28t_recurrent_molecules.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
base <- "28_spike/tables"
assay <- file.path(base,"competitive/connected")
out <- file.path(base,"sharing")
dir.create(out,showWarnings=FALSE)
pilot <- fread(file.path(assay,"pilot/library_summary.tsv"))
expanded <- fread(file.path(assay,"expansion/library_summary.tsv"))
all <- unique(rbind(expanded,pilot),by="library")
mouse <- fread(file.path(base,"mouse/mouse_depths.tsv"))
coordinates <- intervals <- diagnostics <- list()

# 28t.1  Count recurrent coordinates before the competitive screen ----
# This assay deliberately uses only read-1 MAPQ. Both mates passed
# the original proper-pair requirement. No mask or margin is used.
for (lib in all$library) {
  x <- readRDS(file.path(assay,"scores",paste0(lib,".rds")))
  high <- x[read1_mapq>=30L]
  ecoli <- high[species=="ecoli"]
  span <- unique(ecoli[,.(start=read1_left,end=read1_left+read1_width)])
  stopifnot(all(span$start>=0L),all(span$end<1e7))
  # A 10^7 radix is larger than the chromosome. The largest combined
  # index is less than 2^53, so every endpoint pair is exact as double.
  coordinates[[lib]] <- span$start*1e7+span$end
  intervals[[lib]] <- cbind(library=lib,span)
  q <- quantile(ecoli$read1_width,c(.25,.5,.75),names=FALSE)
  fly <- high[species=="fly"]
  focus <- fly$contig=="fly_chrX" & fly$read1_start>16486000L & fly$read1_start<16488000L
  diagnostics[[lib]] <- data.table(library=lib,ecoli_pairs_mapq30=nrow(ecoli),ecoli_distinct=nrow(span),
     ecoli_frag_q25=q[1L],ecoli_frag_median=q[2L],ecoli_frag_q75=q[3L],
     fly_chrX_16486k_pairs_mapq30=sum(focus),fly_other_pairs_mapq30=sum(!focus))
}
sizes <- rbindlist(diagnostics)
sizes[mouse,on="library",c("mouse_sub_pairs","mouse_sub_dup_fraction","mouse_frag_q25","mouse_frag_median","mouse_frag_q75"):=
      list(i.n_concordant,i.mouse_sub_dup_fraction,i.mouse_frag_q25,i.mouse_frag_median,i.mouse_frag_q75)]
write_precise(rbindlist(intervals),file.path(out,"fragment_coordinates.tsv.gz"))
write_precise(sizes[,.(library,ecoli_pairs_mapq30,ecoli_distinct)],file.path(out,"ecoli_distinct_fragments.tsv"))
write_precise(sizes,file.path(out,"all_diagnostics.tsv"))
fields <- c("library","mouse_frag_q25","mouse_frag_median","mouse_frag_q75","ecoli_frag_q25",
            "ecoli_frag_median","ecoli_frag_q75","fly_chrX_16486k_pairs_mapq30","fly_other_pairs_mapq30")
write_precise(sizes[library %in% pilot$library,..fields],file.path(out,"extra_diagnostics.tsv"))

# 28t.2  Compare each pilot library with the union of the other five ----
# A seven-base translation of both endpoints preserves lengths and
# approximately preserves the genomic profile, but breaks exact reuse.
shift7 <- 7*1e7+7
duplicate <- list()
for (lib in pilot$library) {
  others <- setdiff(pilot$library,lib)
  pool <- unique(unlist(coordinates[others],use.names=FALSE))
  a <- coordinates[[lib]]
  shared <- sum(a %in% pool)
  control <- sum(a %in% (pool+shift7))
  duplicate[[lib]] <- sizes[library==lib,.(library,ecoli_pairs=ecoli_pairs_mapq30,ecoli_unique=ecoli_distinct,
      ecoli_dup_fraction=1-ecoli_distinct/ecoli_pairs_mapq30,unique_shared_with_other_libs=shared,
      frac_unique_shared=shared/length(a),frac_shared_if_shifted_7bp=control/length(a),
      mouse_sub_pairs,mouse_sub_dup_fraction)]
}
pilot_sharing <- rbindlist(duplicate)
print(pilot_sharing[,.(library,frac_unique_shared,frac_shared_if_shifted_7bp)])
write_precise(pilot_sharing,file.path(out,"duplicate_sharing.tsv"))

# The complementary profile comparison uses the competitive paired
# and unique-endpoint count matrix, restricted to unmasked full bins.
bins <- fread(file.path(base,"coverage/pilot/ecoli_bins_10kb_unique.tsv"))
pilot_ids <- sort(pilot$library)
y <- as.matrix(bins[in_mask==FALSE & start<4640000L,..pilot_ids])
profile <- log(sweep(y+.5,2L,colSums(y),"/"))
correlations <- cor(profile)
write_precise(data.table(library=rownames(correlations),correlations),
              file.path(out,"ecoli_bin_profile_correlation.tsv"))

# 28t.3  Compare every ordered pair and the equal-probability pool model ----
# Reversing the two libraries changes the sharing denominator.
# For the pool estimate count a pair once. Require at least 100
# matches. Unequal sampling probabilities can depress this estimate.
libraries <- names(coordinates)
dates <- setNames(all$collection_date,all$library)
pairs <- list()
for (a in libraries) for (b in setdiff(libraries,a)) {
  first <- coordinates[[a]]
  second <- coordinates[[b]]
  matches <- sum(first %in% second)
  shifted <- sum(first %in% (second+shift7))
  pairs[[paste(a,b)]] <- data.table(a,b,same_date=dates[a]==dates[b],na=length(first),nb=length(second),
     shared=matches,shifted,share=matches/max(1L,length(first)),shift7=shifted/max(1L,length(first)))
}
all_pairs <- rbindlist(pairs)
estimates <- all_pairs[match(a,libraries)<match(b,libraries) & shared>=100L,
        .(a,b,na,nb,shared,N_hat=as.numeric(na)*nb/shared)]
stopifnot(nrow(all_pairs)==length(libraries)*(length(libraries)-1L))
print(all_pairs[,.(pairs=.N,median=median(share),min=min(share),max=max(share),max_shift=max(shift7)),by=same_date])
print(quantile(estimates$N_hat))
write_precise(all_pairs,file.path(out,"ecoli_share_pairs.tsv"))
write_precise(estimates,file.path(out,"ecoli_pool_size_lincoln_petersen.tsv"))
for (metric in c("share","shift7")) {
  wide <- dcast(all_pairs,a~b,value.var=metric)
  setnames(wide,"a","library")
  setcolorder(wide,c("library",libraries))
  suffix <- if(metric=="share") "" else "_shift7"
  write_precise(wide[match(libraries,library)],file.path(out,paste0("ecoli_share_matrix",suffix,".tsv")))
}
cat("Saved pilot diagnostics and pairwise sharing in",out,"\n")
