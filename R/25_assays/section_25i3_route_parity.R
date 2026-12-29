# 25_assays/section_25i3_route_parity.R
# How did the original conversion and the two-mate route differ in each mark?
# Unit: 32 BAM libraries and 16 same-date genotype pairs.
# Inputs: 25d detailed counts and the 25i1 template cross-tabulation.
# Outputs: tables/direction/ fragment_parity_libraries.tsv,
# fragment_parity_effects.tsv and a paired MAPQ comparison.
# Working directory: research/R
# Rscript 25_assays/section_25i3_route_parity.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("22_ubiquitin/bin_annotations.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- file.path(assay_root,"direction")
counts <- readRDS(file.path(assay_root,"all_counts.rds"))[input=="lab_bam"]
cross <- fread(file.path(out,"strand_by_length.tsv"))
definitions <- c(opus="historical",full="full",full_fwd1="forward")

# 25i3.1  Identify the overlapping molecules from the two flags ----
# Each counted template has a positive-TLEN indicator, strand and both
# mapping qualities. Every original row is in the full set by construction.
# If the total numbers differ, the multisets cannot be equal, even when
# several PCR copies have identical coordinates. This was true in all 32.
registered <- counts[version=="full",.(library,name,mark,date,pair,unit,genotype)]
registered[mark=="ring1b",pair:=unit]
registered[mark!="ring1b",mark:=paste0(mark,"_P12")]
registered[,opus_path:=file.path(work,"retained/opus/fragments",paste0(name,".parquet"))]
registered[,full_path:=file.path(work,fcase(mark=="ac_P12","retained/fragments/original",
              mark=="ub_P12","scratch/opus/other_assays/fragments",default="retained/polycomb/bam_fragments"),
              paste0(library,".parquet"))]
# These are the input basenames at the time of the comparison. The
# original Opus files now reside in fragments_halfpair_superseded.
depth <- cross[,.(n_opus=sum(pairs[positive==1L]),n_full=sum(pairs),
           n_full_fwd_r1=sum(pairs[forward==1L]),positive_in_all=sum(pairs[positive==1L & forward %in% 0:1]),
           read1_only_q30=sum(q30_read1-q30_both),positive_read1_only_q30=sum((q30_read1-q30_both)[positive==1L]),
           different_strand_and_sign=sum(pairs[positive!=forward])),by=library]
stopifnot(all(depth$n_opus!=depth$n_full_fwd_r1))
depth[,frac_retained:=n_opus/n_full]
depth[,opus_equals_full_fwd_r1_multiset:=n_opus==n_full_fwd_r1]
depth[,frac_opus_keys_in_full:=positive_in_all/n_opus]
print(depth[,.(templates=sum(n_full),positive=sum(n_opus),disagree=sum(different_strand_and_sign),
                quality_changes=sum(read1_only_q30))])
write_precise(depth,file.path(out,"paired_quality.tsv"))
data <- merge(registered,depth[,!c("positive_in_all","read1_only_q30","positive_read1_only_q30",
                                    "different_strand_and_sign")],by="library")

# 25i3.2  Recompute composition under the historical three definitions ----
# On directional halves collapse only after applying the subset. Keep
# the historical index-based label 260430_pair5 in this table.
contrasts <- list()
for (variant in names(definitions)) {
  rows <- counts[version==definitions[variant]][match(data$library,library)]
  stopifnot(identical(rows$library,data$library))
  data[,(paste0(variant,"_n_rule")):=rows$n_unique]
  for (label in class_names) data[,(paste(variant,label,sep="_")):=rows[[label]]]
  fractions <- data[,.(mark,unit=pair,genotype)]
  for (label in class_names[1:7]) fractions[,(label):=rows[[label]]/rows$readable_total]
  fractions[,quiet:=quiet_inter+quiet_genic]
  effects <- fractions[,lapply(.SD,function(x)mean(log2(x[genotype=="mut"]))-mean(log2(x[genotype=="ctrl"]))),
                       by=.(mark,unit),.SDcols=c(class_names[1:7],"quiet")]
  effects[,me3_only_minus_quiet:=me3_only-quiet]
  mean_over_pairs <- effects[,c(list(unit="mean"),lapply(.SD,mean)),by=mark,
                             .SDcols=c(class_names[1:7],"quiet","me3_only_minus_quiet")]
  contrasts[[variant]] <- rbind(effects,mean_over_pairs,use.names=TRUE)
}
answer <- rbindlist(contrasts,idcol="version")
print(answer[unit=="mean",.(mark,version,active,me3_only,quiet,me3_only_minus_quiet)])
write_precise(data[,!c("library","unit")],file.path(out,"fragment_parity_libraries.tsv"))
write_precise(answer,file.path(out,"fragment_parity_effects.tsv"))
cat("Saved three input definitions and the direct quality comparison in",out,"\n")
