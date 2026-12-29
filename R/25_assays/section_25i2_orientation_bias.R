# 25_assays/section_25i2_orientation_bias.R
# How much does retaining just one template direction change a paired estimate?
# Unit: one library and a numbered genotype pair, repeated by rule.
# Inputs: 25d counts under each rule and 25i1 excluded templates.
# Outputs: tables/direction/ length diagnostics and each raw ratio with
# the historical direction, forward, reverse and full-pair choices.
# Working directory: research/R
# Rscript 25_assays/section_25i2_orientation_bias.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- file.path(assay_root,"direction")
counts <- readRDS(file.path(assay_root,"all_counts.rds"))[input=="lab_bam"]
libs <- unique(counts$library)
by_sign <- setNames(lapply(file.path(out,paste0(libs,".rds")),readRDS),libs)
classes <- class_names[1:7]
cell_names <- paste(rep(class_names,each=4L),rep(overlay_names,8L),sep="__")

# 25i2.1  Separate disagreements by molecule length and date ----
# A forward read 1 need not have positive TLEN. The definition of an
# orientation check therefore matters even if both subsets are near half.
crossed <- rbindlist(lapply(by_sign,"[[","table"))
crossed[,date:=counts$date[match(library,counts$library)]]
contradiction <- crossed[,.(templates=sum(pairs),different=sum(pairs[positive!=forward]),
      fraction=sum(pairs[positive!=forward])/sum(pairs)),by=.(date,start,end)][order(date,start)]
print(contradiction)
write_precise(crossed,file.path(out,"strand_by_length.tsv"))
write_precise(contradiction,file.path(out,"disagreement.tsv"))

# 25i2.2  Count labels again on the negative-TLEN side ----
# The older code dropped this entire side of the library. It must be
# deduplicated within sign to estimate the effect of orientation alone.
other <- rbindlist(lapply(by_sign,function(z)as.data.table(as.list(z$negative))),idcol="library")
for (cls in class_names)
  other[,(cls):=rowSums(.SD),.SDcols=paste(cls,overlay_names,sep="__")]
for (k in overlay_names[-1L]) {
  columns <- paste(class_names,k,sep="__")
  other[,(paste0("ov_",k)):=rowSums(.SD),.SDcols=columns]
  other[,(paste0("rd_",k)):=rowSums(.SD),.SDcols=columns[1:7]]
}
other[,n_unique:=rowSums(.SD),.SDcols=cell_names]
other[,readable_total:=n_unique-unreadable]
other[,version:="negative"]
n_input <- crossed[positive==0L,.(n_raw=sum(pairs),n_mapq30=sum(q30_read1)),by=library]
other <- merge(other,n_input,by="library")
labels <- counts[version=="full",.(library,assay,pair,date,genotype,primary)]
other <- merge(labels,other,by="library")
x <- rbind(counts,other,use.names=TRUE,fill=TRUE)
control <- dcast(x,library~version,value.var="n_raw")
stopifnot(all(control$historical+control$negative==control$read1),
          all(control$forward+control$reverse==control$full))
shared <- dcast(x,library~version,value.var="n_unique")
shared[,duplicate_across_signs:=historical+negative-read1]
shared[,duplicate_across_strands:=forward+reverse-full]
write_precise(shared,file.path(out,"shared_endpoints.tsv"))

# 25i2.3  Obtain a mutant/control log ratio in every rule ----
# Use all midpoint bins in overlay numerators for the original estimates.
# For the RING1B cross-check retain the separate readable numerator and
# the bin-snapped Hox span in addition to the exact intervals.
coordinates <- x[,.(assay,sample=library,genotype,pair,date,version,rows=n_raw,
                    n=readable_total,n_unique,primary)]
for (k in c(classes,"ov_up","ov_down","ov_invariant","rd_up","rd_down","rd_invariant"))
  coordinates[,(k):=x[[k]]/x$readable_total]
coordinates[,quiet:=quiet_genic+quiet_inter]
coordinates[,hox:=x$n_hox/n]
coordinates[,hoxspan:=x$hoxspan/n]
fields <- c(classes,"quiet","ov_up","ov_down","ov_invariant","rd_up","rd_down","hox","hoxspan")
per_pair <- coordinates[,lapply(.SD,function(v)log2(v[genotype=="mut"]/v[genotype=="ctrl"])),
                         by=.(assay,pair,version,primary),.SDcols=fields]
bias <- coordinates[version %in% c("forward","reverse"),lapply(.SD,function(v)
            log2(v[version=="forward"]/v[version=="reverse"])),by=.(assay,sample),.SDcols=fields]
wide <- melt(per_pair,id.vars=c("assay","pair","version","primary"),measure.vars=fields,variable.name="class")
paired <- dcast(wide,assay+pair+primary+class~version,value.var="value")
paired[,half_minus_full:=historical-full]
paired[,forward_minus_positive:=forward-historical]
paired[,sign_difference:=historical-negative]
paired[,strand_difference:=forward-reverse]
paired[,changed_direction:=sign(historical)!=sign(full)]
summary <- paired[,.(mean_full=mean(full),mean_historical=mean(historical),change=mean(half_minus_full),
          largest=max(abs(half_minus_full)),changes=sum(changed_direction),
          largest_strand_substitution=max(abs(forward_minus_positive))),by=.(assay,class)]
print(summary[class %in% c("me3_only","active","hox","quiet")])
write_precise(coordinates,file.path(out,"shares.tsv"))
write_precise(per_pair,file.path(out,"effects.tsv"))
write_precise(bias,file.path(out,"strand_bias.tsv"))
write_precise(paired,file.path(out,"paired_changes.tsv"))
write_precise(summary,file.path(out,"mean_changes.tsv"))
cat("Saved positive-TLEN and forward-strand consequences separately in",out,"\n")
