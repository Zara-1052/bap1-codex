# 92_provenance/section_92g_mixed_peaks.R
# Do H3K27me3-only bins lie in peaks that touch an active mark elsewhere?
# Unit  one control H3K27me3 peak, then one 50 bp bin and its adult H2AK119ub fragments
# Inputs  control BEDs and 22a/22d labels, midpoint counts and library identities
# Outputs  92_provenance/tables/mixed/ with exact and binned peak overlap, territory,
#          control fractions, per-library counts and within-date log2 contrasts
# Working directory  research/R. Rscript 92_provenance/section_92g_mixed_peaks.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/intervals.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/mixed"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- fread(file.path(root,"class_counts.tsv"),colClasses=list(character="date"))
adult <- libraries[mark=="ub" & stage=="adult"]
stopifnot(nrow(adult)==12L,!anyDuplicated(adult$name))

# 92g.1  A peak may cross many bins ---------------------------------------
# The original class tests each 50 bp bin in isolation. A peak-level claim
# requires inspecting activity anywhere within a control H3K27me3 peak.
# The initial review used shared bins. Its verifier required a shared base.
me3 <- read_bed(file.path(epi,"K27me3_ctrl.bed"))
active_names <- c("K27ac","K4me3","ATAC")
active <- rbindlist(lapply(active_names,function(mark)
    read_bed(file.path(epi,paste0(mark,"_ctrl.bed")))[,assay:=mark]))
bin_cover <- function(peaks) {
    peaks[,.(chrom,start=start%/%bin_bp,end=(end-1L)%/%bin_bp+1L)]
}
me3[,peak:=.I]
me3[,shared_bp:=overlaps_bed(me3,active)]
me3[,shared_bin:=overlaps_bed(bin_cover(me3),bin_cover(active))]
stopifnot(!any(me3$shared_bp & !me3$shared_bin))
print(me3[,.N,by=.(shared_bin,shared_bp)])
# Follow one peak whose call depends on rounding to 50 bp boundaries.
example <- me3[shared_bin!=shared_bp][1L]
print(example)
print(active[chrom==example$chrom & start<example$end+50L & end>example$start-50L])
write_precise(me3,file.path(out,"peaks.tsv.gz"))
write_precise(me3[shared_bin!=shared_bp],file.path(out,"changed_peaks.tsv"))

# 92g.2  Count class 6 bins once even if two peaks touch them ---------------
# A bin can straddle two adjacent peaks. Exclude it if any overlapping
# H3K27me3 peak met the chosen mixing rule. Keep bivalent class 5 separate.
# The 22d midpoint vectors retain multiplicity after deduplication by
# chromosome, left edge and span among fragments with MAPQ at least 30.
area <- fragments <- list()
for (chr in mouse_autosomes) {
    label <- readRDS(file.path(root,"labels",paste0(chr,".rds")))$lab
    peaks <- me3[chrom==chr]
    ix <- which(label==6L)
    broad <- overlap_bins(peaks[shared_bin==TRUE],length(label))[ix]
    exact <- overlap_bins(peaks[shared_bp==TRUE],length(label))[ix]
    stopifnot(!any(exact & !broad))
    area[[chr]] <- data.table(chrom=chr,me3_only_bp=bin_bp*length(ix),
            bivalent_bp=bin_bp*sum(label==5L),shared_bin_bp=bin_bp*sum(broad),
            shared_base_bp=bin_bp*sum(exact))
    # Use the control labels from 22a for every genotype and date.
    quiet <- label==0L | label==1L
    readable <- label<7L
    fragments[[chr]] <- rbindlist(lapply(seq_len(nrow(adult)),function(i) {
        lib <- adult[i]
        count <- readRDS(file.path(root,"midpoints",paste0(lib$srr,"_",chr,".rds")))
        stopifnot(length(count)==length(label))
        data.table(chrom=chr,name=lib$name,date=lib$date,genotype=lib$genotype,
                   readable=sum(count[readable]),me3_only=sum(count[ix]),quiet=sum(count[quiet]),
                   shared_bin=sum(count[ix[broad]]),shared_base=sum(count[ix[exact]]))
    }))
    cat(chr,length(ix),"class 6 bins,",sum(broad)-sum(exact),"boundary-dependent bins\n")
}
territory <- rbindlist(area)
by_chrom <- rbindlist(fragments)
print(territory[,lapply(.SD,sum),.SDcols=patterns("_bp$")])
write_precise(territory,file.path(out,"territory.tsv"))
write_precise(by_chrom,file.path(out,"fragments_by_chrom.tsv"))
per_library <- by_chrom[,lapply(.SD,sum),by=.(name,date,genotype),
             .SDcols=c("readable","me3_only","quiet","shared_bin","shared_base")]
n <- match(per_library$name,adult$name)
per_library[,`:=`(orig_me3_only=adult$n_me3_only[n],orig_quiet=adult$n_quiet_inter[n]+adult$n_quiet_genic[n])]
failed <- per_library[me3_only!=orig_me3_only | quiet!=orig_quiet]
if (nrow(failed)) { print(failed[1]); stop("Different class membership from 22d") }
counts <- melt(per_library,id.vars=setdiff(names(per_library),c("shared_bin","shared_base")),
               variable.name="rule",value.name="me3_mixedpart")
counts[,me3_pure:=me3_only-me3_mixedpart]
fractions <- counts[genotype=="ctrl",
     .(equal_libraries=mean(me3_mixedpart/me3_only),pooled=sum(me3_mixedpart)/sum(me3_only)),by=rule]
print(fractions)
write_precise(counts,file.path(out,"library_counts.tsv"))
write_precise(fractions,file.path(out,"control_fractions.tsv"))

# 92g.3  Keep the same readable-fragment denominator for both definitions --
# Estimate each genotype's mean log share within date, then subtract control.
# Finally subtract the quiet-region change measured in the same libraries.
effects <- counts[,lapply(.SD,function(total) {
    x <- log2(total/readable)
    mean(x[genotype=="mut"])-mean(x[genotype=="ctrl"])
}),by=.(rule,date),.SDcols=c("me3_only","me3_pure","me3_mixedpart","quiet")]
effects[,`:=`(binlevel_minus_quiet=me3_only-quiet,peaklevel_minus_quiet=me3_pure-quiet)]
setorder(effects,rule,date)
means <- effects[,lapply(.SD,mean),by=rule,.SDcols=setdiff(names(effects),c("rule","date"))]
print(effects)
print(means)
write_precise(effects,file.path(out,"date_effects.tsv"))
write_precise(means,file.path(out,"mean_effects.tsv"))
cat("Saved both overlap definitions and",nrow(counts),"library comparisons in",out,"\n")
