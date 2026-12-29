# 29_parmar_method/section_29pm09b_double_normalization.R
# Historical diagnostic only. What changed after withdrawing the double depth division?
# Unit    one library and one collection in the earlier verification
# Inputs  29pm09 totals and corrected offsets
# Outputs withdrawn Welch test and date-level consequences beside the valid alternatives
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm09b_double_normalization.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
paired <- fread(file.path(out,"paired_depth.tsv"),colClasses=list(character="date"))
correct <- fread(file.path(out,"offsets.tsv"))
mutant <- paired$genotype=="mut"
dest <- file.path(out,"history")
dir.create(dest,showWarnings=FALSE)

# 29pm09b.1  Recreate the withdrawn estimate explicitly ----
# The plotted tracks had already been normalized for mapped reads.
# Dividing again by the number of fragments puts an additional inverse
# depth term in the comparison. It cannot identify a physical change.
paired[,invalid_log2:=log2(track_total/midpoints)]
earlier <- t.test(paired$invalid_log2[mutant],paired$invalid_log2[!mutant],var.equal=FALSE)
print(earlier)
welch <- data.table(t=unname(earlier$statistic),df=unname(earlier$parameter),p=earlier$p.value,
  low=earlier$conf.int[1],high=earlier$conf.int[2],
  mutant=earlier$estimate[1],control=earlier$estimate[2])
write_precise(welch,file.path(dest,"invalid_welch.tsv"))

# 29pm09b.2  Compare each date with the two corrected regional offsets ----
# In the current comparison the numerator and denominator measure
# exactly the same regions, and midpoint counts are first put on a
# per-million scale. The separate midpoint model never used this offset.
by_date <- paired[,.(withdrawn=mean(invalid_log2[genotype=="mut"])-
           mean(invalid_log2[genotype=="ctrl"])),by=date]
by_date <- rbind(by_date,data.table(date="pooled",withdrawn=diff(rev(earlier$estimate))))
effects <- merge(by_date,dcast(correct,date~basis,value.var="offset"),by="date")
stopifnot(max(abs(effects$withdrawn-(effects$track_total-effects$midpoints)))<1e-12)
effects[,c("peak_change","gene_change"):=list(me3late_per_cpm-withdrawn,pcgenes_per_cpm-withdrawn)]
print(effects[,.(date,withdrawn,me3late_per_cpm,pcgenes_per_cpm,peak_change,gene_change)])
write_precise(effects,file.path(dest,"withdrawn_and_corrected.tsv"))
cat("Saved the superseded estimate separately in",dest,"\n")
