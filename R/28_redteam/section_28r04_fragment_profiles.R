# 28_redteam/section_28r04_fragment_profiles.R
# Are the mutant and control libraries equally digested?
# Unit    an autosomal high-quality unique fragment, summarized by library and date
# Inputs  67r1 fragment histograms, 20a public metadata and 28r04a per-base counts
# Outputs 28_redteam/tables historical, exact and date-level length summaries
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r04_fragment_profiles.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
counts <- "67_snp_blocks/redteam/counts"
out <- "28_redteam/tables"
metadata <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
files <- list.files(counts,pattern="^elem_.*[.]tsv[.]gz$")
runs <- sub("[.]tsv[.]gz$","",sub("^elem_","",files))
samples <- metadata[run_accession %in% runs,.(srr=run_accession,public_name,
       mark=sub("(Ctrl|Mut).*","",public_name),genotype=ifelse(grepl("Mut",public_name),"mut","ctrl"),
       date=collection_date,sex)]
stopifnot(!anyDuplicated(samples$srr),setequal(samples$srr,runs),!anyNA(samples$date))
print(samples[,.(libraries=.N),by=.(mark,date,genotype)])
setorder(samples,srr)

# 28r04.1  Recreate the historical interpolation and 10 bp groups ----
# Histograms include all high-quality nonduplicated fragments. The
# per-class denominator in the next section additionally requires a
# readable midpoint, so it should usually be smaller.
histogram <- rbindlist(lapply(runs,function(s) fread(file.path(counts,paste0("hist_",s,".tsv")))))
historical <- histogram[,.(sub=sum(n[len_bin10<120L])/sum(n),
         mono=sum(n[len_bin10>=120L & len_bin10<=250L])/sum(n),
         di=sum(n[len_bin10>250L])/sum(n),
         median_len=approx(cumsum(n)/sum(n),len_bin10+5,xout=.5,ties=max)$y),by=srr]
historical <- merge(historical,samples,by="srr")
write_precise(historical,file.path(out,"histogram_unrounded.tsv"))
# The pairwise regression actually received four-decimal fractions.
display <- copy(historical)
fields <- c("sub","mono","di","median_len")
display[,(fields):=lapply(.SD,round,4),.SDcols=fields]
fwrite(display,file.path(out,"claim2_fragment_length_by_library.tsv"),sep="\t")

# 28r04.2  Apply the stated 120–250 bp rule to lengths before grouping ----
# The bin *labelled* 250 includes 251–259. The exact fragment counts
# distinguish these and give a sample median without interpolation.
lengths <- fread(file.path(out,"lengths_by_base.tsv.gz"))
frequencies <- lengths[,.(n=sum(n)),by=.(srr,span)][order(srr,span)]
exact_median <- function(span,n) {
  ranks <- c(floor((sum(n)+1)/2),ceiling((sum(n)+1)/2))
  mean(span[findInterval(ranks-1,cumsum(n))+1L])
}
exact <- frequencies[,.(sub=sum(n[span<120L])/sum(n),
        mono=sum(n[span %between% c(120L,250L)])/sum(n),
        di=sum(n[span>250L])/sum(n),median_len=exact_median(span,n)),by=srr]
exact <- merge(exact,samples,by="srr")
difference <- merge(historical,exact,by=c("srr","public_name","mark","genotype","date","sex"),
                    suffixes=c("_hist","_exact"))
difference[,moved_fraction:=mono_hist-mono_exact]
difference[,median_error_bp:=median_len_hist-median_len_exact]
print(difference[mark=="H2AK119ubLate",.(public_name,sub_exact,mono_hist,mono_exact,
                                        moved_fraction,median_len_hist,median_len_exact)])
write_precise(exact,file.path(out,"exact_lengths.tsv"))
write_precise(difference,file.path(out,"length_discrepancies.tsv"))

# 28r04.3  A date can have one or two libraries of a genotype ----
# Average the fractions and median lengths within genotype before taking
# mutant minus control. The two length definitions have the same sub count.
date_gaps <- function(values) {
  values[mark=="H2AK119ubLate",.(
      sub_ctrl=mean(sub[genotype=="ctrl"]),sub_mut=mean(sub[genotype=="mut"]),
      median_ctrl=mean(median_len[genotype=="ctrl"]),median_mut=mean(median_len[genotype=="mut"])),
      by=date][,.(date,sub_ctrl,sub_mut,median_ctrl,median_mut,
                  sub_diff_mut_minus_ctrl=sub_mut-sub_ctrl,median_diff=median_mut-median_ctrl)]
}
dates <- rbindlist(list(histogram=date_gaps(historical),exact=date_gaps(exact)),idcol="measurement")
print(dates)
write_precise(dates,file.path(out,"date_digestion.tsv"))
cat("Saved fragment-length comparisons in",out,"\n")
