# 29_parmar_method/section_29pm05_tally_choices.R
# Which discrepancies reflect bin width, text rounding or a neighboring sample?
# Unit    one peak or transcript span measured in a single BigWig
# Inputs  29pm01–03, physical deepTools text files and the original UCSC BED strands
# Outputs tallies and signal matrices by format, placement and genomic width
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm05_tally_choices.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
dest <- file.path(out,"deepTools")
libraries <- fread(file.path(out,"libraries.tsv"))
regions <- fread(file.path(out,"eligibility.tsv.gz"))
measurements <- readRDS(file.path(out,"measurements.rds"))
pilot <- fread(file.path(out,"matrix_tallies.tsv.gz"))
coding <- "/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed"

# 29pm05.1  What does the lab's text file actually contain? ----
# The text output rounds each bin to four significant digits. The
# compressed matrix instead records six decimal places. Read both
# before interpreting the overlapping 2,001-column tally.
tabulated_sums <- function(panel) {
  path <- file.path(dest,paste0(panel,".tab"))
  lines <- readLines(path)
  header <- strsplit(lines[3L],"\t",fixed=TRUE)[[1L]]
  cells <- strsplit(lines[-(1:3)],"\t",fixed=TRUE)
  bins <- t(vapply(cells,as.numeric,numeric(24000L)))
  stopifnot(length(header)==ncol(bins)+1L,
            identical(header[-1L],rep(libraries$label,each=2000L)))
  rbindlist(lapply(seq_len(nrow(libraries)),function(j) {
    first <- (j-1L)*2000L+1L
    last <- j*2000L
    data.table(lib=libraries$lib[j],tab=rowSums(bins[,first:last]),
              tab_lab=rowSums(bins[,first:min(last+1L,ncol(bins))]))
  }))
}
tab_cells <- rbindlist(list(pilot=tabulated_sums("pilot"),validation=tabulated_sums("validation")),idcol="panel")
stopifnot(identical(tab_cells$panel,pilot$panel),identical(tab_cells$lib,pilot$lib))
pilot[,c("tab","tab_lab"):=tab_cells[,.(tab,tab_lab)]]
print(pilot[,.(zero_to_nonzero=sum(correct==0 & tab_lab>0),largest_abs=max(abs(correct-tab)),
              affected=sum(abs(correct-tab)>1e-10)),by=panel])
write_precise(pilot,file.path(out,"two_formats.tsv.gz"))

# 29pm05.2  Separate rounding, an added bin and the order of animals ----
# Direction matters only for the extra bin. A minus-strand gene
# starts its output with its rightmost scaled bin. The small
# validation panel was an unstranded three-column BED.
strands <- fread(coding,header=FALSE,select=c(1:3,6),col.names=c("chrom","start","end","strand"))
gene_rows <- which(regions$set=="pcgenes")
keys <- c("chrom","start","end")
stopifnot(all(vapply(keys,function(q) identical(strands[[q]],regions[[q]][gene_rows]),TRUE)))
reversed <- rep(FALSE,nrow(regions))
reversed[gene_rows] <- strands$strand=="-"
first_tab <- measurements$left
first_tab[reversed,] <- measurements$right[reversed,]
first_gz <- measurements$mat_first
first_gz[reversed,] <- measurements$mat_last[reversed,]
grouped <- seq_len(nrow(libraries))
interleaved <- as.vector(rbind(1:6,7:12))
# Return columns in the same control-first order after the
# grouping-specific overlap. The final column gains no extra bin.
overlap_tally <- function(signal,first,order) {
  current <- head(order,-1L)
  following <- tail(order,-1L)
  signal[,current] <- signal[,current]+first[,following]
  signal
}
versions <- list(
   scaled=measurements$precise,
   compressed=measurements$mat,
   compressed_overlap=overlap_tally(measurements$mat,first_gz,grouped),
   text=measurements$tab,
   text_grouped_overlap=overlap_tally(measurements$tab,first_tab,grouped),
   text_alternating_overlap=overlap_tally(measurements$tab,first_tab,interleaved)
)
saveRDS(versions,file.path(out,"format_variants.rds"))

# 29pm05.3  Distinguish one unequal-width mean from the mean of all bases ----
# First use the unique-coordinate inner join of the historical
# comparison. Then retain all original BED rows. A log ratio is
# defined only where both signals are positive.
comparison <- list()
for (panel in unique(regions$set)) {
  rows <- which(regions$set==panel & regions$keep)
  for (include_duplicates in c(FALSE,TRUE)) {
    i <- rows
    if (!include_duplicates) i <- i[!duplicated(regions[i,..keys])]
    ratio <- log2(measurements$precise[i,]/(2000*measurements$mean[i,]))
    ratio[!is.finite(ratio)] <- NA_real_
    # Use the population SD across available libraries, dividing by
    # n as in the historical per-region diagnostic.
    dispersion <- sqrt(rowMeans((ratio-rowMeans(ratio,na.rm=TRUE))^2,na.rm=TRUE))
    comparison[[paste(panel,include_duplicates)]] <- data.table(set=panel,duplicates=include_duplicates,
       rows=length(i),positive=sum(is.finite(ratio)),median=median(ratio,na.rm=TRUE),
       within_01=mean(abs(ratio)<.01,na.rm=TRUE),within_05=mean(abs(ratio)<.05,na.rm=TRUE),
       largest=max(abs(ratio),na.rm=TRUE),median_sd=median(dispersion,na.rm=TRUE),
       p99_sd=quantile(dispersion,.99,na.rm=TRUE))
    if (!include_duplicates) {
      d <- cbind(regions[i,.(set,row,chrom,start,end,width)],as.data.table(ratio))
      write_precise(d,file.path(out,paste0(panel,"_width_effect.tsv.gz")))
      print(d[,{
         change <- abs(unlist(.SD,use.names=FALSE))
         list(cells=sum(!is.na(change)),median=median(change,na.rm=TRUE),
              p99=quantile(change,.99,na.rm=TRUE))
      },by=.(width_bin=cut(width,c(0,2000,10000,Inf),right=FALSE)),.SDcols=libraries$lib])
    }
  }
}
agreement <- rbindlist(comparison)
print(agreement)
write_precise(agreement,file.path(out,"width_contrast.tsv"))
cat("Saved two output formats, alternate tallies and width comparisons in",out,"\n")
