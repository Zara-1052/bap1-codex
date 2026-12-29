# 26_igg/section_26t_sex_dosage.R
# Is sex-chromosome coverage informative in these control tracks?
# Unit: one BigWig and one 10 kb window in the short arm of chrY.
# Inputs: 26r and 24e4 base-weighted integrals, 20a sex labels,
# 04 reference sequence totals and the laboratory masked FASTA.
# Outputs: tables/identity/ sex-calibration denominators, individual
# Y-window integrals, ratios and concentration in the highest ten.
# Working directory: research/R
# Rscript 26_igg/section_26t_sex_dosage.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
out <- "26_igg/tables/identity"
fasta <- Sys.getenv("BAP1_MASKED_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
reference <- fread("04_reference/tables/sequence.tsv")
registration <- fread("20_fragments/tables/public_metadata.tsv",na.strings="NA")
igg <- fread(file.path(out,"contig_signal.tsv"))
ub <- readRDS("24_scale/tables/trace/native_ub.rds")
tracks <- c(igg_paths(),ub_paths())
boundaries <- seq.int(500000L,3000000L,by=10000L)

# 26t.1  Correct for readable bases, keeping the Y interval fixed ----
# The earlier reference comparison counted every masked N. Here only
# the short-arm Y interval needs a new base count.
nonN <- reference[,.(chrom,readable=length-N_historical)]
auto <- sum(as.numeric(nonN[chrom %in% mouse_autosomes,readable]))
x <- nonN[chrom=="chrX",readable]
y <- readable_bases(fasta,"chrY",min(boundaries),max(boundaries))
print(c(autosomal=auto,chrX=x,chrY_short=y))
stopifnot(length(x)==1L,y>0)
denominators <- data.table(region=c("autosomes","chrX","chrY_500000_3000000"),bases=c(auto,x,y))
write_precise(denominators,file.path(out,"readable.tsv"))

# 26t.2  Keep the original whole-interval numerator ----
# The numerator sums all signal, including coverage over masked bases.
# Track numbering is the assignment used in this exploratory check.
registry <- as.data.table(ub$track)
totals <- as.data.table(ub$totals)
totals[,path:=registry$path[match(track,registry$track)]]
measurements <- windows <- list()
for (name in names(tracks)) {
  path <- tracks[[name]]
  if (name %in% names(igg_paths())) {
    source <- igg[track==name,.(chr=chrom,T_all=area)]
    sex <- "unknown"
  } else {
    source <- totals[totals$path==tracks[[name]],.(chr,T_all)]
    public <- sub("H2AK119ub","H2AK119ubLate",name)
    sex <- registration[public_name==public,sex]
  }
  stopifnot(all(c(mouse_autosomes,"chrX") %in% source$chr),length(sex)==1L)
  all_bp <- sum(as.numeric(source[chr %in% mouse_autosomes,T_all]))
  chrX <- source[chr=="chrX",T_all]
  curve <- chromosome_curve(path,"chrY")
  chrY <- diff(at_boundary(curve,boundaries))
  largest <- order(chrY,decreasing=TRUE)[1:10]
  windows[[name]] <- data.table(track=name,start=head(boundaries,-1L),end=tail(boundaries,-1L),area=chrY,
                        top=seq_along(chrY) %in% largest)
  baseline <- all_bp/auto
  measurements[[name]] <- data.table(track=name,sex,x_ratio=chrX/x/baseline,y_ratio=sum(chrY)/y/baseline,
                y_top10_share=sum(chrY[largest])/sum(chrY),y_windows_nonzero=sum(chrY>0))
}
result <- rbindlist(measurements)
print(result)
print(result[,.(min_X=min(x_ratio),max_X=max(x_ratio),min_Y=min(y_ratio),max_Y=max(y_ratio)),by=sex])
write_precise(result,file.path(out,"sex_calibration.tsv"))
write_precise(rbindlist(windows),file.path(out,"Y_windows.tsv.gz"))
cat("Saved X and Y dosage checks in",out,"\n")
