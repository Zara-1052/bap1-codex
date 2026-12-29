# 26_igg/section_26x_atoh1.R
# Is the sharp 3-prime Atoh1 signal ordinary for an active region?
# Compare the same IgG profile with P12 acetylated sites and other marks.
# Unit: one 1.5 kb central region or a 500 bp profile bin.
# Inputs: 26r IgG grid, P12 full-width H3K27ac calls, blacklist,
# 12 other controls, 4 ATAC files and the laboratory masked FASTA.
# Outputs: tables/atoh1/ all peak scores, boundary sensitivities,
# weighted profiles and the direct 500 bp replicate check.
# Working directory: research/R
# Rscript 26_igg/section_26x_atoh1.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
source("27_esc/window_features.R")
root <- "26_igg/tables"
out <- file.path(root,"atoh1")
dir.create(out,showWarnings=FALSE)
tracks <- igg_paths()
repo <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
fasta <- Sys.getenv("BAP1_MASKED_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
marks <- file.path(Sys.getenv("BAP1_MEDIA","/media/rs_256"),"anjali_tests/pearson_corr")
plots <- Sys.getenv("BAP1_PLOT_DIR","/data/rs_256/genomewide_plots")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
lengths <- fread(file.path(root,"identity/contig_signal.tsv"))[track=="IgGnegCtrl1",.(chrom,bp)]
mask <- read_bed(file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed"))
start <- 64725000L
end <- 64735000L
pad <- 1000000L
hot <- c(64733500L,64735000L)

# 26x.1  Translate the DiffBind coordinates before finding peak centers ----
# The original check kept the starts as written. These three exports
# are one-based inclusive. Subtract one from the left coordinate only
# to compare that convention with a zero-based half-open interval.
peaks <- rbindlist(lapply(c("up","down","invariant"),function(type) {
  path <- file.path(repo,"early-modality/data/fullpeak",paste0("P12_H3K27ac_fullpeak_",type,".bed"))
  x <- fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
  x[,cls:=type]
}))
peaks[,row:=.I]
write_precise(peaks[!chrom %in% mouse_autosomes],file.path(out,"nonautosomes.tsv"))
peaks <- peaks[chrom %in% mouse_autosomes]
versions <- list(historical=peaks,converted=copy(peaks)[,start:=start-1L])
candidate <- list()
for (rule in names(versions)) {
  x <- versions[[rule]]
  x[,overlap:=interval_counts(x,mask)]
  x[,mid:=(start+end)%/%2L]
  anchor <- data.table(chrom="chr6",start=hot[1L],end=hot[2L],cls="Atoh1_3prime",
                      row=0L,overlap=0L,mid=as.integer(mean(hot)))
  candidate[[rule]] <- cbind(rule,rbind(x,anchor))
}
sites <- rbindlist(candidate)
write_precise(sites[overlap>0L],file.path(out,"excluded_peaks.tsv.gz"))
valid <- sites[overlap==0L]

# 26x.2  Integrate the central 1.5 kb relative to its actual surround ----
# The reference window extends 1 Mb from the midpoint in both directions
# and excludes the central region. Clip at chromosome ends. The linked
# 26r grid check confirmed all interior ends are multiples of 50 bp.
on_grid <- fread(file.path(root,"identity/grid_denominator.tsv"))
stopifnot(all(on_grid$interior_only==1))
for (chr in mouse_autosomes) {
  locations <- which(valid$chrom==chr)
  midpoint <- valid$mid[locations]
  n <- lengths[chrom==chr,bp]
  width <- pmin(midpoint+pad,n)-pmax(midpoint-pad,0L)-1500L
  for (name in names(tracks)) {
    bases <- readRDS(file.path(root,"identity/bins",paste0(name,"_",chr,".rds")))
    prefix <- c(0,cumsum(as.numeric(bases)))
    integral <- function(position) {
      p <- pmax(0L,pmin(position,n))
      b <- p%/%50L
      partial <- p-b*50L
      previous <- prefix[b+1L]
      cut <- which(partial>0L)
      j <- b[cut]
      previous[cut] <- previous[cut]+bases[j+1L]/pmin(50L,n-50L*j)*partial[cut]
      previous
    }
    center <- integral(midpoint+750L)-integral(midpoint-750L)
    flank <- integral(midpoint+pad)-integral(midpoint-pad)-center
    fields <- c(name,paste0(name,c("_core","_flank")),"flank_bp")
    valid[locations,(fields):=list((center/1500)/(flank/width),center,flank,width)]
  }
}
summary <- rbindlist(lapply(names(tracks),function(name) {
  valid[,{
    x <- get(name)
    base <- x[row>0]
    target <- x[row==0]
    list(track=name,n_peaks=length(base),median=median(base),q99=quantile(base,.99),
         q999=quantile(base,.999),maximum=max(base),atoh1_window=target,n_peaks_ge_atoh1=sum(base>=target))
  },by=rule]
}))
top <- valid[order(-IgGnegCtrl1),head(.SD,12L),by=rule]
print(summary)
write_precise(summary,file.path(out,"atoh1_vs_active.tsv"))
write_precise(valid,file.path(out,"peak_scores.tsv.gz"))
write_precise(top,file.path(out,"top.tsv"))
columns <- c("row","mid",names(tracks))
changes <- merge(valid[rule=="historical",..columns],valid[rule=="converted",..columns],
                 by="row",all=TRUE,suffixes=c("_historical","_converted"))
changes[,mid_shift:=mid_converted-mid_historical]
for (name in names(tracks)) {
  changes[,(paste0(name,"_change")):=get(paste0(name,"_converted"))-get(paste0(name,"_historical"))]
}
print(changes[,.(rows=.N,with_different_center=sum(mid_shift!=0,na.rm=TRUE),
     changed_eligibility=sum(is.na(mid_shift)),largest_1=max(abs(IgGnegCtrl1_change),na.rm=TRUE),
     largest_2=max(abs(IgGnegCtrl2_change),na.rm=TRUE))])
write_precise(changes,file.path(out,"conversion.tsv.gz"))

# 26x.3  Compare the 3-prime peak with the rest of the 10 kb locus ----
# The 12 additional tracks are labelled controls. Their Cre status
# is unknown, so a similar focal rise does not establish specificity.
other <- c("H3K9me3ctrl1","H3K9me3ctrl2","H3K27me1ctrl1","H3K27me1ctrl2",
           "H2AK119ubP12ctrl1","H2AK119ubP12ctrl2","H2AK119ubOldCtrl1","H2AK119ubOldCtrl2",
           "SUZ12","EZH2","H3K27me3ctrl1","H3K27me3ctrl2")
paths <- c(tracks,setNames(file.path(marks,paste0(other,".bw")),other))
boundaries <- seq.int(start,end,500L)
inside <- head(boundaries,-1L)>=hot[1L] & head(boundaries,-1L)<hot[2L]
record <- profile <- list()
for (name in names(paths)) {
  curve <- chromosome_curve(paths[[name]],"chr6")
  background <- (window_area(curve,start-pad,start)+window_area(curve,end,end+pad))/(2*pad)
  b <- diff(at_boundary(curve,boundaries))/500/background
  first <- mean(b[inside])
  rest <- mean(b[!inside])
  record[[name]] <- data.table(track=name,window10kb_over_flank=window_area(curve,start,end)/(end-start)/background,
            max500_over_flank=max(b),max500_bin=boundaries[which.max(b)],three_prime_bins_mean=first,
            rest_of_window_mean=rest,sharpness=if(rest>0)first/rest else Inf)
  profile[[name]] <- data.table(track=name,bin=head(boundaries,-1L),fold=b,three_prime=inside)
  cat(format(Sys.time()),name,"3-prime",first,"other",rest,"\n")
}
write_precise(rbindlist(record),file.path(out,"atoh1_other_marks.tsv"))
write_precise(rbindlist(profile),file.path(out,"other_profiles.tsv"))

# 26x.4  Check the peak against the non-N flank denominator independently ----
# The historical verifier kept a fixed 500 bp numerator. It divided
# flank signal by either the nominal or the measured non-N width.
flank_bp <- readable_bases(fasta,"chr6",start-pad,start)+readable_bases(fasta,"chr6",end,end+pad)
tag <- c("ATACctrl1","ATACctrl2","ATACmut1","ATACmut2")
paths <- c(setNames(tracks,c("IgG1","IgG2")),setNames(file.path(plots,paste0(tag,".bw")),tag))
direct <- list()
for (name in names(paths)) {
  bw <- bw_reader$open(paths[[name]])
  total <- function(left,right) {
    z <- bw$values("chr6",as.integer(left),as.integer(right),numpy=TRUE)
    as.numeric(reticulate::py_to_r(np$nansum(z,dtype="float32")))
  }
  b <- vapply(head(boundaries,-1L),function(i)total(i,i+500L),numeric(1L))
  flank <- total(start-pad,start)+total(end,end+pad)
  bw$close()
  high <- which.max(b)
  direct[[name]] <- data.table(track=name,bin=boundaries[high],area=b[high],flank_area=flank,
                     nonN=flank_bp,nominal=b[high]/500/(flank/(2*pad)),readable=b[high]/500/(flank/flank_bp))
}
measured <- rbindlist(direct)
print(measured)
write_precise(measured,file.path(out,"atoh1_direct.tsv"))
cat("Saved peak and control comparisons in",out,"\n")
