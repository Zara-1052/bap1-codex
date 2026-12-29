# 22_ubiquitin/section_22n_exact_boundaries.R
# How much of the estimated shift depends on rounding peaks to 50 bp bins?
# Unit: a fragment midpoint assigned to an exact or rounded control region.
# Inputs: original BEDs, laboratory hard-masked FASTA, 12 adult ub fragment files.
# Outputs: tables/geometry with base counts and all four assignment variants.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22n_exact_boundaries.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
annotation <- "/data2/rs_256/workdir/Func_annotation_v2"
epi <- file.path(annotation,"subtracted_bedfiles/consensus/Epi")
adult <- file.path(repos,"early-modality/data/PI/adult")
genes_bed <- file.path(repos,"mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
fasta <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
lengths <- fread(paste0(fasta,".fai"),header=FALSE)
out <- overlay_root
dir <- file.path(out,"geometry")
dir.create(dir,showWarnings=FALSE)
peaks <- lapply(c(ac="K27ac",k4="K4me3",atac="ATAC",me3="K27me3",ub="K119ub"),
                function(k)read_bed(file.path(epi,paste0(k,"_ctrl.bed"))))
spans <- read_gene_spans(genes_bed)
gap <- read_bed(file.path(annotation,"mm10_gaps.bed"))
up <- full_peak_bed(file.path(adult,"K119ub_fullpeak_up.bed"))
down <- full_peak_bed(file.path(adult,"K119ub_fullpeak_down.bed"))
variants <- c("exact","snap","readable50","both")
classes <- c(class_names[1:7],"excluded")

# 22n.1  Rebuild genomic membership at base resolution ----
# Instead of bin painting, partition each chromosome at the union of all
# feature boundaries. Every base in each resulting interval has the same
# class and read mask. These calculations are independent of 22a labels.
as_ranges <- function(x) IRanges::reduce(IRanges::IRanges(x$start+1L,x$end))
unite <- function(...) IRanges::reduce(do.call(c,list(...)))
round_out <- function(x,size) {
  first <- (IRanges::start(x)-1L)%/%50L*50L
  after <- pmin(ceiling(IRanges::end(x)/50)*50,size)
  IRanges::reduce(IRanges::IRanges(first+1L,after))
}
expand_peaks <- function(x,size) {
  IRanges::reduce(IRanges::IRanges(pmax(IRanges::start(x)-5000L,1L),pmin(IRanges::end(x)+5000L,size)))
}
mask_runs <- function(bad,size) {
  border <- diff(c(FALSE,bad,FALSE))
  IRanges::IRanges((which(border==1L)-1L)*50L+1L,pmin((which(border== -1L)-1L)*50L,size))
}
contains <- function(intervals,position) {
  if (!length(intervals)) return(rep(FALSE,length(position)))
  i <- findInterval(position,IRanges::start(intervals)-1L)
  i>0 & position < IRanges::end(intervals)[pmax(i,1L)]
}
partition <- list()
set_sizes <- base_counts <- list()
for (chr in mouse_autosomes) {
  cat(format(Sys.time()),"Constructing",chr,"\n")
  size <- lengths[V1==chr,V2]
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  bases <- as.character(Rsamtools::scanFa(fasta,param=region)[[1L]])
  # Literal N runs ≥50 bases are the exact-assignment exclusion.
  # Bound memory at five million bases. Rejoin touching N runs before
  # applying the length threshold, including those crossing a chunk edge.
  bytes <- charToRaw(bases)
  starts <- seq.int(1L,size,by=5000000L)
  runs <- lapply(starts,function(first) {
    last <- min(first+4999999L,size)
    is_n <- bytes[first:last] == charToRaw("N")
    edge <- diff(c(FALSE,is_n,FALSE))
    data.table(begin=which(edge==1L)+first-1L,end=which(edge== -1L)+first-2L)
  })
  nr <- rbindlist(runs)
  all_n <- IRanges::reduce(IRanges::IRanges(nr$begin,nr$end))
  n_count <- sum(IRanges::width(all_n))
  n_runs <- all_n[IRanges::width(all_n)>=50L]
  rm(bytes,all_n,nr,runs)
  original <- lapply(peaks,function(x)as_ranges(x[chrom==chr]))
  gaps <- as_ranges(gap[chrom==chr])
  control_active <- unite(original$ac,original$k4,original$atac)
  core <- unite(control_active,original$me3,original$ub)
  x <- list(A_union=control_active,M=original$me3,Ub=original$ub,U=core,Uexp=expand_peaks(core,size),
            genes=as_ranges(spans[chrom==chr]),gaps=gaps,Nruns_ge50=n_runs,X=unite(n_runs,gaps),
            ub_up=as_ranges(up[chrom==chr]),ub_down=as_ranges(down[chrom==chr]))
  stopifnot(sum(IRanges::width(IRanges::intersect(x$ub_up,x$ub_down)))==0)
  set_sizes[[chr]] <- c(vapply(x,function(z)sum(as.numeric(IRanges::width(z))),numeric(1)),
                        autosomal_N_bases=n_count,autosome_length=size)
  rounded <- lapply(x[c("A_union","M","Ub","U","genes","ub_up","ub_down")],round_out,size=size)
  rounded$Uexp <- expand_peaks(rounded$U,size)
  # The second mask excludes a bin only when fewer than 25 real bases
  # are readable or the bin touches an assembly gap.
  fraction <- bin_readability(fasta,chr,size)
  rounded$X <- unite(mask_runs(fraction<.5,size),round_out(gaps,size))

  # Boundaries include both assignments, making the same midpoint lookup
  # valid in every variant. Keep intervals in 0-based, half-open form.
  boundaries <- sort(unique(c(0L,size,unlist(lapply(c(x,rounded),function(z)
                  c(IRanges::start(z)-1L,IRanges::end(z))),use.names=FALSE))))
  boundaries <- boundaries[boundaries>=0L & boundaries<=size]
  positions <- head(boundaries,-1L)
  width <- diff(boundaries)
  membership <- list()
  for (version in variants) {
    feature <- if (version %in% c("snap","both")) rounded else x
    excluded <- contains(if(version %in% c("readable50","both")) rounded$X else x$X,positions)
    active <- contains(feature$A_union,positions)
    me3 <- contains(feature$M,positions)
    code <- integer(length(positions))
    code[contains(feature$genes,positions)] <- 1L
    code[contains(feature$Uexp,positions)] <- 2L
    code[contains(feature$Ub,positions)] <- 3L
    code[active] <- 4L
    code[me3] <- 6L
    code[active & me3] <- 5L
    code[excluded] <- 7L
    gain <- contains(feature$ub_up,positions)
    loss <- contains(feature$ub_down,positions)
    membership[[version]] <- list(code=code,up=gain,down=loss)
    base_counts[[paste(chr,version)]] <- data.table(variant=version,class=classes,
      bp=vapply(0:7,function(i)sum(width[code==i]),numeric(1)),
      gain=vapply(0:7,function(i)sum(width[code==i & gain]),numeric(1)),
      loss=vapply(0:7,function(i)sum(width[code==i & loss]),numeric(1)))
  }
  partition[[chr]] <- list(start=positions,membership=membership)
  rm(bases,x,rounded,n_runs)
  gc()
}
geometry <- rbindlist(base_counts)[,.(bp=sum(bp),gain=sum(gain),loss=sum(loss)),by=.(variant,class)]
size_table <- colSums(do.call(rbind,set_sizes))
stopifnot(all(geometry[,sum(as.numeric(bp)),by=variant]$V1==size_table["autosome_length"]))
fwrite(data.table(set=names(size_table),bp=size_table),file.path(dir,"set_bp.tsv"),sep="\t")
fwrite(dcast(geometry,class~variant,value.var="bp"),file.path(dir,"variant_class_bp.tsv"),sep="\t")
exact <- geometry[variant=="exact",.(class,bp_readable_class=bp,ub_up_bp=gain,ub_down_bp=loss)]
exact[,fraction_of_readable:=ifelse(class=="excluded",NA_real_,
                                    bp_readable_class/sum(bp_readable_class[class!="excluded"]))]
write_precise(exact,file.path(dir,"class_bp.tsv"))
print(exact)

# 22n.2  Apply the four partitions to independent midpoint assignments ----
# A minimum mate quality of 30 and one fragment per pair of endpoints.
# The same midpoint can pass one mask but fail another. Count both overlay
# conventions explicitly before normalizing by readable depth.
meta <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[
                 mark=="ub" & stage=="adult",.(sample=sub("^H2AK119ubLate","",name),srr,genotype,date)]
measure_geometry <- function(row) {
  path <- file.path(work,"retained/fragments",paste0(row$srr,".parquet"))
  raw <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  good <- raw[mapq>=30L]
  filtered <- unique(good,by=c("ch","left","span"))
  midpoint <- filtered$left+filtered$span%/%2L
  chrom_rows <- split(seq_len(nrow(filtered)),filtered$ch)
  records <- list()
  for (i in seq_along(mouse_autosomes)) {
    chr <- mouse_autosomes[i]
    location <- midpoint[chrom_rows[[as.character(i)]]]
    stopifnot(all(location < lengths[V1==chr,V2]))
    part <- partition[[chr]]
    index <- findInterval(location,part$start)
    for (v in variants) {
      labels <- part$membership[[v]]
      code <- labels$code[index]
      readable <- code!=7L
      gain <- labels$up[index]
      loss <- labels$down[index]
      counts <- setNames(tabulate(code+1L,nbins=8L),paste0("n_",classes))
      records[[paste(chr,v)]] <- cbind(data.table(variant=v,n_denominator=sum(readable),
                  n_ub_up=sum(gain&readable),n_ub_down=sum(loss&readable),
                  n_ub_up_any=sum(gain),n_ub_down_any=sum(loss)),as.data.table(as.list(counts)))
    }
  }
  combined <- rbindlist(records)[,lapply(.SD,sum),by=variant]
  cat(row$srr,nrow(raw),nrow(good),nrow(filtered),"raw, MAPQ30 and collapsed\n")
  cbind(row,n_raw=nrow(raw),n_mapq30=nrow(good),n_dedup=nrow(filtered),combined)
}
shares <- rbindlist(lapply(seq_len(nrow(meta)),function(i)measure_geometry(meta[i])))
labels <- c(class_names[1:7],"ub_up","ub_down","ub_up_any","ub_down_any")
for (k in labels) shares[, (paste0("share_",k)) := get(paste0("n_",k))/n_denominator]
shares[,share_quiet:=share_quiet_genic+share_quiet_inter]
shares[,share_outside_peaks:=share_quiet+share_flank]
stopifnot(all(rowSums(shares[,paste0("n_",class_names[1:7]),with=FALSE])==shares$n_denominator))
write_precise(shares,file.path(dir,"variant_library_shares.tsv"))
dates <- rbindlist(lapply(variants,function(v) {
  m <- shares[variant==v]
  values <- as.matrix(m[,paste0("share_",c(labels,"quiet","outside_peaks")),with=FALSE])
  colnames(values) <- sub("^share_","",colnames(values))
  rownames(values) <- m$srr
  result <- date_shifts(values,meta)
  result[,c("n_ctrl","n_mut"):=NULL]
  result[,variant:=v]
  result[,me3_only_minus_quiet:=me3_only-quiet]
  result[,me3_only_minus_active:=me3_only-active]
  result
}))
write_precise(dates,file.path(dir,"variant_date_effects.tsv"))
print(dates[,.(domain_minus_quiet=mean(me3_only_minus_quiet)),by=variant])
cat("Saved base-level partitions and paired estimates in",dir,"\n")
