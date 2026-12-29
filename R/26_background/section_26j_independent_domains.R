# 26_background/section_26j_independent_domains.R
# Which territory can serve as a quiet comparison under a second annotation?
# Unit: a 50 bp mm10 autosomal bin. PC1 is measured in 25 kb bins.
# Inputs: control BEDs, adult ub DiffBind calls, GENCODE vM25 GTF and
# vendor BED, 22a non-N fractions, 31b adult and P13 HOMER scores.
# Outputs: tables/compartment/territory.rds, labels/chr*.rds, PC1 cuts,
# both peak versions and gene-span cross-tabulations.
# Working directory: research/R
# Rscript 26_background/section_26j_independent_domains.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("26_background/audit_regions.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
annotation <- "/data2/rs_256/workdir/Func_annotation_v2"
epi <- file.path(annotation,"subtracted_bedfiles/consensus/Epi")
adult <- file.path(repos,"early-modality/data/PI/adult")
hi_c <- file.path(repos,"mariner_hi-c")
vendor <- file.path(hi_c,"biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
gtf <- file.path(hi_c,"abc/reference/gencode.vM25.annotation.gtf.gz")
fasta <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
old_labels <- file.path(overlay_root,"labels")
out <- file.path(peak_result_dir("26_background","tables"),"compartment")
dir.create(file.path(out,"labels"),recursive=TRUE,showWarnings=FALSE)

# 26j.1  The gene universe changes the quiet genic share ----
# GTF starts are one-based and ends inclusive. Convert just the start.
# Also use the exact endpoints in the vendor BED, as in the original
# class calculation. Keep the three definitions distinct.
g <- fread(gtf,skip=5L,sep="\t",header=FALSE,quote="",select=c(1,3,4,5,9),
           col.names=c("chrom","feature","start","end","attributes"))
all_genes <- g[feature=="gene" & chrom %in% mouse_autosomes,
    .(chrom,start=start-1L,end,coding=grepl('gene_type "protein_coding"',attributes,fixed=TRUE))]
rm(g)
genes <- list(all=all_genes,protein_coding=all_genes[coding==TRUE],biomodal_bed=read_gene_spans(vendor))
print(vapply(genes,nrow,integer(1)))

# 26j.2  Reconstruct control peaks and the two definitions of PC1 support ----
# Retain adult bins observed in both ages. Unmasked rows enter these
# quintiles, even when the separate masking analysis flags an overlap.
adult_scores <- readRDS("31_panels/tables/adult_compartments.rds")
early_scores <- readRDS("31_panels/tables/P13_compartments.rds")
keys <- c("chrom","start","end")
pc <- merge(adult_scores[,.(chrom,start,end,ctrl,ctrl_milli)],early_scores[,..keys],by=keys)
pc[,pc:=.I]
stopifnot(!anyDuplicated(pc,by=keys),all(pc$end-pc$start==25000L),all(pc$start%%25000L==0))
peaks <- lapply(c(ac="K27ac",k4="K4me3",atac="ATAC",me3="K27me3"),
                function(k)read_bed(file.path(epi,paste0(k,"_ctrl.bed"))))
ub <- lapply(c(std="K119ub_ctrl.bed",v3="K119ub_ctrl_v3.bed"),function(k)read_bed(file.path(epi,k)))
calls <- setNames(lapply(overlay_names[-1L],function(k)
  full_peak_bed(file.path(adult,paste0("K119ub_fullpeak_",k,".bed")))),overlay_names[-1L])
gaps <- read_bed(file.path(annotation,"mm10_gaps.bed"))
sizes <- fread(paste0(fasta,".fai"),header=FALSE)
gene_split <- class_split <- distances <- peaks_by_call <- list()
territory <- intervals <- list()
offset <- 0L

# 26j.3  Choose the control peak set by area before comparing libraries ----
# The first historical pass used the whole GTF, then switched to the
# smaller vendor table. The ordinary ub file matches the stated 3.7%
# ub-only coverage. The alternate v3 peak list is kept for comparison.
for (chr in mouse_autosomes) {
  size <- sizes[V1==chr,V2]
  earlier <- readRDS(file.path(old_labels,paste0(chr,".rds")))
  rf <- earlier$rf
  n <- length(rf)
  final_width <- size-(n-1L)*50L
  rf[n] <- round(rf[n]*50L)/final_width
  readable <- rf>=.5
  gap <- overlap_bins(gaps[chrom==chr],n)
  spans <- lapply(genes,function(x)overlap_bins(x[chrom==chr],n))
  control <- lapply(peaks,function(x)x[chrom==chr])
  over <- lapply(calls,function(x)x[chrom==chr])
  for (version in names(ub)) {
    cls <- domain_labels(control,ub[[version]][chrom==chr],spans$biomodal_bed,readable)
    quiet <- cls>=6L
    for (definition in c("all","biomodal_bed")) {
      class_now <- cls
      class_now[quiet] <- 7L-as.integer(spans[[definition]][quiet])
      x <- tabulate(class_now*8L+earlier$lab+1L,nbins=64L)
      class_split[[paste(chr,version,definition)]] <- data.table(chrom=chr,version,definition,
         cls=rep(review_classes,each=8L),previous=rep(0:7,8L),bins=x)
    }
    if (version=="std") {
      primary <- cls
      gene_split[[chr]] <- rbindlist(lapply(names(spans),function(k)
        data.table(chrom=chr,definition=k,quiet=sum(quiet),genic=sum(spans[[k]][quiet]),
          agreement=sum(spans[[k]][quiet]==(earlier$lab[quiet]==1L)))))
    }
  }

  # 26j.4  Assign a site-level and a whole-peak DiffBind label ----
  # The priority among overlapping calls is up, down, invariant, then none.
  hit <- lapply(over,overlap_bins,n_bins=n)
  ovl <- integer(n)
  for (j in 3:1) ovl[hit[[j]]] <- j
  ac_peaks <- label_ac_peaks(copy(control$ac),over)
  acpk <- integer(n)
  for (j in 3:1) acpk[overlap_bins(ac_peaks[acpk==j],n)] <- j
  ac <- overlap_bins(control$ac,n)
  stopifnot(all(ac==(acpk>0L)))
  peaks_by_call[[chr]] <- ac_peaks
  intervals[[chr]] <- lapply(c(control,over),function(d)IRanges::reduce(IRanges::IRanges(d$start+1L,d$end)))
  distance <- nearest_ac(control$ac,n)
  old_pc <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,"_pc.rds")))
  verify <- primary
  verify[gap] <- 0L
  # Retain an independent check using the verifier's gap and
  # distance definitions against the labels produced in 22a and 22c.
  if (any(verify != 7L-earlier$lab | ovl != earlier$ovl | distance$dist != old_pc$dist)) {
    i <- which(verify != 7L-earlier$lab | ovl != earlier$ovl | distance$dist != old_pc$dist)[1L]
    stop(chr," first unresolved bin at ",(i-1L)*50L)
  }
  distances[[chr]] <- data.table(chrom=chr,bins=n,readable=sum(readable),half=sum(rf==.5),
    at_gap=sum(readable & gap),multiple=sum(Reduce("+",hit)>1L),
    rf_max_difference=max(abs(rf-earlier$rf)),class_agreement=sum(verify==7L-earlier$lab),
    overlay_agreement=sum(earlier$ovl==ovl),distance_agreement=sum(distance$dist==old_pc$dist))

  # 26j.5  Combine bins only when every later decision is identical ----
  # The original sparse key is nested in a finer table. Keep a separate
  # lookup so that changing a label or inspecting one location is possible.
  sub <- pc[chrom==chr]
  grid <- integer(ceiling(size/25000))
  grid[sub$start%/%25000L+1L] <- sub$pc
  id <- grid[(seq_len(n)-1L)%/%500L+1L]
  cell <- review_key(id,primary,ovl,distance$db,as.integer(ac),acpk)
  # Preserve the gap and 50% boundary flags, and the earlier distance.
  fine_key <- cell*24 + distance$dist*4L + 2L*gap + (rf==.5)
  first <- which(!duplicated(fine_key))
  local <- match(fine_key,fine_key[first])
  d <- unpack_key(cell[first])
  d[,`:=`(id=.I+offset,chrom=chr,example_start=(first-1L)*50L,old_dist=distance$dist[first],
          gap=gap[first],at_half=rf[first]==.5,bins=tabulate(local,nbins=length(first)))]
  stopifnot(all(d$cls[local]==primary),all(d$pc[local]==id),all(d$ovl[local]==ovl),sum(d$bins)==n)
  if (chr=="chr1") print(d[cls==1L & pc>0L][1L])
  saveRDS(local+offset,file.path(out,"labels",paste0(chr,".rds")))
  offset <- offset+nrow(d)
  territory[[chr]] <- d
  cat(format(Sys.time()),chr,n,"bins,",nrow(d),"distinct cells\n")
  gc(verbose=FALSE)
}

# 26j.6  Place boundary ties on the documented side ----
# The primary reconstruction counted each readable bin. Each 25 kb
# window can instead get one vote, or all windows can enter the cuts
# before imposing a minimum readable fraction. Keep zero-valued scores
# only under that third convention. The verifier's weighted cuts also
# exclude the few bins overlapping gaps and put ties in the lower group.
cells <- rbindlist(territory)
coverage <- cells[cls>0L & pc>0L,.(bins=sum(bins),without_gap=sum(bins[!gap])),by=pc]
pc[,`:=`(bins=0L,without_gap=0L)]
pc[coverage,on="pc",`:=`(bins=i.bins,without_gap=i.without_gap)]
weighted <- cut_scores(pc,pc$bins,suffix="bins50")
reviewed <- cut_scores(pc,pc$without_gap,suffix="qt")
prob <- c(.2,.4,.6,.8)
base_cuts <- quantile(pc$ctrl,prob,type=7L)
all_cuts <- cut_between(pc$ctrl,prob)
valid <- pc$ctrl!=0 & pc$bins>0L
selected_cuts <- cut_between(pc$ctrl[valid],prob)
pc[,base_qu:=findInterval(ctrl,base_cuts,left.open=TRUE)+1L]
pc[,qu:=findInterval(ctrl,all_cuts,left.open=TRUE)+1L]
print(pc[base_qu!=qu,.(chrom,start,ctrl,qu,base_qu,bins)])
pc[valid,bins25:=findInterval(ctrl,selected_cuts)+1L]
pc[,`:=`(bins50=weighted$upper,qt=reviewed$lower,polarity=sign(ctrl),integer_sign=sign(ctrl_milli))]
cuts <- rbindlist(list(weighted$cuts,reviewed$cuts,
  data.table(mode="qu",boundary=all_cuts,tied_rows=vapply(all_cuts,function(x)sum(pc$ctrl==x),integer(1))),
  data.table(mode="bins25",boundary=selected_cuts,tied_rows=vapply(selected_cuts,function(x)sum(pc$ctrl[valid]==x),integer(1)))))
print(cuts)
print(pc[polarity!=integer_sign,.(chrom,start,ctrl,ctrl_milli,polarity,integer_sign)])
gene_counts <- rbindlist(gene_split)[,.(genic=sum(genic),quiet=sum(quiet),agree=sum(agreement)),by=definition]
gene_counts[,`:=`(fraction=genic/quiet,agreement=agree/quiet)]
print(gene_counts)
class_counts <- rbindlist(class_split)[,.(bins=sum(bins)),by=.(version,definition,cls,previous)]
summary <- class_counts[cls!="unreadable",.(n=sum(bins)),by=.(version,definition,cls)]
summary[,fraction:=n/sum(n),by=.(version,definition)]
print(summary[cls %in% c("ub_other","quiet_genic")])
for (k in c("bins50","bins25","qu","qt","polarity","integer_sign","base_qu")) {
  score <- c(NA_integer_,pc[[k]])
  cells[, (k) := score[pc+1L]]
}
saveRDS(cells,file.path(out,"territory.rds"))
saveRDS(pc,file.path(out,"pc1.rds"))
saveRDS(intervals,file.path(out,"exact_intervals.rds"))
write_precise(rbindlist(distances),file.path(out,"label_checks.tsv"))
write_precise(rbindlist(peaks_by_call),file.path(out,"ac_peaks.tsv.gz"))
write_precise(cuts,file.path(out,"pc1_cuts.tsv"))
write_precise(gene_counts,file.path(out,"gene_sources.tsv"))
write_precise(class_counts,file.path(out,"class_crosstab.tsv"))
write_precise(summary,file.path(out,"territory_fractions.tsv"))
cat(sum(cells$bins),"bins joined to",nrow(cells),"cells. Saved",out,"\n")
