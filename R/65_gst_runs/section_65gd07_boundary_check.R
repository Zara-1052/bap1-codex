# 65_gst_runs/section_65gd07_boundary_check.R
# Why did the independent local comparison lose one February gene?
# Unit    Every overlapping GST interval and measured adult gene in either release.
# Inputs  65gd01 August annotation, 66q1 February peaks, 65ge09 restored intervals and masks.
# Outputs 65_gst_runs/tables/gene_releases/{overlap_records.rds,overlap_labels.rds,
#         left_edge_pairs.tsv,changed_gene_labels.tsv,gate_difference.tsv,
#         retained_peaks.tsv,Slx1b_peaks.tsv}.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65gd07_boundary_check.R

suppressPackageStartupMessages(library(GenomicRanges))
source("65_gst_runs/gene_releases.R")
genes <- read_local("restored_assignments.rds")
masks <- chromosome_masks()
bad <- as_bed_ranges(do.call(rbind,masks))
gene_ranges <- as_bed_ranges(genes)
reports <- list(feb=release_peaks("feb_lab"),aug=release_peaks("aug"))
example <- "Slx1b"

# 1. The original verifier correctly subtracted one from the peak
# start for mask exclusion. It then passed the unconverted start to
# the half-open intersection. Keep mask eligibility identical here.
qualify <- function(d) {
  x <- d[d$seqnames %in% autosomes,]
  gr <- GRanges(x$seqnames,IRanges(x$start,x$end))
  x$clean <- !overlapsAny(gr,bad)
  x$gain <- x$FDR<threshold & x$Fold>0
  x
}
p <- lapply(reports,qualify)
retained <- do.call(rbind,lapply(names(p),function(name) {
  x <- p[[name]]
  data.frame(release=name,autosomal=nrow(x),clean=sum(x$clean),gain=sum(x$clean & x$gain))
}))
print(retained)
write_precise(retained,file.path(releases_dir,"retained_peaks.tsv"))
example_peaks <- subset(p$feb,!is.na(SYMBOL) & SYMBOL==example)
print(subset(genes,gene==example,select=c(gene,chrom,start,end,new_joint)))
print(example_peaks)
write_precise(example_peaks,file.path(releases_dir,"Slx1b_peaks.tsv"))

# 2. The gene interval is [s,e) in BED. A peak [p,q] in the
# laboratory table has BED bounds [p−1,q). Both are now translated
# to GRanges. The historical calculation instead intersected [p,q).
overlap <- function(x,restore) {
  left <- x$start-as.integer(restore)
  query <- GRanges(x$seqnames,IRanges(left+1L,x$end))
  hits <- findOverlaps(gene_ranges,query)
  i <- queryHits(hits)
  j <- subjectHits(hits)
  data.frame(gene=genes$gene[i],chrom=genes$chrom[i],start=genes$start[i],end=genes$end[i],
    SYMBOL_p=x$SYMBOL[j],start_p=left[j],end_p=x$end[j],gain_p=x$gain[j],gene_row=i,
    source_row=x$source_row[j],overlap_bp=pmin(genes$end[i],x$end[j])-pmax(genes$start[i],left[j]),
    assigned=!is.na(x$SYMBOL[j]) & x$SYMBOL[j]==genes$gene[i])
}
# The separate one-gene diagnosis skipped mask exclusion. Preserve that
# precise choice and compare its eligible membership to 65ge09.
diagnosis <- overlap(p$feb,FALSE)
unmasked_rule <- unique(diagnosis$gene[diagnosis$assigned])
expected <- genes$gene[genes$any_local_new]
gate <- data.frame(gene=genes$gene,old=genes$gene %in% unmasked_rule,restored=genes$gene %in% expected)
gate <- subset(gate,old!=restored)
print(gate)
write_precise(gate,file.path(releases_dir,"gate_difference.tsv"))

# 3. Distinguish a peak physically present in a gene from one that
# ChIPseeker also assigned there. A strict physical-only comparison
# admits measurements with a different or missing symbol.
classify <- function(x,rule) {
  active <- if (rule=="assigned") x$assigned else rep(TRUE,nrow(x))
  n <- tabulate(x$gene_row[active],nrow(genes))
  gain <- tabulate(x$gene_row[active & x$gain_p],nrow(genes))
  data.frame(gene=genes$gene,measured=n>0,n_peaks=n,gain=gain>0,n_gain=gain)
}
records <- classes <- changed <- boundaries <- list()
for (id in names(p)) {
  q <- p[[id]][p[[id]]$clean,]
  old <- overlap(q,FALSE)
  current <- overlap(q,TRUE)
  old_key <- paste(old$gene_row,old$source_row)
  current_key <- paste(current$gene_row,current$source_row)
  extra <- current[!current_key %in% old_key,]
  stopifnot(all(old_key %in% current_key),all(extra$overlap_bp==1L))
  boundaries[[id]] <- data.frame(release=rep(id,nrow(extra)),extra)
  records[[id]] <- list(written=old,restored=current)
  for (rule in c("assigned","overlap")) {
    a <- classify(old,rule)
    b <- classify(current,rule)
    label <- paste(id,rule)
    classes[[label]] <- list(written=a,restored=b)
    difference <- a$measured!=b$measured | a$gain!=b$gain | a$n_peaks!=b$n_peaks
    changed[[label]] <- data.frame(release=rep(id,sum(difference)),rule=rep(rule,sum(difference)),
       gene=a$gene[difference],old_n=a$n_peaks[difference],new_n=b$n_peaks[difference],
       old_gain=a$gain[difference],new_gain=b$gain[difference])
  }
}
changed <- do.call(rbind,changed)
print(changed)
write_precise(do.call(rbind,boundaries),file.path(releases_dir,"left_edge_pairs.tsv"))
write_precise(changed,file.path(releases_dir,"changed_gene_labels.tsv"))
saveRDS(records,file.path(releases_dir,"overlap_records.rds"))
saveRDS(classes,file.path(releases_dir,"overlap_labels.rds"))
cat("Saved all original and restored pairs and memberships in",releases_dir,"\n")
