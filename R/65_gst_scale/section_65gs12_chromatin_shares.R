# 65_gst_scale/section_65gs12_chromatin_shares.R
# Which classes of control chromatin gain a larger share of GST fragments?
# Unit    One unique-endpoint, MAPQ 30 pair assigned by its midpoint to a 50 bp class.
# Inputs  22a class labels, 66n1 fragments, 65ga08 peaks, 65gs07 factors and 65gs08 selection.
# Outputs 65_gst_scale/tables/ class_counts.tsv.gz, class_shares_libraries.tsv,
#         class_shares_effects.tsv and unique_peak_counts.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs12_chromatin_shares.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
source("66_noncg/GST_fragments.R")
source("22_ubiquitin/bin_annotations.R")
lib <- read_gst("library_size.tsv")
factors <- read_scale("size_factors.tsv")
feb <- gst_region("feb")
sept <- read_scale("models/b250917__diffbind_full__cond.rds")$table
stopifnot(identical(feb$peak_id,sept$peak_id),identical(lib$track,factors$track))
selection <- list(all=rep(TRUE,nrow(feb)),lab_up=feb$FDR<threshold & feb$Fold>0,
   lab_down=feb$FDR<threshold & feb$Fold<0,lab_ns=feb$FDR>=threshold,
   september_up=sept$padj<threshold & sept$log2FC>0,september_down=sept$padj<threshold & sept$log2FC<0)
print(vapply(selection,sum,0))

# 1. A midpoint receives one of seven eligible colors or the
# unreadable code. Separately count a fragment once anywhere in
# each February peak set to check assignment multiplicity later.
one_chromosome <- function(chr) {
  h5 <- reticulate::import("h5py",convert=FALSE)
  label <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
  ids <- lapply(selection,function(use) which(use & feb$chrom==chr))
  batches <- list()
  for (i in seq_len(nrow(lib))) {
    file <- h5$File(lib$h5[i],"r")
    d <- read_fragment_group(file,chr)
    file$close()
    keep <- d$mapq>=30 & d$unique
    start <- d$start[keep]
    width <- d$length[keep]
    end <- start+width
    bin <- (start+width%/%2L)%/%50L+1L
    category <- label[bin]
    category[bin>length(label)] <- 7L
    count <- setNames(tabulate(category+1L,nbins=8L),class_names)
    stopifnot(sum(count)==sum(keep))
    overlaps <- vapply(ids,function(j) sum(in_union(start,end,feb$a[j],feb$b[j])),0)
    batches[[i]] <- data.frame(chrom=chr,track=lib$track[i],as.list(count),as.list(overlaps))
  }
  cat(chr,"classified in",length(batches),"libraries\n")
  bind_rows(batches)
}
pieces <- parallel::mclapply(autosomes,one_chromosome,mc.cores=workers)
if(any(!vapply(pieces,is.data.frame,TRUE))) {print(pieces[[which(!vapply(pieces,is.data.frame,TRUE))[1]]]);stop("Fragment classification failed")}
counts <- bind_rows(pieces)
write_precise(counts,file.path(scale_tables,"class_counts.tsv.gz"))

# 2. The denominator for each class excludes unreadable bins.
# The independent peak coverage tests use all q30 unique pairs,
# even if their midpoint is unreadable in this classification.
totals <- counts %>% group_by(track) %>% summarise(across(all_of(c(class_names,names(selection))),sum),.groups="drop")
totals <- totals[match(lib$track,totals$track),]
stopifnot(identical(totals$track,lib$track),all(rowSums(totals[class_names])==lib$frag_q30u))
visible <- class_names[1:7]
readable <- rowSums(totals[visible])
shares <- data.frame(lib[c("track","stage","batch","genotype")],readable,
                     as.data.frame(as.matrix(totals[visible])/readable))
print(head(shares))
write_precise(shares,file.path(scale_tables,"class_shares_libraries.tsv"))
write_precise(totals[c("track",names(selection))],file.path(scale_tables,"unique_peak_counts.tsv"))

# 3. Compare group arithmetic means. Also report the original
# translation of the share difference by the mean log2 scale
# offset. Recompute scaling library by library to test that
# approximation on the same observations.
ratio <- factors$sf_percentile/factors$sf_share_q30u
effects <- list()
for (group in unique(lib$group)) {
  ctrl <- lib$group==group & lib$genotype=="ctrl"
  mut <- lib$group==group & lib$genotype=="mut"
  offset <- mean(log2(ratio[mut]))-mean(log2(ratio[ctrl]))
  for (field in visible) {
    control <- shares[[field]][ctrl]
    mutant <- shares[[field]][mut]
    change <- log2(mean(mutant)/mean(control))
    measured <- log2(mean(mutant/ratio[mut])/mean(control/ratio[ctrl]))
    effects[[paste(group,field)]] <- data.frame(stage=unique(lib$stage[ctrl]),batch=unique(lib$batch[ctrl]),
        cls=field,n_ctrl=sum(ctrl),n_mut=sum(mut),ctrl_share=mean(control),mut_share=mean(mutant),
        log2_share_effect=change,percentile_offset_vs_share=offset,log2_effect_lab_scale=change-offset,
        mut_libs_vs_ctrl_mean=paste(sprintf("%.3f",log2(mutant/mean(control))),collapse=";"),
        scaled_individually=measured,approximation_gap=measured-(change-offset))
  }
}
results <- bind_rows(effects)
print(results[,c("stage","batch","cls","log2_share_effect","log2_effect_lab_scale","scaled_individually")])
write_precise(results,file.path(scale_tables,"class_shares_effects.tsv"))
cat("Saved chromatin-class counts and estimates in",scale_tables,"\n")
