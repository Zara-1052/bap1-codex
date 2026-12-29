# 65_gst_scale/section_65gs11b_gene_profiles.R
# Is a typical gene lower in adult mutants on all measures, or primarily on the percentile track?
# Unit    A gene represented by its lowest-q 5mCG interval.
# Inputs  65ga08 gene midpoints and February peaks, 65gs02 genes, 65gs03 read counts,
#         65gs09a native and binned BigWig means.
# Outputs 65_gst_scale/tables/ genebody_per_gene.tsv.gz, gene_ratios.rds, genebody_summary.tsv,
#         genebody_pooled_variants.tsv, exact_width_summary.tsv, methylation_group_means.tsv
#         and gene_boundary_changes.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs11b_gene_profiles.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_scale/gene_ratios.R")
lib <- subset(read_gst("library_size.tsv"),stage=="adult")
signals <- read_scale("native_gene_means.rds")
genes <- read_scale("scale_genes.tsv")
reads <- read_scale("read_genes.rds")
totals <- read_scale("read_sets.tsv")
classes <- peak_classes(gst_region("feb"))
peaks <- gst_region("genes")
groups <- batch_groups(lib)
stopifnot(identical(peaks$gene[genes$source_order],genes$gene),
          identical(genes$gene,rownames(signals$bins)),identical(rownames(reads$original),genes$gene))

# 1. Put the midpoint-share and alignment-share denominators next
# to each other. A midpoint contributes once per gene containing
# that position. Several genes can contain the same position.
by_read <- function(x) {
  depth <- totals$total[match(lib$track,totals$track)]
  sweep(x[,lib$track],2,depth,"/")
}
by_fragment <- function(rule) {
  x <- gst_counts("genes",rule)[genes$source_order,lib$track]
  rownames(x) <- genes$gene
  sweep(x,2,lib$frag_q30u,"/")
}
read_share <- list(original=by_read(reads$original),restored=by_read(reads$restored))
fragment_share <- list(original=by_fragment("q30u"),restored=by_fragment("restored"))
labels <- data.frame(chr=genes$chrom,start=genes$a,end=genes$b,gene=genes$gene,
    meth_status=peaks$meth_status[genes$source_order],
    sec75_class=unname(classes[genes$gene]),mod_difference=genes$difference,q=genes$q)
labels$sec75_class[is.na(labels$sec75_class)] <- "No MeCP2 peaks"
print(table(labels$meth_status,labels$sec75_class))

# 2. The study's gene table is in stable minimum-q order. The
# independent interval reader uses chromosomal order. Join by name
# and preserve the permutation between these two representations.
sample <- lib$track[1]
print(data.frame(head(labels[,1:6]),first_bin_mean=head(signals$bins[,paste0(sample,"__norm")]),
                 first_native_mean=head(signals$native[,paste0(sample,"__norm")]),
                 first_share=head(fragment_share$original[,sample])))
full <- cbind(labels,as.data.frame(signals$bins),as.data.frame(fragment_share$original))
names(full)[match(lib$track,names(full))] <- paste0(lib$track,"__share")
order <- order(genes$source_order)
write_precise(full[order,],file.path(scale_tables,"genebody_per_gene.tsv.gz"))

# 3. Pooling two dates with similar sample counts and adding the
# April pair are distinct choices. Hold the measurement fixed
# when contrasting them. Require finite log ratios at each step.
medians <- list()
ratios <- summaries <- batch_values <- independent <- pooled <- list()
for (mode in c("original","restored")) {
  y <- if(mode=="original") signals$bins else signals$bins_restored
  exact <- if(mode=="original") signals$native else signals$native_restored
  weighted <- if(mode=="original") signals$weighted else signals$weighted_restored
  for (kind in c("bins","native","weighted")) {
    z <- switch(kind,bins=y,native=exact,weighted=weighted)
    medians[[paste(mode,kind)]] <- data.frame(meth=genes$meth,ctrl=z[,"pooled_MeCP2Ctrl"],mut=z[,"pooled_MeCP2Mut"]) %>%
       group_by(meth) %>% summarise(n=n(),ctrl_median=median(ctrl),mut_median=median(mut),.groups="drop") %>%
       mutate(endpoint=mode,measurement=kind)
  }
  matrices <- list(rnorm=y[,paste0(lib$track,"__rnorm")],norm=y[,paste0(lib$track,"__norm")],
                   share=fragment_share[[mode]],share_reads_bedcov=read_share[[mode]],
                   bigwig_norm=exact[,paste0(lib$track,"__norm")],
                   bigwig_rnorm=exact[,paste0(lib$track,"__rnorm")])
  for (kind in names(matrices)) {
    values <- matrices[[kind]]
    for (name in names(groups)) {
      i <- groups[[name]]
      ratio <- ratio_by_gene(values,i & lib$genotype=="ctrl",i & lib$genotype=="mut")
      id <- paste(mode,kind,name,sep="__")
      ratios[[id]] <- ratio
      ok <- is.finite(ratio)
      batch_values[[id]] <- data.frame(endpoint=mode,kind,pool=name,n_genes=sum(ok),
                  median=median(ratio[ok]),frac_negative=mean(ratio[ok]<0))
    }
  }
  for (kind in c("pooled_bigwig","bigwig_pooled_MeCP2Ctrl_Mut")) {
    value <- if(kind=="pooled_bigwig") y else exact
    ratio <- log2(value[,"pooled_MeCP2Mut"]/value[,"pooled_MeCP2Ctrl"])
    name <- if(kind=="pooled_bigwig") "MeCP2Ctrl/Mut.bw" else "pooled"
    id <- paste(mode,kind,name,sep="__")
    ratios[[id]] <- ratio
    ok <- is.finite(ratio)
    batch_values[[id]] <- data.frame(endpoint=mode,kind,pool=name,n_genes=sum(ok),
              median=median(ratio[ok]),frac_negative=mean(ratio[ok]<0))
  }
}
measurements <- bind_rows(batch_values)
methylation <- bind_rows(medians)
print(filter(methylation,endpoint=="original"))
print(filter(measurements,endpoint=="original",pool %in% c("7v7_diffbind14","8v8_all_adult")))
write_precise(methylation,file.path(scale_tables,"methylation_group_means.tsv"))
write_precise(measurements,file.path(scale_tables,"all_gene_estimates.tsv"))
pooled <- measurements %>% filter(kind %in% c("rnorm","norm","share","pooled_bigwig"),
                pool %in% c("7v7_diffbind14","8v8_all_adult","MeCP2Ctrl/Mut.bw"))
exact <- measurements %>% filter(grepl("^bigwig_|^share_reads",kind)) %>%
                             rename(scale=kind,frac_neg=frac_negative)
write_precise(pooled,file.path(scale_tables,"genebody_pooled_variants.tsv"))
write_precise(exact,file.path(scale_tables,"exact_width_summary.tsv"))
saveRDS(list(gene=genes$gene,measurements=ratios,read_share=read_share,fragment_share=fragment_share),
        file.path(scale_tables,"gene_ratios.rds"))

# 4. Summarize within classes defined before looking at this
# contrast. An adult gene carrying both signs enters the gain
# category. Check which genes enter, leave or change sign if the
# final genomic base is restored.
summarize_groups <- function(r,label,batch,mode) {
  good <- is.finite(r)
  categories <- list(all=rep("all",nrow(genes)),meth_status=labels$meth_status,
                     sec75_class=labels$sec75_class)
  bind_rows(lapply(names(categories),function(field) {
    x <- categories[[field]]
    bind_rows(lapply(unique(x),function(level) {
      i <- good & x==level
      data.frame(endpoint=mode,scale=label,batch,grouping=field,group=level,n_genes=sum(i),
            median_log2_mut_over_ctrl=median(r[i]),frac_genes_negative=mean(r[i]<0))
    }))
  }))
}
for (mode in c("original","restored")) {
  key <- paste(mode,"pooled_bigwig","MeCP2Ctrl/Mut.bw",sep="__")
  summaries[[key]] <- summarize_groups(ratios[[key]],"pooled_lab_tracks","all8v8",mode)
  for (name in names(groups)[1:3]) for (kind in c("rnorm","norm","share")) {
    key <- paste(mode,kind,name,sep="__")
    summaries[[key]] <- summarize_groups(ratios[[key]],kind,name,mode)
  }
}
changes <- lapply(grep("^original__",names(ratios),value=TRUE),function(name) {
  a <- ratios[[name]]
  b <- ratios[[sub("^original__","restored__",name)]]
  both <- is.finite(a) & is.finite(b)
  data.frame(comparison=sub("^original__","",name),n_common=sum(both),
        added=sum(!is.finite(a)&is.finite(b)),lost=sum(is.finite(a)&!is.finite(b)),
        changed_value=sum(a[both]!=b[both]),changed_sign=sum(sign(a[both])!=sign(b[both])),
        median_change=median(b[is.finite(b)])-median(a[is.finite(a)]),
        max_absolute_change=max(abs(b[both]-a[both])))
})
print(bind_rows(changes))
write_precise(bind_rows(summaries),file.path(scale_tables,"genebody_summary.tsv"))
write_precise(bind_rows(changes),file.path(scale_tables,"gene_boundary_changes.tsv"))
cat("Saved the historical and restored gene analyses in",scale_tables,"\n")
