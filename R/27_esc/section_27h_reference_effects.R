# 27_esc/section_27h_reference_effects.R
# Does restoring the full genome affect the sampled H3K36me2 IP
# primarily at its published peaks or across the usable genome?
# Unit: one spot, one deposited interval or one complete 50 kb window.
# Inputs: 27e common spot keys and fragments, 27f hidden bases and peaks,
# 27g count vectors under each reference.
# Outputs: tables/reference/ affected pairs, individual peaks and summaries.
# Working directory: research/R
# Rscript 27_esc/section_27h_reference_effects.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/window_features.R")
root <- "27_esc/tables"
out <- file.path(root,"reference")
dir.create(out,showWarnings=FALSE)
regions <- file.path(root,"regions")
mouse <- paste0("chr",1:19)
pilot <- fread(file.path(root,"sources/empty_vector.tsv"))[step<2L]
ip <- pilot[step==1L]
placements <- readRDS(file.path(root,"species/placement_groups.rds"))
windows <- readRDS(file.path(regions,"50kb.rds"))
grid <- readRDS(file.path(regions,"grid.rds"))
hard <- fread(file.path(root,"counts/conway_hard_pilot_qc.tsv"))
full <- fread(file.path(root,"counts/conway_pilot_qc.tsv"))
peaks <- readRDS(file.path(regions,"autosomal_peaks.rds"))[[ip$gsm]]

# 27h.1  Align by spot before attributing changes to masking ----
# A hidden base anywhere in a fragment may lie between sequenced mates.
# Keep this indicator distinct from the status at the assigned midpoint.
overlap <- list()
for (i in seq_along(mouse)) {
  chr <- mouse[i]
  hidden <- readRDS(file.path(regions,"hidden",paste0(chr,".rds")))
  d <- placements[ch==i & !is.na(ch)]
  d[,mid:=left+(span-1L)%/%2L]
  d[,mid_hidden:=hidden_bases(hidden,mid,mid+1L)>0L]
  d[,span_hidden:=hidden_bases(hidden,left,left+span)>0L]
  stopifnot(all(!d$mid_hidden | d$span_hidden))
  overlap[[chr]] <- d[,.(n=.N,new_N_at_midpoint=sum(mid_hidden),new_N_anywhere_in_span=sum(span_hidden)),by=subset]
}
per_chromosome <- rbindlist(overlap,idcol="chrom")
summary <- per_chromosome[,.(run=ip$run_accession,n=sum(n),new_N_at_midpoint=sum(new_N_at_midpoint),
                new_N_anywhere_in_span=sum(new_N_anywhere_in_span)),by=subset]
print(summary)
write_precise(per_chromosome,file.path(out,"hidden_by_chromosome.tsv"))
write_precise(summary,file.path(out,"conway_pilot_position.tsv"))

# 27h.2  Compare profiles on the same 50 kb windows ----
# This comparison uses unscaled counts within each reference. The
# normalizers in the table are the corresponding whole-library ratios.
pop <- list(all=!windows$masked,active=!windows$masked & windows$active,
            intergenic=!windows$masked & windows$quiet)
values <- list()
for (i in seq_len(nrow(pilot))) {
  sample <- pilot[i]
  stopifnot(hard$run[i]==sample$run_accession,full$run[i]==sample$run_accession)
  counts <- lapply(c("hard","full"),function(reference) {
    y <- readRDS(file.path(root,"counts",reference,paste0(sample$gsm,".rds")))
    coarse_signal(grid,y[,"all",drop=FALSE],50L)[,1L]
  })
  values[[i]] <- rbindlist(lapply(names(pop),function(name) {
    x <- counts[[1L]][pop[[name]]]
    y <- counts[[2L]][pop[[name]]]
    data.table(run=sample$run_accession,sample=sample$title,group=name,n=length(x),
       mean_hard=mean(x),mean_full=mean(y),hard_empty=sum(x==0),full_empty=sum(y==0),
       rho=cor(x,y,method="spearman"),hard_normalizer=hard$rx[i],full_normalizer=full$rx[i],
       hard_fly=hard$fly_only[i],full_fly=full$fly_only[i],
       hard_autosomal=hard$autosomes[i],full_autosomal=full$autosomes[i])
  }))
}
effects <- rbindlist(values)
print(effects[,.(sample,group,n,hard_empty,full_empty,rho)])
write_precise(effects,file.path(out,"conway_pilot_comparison.tsv"))

# 27h.3  Trace the few H3K36me2 calls to the accepted population ----
# A peak can overlap a clean window even when a fragment in that peak
# lands outside the window. Assign both intervals and positions.
sites <- peaks[,.(chrom,start,end)]
sites[,clean50:=interval_counts(sites,windows[masked==FALSE])>0L]
sites[,active50:=interval_counts(sites,windows[!masked & active])>0L]
for (chr in unique(sites$chrom)) {
  hidden <- readRDS(file.path(regions,"hidden",paste0(chr,".rds")))
  sites[chrom==chr,hidden_bp:=hidden_bases(hidden,start,end)]
}
sites[,fraction:=hidden_bp/(end-start)]
setnames(sites,"hidden_bp","hidden")
support <- list()
for (ref in c("hard","full")) {
  f <- readRDS(file.path(root,"species",ref,paste0(ip$gsm,".rds")))
  midpoint <- f[,.(chrom=mouse[ch],start=mid,end=mid+1L,duplicate)]
  hit <- interval_counts(midpoint,sites)>0L
  for (mode in c("all","distinct")) {
    accepted <- if (mode=="all") rep(TRUE,nrow(f)) else !midpoint$duplicate
    among <- midpoint[accepted & hit]
    clean <- interval_counts(among,windows[masked==FALSE])>0L
    active <- interval_counts(among,windows[!masked & active])>0L
    label <- paste(ref,mode,sep="_")
    sites[,(label):=interval_counts(sites,among)]
    support[[label]] <- data.table(ref,mode,retained=sum(accepted),in_peaks=nrow(among),
                                    analytical_50kb=sum(clean),active_50kb=sum(active))
  }
}
included <- rbindlist(support)
print(included)
print(sites[order(-full_all)][1:3])
write_precise(included,file.path(out,"inside_peaks.tsv"))
write_precise(sites,file.path(out,"conway_pilot_called_sites.tsv"))
cat("Saved reference, peak and mask comparisons in",out,"\n")
