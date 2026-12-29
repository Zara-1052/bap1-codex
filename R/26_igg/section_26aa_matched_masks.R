# 26_igg/section_26aa_matched_masks.R
# How much of the apparent quiet signal comes from blacklisted bins?
# What changes when the same exclusions apply to antibody fragments?
# Unit: a 50 bp measurement within each of four mask definitions.
# Inputs: direct 26s IgG bin sums, 22a labels and 22d unique midpoints,
# laboratory blacklist and separate Cre artifact intervals.
# Outputs: tables/masks/ per-class shares, controls and limiting bounds,
# mask intersections and their contribution to each IgG profile.
# Working directory: research/R
# Rscript 26_igg/section_26aa_matched_masks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
root <- "26_igg/tables"
out <- file.path(root,"masks")
dir.create(out,showWarnings=FALSE)
measure <- "22_ubiquitin/tables"
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
black <- read_bed(file.path(lab,"workdir/Func_annotation_v2/250123blacklist.bed"))
cre <- read_bed(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"))
libraries <- fread(file.path(measure,"library_key.tsv"))[stage=="adult" & mark=="ub" & input=="public"]
classes <- class_names[1:7]
targets <- c(igg1="IgGnegCtrl1",igg2="IgGnegCtrl2")
masks <- c("all","bl","cre","bl+cre")

# 26aa.1  Classify before excluding anything ----
# Keep both flags, including at unreadable sites. This lets us
# distinguish total mask size from loss of usable observations.
grid <- CJ(lab=0:7,blacklisted=c(FALSE,TRUE),cre_region=c(FALSE,TRUE))
grid[,code:=1L+lab+8L*blacklisted+16L*cre_region]
setorder(grid,code)
tally <- function(value,code) {
  positive <- which(value>0L)
  sums <- rowsum(value[positive],code[positive],reorder=FALSE)
  total <- numeric(32L)
  total[as.integer(rownames(sums))] <- sums[,1L]
  total
}
territory <- histogram <- molecules <- list()
for (chr in mouse_autosomes) {
  values <- readRDS(file.path(measure,"labels",paste0(chr,".rds")))$lab
  n <- length(values)
  bl <- overlap_bins(black[chrom==chr],n)
  artifact <- overlap_bins(cre[chrom==chr],n)
  code <- 1L+values+8L*bl+16L*artifact
  territory[[chr]] <- cbind(chrom=chr,grid,bins=tabulate(code,nbins=32L))
  for (g in names(targets)) {
    file <- paste0(targets[[g]],"_",chr,".rds")
    signal <- readRDS(file.path(root,"per_base",file))
    stopifnot(length(signal)==n)
    counts <- data.table(code,signal)[,.(bins=.N),by=.(code,signal)]
    histogram[[paste(chr,g)]] <- cbind(chrom=chr,track=g,counts)
  }
  for (i in seq_len(nrow(libraries))) {
    sample <- libraries[i]
    file <- file.path(measure,"midpoints",paste0(sample$srr,"_",chr,".rds"))
    midpoints <- readRDS(file)
    stopifnot(length(midpoints)==n)
    molecules[[paste(chr,i)]] <- data.table(chrom=chr,lib=sample$library,geno=sample$genotype,
                                    code=1:32,n=tally(midpoints,code))
  }
  cat(format(Sys.time()),chr,"readable blacklist",sum(values<7L & bl),"Cre",sum(values<7L & artifact),"\n")
}
territory <- rbindlist(territory)
counts <- merge(rbindlist(molecules),grid,by="code")
area <- merge(rbindlist(histogram),grid,by="code")
mask_sizes <- territory[,.(bins=sum(bins),readable=sum(bins[lab<7L])),by=.(blacklisted,cre_region)]
print(mask_sizes)
black_effect <- area[lab<7L,.(total=sum(as.numeric(signal)*bins),
                 black=sum(as.numeric(signal[blacklisted])*bins[blacklisted]),
                 quiet_inter=sum(as.numeric(signal[blacklisted & lab==0L])*bins[blacklisted & lab==0L])),by=track]
black_effect[,c("black_fraction","black_intergenic_fraction"):=list(black/total,quiet_inter/total)]
print(black_effect)
write_precise(territory,file.path(out,"territory.tsv.gz"))
write_precise(counts,file.path(out,"midpoints.tsv.gz"))
write_precise(area,file.path(out,"bin_frequencies.tsv.gz"))
write_precise(mask_sizes,file.path(out,"masks.tsv"))
write_precise(black_effect,file.path(out,"blacklist_share.tsv"))

# 26aa.2  Evaluate each cap on the corresponding population ----
# The quantile of all eligible bins can differ from the quantile
# conditional on positive coverage. Preserve both, even for ties.
limits <- function(d) {
  h <- d[,.(count=sum(bins)),by=signal][order(signal)]
  target <- .9999*(sum(h$count)-1L)
  idx <- findInterval(c(floor(target),ceiling(target)),cumsum(h$count))+1L
  h$signal[idx[1L]]+(target-floor(target))*diff(h$signal[idx])
}
profiles <- fragments <- bound <- list()
for (mask_id in masks) {
  keep <- function(x) x$lab<7L & (!grepl("bl",mask_id) | !x$blacklisted) &
                     (!grepl("cre",mask_id) | !x$cre_region)
  space <- territory[keep(territory),.(bins=sum(bins)),by=lab][order(lab)]
  fraction <- space$bins/sum(space$bins)
  shapes <- list(territory=fraction)
  for (name in names(targets)) {
    d <- area[keep(area) & track==name]
    caps <- c(nocap=Inf,cap9999=limits(d),cap9999nz=limits(d[signal>0]))
    for (version in names(caps)) {
      threshold <- caps[[version]]
      by_class <- d[,.(value=sum(pmin(as.numeric(signal),threshold)*bins)),by=lab][order(lab)]
      share <- by_class$value/sum(by_class$value)
      enrich <- share/fraction
      result <- data.table(mask=mask_id,cap=version,capval=threshold,track=name)
      result[,(paste0("share_",classes)):=as.list(share)]
      result[,(paste0("enr_",classes)):=as.list(enrich)]
      result[,c("share_quiet","terr_quiet","enr_quiet","enr_min","enr_max"):=
          list(sum(share[1:2]),sum(fraction[1:2]),sum(share[1:2])/sum(fraction[1:2]),min(enrich),max(enrich))]
      profiles[[paste(mask_id,name,version)]] <- result
      if(version!="cap9999nz") shapes[[paste(name,version,sep="_")]] <- share
    }
  }

  # 26aa.3  Repeat the same mask on all twelve fragment libraries ----
  # For each control, every class puts an upper bound on the
  # background fraction. Minimize separately before combining libraries.
  grouped <- counts[keep(counts),.(count=sum(n)),by=.(lib,geno,lab)]
  grouped[,n:=sum(count),by=lib]
  grouped[,c("class","share"):=list(paste0("s_",classes[lab+1L]),count/n)]
  wide <- dcast(grouped,lib+geno+n~class,value.var="share")
  fragments[[mask_id]] <- cbind(mask=mask_id,wide)
  terms <- paste0("s_",classes)
  ctrl <- as.matrix(wide[geno=="ctrl",..terms])
  stopifnot(nrow(ctrl)==6L,all(abs(rowSums(ctrl)-1)<1e-12))
  for (shape in names(shapes)) {
    g <- shapes[[shape]]
    ratios <- colMeans(ctrl)/g
    per_library <- apply(sweep(ctrl,2L,g,"/"),1L,min)
    bound[[paste(mask_id,shape)]] <- data.table(mask=mask_id,shape,bound_ctrl_mean=min(ratios),
       binding_class=classes[which.min(ratios)],bound_per_ctrl_lib_min=min(per_library),
       bound_per_ctrl_lib_max=max(per_library))
  }
}
results <- rbindlist(profiles)
summary <- rbindlist(bound)
print(results[cap=="nocap",.(track,mask,share_quiet,enr_min,enr_max)])
print(summary[mask=="bl+cre"])
write_precise(results,file.path(out,"class_variants.tsv"))
write_precise(rbindlist(fragments),file.path(out,"ub_fragment_shares_masks.tsv"))
write_precise(summary,file.path(out,"b_bounds_verify.tsv"))
cat("Saved matched mask comparisons in",out,"\n")
