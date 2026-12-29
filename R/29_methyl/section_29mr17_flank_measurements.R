# 29_methyl/section_29mr17_flank_measurements.R
# Can a weakly covered neighborhood be distinguished from one with low signal?
# Unit    one 3–10 or 11–50 kb band on one or both sides of each of 4,752 eligible summits
# Inputs  29mr16 pooled tile inputs, 29w03 side windows and 29s01 complete roster
# Outputs 29_methyl/tables/ flanks.rds, flank_3_10.rds, flank_qc.tsv and flank_sources.tsv
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr17_flank_measurements.R

library(data.table)
setDTthreads(1L)
source("29_methyl/flank_profiles.R")
out <- "29_methyl/tables"
d <- readRDS("29_polycomb/tables/rebalance/d.rds")
values <- readRDS(file.path(out,"pooled_band_inputs.rds"))
positions <- fread("29_sides/tables/side_measures.tsv.gz",select=c("landmark","chrom","center"))
bounds <- fread("29_polycomb/tables/window_rna/mask_windows.tsv.gz")
index <- match(positions$landmark,d$landmark)
stopifnot(!anyNA(index),!anyDuplicated(index),all(positions$center==d$center[index]))

# 29mr17.1  Inspect support on each side before pooling ----
# Complete coverage requires every tile. Adequate means
# at least 70% on each side. A weaker partial mean remains
# inspectable wherever at least one tile qualified.
print(values$near$left$meta[complete==FALSE,.(landmark,expected_tiles,valid_tiles,hidden_fraction)])
results <- list()
for (zone in names(values)) {
  side <- values[[zone]]
  for (label in names(side)) {
    x <- copy(side[[label]]$meta)
    y <- side[[label]]$values
    stopifnot(identical(x$landmark,d$landmark))
    x[,in_4437:=landmark %in% positions$landmark]
    if (label=="both") {
      a <- side$left$meta$valid_tiles
      b <- side$right$meta$valid_tiles
      stopifnot(all(a+b==x$valid_tiles),all(is.na(x$start)),all(is.na(x$end)))
      x[,adequate:=pmin(a,b)>=.7*expected_tiles/2]
    } else {
      exact <- bounds[panel==label & region==zone][match(positions$landmark,key)]
      stopifnot(identical(x$chrom[index],exact$chrom),all(x$start[index]==exact$start),
                all(x$end[index]==exact$end),all(x$complete[index]))
      x[,adequate:=valid_tiles>=.7*expected_tiles]
    }

    # 29mr17.2  PC1 stays on its native linear scale ----
    # The six individual scores need valid tiles and a usable
    # PC1 bin. Repeated bins reflect length across a region.
    for (tag in c("pc","e_pc")) {
      z <- as.matrix(x[,paste0(tag,"_",pc_labels),with=FALSE])
      a <- rowMeans(z[,1:3])
      b <- rowMeans(z[,4:6])
      x[,(paste0(tag,c("_c","_m","_d"))):=list(a,b,b-a)]
    }

    # 29mr17.3  Calculate the mean transformed signal within genotype ----
    # Preserve untransformed intensities separately. H3K36me2
    # has both the five-pair and six-pair definitions.
    for (mark in names(panels)) {
      obs <- y[,panels[[mark]]]
      k <- ncol(obs)%/%2L
      control <- obs[,seq_len(k),drop=FALSE]
      mutant <- obs[,k+seq_len(k),drop=FALSE]
      a <- rowMeans(log2(1+control))
      b <- rowMeans(log2(1+mutant))
      u <- rowMeans(control)
      v <- rowMeans(mutant)
      x[,(paste0(mark,c("_c","_m","_d","_lc","_lm","_ld"))):=list(a,b,b-a,u,v,v-u)]
      if (zone=="outer" && label=="both" && mark!="k36me2_six") {
        fields <- paste0(mark,c("_c","_m","_d"))
        prior <- as.matrix(d[,paste0("f_",fields),with=FALSE])
        current <- as.matrix(x[,..fields])
        stopifnot(all(is.na(prior)==is.na(current)))
        stopifnot(all(abs(prior-current)<=1e-6+1e-5*abs(prior),na.rm=TRUE))
      }
    }
    if (zone=="outer" && label=="both") stopifnot(identical(x$adequate,d$f_adequate))
    results[[length(results)+1L]] <- cbind(x,as.data.table(y))
  }
}
table <- rbindlist(results)
stopifnot(!anyDuplicated(table,by=c("landmark","region","side")))
summary <- table[,.(n=.N,complete=sum(complete),adequate=sum(adequate),min_tiles=min(valid_tiles),
    early_pc_complete=sum(e_pc_complete),complete_both_pc=sum(complete & pc_complete & e_pc_complete),
    pc_complete=sum(pc_complete)),by=.(region,side)]
print(summary)
saveRDS(table,file.path(out,"flanks.rds"))
saveRDS(table[region=="near" & side=="both",!c("start","end")],file.path(out,"flank_3_10.rds"))
write_precise(summary,file.path(out,"flank_qc.tsv"))
files <- c("flank_tiles_3_10.rds","flank_3_10.rds","flanks.rds","flank_tracks.tsv","flank_qc.tsv")
paths <- file.path(out,files)
write_precise(data.table(file=files,size=file.size(paths),sha256=fingerprint(paths)),file.path(out,"flank_sources.tsv"))
cat("Saved",nrow(table),"paired and separate flank records in",out,"\n")
