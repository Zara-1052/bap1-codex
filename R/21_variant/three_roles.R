# 21_variant/three_roles.R
# Keep the training, baseline and held-out groups disjoint within an assay.
role_groups <- list(z = list(1L,2:3,4:5), ac = list(1L,2:3,4:5),
                    ub = list(1:2,3:4,5:6), atac = list(c(1L,4L),c(2L,5L),c(3L,6L)))

# Use endpoints collapsed within each library. Counts measure fragments
# per kb per ten million unique autosomal pairs. A one-unit offset is added
# after averaging the sample columns within each genotype.
raw_halves <- function(mark, b, data, sources, sites, directory) {
  idx <- which(sources$mark == mark)
  meta <- sources[idx]
  setorder(meta,track)
  selected <- which(sites$band == b)
  stopifnot(all(sites$id[selected] == data$id))
  width <- distance_bands$hi[b+1L] - distance_bands$lo[b+1L] + 1L
  profiles <- lapply(seq_len(nrow(meta)),function(i) {
    counts <- readRDS(file.path(directory,paste0(meta$track[i],".rds")))
    counts[selected,c("u_left","u_right")] / meta$unique[i] * (1e7 * 1000 / width)
  })
  left <- do.call(cbind,lapply(profiles,function(x) x[,1]))
  right <- do.call(cbind,lapply(profiles,function(x) x[,2]))
  list(left=left,right=right,tracks=meta$track,offset=1)
}

# The H2AK119ub and H3K27ac versions use the supplied relative tracks in
# the freshly integrated 21b windows, with the original 0.25-unit offset.
track_halves <- function(mark,b,data,tracks,directory) {
  labels <- tracks$track[tracks$mark == mark]
  windows <- rbindlist(lapply(chromosomes_mm10,function(chr) {
    values <- as.data.table(read_parquet(file.path(directory,paste0(chr,".parquet")),
                                         c("id","reference","band","side",labels)))
    values[reference == "lineage" & band == b]
  }))
  indexed <- function(side_name) {
    x <- windows[side == side_name]
    stopifnot(!anyDuplicated(x$id))
    i <- match(data$id,x$id)
    if (anyNA(i)) stop("Missing arm for ",data$id[which(is.na(i))[1]])
    as.matrix(x[i,..labels])
  }
  list(left=indexed("L"),right=indexed("R"),tracks=labels,offset=.25)
}

# Calculate right-left differences on the control and mutant log2 scales.
# Return the within-group response and the two baseline measurements.
three_responses <- function(profiles, mark, tracks) {
  info <- tracks[match(profiles$tracks,tracks$track)]
  stopifnot(all(info$mark == mark),all(is.finite(profiles$left)),all(is.finite(profiles$right)))
  lapply(role_groups[[mark]],function(ids) {
    ctrl <- info$condition == "ctrl" & info$replicate %in% ids
    mut <- info$condition == "mut" & info$replicate %in% ids
    stopifnot(sum(ctrl) == length(ids),sum(mut) == length(ids))
    means <- function(x, use) log2(rowMeans(x[,use,drop=FALSE]) + profiles$offset)
    control_l <- means(profiles$left,ctrl)
    control_r <- means(profiles$right,ctrl)
    mutant_l <- means(profiles$left,mut)
    mutant_r <- means(profiles$right,mut)
    list(ctrl=control_r - control_l, ctrlmean=(control_r + control_l)/2,
         diff=(mutant_r - mutant_l) - (control_r - control_l))
  })
}

# The held-out response never enters selection or balance for this assay.
# Baseline covariates for all other assays use their first registered split.
# Withhold DNA batch B when balancing on A, and vice versa.
fit_rotation <- function(data, mark, b, role, profiles, adjust, dna_control, draws) {
  training <- role$training + 1L
  baseline <- role$baseline + 1L
  held <- role$held + 1L
  score <- profiles[[training]]$diff
  threshold <- as.numeric(quantile(abs(score), .8, type=7L))
  keep <- which(abs(score) >= threshold & abs(score) > 1e-7)
  chosen <- data[keep]
  score <- score[keep]
  direction <- sign(score)
  test <- other_half[[dna_control]]
  for (field in c("ctrl","ctrlmean")) {
    new_value <- single_precision(profiles[[baseline]][[field]][keep])
    set(chosen, j=paste0(mark,"_A",field),value=new_value)
  }
  extra <- if (adjust == "changes") setdiff(balance_marks,mark) else character()
  terms <- balance_features(chosen,"A",dna_control,extra)
  fit <- overlap_weights(score,terms)
  w <- fit$w
  common <- data.table(mark=mark,format=ifelse(mark %in% c("z","atac"),"raw","tracks"),
                       band=b,training=role$training,baseline=role$baseline,held=role$held,
                       adjust=adjust,dna_test=test,n=length(w),ess=fit$ess,
                       max_imbalance=fit$imbalance,supported=fit$supported)
  labels <- c(dna_ends,"held_signal")
  membership <- data.table(id=chosen$id,direction=direction,weight=w)
  if (!fit$supported) {
    print(common)
    return(list(summary=cbind(common,data.table(outcome=labels)),membership=membership))
  }
  actual <- as.matrix(chosen[,paste0(dna_ends,"_",test),with=FALSE])
  oriented <- cbind(actual,profiles[[held]]$diff[keep]) * direction
  estimates <- as.vector(crossprod(w,oriented))
  stopifnot(abs(sum(estimates[1:2]) - estimates[3]) < .0001)
  ranges <- chromosome_intervals(oriented,chosen$chrom,draws,w)
  rows <- lapply(seq_along(labels),function(j) {
    y <- oriented[,j]
    item <- list(outcome=labels[j], training_mean=sum(w*abs(score)), raw_mean=mean(y),
                 observed=estimates[j],chr025=ranges[1,j],chr975=ranges[2,j],
                 positive=sum(w[y>1e-5]),negative=sum(w[y< -1e-5]))
    if (labels[j] != "held_signal") {
      pools <- if (test == "A") c(0L,2L) else c(1L,3L)
      for (i in pools) {
        item[[paste0("ctrl",i)]] <- sum(w * direction * chosen[[paste0(labels[j],"_y",i)]])
        item[[paste0("mut",i)]] <- sum(w * direction * chosen[[paste0(labels[j],"_y",i+4L)]])
      }
    }
    cbind(common,as.data.table(item))
  })
  list(summary=rbindlist(rows,fill=TRUE),membership=membership)
}
