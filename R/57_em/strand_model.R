# 57_em/strand_model.R
# One design matrix per ordered panel. Each single-orientation score
# was standardized over 4,096 contexts before subtracting its opposite.
source("56_direction/selected_sites.R")
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
em_tables <- "57_em/tables"
em_panel <- function() readRDS(file.path(em_tables,"paired.rds"))
pair_labels <- c("M1","M2","F1","F2")
strand_terms <- c("intercept","A","B","TM","D1","shift_A","shift_TM")
strand_outputs <- c(strand_terms,"mean")
strand_groups <- c("gain","stable","loss","background","gain_both","gain_neither","gain_ac_loss","loss_ac_loss")
strand_design <- function(panel,profiles=read_preferences()) {
  direct <- orientation_scores(panel$code,profiles)
  shifted <- orientation_scores(panel$shift,profiles)
  # Site values carry the plus-minus sign. The +21 bp control uses
  # a new flank with a fixed central CG, not a second observed dyad.
  design <- cbind(1,direct[,c("A","B","TM","D1")],shifted[,c("A","TM")])
  dimnames(design) <- list(NULL,strand_terms)
  stopifnot(all(is.finite(design)))
  design
}
# Stable sites were sampled through the random background only. A tail
# CpG may contribute under more than one independent control screen.
screen_sites <- function(panel,screen) {
  sets <- list()
  for (group in strand_groups) {
    if (group=="background") sets[[group]] <- panel$background
    else {
      draw <- if (group=="stable") panel$background else panel$tail
      sets[[group]] <- draw & panel[[paste0(group,screen)]]
    }
  }
  kr <- sets$gain_both
  ac <- sets$gain_ac_loss
  sets$gain_KR <- kr & !ac
  sets$gain_Aclow <- ac & !kr
  sets$gain_remainder <- sets$gain & !ac & !kr
  sets$gain_both_ac <- kr & ac
  sets$gain_neither_noac <- sets$gain_neither & !ac
  stopifnot(all(sets$gain==sets$gain_KR+sets$gain_Aclow+sets$gain_remainder+sets$gain_both_ac))
  sets
}

# Fit the same regression separately to each outcome. Use chromosome
# cross-products to refit after each omission. The unadjusted mean is
# the response sum divided by n. The fitted intercept is a separate term.
strand_fit <- function(x,y,chrom,check=FALSE) {
  stopifnot(nrow(x)==nrow(y),all(is.finite(x)),all(is.finite(y)),
            identical(colnames(x),strand_terms),all(x[,1]==1),
            identical(unique(chrom),1:19),!is.unsorted(chrom))
  k <- ncol(x)
  fields <- colnames(y)
  total <- matrix(0,k,k+ncol(y))
  by_chr <- lapply(split(seq_along(chrom),chrom),function(i)
    crossprod(x[i, ,drop=FALSE],cbind(x[i, ,drop=FALSE],y[i, ,drop=FALSE])))
  for (v in by_chr) total <- total+v
  moments <- c(list(total),lapply(by_chr,function(v) total-v))
  coefs <- array(NA_real_,c(20L,k+1L,ncol(y)),
      dimnames=list(c("full",autosomes),strand_outputs,fields))
  for (i in seq_along(moments)) {
    reference <- moments[[i]][,seq_len(k)]
    response <- moments[[i]][,k+seq_along(fields),drop=FALSE]
    if (kappa(reference,exact=TRUE)>=1e4) stop("Ill-conditioned normal equations at omission ",i-1L)
    coefs[i,seq_len(k), ] <- solve(reference,response)
    coefs[i,k+1, ] <- response[1, ]/reference[1,1]
  }
  if (check) {
    direct <- lm.fit(x,y)
    stopifnot(direct$rank==k,max(abs(direct$coefficients-coefs[1,seq_len(k), ]))<1e-8)
  }
  coefs
}
em_responses <- function(data,id,rows,reported=FALSE) {
  depth <- data$depth[rows,id, ]
  value <- if (reported) data$hundredths[rows,id, ]/100 else data$percent[rows,id, ]
  plus <- value[,1]
  minus <- value[,2]
  forward <- plus*(100-minus)/100
  reverse <- (100-plus)*minus/100
  stopifnot(min(depth)>0,max(abs(forward-reverse-(plus-minus)))<1e-8)
  # The sum below describes discordance under independent draws.
  # Paired frequencies alone cannot count asymmetric DNA molecules.
  cbind(strand_T=plus-minus,log_depth_ratio=log2(depth[,1]/depth[,2]),
        mean_T=(plus+minus)/2,discordance=forward+reverse)
}
em_selection <- function(data,id,sites,rule) {
  depth <- if (startsWith(rule,"each"))
     pmin(data$depth[,id,1],data$depth[,id,2]) else data$min_depth
  cutoff <- as.integer(sub("^[a-z]+([0-9]+).*","\\1",rule))
  which(sites & depth>=cutoff)
}
