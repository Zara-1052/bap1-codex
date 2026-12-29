# 54_tissue/plasmid_scores.R
# The same dyad has two different oriented 8-mers. Derive them
# from the reference using circular coordinates on the plasmid.
score_plasmid <- function(sites,ref,scores) {
  oriented <- ref[ref$name=="plasmid_puc19c", ]
  stopifnot(identical(oriented$reverse,0:1))
  word <- character(nrow(sites))
  for (r in 0:1) {
    i <- which(sites$reverse==r)
    size <- oriented$n[r+1L]
    pos <- if (r==1) size-1L-sites$pos0[i] else sites$pos0[i]
    bases <- strsplit(oriented$bases[r+1L],"",fixed=TRUE)[[1]]
    flank <- lapply(-3:4,function(k) bases[(pos+k) %% size+1L])
    word[i] <- do.call(paste0,flank)
  }
  index <- match(word,scores$words)
  stopifnot(!anyNA(index),all(substr(word,4,5)=="CG"),all(sites$dyad==sites$pos0-sites$reverse))
  sites$context <- index-1L
  sites$dyad_context <- pmin(sites$context,scores$complement[index])
  for (label in scores$labels) {
    sites[[label]] <- scores$profiles["forward",index,label]
    sites[[paste0(label,"_pair")]] <- scores$profiles["primary",index,label]
  }
  sites
}

# Percent differences are forward minus reverse for both the score
# and observed retention. A complete dyad is one observation here.
control_models <- list(oxidation="TM",tet_one="E1",alternative="A",
     joint=c("TM","A","B","D1","gc","extra_cg"),
     formation=c("E1","A","B","D1","gc","extra_cg"))
fit_plasmid <- function(sites) {
  stopifnot(!anyDuplicated(sites[c("dyad","reverse")]),all(sites$opportunities>0))
  value <- sites$kept/sites$opportunities
  forward <- which(sites$reverse==0)
  reverse <- which(sites$reverse==1)
  paired <- intersect(sites$dyad[forward],sites$dyad[reverse])
  left <- forward[match(paired,sites$dyad[forward])]
  right <- reverse[match(paired,sites$dyad[reverse])]
  stopifnot(all(sites$dyad_context[left]==sites$dyad_context[right]))
  rows <- list()
  for (weight in c("sites","reads","within_dyads")) {
    within <- weight=="within_dyads"
    y <- if (within) value[left]-value[right] else value
    if (length(y)<20) next
    w <- if (weight=="reads") sites$opportunities else rep(1,length(y))
    for (model in names(control_models)) {
      features <- control_models[[model]]
      if (within) features <- setdiff(features,c("gc","extra_cg"))
      x <- as.matrix(sites[features])
      if (within) x <- x[left, ,drop=FALSE]-x[right, ,drop=FALSE]
      design <- cbind(intercept=1,x)
      if (qr(design)$rank<ncol(design)) next
      fit <- lm.wfit(design,100*y,w)
      rows[[paste(weight,model)]] <- data.frame(weight,model,feature=features,
           value=unname(fit$coefficients[-1L]),n=length(y))
    }
  }
  dplyr::bind_rows(rows)
}
