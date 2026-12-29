# 61_state_mixture/independent_certificates.R
# Rebuild the direct effects and inequalities without calling a solver.

# Recover each atlas state and quarter directly from the full peak arrays.
# The sparse weights and ordered panel IDs select exactly the same elements.
direct_profiles <- function(sex,elements,anchor,states,quarters,counts,fine) {
  selected <- states[states$Sex==sex,]
  normal <- counts[elements$order+1L,selected$key_id]
  colnames(normal) <- selected$state
  k <- which(quarters$Sex==sex)
  q <- fine[elements$order+1L,k]
  colnames(q) <- paste0(quarters$level[k],"Q",quarters$quarter[k])
  full <- cbind(normal,q)
  cbind(sweep(full,2,colMeans(full[anchor,]),"/"),uniform=1)
}

# Unweighted means use every site. Weighted means must use two unit-mass
# arms that have no overlap with the marker denominator.
direct_samples <- function(arm,normal,measured,anchor,panels,matched,weights,sum_columns=colSums) {
  p <- panels[panels$mode=="main",]
  target <- p$kind=="target" & p$split=="11"
  marker <- p$arm==arm & p$kind %in% c("specific","pair","bright","similar")
  ref <- bulk <- list()
  for (k in which(target | marker)) {
    id <- if (target[k]) p$name[k] else paste(p$kind[k],p$name[k],sep="/")
    i <- p$ordered_ids[[k]]+1L
    stopifnot(!anyDuplicated(i),length(i)==p$number[k],all(anchor[i]==marker[k]))
    bulk[[id]] <- sum_columns(measured[i,])/length(i)
    ref[[id]] <- sum_columns(normal[i,])/length(i)
  }
  primary <- subset(matched,train==arm & assay=="end" & context=="reference" &
    classes=="states" & comparison!="anchor" & group %in% c("R_gain","G_both","L_acloss"))
  for (k in seq_len(nrow(primary))) for (side in c("a","b")) {
    label <- if (side=="a") primary$group[k] else primary$comparison[k]
    id <- paste0("matched/",label)
    selected <- weights[weights$fit_id==primary$fit_id[k] & weights$side==side,]
    i <- selected$id+1L
    w <- selected$weight
    stopifnot(primary$test[k]!=arm,!any(anchor[i]),abs(sum(w)-1)<1e-10)
    bulk[[id]] <- sum_columns(measured[i,]*w)
    ref[[id]] <- sum_columns(normal[i,]*w)
  }
  list(measured=do.call(rbind,bulk),reference=do.call(rbind,ref))
}
direct_contrast <- function(y) {
  # Each arm has its own genotype mean. Use the explicit model matrix
  # rather than the collection-centering shortcut in the paired fit.
  derivative <- function(x) {
    mu <- ave(x,mutant,FUN=mean)
    log2(mu)+(x-mu)/(log(2)*mu)
  }
  change <- derivative(y[1,])-derivative(y[2,])
  design <- cbind(1,as.numeric(batch=="July"),as.numeric(mutant))
  fit <- lm.fit(design,change)
  stopifnot(fit$rank==3L)
  effect <- unname(fit$coefficients[3])
  se <- sqrt(sum(fit$residuals^2)/9*solve(crossprod(design))[3,3])
  ratio <- log2(rowMeans(y[,mutant])/rowMeans(y[,!mutant]))
  stopifnot(abs(effect-ratio[1]+ratio[2])<1e-12)
  c(effect=effect,se=se)
}
direct_prior <- function(label,states) {
  term <- strsplit(label,"_given_",fixed=TRUE)[[1]]
  j <- match(term[2],states)
  plain <- sub("Q.*","",states)
  M <- matrix(0,length(states),length(states))
  switch(term[1],
    ctrl_mature={ M[j,] <- .7-as.numeric(plain=="P63mat") },
    ctrl_early={ M[j,] <- as.numeric(plain %in% early_states)-.02 },
    ctrl_granule={ M[j,] <- .5-as.numeric(plain %in% granule_states) },
    mut_granule={ M[,j] <- .5-as.numeric(plain %in% granule_states) },
    stop("Unknown restriction ",label))
  M
}
