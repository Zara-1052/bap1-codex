# 29_joint/section_29j07_assignment_checks.R
# Could one library or the chosen labels account for the joint pattern?
# Unit    a complete library-label assignment or an omitted control or mutant library
# Inputs  29j01 joint sites, 29j03 pooled weights and 03b individual me3 and K36 profiles
# Outputs 29_joint/tables/ label matrices, 18,342 joint comparisons, assignment summaries and adult label contrasts
# From research/R in mariner_env run
# Rscript 29_joint/section_29j07_assignment_checks.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("29_polycomb/landmark_signals.R")
out <- joint_root
sites <- joint_sites()
raw <- as.data.table(read_panel("ub","local"))
raw <- raw[match(sites$row,row)]
stopifnot(identical(raw$row,sites$row),all(raw$center==sites$center))
p12 <- c(primary_tracks("me3","ctrl","P12"),primary_tracks("me3","mut","P12"))
k36 <- c(primary_tracks("k36me2","ctrl"),primary_tracks("k36me2","mut"))
adult <- c(primary_tracks("me3","ctrl"),primary_tracks("me3","mut"))
print(p12)
print(k36)

# 29j07.1  Enumerate genotype labels within each permitted block ----
# At P12 preserve the two collection dates. For K36 keep the original
# five pairs as one block. Each row supplies log-scale coefficients
# with mass minus one on controls and plus one on mutants.
assignments <- function(n,blocks) {
  choices <- lapply(blocks,function(ix) combn(c(ix,ix+n),length(ix),simplify=FALSE))
  combinations <- expand.grid(rev(lapply(choices,seq_along)))
  combinations <- as.matrix(combinations[,rev(seq_along(blocks)),drop=FALSE])
  out <- matrix(1/n,nrow(combinations),2L*n)
  for (i in seq_len(nrow(combinations))) {
    control <- unlist(lapply(seq_along(blocks),function(k) choices[[k]][[combinations[i,k]]]))
    stopifnot(length(unique(control))==n)
    out[i,control] <- -1/n
  }
  out
}
omissions <- function(n) {
  weights <- c(rep(-1,n),rep(1,n))
  out <- matrix(weights,nrow=2*n+1,ncol=2*n,byrow=TRUE)
  for (i in seq_len(2*n)) out[i+1L,i] <- 0
  out[,1:n] <- out[,1:n]/(-rowSums(out[,1:n]))
  out[,n+1:n] <- out[,n+1:n]/rowSums(out[,n+1:n])
  out
}
early_weights <- assignments(4L,list(1:2,3:4))
k36_weights <- assignments(5L,list(1:5))
colnames(early_weights) <- p12
colnames(k36_weights) <- k36
write_precise(cbind(data.table(id=seq_len(nrow(early_weights))-1L),as.data.table(early_weights)),file.path(out,"P12_assignments.tsv"))
write_precise(cbind(data.table(id=seq_len(nrow(k36_weights))-1L),as.data.table(k36_weights)),file.path(out,"K36_assignments.tsv"))
early_signal <- signal_log(as.matrix(raw[,..p12]))
k36_signal <- signal_log(as.matrix(raw[,..k36]))
stopifnot(max(abs(early_signal%*%early_weights[1L,]-sites$e_me3_d))<1e-6,
          max(abs(k36_signal%*%k36_weights[1L,]-sites$k36me2_d))<1e-6)

# 29j07.2  Use the same adjusted response under every assignment ----
# The adjustment excludes both label-dependent predictors. Control
# context, local activity and accessibility remain in this descriptive
# comparison. No data-selected search is included in the reference rate.
fixed <- c(local_keys,acetyl_keys,"lntss","lnref","gc","atac_c","protein_body","cgi")
model <- cbind(intercept=1,as.matrix(sites[,..fixed]))
sites[,adjusted:=lm.fit(model,me3_d)$residuals]
classified <- function(signal,weights,low) {
  values <- signal%*%t(weights)
  limits <- apply(values[!sites$held,,drop=FALSE],2L,quantile,
                  probs=if (low) 1/3 else 2/3,names=FALSE)
  result <- sweep(values,2L,limits,if (low) "<=" else ">")
  1*result
}
joint_check <- function(early,adult,mode) {
  result <- list()
  for (scope in c("all","holdout")) {
    keep <- if (scope=="holdout") sites$held else rep(TRUE,nrow(sites))
    d <- sites[keep]
    a <- early[keep,,drop=FALSE]
    b <- adult[keep,,drop=FALSE]
    total <- crossprod(a,b)
    # K36 cycles fastest in the source table. Row zero in each
    # assignment matrix is the original contrast.
    flatten <- function(z) as.vector(t(z))
    tab <- data.table(set=scope,early=rep(seq_len(ncol(a))-1L,each=ncol(b)),
             k36=rep(seq_len(ncol(b))-1L,times=ncol(a)),n=flatten(total))
    for (field in c("relative_new","cross","GT1","me3_d","adjusted")) {
      measurement <- as.numeric(d[[field]])
      numerator <- crossprod(a,b*measurement)
      contrast <- numerator/total-(sum(measurement)-numerator)/(nrow(d)-total)
      tab[,(field):=flatten(numerator)]
      tab[,(paste0(field,"_contrast")):=flatten(contrast)]
    }
    original <- d[early==3L & k36==1L]
    stopifnot(tab$n[1L]==nrow(original),tab$relative_new[1L]==sum(original$relative_new))
    tab[,mode:=mode]
    result[[scope]] <- tab
  }
  rbindlist(result)
}
reassigned <- joint_check(classified(early_signal,early_weights,FALSE),
                          classified(k36_signal,k36_weights,TRUE),"permute")
omitted <- joint_check(classified(early_signal,omissions(4L),FALSE),
                       classified(k36_signal,omissions(5L),TRUE),"omit")
all <- rbind(reassigned,omitted)
write_precise(all,file.path(out,"assignment_checks.tsv.gz"))

# 29j07.3  Count ties and include the original label among the extremal counts ----
# This is a calibration check. These comparisons do not supply
# selection-adjusted P values for the exploratory joint hypothesis.
fields <- c("relative_new","relative_new_contrast","cross","GT1","me3_d_contrast","adjusted_contrast")
summary <- list()
for (vary in c("both","early","K36")) {
  use <- switch(vary,both=all$n>0,early=all$k36==0,K36=all$early==0)
  for (field in fields) {
    values <- all[use,{
      x <- get(field)
      .(n=.N,observed=x[1L],min_alt=min(x[-1L]),max_alt=max(x[-1L]),p50_alt=median(x[-1L]),
        as_extreme=sum(x>=x[1L]-1e-12))
    },by=.(mode,set)]
    values[,c("vary","metric"):=list(vary,field)]
    summary[[paste(vary,field)]] <- values
  }
}
results <- rbindlist(summary)
print(results[metric=="relative_new" & vary=="both"])
write_precise(results,file.path(out,"assignment_summary.tsv"))

# 29j07.4  Reassign the adult response within the paired collections ----
# These 24 assignments concern the adult readout after weights have
# been fixed. They do not change the P12 or K36 selection.
response <- assignments(4L,list(1L,2L,3:4))
colnames(response) <- adult
matched <- readRDS(file.path(out,"matched_all.rds"))
comparisons <- list()
for (method in c("raw","basic","loc","history")) {
  weights <- matched$weights[test=="combined" & mode==method]
  i <- match(weights$landmark,sites$landmark)
  signal <- as.matrix(raw[i,adult,with=FALSE])
  delta <- log2(as.vector(crossprod(weights$w_high,signal))/as.vector(crossprod(weights$w_low,signal)))
  observed <- matched$ratio[test=="combined" & mode==method & window=="local",ratioD]
  estimates <- as.vector(response%*%delta)
  stopifnot(abs(estimates[1L]-observed)<1e-10)
  comparisons[[method]] <- cbind(as.data.table(response),data.table(mode=method,estimate=estimates))
}
write_precise(rbindlist(comparisons),file.path(out,"adult_label_checks.tsv"))
cat("Saved complete assignment and omission checks in",out,"\n")
