# 29_gene_links/regional_context.R
# Local and regional contrasts in disjoint windows. The same site
# can be eligible under more than one definition.
source("29_gene_links/gene_links.R")
definitions <- c("neighborhood","disjoint","inside","distant")
base_context <- c("Fold","Conc_ctrl","lnwidth","ub_c","ub_d","ac_c","ac_d","gc","lnref","lntss",
                  "e_me3_c","atac_c","pc_c")
extended_context <- c("e_ub_c","e_ub_d","e_ac_c","e_ac_d","e_me3_d","e_pc_c","e_pc_d","z_c","z_d",
   "ring_c","ring_d","k27me1_c","atac_d","pc_d","b_ac_c","b_ub_c","b_ub_d","b_ac_d","b_atac_d",
   "b_atac_c","sum_c","hmc_c")
antibodies <- c("me3","k36me2","k36me3","ac","ub","z","atac","ring","zac","k27me1")
changes <- c(paste0(antibodies,"_d"),"mc_d","sum_d","hmc_d")
outcomes <- c("me3_d","b_me3_d","focal_me3","rna_outcome","k36me3_d","b_k36me3_d","z_d","zac_d",
      "sum_d","b_sum_d","hmc_d","b_hmc_d")
background_fields <- c(changes,"ub_c","ac_c","atac_c","k36me2_c","k36me3_c","me3_c","sum_c","hmc_c")
tracks_for <- function(mark) c(track_key("adult",mark,"ctrl"),track_key("adult",mark,"mut"))
regional_fields <- unique(c(background_fields,unlist(lapply(antibodies,tracks_for))))
measurement_targets <- function(mark) {
  fields <- c(outcomes,"rna_check","focal_z","focal_ac","focal_k363")
  remove <- startsWith(fields,mark) | startsWith(fields,paste0("b_",mark))
  if (mark=="k36me3") remove <- remove | fields=="focal_k363"
  fields[!remove]
}

# Use an intercept alone, the local variables, or a larger design
# with regional chromatin. Standardize with a population SD once
# within the full cohort, before leaving out any chromosome.
context_design <- function(d,mode,definition) {
  if (mode=="raw") return(matrix(1,nrow(d),1L,dimnames=list(NULL,"intercept")))
  fields <- c(base_context,"rna_start")
  if (definition!="neighborhood") fields <- c(fields,"pos","loglength")
  if (mode=="extended") fields <- c(fields,extended_context)
  x <- as.matrix(d[,..fields])
  square <- c("ub_c","ub_d","ac_c","ac_d","gc","e_me3_c","rna_start")
  extra <- x[,square,drop=FALSE]^2
  colnames(extra) <- paste0(square,"_sq")
  x <- cbind(x,extra)
  centered <- sweep(x,2L,colMeans(x),"-")
  sd <- sqrt(colMeans(centered^2))
  sd[sd==0] <- 1
  cbind(intercept=1,sweep(centered,2L,sd,"/"))
}
# Each library number provides a paired local change and an
# independent-region change in log2(1 + normalized track height).
# The second predictor subtracts regional from local change.
paired_predictors <- function(d,mark,local) {
  fields <- tracks_for(mark)
  i <- match(d$row,local$row)
  stopifnot(!anyNA(i),all(local$center[i]==d$center))
  background <- paste0("b_",fields)
  difference <- function(x) {
    signal <- signal_log(x)
    n <- ncol(signal)%/%2L
    signal[,n+seq_len(n)]-signal[,seq_len(n)]
  }
  focus <- difference(as.matrix(local[i,..fields]))
  broad <- difference(as.matrix(d[,..background]))
  stopifnot(max(abs(rowMeans(focus)-d[[paste0(mark,"_d")]]))<1e-6,
            max(abs(rowMeans(broad)-d[[paste0("b_",mark,"_d")]]))<1e-6)
  array(c(broad,focus-broad),dim=c(dim(broad),2L),
        dimnames=list(d$landmark,NULL,c("broad","extra")))
}
