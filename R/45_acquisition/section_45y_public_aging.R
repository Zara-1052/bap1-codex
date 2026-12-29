# 45_acquisition/section_45y_public_aging.R
# Do sites selected on aging in other mice predict the Bap1 response?
# Unit: a tile measured by He WGBS, TAB and all lab pools at the same dyads.
# Inputs: 45a tiles and 45v coverage grids at depth three or five.
# Output: 45_acquisition/tables/public_age_by_chrom.tsv.gz
# Working directory: research/R
# Rscript 45_acquisition/section_45y_public_aging.R

source("45_acquisition/outside_dna.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
manifest <- read.delim(file.path(tables,"independent_grid.tsv"))
pools <- dna_pools()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The first comparison uses every lab sample. Subsequent comparisons
# also select on a normal lab trajectory and then require disjoint test pools.
# Non-H includes untyped modified bases, so it is distinct from measured 5mCG.
lab_trajectory <- function(x,early,late) {
  if (early==0) {
    screen <- c(1:4,9:12)
    test <- matrix(1:16,4,byrow=TRUE)
  } else {
    role <- age_roles(early,late,pools)
    screen <- role$screen
    test <- role$test
  }
  mean_pool <- function(mark,i) rowMeans(x[paste0(mark,i-1L)])
  ages <- matrix(screen,2,byrow=TRUE)
  normal <- mean_pool("total",ages[2, ])-mean_pool("total",ages[1, ])
  total <- sapply(1:4,function(j) mean_pool("total",test[j, ]))
  hmc <- sapply(1:4,function(j) mean_pool("hmc",test[j, ]))
  P12 <- total[,2]-total[,1]
  adult <- total[,4]-total[,3]
  h_early <- hmc[,2]-hmc[,1]
  h_late <- hmc[,4]-hmc[,3]
  metrics <- cbind(P12,adult,interaction=adult-P12,control_age=total[,3]-total[,1],
      nonH_P12=P12-h_early,hmc_P12=h_early,nonH_adult=adult-h_late,hmc_adult=h_late,
      hmc_control_age=hmc[,3]-hmc[,1],control_P12=total[,1],control_adult=total[,3])
  arms <- if (early==0) list(all=rep(TRUE,nrow(x))) else
      list(control_gain=normal>=20,control_loss=normal<= -20,control_stable=abs(normal)<=5)
  list(values=metrics,arms=arms)
}

# 2. At least five common CpGs must pass the selected depth in every
# comparison library. Keep the signs from one pair of age references
# separate from measurements on the other pair. W denotes total WGBS
# and T denotes TAB. Age differences are older minus younger.
public_groups <- function(chr,mode) {
  d <- outside_table(chr,"tiles",mode,manifest)
  tiles <- read_500(chr)
  eligible <- tiles[tiles$clean & tiles$n>=5L, ]
  stopifnot(all(d$start==eligible$start),all(d$n<=eligible$n))
  use <- d$n>=5L
  x <- d[use, ]
  y <- eligible[use, ]
  stopifnot(all(is.finite(as.matrix(x[-1]))))
  meta <- data.frame(nref=y$nref,dyads=x$n,W7_a=x$W7_1,W7_b=x$W7_2,W79_a=x$W79_1,W79_b=x$W79_2,
     atac_gain=y$atac_gain,atac_loss=y$atac_loss,ring_gain=y$ring_gain,ub_gain=y$ub_gain)
  pairs <- list()
  for (age in c("adult","young")) for (j in 0:3) {
    index <- if (age=="adult") 8L+j else j
    # The original subtraction occurred before widening the stored floats.
    pairs[[paste0(age,"_pair_",j)]] <- float32(x[[paste0("total",index+4L)]]-x[[paste0("total",index)]])
  }
  lab <- rbind(data.frame(early=0L,late=0L),age_folds)
  profiles <- lapply(1:5,function(i) lab_trajectory(x,lab$early[i],lab$late[i]))
  records <- list()
  for (seven in 1:2) for (old in 1:2) {
    observed <- float32(x[[paste0("W79_",old)]]-x[[paste0("W7_",seven)]])
    W7 <- x[[paste0("W7_",3L-seven)]]
    W79 <- x[[paste0("W79_",3L-old)]]
    T7 <- x[[paste0("T7_",3L-seven)]]
    T79 <- x[[paste0("T79_",3L-old)]]
    reference <- cbind(W7,W79,W_age=W79-W7,T7,T79,T_age=T79-T7,train=observed)
    rules <- list(reference_gain=observed>=10,reference_loss=observed<= -10,
                  reference_stable=abs(observed)<=3,all=rep(TRUE,length(observed)))
    alternatives <- list()
    for (cutoff in c(5,20,30)) {
      alternatives[[paste0("gain",cutoff)]] <- observed>=cutoff
      alternatives[[paste0("loss",cutoff)]] <- observed<= -cutoff
    }
    # Include pair-level responses only with no lab screen.
    for (i in seq_len(nrow(lab))) {
      profile <- profiles[[i]]
      tests <- if (i==1) c(rules,alternatives) else rules
      values <- cbind(reference,profile$values,data.matrix(meta))
      if (i==1) values <- cbind(values,data.matrix(as.data.frame(pairs)))
      for (arm in names(profile$arms)) for (name in names(tests)) {
        kept <- which(profile$arms[[arm]] & tests[[name]])
        if (!length(kept)) next
        totals <- colSums(values[kept,,drop=FALSE])
        records[[length(records)+1L]] <- data.frame(mode,chrom=chr,seven,old,P12_ref=lab$early[i],
          adult_ref=lab$late[i],arm,subset=name,n=length(kept),as.list(totals))
      }
    }
  }
  cat(mode,chr,nrow(x),"tiles,",length(records),"nonempty sets\n")
  dplyr::bind_rows(records)
}
jobs <- expand.grid(chrom=autosomes,mode=c("he3","he5"),stringsAsFactors=FALSE)
results <- parallel::mclapply(seq_len(nrow(jobs)),function(i)
   public_groups(jobs$chrom[i],jobs$mode[i]),mc.cores=workers)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(results[[bad[1]]])}
totals <- dplyr::bind_rows(results)
print(head(totals[c("chrom","mode","seven","old","arm","subset","n","W_age","adult")]))
write_precise(totals,file.path(tables,"public_age_by_chrom.tsv.gz"))
cat("Saved",nrow(totals),"chromosome sums in",tables,"\n")
