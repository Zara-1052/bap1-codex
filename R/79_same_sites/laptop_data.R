# 79_same_sites/laptop_data.R
# Only the saved count releases, labels, weights, score table and small
# input decoders are needed here. No genome index, alignment or Python.
source("38_gene_contacts/strand_counts.R")
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
local_tables <- "79_same_sites/tables"
local_inputs <- c(libraries="45_acquisition/tables/libraries.tsv",
    donors="01_measurements/tables/deep_EM_evoC.tsv",sites="58_evoc/request/sites.tsv.gz",
    spec="58_evoc/request/spec.json",panel="56_direction/tables/em_panel.rds",
    ev="../investigations/evoc_strands/input/evoc_strands.zip",
    em="../investigations/em_strands/input/cg_strands.zip",
    scores=file.path(local_tables,"score_differences.tsv.gz"),
    windows="45_acquisition/tables/windows.rds",dna=file.path(local_tables,"window_dna.rds"),
    weights="55_regulatory/ordered/gain_quadratic_main_weights.rds",
    calibration="55_regulatory/tables/calibration_gain_quadratic.tsv")
# Align EM columns to evoC by checking the 24 contributor and library
# labels. The resulting EM order is F1, F2, M1, M2 within genotype.
read_paired_dna <- function(paths=local_inputs) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Required input missing ",missing[[1]])
  bridge <- read.delim(paths[["donors"]])
  pools <- read.delim(paths[["libraries"]])
  adult <- pools[pools$stage=="adult", ]
  tag <- paste0(ifelse(adult$condition=="control","ctrl","mut"),"_",
                toupper(substr(adult$sex,1,1)),adult$batch)
  check <- tag[match(bridge$sample,adult$sample_id)]
  bad <- which(is.na(check) | bridge$em_sample!=check)
  if (length(bad)) stop("Inconsistent adult EM assignment for ",bridge$sample[bad[1]])
  x <- read_strand_archives(panel_path=paths[["panel"]],keys_path=paths[["sites"]],
       spec_path=paths[["spec"]],evoc_path=paths[["ev"]],em_path=paths[["em"]],
       library_path=paths[["libraries"]],donor_path=paths[["donors"]])
  ev <- x$evoc
  n <- ev[, ,"T", ]+ev[, ,"C", ]
  valid <- rowSums(n==0)==0L
  n[n==0L] <- NA_integer_
  ev_pct <- lapply(c("T","M","H"),function(field) 100*ev[, ,field, ]/n)
  names(ev_pct) <- c("T","M","H")
  em_depth <- x$em[, ,"n", ]
  covered <- valid & rowSums(em_depth==0)==0L
  em_depth[em_depth==0L] <- NA_integer_
  em_pct <- 100*x$em[, ,"mod", ]/em_depth
  stopifnot(identical(dimnames(em_pct)[[3]],tag))
  list(panel=as.data.frame(x$panel),ev=ev_pct,em=em_pct,ev_complete=valid,
       common=covered,pools=pools,chrom=match(x$panel$chrom,autosomes))
}
# Rebuild the six varying flank bases without a genomic reference.
# Codes in the chromosome table are zero-based digits in A, C, G, T order.
read_scores <- function(panel,path=local_inputs[["scores"]]) {
  score <- read.delim(path)
  code <- 0:4095
  word <- rep("",length(code))
  rc <- integer(length(code))
  for (j in 0:5) {
    letter <- (code%/%4^j)%%4
    rc <- 4L*rc+3L-letter
    word <- paste0(c("A","C","G","T")[letter+1L],word)
    if (j==2L) word <- paste0("CG",word)
  }
  a <- as.matrix(score[c("A","B","TM","D1")])
  stopifnot(identical(word,score$word),all(rc[rc+1L]==code),max(abs(a+a[rc+1L, ]))<1e-12,
            all(panel$code %in% code),all(panel$shift %in% code))
  cbind(a[panel$code+1L, ],A21=a[panel$shift+1L,"A"],TM21=a[panel$shift+1L,"TM"])
}
# Identify held-out pools from their labels without relying on the
# original array arithmetic. The genotype order is control, then mutant.
portable_pairs <- function(pools,calibration) {
  result <- list()
  early <- pools$stage=="P12"
  control <- pools$condition=="control"
  for (e in 1:2) for (a in 1:2) for (sex in c("F","M")) {
    key <- paste0(e,a,sex)
    name <- paste("gain","quadratic",paste0(e,a),sex,sep="_")
    record <- calibration[calibration$name==name, ]
    suffix <- endsWith(pools$sample_id,paste0("-",e))
    chosen <- (early & suffix) | (!early & pools$batch==a)
    screen <- which(chosen & control)
    test <- which(!chosen & toupper(substr(pools$sex,1,1))==sex)
    third <- c(record$calibration_early,record$calibration_adult)+1L
    stopifnot(nrow(record)==1L,all(pools$offset==0:15),length(screen)==4L,length(test)==4L,
        all(control[test]==c(TRUE,FALSE,TRUE,FALSE)),all(early[test]==c(TRUE,TRUE,FALSE,FALSE)),
        length(unique(c(screen,test,third)))==10L,
        identical(paste(screen-1L,collapse=","),record$selection),
        all(c(record$held_early,record$held_adult)==test[c(1,3)]-1L))
    result[[key]] <- list(early=e,adult=a,sex=sex,screen=screen,test=test)
  }
  result
}
source_slope <- function(scores,observations,selected) {
  i <- which(selected & rowSums(!is.finite(observations))==0L)
  difference <- observations[i,1, ,drop=FALSE]-observations[i,2, ,drop=FALSE]
  result <- lm.fit(cbind(1,scores[i, ]),matrix(difference,nrow=length(i)))
  stopifnot(result$rank==7L)
  unname(as.matrix(result$coefficients)[2, ])
}
# Return adult mutant minus control on the two measured strands of
# the same CpG. EM has only the eight adult libraries.
adult_difference <- function(data,held) {
  out <- array(NA_real_,c(nrow(data$panel),2L,4L),
       dimnames=list(NULL,c("plus","minus"),c("T","M","H","EM")))
  for (name in names(data$ev)) {
    y <- data$ev[[name]]
    out[, ,name] <- y[, ,held[4]]-y[, ,held[3]]
  }
  out[, ,"EM"] <- data$em[, ,held[4]-8L]-data$em[, ,held[3]-8L]
  out
}
