# 72_tet_changes/region_groups.R
# Every group definition uses the anchors carried forward from 71c.
# The second set of labels describes external age or genotype, while
# pc_hist always refers to the Purkinje accessibility at the same base.
source("71_purkinje_sites/region_means.R")
tet_tables <- "72_tet_changes/tables"
chromosomes <- paste0("chr",1:19)
pc_draws <- function() readRDS(file.path(tet_tables,"chromosome_draws.rds"))
element_groups <- function(x) {
  categories <- list(pc=c("early","late","both"),frank=c("early","late"),
                     gc=c("early","late"),atac=c("gain","loss","other"))
  panels <- list()
  for (key in names(categories)) for (label in categories[[key]]) {
    name <- paste(key,label,sep="_")
    select <- x$source==key & x$category==label
    panels[[name]] <- select
    if (key=="pc") {
      panels[[paste0(name,"_distal")]] <- select & x$distal
      panels[[paste0(name,"_narrow")]] <- select & x$width<=500L
      panels[[paste0(name,"_isolated")]] <- select & x$isolated
      for (count in c(0L,2L)) {
        group <- paste0(name,"_p7_",count)
        panels[[group]] <- select & x$pc7==count
        panels[[paste0(group,"_distal")]] <- panels[[group]] & x$distal
      }
    } else {
      for (history in c("early","late","both","neither"))
        panels[[paste0(name,"_pc_",history)]] <- select & x$pc_hist==history
    }
  }
  stopifnot(!anyNA(unlist(panels,use.names=FALSE)))
  panels
}

# Restore the original element order before subtracting windows.
# Unobserved rows stay in place until both denominators are checked.
paired_regions <- function(panel,elements) {
  data <- pc_regions(panel)
  ordered <- function(which_window) {
    x <- data[data$window==which_window, ]
    x <- x[order(x$id), ]
    stopifnot(nrow(x)==nrow(elements),all(x$id==seq_len(nrow(elements))-1L))
    rownames(x) <- NULL
    x
  }
  list(core=ordered("core"),flank=ordered("flank"))
}
# Percentages at one location become percentage-point differences.
# P7 and P12 are different developmental references. The two disease
# comparisons also use different backgrounds and experimental units.
pc_changes <- function(data,shares=FALSE) {
  stages <- c(pc_stages,"eC","eK","aC","aK")
  used <- stages[paste0(stages,"_m") %in% names(data)]
  values <- data[as.vector(rbind(paste0(used,"_m"),paste0(used,"_h")))]
  for (key in used) values[[paste0(key,"_s")]] <- data[[paste0(key,"_m")]]+data[[paste0(key,"_h")]]
  differences <- list(pcDev=c("wt","p7"),pcKO=c("tk","wt"),baDev=c("aC","eC"),
                      baKO=c("aK","aC"),baEarly=c("eK","eC"))
  for (name in names(differences)) {
    pair <- differences[[name]]
    if (!all(pair %in% used)) next
    for (mark in c("m","h","s")) {
      key <- paste(pair,mark,sep="_")
      values[[paste(name,mark,sep="_")]] <- values[[key[1]]]-values[[key[2]]]
    }
  }
  if (shares) {
    for (key in used) {
      total <- values[[paste0(key,"_s")]]
      values[[paste0(key,"_r")]] <- 100*values[[paste0(key,"_h")]]/ifelse(total>0,total,NA_real_)
    }
    for (name in c("pcDev","pcKO","baDev","baKO")) {
      keys <- paste0(differences[[name]],"_r")
      values[[paste0(name,"_r")]] <- values[[keys[1]]]-values[[keys[2]]]
    }
  }
  values
}

# One row per resample. Repeat all loci on a selected chromosome,
# not its mean. The denominator can therefore vary across draws.
chromosome_means <- function(x,chrom,draws) {
  x <- as.matrix(x)
  group <- match(chrom,chromosomes)
  stopifnot(!anyNA(group),nrow(x)==length(group),!anyNA(x))
  totals <- matrix(0,19L,ncol(x),dimnames=list(chromosomes,colnames(x)))
  partial <- rowsum(x,group)
  totals[as.integer(rownames(partial)), ] <- partial
  weight <- drop(draws %*% tabulate(group,nbins=19L))
  if (any(weight==0L)) stop("No contributing region in chromosome draw ",which(weight==0L)[1])
  (draws %*% totals)/weight
}
chromosome_limits <- function(matrix) {
  matrixStats::colQuantiles(matrix,probs=c(.025,.975),type=7L,drop=FALSE)
}
