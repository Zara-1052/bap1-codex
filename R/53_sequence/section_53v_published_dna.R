# 53_sequence/section_53v_published_dna.R
# Do local sequence associations generalize across tissue, age or genetic perturbation?
# Unit: a CpG measured in all specified libraries of a given comparison.
# Inputs: 45t He counts, 46f/g Gu and Li, 53f/g coordinates and masks,
# and retained counts from six Purkinje BS and oxBS runs.
# Outputs: 53_sequence/{published,published_ends}/chr*.rds, tables/published*_files.tsv,
# purkinje_sources.tsv and external_selections.tsv.gz
# Working directory: research/R
# Rscript 53_sequence/section_53v_published_dna.R

source("53_sequence/within_window.R")
source("53_sequence/public_measurements.R")
tables <- "53_sequence/tables"
root <- "53_sequence"
for (stage in c("published","published_ends")) dir.create(file.path(root,stage),showWarnings=FALSE)
purkinje <- Sys.getenv("BAP1_PURKINJE",file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                                               "retained/tet_reference/full"))
runs <- paste0("SRR",c(13665299,13665300,13665291,13665297,13665292,13665298))
details <- "../investigations/tet_reference/results"
metadata <- read.delim(file.path(details,"ncbi_runs.tsv"))
control <- read.delim("45_acquisition/tables/TAB_sources.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
scores <- read_preferences()
validate_li_gu()

# 1. Pair oxBS and BS in that order, separately for the triple
# knockout and each WT. Use the first read if present on a strand.
# Otherwise fall back to second-read calls on that strand only.
title <- paste("Purkinje cell p56",rep(c("OxBS-Seq","BS-Seq"),3),
       rep(c("Pcp2-Cre::Tet1-/-/Tet2-/-/Tet3-/- rep1","WT rep1","WT rep2"),each=2))
stopifnot(all(mapply(function(goal,text) grepl(goal,text,fixed=TRUE),
                title,metadata$experiment_title[match(runs,metadata$run)])))
print(data.frame(runs,title))
read_pc <- function(chr,index) {
  modes <- c("r1_or_r2","r1_single","r1")
  values <- depths <- setNames(lapply(modes,function(name)
        matrix(0,length(index),6,dimnames=list(NULL,runs))),modes)
  meta <- list()
  for (j in seq_along(runs)) {
    run <- runs[j]
    path <- file.path(purkinje,run,paste0(chr,".npz"))
    z <- read_npz(path,c("r1","r2","r1_single"))
    expected <- read.delim(file.path(details,paste0(run,"_counts.tsv")))
    for (mode in names(z)) {
      counts <- z[[mode]]
      row <- expected[expected$chrom==chr & expected$mode==mode, ]
      stopifnot(nrow(row)==1L,ncol(counts)==2L,sum(counts)==row$events,sum(counts[,2])==row$n_C)
    }
    absent <- rowSums(z$r1)==0
    mixed <- z$r1
    mixed[absent, ] <- z$r2[absent, ]
    z$r1_or_r2 <- mixed
    for (mode in modes) {
      combined <- z[[mode]][2L*index-1L, ]+z[[mode]][2L*index, ]
      n <- rowSums(combined)
      depths[[mode]][,j] <- n
      values[[mode]][,j] <- ifelse(n>0,100*combined[,2]/n,NA_real_)
    }
    meta[[j]] <- data.frame(chrom=chr,run,bytes=file.size(path),sha256=digest::digest(file=path,algo="sha256"))
  }
  list(values=values,depths=depths,inputs=dplyr::bind_rows(meta))
}
# 2. Keep each external study's eligibility separate. The exact mm9
# indicator is required for He and Gu. Reference measurements enter
# the same local estimator used on the laboratory grid.
by_chromosome <- function(chr) {
  pop <- word_population(chr)
  index <- source_indices(chr,pop)
  he <- he_dyads(chr,index$common,control)
  gu <- gu_dyads(chr,index$common)
  li <- li_dyads(chr,index$all)
  pc <- read_pc(chr,index$all)
  restored <- readRDS(file.path(root,"populations",paste0(chr,".rds")))$full_end
  pop$masks$P20_low_restored00 <- restored$P20_low00
  pop$masks$P20_high_restored00 <- restored$P20_high00
  summarize_assay <- function(source,values,eligible,spec,mode="standard",alternatives=FALSE) {
    stopifnot(all(is.finite(values[eligible, ,drop=FALSE])))
    styles <- if (alternatives) c("primary","shifted","rescue") else "primary"
    fits <- lapply(styles,function(version) {
      word_groups(pop,values,scores,version,source,spec,eligible,
                  if (version=="primary") mode else "sparse")
    })
    cat(chr,source,spec,sum(eligible),"covered CpGs before the two-site rule\n")
    fits
  }
  both <- cbind(he$value,he$depth)
  he_3 <- index$exact & rowSums(he$depth<3)==0L
  he_5 <- index$exact & rowSums(he$depth<5)==0L
  gu_ok <- index$exact & gu$complete
  late <- rowSums(li$depth[,1:4]<5)==0
  young <- rowSums(li$depth[,5:12]<2)==0
  parts <- c(summarize_assay("he",both,he_3,"d3",alternatives=TRUE),
       summarize_assay("he",both,he_5,"d5","sparse"),
       summarize_assay("gu",gu$value,gu_ok,"observed",alternatives=TRUE),
       summarize_assay("li",li$value,late & young,"both",alternatives=TRUE),
       summarize_assay("li39",li$value[,1:4],late,"adult","sparse"),
       summarize_assay("dnmt",cbind(gu$value,li$value),gu_ok & late & young,"common","sparse"))

  # 3. Select a large or small Dnmt3a response using one P39 control
  # and one cKO. Use only the remaining control and cKO for estimation.
  chosen <- list()
  win <- pop$region
  tiles <- nrow(pop$windows)
  n <- tabulate(win[late],nbins=tiles)
  for (wt in 1:2) for (ko in 3:4) {
    opposite <- c(3L-wt,7L-ko)
    delta <- li$value[late,ko]-li$value[late,wt]
    sums <- rowsum(delta,win[late])
    total <- numeric(tiles)
    total[as.integer(rownames(sums))] <- sums[,1]
    groups <- list(drop=n>=5 & total<= -20*n,nearzero=n>=5 & abs(total)<=5*n)
    for (label in names(groups)) {
      spec <- paste0(label,wt-1L,ko-1L)
      eligible <- late & groups[[label]][win]
      chosen[[spec]] <- data.frame(chrom=chr,spec,start=pop$windows$start[groups[[label]]],
              n=n[groups[[label]]],delta=total[groups[[label]]]/n[groups[[label]]])
      parts <- c(parts,summarize_assay("dnmt_held",li$value[,opposite],eligible,spec,"sparse"))
    }
  }
  # 4. Separate the read policies and the two WT references. Keep
  # depth on the six-library fit. BS minus oxBS can be negative.
  for (mode in names(pc$values)) {
    x <- pc$values[[mode]]
    n <- pc$depths[[mode]]
    parts <- c(parts,summarize_assay("pc6",cbind(x,n),rowSums(n<1)==0,mode,"sparse",
                                    alternatives=mode=="r1_or_r2"))
    if (mode=="r1_or_r2") for (wt in 1:2) {
      columns <- c(1:2,2L*wt+1:2)
      parts <- c(parts,summarize_assay("pc4",x[,columns],rowSums(n[,columns]<1)==0,paste0("wt",wt),"sparse"))
    }
  }
  # Keep full-end sensitivity matrices separate, without changing
  # source-specific row numbers in the historical calculation.
  split_results <- function(part,extra) {
    keep <- endsWith(part$meta$group,"_restored")==extra
    list(meta=part$meta[keep, ],matrices=part$matrices[keep])
  }
  historical <- save_moments(lapply(parts,split_results,FALSE),chr,file.path(root,"published"))
  alternative <- save_moments(lapply(parts,split_results,TRUE),chr,file.path(root,"published_ends"))
  list(historical=historical,alternative=alternative,inputs=pc$inputs,chosen=dplyr::bind_rows(chosen))
}
parts <- parallel::mclapply(paste0("chr",1:19),by_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
collect <- function(key) dplyr::bind_rows(lapply(parts,"[[",key))
write_precise(collect("historical"),file.path(tables,"published_files.tsv"))
write_precise(collect("alternative"),file.path(tables,"published_ends_files.tsv"))
write_precise(collect("inputs"),file.path(tables,"purkinje_sources.tsv"))
write_precise(collect("chosen"),file.path(tables,"external_selections.tsv.gz"))
cat("Saved external measurements and eligibility in",tables,"\n")
