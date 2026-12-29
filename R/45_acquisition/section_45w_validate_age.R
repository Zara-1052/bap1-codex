# 45_acquisition/section_45w_validate_age.R
# Do age-selected loci show the same response in the pilot or other cerebellar DNA?
# Unit: a tile or RING1B summit in one matched coverage grid and sample split.
# Inputs: 45a, 45l/p, 45u/v. Pilot and lab DNA overlap in male donors.
# Outputs: 45_acquisition/tables/outside_{splits.tsv.gz,omissions.rds}
# Working directory: research/R
# Rscript 45_acquisition/section_45w_validate_age.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/outside_dna.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
manifest <- read.delim(file.path(tables,"independent_grid.tsv"))
weights <- readRDS(file.path(tables,"age_weights.rds"))
panel <- readRDS(file.path(tables,"windows.rds"))
summits <- readRDS(file.path(tables,"ring_early_only.rds"))
pools <- dna_pools()
signals <- c("all","both","neither","k4_alone","ring_alone","k4","atac","ac_loss","ac")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Freeze the original screening grid before bringing in the extra
# coverage criteria. Ordering by chromosome and start is common to 45v.
screen_data <- function(chr) {
  z <- read_500(chr)
  z[z$clean & z$n>=5L,c("chrom","start","n","wide",paste0("total",0:15))]
}
screen <- bind_rows(lapply(autosomes,screen_data))
key <- function(z) paste(z$chrom,z$start,sep="/")
selected <- match(key(panel),key(screen))
paired <- match(key(weights),key(screen))
stopifnot(!anyNA(selected),!anyDuplicated(selected),all(screen$wide[selected]),!anyNA(paired))
cat(nrow(screen),"eligible tiles,",length(selected),"in the lab panel\n")

# 2. Compare the pilot in the batch sharing its donors. The He data
# permit all four assignments, and their seven-week measurements also
# allow an independent definition of the adult side of a large age shift.
assay_sets <- function(mode) {
  he <- startsWith(mode,"he")
  sex <- if (he) "both" else "M"
  d <- bind_rows(lapply(autosomes,outside_table,category="tiles",mode=mode,manifest=manifest))
  r <- bind_rows(lapply(autosomes,outside_table,category="sites",mode=mode,manifest=manifest))
  stopifnot(identical(d$chrom,screen$chrom),all(d$start==screen$start),!anyDuplicated(r$id))
  groups <- list()
  for (s in 1:4) {
    early <- age_folds$early[s]
    late <- age_folds$late[s]
    if (!he && mode!=paste0("b",3L-late)) next
    tag <- data.frame(mode,early,late)
    ids <- age_roles(early,late,pools)$screen
    rates <- screen[paste0("total",ids-1L)]
    age <- (rates[[3]]+rates[[4]]-rates[[1]]-rates[[2]])/2
    current <- outside_measures(d,early,late,sex,mode,pools)
    for (direction in c("gain","loss")) {
      sign <- if (direction=="gain") 1 else -1
      flag <- panel[[paste0(direction,early,late)]]
      stopifnot(all(flag==(sign*age[selected]>=20)),sum(flag)==sum(sign*age>=20 & screen$wide))
      for (signal in signals) {
        all <- if (signal=="all") flag else flag & panel[[paste0("flag_",signal)]]
        i <- selected[all & d$n[selected]>0]
        for (unit in c("tiles","dyads")) {
          meta <- data.frame(tag,definition=paste0("lab_",unit),group=direction,sex,signal,n_initial=sum(all))
          weight <- if (unit=="dyads") d$n[i] else NULL
          groups[[length(groups)+1L]] <- outside_group(meta,d$chrom,d$n,current,i,weight)
        }
      }
    }
    if (he && late==1L) {
      # The original two-value P12 screen was averaged in float32.
      start <- float32(rowMeans(d[paste0("total",ids[1:2]-1L)]))
      change <- current$W7-start
      for (test_late in 1:2) {
        alt <- outside_measures(d,early,test_late,"both",mode,pools)
        for (direction in c("gain","loss")) {
          i <- which(d$n>=5L & if (direction=="gain") change>=20 else change<= -20)
          meta <- data.frame(mode,early,late=test_late,definition="external_age",group=direction,
                             sex="both",signal="all",n_initial=sum(d$n>=5L))
          groups[[length(groups)+1L]] <- outside_group(meta,d$chrom,d$n,alt,i)
        }
      }
    }

    # 3. The old overlap weights remain fixed. Report the support before
    # requiring even one matched dyad, and again for five or more.
    for (held in if (he) c("F","M") else "M") {
      take <- which(weights$early==early & weights$late==late & weights$held_sex==held)
      w <- weights[take, ]
      x <- d[paired[take], ]
      stopifnot(!anyDuplicated(paired[take]))
      matched <- outside_measures(x,early,late,held,mode,pools)
      for (direction in c("gain","loss")) {
        arm <- w$arm==direction
        stopifnot(abs(sum(w$weight[arm])-1)<1e-9)
        for (nsite in if (he) c(1,5) else 1) {
          i <- which(arm & x$n>=nsite)
          meta <- data.frame(tag,definition=paste0("matched_",nsite),group=direction,sex=held,
                             signal="all",n_initial=sum(arm))
          groups[[length(groups)+1L]] <- outside_group(meta,x$chrom,x$n,matched,i,w$weight[i])
        }
      }
    }

    # 4. At early-only summits, compare all tested positions with the
    # stricter distal definition. A site can contribute to multiple splits.
    q <- summits[summits$early==early & summits$late==late, ]
    x <- r[match(q$row,r$id), ]
    stopifnot(all(x$chrom==q$chrom),all(x$start==q$center-200))
    measured <- outside_measures(x,early,late,sex,mode,pools)
    for (signal in c("all","distal")) for (label in c("R_gain","R_below")) {
      initial <- q$group==label & (signal=="all" | q$distal)
      meta <- data.frame(tag,definition="RING",group=label,sex,signal,n_initial=sum(initial))
      groups[[length(groups)+1L]] <- outside_group(meta,x$chrom,x$n,measured,which(initial & x$n>0))
    }
    cat(mode,early,late,length(groups),"supported comparisons so far\n")
  }
  groups
}
sets <- parallel::mclapply(c("b1","b2","he5","he3"),assay_sets,mc.cores=workers)
bad <- which(!vapply(sets,is.list,TRUE))
if (length(bad)) stop(sets[[bad[1]]])
results <- unlist(sets,recursive=FALSE)
split_estimates <- bind_rows(lapply(results,"[[","row"))
print(count(split_estimates,mode,definition))
saveRDS(results,file.path(tables,"outside_omissions.rds"))
write_precise(split_estimates,file.path(tables,"outside_splits.tsv.gz"))
cat(nrow(split_estimates),"estimates with denominators and omissions in",tables,"\n")
