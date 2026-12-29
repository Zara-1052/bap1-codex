# 77_matched_histories/section_77a_reference_support.R
# Can the lab and Purkinje experiments be balanced on the same starting states?
# Unit: P7 density and modification stratum in one history, window and chromosome.
# Inputs: 01b lab measurements, 70b tracks, 71d pool roster, 74a dyads and 76f TKO grids.
# Outputs: 77_matched_histories/tables/history_{primary,alternate}_bins.rds,
# histories.tsv, dyad_mass.tsv and example_strata.tsv
# Working directory: research/R
# Rscript 77_matched_histories/section_77a_reference_support.R

suppressPackageStartupMessages(library(dplyr))
source("77_matched_histories/baseline_groups.R")
source("76_tet_controls/quality_sites.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
dir.create(history_tables,recursive=TRUE,showWarnings=FALSE)
alternatives <- c("all","late","late_q20")
pools <- pc_libraries()
print(pools[c("library","sample_id","sex","batch")])
print(paired_histories())
write_precise(paired_histories(),file.path(history_tables,"histories.tsv"))

# 1. Use the same classes and strand-level P7 bins as 74b.
# This comparison does not require a common adult track or
# raw dyad. Each individual experiment can contribute different
# positions provided the same baseline stratum is represented.
collect_bins <- function(chr) {
  lab <- read_sites(chr)
  pc <- pc_dna(chr)
  stopifnot(identical(lab$pos,pc$pos),identical(dimnames(lab$milli)[[2]],pools$sample_id))
  state <- reference_channels(pc)$state
  represented <- colSums(matrix(is.finite(state),2L))
  groups <- Filter(function(g) g$group %in% history_names,direct_sets(chr))
  counts <- lapply(pc_runs[1:2],function(run)
           read_npz(pc_file(chr,run,rescan_root()),paste0("r1_",alternatives)))
  primary <- changed <- support <- list()
  for (name in names(groups)) {
    panel <- groups[[name]]
    str <- strand_rows(panel$index)
    i <- str[is.finite(state[str])]
    j <- (i+1L)%/%2L
    meta <- list(chrom=chr,group=panel$group,window=panel$window)
    lab_totals <- lab_bins(i,state,represented,lab)
    primary[[name]] <- data.frame(meta,stratum=0:63,lab_totals)
    support[[name]] <- data.frame(meta,dyads=length(panel$index),p7_strands=length(i),
              both_strands=sum(represented[panel$index]==2L),lab_dyads=sum(lab_totals$n))

    # 2. Check a dyad whose two P7 values go to distinct cells.
    # Both orientations carry the same 16 pooled measurements.
    if (chr=="chr1" && name=="pc_late core") {
      dyad <- panel$index
      take <- dyad[lab$common[dyad] & represented[dyad]==2L &
             state[2L*dyad-1L]!=state[2L*dyad]]
      k <- head(take,4L)
      rows <- strand_rows(k)
      example <- data.frame(chrom=chr,pos=rep(pc$pos[k],each=2L),strand=c("+","-"),
                opposite_P7_bin=state[rows],mass=.5,first_pool_H=rep(lab$milli[k,1,2]/10,each=2L))
      print(example)
      write_precise(example,file.path(history_tables,"example_strata.tsv"))
    }
    # 3. The quality variants replace only TKO R1 counts. Keep
    # the WT measurements from 74b and these same lab totals.
    for (rule in alternatives) {
      field <- paste0("r1_",rule)
      ox <- counts[[1]][[field]][i, ,drop=FALSE]
      bs <- counts[[2]][[field]][i, ,drop=FALSE]
      obs <- cbind(tkOx_n=rowSums(ox),tkOx_c=ox[,2],tkBs_n=rowSums(bs),tkBs_c=bs[,2])
      changed[[paste(name,rule)]] <- data.frame(meta,stratum=0:63,state_sum(obs,state[i]),quality=rule)
    }
  }
  cat(chr,length(primary),"region classes and windows\n")
  list(primary=bind_rows(primary),alternate=bind_rows(changed),support=bind_rows(support))
}
parts <- parallel::mclapply(chromosomes,collect_bins,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(parts,is.list,TRUE)
if (any(failed)) stop(chromosomes[which(failed)[1]]," ",parts[which(failed)[1]])
lab <- bind_rows(lapply(parts,"[[","primary"))
alternative <- bind_rows(lapply(parts,"[[","alternate"))
support <- bind_rows(lapply(parts,"[[","support"))
stopifnot(!anyDuplicated(lab[history_keys]),!anyDuplicated(alternative[c(history_keys,"quality")]))
print(support %>% filter(group=="pc_late") %>% group_by(window) %>%
        summarise(across(dyads:lab_dyads,sum)))
write_precise(support,file.path(history_tables,"dyad_mass.tsv"))
saveRDS(lab,file.path(history_tables,"history_primary_bins.rds"))
saveRDS(alternative,file.path(history_tables,"history_alternate_bins.rds"))
cat(nrow(lab),"lab and",nrow(alternative),"alternative TKO bins under",history_tables,"\n")
