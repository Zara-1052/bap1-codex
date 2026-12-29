# 44_valleys/section_44f_segment_contrasts.R
# Which positions around low-modification boundaries acquire more modified CG?
# Unit: a summit group, discovery pair, cutoff and region class.
# Inputs: 44d assignments and 46k site measurements.
# Outputs: 44_valleys/tables/strata{,_by_chrom,_summary}.tsv.gz.
# Working directory: research/R
# Rscript 44_valleys/section_44f_segment_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/held_out.R")
source("shared/precision.R")
tables <- "44_valleys/tables"
sites <- readRDS("46_ring_dna/tables/properties.rds")
assignments <- readRDS(file.path(tables,"assignments.rds"))
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Separate the two summit populations before assigning activity or
# direction. A gain is clustered when another gain lies within 10 kb.
ub <- sites$ub_direction=="gain"
ring <- sites$ring_direction=="gain"
near <- sites$gains_10000>0L
labels <- with(sites,list(Ub_gain=ub,R_gain=ring,both=ub & ring,
  Ub_gain_R_below=ub & ring_direction=="other",Ub_gain_R_loss=ub & ring_direction=="loss",
  R_gain_Ub_below=ub_direction=="other" & ring,R_gain_Ub_missing=ub_direction=="none" & ring,
  R_gain_cluster=ring & near,R_gain_single=ring & !near,both_cluster=ring & ub & near,
  both_single=ring & ub & !near,all=selected,both_below=ub_direction=="other" & ring_direction=="other"))
activity <- list(all=sites$selected,active=sites$ctrl_ac,other=!sites$ctrl_ac)
groups <- list()
for (panel in c("ub","ring")) for (ac in names(activity)) for (tag in names(labels)) {
  idx <- which(sites$panel==panel & activity[[ac]] & labels[[tag]])
  if (length(idx)) groups[[length(groups)+1L]] <- list(i=idx,panel=panel,activity=ac,group=tag)
}
example <- control_regions(assignments,1,1,30,nrow(sites))
print(table(low_strata(example)$low_region$early_only,sites$ring_direction))

# 2. Keep empty groups with zero support and no estimated mean. The
# five-point indicator uses a strict inequality in these held-out pools.
summarise_sites <- function(early,late,cutoff) {
  values <- as.matrix(held_dna(sites,early,late))
  stopifnot(all(is.finite(values)))
  flags <- low_strata(control_regions(assignments,early,late,cutoff,nrow(sites)))
  records <- chromosome <- list()
  key_sets <- c("both","R_gain","R_gain_cluster","R_gain_single","Ub_gain_R_below")
  for (layer in names(flags)) for (state in names(flags[[layer]])) {
    eligible <- flags[[layer]][[state]]
    for (group in groups) {
      common <- layer %in% c("all","low_region","valley")
      if (!common && !group$group %in% c(key_sets,"all")) next
      j <- group$i[eligible[group$i]]
      n <- length(j)
      denom <- length(group$i)
      header <- list(panel=group$panel,activity=group$activity,group=group$group,early=early,late=late,
                    cut=cutoff,layer=layer,stratum=state,n=n,denom=denom,fraction=n/denom)
      result <- header
      if (n>0L) {
        y <- values[j,,drop=FALSE]
        total <- y[,"core_total_adult"]
        normal <- y[,"core_total_normal"]
        mutant <- y[,"core_total_mut_age"]
        result <- c(header,list(normal_up5=sum(normal>5),normal_down5=sum(normal< -5),
           mutant_up5=sum(mutant>5),mutant_down5=sum(mutant< -5),down5=sum(total< -5),up5=sum(total>5),
           median=median(total),loss_mass=sum(pmax(-total,0)),gain_mass=sum(pmax(total,0))),as.list(colMeans(y)))
        if (common && group$group %in% key_sets) {
          k <- match(sites$chrom[j],autosomes)
          sums <- rowsum(total,k)
          delta_sum <- numeric(19)
          delta_sum[as.integer(rownames(sums))] <- sums[,1]
          chromosome[[length(chromosome)+1L]] <- c(header,list(chrom=autosomes,n_chr=tabulate(k,19),delta_sum=delta_sum))
        }
      }
      records[[length(records)+1L]] <- result
    }
  }
  cat(early,late,cutoff,length(records),"groups\n")
  list(records=data.table::rbindlist(records,fill=TRUE),chrom=data.table::rbindlist(chromosome))
}
specs <- expand.grid(cut=c(30L,50L),late=1:2,early=1:2)
parts <- parallel::mclapply(seq_len(nrow(specs)),function(i)
   summarise_sites(specs$early[i],specs$late[i],specs$cut[i]),mc.cores=workers)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
estimates <- bind_rows(lapply(parts,"[[","records"))
write_precise(estimates,file.path(tables,"strata.tsv.gz"))
write_precise(bind_rows(lapply(parts,"[[","chrom")),file.path(tables,"strata_by_chrom.tsv.gz"))

# 3. A stratum can be absent from one or more assignments. Average the
# available estimates and show support over all four assignments.
span <- function(x,fn) if (all(is.na(x))) NA_real_ else fn(x,na.rm=TRUE)
summary <- estimates %>% group_by(panel,activity,group,cut,layer,stratum) %>%
   summarise(n_min=min(n),n_max=max(n),n_avg=mean(n),denom=first(denom),fraction=mean(fraction),
    normal=span(core_total_normal,mean),mutant=span(core_total_mut_age,mean),
    P12=span(core_total_P12,mean),adult=span(core_total_adult,mean),interaction=span(core_total_interaction,mean),
    adult_low=span(core_total_adult,min),adult_high=span(core_total_adult,max),
    mc=span(core_mc_adult,mean),hmc=span(core_hmc_adult,mean),early_ctrl=span(core_total_P12_ctrl,mean),
    adult_ctrl=span(core_total_adult_ctrl,mean),flank=span(flank_total_adult,mean),
    loss=span(loss_mass,mean),gain=span(gain_mass,mean),.groups="drop")
print(filter(summary,panel=="ub",activity!="all",cut==30,layer=="low_region",group %in% c("both","Ub_gain_R_below")) %>%
        select(activity,group,stratum,n_min,n_max,normal,mutant,adult,adult_low,adult_high))
write_precise(summary,file.path(tables,"strata_summary.tsv.gz"))
cat("Saved estimates and chromosome totals in",tables,"\n")
