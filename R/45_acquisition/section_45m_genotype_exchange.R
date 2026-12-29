# 45_acquisition/section_45m_genotype_exchange.R
# How often do exchanges of genotype labels produce a comparable shortfall?
# Unit: all 256 assignments within eight same-age, sex and batch/suffix pairs.
# Inputs: 45a primary tiles, 45c trajectory splits.
# Outputs: 45_acquisition/tables/exchange{,_assignments}.tsv and exchange_splits.tsv.gz.
# Working directory: research/R
# Rscript 45_acquisition/section_45m_genotype_exchange.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/trajectories.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
pools <- read.delim(file.path(tables,"libraries.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
control <- which(pools$condition=="control")
mutant <- which(pools$condition=="mutant")
metrics <- c("mc","hmc","total")

# 1. Assignments change genotype labels within matching strata only.
# P12 suffixes do not establish biological pairing. This diagnostic
# depends on exchangeability under the null within the chosen pairs.
stopifnot(all(pools$sex[control]==pools$sex[mutant]),all(pools$batch[control]==pools$batch[mutant]),
          all(pools$stage[control]==pools$stage[mutant]))
swap <- vapply(7:0,function(j) bitwAnd(0:255,bitwShiftL(1L,j))>0L,logical(256))
ctrl_id <- matrix(control,256,8,byrow=TRUE) + 4L*swap
mut_id <- matrix(mutant,256,8,byrow=TRUE) - 4L*swap
print(data.frame(control=pools$sample_id[control],mutant=pools$sample_id[mutant],swapped=swap[2, ]))

# 2. A new control assignment changes which sites qualify. At fixed
# discovery labels the same sites serve all sixteen held-out assignments.
exchanged <- function(x,e,a) {
  roles <- age_roles(e,a,pools)
  train <- match(roles$screen,control)
  test <- setdiff(1:8,train)
  stopifnot(all(control[test]==c(roles$test[1, ],roles$test[3, ])))
  masks <- split(1:256,swap[,train] %*% c(8,4,2,1))
  contrasts <- list()
  for (ids in masks) {
    stopifnot(length(ids)==16L)
    q <- ctrl_id[ids[1],train]
    total <- x$total[,q]
    change <- (total[,3]+total[,4]-total[,1]-total[,2]) / 2
    groups <- list(gain20=which(change>=20),loss20=which(change<= -20))
    for (tail in names(groups)) {
      which_rows <- groups[[tail]]
      stopifnot(length(which_rows)>=100)
      # Retain sums until chromosomes are combined. Averages over the
      # two held-out pools are taken separately within genotype and age.
      sums <- vapply(x,function(y) colSums(y[which_rows,,drop=FALSE]),numeric(16))
      early <- test[1:2]
      late <- test[3:4]
      pair <- function(assignment,indices) {
        (sums[assignment[ids,indices[1]], ] + sums[assignment[ids,indices[2]], ]) / 2
      }
      p12_ctrl <- pair(ctrl_id,early)
      p12_mut <- pair(mut_id,early)
      adult_ctrl <- pair(ctrl_id,late)
      adult_mut <- pair(mut_id,late)
      normal <- adult_ctrl-p12_ctrl
      mutant_age <- adult_mut-p12_mut
      outcomes <- list(normal=normal,mut_age=mutant_age,p12=p12_mut-p12_ctrl,
                       adult=adult_mut-adult_ctrl,interaction=mutant_age-normal)
      values <- do.call(cbind,unname(outcomes))
      colnames(values) <- unlist(lapply(names(outcomes),function(k) paste(metrics,k,sep="_")))
      contrasts[[length(contrasts)+1L]] <- data.frame(assignment=ids-1L,group=tail,split=10L*e+a,
                                                    n=length(which_rows),values)
    }
  }
  bind_rows(contrasts)
}
on_chromosome <- function(chr) {
  tiles <- read_500(chr)
  primary <- tiles$clean & tiles$n>=5L
  x <- setNames(lapply(metrics,function(k) as.matrix(tiles[primary,paste0(k,0:15)])),metrics)
  results <- lapply(seq_len(nrow(age_folds)),function(i) exchanged(x,age_folds$early[i],age_folds$late[i]))
  cat(chr,"four complete assignment sets\n")
  bind_rows(results)
}
by_chr <- parallel::mclapply(paste0("chr",1:19),on_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_chr,is.data.frame,TRUE))
if (length(bad)) stop(by_chr[[bad[1]]])
splits <- bind_rows(by_chr) %>% group_by(assignment,group,split) %>%
  summarise(across(everything(),sum),.groups="drop") %>% mutate(across(mc_normal:total_interaction,~.x/n))
stopifnot(nrow(splits)==256L*2L*4L,all(abs(splits$total_normal)>10))

# 3. The all-zero assignment must give the original four comparisons per
# tail without importing a single membership from that analysis.
from_45c <- data.table::fread(file.path(tables,"trajectory_splits.tsv.gz"),data.table=FALSE) %>%
  filter(panel=="primary",unit=="tiles",group %in% c("gain20","loss20")) %>%
  mutate(split=10L*early+late) %>% arrange(group,split)
observed <- filter(splits,assignment==0L) %>% arrange(group,split)
stopifnot(identical(observed$group,from_45c$group),all(observed$split==from_45c$split),
          all(observed$n==from_45c$tiles))
for (name in names(splits)[5:ncol(splits)]) {
  field <- sub("_p12$","_P12",name)
  stopifnot(max(abs(observed[[name]]-from_45c[[field]]))<2e-7)
}

# 4. Average splits before computing a ratio. Include ties to 1e-9,
# following the prespecified two-sided and directional diagnostics.
by_group <- splits %>% group_by(assignment,group) %>% summarise(across(n:total_interaction,mean),.groups="drop") %>%
  mutate(shortfall= -total_interaction/total_normal,
         hmc_residual=hmc_interaction + shortfall*hmc_normal,
         mc_residual=mc_interaction + shortfall*mc_normal)
p <- filter(by_group,group=="gain20")
q <- filter(by_group,group=="loss20")
stopifnot(all(p$assignment==0:255),all(q$assignment==0:255))
values <- data.frame(int_gain=p$total_interaction,int_loss=q$total_interaction,
  asymmetry_points=q$total_interaction+p$total_interaction,gain_shortfall=p$shortfall,
  loss_shortfall=q$shortfall,asymmetry_fraction=q$shortfall-p$shortfall,
  adult_gain=p$total_adult,adult_loss=q$total_adult,adult_difference=q$total_adult-p$total_adult,
  hmc_adult_gain=p$hmc_adult,hmc_adult_loss=q$hmc_adult,hmc_loss_mismatch=q$hmc_residual,
  hmc_gain_mismatch=p$hmc_residual)
diagnostics <- bind_rows(lapply(names(values),function(name) {
  y <- values[[name]]
  extreme <- abs(y)>=abs(y[1])-1e-9
  data.frame(contrast=name,estimate=y[1],min=min(y),max=max(y),n=length(y),
             n_as_extreme=sum(extreme),p_abs=mean(extreme),p_upper=mean(y>=y[1]-1e-9),
             p_lower=mean(y<=y[1]+1e-9))
}))
assignments <- data.frame(assignment=0:255,values,swapped=apply(1L*swap,1,paste0,collapse=""))
print(diagnostics)
write_precise(splits,file.path(tables,"exchange_splits.tsv.gz"))
write_precise(assignments,file.path(tables,"exchange_assignments.tsv"))
write_precise(diagnostics,file.path(tables,"exchange.tsv"))
cat("All restricted assignments in",tables,"\n")
