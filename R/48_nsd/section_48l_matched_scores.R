# 48_nsd/section_48l_matched_scores.R
# Do cortical scores differ at windows with joint K4 and RING gain or Ac loss?
# Unit: a cerebellar window with complete or partial shared cortical support.
# Inputs: 48k common grid and the 55b2 fixed normal-trajectory weights.
# Outputs: 48_nsd/tables/{support,groups,arms,contrasts}.tsv,
# comparisons.rds and selected_primary.tsv.gz
# Working directory: research/R
# Rscript 48_nsd/section_48l_matched_scores.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("48_nsd/window_scores.R")
tables <- "48_nsd/tables"
x <- readRDS(file.path(tables,"windows.rds"))
weight_file <- "55_regulatory/ordered/gain_quadratic_main_weights.rds"
weights <- readRDS(weight_file) %>% filter(mode=="core",model=="calibrated")
stopifnot(n_distinct(weights$contrast)==1L,all(weights$direction=="gain"))
x$gc_pc <- x$gc/5
x[nsd_scores] <- lapply(x[nsd_scores],function(z) z*100)
sets <- mark_groups(x)
supports <- list(complete=x$shared==x$n,min3=x$shared>=3L)
pairs <- list(c("KR","Ac"),c("KR","background"),c("Ac","background"))
data.table::setDTthreads(1L)

# 1. Start with disjoint groups and the first control assignment. The
# cortical value is 100 times a deposited score. It does not supply the
# read denominator or an individual mouse's level.
trial <- x
trial$normal_p12 <- trial$p1211
trial$normal_adult <- trial$adult11
case <- x$gain11 & supports$complete & sets$KR
other <- x$gain11 & supports$complete & sets$Ac
print(c(KR=sum(case),Ac=sum(other),overlap_before_coverage=sum(x$gain11 & sets$overlap)))
w <- balance_windows(case,other,trajectory_groups(trial)$trajectory_sequence)
example <- contrast_scores(trial,w,"KR","Ac",data.frame(fold="11",direction="gain",
                       support="complete",model="trajectory_sequence"))
print(example$arms %>% select(label,windows,dyads,ncwt_raw,ncko_raw,change_raw,lo,hi))
print(example$estimate %>% select(change_raw,lo,hi,adverse_low,adverse_high))
trace <- trial[case | other,c("chrom","start","n","shared","normal_p12","normal_adult","gc_pc",
                            "ncwt_raw","ncko_raw")]
trace$arm <- ifelse(case[case | other],"KR","Ac")
trace$relative_weight <- rowSums(w)[case | other]
write_precise(trace,file.path(tables,"selected_primary.tsv.gz"))

# 2. The two earlier calibration arms matched both the normal total
# and H measurements. Keep those weights fixed, remove unsupported
# windows and renormalize the retained mass within each arm.
calibration_weights <- function(fold,sex,groups) {
  e <- as.integer(substr(fold,1,1))
  a <- as.integer(substr(fold,2,2))
  z <- weights[weights$early==e & weights$adult==a & weights$test_sex==sex, ]
  matrix <- matrix(0,nrow(x),2L)
  for (j in 1:2) {
    arm <- c("KR","Ac")[j]
    y <- z[z$case==(j==1L), ]
    site <- y$site+1L
    stopifnot(!anyDuplicated(site),all(groups[[arm]][site]),abs(sum(y$weight)-1)<1e-6)
    matrix[site,j] <- y$weight
  }
  matrix
}
control_mean <- function(stage,fold) {
  if (fold=="unanimous") rowMeans(x[paste0(stage,folds)]) else x[[paste0(stage,fold)]]
}
choose_tail <- function(direction,fold) {
  if (fold=="unanimous") x[[paste0(direction,"_votes")]]==4L else x[[paste0(direction,fold)]]
}

# 3. Record incomplete coverage before estimating changes. Within a
# contrast use the same original DNA trajectory to define both sides.
# A descriptive mean requires 20 windows. It need not be a contrast arm.
support <- descriptive <- comparisons <- list()
for (fold in c(folds,"unanimous")) {
  x$normal_p12 <- control_mean("p12",fold)
  x$normal_adult <- control_mean("adult",fold)
  strata <- trajectory_groups(x)
  for (direction in c("gain","loss")) {
    tail <- choose_tail(direction,fold)
    groups <- lapply(sets,function(s) s & tail)
    for (label in names(groups)) {
      rows <- groups[[label]]
      total <- colSums(x[rows,c("n","aligned","reversed","ncwt_paired","ncko_paired","shared")])
      support[[paste(fold,direction,label)]] <- data.frame(fold,direction,label,eligible=sum(rows),
              complete=sum(rows & supports$complete),min3=sum(rows & supports$min3),as.list(total))
    }
    for (mode in names(supports)) {
      keep <- supports[[mode]]
      meta <- data.frame(fold,direction,support=mode)
      for (label in names(groups)) {
        use <- groups[[label]] & keep
        if (sum(use)<20L) {
          cat(fold,direction,mode,label,sum(use),"windows below minimum\n")
          next
        }
        level <- arm_scores(x,as.numeric(use),label)
        descriptive[[paste(fold,direction,mode,label)]] <- data.frame(meta,level$summary,
                          score_interval(level$summary$change_raw,level$omitted))
      }

      # 4. Match only normal-gain populations. Compare disjoint
      # arms with and without adjusting for DNA and sequence.
      if (direction=="loss") next
      for (pair in pairs) for (model in names(strata)) {
        left <- pair[1]
        right <- pair[2]
        weights_ab <- balance_windows(groups[[left]] & keep,groups[[right]] & keep,strata[[model]])
        tag <- paste(fold,mode,left,right,model)
        comparisons[[tag]] <- contrast_scores(x,weights_ab,left,right,data.frame(meta,model))
      }
      if (fold=="unanimous") next
      for (sex in c("F","M")) {
        calibrated <- calibration_weights(fold,sex,groups)
        retained <- colSums(calibrated[keep, ,drop=FALSE])
        model <- paste0("calibrated_",sex)
        tag <- paste(fold,mode,"KR Ac",model)
        labels <- data.frame(meta,model,retained_KR=retained[1],retained_Ac=retained[2])
        comparisons[[tag]] <- contrast_scores(x,calibrated*keep,"KR","Ac",labels)
      }
    }
  }

  # 5. Normal gains versus normal losses are a separate, unweighted
  # developmental comparison across both coverage rules.
  for (mode in names(supports)) {
    use <- supports[[mode]]
    membership <- cbind(use & choose_tail("gain",fold),use & choose_tail("loss",fold))
    labels <- data.frame(fold,direction="both",support=mode,model="unweighted")
    comparisons[[paste(fold,mode,"gain loss unweighted")]] <-
         contrast_scores(x,membership,"gain","loss",labels)
  }
  cat("Finished control assignment",fold,"\n")
}
contrasts <- bind_rows(lapply(comparisons,"[[","estimate"))
arms <- bind_rows(lapply(comparisons,"[[","arms"))
print(contrasts %>% filter(fold=="11",support=="complete",left=="KR",right=="Ac") %>%
      select(model,left_windows,right_windows,change_raw,lo,hi,adverse_low,adverse_high))
write_precise(bind_rows(support),file.path(tables,"support.tsv"))
write_precise(bind_rows(descriptive),file.path(tables,"groups.tsv"))
write_precise(contrasts,file.path(tables,"contrasts.tsv"))
write_precise(arms,file.path(tables,"arms.tsv"))
saveRDS(comparisons,file.path(tables,"comparisons.rds"))
cat(nrow(contrasts),"contrasts, both sets of weights and 19 omissions saved in",tables,"\n")
