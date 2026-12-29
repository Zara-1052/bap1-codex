# 83_local_chemistry/section_83f_before_calibration.R
# Does the contrast persist before requiring that both sex-specific calibrations succeed?
# Unit: one eligible 500 bp window in one of four normal-gain screens.
# Inputs: 45l window markers, 59h raw signals, 80b geometry, 81c DNA bands,
# 81d weights and support, and 83e counts for the comparison after calibration.
# Outputs: 83_local_chemistry/tables/{pre.rds,all_screen_loci.tsv.gz,counts.tsv,
# disjoint.tsv.gz}
# Working directory: research/R
# Rscript 83_local_chemistry/section_83f_before_calibration.R

suppressPackageStartupMessages(library(dplyr))
source("81_joint_sites/selected_panel.R")
tables <- "83_local_chemistry/tables"
grid <- readRDS("45_acquisition/tables/windows.rds")
raw <- readRDS("59_masking/tables/paired_ub_6_genome.rds")
regions <- filter(region_key(),panel=="window")
masks <- panel_masks()
weights <- assigned_weights()
prior <- read.delim(file.path(tables,"first_screen_counts.tsv"))
diameter <- 25000L

# 1. Start again from every candidate. Control values in one sex can
# calibrate weights for the other sex. The isolated membership prior
# to calibration keeps the sex-specific test measurements out of that step.
stopifnot(all(grid$chrom==raw$chrom),all(grid$start==raw$start),all(grid$chrom==regions$chrom),
          all(grid$start==regions$start),all(regions$ref+1L==seq_len(nrow(grid))))
high <- with(raw,log2((lab_mut+.25)/(lab_ctrl+.25))>.5 & lab_coverage>=18)
kr <- with(grid,k4_pool>=10 & ring_pool>=10 & k4_d>.5 & ring_d>.5)
ac <- with(grid,ac_pool>=10 & ac_d< -.5)
stopifnot(all(kr==grid$flag_both),all(ac==grid$flag_ac_loss))
print(table(high,exclusive=xor(kr,ac),clean=regions$clean))
pre <- regions[regions$clean & high & xor(kr,ac), ]
pre$group <- ifelse(kr[pre$ref+1L],"KR","Ac")
screens <- c("11","12","21","22")
for (key in paste0("gain",screens)) pre[[key]] <- grid[[key]][pre$ref+1L]

# 2. Apply the same five-context requirement across all the main
# bands. Unlike the weighted panel, the full grid retains every
# interval that could have qualified before fitting.
for (zone in main_bands) {
  x <- readRDS(file.path(joint_root,"zones",paste0(zone,".rds")))
  q <- x[pre$row+1L, ]
  stopifnot(identical(q$row,pre$row))
  good <- rowSums(q[paste0("n",c("CG",panel_contexts))]>0)==5L
  cat(zone,sum(!good),"excluded\n")
  pre <- pre[good, ]
  q <- q[good, ]
  if (zone %in% c("core","mid","outer")) {
    # The review subtracted the two stored single-precision CAC
    # fractions before conversion. Its CG subtraction used doubles.
    pre[[paste0(zone,"_CAC")]] <- float32(q$CAC_mut-q$CAC_ctrl)
    for (j in c(0:3,8:11)) {
      v <- q[[paste0("T",j)]]
      pre[[paste0(zone,"_T",j)]] <- v
      pre[[paste0(zone,"_d",j)]] <- q[[paste0("T",j+4L)]]-v
    }
  }
}
saveRDS(pre,file.path(tables,"pre.rds"))

# 3. For non-overlap sort by genomic position and take the first
# available center at least 25 kb from the last one retained. Both
# groups enter the pass together, without considering DNA outcomes.
separate_spans <- function(x) {
  k <- order(x$chrom,x$center,method="radix")
  d <- x[k, ]
  keep <- logical(nrow(d))
  for (chr in unique(d$chrom)) {
    last <- 0
    for (i in which(d$chrom==chr)) {
      if (d$center[i]<last+diameter) next
      keep[i] <- TRUE
      last <- d$center[i]
    }
  }
  d[keep, ]
}
patterns <- function(d) {
  core <- (d$core_0+d$core_1)/2
  outer <- (d$outer_0+d$outer_1)/2
  lower <- core<0 & outer>0
  higher <- core>0 & outer<0
  CAC <- d$core_CAC<0 & d$mid_CAC>0
  inverse <- d$core_CAC>0 & d$mid_CAC<0
  data.frame(n=nrow(d),cross=sum(lower),reverse=sum(higher),
      strict_cross=sum(core< -5 & outer>1),strict_reverse=sum(core>5 & outer< -1),
      both=sum(d$core_0<0 & d$core_1<0 & d$outer_0>0 & d$outer_1>0),
      both_reverse=sum(d$core_0>0 & d$core_1>0 & d$outer_0<0 & d$outer_1<0),
      CAC_cross=sum(CAC),CAC_reverse=sum(inverse),joint=sum(lower & CAC),
      joint_reverse=sum(higher & inverse),distinct_25kb=n_distinct(d$chrom,d$center%/%25000L),
      core=mean(core),outer=mean(outer),CAC_core=mean(d$core_CAC),CAC_mid=mean(d$mid_CAC))
}

# 4. Recompute the signs in each assignment. First show both-sex
# support and the union, then all prescreened windows and each of the
# two disjoint alternatives. These are unweighted, descriptive counts.
wt <- weights[weights$comparison=="raw_U" & weights$row %in% masks$row[masks$windows], ]
sites <- counts <- spans <- list()
for (code in screens) {
  screen <- paste0("w",code)
  e <- as.integer(substr(code,1L,1L))
  l <- as.integer(substr(code,2L,2L))
  x <- pre[pre[[paste0("gain",code)]], ]
  total <- function(j) x[[paste0("core_T",j)]]
  normal <- (total(7L+l)+total(9L+l))/2-(total(e-1L)+total(e+1L))/2
  stopifnot(min(normal)>=20-1e-5)
  for (zone in c("core","mid","outer")) for (sex in 0:1)
      x[[paste0(zone,"_",sex)]] <- x[[paste0(zone,"_d",10L-l+2L*sex)]]
  f <- wt$row[wt$assignment==paste0(screen,"F")]
  m <- wt$row[wt$assignment==paste0(screen,"M")]
  stopifnot(all(c(f,m) %in% x$row))
  x$passed_f <- x$row %in% f
  x$passed_m <- x$row %in% m
  x$screen <- screen
  both <- x[x$passed_f & x$passed_m, ]
  sets <- list(both=both,union=x[x$passed_f | x$passed_m, ],pre=x,
               both_disjoint=separate_spans(both),pre_disjoint=separate_spans(x))
  for (label in names(sets)) {
    d <- sets[[label]]
    if (endsWith(label,"_disjoint"))
      spans[[paste(screen,label)]] <- data.frame(screen,arm=label,d[c("row","group")])
    for (group in c("Ac","KR"))
      counts[[length(counts)+1L]] <- data.frame(screen,group,arm=label,patterns(d[d$group==group, ]))
  }
  sites[[screen]] <- x[c("chrom","start","center","row","group","core_0","core_1","outer_0","outer_1",
                           "core_CAC","mid_CAC","screen","passed_f","passed_m")]
}
results <- bind_rows(counts)
print(results %>% filter(screen=="w11") %>% select(group,arm,n,cross,reverse,both,both_reverse,joint,joint_reverse))
# Reconcile the previous count fields alone. The source comparison
# label is fixed here, so it is not a count or a column of results.
previous <- filter(prior,comparison=="raw_U") %>% arrange(group)
now <- filter(results,screen=="w11",arm=="both") %>% arrange(group)
for (field in setdiff(names(previous),"comparison")) stopifnot(all(previous[[field]]==now[[field]]))
write_precise(results,file.path(tables,"counts.tsv"))
write_precise(bind_rows(sites),file.path(tables,"all_screen_loci.tsv.gz"))
write_precise(bind_rows(spans),file.path(tables,"disjoint.tsv.gz"))
cat(nrow(results),"comparisons and",nrow(pre),"pre-calibration windows in",tables,"\n")
