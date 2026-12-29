# 46_ring_dna/section_46l_reciprocal_peaks.R
# Do H2AK119ub gains and RING1B gains select similar directions of DNA change?
# Unit: a summit within a selecting assay, measured in each pool.
# Inputs: 46h anchors, lab and common cortical CpG windows, 01a pool labels.
# Outputs: 46_ring_dna/tables/cross_{lab,frequency,gu}.tsv.gz and cross_inputs.rds.
# Working directory: research/R
# Rscript 46_ring_dna/section_46l_reciprocal_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/summit_dna.R")
source("46_ring_dna/pool_effects.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"anchors.rds"))
dna <- readRDS(file.path(tables,"joint.rds"))
pools <- dna_pools()
directions <- c("gain","loss","other","none")
gu_names <- c("WT","a1","a2","dN")
zones <- c(summit_zones,"core_minus_flank")
data.table::setDTthreads(1)

# 1. Select at RING1B and condition on H2AK119ub, then reverse the roles.
# The two co-gain populations need not have the same size or centers.
ring_first <- which(sites$panel=="ring" & sites$direction=="gain" & sites$ub_direction=="gain")
ub_first <- which(sites$panel=="ub" & sites$direction=="gain" & sites$ring_direction=="gain")
cat(length(ring_first),"RING-centered and",length(ub_first),"H2AK119ub-centered co-gains\n")
example <- pool_matrix(colMeans(dna$lab[ring_first,"core", ]),pools)
print(example)
print(age_comparisons(t(example),pools)[c("P12","adult","adult_lo","adult_hi","batch1","batch2")])

# 2. A nonsignificant tested peak and an absent peak are separate strata.
# Keep all nonempty site lists, including the alternate support rules.
annotations <- with(sites,list(high_support=N_core>=3 & N_flank>=6,island=cgi,away=tss_dist>2000 & !cgi,
     no_6_8=!chrom %in% c("chr6","chr8"),active=peak_ctrl_ac,not_active=!peak_ctrl_ac,
     isolated=isolated,control_poly=wt_poly,control_biv=wt_biv))
sets <- list()
for (panel in c("ring","ub")) for (direction in directions[1:3]) {
  use <- sites$panel==panel & sites$direction==direction
  other <- if (panel=="ring") "ub" else "ring"
  tests <- list(any=list(all=use),annotation=annotations)
  for (name in c(other,"ac","me3","atac"))
    tests[[name]] <- setNames(lapply(directions,function(d) sites[[paste0(name,"_direction")]]==d),directions)
  for (within in names(tests)) for (stratum in names(tests[[within]])) {
    i <- which(use & tests[[within]][[stratum]])
    if (!length(i)) next
    header <- data.frame(panel,direction,within,stratum)
    sets[[length(sets)+1L]] <- list(i=i,header=header)
  }
}

# 3. In the lab-only population some sites lack cortical coverage.
# When testing both studies require the positions contributing to agree.
# Handle a paired spatial difference before averaging across summits.
window_values <- function(x,zone) {
  if (zone=="core_minus_flank") x[,"core", ]-x[,"flank", ] else x[,zone, ]
}
site_changes <- function(y,external) {
  batch <- function(i) {
    v <- lapply(dna_marks,function(mark) {
      u <- y[,paste0(pools$sample_id,"_",mark),drop=FALSE]
      rowMeans(u[,12+i,drop=FALSE])-rowMeans(u[,8+i,drop=FALSE])
    })
    do.call(cbind,v)
  }
  d <- batch(1:4)
  colnames(d) <- paste0("adult_",dna_marks)
  if (!is.null(external)) {
    pair <- function(k) rowMeans(external[,2L*k-c(1L,0L),drop=FALSE])
    d <- cbind(d,a1=pair(2)-pair(1),a2=pair(3)-pair(1),dN=pair(4)-pair(1),dN_vs_a2=pair(4)-pair(3))
  }
  list(d=d,b1=batch(c(1,3)),b2=batch(c(2,4)))
}
# 4. Between-locus distributions complement the intervals across pools.
# Keep the historical one-millionth point guard on single-effect signs.
# The two-batch 5, 10 and 20 point rules are strictly greater or less.
frequency <- function(values,chr) {
  changes <- values$d
  interval <- genomic_interval(omit_chromosome(chr,changes))
  rows <- list()
  for (j in seq_len(ncol(changes))) {
    x <- changes[,j]
    v <- data.frame(measure=colnames(changes)[j],mean=mean(x),median=median(x),
      chr_lo=interval$lo[j],chr_hi=interval$hi[j],q10=unname(quantile(x,.1)),q90=unname(quantile(x,.9)))
    if (j<=3L) {
      first <- values$b1[,j]
      last <- values$b2[,j]
      v$negative_both <- sum(first< -1e-6 & last< -1e-6)
      v$positive_both <- sum(first>1e-6 & last>1e-6)
    }
    for (cut in c(0,5,10,20)) {
      v[[paste0("up",cut)]] <- sum(x>cut+1e-6)
      v[[paste0("down",cut)]] <- sum(x< -cut-1e-6)
      if (j<=3L && cut>0) {
        v[[paste0("down_both_",cut)]] <- sum(first< -cut & last< -cut)
        v[[paste0("up_both_",cut)]] <- sum(first>cut & last>cut)
      }
    }
    rows[[j]] <- v
  }
  bind_rows(rows)
}
# The two cortical controls produce four pairwise contrasts with the
# two libraries in each perturbation. Retain the extremal pairs.
cortical_estimates <- function(controls) {
  values <- colMeans(controls)
  out <- setNames(as.list(colMeans(matrix(values,nrow=2))),gu_names)
  for (k in 2:4) {
    pair <- outer(values[2L*k-c(1L,0L)],values[1:2],"-")
    out[[paste0("delta_",gu_names[k])]] <- mean(pair)
    out[[paste0("min_pair_",gu_names[k])]] <- min(pair)
    out[[paste0("max_pair_",gu_names[k])]] <- max(pair)
  }
  data.frame(out,as.list(values),check.names=FALSE)
}

# 5. Keep all sixteen means for an independent fit and the 46m historical
# diagnostic. A missing outer region never contributes a zero.
headers <- averages <- counts <- cortical <- list()
for (support in c("lab","joint")) for (zone in zones) {
  v <- window_values(dna[[support]],zone)
  ok <- complete.cases(v)
  if (zone=="outer") ok <- ok & sites$clean5
  g <- if (support=="joint") v[,gu_ids] else NULL
  y <- v[,lab_fields(pools)]
  shifts <- site_changes(y,g)
  for (group in sets) {
    i <- group$i[ok[group$i]]
    if (!length(i)) next
    header <- data.frame(group$header,support,region=zone,n=length(i),n_initial=length(group$i),
                         n_chr=n_distinct(sites$chrom[i]))
    j <- length(headers)+1L
    headers[[j]] <- data.frame(header,mark=dna_marks)
    averages[[j]] <- pool_matrix(colMeans(y[i,,drop=FALSE]),pools)
    observed <- lapply(shifts,function(x) x[i,,drop=FALSE])
    counts[[j]] <- data.frame(header,frequency(observed,sites$chrom[i]),row.names=NULL)
    if (!is.null(g)) cortical[[length(cortical)+1L]] <-
      data.frame(header,cortical_estimates(g[i,,drop=FALSE]),check.names=FALSE)
  }
  cat(support,zone,length(headers),"comparisons so far\n")
}
labels <- bind_rows(headers)
means <- do.call(rbind,averages)
fits <- age_comparisons(t(means),pools)
effects <- data.frame(labels,fits,means,row.names=NULL,check.names=FALSE)
print(filter(effects,support=="lab",region=="core",direction=="gain",within=="any",mark=="total") %>%
      select(panel,n,adult,adult_lo,adult_hi,batch1,batch2))
saveRDS(list(header=labels,means=means,sets=sets),file.path(tables,"cross_inputs.rds"))
write_precise(effects,file.path(tables,"cross_lab.tsv.gz"))
write_precise(bind_rows(counts),file.path(tables,"cross_frequency.tsv.gz"))
write_precise(bind_rows(cortical),file.path(tables,"cross_gu.tsv.gz"))
cat("Pool and chromosome summaries saved in",tables,"\n")
