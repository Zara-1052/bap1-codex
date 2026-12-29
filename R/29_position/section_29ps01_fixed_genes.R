# 29_position/section_29ps01_fixed_genes.R
# Does the mean share of H3K27me3 on the high-H3K36me2 side of a gene change?
# Unit    an expressed gene and its aggregate high and low internal-block measurements in one library
# Inputs  29c15–18 block profiles, 29c28 extended adjustments, 29s26 fixed shares
# Outputs 29_position/tables/ gene-level position summaries, included loci, per-library shares and one worked gene
# From research/R in mariner_env run
# Rscript 29_position/section_29ps01_fixed_genes.R

library(data.table)
setDTthreads(1L)
source("29_position/position_profiles.R")
out <- position_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
history <- fread(file.path(side_root,"within_contribution_fixed.tsv"),dec=".")[method=="half"]
previous_fields <- c("estimate","low","high","first","second","chr_low","chr_high")

# 29ps01.1  Sum assigned blocks before taking each gene's share ----
# Across 36 assignments a gene can nominate different positions.
# Use identical block weights in all eight adult libraries.
# A zero total gets a neutral share in the primary comparison.
initial <- position_data("initial")
d <- initial$blocks
w <- position_gene_weights("initial",d)$sequence$w
measured <- initial$signal$adult
group <- gene_terms(d,w)
amount <- gene_arms(measured,w,group$sum_by)
example <- if ("Lsamp" %in% group$genes$name) "Lsamp" else group$genes$name[1L]
i <- which(group$genes$name==example)[1L]
use <- which(d$id==group$genes$id[i])
inspect <- cbind(d[use,.(id,name,ordinal,block,start,end,bp)],high=w[use,1L],low=w[use,2L],
                 as.data.table(measured[use,]))
print(inspect[,.(name,ordinal,block,bp,high,low)][high+low>0])
higher <- amount[i,1L,]
lower <- amount[i,2L,]
share <- ifelse(higher+lower>0,100*higher/(higher+lower),50)
print(cbind(initial$samples$adult[,.(key,condition)],higher=higher,lower=lower,percent=share))
write_precise(inspect,file.path(out,"example_gene_arms.tsv"))

# 29ps01.2  Measure the other marks in the same genes ----
# The normal extension adds P94 minus P12 H3K27me1. The full
# extension adds ub and two matching variants. When baseline
# uses half of the H3K27me3 controls, only the opposite half
# of each genotype is an outcome in that assay.
for (stage in position_stages) {
  data <- position_data(stage)
  d <- data$blocks
  records <- position_gene_weights(stage,d)
  prior_stage <- if (stage=="all") "all" else "initial"
  folder <- if (stage=="all") file.path(study_tables,"extension") else study_tables
  previous <- fread(file.path(folder,paste0("within_orientation_",prior_stage,"_effects.tsv")),dec=".")[
          mode=="map30" & area=="internal" & driver=="k36" & measure=="ratio"]
  if (stage=="all") {
    more <- fread(file.path(folder,"within_adjusted_all_effects.tsv"),dec=".")[balance=="library" & measure=="ratio"]
    previous <- rbindlist(list(previous[match!="complete"],more),fill=TRUE)
  }
  results <- list()
  for (record in records) {
    rule <- record$rule
    half <- record$half
    w <- record$w
    group <- gene_terms(d,w)
    stopifnot(nrow(group$genes)==1451L)
    for (name in marker_set(stage)) {
      y <- data$signal[[name]]
      s <- data$samples[[name]]
      if (name %in% age_names && half %in% names(halves)) {
        i <- halves[[opposite[[half]]]]
        s <- s[i]
        y <- y[,i]
      }
      stopifnot(identical(s$key,colnames(y)))
      arms <- gene_arms(y,w,group$sum_by)
      forced <- rule=="complete" && !name %in% age_names
      matched <- forced || (rule=="activity" && name %in% c("ac","ub"))
      expected <- NULL
      if (forced) expected <- 0 else if (name!="normal" || stage=="all")
          expected <- previous[baseline==half & match==rule & readout==name,estimate]
      id <- data.table(region="gene",match=rule,baseline=half,marker=name,conditioned=matched)
      result <- fixed_position(id,group$genes,s,arms,expected)

      # 29ps01.3  Recover the original fixed-weight decomposition ----
      # The pooled ratio is log2(high / low). A share difference
      # is in percentage points and weights each gene by its fixed
      # orientation mass. Check the earlier estimate on that scale.
      if (name %in% age_names && rule=="sequence") {
        target <- history[age==name,..previous_fields]
        direct <- result$primary$row[,..previous_fields]
        stopifnot(nrow(target)==1L,max(abs(as.matrix(target)-as.matrix(direct)))<1e-8)
      }
      results[[length(results)+1L]] <- result
    }
  }
  table <- rbindlist(lapply(results,"[[","effects"),use.names=TRUE)
  print(table[match=="sequence" & zero=="half",.(marker,first,second,estimate,low,high,pooled_ratio_all)])
  prefix <- file.path(out,paste0("gene_",stage,"_"))
  write_precise(table,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(lapply(results,"[[","samples")),paste0(prefix,"samples.tsv.gz"))
  write_precise(rbindlist(lapply(results,"[[","support")),paste0(prefix,"support.tsv.gz"))
  write_precise(age_pairs(results),paste0(prefix,"age.tsv"))
}
cat("Saved within-gene position measurements in",out,"\n")
