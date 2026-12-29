# 29_position/section_29ps02_fixed_flanks.R
# Does the same change in H3K27me3 share occur on the two sides of an active ub gain?
# Unit    one summit, side band and library with its fixed direction weight
# Inputs  29s04 direction weights, 29c12 paired flank counts, 29ms marker comparisons, 29ps01 gene values
# Outputs 29_position/tables/ position_marks effects, age differences, sample measurements and flank memberships
# From research/R in mariner_env run
# Rscript 29_position/section_29ps02_fixed_flanks.R

library(data.table)
setDTthreads(1L)
source("29_position/position_profiles.R")
out <- position_root
sites <- side_key()
weights <- fread(file.path(side_root,"side_refit_weights.tsv.gz"),dec=".")[
                 scope %in% c("complete","within_gene")]
weights[scope=="complete",scope:="sequence"]
reference <- fread(file.path(side_root,"side_raw_inference.tsv.gz"),dec=".")[
             driver=="k36me2" & model=="local" & frac==.25 & mode=="map30" & measure=="ratio"]
history <- fread(file.path(side_root,"side_contribution_fixed.tsv"),dec=".")[
             region==where & method=="half"]
extended <- file.path(assay_root,"extension")
other <- fread(file.path(extended,"condition_counts_triple_weights.tsv.gz"),dec=".")[
                   region!="center" & adjust %in% c("ac_ub","ac_ub_me1")]
adjusted <- fread(file.path(extended,"condition_counts_triple_estimates.tsv"),dec=".")[
                   summary=="ratio" & mode=="map30" & comparison=="absolute"]
stopifnot(nrow(other)==2L*length(bands)*nrow(sites))
additional <- other[,.(region,scope=adjust,landmark,left=first,right=second)]
stopifnot(!anyDuplicated(weights,by=c("scope","region","landmark")))

# 29ps02.1  Map left and right onto the selected direction ----
# Every site contributes the same mass to the numerator and
# comparison orientation. Some sites choose opposite sides
# on different assignments. Preserve both contributions.
counts <- fread(file.path(study_tables,"side_adult_counts.tsv.gz"))
w <- side_mass(weights[scope=="sequence" & region=="inner"],sites)
columns <- grep("^map30_inner_left_",names(counts),value=TRUE)
x <- counts[[columns[1L]]]
y <- counts[[sub("_left_","_right_",columns[1L])]]
example <- cbind(sites[,.(landmark,chrom,center)],left=as.numeric(w[,1L]),right=as.numeric(w[,2L]),
            left_fragments=x,right_fragments=y,high=w[,1L]*x+w[,2L]*y,low=w[,2L]*x+w[,1L]*y)
print(head(example[left>0 & right>0]))
write_precise(example,file.path(out,"example_inner_arms.tsv.gz"))

# 29ps02.2  Compare each marker on the same summits and distance bands ----
# As in 01, keep empty sums at 50% or remove the position
# from every library of the assay. The ac_ub and ac_ub_me1
# checks force some pooled ratios to zero by design.
for (stage in position_stages) {
  data <- position_data(stage)
  assignments <- weights[,.(region,scope,landmark,left,right)]
  if (stage=="all") assignments <- rbind(assignments,additional)
  sets <- split(assignments,by=c("region","scope"))
  results <- list()
  for (mark in marker_set(stage)) {
    folder <- if (mark=="ub") file.path(study_tables,"extension") else study_tables
    s <- data$samples[[mark]]
    input <- file.path(folder,paste0("side_",mark,"_"))
    b <- fread(paste0(input,"counts.tsv.gz"))
    depth <- fread(paste0(input,"depth.tsv"))
    stopifnot(identical(b$landmark,sites$landmark),identical(s$key,depth$key),all(s$map30==depth$map30))
    if (!mark %in% age_names) {
      root <- if (mark=="ub") extended else assay_root
      prior <- fread(file.path(root,paste0("side_",mark,"_fixed.tsv.gz")),dec=".")[
                          mode=="map30" & summary=="ratio"]
    }
    for (part in sets) {
      band <- part$region[1L]
      rule <- part$scope[1L]
      w <- side_mass(part,sites)
      use <- which(rowSums(w)>0)
      units <- sites[use,.(id=landmark,chrom)]
      units[,mass:=rowSums(w[use,])]
      stopifnot(nrow(units)>200L,uniqueN(units$chrom)==19L)
      signals <- setNames(lapply(c("left","right"),function(side) {
        fields <- paste("map30",band,side,s$key,sep="_")
        as.matrix(b[,..fields])
      }),c("left","right"))
      arms <- oriented_amount(w,signals)[use,,,drop=FALSE]
      conditioned <- startsWith(rule,"ac_ub") && mark %in% strsplit(rule,"_",fixed=TRUE)[[1L]]
      expected <- if (conditioned) 0 else NULL
      if (rule %in% c("sequence","within_gene")) {
        label <- if (rule=="sequence") "complete" else rule
        if (mark %in% age_names) expected <- reference[scope==label & region==band & where==band][[mark]]
        else expected <- prior[group==label & area==band,estimate]
      } else if (mark %in% age_names) expected <- adjusted[region==band & adjust==rule][[mark]]
      tag <- data.table(region=band,match=rule,baseline="none",marker=mark,conditioned=conditioned)
      result <- fixed_position(tag,units,s,arms,expected)
      if (rule %in% c("sequence","within_gene") && mark %in% age_names) {
        cols <- c("estimate","low","high","first","second","chr_low","chr_high")
        target <- history[scope==label & region==band & age==mark,..cols]
        fitted <- result$primary$row[,..cols]
        stopifnot(nrow(target)==1L,max(abs(as.matrix(target)-as.matrix(fitted)))<1e-8)
      }
      results[[length(results)+1L]] <- result
    }
  }

  # 29ps02.3  Return the within-gene and flank contrasts together ----
  gene <- file.path(out,paste0("gene_",stage,"_"))
  prefix <- file.path(out,paste0("position_marks_",stage,"_"))
  estimates <- rbind(fread(paste0(gene,"effects.tsv"),dec="."),
               rbindlist(lapply(results,"[[","effects"),use.names=TRUE),use.names=TRUE)
  sample_table <- rbind(fread(paste0(gene,"samples.tsv.gz"),dec="."),
                  rbindlist(lapply(results,"[[","samples")),use.names=TRUE)
  age <- rbind(fread(paste0(gene,"age.tsv"),dec="."),age_pairs(results),use.names=TRUE)
  print(estimates[zero=="half" & match=="sequence" & marker=="adult",
         .(region,n,first,second,estimate,low,high,pooled_ratio_all)])
  write_precise(estimates,paste0(prefix,"effects.tsv"))
  write_precise(sample_table,paste0(prefix,"samples.tsv.gz"))
  write_precise(age,paste0(prefix,"age.tsv"))
  write_precise(rbindlist(lapply(results,"[[","support")),paste0(prefix,"flank_support.tsv.gz"))
  cat(stage,nrow(estimates),"effects saved in",out,"\n")
}
