# 19_long_genes/section_19h_resolution.R
# Do the measured response or the learned weights make the resolutions disagree?
# Unit    One shared-gene contrast in a training/evaluation map pair and assignment
# Inputs  19e full precision data and profiles, 19g control-split definitions
# Outputs 19_long_genes/tables/resolution_{support,common,rotations,influence,summary}
# From research/R in mariner_env run   Rscript 19_long_genes/section_19h_resolution.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/control_rotation.R")
out <- "19_long_genes/tables"
tags <- c("lab100","lab25")
measures <- c("enh","gene","enh_gene","raw_enh","raw_gene","raw_enh_gene","PC1","ac","ub","mc","hmc","exons")
load_data <- function(field) lapply(setNames(tags,tags),function(tag) {
  readRDS(file.path(out,paste0(tag,"_",field,".rds")))
})
data <- load_data("genes_unrounded")
assays <- load_data("profiles")

# 19h.1  Restrict to genes measured at both resolutions
# The higher-resolution map adds eleven eligible panel genes. Comparing
# its own learned weights to the 100 kb weights would also change genes.
low <- data$lab100
high <- data$lab25
stopifnot(identical(low$gid,high$gid),identical(low$panel,high$panel),
          isTRUE(all.equal(low[external_terms],high[external_terms],tolerance = 0)))
print(table(low$panel,low$main,high$main))
shared <- low$main & high$main
extra <- high$main & !low$main & low$panel %in% c("Brd","Etv")
print(high[extra,c("name","panel","map_fraction")])
support <- select(low,gid,name,chrom,panel,artifact,length)
fields <- c("main","map_fraction","adult_enh_diff","adult_gene_diff","adult_exons_diff","adult_PC1_diff")
for (tag in tags) support[paste0(tag,"_",fields)] <- data[[tag]][fields]
write_long(support,file.path(out,"resolution_support.tsv.gz"))
selections <- list(shared = shared,clean_gene = shared & !low$artifact)

# 19h.2  Cross each weight vector with each evaluation resolution
# Shared assignments keep held-out Hi-C libraries fixed even for the raw
# count sensitivity. Save the contribution of every nonzero-weight gene.
evaluate <- function(plans,label) {
  estimates <- impact <- list()
  for (training in tags) {
    samples <- plans[[training]]$rotation_samples
    weights <- plans[[training]]$rotation_weights
    stopifnot(identical(weights$gid,low$gid))
    for (rotation in unique(samples$run)) {
      w <- weights[[paste0("rotation_",rotation)]]
      selected <- w != 0
      split <- filter(samples,run == rotation)
      stopifnot(abs(sum(w)) < 1e-9,abs(sum(abs(w))-2) < 1e-9)
      for (tag in tags) for (key in measures) {
        a <- assays[[tag]][[paste0("adult_",key)]]
        subset <- split[split$measure == sub("^raw_","",key), ]
        role <- subset$role[match(a$labels,subset$sample)]
        control <- role == "control"
        mutant <- role == "case"
        stopifnot(all(a$valid[selected]),sum(control) == sum(mutant))
        effect <- library_mean(a$x[,mutant,drop = FALSE])-library_mean(a$x[,control,drop = FALSE])
        header <- data.frame(subset = label,train = training,evaluate = tag,rotation,metric = key)
        spread <- chromosome_interval(w,effect,low$chrom)
        estimates[[length(estimates)+1L]] <- data.frame(header,effect = spread$summary,
             min_drop = spread$min_drop,max_drop = spread$max_drop,weight_support(w))
        if (key %in% c("enh","gene","enh_gene")) {
          impact[[length(impact)+1L]] <- data.frame(header,low[selected,c("gid","name","chrom","panel")],
              weight = w[selected],log2 = effect[selected],contribution = w[selected]*effect[selected],row.names = NULL)
        }
      }
    }
  }
  list(estimates = bind_rows(estimates),impact = bind_rows(impact))
}

# 19h.3  Repeat after excluding every partly blacklisted gene
# The equal and external-only weights are common across resolutions.
# Relearn the extra lab-control balance separately at each resolution.
comparisons <- assignments <- influences <- list()
for (label in names(selections)) {
  keep <- selections[[label]]
  left <- keep & low$panel == "Brd"
  right <- keep & low$panel == "Etv"
  cat(label,sum(left),"Brd4-only,",sum(right),"Etv1-only\n")
  fixed <- list(same_uniform = equal_weights(left,right),
                same_external = entropy_weights(low[external_terms],left,right))
  plans <- list()
  for (tag in tags) {
    population <- data[[tag]]
    population$main <- keep
    plans[[tag]] <- rotate_controls(population,assays[[tag]])
    for (name in names(fixed)) {
      result <- score_design(population,assays[[tag]],name,fixed[[name]],allowed = measures)
      comparisons[[length(comparisons)+1L]] <- mutate(result$contrasts,subset = label,evaluate = tag)
    }
  }
  saveRDS(plans,file.path(out,paste0("resolution_",label,"_plans.rds")))
  crossed <- evaluate(plans,label)
  assignments[[label]] <- crossed$estimates
  influences[[label]] <- crossed$impact
}
rotations <- bind_rows(assignments)
influence <- bind_rows(influences) %>% group_by(subset,train,evaluate,metric,chrom,gid,name,panel) %>%
  summarise(across(c(weight,log2,contribution),mean),.groups = "drop")
summary <- rotations %>% group_by(subset,train,evaluate,metric) %>%
  summarise(low = min(effect),high = max(effect),mean = mean(effect),ess1 = mean(ess1),ess0 = mean(ess0),
            min_drop = min(min_drop),max_drop = max(max_drop),.groups = "drop")
print(filter(summary,metric == "enh_gene"))
write_long(bind_rows(comparisons),file.path(out,"resolution_common.tsv.gz"))
write_long(rotations,file.path(out,"resolution_rotations.tsv.gz"))
write_long(influence,file.path(out,"resolution_influence.tsv.gz"))
write_long(summary,file.path(out,"resolution_summary.tsv"))
