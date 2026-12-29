# 61_state_mixture/section_61i_exchange.R
# How much P63 granule ATAC signal must a single earlier state replace?
# Unit: a within-library ratio and one proposed donor state per comparison.
# Inputs: 61a states, 61d normal profiles, 61e integer group counts.
# Outputs: 61_state_mixture/tables/model_inputs.rds, reference_ratios.tsv.gz, single_exchange.tsv.gz.
# Working directory: research/R
# Rscript 61_state_mixture/section_61i_exchange.R

source("shared/formats.R")
source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/exchange.R")
out <- "61_state_mixture/tables"
states <- read.delim(file.path(out,"states.tsv"))
normal <- read.delim(file.path(out,"normal.tsv.gz"))
libraries <- read.delim(file.path(out,"libraries.tsv.gz"))
effects <- read.delim(file.path(out,"effects.tsv.gz"))
data.table::setDTthreads(1L)

# 1. Re-create the 12-digit input read by the original model. Keep 61d
# at full precision. Small changes can select different optimal weights.
legacy <- file.path(out,"normal_model.tsv.gz")
write_precise(normal,legacy,digits=12L)
pd <- reticulate::import("pandas",convert=FALSE)
profiles <- reticulate::py_to_r(pd$read_csv(legacy,sep="\t",low_memory=FALSE))
profiles$uniform <- 1
reference <- setNames(lapply(series,function(sex) {
  z <- profiles[profiles$ref==sex,]
  stopifnot(all(z$panel_id==seq_len(nrow(z))-1L))
  z
}),series)
observed <- setNames(lapply(assays,function(rule) {
  d <- libraries[libraries$assay==rule,]
  stopifnot(all(d$panel_id==seq_len(nrow(d))-1L))
  per_site <- as.matrix(d[bulk_names])/d$number
  values <- per_site/per_site[d$denom+1L,]
  fit <- library_effect(log2(values),exact=FALSE)
  stopifnot(max(abs(fit$effect-effects$effect[effects$assay==rule]))<1e-9)
  values
}),assays)
inputs <- list(reference=reference,bulk=observed)
saveRDS(inputs,file.path(out,"model_inputs.rds"))

# 2. A pure P63 profile is an illustrative starting point. First compare
# the required P14 differentiating signal at RING1B sites to that at distant
# P14 markers, ranked in the female atlas and measured in the male atlas.
sample <- model_panels(inputs,specification())
base <- starting_mixture("pure",states)
for (pair in list(primary_pairs[[1]],quantitative_pairs[[2]])) {
  ref <- as.matrix(sample$d[pair,state_names])
  effect <- library_effect(log2(sample$v[pair[1],]/sample$v[pair[2],]))
  print(data.frame(numerator=pair[1],effect=effect$effect,
        single_exchange(base,"P63mat","P14diff",ref,effect)))
}

# 3. Allow a second baseline with 90% P63 granule and 10% other P63
# signal, weighted by their observed distant-element counts in the atlas.
bases <- lapply(c("pure","mixed"),starting_mixture,states=states)
names(bases) <- c("pure","mixed")
exchanges <- ranges <- list()
for (mode in c("main","buffer","wide","partial","distant")) {
  for (arm in series) for (code in screens) {
    spec <- specification(train=arm,mode=mode,split=code)
    record <- model_panels(inputs,spec)
    test <- if (code=="11") c(primary_pairs,quantitative_pairs) else primary_pairs
    for (pair in test) {
      profile <- as.matrix(record$d[pair,state_names])
      stopifnot(all(profile>0))
      effect <- library_effect(log2(record$v[pair[1],]/record$v[pair[2],]))
      meta <- data.frame(mode=mode,train=arm,ref=spec$reference,split=code,a=pair[1],b=pair[2],effect)
      ratio <- log2(profile[1,]/profile[2,])
      ranges[[length(ranges)+1L]] <- data.frame(meta,pure_range=diff(range(ratio)),
        low=state_names[which.min(ratio)],high=state_names[which.max(ratio)],t(ratio))
      for (origin in names(bases)) {
        start <- bases[[origin]]
        current <- as.vector(profile%*%start)
        for (donor in state_names[-1L]) {
          result <- single_exchange(start,"P63mat",donor,profile,effect)
          shift <- (profile[,donor]-profile[,"P63mat"])/current
          exchanges[[length(exchanges)+1L]] <- data.frame(meta,origin=origin,donor=donor,result,
            receiver_at_ten=log2((1+.1*shift[1])/(1+.1*shift[2])),row.names=NULL)
        }
      }
    }
  }
}
exchanges <- do.call(rbind,exchanges)
ranges <- do.call(rbind,ranges)
write_precise(exchanges,file.path(out,"single_exchange.tsv.gz"))
write_precise(ranges,file.path(out,"reference_ratios.tsv.gz"))
cat(sum(is.na(exchanges$q_point)),"of",nrow(exchanges),"exchanges cannot attain the point estimate.\n")
cat("Saved model inputs and replacement results in",out,"\n")
