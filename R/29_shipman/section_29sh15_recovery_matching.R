# 29_shipman/section_29sh15_recovery_matching.R
# Does the residual separation persist after matching on independently measured DNA recovery?
# Unit    an intergenic bin assigned with two input libraries, evaluated on the third
# Inputs  29sh04 selectors, 29sh10 IP and input measurements and 29sh13 brain coverage
# Outputs all seven recovery restrictions, observed weights, chromosome omissions and held-input comparisons
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh15_recovery_matching.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/input_profiles.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"sampled.rds"))
selectors_used <- fread(file.path(out,"selectors.tsv"))[condition=="QuiKO"]
filters <- c("mq3","mq30","dedup")
source("29_shipman/nearby_recovery.R")
source("29_shipman/recovery_groups.R")
brain <- readRDS(file.path(out,"brain_inputs.rds"))
grid <- profiles$grid
choose <- selectors_used[region=="intergenic"]
folder <- file.path(out,"recovery")
dir.create(folder,showWarnings=FALSE)
visibility <- fread(file.path(out,"brain_visibility.tsv.gz"))
rows <- which(grid$valid & grid$intergenic_far)
stopifnot(all(visibility$row0==rows-1L))
chrom <- grid$chrom[rows]
quintuple <- cell_profiles(profiles,rows,"QuiKO")
levels <- visibility$visibility
tests <- c("proper","mq3","mq30")

# 29sh15.1  Select using input libraries 2 and 3 only ----
# The initial comparison uses no additional restriction. The other
# six rules select or stratify by the two training inputs or unrelated
# brain coverage. Every rule holds one cell-line input out of selection.
# Compute the lower tenth on the same single-precision visibility scale.
ordered <- sort(levels)
position <- float32((length(ordered)-1L)*float32(.1))
left <- floor(position)+1L
h <- position-floor(position)
gap <- float32(ordered[left+1L]-ordered[left])
minimum <- if (h<.5) float32(ordered[left]+float32(h*gap)) else
                     float32(ordered[left+1L]-float32((1-h)*gap))
inputs <- sampled_counts(counts,rows,"input","mq3")
rules <- recovery_criteria(inputs[,2:3],levels,minimum)
start <- readRDS(file.path(out,"matches/intergenic_QuiKO_H3K27me3_1.rds"))
print(vapply(rules,function(x) sum(x$keep),integer(1)))
eligibility <- rules$input_counts
weights <- recovery_weights(start,eligibility$keep,eligibility$extra)
held <- profile_ratios(chrom,weights,inputs[,1L,drop=FALSE])
cat("Case one, matched on other inputs. Held input log2 contrast",held$log2_ratio,"\n")

# 29sh15.2  Compare input, IP, brain and held-out mark on the same strata ----
# The first IP uses the same restricted fragment-mapping procedure as
# the input. The second uses all three deposited CPM profiles with
# different laboratory processing. Preserve that distinction.
evaluate <- function(w,measurements) {
  profile <- lapply(measurements,function(y) profile_ratios(chrom,w,y))
  point <- vapply(profile,function(z) mean(z$log2_ratio),0)
  leave <- vapply(profile,function(z) rowMeans(z$omitted),numeric(19L))
  point <- c(point,IP_minus_input=unname(point["IP"]-point["input"]),
             full_minus_input=unname(point["full"]-point["input"]))
  leave <- cbind(leave,IP_minus_input=leave[,"IP"]-leave[,"input"],
                 full_minus_input=leave[,"full"]-leave[,"input"])
  list(point=point,omitted=leave)
}
groups <- summaries <- omissions <- list()
for (i in seq_len(nrow(choose))) {
  choice <- choose[i]
  id <- with(choice,choice_id(region,condition,selector,rep))
  plan <- readRDS(file.path(out,"matches",paste0(id,".rds")))
  stopifnot(all(plan$row0==rows-1L))
  held_mark <- quintuple[[choice$selector]][,3L-choice$rep,drop=FALSE]
  tag <- choice[,.(selector,rep)]
  for (filter in tests) {
    label <- paste(id,filter,sep="_")
    inp <- sampled_counts(counts,rows,"input",filter)
    ip <- sampled_counts(counts,rows,"H3K36me3",filter)
    fits <- list()
    for (j in 1:3) {
      options <- recovery_criteria(inp[,-j,drop=FALSE],levels,minimum)
      same_bins <- list(input=inp[,j,drop=FALSE],IP=ip,unrelated=brain[rows,,drop=FALSE],
                        full=quintuple$H3K36me3,check=held_mark)
      saved <- list()
      for (rule in names(options)) {
        support <- options[[rule]]
        w <- recovery_weights(plan,support$keep,support$extra)
        key <- paste(label,j,rule,sep="_")
        effect <- evaluate(w,same_bins)
        saved[[rule]] <- c(support,w)
        description <- cbind(tag,method=rule,filter=filter,held_input=j)
        groups[[key]] <- cbind(description,n_high=sum(w$high>0),n_low=sum(w$low>0),
             ess_high=1/sum(w$high^2),ess_low=1/sum(w$low^2),as.data.table(as.list(effect$point)))
        omissions[[key]] <- cbind(description,chrom=paste0("chr",1:19),as.data.table(effect$omitted))
        fits[[paste(rule,j)]] <- effect
      }
      saveRDS(saved,file.path(folder,paste0(label,"_",j,".rds")))
    }

    # 29sh15.3  Report the variability over the three input choices ----
    # Keep the full holdout range as a diagnostic. For the uncertainty
    # interval, average the three estimates after omitting each chromosome.
    # These holdouts share the same three IP measurements.
    for (rule in names(options)) {
      selected <- fits[paste(rule,1:3)]
      values <- do.call(rbind,lapply(selected,"[[","point"))
      means <- colMeans(values)
      omitted <- Reduce(`+`,lapply(selected,"[[","omitted"))/3L
      widths <- apply(omitted,2L,chromosome_limit)
      summary <- data.table(assay=names(means),min_held=apply(values,2L,min),
           max_held=apply(values,2L,max),estimate=means,low=means-widths,high=means+widths)
      summaries[[paste(label,rule)]] <- cbind(tag,method=rule,filter=filter,summary)
    }
    cat(label,"all seven restrictions and three exclusions complete.\n")
  }
}
estimates <- rbindlist(summaries)
print(estimates[selector=="H3K27me3" & filter=="mq3" & assay=="IP_minus_input",
           .(rep,method,estimate,low,high,min_held,max_held)])
write_precise(rbindlist(groups),file.path(out,"shipman_recovery_groups.tsv"))
write_precise(rbindlist(omissions),file.path(out,"recovery_omissions.tsv.gz"))
write_precise(estimates,file.path(out,"shipman_recovery_effects.tsv"))
cat("Saved each held-input result, support and interval in",out,"\n")
