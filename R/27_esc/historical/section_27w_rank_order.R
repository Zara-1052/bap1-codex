# 27_esc/historical/section_27w_rank_order.R
# Which conclusions depend on the order of logging and division or the
# original comparison-key mistake? This is outside the primary run order.
# Unit: a window membership or an H3K27me3 effect under an alternate score.
# Inputs: 27i–k data, weights and outcomes.
# Outputs: historical/tables/ unmatched rows, selected-site differences,
# and effect changes at the measured sites.
# Working directory: research/R
# Rscript 27_esc/historical/section_27w_rank_order.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
source("27_esc/esc_assignments.R")
source("27_esc/esc_effects.R")
source("29_polycomb/overlap_weights.R")
root <- "27_esc/tables"
out <- "27_esc/historical/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
panel <- esc_panel()
effects <- as.data.frame(fread(file.path(root,"effects/conway_ev_50_all_effects.tsv.gz")))
primary <- readRDS(file.path(root,"selection/conway_ev_50_all_averages.rds"))
methods <- esc_tests(50L,"all")
masks <- esc_choices(panel)

# 27w.1  Recover the comparison that initially returned an empty table ----
# The local name population collided with the column containing "all".
# Both sides of the first predicate were read as column names. The
# corrected selection uses explicit columns and a separate scalar.
joins <- list()
for (population in c("active_upper","intergenic_upper")) {
  for (fit in c("raw","local","input","initial")) {
    bad <- subset(effects,selection==population & model==fit & mark=="tri")
    good <- effects[effects$selection==population & effects$model==fit & effects$mark=="tri",]
    joins[[paste(population,fit)]] <- data.table(selection=population,model=fit,
                              historical=nrow(bad),corrected=nrow(good))
  }
}
keys <- rbindlist(joins)
print(keys)
stopifnot(all(keys$historical==0L & keys$corrected==9L))
fwrite(keys,file.path(out,"subset_error.tsv"),sep="\t")

# 27w.2  Reconstruct three computational orders for H3K36me2 ----
# The first formula subtracted logged CPM. The final one formed a
# ratio before logging. In the additional tie sensitivity, form the
# ratio of odd integer pseudocounts before multiplying by the depth ratio.
k36 <- paired_rows(panel,"EV","di")
wt <- panel$log[,k36$first]
ko <- panel$log[,k36$second]
before <- list(actual=ko-wt,exchange=ko[,2:1]-wt,
       baseline_replicates=cbind(wt[,2L]-wt[,1L],ko[,2L]-ko[,1L]),
       perturbed_replicates=cbind(ko[,2L]-ko[,1L],wt[,2L]-wt[,1L]))
rational <- function(a,b) {
  ratio <- (2*panel$counts[,b,drop=FALSE]+1)/(2*panel$counts[,a,drop=FALSE]+1)
  ratio_log2(sweep(ratio,2L,panel$meta$depth[a]/panel$meta$depth[b],"*"))
}
integer_scores <- list(actual=rational(k36$first,k36$second),exchange=rational(k36$first,rev(k36$second)),
       baseline_replicates=rational(c(k36$first[1L],k36$second[1L]),c(k36$first[2L],k36$second[2L])),
       perturbed_replicates=rational(c(k36$second[1L],k36$first[1L]),c(k36$second[2L],k36$first[2L])))
scores <- list(subtracted_logs=before,ratio_before_log=esc_scores(panel),integer_ratio=integer_scores)
for (kind in names(before)) stopifnot(max(abs(before[[kind]]-scores$ratio_before_log[[kind]]))<1e-8)

# 27w.3  Refit changed memberships with the same covariates ----
# These are reconstructed alternatives on the fourteen available
# profiles. The larger planned comparison was never measured.
membership <- outcomes <- list()
for (version in names(scores)) {
  for (i in seq_len(nrow(methods))) {
    setup <- methods[i]
    mask <- masks[[setup$selection]]
    label <- paste(setup$selection,setup$model)
    original <- primary[[label]]
    split_fits <- list()
    for (j in seq_len(setup$required)) {
      data <- scores[[version]][[setup$setting]]
      assigned <- fit_esc(panel,mask,data,setup$method,j)
      split_fits[[j]] <- assigned$weights
      membership[[paste(version,label,j)]] <- cbind(original$key,version,assigned$info)
    }
    average <- Reduce("+",split_fits)/setup$required
    result <- compare_arms(panel,average,rep(TRUE,length(mask)),original$key)
    delta <- average-original$weights
    selected <- which(rowSums(abs(delta))>0)
    changes <- data.table(version,membership=sum((average>0)!=(original$weights>0)),
                          altered_rows=length(selected),max_weight_change=max(abs(delta)))
    outcomes[[paste(version,label)]] <- cbind(changes,result$effects)
  }
}
results <- rbindlist(outcomes)
ids <- c("selection","model","summary","mark","contrast")
reference <- results[version=="ratio_before_log",c(ids,"estimate"),with=FALSE]
setnames(reference,"estimate","reported_method")
results <- merge(results,reference,by=ids)
results[,change:=estimate-reported_method]
print(results[mark=="tri" & summary=="ratio" & contrast=="EV",
     .(assignments=.N,changed=sum(membership>0L),largest=max(abs(change)),sign_changes=sum(sign(estimate)!=sign(reported_method))),
     by=version])
write_precise(rbindlist(membership),file.path(out,"assignment_thresholds.tsv"))
write_precise(results,file.path(out,"score_changes.tsv.gz"))
cat("Saved reconstructed numerical sensitivities in",out,"\n")
