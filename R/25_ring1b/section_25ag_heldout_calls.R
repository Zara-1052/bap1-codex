# 25_ring1b/section_25ag_heldout_calls.R
# Do peaks selected in two pairs change in the same direction in the other pairs?
# Unit    A two-pair call and a disjoint pair used to measure replication.
# Inputs  25ae support, 25x3 endpoint counts and 46a summit memberships.
# Outputs 25_ring1b/tables/support/ repeated axes, held-out calls, masks and correction effects.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ag_heldout_calls.R

library(data.table)
setDTthreads(1L)
source("25_ring1b/peak_responses.R")
source("shared/formats.R")
np <- reticulate::import("numpy",convert=FALSE)
root <- "25_ring1b/tables"
out <- file.path(root,"support")
peaks <- readRDS(file.path(out,"peak_effects.rds"))
input <- readRDS(file.path(root,"measurements.rds"))
anchors <- as.data.table(readRDS("46_ring_dna/tables/anchors.rds"))
stopifnot(identical(peaks$key,input$peaks$peak))
gain <- ub_at_ring(peaks$source_row,anchors)=="gain"
plans <- list(undeleted_p1p2_paired=c("p3","p4"),deleted_p3p4_paired=c("p1","p2"))

# 25ag.1  Follow one call definition into its held-out pair ----
# The two groups refer to the historical partition. Their records
# alone cannot distinguish deletion states. Neither held-out pair
# supplied the paired DESeq2 call, although the common peak panel
# and centering reference were defined on the primary three pairs.
p1p2 <- peaks$padj_undeleted_p1p2_paired_rle_frag<.05
called_up <- p1p2 & !is.na(p1p2) & peaks$l2fc_undeleted_p1p2_paired_rle_frag>0
print(head(peaks[called_up,.(key,conc_decile,clfc_p3,clfc_p4)]))
cat("RLE gains from p1 and p2",sum(called_up),"\n")

# 25ag.2  Reconstruct duplicate and coverage alternatives ----
# The original endpoint tables cover only chr1-19. Rerun first with
# their historical zeros outside that set, then using a chromosome-
# wide collapse, then only observed autosomal rows. For the last
# analysis redefine the deciles on that set and keep the original
# DESeq2 calls fixed so only evaluation changes.
releases <- list(
  historical=list(counts=input$paired$dedup,rows=rep(TRUE,nrow(peaks))),
  whole=list(counts=input$paired$whole,rows=rep(TRUE,nrow(peaks))),
  autosomal=list(counts=input$paired$whole,rows=input$autosomes))
measure <- function(d,counts,depth,select) {
  # Use the original elementary log2 for the historical strict
  # direction test. At exact ratio ties its last bit can differ
  # from native R. Section 25ag2 identifies those observations.
  cpm <- sweep(counts[select,]+.5,2L,depth,"/")*1e6
  lc <- vapply(seq_len(ncol(cpm)),function(j)
    as.numeric(reticulate::py_to_r(np$log2(cpm[,j]))),numeric(nrow(cpm)))
  colnames(lc) <- colnames(cpm)
  other <- d$call=="other"
  bins <- decile(d$Conc_ctrl)
  effect <- pair_changes(lc,bins,other,named_pairs[1:8])
  mean6 <- rowMeans(lc[,first_six])
  projection <- vapply(first_six,function(id) {
    dev <- remove_shift(lc[,id]-mean6,bins,other)
    cor(dev,effect[,"p4"])
  },numeric(1L))
  compare <- setdiff(colnames(effect),"p4")
  scores <- rbind(data.table(test="projection_on_p4_axis",item=first_six,value=projection),
    data.table(test="pair_corr_with_p4",item=compare,value=as.numeric(cor(effect[,compare],effect[,"p4"]))),
    data.table(test="mean_clfc_at_ub_gain_summit_peaks",item=colnames(effect),
               value=colMeans(effect[gain[select],])))
  list(scores=scores,change=effect,bin=bins,peak=d$key)
}

# 25ag.3  Ask whether direction is more predictable than in uncalled sites ----
# Negate a loss before testing direction. Retain the mean signed
# log2 change and its denominator separately. The reference excludes
# that directional call, then requires no original three-pair call.
replication <- function(d,effect) {
  results <- masks <- list()
  for (plan in names(plans)) for (norm in c("rle","lib")) {
    label <- paste(plan,norm,"frag",sep="_")
    fdr <- d[[paste0("padj_",label)]]
    fold <- d[[paste0("l2fc_",label)]]
    for (direction in c("up","down")) {
      sgn <- if (direction=="up") 1 else -1
      keep <- !is.na(fdr) & fdr<.05 & sgn*fold>0
      baseline <- !keep & d$call=="other"
      masks[[paste(label,direction)]] <- list(selected=which(keep),reference=which(baseline))
      for (pair in plans[[plan]]) {
        signed <- sgn*effect[,pair]
        results[[length(results)+1L]] <- data.table(call_design=plan,norm=norm,direction=direction,
           n_calls=sum(keep),eval_pair=pair,frac_same_dir=mean(signed[keep]>0),
           mean_signed_clfc=mean(signed[keep]),frac_same_dir_noncalled_ref=mean(signed[baseline]>0))
      }
    }
  }
  list(summary=rbindlist(results),masks=masks)
}

# 25ag.4  Compare the two corrections with the reported series ----
tests <- checks <- details <- list()
for (version in names(releases)) for (method in c("with_duplicates","dedup")) {
  rows <- releases[[version]]$rows
  raw <- method=="with_duplicates"
  matrix <- if (raw) input$paired$withdup else releases[[version]]$counts
  size <- if (raw) input$depth$frag_all_q15 else input$depth$frag_dedup_q15
  profile <- measure(peaks[rows],matrix,setNames(size,input$depth$library),rows)
  holdout <- replication(peaks[rows],profile$change)
  key <- paste(version,method)
  tests[[key]] <- cbind(version=version,counts=method,profile$scores)
  checks[[key]] <- cbind(version=version,counts_for_eval=paste0("fragments_",method),holdout$summary)
  details[[key]] <- list(profiles=profile,masks=holdout$masks)
}
scores <- rbindlist(tests)
agreement <- rbindlist(checks)
comparison <- dcast(agreement,counts_for_eval+call_design+norm+direction+eval_pair~version,
                    value.var=c("n_calls","frac_same_dir","mean_signed_clfc","frac_same_dir_noncalled_ref"))
comparison[,group_change:=frac_same_dir_whole-frac_same_dir_historical]
comparison[,autosomals_change:=frac_same_dir_autosomal-frac_same_dir_historical]
print(agreement[version=="historical" & norm=="rle" & counts_for_eval=="fragments_dedup"])
print(comparison[,.(max_endpoint_change=max(abs(group_change)),max_auto_change=max(abs(autosomals_change)),
                     switched_majority=sum((frac_same_dir_historical>.5)!=(frac_same_dir_autosomal>.5)))])
write_precise(agreement,file.path(out,"heldout.tsv"))
write_precise(scores,file.path(out,"axis_tests.tsv"))
write_precise(comparison,file.path(out,"heldout_changes.tsv"))
saveRDS(details,file.path(out,"heldout_inputs.rds"))
cat("Saved held-out comparisons and selected peak keys in",out,"\n")
