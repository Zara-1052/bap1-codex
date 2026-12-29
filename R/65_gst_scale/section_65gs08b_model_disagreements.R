# 65_gst_scale/section_65gs08b_model_disagreements.R
# Which adult calls change with the recount, denominator or decimal interface?
# Unit    A February autosomal window keyed by its zero-based release row.
# Inputs  65ga08 February release, 65gs08 fitted region tables.
# Outputs 65_gst_scale/tables/ repro_calls.tsv, peak_disagreements.tsv.gz,
#         model_agreement.tsv, scale_switches.tsv and scale_sensitive_regions.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs08b_model_disagreements.R

source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
lab <- gst_region("feb")
get_fit <- function(scale) {
  id <- paste0("models/fall2025__",scale,"__cond.rds")
  x <- read_scale(id)$table
  stopifnot(identical(x$peak_id,lab$peak_id))
  x
}
state <- function(q,v) ifelse(q<threshold,ifelse(v>0,"UP","DOWN"),"NS")

# 1. A classification can change without a direction reversal.
# Compare the observed concentrations separately from Wald evidence.
primary <- get_fit("diffbind_full")
published <- state(lab$FDR,lab$Fold)
measured <- state(primary$padj,primary$log2FC)
cross <- table(lab=published,recount=measured)
print(cross)
write_precise(data.frame(lab=rownames(cross),as.data.frame.matrix(cross)),
              file.path(scale_tables,"repro_calls.tsv"))
idx <- which(published!=measured)
differences <- data.frame(lab[idx,c("peak_id","chrom","a","b","SYMBOL","Fold","FDR")],
                           primary[idx,c("log2FC","padj")],release=published[idx],recount=measured[idx])
print(head(differences))
write_precise(differences,file.path(scale_tables,"peak_disagreements.tsv.gz"))
good <- is.finite(primary$log2FC)
summary <- data.frame(n=sum(good),pearson=cor(primary$log2FC[good],(lab$Conc_mut-lab$Conc_ctrl)[good]),
         spearman=cor(-log10(primary$pvalue),-log10(lab$p.value),method="spearman"),
         discordant=length(idx),opposite=sum(published!=measured & published!="NS" & measured!="NS"))
print(summary)
write_precise(summary,file.path(scale_tables,"model_agreement.tsv"))

# 2. Restore the count outside the union rather than subtracting
# summed assignments. For the track multiplier separately remove
# the original decimal-parser step. Compare identities, dispersion,
# effects and q values even where call counts agree.
models <- list(outside="background",percentile_full="percentile")
changes <- positions <- list()
for (new in names(models)) {
  old <- models[[new]]
  first <- get_fit(old)
  second <- get_fit(new)
  a <- state(first$padj,first$log2FC)
  b <- state(second$padj,second$log2FC)
  ok <- is.finite(first$log2FC) & is.finite(second$log2FC)
  changed <- which(a!=b | (ok & sign(first$log2FC)!=sign(second$log2FC)))
  positions[[new]] <- data.frame(analysis=rep(new,length(changed)),lab[changed,c("peak_id","chrom","a","b")],
      before=first$log2FC[changed],after=second$log2FC[changed],q_before=first$padj[changed],q_after=second$padj[changed],
      initial=a[changed],updated=b[changed])
  disp <- function(scale) read_scale(paste0("models/fall2025__",scale,"__cond.rds"))$dispersion
  changes[[new]] <- data.frame(original=old,updated=new,n=sum(ok),changed_state=sum(a!=b),
      changed_sign=sum(sign(first$log2FC[ok])!=sign(second$log2FC[ok])),
      max_log2_change=max(abs(first$log2FC[ok]-second$log2FC[ok])),
      max_q_change=max(abs(first$padj-second$padj)),
      max_dispersion_change=max(abs(disp(old)-disp(new)),na.rm=TRUE))
}
print(do.call(rbind,changes))
write_precise(do.call(rbind,changes),file.path(scale_tables,"scale_switches.tsv"))
write_precise(do.call(rbind,positions),file.path(scale_tables,"scale_sensitive_regions.tsv.gz"))
cat("Saved assignment changes and assay agreement in",scale_tables,"\n")
