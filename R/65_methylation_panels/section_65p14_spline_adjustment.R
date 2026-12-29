# 65_methylation_panels/section_65p14_spline_adjustment.R
# Do the conclusions from peak-count or strength strata survive smooth adjustment?
# Unit    One GST peak, or one assigned gene, compared against its uncalled group.
# Inputs  65p05 peaks and 65p13 assigned-gene table in the 65p06b verification order.
# Outputs 65_methylation_panels/tables/ spline_attempts.tsv, spline_paths.rds
#         and spline_support.tsv. Failed fits are diagnostics only.
# From research/R run
# Rscript 65_methylation_panels/section_65p14_spline_adjustment.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/logit_iterations.R")
g <- read_panel_file("gst_states.rds")
genes <- read_panel_file("assigned_gene_links.tsv.gz")
raw <- read_panel_file("quadrant_members.rds")$ordered_mc
loss <- g$mecp2_class=="MeCP2 Down"
keep <- loss | g$mecp2_class=="Not Significant"

# 1. The independent calculation sorted the assayed DMR records by q
# before discarding repeated symbols. Keep that order to trace each
# model row. The assigned peak count enters as log(number of peaks).
first <- raw[order(raw$q,method="radix"),]
first <- first[!duplicated(first$gene),]
idx <- match(first$gene,genes$gene)
u <- genes[idx[!is.na(idx)],]
stopifnot(nrow(u)==nrow(genes))
nearest <- u$GST_nearest_direction
any_status <- u$GST_any_direction

# 2. The pooled or control-only concentration can itself depend on
# a called difference. Each failed fit remains separate from the
# estimable peak-count adjustment and the count-based results in 65p12.
peak_pc <- g$pc_broad[keep]
peak_response <- as.integer(loss[keep])
peak_index <- which(keep)-1L
fits <- support <- list()
record <- function(name,x,y,index,limit) {
  fit <- logit_attempt(x,y,limit)
  bounds <- exp(fit$CI[2,])
  status <- data.frame(name,n=length(y),losses=sum(y),limit,iterations=fit$iter[1],
       converged=as.logical(fit$iter[2]),OR=exp(fit$coef[2]),low=bounds[1],high=bounds[2],
       max_last_step=fit$last_step,condition=fit$condition)
  print(status)
  list(summary=status,coef=fit$coef,CI=fit$CI,index=index,path=fit$path,
       probability=fit$fitted,iterations=fit$iter)
}
simple <- state_design(peak_pc)
fits$m0 <- record("m0",simple,peak_response,peak_index,35L)
concentration <- state_design(peak_pc,g$Conc[keep],6L)
fits$m1 <- record("m1",concentration,peak_response,peak_index,35L)
fits$peak0 <- record("peak0",simple,peak_response,peak_index,200L)
control <- state_design(peak_pc,g$Conc_ctrl[keep],6L)
fits$peak1 <- record("peak1",control,peak_response,peak_index,200L)
fits$peak2 <- record("peak2",concentration,peak_response,peak_index,200L)

# 3. At low concentration a small number of calls can leave a spline
# tail poorly determined. Show the actual support on each knot interval.
knot_support <- function(z,label) {
  breaks <- quantile(z,0:4/4)
  tibble(field=label,y=peak_response,stratum=cut(z,breaks,include.lowest=TRUE,labels=FALSE),
         value=z,pc=peak_pc) %>% group_by(field,stratum) %>%
    summarise(n=n(),low=min(value),high=max(value),loss=sum(y),marked_loss=sum(pc & y==1),
      marked=sum(pc),.groups="drop")
}
support <- bind_rows(knot_support(g$Conc[keep],"Conc"),knot_support(g$Conc_ctrl[keep],"Conc_ctrl"))
print(support)
write_precise(support,file.path(panel_dir,"spline_support.tsv"))

# 4. At the gene level, compare a nearest loss or any loss with a
# below-threshold assignment under that same definition.
compare_genes <- function(name,case,comp) {
  use <- case | comp
  x <- state_design(u$pc_broad[use],log(u$mecp2_n_peaks[use]),4L)
  record(name,x,as.integer(case[use]),which(use)-1L,200L)
}
fits$gene0 <- compare_genes("gene0",nearest=="loss",nearest=="below_threshold")
fits$gene1 <- compare_genes("gene1",any_status %in% c("loss_only","both"),any_status=="below_threshold")
attempts <- bind_rows(lapply(fits,function(fit) fit$summary))
write_precise(attempts,file.path(panel_dir,"spline_attempts.tsv"))
saveRDS(list(fits=fits,gene_order=u$gene),file.path(panel_dir,"spline_paths.rds"))
cat("Saved",sum(!attempts$converged),"failed and",sum(attempts$converged),
    "converged fits separately in",panel_dir,"\n")
