# 97_rna_discussion/section_97r12_meeting_tables.R
# Which precision, unit and population should accompany each meeting claim?
# Unit    One reported measurement, interval or sample count.
# Inputs  97r01–11, with the earlier 96mc02 fixed-width sensitivity.
# Outputs 97_rna_discussion/tables/meeting_{long,cac,gst,tet,rna,notes}.tsv.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r12_meeting_tables.R

source("shared/precision.R")
out <- "97_rna_discussion/tables"
read <- function(stem) read.delim(file.path(out,paste0(stem,".tsv")))
integer_label <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
signed <- function(x,digits) sub("-","−",sprintf("%+.*f",digits,x),fixed=TRUE)
bounds <- function(lo,hi,digits) paste(signed(lo,digits),"to",signed(hi,digits))
notes <- list()

# 1. Current slide 15 and earlier slide 21. Preserve measurement scale.
# The sample interval concerns the biological libraries, conditional on
# fixed gene weights. A small estimate alone cannot establish equivalence.
long <- read("long_contrasts")
digits <- ifelse(long$units=="points",2L,3L)
shown <- data.frame(readout=long$readout,
   difference=paste(signed(long$estimate,digits),ifelse(long$units=="points","points","log₂")),
   sample_interval=bounds(long$lo,long$hi,digits))
print(shown)
write_precise(shown,file.path(out,"meeting_long.tsv"))
notes$long <- with(long,c(Brd4=n1[1],Etv1=n0[1],Brd4_effective=ess1[1],Etv1_effective=ess0[1],
   features=n_features[1],RNA=n_ctrl[metric=="exons"],H3K27ac=n_ctrl[metric=="ac"],
   H2AK119ub=n_ctrl[metric=="ub"],DNA=n_ctrl[metric=="mc"]))

# 2. Current slide 17 and earlier slide 23. In the CAC note the
# numerical example calls every peak 401 bp. Show the exact-width
# sensitivity next to the counts at all submitted widths.
d <- read("cac_directions")
w <- read.delim("96_matched_centers/tables/probe_width.tsv")
fields <- c("subset","group","n_with_sites","n_increase","n_decrease","n_within")
display <- rbind(d[fields],w[w$subset=="exact401",fields])
display$increase_percent <- sprintf("%.1f%%",100*display$n_increase/display$n_with_sites)
display$decrease_percent <- sprintf("%.1f%%",100*display$n_decrease/display$n_with_sites)
print(display)
write_precise(display,file.path(out,"meeting_cac.tsv"))
predict <- subset(read("gst_score_change"),population=="clean")
shift <- subset(read("neighbor_shifts"),level=="difference")
notes$cac <- c(prediction_windows=predict$n,before_R2=predict$base_R2,after_R2=predict$CAC_R2,
               R2_ratio=predict$ratio,neighbor_percent=shift$change_percent)

# 3. Current slide 18 and earlier slide 31. The original row is shown
# solely to quantify the effect of the incomplete assignment. The nearest
# row retains the legacy DNA model. The local row uses eight pools.
gst <- subset(read("gst_odds"),slide)
labels <- function(n,total) paste(integer_label(n),"/",integer_label(total))
shown <- data.frame(gene_definition=gst$definition,
                    gain=labels(gst$gain_hits,gst$gains),other=labels(gst$other_hits,gst$others),
                    odds=sprintf("%.2f",gst$odds),lower=sprintf("%.2f",gst$lo),upper=sprintf("%.2f",gst$hi))
print(shown)
write_precise(shown,file.path(out,"meeting_gst.tsv"))
pools <- read("gst_pool_effects")
notes$gst <- c(measured_symbols=sum(gst$gains[gst$definition=="nearest"]+gst$others[gst$definition=="nearest"]),
               local_genes=sum(gst$gains[gst$definition=="local"]+gst$others[gst$definition=="local"]),
               pools=length(unique(c(pools$control,pools$mutant))))

# 4. Current slide 19 and earlier slide 34. Use gene symbols for the
# aggregated estimates. The Wald interval is unadjusted. The workbook
# BH value refers to its full visible test family.
tet <- subset(read("tet_genes"),gene_symbol %in% c("Tet1","Tet2","Tet3"))
samples <- read("tet_strata")
loss <- read("tko_counts")
shown <- data.frame(Gene=tet$gene_symbol,workbook=signed(tet$workbook_lfc,3L),
    BH=sprintf("%.3f",tet$workbook_q),refit=signed(tet$refit_lfc,3L),
    interval=bounds(tet$refit_lo,tet$refit_hi,3L))
print(shown)
write_precise(shown,file.path(out,"meeting_tet.tsv"))
notes$tet <- c(adult_samples=nrow(samples),per_group=sum(samples$condition=="ctrl"),
               youngest=min(samples$age_days),oldest=max(samples$age_days),
               positive_H=loss$positive_signal,complete_labels=loss$apparent_losses)

# 5. Current slide 30 and earlier slide 35. The row that filters the
# estimate by 1.5-fold also requires q < .05. Its null differs from that
# of the last row, which directly tests the magnitude threshold.
summary <- subset(read("rna_summary"),route=="retained")
tests <- c("q_only","q_and_1.5_fold","test_1.5_fold")
summary <- summary[order(match(summary$scope,c("standard","common")),match(summary$criterion,tests)),]
print(summary)
write_precise(summary,file.path(out,"meeting_rna.tsv"))
counts <- subset(read("rna_counts"),route=="retained" & scope=="common")
stopifnot(length(unique(counts$denominator))==1L)
notes$rna <- c(n_common=unique(counts$denominator),adult_subsets=sum(startsWith(counts$id,"adult_") &
              counts$criterion=="q_only"),young_per_group=unique(counts$per_group[counts$id=="early"]),
              adult_per_group=unique(counts$per_group[counts$id=="adult"]))
support <- do.call(rbind,lapply(names(notes),function(topic)
    data.frame(topic,quantity=names(notes[[topic]]),value=unname(notes[[topic]]))))
write_precise(support,file.path(out,"meeting_notes.tsv"))
cat("Saved five display tables and",nrow(support),"supporting values in",out,"\n")
