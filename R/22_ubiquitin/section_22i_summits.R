# 22_ubiquitin/section_22i_summits.R
# Is the adult change concentrated at the accessible center or its flanks?
# Unit: the nearest ATAC control center assigned to each fragment midpoint.
# Inputs: 22d adult H2AK119ub and H3K27ac counts in 25 bp bins (±3 kb).
# Outputs: temporal/summit_profiles.tsv.gz, zone and length sensitivities,
# figures/summit_profiles.pdf.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22i_summits.R

library(data.table)
library(ggplot2)
setDTthreads(1L)
source("shared/precision.R")
out <- "22_ubiquitin/tables"
temporal <- file.path(out,"temporal")
fig <- "22_ubiquitin/figures"
dir.create(fig,showWarnings=FALSE)
meta <- fread(file.path(temporal,"libraries.tsv"))[age=="adult"]

# 22i.1  Recover one nearest-interval profile per adult library ----
# The midpoint is assigned to one control ATAC region center, using the
# leftmost center in a tie. Only distances strictly within 3 kb contribute.
# The denominator is all readable autosomal fragments of this preparation.
measurements <- rbindlist(lapply(seq_len(nrow(meta)),function(i) {
  x <- readRDS(file.path(out,"counts",paste0(meta$name[i],".rds")))
  stopifnot(meta$readable_total[i]==x$counts$readable_total)
  cbind(meta[i,.(name,mark,genotype,date,readable_total)],x$profile)
}))
measurements[, per_M_readable:=historical/readable_total*1e6]
measurements[, alternative:=stated/readable_total*1e6]
write_precise(measurements[,.(name,mark,genotype,date,len,pos,per_M_readable)],
              file.path(temporal,"summit_profiles.tsv.gz"))
# The original code uses 120–249 and 250–1999 bp. Its description used
# 120–250 and >250 bp. Retain both choices without equating the classes.
measurements[, zone:=fcase(abs(pos)<150,"center",abs(pos)<1000,"flank",
                            abs(pos)<2000,"mid",default="far")]

# 22i.2  Preserve collection blocks and the order of the log transform ----
# First sum bins for a library, then take log2 of the genotype mean within
# a date. The spread among dates is a sensitivity range.
summarize_zones <- function(column) {
  grouped <- measurements[, .(value=sum(get(column))),by=.(mark,len,zone,name,genotype,date)]
  date <- grouped[,.(effect=log2(mean(value[genotype=="mut"]))-
                           log2(mean(value[genotype=="ctrl"]))),by=.(mark,len,zone,date)]
  average <- date[is.finite(effect),.(log2_mut_ctrl_mean=mean(effect),min=min(effect),max=max(effect),
                                      n_dates=.N),by=.(mark,len,zone)]
  by_gt <- grouped[,.(ctrl_per_M=mean(value[genotype=="ctrl"]),
                      mut_per_M=mean(value[genotype=="mut"])),by=.(mark,len,zone)]
  list(summary=merge(average,by_gt,by=c("mark","len","zone")),date=date)
}
original <- summarize_zones("per_M_readable")
alternative <- summarize_zones("alternative")
print(original$summary[mark=="ub" & zone %in% c("center","mid")])
write_precise(original$summary,file.path(temporal,"summit_zone_effects.tsv"))
write_precise(original$date,file.path(temporal,"summit_date_effects.tsv"))
difference <- merge(original$summary,alternative$summary,by=c("mark","len","zone"),suffixes=c("_code","_text"))
difference[, change:=log2_mut_ctrl_mean_text-log2_mut_ctrl_mean_code]
print(difference[,.(largest_shift=max(abs(change))),by=.(mark,len)])
write_precise(difference,file.path(temporal,"summit_length_sensitivity.tsv"))

# 22i.3  Plot the profile before testing the class interpretation ----
# The curves show mean normalized profiles. An offset peak in a longer
# fragment class is compatible with signal over nucleosomal flanks.
curves <- measurements[,.(mean_profile=mean(per_M_readable)),by=.(mark,genotype,len,pos)]
write_precise(curves,file.path(temporal,"summit_plot.tsv"))
curves[,len:=factor(len,levels=c("sub","mono","long"),labels=c("<120 bp","120–249 bp","250–1,999 bp"))]
curves[,mark:=factor(mark,levels=c("ub","ac"),labels=c("H2AK119ub","H3K27ac"))]
plot <- ggplot(curves,aes(pos/1000,mean_profile,colour=genotype)) +
  geom_vline(xintercept=0,linetype=3,colour="grey45") +
  geom_line(linewidth=.75) + facet_grid(mark~len,scales="free_y") +
  scale_colour_manual(values=c(ctrl="#286487",mut="#ad5438"),labels=c("Control","Mutant"),name=NULL) +
  labs(title="Histone fragment midpoints around control ATAC centers",
       subtitle="Mean adult profiles across libraries, separated by fragment length",
       y="Midpoints per 25 bp bin per million readable fragments",x="Distance to nearest center (kb)") +
  theme_minimal(base_size=11) + theme(legend.position="bottom",panel.grid.minor=element_blank(),
                                     strip.text=element_text(face="bold"))
ggsave(file.path(fig,"summit_profiles.pdf"),plot,width=10.3,height=6.2,device=cairo_pdf)
cat("Saved profiles, sensitivity and figure under",temporal,"and",fig,"\n")
