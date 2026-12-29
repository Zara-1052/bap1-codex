# 65_gst_runs/section_65gd09_release_figure.R
# How much does matching the gene populations change the February-to-August contrast?
# Unit    An odds ratio on all genes in a release or on the same gene set across releases.
# Inputs  65gd04, 05 and 06. Assigned and local populations are distinct.
# Outputs 65_gst_runs/figures/{release_odds.tsv,release_odds.pdf},
#         tables/gene_releases/{common_gene_counts.tsv,release_changes.tsv}.
# From research/R in cleave run
# Rscript 65_gst_runs/section_65gd09_release_figure.R

suppressPackageStartupMessages(library(ggplot2))
source("65_gst_runs/gene_releases.R")
joint <- release_table("pairwise.tsv")
shared <- release_table("shared_only.tsv")
members <- release_table("joint_membership.tsv.gz")
local <- release_table("local_estimates.tsv")
direct <- release_table("local_members.tsv.gz")
folder <- "65_gst_runs/figures"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)

# 1. Counting all August measurements as retained February genes
# overlooks August-only symbols. Match both releases explicitly.
sizes <- function(label,feb,aug) {
  data.frame(label,february=sum(feb),august=sum(aug),both=sum(feb & aug),
        february_only=sum(feb & !aug),august_only=sum(aug & !feb),
        fraction_from_feb=sum(feb & aug)/sum(feb))
}
populations <- rbind(sizes("assigned",members$feb,members$aug),
                     sizes("local",direct$measured_feb,direct$measured_aug))
print(populations)
write_precise(populations,file.path(releases_dir,"common_gene_counts.tsv"))

# 2. Start with the same archival DNA calls, using the FDR of the
# nearest assigned peak, then any assigned gain. Print both directions
# of the restriction. A confidence interval crossing one remains visible.
display_order <- c("February, all","February, shared","August, shared","August, all")
source <- rbind(subset(joint,label=="H1"),subset(shared,label=="February"),
                subset(shared,label=="August"),subset(joint,label=="H5"))
assigned <- function(term,panel) {
   d <- source[source$comparison==term,]
   data.frame(panel,population=display_order,odds=d$OR,lo=d$CI_lo,hi=d$CI_hi,
        n=d$n,gain_joint=d$a_and_b,gain_n=d$a_and_b+d$a_only,
        rest_joint=d$b_only,rest_n=d$b_only+d$neither,interval="Fisher")
}
nearest <- assigned("GST nearest gain x CG coordinated","A   Nearest assigned peak")
any_gain <- assigned("Any GST gain x CG coordinated","B   Any assigned gain")
print(nearest)

# 3. The local definitions use the restored count-model calls and
# chromosome omission intervals. Matching the universe precedes the
# additional restriction to strata with common support.
position <- c("feb_lab","feb_lab_restricted_to_aug_local","aug_restricted_to_feb_local","aug")
local_or <- function(method,panel) {
  d <- local[local$method==method,]
  d <- d[match(position,d$table),]
  data.frame(panel,population=display_order,odds=d$odds,lo=d$odds_low,hi=d$odds_high,
     n=d$gain_n+d$rest_n,gain_joint=d$gain_joint,gain_n=d$gain_n,
     rest_joint=d$rest_joint,rest_n=d$rest_n,interval="Chromosome")
}
all_local <- local_or("all","C   Any local gain")
balanced <- local_or("n_local_clean+width_bp+corrected_sites","D   Local, opportunity balanced")
values <- rbind(nearest,any_gain,all_local,balanced)
values$excludes_one <- values$lo>1 | values$hi<1
values$release <- ifelse(startsWith(values$population,"February"),"February","August")
values$population <- factor(values$population,rev(display_order))
write_precise(values,file.path(folder,"release_odds.tsv"))
# These successive differences add up on the log scale. The partition
# depends on the order of restriction, so it is a diagnostic only.
parts <- do.call(rbind,lapply(split(values,values$panel),function(x) {
  y <- log(x$odds)
  data.frame(panel=x$panel[1],OR_drop_pct=100*(1-x$odds[4]/x$odds[1]),
       log_OR_drop_pct=100*(1-y[4]/y[1]),first_restriction=(y[1]-y[2])/(y[1]-y[4]),
       common_only=(y[2]-y[3])/(y[1]-y[4]),august_extra=(y[3]-y[4])/(y[1]-y[4]))
}))
print(parts)
write_precise(parts,file.path(releases_dir,"release_changes.tsv"))

# 4. All four rows in each panel use their own eligible denominator.
# An open point identifies a 95% interval that includes one.
plot <- ggplot(values,aes(odds,population,colour=release))+
  geom_vline(xintercept=1,colour="#7A98A3",linetype=2)+
  geom_errorbar(aes(xmin=lo,xmax=hi),width=.14,orientation="y")+
  geom_point(aes(shape=excludes_one),size=2.8)+
  geom_text(aes(x=3.75,label=sprintf("%.2f",odds)),hjust=1,size=3.4)+
  scale_colour_manual(values=c(February="#146F77",August="#A75230"),guide="none")+
  scale_shape_manual(values=c("FALSE"=1,"TRUE"=16),guide="none")+
  scale_x_log10(limits=c(.8,3.9),breaks=c(1,1.5,2,2.5,3))+
  facet_wrap(~panel,ncol=2)+
  labs(title="The GST association weakens on the smaller August gene set",
       subtitle=sprintf("Shared rows restrict both releases to %s assigned genes or %s local genes before balancing.",
            format(populations$both[1],big.mark=","),format(populations$both[2],big.mark=",")),
       x="Odds ratio for joint DNA calls",y=NULL,
       caption=paste("A and B use archival DNA calls and Fisher intervals. C and D use restored count models and chromosome intervals.",
            "\nAn open circle marks a 95% interval that includes one. D then balances local peak count, width and measured CpGs."))+
  theme_minimal(base_size=11)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
       axis.text=element_text(colour="#193244"),strip.text=element_text(face="bold",hjust=0),
       plot.title=element_text(face="bold",size=15),plot.caption=element_text(hjust=0,size=9),
       plot.margin=margin(12,14,12,14))
ggsave(file.path(folder,"release_odds.pdf"),plot,width=10.4,height=6.5,device=cairo_pdf)
cat("Saved all 16 comparisons and their figure in",folder,"\n")
