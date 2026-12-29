# 46_ring_dna/section_46t_dual_gains.R
# At sites gaining H2AK119ub and RING1B, what separates opposite DNA responses?
# Unit: pool means, individual 401 bp summits and matched genomic contrasts.
# Inputs: 46n risks, 46o interaction and site values, 46s matched effects.
# Outputs: 46_ring_dna/figures/dual_gains.pdf and tables/dual_*.tsv
# Working directory: research/R
# Rscript 46_ring_dna/section_46t_dual_gains.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
figures <- "46_ring_dna/figures"
dir.create(figures,showWarnings=FALSE)
data.table::setDTthreads(1L)
load_table <- function(name) data.table::fread(file.path(tables,paste0(name,".tsv.gz")),
                                          check.names=FALSE,data.table=FALSE,na.strings="NA")
study <- load_table("group_interaction") %>%
  filter(panel=="ub",region=="core",spec=="main",metric=="mean")
summits <- load_table("group_summits") %>% filter(panel=="ub")
risks <- load_table("activity_risks") %>% filter(panel=="ub",category=="group",sensitivity=="all",
   activity %in% c("control_ac","no_control_ac"),event %in% c("total_down_both5","total_up_both5"),
   ring %in% c("gain","other"))
pools <- dna_pools()
groups <- c("both_active","both_other","ub_active","ub_other")
sizes <- as.integer(table(factor(summits$group,levels=groups)))
stopifnot(nrow(study)==27L,nrow(risks)==8L,all(sizes>0))
palette <- c("Ac peak"="#ae520d","No Ac peak"="#215f90")
ink <- "#1b293a"
style <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),plot.title=element_text(
  size=11.5,colour=ink,face="bold"),axis.title=element_text(size=10),legend.position="bottom",
  legend.title=element_blank(),legend.margin=margin(0,0,0,0),plot.margin=margin(7,12,7,7))

# 1. Draw two means for every pool. Their difference compares different
# sites within one pool. A line joins that pool's measurements only.
level <- study %>% filter(mark=="total")
extract <- function(name) as.numeric(level[level$group==name,pools$sample_id])
active <- extract("both_active")
other <- extract("both_other")
stopifnot(max(abs(active-other-extract("ac_gap_both")))<1e-6)
pool_position <- rep(1:4,each=4)
pair <- data.frame(sample=pools$sample_id,position=pool_position,active,other,
                   offset=rep(seq(-.0435,.0435,length.out=4),4))
points <- bind_rows(mutate(pair,activity="Ac peak",x=position-.15+offset,value=active),
                    mutate(pair,activity="No Ac peak",x=position+.15+offset,value=other))
centers <- points %>% group_by(position,activity) %>% summarise(mean=mean(value),x=mean(x),.groups="drop")
gap <- pair %>% group_by(position) %>% summarise(delta=mean(active-other),.groups="drop")
print(gap)
write_precise(points,file.path(tables,"dual_levels.tsv"))
write_precise(centers,file.path(tables,"dual_means.tsv"))
write_precise(gap,file.path(tables,"dual_gap.tsv"))
a <- ggplot(points,aes(x,value,colour=activity)) +
  geom_vline(xintercept=2.5,colour="#c7ced4") +
  geom_line(aes(group=sample),colour="#a4b0ba",linewidth=.35) +
  geom_segment(data=centers,aes(x=x-.061,xend=x+.061,y=mean,yend=mean),linewidth=1.2) +
  geom_point(size=2.1) +
  geom_text(data=gap,aes(x=position,y=43,label=sprintf("%+.1f",delta)),inherit.aes=FALSE,
            size=3.4,fontface="bold",colour=ink) +
  scale_x_continuous(breaks=1:4,labels=c("P12 control","P12 mutant","Adult control","Adult mutant"),
                     limits=c(.5,4.5),expand=c(0,0)) +
  scale_y_continuous(limits=c(0,45),expand=c(0,0)) +
  scale_colour_manual(values=palette,labels=paste0(names(palette)," (",sizes[1:2],")")) +
  labs(title="A   The gap at dual gains narrows in adult mutants",x=NULL,y="Modified CG (%)") + style

# 2. Contrast each chemical form and the inclusive total in the same
# four sets. The bars describe leave-one-chromosome variation.
arms <- study %>% filter(group %in% groups) %>%
  transmute(group,mark,x=match(group,groups)+(match(mark,c("mc","hmc","total"))-2)*.22,
            adult,lo=adult_chr_lo,hi=adult_chr_hi)
write_precise(arms,file.path(tables,"dual_chemistry.tsv"))
b <- ggplot(arms,aes(x,adult,colour=mark)) +
  geom_hline(yintercept=0,colour="#8597a7",linetype=2)+geom_vline(xintercept=2.5,colour="#c7ced4") +
  geom_linerange(aes(ymin=lo,ymax=hi),linewidth=.75)+geom_point(size=2.7) +
  scale_x_continuous(breaks=1:4,labels=c("Both gain\nAc peak","Both gain\nNo Ac peak",
                              "Ub alone\nAc peak","Ub alone\nNo Ac peak")) +
  coord_cartesian(xlim=c(.48,4.53),ylim=c(-8,14.8),expand=FALSE) +
  scale_colour_manual(values=c(mc="#7a4da1",hmc="#007b69",total="#283243"),
                      breaks=c("mc","hmc","total"),labels=c("5mCG","5hmCG","Total")) +
  labs(title="B   Most of the difference is in 5mCG",x=NULL,y="Adult mutant − control (points)") + style

# 3. Keep every summit, including ties and the tails outside the plot.
# The step increases after each sorted value. Inspect the full set in dual_ecdf.tsv.
curve <- function(name) {
  x <- filter(summits,group==name)
  v <- x$total_adult_mut-x$total_adult_ctrl
  j <- order(v)
  data.frame(group=name,activity=names(palette)[match(name,groups)],row=c(NA,x$row[j],NA),
             shift=c(-100,v[j],100),share=100*c(0,seq_along(j)/length(j),1))
}
distribution <- bind_rows(lapply(groups[1:2],curve))
write_precise(distribution,file.path(tables,"dual_ecdf.tsv"))
write_precise(risks,file.path(tables,"dual_risks.tsv"))
c_plot <- ggplot(distribution,aes(shift,share,colour=activity)) +
  geom_hline(yintercept=50,linetype=3,colour="#8597a7")+
  geom_vline(xintercept=0,linetype=2,colour="#8597a7")+
  geom_step(direction="hv",linewidth=.82)+scale_colour_manual(values=palette)+
  coord_cartesian(xlim=c(-55,55),ylim=c(0,102),expand=FALSE)+
  labs(title="C   Individual responses vary within each group",x="Adult change in modified CG (points)",
       y="Cumulative share of summits (%)") + style

# 4. Match across all tested writer peaks within the H2AK119ub gains.
# Adjusting for other responses is descriptive and can condition on mediators.
models <- c("unweighted","DNA","ub","initial_DNA","joint")
comparison <- load_table("paired_weights") %>% filter(panel=="ub",outcome=="core_adult_total_d",
  comparison=="all_ring",model %in% models) %>%
  mutate(y=1L-match(model,models)) %>% arrange(desc(y))
write_precise(comparison,file.path(tables,"dual_adjusted.tsv"))
d <- ggplot(comparison,aes(estimate,y)) + geom_vline(xintercept=0,linetype=2,colour="#8597a7") +
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.7,colour=ink)+geom_point(size=2.7,colour=ink)+
  geom_text(aes(x=.3,label=sprintf("%.2f",estimate)),hjust=0,size=3.4,colour=ink) +
  scale_y_continuous(breaks=0:-4,labels=c("Unadjusted","Control DNA","Ub and context",
     "Starting states","Add other changes")) +
  scale_x_continuous(breaks=c(-6,-4,-2,0)) +
  coord_cartesian(xlim=c(-7.5,1.45),ylim=c(-4.55,.55),expand=FALSE)+
  labs(title="D   The RING1B contrast after matching",x="Extra shift with RING1B gain (points)",y=NULL) + style

# The five-point events require both adult batches to cross that threshold.
event_counts <- function(name) {
  df <- risks %>% filter(ring=="gain",event==name)
  i <- match(c("control_ac","no_control_ac"),df$activity)
  stopifnot(all(df$n[i]==sizes[1:2]))
  paste(paste(df$n_event[i],df$n[i],sep="/"),collapse=" and ")
}
caption <- paste0("Ac denotes an adult control H3K27ac peak. Lines join the same DNA pool. Numbers in A give the active minus other gap in points.\n",
  "Ub alone denotes tested RING1B peaks below the differential cutoff. B and D use 95% chromosome intervals. D compares ",
  sum(sizes[1:2])," dual gains with ",format(sum(sizes[3:4]),big.mark=",")," below cutoff.\n",
  "Both adult batches gained over five points at ",event_counts("total_up_both5")," sites, and lost over five at ",
  event_counts("total_down_both5")," sites, respectively.")
combined <- ((a | b)/(c_plot | d)) +
  plot_annotation(title="At dual H2AK119ub and RING1B gains, control activity separates opposite DNA responses",
    subtitle="Mouse cerebellum    /    adult H2AK119ub gain summits    /    401 bp    /    four DNA pools per genotype and stage",
    caption=caption,theme=theme(plot.title=element_text(size=15,face="bold",colour=ink),
      plot.subtitle=element_text(size=10.5,colour="#526678"),
      plot.caption=element_text(size=9.2,colour=ink,hjust=0,lineheight=1.25)))
ggsave(file.path(figures,"dual_gains.pdf"),combined,width=12,height=8.5,device=cairo_pdf)
cat(caption,"\nSaved dual_gains.pdf in",figures,"\n")
