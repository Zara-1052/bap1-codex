# 65_gst_runs/section_65gb05_measured_calls.R
# Is the shift toward losses explained by the February peaks excluded in August?
# Unit    An autosomal age-matched region in either release.
# Inputs  65gb01 corrected centers and 65gb02–03 states and overlap table.
# Outputs 65_gst_runs/tables/ adult_stacked.tsv, centered_calls.tsv, single_call_signs.tsv,
#         and 65_gst_runs/figures/adult_calls.pdf.
# From research/R in mariner_env run
# Rscript 65_gst_runs/section_65gb05_measured_calls.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2)})
source("65_gst_runs/input_tables.R")
figures <- Sys.getenv("GST_RUN_FIGURES","65_gst_runs/figures")
dir.create(figures,showWarnings=FALSE,recursive=TRUE)
x <- read_gst("adult_overlap.rds")
states <- read_gst("run_overlap_states.tsv")
a <- read_gst("overlap_status.tsv.gz")
excluded <- read_gst("center_discrepancies.tsv.gz")

# 1. The corrected center check concerns the origin of February
# windows. Their reported changes are still available for comparison.
changed <- excluded %>% filter(samples=="all14",minOverlap==2) %>%
    left_join(x$feb %>% dplyr::select(id,Fold,FDR,call),by=c("feb_id"="id"),relationship="one-to-one") %>%
    mutate(autosomal=seqnames %in% autosomes,overlaps_aug=ifelse(autosomal,feb_id %in% x$pairs$feb_id,NA))
print(with(changed,table(autosomal,call,useNA="ifany")))
write_precise(changed,file.path(run_tables,"centered_calls.tsv"))

# 2. A sign disagreement somewhere among all regions with at least
# one call can arise if only one run is significant. Require a call
# in both runs before claiming a reversal of significant changes.
joint <- a %>% filter(n_feb>0) %>%
  mutate(aug_sig=aug_call!=0,feb_sig=feb_up+feb_down>0,
         disagreement=sign(aug_Fold)!=sign(feb_fold_minfdr))
either <- joint %>% filter(aug_sig | feb_sig)
different <- either %>% filter(disagreement)
print(with(either,table(aug_sig,feb_sig,disagreement)))
write_precise(different,file.path(run_tables,"single_call_signs.tsv"))

# 3. The direction of comparison matters. The first pair of bars
# starts with February calls. The second starts with August calls.
# Show a distinct fraction for regions tested in just one table.
data <- states %>% filter(set=="autosomes",group %in% c("Feb up","Feb down","Aug up","Aug down")) %>%
  mutate(release=ifelse(direction=="Feb->Aug","February windows","August peaks"),
      direction=ifelse(endsWith(group,"up"),"Gain","Loss"),
      discordant=called_opposite+coalesce(called_mixed,0)) %>%
  dplyr::select(release,direction,n,called_same,tested_not_called,not_tested,discordant) %>%
  tidyr::pivot_longer(c(called_same,tested_not_called,not_tested,discordant),names_to="state",values_to="count") %>%
  mutate(proportion=count/n)
stopifnot(all(data %>% group_by(release,direction) %>% summarise(valid=sum(count)==first(n),.groups="drop") %>% pull(valid)))
write_precise(data,file.path(run_tables,"adult_stacked.tsv"))
colors <- c(called_same="#246467",tested_not_called="#EAAC58",not_tested="#C9D0D7",discordant="#9B4350")
display <- data %>% mutate(state=factor(state,levels=names(colors)),
      release=factor(release,levels=c("February windows","August peaks")),
      bar=paste0(direction,"   n = ",format(n,big.mark=",",trim=TRUE))) %>%
  group_by(release,direction) %>% arrange(state,.by_group=TRUE) %>%
  mutate(label_x=cumsum(proportion)-proportion/2) %>% ungroup()
figure <- ggplot(display,aes(x=proportion,y=bar,fill=state,group=state))+
  geom_col(position=position_stack(reverse=TRUE),width=.62)+
  geom_text(aes(x=label_x,label=ifelse(proportion>=.10,sprintf("%.1f%%",100*proportion),""),
                color=ifelse(state=="called_same","white","#1C2832")),
            size=3.5)+
  facet_wrap(~release,ncol=1,scales="free_y")+
  scale_fill_manual(values=colors,breaks=names(colors)[1:3],
              labels=c("Same direction","Tested, no call","No overlapping test"))+
  scale_color_identity()+scale_x_continuous(breaks=seq(0,1,.25),labels=scales::label_percent(),
           expand=expansion(mult=c(0,.03)))+
  labs(title="How often does the other GST table agree?",
       subtitle="Mutant versus control, 14 adult libraries, autosomal regions called at FDR < 0.05",
       x="Share of calls in the named table",y=NULL,fill="Other table",
       caption="No opposite-sign or mixed calls. Each row uses its own denominator.")+
  theme_minimal(base_size=11)+theme(legend.position="bottom",panel.grid.major.y=element_blank(),
       strip.text=element_text(face="bold",hjust=0),plot.title.position="plot",plot.margin=margin(10,14,8,10))
ggsave(file.path(figures,"adult_calls.pdf"),figure,width=8,height=5.3,device=cairo_pdf)
cat(nrow(different),"different signs among",nrow(either),"regions called in either table\n")
cat("Saved adult call tables and",file.path(figures,"adult_calls.pdf"),"\n")
