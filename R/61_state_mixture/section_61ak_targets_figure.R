# 61_state_mixture/section_61ak_targets_figure.R
# Can the same earlier-state substitution explain the three adult accessibility shifts?
# Unit    A laboratory preparation, weighted contrast, replacement fraction or projected covariance.
# Inputs  Saved tables from 61e, 61n, 61p and 61r.
# Outputs 61_state_mixture/figures/targets.pdf and .png, four tables under tables/figure_*.
# From research/R in cleave run   Rscript 61_state_mixture/section_61ak_targets_figure.R

suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/figure_labels.R")
out <- "61_state_mixture/tables"
figures <- "61_state_mixture/figures"
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
read <- function(name) read.delim(file.path(out,name),check.names=FALSE)
counts <- subset(read("libraries.tsv.gz"),assay=="end")
contrasts <- subset(read("contrasts.tsv.gz"),mode=="main" & split=="11" & assay=="end")
matched <- subset(read("match_reference.tsv.gz"),assay=="end" & classes=="states" &
                    context=="reference" & train!="both")
donor <- subset(read("control_exchange.tsv.gz"),donor=="P14diff" & bulk_test=="all" & train!="both")
span <- subset(read("projection.tsv"),mode=="main" & assay=="end" & scale=="anchor" & group=="whole")
pairs <- list(c("R_gain","R_below"),c("G_both","G_neither"),c("L_acloss","L_rest"))
labels <- c("P12-only low modified CG","Normal rise in modified CG","Normal fall in modified CG")
detail <- c("RING1B gain / below cutoff","H3K4me3 + RING1B / neither","H3K27ac loss / rest")
data.table::setDTthreads(1L)

# 1. Start from each preparation's integer totals. Divide by the number
# of elements in each group, take their log2 ratio and center on controls.
points <- balance <- list()
sample_labels <- character(3)
for (j in seq_along(pairs)) {
  pair <- pairs[[j]]
  d <- contrasts[contrasts$name==paste(pair,collapse="__"),]
  first <- as.numeric(counts[counts$panel_id==d$a,bulk_names])/d$n1
  second <- as.numeric(counts[counts$panel_id==d$b,bulk_names])/d$n2
  ratio <- log2(first/second)
  center <- mean(ratio[!mutant])
  stopifnot(abs(center-d$ctrl_mean)<1e-9,abs(library_effect(ratio)$effect-d$effect)<1e-9)
  points[[j]] <- data.frame(group=pair[1],comparison=pair[2],sample=bulk_names,ctrl_mean=center,
                             log_ratio=ratio,centered=ratio-center,num_mean=first,den_mean=second)
  sample_labels[j] <- paste(labels[j],detail[j],paste0(format(d$n1,big.mark=",")," / ",
                          format(d$n2,big.mark=",")," elements"),sep="\n")
  balance[[j]] <- matched[matched$group==pair[1] & matched$comparison==pair[2],]
}
points <- do.call(rbind,points)
balance <- do.call(rbind,balance)
write_precise(points,file.path(out,"figure_target_libraries.tsv"))
write_precise(balance,file.path(out,"figure_target_balanced.tsv"))
animals <- sample_layout(points,rep(2:0,each=12L))
means <- unique(animals[c("gt","mean","middle")])
print(means)
a <- ggplot(animals,aes(centered,y,colour=gt))+
  geom_vline(xintercept=0,colour=soft,linetype=2,linewidth=.35)+
  geom_segment(data=means,aes(x=mean,xend=mean,y=middle-.21,yend=middle+.21),linewidth=.8)+
  geom_point(aes(shape=month),size=2.25,stroke=.9)+
  scale_colour_manual(values=genotype_colours)+
  scale_shape_manual(values=c(March=16,July=5),breaks=c("March","July"))+
  scale_y_continuous(breaks=2:0,labels=sample_labels,limits=c(-.49,2.49))+
  scale_x_continuous(breaks=seq(-.6,.9,.3),limits=c(-.68,1))+
  labs(x="Within-library log₂ ratio minus the control mean",y=NULL,
       title="A    ATAC shifts recur across collections")+atac_theme

# 2. The shaded interval is the widest contrast between any mixtures
# of nine normal granule states in the held-out series.
balance$y <- rep(2:0,each=2L)+ifelse(balance$train=="F",.105,-.105)*1.55
b <- ggplot(balance,aes(effect,y,colour=train,shape=train))+
  geom_rect(aes(xmin=-test_max_granule,xmax=test_max_granule,ymin=y-.093,ymax=y+.093),
            fill=light_range,colour=NA)+
  geom_vline(xintercept=0,colour=soft,linewidth=.35,linetype=2)+
  geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=.75)+geom_point(size=2.2)+
  geom_text(aes(x=.65,label=sprintf("%+.2f",effect)),hjust=1,size=3,show.legend=FALSE)+
  scale_colour_manual(values=atlas_colours,labels=atlas_labels)+
  scale_shape_manual(values=c(F=16,M=15),labels=atlas_labels)+
  scale_y_continuous(breaks=2:0,labels=labels,limits=c(-.49,2.49))+
  scale_x_continuous(breaks=seq(-.5,.5,.25),limits=c(-.58,.68))+
  labs(x="Mutant − control log₂ ratio after balancing 19 states",y=NULL,
       title="B    Matched groups retain distinct effects")+atac_theme

# 3. The normal-loss comparison cannot be reached by P14 differentiating
# signal alone. Keep it on the plot and in the data with undefined estimates.
# G_both also appears against L_acloss. Select the complete ordered
# comparison to distinguish these two denominators.
ordered <- c(list(c("pair/P14diff_vs_P63mat","pair/P63mat_vs_P14diff")),pairs)
exchange <- do.call(rbind,lapply(ordered,function(pair) {
  d <- donor[donor$a==pair[1] & donor$b==pair[2],]
  stopifnot(identical(d$train,c("F","M")))
  d
}))
stopifnot(all(is.na(exchange$q_min[exchange$a=="L_acloss"])))
write_precise(exchange,file.path(out,"figure_exchange.tsv"))
exchange$y <- rep(3:0,each=2L)+ifelse(exchange$train=="F",.105,-.105)
c <- ggplot(subset(exchange,is.finite(q_point)),aes(100*q_point,y,colour=train,shape=train))+
  geom_vline(xintercept=0,colour=soft,linewidth=.35,linetype=2)+
  geom_segment(aes(x=100*q_min,xend=100*q_max,yend=y),linewidth=.75)+geom_point(size=2.2)+
  geom_text(aes(x=98,label=sprintf("%.1f%%",100*q_point)),hjust=1,size=3,show.legend=FALSE)+
  annotate("text",x=5,y=0,label="Outside the single-state range",hjust=0,colour=soft,size=3.15)+
  scale_colour_manual(values=atlas_colours,labels=atlas_labels)+
  scale_shape_manual(values=c(F=16,M=15),labels=atlas_labels)+
  scale_x_continuous(breaks=seq(0,100,20),limits=c(-1.5,100))+
  scale_y_continuous(breaks=3:0,labels=c("P14 diff. / P63 markers",labels),limits=c(-.54,3.54))+
  labs(x="Control ATAC replaced by P14 differentiating signal (%)",y=NULL,
       title="C    Required replacements vary by site group")+atac_theme

# 4. Projected covariance need not have a causal or cellular interpretation.
# The line on each genotype bar removes one library at a time.
basis <- c("mature","states","fine","strata")
projection <- span[match(basis,span$basis),]
write_precise(projection,file.path(out,"figure_projection.tsv"))
bars <- rbind(data.frame(y=3:0+.16,value=100*projection$control_fraction,signal="Controls"),
              data.frame(y=3:0-.16,value=100*projection$fraction,signal="Genotype change"))
bars$label <- bars$value+2
bars$label[5:8] <- pmax(bars$value[5:8],100*projection$leave_library_max)+2
projection$y <- 3:0-.16
d <- ggplot(bars,aes(y=y))+
  geom_vline(xintercept=0,colour=soft,linewidth=.35,linetype=2)+
  geom_segment(aes(x=0,xend=value,yend=y,colour=signal),linewidth=5.5)+
  geom_segment(data=projection,aes(x=100*leave_library_min,xend=100*leave_library_max,yend=y),
               linewidth=.8,colour=ink)+
  geom_text(aes(x=label,label=sprintf("%.1f%%",value),colour=signal),hjust=0,size=3,show.legend=FALSE)+
  scale_colour_manual(values=unname(genotype_colours))+
  scale_x_continuous(breaks=seq(0,100,25),limits=c(0,103))+
  scale_y_continuous(breaks=3:0,labels=c("11 P63 classes","Add eight earlier states",
                    "Split P14 and P63","19 profiles in 40 strata"),limits=c(-.5,3.5))+
  labs(x="Shared covariance in the normal linear span (%)",y=NULL,
       title="D    Normal profiles capture more control signal")+atac_theme
figure <- (a+b)/(c+d)+plot_annotation(
  title="Adult ATAC at sites selected by control DNA and histone assays",
  subtitle="Six male libraries per genotype. F and M denote the female and male atlas series. Intervals in B and C use variation between libraries.",
  caption="Shading in B spans all mixtures of nine held-out granule profiles. Dark lines in D show the range after dropping one laboratory library.",
  theme=heading)
ggsave(file.path(figures,"targets.pdf"),figure,width=14.4,height=8.7,device=cairo_pdf,bg="white")
ggsave(file.path(figures,"targets.png"),figure,width=14.4,height=8.7,dpi=175,bg="white")
cat("Saved figures in",figures,"\n")
