# 24_normalization/section_24nu_normalization_figure.R
# Which scales account for the ESC calibration and the adult peak calls?
# Unit is one fitted normalization method, date or submission pair.
# Inputs are 24nk class effects, 24np comparisons, 24nl peak calls and
# the parallel 24nv/w exact-support releases.
# Outputs are figures/{historical,exact}.pdf and their data as TSVs.
# Working directory is research/R
# Rscript 24_normalization/section_24nu_normalization_figure.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
source("24_normalization/method_labels.R")
root <- peak_result_dir("24_normalization","tables")
figures <- peak_result_dir("24_normalization","figures")
palette <- c(H2AK119ub="#1D65AC",H3K27ac="#D75B1F",H3K27me3="#00866F")
heat <- c("#1F5FAE","#8FB8EA","#F1F1F1","#F2A3A3","#BD302B")
direction <- c(up="#BF332C",down="#1F5FAE")
axes <- theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank(),axis.text=element_text(colour="#252E36",size=9),
        plot.title=element_text(face="bold",size=12),plot.subtitle=element_text(size=10),
        plot.title.position="plot",legend.position="bottom",plot.margin=margin(8,14,8,8))

for (version in c("historical","exact")) {
  folder <- if (version=="historical") root else file.path(root,"exact")
  out <- file.path(folder,"plot")
  dir.create(out,showWarnings=FALSE,recursive=TRUE)
  dir.create(figures,showWarnings=FALSE)
  dates <- fread(file.path(folder,"adult_offsets_by_date.tsv"),colClasses=list(character="unit"))
  benchmark <- fread(file.path(folder,"esc_benchmark.tsv"))
  estimates <- fread(file.path(folder,"class_effects_summary.tsv"),na.strings="NA")
  calls <- fread(file.path(folder,"peak_calls_H2AK119ub.tsv"))
  sweep <- fread(file.path(root,"peak_calls_offset_sweep_H2AK119ub.tsv"))

  # 24nu.1  Retain the individual dates and center ticks in the adult panel ----
  # The E. coli row is a reference measurement from 28. No background
  # assumption turns it into a deliberate calibration.
  a <- dates[method %in% adult_methods]
  offsets <- c(H2AK119ub=-.22,H3K27ac=0,H3K27me3=.22)
  a[,y:=match(method,adult_methods)-1L+offsets[mark]]
  centers <- a[,.(S=mean(S)),by=.(mark,method,y)]
  write_precise(a,file.path(out,"adult.tsv"))
  write_precise(centers,file.path(out,"date_means.tsv"))
  axis_a <- scale_y_reverse(breaks=seq_along(adult_methods)-1L,labels=display[adult_methods])
  adult <- ggplot(a,aes(S,y,color=mark))+
    geom_vline(xintercept=0,color="#5A646A",linewidth=.4)+
    geom_point(shape=1,size=1.9,stroke=.65)+
    geom_segment(data=centers,aes(xend=S,y=y-.09,yend=y+.09),linewidth=1.25,lineend="round")+
    axis_a+scale_colour_manual(values=palette)+
    labs(title="A   Adult cerebellum",subtitle="Open circles show dates. Vertical ticks show their mean.",
         x="Log2 multiplier relative to depth, mutant minus control",y=NULL,color=NULL)+axes

  # 24nu.2  Compare methods against both pair-specific calibrated levels ----
  # At ESC depth p99 is only three or four fragments. The original
  # benchmark displays this check in a table and omits it from panel B.
  b <- benchmark[method %in% esc_methods]
  b[,y:=match(method,esc_methods)-1L+c(H2AK119ub=-.15,H3K27me3=.15)[mark]]
  truth <- benchmark[method=="a_true"]
  write_precise(b,file.path(out,"esc.tsv"))
  write_precise(truth,file.path(out,"reference.tsv"))
  lab <- display[esc_methods]
  lab["M9a_invariant_heldout"] <- "Control-stable, both pairs used"
  lab["M9b_invariant_heldout"] <- "Genotype-stable, held-out pair"
  esc <- ggplot(b,aes(S,y,color=mark))+
    geom_vline(xintercept=0,colour="#5A646A",linewidth=.4)+
    geom_vline(data=truth,aes(xintercept=S,color=mark),linetype=2,linewidth=.55,show.legend=FALSE)+
    geom_point(size=2)+scale_y_reverse(breaks=seq_along(esc_methods)-1L,labels=lab)+
    scale_colour_manual(values=palette)+
    labs(title="B   Bap1 knockout in ESCs",subtitle="Dashed lines show the fly calibration in each submission pair.",
         x="Log2 multiplier relative to depth, knockout minus WT",y=NULL,color=NULL)+axes

  # 24nu.3  Add the reference multiplier to the depth effect in each class ----
  # All effects are means across four adult dates. The manual figure
  # selected nine classes and fifteen candidate scales.
  ub <- estimates[system=="adult" & mark=="H2AK119ub"]
  reference <- copy(ub[method=="M1_depth"])
  carry <- a[method=="M0_ecoli_carryover",mean(S)]
  reference[,method:="M0_ecoli_carryover"]
  for (field in names(classes_shown)) set(reference,j=field,value=reference[[field]]+carry)
  z <- melt(rbind(ub,reference)[method %in% adult_methods],id.vars="method",measure.vars=names(classes_shown),
            variable.name="class",value.name="effect",variable.factor=FALSE)
  z[,`:=`(x=match(class,names(classes_shown)),y=match(method,adult_methods)-1L,
          label=sprintf("%+.2f",effect),ink=ifelse(abs(effect)>.8,"white","#1A2530"))]
  write_precise(z,file.path(out,"classes.tsv"))
  classes <- ggplot(z,aes(x,y,fill=effect))+geom_tile()+geom_text(aes(label=label,color=ink),size=2.5)+
    scale_color_identity()+scale_y_reverse(breaks=seq_along(adult_methods)-1L,labels=display[adult_methods],
                  expand=expansion(add=.5))+
    scale_x_continuous(breaks=seq_along(classes_shown),labels=classes_shown,expand=expansion(add=.5))+
    scale_fill_gradientn(colours=heat,limits=c(-1.2,1.2),breaks=c(-1,0,1),oob=scales::squish)+
    labs(title="C   H2AK119ub in adult chromatin classes",
         subtitle="Mean log2 mutant to control ratio across four dates",x=NULL,y=NULL,fill="Log2 ratio")+
    axes+theme(axis.text.x=element_text(size=7.5),panel.grid=element_blank())

  # 24nu.4  Keep a uniform offset distinct from a fitted set of factors ----
  # The curves apply the same shift to every mutant. Black points show
  # the actual fitted method, with each library's own multiplier.
  lines <- melt(sweep,id.vars=c("mark","n_tested","S"),measure.vars=c("up","down"),
                variable.name="direction",value.name="n",variable.factor=FALSE)
  positions <- centers[mark=="H2AK119ub" & method %in% names(points_shown),.(method,S)]
  model <- calls[design=="genotype"][positions,on="method"]
  model[,label:=unname(points_shown[method])]
  model[,height:=max(lines$n)*(1.02+.07*((match(method,names(points_shown))-1L)%%2L))]
  points <- melt(model,id.vars=c("method","S"),measure.vars=c("up","down"),
                 variable.name="direction",value.name="n",variable.factor=FALSE)
  write_precise(lines,file.path(out,"sweep.tsv"))
  write_precise(points,file.path(out,"method_calls.tsv"))
  write_precise(model,file.path(out,"reference_positions.tsv"))
  peak_plot <- ggplot(lines,aes(S,n,color=direction))+
    geom_vline(data=model,aes(xintercept=S),color="#777F84",linetype=3,linewidth=.35)+
    geom_line(linewidth=1)+geom_point(data=points,color="#171E24",size=1.8)+
    geom_text(data=model,aes(S,height,label=label),inherit.aes=FALSE,size=2.55)+
    scale_y_continuous(labels=scales::label_comma(),limits=c(0,max(lines$n)*1.15))+
    scale_color_manual(values=direction,labels=c(up="Up",down="Down"))+
    labs(title="D   H2AK119ub peak calls in adults",subtitle="Lines use one offset. Black dots use fitted factors.",
         x="Uniform log2 offset applied to mutant libraries",y="Peaks called at BH FDR < 0.05",color=NULL)+
    axes+theme(panel.grid.major.y=element_line(colour="#E4E7E9",linewidth=.3))

  page <- (adult | esc)/(classes | peak_plot)
  path <- file.path(figures,paste0(version,".pdf"))
  ggsave(path,page,width=16,height=12.4,device=grDevices::cairo_pdf)
  ggsave(sub("[.]pdf$",".png",path),page,width=16,height=12.4,dpi=200,bg="white")
  cat("Saved",path,"and plot data in",out,"\n")
}

