# 65_histones/04_overlap/section_65v_overlap_figures.R
# What changes between counting overlap, restricting to paired sites
# and asking the question in the other direction?
# Unit    A comparison between two explicit sets of tested genomic regions.
# Inputs  65t3 effects and 65t4 ATAC rate differences.
# Outputs 65_histones/04_overlap/figures/{adult,development}.{tsv,pdf,png,svg}.
# From research/R in cleave run
# Rscript 65_histones/04_overlap/section_65v_overlap_figures.R

source("65_histones/contrast_display.R")
root <- "65_histones/04_overlap"
out <- file.path(root,"figures")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
effects <- read.delim(file.path(root,"tables/effects.tsv"))
rates <- read.delim(file.path(root,"tables/ATAC_rates.tsv"))

# 1. Select by the full comparison key, keeping both denominators.
select_odds <- function(name,target,direction,response,geometry,pop,label,group) {
  z <- effects[effects$query==name & effects$target==target & effects$direction==direction &
       effects$response==response & effects$geometry==geometry & effects$population==pop,]
  stopifnot(nrow(z)==1L)
  data.frame(label,group,a=z$hits,b=z$n,c=z$ref_hits,d=z$ref_n,
      estimate=z$log2OR,low=z$low,high=z$high,unit="log2OR")
}
developmental <- function(direction) {
  name <- if (direction=="up") "Gain" else "Loss"
  group <- as.integer(direction=="dn")
  show <- function(geometry,pop,description) {
    select_odds("Dev","GenoLate",direction,direction,geometry,pop,paste(name,description,sep="   ·   "),group)
  }
  rbind(show("full","all","All developmental peaks"),show("full","target","Adult test available"),
        show("full","reciprocal","Reciprocal peak pairs"),show("summit","reciprocal","Reciprocal summits"))
}
normal <- rbind(developmental("up"),developmental("dn"))
print(normal)
write_precise(normal,file.path(out,"development.tsv"))
normal_plot <- show_comparison(normal,"Same-direction adult calls at developmental H2AK119ub peaks",
    c("Developmental change","Query","Other peaks","log₂ odds ratio","Estimate"),c(-2,2))+
  labs(subtitle="P12 to adult change in controls compared with the adult mutant response.",
       caption=paste0("Only 4,893 of 12,969 developmental losses touch an adult test. The first loss row counts absence as a miss.\n",
          "Reciprocal pairs maximize shared bases in both directions. Bars cover the middle 95% of 10,000 chromosome draws."))+
  headings

# 2. First take ATAC peaks as queries. A histone call is the outcome.
# The second comparison takes H2AK119ub peaks as queries and contrasts
# the probability of an ATAC call at ubiquitin gains versus losses.
by_atac <- function(direction) {
  gain <- direction=="up"
  group <- as.integer(!gain)
  name <- if (gain) "ATAC ↑" else "ATAC ↓"
  show <- function(target,mark,response) {
    label <- paste(name,paste(mark,if (response=="up") "↑" else "↓"),sep="   ·   ")
    select_odds("ATAC",target,direction,response,"cap","all",label,group)
  }
  rbind(show("K27ac","H3K27ac",direction),show("K27me3","H3K27me3",if (gain) "dn" else "up"),
        show("GenoLate","H2AK119ub","up"),show("GenoLate","H2AK119ub","dn"))
}
by_ub <- function(direction) {
  d <- rates[rates$direction==direction,]
  d <- d[match(c("cap","full","summit"),d$geometry),]
  label <- paste(if (direction=="up") "ATAC ↑" else "ATAC ↓",
           c("Capped peaks","Full peaks","Summit windows"),sep="   ·   ")
  data.frame(label,group=as.integer(direction=="dn"),a=d$hits1,b=d$n1,c=d$hits2,d=d$n2,
             estimate=d$estimate,low=d$low,high=d$high,unit="points")
}
a <- rbind(by_atac("up"),by_atac("dn"))
b <- rbind(by_ub("up"),by_ub("dn"))
write_precise(rbind(a,b),file.path(out,"adult.tsv"))
odds <- show_comparison(a,"A    How often does an ATAC change overlap another differential peak?",
           c("ATAC and target","Query","Other ATAC","log₂ odds ratio","Estimate"),c(-4,4))
difference <- show_comparison(b,"B    How often does ATAC change at H2AK119ub gains versus losses?",
           c("ATAC change","H2AK119ub ↑","H2AK119ub ↓","Difference in points","Estimate"),c(-4,8))
adult_plot <- (odds/difference)+plot_layout(heights=c(10,8))+plot_annotation(
     title="Accessibility and the direction of histone change",
     subtitle="Adult Bap1 mutant versus control",
     caption=paste0("A compares with remaining ATAC tests. B compares two percentages among reciprocal pairs.\n",
       "Bars cover the middle 95% of 10,000 chromosome draws. Similar percentages do not establish equivalence."),theme=headings)
for (ext in c("pdf","png","svg")) {
  device <- switch(ext,pdf=grDevices::cairo_pdf,png="png",svg=grDevices::svg)
  ggsave(file.path(out,paste0("development.",ext)),normal_plot,width=11.8,height=5.8,
         device=device,dpi=140,bg="white")
  ggsave(file.path(out,paste0("adult.",ext)),adult_plot,width=11.8,height=8.5,
         device=device,dpi=140,bg="white")
}
cat("Saved both plot tables and three formats per figure in",out,"\n")
