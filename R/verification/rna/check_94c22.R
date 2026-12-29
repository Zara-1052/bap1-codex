# Rscript verification/rna/check_94c22.R in mariner_env from research/R.
source("verification/rna/chip_checks.R")
display <- read_summary("plot_promoters.tsv")
composition <- read_summary("plot_composition.tsv")
x <- subset(read_ref("contrasts.tsv.gz"),gen=="B" & bins=="coarse" & tss==1000 &
          geometry=="lab_summit" & category=="Promoter" & chromset=="chr1-19,X" &
          label %in% c("adult_H2AK119ub","adult_ATAC"))
rows <- list()
for (j in c("up","inv","down")) {
  field <- paste0("share_",j)
  rows[[j]] <- data.frame(assay=sub("adult_","",x$label),direction=switch(j,up="Gain",inv="Below threshold",down="Loss"),
      promoter=x[[paste0("k_",j)]],tested=x[[paste0("n_",j)]],
      percent=100*x[[field]],lo=100*x[[paste0(field,"_lo")]],hi=100*x[[paste0(field,"_hi")]])
}
checks <- list(a=check_chip("promoter share panels",display,do.call(rbind,rows),c("assay","direction"),tol=1e-10))
tv <- subset(read_ref("tv_distance.tsv"),geometry=="lab_summit" & b=="invariant" &
               grepl("H3K27me3",label))
same <- data.frame(comparison=ifelse(startsWith(tv$label,"P12"),"P12 vs below threshold","Adult vs below threshold"),
  direction=ifelse(tv$a=="up","Gain","Loss"),est=tv$TV,lo=tv$lo,hi=tv$hi)
age <- subset(read_ref("extra_checks.tsv",secondary),check==5 & !grepl("same-age",quantity))
paired <- data.frame(comparison="Adult vs P12",direction=c("Loss","Gain","Below threshold"),
                     age[c("est","lo","hi")])
checks$b <- check_chip("H3K27me3 composition panels",composition,rbind(same,paired),
            c("comparison","direction"),tol=1e-10)
figure <- file.path(figure_dir,"promoters_and_composition.pdf")
stopifnot(file.size(figure)>1000)
txt <- paste(system2("pdftotext",c(figure,"-"),stdout=TRUE),collapse=" ")
labels <- c(sprintf("%.1f%%",display$percent),sprintf("%.3f",composition$est))
seen <- vapply(labels,grepl,logical(1),x=txt,fixed=TRUE)
stopifnot(all(seen))
cat("All",length(labels),"point labels present. Inspect both rendered panels separately.\n")
finish_chip(checks,"22")
