# From research/R   Rscript verification/rna/check_65gy06.R
source("verification/rna/gst_checks.R")
x <- read_gst("power_adult.tsv",young_tables)
assignment <- read_gst("power_subsets.tsv",young_tables)
ref <- ref_gst(old_young,"power_adult.tsv")
keys <- c("subset","design","libs")
checks <- list(summary=compare_sheet(x,ref,"Adult power",keys,atol=1e-8,rtol=1e-8,hits="min_fdr"),
               draws=compare_sheet(assignment,ref[keys],"Ordered sampled library sets"))
arrays <- list(minimum=part4("140 minimum q",x$min_fdr,ref$min_fdr,1e-8,TRUE,cut=.05))
counts <- read_gst("fragments/adult_q15.rds")
lib <- ref_gst(old_young,"library_table.tsv")
for (i in seq_len(nrow(ref))) {
  id <- ref$subset[i]
  fit <- read_gst(file.path("power_fits",paste0(id,".rds")),young_tables)
  names <- strsplit(ref$libs[i],",",fixed=TRUE)[[1]]
  sample <- lib[match(names,lib$track),]
  arrays[[id]] <- part4(paste(id,"design"),fit$design,cbind(1,as.integer(sample$genotype=="mut")))
  arrays[[paste(id,"factor")]] <- part4(paste(id,"factor"),as.numeric(fit$size),
                                      sample$diffbind_libsize/mean(sample$diffbind_libsize))
  arrays[[paste(id,"ids")]] <- part4(paste(id,"inputs"),rownames(fit$design),names)
  arrays[[paste(id,"keep")]] <- part4(paste(id,"filter"),fit$keep,rowSums(counts[,names])>0)
}
finish_gst(checks,"y06")
finish_arrays(arrays,"y06_details")
