source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/compare_29gt.R")
side_check("29gt07_terms","gene_rematch.tsv",c("contrast","measure"),signs=c("chr_low","chr_high"))
side_signs("29gt07_terms","gene_rematch.tsv",c("contrast","measure"),"estimate",function(d,field) {
  early <- d$measure %in% c("early_start","log2_early_genotype") & d$contrast!="same_genes"
  promoter <- startsWith(d$measure,"tss_") & d$contrast %in% c("promoter","both")
  body <- startsWith(d$measure,"interior_") & d$contrast %in% c("body","both")
  focused <- (d$measure=="tss_ac_change" & d$contrast=="promoter_ac") |
     (d$measure=="tss_me3_change" & d$contrast=="promoter_H3K27")
  early | promoter | body | focused
})
side_check("29gt07_models","gene_rematch_rna.tsv",c("contrast","age"),"df",c("estimate","low","high"))
side_check("29gt07_splits","gene_rematch_splits.tsv.gz",c("contrast","split"),
         c("n","upper","lower"),c("selected","held","age_RNA","adult_RNA"))
side_signs("29gt07_splits","gene_rematch_splits.tsv.gz",c("contrast","split"),"early_RNA",
           function(d,field)d$contrast!="same_genes")
compare_tables("29gt07_failures",new("gene_rematch_failures.tsv"),old("gene_rematch_failures.tsv"),c("contrast","split"))
side_check("29gt07_weights","gene_rematch_weights.tsv.gz",c("contrast","landmark"),signs=c("w_high","w_low"),rtol=0)
side_check("29gt08_weights","gene_cross_weights.tsv.gz",c("scheme","landmark"),signs=c("high","low"),rtol=0)
side_check("29gt08_rna","gene_cross_rna.tsv",c("scheme","measure"),signs=c("chr_low","chr_high"))
side_signs("29gt08_rna","gene_cross_rna.tsv",c("scheme","measure"),"difference",
           function(d,field)d$measure=="early" & !d$scheme %in% c("projection","same_genes"))
side_check("29gt08_models","gene_cross_rna_model.tsv",c("scheme","age"),"df",c("estimate","low","high"))
side_check("29gt08_shifts","gene_cross_adjustment.tsv",c("scheme","reference"),
           signs=c("estimate","low","high","library","chr_low","chr_high"))
# Five sets of older outcome tables predate simultaneous adjustment
# for promoter and body. Confirm their exact memberships directly.
for (file in c("gene_rematch.tsv","gene_rematch_failures.tsv","gene_rematch_rna.tsv","gene_rematch_splits.tsv.gz",
         "gene_rematch_weights.tsv.gz","gene_cross_adjustment.tsv","gene_cross_rna.tsv","gene_cross_rna_model.tsv",
         "gene_cross_weights.tsv.gz")) {
  x <- new(file)
  y <- record(earlier,file)
  tag <- if ("contrast" %in% names(y)) "contrast" else "scheme"
  x <- x[which(x[[tag]]!="both")]
  keys <- c(tag,intersect(names(y),c("landmark","measure","age","split")))
  numeric <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(keys,"df","upper_n","lower_n","n"))
  compare_tables(paste0("29gt_earlier_",sub("[.]tsv.*","",file)),x,y,keys,numeric,atol=2e-10,rtol=2e-8)
}
