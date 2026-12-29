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
source("29_gene_timing/gene_positions.R")
# TRAP group means differ in summation of up to five double values.
compare_tables("29gt01_TRAP",new("trap_scores.tsv.gz"),record(folder,"trap.tsv.gz"),
               "ensembl",trap_groups,atol=2e-12,rtol=1e-15)
stopifnot(nrow(new("trap_conflicting_links.tsv.gz"))==342L,nrow(new("trap_unmatched.tsv.gz"))==790L)
input <- gene_age_input()
x <- new("timing_genes.tsv.gz")
y <- old("timing_genes.tsv.gz")
a <- record(folder,"genes.tsv")
stopifnot(identical(a$landmark,x$landmark))
fields <- c("me3_d","e_me3_d","k36me2_d","ac_d","ub_d")
# The reference TSV printed 32-bit tracks in shortest decimal form.
# Compare the corresponding unrounded columns by replay as well.
for (field in fields) {
  stopifnot(all(abs(x[[field]]-a[[field]])<1e-14))
  set(y,j=field,value=float32(y[[field]]))
}
compare_tables("29gt02_genes",x,y,"landmark",setdiff(names(y)[vapply(y,is.numeric,TRUE)],c("center","length")),
              atol=1e-12,rtol=1e-12,thresholds=c(list(baseMean=100),setNames(as.list(rep(.05,3L)),paste0("padj_",rna_terms))))
for (tag in c("raw","design")) {
  matrix <- if (tag=="raw") input$counts else input$design
  data <- readBin(file.path(folder,paste0(tag,".bin")),"double",n=length(matrix),endian="little")
  cat(tag,dim(matrix),"largest error",max(abs(matrix-data)),"\n")
  if (tag=="raw") stopifnot(all(abs(matrix-data)<=1e-12+1e-12*abs(data))) else stopifnot(all(matrix==data))
}
gene_splits()
key <- c("contrast","split")
side_check("29gt03_splits","timing_gene_splits.tsv",key,c("n","upper","lower"),c("held","age_RNA","adult_RNA","early_RNA"))
compare_tables("29gt03_failed",new("timing_gene_failures.tsv"),old("timing_gene_failures.tsv"),key)
side_check("29gt03_weights","timing_gene_weights.tsv.gz",c("contrast","landmark"),signs=c("w_high","w_low"),rtol=0)
side_check("29gt04_outcomes","timing_gene_effects.tsv",c("contrast","measure"),
    c("n","eligible","n_positive","n_negative","n_unknown"),c("chr_low","chr_high"))
side_signs("29gt04_outcomes","timing_gene_effects.tsv",c("contrast","measure"),"estimate",
   function(d,q) d$measure %in% c("lnbp","pos","ub_d","ac_d") | (d$contrast=="normal" & d$measure %in% trap_groups))
side_check("29gt04_models","timing_gene_rna_models.tsv",c("contrast","measure","age"),"df",c("estimate","low","high"))
side_check("29gt04_RNA","timing_gene_rna_samples.tsv",c("contrast","measure","sample"),signs="difference")
side_check("29gt04_histone","timing_gene_histone.tsv","contrast",c("p12_n","adult_n"),effect_limits)
compare_tables("29gt05_interior",new("gene_interiors_k36_9g.tsv.gz"),old("gene_interiors_k36.tsv.gz"),"ensembl")
panel <- profile_genes()
for (area in names(panel$profiles)) {
  m <- panel$profiles[[area]]
  labels <- readLines(file.path(folder,paste0(area,".txt")))
  values <- readBin(file.path(folder,paste0(area,".bin")),"double",n=length(m),endian="little")
  support <- readBin(file.path(folder,paste0(area,"_keep.bin")),"integer",n=nrow(m),endian="little")
  cat(area,length(m),"cells,",sum(support),"admitted, difference",max(abs(m-values),na.rm=TRUE),"\n")
  stopifnot(identical(colnames(m),labels),all(as.numeric(panel$masks[[area]])==support),
    all(is.na(m)==is.na(values)),all(abs(m-values)<1e-13,na.rm=TRUE))
}
side_check("29gt06_locations","gene_location_sites.tsv.gz","landmark",c("tss25","center","interior_tiles",
    "tss_dist","tss_dist_coding"),atol=1e-12,rtol=1e-12)
# Initial gene_timing predates the optional extra terms. No default
# coefficient changed in this revision.
z <- readLines("../investigations/polycomb/code/gene_timing.py")
z <- sub("assign_weights(x,mode,extra=())","assign_weights(x,mode)",z,fixed=TRUE)
z <- z[trimws(z)!="for name in extra:cov[name]=d[name]"]
stopifnot(identical(z,readLines("../investigations/polycomb/logs/gene_timing_initial.py.txt")))
