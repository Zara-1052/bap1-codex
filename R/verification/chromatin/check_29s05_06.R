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
source("verification/chromatin/compare_29s.R")
source("29_sides/oriented_me3.R")
folder <- Sys.getenv("BAP1_SIDE_INFERENCE")
d <- side_key()
compare_tables("29s05_sites",d,record(folder,"sites.tsv"),"landmark")
for (mode in side_modes) {
  y <- me3_panel(mode,d)
  ids <- readLines(file.path(folder,paste0(mode,".txt")))
  stopifnot(identical(y$ids,ids),y$pseudo==if (mode=="plot") 1 else .25)
  for (band in bands) for (side in directions) {
    z <- y$values[[band]][[side]]
    file <- file.path(folder,paste0(paste(mode,band,side,sep="_"),".bin"))
    values <- readBin(file,"double",n=length(z),endian="little")
    if (!identical(as.numeric(z),values)) {
      i <- which(as.numeric(z)!=values)[1L]
      stop("First signal difference ",mode,band,side," ",i,": ",z[i]," vs ",values[i])
    }
  }
  cat(mode,"all",length(z)*6L,"signal cells exact\n")
}
draws <- readRDS(file.path(out,"side_draws.rds"))
for (x in draws) {
  labels <- readLines(file.path(folder,paste0("labels_",ncol(x),".txt")))
  values <- readBin(file.path(folder,paste0("draws_",ncol(x),".bin")),"integer",n=length(x),endian="little")
  # An indicator for *every* locus on a chromosome returns its
  # number of loci times the chromosome's draw multiplicity.
  n <- tabulate(match(d$chrom,labels),nbins=length(labels))
  counts <- matrix(values,ncol=length(labels))
  multiplicity <- sweep(counts,2L,n,"/")
  stopifnot(identical(colnames(x),labels),all(n>0),all(x==multiplicity))
  cat(nrow(x),"draws over",ncol(x),"chromosomes exact\n")
}
key <- c(side_keys,"scope","mode","where")
chr <- paste0(rep(c("early","adult","interaction"),each=2),"_chr_",c("low","high"))
for (method in c("plot","raw")) {
  base <- paste0("side_",method)
  side_check(paste0("29s06_",method,"_samples"),paste0(base,"_samples.tsv.gz"),
             c(key,"sample"),"rep",c("ratio","meanlog"))
  side_check(paste0("29s06_",method,"_inference"),paste0(base,"_inference.tsv.gz"),
             c(key,"measure"),c("p12_n","adult_n","n_loci"),c(effect_limits,chr))
}
x <- new("side_effects.tsv")
fields <- names(x)
other <- new("side_plot_inference.tsv.gz")[scope=="complete" & measure!="probability" & where %in% bands,..fields]
compare_tables("29s06_vs03",x,other,c(side_keys,"where","measure"),
               fields[7:24],atol=1e-10)

