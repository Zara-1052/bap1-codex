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
out <- "29_residue/tables"
# An iteration failure and a poor balance result alone do not
# establish perfect separation. Check every signed prediction
# made by the independently recovered linear separator.
d <- new("residue_genes_initial_locations.tsv")
codes <- new("residue_rotation_codes.tsv.gz")
proof <- fread(file.path(out,"residue_increment_separation.tsv"),dec=".")
missing <- old("residue_increment_unsupported.tsv")
stopifnot(identical(codes$landmark,d$landmark))
terms <- c("contrast","method","split")
failed <- missing[startsWith(why,"Perfect separation"),..terms]
test <- unique(proof[,..terms])
compare_tables("29re16_separated",test,failed,terms)
checks <- rbindlist(lapply(split(proof,by=terms),function(z) {
  code <- codes[[paste0("code_",z$split[1L])]]
  n <- c(K27me1=3L,K36me3=5L,K36me2=6L)[z$contrast[1L]]
  use <- code %in% c(n,7L)
  selected <- code[use]==7L
  variables <- z$term[-1L]
  stopifnot(z$term[1L]=="intercept")
  x <- cbind(1,scale(as.matrix(d[use,..variables])))
  margin <- as.vector(x%*%z$coefficient)*(2*selected-1)
  stopifnot(min(margin)>0,abs(min(margin)-z$minimum_margin[1L])<1e-10)
  cbind(z[1L,..terms],n=length(margin),minimum=min(margin),native=z$native[1L])
}))
write_precise(checks,"verification/chromatin/29re16_separation_margins.tsv")
print(checks)
# The first direct log ratio was within rounding of zero. Use
# actual integer counts to establish the exact equality independently.
x <- new("residue_rotation_weights.tsv.gz")[population=="located" & reference=="without_K36me3" & method=="direct"]
y <- fread("29_coding/tables/gene_fragment_adult_counts.tsv.gz")[area=="local" & mode=="map30"]
id <- d[match(x$id10,id10),ensembl]
signal <- y[match(id,ensembl),SRR37101551]
counts <- c(sum(signal[x$higher>0]),sum(signal[x$comparison>0]))
size <- c(sum(x$higher>0),sum(x$comparison>0))
stopifnot(all(counts==c(123L,129L)),all(size==c(41L,43L)),all(counts/size==3))
rates <- readRDS(file.path(out,"gene_profiles.rds"))$profiles$adult$values$local[,1]
native <- log2(sum(rates*x$higher)/sum(rates*x$comparison))
observed <- new("residue_rotation_marker_samples.tsv.gz")[population=="located" &
        reference=="without_K36me3" & method=="direct" & key=="SRR37101551" &
        assay=="adult" & area=="local" & scale=="ratio",score]
stopifnot(length(observed)==1L,observed==0,abs(native)<1e-14)
cat("Direct means",paste(counts,size,sep="/"),"both 3. Native rate ratio",native,"exact log ratio",observed,"\n")
