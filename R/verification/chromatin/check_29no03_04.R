source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_normal_reference/tables"
replay <- Sys.getenv("BAP1_NORMAL_CHECK")
proof <- "verification/chromatin"
# Match all worksheet positions, including the missing symbol,
# and all back-and-forth occurrence counts at exact precision.
# Excel/text numbers retain the 29no01 decoding tolerance.
for (label in c(8,9)) {
  file <- paste0("parmar_sheet",label,"_rows.tsv.gz")
  fields <- if (label==8L) c("me1_1","me1_2","rna1","rna2") else c("early","late")
  compare_tables(paste0("29no03_",label),new(file),old(file),"excel_row",fields,1e-12,1e-14)
}
file <- "parmar_supplement_overlap.tsv"
compare_tables("29no03_occurrence",new(file),old(file),c("source","target"))
registry <- new("workbook_assignment.tsv.gz")
coding <- old("coding_genes.tsv.gz")
index <- coding[eligible==TRUE & ambiguous_symbol==FALSE]
supplied <- old("parmar_8C.tsv.gz")
stopifnot(!anyDuplicated(index$name),identical(supplied$name,registry$name))
candidates <- coding[,.(candidates=.N,eligible_count=sum(eligible),unambiguous_count=sum(eligible & !ambiguous_symbol)),by=name]
audit <- candidates[supplied,on="name"]
audit[,id_vM25:=index$id[match(name,index$name)]]
audit[,excel_row:=.I+1L]
audit[,reason:=fcase(is.na(name),"unnamed row",is.na(candidates),"no coding symbol",
      eligible_count==0L,"no eligible coding unit",unambiguous_count==0L,"ambiguous annotation",default="matched")]
fields <- c("excel_row","name","candidates","eligible_count","unambiguous_count","id_vM25","reason")
compare_tables("29no03_membership",registry[,..fields],audit[,..fields],"excel_row")
print(registry[,.(rows=.N),by=reason])
# Primary fitted age estimates inherit the 29c13 regression
# bound. Library densities use a tighter 1e-10. Sign and
# 5 percent decisions plus every gene name and ID must match.
file <- "parmar_remeasured.tsv.gz"
d <- new(file)
y <- old(file)
stopifnot(identical(d$id,y$id),identical(d$chrom,y$chrom))
models <- c("age_estimate","age_q")
fields <- setdiff(names(d),models)
values <- setdiff(fields,c("name","id","gene_bp","retained_bp","chrom","intact"))
compare_tables("29no04_libraries",d[,..fields],y[,..fields],"id",values,1e-10,1e-14)
fields <- c("id",models)
compare_tables("29no04_age",d[,..fields],y[,..fields],"id",models,1e-8,
               thresholds=list(age_estimate=0,age_q=.05))
# Inspect rank ties, per chromosome fitted slopes, and the
# earlier and later program versions. Scale residuals by
# the magnitude of the fold MSE for the largest raw signals.
groups <- list(overall=rep(TRUE,nrow(d)),whole=d$intact,long=d$gene_bp>=100000L)
agreement <- new("parmar_agreement.tsv")
ranks <- list()
for (name in names(groups)) for (field in unique(c(agreement$first,agreement$second))) {
  path <- file.path(replay,paste0(name,"_",field,".ranks"))
  x <- rank(d[[field]][groups[[name]]])
  target <- readBin(path,numeric(),n=length(x)+1L,endian="little")
  stopifnot(length(x)==length(target))
  ranks[[length(ranks)+1L]] <- data.table(pop=name,field,n=length(x),changed=sum(x!=target),worst=max(abs(x-target)))
}
check <- rbindlist(ranks)
write_precise(check,file.path(proof,"29no04_ranks.tsv"))
print(check[changed>0])
stopifnot(sum(check$changed)==0)
key <- c("pop","first","second")
continuous <- setdiff(names(agreement),c(key,"n","n_chr","same","opposite"))
compare_tables("29no04_agreement",agreement,old("parmar_agreement.tsv"),key,continuous,1e-9,1e-12,
       thresholds=list(pearson=0,rho=0,rho_low=0,rho_high=0,R2cv=0))
folds <- record(replay,"folds.tsv.gz")
generated <- new("parmar_omissions.tsv.gz")
compare_tables("29no04_folds",generated[,names(folds),with=FALSE],folds,c(key,"held"),
       c("intercept","slope","mse","baseline_mse"),1e-8,1e-10,thresholds=list(slope=0))
example <- new("published_to_P94.tsv.gz")
coefs <- folds[pop=="overall" & first=="published" & second=="P94"]
z <- example[match(y$id,id)]
coef <- coefs[match(y$chrom,held)]
prediction <- coef$intercept+coef$slope*y$published
baseline <- vapply(unique(y$chrom),function(chr)mean(y$P94[y$chrom!=chr]),numeric(1))
stopifnot(max(abs(z$predicted-prediction))<1e-9,max(abs(z$training_mean-baseline[y$chrom]))<1e-9)
cat("Reconstructed",nrow(z),"P94 held predictions from source folds.\n")

