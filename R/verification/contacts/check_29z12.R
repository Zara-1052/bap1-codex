# Zic developmental annotations. Compare original chain targets, the
# failed first parser, all raw local positions and every strand total.
source("verification/contacts/compare.R")
out <- "29_contacts/tables"
reference <- "../investigations/polycomb/results"
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
checks <- list()
files <- fread(file.path(out,"ramirez_sources.tsv"),na.strings="NA")
log <- readLines("../investigations/polycomb/logs/ramirez.log")
entries <- grep("^[[:xdigit:]]{64}  12864.*txt$",log)
expected <- data.table(name=sub(".*  ","",log[entries]),url=log[entries-1L],sha256=substr(log[entries],1,64))
checks$ramirez <- check_columns(files[1:4],expected,"Ramirez files")
old <- fread(file.path(work,"ramirez",files$name[4]),na.strings="NA")
failed <- tryCatch(abs(old[[3]]),error=function(e)conditionMessage(e))
print(failed)
stopifnot(is.character(failed),any(old[[3]]=="N/A",na.rm=TRUE))
a <- fread(file.path(out,"ramirez_zic.tsv"),na.strings="NA")
b <- fread(file.path(reference,"ramirez_zic.tsv"),na.strings="NA")
checks$coordinates <- check_columns(a,b,"mm10 and assigned enhancer correlations",
                 tolerance=1e-15,exact=setdiff(names(a),c("r","p")))
tests <- fread(file.path(out,"ramirez_pearson.tsv"))
stopifnot(all((tests$calculated_p<.05)==(tests$p<.05),na.rm=TRUE),
          sprintf("%.6e",max(abs(tests$calculated_p-tests$p),na.rm=TRUE))=="8.779064e-10")
# Check the original hash and all decompressed records separately.
x <- fread(file.path(out,"cage_sources.tsv"))
y <- fread(file.path(reference,"cage_sources.tsv"))
tags <- fread(file.path(out,"cage_tags.tsv.gz"))
paths <- file.path(work,"cage",paste0(y$Tag,".tsv.gz"))
hash <- vapply(paths,digest::digest,"",algo="sha256",file=TRUE)
stopifnot(all(hash==y$locus_hash))
checks$cage <- check_columns(x,y,"whole CAGE libraries",fields=names(x))
for (i in seq_along(paths)) {
  z <- tags[Tag==y$Tag[i]]
  checks[[y$Tag[i]]] <- check_columns(z,fread(paths[i]),paste("local tags",y$Tag[i]))
}
a <- fread(file.path(out,"zic_cage.tsv"),na.strings="NA")
b <- fread(file.path(reference,"zic_cage.tsv"),na.strings="NA")
checks$tss <- check_columns(a,b,"sense and antisense CAGE",relative=1e-14,tolerance=1e-15,
                            exact=setdiff(names(a),c("sense_tpm","other_tpm")))
write_comparisons(checks,"29z12.tsv")
