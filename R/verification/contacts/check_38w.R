# Rscript verification/contacts/check_38w.R
# All embedded DNA fields, locations, widths, profile choices, sendable
# column labels and missing-value flags must be exact. The original index
# printed 11 significant digits. Use 5.01e-11 relative plus 1e-10 absolute
# for repeated averages. Adult RNA uses the independent 38d1 DESeq2 limit
# of 1e-8. Native P20 values retain the original display check at 1e-6.
source("verification/contacts/compare.R")
source("38_gene_contacts/viewer_measurements.R")
chapter <- "38_gene_contacts"
out <- file.path(chapter,"tables/viewer")
prior <- "../synthesis"
evidence <- "verification/contacts"
tests <- list()
read_profile <- function(path) {
    doc <- readLines(path,encoding="UTF-8")
    content <- function(id) {
        entry <- grep(paste0('id="',id,'">'),doc,value=TRUE,fixed=TRUE)
        stopifnot(length(entry)==1L)
        substring(entry,regexpr(">",entry,fixed=TRUE)[1L]+1L,nchar(entry)-nchar("</script>"))
    }
    meta <- jsonlite::fromJSON(content("library"))
    archive <- content("records")
    count <- sum(meta$genes$bins)
    stopifnot(meta$stride==304L,nchar(archive)==count*304,length(meta$fields)==57L)
    bytes <- base64enc::base64decode(archive)
    values <- matrix(readBin(bytes,"numeric",n=count*57L,endian="little",size=4),ncol=57L,byrow=TRUE)
    colnames(values) <- meta$fields
    list(meta=meta,values=values,bytes=bytes)
}
observed <- read_profile(file.path(chapter,"genes.html"))
before <- read_profile(file.path(prior,"genes.html"))
rows <- readRDS(file.path(out,"positions.rds"))
index <- fread(file.path(out,"gene_index.tsv.gz"),na.strings="NA")
old <- fread(file.path(prior,"data/gene_index.tsv.gz"),na.strings="NA")
stopifnot(nrow(index)==2922L,nrow(rows$values)==62567L,identical(names(index),names(old)),
    identical(observed$meta$fields,before$meta$fields), identical(observed$meta$libraries,before$meta$libraries),
    identical(observed$meta$libraries,rows$libraries$sample_id),identical(colnames(rows$values),before$meta$fields))
discrete <- c("chrom","start","end","symbol","bins","gene","row","fifth","n_per_tail")
rna <- "gene_RNA_adult_log2fc"
tests$index <- check_columns(index,old,"all 23,376 gene contrasts",fields=setdiff(names(index),rna),
        tolerance=1e-10,relative=5.01e-11,exact=discrete)
tests$RNA <- check_columns(index,old,"RNA estimate",keys="gene_id",fields=rna,tolerance=1e-8)
tests$labels <- check_columns(observed$meta$genes,before$meta$genes,"embedded metadata",
    fields=setdiff(names(before$meta$genes),rna),tolerance=1e-10,relative=1e-12,exact=discrete)
tests$labels_rna <- check_columns(observed$meta$genes,before$meta$genes,"embedded RNA",fields=rna,tolerance=1e-8)
tests$raw <- check_columns(observed$values,display_values(rows$values),"R to HTML binary record")
tests$packed <- check_columns(observed$values,before$values,"two embedded profiles",tolerance=1e-6,
        exact=setdiff(colnames(observed$values),"P20"))
replay <- readRDS("38_gene_contacts/historical/viewer_P20.rds")
stopifnot(identical(replay$rows,rows$rows))
alternate <- observed$values
alternate[,"P20"] <- replay$values
stopifnot(identical(writeBin(as.vector(t(alternate)),raw(),size=4L,endian="little"),before$bytes))
changed <- which(observed$values[,"P20"]!=before$values[,"P20"])
details <- fread("38_gene_contacts/historical/viewer_rounding.tsv")
stopifnot(identical(details$name,rows$rows$name[changed]),all(!details$changed_initial),
          all(details$start==rows$rows$start[changed]))
cat(length(changed),"P20 browser entries differ at the float32 boundary.\n")
cat("The historical logarithm and inverse restore all",length(before$bytes),"binary bytes.\n")

# Check the complete browser TSV, including the derived F fields. R
# independently builds all 77 columns. Its TSV reader incurs at most
# a final decimal conversion step on the exported doubles.
exports <- fread(file.path(evidence,"38w_exports.tsv.gz"))
r_table <- profile_export(rows,seq_len(nrow(rows$values)))
stopifnot(ncol(exports)==77L,identical(names(exports),names(r_table)),nrow(exports)==62567L)
tests$export <- check_columns(r_table,exports,"all complete exports in symbol order",
    exact=names(r_table)[1:7],tolerance=1e-12)
series <- fread(file.path(out,"summary.tsv.gz"))
displayed <- fread(file.path(evidence,"38w_terms.tsv.gz"))
displayed[age=="Adult",age:="adult"]
tests$terms <- check_columns(series,displayed,"all displayed regions",c("symbol","age","mark","region"),
    tolerance=1e-10)
# A signed gap below 0.005 has a special label. Require exact
# categorical agreement even where floating error is present.
for (set in list(series,displayed)) {
    set[,description:=fcase(abs(change)<.005,"below_display",change>0,"higher",default="lower")]
}
tests$phrases <- check_columns(series[region=="gap"],displayed[region=="gap"],"displayed directions",
        c("symbol","age","mark"),fields="description")

# Recalculate all three plot limits using the R display functions.
# Include the position at which a newly selected gene first opens.
axes <- fread(file.path(evidence,"38w_axes.tsv.gz"))
axes[age=="Adult",age:="adult"]
scales <- list()
for (age in c("adult","P12")) for (mark in c("M","H","T","F")) {
    ids <- rows$libraries$sample_id[rows$libraries$stage==age]
    fields <- paste(mark,ids,sep="_pct_")
    points <- group_means(as.matrix(r_table[, ..fields]))
    points[,symbol:=r_table$symbol]
    points[,P20_signal:=r_table$P20_signal]
    q <- points[,c(as.list(profile_limits(.SD)),list(initial=which.max(P20_signal))),by=symbol]
    set(q,j="age",value=age)
    set(q,j="mark",value=mark)
    scales[[paste(age,mark)]] <- q
}
tests$axes <- check_columns(rbindlist(scales),axes,"viewport limits and initial interval",c("symbol","age","mark"),
       tolerance=1e-12,exact=c("percent","change","initial"))
# Exact query replay and actual local navigation at two widths.
example <- file.path(chapter,"examples/viewer/Ank3_P12_F")
tests$example <- check_columns(fread(file.path(example,"Ank3_5kb.tsv")),exports[symbol=="Ank3"],
    "viewer's Ank3 export",keys="start",tolerance=1e-12)
tests$example_terms <- check_columns(fread(file.path(example,"summary.tsv")),
    displayed[symbol=="Ank3" & age=="P12" & mark=="F"],"viewer example summary","region",
    fields=c("control","mutant","change"),tolerance=1e-10)
stopifnot(any(grepl("^PASS browser",readLines("logs/contacts/check_38w_browser_1.log"))))
for (w in c(390L,1320L)) {
    screenshot <- png::readPNG(file.path(evidence,paste0("38w_test_",w,".png")))
    stopifnot(identical(dim(screenshot)[2L],w),all(round(255*screenshot[6,6,1:3])==c(19,107,67)))
}
# The private template has only local links, all relative to the chapter.
doc <- readLines(file.path(chapter,"viewer/gene_profile.html.in"))
links <- unlist(regmatches(doc,gregexpr('href="[^"]+"',doc)))
links <- sub('"$',"",sub('^href="',"",links))
local <- links[!startsWith(links,"#")]
stopifnot(length(local)>0L,all(file.exists(file.path(chapter,local))))
manifest <- fread(file.path(prior,"data/gene_sources.sha256"),header=FALSE,col.names=c("sha256","file"))
manifest[,now:=vapply(file.path("..",file),function(file) digest::digest(file=file,algo="sha256"),"")]
stopifnot(nrow(manifest)==8L,all(manifest$now==manifest$sha256))
fwrite(manifest,file.path(evidence,"38w_sources.tsv"),sep="\t")
write_comparisons(tests,"38w.tsv")
