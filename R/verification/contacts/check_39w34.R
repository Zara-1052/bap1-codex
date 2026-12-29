# Rscript verification/contacts/check_39w34.R
# The archived reports contain 10 or 6 significant figures.
# Allow half a last digit plus 1e-10 absolute for character transfer and
# numerical reduction in Welch quantiles. T symmetry records the difference
# of two floating sums, so bound both independently by 1e-10.
source("verification/contacts/compare.R")
source("shared/decimal_input.R")
folder <- "39_trans/tables/zhao"
old <- "../reviews/opus_audit/astra_trans"
checks <- list()
read <- function(name) fread(file.path(folder,paste0(name,".tsv")),na.strings=c("","NA"))
source_table <- function(name,second=FALSE) {
    root <- if(second) file.path(old,"verify") else old
    fread(file.path(root,"results",paste0(name,".tsv")),na.strings=c("","NA"))
}
library <- read("library_quantities")
fields <- c("library","mask","kind","panel","omit")
reference <- source_table("library_quantities")
stopifnot(max(library$T_sym_maxrel)<1e-10,max(reference$T_sym_maxrel)<1e-10)
checks$library <- check_columns(library,reference,"all audit quantities",fields,tolerance=1e-10,
                                relative=5.01e-10,exact="total")
values <- read("library_values")
values[,library:=sub("_","/",library)]
checks$stats <- check_columns(values,source_table("library_values",TRUE),"second library quantities","library",
               tolerance=1e-10,relative=5.01e-10,exact=c("total","pixels","raw_vtrans","raw_vcis"))
for (file in c("contrasts","chromosome_omission","leave_one_library_out")) {
    actual <- read(file)
    if (file!="leave_one_library_out") actual[contrast=="interaction",contrast:="interaction (dev mut / dev ctrl)"]
    keys <- c(if (file=="contrasts") c("mask","kind","panel","metric") else if (file=="chromosome_omission")
                "omit" else "dropped","contrast")
    expected <- source_table(file)
    checks[[file]] <- check_columns(actual,expected,file,keys,tolerance=1e-10,relative=5.01e-6,exact="allocation_p")
    hits <- actual[expected,on=keys,which=TRUE]
    stopifnot(identical(sign(actual$pct[hits]),sign(expected$pct)),
              identical(sign(actual$pct_lo[hits]),sign(expected$pct_lo)),
              identical(sign(actual$pct_hi[hits]),sign(expected$pct_hi)))
}
second <- read("independent_contrasts")
setnames(second,c("log2_diff","pct_lo","pct_hi"),c("log2","lo","hi"))
checks$independent <- check_columns(second,source_table("contrasts",TRUE),
      "second contrasts including omitted P13 mouse",c("quantity","contrast"),tolerance=1e-10,relative=5.01e-6)

# Repeat compare_astra.py on all 2,484 scalar comparisons. The post-freeze
# report used the decimal reader to reopen the ten-digit quantities and
# the nuclear table. Cross-check the 37f rerun on those same keys.
path <- "../investigations/nuclear/results/lab100_enrichment.tsv.gz"
published <- as.data.table(tsv_decimal(path))
linked <- fread("37_nuclear/tables/lab100_enrichment.tsv.gz")
audit <- as.data.table(tsv_decimal(file.path(folder,"library_quantities_10g.tsv")))
records <- list()
for (label in c("raw","balanced")) for (pair in c("enhxenh","genexgene","labxlab","enhxgene")) {
    kind_id <- if (label=="raw") "raw" else "bal"
    pieces <- strsplit(pair,"x",fixed=TRUE)[[1]]
    x <- published[scale==label & source==pieces[1] & target==pieces[2]]
    current <- linked[scale==label & source==pieces[1] & target==pieces[2]]
    y <- audit[mask=="merged"&kind==kind_id&panel==pair]
    i <- y[x,on=.(library=sample,omit),which=TRUE]
    use <- which(!is.na(i))
    j <- current[x[use],on=.(sample,omit),which=TRUE]
    stopifnot(!anyNA(j),!anyDuplicated(i[use]))
    quantities <- c(preference="preference",uniform="uniform",supply="supply")
    if (label=="raw") quantities <- c(quantities,obs="O",unif_exp="U",cond_exp="M")
    for (a in names(quantities)) {
        b <- quantities[[a]]
        name <- if (a==b) a else paste(a,"vs",b)
        z <- y[[b]][i[use]]
        records[[length(records)+1L]] <- data.table(scale=label,panel=pair,quantity=name,library=x$sample[use],
             omit=x$omit[use],published=x[[a]][use],regenerated=current[[a]][j],audit=z,
             relative=abs(x[[a]][use]/z-1),relative_new=abs(current[[a]][j]/z-1))
    }
}
full <- rbindlist(records)
stopifnot(nrow(full)==2484L,max(full$relative_new)<5.01e-10)
stats <- full[,.(n=.N,max_rel_diff=max(relative)),by=.(scale,panel,quantity)]
checks$compare <- check_columns(stats,source_table("compare_astra_libraries"),
                "audit versus published nuclear estimates",c("scale","panel","quantity"),tolerance=1e-14,exact="n")
write_precise(full,"verification/contacts/39w34_linked.tsv.gz")
write_comparisons(checks,"39w34.tsv")
