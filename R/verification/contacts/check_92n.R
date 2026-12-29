# Rscript verification/contacts/check_92n.R
source("verification/contacts/compare.R")
source("22_ubiquitin/bin_annotations.R")
root <- "../reviews/opus_audit/upstream"
out <- "92_provenance/tables/heldout"
get <- function(name) fread(file.path(out,paste0(name,".tsv")),colClasses=list(character="date"))
ref <- function(name) fread(file.path(root,"results",paste0("heldout_ub_",name,".tsv")),
                         colClasses=list(character="date"))
checks <- list()
# Compare assignments to the independently checked bin maps from 22a.
# Chapter 22's measurement checks exhaustively compare these to the NPZ.
validation <- rbindlist(lapply(mouse_autosomes,function(chr) {
    rules <- readRDS(file.path(out,"labels",paste0(chr,".rds")))
    original <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))
    stopifnot(length(rules)==9L,all(lengths(rules)==length(original$lab)))
    data.table(chrom=chr,mismatched_bins=sum(as.integer(rules$orig)!=original$lab))
}))
expected <- fread(file.path(root,"results/heldout_ub_validation.tsv"))
setnames(expected,1L,"chrom")
checks$original <- check_columns(validation,expected,"initial labels",keys="chrom")
x <- fread(file.path(out,"label_changes.tsv"))
territory <- dcast(x,rule~after,value.var="bins",fun.aggregate=sum)
log <- readLines(file.path(root,"logs/heldout_ub_classes.log"))
lines <- grep(" territory bins:",log,value=TRUE)
old <- rbindlist(lapply(lines,function(line) {
    counts <- as.numeric(regmatches(line,gregexpr("(?<=: )[0-9]+",line,perl=TRUE))[[1]])
    stopifnot(length(counts)==8L)
    cbind(rule=sub(" .*","",line),as.data.table(as.list(setNames(counts,class_names))))
}))
checks$areas <- check_columns(territory[rule %in% old$rule],old,"all support territories",keys="rule")
unions <- x[startsWith(rule,"U_"),.(ub=sum(bins[after=="ub_other"]),changed=sum(bins[before!=after])),by=rule]
checks$unions <- check_columns(unions,data.table(rule=c("U_A","U_B","U_C"),ub=c(996104,976100,934686),
            changed=c(21127,1452765,1403978)),"alternative unions",keys="rule")
current <- get("library_counts")
expected <- ref("counts")
wide <- dcast(melt(current[!startsWith(rule,"U_")],id.vars=c("public_name","date","genotype","rule"),
       measure.vars=class_names),public_name+date+genotype~rule+variable,value.var="value")
checks$counts <- check_columns(wide,expected,"whole-library vote counts",keys="public_name")
# Both versions use double-precision log2 ratios of the same integer
# counts and equal date weights. Keep membership and direction exact.
for (tag in c("vote","union")) {
    a <- get(paste0(tag,"_effects"))
    b <- ref(if (tag=="vote") "effects" else "union_effects")
    checks[[tag]] <- check_columns(a,b,paste(tag,"date effects"),keys=c("date","labels"),tolerance=1e-12)
    fields <- which(vapply(b,is.numeric,logical(1)))
    for (i in fields) {
        set(a,j=names(b)[i],value=sign(a[[names(b)[i]]]))
        set(b,j=i,value=sign(b[[i]]))
    }
    checks[[paste0(tag,"_sign")]] <- check_columns(a,b,paste(tag,"signs"),keys=c("date","labels"))
}
x <- get("selection_bias")
checks$bias <- check_columns(x[,lapply(.SD,function(z) round(mean(z),4)),.SDcols=setdiff(names(x),"date")],
          data.table(quiet=.0024,ub_other=-.0303,flank=.0053,me3_only_minus_quiet=-.0024),
          "mean in-sample bias")
write_comparisons(checks,"92n.tsv")
