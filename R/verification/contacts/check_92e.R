# Rscript verification/contacts/check_92e.R
source("verification/contacts/compare.R")
main <- "../reviews/opus_audit/code_main"
up <- "../reviews/opus_audit/upstream"
base <- "92_provenance/tables/compartment"
read <- function(folder,name) {
    path <- file.path(folder,name)
    fields <- names(fread(path,nrows=0L))
    char <- intersect(c("date","unit"),fields)
    fread(path,na.strings=c("","NA"),colClasses=if (length(char)) list(character=char) else NULL)
}
new <- function(f) read(base,f)
j <- function(f) read(file.path(main,"results"),f)
v <- function(f) read(file.path(main,"verify/results"),f)
u <- function(f) read(file.path(up,"results"),f)
w <- function(f) read(file.path(up,"verify/results"),f)
# Exact membership and genomic assignment. Double precision arithmetic
# for log shares, products and weighted means over at most 30 cells.
means <- function(a,b,tag,by,fields=NULL) check_columns(a,b,tag,keys=by,fields=fields,tolerance=1e-11,
      exact=c("n","n_units","n_neg","n_units_all","n_neg_all","n_used","n_q30","cells","bins"))
checks <- list()
key <- c("name","pc_ref","cls","pcq","dist")
for (type in c("fixedfrag","cleanonly")) {
    folder <- paste0("compartment_",type)
    cells <- new("clean_counts.tsv.gz")
    marks <- if (type=="fixedfrag") c("ub","ac","me3","ring1b") else c("ub","me3","ring1b")
    for (k in marks) {
        path <- paste0("counts_",k,".tsv.gz")
        expected <- j(file.path(folder,path))
        actual <- if (type=="fixedfrag") read("22_ubiquitin/tables/compartment",path) else cells[mark==k]
        checks[[paste(type,k)]] <- check_columns(actual,expected,paste(type,k),keys=key)
    }
    label <- if (type=="fixedfrag") "all" else "clean"
    checks[[folder]] <- check_columns(new("territory.tsv")[territory==label],
        j(file.path(folder,"territory_bins.tsv")),paste(label,"territory"),keys=c("cls","pcq","dist"))
}
matched <- new("matched_summary.tsv")
key <- c("focal","pc","mark","age")
for (kind in c("half","fixed","clean")) {
    suffix <- switch(kind,half="original_rerun",fixed="fixedfrag",clean="cleanonly")
    checks[[suffix]] <- means(matched[version==kind],j(paste0("matched_contrasts_",suffix,".tsv")),
                                   paste("weighted class effects",kind),key)
}
checks$pairs <- means(new("comparison_pairs.tsv"),j("matched_contrasts_compare.tsv"),"half to fixed",key)
checks$clean <- means(new("comparison_clean.tsv"),j("matched_contrasts_clean_compare.tsv"),"all to clean",key)
prefix <- "compartment_cre_ub_ring1b_"
checks$cells <- check_columns(new("cre_cells.tsv.gz"),u(paste0(prefix,"counts.tsv.gz")),"mask assignments",
                   keys=c("name","cls","pcq","dist","cre"))
checks$territory <- check_columns(new("cre_territory.tsv"),u(paste0(prefix,"territory.tsv")),"transgene territory",
                   keys=c("cls","pcq","dist","cre"))
checks$m <- means(new("cre_matched.tsv"),u(paste0(prefix,"matched.tsv")),"masked comparisons",c(key,"version"))
checks$s <- means(new("cre_summary.tsv"),u(paste0(prefix,"summary.tsv")),"quiet strata",
                  c("mark","age","pcq","dist","table","version"))
checks$strict <- means(new("strict_pairs.tsv"),v("matched_fullpairs_units.tsv"),"nonzero every library",
                       c("mark","focal","pc","unit","source"))
checks$strict_summary <- means(new("strict_summary.tsv"),v("matched_fullpairs_summary.tsv"),"strict summary",
                       c("mark","focal","pc","source"))
checks$left <- means(new("ring_left_units.tsv"),w("ring1b_matched_units.tsv"),"positive TLEN mate",
                       c("unit","focal","kind"))
checks$left_summary <- means(new("ring_left_summary.tsv"),w("ring1b_matched_summary.tsv"),"left mate summary",
                       c("focal","kind"))
a <- new("containment.tsv")[rank==1L]
b <- v("matched_fullpairs_libraries.tsv")[mark=="ring1b"]
setnames(b,"full","source")
checks$keys <- check_columns(a,b,"chr19 inferred full BAM mapping",keys="name",fields=c("containment","source"))
checks$ring <- means(new("ring_retention.tsv"),u("ring1b_dedup_libraries.tsv"),"RING1B QC",c("name","version"))
checks$ring_eff <- means(new("ring_units.tsv"),u("ring1b_dedup_unit_effects.tsv"),"RING1B labels",c("unit","version"))
checks$ring_match <- means(new("ring_matched.tsv"),u("ring1b_dedup_matched.tsv"),"RING1B alternative maps",c(key,"version"))
write_comparisons(checks,"92e.tsv")
