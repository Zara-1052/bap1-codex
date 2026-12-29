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
source("verification/chromatin/three_marks.R")
# The direct per-base route requires exact identities, counts and
# decisions. Decimal transforms allow 1e-10. Model verification
# permits 1e-9 absolute plus 1e-10 relative for t quantiles.
compare_tables("29re18_sources",new("residue_recount_sources.tsv"),old("residue_recount_sources.tsv"),
   c("field","key"),"mean_raw",atol=1e-10)
x <- new("residue_recount_values.tsv.gz")
y <- old("residue_recount_values.tsv.gz")
stopifnot(identical(x$landmark,y$landmark),identical(x$id10,y$id10))
numeric <- setdiff(re_numeric(y),grep("_N$",names(y),value=TRUE))
compare_tables("29re21_values",x,y,"landmark",numeric,atol=1e-10)
compare_tables("29re21_errors",new("residue_recount_errors.tsv"),old("residue_recount_errors.tsv"),
              c("source","field"),"maximum",atol=1e-12)
assignments <- new("residue_refit_partitions.tsv")
old_w <- new("residue_increment_weights.tsv.gz")[criterion=="K36me2" & method=="plus"]
old_s <- new("residue_increment_effects.tsv")[criterion=="K36me2" & method=="plus" &
                                         library_set=="held" & arm=="difference"]
current <- new("residue_refit_weights.tsv")[group=="all"]
now <- new("residue_refit_groups.tsv")[group=="all"]
stopifnot(identical(current$id10,old_w$id10),identical(old_s$age,now$age),
    max(abs(current$high-old_w$higher),abs(current$other-old_w$comparison))<2e-6,
    max(abs(now$estimate-old_s$estimate),abs(now$low-old_s$low),abs(now$high-old_s$high),
          abs(now$df-old_s$df))<2e-6)
earlier <- file.path(reference,"../earlier/residue_sources")
keys <- list(groups=c("group","age"),partitions="split",weights=c("group","landmark"))
limits <- list(estimate=0,low=0,high=0,early=0,adult=0,age=0)
for (name in names(keys)) {
  recent <- paste0("residue_refit_",name,".tsv")
  first <- paste0("first_",name,".tsv")
  z <- new(recent)
  vars <- setdiff(re_numeric(z),c("assignments","upper","comparison","down_high","down_low","n_high",
                                 "n_other","down_other","split"))
  compare_tables(paste0("29re22_",name),z,old(recent),keys[[name]],vars,1e-9,1e-10,
             thresholds=if (name=="weights") list(high=0,other=0) else limits)
  original <- record(earlier,first)
  if (name=="groups") {
    compare_tables("29re23_prior_header",record("29_residue/historical","first_groups.tsv"),
                    original,keys[[name]],vars,1e-9,1e-10)
    setnames(original,c("high.1","other"),c("n_high","n_other"))
  }
  compare_tables(paste0("29re23_header_",name),original,old(recent),keys[[name]])
}
bad <- record("29_residue/historical","track_column.tsv")
stopifnot(nrow(bad)==24L,all(bad$matches),all(bad$attribute=="PlotAccessor"))
id <- record("29_residue/historical","gc_width.tsv")
prior_error <- readLines("../investigations/polycomb/logs/residue_recount_checked.log")
stopifnot(any(grepl("0.23163763890115",prior_error,fixed=TRUE)),
          abs(max(abs(id$change))-.23163763890115)<1e-12,
          !any(record("29_residue/historical","gc_effects.tsv")$decision_changed))
cat("Independent verification of all 109440 pattern codes and 144 fits, prior GC scope and header.\n")

# Compare four plotted tables including sample x positions,
# adjusted means and marker positions, plus the 24 displayed flags.
fig_keys <- list(combinations="code",samples="public_name",locations=c("group","location"),increment=c("group","age"))
for (name in names(fig_keys)) {
  file <- paste0("residue_plot_",name,".tsv")
  fresh <- new(file)
  fields <- setdiff(re_numeric(fresh),c("n","down","code","age_days"))
  compare_tables(paste0("29re24_",name),fresh,old(file),fig_keys[[name]],fields,
                 atol=1e-9,rtol=1e-10,thresholds=list(estimate=0,low=0,high=0,score=0))
}
flags <- new("residue_plot_symbols.tsv")
for (k in 1:3) {
  values <- flags[mark==c("K27me1","K36me3","K36me2")[k]]
  stopifnot(all(values$active==(bitwAnd(values$code,c(4L,2L,1L)[k])>0L)),
       all(values$x==c(-.48,-.28,-.08)[k]),all(values$y==7:0))
}
pdf <- "29_residue/figures/three_marks.pdf"
stopifnot(file.size(pdf)>1000,file.size("29_residue/figures/three_marks.png")>1000)
content <- paste(system2("pdftotext",c(pdf,"-"),stdout=TRUE),collapse=" ")
for (label in c("Three intragenic histone changes","35 / 44","41","660","H3K36me2","144 overlapping assignments"))
  stopifnot(grepl(label,content,fixed=TRUE))
cat("All displayed records, symbols and figure labels checked.\n")
