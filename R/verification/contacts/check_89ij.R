# Rscript verification/contacts/check_89ij.R from research/R
# A return-flow scenario accepts control endpoint residuals below 1e-6,
# and its control and mutant inputs had 11 significant digits. Use a
# tighter 1e-8 point and rate bound, report every model decision exactly
# and list any change in numerical solver iteration counts separately.
source("verification/contacts/compare.R")
path <- "89_kinetics/tables"
native <- "verification/contacts/iterations/89/first"
original <- "../investigations/kinetics/results"
extra <- "verification/contacts/iterations/89/grid"
read_fit <- function(file,dir=path) {
  x <- fread(file.path(dir,file),na.strings="NA")
  if("a" %in% names(x)) setnames(x,c("a","b"),c("rate_a","rate_b"))
  x
}
keys <- c("direction","selection","unmeasured")
checks <- list()
for (dir in c(native,original)) {
  label <- basename(dir)
  scenarios <- read_fit("return_flow.tsv")
  archived <- read_fit("return_flow.tsv",dir)
  checks[[label]] <- check_columns(scenarios,archived,paste(label,"return flows"),keys,tolerance=1e-8,
                                   exact=c("initializations","roots"))
  signs <- function(x) x[,.(direction,selection,unmeasured,low=sign(h_miss_low),high=sign(h_miss_high))]
  checks[[paste(label,"sign")]] <- check_columns(signs(scenarios),signs(archived),
     paste(label,"sign of both error bounds"),keys)
  exact <- read_fit("exact_example.tsv")
  checks[[paste(label,"selected")]] <- check_columns(exact,read_fit("exact_example.tsv",dir),
     paste(label,"chosen transitions"),"direction",tolerance=1e-8,exact=c("initializations","roots"))
  curve <- function(location) {
    x <- read_fit("figure_paths.tsv",location)
    x[,point:=seq_len(.N),by=path]
    x
  }
  checks[[paste(label,"curves")]] <- check_columns(curve(path),curve(dir),
     paste(label,"trajectory coordinates"),c("path","point"),tolerance=1e-8)
}
# Retain solver changes caused by independently evaluated matrix
# exponentials or endpoint precision, even if both initializations agree.
starts <- read_fit("return_fits.tsv")[,attempt:=seq_len(.N),by=keys]
old <- read_fit("starts.tsv",extra)[,attempt:=seq_len(.N),by=keys]
checks$fits <- check_columns(starts,old,"two initializations",c(keys,"attempt"),
     fields=setdiff(names(old),"evaluations"),tolerance=1e-8,exact="accepted")
updates <- merge(starts,old,by=c(keys,"attempt"),suffixes=c("_R","_original"))
changes <- updates[evaluations_R!=evaluations_original]
write_precise(changes,"verification/contacts/89ij_iterations.tsv")
cat(nrow(changes),"different evaluation counts among",nrow(starts),"optimizations\n")
grid <- read_fit("return_grid.tsv.gz")[,step:=seq_len(.N)-1L,by=keys]
ref <- read_fit("grid.tsv.gz",extra)
checks$state <- check_columns(grid,ref,"251 states per return-flow scenario",c(keys,"step"),tolerance=1e-8)
grid[,sign_U:=sign(gap_U)]
ref[,sign_U:=sign(gap_U)]
checks$cross <- check_columns(grid,ref,"grid crossing signs",c(keys,"step"),fields="sign_U")
stopifnot(all(scenarios$control_error<2e-6),all(exact$mutant_error<1e-6),
          all(exact$control_error<1e-6),all(abs(exact$h_miss_low)<1e-6))
write_comparisons(checks,"89ij.tsv")
