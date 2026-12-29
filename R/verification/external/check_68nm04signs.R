# Rscript verification/external/check_68nm04signs.R
# A residual with zero within-tile sum has an identically zero mean.
# Locate every direction change at full precision and in the exported
# summaries, including interval endpoints and secondary contrasts.
source("68_amount/estimate_slopes.R")
source("verification/external/nano_compare.R")
data.table::setDTthreads(1L)
arrays <- "verification/external/iterations/68/projections"
flips <- release <- list()
for (name in sub("[.]rds$","",list.files("68_amount/fits",pattern="[.]rds$"))) {
  a <- readRDS(file.path("68_amount/fits",paste0(name,".rds")))
  b <- read_npz(file.path(arrays,paste0(name,".npz")))
  x <- simplify2array(a$estimates)
  y <- aperm(b$coefficients,c(2,3,4,1))
  hits <- which(sign(x)!=sign(y),arr.ind=TRUE)
  if (!nrow(hits)) next
  flips[[name]] <- data.frame(a$meta[hits[,4],fit_fields],omit=c("full",autosomes)[hits[,1]],
      parameter=b$parameter[hits[,2]],outcome=b$outcome[hits[,3]],current=x[hits],reference=y[hits],
      row.names=NULL)
}
events <- do.call(rbind,flips)
write_precise(events,"verification/external/68nm04_signs.tsv.gz")
print(table(events$parameter,events$outcome))
print(max(abs(events$current),abs(events$reference)))

keys <- c("group","kind","version","sample","model","predictor","outcome")
for (stage in names(stages)) for (label in c("slopes","differences")) {
  file <- paste0(stage,"_",label,".tsv.gz")
  a <- read_tsv(file.path(amount_tables,file))
  b <- read_tsv(file.path(nano_reference,file))
  token <- function(z) do.call(paste,c(z[keys],sep="|"))
  i <- match(token(a),token(b))
  stopifnot(!anyNA(i),!anyDuplicated(i))
  for (field in interval_fields) {
    hit <- which(sign(a[[field]])!=sign(b[[field]][i]))
    if (length(hit)) release[[paste(file,field)]] <- data.frame(stage,field,a[hit,keys],current=a[[field]][hit],
          reference=b[[field]][i[hit]],row.names=NULL)
  }
}
thresholds <- do.call(rbind,release)
print(table(thresholds$model,thresholds$outcome))
print(max(abs(thresholds$current),abs(thresholds$reference)))
write_precise(thresholds,"verification/external/68nm05_signs.tsv.gz")
stopifnot(all(events$parameter=="level mean"),all(events$outcome=="composition"),all(events$kind=="dyad"),
          all(thresholds$model=="level"),all(thresholds$outcome=="composition"),all(thresholds$kind=="dyad"))
