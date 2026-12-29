# Check all reported measurements and pair contrasts. Following the RNA
# and contact analysis tolerances, allow 1e-9 absolute + 1e-10 relative
# for OLS quantities, 2e-9 + 2e-10 relative for Student interval limits.
# The summit log heights and means use the original float32 precision,
# so their reported point estimates must recover the same binary values.
source("verification/contacts/compare.R")
reference <- "../investigations/polycomb/results"
out <- "29_contacts/tables"
checks <- list()
signed <- list()
for (file in c("zic_effects.tsv.gz","zic_summit_effects.tsv","zic_mark_sides.tsv","zic_summit_comparison.tsv")) {
  a <- fread(file.path(out,file),na.strings="NA")
  b <- fread(file.path(reference,file),na.strings="NA")
  ids <- if (file=="zic_mark_sides.tsv") c("region","ref","mark","age","measure") else
    if (file=="zic_summit_comparison.tsv") c("left","right","stage","mark","scale") else
      c("region","stage","mark","units")
  stopifnot(identical(names(a),names(b)),identical(a[,..ids],b[,..ids]))
  exact <- c("n_per_group","strata","n","ncg","lt","gt")
  checks[[file]] <- check_columns(a,b,file,ids,setdiff(names(b),c("low","high")),
                                 exact=exact,tolerance=1e-9,relative=1e-10)
  checks[[paste(file,"interval")]] <- check_columns(a,b,paste(file,"interval"),ids,c("low","high"),
                                          tolerance=2e-9,relative=2e-10)
  if (file=="zic_summit_effects.tsv") {
    checks$binary <- check_columns(a[units!="fraction"],b[units!="fraction"],"summit float32",ids,
                                   c("control","mutant","effect"))
  }
  slope <- if ("delta" %in% names(a)) "delta" else "effect"
  signed[[file]] <- data.table(file,n=nrow(a),change=sum(sign(a[[slope]])!=sign(b[[slope]]),na.rm=TRUE),
       low=sum(sign(a$low)!=sign(b$low),na.rm=TRUE),high=sum(sign(a$high)!=sign(b$high),na.rm=TRUE))
}
decisions <- rbindlist(signed)
print(decisions)
fwrite(decisions,"verification/contacts/29z1415_signs.tsv",sep="\t")
write_comparisons(checks,"29z1415.tsv")
stopifnot(all(decisions$change+decisions$low+decisions$high==0))
