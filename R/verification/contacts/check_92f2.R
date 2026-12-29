# Rscript verification/contacts/check_92f2.R
source("verification/contacts/compare.R")
out <- "92_provenance/tables/checks"
logs <- "../reviews/opus_audit/code_main/logs"
initial <- readLines(file.path(logs,"fixedfrag_change_bounds_inline_superseded.log"))
by_col <- strsplit(trimws(initial[12:25])," ")
old <- rbindlist(lapply(by_col,function(x) data.table(quantity=x[1],max_abs=as.numeric(x[2]))))
old <- old[!is.na(max_abs)]
a <- fread(file.path(out,"largest_changes.tsv"))
a[,max_abs:=round(max_abs,4)]
checks <- list(check_columns(a,old,"all inline changes",keys="quantity"))
limits <- fread(file.path(out,"matched_changes.tsv"))
checks$matched <- check_columns(limits[changed==TRUE,.(cells,maximum=round(maximum,4),n_sign_count)],
                         data.table(cells=64,maximum=.0149,n_sign_count=0),"matched P12 and RING1B")
groups <- fread(file.path(out,"group_changes.tsv"))
final <- groups[quantity %in% a[saved==TRUE,quantity]]
dates <- fread(file.path(out,"date_changes.tsv"))
checks$summary <- check_columns(data.table(reversals=sum(dates$reversed),n=nrow(dates),
                   largest=round(max(abs(final$difference)),4),cells=sum(limits$cells)),
                   data.table(reversals=1,n=16,largest=.0372,cells=96),"saved change bounds")
write_comparisons(checks,"92f2.tsv")
