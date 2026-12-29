# Rscript verification/external/check_68od04report.R
# Compare every field in the short fixed-odds table. Preserve the
# earlier endpoint printed in strand.md beside the direct rounding.
source("verification/external/nano_compare.R")
source("68_odds/discordant_products.R")
x <- read_tsv(file.path(odds_tables,"odds.tsv"))
x <- subset(x,group=="both" & sample=="mice" & role=="both_reps")
old <- readLines("../investigations/nanopore/strand.md")
lines <- grep("^\\| (8|10|12) \\|",old,value=TRUE)
stopifnot(length(lines)==3L)
diff <- lapply(lines,function(line) {
  fields <- trimws(strsplit(line,"|",fixed=TRUE)[[1]])
  n <- as.integer(fields[2])
  reported <- as.numeric(strsplit(gsub(",(?=[0-9]{3})","",line,perl=TRUE),"[^0-9.]+")[[1]][-1])
  z <- x[x$length==n,]
  cols <- c("value","lo","hi")
  t <- z[z$channel=="T_vs_C",]
  h <- z[z$channel=="H_vs_M",]
  computed <- c(n,t$shared_words_min,t$count_gain_min,t$count_loss_min,
                unlist(t[cols],use.names=FALSE),unlist(h[cols],use.names=FALSE))
  corrected <- round(computed,3)
  stopifnot(length(reported)==length(computed))
  data.frame(width=n,field=c("length","shared","gain","loss",paste0("T_",cols),paste0("H_",cols)),
             reported,computed,corrected,changed=reported!=corrected)
})
result <- do.call(rbind,diff)
print(subset(result,changed))
write_precise(result,"68_odds/historical/strand_table.tsv")
cat(nrow(result),"numeric entries checked, including every count\n")
