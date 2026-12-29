# Rscript verification/external/read_53_68.R
# Execute just the published R examples from the R project directory.
# These examples are written for reading after the analyses, with no
# writes back into any study directory.
for (file in c("53_sequence","55_regulatory","56_direction","57_em","68_nanopore")) {
  text <- readLines(file.path(file,"README.md"))
  begin <- which(text=="```r")
  close <- which(text=="```")
  for (i in begin) {
    code <- text[(i+1L):(min(close[close>i])-1L)]
    env <- new.env()
    cat(file,i,"\n")
    for (statement in parse(text=code)) {
      result <- withVisible(eval(statement,envir=env))
      if (result$visible) print(result$value)
    }
  }
}
