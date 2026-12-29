# Rscript verification/external/read_56sa.R
# Execute just the published R examples from the R project directory.
# These examples are written for reading after the analyses, with no
# writes back into any study directory.
for (file in "56_strand_audit") {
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
