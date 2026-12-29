# Record signs separately from tolerances where an adjusted contrast
# is algebraically forced to zero by the design. A reversal of any
# nonzero contrast or of any interval endpoint still fails the check.
side_signs <- function(label,file,keys,fields,balanced) {
  x <- new(file)
  y <- old(file)
  setorderv(x,keys)
  setorderv(y,keys)
  stopifnot(all(vapply(keys,function(k)all(x[[k]]==y[[k]]),TRUE)))
  details <- rbindlist(lapply(fields,function(field) {
    fresh <- x[[field]]
    reference <- y[[field]]
    i <- which(sign(fresh)!=sign(reference))
    if (!length(i)) return(NULL)
    expected <- balanced(x,field)
    if (length(expected)==1L) expected <- rep(expected,nrow(x))
    cbind(x[i,..keys],data.table(quantity=field,actual=fresh[i],original=reference[i],
                                target_zero=expected[i]))
  }))
  cat(label,"sign differences",nrow(details),"\n")
  if (!nrow(details)) return(invisible(NULL))
  write_precise(details,file.path("verification/chromatin/fields",paste0(label,"_directions.tsv")))
  print(details[,.(n=.N,magnitude=max(abs(c(original,actual)))),by=.(quantity,target_zero)])
  bad <- details[!target_zero | abs(actual)>2e-10 | abs(original)>2e-10]
  if (nrow(bad)) {
    print(head(bad))
    stop("Unexplained direction differences")
  }
}
