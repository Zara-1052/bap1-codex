# shared/binary64_text.R
# Reproduce TSV boundaries on a build where the intermediate decimal
# calculations use ordinary binary64. See the 70c precision audit.
# This reader is for finite decimal fields with optional exponent,
# as in the supplied regional tables. Missing values remain missing.
decimal64 <- function(text) {
  nonempty <- which(!is.na(text) & text!="NA" & nzchar(text))
  x <- text[nonempty]
  if (!all(grepl("^[+-]?[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$",x)))
    stop("Expected a finite decimal, optionally in scientific notation")
  before <- sub("[eE].*","",sub("^[+-]","",x))
  exponent <- integer(length(x))
  has_exp <- grepl("[eE]",x)
  exponent[has_exp] <- as.integer(sub(".*[eE]","",x[has_exp]))
  decimal <- as.integer(grepl(".",before,fixed=TRUE))
  digits <- gsub(".","",before,fixed=TRUE)
  count <- nchar(digits)
  places <- decimal*nchar(sub("^[^.]+[.]","",before))
  exponent <- exponent-places
  # Shortest decimal inputs here have at most 17 significant
  # digits. Round the integer significand once, as when adding
  # the last digit in a single multiply-add. Keep the sign apart.
  if (any(nchar(sub("^0+","",digits))>17L)) stop("Unexpected precision in decimal field")
  z <- as.numeric(digits)
  adjust <- which(exponent+count< -300L)
  if (length(adjust)) {
    for (j in seq_len(max(count[adjust]))) {
      i <- adjust[count[adjust]>=j]
      z[i] <- z[i]/10
    }
    exponent[adjust] <- exponent[adjust]+count[adjust]
  }
  power <- function(k) {
    n <- abs(k)
    scale <- 1
    unit <- 10
    while (n>0) {
      if (n%%2==1L) scale <- if (k< -307L) scale/unit else scale*unit
      n <- n%/%2L
      unit <- unit*unit
    }
    scale
  }
  distinct <- unique(exponent)
  scale <- vapply(distinct,power,0)[match(exponent,distinct)]
  divide <- exponent<0 & exponent>= -307
  z[divide] <- z[divide]/scale[divide]
  z[!divide] <- z[!divide]*scale[!divide]
  z[startsWith(x,"-")] <- -z[startsWith(x,"-")]
  output <- rep(NA_real_,length(text))
  output[nonempty] <- z
  output
}

# Determine significant digits for the 15-digit export. The intermediate
# scaled integer can end in zero after rounding. In that case the final
# formatting uses fewer digits. Preserve the original value until then.
print64 <- function(x) {
  take <- which(is.finite(x) & x!=0)
  r <- abs(x[take])
  power <- floor(log10(r))-14
  scale <- r
  i <- abs(power)<=22 & power<0
  scale[i] <- r[i]*10^(-power[i])
  j <- !i & power> -308
  scale[j] <- r[j]/10^power[j]
  k <- !i & !j
  scale[k] <- r[k]*1e303/10^(power[k]+303)
  scale[scale<1e14] <- 10*scale[scale<1e14]
  rounded <- round(scale)
  digits <- rep(15L,length(take))
  for (level in 1:15) {
    divisible <- which(rounded%%10==0)
    if (!length(divisible)) break
    digits[divisible] <- digits[divisible]-1L
    rounded[divisible] <- rounded[divisible]/10
    rounded[digits>15L-level] <- 1
  }
  out <- as.character(x)
  out[take] <- sprintf("%.*g",pmax(digits,1L),x[take])
  out
}

# The input and output helpers below leave keys, coordinates and
# missing indicators untouched. Only explicit numeric columns change.
read_fields64 <- function(path,fields) {
  d <- read.delim(path,colClasses=setNames(rep("character",length(fields)),fields),
                  check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="")
  for (k in fields) d[[k]] <- decimal64(d[[k]])
  d
}
write_fields64 <- function(x,path) {
  for (k in names(x)[vapply(x,is.double,TRUE)]) x[[k]] <- print64(x[[k]])
  write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE)
}
