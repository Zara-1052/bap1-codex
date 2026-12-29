# 57_alternatives/section_57x13_direct_recount.R
# Can a separate reader recover the products, moment limits and excess dispersion?
# Unit: one original strand slot, then a comparison on the selected CpGs.
# Inputs: original EM ZIP, 56a requests, 53d profiles, 57a sample order,
# and the 57x03 hazard polynomial.
# Outputs: 57_alternatives/tables/recount_depth.tsv, direct_checks.tsv and dispersion.tsv.
# Working directory: research/R
# Rscript 57_alternatives/section_57x13_direct_recount.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
folder <- "57_alternatives/tables"
archive <- Sys.getenv("BAP1_EM_ARCHIVE","../investigations/em_strands/input/cg_strands.zip")
panel <- readRDS("56_direction/tables/em_panel.rds")
scores <- readRDS("53_sequence/tables/profiles.rds")
export <- read.delim("57_em/tables/export.tsv")
coefficients <- subset(read.delim(file.path(folder,"hazard_coefficients.tsv")),d==8)
ids <- unique(export$sample)
pairs <- c("M1","M2","F1","F2")
stopifnot(identical(ids,paste0(rep(c("ctrl_","mut_"),each=4),pairs)))
files <- unzip(archive,list=TRUE)

# 1. Read each slot as three unsigned 16-bit numbers. The first two
# make one depth. The third is a percentage stored in hundredths.
# The variance of the observed proportion is estimated only at n>=2.
read_pair <- function(id) {
  name <- paste0(id,".bin")
  con <- unz(archive,name,open="rb")
  on.exit(close(con))
  size <- files$Length[match(name,files$Name)]
  stopifnot(size==12L*nrow(panel))
  bytes <- readBin(con,what="raw",n=size)
  raw <- matrix(readBin(bytes,what="integer",size=2L,n=size/2L,signed=FALSE,endian="little"),nrow=3L)
  n <- matrix(raw[1,]+65536*raw[2,],ncol=2,byrow=TRUE)
  m <- round(matrix(raw[3,],ncol=2,byrow=TRUE)*n/10000)
  p <- m/n
  p[n==0] <- NA_real_
  v <- p*(1-p)/(n-1)
  v[n<2] <- NA_real_
  stopifnot(all(colSums(n)==export$total_calls[export$sample==id]),all(n<10000),all(m<=n))
  list(p=p,n=n,m=m,variance=v)
}
calls <- setNames(lapply(ids,read_pair),ids)
depth <- Reduce(pmin,lapply(calls,function(x) pmin(x$n[,1],x$n[,2])))
a <- with(scores,profiles["forward",panel$code+1L,"A"]-profiles["reverse",panel$code+1L,"A"])
totals <- bind_rows(lapply(ids,function(id) data.frame(sample=id,strand=c("plus","minus"),
               total_calls=colSums(calls[[id]]$n),unique_c_calls=colSums(calls[[id]]$m))))
print(totals)
write_precise(totals,file.path(folder,"recount_depth.tsv"))

# 2. Within each original 500 bp window shift the next selected row
# upward. Keep only pairs with common support at depth three.
neighbor_test <- function(gain,c,m,opposite) {
  selected <- data.frame(row=which(gain),panel[gain,c("chrom","start")]) %>%
    group_by(chrom,start) %>% mutate(next_row=lead(row)) %>% filter(!is.na(next_row)) %>% ungroup()
  chosen <- filter(selected,depth[row]>=3,depth[next_row]>=3)
  i <- c(chosen$row,chosen$next_row)
  k <- c(chosen$next_row,chosen$row)
  values <- function(p) cbind(gap=p[i,1]-p[i,2],between=(rowSums(p[i,])-rowSums(p[k,]))/2)
  alt <- values(opposite)
  keep <- abs(alt[,1])>5e-12 & abs(alt[,2])>5e-12
  direction <- sign(alt[keep,1]*alt[keep,2])
  control <- values(c)[keep,]
  mutant <- values(m)[keep,]
  product <- mutant[,1]*control[,2]-control[,1]*mutant[,2]
  data.frame(adjacent_pairs=nrow(selected),directions=sum(keep),
     distinct_pairs=length(unique(pmin(i[keep],k[keep]))),residual=mean(1e4*direction*product))
}

# 3. Subtract the estimated read variance directly from the observed
# square. This route avoids the factorial-moment expansion of 57x06.
covariance_test <- function(gain,control,mutant) {
  i <- which(gain & depth>=3)
  a <- control$p[i,1]
  b <- control$p[i,2]
  x <- mutant$p[i,1]
  y <- mutant$p[i,2]
  v <- control$variance[i,]
  d2 <- (a-b)^2-rowSums(v)
  discordant <- x+y-2*x*y
  mixed <- (a-b)*(a+b-2*a*b)-v[,1]*(1-2*b)+v[,2]*(1-2*a)
  k <- .5*(d2*discordant-(x-y)*mixed)
  data.frame(covariance_floor_pp2=1e4*sum(k)/sum(d2),fraction_floor=2*sum(k)/sum(d2*discordant))
}

# 4. Use distinct count pairs. Enumerate ways to draw k modified
# and 8-k unmodified calls directly for every observed combination.
exposure_test <- function(gain,control,mutant) {
  i <- which(gain & abs(a)>=2 & pmin(control$n[,1],control$n[,2],mutant$n[,1],mutant$n[,2])>=8)
  evaluate <- function(lib,side) {
    n <- lib$n[cbind(i,side)]
    m <- lib$m[cbind(i,side)]
    key <- 10000*n+m
    unique <- which(!duplicated(key))
    probabilities <- vapply(0:8,function(k)
        choose(m[unique],k)*choose(n[unique]-m[unique],8-k)/choose(n[unique],8),numeric(length(unique)))
    stopifnot(max(abs(rowSums(probabilities)-1))<1e-10)
    values <- probabilities%*%as.matrix(coefficients[c("weighted_hazard","weight")])
    values[match(key,key[unique]),]
  }
  side <- 1L+(a[i]<0)
  cf <- evaluate(control,side)
  co <- evaluate(control,3L-side)
  mf <- evaluate(mutant,side)
  mo <- evaluate(mutant,3L-side)
  plus <- mf[,1]*co[,1]*mo[,2]*cf[,2]
  minus <- mo[,1]*cf[,1]*mf[,2]*co[,2]
  data.frame(sites=length(i),log2_cross=log2(sum(plus)/sum(minus)))
}
results <- list()
for (pair in pairs) for (early in 1:2) {
  screen <- paste0(early,3L-as.integer(substr(pair,2,2)))
  gain <- panel$tail & panel[[paste0("gain",screen)]]
  control <- calls[[paste0("ctrl_",pair)]]
  mutant <- calls[[paste0("mut_",pair)]]
  opp <- paste0("ctrl_",if (startsWith(pair,"M")) "F" else "M",substr(pair,2,2))
  results[[length(results)+1L]] <- data.frame(pair,screen,
     neighbor_test(gain,control$p,mutant$p,calls[[opp]]$p),covariance_test(gain,control,mutant),
     exposure_test(gain,control,mutant))
}
direct <- bind_rows(results)
print(direct)
write_precise(direct,file.path(folder,"direct_checks.tsv"))

# 5. Compare male and female measurements with the variance expected
# under independent binomial sampling across pools and strands.
one_sex <- function(sex,batch,genotype,i) {
  control <- calls[[paste0("ctrl_",sex,batch)]]
  mutant <- calls[[paste0("mut_",sex,batch)]]
  if (genotype=="change") return(list(value=mutant$p[i,]-control$p[i,],
                    variance=control$variance[i,]+mutant$variance[i,]))
  lib <- if (genotype=="ctrl") control else mutant
  list(value=lib$p[i,],variance=lib$variance[i,])
}
dispersion <- list()
weights <- list(gap=c(1,-1),mean=c(.5,.5))
for (batch in 1:2) for (early in 1:2) {
  screen <- paste0(early,3-batch)
  gain <- panel$tail & panel[[paste0("gain",screen)]]
  groups <- list(gain=gain,strong_A=gain & abs(a)>=2,loss=panel$tail & panel[[paste0("loss",screen)]],
                 stable=panel$background & panel[[paste0("stable",screen)]])
  for (group in names(groups)) for (genotype in c("ctrl","mut","change")) {
    i <- which(groups[[group]] & depth>=3L)
    m <- one_sex("M",batch,genotype,i)
    f <- one_sex("F",batch,genotype,i)
    for (contrast in names(weights)) {
      weight <- weights[[contrast]]
      observed <- mean(((m$value-f$value)%*%weight)^2)
      noise <- mean((m$variance+f$variance)%*%(weight^2))
      dispersion[[length(dispersion)+1L]] <- data.frame(group,batch,screen,genotype,contrast,sites=length(i),
         observed=1e4*observed,binomial=1e4*noise,residual=1e4*(observed-noise),ratio=observed/noise)
    }
  }
}
table <- bind_rows(dispersion)
print(table %>% filter(group=="strong_A",contrast=="gap",genotype=="change") %>%
     group_by(batch) %>% summarise(across(c(observed,binomial,residual,ratio),mean)))
write_precise(table,file.path(folder,"dispersion.tsv"))
cat(nrow(table),"dispersion estimates saved in",folder,"\n")
