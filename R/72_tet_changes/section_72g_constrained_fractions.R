# 72_tet_changes/section_72g_constrained_fractions.R
# Could low coverage alone raise the fitted 5hmCG fraction?
# Unit: a WT strand with hypothetical independent BS and OxBS depths.
# Inputs: 70b profiles, 71d–e support and windows, 72a and d memberships.
# Outputs: 72_tet_changes/tables/{lowdepth,depth_grid_check}.tsv and
# {depth_surface,depth_regions}.rds. These are conditional illustrations.
# Working directory: research/R
# Rscript 72_tet_changes/section_72g_constrained_fractions.R

suppressPackageStartupMessages(library(dplyr))
source("72_tet_changes/gene_groups.R")
source("shared/precision.R")
auto <- chromosomes
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
steps <- 500L
depths <- data.frame(BS=c(1L,1L,2L,2L,3L,5L),OxBS=c(1L,2L,1L,2L,3L,5L))
windows <- data.table::fread(file.path(pc_tables,"windows.tsv.gz"),data.table=FALSE)
panels <- readRDS(file.path(tet_tables,"element_groups.rds"))
bodies <- selected_genes()$primary
data.table::setDTthreads(1L)

# 1. BS measures S = M + H and OxBS measures M. The unconstrained
# H estimate can be negative. Truncating it at zero adds Mhat - Shat
# whenever OxBS retention is larger. Sum that gain over all possible
# outcomes at each depth. The true probabilities here are fixed to WT.
# At one read per channel only the event BS=0, OxBS=1 contributes.
grid <- (0:steps)/steps
expected_gain <- function(b,o) {
  extra <- matrix(0,length(grid),length(grid))
  for (i in 0:b) for (j in 0:o) {
    difference <- j/o-i/b
    if (difference<=0) next
    probability <- outer(dbinom(j,o,grid),dbinom(i,b,grid))
    extra <- extra+difference*probability
  }
  extra
}
surfaces <- list()
for (row in seq_len(nrow(depths))) {
  b <- depths$BS[row]
  o <- depths$OxBS[row]
  surfaces[[paste0("b",b,"o",o)]] <- expected_gain(b,o)
}
stopifnot(max(abs(surfaces$b1o1-outer(grid,1-grid)))<1e-14)
saveRDS(surfaces,file.path(tet_tables,"depth_surface.rds"))
print(vapply(surfaces,function(x) x[201,301],0))

# 2. At each eligible dyad average only the measured strands.
# WT M and S are promoted to double after the channel sum. The
# storage-precision convention for KO sums is retained separately.
per_chromosome <- function(chr) {
  support <- pc_support(chr)
  track <- pc_dna(chr)
  i <- which(support$common)
  pos <- support$pos[i]
  good <- as.matrix(support[i,c("plus","minus")])
  n <- rowSums(good)
  pair <- function(x,single=FALSE) {
    x[!good] <- 0
    total <- x[,1]+x[,2]
    if (single) total <- float32(total)
    total/n
  }
  m <- track$raw[i,,"wt","m"]
  h <- track$raw[i,,"wt","h"]
  s <- float32(m+h)
  m[] <- pmin(1,pmax(0,m))
  s[] <- pmin(1,pmax(0,s))
  tm <- track$raw[i,,"tk","m"]
  th <- track$raw[i,,"tk","h"]
  boundary <- function(m,h) (h==1) | (h==0 & (m==1 | m==0))
  measures <- list(wm=pair(m),ws=pair(s),tm=pair(tm,TRUE),ts=pair(float32(tm+th),TRUE),
              wt_vertex=pair(boundary(track$raw[i,,"wt","m"],h)),tk_vertex=pair(boundary(tm,th)))

  # 3. Use the nearest grid point, rounding half steps to even.
  # Check the approximation against the exact one-read expression,
  # then use that exact expression in the reported comparison.
  ix <- cbind(as.integer(round(m*steps))+1L,as.integer(round(s*steps))+1L)
  for (label in names(surfaces)) {
    gain <- matrix(surfaces[[label]][ix],ncol=2)
    measures[[label]] <- pair(gain)
  }
  exact <- pair(m*(1-s))
  gap <- abs(measures$b1o1-exact)
  stopifnot(max(gap)<.0021)
  audit <- data.frame(chrom=chr,n=length(gap),max_error=max(gap),pos=pos[which.max(gap)])
  measures$b1o1 <- exact
  query <- windows[windows$chrom==chr, ]
  rows <- window_means(pos,do.call(cbind,measures),query)
  cat(chr,nrow(rows),"regions and maximum grid error",max(gap),"\n")
  list(rows=rows,audit=audit)
}
pieces <- parallel::mclapply(auto,per_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(auto[bad[1]]," ",pieces[[bad[1]]])
detail <- bind_rows(lapply(pieces,"[[","rows"))
saveRDS(detail,file.path(tet_tables,"depth_regions.rds"))
write_precise(bind_rows(lapply(pieces,"[[","audit")),file.path(tet_tables,"depth_grid_check.tsv"))

# 4. Use the same anchor membership in the center and flank.
# The reported n is the average number of contributing dyads,
# while num is the number of regions receiving equal weight.
ordered <- function(window) {
  x <- detail[detail$window==window, ]
  x[order(x$id), ]
}
shared <- ordered("core")$n>0L & ordered("flank")$n>0L
results <- list()
for (window in c("gene","core","flank")) {
  x <- ordered(window)
  groups <- if (window=="gene") bodies else panels
  ok <- if (window=="gene") x$n>0L else shared
  fields <- setdiff(names(x),c("window","id"))
  for (name in names(groups)) {
    use <- groups[[name]] & ok
    averages <- colMeans(x[use,fields])
    m <- as.list(averages)
    results[[paste(window,name)]] <- data.frame(group=name,window,num=sum(use),
       observed_h=(m$ts-m$tm)-(m$ws-m$wm),observed_m=m$tm-m$wm,
       observed_s=m$ts-m$ws,m)
  }
}
summary <- bind_rows(results)
print(filter(summary,group %in% c("long_both","pc_early","pc_late","pc_both")) %>%
  select(group,window,num,observed_h,wt_vertex,tk_vertex,b1o1,b2o2,b5o5))
write_precise(summary,file.path(tet_tables,"lowdepth.tsv"))
cat("Saved conditional low-depth scenarios in",tet_tables,"\n")
