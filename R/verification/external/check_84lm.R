# Rscript verification/external/check_84lm.R
# Verify both plotting geometries and independently evaluate each
# estimate by chromosome totals as in synthesis/code/verify.py.
# Printed positions are exact at the eight-digit input boundary.
# Allow 1e-13 for decimal point offsets and 5e-5 page point for the
# float32 PDF coordinates. Omission means use 1e-10 absolute error.
source("verification/core/compare.R")
source("84_spatial_recount/recount_design.R")
data.table::setDTthreads(1L)
figures <- file.path(audit_root,"figures")
old <- "../synthesis/data"
replay <- "verification/external/iterations/84/position"
tests <- list()
shown <- read_tsv(file.path(figures,"position.tsv"))
full <- read_tsv(file.path(figures,"position_complete.tsv"))
tests$position <- compare_tables(shown,file.path(old,"position.tsv"),"position")
tests$original <- compare_tables(shown,file.path(replay,"source.tsv"),"source plot")
points <- function(folder) {
  d <- data.table::fread(file.path(folder,"points.tsv"),sep="\t",colClasses=c(text="character"),data.table=FALSE)
  d$top <- as.logical(d$top)
  d
}
tests$points <- compare_tables(points(figures),points(replay),"rendered data",c("comparison","zone","pool"),
                               c("x","pool_x"),1e-13)
brief <- read_tsv(file.path(figures,"brief.tsv"))
p <- data.frame(y=brief$y,lo=brief$lower,hi=brief$upper,x=brief$center)
tests$brief <- compare_tables(p,file.path(replay,"brief.tsv"),"page 2",NULL,c("x","lo","hi"),5e-5)

# Check the distinct window count across assignments and the DNA offsets.
map <- read_panel_map()
a <- raw_windows()
b <- four_groups()
masks <- panel_masks()
n <- tapply(a$row,a$group,function(x) length(unique(x)))
stopifnot(n["KR"]==761L,n["Ac"]==2733L,sum(masks$main)==13221L,
          all(masks$main[match(b$row,masks$row)]),all(table(b$group,b$fold,b$rot)>0L))
pools <- read.delim("45_acquisition/tables/libraries.tsv")
assignments <- transfer_map()
control <- pools[match(assignments$adult_control,pools$sample_id), ]
lookup <- setNames(control$offset-8L,assignments$column)
stopifnot(all(pools$offset==0:15),all(control$batch!=assignments$adult_screen),
          all(pools$offset[match(assignments$adult_mutant,pools$sample_id)]==12L+lookup))

# In this check we subtract the weighted contribution and mass of
# each chromosome from their respective totals. The resulting
# omissions are calculated before averaging over allocations.
a$pair <- unname(lookup[a$assignment])
ord <- split(a,a$assignment)
ord <- lapply(ord,function(d) transform(d,allocation=match(assignment,sort(unique(a$assignment[a$pair==pair[1]])))-1L))
window <- dplyr::bind_rows(ord)[c("row","group","allocation","pair","weight")]
peak <- dplyr::bind_rows(lapply(c(1L,3L),function(k)
    data.frame(b[c("row","group")],allocation=b$rot,pair=k-b$fold,weight=b$w)))
sets <- rbind(window,peak)
sets$i <- match(sets$row,map$row)
sets$chr <- map$chr_n[sets$i]
by_pair <- split(sets,list(sets$group,sets$pair,sets$allocation),drop=TRUE)
reconstruct <- function(zone) {
  tab <- panel_dna(zone)
  stopifnot(identical(tab$row,map$row))
  pieces <- lapply(by_pair,function(d) {
    k <- d$pair[1]
    v <- tab[[paste0("T",12L+k)]][d$i]-tab[[paste0("T",8L+k)]][d$i]
    contribution <- rowsum(cbind(value=d$weight*v,w=d$weight),d$chr)
    part <- matrix(0,20L,2L)
    part[as.integer(rownames(contribution))+1L, ] <- contribution
    remaining <- -sweep(part,2L,colSums(part))
    data.frame(zone,group=d$group[1],pair=k,allocation=d$allocation[1],drop=0:19,
               change=remaining[,1]/remaining[,2])
  })
  dplyr::bind_rows(pieces)
}
individual <- dplyr::bind_rows(lapply(c("core","mid","outer"),reconstruct))
tests$individual <- compare_tables(individual,read_parquet(file.path(replay,"positions.parquet")),
                     "individual omissions",c("zone","group","pair","allocation","drop"),"change",1e-10)
calculate <- function(i) {
  means <- function(g) {
    s <- individual[individual$group==g & individual$zone==full$zone[i], ]
    tapply(s$change,list(s$drop,s$pair),mean)
  }
  arms <- strsplit(full$comparison[i],"_vs_",fixed=TRUE)[[1]]
  v <- means(arms[1])
  if (length(arms)==2L) v <- v-means(arms[2])
  center <- rowMeans(v)
  se <- sqrt(18)*sqrt(mean((center[-1]-mean(center[-1]))^2))
  half <- se*qt(.975,18)
  data.frame(effect=center[1],lo=center[1]-half,hi=center[1]+half,
             F1=v[1,1],F2=v[1,2],M1=v[1,3],M2=v[1,4],row.names=NULL)
}
est <- dplyr::bind_rows(lapply(seq_len(nrow(full)),calculate))
tests$direct <- compare_tables(est,full[names(est)],"full estimates",NULL,names(est),1e-10)
tests$printed <- compare_tables(est,shown[names(est)],"original print",NULL,names(est),2e-6)
stopifnot(all(nrow(individual)==24000L))
write_precise(data.frame(shown[c("comparison","zone")],est),"verification/external/84lm_omissions.tsv")
save_comparison(do.call(rbind,tests),"verification/external/84lm.tsv")
