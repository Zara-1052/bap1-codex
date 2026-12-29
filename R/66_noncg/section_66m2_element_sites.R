# 66_noncg/section_66m2_element_sites.R
# Which CH sites were measured at individual element centers and in the flanks?
# Unit  one selected center and four disjoint distance zones for a pilot or pair
# Inputs  66m1 selected elements, 66d2 measured CH fractions and the 66h1 matcher
# Outputs  66_noncg/spatial/chr*.rds with all triplet classes for each contrast
# Working directory  research/R. Rscript 66_noncg/section_66m2_element_sites.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/shared_non_cg.R")
setDTthreads(1L)
out <- "66_noncg/spatial"
target <- readRDS(file.path(out,"intervals.rds"))
autosomes <- paste0("chr",1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste(autosomes,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(targets %in% autosomes))
radius <- c(200L,500L,2000L,5000L)
zones <- c("core","inner","flank","outer")
# 66m2.1  Start with nested windows and remove the included inner parts
# The first interval is 401 bp. Each subsequent addition has two sides.
# The 3,000 bp flank spans bases 501 to 2,000 on both sides.
zone_totals <- function(p,c,v,windows) {
    x <- pair_totals(p,c,v,windows$cuts,windows$start,windows$end)
    split <- function(values) {
        z <- array(values,dim = c(windows$n,length(zones),length(pair_contexts)),
                   dimnames = list(NULL,zones,pair_contexts))
        z[,2:4,] <- z[,2:4,] - z[,1:3,]
        z
    }
    n <- split(x$n)
    amount <- split(x$d)
    stopifnot(all(n >= 0L),all(abs(amount) <= n + 1e-7))
    list(n = n,m = amount)
}
# 66m2.2  Measure each mouse separately and compare the actual intersections
# in the six pairs. Within-genotype pairs quantify a background difference.
for (ch in targets) {
    rows <- target[chrom == ch]
    left <- outer(rows$center,radius,"-")
    right <- outer(rows$center,radius,"+") + 1L
    cuts <- sort(unique(c(0L,left,right,.Machine$integer.max)),method = "radix")
    windows <- list(start = match(left,cuts),end = match(right,cuts),n = nrow(rows),cuts = cuts)
    stopifnot(min(left) >= 0L,all(right[,1]-left[,1] == 401L))
    records <- list(id = rows$id)
    for (method in pilot_methods) {
        mice <- list()
        for (i in 1:4) {
            x <- read_pilot_sites(ch,paste(method,pilot_mice[i],sep = "_"))
            x$c <- pair_code[x$c+1L]
            mice[[i]] <- x
            z <- zone_totals(x$p,x$c,x$v,windows)
            records[paste0(method,"_s",i-1L,c("_n","_m"))] <- z
        }
        for (k in 1:6) {
            a <- mice[[comparison[k,1]]]
            b <- mice[[comparison[k,2]]]
            index <- common_positions(a$p,b$p)
            i <- index$i
            j <- index$j
            stopifnot(identical(a$c[i],b$c[j]))
            z <- zone_totals(a$p[i],a$c[i],b$v[j] - a$v[i],windows)
            records[paste0(method,"_p",pair_names[k],c("_n","_m"))] <- z
            rm(index,i,j,a,b)
            invisible(gc(FALSE))
        }
        cat(ch,method,nrow(rows),"selected elements, first element by zone\n")
        print(records[[paste0(method,"_p02_n")]][1,,])
        rm(x,mice)
        invisible(gc(FALSE))
    }
    saveRDS(records,file.path(out,paste0(ch,".rds")))
    cat("Saved all single-mouse and common-position totals for",ch,"in",out,"\n")
    rm(records)
    invisible(gc(FALSE))
}
