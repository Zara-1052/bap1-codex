# Rscript verification/contacts/check_39w2b.R
# Original independent Cooler API block verification. Read-only access
# in the lab environment. Check every row, total and enhancer-weighted
# entry using the original 1e-9 relative cutoff and an exact raw total.
source("verification/contacts/compare.R")
Sys.setenv(RETICULATE_PYTHON=Sys.getenv("HIC_COOLER_PYTHON","/home/ubuntu/miniconda3/envs/cooler/bin/python"))
threading <- reticulate::import("threading",convert=FALSE)
mp <- reticulate::import("multiprocess",convert=FALSE)
mp$Lock <- threading$Lock
cooler <- reticulate::import("cooler",convert=FALSE)
cat("Cooler",reticulate::py_to_r(cooler$'__version__'),"\n")
folder <- "39_trans/tables/zhao"
config <- readRDS(file.path(folder,"design.rds"))
b <- config$bins
indices <- config$valid$merged
probes <- data.table(library=rep(c("adult_ctrl_M1","P13_mut_M2"),c(3,2)),
            first=c(1L,11L,19L,1L,4L),second=c(2L,7L,3L,2L,17L))
rows <- checks <- list()
for (k in seq_len(nrow(probes))) {
    record <- probes[k]
    id <- record$library
    path <- config$samples[library==id,file]
    input <- cooler$Cooler(path)
    current <- readRDS(file.path(folder,"pixels",paste0(id,".rds")))
    x <- record$first
    y <- record$second
    a <- which(b$chrom==paste0("chr",x))
    z <- which(b$chrom==paste0("chr",y))
    for (s in 1:2) {
        values <- input$matrix(balance=(s==2L))$fetch(paste0("chr",x),paste0("chr",y))
        m <- reticulate::py_to_r(values)[indices[a],indices[z],drop=FALSE]
        stopifnot(all(is.finite(m)))
        i <- a[indices[a]]
        j <- z[indices[z]]
        target <- sum(m*outer(config$fraction[i,"enh"],config$fraction[j,"enh"]))
        raw <- rowSums(m)
        observed <- current$O$merged[x+19L*(y-1L),1L+(s-1L)*nrow(current$pairs)]
        margin <- current$R$merged[i+nrow(b)*(y-1L),s]
        gap <- abs(raw-margin)/pmax(raw,1e-12)
        label <- paste(id,x,y,c("raw","bal")[s])
        rows[[label]] <- cbind(record,kind=c("raw","bal")[s],T=sum(m),recount=sum(margin),
                   O=target,weighted=observed,max_relative=max(gap))
        checks[[label]] <- check_columns(list(sum=margin),list(sum=raw),label,
                                relative=if (s==1L) 0 else 1e-9)
        stopifnot(abs(target-observed)<=max(target,1e-12)*1e-9,abs(sum(margin)-sum(m))<=sum(m)*1e-9)
    }
}
print(rbindlist(rows))
write_precise(rbindlist(rows),"verification/contacts/39w2b_blocks.tsv")
write_comparisons(checks,"39w2b.tsv")
