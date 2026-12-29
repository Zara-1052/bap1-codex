# Rscript verification/contacts/check_39w2.R
# Set ZHAO_REPLAY to the scratch folder used in replay_39w.py.
# Original arrays were not retained. Compare fresh independent source
# replays to the R counts, before using any stored summary. Require exact
# integer counts and support. Real-valued chromosome totals can group up
# to 10^8 products differently. Use 1e-10 absolute and 1e-10 relative.
source("verification/contacts/compare.R")
source("shared/formats.R")
input <- Sys.getenv("ZHAO_REPLAY")
stopifnot(nzchar(input))
where <- "39_trans/tables/zhao"
config <- readRDS(file.path(where,"design.rds"))
b <- config$bins
n <- nrow(b)
autosomes <- paste0("chr",1:19)
checks <- list()
# Record the worst pixel or marginal ID, measured or reference value,
# number of comparisons, and actual criteria for each named quantity.
test <- function(a,x,stage,id,exact=FALSE) {
    stopifnot(identical(dim(a),dim(x)),length(a)==length(x),length(a)>0,!anyNA(a),!anyNA(x))
    delta <- abs(a-x)
    i <- which.max(delta)
    tolerance <- if (exact) 0 else 1e-10
    failed <- delta>tolerance+tolerance*abs(x)
    row <- if(is.null(dim(a))) i else arrayInd(i,dim(a))
    data.table(library=id,stage,n=length(a),different=sum(delta!=0),
        max_abs=delta[i],worst=paste(row,collapse=","),actual=as.numeric(a[i]),reference=as.numeric(x[i]),
        abs_tol=tolerance,rel_tol=tolerance,failures=sum(failed))
}
for (j in seq_len(nrow(config$samples))) {
    id <- config$samples$library[j]
    lane <- if(j%%2==1L) "A" else "B"
    actual <- readRDS(file.path(where,"pixels",paste0(id,".rds")))
    original <- read_npz(file.path(input,paste0("counts_",lane),paste0(id,".npz")))
    for (mask in names(config$valid)) {
        keep <- actual$keep[[mask]]
        key <- paste0(mask,"__")
        checks[[length(checks)+1L]] <- test(as.integer(keep),as.integer(original[[paste0(key,"valid")]]),
                                             paste(mask,"eligible"),id,TRUE)
        for (s in 1:2) {
            scale <- c("raw","bal")[s]
            R <- matrix(actual$R[[mask]][,s],nrow=n)[keep,,drop=FALSE]
            expected <- original[[paste0(key,"R_",scale)]]
            checks[[length(checks)+1L]] <- test(R,expected,paste(mask,scale,"R"),id,s==1L)
            for (k in seq_len(nrow(actual$pairs))) {
                pair <- actual$pairs[k]
                O <- matrix(actual$O[[mask]][,k+(s-1L)*nrow(actual$pairs)],nrow=19L)
                expected <- original[[paste0(key,"O_",scale,"__",pair$source,"__",pair$target)]]
                checks[[length(checks)+1L]] <- test(O,expected,paste(mask,scale,pair$panel),id)
            }
        }
    }
    if (!config$samples$primary[j]) next
    # The second source uses full bin arrays and original Cooler
    # chromosome codes, including nonautosomes with zero valid trans mass.
    src <- file.path(input,paste0("acc_",lane))
    mask <- read_npz(file.path(src,"mask.npz"))
    stopifnot(all(mask$mask==config$valid$merged),all(mask$start==b$start),all(mask$end==b$end),
              all(mask$names[mask$chrom+1L]==b$chrom),all(mask$keep==b$common))
    order_id <- match(autosomes,mask$names)
    ref <- read_npz(file.path(src,paste0(id,".npz")))
    checks[[length(checks)+1L]] <- test(actual$coverage,ref$cov,"coverage",id,TRUE)
    for (field in c("total","pixels","cis_auto","trans_auto","y_touch","raw_vcis","raw_vtrans","bal_vcis","bal_vtrans")) {
        source_field <- if (field=="pixels") "npix" else field
        checks[[length(checks)+1L]] <- test(unname(actual$quality[field]),as.numeric(ref[[source_field]]),
                          field,id,!startsWith(field,"bal"))
    }
    for (s in 1:2) {
        scale <- c("raw","bal")[s]
        source <- function(name) ref[[paste(scale,name,sep="_")]]
        R <- matrix(actual$R$merged[,s],nrow=n)
        Pe <- matrix(actual$Pe[,s],nrow=n)
        checks[[length(checks)+1L]] <- test(R,source("R")[,order_id],paste("second",scale,"R"),id,s==1L)
        checks[[length(checks)+1L]] <- test(Pe,source("Pe")[,order_id],paste("second",scale,"weighted R"),id)
        T <- rowsum(R[b$autosome,],b$chromosome[b$autosome])
        other <- source("T")
        stopifnot(all(other[lower.tri(other,diag=TRUE)]==0))
        checks[[length(checks)+1L]] <- test(T,(other+t(other))[order_id,order_id],
                                         paste("second",scale,"chromosome T"),id,s==1L)
        for (k in c(1L,3L,5L)) {
            name <- c("O_enh","O_gene","O_cross")[match(k,c(1L,3L,5L))]
            total <- sum(actual$O$merged[,k+(s-1L)*nrow(actual$pairs)])
            checks[[length(checks)+1L]] <- test(total,as.numeric(source(name)),paste("second",scale,name),id)
        }
    }
    cat("Checked",id,"\n")
}
result <- rbindlist(checks)
write_precise(result,"verification/contacts/39w2.tsv")
print(result[,.(fields=.N,comparisons=sum(n),max_abs=max(max_abs),failures=sum(failures)),by=library])
if (any(result$failures)) {print(result[failures>0]);stop("Array differences")}
cat("All checked arrays match the two independent replays.\n")
