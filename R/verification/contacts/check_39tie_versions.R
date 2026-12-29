# Only the numerical sort is delegated to NumPy. Recompute the first
# occurrence of each coordinate after the published quicksort in R.
source("verification/contacts/trans_checks.R")
python <- c(cooltools="/home/ubuntu/miniconda3/envs/cooltools/bin/python",
            astra="/data2/codex/work/environments/astra/bin/python")
sort_numbers <- function(executable,x) {
    command <- "import numpy as np,sys; print(np.__version__); print(*np.argsort(np.loadtxt(sys.stdin),kind='quicksort'))"
    result <- system2(executable,c("-B","-c",shQuote(command)),input=sprintf("%.17g",x),stdout=TRUE)
    # An R pipe may split a long line at an arbitrary character.
    index <- scan(text=paste0(result[-1L],collapse=""),what=integer(),quiet=TRUE)+1L
    stopifnot(identical(sort(index),seq_along(x)),all(diff(x[index])>=0))
    list(version=result[1],index=index)
}
pairs <- fread(file.path(out,"network_calls.tsv.gz"))[policy=="installed"]
union <- fread(file.path(out,"unions.tsv.gz"))[policy=="installed"]
chords <- fread(file.path(out,"chords.tsv.gz"))[policy=="installed"]
key <- c("chr1","mid1","chr2","mid2")
results <- list()
for (name in names(python)) {
    executable <- python[[name]]
    for (stage in c("adult","P13")) {
        x <- pairs[age==stage][order(group)]
        sorted <- sort_numbers(executable,x$q)
        first <- unique(x[sorted$index],by=key)
        released <- union[age==stage]
        stopifnot(nrow(first)==nrow(released))
        selected <- first[released,on=key,which=TRUE]
        stopifnot(!anyNA(selected),!anyDuplicated(selected))
        different <- which(first$group[selected] != released$group)
        result <- data.table(environment=name,version=sorted$version,table=paste0(stage," union"),
               n=nrow(released),changed_order=sum(selected!=seq_along(selected)),changed_source=length(different),
               example_count=if (length(different)) first$contactCount[selected[different[1L]]] else NA_integer_)
        results[[length(results)+1L]] <- result
    }
    sorted <- sort_numbers(executable,abs(chords$log2))
    results[[length(results)+1L]] <- data.table(environment=name,version=sorted$version,table="chords",n=nrow(chords),
                     changed_order=sum(chords$order[sorted$index]!=seq_len(nrow(chords))),changed_source=0L)
}
d <- rbindlist(results,fill=TRUE)
print(d)
stopifnot(all(d[environment=="cooltools",changed_order]==0L),
          all(d[environment=="cooltools",changed_source]==0L),
          d[environment=="astra" & table=="P13 union",changed_source]==1L)
write_precise(d,"verification/contacts/39_sort_versions.tsv")
