# Rscript verification/contacts/check_92r1.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/read_scope"
u <- "../reviews/opus_audit/coverage_matrix"
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
getlog <- function(name) readLines(file.path(u,"verify/logs",paste0(name,".log")))
fixed <- function(x,n) as.numeric(sprintf(paste0("%.",n,"f"),x))
checks <- list()
for (test in c("prefix_all","random")) {
    suffix <- if (test=="random") "_subsample" else ""
    log <- readLines(file.path(u,"logs",paste0("read_lengths",suffix,".log")))
    files <- basename(grep("^BAM ",log,value=TRUE))
    lines <- grep("  MAPQ<10",log,value=TRUE)
    expected <- rbindlist(lapply(seq_along(lines),function(i) {
       s <- lines[i]
       x <- as.numeric(regmatches(s,gregexpr("[0-9]+[.]?[0-9]*",s))[[1]])
       data.table(file=files[i],low=x[2],positive=x[3],long=x[5],short=x[7])
    }))
    hits <- grep("^  readlen",log)
    labels <- files[findInterval(hits,grep("^BAM ",log))]
    values <- strsplit(trimws(log[hits])," ")
    widths <- data.table(file=labels,qwidth=vapply(values,function(s) as.integer(sub(":","",s[2])),integer(1)),
             fraction=vapply(values,function(s) as.numeric(s[3]),numeric(1)))
    x <- if (test=="random") read("subsamples")[sample=="random"] else read("prefix_all")
    y <- if (test=="random") read("lengths")[sample=="random"] else read("prefix_lengths")
    checks[[test]] <- check_columns(x[,low:=fixed(low,4)],expected,paste(test,"calls"),keys="file")
    checks[[paste0(test,"_width")]] <- check_columns(y[fraction>.01][,fraction:=fixed(fraction,3)],
              widths,paste(test,"lengths"),keys=c("file","qwidth"))
}
nums <- function(s) as.numeric(regmatches(s,gregexpr("[0-9]+[.]?[0-9]*",s))[[1]])
inputs <- read("libraries")
chr <- read("chr19")
expected <- data.table(file=inputs$file,n=c(591045,346185,155495),primary=c(1182090,692370,310990),
        high=c(1162982,676588,299288),low=c(.0162,.0228,.0376),dupflag=0,not_proper=0,
        maxTLEN=500,above500=0,full=c(.7377,.5075,.4171),len36=c(.0017,.0126,.0013),
        len35=c(.0005,.0047,.0003),len37=c(.0007,.006,.0005),maximum=c(151,101,151))
for (k in c("low","full","len36","len35","len37")) set(chr,j=k,value=fixed(chr[[k]],4))
checks$chr19 <- check_columns(chr,expected,"all chr19 records",keys="file")
lines <- strsplit(grep("^MAPQ_GENOME",getlog("mapq_genome"),value=TRUE),"\t")
reference <- rbindlist(lapply(lines,function(x) {
    total <- data.table(file=x[2],group="all",n=nums(x[3])[1],weight=1,fraction=nums(x[4])[2])
    other <- rbindlist(lapply(x[-(1:4)],function(s) {
       y <- nums(s)
       data.table(file=x[2],group=sub(":.*","",s),n=y[1],weight=y[2],fraction=y[4])
    }))
    rbind(total,other)
}))
counts <- read("genome")
checks$all <- check_columns(counts[,`:=`(weight=fixed(weight,4),fraction=fixed(fraction,4))],
                 reference,"all chromosome classes",keys=c("file","group"))
checks$full <- check_columns(read("full_length")[,displayed:=round(displayed,3)],
    data.table(file=inputs$file,displayed=c(.717,.489,.389)),"as-quoted sum",keys="file")
write_comparisons(checks,"92r1.tsv")
