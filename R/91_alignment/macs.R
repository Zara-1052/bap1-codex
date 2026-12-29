# 91_alignment/macs.R
# MACS2 handles the enrichment model. In the calling sections R specifies
# the molecule set, random draw and every option affecting peak definition.
source("91_alignment/peak_calling.R")
macs <- Sys.getenv("MACS2","/home/ubuntu/miniconda3/envs/cleave/bin/macs2")
call_macs <- function(path,tag,mode="macs2broad",format="BEDPE") {
    broad <- mode=="macs2broad"
    threshold <- if (broad) c("--broad","--broad-cutoff","0.1") else
        c("-q",if (mode=="macs2") "0.01" else "0.1")
    args <- c("callpeak","-t",path,"-f",format,"-g","mm",threshold,"--keep-dup","all","-n",tag,
             "--outdir",tempdir())
    logfile <- file.path(peak_dir,paste0(tag,".log"))
    cat(format(Sys.time()),macs,paste(args,collapse=" "),"\n")
    status <- system2(macs,shQuote(args),stdout=logfile,stderr=logfile)
    if (status!=0) stop(tag," MACS2 status ",status)
    prefix <- file.path(tempdir(),paste0(tag,"_peaks"))
    p <- fread(paste0(prefix,if (broad) ".broadPeak" else ".narrowPeak"),header=FALSE)
    setnames(p,1:3,c("chrom","start","end"))
    xls <- paste0(prefix,".xls")
    lines <- readLines(xls,n=60L,warn=FALSE)
    d <- as.integer(sub("^# d = ","",grep("^# d = ",lines,value=TRUE)))
    external <- readLines(logfile,warn=FALSE)
    n <- as.numeric(trimws(sub(".*treatment: ","",grep("total fragments in treatment:",external,value=TRUE)[1])))
    stopifnot(length(d)==1L,is.finite(n))
    x <- fread(xls,skip="chr\tstart",header=TRUE)
    pscore <- x[[6]]
    qscore <- x[[8]]
    # XLS uses 1-based starts. Peak tables use BED conventions.
    stopifnot(nrow(x)==nrow(p),all(x[[1]]==p$chrom & x[[2]]-1L==p$start & x[[3]]==p$end))
    p[,`:=`(pileup=x[[5]],minus_log10p=pscore,minus_log10q=qscore)]
    main <- p[chrom %in% primary]
    summary <- data.table(tag,mode,format,fragments=n,d=d,lambda_bg=n*d/1.87e9,
                 all_lines=nrow(p),peaks=nrow(main),bp=sum(main$end-main$start),
                 min_p=min(pscore),below3=sum(pscore<3),from3=sum(pscore>=3 & pscore<3.5),
                 from3_5=sum(pscore>=3.5 & pscore<4),weak_q=sum(qscore<1.3))
    print(summary)
    saveRDS(list(peaks=p,summary=summary),file.path(peak_dir,paste0(tag,".rds")))
    invisible(summary)
}
