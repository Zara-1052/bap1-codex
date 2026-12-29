# Check every ordered unthinned interaction, including the discarded
# negative-prior tests. The two seven-digit labels are regenerated directly.
# The SHA-256 signatures cover every coordinate, multiplicity and count.
source("verification/contacts/trans_checks.R")
source("verification/contacts/significance_stream.R")
source("39_trans/matched_counts.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

read_old <- function(name) {
    key <- file.path(out,"raw_fit",paste0(name,"_"))
    counts <- fread(paste0(key,"counts.tsv.gz"))
    cis <- fread(paste0(key,"cis.tsv.gz"))
    prepared <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    b <- prepared$bins
    records <- prepared$chunks
    counts[, address := count+missing*max(count)]
    width <- max(counts$count)
    position <- integer(3L*width)
    position[counts$address] <- seq_len(nrow(counts))
    path <- run_files(name,"raw")$calls
    stream <- significance_stream(path,b)
    on.exit(stream$close())
    result <- vector("list",nrow(records))
    n_cis <- 0L
    threshold <- prepared$summary$raw_count/prepared$summary$raw_trans
    for (step in seq_len(nrow(records))) {
        row <- records[step]
        if (!row$all_pairs) next
        y <- stream$pull(row$all_pairs)
        if (pixel_signatures(y$i,y$j,y$count)!=row$all_hash) stop("Pixel mismatch in ",name," chunk ",step)
        stopifnot(all(y$left == b$old_bias[y$i]),all(y$right == b$old_bias[y$j]))
        inter <- b$chromosome[y$i]!=b$chromosome[y$j]
        observed <- which(inter)
        missing <- as.integer(!b$finite[y$i[observed]])+as.integer(!b$finite[y$j[observed]])
        index <- position[y$count[observed]+missing*width]
        stopifnot(length(index)==row$all_trans,all(index>0L))
        both <- y$left>0 & y$right>0
        p <- q <- rep(1,nrow(y))
        e <- numeric(nrow(y))
        p[observed] <- counts$p_file[index]
        q[observed] <- counts$q_file[index]
        e[inter & both] <- as.numeric(sprintf("%.6f",threshold))
        selected <- which(!inter & both)
        if (length(selected)) {
            r <- cis[n_cis+seq_along(selected)]
            stopifnot(all(r$m1==b$mid[y$i[selected]]),all(r$m2==b$mid[y$j[selected]]),
                     all(r$c1==b$chrom[y$i[selected]]),all(r$n==y$count[selected]))
            n_cis <- n_cis+length(selected)
            p[selected] <- r$p
            q[selected] <- r$q
            e[selected] <- r$exp
        }
        # Compare at well below one unit of the printed last digit.
        # The reader parses binary decimals from two different formats.
        exact_labels <- function(a,z) {
            stopifnot(all(is.na(a)==is.na(z)),all((a==0)==(z==0),na.rm=TRUE))
            use <- which(z>0)
            max(c(0,abs(a[use]/z[use]-1)))
        }
        pe <- exact_labels(p,y$p)
        qe <- exact_labels(q,y$q)
        ee <- max(abs(e-y$expected))
        d <- data.table(id=name,chunk=step,rows=nrow(y),trans=length(index),
                         valid_cis=length(selected),positive_trans=sum(inter & y$p>0,na.rm=TRUE),
                         undefined=sum(is.na(y$p)),zeros=sum(y$p==0,na.rm=TRUE),
                         trans_calls=sum(inter & y$q<.001,na.rm=TRUE),cis_calls=sum(!inter & y$q<.001,na.rm=TRUE),
                         p_relative=pe,q_relative=qe,exp_absolute=ee,
                         decisions=sum((q<.001)!=(y$q<.001),na.rm=TRUE))
        if (pe>1e-13 || qe>1e-13 || ee>1e-12 || d$decisions>0L) {
            print(d)
            bad <- which(p!=y$p | q!=y$q | e!=y$expected)
            print(cbind(y[head(bad)],actual_p=p[head(bad)],actual_q=q[head(bad)],actual_e=e[head(bad)]))
            stop("Unmatched raw values ",name," ",step)
        }
        result[[step]] <- d
        if (step%%20==0L) cat(name,"raw original through",step,"blocks\n")
    }
    stopifnot(stream$finish(),n_cis==nrow(cis))
    table <- rbindlist(result)
    write_precise(table,file.path("verification/contacts",paste0("39rawfile_",name,".tsv")))
    print(table[,.(n=sum(rows),trans=sum(trans),positive=sum(positive_trans),
                   trans_calls=sum(trans_calls),cis_calls=sum(cis_calls))])
    cat("Saved",name,"all unthinned significance records\n")
    TRUE
}
maps <- chosen_maps()
checked <- parallel::mclapply(maps,read_old,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(checked)) if (!isTRUE(checked[[i]])) stop("Failed map ",maps[i]," ",checked[[i]])
