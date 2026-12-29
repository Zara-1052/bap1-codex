# Rscript verification/contacts/check_92o3b.R
# Verify both versions of the assignment. Exact tests at the individual
# chromosome, library, duplicate-rule, control class and overlay levels.
source("verification/contacts/compare.R")
source("22_ubiquitin/bin_annotations.R")
root <- "92_provenance/tables/overlay"
old <- "22_ubiquitin/tables"
records <- fread(file.path(old,"library_key.tsv"))
updated <- readRDS(file.path(root,"assays/all_counts.rds"))
seg <- readRDS(file.path(root,"segments.rds"))
groups <- seg$lab*4L+seg$ovl
codes <- paste(rep(class_names,each=4L),rep(overlay_names,8L),sep="__")
remapped <- records[library %in% sub("[.]rds$","",list.files(file.path(old,"counts/full_reference")))]
remapped[,input:="remapped"]
jobs <- rbind(records,remapped)
stopifnot(nrow(jobs)==83L,uniqueN(updated$library)==77L)
evidence <- changes <- list()
for (i in seq_len(nrow(jobs))) {
    job <- jobs[i]
    id <- job$library
    folder <- if (job$input=="remapped") "counts/full_reference" else "counts"
    file <- file.path(folder,paste0(id,".rds"))
    x <- readRDS(file.path(root,file))
    a <- readRDS(file.path(old,file))
    version_id <- if(job$input=="lab_bam") "read1" else "full"
    inherited <- x$versions[version==version_id][order(code)]
    checks <- c(cells=sum(a$cells!=inherited$original),current=sum(x$cells!=inherited$current),
          baseline=sum(x$counts$readable_total!=a$counts$readable_total),
          all_classes=sum(rowSums(matrix(inherited$current,8L,byrow=TRUE))!=
                          rowSums(matrix(inherited$original,8L,byrow=TRUE))))
    compared <- 32L
    if (job$input!="remapped") {
        previous <- readRDS(file.path("25_assays/tables",file))
        for (v in previous$totals$version) {
            y <- x$chromosomes[version==v]
            z <- previous$chromosomes[version==v]
            stopifnot(nrow(y)==19L*32L,all(y$chrom==rep(z$chrom,each=32L)))
            original <- as.vector(t(as.matrix(z[,..codes])))
            raw <- as.vector(t(as.matrix(z[,paste0("dup_",codes),with=FALSE])))
            problems <- y$original!=original | y$raw_original!=raw
            if (any(problems)) print(y[which(problems)[1L]])
            checks[paste0(v,"_original")] <- sum(problems)
            compared <- compared+2L*nrow(y)
            changed <- updated[library==id & version==v]
            stopifnot(nrow(changed)==1L)
            rows <- x$versions[version==v][order(code)]
            combined <- unlist(changed[,..codes],use.names=FALSE)
            dup <- unlist(changed[,paste0("dup_",codes),with=FALSE],use.names=FALSE)
            checks[paste0(v,"_current")] <- sum(combined!=rows$current | dup!=rows$raw_current)
        }
        if (length(x$segment_counts)) {
            segment_sum <- function(counts) {
                stopifnot(length(counts)==length(groups))
                a <- rowsum(counts,groups,reorder=FALSE)
                values <- numeric(28L)
                values[as.integer(rownames(a))+1L] <- a[,1]
                values
            }
            checks["segments"] <- sum(segment_sum(x$segment_counts)!=x$cells[1:28])
            if (job$stage=="P12") {
                h <- readRDS(file.path(root,"historical/segments",paste0(id,".rds")))
                prior <- readRDS(file.path(old,"historical/segments",paste0(id,".rds")))
                checks["early_segments"] <- sum(segment_sum(h)!=x$versions[version=="historical" & code<28L,current])
                checks["early_depth"] <- as.integer(sum(h)!=sum(prior))
            }
        }
    }
    if (!is.null(x$sensitivity)) {
        # Collapse over overlay status before comparing expression, distance
        # and length strata. No other field was allowed to change.
        collapse <- function(tbl) tbl[,.(n=sum(count)),by=.(variant,scheme,
             group=ifelse(scheme=="main",code-8L*(code%/%8L%%4L),code))]
        lhs <- collapse(x$sensitivity)
        rhs <- collapse(a$sensitivity)
        checks["controls"] <- as.integer(!fsetequal(lhs,rhs))
    }
    evidence[[i]] <- data.table(library=id,source=job$input,compared=compared,
              segments=length(x$segment_counts),changed=sum(abs(inherited$current-inherited$original))/2,
              depth=x$counts$readable_total,failures=sum(checks))
    if (sum(checks)) {print(checks);print(evidence[[i]])}
}
result <- rbindlist(evidence)
write_precise(result,"verification/contacts/92o3b.tsv")
print(result[,.(n=.N,cells=sum(compared),measurements=sum(segments),changes=sum(changed),
               failures=sum(failures)),by=source])
stopifnot(sum(result$failures)==0L)
cat("All checked counts were recovered under the original rules. Corrected totals reconcile.\n")
