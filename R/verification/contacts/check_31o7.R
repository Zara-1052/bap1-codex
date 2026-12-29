# Rscript verification/contacts/check_31o7.R from research/R
# Match signs, displayed labels and stars in exact visual order.
# Recompute the per-panel 98th percentile by interpolation of sorted
# absolute values, allowing 1e-13 only in the resulting color limit.
source("verification/contacts/compare.R")
root <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs")
july <- file.path(root,"260720_Fig1_HM_in_structure")
maps <- "31_panels/historical/july_maps"
cells <- fread(file.path(maps,"plotted.tsv"),na.strings="NA")
tests <- list()
labels <- function(file,page=1L) {
   text <- system2("pdftotext",c("-layout","-f",page,"-l",page,shQuote(file),"-"),stdout=TRUE)
   stopifnot(is.null(attr(text,"status")))
   s <- gsub("−","-",text,fixed=TRUE)
   s <- s[!grepl("are invalid[.]",s)]
   unlist(regmatches(s,gregexpr("[+-][0-9]+[.][0-9]{2}[*]*|invalid",s)),use.names=FALSE)
}
results <- list()
for(edition in c("earlier","replacement")) {
    book <- file.path(maps,paste0(edition,".pdf"))
    pages <- grep("^Pages:",system2("pdfinfo",book,stdout=TRUE),value=TRUE)
    stopifnot(as.integer(sub("^Pages: +","",pages))==uniqueN(cells[version==edition,page]))
    for(i in sort(unique(cells[version==edition,page]))) {
        d <- cells[version==edition & page==i][order(-y,x)]
        name <- unique(d$group)
        stopifnot(length(name)==1L,!anyDuplicated(d,by=c("x","y")))
        label <- labels(book,i)
        if(!identical(label,d$text)) {
            print(list(page=i,expected=d$text,read=label));stop("Changed label in ",book)
        }
        sorted <- sort(abs(d$odds))
        at <- 1+.98*(length(sorted)-1)
        limit <- max(.001,sorted[floor(at)]+(at-floor(at))*(sorted[ceiling(at)]-sorted[floor(at)]))
        tests[[paste(edition,i)]] <- check_columns(d,data.table(
              fill=pmax(-limit,pmin(d$odds,limit)),limit=rep(limit,nrow(d))),
              paste(edition,name),tolerance=1e-13)
        other <- NA_character_
        if(edition=="earlier" && name!="Fig1_TAD_in_cmpt") {
            other <- file.path(july,name,paste0(name,"_log2OR_heatmap.pdf"))
        }
        if(edition=="replacement" && name=="Fig1_TAD_in_cmpt") {
            other <- file.path(root,"261206_TAD_chr1chr2_fix","TAD_in_cmpt",
                             "TAD_in_cmpt_log2OR_heatmap.pdf")
        }
        if(!is.na(other)) {
            old <- labels(other)
            if(!identical(old,label)) {
                print(list(file=other,expected=old,fresh=label))
                stop("Changed archival labels")
            }
        }
        results[[paste(edition,i)]] <- data.table(edition,page=i,group=name,
           n=length(label),invalid=sum(label=="invalid"),direct=!is.na(other),
           earlier_file=if(!is.na(other)) sub(root,"",other,fixed=TRUE) else NA_character_)
    }
}
summary <- rbindlist(results)
print(summary[,.(pages=.N,cells=sum(n),invalid=sum(invalid)),by=.(edition,direct)])
stopifnot(sum(summary$n)==286L,sum(summary$invalid)==4L)
write_precise(summary,"verification/contacts/31o7_pages.tsv")
write_comparisons(tests,"31o7.tsv")
