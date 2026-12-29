# Rscript verification/contacts/check_37y_delivery.R
# Check the initial and final delivery statements from the independently
# regenerated tables in chapters 30–33 and 37. Require exact counts,
# historical calls and assignments, 1e-10 for resampling sums, and 1e-11
# for log odds calculated from the two independent contingency tables.
source("verification/contacts/compare.R")
audit <- "../reviews/audit_contacts"
out <- "verification/contacts"
loops <- "30_loops/tables"
panels <- "31_panels/tables"
rules <- c("historical","finest","singleton","cluster")
tests <- list()
# Independently parse paths and graphic containers, including the
# evidence files referenced by the downloaded audit.
guides <- list.files(c(audit,file.path(audit,"loops")),pattern="[.]md$",full.names=TRUE)
labels <- rbindlist(lapply(guides,function(file) {
    raw <- readLines(file)
    link <- unlist(regmatches(raw,gregexpr("\\]\\([^)]+\\)",raw)))
    link <- sub("\\)$","",sub("^\\]\\(","",link))
    local <- link[!grepl("://",link)]
    data.table(source=file,link=local,present=file.exists(file.path(dirname(file),sub("#.*","",local))))
}))
print(labels[present==FALSE])
stopifnot(nrow(labels)>0L,all(labels$present))
files <- list.files(audit,pattern="[.](png|svg|pdf)$",full.names=TRUE,recursive=TRUE)
graphics <- rbindlist(lapply(files,function(path) {
    kind <- tools::file_ext(path)
    ok <- switch(kind,
        png=all(dim(png::readPNG(path,native=TRUE))>0L),
        svg=xml2::xml_name(xml2::read_xml(path))=="svg",
        pdf=rawToChar(readBin(path,"raw",n=5L))=="%PDF-")
    data.table(path,kind,ok)
}))
stopifnot(all(graphics$ok))
fwrite(labels,file.path(out,"37y_delivery_links.tsv"),sep="\t")
fwrite(graphics,file.path(out,"37y_delivery_images.tsv"),sep="\t")
print(graphics[,.N,by=kind])
cat(nrow(labels),"local references resolved\n")

# Initial and final copies differ only in a field type and the added
# ranking checks. Follow the coordinate flags back to each aggregate.
first <- readLines(file.path(audit,"delivery_first.log"))
last <- readLines(file.path(audit,"delivery.log"))
stopifnot(any(grepl("mixed types",first)),tail(first,1)=="PASS",tail(last,1)=="PASS",
          !any(grepl("reassignments",first)),any(grepl("reassignments",last)))
versions <- fread(file.path(out,"33_file_versions.tsv"))[original_path!=live_path]
stopifnot(nrow(versions)==12L,all(versions$archived_sha256==versions$live_sha256))
changed <- fread("33_compartments/tables/direction_bins.tsv")
stopifnot(nrow(changed)==10233L,all(changed$revised_direction!=changed$source_direction))
labels <- changed[,.(size=.N,median=median(PC1_ctrl)),by=.(timepoint,direction=revised_direction)]
tests$labels <- check_columns(labels,fread(file.path(audit,"live/comparison.tsv")),
    "4G reversal",c("timepoint","direction"),tolerance=1e-12,exact="size")
draws <- fread("31_panels/historical/test_space.tsv")
placements <- fread(file.path(out,"31i_prior_moments.tsv"))
stopifnot(sum(draws$n)==59928L,sum(draws$inside)==1409L,
          nrow(placements)==320L,max(abs(placements$discrepancy_SE))<4,
          placements[study=="loops" & mode=="fullpeak",sum(sign_change)]==12L)
cat("Placement discrepancy, maximum absolute SE",max(abs(placements$discrepancy_SE)),"\n")
raw <- fread(file.path(panels,"adult_members.tsv.gz"),na.strings=c("","NA"))
effects <- fread(file.path(panels,"adult_estimates.tsv"))
stopifnot(nrow(raw)==225397L,!anyDuplicated(raw,by=c("assay","chrom","start","end")),
          nrow(effects)==110L)
counts <- rbindlist(lapply(seq_len(nrow(effects)),function(i) {
    query <- effects$query[i]
    target <- effects$target[i]
    key <- strsplit(query,"_",fixed=TRUE)[[1]]
    d <- raw[assay==key[1]]
    q <- d[[key[2]]]
    b <- d[[paste0("hit_",target)]]
    stopifnot(!anyNA(q),!anyNA(b))
    data.table(query,target,n=sum(q),hits=sum(q & b),comparison_n=sum(!q),
               comparison_hits=sum(!q & b))
}))
counts[,log2OR:=log2((hits+.5)*(comparison_n-comparison_hits+.5)/(n-hits+.5)/(comparison_hits+.5))]
tests$population <- check_columns(counts,effects,"revised panel membership",c("query","target"),
      fields=names(counts),tolerance=1e-11,exact=c("n","hits","comparison_n","comparison_hits"))
stopifnot(effects[panel=="1C",sum(archived_log2OR*log2OR<0)]==3L,
          effects[panel=="2E",sum(archived_log2OR*log2OR<0)]==7L)
genes <- fread("32_promoters/tables/abc/top_changes.tsv.gz")
elements <- fread("32_promoters/tables/abc/element_changes.tsv.gz")
stopifnot(nrow(genes)==13749L,!anyDuplicated(genes$TargetGene),nrow(elements)==35777L,
          !anyDuplicated(elements,by=c("chr","start","end")))
correlations <- fread(file.path(loops,"ac_correlations.tsv"))[
    rule=="historical" & peak_rule!="live" & unit!="anchor_single_copy"]
stopifnot(nrow(correlations)==9L)
tests$acetylation <- check_columns(correlations,fread(file.path(audit,"anchor_checks/correlations.tsv")),
    "three arm definitions and analysis units",c("peak_rule","unit"),tolerance=1e-11,exact="n")
checks <- fread(file.path(out,"37y.tsv"))
stopifnot(nrow(checks)>0L,all(checks$failures==0L),length(unique(checks$stage))==18L)

# Rejoin each log entry to the fresh six sample columns by age,
# resolution and earlier row ID, then check their native values.
libraries <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
for (stage in c("adult","P13")) {
    trace <- readLines(file.path(audit,paste0("native_",stage,".log")))
    validation <- grep("^Validation ",trace,value=TRUE)
    stopifnot(length(validation)==18L,tail(trace,1)=="PASS")
    tab <- fread(text=paste(trimws(validation),collapse="\n"),header=FALSE)
    setnames(tab,c("header","age","kb","sample","n","label","different","limit","largest"))
    stopifnot(tab[,sum(n)]==6L*if (stage=="adult") 38053L else 38854L)
    test <- fread(file.path(loops,paste0(stage,"_refits.tsv.gz")))[rule=="historical"]
    validated <- rbindlist(lapply(c(5,10,25),function(k) {
        observed <- fread(file.path(loops,sprintf("%s_%dkb_observed.tsv.gz",stage,k)))
        tested <- test[resolution==k*1000]
        idx <- match(tested$old_id,observed$old_id)
        stopifnot(!anyNA(idx),identical(tested$cluster,observed$cluster[idx]))
        rbindlist(lapply(libraries,function(id) {
            diff <- abs(tested[[id]]-observed[[id]][idx])
            data.table(age=stage,kb=k,sample=id,n=length(idx),different=sum(diff!=0),largest=max(diff))
        }))
    }))
    tests[[stage]] <- check_columns(validated,tab,paste(stage,"map checks"),c("age","kb","sample"),
        fields=names(validated))
}
stopifnot(fread(file.path(loops,"calls.tsv"))[rule %in% rules,.N]==8L,
          fread(file.path(panels,"loop_associations.tsv"))[rule %in% rules,.N]==168L)

# The released diagnostic used three different assignment schemes.
# Reread every draw and stratum to recover counts, tails and endpoints.
actual <- fread(file.path(loops,"ranking_diagnostic.tsv"))[measure=="n_hit"]
draws <- fread(file.path(loops,"ranking_draws.tsv.gz"))
strata <- fread(file.path(loops,"ranking_strata.tsv"))
recount <- rbindlist(lapply(seq_len(nrow(actual)),function(i) {
    stage <- actual$age[i]
    method <- actual$match[i]
    s <- strata[age==stage & match==method]
    z <- draws[age==stage & match==method,n_hit]
    h <- sum(s$hits)
    interval <- quantile(z,c(.025,.975),names=FALSE)
    data.table(age=stage,match=method,expected=sum(s$expected),actual=h,n=sum(s$n),
        draws=length(z),n_at_least=sum(z>=h),lo=interval[1],hi=interval[2])
}))
stopifnot(nrow(recount)==6L,sum(recount$draws)==60000L)
tests$ranking <- check_columns(recount,actual,"all resolution reassignments",c("age","match"),
    fields=names(recount),exact=setdiff(names(recount),"expected"),tolerance=1e-10)
write_comparisons(tests,"37y_delivery.tsv")
