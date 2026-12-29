# Rscript verification/contacts/check_38u.R
# Compare the R-scale displays with the original 12-digit tables.
# Use 1e-10 for subtractions and t limits across rounded pool values
# and 5.01e-12 relative for stored levels. All counts, table labels,
# plot rounding and support choices must be exact.
source("verification/contacts/compare.R")
out <- "38_gene_contacts/tables/synthesis"
archive <- "../synthesis/data"
fresh <- function(id) fread(file.path(out,paste0(id,".tsv")))
checks <- list()
index <- list(contrast_levels="group",contrast_fifths="fifth",contrast_high=c("mark","side"),
              contrast_terms=c("gene_rank","local","mass","fifth"))
for (key in names(index)) {
    checks[[key]] <- check_columns(fresh(key),fread(file.path(archive,paste0(key,".tsv"))),key,
        index[[key]], tolerance=1e-10,relative=5.01e-12,
        exact=c("genes","bins","positive","negative","above_1","below_minus_1","both_pos","both_neg"))
}
terms <- fresh("contrast_terms")
parts <- fresh("contrast_table")
top <- fresh("contrast_groups")[top==TRUE]
others <- fresh("contrast_groups")[top==FALSE]
raw <- fresh("scale_figure_pools")
brief <- fresh("brief_pools")
checks$dots <- check_columns(brief,raw,"same eight pools in the two displays",c("group","sample"),fields="gap")
fifths <- fresh("scale_figure_fifths")
labels <- fresh("scale_figure_table")
checks$fig <- check_columns(fifths,fresh("contrast_fifths"),"all five pool intervals","fifth")
checks$signs <- check_columns(labels,parts,"table of positive genes","mark")
stopifnot(top$genes==584L,top$tail_bins==2441L,top$positive==447L,top$both_pos==360L,
          others$genes==2338L,round(others$gap,3)==-.007,fifths[fifth==1,label]=="<0.01",
          sum(fifths$positive)==1613L,all(fifths$pool_lo<0 | fifths$fifth==5L),
          all(fifths$pool_hi>0), all(abs(parts$gap-parts$mean)<1e-10))
chemistry <- fresh("brief_assays")
stopifnot(all(chemistry$genes==147L),all(chemistry$sites==621L),
          chemistry[measure=="EM",round(gap,2)]==5.63, chemistry[measure=="evoC",round(gap,2)]==6.65)
# The original brief checked all the paired-gene panel outcomes, including
# the secondary depth weighting and sex contrasts not printed on the page.
original <- fread("../investigations/gene_contacts/results/chemistry_check.tsv")[
    panel=="random" & minimum==1 & weight=="paired_genes" & group=="top" & ranking=="ac20"]
stopifnot(all(original$genes==147L), all(original$high_sites+original$low_sites==621L))
checks$shared <- check_columns(chemistry,original[measure %in% chemistry$measure],"newly added assay figures",
    "measure",c("genes","high_sites","low_sites","gap","lo","hi"),tolerance=1e-10,
    exact=c("genes","high_sites","low_sites"))
# Current and previous brief versions. Both use the same 584-gene table.
# The earlier prose did not include the two additional assay estimates.
text <- function(path, page=1L) {
    lines <- system2("pdftotext",c("-layout","-f",page,"-l",page,path,"-"),stdout=TRUE)
    gsub("−","-",paste(lines,collapse="\n"),fixed=TRUE)
}
prior <- system2("git",c("-C","..","show","f5301af0:synthesis/code/brief.py"),stdout=TRUE)
old_code <- digest::digest(paste0(paste(prior,collapse="\n"),"\n"),algo="sha256",serialize=FALSE)
stopifnot(old_code=="08d75c87b94cc17a0b49697be2fc826a6b24e2052ca7080ddf3ca6d4f30ee124")
current <- readLines("../synthesis/code/brief.py")
common <- function(code) code[grep("def sites",code):grep("def decisions",code)]
stopifnot(identical(common(prior),common(current)),
          !any(grepl("chemistry_check.tsv",prior,fixed=TRUE)),
          any(grepl("chemistry_check.tsv",current,fixed=TRUE)))
print("Archived and revised pages 2 and 3 use identical scientific code")
m <- fresh("contrast_levels")
page <- text("../Synthesis.pdf")
prior_page <- text("../synthesis/figures/scale_contrast.pdf")
new_page <- text("38_gene_contacts/figures/scale_contrast.pdf")
check <- function(lines, values) {
    absent <- values[!vapply(values,grepl,logical(1),x=lines,fixed=TRUE)]
    if (length(absent)) {print(absent);stop("Missing labels")}
}
means <- c(sprintf("%.2f",c(m$ctrl,m$mut)),sprintf("%+.2f",m$delta))
display <- sprintf("%+.2f",unlist(parts[,.(low,high,gap)],use.names=FALSE))
for (item in list(prior_page,new_page)) {
    check(item,c(means,display,"<0.01",sprintf("%+.2f",fifths[fifth!=1L,mean]),labels$ratio))
}
check(page,c(means,display,"2,441","621","147","+5.63","+6.65","447/584","360/584","-0.007","2,338"))
check(text("38_gene_contacts/figures/pool_contrasts.pdf"),
      c(means,"621","147","+5.63","+6.65","447/584","360/584","-0.007","2,338"))

# Compare the complete file list and digests of the original and isolated
# 37-file replays. An archived gzip match uses the decompressed bytes.
fresh_log <- readLines("logs/contacts/replay_38u_scale_1.log")
old_log <- readLines("../synthesis/logs/reproduction_scale.log")
release <- function(log) {
    matched <- grep("^match ",log,value=TRUE)
    stopifnot(length(matched)==37L)
    fread(text=paste(matched,collapse="\n"),header=FALSE,col.names=c("state","file","sha256"))
}
replay <- release(fresh_log)
checks$files <- check_columns(replay,release(old_log),"isolated scale and viewer replay","file")
stopifnot(all(file.exists(file.path("..",replay$file))))
fwrite(replay,"verification/contacts/38u_private_files.tsv",sep="\t")
hashes <- rbindlist(lapply(c("contrast","brief"),function(key) {
    tab <- fread(file.path(archive,paste0(key,"_sources.sha256")),header=FALSE,col.names=c("sha256","file"))
    tab[,kind:=key]
    tab[,current:=vapply(file.path("..",file),function(x)digest::digest(file=x,algo="sha256"),"")]
    tab
}))
stopifnot(nrow(hashes)==13L,all(hashes$current==hashes$sha256))
fwrite(hashes,"verification/contacts/38u_figure_sources.tsv",sep="\t")
write_comparisons(checks,"38u.tsv")
