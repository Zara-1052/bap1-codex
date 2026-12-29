# Rscript verification/external/replay_97mt.R
# Empty destination. Use only the original discussions, upstream R
# chapters and numbered programs. Reference checks run separately.
# Place the temporary tree in private TMPDIR and keep each run's logs.
source("shared/precision.R")
root <- normalizePath(".")
work <- tempfile("presentation_",tmpdir=Sys.getenv("TMPDIR",tempdir()))
run <- file.path(work,"research","R")
chapter <- "97_meeting"
out <- file.path(run,chapter)
dir.create(out,recursive=TRUE)
stopifnot(!length(list.files(out)))
link_input <- function(from,to) {
    if (!file.exists(from) || !file.symlink(normalizePath(from),to))
        stop("Cannot supply input ",from)
}
upstream <- list.files(pattern="^[0-8][0-9]_")
for (name in c("shared",upstream)) link_input(name,file.path(run,name))
for (name in setdiff(list.files(".."),"R"))
    link_input(file.path("..",name),file.path(work,"research",name))
programs <- sort(list.files(chapter,pattern="^section_.*[.]R$",full.names=TRUE))
stopifnot(length(programs)==8L,all(file.copy(programs,out)))
cat("Inputs linked from",root,"\nFresh workspace",run,"\n")
setwd(run)
for (program in programs) {
    cat("Rscript",program,"\n")
    status <- system2("Rscript",program)
    if(status!=0L) stop("Failed in ",program)
}
setwd(root)

# Compare tabular bytes. Cairo timestamps can change the PDF container.
# Render all pages with identical settings and compare their pixels.
products <- function(folder) unlist(lapply(c("tables","figures"),function(kind)
    file.path(kind,list.files(file.path(folder,kind),recursive=TRUE))))
paths <- products(chapter)
stopifnot(setequal(paths,products(out)))
hash <- function(p) digest::digest(file=p,algo="sha256")
check_product <- function(p) {
    a <- file.path(chapter,p)
    b <- file.path(out,p)
    if (!grepl("[.]pdf$",p)) return(data.frame(output=p,page=NA,original=hash(a),fresh=hash(b)))
    render <- function(path,name) {
        prefix <- file.path(work,name)
        stopifnot(system2("pdftocairo",c("-png","-scale-to","1200",shQuote(path),shQuote(prefix)))==0)
        files <- sort(Sys.glob(paste0(prefix,"-*.png")))
        stopifnot(length(files)==16L)
        vapply(files,function(z) digest::digest(png::readPNG(z,native=TRUE),"sha256"),"",USE.NAMES=FALSE)
    }
    data.frame(output=p,page=1:16,original=render(a,"first"),fresh=render(b,"second"))
}
result <- do.call(rbind,lapply(paths,check_product))
result$match <- result$original==result$fresh
write_precise(result,"verification/external/97mt_replay.tsv")
print(result[!result$match,])
stopifnot(all(result$match))
cat(length(paths),"files,",nrow(result),"comparisons from a fresh destination\n")
