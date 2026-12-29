# Rscript verification/contacts/check_92o_repeat.R
# Validate the ordinary as-read branch in an isolated fresh project.
# Non-PDF files must be byte-identical. Compare PDF pages as images and
# text to disregard timestamps while still checking every plotted mark.
source("verification/contacts/compare.R")
base <- Sys.getenv("BAP1_ORIGIN_TEST")
stopifnot(dir.exists(base))
inputs <- fread("verification/contacts/92o_replay_start.tsv")
produced <- setdiff(list.files(base,recursive=TRUE),inputs$path)
produced <- produced[grepl("^(22_ubiquitin|25_assays)/",produced)]
stopifnot(length(produced)>0L,all(file.exists(produced)))
current <- file.path(base,produced)
digest <- function(paths) unname(tools::md5sum(paths))
output <- data.table(path=produced,earlier=digest(produced),fresh=digest(current))
output[,byte_equal:=earlier==fresh]
check_pdf <- function(file) {
    prefix <- tempfile(pattern="page_test_")
    stopifnot(system2("pdftoppm",shQuote(c("-r","96",file,prefix)))==0L)
    pages <- sort(Sys.glob(paste0(prefix,"-*.ppm")))
    stopifnot(length(pages)>0L)
    text <- paste0(prefix,".txt")
    stopifnot(system2("pdftotext",shQuote(c("-layout",file,text)))==0L)
    c(digest(pages),digest(text))
}
pdfs <- output[endsWith(path,".pdf"),path]
compared <- rbindlist(lapply(pdfs,function(file) {
    a <- check_pdf(file)
    b <- check_pdf(file.path(base,file))
    stopifnot(length(a)==length(b))
    data.table(path=file,pages=length(a)-1L,display=all(head(a,-1L)==head(b,-1L)),
               text=tail(a,1)==tail(b,1))
}))
output[compared,on="path",`:=`(pages=i.pages,rendering=i.display,text=i.text)]
output[,same:=ifelse(is.na(rendering),byte_equal,rendering & text)]
print(output[byte_equal==FALSE,.(path,rendering,text)])
write_precise(output,"verification/contacts/92o_repeat.tsv")
if (any(!output$same)) {print(output[same==FALSE]);stop("Ordinary run changed")}
cat("All checked",nrow(output),"fresh outputs,",sum(output$byte_equal),"byte-identical,",
    nrow(compared),"PDFs tested by full-page raster and text\n")
