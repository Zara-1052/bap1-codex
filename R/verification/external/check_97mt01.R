# Rscript verification/external/check_97mt01.R
# Compare the editable files to their own data arrays, then the PDF
# to the actual text in each file. Exact text after whitespace removal
# for PDF line wrapping. No tolerance for edits to numbers or signs.
library(xml2)
library(dplyr)
source("shared/precision.R")
book <- "../discussion/astra-lab-meeting"
build <- file.path(book,"build")
read <- function(x) read.delim(file.path("97_meeting/tables",paste0(x,".tsv")),
    check.names=FALSE,quote='"',na.strings=character())
words <- read("wording")
sources <- read("sources")
pictures <- read("pictures")
guide <- read("figure_guide")
hash <- function(x) digest::digest(file=x,algo="sha256")
read_json <- function(x) jsonlite::fromJSON(x,simplifyVector=FALSE)
fresh <- system2("node","verification/external/literals_97mt.js",stdout=TRUE)
stopifnot(identical(read_json(paste(fresh,collapse="\n")),
                    read_json(file.path(build,"release/inventory.json"))))
panels <- read_json(file.path(build,"panels.json"))
cat("Current literal arrays match release inventory\n")

# The figure bundle makes separate claims about exact duplicate files.
guide$copy_sha256 <- vapply(guide$copy,hash,"")
guide$source_sha256 <- vapply(guide$original,hash,"")
write_precise(guide,"verification/external/97mt01_copies.tsv")
stopifnot(all(guide$copy_sha256==guide$source_sha256))
stopifnot(all(sources$available),all(file.exists(sources$path)))
cat("Matched",nrow(guide),"numbered PDFs and resolved",nrow(sources),"links from slides and notes\n")

# The nav links on the old web page stop at the two ends.
sections <- xml_find_all(read_html("../discussion/BAP1-lab-meeting.html"),"//section")
stopifnot(length(sections)==40L)
for(i in seq_along(sections)){
    links <- xml_attr(xml_find_all(sections[[i]],".//nav/a"),"href")
    stopifnot(identical(links,paste0("#s",c(max(1,i-1),min(40,i+1)))))
    img <- xml_find_all(sections[[i]],".//img")
    if(length(img)) stopifnot(all(xml_attr(img,"src")==xml_attr(xml_parent(img),"href")))
}

# Build the expected labels by name so a number moved to a different
# column or a different explanation cannot pass by matching elsewhere.
expected_page <- function(d,i,v) {
    section <- c("Investigation","Biology","Corrections","Discussion","Backup")[
        findInterval(i,c(1,4,18,23,27))]
    label <- d$src
    if(length(d$pic)) {
        stem <- tools::file_path_sans_ext(basename(panels[[d$pic]][[1]]))
        if(!grepl(stem,label,fixed=TRUE)) label <- paste0(stem,"   ·   ",label)
    }
    x <- c(Source=label,Folio=sprintf("%s     /     %02d",section,i))
    if(i==1) {
        x <- c(x,Topic="Chromatin analysis with Astra 6.3","Opening result"=d$title,
            Credit="Zara Alibhai",Affiliation="Ferguson Lab  /  UC San Diego")
        if(v=="release") x["Ranking"] <- "Ranked by normal H3K27ac"
    } else x <- c(x,Conclusion=d$title,Comparison=d$sub)
    if (!is.null(d$rows)) for (j in seq_along(d$rows)) {
        cols <- if(d$kind=="list") c("Label","Explanation") else c("Number","Decision","Question")
        x <- c(x,setNames(unlist(d$rows[[j]]),paste(cols,j-1L)))
    }
    if (!is.null(d$data)) for (j in seq_along(d$data)) {
        fields <- sprintf("row %d col %d",j,seq_along(d$data[[j]]))
        x <- c(x,setNames(unlist(d$data[[j]]),fields))
    }
    if (!is.null(d$take)) x["Reading"] <- d$take
    if(!is.null(d$lead)) {
        labels <- if (i==9) c("Key","Share","Total") else c("Key result","Explanation","Qualification")
        x <- c(x,setNames(c(d$lead,d$body,d$end),labels))
    }
    if(i==9 && v!="layout") x["Intervals"] <- "Bars show 95% chromosome intervals."
    if(i==30 && v!="layout") x["Color key"] <- paste("Blue shows early samples,",
        "purple shows adult subsets and orange shows all seven adults per genotype.")
    c(x,setNames(unlist(d$n),paste("note",seq_along(d$n))))
}
normalize <- function(s) gsub("[[:space:]]","",s)
edition <- function(v) {
    root <- file.path(build,v)
    inventory <- read_json(file.path(root,"inventory.json"))
    stopifnot(length(inventory)==30)
    index <- readLines(file.path(root,"sources.md"))
    deck <- file.path(root,"BAP1.pptx")
    stopifnot(system2("unzip",c("-tqq",deck))==0)
    pdf <- file.path(root,"BAP1.pdf")
    n <- grep("^Pages:",system2("pdfinfo",pdf,stdout=TRUE),value=TRUE)
    stopifnot(as.integer(sub("^Pages: *","",n))==length(inventory))
    headings <- grep("^## ",index)
    stopifnot(length(headings)==30)
    rows <- lapply(seq_along(inventory),function(i) {
        d <- inventory[[i]]
        expected <- expected_page(d,i,v)
        actual <- words[words$edition==v & words$slide==i,]
        at <- match(names(expected),actual$field)
        if(!setequal(names(expected),actual$field)) print(list(i=i,
            extra=setdiff(actual$field,names(expected)),missing=setdiff(names(expected),actual$field)))
        pdf_text <- system2("pdftotext",c("-raw","-f",i,"-l",i,pdf,"-"),stdout=TRUE)
        printed <- normalize(paste(pdf_text,collapse=""))
        in_pdf <- vapply(normalize(expected),function(s) grepl(s,printed,fixed=TRUE),TRUE)
        in_pdf[startsWith(names(expected),"note ")] <- NA
        src <- c(if(length(d$pic)) panels[[d$pic]][[1]],unlist(d$refs))
        notes <- unique(sub("^research/\\.\\./","",paste0("research/",src)))
        ids <- sources$edition==v & sources$slide==i
        if (!identical(sources$printed[ids],notes))
            print(list(draft=v,slide=i,source=sources$printed[ids],expected=notes))
        section <- index[headings[i]:(if (i==30) length(index) else headings[i+1]-1)]
        expected_lines <- c(sprintf("## %02d · %s",i,d$title),d$src,
            paste(d$n[[2]],d$n[[3]]),if(v!="layout") d$n[[5]],sprintf("- [%s](../../%s)",notes,notes))
        stopifnot(setequal(names(expected),actual$field),length(expected)==nrow(actual),
            identical(sources$printed[ids],notes),identical(section[nzchar(section)],expected_lines),
            any(pictures$edition==v & pictures$slide==i)==!is.null(d$pic))
        data.frame(edition=v,slide=i,field=names(expected),value=unname(expected),
            exact_xml=unname(expected)==actual$text[at],pdf=unname(in_pdf))
    })
    bind_rows(rows)
}
checks <- bind_rows(lapply(c("layout","review","release"),edition))
write_precise(checks,"verification/external/97mt01_fields.tsv")
print(table(checks$edition,checks$exact_xml,checks$pdf,useNA="ifany"))
print(filter(checks,!exact_xml | !pdf))

# The saved receipt documents structural checks, not the validity of
# the measurements. Check artifact identity and native table ownership.
receipt <- read_json(file.path(build,"release/validation.json"))
flags <- unlist(receipt$sourceDerivedPolicyFlags)
tables <- unique(checks$slide[checks$edition=="release" & grepl("^row ",checks$field)])
stopifnot(identical(sort(tables),as.integer(flags[which(flags=="--require-native-table-slide")+1])))
for (f in c("BAP1.pptx","BAP1.pdf","sources.md")) {
    digest <- hash(file.path(book,f))
    cat(f,digest,"\n")
    stopifnot(digest==hash(file.path(build,"release",f)))
    if(f=="BAP1.pptx") stopifnot(digest==receipt$finalSha256,
        digest==hash(file.path(build,"validated",f)))
}
stopifnot(all(checks$exact_xml),all(checks$pdf,na.rm=TRUE))
