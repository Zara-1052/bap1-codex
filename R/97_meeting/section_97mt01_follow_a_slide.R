# 97_meeting/section_97mt01_follow_a_slide.R
# Which experiment does “slide 8” refer to?
# Unit: a page, a speaker note, a table cell or a source in one edition.
# Inputs: the earlier HTML, three PowerPoint drafts, PNGs and the figure guide.
# Outputs: tables/slides.tsv, wording.tsv, revisions.tsv, sources.tsv,
# pictures.tsv and figure_guide.tsv. Keep the first design as a separate draft.
# Working directory: research/R
# Rscript 97_meeting/section_97mt01_follow_a_slide.R

suppressPackageStartupMessages({
    library(xml2)
    library(dplyr)
})
source("shared/precision.R")
discussion <- "../discussion"
talk <- file.path(discussion, "astra-lab-meeting")
build <- file.path(talk, "build")
out <- "97_meeting/tables"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
versions <- c("layout","review","release")
example_slide <- 8L

# 1. The HTML uses number 8 for a comparison matched on ubiquitin measured
# from reads. The final presentation uses it for domains ranked by CAC or
# PC1. Keep the document in the key even when the slide numbers agree.
early <- read_html(file.path(discussion,"BAP1-lab-meeting.html"),encoding="UTF-8")
sections <- xml_find_all(early, "//section")
page <- as.integer(sub("^s","",xml_attr(sections,"id")))
stopifnot(identical(page,seq_along(sections)))
names_of_pages <- xml_text(xml_find_first(sections,".//h1"))
html_slides <- data.frame(edition="html",slide=page,title=names_of_pages)

# The HTML and Markdown were written for a vault containing a research/
# folder. In the returned collection discussion/ and astra-bap1/ are
# themselves inside research/. Keep the printed links for inspection.
local_source <- function(x) {
    uri <- vapply(x,utils::URLdecode,"",USE.NAMES=FALSE)
    path <- sub("#.*$","",uri)
    path <- sub("^(\\.\\./)*research/","",path)
    path <- sub("^(\\.\\./)+astra-bap1/","astra-bap1/",path)
    file.path("..",path)
}
read_html_page <- function(i) {
    article <- sections[[i]]
    paragraphs <- xml_find_all(article,".//h1|.//main//th|.//main//td|.//main//p")
    id <- xml_name(paragraphs)
    parts <- data.frame(edition="html",slide=i,
        field=paste(id,ave(seq_along(id), id, FUN=seq_along)),
        text=xml_text(paragraphs, trim=TRUE))
    links <- xml_attr(xml_find_all(article,".//a[not(starts-with(@href,'#'))]"),"href")
    sources <- data.frame(edition="html",slide=i,printed=links,path=local_source(links))
    list(parts=parts,sources=sources)
}
early_pages <- lapply(page,read_html_page)

# 2. The actual PowerPoint contains text boxes and editable tables in
# different parts from the speaker notes. Read both. The relationship
# ID belongs to this particular slide, not to the whole presentation.
read_part <- function(deck, members, name) {
    bytes <- members$Length[match(name,members$Name)]
    if (is.na(bytes)) stop("Cannot find ",name," in ",deck)
    stream <- unz(deck,name,open="rb")
    on.exit(close(stream))
    readBin(stream,"raw",bytes)
}

read_powerpoint_page <- function(i, version, deck, members) {
    part <- function(name) read_xml(read_part(deck,members,name))
    slide <- part(sprintf("ppt/slides/slide%d.xml",i))
    notes <- part(sprintf("ppt/notesSlides/notesSlide%d.xml",i))
    boxes <- xml_find_all(slide,"//p:sp")
    labels <- xml_attr(xml_find_first(boxes,".//p:cNvPr"),"name")
    printed <- setNames(xml_text(boxes),labels)
    table_rows <- xml_find_all(slide,"//*[local-name()='tr']")
    cells <- lapply(seq_along(table_rows),function(j) {
        row <- xml_text(xml_find_all(table_rows[[j]],"./*[local-name()='tc']"))
        setNames(row,sprintf("row %d col %d",j,seq_along(row)))
    })
    note_text <- xml_text(xml_find_all(notes,"//*[local-name()='t']"))
    divider <- match("Repository sources",note_text)
    if (is.na(divider)) stop("Missing source heading in ",version," page ",i)
    bullets <- note_text[seq_len(divider-1L)]
    bullets <- sub("^• ","",bullets[nzchar(bullets)])
    refs <- note_text[(divider+1L):length(note_text)]
    words <- c(printed,unlist(cells),setNames(bullets,paste("note",seq_along(bullets))))
    parts <- data.frame(edition=version,slide=i,field=names(words),text=unname(words))
    sources <- data.frame(edition=version,slide=i,printed=refs,path=local_source(refs))
    key <- if (i==1) "Opening result" else "Conclusion"
    title <- data.frame(edition=version,slide=i,title=unname(printed[[key]]))

    pictures <- xml_find_all(slide,"//p:pic")
    if (!length(pictures)) return(list(title=title,parts=parts,sources=sources))
    relations <- part(sprintf("ppt/slides/_rels/slide%d.xml.rels",i))
    links <- xml_children(relations)
    rid <- xml_text(xml_find_all(pictures,".//*[local-name()='blip']/@*[local-name()='embed']"))
    media <- sub("^/","",xml_attr(links,"Target")[match(rid,xml_attr(links,"Id"))])
    bounds <- xml_find_first(pictures,".//*[local-name()='xfrm']/*[local-name()='ext']")
    image_hash <- vapply(media,function(name) digest::digest(
        read_part(deck,members,name),"sha256",serialize=FALSE),"",USE.NAMES=FALSE)
    images <- data.frame(edition=version,slide=i,panel=seq_along(pictures),media,
        width_emu=as.numeric(xml_attr(bounds,"cx")),height_emu=as.numeric(xml_attr(bounds,"cy")),
        sha256=image_hash)
    list(title=title,parts=parts,sources=sources,images=images)
}
read_powerpoint <- function(version) {
    deck <- file.path(build,version,"BAP1.pptx")
    members <- unzip(deck,list=TRUE)
    count <- sum(grepl("^ppt/slides/slide[0-9]+[.]xml$",members$Name))
    cat(sprintf("%s has %d pages\n",version,count))
    lapply(seq_len(count),read_powerpoint_page,version,deck,members)
}
drafts <- do.call(c,lapply(versions,read_powerpoint))
all_pages <- c(early_pages,drafts)
wording <- bind_rows(lapply(all_pages,`[[`,"parts"))
slides <- bind_rows(html_slides,bind_rows(lapply(drafts,`[[`,"title")))
sources <- bind_rows(lapply(all_pages,`[[`,"sources")) %>%
    mutate(available=file.exists(path))
pictures <- bind_rows(lapply(drafts,`[[`,"images"))
print(filter(slides,slide==example_slide))
print(filter(sources,!available))

# 3. Hold slide and field fixed across the three PowerPoint drafts. A
# blank is a field absent in that version. In particular the proposal
# slides describe possible tests and supply no new measurements.
stopifnot(!anyDuplicated(wording[c("edition","slide","field")]))
revisions <- wording %>%
    filter(edition!="html") %>%
    tidyr::pivot_wider(names_from=edition,values_from=text,values_fill="") %>%
    filter(layout!=review | review!=release)
print(count(revisions,slide))
print(filter(revisions,slide==example_slide))

# 4. Find the source calculation for each document. Several earlier pages
# now lead to the same R chapter. Page 22 of the HTML and slide 14 of the
# talk both restrict to sites observed in the external maturation data.
chapter <- function(ids,editions,book) {
    keep <- slides$edition %in% editions & slides$slide %in% ids
    data.frame(slides[keep,c("edition","slide")],chapter=book)
}
reading <- bind_rows(
    chapter(c(1,4:7,27,28),versions,"97_gene_discussion"),
    chapter(c(3,10,16,20,22),versions,"97_chromatin_discussion"),
    chapter(c(9,11,21,29),versions,"97_contact_discussion"),
    chapter(c(15,17:19,30),versions,"97_rna_discussion"),
    chapter(c(2,8,12:14,23:26),versions,"97_meeting"),
    chapter(13:17,"html","97_gene_discussion"),
    chapter(c(4:6,24,27,28),"html","97_chromatin_discussion"),
    chapter(c(18:20,25,26,36,37),"html","97_contact_discussion"),
    chapter(c(21,23,31,34,35),"html","97_rna_discussion"),
    chapter(c(1:3,7:12,22,29,30,32,33,38:40),"html","97_meeting"))
slides <- left_join(slides,reading,by=c("edition","slide"),relationship="one-to-one")
stopifnot(!anyNA(slides$chapter))

# 5. The numbered guide is a third index. Figure 8 there is a joint
# histone and RNA comparison. It does not refer to either slide 8.
guide <- readLines(file.path(discussion,"lab-meeting-figures.md"))
rows <- grep("^\\*\\*\\[",guide)
links <- regmatches(guide[rows],gregexpr("(?<=\\]\\()[^)]+",guide[rows],perl=TRUE))
stopifnot(all(lengths(links)==2L))
figure_guide <- data.frame(id=as.integer(substr(guide[rows],4,5)),
    copy=local_source(vapply(links,`[`,"",1L)),
    original=local_source(vapply(links,`[`,"",2L)),question=guide[rows+1L])
print(filter(figure_guide,id==example_slide))
for (table_name in c("slides","wording","revisions","sources","pictures","figure_guide")) {
    path <- file.path(out,paste0(table_name,".tsv"))
    write_precise(get(table_name),path)
    cat(nrow(get(table_name)),"rows in",path,"\n")
}
