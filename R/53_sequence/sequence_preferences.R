# 53_sequence/sequence_preferences.R
# Look up a single workbook or archive by article and filename fragment.
# Recheck its digest before scoring any sequence.
source("shared/precision.R")
supplement <- function(table,article,part,tables="53_sequence/tables") {
  files <- read.delim(file.path(tables,paste0(table,"_tables.tsv")),check.names=FALSE)
  selected <- files[files$article==article & grepl(part,files$name,fixed=TRUE), ]
  stopifnot(nrow(selected)==1L)
  path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/sequence",selected$name)
  stopifnot(digest::digest(file=path,algo="sha256")==selected$sha256)
  path
}
# Lexicographic base-4 order with the rightmost position varying fastest.
alphabet <- c("A","C","G","T")
contexts <- function(n) {
  digits <- 0:(4^(2*n)-1L)
  bases <- lapply(rev(0:(2*n-1)),function(j) alphabet[1L+(digits %/% 4^j)%%4])
  do.call(paste0,append(bases,list("CG"),after=n))
}
reverse_word <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(x)))
clean_word <- function(x) gsub(" ","",x,fixed=TRUE)
# Inspect the foreground colour via the shared spreadsheet style table.
# Cell style numbers and fill IDs in the XML are zero based.
limit_cells <- function(path,sheet,addresses) {
  read_part <- function(name) {
    con <- unz(path,name,"rb")
    on.exit(close(con))
    xml2::xml_ns_strip(xml2::read_xml(con))
  }
  styles <- read_part("xl/styles.xml")
  fills <- xml2::xml_find_all(styles,".//fills/fill")
  colours <- xml2::xml_attr(xml2::xml_find_first(fills,".//fgColor"),"rgb")
  colour_id <- as.integer(xml2::xml_attr(xml2::xml_find_all(styles,".//cellXfs/xf"),"fillId"))
  data <- read_part(paste0("xl/worksheets/sheet",sheet,".xml"))
  cells <- xml2::xml_find_all(data,".//sheetData/row/c")
  selected <- match(addresses,xml2::xml_attr(cells,"r"))
  stopifnot(!anyNA(selected))
  style <- as.integer(xml2::xml_attr(cells[selected],"s"))
  style[is.na(style)] <- 0L
  fill <- colour_id[style+1L]
  colour <- colours[fill+1L]
  colour[is.na(colour) & fill==0L] <- "00000000"
  if (!all(colour %in% c("00000000","FFFFFF00"))) {
    print(table(fill,colour,useNA="always"))
    stop("Unrecognized workbook fill")
  }
  colour=="FFFFFF00"
}
