# verification/rna/check_97ex1720.R
# Rscript verification/rna/check_97ex1720.R from research/R in mariner_env
# Require exact source identifiers, labels and table cells. The arithmetic
# examples are hypothetical. They do not test a fit on observed data.
source("shared/precision.R")
chapter <- "97_explanations"
evidence <- "verification/rna"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
papers <- file.path(work,"downloads/literature")
supplement <- Sys.getenv("BAP1_MECHANISM_LITERATURE",
    file.path(work,"scratch/synthesis_mechanism/downloads/literature"))
picture <- file.path(work,"retained/polycomb/conway/gr1.jpg")
sources <- c(introduction="astra-introduction.md",interpretation="astra-interpretation.md",proposal="DNTM3A1-experiment.md")
notes <- lapply(sources,function(f) readLines(file.path("../discussion",f),encoding="UTF-8"))
read <- function(name) read.delim(file.path(chapter,"tables",paste0(name,".tsv")))
claims <- list()
note <- function(id,line,field,computed,kind="illustration",token=computed) {
  text <- notes[[id]][line]
  stopifnot(length(computed)==1L,length(token)==1L,!is.na(token),nzchar(token))
  if (!grepl(token,text,fixed=TRUE)) stop(id," line ",line," cannot locate ",token)
  claims[[length(claims)+1L]] <<- data.frame(file=sources[[id]],line,field,kind,token,computed)
}
intro <- "introduction"
reading <- "interpretation"
proposal <- "proposal"
fmt <- function(x) format(x,trim=TRUE,big.mark=",",scientific=FALSE)
pct <- function(x) paste0(fmt(x),"%")
table_check <- function(id,line,values) {
  cells <- trimws(strsplit(notes[[id]][line],"|",fixed=TRUE)[[1]])
  data <- gsub("*","",cells[-(1:2)],fixed=TRUE)
  if (!identical(as.character(data),as.character(values))) {
    print(list(line=line,observed=data,computed=values))
    stop("Illustrated cells differ")
  }
  for (j in seq_along(data)) note(id,line,paste("column",j+1L),values[j])
}

# 1. Check the independent target total from the diagram against the
# retained paper. For two papers only the study's earlier copy remains.
# The assignments below refer to printed names. No sequence was altered.
cited <- read("cited_sources")
target <- read("conway_targets")
files <- strings <- list()
for (i in seq_len(nrow(cited))) {
  record <- cited[i,]
  file <- file.path(c(papers,supplement),paste0(record$pmcid,".xml"))
  path <- file[file.exists(file)][1]
  document <- xml2::read_xml(path,options="NONET")
  front <- xml2::xml_find_first(document,"//front/article-meta")
  identifier <- function(key) xml2::xml_text(xml2::xml_find_first(front,paste0("./article-id[@pub-id-type='",key,"']")))
  years <- xml2::xml_text(xml2::xml_find_all(front,"./pub-date/year"))
  stopifnot(identifier("pmid")==as.character(record$pmid),identifier("pmcid")==record$pmcid,
      tolower(identifier("doi"))==tolower(record$doi),record$publication_year %in% years)
  files[[i]] <- data.frame(record,source=ifelse(path==file[1],"literature","mechanism reading copy"),
            sha256=digest::digest(file=path,algo="sha256"))
  strings[[record$pmcid]] <- xml2::xml_text(xml2::xml_find_all(document,"//body//p"))
}
stopifnot(digest::digest(file=picture,algo="sha256")=="7a08d4142798df2bb377139e46573db3ee110e7db21611f7ce9947c57eff3485")
labels <- read.delim(file.path(chapter,"support/conway_panel_b.tsv"))
stopifnot(nrow(labels)==7L,sum(labels$inside_HA_BAP1)==4L,all(labels$label_x_px>504L),
    all(labels$label_y_px>=30 & labels$label_y_px<=175),sum(labels$genes[labels$inside_HA_BAP1])==target$total)
published <- paste(fmt(target$total),"BAP1 target genes")
paper <- "PMC8428331"
hit <- which(grepl(published,strings[[paper]],fixed=TRUE))
stopifnot(length(hit)==1L)
note(proposal,154,"published circle labels",published,"paper total")
for (pair in list(c(reading,89,"PMC4707072"),c(reading,151,"PMC8683082"),c(proposal,150,"PMC8428331"),
                  c(proposal,198,"PMC11352909"),c(proposal,286,"PMC8091973"))) {
  date <- cited$publication_year[match(pair[3],cited$pmcid)]
  note(pair[1],as.integer(pair[2]),"publication year",as.character(date),"citation identifier")
}
# The figure caption and body of one paper disagree in residue numbering.
# Test the label in the discussion against the main text, and retain a
# separate indicator for the discrepancy. These are bibliographic checks.
g <- strings[["PMC11352909"]]
body <- which(grepl("206WLARW210/AAARA",g,fixed=TRUE))
caption <- which(grepl("W207A, L208A",g,fixed=TRUE))
stopifnot(length(body)==1L,length(caption)>=1L,any(grepl("W206A, L207A",g,fixed=TRUE)))
note(proposal,203,"published start","206","paper body, caption differs")
note(proposal,203,"published end","210","paper body")
for (term in c("R181E","W330R")) {
  stopifnot(any(grepl(term,g,fixed=TRUE)))
  note(proposal,ifelse(term=="R181E",202L,209L),"variant name",term,"paper label")
}
stopifnot(any(grepl("22–209",strings[["PMC9295050"]],fixed=TRUE)),
          any(grepl("C91S",strings[[paper]],fixed=TRUE)))
note(proposal,247,"printed region","22–209","paper label")
note(proposal,266,"variant name","C91S","paper label")
write_precise(do.call(rbind,files),file.path(evidence,"97ex_publications.tsv"))
cat("Conway total in body paragraph",hit,". Gretarsson body",body,"caption",caption,"\n")

# 2. The first duplex has opposite orientations. Check both labels
# in the motif illustration without treating it as a fitted 8-mer.
word <- read("example_duplex")
spaced <- function(x) paste(strsplit(x,"",fixed=TRUE)[[1]],collapse=" ")
note(reading,14,"first side",spaced(word$forward_5_to_3))
note(reading,15,"complement",spaced(word$partner_3_to_5))
note(reading,21,"first side",spaced(word$forward_5_to_3))
note(reading,22,"reoriented partner",spaced(word$partner_5_to_3))
example <- read("example_amount")
note(intro,180,"starting cytosines",fmt(unique(example$cytosines)))
for (i in 1:2) table_check(intro,183+i,c(example$M[i],example$H[i],example$typed[i],pct(example$share_pct[i])))
product <- read("example_product")
for (i in 1:2) for (field in names(product)[-1]) note(reading,226,paste(field,i),pct(product[[field]][i]))
sides <- read("example_strands")
for (i in 1:3) table_check(reading,191+i,c(pct(sides$favored[i]),pct(sides$opposite[i]),
                                  pct(sides$mean_pct[i]),paste(sides$gap_points[i],"pp")))
bounds <- read("example_bounds")
note(reading,240,"favored marginal",pct(bounds$favored))
note(reading,240,"opposite marginal",pct(bounds$opposite))
configurations <- read("example_configurations")
for (i in 1:5) table_check(reading,245+i,vapply(configurations[[i+1]],pct,""))
stopifnot(all(configurations$favored==bounds$favored),all(configurations$opposite==bounds$opposite),
   all(configurations$asymmetric==c(bounds$lower,bounds$upper)),all(configurations$gap==bounds$lower))

# 3. Demonstration numbers in the discussion are given without
# replication or sampling variability. Check their exact simple effects.
design <- read("example_interactions")
columns <- c("WT","Bap1","Dnmt3a","both")
for (j in 1:4) {
  table_check(proposal,78+j,pct(design[[columns[j]]][1]))
  table_check(proposal,120+j,sprintf("%.1f%%",design[[columns[j]]][2]))
}
note(proposal,84,"Bap1 contrast",sprintf("%+d percentage points",design$reference_points[1]))
stopifnot(design$residual_points[1]==0)
note(proposal,84,"residual","zero")
note(proposal,84,"interaction",paste0("−",fmt(abs(design$interaction_points[1]))," points"))
stopifnot(all(design$interaction_points==c(-15,-1.5)))
coefficients <- read("example_coefficients")
stopifnot(identical(coefficients$interaction,c(1L,-1L,-1L,1L)),
     all(is.na(coefficients$observed_occupancy)),all(is.na(coefficients$observed_modification)))
note(proposal,126,"statistical uncertainty","unidentified from illustrative means",
      "unsupported significance language","strong interaction statistically")
for (j in 1:4) note(proposal,ifelse(j<=2,232,230),"symbolic group",coefficients$symbolic_column[j],
                    "symbolic expression")

# 4. A direct display uses the unrounded split. Its upper endpoint
# differs by 0.01 from the prose. There is no change in the source mean.
note_path <- "../investigations/valleys/README.md"
range <- read.delim(file.path(chapter,"historical/summit_label_impact.tsv"))
detail <- read.delim(file.path(chapter,"historical/summit_labels.tsv"))
text <- readLines(note_path,encoding="UTF-8")[28]
stopifnot(grepl(range$printed,text,fixed=TRUE),range$changed_labels==1L,
    range$changed_signs==0L,detail$early[detail$changed]==1L,detail$late[detail$changed]==1L,
    range$adult==mean(detail$adult),range$corrected==paste(sub("^-","−",sprintf("%.2f",base::range(detail$adult))),collapse=" to "))
claims[[length(claims)+1L]] <- data.frame(file="investigations/valleys/README.md",line=28,
        field="adult range",kind="historical upper label corrected",token=range$printed,computed=range$corrected)
records <- do.call(rbind,claims)
print(table(records$file,records$kind))
write_precise(records,file.path(evidence,"97ex1720.tsv"))
cat(nrow(records),"paper, example and historical checks\n")
