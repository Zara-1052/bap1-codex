# 70_purkinje/section_70h_neuronal_sets.R
# Which genes contributed to the later neuronal and coordinated comparisons?
# Unit: a gene symbol after a term match or a MeCP2 peak assignment.
# Inputs: 06e calls, 70c2 gene shares, existing enrichment terms,
# GO.db biological processes, org.Mm.eg.db 3.21.0 and adult MeCP2 peak file.
# Outputs: 70_purkinje/tables/{neuronal_labels.tsv,neuronal_terms.tsv,
# neuronal_mappings.tsv.gz,annotation_sources.tsv,peak_assignments.tsv.gz}
# Working directory: research/R
# Rscript 70_purkinje/section_70h_neuronal_sets.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/geo_records.R")
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
public <- file.path(mariner,"biomodal/downstream/plots/visualizations/tables")
tables <- "70_purkinje/tables"
go_path <- Sys.getenv("BAP1_GO_SQLITE",system.file("extdata","GO.sqlite",package="GO.db"))
org_path <- Sys.getenv("BAP1_ORG_MM_SQLITE",system.file("extdata","org.Mm.eg.sqlite",package="org.Mm.eg.db"))
expected <- "81fa95c9b95f80eb3a8ea84eafd9dfc23176c456fa2bb057d8f20eb00c5c35d8"
lab <- read.delim("70_purkinje/historical/binary64/demethylation_ratio_all_genes.tsv")
peak_file <- file.path(mariner,"peaks/mecp2/MeCP2_annotated.txt")
enrichment_file <- file.path(public,"enrichment_go_bp.tsv")
annotation <- file.path(tables,"neuronal_mappings.tsv.gz")
term_file <- file.path(tables,"neuronal_terms.tsv")
data.table::setDTthreads(1L)

# 1. The original narrow list used the terms in a methylation
# enrichment table. That restriction can already select for changes.
# The later lists start from all annotated biological processes.
terms <- read.delim(enrichment_file,quote="")
selected_terms <- terms %>% filter(grepl("synap|neuron|axon",Description,ignore.case=TRUE))
narrow <- unique(unlist(strsplit(selected_terms$geneID,"/",fixed=TRUE)))
cat(nrow(selected_terms),"enrichment terms and",length(narrow),"narrow-list symbols\n")
print(head(selected_terms[c("ID","Description")]))

# 2. Recover the GOALL mapping including ancestors. Use the explicit
# package database versions for rebuilding and retain the exact input
# rows so the selection can also be inspected with only the R project.
read_sql <- function(path,sql) {
  handle <- DBI::dbConnect(RSQLite::SQLite(),dbname=path,flags=RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(handle))
  DBI::dbGetQuery(handle,sql)
}
rebuild <- nzchar(Sys.getenv("BAP1_ORG_MM_SQLITE")) ||
    (file.exists(org_path) && file_sha(org_path)==expected)
if (rebuild) {
  processes <- read_sql(go_path,"SELECT go_id, term FROM go_term WHERE ontology='BP'") %>%
      filter(!is.na(term),grepl("synap|neuron|axon|dendrit|nervous",term,ignore.case=TRUE)) %>%
      mutate(synapse=grepl("synap|axon",term,ignore.case=TRUE))
  stopifnot(!anyDuplicated(processes$go_id),all(grepl("^GO:[0-9]+$",processes$go_id)))
  choices <- paste0("'",processes$go_id,"'",collapse=",")
  sql <- paste0("SELECT DISTINCT a.go_id, b.gene_id, c.symbol FROM go_bp_all a ",
       "JOIN genes b ON a._id=b._id JOIN gene_info c ON a._id=c._id WHERE a.go_id IN (",choices,")")
  mapping <- read_sql(org_path,sql) %>% filter(!is.na(symbol),symbol!="")
  paths <- c(go_path,org_path,peak_file,enrichment_file)
  inputs <- data.frame(file=basename(paths),bytes=file.size(paths),sha256=vapply(paths,file_sha,""))
  write_precise(inputs,file.path(tables,"annotation_sources.tsv"))
  write_precise(processes,term_file)
  write_precise(mapping,annotation)
} else {
  cat("Using saved GO term and symbol mappings. Full reconstruction needs the documented database version.\n")
  processes <- data.table::fread(term_file,data.table=FALSE,na.strings="NA")
  mapping <- data.table::fread(annotation,data.table=FALSE,na.strings="NA")
}
broad <- unique(mapping$symbol)
synapse <- unique(mapping$symbol[mapping$go_id %in% processes$go_id[processes$synapse]])
print(data.frame(terms=nrow(processes),synapse_terms=sum(processes$synapse),
                 symbols=length(broad),synapse_symbols=length(synapse)))

# 3. For the coordinated set require significant 5mCG gain and
# 5hmCG loss plus a measured peak. Use the first peak at minimum
# absolute distance. Preserve input order in a tie.
peaks <- read.delim(peak_file,quote="",fill=TRUE)
named <- peaks %>% mutate(input_row=row_number()) %>% filter(!is.na(SYMBOL),SYMBOL!="")
nearest <- named %>% group_by(SYMBOL) %>%
   summarise(n_peaks=n(),mean_fold=mean(Fold,na.rm=TRUE),
         nearest_fold=Fold[which.min(abs(distanceToTSS))],nearest_fdr=FDR[which.min(abs(distanceToTSS))],
         nearest_source=input_row[which.min(abs(distanceToTSS))],
         tied=sum(abs(distanceToTSS)==min(abs(distanceToTSS),na.rm=TRUE),na.rm=TRUE),.groups="drop")
calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
positive <- filter(calls$adult_mc,significant,mod_difference>0)
negative <- filter(calls$adult_hmc,significant,mod_difference<0)
joint <- inner_join(select(positive,gene),select(negative,gene),by="gene",relationship="one-to-one")
measured <- left_join(joint,nearest,by=c(gene="SYMBOL"),relationship="one-to-one")
coordinated <- filter(measured,!is.na(nearest_fold))
print(table(has_measurement=!is.na(measured$nearest_fold)))
write_precise(measured,file.path(tables,"peak_assignments.tsv.gz"))

# 4. Mark every lab symbol before losing unmatched names in the
# Purkinje join. The two neuronal definitions overlap.
labels <- lab %>% select(gene,delta_ratio,mc_diff,hmc_diff) %>%
    mutate(narrow=gene %in% narrow,broad=gene %in% broad,synapse=gene %in% synapse,
           coordinated=gene %in% coordinated$gene)
print(colSums(labels[c("narrow","broad","synapse","coordinated")]))
write_precise(labels,file.path(tables,"neuronal_labels.tsv"))
cat("Saved membership and contributor tables in",tables,"\n")
