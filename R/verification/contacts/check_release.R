# Rscript verification/contacts/check_release.R
# From research/R. Reconcile the contact, non-CG and independent audit chapters with
# source responsibilities, source bytes, guides and recorded executions.
# This file checks the map. Only the linked numerical tests check results.
library(data.table)
setDTthreads(1L)
out <- "verification/contacts"
roots <- c("29_contacts","30_loops","31_panels","32_promoters","33_compartments",
           "34_regional","35_partners","36_architecture","37_nuclear","38_gene_contacts",
           "39_contact_reviews","39_trans","66_noncg","89_kinetics",
           "90_genotype","91_alignment","92_provenance","93_rechecks","94_claims","97_contact_discussion","97_gene_discussion")
coverage <- fread(file.path(out,"coverage.tsv"),quote="",na.strings=NULL)
source <- fread("verification/source_inventory.tsv",quote="",na.strings=NULL)
all_files <- fread("verification/reference_files.tsv",quote="",na.strings=NULL)
stopifnot(all(dir.exists(roots)),!anyDuplicated(coverage),
          !anyDuplicated(source$source),!anyDuplicated(all_files$source))
hash <- function(path) digest::digest(file=path,algo="sha256")
save <- function(x,file) fwrite(x,file.path(out,file),sep="\t",na="NA")

# 1. Inventory to assignments, then assignments to the original files.
# Shared scripts outside these directories have selected responsibilities
# only. The main coverage table covers other contributions to these files.
scope <- paste0("^(investigations/(contacts|architecture|nuclear|gene_contacts|noncg|kinetics)|paper|",
     "reviews/(audit_contacts|architecture|paper[^/]*|synthesis_contacts|synthesis_partner_check|",
     "synthesis_gene_check|synthesis_scale_check|opus_audit/(hic_outside_note|astra_trans))|synthesis/hic)/")
unassigned <- source[grepl(scope,source) & !source %in% coverage$source]
if (nrow(unassigned)) {print(unassigned[1]);stop("Unmapped responsibility")}
# Some of these review computations have an earlier home in the assay
# chapter. Check both source maps without turning partial or pending
# entries into automatic coverage. A successful map check indicates that
# each source has a record. Read the limits for remaining gaps.
audits <- c("genotype_sweep_dna_hic_rna","align_filters","code_main","upstream","coverage_matrix","provenance",
            "astra_unreviewed","docfix","factcheck","final_factcheck")
survey <- source[startsWith(source,"reviews/opus_audit/")]
survey[,unit:=vapply(strsplit(source,"/",fixed=TRUE),"[",character(1),3L)]
shared <- fread("verification/coverage.tsv",quote="",na.strings=NULL)
elsewhere <- shared[!status %in% c("pending","partial") & !grepl("^9[0-3]_|^94_claims/",section)]
overlap <- survey[unit %in% audits]
overlap[,`:=`(contact_map=source %in% coverage$source,other_section=source %in% elsewhere$source)]
unmatched <- overlap[contact_map==FALSE & other_section==FALSE]
if(nrow(unmatched)) {print(unmatched);stop("Unassigned audit program")}
save(overlap,"release_audits.tsv")
sources <- coverage[,.(responsibilities=.N),by=source]
sources[,scope := ifelse(grepl(scope,source),"entire study","selected roles")]
program_paths <- source$source
sources[,inventory := source %in% program_paths]
sources[,original := all_files[sources,on="source",sha256]]
sources[,current := vapply(file.path("..",source),hash,"")]
changed <- sources[is.na(original) | original!=current]
if (nrow(changed)) {print(changed[1]);stop("Source bytes changed")}
save(sources,"release_sources.tsv")

# 2. Sources to outputs and evidence, including references to directories.
# Preserve the status and limitations for every row. A file's presence
# does not resolve a missing upstream stage or historical difference.
owned <- unique(unlist(coverage[,.(section,output,evidence)],use.names=FALSE))
paths <- data.table(path=owned)
paths[,directory := dir.exists(path)]
paths[,bytes := file.info(path)$size]
paths[,present := !is.na(bytes) & (directory | bytes>0)]
bad <- paths[!present | startsWith(path,"/") | startsWith(path,"../")]
if (nrow(bad)) {print(bad[1]);stop("Broken chapter output or evidence")}
save(paths,"release_targets.tsv")
status <- coverage[,.(responsibilities=.N,files=uniqueN(source)),by=status]
save(status,"release_status.tsv")
print(status)

# 3. Guide targets and R dependencies. Ignore web links and strip fragments
# for local presence checks. Inspect only analysis prose, not status notes.
walk <- function(roots,pattern) unlist(lapply(roots,list.files,pattern=pattern,
                                         full.names=TRUE,recursive=TRUE),use.names=FALSE)
markdown <- setdiff(walk(c(roots,out),"[.]md$"),file.path(out,"STATUS.md"))
files <- walk(roots,"[.]R$")
sections <- files[startsWith(basename(files),"section_")]
matches <- function(text,expression) unlist(regmatches(text,gregexpr(expression,text,perl=TRUE)),use.names=FALSE)
links <- rbindlist(lapply(markdown,function(p) {
    raw <- matches(readLines(p,warn=FALSE),"\\]\\([^()]+\\)")
    target <- sub("#.*$","",sub("\\)$","",sub("^\\]\\(","",raw)))
    target <- target[nzchar(target) & !grepl("^(https?|mailto):",target)]
    resolved <- ifelse(startsWith(target,"/"),target,file.path(dirname(p),target))
    if (!length(resolved)) return(NULL)
    data.table(guide=p,target,exists=file.exists(resolved),external=startsWith(target,"/"),
               normalized=normalizePath(resolved,mustWork=FALSE))
}))
if (any(!links$exists)) {print(links[exists==FALSE]);stop("Broken link")}
save(links[,!"normalized"],"release_links.tsv")
undocumented <- sections[!normalizePath(sections) %in% links$normalized]
if (length(undocumented)) stop("No guide link to ",undocumented[1])
missing <- setdiff(sections,coverage$section)
if (length(missing)) stop("No source role for ",missing[1])

# 4. A successful process and the exact numbered section digest.
# Commands retained from failed attempts cannot satisfy this test.
logs <- walk("logs/contacts","[.]log$")
record <- rbindlist(lapply(logs,function(p) {
    lines <- readLines(p,warn=FALSE,skipNul=TRUE)
    digest_line <- grep("^[0-9a-f]{64}  [^ ]+[.]R$",lines,value=TRUE)
    if (!length(digest_line)) return(NULL)
    data.table(log=p,script=substring(digest_line,67L),hash=substr(digest_line,1,64),
      success=any(grepl("^status=0$|^[[:space:]]*Exit status: 0$",lines)))
}))
dependencies <- list()
summary <- list()
for (p in files) {
    lines <- readLines(p,warn=FALSE)
    parsed <- parse(text=lines)
    if (!length(parsed)) stop("Empty R program ",p)
    named <- p %in% sections
    if (named) {
        header <- paste(head(lines,16),collapse="\n")
        required <- c(p,paste("Rscript",p),"research/R","?","Input","Output")
        if (!all(vapply(required,function(label)grepl(label,header,fixed=TRUE),TRUE))) stop("Header ",p)
    }
    calls <- matches(lines,"(?:sys[.])?source\\(\\s*['\"][^'\"]+[.]R['\"]")
    if (length(calls)) {
        included <- sub("['\"]$","",sub("^[^'\"]*['\"]","",calls))
        if (!all(file.exists(included))) stop("Missing R import in ",p)
        dependencies[[p]] <- data.table(script=p,helper=included)
    }
    bytes <- hash(p)
    ran <- record[script==p & hash==bytes & success]
    summary[[p]] <- data.table(script=p,numbered=named,sha256=bytes,expressions=length(parsed),
        successful_logs=nrow(ran),example=if(nrow(ran)) tail(sort(ran$log),1L) else NA_character_)
}
programs <- rbindlist(summary)
deps <- unique(rbindlist(dependencies))
broken <- programs[(numbered & successful_logs==0L) | (!numbered & !script %in% deps$helper)]
if (nrow(broken)) {print(broken);stop("A section or helper has no supporting link")}
save(programs,"release_programs.tsv")
save(deps,"release_imports.tsv")

# 5. Check every figure is readable independently of the plotting software.
figures <- walk(roots,"[.]pdf$")
pages <- rbindlist(lapply(figures,function(p) {
    header <- system2("pdfinfo",shQuote(p),stdout=TRUE)
    n <- as.integer(sub("^Pages:[[:space:]]*","",grep("^Pages:",header,value=TRUE)))
    stopifnot(length(n)==1L,n>0)
    data.table(file=p,pages=n,sha256=hash(p),linked=normalizePath(p) %in% links$normalized,
               folder_linked=normalizePath(dirname(p)) %in% links$normalized)
}))
save(pages,"release_figures.tsv")
print(pages[!linked & !folder_linked])
for (chapter in roots) cat(chapter,sum(startsWith(sections,paste0(chapter,"/"))),"sections\n")
cat(nrow(coverage),"roles,",nrow(sources),"original files,",nrow(paths),"target paths\n")
cat(length(files),"analysis R files,",length(sections),"numbered scripts with matching successful runs\n")
cat(nrow(links),"guide links,",sum(links$external),"absolute EC2 links,",length(figures),"PDFs,",sum(pages$pages),"pages\n")
cat("All checked chapter links, source files, imports, headers and run records pass.\n")
