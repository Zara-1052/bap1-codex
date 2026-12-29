# Rscript verification/contacts/check_embedded.R
# Recover the numerical records that survived early interruptions.
# Use the R measurements from 30, 31 and 36. The earlier example rows
# display six decimals, the four continuity peaks ten significant digits.
source("verification/contacts/compare.R")
folder <- "36_architecture/tables"
root <- "../investigations/architecture"
logs <- file.path(root,"logs")
v <- "verification/contacts"
checks <- list()

# The attempted animal-table read used the wrong header. The earlier
# printout contains the twenty gene-position examples before that error.
notes <- readLines(file.path(logs,"windows_initial.log"))
stopifnot(any(grepl("KeyError: 'experiment name'",notes,fixed=TRUE)))
study <- file.path(Sys.getenv("NUCLEAR_SOURCES","/data2/codex/work/downloads/nuclear"),
                   "NIHMS1985639-supplement-Table_S2.xlsx")
first <- readxl::read_xlsx(study,n_max=0,.name_repair="unique_quiet")
fixed <- readxl::read_xlsx(study,skip=1,n_max=0,.name_repair="unique_quiet")
stopifnot(!"experiment name" %in% names(first),"experiment name" %in% names(fixed))
example <- grep("^ *name +assignment",notes)
previous <- as.data.table(read.table(text=notes[example+0:20],header=TRUE))
stopifnot(all(previous$valid %in% c("True","False")))
previous[,valid := valid=="True"]
checks$examples <- check_columns(fread(file.path(folder,"wide_examples.tsv")),previous,
               "early S2 read, measurements before failure",keys=c("name","assignment"),tolerance=5.01e-7)

# The first boundary run expected idx rather than index, the second
# tried calling an object bound to a Series. Both printed the complete
# unadjusted continuity check and the four example peaks before stopping.
index <- names(fread(file.path(folder,"wide_profiles.tsv.gz"),nrows=0L))
stopifnot("index" %in% index,!"idx" %in% index)
current <- fread(file.path(folder,"boundary_continuity.tsv"))
positions <- fread(file.path(folder,"s23b_examples.tsv"))
matched <- sum(fread(file.path(folder,"boundary_assay_support.tsv.gz"))$eligible)
for (suffix in c("_initial","_shadow","")) {
    log <- readLines(file.path(logs,paste0("boundary_checks",suffix,".log")))
    if (suffix=="_initial") stopifnot(any(grepl("['idx'] are in the columns",log,fixed=TRUE)))
    if (suffix=="_shadow") stopifnot(any(grepl("'Series' object is not callable",log,fixed=TRUE)))
    if (suffix!="_initial") stopifnot(paste("matched",matched) %in% log)
    line <- grep("np.float64",log,value=TRUE,fixed=TRUE)
    fields <- function(pattern) unlist(regmatches(line,gregexpr(pattern,line,perl=TRUE)))
    r <- as.numeric(gsub("[()]","",fields("(?<=np[.]float64)\\([0-9.e+-]+\\)")))
    n <- as.integer(gsub("[()]","",fields("(?<=np[.]int64)\\([0-9]+\\)")))
    terms <- gsub("'","",fields("'[^']+'"))
    expected <- data.table(score=terms[seq(1,length(terms),2)],assignment=terms[seq(2,length(terms),2)],
                neighbors=n,r=r)
    stopifnot(nrow(expected)==12L)
    checks[[paste0("continuity",suffix)]] <- check_columns(current,expected,paste0("continuity",suffix),
                  keys=c("score","assignment"),exact="neighbors",tolerance=1e-11)
    peaks <- read.table(text=grep("S23B center",log,value=TRUE),header=FALSE)
    expected <- data.table(chromosome=peaks$V1,pictured=peaks$V4,peak=peaks$V6,chi=peaks$V8)
    x <- positions[,.(chromosome,pictured,peak=get("center (bp)"),chi=get("chi-squared"))]
    checks[[paste0("illustrations",suffix)]] <- check_columns(x,expected,
          paste0("illustrations",suffix),"chromosome",exact=c("pictured","peak"),relative=5.01e-10)
}
before <- readLines(file.path(logs,"verify_initial.log"))
after <- readLines(file.path(logs,"verify.log"))
stopifnot(any(grepl("results/hashes.tsv",before,fixed=TRUE)),any(grepl("link checks passed",after,fixed=TRUE)))
cat("The initial missing manifest link occurred before the later check of 268 paths.\n")

# The initial Juicer probe named an unavailable accessor. The corrected
# one reads the three actual candidate resolutions for each map.
exported <- getNamespaceExports("strawr")
stopifnot(!"readHicResolutions" %in% exported,"readHicBpResolutions" %in% exported)
libraries <- fread("30_loops/tables/juicer_libraries.tsv")
for (file in libraries$file) stopifnot(all(c(5000L,10000L,25000L) %in% strawr::readHicBpResolutions(file)))
cat("Confirmed available resolutions in",nrow(libraries),"Hi-C files.\n")

# The ten regenerated 31c/d scientific tables are byte-identical.
# The earlier verification writer used blanks instead of NA and stored
# shorter decimal text. Compare all of its fields after decoding.
for (file in c("31c_early.tsv","31d_labels_and_widths.tsv")) {
    earlier <- fread(file.path(v,"31cd_previous",file),na.strings=c("","NA"))
    current <- fread(file.path(v,file),na.strings=c("","NA"))
    # The two verifier releases order their diagnostic rows differently.
    # Recalculate both orders and require that every reported worst row
    # and record is the first maximum for that order, even when tied.
    if (file=="31d_labels_and_widths.tsv") {
        ids <- c("stage","query","target","geometry")
        raw <- fread("31_panels/tables/label_changes.tsv")[panel!="2E" & geometry!="live",
                     .(stage,query=QuerySet,target=TargetSet,
                       geometry=ifelse(geometry=="annotation","staged","full"),log2OR,change_vs_live)]
        ref <- fread("../reviews/synthesis_contacts/checks/geometry.tsv")
        z <- merge(raw,ref,by=ids,suffixes=c("",".src"))
        z[,key_string := do.call(paste,c(.SD,sep="|")),.SDcols=ids]
        orders <- list(earlier=do.call(order,c(unname(as.list(z[,..ids])),list(method="radix"))),
                       current=do.call(base::order,unname(as.list(z[,..ids]))))
        records <- list()
        marked <- which(current$stage=="annotation and full panel cells" &
                        current$field %in% c("log2OR","change_vs_live"))
        for (i in marked) for (mode in names(orders)) {
            entry <- if(mode=="earlier") earlier[i] else current[i]
            table <- z[orders[[mode]]]
            key <- entry$field
            gap <- abs(table[[key]]-table[[paste0(key,".src")]])
            worst <- which.max(gap)
            stopifnot(worst==entry$row,table$key_string[worst]==entry$record,
                      abs(max(gap)-entry$max_abs)<1e-25)
            records[[length(records)+1L]] <- data.table(mode,key,worst,record=entry$record,
                        maximum=max(gap),equal_maximum=sum(gap==max(gap)))
        }
        write_precise(rbindlist(records),file.path(v,"31cd_diagnostic_order.tsv"))
        # Keep row and record identity checks for all other diagnostics.
        checks$diagnostic <- check_columns(current[-marked],earlier[-marked],
                          "all other diagnostic references",fields=c("row","record"))
        current <- current[,!c("row","record")]
        earlier <- earlier[,!c("row","record")]
    }
    checks[[file]] <- check_columns(current,earlier,paste("prior serialization",file),
       tolerance=1e-25,relative=5.01e-15,exact=c("different","failures","n","missing","row"))
}
write_comparisons(checks,"embedded.tsv")
