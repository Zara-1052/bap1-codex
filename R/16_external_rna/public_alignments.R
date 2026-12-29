# 16_external_rna/public_alignments.R
# Shared checks for retained public measurements. See 16c for all STAR runs
# and 16d for body and intronic counts. No marker substitutes for a recount.

# Keep one row per measured file so a corrupted prior run can be located.
verify_files <- function(folder,expected) {
  filenames <- names(expected)
  current <- vapply(file.path(folder,filenames),
                    function(f) digest::digest(file = f,algo = "sha256"),character(1))
  invalid <- which(current != unlist(expected))
  if (length(invalid)) stop("Changed file ",names(current)[invalid[1]])
  data.frame(directory = basename(dirname(folder)),accession = basename(folder),
             file = filenames,sha256 = unname(current))
}

# The four STAR diagnostic rows precede versioned genes. GeneCounts assigns
# a fragment at most once within each strand definition. Reconcile all three
# totals against the independent mapping log before choosing a strand.
star_measurements <- function(folder,spots) {
  log <- readLines(file.path(folder,"Log.final.out"))
  pieces <- strsplit(log[grepl("|",log,fixed = TRUE)],"|",fixed = TRUE)
  field <- function(i) trimws(vapply(pieces,function(x) x[i],character(1)))
  stats <- setNames(field(2),field(1))
  unique_pairs <- as.numeric(stats[["Uniquely mapped reads number"]])
  stopifnot(as.numeric(stats[["Number of input reads"]]) == spots)
  counts <- data.table::fread(file.path(folder,"ReadsPerGene.out.tab"),header = FALSE,
                sep = "\t",data.table = FALSE,nThread = 1,
                col.names = c("gene_id","unstranded","R1sense","R2sense"))
  categories <- c("N_unmapped","N_multimapping","N_noFeature","N_ambiguous")
  stopifnot(!anyDuplicated(counts$gene_id),identical(counts$gene_id[1:4],categories),
            all(as.matrix(counts[-1]) >= 0))
  assignments <- colSums(counts[-(1:4),-1])
  total <- assignments + colSums(counts[3:4,-1])
  if (any(assignments <= 0 | total != unique_pairs)) {
    print(data.frame(assignments,total,unique_pairs))
    stop("Fragment balance failed in ",folder)
  }
  list(log = stats,assigned = setNames(assignments,paste0("assigned_",names(assignments))),
       counts = counts[-(1:4), ],diagnostic = counts[1:4, ])
}

# Read each featureCounts row as one disjoint category in a single library.
# In this study the BAM filename occupies the last column heading.
body_measurements <- function(path) {
  counts <- data.table::fread(path,skip = 1L,header = TRUE,data.table = FALSE,nThread = 1)
  summary <- read.delim(paste0(path,".summary"))
  stopifnot(ncol(counts) == 7L,!anyDuplicated(counts$Geneid),ncol(summary) == 2L)
  names(counts)[7] <- "pairs"
  assigned <- summary[[2]][summary[[1]] == "Assigned"]
  stopifnot(length(assigned) == 1L,assigned == sum(counts$pairs),assigned > 0,
            all(counts$pairs >= 0 & counts$pairs == as.integer(counts$pairs)))
  counts
}
