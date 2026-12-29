# 69_age_transfer/section_69at03_evoc_counts.R
# What strand differences do the five integer fields imply in each evoC pool?
# Unit    One sampled dyad and one pool, then a female/male evaluation pair.
# Inputs  Supplied evoC strand ZIP, 45a library order, 56a target coordinates.
# Outputs 69_age_transfer/tables/{evoc_pairs.rds,evoc_pool_depth.tsv}.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at03_evoc_counts.R

source("shared/precision.R")
source("38_gene_contacts/strand_counts.R")
zip <- Sys.getenv("BAP1_EVOC_ARCHIVE","../investigations/evoc_strands/input/evoc_strands.zip")
out <- "69_age_transfer/tables"
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
panel <- readRDS("56_direction/tables/em_panel.rds")
n <- nrow(panel)
fields <- c("num_mc","num_hmc","num_modc","num_c","num_total")
manifest <- archive_metadata(zip)
stopifnot(identical(manifest$fields,fields),manifest$layout=="site, strand (+ then -), field, C order",
          manifest$targets==n,all(libraries$offset==0:15))
cat("Source ZIP",digest::digest(file=zip,algo="sha256"),"\n")

# 1. Start again at the bytes. Within a dyad come five little-endian
# unsigned counts on plus, then the five corresponding counts on minus.
read_pool <- function(id) {
  bytes <- archive_member(zip,paste0(id,".bin"),20L*n)
  words <- matrix(as.integer(bytes),nrow=2L)
  unsigned <- words[1,]+256L*words[2,]
  result <- aperm(array(unsigned,c(5L,2L,n)),c(3,2,1))
  dimnames(result) <- list(NULL,c("plus","minus"),fields)
  result
}
sample <- read_pool(libraries$sample_id[1])
print(panel[1,c("chrom","pos0")])
print(sample[1,,])

# 2. Total protection is all modified calls divided by modified plus
# unmodified calls. The fifth column can include unclassified molecules.
# Subtract strands before averaging the sex pair in this independent path.
roles <- libraries$batch
early <- libraries$stage=="P12"
roles[early] <- as.integer(sub("^.*-([12])$","\\1",libraries$sample_id[early]))
groups <- paste(libraries$stage,libraries$condition,roles,sep="_")
stopifnot(length(unique(groups))==8L,all(table(groups)==2L))
measurements <- diagnostics <- list()
minimum <- rep(Inf,n)
for (group in unique(groups)) {
  pair <- which(groups==group)
  stopifnot(setequal(libraries$sex[pair],c("female","male")))
  gaps <- list()
  for (i in pair) {
    id <- libraries$sample_id[i]
    x <- read_pool(id)
    depth <- x[,,"num_modc"]+x[,,"num_c"]
    stopifnot(all(x[,,"num_mc"]+x[,,"num_hmc"]<=x[,,"num_modc"]),all(depth<=x[,,"num_total"]))
    low <- pmin(depth[,1],depth[,2])
    minimum <- pmin(minimum,low)
    denominator <- depth
    denominator[depth==0L] <- NA_integer_
    gap <- function(field) {
      rate <- 100*x[,,field]/denominator
      rate[,"plus"]-rate[,"minus"]
    }
    gaps[[id]] <- cbind(T=gap("num_modc"),M=gap("num_mc"),H=gap("num_hmc"))
    diagnostics[[id]] <- data.frame(libraries[i,],group,plus=sum(depth[,1]>0L),minus=sum(depth[,2]>0L),
            both=sum(low>0L),plus_depth=sum(depth[,1]),minus_depth=sum(depth[,2]),
            untyped=sum(x[,,"num_modc"]-x[,,"num_mc"]-x[,,"num_hmc"]))
  }
  measurements[[group]] <- (gaps[[1]]+gaps[[2]])/2
}
summary <- do.call(rbind,diagnostics)
print(summary[c("sample_id","group","both","untyped")])
write_precise(summary,file.path(out,"evoc_pool_depth.tsv"))
saveRDS(list(gaps=measurements,depth=minimum),file.path(out,"evoc_pairs.rds"))
cat("Saved",length(measurements),"sex-pair measurements. All 16 pools cover both sides of",
    sum(minimum>=1L),"CpGs\n")
