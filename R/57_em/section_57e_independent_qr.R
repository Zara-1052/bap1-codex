# 57_em/section_57e_independent_qr.R
# Does the DNMT3A slope survive starting again at the raw workbooks, FASTA and ZIP bytes?
# Unit: one measured CpG within one control assignment, pool and depth rule.
# Inputs: 53a three archived supplements, indexed mm10 FASTA, 56a sites, 57b control
# labels and the returned deep EM-seq ZIP. No primary fit or score matrix is used.
# Outputs: 57_em/tables/{workbook_design.rds,independent_words.tsv.gz,R_fits.tsv}
# Working directory: research/R
# Rscript 57_em/section_57e_independent_qr.R

suppressPackageStartupMessages({
  library(readxl)
  library(Rsamtools)
})
source("shared/precision.R")
tables <- "57_em/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- file.path(work,"downloads/sequence")
fa <- FaFile(file.path(work,"reference_data/mm10.fa"))
archive <- "../investigations/em_strands/input/cg_strands.zip"
sites <- read.delim("56_direction/tables/sites.tsv.gz")
control <- read.delim(file.path(tables,"reference_labels.tsv.gz"))
stopifnot(file.exists(index(fa)),identical(sites$chrom,control$chrom),
          all(sites$base==control$base),is.logical(control$wide),!anyNA(control$wide))

# 1. A and B are raw published DNMT3A and DNMT3B activities. The
# two TET measurements are relative to their own means before pooling.
# D1 uses the ordered classes on the maintenance sheet.
sheet <- function(file,tab,rectangle) {
  x <- read_xlsx(file.path(folder,file),sheet=tab,range=rectangle,
                 col_names=FALSE,.name_repair="minimal")
  x[[1]] <- gsub(" ","",x[[1]],fixed=TRUE)
  x
}
denovo <- sheet("PMC7335073_41467_2020_17109_MOESM4_ESM.xlsx","Activity data","A5:E4100")
tet <- sheet("PMC8786823_42003_2022_3033_MOESM4_ESM.xlsx","Tabelle1","A5:E260")
maintenance <- sheet("PMC7381644_41467_2020_17531_MOESM4_ESM.xlsx","6c","A4:B259")
words <- denovo[[1]]
stopifnot(length(unique(words))==4096L,identical(words,gsub(" ","",denovo[[4]],fixed=TRUE)))
six <- substr(words,2L,7L)
tet_activity <- (tet[[2]]/mean(tet[[2]])+tet[[4]]/mean(tet[[4]]))/2
category <- match(maintenance[[2]],c("<0.4","0.4-0.6","0.6-0.8","0.8-1",">1"))
standard <- function(x) (x-mean(x))/sqrt(mean((x-mean(x))^2))
profile <- cbind(A=standard(log(denovo[[2]])),B=standard(log(denovo[[5]])),
       TM=standard(log(tet_activity[match(six,tet[[1]])])),
       D1=standard(category[match(six,maintenance[[1]])]))
rownames(profile) <- words
opposite <- as.character(reverseComplement(DNAStringSet(words)))
delta <- profile-profile[opposite, ]
stopifnot(!anyNA(delta),max(abs(delta+delta[opposite, ]))<1e-10)
print(head(delta))

# 2. The reference C is one-based. Start three bases earlier. The
# +21 bp control keeps the flanks there but forces a CG at its center.
real <- shifted <- character(nrow(sites))
open(fa)
for (chr in unique(sites$chrom)) {
  i <- which(sites$chrom==chr)
  p <- sites$base[i]
  ref <- scanFa(fa,GRanges(chr,IRanges(min(p)-3L,max(p)+25L)))[[1]]
  local <- p-min(p)+1L
  real[i] <- as.character(Views(ref,start=local,width=8L))
  away <- as.character(Views(ref,start=local+21L,width=8L))
  shifted[i] <- paste0(substr(away,1L,3L),"CG",substr(away,6L,8L))
  cat(chr,length(i),"word pairs\n")
}
close(fa)
stopifnot(all(real %in% words),all(shifted %in% words))
design <- cbind(constant=1,delta[real, ],shift_A=delta[shifted,"A"],shift_TM=delta[shifted,"TM"])
write_precise(data.frame(sites,real,shifted),file.path(tables,"independent_words.tsv.gz"))
saveRDS(design,file.path(tables,"workbook_design.rds"))

# 3. A second decoder uses byte weights for both unsigned fields. At
# these depths the nearest compatible C count is unique. Missing strands
# remain unavailable. Do not assign them zero percent.
read_sample <- function(id) {
  stream <- unz(archive,paste0(id,".bin"),open="rb")
  on.exit(close(stream))
  bytes <- readBin(stream,"raw",n=nrow(sites)*12L+1L)
  stopifnot(length(bytes)==nrow(sites)*12L)
  cells <- matrix(as.integer(bytes),nrow=6L)
  depth <- c(1,256,65536,16777216) %*% cells[1:4, ]
  pct <- cells[5, ]+256*cells[6, ]
  count <- floor((depth*pct+5000)/10000)
  stopifnot(max(depth)<10000,all(abs(count*10000-pct*depth)*2<=depth))
  list(n=matrix(depth,2L),rate=matrix(100*count/depth,2L))
}

# 4. Assign the normal label from the control columns. Each pair
# contributes two separate screens, never two independent adults.
fits <- list()
for (genotype in c("ctrl","mut")) for (sex in c("M","F")) for (batch in 1:2) {
  id <- paste0(genotype,"_",sex,batch)
  x <- read_sample(id)
  response <- x$rate[1, ]-x$rate[2, ]
  for (suffix in 1:2) {
    early <- if (suffix==1L) with(control,(total0+total2)/2) else with(control,(total1+total3)/2)
    adult <- if (batch==1L) with(control,(total9+total11)/2) else with(control,(total8+total10)/2)
    shift <- adult-early
    selected <- list(gain=control$tail==1L & shift>=20,loss=control$tail==1L & shift<= -20,
                     stable=control$background==1L & abs(shift)<=5)
    for (group in names(selected)) for (cut in c(1L,3L)) {
      take <- selected[[group]] & control$wide & x$n[1, ]>=cut & x$n[2, ]>=cut
      model <- lm.fit(design[take, ],response[take])
      stopifnot(model$rank==ncol(design))
      fits[[length(fits)+1L]] <- data.frame(sample=id,group,coverage=paste0("each",cut),
              screen=10L*suffix+3L-batch,measured=sum(take),as.list(model$coefficients))
    }
  }
}
coefficients <- do.call(rbind,fits)
print(aggregate(A~group+coverage+sample,coefficients,mean))
write_precise(coefficients,file.path(tables,"R_fits.tsv"))
cat(nrow(coefficients),"QR fits and the independent design saved to",tables,"\n")
