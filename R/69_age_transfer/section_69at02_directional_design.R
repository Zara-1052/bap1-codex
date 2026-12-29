# 69_age_transfer/section_69at02_directional_design.R
# Does rebuilding the strand score from the workbooks preserve its units?
# Unit    A lexical NNNCGNNN word, then one sampled genomic position.
# Inputs  Three retained workbooks in 53a, 56a panel, 57e FASTA lookup, 58q context.
# Outputs 69_age_transfer/tables/{workbook_scores.tsv,design.rds,workbook_files.tsv}.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at02_directional_design.R

source("53_sequence/sequence_preferences.R")
out <- "69_age_transfer/tables"
panel <- readRDS("56_direction/tables/em_panel.rds")
actual <- readRDS("58_evoc/tables/context.rds")
sequences <- read.delim("57_em/tables/independent_words.tsv.gz")
files <- c(denovo=supplement("dnmt","PMC7335073","MOESM4"),
           oxidation=supplement("public","PMC8786823","MOESM4"),
           maintenance=supplement("dnmt1","PMC7381644","MOESM4"))
record <- data.frame(file=basename(files),sheet=c("Activity data","Tabelle1","6c"),
                     cell_range=c("A5:E4100","A5:E260","A4:B259"),
                     sha256=vapply(files,digest::digest,"",file=TRUE,algo="sha256"))
write_precise(record,file.path(out,"workbook_files.tsv"))
print(record[c("file","sheet","cell_range")])

# 1. The two de novo methyltransferases were measured for octamers.
# TET and maintenance use the central six bases. D1 is ordinal. The
# review coded its reported five bins from zero through four.
sheet <- function(name) {
  row <- record[name,]
  data <- readxl::read_xlsx(files[[name]],sheet=row$sheet,range=row$cell_range,
                            col_names=FALSE,.name_repair="minimal")
  data[[1]] <- clean_word(data[[1]])
  stopifnot(!anyDuplicated(data[[1]]))
  data
}
ab <- sheet("denovo")
tet <- sheet("oxidation")
maintenance <- sheet("maintenance")
classes <- c("<0.4","0.4-0.6","0.6-0.8","0.8-1",">1")
words <- contexts(3L)
core <- substr(words,2L,7L)
reverse <- reverse_word(words)
opposite <- match(reverse,words)
stopifnot(all(ab[[1]]==clean_word(ab[[4]])),setequal(ab[[1]],words),!anyNA(opposite),
          setequal(tet[[1]],contexts(2L)),setequal(maintenance[[1]],contexts(2L)))
j <- match(words,ab[[1]])
tet_rate <- (tet[[2]]/mean(tet[[2]])+tet[[4]]/mean(tet[[4]]))/2
ordinal <- match(maintenance[[2]],classes)-1L
activity <- cbind(A=log(ab[[2]][j]),B=log(ab[[5]][j]),TM=log(tet_rate[match(core,tet[[1]])]),
                  D1=ordinal[match(core,maintenance[[1]])])
stopifnot(all(is.finite(activity)))

# 2. Standardize each direction on all 4,096 words with the population
# SD before subtracting its reverse complement. Keep the resulting
# scale when entering either study. Do not divide by the SD of changes.
centered <- sweep(activity,2L,colMeans(activity))
single <- sweep(centered,2L,sqrt(colMeans(centered^2)),"/")
direction <- single-single[opposite,]
stopifnot(max(abs(direction+direction[opposite,]))<1e-11)
example <- match("ATTCGATG",words)
print(cbind(word=words[c(example,opposite[example])],direction[c(example,opposite[example]),]))
word_scores <- data.frame(word=words,reverse,code=seq_along(words)-1L,direction)
write_precise(word_scores,file.path(out,"workbook_scores.tsv"))

# 3. Match every genomic position and compare its stored code with the
# sequence read from mm10 in 57e. The shifted control uses the displaced
# flanks 21 bp downstream with a fixed CG inserted at the center.
direct <- panel$code+1L
shift <- panel$shift+1L
stopifnot(all(direct %in% seq_along(words)),all(shift %in% seq_along(words)),
          identical(actual$chrom,panel$chrom),all(actual$start==panel$pos0),
          all(actual$word==words[direct]),identical(sequences$chrom,panel$chrom),
          all(sequences$base-1L==panel$pos0),all(sequences$real==words[direct]),
          all(sequences$shifted==words[shift]))
design <- cbind(intercept=1,direction[direct,],shift_A=direction[shift,"A"],shift_TM=direction[shift,"TM"])
print(head(design))
saveRDS(design,file.path(out,"design.rds"))
cat("Saved",nrow(design),"verified rows and all workbook scores in",out,"\n")
