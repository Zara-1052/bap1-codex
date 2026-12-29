# 64_atac/section_64b2_region_identity.R
# Did the text, volcano plot and histone heatmaps use the same accessible regions?
# Unit    One full interval, appended summit or plotted row with a chromosome and both ends.
# Inputs  64b reports, archived BEDs, four deepTools matrices and surviving lab artwork.
# Outputs 64_atac/tables/{artifact_crosswalk,shift_test,plot_titles,table_percentages}.tsv,
#         plus all artifact coordinates, multiplicities and first shifted-key comparisons.
# From research/R in mariner_env run   Rscript 64_atac/section_64b2_region_identity.R

source("shared/precision.R")
source("64_atac/peak_intervals.R")
out <- "64_atac/tables"
reports <- readRDS(file.path(out,"reports.rds"))
full <- reports$full
summit <- reports$summit
lab <- Sys.getenv("LAB_2","/data2/rs_256")
figures <- Sys.getenv("ATAC_PLOT_INPUTS","/data/rs_256/genomewide_plots")
consensus <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA")
art <- file.path(lab,"workdir/DPA/fin_forfigures/ATAC_adult_Bap1_all")
book <- file.path(lab,"hic/cool/cooltools/mark_saddle/diffbind_rep/summit_diffbind/ATAC_all_annotated.xlsx")
data.table::setDTthreads(1L)

# 1. The full text has one row per original peak. Its appended
# summits can repeat or be absent. The plot run has its own summit
# coordinates and an independently fitted fold change. Keep source
# keys as written to identify the exported file, even for a header
# that resembles an ordinary zero-based BED.
selected <- function(x,direction) x$FDR<.05 & sign(x$Fold)==direction
full_summit <- with(full,data.frame(chr=Summit_Chr,start=Summit_Start,end=Summit_End))
full_regions <- with(full,data.frame(chr=Peak_Chr,start=Peak_Start,end=Peak_End))
centered <- with(summit,data.frame(chr=seqnames,start,end))
definitions <- list(summit_up=centered[selected(summit,1),],summit_down=centered[selected(summit,-1),],
  appended_up=full_summit[selected(full,1) & !is.na(full$Summit_Chr),],
  appended_down=full_summit[selected(full,-1) & !is.na(full$Summit_Chr),],full=full_regions)
references <- lapply(definitions,bed_key)
print(data.frame(rows=lengths(references),distinct=lengths(lapply(references,unique))))

# 2. Extract coordinates and verify group boundaries before counting
# identities. Record repeated rows before forming any sets.
files <- c(file.path(figures,c("ATAC_up.bed","ATAC_down.bed")),
  file.path(consensus,"default_summits",c("ATAC_up.bed","ATAC_down.bed")),
  file.path(consensus,"fullpeak_summits",paste0("adult_ATAC_",c("summit_up","summit_down",
                    "fullpeak_up","fullpeak_down"),".bed")),
  file.path(figures,"heatmap_outputs",paste0("matrix_bullardaddis_",c("blues_h2ak119ub_atac_up",
          "h2ak119ub_atac_up","blue_h2ak119ub_atac_down","blues_h2ak119ub_atac_down"),".gz")))
read_coords <- function(path) {
  matrix <- endsWith(path,".gz")
  d <- data.table::fread(path,skip=as.integer(matrix),header=FALSE,select=1:3,data.table=FALSE)
  names(d) <- bed_fields
  if (matrix) {
    stream <- gzfile(path,"rt")
    header <- readLines(stream,n=1L)
    close(stream)
    groups <- jsonlite::fromJSON(substring(header,2L))$group_boundaries
    if (!identical(as.integer(groups),c(0L,nrow(d)))) stop("Unexpected groups in ",path)
  }
  k <- bed_key(d)
  data.frame(artifact=path,row=seq_len(nrow(d)),d,duplicated=duplicated(k),
             as.data.frame(lapply(references,function(y) k %in% y)))
}
observations <- lapply(files,read_coords)
all_rows <- do.call(rbind,observations)
write_precise(all_rows,file.path(out,"artifact_membership.tsv.gz"))
compare <- function(d) {
  z <- d[!d$duplicated,]
  data.frame(artifact=d$artifact[1],rows=nrow(d),unique=nrow(z),
    in_summit_run_up=sum(z$summit_up),in_summit_run_down=sum(z$summit_down),
    in_fullpeak_run_summit_up=sum(z$appended_up),in_fullpeak_run_summit_down=sum(z$appended_down),
    in_fullpeak_run_peak=if (endsWith(z$artifact[1],".gz")) NA_integer_ else sum(z$full))
}
crosswalk <- do.call(rbind,lapply(observations,compare))
print(crosswalk[-1])
write_precise(crosswalk,file.path(out,"artifact_crosswalk.tsv"))

# 3. Quantify the first crosswalk's failed start conversion. The
# verifier separately moved *both* appended summit ends by ±1.
# Preserve those two coordinate questions as different comparisons.
historical <- do.call(rbind,lapply(observations,function(d) {
  k <- bed_key(d)
  hits <- lapply(definitions,function(x) k %in% bed_key(transform(x,start=start-1L)))
  d[names(hits)] <- hits
  compare(d)
}))
write_precise(historical,file.path(out,"shifted_crosswalk.tsv"))
offsets <- do.call(rbind,lapply(c(0L,-1L,1L),function(shift) {
  counts <- vapply(1:2,function(i) {
    region <- definitions[[i+2L]]
    key <- bed_key(transform(region,start=start+shift,end=end+shift))
    sum(bed_key(observations[[i]]) %in% key)
  },integer(1))
  data.frame(shift,up=counts[1],down=counts[2])
}))
print(offsets)
near <- unlist(lapply(-1:1,function(shift) paste(full_summit$chr,full_summit$start+shift)))
up <- observations[[1]]
cat(sum(paste(up$chr,up$start) %in% near),"gain windows near any appended summit start\n")
write_precise(offsets,file.path(out,"shift_test.tsv"))

# 4. The two PNG titles were read from the laboratory copies. No
# submitted artwork was available to establish which version was used.
titles <- data.frame(plot=c("MA","volcano"),condition=c("FDR < 0.050","FDR <= 0.050"),
   displayed=c(11364L,11364L))
titles$file <- file.path(art,paste0("ATAC_adult_Bap1_all_",titles$plot,"_plot.png"))
titles$md5 <- unname(tools::md5sum(titles$file))
titles$summit_count <- c(sum(summit$FDR<.05),sum(summit$FDR<=.05))
titles$full_count <- c(sum(full$FDR<.05),sum(full$FDR<=.05))
print(titles[c("plot","displayed","summit_count","full_count")])
write_precise(titles,file.path(out,"plot_titles.tsv"))
sheets <- readxl::excel_sheets(book)
other <- vapply(sheets[-1L],function(name)
  nrow(readxl::read_excel(book,sheet=name,range=readxl::cell_cols(1))),integer(1))
write_precise(data.frame(sheet=names(other),rows=as.integer(other)),file.path(out,"summit_sheets.tsv"))

# 5. The verification log includes a mixed calculation with all
# chromosomal losses divided by autosomal regions. Apply the same
# population to both numerator and denominator in the corrected row.
auto <- !full$Peak_Chr %in% c("chrX","chrY")
down <- selected(full,-1L)
percent <- data.frame(group=c("all","all losses over autosomes","autosomes","annotated"),
  losses=c(sum(down),sum(down),sum(down & auto),sum(selected(reports$workbook,-1L))),
  regions=c(nrow(full),sum(auto),sum(auto),nrow(reports$workbook)))
percent$pct <- 100*percent$losses/percent$regions
percent$one_round <- round(percent$pct)
percent$two_rounds <- round(round(percent$pct,1))
print(percent)
write_precise(percent,file.path(out,"table_percentages.tsv"))
cat("Saved all 12 file comparisons in",out,"\n")
