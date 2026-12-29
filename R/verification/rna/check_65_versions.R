# Rscript verification/rna/check_65_versions.R from research/R in mariner_env
source("verification/rna/histone_checks.R")
checks <- list()
replay <- "verification/rna/iterations/65_reports"
logs <- function(name,v=FALSE) readLines(file.path(dpa65,if(v) "verify/logs" else "logs",paste0(name,".log")))
line <- function(x,y,label) compare_sheet(data.frame(line=x),data.frame(line=y),label)
x <- read65("summit_identity.tsv")
y <- read65("summit_identity.tsv",original65)
x <- round65(x,c("frac_of_full","frac_of_window"),4)
checks$summit <- compare_sheet(x,y,"all appended summits",atol=0,rtol=0)
d <- read65("hetero_membership.tsv.gz")
for (label in unique(d$table)) {
  a <- d[d$table==label & d$subtracted==0L,]
  first <- read65(paste0(label,"_flags.tsv.gz"),replay)
  checks[[paste0(label,"_marks")]] <- compare_sheet(a[names(first)],first,
            paste(label,"H3K27me3 and ac"),atol=0,rtol=0)
  if (label!="adult_ub_401_original") {
    state <- read65(paste0(label,"_state.tsv.gz"),replay)
    checks[[paste0(label,"_state")]] <- compare_sheet(a[names(state)],state,
           paste(label,"covered state bases"),atol=0,rtol=0)
  }
}
x <- subset(read65("heterochromatin.tsv"),subtracted==0L)
y <- read65("v_hetero.tsv",review65)
checks$marks <- compare_sheet(round65(x[names(y)],grep("^pct",names(y),value=TRUE),2L),y,
                  "peak-defined denominators",atol=0,rtol=0)
x <- subset(read65("hetero_state.tsv"),subtracted==0L & table!="adult_ub_401_original")
y <- read65("v_hetero_chromhmm.tsv",review65)
checks$state <- compare_sheet(round65(x[names(y)],grep("^pct",names(y),value=TRUE),2L),y,
                  "ChromHMM denominators",atol=0,rtol=0)
x <- subset(read65("loss_definitions.tsv"),table=="adult_ub_full" & subtracted==1L)
label <- c("all tested","overlap ctrl H3K27me3","overlap ctrl H3K27me3, no ctrl H3K27ac","overlap ctrl H3K27ac")
old <- grep("full-peak adult H2AK119ub,",logs("text_numbers"),value=TRUE)
checks$losses <- line(with(x,sprintf("%s: n=%d down=%d (%.1f%%) up=%d (%.1f%%)",label,regions,down,down_pct,up,up_pct)),
    sub(".*full-peak adult H2AK119ub, ","",old),"historical clipped full-peak mask")
missing <- read65("missing_download.tsv")
stopifnot(nrow(missing)==38L,sum(missing$down)==11L,sum(missing$up)==5L,sum(is.na(missing$summit_start))==21L)
x <- read65("export_matches.tsv")
expected <- grep("exact=",logs("lab_exports_match"),value=TRUE)
observed <- with(x,sprintf("%s: rows=%d | %s %s calls=%d (autosomal %d): exact=%d start+-1=%d; export chroms=['%s']",
            file,rows,report,direction,calls,autosomal,exact,start_shift,gsub(",","', '",chromosomes)))
checks$exports <- line(observed,sub("^.*UTC[]] ","",expected),"BED export coordinates")
w <- read65("width_revision.tsv")
observed <- with(w,sprintf("%s rows %d BEDlen(end-start)<150: %d DiffBind width<150: %d min BEDlen: %d",
            c("K119ub","K27ac","K27me3"),read65("run_inventory.tsv")$rows[match(label,read65("run_inventory.tsv")$label)],
            n_BED_lt150,n_width_lt150,min_BED))
checks$width <- line(observed,grep("^K",logs("v_width150",TRUE),value=TRUE),"published width corrections")
cre <- read65("crefiltered.tsv")[c(1L,3L),]
observed <- with(cre,sprintf("%s crefiltered: rows %d up %d down %d down/rows %.2f%% down/up %.3f",
                c("K119ub","K27me3"),rows,up,down,down_pct,down_over_up))
checks$cre <- line(observed,grep("^K",logs("v_crefiltered",TRUE),value=TRUE),"Cre-filtered Tables")
panels <- read65("panel_candidates.tsv")
map <- read65("panel_map.tsv",original65)
map <- map[map$item %in% c("1B","1C","2A","2B","3A","3B"),]
index <- c(1:7,18,8:17)
stopifnot(identical(panels$item[index],map$item))
for (field in c("rows","up","down","pct_gain","pct_loss")) {
  column <- c(rows="tested_regions",up="FDR<0.05_up",down="FDR<0.05_down",pct_gain="pct_up_of_regions",
              pct_loss="pct_down_of_regions")[[field]]
  old <- suppressWarnings(as.numeric(map[[column]]))
  checks[[field]] <- compare_sheet(data.frame(value=round(panels[[field]][index],2)),
                    data.frame(value=old),paste("panel map",field),atol=0,rtol=0)
}
for (name in c("png_readings.tsv","old_atac_art.tsv")) {
  photo <- read65(name)
  file <- if ("file" %in% names(photo)) photo$file else photo$path
  checks[[name]] <- compare_sheet(data.frame(value=unname(tools::md5sum(file))),
                     data.frame(value=photo$md5),name)
}
stopifnot(all(panels$shown==panels$sig,na.rm=TRUE))
write_checks(do.call(rbind,checks),"verification/rna/65_versions.tsv")
