# From research/R   Rscript verification/rna/check_65p17.R
suppressPackageStartupMessages(library(dplyr))
source("verification/rna/meth_panel_checks.R")
checks <- list()
master <- read_panel_file("scatter_genes.tsv.gz")
lab_files <- c("68_modc_mecp2_by_mark_stats.tsv","69_mc_hmc_mecp2_by_mark_stats.tsv",
               "70_sig_category_by_mark_stats.tsv")
for (name in lab_files) {
  original <- read4(name,lab_tables)
  current <- read5(paste0("lab",substr(name,1,2)))
  p <- grep("spearman_p|interaction_p|fisher_z_p",names(current),value=TRUE)
  checks[[name]] <- compare_sheet(current,original,name,"panel",atol=1e-10,rtol=1e-10,hits=p,signed=p)
  checks[[paste(name,"tests")]] <- compare_sheet(current[c("panel",p)],original[c("panel",p)],
            paste(name,"tail probabilities"),"panel",atol=0,rtol=1e-8,hits=p,signed=p)
}
original <- read4("68_per_gene_modc_mecp2_mark.tsv",lab_tables)
checks$genes <- compare_sheet(master[names(original)],original,"Section 68 measurement","gene",
       signed=c("mc_diff","hmc_diff","modc_diff","mecp2_mean_fold"))
joined <- read_parquet(file.path(capture5,"joined.parquet"))
alternate <- master %>% rename(H3K27me3=k27me3_overlap,H3K27ac=k27ac_overlap,cat=mark_category)
checks$joined <- compare_sheet(alternate[names(joined)],joined,"Section 70 original join","gene",
                               signed=c("mc_diff","hmc_diff","mecp2_mean_fold"))
d <- filter(read5("scatter_correlations"),universe=="all")
checks$verify70 <- check5("section70_rho_reimplemented",d,"mark",second5,digits=4L,fixed=TRUE)
lab70 <- read5("lab70")
lab69 <- read5("lab69")
original_digits <- data.frame(mark_category=d$mark_category,n_genes_all=d$n_genes_all,
    n_genes_sec70=d$n_genes_sec70,n_dots_sec70=d$n_dots,"rho_pooled_dots (sec70 reproduction)"=d$rho_pooled,
    rho_5mC_sig5mC_only=d$rho_mc_dots_only,rho_5hmC_sig5hmC_only=d$rho_hmc_dots_only,
    "rho_5mC_all_genes (sec69)"=d$rho_mc_all,"rho_5hmC_all_genes (sec69)"=d$rho_hmc_all,
    archived70_n_genes=lab70$n_genes,archived70_n_dots=lab70$n_dots,archived70_rho=lab70$spearman_rho,
    archived69_rho_5mC=lab69$spearman_rho_5mC,archived69_rho_5hmC=lab69$spearman_rho_5hmC,check.names=FALSE)
checks$p4 <- check5("p4_sections69_70_correlations",original_digits,"mark_category")
bad <- read4("p4_sections69_70_correlations.tsv",file.path(capture5,"first"))
first <- read5("initial_boolean_read")
names(first)[4] <- "n_dots_sec70"
checks$initial <- compare_sheet(first,bad[names(first)],"Initial boolean misread","mark_category")
finish5(checks,"17")

# All four mark panels, every quadrant and every marker center and
# color, including out-of-panel points. Keep lab SVG rounding explicit.
geometry <- read5("scatter_geometry")
layers <- read_panel_file("scatter_dots.rds")
names(layers) <- 68:70
colors <- c(Hypermethylated="#D7191C",Hypomethylated="#2C7BB6","5mC"="#E41A1C","5hmC"="#377EB8",
            "5mC only"="#E41A1C","5hmC only"="#377EB8","Both 5mC + 5hmC"="#984EA3")
value <- function(x,key) as.numeric(sub(paste0(".*",key,"='([-0-9.]+)'.*"),"\\1",x))
rendered <- list()
for (id in unique(geometry$panel)) {
  path <- Sys.glob(file.path(dirname(lab_tables),paste0(id,"_*"),"*.svg"))
  stopifnot(length(path)==1L)
  image <- readLines(path,warn=FALSE)
  bounds <- grep("^    <rect x=",image,value=TRUE)[2]
  frame <- geometry[geometry$panel==id,]
  dots <- layers[[substr(id,1,2)]]
  dots <- dots[dots$category==frame$category[1],]
  circles <- grep("^<circle .*fill-opacity: 0\\.[23][05];",image,value=TRUE)
  stopifnot(nrow(dots)==length(circles))
  fill <- sub(".*fill: (#......);.*","\\1",circles)
  lost_color <- sum(colors[dots$color]!=fill)
  text <- grep(">n=[0-9]+</text>",image,value=TRUE)
  counts <- as.integer(sub(".*>n=([0-9]+)</text>.*","\\1",text))
  stopifnot(length(counts)==4L)
  u <- .5+dots$x/(2.2*frame$x_limit[1])
  v <- .5-dots$y/(2.2*frame$y_limit[1])
  dx <- abs(value(bounds,"x")+u*value(bounds,"width")-value(circles,"cx"))
  dy <- abs(value(bounds,"y")+v*value(bounds,"height")-value(circles,"cy"))
  outside <- dx>.005*(2+abs(u)) | dy>.005*(2+abs(v))
  bad <- which(outside)
  if (length(bad)) print(head(data.frame(id,gene=dots$gene[bad],dx=dx[bad],dy=dy[bad])))
  rendered[[id]] <- data.frame(panel=id,n=nrow(dots),lost_color,lost_quadrant=sum(counts!=frame$n),
           max_dx=max(dx),max_dy=max(dy),outside=sum(outside))
}
result <- bind_rows(rendered)
print(result)
write_precise(result,file.path(proof5,"65p17_rendered.tsv"))
stopifnot(all(result$outside==0),all(result$lost_color==0),all(result$lost_quadrant==0))
