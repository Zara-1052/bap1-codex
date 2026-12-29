# verification/rna/check_97ex21.R
# Rscript verification/rna/check_97ex21.R from research/R in mariner_env
# Compare the new explanatory plot with estimates from 55, 59, 81, 88.
# At their original precision, summed 11-digit values allow 2e-9
# absolute plus 5.1e-11 relative. Require all signed labels exactly.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("shared/precision.R")
out <- "verification/rna"
folder <- "97_explanations/figures"
plot <- read.delim(file.path(folder,"centers.tsv"))
pdf <- file.path(folder,"centers.pdf")
captured <- system2("pdftotext",c("-layout",pdf,"-"),stdout=TRUE)
old <- "../investigations"
main <- read.delim(file.path(old,"regulatory_dna/results/gain_quadratic_main_assignments.tsv.gz")) %>%
    filter((mode=="core" & model=="calibrated") | (mode=="common" & model=="full"),arm!="difference") %>%
    transmute(population=ifelse(mode=="core","calibrated","additional"),
       arm=ifelse(arm=="case","KR","Ac"),control=total_adult_ctrl,mutant=total_adult_mut,comparison=total_adult)
read_only <- read.delim(file.path(old,"masking/results/rematch_ub_6_assignments.tsv.gz")) %>%
   filter(scenario=="read_only",arm!="difference") %>%
   transmute(population="read_only",arm,control=total_adult_ctrl,mutant=total_adult_ctrl+total_adult,comparison=total_adult)
profiles <- read.delim(file.path(old,"discordance/results/matched_assignments.tsv.gz")) %>%
   filter(mask=="windows",comparison=="raw_U",zone=="core") %>%
   transmute(population="spatial",arm=group,control=adult_T_c,mutant=adult_T_m,comparison=adult_T)
full <- read.delim("../reviews/synthesis_maturation/results/extended_levels.tsv") %>%
   filter(band=="core") %>% transmute(population="common",arm,control=adult_C,mutant=adult_M,comparison=adult_M-adult_C)
original <- bind_rows(main,read_only,profiles,full) %>%
   group_by(population,arm) %>% summarise(across(c(control,mutant,comparison),mean),.groups="drop") %>%
   mutate(point_label=sub("^-","−",sprintf("%+.2f",comparison)))
checks <- compare_tables(plot[names(original)],original,"adult center comparison",c("population","arm"),
             c("control","mutant","comparison"),2e-9,5.1e-11)
# Check each panel's signed value on the requested PDF row.
for (name in unique(plot$label)) {
  row <- captured[grepl(name,captured,fixed=TRUE)]
  values <- subset(plot,label==name)
  stopifnot(length(row)==1L,nrow(values)==2L)
  at <- vapply(c("KR","Ac"),function(group)
        as.integer(regexpr(values$point_label[values$arm==group],row,fixed=TRUE)),0L)
  stopifnot(at[1]>0,at[2]>at[1])
}
for (title in c("H3K4me3 and RING1B gain","H3K27ac loss","Adult total modified CG at the center (%)"))
   stopifnot(any(grepl(title,captured,fixed=TRUE)))
save_comparison(checks,file.path(out,"97ex21.tsv"))

# Inventory every table in source order. Qualitative comparisons and
# hypothetical designs are kept separate from measured observations.
notes <- c(introduction="astra-introduction.md",interpretation="astra-interpretation.md",proposal="DNTM3A1-experiment.md")
roles <- list(
 introduction=c("common positions","spatial support","full genes and peaks","invented count table",
      "two parts of the same gene","disjoint DNA donors","rank associations","gene acquisition",
      "contacts","accessible peaks","Tet RNA","investigator history"),
 interpretation=c("EM slopes","chemical slopes","calibrated means and separate strand support",
      "invented strand percentages","illustrative duplex populations","unperformed proposals"),
 proposal=c("symbolic labels","invented CG means","predictions","invented CAC means","conditional outcomes",
      "conditional outcomes","symbolic labels","published names and author preferences",
      "conditional outcomes","predictions","proposal summary"))
routes <- list(introduction=c("05,06","05","08","18","09","11","11","10","12","07","97r08",NA),
      interpretation=c("02","02","04","18","18",NA),
      proposal=c("19","19",NA,"19",NA,NA,"19","17",NA,NA,NA))
line_checks <- read.delim(file.path(out,"97ex_claims.tsv"),quote="\"",colClasses=c(section="character"))
examples <- read.delim(file.path(out,"97ex1720.tsv"))
index <- lapply(names(notes),function(source) {
  name <- notes[[source]]
  lines <- readLines(file.path("../discussion",name),encoding="UTF-8")
  rows <- which(startsWith(lines,"|"))
  groups <- split(rows,cumsum(c(TRUE,diff(rows)>1)))
  stopifnot(length(groups)==length(roles[[source]]))
  bind_rows(lapply(seq_along(groups),function(i) {
    here <- groups[[i]]
    body <- here[-(1:2)]
    fields <- lengths(strsplit(lines[here],"|",fixed=TRUE))-1L
    stopifnot(length(unique(fields))==1L)
    measured <- unique(line_checks$line[line_checks$source==name & !is.na(line_checks$col)])
    illustrated <- unique(examples$line[examples$file==name & startsWith(examples$field,"column")])
    quant <- body %in% c(measured,illustrated)
    if (source=="introduction" && i<12 || source=="interpretation" && i<6 ||
        source=="proposal" && i %in% c(2,4)) stopifnot(all(quant))
    data.frame(source=name,first=min(here),last=max(here),columns=fields[1],rows=length(body),
            rows_with_numbers_checked=sum(quant),role=roles[[source]][i],section=routes[[source]][i])
  }))
})
tables <- bind_rows(index)
print(aggregate(cbind(rows,rows_with_numbers_checked)~source,tables,sum))
write_precise(tables,file.path(out,"97ex_tables.tsv"))
cat("All",nrow(tables),"discussion tables classified. Ten plot labels checked.\n")
