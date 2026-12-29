# 56_cortex/cortical_selection.R
# Twelve male cortical samples, four P39 then eight P0. At each
# split a disjoint subset of normal controls supplies the outcome.
source("56_direction/age_pairs.R")
cortex_tables <- "56_cortex/tables"
cortex_folder <- "56_cortex/chromosomes"
cortex_groups <- c("gain","loss","stable")
label_sources <- c("cortex","cerebellum")
cortex_depth <- c("paired1","paired3","P39only")
cortex_outcomes <- c("P0_control","P0_mutant","P39_control","P39_mutant",
                "early_effect","late_effect","control_age","mutant_age","interaction")
cortex_terms <- c("intercept","A","B","TM","D1","shiftA","shiftTM")
oriented_classes <- c("strong","aligned","opposed","shifted")
cortical_key <- c("tissue","group","split","rule","mode")
cortical_calls <- function(chr) readRDS(file.path(cortex_folder,paste0(chr,".rds")))

# Select three interleaved early controls and one late control. Every
# deletion sample and all other controls measure the response only.
cortical_roles <- function(screen) {
  early <- as.integer(substr(screen,1,1))
  late <- as.integer(substr(screen,2,2))
  young <- seq.int(4L+early,10L,by=2L)
  held <- list(P0_control=setdiff(5:10,young),P0_mutant=11:12,P39_control=3L-late,P39_mutant=3:4)
  stopifnot(length(young)==3L,identical(sort(c(young,late,unlist(held,use.names=FALSE))),1:12))
  list(young=young,late=late,test=held)
}
# Each control gets its own mean across eligible dyads of a window.
# Numerators and denominators are merged across strands only for this
# screening step, never for the subsequent strand responses.
screening_values <- function(n,m,region,windows) {
  valid <- minimum_count(n[,1:2])>=5L & minimum_count(n[,5:10])>=2L
  columns <- c(1:2,5:10)
  y <- 100*m[valid,columns]/n[valid,columns]
  count <- tabulate(region[valid],nrow(windows))
  by <- rowsum(y,region[valid],reorder=FALSE)
  normal <- matrix(0,nrow(windows),8L,dimnames=list(NULL,li_samples[columns]))
  normal[as.integer(rownames(by)),] <- by
  normal <- normal/pmax(count,1L)
  good <- count>=5L & windows$wide
  difference <- vapply(age_screens,function(screen) {
    s <- cortical_roles(screen)
    early <- normal[,li_samples[s$young]]
    normal[,s$late]-(early[,1]+early[,2]+early[,3])/3
  },numeric(nrow(windows)))
  list(valid=valid,count=count,normal=normal,good=good,change=difference)
}
cortex_flags <- function(data,source,group,screen) {
  control <- data$screen
  delta <- control$change[,screen]
  age <- if (source=="cortex")
      switch(group,gain=delta>=20,loss=delta<= -20,stable=abs(delta)<=5) else
      data$cerebellum[[paste0(group,screen)]]
  control$good & age
}
cortical_eligible <- function(calls) {
  n <- calls[,,,"n"]
  both <- minimum_count(n)
  list(paired1=both>=1L,paired3=both>=3L,P39only=minimum_count(n[,1:4,])>=1L)
}
