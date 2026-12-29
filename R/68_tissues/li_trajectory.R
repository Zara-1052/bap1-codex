# 68_tissues/li_trajectory.R
# A separate normal cortical developmental screen in P0 and P39
# Neurod6-lineage nuclei. The Li assay supplies total modified DNA.
source("68_tissues/shared_assays.R")
li_ids <- paste0("GSM",c(6346236:6346237,5050891:5050896))
li_panel <- function(chr) readRDS(file.path("68_tissues/trajectory",paste0(chr,".rds")))
age_label <- function(change) list(loss=change<= -20,gain=change>=20,stable=abs(change)<=5)
# Equal library means in sample order. Avoid changing arms at
# inclusive numerical cutoffs by reordering the inputs to a sum.
li_mean <- function(x,columns) {
  Reduce("+",lapply(columns,function(j) x[,j]))/length(columns)
}
li_roles <- function(key) {
  if (key=="00") return(list(p0=3:8,p39=1:2,held0=3:8,held39=1:2))
  first <- as.integer(substr(key,1,1))
  last <- as.integer(substr(key,2,2))
  p0 <- seq(first+2L,8L,2L)
  p39 <- last
  held0 <- setdiff(3:8,p0)
  held39 <- 3L-last
  stopifnot(length(held0)==3L,length(p0)==3L,held39!=last)
  list(p0=p0,p39=p39,held0=held0,held39=held39)
}
# Calculate the lab means independently in the same four ordered
# positions as the cortical means. Only controls enter either screen.
age_states <- function(x,roles) cbind(s_early=li_mean(x,roles$p0),s_late=li_mean(x,roles$p39),
       h_early=li_mean(x,roles$held0),h_late=li_mean(x,roles$held39))
lab_roles <- function(key) {
  roles <- age_roles(as.integer(substr(key,1,1)),as.integer(substr(key,2,2)),dna_pools())
  list(p0=roles$screen[1:2],p39=roles$screen[3:4],held0=roles$test[1,],held39=roles$test[3,])
}
# Use all controls to describe the other-tissue and full cortical
# groups. Only Li_split estimates use complementary cortical pools.
li_selections <- function(d,good,means) {
  late <- li_mean(means,1:2)
  early <- li_mean(means,3:8)
  primary <- age_label(late-early)
  masks <- list()
  for (group in names(primary)) masks[[paste0("Li_",group,":00")]] <- good & primary[[group]]
  masks[["Li_loss_lt40:00"]] <- good & primary$loss & late<40
  masks[["Li_loss_40to60:00"]] <- good & primary$loss & late>=40 & late<60
  masks[["Li_loss_ge60:00"]] <- good & primary$loss & late>=60
  for (key in age_screens) {
    g <- age_states(means,li_roles(key))
    selected <- age_label(g[,"s_late"]-g[,"s_early"])
    for (name in names(primary)) {
      masks[[paste0("Li_split_",name,":",key)]] <- good & selected[[name]]
      masks[[paste0("Cb_",name,":",key)]] <- good & d$masks[,paste(name,key,sep="_")]
    }
    for (pair in list(c("loss","loss"),c("loss","stable"),c("stable","loss"))) {
      name <- paste0("Li_",pair[1],"_Cb_",pair[2],":",key)
      masks[[name]] <- good & primary[[pair[1]]] & d$masks[,paste(pair[2],key,sep="_")]
    }
  }
  do.call(cbind,masks)
}
