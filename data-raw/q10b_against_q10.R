# Validation of data-raw/q10b_run.R: the communities of question 10 (its seeds) again, with
# omega = Inf. The IGR must agree within 0.01 (question 10 leaves the first step of each block
# out). Needs the files of question 10 in Q10_JOBS. Run from the package root.
Sys.setenv(STAGE="1"); s<-readLines("data-raw/q10b_run.R")
eval(parse(text=s[seq_len(max(grep("^# Run ----",s))-1)]))
old<-expand.grid(dispersal=c(.001,.01,.1),landscape=c("implicit","grid"),environment=c("constant","fluctuating"),r_max=c("equal","uneven"),inter=c(1,.5),stringsAsFactors=FALSE)
ids<-c(1,2,3,7,8,9,14,26,33,39)
r<-parallel::mclapply(ids,function(id){ cell<-old[id,]; q<-readRDS(sprintf("%s/job_%05d.rds",Sys.getenv("Q10_JOBS","data-raw/q10_jobs"),id))
 stopifnot(q$invasions$cell[1]==id,q$invasions$rep[1]==1)
 set.seed(10e6+id); com<-make_community(cell)
 do.call(rbind,lapply(c(1,5,6),function(k){ st<-settings[k,]
  do.call(rbind,lapply(1:6,function(i){ v<-invade_b(com,cell,i,st); v<-v[v$kind!="adapted",]
   v$h_inv<-ifelse(v$kind=="own",st$h2,0); q1<-q$invasions[q$invasions$species==i&q$invasions$h_res==st$h2,]
   data.frame(id=id,env=cell$environment,h=st$h2,species=i,h_inv=v$h_inv,new=v$igr,old=q1$igr[match(v$h_inv,q1$h_inv)])}))}))},mc.cores=10)
r<-do.call(rbind,r); r$d<-abs(r$new-r$old); print(aggregate(d~env+h,r,max)); print(cor(r$new,r$old)); print(nrow(r)); print(sum(is.na(r$d)))
cat(if (max(r$d) < 0.01) "PASS" else "FAIL", "\n")
