# MC-MED v13 - 03b: tum Cox modelleri (once 03a_helpers.R yuklenir)
library(parallel); NC <- as.integer(Sys.getenv("NC","3")); dir.create(paste0(CACHE,"fits"),FALSE)
if(!file.exists(imp_file)) invisible(make_imp()); IMP <- readRDS(imp_file); b <- rd_base(); pid <- b$pid
BF <- function(i) bmat(b,IMP[[i]]); cc_ok <- complete.cases(b[,.(temp,hr,rr,spo2,sbp)])
cut4 <- function(cp,a,z){ d <- cp[start<z & stop>a]; d[, ev:=ifelse(stop<=z,ev,0L)]; d[, `:=`(start=pmax(start,a),stop=pmin(stop,z))]; d[] }
PT <- list(c(0,120),c(120,240),c(240,360),c(360,1e7)); PN <- c("0-2","2-4","4-6",">6")
job <- function(id,f){ list(id=id,f=f) }
J <- list(); add <- function(id,f) J[[length(J)+1]] <<- job(id,f)
for(i in 1:M) for(y in 0:4) local({ y<-y;i<-i; add(sprintf("primary|%d|%d",y,i),function() fit1(rd_cp("main"),BF(i),pid,y)) })
for(y in 0:4) local({ y<-y
  add(sprintf("step1_v12|%d|1",y),function() fit1(rd_cp("v12code"),bmat(b,set="v12"),pid,y))
  add(sprintf("step2_events|%d|1",y),function() fit1(rd_cp("main"),bmat(b,set="v12"),pid,y))
  add(sprintf("step3_ccpmh|%d|1",y),function() fit1(rd_cp("main"),bmat(b,set="old"),pid,y))
  add(sprintf("cc_old|%d|1",y),function(){ cp<-rd_cp("main"); fit1(cp,bmat(b,set="old"),pid,y,subset=cc_ok[cp$vid+1L]) })
  add(sprintf("cc_full|%d|1",y),function(){ cp<-rd_cp("main"); fit1(cp,BF(1),pid,y,subset=cc_ok[cp$vid+1L]) })
  for(s in c("init15","split15","early2h","misspend","tie_exact","tie_shift1","neg_dropped","neg_visits_excl","nosars","consult","lag5","lag15","lag30","chrono_excl")) local({ s<-s
    add(sprintf("%s|%d|1",s,y),function() fit1(rd_cp(s),BF(1),pid,y)) })
  add(sprintf("firstvisit|%d|1",y),function(){ cp<-rd_cp("main"); fv<-fread(paste0(CACHE,"first_vid.csv"))$vid; fit1(cp,BF(1),pid,y,subset=cp$vid%in%fv) })
  add(sprintf("linear|%d|1",y),function() fit1(rd_cp("main"),bmat(b,IMP[[1]],spl=FALSE),pid,y))
  for(k in 1:4) local({ k<-k; add(sprintf("period%d|%d|1",k,y),function() fit1(cut4(rd_cp("main"),PT[[k]][1],PT[[k]][2]),BF(1),pid,y)) })
  add(sprintf("inter|%d|1",y),function(){ d <- rbindlist(lapply(1:4,function(k) cut4(rd_cp("main"),PT[[k]][1],PT[[k]][2])[,per:=k])); setorder(d,vid,start)
     E <- do.call(cbind,lapply(PM,function(m) sapply(2:4,function(k) as.double(d[[m]]*(d$per==k))))); colnames(E) <- paste0("X",rep(PM,each=3),"_t",rep(2:4,5)); d[,per:=NULL]
     f <- fit1(d,BF(1),pid,y,extra=E); w <- rbindlist(lapply(PM,function(m){ t<-paste0("X",m,"_t",2:4); t<-t[sub("^X","",t)%in%names(f$b)|t%in%names(f$b)]; nm<-intersect(c(t,sub("^X","",t)),names(f$b)); bb<-f$b[nm]; V<-f$V[nm,nm]; q<-tryCatch(drop(bb%*%solve(V)%*%bb),error=function(e)NA_real_); data.table(term=m,df=length(nm),chi2=q,p=pchisq(q,length(nm),lower.tail=FALSE)) })); f$wald<-w; f })
})
run1 <- function(j){ fn <- paste0(CACHE,"fits/",gsub("[|]","__",j$id),".rds"); if(file.exists(fn) && is.null(readRDS(fn)$err)) return(NULL); t0<-proc.time()[3]; r <- tryCatch(j$f(),error=function(e) list(err=conditionMessage(e))); r$id<-j$id; r$sec<-proc.time()[3]-t0; r$b<-r$b; saveRDS(r,fn); rm(r); gc(); NULL }
setDTthreads(1); invisible(mclapply(J,run1,mc.cores=NC,mc.preschedule=FALSE)); cat("biten",length(list.files(paste0(CACHE,"fits"))),"/",length(J),"\n")

