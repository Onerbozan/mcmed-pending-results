# MC-MED v13 - 08: donem ve duyarlilik modelleri, 10 atanmis veri seti + Rubin birlestirme
# Onceki atamanin katsayilari sonrakine baslangic degeri verilir (yalniz hiz). Atama 1, 03b ciktisiyla karsilastirilir.
library(parallel); source("code/03a_helpers.R"); NC <- as.integer(Sys.getenv("NC","2")); FM <- paste0(CACHE,"fits_mi/"); dir.create(FM,FALSE); setDTthreads(1)
IMP <- readRDS(imp_file); b <- rd_base(); pid <- b$pid; PT <- list(c(0,120),c(120,240),c(240,360),c(360,1e7))
cut4 <- function(cp,a,z){ d <- cp[start<z & stop>a]; d[, ev:=ifelse(stop<=z,ev,0L)]; d[, `:=`(start=pmax(start,a),stop=pmin(stop,z))]; d[] }
SC <- c("init15","split15","early2h","misspend","tie_exact","tie_shift1","neg_dropped","neg_visits_excl","nosars","consult","lag5","lag15","lag30","chrono_excl","otie_pend")
get <- function(n){ if(grepl("^period",n)){ k <- as.integer(sub("period","",n)); return(list(cp=cut4(rd_cp("main"),PT[[k]][1],PT[[k]][2]))) }
  if(n=="firstvisit"){ cp <- rd_cp("main"); return(list(cp=cp[vid%in%fread(paste0(CACHE,"first_vid.csv"))$vid])) }
  if(n=="linear") return(list(cp=rd_cp("main")))
  if(n=="inter"){ d <- rbindlist(lapply(1:4,function(k) cut4(rd_cp("main"),PT[[k]][1],PT[[k]][2])[,per:=k])); setorder(d,vid,start)
    E <- do.call(cbind,lapply(PM,function(m) sapply(2:4,function(k) as.double(d[[m]]*(d$per==k))))); colnames(E) <- paste0("X",rep(PM,each=3),"_t",rep(2:4,5)); d[,per:=NULL]; return(list(cp=d,E=E)) }
  list(cp=rd_cp(n)) }
run <- function(j){ n <- j[[1]]; y <- j[[2]]; fn <- paste0(FM,n,"__",y,".rds"); if(file.exists(fn)) return(NULL); t0 <- proc.time()[3]
  r <- tryCatch({ g <- get(n); b0 <- NULL; lapply(1:M,function(i){ f <- fit1(g$cp,bmat(b,IMP[[i]],spl=n!="linear"),pid,y,extra=g$E,init=b0); b0 <<- f$b; tv <- grep("^X?(p_|o_)",names(f$b),value=TRUE); list(b=f$b,V=f$V[tv,tv],nev=f$nev,n=f$n,warn=f$warn) }) },error=function(e) list(err=conditionMessage(e)))
  attr(r,"sec") <- proc.time()[3]-t0; saveRDS(r,fn); cat(n,y,round(proc.time()[3]-t0),if(!is.null(r$err)) r$err,"\n",file=paste0(FM,"log.txt"),append=TRUE); gc(); NULL }
NM <- strsplit(Sys.getenv("MODELS",paste(c(paste0("period",1:4),"otie_pend","init15","split15","inter",setdiff(SC,c("otie_pend","init15","split15")),"firstvisit","linear"),collapse=",")),",")[[1]]
J <- unlist(lapply(NM,function(n) lapply(c(2,1,3,4,0),function(y) list(n,y))),recursive=FALSE)
invisible(mclapply(J,run,mc.cores=NC,mc.preschedule=FALSE)); cat("biten",length(list.files(FM,"rds$")),"/",length(J),"\n")
