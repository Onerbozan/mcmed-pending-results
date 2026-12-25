# MC-MED v13 - 08b: 08 ciktilarini Rubin kurallariyla birlestirir; atama 1 sonuclarini onceki tek atamali cikti ile karsilastirir
suppressMessages(library(data.table)); CACHE <- paste0(sub("/$","",Sys.getenv("CACHE")),"/"); OUT <- paste0(sub("/$","",Sys.getenv("OUT")),"/"); FM <- paste0(CACHE,"fits_mi/")
eval(parse(text=grep("^pool|^  if\\(anyNA|^  data.table\\(term=t",readLines("code/03a_helpers.R"),value=TRUE)))
R <- list(); D <- list(); Wd <- list(); PM <- c("p_lab","p_xr","p_us","p_ct","p_mri")
for(fn in list.files(FM,"rds$")){ n <- sub("__.*","",fn); y <- as.integer(sub(".*__([0-9]).rds","\\1",fn)); fs <- readRDS(paste0(FM,fn)); if(!is.null(fs$err)){ cat("HATA",n,y,fs$err,"\n"); next }
  tv <- intersect(names(fs[[1]]$b),colnames(fs[[1]]$V)); r <- pool(fs,tv); r[,`:=`(model=n,y=y,events=fs[[1]]$nev,rows=fs[[1]]$n,m=length(fs),warn=paste(unique(unlist(lapply(fs,`[[`,"warn"))),collapse=" | "))]; R[[fn]] <- r
  o <- paste0(CACHE,"fits/",n,"__",y,"__1.rds"); if(file.exists(o)){ a <- readRDS(o); k <- intersect(tv,names(a$b)); k <- k[abs(a$b[k])<8]; D[[fn]] <- data.table(model=n,y=y,maxdb=max(abs(a$b[k]-fs[[1]]$b[k])),maxdlogHR_havuz=max(abs(a$b[k]-log(r[match(k,term),hr])))) }
  if(n=="inter") for(p in PM){ t <- grep(paste0("^X?",p,"_t[234]$"),tv,value=TRUE); q <- sapply(fs,function(f) f$b[t]); Q <- rowMeans(q); Tm <- Reduce(`+`,lapply(fs,function(f) f$V[t,t]))/length(fs)+(1+1/length(fs))*cov(t(q)); x <- tryCatch(drop(Q%*%solve(Tm)%*%Q),error=function(e) NA); Wd[[paste(y,p)]] <- data.table(y=y,term=p,df=length(t),chi2=x,p=pchisq(x,length(t),lower.tail=FALSE)) } }
R <- rbindlist(R); fwrite(R,paste0(OUT,"mi_sensitivity_hr.csv")); D <- rbindlist(D); fwrite(D,paste0(CACHE,"mi_vs_single.csv")); if(length(Wd)) fwrite(rbindlist(Wd),paste0(OUT,"mi_period_interaction_wald.csv"))
cat("model-sonlanim",uniqueN(R[,.(model,y)]),"\n"); print(D); cat("en buyuk FMI",R[abs(log(hr))<3 & grepl("^p_",term),max(fmi)],"\n")
if(length(Wd)) print(rbindlist(Wd)); f <- function(x) round(x*1000)
for(n in unique(R$model)) cat(n,"|",paste(sapply(0:4,function(k){ z <- R[model==n&y==k]; paste0(z$events[1],":",paste(sapply(c(PM,if(n=="split15") "p_lab2",if(n=="consult") "o_cons"),function(pp){ q <- z[term==pp]; if(!nrow(q)||is.na(q$hr)||q$hr<1e-3||q$hr>1e3) "x" else paste(f(q$hr),f(q$lo),f(q$hi),sep=",")}),collapse=" ")) }),collapse="|"),"\n",sep="")
