# MC-MED v13 - 03a: ortak fonksiyonlar ve coklu imputasyon
suppressMessages({library(survival); library(splines); library(data.table); library(mice)})
CACHE <- paste0(sub("/$","",Sys.getenv("CACHE")),"/"); OUT <- paste0(sub("/$","",Sys.getenv("OUT")),"/")
DS <- c("Discharge","Inpatient","Observation","ICU"); PM <- c("p_lab","p_xr","p_us","p_ct","p_mri")
rd_base <- function(){ b <- fread(paste0(CACHE,"base.csv")); b[, esi:=relevel(factor(esi),ref="3")]; b[, cc:=relevel(factor(cc),ref="Other")]; b[, cc_v12:=relevel(factor(cc_v12),ref="Other")]; setorder(b,vid); b[] }
imp_file <- paste0(CACHE,"imp.rds"); M <- 10
make_imp <- function(){
  b <- rd_base(); f <- survfit(Surv(T, rep(1,nrow(b)))~1, data=b, se.fit=FALSE); H <- f$cumhaz[findInterval(b$T,f$time)]
  d <- data.frame(temp=b$temp,hr=b$hr,rr=b$rr,spo2=b$spo2,sbp=b$sbp,age=b$Age,male=b$male,esi=b$esi,cc=b$cc,ccs=log1p(b$ccs),ems=b$ems,dispo=factor(b$ED_dispo),H=H)
  ini <- mice(d,maxit=0,printFlag=FALSE); me <- ini$method; me[] <- ""; me[c("temp","hr","rr","spo2","sbp")] <- "pmm"
  im <- mice(d,m=M,maxit=5,method=me,predictorMatrix=ini$predictorMatrix,seed=20261225,printFlag=FALSE)
  L <- lapply(1:M,function(i) as.data.table(complete(im,i))[,.(temp,hr,rr,spo2,sbp)]); saveRDS(L,imp_file); L }
# baslangic kovaryat matrisi (basvuru duzeyi). spl=TRUE: surekli degiskenler dogal (sinirli) kubik spline
bmat <- function(b, v=NULL, set="full", spl=TRUE){
  if(set=="v12") return(model.matrix(~esi+cc_v12+Age+male+ccs_all,b)[,-1])
  if(set=="old") return(model.matrix(~esi+cc+Age+male+ccs,b)[,-1])       # duzeltilmis yakinma+ozgecmis, vital yok
  b <- copy(b); if(!is.null(v)) for(k in names(v)) set(b,j=k,value=v[[k]])
  if(!spl) return(model.matrix(~esi+cc+Age+male+log1p(ccs)+ems+temp+hr+rr+spo2+sbp,b)[,-1])
  q <- function(x,p) unname(quantile(x,p,na.rm=TRUE))
  N <- function(x,k,B){ z <- ns(pmin(pmax(x,B[1]),B[2]),knots=k,Boundary.knots=B); matrix(as.numeric(z),nrow=length(x),dimnames=list(NULL,seq_len(ncol(z)))) }   # dugumler sabit; sinir disi degerler sinira cekilir
  model.matrix(~esi+cc+male+ems+N(Age,c(35,53,70),c(20,88))+N(log1p(ccs),log1p(c(2,8)),log1p(c(0,45)))+N(temp,c(36.5,37),c(35.5,39))+N(hr,c(74,85,97),c(55,135))+N(rr,c(18,20),c(14,28))+N(spo2,c(96,98),c(90,100))+N(sbp,c(121,134,149),c(95,190)),b)[,-1] }
rd_cp <- function(n) fread(paste0(CACHE,"cp_",n,".csv"))
# tek model: y = 0 (tum kararlar) veya 1..4 (nedene ozgu)
# Efron bagli, sayim sureci (start,stop] Cox modeli: Newton-Raphson + hasta kumeli sandvic varyans. survival::coxph(cluster=) ile ayni kestirici;
# buyuk veride hiz icin risk kumesi toplamlari birikimli toplamla, bilgi matrisi capraz carpimla hesaplanir. coxph ile sayisal esitlik out/fitter_validation.csv icinde.
cox_fast <- function(X,start,stop,e,cl,iter=25,eps=1e-9,init=NULL){   # init: baslangic katsayilari (yalniz hiz icin)
  tt <- sort(unique(stop[e==1L])); m <- length(tt); lo <- findInterval(start,tt); hi <- findInterval(stop,tt); k <- hi>lo; X <- X[k,,drop=FALSE]; e <- e[k]; lo <- lo[k]; hi <- hi[k]; cl <- cl[k]; n <- nrow(X); p <- ncol(X)
  mu <- colMeans(X); X <- sweep(X,2,mu); iv <- which(e==1L); te <- hi[iv]; d <- tabulate(te,m); T1 <- rep(seq_len(m),d); fr <- (sequence(d)-1)/d[T1]
  gs <- function(M,g,N){ r <- rowsum(M,g,reorder=FALSE); o <- matrix(0,N,ncol(M)); o[as.integer(rownames(r)),] <- r; o }; cs <- function(M) apply(M,2,cumsum)
  risk <- function(M) cs(gs(M,lo+1L,m+1L)-gs(M,hi+1L,m+1L))[seq_len(m),,drop=FALSE]
  step <- function(b,full=FALSE){ eta <- drop(X%*%b); sh <- max(eta); w <- exp(eta-sh); WX <- X*w; S0 <- drop(risk(cbind(w))); S1 <- risk(WX); D0 <- drop(gs(cbind(w[iv]),te,m)); D1 <- gs(WX[iv,,drop=FALSE],te,m)
    s0 <- S0[T1]-fr*D0[T1]; xb <- (S1[T1,,drop=FALSE]-fr*D1[T1,,drop=FALSE])/s0; ll <- sum(eta[iv]-sh)-sum(log(s0)); U <- colSums(X[iv,,drop=FALSE])-colSums(xb)
    a <- drop(rowsum(1/s0,T1)); bb <- drop(rowsum(fr/s0,T1)); ca <- c(0,cumsum(a)); A <- ca[hi+1L]-ca[lo+1L]; A[iv] <- A[iv]-bb[te]; I <- crossprod(WX,X*A)-crossprod(xb)
    if(!full) return(list(ll=ll,U=U,I=I)); xa <- rowsum(xb/s0,T1); xbb <- rowsum(xb*(fr/s0),T1); cx <- rbind(0,cs(xa)); R <- -WX*A+w*(cx[hi+1L,,drop=FALSE]-cx[lo+1L,,drop=FALSE]); rm(WX)
    R[iv,] <- R[iv,,drop=FALSE]-w[iv]*xbb[te,,drop=FALSE]+X[iv,,drop=FALSE]-(rowsum(xb,T1)/d)[te,,drop=FALSE]; list(ll=ll,U=U,I=I,R=R) }
  b <- if(is.null(init)) numeric(p) else unname(init); stopifnot(length(b)==p); o <- step(b); ll0 <- o$ll; w <- character(0); conv <- FALSE
  for(i in seq_len(iter)){ b1 <- b+solve(o$I,o$U); o1 <- step(b1); h <- 0; while((!is.finite(o1$ll)||o1$ll<o$ll-1e-6)&&h<20){ b1 <- (b+b1)/2; o1 <- step(b1); h <- h+1 }; conv <- abs(1-o$ll/o1$ll)<eps; b <- b1; o <- o1; if(conv) break }
  if(!conv) w <- "yakinsamadi"; if(any(abs(b)>12)) w <- c(w,"katsayi sonsuza gidiyor olabilir"); o <- step(b,TRUE); V0 <- solve(o$I); V <- V0%*%crossprod(rowsum(o$R,cl,reorder=FALSE))%*%V0; nm <- colnames(X); names(b) <- nm; dimnames(V) <- list(nm,nm); list(b=b,V=V,V0=diag(V0),ll=c(ll0,o$ll),iter=i,warn=w) }
fit1 <- function(cp, B, pid, y=0, extra=NULL, robust=TRUE, subset=NULL, init=NULL){
  if(!is.null(subset)) cp <- cp[subset]
  tv <- setdiff(names(cp)[substr(names(cp),1,2) %in% c("p_","o_")],"x"); X <- as.matrix(cp[,..tv]); storage.mode(X) <- "double"
  keep <- apply(X,2,function(z) min(z)!=max(z)); X <- cbind(X[,keep,drop=FALSE],extra,B[cp$vid+1L,,drop=FALSE]); colnames(X) <- make.names(colnames(X),unique=TRUE)
  e <- if(y==0) as.integer(cp$ev>0) else as.integer(cp$ev==y); S <- Surv(cp$start,cp$stop,e); cl <- pid[cp$vid+1L]; nr <- nrow(cp); rm(cp); gc()
  st <- S[,1]; en <- S[,2]; rm(S); f <- if(is.null(init)) cox_fast(X,st,en,e,cl) else { dv <- abs(init)>8; init[dv] <- 0; cox_fast(X,st,en,e,cl,eps=if(any(dv)) 1e-9 else 1e-11,init=init) }; names(f$b) <- sub("^X","",names(f$b)); dimnames(f$V) <- list(names(f$b),names(f$b))
  list(b=f$b,V=f$V,ll=f$ll,nev=sum(e),n=nr,warn=f$warn) }
pool <- function(fs, terms){ m <- length(fs); rbindlist(lapply(terms,function(t){ q <- sapply(fs,function(f) if(t%in%names(f$b)) f$b[[t]] else NA_real_); u <- sapply(fs,function(f) if(t%in%names(f$b)) f$V[t,t] else NA_real_)
  if(anyNA(q)) return(data.table(term=t,hr=NA_real_,lo=NA_real_,hi=NA_real_,p=NA_real_,fmi=NA_real_)); Q <- mean(q); U <- mean(u); Bv <- if(m>1) var(q) else 0; Tt <- U+(1+1/m)*Bv; se <- sqrt(Tt)
  data.table(term=t,hr=exp(Q),lo=exp(Q-1.96*se),hi=exp(Q+1.96*se),p=2*pnorm(-abs(Q/se)),fmi=if(Tt>0)(1+1/m)*Bv/Tt else 0)}))}

