# MC-MED v13 - 09: cox_fast ile survival::coxph(ties="efron", cluster=hasta) karsilastirmasi; birincil analiz, atama 1, bes model
suppressMessages(library(parallel)); source("code/03a_helpers.R"); IMP <- readRDS(imp_file)[[1]]
one <- function(y){ b <- rd_base(); B <- bmat(b,IMP); cp <- rd_cp("main"); tv <- setdiff(grep("^(p_|o_)",names(cp),value=TRUE),"x"); X <- cbind(as.matrix(cp[,..tv]),B[cp$vid+1L,]); storage.mode(X) <- "double"; rm(B)
  e <- if(y==0) as.integer(cp$ev>0) else as.integer(cp$ev==y); cl <- b$pid[cp$vid+1L]; st <- cp$start; en <- cp$stop; nv <- uniqueN(cp$vid); rm(cp,b); gc()
  te <- table(en[e==1]); t1 <- system.time(a <- cox_fast(X,st,en,e,cl))[3]; gc()
  t2 <- system.time(f <- coxph(Surv(st,en,e)~X,ties="efron",cluster=cl,model=FALSE,x=FALSE,y=FALSE))[3]
  s1 <- sqrt(diag(a$V)); s2 <- sqrt(diag(f$var)); data.table(y=y,aralik=length(e),basvuru=nv,hasta=uniqueN(cl),olay=sum(e),olay_ani=length(te),es_zamanli_olay=sum(te[te>1]),katsayi=length(a$b),maks_fark_beta=max(abs(a$b-coef(f))),maks_fark_SH=max(abs(s1-s2)),maks_goreli_fark_SH=max(abs(s1/s2-1)),fark_loglik=abs(a$ll[2]-f$loglik[2]),sn_cox_fast=t1,sn_coxph=t2) }
r <- list(); for(y in 0:4){ z <- mccollect(mcparallel(tryCatch(one(y),error=function(e) conditionMessage(e))))[[1]]; print(z); r[[y+1]] <- z }
if(all(sapply(r,is.data.frame))) fwrite(rbindlist(r),paste0(OUT,"fitter_validation_full.csv"))
