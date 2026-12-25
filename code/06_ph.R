# MC-MED v13 - 06: Schoenfeld artiklarina dayali orantili hazard testleri (cox.zph, zaman donusumu: log), 1. imputasyon
source("code/03a_helpers.R"); y <- as.integer(commandArgs(TRUE)[1]); IMP <- readRDS(imp_file); b <- rd_base(); B <- bmat(b,IMP[[1]]); cp <- rd_cp("main")
tv <- grep("^(p_|o_)",names(cp),value=TRUE); X <- cbind(as.matrix(cp[,..tv]),B[cp$vid+1L,]); storage.mode(X) <- "double"; e <- if(y==0) cp$ev>0 else cp$ev==y; S <- Surv(cp$start,cp$stop,e); rm(cp,B,IMP); invisible(gc())
f <- coxph(S~X,model=FALSE,y=TRUE,x=FALSE); z <- cox.zph(f,transform="log",terms=FALSE); t <- as.data.table(z$table,keep.rownames="term"); t[,term:=sub("^X","",term)]; t[,y:=y]
# egimin yonu: olceklenmis Schoenfeld artiklarinin log(zaman) ile korelasyonu
r <- apply(z$y,2,function(u) cor(u,z$x)); t[,rho:=c(r,NA)[seq_len(.N)]]; fwrite(t[grepl("^(p_|o_)|GLOBAL",term)],paste0(OUT,"schoenfeld_y",y,".csv")); print(t[grepl("^p_|GLOBAL",term)])
